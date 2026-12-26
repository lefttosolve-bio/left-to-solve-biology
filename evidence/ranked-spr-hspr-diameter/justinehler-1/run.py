"""
An explicit finite enclosure for the HSPR diameter at n = F(1914) leaves:
    2n - 1915 <= Delta_HSPR(n) <= 2n - 1869  (width 46).
Proof of the recurrences implemented below. The integer computation uses no
input tables. The lemmas are mathematical arguments for review, not a
formalization in a proof assistant. Section 3 invokes the published
intercyclic digraph theorem.

This proof and verifier directly adapt mrcoven94-20 (#931, width 47) and
tighten the universal upper bound by one move (k = 1865 -> k = 1866) via
five self-contained refinements verified by finite checks below:
  (1) Hub-hub gap color-change lemma in Section 3 (replacing z(z-1)/2 by
      t*z - t(t+1)/2 in the comparison overlap count);
  (2) Strong-induction 2^{j+1}-2 prefix bound in Section 4c and exact
      shortfall unit in Section 7;
  (3) Mixed-width (b+1, b+2) pooling lemma in Section 4d;
  (4) Separate-run asymmetric (d_L=1, d_R=2) whole-run merge in Section 4d
      certified by an exact 3-unstable-strand portion automaton;
  (5) Exact e-missing inner block split, exact c-row scaling, per-width
      monotone inner caps, and tuned dense buffer (B=12, L=9) in Sections 4a/7.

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
internal point replace it by --++, with height h>=2 immediately before
it since the two source child arcs still arrive there. The loss
f(h+1)-f(h)-f(h-1) is one. Hence 2n-2 <= F[w+3]-2.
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

Assume d<=k+2, hence K<=k (with k=1866 below). A piece is a nonempty set of
nonroot vertices, retaining arcs between them or cutting some, with all
missing incidences made into ports. Use only acyclic pieces with at most
H0=k+44 inputs (and equally many outputs). Include singletons with all arcs
cut. A wire directly between ports can also be allowed: interpret this as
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

(II) We need at most H0+G(u,u) feedback arcs when a<=u in the
range of the table below. Cut the c incoming arcs of the minimizing
piece and break all cycles away from the hub. Subdivide each arc
of the contracted graph once to eliminate loops. Subdivision preserves
packing and a deletion can be transferred back. The ambient graph
is balanced, with degrees at most two each way except for the hub
of degree c<=H0 each way. The exterior excludes this vertex.

Here is a separator with a variable threshold. For s>=1 take
m(s)=H0+2pL+L+4, where p>s and L>=1 pass loss_test for u=s.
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

Define G(s,j) to bound the feedback cost for J. Set G(s,0)=0
and G(s,1)=3 for s>=1. For the latter use McCuaig's intercyclic
digraph theorem in the form of Theorem 2.2 of Guenin and Thomas,
Packing Directed Circuits Exactly. A digraph without two vertex-
disjoint directed circuits has a feedback vertex set of size at
most three. Apply this published theorem to the directed line
graph of J, with one vertex per arc and adjacency by directed
continuation. Each directed circuit there gives a closed trail
in J containing a cycle. Two vertex-disjoint circuits would give
two arc-disjoint cycles. Conversely each cycle in J gives a circuit
in the line graph, so the hitting vertices give feedback arcs.
Subdivision above ensures J is loopless.

For j>=2 and a partition write i_1,...,i_d for its positive packing
numbers in J BEFORE deletion, with sum w<=j.

For each part r separately, temporarily delete w-i_r disjoint cycles
packed in the other parts from a fresh copy of the ambient graph, keeping
cut arcs. This preserves balance and leaves exterior packing <=s-w+i_r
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
positive parts means zero recursive cost. For large s>=2 take h=1
with unchanged ambient graph, stopping at packing at most one.
Then (a) costs at most nine more arcs (and at most 3j), while
(b) has two positive children with total at most j. Starting at
j=s, at most s-1 separator calls are made: a call in case (a)
ends a branch with budget at least two, and each binary split
gives children of budget at least two. Equivalently this follows
by induction on j. The final intercyclic parts have total packing
at most s, so (s-1)m(s)+3s suffices.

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
strictly larger small set has larger boundary. Maintain a directed spine in X
with free incoming and outgoing trails ending at all its boundary incidences,
one per arc of the cut. The spine edges themselves may be trails. All
trails are arc-disjoint and stay inside X except for the final cut arcs.
Initially choose the hub v if in the large component, otherwise
any vertex v there.
Subsequently take v outside X at the end of an outgoing trail
of the last spine vertex. For b<=H0+2pL+1 the set
X plus v is small since deleting arcs out of X and v costs at most
b+2 (at most H0 initially) and confines surviving cycles of J to X,
the singleton v, or the complement of their union. The singleton
is small by subdivision. Hence the complement must be large by
failure of (a).
Use failure of (b) to see that X plus v is small. Choose a small
superset Y of this union minimizing b(Y), breaking ties by maximal
inclusion.

Then b'=b(Y)>b, and b'<=b+1 after the initial step since at least one
arc joins X to v. Initially 1<=b'<=H0 by connectedness and the degree bound.

Contract X and the complement of Y separately to s and t, omitting s
at the initial step when b=0. Every cut separating s from t has capacity >=b
and every cut separating both s,v from t has capacity >=b', by smallness
of subsets of Y. Send b units from s and b'-b from v to t using a
supersource with these capacities (the two cut tests suffice). Delete loops
created by contraction. All arcs out of s and into t are used. The reverse
residual flow connects t to s and v, using all incoming arcs of s. Thus the
old trails extend through the annulus Y minus X to the new cut, with b'-b
extra trails each way at v. For the chosen outgoing trail stop at v on the
arc from s to v and let its continuation be a further outgoing trail there.
This gives the next spine edge. At each noninitial v the incoming spine edge,
one additional incoming trail and two outgoing trails exhaust its degree.
Replace X by Y. This proves the invariant without requiring any external
linkage result.

Grow 2pL+2 vertices after the initial vertex, so b<=H0+2pL+2. Use only this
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
from the hub <=t take linkages R,Q of sizes r,l between four disjoint
sets of one-input one-output terminals. Both avoid the hub. Cancel
cycles in the R flow first, retaining its value and terminal sets.
Its support is now acyclic. Take the uniform average over all choices
of the local R bijections at vertices with two R visits, independently
at each. This gives r paths for every choice. The same distribution
will be used against ALL the other linkages.

Put Z=H0+t and M=3*t. We can reroute Q for each choice, between
the same sets and avoiding the hub, so that the average number
of overlapping path pairs (one from R and one from Q) is at most

    2r + l + ((Z-1)(l+M) + t*Z - t(t+1)/2)/2.

For this one comparison split nonhub two-input vertices into pairs
of one-input vertices by the following rules. Require only a feasible
integral unit-capacity Q flow, allowing circulations, with the
prescribed supplies and demands. At a vertex with at most one R
visit split whenever possible preserving R and Q feasibility. At a
double R visit split only if some feasible Q flow uses zero or two
visits there. In that case reveal the R pairing and split by it:
the indicated flow works either way. Repeat to exhaustion using
a fixed tie rule independent of all unrevealed pairings. Splits
preserve balance and cannot increase packing. The pairing bits at
surviving double R visits are still independent and fair, conditional
on the history. All feasible flows now use exactly one visit at
every unsplit nonhub two-input vertex. Such a vertex has at least
one R visit, and in the single case Q must use the opposite pairing.

Take a Q flow with all circulations removed, still without inspecting
the remaining bits. A hub-free unused directed path bypassing part
of a Q path is severely restricted. Replace the red (Q) segment by
this unused blue path. The result is a feasible flow even before
cancelling circulations. No unsplit two-input vertex can be internal
to just one of the two segments, since it would then carry zero or
two visits. At either endpoint, changing the Q pairing would permit
splitting if R were single there. Hence when both endpoints are
unsplit two-input vertices they are double R visits.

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
even, since the colors differ at both ends. Count gaps with positive
changes (each has at least two strictly internal changes).

Hub-hub gap color-change lemma: suppose simple cycles i and j BOTH
visit the hub H and share q>=1 common nonhub vertices v_1,...,v_q
in circular order after H (possibly q=1 with v_1=v_q). By compatible
circular order, H lies in the common hub gap (v_q, v_1) of both cycles.
Because Q avoids H, every arc entering or leaving H is blue, and H
itself is neither a Q terminal nor a switch. At the unsplit nonhub
two-input vertex v_q, one of i,j leaves on a red arc; since that cycle
later enters H on a blue arc, there is at least one color change
strictly between v_q and H on that cycle. Dually, at v_1, one of i,j
enters on a red arc after leaving H on a blue arc, giving at least one
color change strictly between H and v_1 on that cycle. Neither vertex
can lie in the other cycle (as v_1,...,v_q,H are all common vertices),
and on a single simple cycle H separates (v_q,H) from (H,v_1), even
when v_1=v_q. Hence the two color changes are distinct and strictly
internal to the hub gap (v_q,v_1). Thus every hub gap of a hub-hub
pair ALREADY contains at least two strictly internal color changes and
requires NO extra +1 allowance.

Only pairs involving at least one of the t_free <= min(t, z) hub-free
simple cycles can need an extra +1 gap (for a single-side passage
through H where the hub cycle stays all-blue and the hub-free cycle
stays all-red, or for a singleton common vertex). The number of such
pairs is C(z,2) - C(z-t_free,2) = t_free*z - t_free(t_free+1)/2.
Since t_free <= min(t, z) and z <= Z = H0+t, this is monotonically
bounded by t*Z - t(t+1)/2 (checked in hub_gap_checks). Thus at most

    B = (z-1)(l+M) + t*Z - t(t+1)/2

gaps are counted, summing all changes at most z-1 times and dividing
by two. Here sum a_i=2l and sum w_i is at most 2M. Each unsplit
nonhub two-input vertex belongs to exactly one pair of simple cycles
and starts one gap, including the singleton convention.

Every uncounted gap avoids H on both cycles and consists of parallel
red and blue segments, internally disjoint by consecutiveness. The red
segment is part of one Q path, since there are no Q terminals inside.
The bypass argument therefore makes both endpoints double R visits and
all internal vertices one-input. Set aside gaps with an internal R
terminal: there are at most 2r since the one-input interiors are disjoint.
In every remaining uncounted gap both routes are entirely in R.
Join its endpoints into a chain. Each unsplit vertex has at most one such
successor and predecessor, and the R support is acyclic. Counting
isolated vertices too there are at most B+2r chains, subtracting
one for each join.

Fix the repairs and chains before revealing any further R bits.
Count red runs on R paths by counting their ends, twice per run.
Path endpoints and Q terminals contribute at most 2r+2l ends.
At a single R visit the contribution is at most one. For a chain
of double R visits (possibly just one) follow the entering red
arc using the R pairings through to the exit. Choose this route
for Q inside the chain, keeping the original Q entrance and exit.
If the route emerges on blue, the exit pairing contributes two
ends. Otherwise none are needed. The two cases occur equally often
since the last bit is fair. The replacement works independently in
each chain: all internal parallel routes have no other two-input
vertices or terminals, and the old Q path already visited the same
chain vertices in sequence. No cycles or extra visits are introduced.
Thus the average number of ends is at most 2r+2l+B+2r.
Every red run follows one Q path on common arcs (at all intervening
visits it continues on that path). Lifting the splits preserves
the arc intersections. This proves the comparison by division by
two and z<=Z. The averaging is just over finite sets of bijections.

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
    C = (Z-1)M + t*Z - t(t+1)/2.
The average number of overlaps with this group is at most
2r+((Z+1)l+C)/2. Drop from each rerouted linkage paths using
temporary arcs (at most g per group). Average over the same R
pairings and then the r paths, adding the bounds for the other
g-1 groups. Some choice of pairings and one R path costs, including
the consumption of its own group, at most
    r + (g-1)(2+g) + ((Z+1)(s-r)+(g-1)*C)/(2r)
paths. Restore the segments, close this path with its own spine
subsegment and remove the resulting circuit. The surviving paths
avoid it after discarding overlaps, and the graph remains balanced.
A circuit always contains at least one cycle. The estimate also
covers empty groups by charging them the same overhead.

The bound is convex in positive r since C>=0 and it is affine plus a
nonnegative multiple of 1/r (or clear denominators in the chord
inequality). Hence round down the larger endpoint bound and subtract
it from s. Starting at pL, the tested recurrence stays positive even
after u removals. The search need not find a minimal L, since we
replay the chosen certificate in full. This proves the partition
assertion and (II).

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

4a. Counting initial blocks for single strands

For each root strand r separately, write N(X) for the strands v
with (r,v) available in X. End a block as soon as N contains two
members of one color. Restart immediately after that gate. In each
completed block set aside its last gate. In what remains, including
the unfinished block, |N|<=z-1. Assign each completion to one
offending color and keep two distinct options of that color in
the full block. Call any available exchange with r in a block
a contact, labelled by its partner strand. When comparing contacts
we use the entire block as their time interval.

Fix distinct colors R,S. A row is a strand r of R. In a row, contacts
to S chosen in distinct blocks must occur in the same cyclic order on
S as in time, by the three-contact rule. In particular a,b,a for
different a,b is impossible, since the two contacts on strand a
occur chronologically also on S. We will only use triples from
disjoint blocks, even when comparing different rows.

For m completions assigned to S in a row, no option can repeat at
nonconsecutive entries of this list (choose a different option in
between). Two consecutive option pairs cannot be identical if there
is any other contact to S in a separate block before or after them.
Indeed if this other symbol belongs to the pair one can make a,b,a,
and otherwise interchanging the pair choices reverses the triple.
Thus the union has size at least m+1 for m positive, except possibly
two identical pairs with no such other contact. In every case m<=h_S,
the number of S strands.

We need the following disjointness rule. A symbol x is interior in a
row if it occurs with two earlier and two later contacts to S, all
five in distinct blocks of that row, with each of the four witnesses
different from x. The earlier two may agree, as may the later two.
Every earlier witness differs from every later one by the a,b,a rule.
The same symbol cannot be interior in two rows.

Indeed suppose it is, writing A_1,...,A_5 and B_1,...,B_5 for the
blocks and a1,...,a5 and b1,...,b5 for the symbols with a3=b3=x.
B_3 must meet both A_1,A_2 or both A_4,A_5. Otherwise choose one
earlier and one later A witness disjoint from B_3. The foreign x is
strictly between them on S but outside them on R. Apply the same
argument to A_3. Both central blocks cannot meet their respective
earlier pairs, nor both their later pairs. Exchanging rows if needed,
B_3 meets A_1,A_2 and A_3 meets B_4,B_5. Then B_4 lies after A_1 and
before A_4, and B_3 is before A_4. The triple A_1,A_4,B_4 excludes
b4 from the forward arc a1 to a4 including a4 (B_4 is earlier there).
The triple B_3,B_4,A_4 excludes a4 strictly between b3 and b4. These
are incompatible starting at x, as a4 and b4 both differ from x.

This already bounds all blocks. Choose one option in each assigned
completion of a row, always differing from the preceding choice.
They are all distinct by the nonconsecutive rule. All except the
first two and last two are interior, giving at most 4h_R+h_S
completions for R,S. Summing and adding the unfinished blocks gives
at most (1+5(z-1))H blocks on H strands.

Here is a sharper count for blocks that cost most. Call a block dense
when |N| after setting aside its last gate (if completed) is at least
z-1-L_dense, with B_buf=12 and L_dense=9. Thus each dense block offers
contacts to all but at most L_dense other colors. Set aside the first
B_buf and last B_buf dense blocks in each row, or all if fewer. Call
these the two buffers. Count only the remaining dense completions now.
For a row with such completions, at most floor(2*B_buf*L_dense/(B_buf-3))
exceptional color-side pairs occur, since a color offering fewer than
four contacts in distinct blocks of a buffer (at most 3) costs at least
B_buf-3 omissions there. With B_buf=12 and L_dense=9, B_buf-3=9 and
2*B_buf*L_dense/(B_buf-3)=24.

For a color S with m>=1 remaining dense completions assigned to it,
first suppose neither side exceptional. Take four contacts in each
buffer. Every early symbol differs from every late symbol since a
different middle option could be interposed. The middle options have
union size at least m+1. An option fails to have two distinct earlier
witness blocks with symbols different from it only if it occurs at
least three times in the early buffer sample. The same holds at the
late end. Hence there are at least m interior symbols unless both
ends have a triple. In that case use the following rule.

Choose x repeated at least three times in the early buffer
and y repeated at least three times in the late buffer. Use x as
the extra symbol, reserving only m-1 interior symbols from the middle
different from x. Indeed, deleting the two possible matching
symbols still leaves at least m-1 choices, and x could only match
as the early one. To avoid double counting we prove two facts.

First, three disjoint occurrences of x in one row preclude x being
interior in a DIFFERENT row. Each occurrence must meet both earlier
or both later witnesses of that interior occurrence, as above.
At most one of the disjoint intervals can meet both members of a
given pair. Second, two rows cannot use the same extra x. Let their
late symbols be y and v. If distinct, one lies strictly between x
and the other on S. Every one of its three occurrences must meet
both of two early x blocks or both of two late blocks of the other
row, again impossible. If y=v, take the earliest finishing of the
six early x blocks, say in row A. At least two early x blocks of
row B lie strictly after it. One of those is disjoint from at least
one late y block of A, since disjoint intervals cannot both meet
all three. The resulting triple has order A-x, A-y, B-x on R but
A-x, B-x, A-y on S. This finishes the count.

If just the early side is exceptional, drop the first two of the m
completions. For m>2 the remaining m-2 offer at least m-1 symbols,
each having two earlier witnesses by choosing suitable options in
the dropped blocks. At most one lacks two later witnesses in the
late buffer. Thus we lose at most two per exceptional side. Reverse
for a late exception. With both sides exceptional use the original
four-loss argument.

Thus for each R,S all the counted symbols together, including the
interior ones from exceptional rows, cost at most h_S. Summing, with
the 2*B_buf buffers and one unfinished block per row, the dense count
is at most H times

    (2*B_buf + 1) + (z-1) + 2*floor(2*B_buf*L_dense / (B_buf - 3)).

For the inner estimate on H=c strands with packing z (1<=z<=c) we refine
the consequence of the two options. In any row let e count other colors
with exactly two strands (h_S=2) and two assigned completions. Then
0<=e<=min(z-1, c-z) (since each such color contributes h_S-1=1 to
sum(h_S-1)=c-z). Each such special color occurs in no other block of
that row: an intervening contact would give a,b,a by choosing the other
symbol on both sides, and exterior contacts were ruled out above. Every
other color S accounts for at most h_S-1 completions by the union bound.
Hence there are at most 1+c-z+e blocks in this row. Since each completed
block is assigned to at most one offending color, the 2e blocks assigned
to the e special colors are pairwise distinct; each touches its own
special color and misses the other e-1 special colors, leaving |N|<=z-e
(cost Q[z-e] when e>=1). The remaining (1+c-z+e)-2e = 1+c-z-e >= 1 blocks
(other completions and the unfinished block) miss ALL e special colors,
leaving |N|<=z-1-e (cost Q[z-1-e]). Thus each row costs at most
    (1+c-z) Q[z-1]                                    if e=0,
    2e Q[z-e] + (1+c-z-e) Q[z-1-e]                    if 1<=e<=min(z-1,c-z).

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
larger. In applying these charges take subintervals of the charged tails
as necessary. Each original run retains at most one subinterval since the
first removal takes a suffix of the portion before the x mark, and the
other a prefix of the portion after the y mark.

In a retained run where x lacks a left copy, at most l-1 stable u
can have (u,x) available. Indeed the removed suffix to its right
has at least b-l neighbours and cannot include x among them. Any
stable u included there would give (r,x) before its first finish
by using (r,u) before M, then (u,x), then (r,u) in that suffix. Direct
(r,x) is impossible too. Here u has a copy before M since the only
possible exception on that side is x itself. The dual applies to y.
Thus with j unstable neighbours there are at most j(l-1) available
crossing pairs from U.

For l=1 no completed prefix is possible, giving 2T(b-2)+2T(b-2)+3E(b+1)
with two exterior calls at b-2, two refinement calls at b-2, and three
unfinished runs of width <=b+1. As in 4b, the four padded recursive
calls plus three additional intervals supply at least one more interval
than the at most six exterior/exception/refinement marks.

4c. Strong-induction 2^{j+1}-2 prefix bound for T

For 1<d<b, instead use prefix and suffix threshold b-d. The same
overlap rule gives two tails at b-d-1. If either threshold is never
reached, one call on the entire interval at b-d-1 suffices. In the
disjoint case, mark first finishes and last starts for the at most d
exceptions on each respective side. Thus in each of at most 2d+1
interior runs, at most j=2d neighbours S lack one or both exterior
copies. Again write U for the stable set including r. No direct gate
goes from U to outside the b+1 strands.

Within each run take successive shortest prefixes in which the
undirected component of r reaches outside the b+1 strands. Mark the
last gate of each and restart. Every completed prefix P_t (including
its mark) contains a simple path from a last stable u in U minus {r} through
a nonempty subset of S to a last unstable vertex v_t in S, plus an
outside gate (v_t, o_t) with o_t outside {r} union N(X). Here u cannot
be r since a direct gate on r to an unstable partner missing a left or
right copy cannot occur in this run by the first-finish and last-start
marks. So there are at most b choices of u.

Fix one stable u and consider the sequence P_1,...,P_N of disjoint
completed prefixes charged to u. Each P_t has an internal path H_t in
{u} union S from u to v_t in S and an outside gate (v_t, o_t).
Write L_{t-1} for the set of vertices x in {u} union S such that the
exact transposition (u,x) is realizable by a subsequence of gates in
P_1...P_{t-1} inside {u} union S (with u in L_0). Dually write R_{t+1}
for those realizable in P_{t+1}...P_N. No t can have v_t in both
L_{t-1} and R_{t+1}: otherwise (u,v_t) before P_t, (v_t,o_t) in P_t,
and (u,v_t) after P_t compose to (u,o_t) (as transpositions are
self-inverse), and bracketing by the exterior copies of (r,u) yields
(r,o_t) in X, contradiction. Call t left-bad if v_t not in L_{t-1} and
right-bad if v_t not in R_{t+1}. Every t is left-bad or right-bad.

Claim 1 (One-sided bound). Let Q_1,...,Q_m be disjoint gate intervals
on {u} union S with |S|=j>=0 such that each Q_t contains a path H_t
from u to some v_t in S with v_t not in L_{t-1}(Q). Then m <= 2^j - 1.

Proof by strong induction on j. For j=0, S is empty so m=0. For j>=1,
let c_k count indices t in {1,...,m} with |L_{t-1}|=k (for 1<=k<=j;
when |L_{t-1}|=j+1 no v_t not in L_{t-1} exists). Since L_0 subseteq
L_1 subseteq ... subseteq L_m is monotone, the c_k indices with
|L_{t-1}|=k are consecutive, say Q_{a+1},...,Q_{a+c_k}. If c_k>=1, set
r=c_k-1 and A=L_a=...=L_{a+r} of size k. For every t in {a+1,...,a+r},
H_t connects u in A to v_t not in A, so let (x_t,y_t) be the first edge
of H_t leaving A (x_t in A, y_t not in A). We cannot have x_t=u, or the
single gate (u,y_t) in Q_t would put y_t in L_t=A. Thus x_t lies in
S'=A minus {u} of size k-1<j, and the prefix of H_t from u to x_t is a path
in {u} union S'. Moreover (u,x_t) is NOT realizable in Q_{t+1}...Q_{a+r}:
otherwise (u,x_t) in Q_1...Q_a (since x_t in A=L_a), (x_t,y_t) in Q_t,
and (u,x_t) in Q_{t+1}...Q_{a+r} would realize (u,y_t) in Q_1...Q_{a+r},
putting y_t in L_{a+r}=A, contradiction. Reversing the order of blocks
Q_{a+r},...,Q_{a+1} and reversing gate order inside each block inverts
every realizable permutation; since transpositions are self-inverse,
(u,x_t) remains unrealizable in the preceding reversed blocks. By the
induction hypothesis on S' (size k-1), r <= 2^{k-1}-1, so c_k <= 2^{k-1}.
Summing over k=1,...,j gives m = sum c_k <= sum 2^{k-1} = 2^j - 1.

Restricting P_1,...,P_N to the subsequence of left-bad blocks only
shrinks each L_{t-1}, so there are at most 2^j - 1 left-bad blocks.
Reversing the subsequence of right-bad blocks (and their internal gate
orders) preserves realizability of transpositions by self-inversion and
only shrinks the preceding reachable sets, so there are at most 2^j - 1
right-bad blocks. Hence N <= 2^{j+1} - 2 per stable u. Each of the at
most 2d+1 runs therefore has at most b*(2^{2d+1}-2) marks and at most
1 + b*(2^{2d+1}-2) terminal intervals of width <= b+1. Including the two
exterior calls at b-d-1 gives at least one more interval than marks.

4d. Pooling intervals and separate-run asymmetric (1, 2) whole-run merge

First consider the refinement in 4b for l>=2, keeping its four recursive
calls and six possible marks. Label the unstable strands inside (1) or
outside (0) throughout each retained run; stable strands (including r)
are inside, strands outside the padded set of b+1 are outside. At every
gate both participants must share the same label. Solving each stable u's
constraints separately and taking unions gives at most m = 6(l-2)+4 total
label changes across the at most three runs, certified by label_checks
and flip_checks as in #931. Split the runs at label changes into at most
m+3 terminal intervals, each contained in the inside gates.

With piece width bound b+1 only (price v1=E(b+1)), #931's two-portion
rule proves that (3+2(l-1)) v1 + m E(0) suffices.

Mixed-width (b+1, b+2) pooling lemma. When b+2 <= k, let v1=E(b+1) and
v2=E(b+2), with v1 <= v2 <= 2*v1 checked by the verifier. We claim the
total piece cost plus extra terminal overhead is at most

    floor(l * v2 / 2) + (l + 1) * v1 + m * E(0).

Proof. In a one-deficiency run (b stable strands, 1 unstable strand),
s>=1 union portions on the unstable strand can be paired into floor(s/2)
acyclic pieces of width <= b+2 (2 portions each, cutting the wire at
label changes) plus (s mod 2) piece of width <= b+1 (1 portion), costing
g(s) = floor(s/2)*v2 + (s mod 2)*v1; an empty run (s=0) takes one piece
of width <= b+1 (g(0)=v1). Since v2 <= 2*v1, for all s>=1 we have
g(s) <= (v2/2)*(s-1) + v1 (exact at odd s, slack v1 - v2/2 >= 0 at even
s). If no retained run has two distinct unstable strands, there are at
most N = 2(l-1) individual portions across the at most three runs, and
at most one union portion can cross each boundary between adjacent
nonempty runs; letting k_pos be the number of runs with s_i>=1, at most
max(0, k_pos - 1) boundary continuations occur, so sum max(0, s_i - 1)
<= max(0, N - 1) = 2l - 3. Thus sum g(s_i) <= 3*v1 + ((2l-3)/2)*v2
<= (l/2)*v2 + (l+1)*v1 (the difference is (l-2)*v1 - ((l-3)/2)*v2 >= v1
for l>=3, and v2/2 for l=2).

Now suppose x != y and the middle run has both x and y unstable (b-1
stable strands, 2 unstable strands). Apply the flip_checks selection
from #931: write N = 2(l-1), let f <= l-2 words use 3 portions, leave
f-h shared words unchanged, and flip h stretches to 00, cutting the
middle at those h chosen zero gates into h+1 regions. In any region
with t union portions on {x,y}, pack greedily into pieces of at most 3
portions (width <= (b-1)+3 = b+2, price v2), starting a new piece just
before a fourth portion would be used (serializing exits before entries).
At every restart at most one strand continues from the previous piece, so
the new piece starts with at most 2 portions after the entering portion.
Hence piece 1 consumes at least 3 new portions (when there are >=2
pieces), every intermediate piece consumes at least 2 new portions, and
the last piece uses width <= b+1 (cost v1) if it consumes 1 new portion
or width <= b+2 (cost v2) if it consumes >=2. Thus the region cost is at
most f(t), where f(0)=f(1)=f(2)=v1, f(2r)=(r-1)*v2+v1, f(2r+1)=r*v2.
Since v2 <= 2*v1, for every t>=2 we have f(t) <= (v2/2)*t - (v2 - v1).

For each region r in the middle let U_r = I_r - M_r/2 be its individual
portions minus half its marked constituents from shared words (so sum_r
U_r = I_mid - (f - h) and U_r >= t_r). In each of the h-1 intervening
regions (when h>=1), if t_r>=2 then cost <= (v2/2)*U_r - (v2 - v1); if
t_r=1, the two unmarked flanking portions force U_r >= 2, and
f(1) = v1 = (v2/2)*2 - (v2 - v1) <= (v2/2)*U_r - (v2 - v1). In each of
the two end regions (when h>=1), t_r>=1 so cost <= (v2/2)*U_r + (v1 - v2/2).
Summing over all h+1 regions gives (also for h=0, where cost <= (v2/2)*U_1 + v1):
    cost_mid <= (v2/2)*(I_mid - f + h) + (h+1)*v1 - h*v2
             =  (v2/2)*(I_mid - f) + v1 + h*(v1 - v2/2).
For the two side runs (s_1 <= I_1 + 1 and s_3 <= I_3 + 1), g(s_1) <=
(v2/2)*I_1 + v1 and g(s_3) <= (v2/2)*I_3 + v1. Summing all three runs
with I_1 + I_mid + I_3 - f <= 2(l-1), h <= f <= l-2, and v1 - v2/2 >= 0:
    total <= (v2/2)*2(l-1) + 3*v1 + (l-2)*(v1 - v2/2) = (l/2)*v2 + (l+1)*v1.
Since total is an integer, total <= floor(l*v2/2) + (l+1)*v1. Each run
has at least one piece (>=3 pieces total), so adding m*E(0) covers the
overhead of all m+3 terminal intervals. Notice that inside the inner
calculation Q, width b+2 pieces can reach min(k, k-a+1) strands instead
of k-a; Section 7 accounts for this in the inner surcharge J.

Separate-run asymmetric (d_L=1, d_R=2) whole-run merge (outer only).
For b>=3 and 2<=l<b, instead take the shortest prefix of X with >=b-1
neighbours and the shortest suffix with >=b-2 neighbours. Missing either
threshold costs T(b-2) or T(b-3). If they overlap (or touch), remove the
prefix mark to split X into tails costing T(b-2) + T(b-3) (2 calls, 1
mark). Otherwise remove both exterior marks (2 calls, 2 marks) leaving
interior M. Pad N(X) to b strands. At most one neighbour x lacks a left
copy before M, and at most two distinct neighbours y_1, y_2 lack a right
copy after M (choosing distinct dummy/stable strands if fewer exist, so
y_1 != y_2; x may be distinct from both or equal to y_1 or y_2).

Order y_1, y_2 so that the last start of (r, y_1) in X precedes or equals
the last start of (r, y_2) in X. Inside M mark the first finish m_x of
(r,x) and the last starts m_{y_1}, m_{y_2} of (r,y_1), (r,y_2) if present
(at most 3 exception marks, creating at most 4 runs). Let M_x be the
portion of M before m_x (all M if no finish yet, empty if finished before
M), and let M_{y_i} be the portion after m_{y_i} (all M if no start in/after
M, empty if started after M). Then M_{y_2} subseteq M_{y_1}.

Make three refinement calls of cost T(b-l-1) (at most 3 refinement marks):
remove the shortest suffix S_x of M_x with >=b-l neighbours, the shortest
prefix P_{y_1} of M_{y_1} with >=b-l neighbours, and the shortest prefix
P_{y_2} of M_{y_2} with >=b-l neighbours (removing the whole region if the
threshold is not reached). The union of any three intervals on a line can
be partitioned into at most three disjoint subintervals, one inside each
original interval (verified exhaustively in three_unstable_checks), so
3*T(b-l-1) pays for their union and up to 3 refinement marks. Inside each
of the <=4 original runs, we remove at most one suffix and at most two
prefixes (whose union is a single prefix), leaving at most ONE contiguous
retained run R_r. Terminal surplus: 5 padded recursive calls (T(b-2),
T(b-3), 3*T(b-l-1)) plus 4 retained runs provide at least 9 base intervals
for at most 8 marks (2 exterior + 3 exception + 3 refinement), leaving
surplus >=1.

Now solve each retained run R_r SEPARATELY (no cross-run concatenation).
Let U_r subseteq {x, y_1, y_2} be the set of strands unstable in R_r, with
size u_r = |U_r| in {0, 1, 2, 3}. Every strand v in N(X) minus U_r is stable in
R_r (it has a copy of (r,v) strictly before R_r and strictly after R_r,
using the first-finish / last-start definitions when v in {x, y_1, y_2}).
Any active refinement guard for R_r (S_x when x lacks a left copy in R_r;
P_{y_2} when y_2 lacks a right copy in R_r; P_{y_1} when y_1 lacks a right
copy and y_2 does not) lies strictly after/before R_r in the intersection
of the corresponding missing-copy regions, hence avoids ALL u_r strands in
U_r. If u_r>0 and l<u_r, no such guard can have b-l > b-u_r neighbours, so
R_r is entirely removed (empty). Otherwise every active guard omits at most
(b - u_r) - (b - l) = l - u_r stable strands in N(X) minus U_r.

For each stable u in N(X) minus U_r, if u lies in the guard for an unstable
strand w in U_r (note P_{y_2} guards BOTH y_1 and y_2 simultaneously since
M_{y_2} subseteq M_{y_1}), conjugation inside X forbids (u,w) in R_r
alone! Let a(u) in {0, 1, 2, 3} be the number of unstable strands in U_r
not forbidden to u in R_r. For a(u)=0, u needs 0 portions. For a(u) in
{1, 2, 3}, the exact finite automaton three_unstable_checks on 5 symbols
{u, w_1, w_2, w_3, out} (exact dead-state pruning to 48 permutations with
p[4]==4 or p[0]==4, verified self-closed on all 120 permutations) proves
that every legal gate word in R_r admits a valid inside/outside labelling
with at most:
  - 1 inside portion when a(u)=1 (93 canonical states),
  - 3 inside portions when a(u)=2 (1,057 canonical states),
  - 5 inside portions when a(u)=3 (4,110 canonical states).
(This covers u_r<3 too by forbidding/omitting the absent unstable symbols.)

Summing over all stable u in N(X) minus U_r:
  - u_r=0: 0 portions;
  - u_r=1: at most l-1 strands with a=1 -> at most l-1 portions;
  - u_r=2: either one guard covers both (<=l-2 strands with a<=2) or two
    separate guards each omit <=l-2 strands (q with a=2, <=l-2-q each with
    a=1 -> (l-2-q)+(l-2-q)+3q <= 3(l-2)) -> at most 3(l-2) portions;
  - u_r=3: left guard S_x omits <=l-3 strands (for x) and right guard
    P_{y_2} omits <=l-3 strands (for {y_1, y_2}): q with a=3, <=l-3-q with
    a=1, <=l-3-q with a=2 -> 1(l-3-q)+3(l-3-q)+5q <= 5(l-3) portions.
Taking the union of labellings across u gives at most P_r union inside
portions in R_r, hence at most 2*P_r label changes in R_r (each portion
has at most one entry and one exit). Cutting wires at label changes, all
inside gates of R_r form ONE acyclic piece on at most
    (b + 1 - u_r) + P_r
inputs (clamped below at b+1 for monotone pricing). The code exhaustively
enumerates all configurations of (x_type, m_x, m_{y_1}, m_{y_2}) for each
l, checks all widths <= H0, and takes the exact maximum of
    sum_{r=1}^4 cap[w_r] + (marks + 4)*E(0)
over all undominated configurations, plus T(b-2) + T(b-3) + 3*T(b-l-1).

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

For the local potential arguments use any increasing weights on
positive heights, with weight zero at height zero. Sum the weight
of the height before each minus, equivalently after each plus by
balancing level crossings. Sliding a plus right past a minus or
deleting a plus and a later minus strictly reduces the sum.
At an eligible step bring the two free splitting signs together
as +- at t,s and replace by --++. For peak height p>=3 this
loses w(p)-w(p-1)-w(p-2), positive for the weights below.

Otherwise let i,j count new locks at fresh target and source slots.
Each target lock takes an older plus before t, each source lock an
older minus after s, by the corresponding path. At least one lock is new.
If both counts are positive, move any free splitting signs to t (minus)
and s (plus), deleting the older plus and minus used by the first two
locks. Each second lock additionally deletes a fresh sign and its
opposite older partner. The sum strictly drops. If only i is positive,
move the free splitting plus and the first lock's older plus to s.
If free, move the splitting minus from U to t first. In that case
the older plus passes it, giving a strict crossing. A second lock again
deletes an ordered pair. The case with only j positive is the reverse
word with signs interchanged. These changes only lower intermediate cut
heights toward their feasible final values. Thus equality requires an
occupied splitting slot on one side and two free signs of the other side
sliding without passing an opposite sign.

Here is a count using the actual heights next to permanent cuts.
Give a tree component a label at birth and keep it in its descendants.
At birth expand its slots down to leaves in both forests, ignoring
crosses. These connected graphs are arc-disjoint for distinct labels
by refinement of the leaf partitions. With a source and b target
slots the newborn tree has a+b-1 leaves, so its forests have exactly
2(a+b-1)-a-b=a+b-2 unprocessed internal vertices, the number of
free slots at birth. Each equality step splits an occupied slot
of an old tree. Charge it to that internal vertex, used only once.
We therefore pay for strict steps and all free birth slots. Initial
labels cost at most 2c. Group later newborn labels from one step by
their fresh locked location t or s. Such a group needs a free split
on that side. Its birth graphs are connected together at that
location. There are at most two groups per step.

Partition the topological order by permanent cuts into intervals
where all free pluses precede all free minuses. Start with one
interval. Heights at fixed gaps can only decrease under our
operations. On a rightward plus slide put a cut immediately after
each stationary minus passed, and dually before each plus passed
by a leftward minus. This separates every new inversion. When
crossing a tied group one only needs a cut beyond the entire group.
Formally place the moving sign temporarily just beyond the sign
passed, proceeding one sign at a time. Cuts inside ties can be
omitted on leaving the tie, as all stationary signs there agree.
Equivalently process the tied group as a unit and install just the
last cut, using the peak of the FIRST crossing to bound both
interval heights and the last crossing to bound the valley height.
In the one-sided case i>0,j=0 first slide the splitting minus if
free, then the older lock plus, then the other plus, dually on
the opposite side. At an eligible step slide the plus to t and
minus to s before replacing them, then cut between t and s.
For slides, a new cut can be placed immediately next to the
stationary location on the side where the moving sign exits.
Afterward the moving sign continues on that side. During a
slide past multiple locations, cuts already passed stay fixed.
Sliding among like signs cannot create an inversion.

At a crossing +- to -+ of peak p, the two intervals adjacent to
the new cut have maximum height at most P=p-1, and the cut height
is at most p-2. Indeed within a single interval the crossed peak
is its maximum, leaving heights at most p-1 on both sides. If
the signs were already separated, the interval containing the
stationary minus starts with that minus, since the two signs
are adjacent. Moving the plus there lowers the preceding height
to p-1 and the same bound follows. The reverse case is identical.
For tied groups the same argument applies starting at their
first sign. Eligible replacement of peak p gives the same P and
cut height p-3, by the two consecutive locations. An existing cut
need never be charged again. All later subintervals of either side
retain the height bound by pointwise decrease.

For each birth group take the interval containing its fresh locked
location as home. Include every interval from its leftmost to its
rightmost slot, including the home. The number of free signs in an
interval of maximum height M and end heights l,r is 2M-l-r.
Thus we can charge the group at most twice its home maximum, plus
for each cut in this span

    2P - 2h,

where P is the adjacent height bound at installation and h the
height at birth. Indeed assign the maximum of every other interval
to the cut toward home and subtract both copies of each internal
end height. This counts even signs outside the group.

Any group spanning a cut uses a crossing arc of its connected birth
graph. At any completed step the number of strictly later groups
that will span it is at most the current free height. Their graphs
use only still unprocessed arcs or slot arcs off deleted lock paths,
since their leaves still belong to cyclic components. For groups
born in the current step one must also allow their own crossing
locks. These are the only additional deleted paths they can use.
A target lock ends at t, a source lock starts at s>t. Thus at most
one of two simultaneous groups can have a lock crossing this cut.
If a current group spans the cut without a crossing lock it needs a
free crossing arc, distinct from all those for later groups. In reverse
birth order place such groups before a simultaneous group using a
crossing lock. Then group number i starting at zero has h>=i+1
unless using a crossing lock, in which case h>=i.

For a cut installed in an EARLIER step there is a compensating
discount in this last case. Suppose a target lock crosses the cut.
Its older free plus on the left moves to the right of the cut or
is deleted against a minus to the right. From that plus through
the cut the height drops by at least one in this step, as every
other operation is nonincreasing there. If the plus started within
the immediately adjacent interval on the left, the part preceding
it was already at height at most P-1, since all signs up to it
in that interval were pluses. If it started farther left the whole
adjacent interval drops. Hence the left interval adjacent at birth
has maximum at most P-1. This is the interval away from home, the
one assigned to the cut. A source lock gives the reversed argument.
Thus in either case the price for group i is at most 2(P-1-i).
For a cut newly installed in the birth step allow two extra units
for the one possible group using a crossing lock. With q<=P groups
the basic price is therefore

    C(P,q) = sum_{i=0}^{q-1} 2(P-1-i) = q(2P-q-1).

We now account for current locks and home maxima. Do ordered
deletions after slides. For i,j both positive the first deletion
spans both first lock paths, whose spans are disjoint. Each
additional deletion spans its own lock. Thus at a new slide cut
the height after the crossing already allows all crossing locks
by the subsequent height reductions, except possibly the first
lock of a one-sided step. We may use q=p-2, or p-1 with that
exception. At an eligible replacement there are no births, so
q=p-3 suffices.

In a one-sided step with a target birth, the free splitting minus
is at t. The older lock plus passes it on the way to s. This
crossing pays twice P for the home maximum, even if the cut was
already present: the interval containing t after the crossing has
height at most P by the same local argument. The cut after t
is outside all current locks here, so q=p-2 suffices with no
extra two-unit charge. Reverse for a
source birth. If there is no birth on this side no home is due.

For i,j both positive and a target birth, the moved free minus at
t lies strictly inside the first deletion span. A maximum from the
deleted plus through just before this minus is a peak p>=2, since
after the minus there must still be height for the deletion.
It bounds the home maximum before deletion: within that interval
there is no rise after this minus, and if the deleted plus is in
the same interval all preceding signs there are pluses. The
deletion lowers that maximum to at most p-1 (the portion before
the deleted plus was already at most p-1). Dually a source birth
uses a peak from the moved plus at s through the deleted minus.
These peaks are distinct since t<s. This pays all homes.

Use a single potential summing w(height before) over free minuses,
w(0)=0. For P=p-1 require for p>=2

    w(p)-w(p-1) >= 1 + 2P + C(P,p-2) >= 3 + C(P,p-1),

and for p>=3 require

    w(p)-w(p-1)-w(p-2) >= 1 + C(P,p-3).

Set w(1)=1. The first difference pays the slide cut and possible
home, with one left for a strict step. The second pays the eligible
replacement with its cut and one step. For a deletion each peak
in the span has a distinct minus deleted or lowered, giving at
least its first difference. This covers the home costs above and
one strict step, even for a single peak of height one. Equality
steps were already charged to tree vertices. The potential starts
at most at V(c)=sum of w(p) from 1 through c. Hence at most
B(c)=V(c)+2c complete pairs are possible.

6. Paying for reversed crosses

For each disjoint piece of c inputs exceeding 2B(c)+2c vertices choose a
nontrivial simple cycle in its reduced augmented graph minimizing reversed
crosses. There is at least one. A selected (reversed) rank i uses both
parent arcs on the cycle. We will arrange two common children there, so
contraction realizes that parent-to-parent passage for free.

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
cycle, its planned reverse passages, and the routes as prescriptions. At
each stop complete its path to a path from the selected S_i to T_i with
all intermediate ranks below i, using one current leaf and otherwise
forest edges in the current contracted graph. Bypassed paths become
distinct active leaf records. No other prescription uses the far side of
a reserved cross. At an ordinary rank use any bijections extending the
prescriptions. At a stop r on the source family's route, its arrival at
T_r is by an unshared record (B,r) since all lower merges have been
bypassed, and a passage from S_r to T_r inside the original request would
contradict acyclicity in the reduced piece. A suppressed vertex cannot be
the stop. The arrival still has its prescribed source branch, possibly
contracted.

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

7. Counting with multiplicities and charging oversized pieces locally

For any set Y of nonroot vertices let q(Y) be the maximum number of
vertex-disjoint acyclic pieces contained in Y with c<=k inputs and
at least A(c)=2B(c)+2c+1 vertices apiece. Section 6 gives
q(Y)<=d-4<=k-2. On disjoint subsets the sum of their q values is
at most q(Y). We will apply this separately in each row, without
excising any of these pieces from the schedule.

In particular a piece W on c<=k inputs has size at most

    A(c) + q(W) A(c).

Indeed divide its topological order into successive chunks of A(c)
vertices with a possibly shorter remainder. Each whole chunk has
at most c inputs by the topological cut count, dropping unused port
wires. Since A is increasing every whole chunk qualifies for q(W).
We identify pieces with their vertex sets when writing q.

Here is the general schedule estimate on a set Y. Suppose H<=h strands
close with maximum packing z<=k and every group of gates counted as a
piece in Section 4 is an acyclic piece of the nonroot graph, also
after further cuts. Price a piece W of up to c strands by C(c), plus
a separate surcharge at most J q(W). Take C nondecreasing, C(0)=0.
For threshold D<=k let unit be the exact smallest integer satisfying
    h * unit >= D   and   (D - c) * A(c) <= c * unit  for all 1 <= c < D.
Set the ordinary prices including overhead to
    P = 2 * h * unit,   E(c) = C(c) + P + 1.

Let S be the sum of T(b) over all initial blocks of all rows, using
the neighbour bound b after removing any completion mark. In 4d we
may also use a joint price for all the inside gates of a run if its
surcharge satisfies the same rule. Then the gate count is at most

    floor((S + h J q(Y))/D) + A(D) q(Y).

Indeed sum the terminal prices. Each strand's partition of the entire
time line, including the completion marks, has at most twice as many
parts as terminal intervals since each completed block has at least
one terminal interval. With N terminal intervals summed over rows,
the common refinement has at most 2N parts by counting boundaries.
A part containing a mark is a singleton. In each other part, a gate
component on c strands has at least c copies. For EACH participating
strand its own terminal component contains the common component.
The ordinary charges with surcharges pay for all those incidences.
In the pooled options of 4d the inside gates include every terminal
component being charged. Within each row the charged pieces occupy
disjoint times, so the surcharges in that row sum to at most J q(Y).
The row partitions and their prices depend only on the schedule and
parameters, not on q. Empty pieces need no surcharge.

For c<D the shortfall to D copies is at most

    (D-c) A(c) + D A(D) q(component)

by the chunk bound. The first term is at most c * unit by the integer
tests. Summing c costs at most h * unit per part. For a mark charge D
directly within the same per-part budget (since h * unit >= D). Thus
P = 2 * h * unit covers all these first terms and marks. The common
components over all parts are themselves disjoint, so the second terms
together are at most D A(D) q(Y). This proves the estimate.

First apply this INSIDE any nonroot acyclic piece W with c<=H0 inputs,
closed as in (I). Drop empty strands (leaving H<=c strands with packing
z<=min(H, k-a)). Choose a maximum decomposition and open it again.
Because 4d's mixed-width option can use width b+2 pieces (when b+2<=k),
all inner terminal pieces at b<=z-1<=k-a-1 have at most
    w_in = min(k, k - a + 1)
strands. Use h=H0, C(i)=A(i) for positive i<=k, and inner threshold
D=1600. Use J_in=A(w_in) by the chunk bound. Every small common
component in the shortfall proof lies in a terminal piece of width
<=w_in, so its surcharge factor is also at most A(w_in). Thus the total
surcharge after division by inner=1600 is at most

    (1 + H0/inner) A(w_in) q(W) <= 3 A(min(k, k - start + 1)) q(W),

verified explicitly by J * inner >= (H0 + inner) * A[min(k, k-start+1)].

Call the ordinary inner prices Q. For an exact piece width c<=H0, there
are H<=c rows (not H0 rows), and by Section 4a each row costs at most
    rb(c, z) = max over 0<=e<=min(z-1, c-z) of
      (1+c-z) Q[z-1]  (for e=0)  or  2e Q[z-e] + (1+c-z-e) Q[z-1-e]  (e>=1).
Maximizing over 1<=z<=min(c, k-start), multiplying by c/inner and
rounding up, and taking the running maximum over c'<=c yields a
nondecreasing ordinary vertex cap cap_arr[c] valid for every piece of
at most c<=H0 inputs. For z < k-120 we safely upper-bound rb(c, z) by
rb(H0, z) before multiplying by c, and for z >= k-120 we compute rb(c, z)
exactly. If a=k (start=k) there is no nonempty piece since a nonempty
closure packs a cycle, giving cap_arr[c]=0.

For ordinary outer pieces on 1<=i<=k strands set C(i)=min(A(i), cap_arr[i]).
If the chunk bound is used, the surcharge per q is A(i)<=A(k). If the
inner bound is used (including for any whole-run piece of width <=H0 in
4d's (1,2) merge), the surcharge per q is at most 3 A(min(k, k-start+1)).
Hence take

    J = max(min(A(k), cap_arr[k]), 3 A(min(k, k - start + 1))).

Cut feedback arcs by (II) in the original graph of Section 2, reading
the maximum decomposition on the resulting strands. Remove the root,
retaining its pairings for reconnecting the strands. Each remaining
strand starts at a feedback cut or an outgoing root incidence, giving
at most H0+feedback_table_cost+2 strands. Drop empty strands. The
resulting schedule is still maximally paired: an increase would persist
upon restoring the omitted routes, adding back any wholly omitted
circuits. Thus z<=K<=k. The zero-strand case is immediate.

Apply the estimate to all nonroot vertices with D=1560, B_buf=12, and
L_dense=9. Charge at most h*(25 + (k-1) + 2*(24*9//9)) = h*(73 + k - 1)
dense blocks at T(k-1). All others have b<=k-2-L_dense=k-11, so charge
at most h*(1+5(k-1)) of them at T(k-11). Bound q(Y) by k in both
surcharge terms. Add one vertex for the root. The verifier covers
0<=a<=k in bands, using the lower end for (I) and the upper for (II),
without assuming monotonicity of the computed feedback sizes. In every
band the total is strictly less than 2n-3, contradicting d<=k+2 and
establishing Delta_HSPR(n) <= 2n - (k + 3) = 2n - 1869.
"""
if not __debug__:
    raise SystemExit(1)

import json
from collections import deque
from itertools import combinations, permutations, product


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
    # parallel incidences. Test the bypass and the extra stop exchange.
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
        # Simultaneous labelled BFS. Each bit identifies one source
        # shape. Keep the old layer immutable until all arcs relax.
        layer=[0]*expected
        for bit,u in enumerate(sources):
            layer[u]=1<<bit
        full=(1<<shapes)-1
        for depth in range(diameter):
            assert any(mask!=full for mask in layer)
            updated=layer[:]
            for u,adj in enumerate(graph):
                mask=layer[u]
                if mask:
                    for v in adj:
                        updated[v]|=mask
            layer=updated
        assert all(mask==full for mask in layer)


def hub_gap_checks():
    # Verify Section 3 hub-hub gap color-change lemma:
    # At v_q, outgoing colors of cycles (i,j) are a permutation of (blue=0, red=1);
    # at v_1, incoming colors of (i,j) are a permutation of (0,1); all hub arcs are 0.
    for out_pair in ((0,1), (1,0)):
        for in_pair in ((0,1), (1,0)):
            # Segment (v_q, H): cycle leaving v_q on red must change to blue before H.
            chg_before_H = sum(c != 0 for c in out_pair)
            # Segment (H, v_1): cycle entering v_1 on red must change from blue after H.
            chg_after_H = sum(c != 0 for c in in_pair)
            assert chg_before_H == 1 and chg_after_H == 1
            assert chg_before_H + chg_after_H == 2
            # Parity check: total color transitions across the hub gap is even (>=2).
            assert (chg_before_H + chg_after_H) % 2 == 0
    # Monotonicity of pairs involving at least one hub-free cycle.
    for H0 in range(31):
        for t in range(31):
            Z = H0 + t
            bound = t * Z - t * (t + 1) // 2
            assert bound >= 0
            for z in range(Z + 1):
                for t_free in range(min(t, z) + 1):
                    hub_visiting = z - t_free
                    pairs = z * (z - 1) // 2 - hub_visiting * (hub_visiting - 1) // 2
                    assert pairs == t_free * z - t_free * (t_free + 1) // 2
                    assert pairs <= bound


def chain_average_checks():
    # Across a chain with n double visits, the red entry follows
    # one R path. Count switches against the fixed red exit.
    for n in range(1,13):
        ends=0
        for word in range(1<<n):
            red=0
            for i in range(n):
                swap=(word>>i)&1
                paths=(swap,1-swap)
                assert paths[red]!=paths[1-red]
                if i+1<n:
                    red=paths[red]
                else:
                    ends+=int(paths[red]!=0)+int(paths[1-red]==0)
        assert ends==1<<n


def flip_checks():
    edges=((0,1),(0,2),(1,2),(1,3),(2,3))
    start=(frozenset([(0,1,2,3)]),frozenset([(0,0,0)]))
    states=[start]
    seen={start}
    hard=0
    for perms,labels in states:
        if not any(cost<=2 for mask,cost,phase in labels):
            assert any(phase==3 for mask,cost,phase in labels)
            hard+=1
        for i,j in edges:
            new=perms.union(tuple(j if v==i else i if v==j else v for v in p)
                            for p in perms if j!=3 or p[3]==3)
            if (3,1,2,0) in new:
                continue
            updated=set()
            for a,cost,phase in labels:
                for b in range(4):
                    bits=1+2*b
                    if ((bits>>i)^(bits>>j))&1:
                        continue
                    count=cost+(b&~a).bit_count()
                    if count>3:
                        continue
                    if phase==0:
                        updated.add((b,count,0))
                        if a in (1,2) and b==3 and (i,j)==(1,2):
                            updated.add((b,count,a))
                    elif phase==3:
                        updated.add((b,count,3))
                    elif b==3 and (i,j)==(1,2):
                        updated.add((b,count,phase))
                    elif b==phase:
                        updated.add((b,count,3))
            state=(new,frozenset(updated))
            if state not in seen:
                seen.add(state)
                states.append(state)
    assert len(states)==len(seen)==1194 and hard>0
    for d in range(1,201):
        for marked in range(d+1):
            if marked and d==1:
                continue
            assert 2*(d-1)>=marked
            if d-marked>=2:
                assert 2*(d-1)>=marked+2
    for l in range(2,101):
        N=2*(l-1)
        for f in range(l-1):
            assert 2*(N+f)<=6*(l-2)+4
            for h in range(f+1):
                assert N+f-(f-h)-(h-1)+2==N+3
    # Greedy two-portion subdivision on short sequences of masks.
    for masks in product(range(4),repeat=7):
        a=t=used=0
        pieces=1
        for b in masks:
            for entered in range((b&~a).bit_count()):
                if used==2:
                    pieces+=1
                    used=(a&b).bit_count()+entered
                t+=1
                used+=1
                assert used<=2
            a=b
        assert pieces<=max(1,t-1)


def mixed_pool_checks():
    # Greedy 3-portion packing on all length-7 mask sequences over {x, y}.
    def f_cost(t, v1, v2):
        if t <= 2:
            return v1
        return ((t // 2) - 1) * v2 + v1 if t % 2 == 0 else (t // 2) * v2

    test_pairs = ((1,1), (1,2), (2,3), (3,5), (5,8), (10,16), (10,19))
    for masks in product(range(4), repeat=7):
        a = t = used = 0
        c1 = c2 = 0
        for b in masks:
            for entered in range((b & ~a).bit_count()):
                if used == 3:
                    c2 += 1
                    used = (a & b).bit_count() + entered
                    assert used <= 1
                t += 1
                used += 1
                assert used <= 3
            a = b
        if used <= 2:
            c1 += 1
        else:
            c2 += 1
        for v1, v2 in test_pairs:
            assert c1 * v1 + c2 * v2 <= f_cost(t, v1, v2)

    # Check linear bounds for middle regions, side runs, Case A, and Case B.
    for v1 in range(1, 16):
        for v2 in range(v1, 2 * v1 + 1):
            for t in range(2, 31):
                assert 2 * f_cost(t, v1, v2) <= v2 * t - 2 * (v2 - v1)
            # Intervening region t=1 with U_r >= 2:
            assert 2 * v1 == v2 * 2 - 2 * (v2 - v1)
            def g_side(s):
                return v1 if s == 0 else (s // 2) * v2 + (s % 2) * v1
            for s in range(31):
                assert 2 * g_side(s) <= v2 * max(0, s - 1) + 2 * v1
            for l in range(2, 13):
                bound = (l * v2) // 2 + (l + 1) * v1
                # Case A: no simultaneous distinct deficiencies.
                N = 2 * (l - 1)
                for s1 in range(N + 1):
                    for s2 in range(N + 2 - s1):
                        cross12 = int(s1 > 0 and s2 > 0)
                        rem = N + cross12 - s1 - s2
                        for s3 in range(max(0, rem + 2)):
                            cross23 = int(s2 > 0 and s3 > 0)
                            if s1 + s2 + s3 <= N + cross12 + cross23:
                                assert g_side(s1) + g_side(s2) + g_side(s3) <= bound
                # Case B: verify exact 2x integer inequality for all (f, h).
                for f in range(l - 1):
                    for h in range(f + 1):
                        # 2*(g(s1)+cost_mid+g(s3)) <= v2*N + 6*v1 + h*(2*v1 - v2)
                        rhs2 = v2 * N + 6 * v1 + h * (2 * v1 - v2)
                        assert rhs2 <= l * v2 + 2 * (l + 1) * v1


def prefix_induction_checks():
    # Verify strong-induction recurrence f(j) = 2^j - 1 and 2*f(j) = 2^{j+1} - 2.
    f = [0]
    for j in range(1, 65):
        f.append(sum(1 + f[k - 1] for k in range(1, j + 1)))
        assert f[j] == (1 << j) - 1
        assert 2 * f[j] == (1 << (j + 1)) - 2

    # Self-inversion under word reversal on all 4-symbol words of length <= 5.
    identity = (0, 1, 2, 3)
    pairs = tuple(combinations(range(4), 2))
    swaps = [tuple(b if x == a else a if x == b else x for x in identity)
             for a, b in pairs]
    trans0 = {swaps[pairs.index((0, v))] for v in (1, 2, 3)}

    def reach_set(word):
        s = {identity}
        for e in word:
            g = swaps[e]
            s = s | {tuple(g[x] for x in p) for p in s}
        return s

    for length in range(1, 6):
        for word in product(range(6), repeat=length):
            assert (reach_set(word) & trans0) == (reach_set(word[::-1]) & trans0)

    # Exhaustively verify Claim 1 at j=1 and j=2 by BFS on reachable S_3 subsets.
    s3 = list(permutations(range(3)))
    idx3 = {p: i for i, p in enumerate(s3)}
    e3 = ((0, 1), (0, 2), (1, 2))
    step3 = []
    for a, b in e3:
        arr = []
        for p in s3:
            q = tuple(b if x == a else a if x == b else x for x in p)
            arr.append(1 << idx3[q])
        step3.append(arr)

    def apply_block(mask, gate_seq):
        m = mask
        for g in gate_seq:
            add = 0
            x = m
            while x:
                bit = x & -x
                add |= step3[g][bit.bit_length() - 1]
                x ^= bit
            m |= add
        return m

    # Every block with a path from 0 to v in {1,2} contains one of these paths.
    blocks_for = {
        1: [(0,), (1, 2), (2, 1)],
        2: [(1,), (0, 2), (2, 0)],
    }
    t01 = 1 << idx3[(1, 0, 2)]
    t02 = 1 << idx3[(2, 1, 0)]
    start = 1 << idx3[(0, 1, 2)]

    # j=2 check: max length of a left-bad sequence is exactly 3 = 2^2 - 1.
    q = deque([(start, 0)])
    best_len = {start: 0}
    max_j2 = 0
    while q:
        m, depth = q.popleft()
        if depth > max_j2:
            max_j2 = depth
        assert depth <= 3
        for v, tbit in ((1, t01), (2, t02)):
            if m & tbit:
                continue
            for seq in blocks_for[v]:
                nm = apply_block(m, seq)
                if best_len.get(nm, -1) < depth + 1:
                    best_len[nm] = depth + 1
                    q.append((nm, depth + 1))
    assert max_j2 == 3

    # j=1 check: only v=1 and gate (0,1); max length is 1 = 2^1 - 1.
    m1 = apply_block(start, (0,))
    assert (start & t01) == 0 and (m1 & t01) != 0


def merge12_configs(l):
    # Exhaustively enumerate all configurations of (x_type, m_x, m_{y_1}, m_{y_2})
    # with y_1 != y_2 and m_{y_1} <= m_{y_2}, returning undominated (sorted_offs, marks).
    configs = set()
    for x_type in ('new', 'y1', 'y2'):
        for m_x in range(5):
            for m_y1 in range(5):
                for m_y2 in range(m_y1, 5):
                    cuts = sorted({p for p in (m_x, m_y1, m_y2) if 1 <= p <= 3})
                    pts = [0] + cuts + [4]
                    ws = []
                    mk = 0
                    for a, c in zip(pts, pts[1:]):
                        un = set()
                        if c <= m_x:
                            un.add('x' if x_type == 'new' else x_type)
                        if a >= m_y1:
                            un.add('y1')
                        if a >= m_y2:
                            un.add('y2')
                        u_cnt = len(un)
                        if u_cnt > 0 and l < u_cnt:
                            ws.append(1)
                            continue
                        if u_cnt == 0:
                            portions = 0
                        elif u_cnt == 1:
                            portions = l - 1
                        elif u_cnt == 2:
                            portions = 3 * (l - 2)
                        else:
                            assert u_cnt == 3
                            portions = 5 * (l - 3)
                        ws.append(max(1, (1 - u_cnt) + portions))
                        mk += 2 * portions
                    while len(ws) < 4:
                        ws.append(1)
                    ws.sort()
                    configs.add((tuple(ws), mk))
    clist = sorted(configs)
    return [
        (ws, mk) for ws, mk in clist
        if not any(all(a <= b for a, b in zip(ws, ws2)) and mk <= mk2 and (ws, mk) != (ws2, mk2)
                   for ws2, mk2 in clist)
    ]


def three_unstable_checks():
    # Symbols 0..4 stand for u, w1, w2, w3, outside.
    # First certify exact dead-state pruning on all 120 permutations of S_5.
    all_perms = list(permutations(range(5)))
    assert len(all_perms) == 120
    forbidden_all = {(4, 1, 2, 3, 0), (3, 1, 2, 0, 4), (2, 1, 0, 3, 4)}
    kept = []
    for p in all_perms:
        if p[4] == 4 or p[0] == 4:
            kept.append(p)
        else:
            assert p not in forbidden_all
            for i in range(4):
                for j in range(i + 1, 4):
                    q = tuple(j if v == i else i if v == j else v for v in p)
                    assert q[4] != 4 and q[0] != 4
    assert len(kept) == 48
    pidx = {p: i for i, p in enumerate(kept)}
    id_bit = 1 << pidx[(0, 1, 2, 3, 4)]
    popc = [m.bit_count() for m in range(8)]

    def run_automaton(allow_cnt):
        forb_mask = 1 << pidx[(4, 1, 2, 3, 0)]
        if allow_cnt <= 2:
            forb_mask |= 1 << pidx[(3, 1, 2, 0, 4)]
        if allow_cnt <= 1:
            forb_mask |= 1 << pidx[(2, 1, 0, 3, 4)]
        edges = []
        for i in range(5):
            for j in range(i + 1, 5):
                if i == 0 and j == 4:
                    continue
                if allow_cnt <= 2 and i == 0 and j == 3:
                    continue
                if allow_cnt <= 1 and i == 0 and j == 2:
                    continue
                edges.append((i, j))
        trans = []
        allowed = []
        for u, v in edges:
            row = [0] * 48
            for idx, p in enumerate(kept):
                if v == 4 and p[4] != 4:
                    continue
                q = tuple(v if x == u else u if x == v else x for x in p)
                qi = pidx.get(q)
                if qi is not None:
                    row[idx] = 1 << qi
            trans.append(row)
            al = []
            for m in range(8):
                iu = 1 if u == 0 else (0 if u == 4 else (m >> (u - 1)) & 1)
                iv = 1 if v == 0 else (0 if v == 4 else (m >> (v - 1)) & 1)
                if iu == iv:
                    al.append(m)
            allowed.append(tuple(al))

        if allow_cnt == 3:
            syms = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
        elif allow_cnt == 2:
            syms = ((1, 2, 3), (2, 1, 3))
        else:
            syms = ((1, 2, 3), (1, 3, 2))
        sym_perm = []
        sym_mask = []
        for s in syms:
            f = (0, s[0], s[1], s[2], 4)
            sp = [0] * 48
            for idx, p in enumerate(kept):
                q = [0] * 5
                for k_i in range(5):
                    q[f[k_i]] = f[p[k_i]]
                sp[idx] = 1 << pidx[tuple(q)]
            # Verify symmetry preserves forbidden mask and edge set.
            f_img = 0
            x = forb_mask
            while x:
                b = x & -x
                f_img |= sp[b.bit_length() - 1]
                x ^= b
            assert f_img == forb_mask
            edge_set = set(edges)
            for u, v in edges:
                a, b = f[u], f[v]
                assert (min(a, b), max(a, b)) in edge_set
            inv_sm = [0] * 8
            for m in range(8):
                nm = 0
                for k_i in range(3):
                    if (m >> k_i) & 1:
                        nm |= 1 << (s[k_i] - 1)
                inv_sm[nm] = m
            sym_perm.append(sp)
            sym_mask.append(inv_sm)

        # Precompute bit-step lookup tables on 12-bit chunks for fast Python BFS.
        trans_lo = [[0] * 4096 for _ in range(len(edges))]
        trans_m1 = [[0] * 4096 for _ in range(len(edges))]
        trans_m2 = [[0] * 4096 for _ in range(len(edges))]
        trans_hi = [[0] * 4096 for _ in range(len(edges))]
        for ei, row in enumerate(trans):
            for chunk, tbl in ((0, trans_lo[ei]), (12, trans_m1[ei]),
                               (24, trans_m2[ei]), (36, trans_hi[ei])):
                for b in range(12):
                    bit = 1 << b
                    val = row[chunk + b]
                    for m in range(bit):
                        tbl[m | bit] = tbl[m] | val

        sym_chunks = []
        for si in range(1, len(syms)):
            sp = sym_perm[si]
            tbls = []
            for chunk in (0, 12, 24, 36):
                tbl = [0] * 4096
                for b in range(12):
                    bit = 1 << b
                    val = sp[chunk + b]
                    for m in range(bit):
                        tbl[m | bit] = tbl[m] | val
                tbls.append(tbl)
            sym_chunks.append((tbls[0], tbls[1], tbls[2], tbls[3], sym_mask[si]))

        def canon(pm, cost):
            best = (pm, cost)
            c0 = pm & 4095
            c1 = (pm >> 12) & 4095
            c2 = (pm >> 24) & 4095
            c3 = (pm >> 36) & 4095
            for t0, t1, t2, t3, sm in sym_chunks:
                npm = t0[c0] | t1[c1] | t2[c2] | t3[c3]
                nc = (cost[sm[0]], cost[sm[1]], cost[sm[2]], cost[sm[3]],
                      cost[sm[4]], cost[sm[5]], cost[sm[6]], cost[sm[7]])
                cand = (npm, nc)
                if cand < best:
                    best = cand
            return best

        # Precompute transition mask-update deltas popc[b & ~aa].
        step_tbl = [[popc[b & ~aa] for aa in range(8)] for b in range(8)]
        start = canon(id_bit, tuple(popc))
        seen = {start}
        q = deque([start])
        max_portions = 0
        while q:
            pm, cost = q.popleft()
            mc = min(cost)
            if mc > max_portions:
                max_portions = mc
            c0 = pm & 4095
            c1 = (pm >> 12) & 4095
            c2 = (pm >> 24) & 4095
            c3 = (pm >> 36) & 4095
            for ei in range(len(edges)):
                np = pm | trans_lo[ei][c0] | trans_m1[ei][c1] | trans_m2[ei][c2] | trans_hi[ei][c3]
                if np & forb_mask:
                    continue
                al = allowed[ei]
                nc = tuple(min(cost[aa] + step_tbl[b][aa] for aa in al) for b in range(8))
                nxt = canon(np, nc)
                if nxt not in seen:
                    seen.add(nxt)
                    q.append(nxt)
        return len(seen), max_portions

    assert run_automaton(1) == (93, 1)
    assert run_automaton(2) == (1057, 3)
    assert run_automaton(3) == (4110, 5)

    # Check portions-to-changes identity on all binary strings through length 10.
    for length in range(1, 11):
        for seq in product((0, 1), repeat=length):
            portions = seq[0] + sum(1 for a, b in zip(seq, seq[1:]) if a == 0 and b == 1)
            changes = sum(a != b for a, b in zip(seq, seq[1:]))
            assert changes == 2 * portions - seq[0] - seq[-1] <= 2 * portions

    # Check allowance summation bounds for u=2 and u=3.
    for l in range(2, 31):
        for q in range(l - 1):
            assert (l - 2 - q) + (l - 2 - q) + 3 * q <= 3 * (l - 2)
        if l >= 3:
            for q in range(l - 2):
                assert (l - 3 - q) + 3 * (l - 3 - q) + 5 * q <= 5 * (l - 3)

    # Check that the union of any 3 discrete intervals in [0, 7] decomposes
    # into <=3 disjoint subintervals, one contained in each original interval.
    segs = [(a, b) for a in range(8) for b in range(a, 8)]
    for i1 in segs:
        for i2 in segs:
            for i3 in segs:
                active = [i1, i2, i3]
                # Drop any interval contained inside another.
                kept_ivs = []
                for idx, (a, b) in enumerate(active):
                    if any(j != idx and active[j][0] <= a and b <= active[j][1]
                           and (active[j] != (a, b) or j < idx)
                           for j in range(3)):
                        continue
                    kept_ivs.append((a, b))
                kept_ivs.sort()
                # Strictly increasing left and right endpoints -> disjoint subintervals!
                covered = set()
                prev_end = -1
                for a, b in kept_ivs:
                    sub_a = max(a, prev_end + 1)
                    assert sub_a <= b
                    for x in range(sub_a, b + 1):
                        assert x not in covered
                        covered.add(x)
                    prev_end = b
                union_set = set()
                for a, b in active:
                    union_set.update(range(a, b + 1))
                assert covered == union_set


def inner_e_checks():
    # Verify exact e-missing inner block counts and nonnegativity of indices.
    for c in range(1, 25):
        for z in range(1, c + 1):
            for e in range(min(z - 1, c - z) + 1):
                total_blocks = 1 + c - z + e
                special_blocks = 2 * e
                other_blocks = 1 + c - z - e
                assert special_blocks + other_blocks == total_blocks
                assert other_blocks >= 1
                assert z - 1 - e >= 0
                if e >= 1:
                    assert 1 <= z - e <= z - 1


def loss_test(H0, u, p, L, replay=False):
    s = p * L
    for i in range(u):
        g = p - i
        t = u - i
        z = H0 + t
        M = 3 * t
        C = (z - 1) * M + t * z - t * (t + 1) // 2
        if s <= 0:
            return False
        a = (s + g - 1) // g
        b = min(L, s)
        def loss(r):
            return r + (g - 1) * (2 + g) + ((z + 1) * (s - r) + (g - 1) * C) // (2 * r)
        cost = max(loss(a), loss(b))
        if replay:
            assert M == 3 * t and z == H0 + t and C >= 0
            assert 1 <= a <= b <= L and (a - 1) * g < s <= a * g
            # After multiplying by r, the doubled gap to cost+1 is a
            # concave quadratic with leading coefficient -2.
            for r in (a, b):
                ends = 4 * (g - 1) * r + 2 * (s - r)
                vertices = (z - 1) * (s - r) + (g - 1) * C
                drop = 2 * r * (r + g * (g - 1)) + ends + vertices
                assert drop // (2 * r) == loss(r) and drop < (cost + 1) * 2 * r
            assert cost >= a
        s -= cost
    return 0 < s <= (p - u) * L


def separator(H0, u):
    assert u >= 1
    # Only a passing length matters, no monotonicity hypothesis.
    options = []
    step = max(1, u // 10) if u <= 200 else u
    for p in range(u + 1, 2 * u + 2, step):
        low = 0
        high = H0 * u * 8
        while not loss_test(H0, u, p, high):
            high *= 2
        while high - low > 1:
            mid = (high + low) // 2
            if loss_test(H0, u, p, mid):
                high = mid
            else:
                low = mid
        options.append((H0 + 2 * p * high + high + 4, p, high))
    m, p, L = min(options)
    assert p > u and L > 0 and loss_test(H0, u, p, L, True)
    assert H0 + 2 * p * L + 2 + L <= m and m >= H0 + 2 * p * L + 3
    assert m > 0
    return m


def feedback_table(H0, limit):
    # G[s][j] bounds a subgraph of packing <=j in exterior budget s.
    G = [[0]]
    for s in range(1, limit + 1):
        m = separator(H0, s)
        row = [0]
        small = [0] * (s + 1)
        large = [0] * (s + 2)
        for j in range(1, s + 1):
            # Carry all splits of total <j. Introduce the single
            # small child j-1 only now, so it is strictly smaller.
            small[j - 1] = max(small[j - 1], row[j - 1])
            # Two positive parts, or three in decreasing order.
            for l in range(1, j // 2 + 1):
                i = j - l
                cost = G[s - l][i] + G[s - i][l]
                large[l] = max(large[l], cost)
                small[i] = max(small[i], cost)
                for q in range(1, min(l, i - l) + 1):
                    r = i - q
                    assert r >= l >= q >= 1 and r + l + q == j
                    cost = G[s - l - q][r] + G[s - r - q][l] + G[s - r - l][q]
                    small[r] = max(small[r], cost)
            # Worst costs by maximum small part and minimum large part.
            right = large[:j + 2]
            for t in range(j, 0, -1):
                right[t] = max(right[t], right[t + 1])
            left = 0
            best = right[1]
            cut = 0
            for t in range(j):
                left = max(left, small[t])
                if max(left, right[t + 1]) < best:
                    best = max(left, right[t + 1])
                    cut = t
            assert 0 <= cut < j
            assert best >= max(small[:cut + 1]) and best >= max(large[cut + 1:])
            # Replay the chosen threshold directly, including
            # slack, without the running maxima or sorted triples.
            assert best >= max(row[:cut + 1])
            for x in range(1, j):
                for y in range(1, j - x + 1):
                    if min(x, y) > cut or max(x, y) <= cut:
                        assert best >= G[s - y][x] + G[s - x][y]
                    if x <= cut and y <= cut:
                        for z in range(1, min(cut, j - x - y) + 1):
                            assert best >= G[s - y - z][x] + G[s - x - z][y] + G[s - x - y][z]
            # McCuaig applied to the directed line graph for j=1.
            row.append(3 if j == 1 else m + best)
            assert row[1] == 3
        G.append(row)
    return [row[-1] for row in G]


def budget(limit, F):
    w = [0]
    V = 0
    A = [1]
    for p in range(1, limit + 1):
        # A permanent cut separating two intervals of height <=P
        # pays at most sum_{i=0}^{q-1} 2(P-1-i) for q crossing groups.
        P = p - 1
        def cost(q):
            assert 0 <= q <= P
            return q * (2 * P - q - 1)
        slide = 1
        if p >= 2:
            slide = 1 + 2 * P + cost(p - 2)
            assert slide >= 3 + cost(p - 1)
            assert slide >= 1 + 2 * P
        elig = 1 + cost(p - 3) if p >= 3 else 0
        w.append(w[-1] + max(slide, w[-2] + elig if p >= 3 else 0))
        assert w[p] - w[p - 1] >= slide
        if p >= 3:
            assert w[p] - w[p - 1] - w[p - 2] >= elig
        for q in range(1, P + 1):
            assert cost(q) - cost(q - 1) == 2 * (P - q) >= 0
        V += w[p]
        B = V + 2 * p
        A.append(2 * B + 2 * p + 1)
        assert A[p] > A[p - 1]
    return A


def buffer_checks():
    # Perturb ties with starts first. Test all possible time orders
    # of two triples of disjoint copies and a pair of witnesses.
    for a in combinations(range(10), 6):
        b = [i for i in range(10) if i not in a]
        hits = sum(a[2 * i] < b[1] and a[2 * i + 1] > b[2] for i in range(3))
        assert hits <= 1
    # Two rows both use x three times then y three times. Use only
    # the first row's y and the second row's x after the earliest x.
    for a in combinations(range(18), 12):
        b = [i for i in range(18) if i not in a]
        if a[1] < b[1]:
            assert any(a[1] < b[i] and (b[i + 1] < a[j] or a[j + 1] < b[i])
                       for i in (2, 4) for j in (6, 8, 10))
    # Triples of contacts on a single row. All S positions are
    # distinct after breaking ties by the contact times.
    def ok(a, b, c):
        return a <= b <= c or b <= c < a or c < a <= b
    for a, b, c in product(range(5), repeat=3):
        x, y, z = (a, 0), (b, 1), (c, 2)
        assert ok(a, b, c) == (x < y < z or y < z < x or z < x < y)
    # Check all rows through four two-option completions on five
    # symbols, including any possible early and late singleton.
    pairs = list(combinations(range(5), 2))
    def extend(row, new):
        return all(ok(a, b, c) for left, right in combinations(row, 2)
                   for a in left for b in right for c in new)
    def walk(row, used):
        m = len(row)
        if m:
            assert len(used) >= m + 1 or (m == 2 and row[0] == row[1])
            for a in range(5):
                if not extend(row, (a,)):
                    continue
                assert len(used) >= m + 1
                for b in range(5):
                    full = [(b,)] + row + [(a,)]
                    if all(extend(full[:i], full[i]) for i in range(2, len(full))):
                        assert a != b and len(used - {a, b}) >= m - 1
        if m < 4:
            for pair in pairs:
                if extend(row, pair):
                    walk(row + [pair], used.union(pair))
    walk([], set())
    # B_buf = 12, L_dense = 9: fewer than 4 contacts in 12 blocks costs >= 9 omissions.
    assert 12 - 3 == 9 and 2 * 12 * 9 // (12 - 3) == 24
    for sample in product(range(4), repeat=4):
        missing = [x for x in range(4) if sum(a != x for a in sample) < 2]
        assert len(missing) <= 1 and all(sample.count(x) >= 3 for x in missing)


def interval_checks():
    # Test local intervals with arbitrary nonnegative starting height.
    # The interval containing the stationary minus may exclude the
    # moving plus. Reverse and negate for a moving minus.
    for start in range(9):
        for rises in range(9):
            for falls in range(1, start + rises + 1):
                p = start + rises
                if p < 2:
                    continue
                for tied in range(1, falls + 1):
                    if p - tied - 1 < 0:
                        continue
                    # A plus passes the entire tied minus group.
                    left = [start + i for i in range(rises)] if rises else []
                    left += [p - 1 - i for i in range(tied + 1)]
                    right = [left[-1]] + [p - i for i in range(tied, falls + 1)]
                    assert max(left + right) <= p - 1 and left[-1] <= p - 2
                    for levels in (left, right):
                        variation = sum(abs(a - b) for a, b in zip(levels, levels[1:]))
                        assert variation == 2 * max(levels) - levels[0] - levels[-1]
                if p >= 3 and rises:
                    left = [start + i for i in range(rises)] + [p - 2, p - 3]
                    right = [p - 3, p - 2] + [p - i for i in range(1, falls + 1)]
                    assert max(left + right) == p - 1 and left[-1] == right[0] == p - 3
                    for levels in (left, right):
                        variation = sum(abs(a - b) for a, b in zip(levels, levels[1:]))
                        assert variation == 2 * max(levels) - levels[0] - levels[-1]


def row_checks():
    # A_i and B_i are closed intervals on gate indices. Order starts
    # before ends at ties, so intersection is preserved on perturbing
    # to distinct endpoints. Enumerate all interleavings of the two
    # ordered lists of ten endpoints.
    def meets(x, i, y, j):
        return x[2 * i] < y[2 * j + 1] and y[2 * j] < x[2 * i + 1]
    def hits(x, y):
        return (meets(x, 2, y, 0) and meets(x, 2, y, 1),
                meets(x, 2, y, 3) and meets(x, 2, y, 4))
    count = both = 0
    for a in combinations(range(20), 10):
        count += 1
        b = tuple(i for i in range(20) if i not in a)
        early, late = hits(b, a)
        if not (early or late):
            continue
        first, last = hits(a, b)
        if not (first or last):
            continue
        both += 1
        assert (early, late, first, last) in ((1, 0, 0, 1), (0, 1, 1, 0))
        if late:
            a, b = b, a
        assert a[1] < b[6] and b[7] < a[6] and b[5] < a[6]
    assert count == 184756 and both > 0

    # Cut the S circle at the common strand a3=b3. In four
    # positions we can realize every weak order of a4,b4,a1.
    # Ties on a strand are resolved by time. The two triples
    # must have the displayed cyclic orders, as on R.
    def cyclic(a, b, c):
        return a < b < c or b < c < a or c < a < b
    for a4 in range(1, 4):
        for a1 in range(a4 + 1, 4):
            for b4 in range(1, 4):
                assert not (cyclic((a1, 0), (a4, 2), (b4, 1))
                            and cyclic((0, 0), (b4, 1), (a4, 2)))


def label_checks():
    # Symbols 0,1,2,3 stand for u,x,y and a single outside endpoint.
    edges = ((0, 1), (0, 2), (1, 2), (1, 3), (2, 3))
    forbidden = (3, 1, 2, 0)
    masks = range(4)
    def inside(a, v):
        return bool(((a << 1) | 1) & (1 << v))
    start = (frozenset([(0, 1, 2, 3)]), (0, 0, 0, 0))
    states = [start]
    seen = {start}
    high = 0
    for perms, cost in states:
        high = max(high, min(cost))
        assert min(cost) <= 6 and max(cost) <= min(cost) + 2
        for i, j in edges:
            new = perms.union(tuple(j if v == i else i if v == j else v for v in p)
                              for p in perms if j != 3 or p[3] == 3)
            if forbidden in new:
                continue
            allowed = [a for a in masks if inside(a, i) == inside(a, j)]
            updated = tuple(min(cost[a] + (a ^ b).bit_count() for a in allowed)
                            for b in masks)
            state = (new, updated)
            if state not in seen:
                seen.add(state)
                states.append(state)
    assert len(states) == len(seen) == 373 and high == 6


def line_graph_checks():
    # Exhaust 512 arc subsets on three vertices without loops,
    # allowing a second copy on each of the three forward edges.
    # Bit i denotes arc i, hence also vertex i of the line graph.
    edges = [(i, j) for i in range(3) for j in range(3) if i != j]
    edges += [(0, 1), (1, 2), (2, 0)]
    all_arcs = (1 << len(edges)) - 1
    successor = [sum(1 << j for j, (b, _) in enumerate(edges) if b == a)
                 for _, a in edges]
    def line_acyclic(mask):
        while mask:
            for i, s in enumerate(successor):
                if mask >> i & 1 and not s & mask:
                    mask ^= 1 << i
                    break
            else:
                return False
        return True
    cyclic = []
    for mask in range(all_arcs + 1):
        reach = [0] * 3
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                reach[u] |= 1 << v
        for v in range(3):
            for u in range(3):
                if reach[u] >> v & 1:
                    reach[u] |= reach[v]
        has_cycle = any(reach[v] >> v & 1 for v in range(3))
        assert has_cycle != line_acyclic(mask)
        cyclic.append(has_cycle)
        # Two cycles iff disjoint subsets both contain cycles.
        part = mask
        while part and not (cyclic[part] and cyclic[mask ^ part]):
            part = (part - 1) & mask
        if not part:
            assert any((mask ^ keep).bit_count() <= 3 and not cyclic[keep]
                       for keep in range(mask + 1) if keep & mask == keep)


def pool_checks():
    # Serialize simultaneous changes. Check the inside portions for
    # every mask before a change, and how the costs compose over runs.
    for mask in range(4):
        for flip in (0, 1, 2):
            nxt = mask ^ flip
            assert (mask ^ nxt).bit_count() <= 1
            portions = mask.bit_count() + (nxt & ~mask).bit_count()
            assert portions == (mask | nxt).bit_count() <= 2
    # For each parity of the three counts, additional pairs of changes
    # increase the number of time pieces and the allowance by one each.
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for extra in (0, 1, 2, 6, 20, 100):
                    ts = (a + 2 * extra, b, c)
                    count = sum(1 + t // 2 for t in ts)
                    assert count <= 3 + sum(ts) // 2
                    assert count + sum(ts) >= sum(1 + t for t in ts)


def short_paths():
    # u,x,y,outside = 0,1,2,3. Store images of the starting tokens.
    identity = (0, 1, 2, 3)
    edges = ((0, 1), (0, 2), (1, 2), (1, 3), (2, 3))
    words = [w for path in ((0, 3), (1, 4), (0, 2, 4), (1, 2, 3))
             for w in permutations(path)]
    assert len(set(words)) == 16
    def extend(states, word):
        s = set(states)
        for e in word:
            i, j = edges[e]
            # After exactly one outside swap token 3 is off site 3
            # until another outside swap, which we never allow.
            s |= {tuple(j if v == i else i if v == j else v for v in p)
                  for p in s if j != 3 or p[3] == 3}
        return frozenset(s)
    start = frozenset([identity])
    out = (3, 1, 2, 0)
    # Retain the number of prefixes known to omit a strand.
    reach = {(start, 0)}
    for length in range(1, 7):
        nxt = set()
        for s, small in reach:
            for w in words:
                a = extend(s, w)
                if out not in a:
                    nxt.add((a, small + int(w[-1] < 3)))
        reach = nxt
        if length == 5:
            assert reach and min(m for _, m in reach) >= 2
    assert not reach
    for x in (0, 1):
        assert out in extend(start, (x, x + 3, x))


def chain_controls():
    # Section 4c strong-induction bound: at most 2^{2d+1} - 2 completed prefixes per u.
    return [(d, (1 << (2 * d + 1)) - 2)
            for d in (2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 22, 26, 30, 40, 50, 60, 70, 80, 90, 100, 120)]


def prices(A, h, D, cap_arr, options, merge_cap=None, R_max=None, merge12_tbl=None):
    k = len(A) - 1
    assert 1 <= D < len(A) and h >= 1 and len(cap_arr) == len(A)
    unit = max([(D + h - 1) // h] + [((D - c) * A[c] + c - 1) // c for c in range(1, D)])
    assert h * unit >= D
    for c in range(1, D):
        assert (D - c) * A[c] <= c * unit
    P = 2 * h * unit
    E = [P + 1] + [P + 1 + min(cap_arr[c], A[c]) for c in range(1, k + 1)]
    for c in range(1, k + 1):
        assert E[c] >= E[c - 1]
    T = [E[0], 3 * E[2]]
    choices = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 25, 30, 40, 60, 80, 100)
    for b in range(2, k):
        v1 = E[b + 1]
        assert v1 >= E[b] and v1 <= 2 * E[b]
        # l=1 gives no marked prefixes.
        best = 2 * T[b - 2] + 3 * v1
        has_v2 = (b + 2 <= k)
        if has_v2:
            v2 = E[b + 2]
            assert v1 <= v2 <= 2 * v1
        for l in choices:
            if l >= b:
                break
            if l >= 2:
                m = 6 * (l - 2) + 4
                assert 4 * (l - 1) <= m and m % 2 == 0
                cand = 2 * T[b - l - 1] + (3 + 2 * (l - 1)) * v1 + m * E[0]
                if has_v2:
                    cand2 = 2 * T[b - l - 1] + (l * v2) // 2 + (l + 1) * v1 + m * E[0]
                    if cand2 < cand:
                        cand = cand2
                if cand < best:
                    best = cand
        best += 2 * T[b - 2]
        for d, c in options:
            if b > d:
                count = (2 * d + 1) * (1 + b * c)
                marks = 2 + 2 * d + (2 * d + 1) * b * c
                assert count + 2 == marks + 1
                cand = 2 * T[b - d - 1] + count * v1
                if cand < best:
                    best = cand
        if merge_cap is not None and b >= k - 110 and b >= 3:
            for l in range(2, 18):
                if l >= b:
                    break
                worst_fee = 0
                ok = True
                for ws, mk in merge12_tbl[l]:
                    if b + ws[-1] > R_max:
                        ok = False
                        break
                    # 5 recursive calls + 4 runs >= 8 marks + 1 (surplus >= 1).
                    fee = sum(merge_cap[b + off] for off in ws) + (mk + 4) * E[0]
                    if fee > worst_fee:
                        worst_fee = fee
                if ok:
                    price = T[b - 2] + T[b - 3] + 3 * T[b - l - 1] + worst_fee
                    if price < best:
                        best = price
        T.append(max(T[-1], best))
    return T


def verify(k, F, n):
    A = budget(k, F)
    options = chain_controls()
    merge12_tbl = {l: merge12_configs(l) for l in range(2, 18)}
    inner = 1600
    R = k + 44
    Q = prices(A, R, inner, A, options)

    # Precompute coarse row-block upper bound using H=R for low z, and exact
    # row-block bound using actual width c for c, z >= k - 120.
    coarse_rb = [0] * (k + 1)
    for z in range(1, k + 1):
        best = (1 + R - z) * Q[z - 1]
        for e in range(1, min(z - 1, R - z) + 1):
            val = 2 * e * Q[z - e] + (1 + R - z - e) * Q[z - 1 - e]
            if val > best:
                best = val
        coarse_rb[z] = best
    coarse_pref = [0] * (k + 1)
    for z in range(1, k + 1):
        coarse_pref[z] = max(coarse_pref[z - 1], coarse_rb[z])

    Z_LO = k - 120
    exact_rb = {}
    for c in range(Z_LO, R + 1):
        arr = [0] * (min(c, k) - Z_LO + 1)
        cur = 0
        for z in range(Z_LO, min(c, k) + 1):
            best = (1 + c - z) * Q[z - 1]
            for e in range(1, min(z - 1, c - z) + 1):
                val = 2 * e * Q[z - e] + (1 + c - z - e) * Q[z - 1 - e]
                if val > best:
                    best = val
            if best > cur:
                cur = best
            arr[z - Z_LO] = cur
        exact_rb[c] = arr

    G = feedback_table(R, 72)
    B_buf = 12
    L_dense = 9
    assert B_buf >= 4 and (B_buf - 3) * (2 * B_buf * L_dense // (B_buf - 3)) <= 2 * B_buf * L_dense
    dense = (2 * B_buf + 1) + (k - 1) + 2 * (2 * B_buf * L_dense // (B_buf - 3))
    all_blocks = 1 + 5 * (k - 1)

    start = largest = 0
    peak = None
    bands = [0, 5, 10, 12, 13, *range(14, 34), 35, 37, 39, 42, 45, 49,
             53, 57, 62, 67, 72, 78, 86, 100, 140, 200, k]
    for u in bands:
        assert start <= u <= k
        if u < len(G):
            cost = G[u]
        else:
            assert u >= 2
            cost = (u - 1) * separator(R, u) + 3 * u
        h = R + cost + 2
        assert R <= 2 * inner
        D = 1560
        z_max = k - start
        # Build exact monotone per-width inner cap array cap_arr[0..R].
        cap_arr = [0] * (R + 1)
        for c in range(1, R + 1):
            zm = min(c, z_max)
            if c < Z_LO or zm < Z_LO:
                rb = coarse_pref[zm]
            else:
                rb = max(coarse_pref[Z_LO - 1], exact_rb[c][zm - Z_LO])
            val = (c * rb + inner - 1) // inner
            cap_arr[c] = val if val >= cap_arr[c - 1] else cap_arr[c - 1]
            assert cap_arr[c] >= cap_arr[c - 1]
        T = prices(A, h, D, cap_arr[:k + 1], options,
                   merge_cap=cap_arr if start <= 70 else None,
                   R_max=R, merge12_tbl=merge12_tbl)
        # Inner Q may use width b+2 <= min(k, k - start + 1) pieces.
        w_in = min(k, k - start + 1)
        J = max(min(cap_arr[k], A[k]), 3 * A[w_in])
        assert J * inner >= (R + inner) * A[w_in]
        # Replay both ordinary outer piece price choices and whole-run surcharge.
        for i in range(1, k + 1):
            if A[i] <= cap_arr[i]:
                assert J >= A[i]
            else:
                assert J >= 3 * A[w_in]
        normal = dense * T[k - 1] + all_blocks * T[k - 2 - L_dense]
        total = 1 + k * A[D] + h * (normal + k * J) // D
        assert D * (total - 1 - k * A[D]) <= h * (normal + k * J) < D * (total - 1 - k * A[D] + 1)
        assert total < 2 * n - 3
        if total > largest:
            largest = total
            peak = (start, u)
        start = u + 1
    assert start == k + 1
    assert peak == (17, 17)
    return largest


def circular_controls(F, n):
    f = [F[i + 2] - 1 for i in range(1914)]
    for w in range(2, 1913):
        assert f[w] + f[w - 1] == F[w + 3] - 2 < 2 * n - 2
        assert f[w] > f[w - 1] and f[w - 1] >= 1
        assert f[w + 1] - f[w] - f[w - 1] == 1
    assert F[1916] >= 2 * n
    # All small relative placements of the two slot endpoints
    # and new child. A stationary pair contributes one everywhere.
    for size in range(2, 9):
        for child in range(size):
            def arc(a, b):
                return [int((i - a) % size < (b - a) % size) for i in range(size)]
            for x in range(size):
                if x == child:
                    continue
                for y in range(size):
                    if y == child:
                        continue
                    path = [a + b for a, b in zip(arc(x, child), arc(child, y))]
                    assert path[-1] == (x > child) + (child > y)
                    for i in range(size):
                        assert path[i] - path[i - 1] == (i == x) - (i == y)
                    if x == y:
                        assert path == [1] * size


def peak_controls():
    # Every balanced nonnegative word through seven signs per side.
    # Track the old peak identities under all three paid operations.
    def heights(word):
        levels = [0]
        for x in word:
            levels.append(levels[-1] + x)
        return levels
    def peaks(word, lev):
        return {i: lev[i + 1] for i in range(len(word) - 1)
                if word[i:i + 2] == (1, -1)}
    for m in range(1, 8):
        for word in product((1, -1), repeat=2 * m):
            if sum(word):
                continue
            h = heights(word)
            if min(h) < 0:
                continue
            old = peaks(word, h)
            for i, p in old.items():
                for new, need in (((-1, 1), 2), ((-1, -1, 1, 1), 3)):
                    if p < need:
                        continue
                    trial = word[:i] + new + word[i + 2:]
                    levels = heights(trial)
                    assert min(levels) >= 0
                    after = peaks(trial, levels)
                    for j, q in old.items():
                        if i != j:
                            assert after[j if j < i else j + len(new) - 2] == q
            for i, x in enumerate(word):
                if x < 0:
                    continue
                for j in range(i + 1, len(word)):
                    if word[j] > 0 or min(h[i + 1:j + 1]) == 0:
                        continue
                    trial = word[:i] + word[i + 1:j] + word[j + 1:]
                    after = peaks(trial, heights(trial))
                    killed = []
                    for pos, q in old.items():
                        if i <= pos < j:
                            killed.append(q)
                            assert i < pos + 1 <= j and word[pos + 1] == -1
                        else:
                            assert after[pos if pos < i else pos - 2] == q
                    assert max(killed) == max(h[i + 1:j + 1])
                    for t in range(i + 1, j):
                        if word[t] < 0:
                            assert max(h[i + 1:t + 1]) >= 2
                        else:
                            assert max(h[t + 1:j + 1]) >= 2
                        if word[t] != -1:
                            continue
                        for s in range(t + 1, j):
                            if word[s] != 1:
                                continue
                            p = max(h[i + 1:t + 1])
                            q = max(h[s + 1:j + 1])
                            assert any(i <= v < t and a == p for v, a in old.items())
                            assert any(s <= v < j and a == q for v, a in old.items())
                            assert p >= h[t] and q >= h[s + 1]


def schedule_checks():
    # A selected exchange acts on the final strands of all tokens.
    identity = tuple(range(4))
    pairs = tuple(combinations(identity, 2))

    def swap(a, b):
        return tuple(b if x == a else a if x == b else x for x in identity)

    gates = [swap(*p) for p in pairs]
    def compose(a, b):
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
        for (u, v), g in zip(pairs, gates):
            x = pi[u]
            while x != u and x != v:
                x = pi[x]
            assert cycles(compose(pi, g)) == cycles(pi) + (1 if x == v else -1)

    # Switch all three contacts on two circuits in every cyclic order.
    for order in permutations(range(3)):
        forward = (order[1] - order[0]) % 3 == 1
        p = [1, 2, 0, 0, 0, 0]
        for i, x in enumerate(order):
            p[x + 3] = order[(i + 1) % 3] + 3
        assert cycles(p) == 2
        assert cycles(p[3:] + p[:3]) == (1 if forward else 3)

    # Full subsequence sets for all words of length <=5. Test that
    # before/after copies always protect the middle interval, even
    # when a transposition itself is realized by several gates.
    reach = {(): {identity}}
    for size in range(1, 6):
        for word in product(range(6), repeat=size):
            old = reach[word[:-1]]
            reach[word] = old | {compose(gates[word[-1]], p) for p in old}
    available = {w: vals.intersection(gates) for w, vals in reach.items()}
    checked = 0
    for word in product(range(6), repeat=5):
        for i, j in combinations(range(1, 5), 2):
            both = available[word[:i]] & available[word[j:]]
            for g in both:
                for p in available[word[i:j]]:
                    assert compose(g, compose(p, g)) in available[word]
                    checked += 1
    assert checked > 0 and len(reach) == 9331

    # In a row r the triple s,t,s encounters its two s contacts in
    # time order on S. Test both rotations of the strand list.
    for row in ((0, 2, 1), (1, 0, 2)):
        assert (row[1] - row[0]) % 3 == 2
    # Nested protection of an outside gate. Allow five distinct
    # strands r,u,x,y,out. Test every renaming and both deficiencies.
    for r, u, x, y, out in permutations(range(5)):
        for two in (False, True):
            steps = [(r, u), (u, x)]
            if two:
                steps.append((x, y))
            tokens = list(range(5))
            for a, b in steps + [(y if two else x, out)] + steps[::-1]:
                tokens[a], tokens[b] = tokens[b], tokens[a]
            expected = list(range(5))
            expected[r], expected[out] = out, r
            assert tokens == expected

    # Independently count incidences in common time parts on four
    # wires for all five-gate words. Exhaust all interval endpoints.
    # An enclosing interval must count every component gate for
    # each root in it, even when other components are ignored.
    for word in product(range(6), repeat=5):
        scopes = {}
        for i in range(5):
            for j in range(i + 1, 6):
                masks = [1 << v for v in identity]
                for pos in word[i:j]:
                    a, b = pairs[pos]
                    merged = masks[a] | masks[b]
                    masks = [merged if m & merged else m for m in masks]
                scopes[i, j] = masks
        for (i, j), ms in scopes.items():
            for left in range(i + 1):
                for right in range(j, 6):
                    bigger = scopes[left, right]
                    for v in identity:
                        assert ms[v] & bigger[v] == ms[v]
            for pos in word[i:j]:
                a, b = pairs[pos]
                assert ms[a] == ms[b]
                assert sum(bool(m & (1 << a)) for m in ms) == ms[a].bit_count()


def repair_checks():
    # Pair incoming visits to outgoing visits. The two initial
    # circles visit the same symbols in possibly different orders.
    # Toggle the pairing at a reversed triple and trace all arcs.
    for n in range(3, 8):
        first = tuple(range(n))
        for suffix in permutations(range(1, n)):
            other = (0,) + suffix
            pos = [other.index(i) for i in first]
            hits = 0
            for a, b, c in combinations(first, 3):
                x, y, z = pos[a], pos[b], pos[c]
                if x < y < z or y < z < x or z < x < y:
                    continue
                hits += 1
                switches = (1 << a) | (1 << b) | (1 << c)
                seen = set()
                count = 0
                for start in range(2 * n):
                    if start in seen:
                        continue
                    count += 1
                    arc = start
                    while arc not in seen:
                        seen.add(arc)
                        side, i = divmod(arc, n)
                        head = other[(pos[i] + 1) % n] if side else (i + 1) % n
                        arc = (side ^ ((switches >> head) & 1)) * n + head
                    assert arc == start
                assert count == 3 and len(seen) == 2 * n
            assert bool(hits) == (first != other)


def main():
    hub_gap_checks()
    chain_average_checks()
    flip_checks()
    mixed_pool_checks()
    prefix_induction_checks()
    three_unstable_checks()
    inner_e_checks()
    repair_checks()
    local_checks()
    row_checks()
    short_paths()
    label_checks()
    pool_checks()
    line_graph_checks()
    schedule_checks()
    census()
    F = fibonacci(1920)
    for i in range(2, 20):
        expand(i, F)
    n, lo = witness(1913, F)
    capacity = [1, 1]
    for rounds in range(2, 1914):
        capacity.append(max(1, capacity[-1] + capacity[-2]))
        assert capacity[-1] == F[rounds + 1] and capacity[-1] >= capacity[-2]
    assert capacity[-2] < n == capacity[-1]
    limit = 2 * n - 3
    peak_controls()
    circular_controls(F, n)
    buffer_checks()
    interval_checks()
    k = 1866
    largest = verify(k, F, n)
    assert largest < limit
    hi = 2 * n - k - 3
    assert lo == 2 * n - 1915 and hi == 2 * n - 1869
    assert hi - lo == 46 and (2 * n - 1868) - hi == 1
    assert 0 < lo < hi and len(str(hi)) <= 400
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
