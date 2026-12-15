"""
An explicit finite enclosure for the HSPR diameter. Proof of the recurrences
implemented below. The integer computation uses no input tables. The lemmas
are mathematical arguments for review, not a formalization in a proof assistant.
Section 3 invokes the published intercyclic digraph theorem.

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
incidences made into ports. Use only acyclic pieces with at most H0=k+32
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

For each part r separately, temporarily delete w-i_r disjoint cycles packed in the other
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
strictly larger small set has larger boundary. Maintain a directed spine in X with
free incoming and outgoing trails ending at all its boundary incidences,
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

    2r + l + ((Z-1)(l+M) + Z(Z-1)/2)/2.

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
changes, and allow one more gap per pair of cycles for a passage
through the hub, or for just one common nonhub vertex. If both
cycles pass through the hub, their hub gaps agree by circular order.
Thus at most

    B = (z-1)(l+M) + z(z-1)/2

gaps are counted, summing all changes at most z-1 times and dividing
by two. Here sum a_i=2l and sum w_i is at most 2M. Each unsplit
nonhub two-input vertex belongs to exactly one pair of simple cycles
and starts one gap, including the singleton convention.

Every uncounted gap consists of parallel red and blue segments,
internally disjoint by consecutiveness. The red segment is part of
one Q path, since there are no Q terminals inside. The bypass argument
therefore makes both endpoints double R visits and all internal
vertices one-input. Set aside gaps with an internal R terminal:
there are at most 2r since the one-input interiors are disjoint.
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
    C=(Z-1)M+Z(Z-1)/2.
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
z-1-L, with L=12. Thus it offers contacts to all but at most L other
colors. Set aside the first 16 and last 16 dense blocks in each row,
or all if fewer. Call these the two buffers. Count only the remaining
dense completions now. For a row with such completions, at most
floor(32L/13) exceptional color-side pairs occur, since a color
offering fewer than four contacts in distinct blocks of a buffer
costs at least thirteen omissions there.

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
the buffers and one unfinished block per row, the dense count is
at most H times

    33 + (z-1) + 2 floor(32L/13).

For the inner estimate we use a different consequence of the two
options. In any row let e count colors with exactly two strands and
two assigned completions. Then e<=min(z-1,H-z). Each such color
occurs in no other block of that row: an intervening contact would
give a,b,a by choosing the other symbol on both sides, and exterior
contacts were ruled out above. Every other color S accounts for at
most h_S-1 completions by the union bound. Hence there are at most
1+H-z+e blocks in this row. Each misses at least max(0,e-1) of
the other colors because the assigned blocks for those e colors
are disjoint lists. This also holds for the unfinished block.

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

4d. Pooling several intervals into one acyclic piece

This alternative uses the refinement in 4b for l>=2. Keep its four
recursive calls and six possible marks. Instead of making shortest
prefixes in a retained run, label the unstable strands inside or
outside throughout that run. All stable strands (including r) are
inside. Strands outside the padded set of b+1 are outside. At every
gate both participants must have the same label. Only the unstable
strands change labels, between gate times. We claim the total number
of changes over all retained runs can be bounded by

    m = 6(l-2)+4.

We work separately for each stable strand u touching an unstable
one. Solve just its constraints plus those between unstable strands
and those from unstable strands to outside. Take unions of the inside
sets over u. This respects every constraint and each change of the
union needs at least one individual change. Only the relevant gates
are needed in each problem, extending labels constantly over gaps.

With just one unstable intermediate x, the u-x gates cannot straddle
an x-outside gate by conjugation as in 4b. Label x inside from the
first through last u-x gate and outside elsewhere. This costs at most
two changes. For several runs with the same u and intermediate the
same reasoning applies across runs using the bracketing copies of
(r,u). Restricting to the separate runs cannot increase cost. Thus if
there are never two distinct unstable strands at once, the two lists
of at most l-1 choices in 4b cost together at most 4(l-1)<=m.

Otherwise use the allowances in 4b. The exceptional stable u=x,y
together cost at most four changes. A sole left allowance can only
need u-x gates in the run with both deficiencies. No x-outside or
x-y gate can lie between two such gates, since neither (u,outside)
nor (u,y) is available there. Thus two changes of x suffice with y
always outside. Reverse this for a sole right allowance.

For u with both allowances concatenate its relevant words across
the runs. In a one-deficiency run include only the gates from u to
the unstable strand and from that strand to outside. The other,
stable, strand has its own constraints handled separately as above.
In the two-deficiency run use all five gate types u-x, u-y, x-y,
x-outside and y-outside. Again (u,outside) cannot be obtained with
one outside gate. Indeed this would use just one actual outside
endpoint and could be bracketed by copies of (r,u) in X.

The finite check label_checks proves six changes suffice in this
case, hence also after restriction back to the runs. For each word
track all permutations obtainable using at most one outside gate.
A moved outside token cannot return without a second such gate.
Discard states containing the forbidden exchange. Simultaneously
track for each of four final label masks the minimum changes needed
to satisfy the word and end there, allowing changes after the last
gate. Initially all costs vanish. Minimize over masks allowed at the
next gate, adding Hamming distance to the desired final mask. This
recurrence is exact by cutting a labelling at that gate. The program
checks closure under all five extensions, so induction covers arbitrary
lengths. Every reachable state has minimum cost at most six. Padding
each allowance list to l-2 and charging six per pair of positions,
enough also for two single allowances, proves the claimed m.

Split the runs at label changes, into at most m+3 terminal intervals
in total, padding to that number. In each interval the component
of r is contained in the inside gates.

There are two ways to pool these terminal components. The first
works even in the inner calculation. In a run of t changes split
the ordered list of changes at changes numbered 2,4,6,..., putting
a boundary in the corresponding gap in gate time. Simultaneous
changes may be serialized in the gap, with empty intervals allowed.
Each resulting piece of time has at most ONE internal change.
On each strand the inside gates in this time piece therefore use
at most one contiguous portion of wire. Cut at the time boundaries
and at label changes and omit unused wires. All the inside gates
of this piece of time form an acyclic piece on at most b+1 inputs,
even when a strand switches from outside to inside. It covers the
terminal components on both sides of an internal change. We still
keep the terminal intervals separate for the common refinement.
The number of such pieces in one run is at most 1+floor(t/2).
Summing over at most three runs gives at most 3+m/2 pieces.
Charge (3+m/2) E(b+1) + m E(0), sufficient also for the overhead
of all m+3 terminal intervals.

We sharpen the first pooling rule. It suffices to pay

    (3+2(l-1)) E(b+1) + m E(0).

The second term covers any additional terminal overhead. With no
simultaneous distinct deficiencies this follows already by splitting
at every second change using the smaller 4(l-1) change bound.

Otherwise call the two-deficiency run the middle. In the first
run only x is unstable and in the last only y. Allow empty runs.
Count inside portions, meaning maximal consecutive periods inside
on one unstable strand. For each u with both allowances use the same
concatenated word as before. The additional check flip_checks shows
that either two portions in total suffice, or three suffice with
the following choice. The label masks have a nonempty stretch of
11 on x-y gates immediately preceded and followed in the word by
the SAME single-bit mask. This stretch can be replaced by 00:
one portion disappears and one splits, leaving three. All gates
of type x-y in the middle appear in every such word.

The check starts at mask 00 and charges each newly set bit.
Alongside the reachable permutations it stores all possibilities
up to cost three, remembering whether the stretch has yet to start,
is in progress with a specified preceding bit, or has finished.
Closure under each legal letter proves the assertion for all words.
A sole allowance needs one portion, and each exceptional stable
strand needs at most one in its one-deficiency run. Extend over
ignored positions by constancy, using changes in the intervening
gaps. Only the x coordinate is needed in the first run and the y
coordinate in the last. Truncating the other coordinates at the
outer ends cannot create extra portions. When needed, insert empty
time positions just before and after a chosen stretch in the middle
to show its two flanking masks. In detail one can insert a separate
gap position on each side of each middle gate, keeping each word's
previous mask until just before its next letter, or switching just
after its previous letter to display a desired following mask.
Between consecutive letters each bit need change at most once.
The single-allowance and exceptional labels are zero on both
coordinates at every middle x-y gate.

Write N=2(l-1). If f words use three portions, the initial sum
of individual portions is at most N+f, by the two lists of l-2
allowances and two exceptional strands. For each of those f words
whose chosen stretch has another contributor inside at any of its
x-y gates, leave the mask unchanged. Call these shared. Flip all
the other stretches to 00. This keeps every shared witness, since a
flipped stretch contains no shared x-y gate. At one x-y gate in
each flipped stretch the union is now 00. These h chosen gates are
distinct. Each has an individual inside portion on either side in
the middle from that word, by the flanking masks. Take the union
as before. Its changes across the runs still number at most
2(N+f)<=m, since f<=l-2.

Here are the details of the piece count. Work in the middle cut at
those h zero masks (put the zero gate on either side). In a region
with t union portions, at most max(1,t-1) pieces suffice. Start a
new piece just before a third portion would be used, counting a
continuing strand again. One may serialize changes with exits before
entries, inserting empty times. At each restart at most one old
strand continues, hence each piece after the first uses at least
one new portion. Two portions use at most two inputs beyond the
stable strands, even if they are both on the same strand. Retain
the label intervals for the common refinement, placing cuts only
at changes or at empty intervening gaps. For a cut at a chosen zero gate
place the boundary at the end of its constant 00 interval, which
is followed by a change because of the flanking masks. Thus no
additional terminal intervals are needed. Keep empty intervals
at serialized changes with no extra marks.

Discount one portion for each shared word as follows. Mark its two
individual portions at a witnessing x-y gate. Both overlap another
individual portion on their own coordinate. For each union portion
formed from d individual ones, the saving d-1 covers half a unit
per marked constituent, since d>=2 if marked. This discount is
local to each region, as no portion crosses a zero mask. Between
two successive chosen zero gates there are also at least two
unmarked individual portions from the flanking words. Thus even
if t=1, the saving d-1 there covers one more unit beyond the marks.
If t>=2 this extra unit comes from the piece count t-1 itself.
For h>0 the two end regions have at least one portion each. Hence
the middle costs at most its individual portion count less f-h
for shared words and h-1 for intervening regions. For h=0 allow
one extra piece for an empty middle, giving the same formula.

Each one-deficiency run needs at most its individual portion count
or one piece if empty of inside portions. If a portion continues
from the middle count it again here, but this costs at most one
extra per side in total: count union portions on that side, with
at most one continuing and each other requiring a separate start
(or end on the first side). Together the price is at most
N+f-(f-h)-(h-1)+2=N+3 pieces. To avoid duplication in this sum,
count all individual portions touching the middle there, and charge
only those wholly on the respective side plus one on each side.
All pieces cover their terminal components and are disjoint in
gate time. This proves the sharper rule.

Alternatively all inside gates of a WHOLE run together form one
acyclic piece by cutting wires when their labels change. With t
changes this takes at most b+1+floor(t/2) inputs since each strand
with j changes has at most 1+floor(j/2) inside portions. Omit empty
wires. Thus we may pay for at most three pieces of base width b+1
with at most m/2 extra inputs in total. We do this only when
b+1+m/2<=H0. We still pay the full overhead P+1 per terminal
interval. Both pooling rules include any applicable surcharges of
Section 7 separately. As in 4b there are at least as many terminal
intervals as marks plus one, including the four padded recursive calls.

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
Each target lock takes an older plus before t, each source lock an older
minus after s, by the corresponding path. At least one lock is new.
If both counts are positive, move any free splitting signs to t (minus)
and s (plus), deleting the older plus and minus used by the first two
locks. Each second lock additionally deletes a fresh sign and its
opposite older partner. The sum strictly drops. If only i is positive,
move the free splitting plus and the first lock's older plus to s.
If free, move the splitting minus from U to t first. In that case
the older plus passes it, giving a strict crossing. A second lock again deletes an ordered
pair. The case with only j positive is the reverse word with signs
interchanged. These changes only lower intermediate cut heights toward
their feasible final values. Thus equality requires an occupied splitting
slot on one side and two free signs of the other side sliding without
passing an opposite sign.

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
The ordinary prices including overhead at threshold D<=k are

    P = 2*h*ceil(4*A(D)/D),   E(c) = C(c)+P+1.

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

by the chunk bound. The first term is at most c times ceil(4*A(D)/D)
by the integer tests. Summing c costs at most h per part. For a mark
charge D directly within the same per-part budget. Thus P covers all
these first terms and marks. The common components over all parts
are themselves disjoint, so the second terms together are at most
D A(D) q(Y). This proves the estimate.

First apply this INSIDE any nonroot acyclic piece W with c<=H0 inputs,
closed as in (I). Choose a maximum decomposition and open it again.
All terminal pieces, including the short pools of 4d, have at most
z<=k-a strands since b<=z-1. Use h=H0, C(i)=A(i) for positive i<=k
and inner threshold D=1510. Use J=A(k-a) by the chunk bound. For the
small common components in the shortfall proof we may also replace
the surcharge factor A(D) by A(k-a): each such component lies in
a terminal piece on at most k-a strands, so c'<=k-a for its size
in strands c'. Thus the total surcharge after division by D is at most

    (1+H0/D) A(k-a) q(W) <= 3 A(k-a) q(W).

Call the ordinary inner prices Q. By 4a the ordinary vertex bound is

    H0/D times (1+c-z+e) Q[z-1-max(0,e-1)]

maximized over 1<=z<=k-a and 0<=e<=min(z-1,H0-z), since each row
satisfies this bound before multiplying by H0/D. If a=k there is
no nonempty piece since a nonempty closure packs a cycle.

Using the lower endpoint start of a band for a, the code takes
c=k in this formula to give cap for the ordinary part for at most
k inputs. It also takes the maximum slope in c, rounding both up
separately. For the whole-run option of 4d at base c=b+1<=k, for
z<k-120 use the corresponding cap at k. At larger z bound the
product at the base by

    max(0,c-z) Q[z-1] + max_e (1+e) Q[z-1-max(0,e-1)].

This uses monotonicity of Q and is valid even for c<z when extra
inputs are later added. Again multiply by H0/D and round up.
For t extra inputs add t times the slope. Use three base charges
plus m/2 slope charges, and the same surcharge per q as above.
Only the outer calculation uses this option.

For ordinary outer pieces on 1<=i<=k strands set C(i)=min(A(i),cap).
If the chunk bound is used, the surcharge per q is A(i)<=cap
and <=A(k). If the inner bound is used, including for a whole-run
pool, the surcharge per q is at most 3 A(k-start). Hence take

    J = max(min(A(k),cap), 3 A(k-start)).

Cut feedback arcs by (II) in the original graph of Section 2, reading
the maximum decomposition on the resulting strands. Remove the root,
retaining its pairings for reconnecting the strands. Each remaining
strand starts at a feedback cut or an outgoing root incidence, giving
at most H0+feedback_table_cost+2 strands. Drop empty strands. The
resulting schedule is still maximally paired: an increase would persist
upon restoring the omitted routes, adding back any wholly omitted
circuits. Thus z<=K<=k. The zero-strand case is immediate.

Apply the estimate to all nonroot vertices with D=1480 and L=12.
Charge at most h(33+k-1+2 floor(32L/13)) dense blocks at T(k-1).
All others have b<=k-2-L, so charge at most h(1+5(k-1)) of them at
T(k-2-L). Bound q(Y) by k in both surcharge terms. Add one vertex
for the root. The verifier covers 0<=a<=k in bands, using the lower
end for (I), the upper for (II), without assuming monotonicity of
the computed feedback sizes. In each case the total is strictly
less than 2n-3, contradicting d<=k+2.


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
    from itertools import product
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
            return r+(g-1)*(2+g)+((z+1)*(s-r)+(g-1)*C)//(2*r)
        cost=max(loss(a),loss(b))
        if replay:
            assert M==3*t and z==k+t
            assert 1<=a<=b<=L and (a-1)*g<s<=a*g
            # After multiplying by r, the doubled gap to cost+1 is a
            # concave quadratic with leading coefficient -2.
            for r in (a,b):
                ends=4*(g-1)*r+2*(s-r)
                vertices=(z-1)*(s-r)+(g-1)*C
                drop=2*r*(r+g*(g-1))+ends+vertices
                assert drop//(2*r)==loss(r) and drop<(cost+1)*2*r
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
    assert m>0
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
            # McCuaig applied to the directed line graph for j=1.
            row.append(3 if j==1 else m+best)
            assert row[1]==3
        G.append(row)
    return [row[-1] for row in G]


def budget(limit,F):
    w=[0]
    V=0
    A=[1]
    for p in range(1,limit+1):
        # A permanent cut separating two intervals of height <=P
        # pays at most sum_{i=0}^{q-1} 2(P-1-i) for q crossing groups.
        P=p-1
        def cost(q):
            assert 0<=q<=P
            return q*(2*P-q-1)
        slide=1
        if p>=2:
            slide=1+2*P+cost(p-2)
            assert slide>=3+cost(p-1)
            assert slide>=1+2*P
        elig=1+cost(p-3) if p>=3 else 0
        w.append(w[-1]+max(slide,w[-2]+elig if p>=3 else 0))
        assert w[p]-w[p-1]>=slide
        if p>=3:
            assert w[p]-w[p-1]-w[p-2]>=elig
        for q in range(1,P+1):
            assert cost(q)-cost(q-1)==2*(P-q)>=0
        V+=w[p]
        B=V+2*p
        A.append(2*B+2*p+1)
        assert A[p]>A[p-1]
    return A


def buffer_checks():
    from itertools import combinations, product
    # Perturb ties with starts first. Test all possible time orders
    # of two triples of disjoint copies and a pair of witnesses.
    for a in combinations(range(10),6):
        b=[i for i in range(10) if i not in a]
        hits=sum(a[2*i]<b[1] and a[2*i+1]>b[2] for i in range(3))
        assert hits<=1
    # Two rows both use x three times then y three times. Use only
    # the first row's y and the second row's x after the earliest x.
    for a in combinations(range(18),12):
        b=[i for i in range(18) if i not in a]
        if a[1]<b[1]:
            assert any(a[1]<b[i] and (b[i+1]<a[j] or a[j+1]<b[i])
                       for i in (2,4) for j in (6,8,10))
    # Triples of contacts on a single row. All S positions are
    # distinct after breaking ties by the contact times.
    def ok(a,b,c):
        return a<=b<=c or b<=c<a or c<a<=b
    for a,b,c in product(range(5),repeat=3):
        x,y,z=(a,0),(b,1),(c,2)
        assert ok(a,b,c)==(x<y<z or y<z<x or z<x<y)
    # Check all rows through four two-option completions on five
    # symbols, including any possible early and late singleton.
    pairs=list(combinations(range(5),2))
    def extend(row,new):
        return all(ok(a,b,c) for left,right in combinations(row,2)
                   for a in left for b in right for c in new)
    def walk(row,used):
        m=len(row)
        if m:
            assert len(used)>=m+1 or (m==2 and row[0]==row[1])
            for a in range(5):
                if not extend(row,(a,)):
                    continue
                assert len(used)>=m+1
                for b in range(5):
                    full=[(b,)]+row+[(a,)]
                    if all(extend(full[:i],full[i]) for i in range(2,len(full))):
                        assert a!=b and len(used-{a,b})>=m-1
        if m<4:
            for pair in pairs:
                if extend(row,pair):
                    walk(row+[pair],used.union(pair))
    walk([],set())
    assert 16-3==13
    for sample in product(range(4),repeat=4):
        missing=[x for x in range(4) if sum(a!=x for a in sample)<2]
        assert len(missing)<=1 and all(sample.count(x)>=3 for x in missing)


def interval_checks():
    # Test local intervals with arbitrary nonnegative starting height.
    # The interval containing the stationary minus may exclude the
    # moving plus. Reverse and negate for a moving minus.
    for start in range(9):
        for rises in range(9):
            for falls in range(1,start+rises+1):
                p=start+rises
                if p<2:
                    continue
                for tied in range(1,falls+1):
                    if p-tied-1<0:
                        continue
                    # A plus passes the entire tied minus group.
                    left=[start+i for i in range(rises)] if rises else []
                    left+=[p-1-i for i in range(tied+1)]
                    right=[left[-1]]+[p-i for i in range(tied,falls+1)]
                    assert max(left+right)<=p-1 and left[-1]<=p-2
                    for levels in (left,right):
                        variation=sum(abs(a-b) for a,b in zip(levels,levels[1:]))
                        assert variation==2*max(levels)-levels[0]-levels[-1]
                if p>=3 and rises:
                    left=[start+i for i in range(rises)]+[p-2,p-3]
                    right=[p-3,p-2]+[p-i for i in range(1,falls+1)]
                    assert max(left+right)==p-1 and left[-1]==right[0]==p-3
                    for levels in (left,right):
                        variation=sum(abs(a-b) for a,b in zip(levels,levels[1:]))
                        assert variation==2*max(levels)-levels[0]-levels[-1]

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


def label_checks():
    # Symbols 0,1,2,3 stand for u,x,y and a single outside endpoint.
    edges=((0,1),(0,2),(1,2),(1,3),(2,3))
    forbidden=(3,1,2,0)
    masks=range(4)
    def inside(a,v):
        return bool(((a<<1)|1) & (1<<v))
    start=(frozenset([(0,1,2,3)]),(0,0,0,0))
    states=[start]
    seen={start}
    high=0
    for perms,cost in states:
        high=max(high,min(cost))
        assert min(cost)<=6 and max(cost)<=min(cost)+2
        for i,j in edges:
            new=perms.union(tuple(j if v==i else i if v==j else v for v in p)
                            for p in perms if j!=3 or p[3]==3)
            if forbidden in new:
                continue
            allowed=[a for a in masks if inside(a,i)==inside(a,j)]
            updated=tuple(min(cost[a]+(a^b).bit_count() for a in allowed)
                          for b in masks)
            state=(new,updated)
            if state not in seen:
                seen.add(state)
                states.append(state)
    assert len(states)==len(seen)==373 and high==6


def line_graph_checks():
    # Exhaust 512 arc subsets on three vertices without loops,
    # allowing a second copy on each of the three forward edges.
    # Bit i denotes arc i, hence also vertex i of the line graph.
    edges=[(i,j) for i in range(3) for j in range(3) if i!=j]
    edges+= [(0,1),(1,2),(2,0)]
    all_arcs=(1<<len(edges))-1
    successor=[sum(1<<j for j,(b,_) in enumerate(edges) if b==a)
               for _,a in edges]
    def line_acyclic(mask):
        while mask:
            for i,s in enumerate(successor):
                if mask>>i&1 and not s&mask:
                    mask^=1<<i
                    break
            else:
                return False
        return True
    cyclic=[]
    for mask in range(all_arcs+1):
        reach=[0]*3
        for i,(u,v) in enumerate(edges):
            if mask>>i&1:
                reach[u]|=1<<v
        for v in range(3):
            for u in range(3):
                if reach[u]>>v&1:
                    reach[u]|=reach[v]
        has_cycle=any(reach[v]>>v&1 for v in range(3))
        assert has_cycle!=line_acyclic(mask)
        cyclic.append(has_cycle)
        # Two cycles iff disjoint subsets both contain cycles.
        part=mask
        while part and not (cyclic[part] and cyclic[mask^part]):
            part=(part-1)&mask
        if not part:
            assert any((mask^keep).bit_count()<=3 and not cyclic[keep]
                       for keep in range(mask+1) if keep&mask==keep)


def pool_checks():
    # Serialize simultaneous changes. Check the inside portions for
    # every mask before a change, and how the costs compose over runs.
    for mask in range(4):
        for flip in (0,1,2):
            nxt=mask^flip
            assert (mask^nxt).bit_count()<=1
            portions=mask.bit_count()+(nxt & ~mask).bit_count()
            assert portions==(mask|nxt).bit_count()<=2
    # For each parity of the three counts, additional pairs of changes
    # increase the number of time pieces and the allowance by one each.
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for extra in (0,1,2,6,20,100):
                    ts=(a+2*extra,b,c)
                    count=sum(1+t//2 for t in ts)
                    assert count<=3+sum(ts)//2
                    assert count+sum(ts)>=sum(1+t for t in ts)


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


def prices(A,h,D,cap,options,merge=None):
    assert 1<=D<len(A) and h>=1 and cap>=0
    unit=(4*A[D]+D-1)//D
    assert h*unit>=D
    for c in range(1,D):
        assert (D-c)*A[c]<=c*unit
    P=2*h*unit
    E=[P+1]+[P+1+min(cap,v) for v in A[1:]]
    T=[E[0],3*E[2]]
    choices=(1,2,3,4,5,6,7,8,9,10,12,15,20,25,30,40,60,80,100)
    for b in range(2,len(A)-1):
        v=E[b+1]
        assert v>=E[b]
        assert v<=2*E[b]
        # l=1 gives no marked prefixes.
        best=2*T[b-2]+3*v
        for l in choices:
            if l>=b:
                break
            if l>=2:
                m=6*(l-2)+4
                assert 4*(l-1)<=m and m%2==0
                # Use the refined two-portion rule, keeping full overhead.
                best=min(best,2*T[b-l-1]+(3+2*(l-1))*v+m*E[0])

        best+=2*T[b-2]
        for d,c in options:
            if b>d:
                count=(2*d+1)*(1+b*c)
                marks=2+2*d+(2*d+1)*b*c
                assert count+2==marks+1
                best=min(best,2*T[b-d-1]+count*v)
        if merge and b>=len(A)-110:
            R,base,unit=merge
            for l in range(2,18):
                marks=6*(l-2)+4
                extra=3*(l-2)+2
                if b+1+extra>R:break
                assert 4*(l-1)<=marks==2*extra
                fee=3*base[b+1]+extra*unit
                assert b+1+extra<=R
                price=2*T[b-2]+2*T[b-l-1]+fee+(marks+3)*E[0]
                best=min(best,price)
        T.append(max(T[-1],best))
    return T


def verify(k,F,n):
    A=budget(k,F)
    options=chain_controls()
    inner=1510
    R=k+32
    Q=prices(A,R,inner,A[k],options)
    caps=[0]
    baseline=[0]*(k+1)
    slopes=[0]
    for z in range(1,k+1):
        b=k-z
        best=0
        slope=0
        for e in range(min(z-1,R-z)+1):
            d=max(0,e-1)
            assert 0<=z-1-d<len(Q)
            price=Q[z-1-d]
            if z>=k-120:
                baseline[z]=max(baseline[z],(1+e)*price)
            best=max(best,(1+b+e)*price)
            slope=max(slope,price)
        caps.append(max(caps[-1],(R*best+inner-1)//inner))
        slopes.append(max(slopes[-1],(R*slope+inner-1)//inner))
    G=feedback_table(R,62)
    start=largest=0
    for u in [0,5,10,12,13,*range(14,34),35,37,39,42,45,49,53,57,62,66,70,74,80,90,100,140,200,k]:
        assert start<=u<=k
        if u<len(G):
            cost=G[u]
        else:
            assert u>=2
            cost=(u-1)*separator(R,u)+3*u
        h=R+cost+2
        assert R<=2*inner
        D=1480
        cap=caps[k-start]
        merge=None
        if start<=60:
            base=[0]*(k+1)
            for c in range(k-108,k+1):
                value=0
                for z in range(k-120,k-start+1):
                    value=max(value,max(0,c-z)*Q[z-1]+baseline[z])
                base[c]=max(caps[k-121],(R*value+inner-1)//inner)
            merge=(R,base,slopes[k-start])
        T=prices(A,h,D,cap,options,merge)
        L=12
        dense=33+(k-1)+2*(32*L//13)
        all_blocks=1+5*(k-1)
        assert 13*(32*L//13)<=32*L<13*(32*L//13+1)
        # A disjoint family of large pieces costs at most k per row.
        # After inner division, each unit of q costs at most 3 A[k-start].
        J=max(min(cap,A[k]),3*A[k-start])
        assert J*inner >= (R+inner)*A[k-start]
        # Replay both choices of ordinary outer piece price.
        for i in range(1,k+1):
            if A[i]<=cap:
                assert J>=A[i]
            else:
                assert J>=3*A[k-start]
        normal=dense*T[k-1]+all_blocks*T[k-2-L]
        total=1+k*A[D]+h*(normal+k*J)//D
        assert D*(total-1-k*A[D])<=h*(normal+k*J)<D*(total-1-k*A[D]+1)
        assert total<2*n-3
        if total>largest:
            largest=total
            peak=(start,u)
        start=u+1
    assert start==k+1
    assert peak==(20,20) and largest*1000000//(2*n-3)==888992
    assert G[25]==11527831 and A[k]*10000//F[k]==964295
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
    chain_average_checks()
    flip_checks()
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
    buffer_checks()
    interval_checks()
    k=1865
    assert verify(k,F,n)<limit
    hi=2*n-k-3
    assert lo==2*n-1915 and hi==2*n-1868
    assert hi-lo==47 and (2*n-1866)-hi==2

    assert 0 < lo < hi and len(str(hi)) <= 400
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
