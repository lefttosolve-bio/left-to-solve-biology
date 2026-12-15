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
This is not a relabelling of the target. The active leaves retain their
target slots and the contracted rank takes its own target slot.

3. Explicit bound on the number of arcs needed to break all cycles

Here is a derivation specialized to balanced graphs with indegree at most
two. It uses the spine and linkage comparison method of Galby, Sharma and
van der Steenhoven, with a direct small-cut construction in place of a
width theorem. We give details because the constants matter.

Suppose K<=k. Set q=k+1, p=2q, L=40q^2, m=2pL+L+4. We prove there is a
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

Comparison lemma. In a balanced graph of indegree <=2 and packing <=k,
fix a linkage R of L/2 paths and a second linkage Q of l paths, with
L/2<=l<=L. Only the two terminal sets of each linkage are prescribed,
not the bijection between them. Their four terminal sets are disjoint and have indegree one.
We can reroute Q between its sets so the number of pairs of paths,
one from each, sharing any arc is at most
    L/2 + 2L + 2((k-1)2L + k(k-1)^2).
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
z<=k of cycles, minimizing the number of vertices at which both cycles
change color. Each pair can have at most one such switch. At two, exchange
the segments between them, getting two closed trails and removing both
switches. The trails must be simple by maximality. Each pair visits its
common vertices in the same circular order. Otherwise a reversed triple
gives three disjoint cycles or closed trails by joining opposite segments
between successive members of the triple, replacing two cycles.

On cycle i with a_i terminals of Q there are at most a_i+z-1 color
changes, including switches. Between successive common vertices of i,j,
at least one cycle must change color strictly inside the segment. Otherwise
the segments are a red path and a blue bypass, impossible. For just one
common vertex the same bound follows from z>=2. Thus the pair shares
at most a_i+a_j+2(z-1) vertices. Summing gives at most
(z-1)2l+z(z-1)^2 two-input vertices. Every R path meets at most one
Q path plus its number of visits to mixed vertices, since consecutive
red arcs stay on one Q path. Each two-input vertex is visited at most
twice over R, and the 2l red terminals at most once. This proves the lemma.

Use the first surviving group repeatedly. Replace the remaining spine
by a single temporary arc between its ends, leaving all current terminals
strictly interior before removal of the spine, hence of indegree one
afterwards. Take L/2 paths of the first linkage as R. Compare separately
to all other surviving linkages, discarding at most one path per linkage
that uses the temporary arc after rerouting. By averaging, some R path
meets so few other paths that deleting those and the temporary-arc
users costs at most L/2 total, by the inequality checked in feedback.
In the original graph this path closes with its own spine segment.
Remove that cycle, keeping the graph balanced. Keep a suffix of the
spine starting just before the next group (retain a buffer by subdividing
intergroup arcs once if necessary). The retained linkages avoid this
spine and the removed cycle. Drop groups with fewer than L/2 paths.
After i steps at most i extra groups have been dropped, each having lost
more than L/2 of its original size. Thus p=2q allows q cycles, impossible.
This proves the stated feedback bound.

4. Localizing cuts of the permutation schedule

Suppose d<=k+2. Cut at most h arcs of D as above, making a directed acyclic
graph. Cutting the K-cycle decomposition gives one strand per cut, with
distinct strands meeting at each vertex. Label by input cut arc. Reading
vertices in topological order gives optional exchanges of two strands.
Rejoining cut ends initially gives a permutation with K cycles. No
subsequence can realize a transposition of strands in the same cycle
while fixing the others. It would split that cycle, giving K+1 closed
trails, each containing a cycle. Call the K classes colors.

For an interval, a pair is available if a subsequence gives exactly its
transposition. Marking a pair means setting aside its earliest possible
finish and latest possible start. In each unmarked run where it is
available it can also be realized on either side within the parent
interval, since neither marked position can lie in that run.

Use a separate partition for each root strand r. First mark every
available pair incident with r and set aside the graph root vertex.
This gives <=2h runs, counting empty runs. Within any one run I the
set B consisting of r and its available neighbours has size <=k.
Indeed none has r's color. For distinct neighbours u,v realize (r,u)
before and after I and (r,v) within I. This realizes (u,v), so their
colors differ too. This initial protection of just one star avoids
paying for a global partition by all strand pairs at every level.

Recurse in I with active set U initially {r}. At a node mark all
available pairs touching U. In each unmarked child add to U every
neighbour of U available in that child. Every marked pair in this
recursion lies inside B. Trace an active endpoint back to r along first
additions. Each adding transposition is realizable on both sides of its
child in its parent. Conjugating the current transposition by these pairs
in reverse order gives availability from r in I, provided the far endpoint
is new to the chain. If it is on the chain, use its own shorter chain.
This reasoning also puts all active vertices in B. Thus each split has
at most 1+k(k-1) runs.

After j levels any simple path of at most 2^j gates in the undirected
interaction graph of a final run, starting at a strand active at the
ancestor j levels up, has its endpoint exchange available in that
ancestor. For j=0 take the gate. At the next level split the path in
two halves, each of length at most 2^(j-1), ignoring a second half if
unneeded. The first exchange is available in the child by induction.
Its endpoint is therefore active there. The second exchange is available
in the child too. Conjugate it by the first on both sides. After
ceil(log2 k) levels the component of r has at most k strands, since
otherwise k other vertices within distance k would belong to B.

Retain all gates of that component, with other incidences cut into
ports. Each participating strand visits a consecutive portion of itself,
so the piece has at most k inputs and as many outputs. It is acyclic and
avoids the graph root. Every gate incident with r has either been marked
or included. For fixed r the pieces are vertex-disjoint. This last
qualification matters when using savings below.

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

Mark both vertices of each strictly decreasing step. In any interval
between marks all free pluses always precede all free minuses. Initially
there are none there, strict steps only remove signs there, and equality
steps slide signs without crossing. Thus it contains at most c free slots
of either sign at any stage.

Give a tree component a label at birth and retain the label in its
descendants. Birth is initial or at a strict step, since equality has
only one new lock and it is from a pre-existing tree. At birth expand
its slots through the unprocessed branches to their leaves, ignoring
crosses. These connected label graphs are arc-disjoint for distinct
births, by refinement and disjoint leaf sets. Each meets a port or a
marked location. Thus at most 2c labels can have unprocessed vertices
in the interval at birth, by its boundary cuts. For one such label at
most 2c+2 slots are located inside at birth, including the locked slots.
At most 4c outside slots have branches entering, counting both forests
on the two cuts. Hence leaf arcs internal to the interval use a subforest
on at most 6c+2 slots and number at most 6c+2. If b unprocessed label
vertices are inside, their 2b child incidences use at most b same-side
internal arcs, twice the internal leaf count and at most 2c boundary
arcs. Thus b<=14c+4. Charge each equality step to its occupied split's
vertex, counted at birth in its own interval. No vertex is used twice.
Consequently the number of complete pairs is at most
    B(c)=W+(2W+1)2c(14c+4).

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
at T_r is by an unshared record (B,r): all lower merges have been bypassed,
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

For a fixed strand root, cut each final piece in topological order into
blocks of size A=2B(k)+2k+1 and one possibly shorter remainder. Preserve
all c wires crossing either end, including direct wires. All full blocks
are disjoint for this root, so there are <=d-4<=k-2 by section 6.
For I final runs counting empty runs, there are I-1 marked positions,
and the remainders total at most I(A-1). Thus the number of gates seen
at this root is at most (I+k-2)A-1. Sum over at most h roots, allowing
overcounting, and allow one extra vertex for the graph root. This is
bound(k). If 2n-3 exceeds it then d>k+2. At the first nonexcluded k,
applying this implication at k-1 proves d>=k+2 by integrality.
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

def older_count(k, F, binary):
    # Comparison only. Use exactly the same numerical feedback bound.
    h = feedback(k)
    runs = 2*(1+h*(h-1))**((k-1).bit_length())
    if binary:
        return runs*(1+h*2**k)
    w = F[k+4]-3-k
    block = 2*(w+(2*w+1)*(28*k*k+8*k))+2*k+1
    return runs-1+(k-2+h*runs)*block


def main():
    local_checks()
    census()
    t = 1913
    F = fibonacci(t+5)
    for i in range(2, 20):
        expand(i, F)
    n, lo = witness(t, F)
    limit = 2*n-3
    for binary, threshold in ((True, 491), (False, 528)):
        assert older_count(threshold-1, F, binary) < limit
        assert older_count(threshold, F, binary) >= limit
    prev = 0
    for k in range(2, t+1):
        v = bound(k, F)
        assert prev < v
        if v >= limit:
            break
        prev = v
    assert 2 < k < t and prev < limit <= v
    assert (k, prev*100//limit, v*100//limit) == (1395, 68, 113)
    assert sum(F[i+2]-1 for i in range(1,k)) == F[k+3]-3-(k-1)
    for i in range(2,k+1):
        assert (F[i+2]-1)-(F[i+1]-1)-(F[i]-1) == 1
    hi = 2*n-2-k
    assert lo <= hi < 2*n-8
    assert len(str(hi)) <= 400
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
