# A factor 5/3 for the number of states

For the factor-improvement alternative of the question I obtain
\[
 s\le \lfloor 5k/3\rfloor\quad(k\ge2).
\]
For k=0 use one state and for k=1 the argument gives at most two.
The interval is for the exact coefficient obtained by the counting
relaxation below. Sharpness for trees and the k+1 conjecture remain open
in this argument. The comparison bound 2k and the conjecture are from
Fischer, Kelk and Vazquez Alferez, arXiv:2506.09888v3.

## Setup

Use an optimal character with the fewest states among those convex on
one tree A. Write T for the other tree. Such characters exist because
one can split each state according to the constant components of a
minimum extension on the lower scoring tree. This preserves that score
(each component contains a leaf, since otherwise recolouring it saves
an edge), and refinement cannot lower the other score. A character with
s states needs at least s-1 changes by connectivity.

Contract the constant components of a convex extension on A to a tree
on the states. For **every edge** of this tree identifying its labels
must save at least two changes on T. Indeed on A it saves exactly one
and preserves convexity, so saving at most one on T contradicts
maximality or minimality of s.

On T subdivide a pendant edge to root the tree, which preserves scores.
The message from one side of an edge is the set of optimal endpoint
states on that side in isolation. Its contribution given a state at the
opposite endpoint is the isolated optimum plus the indicator that the
given state is absent. This follows by paying at most one for the edge.
Thus two child messages combine by intersection when nonempty and
otherwise by union with an extra unit of cost (Fitch's rule). This works
in any direction, passing through a degree-two vertex unchanged.
Fix a top-down Fitch extension, choosing an optimal root state and at
each child copying the parent when possible and otherwise taking any
member of the child set. In particular every upward message contains
the assigned state of its sending vertex.

Each monochromatic component has a hull, the minimal subtree joining
its leaves, possibly a point. Hulls are disjoint. A state with one
component is called good, the others bad. Let g,b count these states,
and m_X count components for X. Then
\[
 s=g+b,\qquad \sum_{X\ bad}(m_X-1)=k,\qquad b\le k.
\]
A branch at a hull is a component of its complement, attached by one
edge. Say X hits a hull of a different label if at least two branches
send X into it.

If G is good, identifying G with X saves at most the number of branches
sending X to its hull. In each branch G is absent, so the isolated cost
is unchanged and its message is merely renamed. In the merged optimum
replace the merged state on the hull by G and reoptimize the branches.
Only branches sending X can cost an extra unit, by the indicator formula.
Consequently every neighbour of G hits it and is bad, since a single
other hull lies in one branch.

## Two counting budgets

Fix a bad X. Contract its hulls to sources and any chosen family of
other component hulls to barriers. Keep all other vertices ordinary.
Orient by the original root. Define binary signals on directed edges,
computed from the other incident edges on the sending side.

* Sources always send. Ordinary vertices send if any other input is on.
* Barriers send upwards if at least two children send. To a child they
  send if **any other child** sends, irrespective of the parent input.

These signals dominate actual membership of X in each corresponding
message. To see the barrier rule, let its label be L. A point barrier
is a leaf. Otherwise the top vertex of its hull has two hull children.
Both send L upwards. With X coming from at most one child branch the
intersection at the top excludes X. For transmission from the parent
branch alone to a child branch, the path through the hull has at least
two vertices (an attachment uses the third edge at a degree-two vertex
of the hull). At each end there is an off-path hull child sending L.
With no other X input, survival of X requires union at each step.
After the first L input the next L forces intersection and kills X.
The root subdivision has no external branch if internal to a hull.
These arguments also apply to messages computed inside a branch before
reaching an edge of the contracted tree. The ordinary and source rules
are immediate by tracing a label back to a leaf.

Call a barrier marked if at least two incident inputs are on. There are
at most m_X-1 marks. More precisely, in a rooted subtree with n sources
the count is at most n, with one subtracted if n is positive and either
the upward signal is on or the parent input is off. Use zero parent input
at the root. For induction each signalling child reserves one unit of
its source count, as does each positive silent child receiving no signal.
The current source, if any, adds one available unit. These cover the
current mark and required reserve. The finite check in induction()
uses t signalling children and p children with sources, both capped at
two. If t reaches two, two units suffice for both obligations. Otherwise
capping p only discards available reserves. A subtree without sources
cannot signal upwards.

Use this twice, summing over bad X.

1. With all non-X hulls as barriers, the number of actual hits (pairs
   of label and hull) is at most k.
2. With only good hulls as barriers, the number of marks (again counting
   label and hull pairs) is at most k. Call these the potential marks.

Assign to each G one neighbour B in the state tree, assuming s>1.
The assigned pairs use g units in **each** budget. In particular a
double (a label with two components) can neighbour at most one good
state, by the per-label count.

## A local consequence of the second budget

Suppose double B hits good G. Exactly two branches at G contain B,
one hull each, and both send B. Fix another bad label C. Use the
second signal system for C. We need the following fact.

**Branch fact.** If one of these B branches sends no C signal, identifying
B and C preserves its isolated score and simply maps its message by the
identification.

Here are details because signals between sibling branches need care.
Follow the path from the B hull in that branch to G, computing toward
G. B survives the entire way since it arrives at G and has no other
source in this branch. At any intervening good hull H the path must
enter and leave by two child branches. Indeed, for actual B there is
only one supplying branch there on the sending side, so the two
blocked directions in the barrier proof apply. The other B component
is on the receiving side. Thus a C signal anywhere along the route
can continue along the remaining route through each subsequent barrier
by the sibling rule. In particular there is no C input from a side
branch at an ordinary path vertex, nor into the B hull from behind
or the side (that hull is ordinary for C). At each traversed H no
child branch other than the exit can send C signal into H.

We verify that the parent branch of H cannot introduce C into the
calculation on this path either. Write L for the label of H and v for
the least common ancestor of the entry and exit attachments. If v is
the top of H, both attachments are strictly below it, since the top
has two hull children. Both ends of the path then have off-path hull
children sending L. Survival of B is impossible by the two L inputs,
even if the intervening parent message is arbitrary, since it lacks B.
If v is below the top, the parent-side message at v must lack L.
Indeed at least one attachment is strictly below v and supplies an
off-path L there, so L at v would again give two L inputs.
But a parent-side C arriving at v from above must carry L as well.
At the top the other hull child sends L and lacks C, so C can survive
only by union with L. At each subsequent step the side input lacks C,
so survival keeps L. This proves the assertion. All other off-path
inputs along the traversal lack C by the child signal condition.

Thus where B is computed in its own hull and along the route, no
opposite input can supply C. More explicitly, subtrees off the B hull
and route contain no B, so their costs are unchanged and their messages
just renamed. Those feeding the hull from within the branch lack C in
their messages, and the same holds for the side inputs on the route
as proved above. Fitch combinations therefore commute with identification
and keep their costs. This proves the branch fact.

## Charging a double

Consider an assigned pair G,B with B double. If G has another actual
hit, charge the pair to that extra hit in budget 1. Otherwise G has
degree one in the state tree. For s>2, B must have a neighbour C
different from G, necessarily bad. Charge to the potential mark C at
G in budget 2 if present, or to an actual hit by C on either B hull
in budget 1 if present.

To prove these options exhaustive, suppose all are absent. At most one
branch at G sends a C signal. All other branches have unchanged isolated
cost and simply mapped messages under identification of B,C, by the
branch fact or absence of B. Their original messages lack C.
If no branch signals, there is no saving. If the signalling branch
lacks B, its isolated score too is unchanged and only its interface
penalty can save one, keeping the hull states fixed when mapping the
merged solution back (use B for the merged label).

It remains that the signalling branch contains one B hull K. Cut its
attachment edge. The outside has no C in its message and its cost
and message just undergo renaming, as follows by combining the
remaining branch messages on G. In fact its message also lacks B.
Among the remaining inputs to G no label other than G occurs twice,
since B now occurs only once and G had no other hit. Computing toward
the cut, each internal hull message contains G by induction from its
leaves. A side input cannot remove G by intersection on another label
since that would require two occurrences. At the cut vertex both
hull directions contain G so their intersection excludes B.

We may therefore replace the entire outside by its fixed message
as a virtual leaf allowing exactly those states, adding its constant
isolated score. This represents both problems with the same boundary
condition, as the message lacks B,C. Inside, B now has only its hull K.
The earlier single-hull identification argument applies verbatim to
this virtual leaf problem. The original C inputs at K are unchanged
by the substitution, hence at most one branch sends C. This gives
saving at most one, contradicting the state-tree edge B,C.

## Exact coefficient and reproducibility

All charges are distinct within each budget. Extra hits at good hulls
or potential marks there identify G, while a hit at a double hull
identifies B, assigned only once. None is an assigned pair. Thus the
number D of assignments to doubles is at most 2(k-g). For labels with
m at least three, the per-label cap m-1 is at most 2(m-2), giving
\[
 g-2(k-b)\le D\le 2(k-g),\qquad 3g+2b\le4k.
\]
Adding b at most k gives the result. The excluded case s at most two
satisfies the stated bounds directly.

Run `python3 -I run.py`. The finite checks use integers. In transitions()
bits 1,2,4 track the hull label and two other labels, and bit 8 records
whether the inputs share any additional label. Private additional
labels affect neither the projected output nor the cost, so this covers
arbitrary alphabets. The checks cover identification without a cross
match, intersection on the hull label, survival through a side input,
and the boundary penalty. The induction check above covers arbitrary
degrees after contraction. Finally optimize() computes the vertex
maximum of (g+b)/k under the derived inequalities by Fraction and checks
a matching nonnegative dual combination. The interval records this
relaxation value exactly. The structural reduction and charging argument
are mathematical proofs here, with the finite local and numerical
steps checked by the script.

The additional traversal() check takes finite closures to cover paths
of unbounded length in the branch fact. It projects onto L,B,C and
allows either presence or absence of a common hidden state at every
join independently. Before the fork (least common ancestor), and after
it, an off-path input projects to zero or L. A mandatory hull child
contributes L. The first closure computes possible parent messages at
a proper descendant fork, starting with a top parent lacking B and
passing the first hull child. The path closure retains only trajectories
on which B survives, recording whether C entered and counting L side
inputs up to two, excluding the fork itself. The top fork requires two
such inputs and a lower fork at least one. With no parent at a root
fork the identity transition is allowed by a zero projection with no
shared hidden state. The sets grow monotonically in a finite universe.
Allowing extra transitions can only add possible violations. The check
rules out C contact in every surviving trajectory satisfying the
required count.
