# An eleven-column bound for five-state perfect phylogeny

*Supplementary research note for independent review. Prepared with AI assistance for the [Left to Solve phylogeny team](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states).*

**Theorem.** Suppose a family of complete characters with at most five states per character has no perfect phylogeny, although every subfamily of at most seven characters has one. Among all such examples minimize, in order, the number k of characters, the number n of taxa, and the total number of states. Then

    8 ≤ k ≤ 11,      n ≤ 3k ≤ 33.

This is a bound on a smallest counterexample to seven-locality. It leaves open whether such a counterexample exists. It does not bound all inclusion-minimal obstructions. The proof uses neither a census of small trees nor a finite-search premise.

## Background and route

A character is a column partitioning the taxa into at most five nonempty states. A **block** is a nonsingleton state. A **gap** is a singleton state, also identified with its taxon. A **binary** column here means one with exactly two blocks, possibly also having gaps. A **display** is a tree with the taxa as distinct pendant leaves and the hulls of distinct states in each column vertex-disjoint. The hull of a set is its minimal connecting subtree. This is equivalent to a connected extension of every column to the tree. Grow the disjoint hulls through unassigned vertices one edge at a time. Conversely a connected extension contains the hulls. Attaching pendant labels and resolving vertices of high degree preserve disjointness. We can therefore take trees to be binary, meaning that each internal vertex has degree three.

Write F for the chosen minimum. Seven-locality means that every set of at most seven columns displays. Every proper subfamily of F displays, as does each proper restriction of the taxa. A column with at most one block is automatic and cannot occur. An **omission** means deleting one original column. When we count omissions admitting a property, existence of one witnessing display suffices. We count different omitted indices, never different trees for the same omission.

The starting points are [PR 1255, §2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1255) and [greenpendulum, PR 1284, §6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284) on gaps, marked tables and mergers. The count of compatible, incompatible and blocked marked tables builds on mettavector's desk work described in [PR 1290, §2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1290). The rigidity of binary columns, the selected edges and moving gaps use ideas of [Alex-Bouchet, PR 1359](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1359). The split, marker and partial-split arguments build on desk notes 22548, 22563, 22567 and 22577. We give all proofs needed here.

This extends [our previous twelve-column argument, desk 22590](https://github.com/mahdip72/left-to-solve-biology/blob/f3491cd8121f05cf95edf58104cf54b1b4f0c6aa/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-2.md). The new difficulty at twelve is that a singleton can change sides in one omission. A count that uses a unique placement everywhere would lose this case.

Section 1 gives k ≤ 13. We then exclude k = 12 and k = 13 together. Section 2 bounds the number of omissions admitting a split with one free singleton. Sections 3 and 4 use tree paths and the rank of quartet equations to show every original column has at least two singletons. Section 5 proves the corresponding split bound with two free singletons. This leaves only two-block columns with three singletons. Sections 6 and 7 exclude them by rooting the displays on large taxon sets and analyzing the selected edges on small ones.

## 1. Witness sets for partial splits

**Singleton cover.** Every taxon t is a gap somewhere. To recall the argument, form a graph on the other taxa with a clique of color j on each state of column j avoiding t. Keep parallel edges of different colors. This graph is connected. Otherwise display each component with t by taxon minimality and join the old neighbors of t at a common fork with a new leaf t. Only the t-state in each column can extend between components.

If t were never a gap, every color j would be needed for connectivity. In a binary display omitting j, the two other branches at the neighbor of t would separate the graph without color j, since each retained t-state uses that neighbor. Contract color j. The resulting connected graph has (|D| − 1) + (r − 1) vertices, where D is the state of t in j and r its state count. A spanning tree has |D| + r − 3 edges and needs all k − 1 other colors. Thus |D| ≥ k − r + 2 ≥ 3. Delete a leaf of a spanning tree of the original graph. It stays connected and t remains nonsingleton in every column. The same branch argument now contradicts the display of this taxon restriction. In particular n ≤ 3k.

**Gap merger.** Merging a particular gap into a particular block of a column i is possible in at most six omissions retaining i. The change strengthens the constraint and reduces the number of states. Thus the modified table is incompatible and has a failure on at most seven columns by minimality. These must include the changed column and each admitting omission. This reasoning is only used for a singleton added to a block.

**Marked split.** Let P and Q partition all labels, with at least two in each part. A tree displaying P | Q has a separating edge. At most one state per column crosses this edge, meaning it meets both parts. To mark P, replace Q by one new leaf carrying the unique crossing state in each column, or a fresh singleton if none crosses. In the latter case a whole state has been discarded. Thus the marked table still has at most five states per column. Mark Q symmetrically. A display exposing this split supplies both marked displays by cutting at the edge. Conversely, connect the two neighbors of the removed markers by one edge. In each column only the crossing state needs that edge and the marked paths let it use the join.

At k ≥ 9, for every such split χ there is a set of at most six original columns incompatible together with χ. Call this a **witness** for χ. A column with two states crossing the split suffices alone. Otherwise one of the two marked tables fails, since F does not display. It has fewer taxa, hence a failure on at most seven columns. Those original columns and χ already fail by the cutting argument. There are at most eight columns, fewer than k. By minimality in k some at most seven already fail. These include χ by seven-locality, proving the claim. In particular an omission admitting χ must delete a member of its witness.

**Induction.** Consider any additional partial split χ = P | Q | g₁ | … | gₘ with both blocks of size at least two and 0 ≤ m ≤ 3 singleton gaps. At k ≥ 14 every such χ has a witness of at most six originals. The base m = 0 was just proved. For m positive, put one gap into P or into Q, leaving all other gaps unchanged. Any tree displaying χ displays at least one of the two resulting columns. Take an edge between the P and Q hulls and see on which side the gap lies. Each resulting column has a witness of at most six originals by induction. Their union together with χ already fails. There are at most thirteen columns, fewer than k. Hence again at most seven fail, including χ.

**Counting leaves.** In a display retaining a column i with b blocks, contract its disjoint block hulls. Every leaf of the minimal subtree joining these block vertices is one of them. For each such block P the display admits the partial split isolating P from the union of all other blocks, with all gaps of i left free. A leaf is separated by an edge from the hull of all the others. This gives at least two block identities per omission, counted separately even for b = 2.

At k ≥ 14 the induction bounds each such identity by six omissions, so 2(k − 1) ≤ 6b. A column with a gap exists by the singleton cover and has b ≤ 4, impossible.

## 2. One free singleton

For the rest of the proof suppose k is 12 or 13. We call one side of an edge split a **clade**, with no root intended. We write + or juxtaposition for disjoint union, including adjoining a single label. A full split is **allowed** if no column has two states crossing it. Admission in two different omissions suffices.

### A move with two markers

Suppose two distinguished leaves m,r in a display have the same state or at least one of the two is singleton in each column. Project the other labels to the path between m and r by taking their nearest points. If there are at most two projection points, merge m,r to a new leaf z, keeping the common state or whichever state is active. With two singletons use a singleton. Attach z between the two projection points or at the sole point. Common states only shrink on the old tree. For an m-only anchor reaching the farther point the new route is contained in its old hull. For one reaching just the nearer point the extension is safe. A competing hull using the open segment would span both points and already meet the anchor at the nearer one. Reverse for r. A merged display always expands by placing the two markers in a cherry, meaning two leaves at the same fork.

### Eleven admissions are impossible

Consider any partial split χ = A | B | x, where each block has at least two labels. Suppose at least eleven omissions admit χ. We need this argument for both original and additional columns. Assigning x to one of the two sides gives a full split. A display admitting χ admits at least one of the two full splits. By §1 each has a witness of at most six originals. Thus each placement occurs in at least five different omissions, and both full splits are allowed.

A state meeting both A and B must contain x or have x singleton in its column. Otherwise one choice gives two crossings. On the A side consider the near table on A + x + r marking B, and the far table on A + z marking B + x. In each near column x,r agree or one is singleton. Merging them as above gives the far column. Use symmetric names on B. Placing x on B requires and suffices for a far A and a near B display. Similarly placing x on A requires and suffices for a far B and a near A display.

Let S_A be a witness of at most six originals for placing x on B. It contains every index whose omission admits this placement. There is an admitting omission of χ outside S_A, necessarily putting x on A. Its display gives a far B display on S_A and hence also a near B display on S_A. Consequently the far A table fails on S_A. Shrink S_A to a minimal failure of that marked table. It still contains every omission index putting x on B, so has at least five members. Obtain S_B symmetrically. Both sets have compatible near tables on their own side, by the same omissions outside the respective sets.

Call a column an A anchor if its x-state meets A but misses B. Some A anchor occurs in S_A, since otherwise the far A table would come simply from dropping x and renaming the marker. Every such anchor in S_A needs at least two states on A + x since its far column is essential and therefore nonvacuous. None of these states meets B, because placing x on B is allowed. Similarly for B anchors in S_B.

Choose an A-placement omission outside S_A retaining any specified B anchor β of S_B. At least eleven omissions admit χ and at most seven indices are forbidden. In the marked A display, β puts x and r together. Every β state on A avoids the x–r path and projects to a single point. There are at most three such states, since at least two are needed on B + x. There are at least three projections by the two-marker move and the incompatible far A table on S_A. Thus exactly three occur. Similarly every A anchor of S_A must use at least three B states and hence exactly two states on A + x.

In the chosen near A display name the three projection groups U,V,W in order from x to r. Try the merged leaf on the open segment between V and W. An r-only anchor can extend safely. So can any x-only anchor reaching V or W, by the same path argument. Failure on S_A therefore requires an x-only anchor touching just U and a second state spanning V and W. The latter cannot also touch U. As this column has exactly two states on A + x, after merging it reads zU | VW, where juxtaposition denotes union. Now try the segment between U and V. Symmetrically an r-only anchor must touch W and have a different state touching U and V. After merging, one label from each of these three intersections together with z gives two conflicting quartets in these two columns. This contradicts minimal failure on at least five columns in S_A.

### A six-omission bound

Every original column has at least four states. A binary column with at most one gap is excluded by the split arguments. A gapless three-block column cannot supply at least 22 leaves when the three full splits allow only 18.

Suppose now that an arbitrary one-gap partial split χ is admitted by at least seven omissions. For each original j, replace j by χ. The result is seven-local. A test of size at most seven involving χ uses at most six original columns, and some admitting omission retains all of them. The replacement decreases the total number of states, so the resulting family displays. This gives at least twelve admitting omissions, which we have just ruled out.

Thus any one-gap partial split is admitted by at most six omissions. This excludes a three-block column with one gap by the leaf count.

## 3. Four blocks and one gap

### Rigid omissions

Fix i with four blocks and gap x. In each omission j retaining i let
E_j consist of the blocks which can be isolated against the other
three ignoring x, in some display. This is equivalent to being a leaf
of the connecting subtree after contracting the four block hulls.
Every E_j has at least two members and each block occurs at most six
times. Thus the sum of |E_j| minus two per omission is at most two.
Let N be the number of rigid omissions, those with |E_j| = 2. Then
9 ≤ N ≤ 12. If R = k − 1 − N, the sum of the deficiencies of the four
block counts below six is at most 2 − R. Subtracting the R nonrigid
omissions, each block is a leaf in at least four rigid omissions.

For each rigid omission choose a binary display. Its connecting
subtree is a path, since the only two possible leaves are fixed.
Cut on the three bridges to get an order of the blocks up to reversal,
and four pieces with x assigned to one. The middle cut isolates the
two outer pairs against one another, ignoring x. Thus any given
unordered pair occurs as an outer pair in at most six chosen paths.

Call a state spanning if it meets at least two of the four blocks.
Any other column has at most one spanning state. Two such states
meeting a common block would both cross its endpoint cut in a rigid
omission retaining the column. If they meet disjoint pairs, each pair
would have to be consecutive in every rigid path retaining the column,
since overlapping intervals would use a common bridge. Those two
pairs would be the two outer pairs at least N − 1 ≥ 8 times.

### Local rules on the paths

A block h is exceptional if some column has both a spanning state
touching h and a different state containing x and a label of h.
Fix one such column per exceptional block. We use two consequences
of the two-marker move and joining three pieces at a fork.

1. If h is internal, its piece has no x and h is nonexceptional,
   then its labels have at least three projections onto the path
   between the two leaves marking its cuts. Indeed the two markers
   in any column agree or one is singleton. Two distinct active
   states would join h to opposite exterior parts, one of them
   reaching only x outside h by uniqueness of the spanning state.
   With at most two projections the markers could be merged and the
   h piece forked off, making h a third possible leaf.
2. For an end a–h whose two pieces lack x, some retained column c
   has a state F meeting exactly a,h among the blocks, missing x and
   meeting only a nonempty proper part of h. Otherwise mark the h
   piece using only its marker on the side opposite a. Any state
   newly needing that marker from a would contain all h, so would
   impose no local constraint. Two distinct states needing the
   fork would join h to opposite sides, making the a-side state
   partial in h. Thus one could again fork off h. This rule applies
   also to exceptional h.

In both uses of the fork, each of the two old exterior cuts had at
most one crossing state per column. Hence the only obstruction to a
single shared fork would be distinct states joining h to the two
exterior parts. With that excluded, all other hulls stay local and
the two unchanged exterior pieces attach at the new fork. A third
possible leaf contradicts rigidity, even if the other leaves change.

The following tests are necessary.

**Exceptional blocks.** For each exceptional h at most one rigid
omission may violate either of the following two rules, since a
violation requires deleting its fixed exceptional column.

* When h is an endpoint, x is in h. Otherwise both distinguished
  states would cross the endpoint cut.
* If the piece with x is at distance two from h, the intervening
  block must be exceptional. It suffices to consider h internal by
  the previous rule. The order is then a–b–h–d with x in a.
  The state joining x to h occupies the path between the b markers.
  It meets only h among the four blocks. The other distinguished
  state must join h to d alone, since going toward b would share a
  cut with the first state. A further state is needed for a, distinct
  from every b state since the unique spanning state was used.
  At most two states remain for b. Their hulls avoid its marker
  path, so there are at most two projections. By rule 1 above b
  is exceptional.

**Selected pairs.** Each chosen path has exactly one outer pair e
whose pieces lack x. Call e selected, and record its direction a–h
from the endpoint toward the inside. For each pair ever selected,
fix one witness c,F of rule 2 from one of its selections.

Whenever another block b intervenes between a,h with c retained, at
least two c states are needed on b. A single state covering b would
occupy its hull and meet F. There must also be a residual state on h
and a state on the fourth block, all distinct by uniqueness of the
spanning state. Hence both other blocks cannot intervene at once,
and if one does there are exactly two states on it and only one
on the fourth block. The identity of the intervening block b is
therefore fixed over all such omissions. Its two states avoid the
path between its markers since F occupies that path. Rule 1 implies
that b is exceptional or its piece contains x.

Consequently for each selected pair there is a choice of b among
the other two blocks such that in all but at most one path, the pair
is consecutive or separated just by b with b exceptional or containing
x. The possible violation is the omission of c. When there is no
retained nonadjacency choose either b.

**Both directions.** Suppose a pair is selected in both directions
and also occurs as the two endpoints of a path. Each direction's
witness must be omitted in that endpoint path, since both other
blocks intervene. Thus the two witnesses are the same column and
the same spanning state, which must be partial on both a and h.
There cannot also be a path with just one intervening block. The
witness is retained there and would require its spanning state, two
residuals, two states on the intervening block and one on the fourth,
exceeding five.

### Counting the paths

Consider the N chosen rigid paths, with N ≥ 9. Each of the four names occurs as
an endpoint at least four times. Each matching of outer pairs occurs
at most six times, by the one-gap split bound. Call a matching used if
it occurs. A path selects its outer pair on the side without the gap,
directed from the endpoint toward the inside. A pair is selected if
at least one path selects it.

We say a path costs a selected pair its allowance if it violates
that pair's fixed intermediary rule. In particular a path with the pair
as endpoints always costs its allowance. Likewise a path costs an
exceptional block its allowance when it violates either of that block's
rules. Each pair and each exceptional block have at most one allowance
of their own, since a violation requires omitting a fixed column.

### Two used matchings

There are at least two used matchings since N ≥ 9. Suppose first there
are exactly two. Name them G = AC,BD and H = AD,BC. Write lower case
letters for the multiplicities of the following paths.

| G | Number | H | Number |
|---|---:|---|---:|
| A–C–D–B | p | A–D–C–B | r |
| C–A–B–D | q | D–A–B–C | s |
| A–C–B–D | u | A–D–B–C | w |
| C–A–D–B | v | D–A–C–B | z |

The endpoint totals of A,B,C,D respectively are

    p+r+u+w,  p+r+v+z,  q+s+v+w,  q+s+u+z.

Each is at least four. Each matching has at least three paths. The
following table lists the only nonconsecutive occurrences for each
potentially selected pair. In the last two columns we give the
multiplicity and intervening block.

| Pair | Endpoints | First intermediary | Second intermediary |
|---|---:|---|---|
| AC | w | r via D | s via B |
| BD | z | r via C | s via A |
| AD | u | p via C | q via B |
| BC | v | p via D | q via A |

For a selected pair the endpoint count plus the smaller of the two
intermediary counts is at most one.

#### Exactly two selected pairs

Relabel so these are AC and AD. The gap is in B or D on G paths and
in B or C on H paths. We have u,w ≤ 1. If C and D are both exceptional,
C as endpoint in q,v and D as endpoint in s,z give q+v ≤ 1 and
s+z ≤ 1. The C endpoint total would be at most three. Thus, swapping
C,D if needed, D is nonexceptional.

The r paths cannot put the gap on the intermediary D for AC. Hence
r+w ≤ 1. The A total gives p+u ≥ 3, in particular p ≥ 2. Those p
paths force C exceptional by the AD rule, since the gap cannot be
in C. Hence q+v ≤ 1.

If B is nonexceptional, every s path costs either C its allowance
when the gap is on B, or AC its allowance when the gap is on C.
Adding the already spent q+v and r+w gives q+s+v+w ≤ 2, impossible.
So B is exceptional.

On each p path, a gap in D costs B its allowance. A gap in B costs
C its allowance because C is two steps away across the nonexceptional
D. Thus p ≤ 2. Necessarily p = 2, u = 1, r+w = 1 and q = v = 0.
The D total gives s+z ≥ 3. Now AD is selected in both directions,
from A in r,w and from D in s,z. This is impossible by the
both-directions rule since u gives endpoints and p an intermediary.

#### Exactly three selected pairs

Relabel so AC,BD,AD are selected. Then u,w,z ≤ 1. Arrange s ≤ r,
using the simultaneous swaps A,D and B,C if needed. The AC and BD
rules give s+w ≤ 1 and s+z ≤ 1. The D total gives q+u ≥ 3 and
hence q ≥ 2. By the AD rule p+u ≤ 1, so the A total gives r+w ≥ 3
and r ≥ 2.

On H paths only AD can be selected. The gap is in B or C, so the
r paths force D exceptional by the AC rule. The s,z paths cost D its
allowance. If B is nonexceptional every q path costs either D its
allowance as endpoint or AD its allowance since the intermediary B
lacks the gap. Together with s+z and u this contradicts the D total.
Thus B is exceptional. But C is nonexceptional, as otherwise each q
path with endpoints C,D would use an allowance of those two, giving
q+s+z ≤ 2 and again too few D endpoints.

Each r path costs B its allowance if the gap is in C, or D its
allowance across C if the gap is in B. Therefore r+s+z ≤ 2. This gives
r = 2, s = z = 0, w = 1 and p+u = 1. All allowances of B,D have been
spent on the r paths. Hence every p path has the gap in B and every
q,u path has it in D. So AC is selected from A in p,u and from C
in q. The w and r paths forbid both directions.

#### All four pairs selected

Arrange r ≤ s by symmetry. The AC and BD rules give r+w ≤ 1 and
r+z ≤ 1. Thus the A and B totals give p+u ≥ 3 and p+v ≥ 3, so
p ≥ 2. The AD and BC rules now give q+u ≤ 1 and q+v ≤ 1. By the
C and D totals, s+w ≥ 3 and s+z ≥ 3. In particular s ≥ 2.

If both C,D are nonexceptional, each p path costs AD or BC its
allowance since the gap cannot be in both intermediaries. This gives
p+u+v ≤ 2, contrary to the A total. Symmetrically at least one of
A,B is exceptional. Fix such an exceptional endpoint of the p paths.
If C is nonexceptional, each p path costs either that endpoint its
allowance or AD its allowance. Hence p+u ≤ 2, again impossible.
If D is nonexceptional, the same argument with BC gives p+v ≤ 2,
contrary to the B total. Thus C,D are both exceptional. Applying
the same reasoning on the s paths forces A,B both exceptional as
well. But each path then spends at least one of four allowances,
whereas N ≥ 9.

### Three used matchings

For a pair e let m_e count paths having it as endpoints. The two
pairs e,f of any matching satisfy |m_e − m_f| ≤ 1. Indeed m_e − m_f
equals the total endpoint count on the two names of e minus N. For
N = 11 or 12 use the upper bound six per name on both pairs. For
N = 9 use the lower bound four on both pairs. For N = 10 at k = 12
there is only one nonrigid omission, leaving total deficiency at most
one below six over the four possible-leaf counts. Thus each pair has
at least eleven possible-leaf occurrences before removing the
nonrigid omission, and at least nine rigid endpoints.

Each used matching has a selected pair with m ≤ 1, hence its two
counts total at most three. With all three used this forces N = 9,
each matching contributing counts one and two. The three doubled
pairs intersect pairwise, as they belong to distinct matchings. They
cover every vertex by the lower bound four on endpoint counts.
Therefore they form a star, say around A. The only selected pairs
are BC,BD,CD.

Consider the matching AD,BC. If it occurs six times it uses all
paths with endpoints in different pairs of that matching. These
include A–D–C–B and C–B–A–D. The selected pair BD has different
intermediaries on these two paths and already spends its allowance
on its endpoint occurrence, impossible.

By symmetry every matching occurs fewer than six times. Thus BC
has at least one occurrence with just one intermediary. Indeed it
occurs once as endpoints, twice as the middle pair when AD are
endpoints, and fewer than six times as an outer pair. It cannot
therefore be selected in both directions. All paths with outer
matching AD,BC select BC from the same endpoint, say B. At most
three such paths exist, two with endpoints AB and one with BD.
By symmetry all three matchings occur exactly three times. Each
selected pair uses both copies of the endpoint pair joining its
chosen endpoint to A. Hence the three directions have distinct
starting points, forming a cycle, say B to C, C to D, D to B.
This forces C–D–B–A and D–B–A–C. Their intermediaries for BC
are D and A respectively, again impossible with the allowance spent
on the endpoint occurrence. This completes the analytic exclusion.

## 4. Columns without gaps

Suppose i has b blocks, with b equal to four or five, and no gaps. Write m = k − 1, so m is 11 or 12.

### Possible leaves and the branching count

For each other
column j let E_j be the set of blocks H of i whose split H versus its
complement occurs in **some** display omitting j. Put

    L_H = |{j : H belongs to E_j}|.

We have L_H ≤ 6. In any one such display, take the minimal tree on all
taxa and contract each of the b disjoint block hulls to a vertex.
Every leaf is a block vertex. A block is a leaf exactly when its split
is exposed in that display. In particular |E_j| ≥ 2. We use the union
over displays separately for each omission, without assuming all its
possible leaves occur simultaneously.

Classify each block H as follows.

* It is **blocked** if some column has two distinct states crossing
  H versus its complement. Then L_H ≤ 1 since that column must be omitted
  whenever the split is exposed.
* Otherwise form its marked table on H plus one new leaf. For each
  column the marker carries the unique crossing state, or is a fresh
  singleton when none crosses. Call H **clean** if this table displays
  and **costly** if it fails.

Suppose H is clean and has degree two in the contracted tree in a display
omitting j. We can expose H in this same omission. To see this, contract
just the hull of H to a point v. Its two incident edges go to the two
exterior components. Add a marker leaf at v for H, marked by the same
rule, now keeping the exterior taxa. This displays the exterior marked
table with j omitted.

Indeed, for any one retained column a state using v must either cross
the split or join the two exterior components. There is at most one
crossing state, and a state joining both components already used both
incident edges before contraction. It therefore excludes a different
state using either edge. Exterior states confined to one component do
not need v. This check is separate for each column. Several different
columns may have states passing through v.

Glue this exterior tree to a display of the marked table on H by
removing the two marker leaves and joining their neighbors. Within each
column only its crossing state can need the new edge, and both marked
trees already provide its paths to that edge. This works also for i.
The other block hulls are unchanged and all their previously exposed
splits remain exposed. In particular H belongs to E_j. The construction
uses the marked table on H for the whole family, so it is available
for any choice of j.

Write C for the set of clean blocks. In a chosen display omitting j,
every member of C outside E_j must therefore have degree at least three
in the contracted tree. The number of leaves of a tree equals two plus
the sum of degree minus two over its branching vertices. Hence

    |E_j| ≥ 2 + |C minus E_j|,
    2m + sum over H in C of (m − L_H) ≤ sum over all H of L_H ≤ 6b.

Thus two clean blocks would require at least 32 in total, two blocked blocks permit at most 20, and one of each would require at least 27 while permitting at most 25. A clean block requires b = 5 by the same count.

If H is costly and belongs to E_j then deleting j makes its marked table display. Thus j is **essential** in this marked table. It needs at least two nonsingleton states, since a vacuous column cannot cause failure. Call H **active** in j whenever it has at least two nonsingleton states in the marked j column. Every active H needs a j block wholly in H, since at most one j state crosses the cut. Call such a block local to H.

### Small marked tables by linear algebra

In an incompatible marked table on t labels, let J be some set of
essential columns. Choose binary deletion trees T_j for j in J and
give them unit edge lengths. For each column j let U_j be the span
of the linear forms

    d(a,c) + d(b,d) − d(a,d) − d(b,c)

for all quartets ab versus cd forced by taking two labels from each
of two different states of j. The forms vanish on any display of j.
If a tree fails j, two state hulls meet, so two paths, one in each,
meet. Their endpoints give a violated quartet. On its positive-length
binary tree the corresponding form is nonzero, as its magnitude is
twice the length of the quartet's internal path. Thus evaluation on
the distance vector of T_j is nonzero on U_j and zero on every other
U_h for h in J.

For a proper subset I of J, all columns in I share a binary display,
so their joint span U vanishes on its entire edge-length space.
That space has dimension 2t − 3. Pendant lengths are recovered by
half the sum of distances to two leaves in the other branches at
their neighbor minus the distance between those two leaves. Internal
lengths are recovered by the half-difference of a cross sum and a
within-side sum on four leaves, one per incident branch. Hence

    |I| ≤ dim U ≤ binomial(t,2) − (2t − 3).

In particular a costly H has size at least three. For |H| = 3 or 4,
using t = |H| + 1 and J the L_H essential omissions gives L_H ≤ 2
or 4 respectively. Since L_H ≤ 6, the only way to have |H| < L_H
is |H| = 5 and L_H = 6. Call these blocks deficient.

Fix such a deficient H. Any five of the six indicated essential
columns have joint dimension at most six, and the five evaluations
on the corresponding deletion trees have rank five on this span.
Their common kernel there has dimension at most one. Each constituent
U_j has dimension at most two, since only one evaluation can be
nonzero on it. If it has dimension two it contains that same
one-dimensional kernel.

A marked binary column on six labels with no gap has dimension at
least three. In general two blocks of sizes a,b give at least
(a − 1)(b − 1) independent forms by fixing one label in each and
varying a second label in each. Every form then has a distance
coordinate between the two variable labels unique to that form.
Thus a marked binary column with at most one gap among these six
essential columns must have exactly one gap and dimension two.
Among all such columns at most two distinct gap labels occur.
Otherwise include three with distinct gap labels in one set of
five. The common nonzero kernel vector, viewed as a linear form,
would be supported on at most three labels, since each column omits
its gap in all its forms. It vanishes on every pendant-length
direction, so the sum of its coefficients incident to each label
is zero. On at most three labels this forces every coefficient zero.

### One clean block

Write C₀ for the clean block. Every omission j with C₀ outside E_j has
at least three costly leaves. For each such leaf H the marked j column
on H has at least two nonsingleton states. At most one crosses the cut,
so at least one j block P_H lies wholly in H. These are distinct for
different H. Also j has a block F spanning at least two i blocks.
Otherwise each j state lies in a single i block. The bound of five
states would then force j to equal i, contradicting minimality.

If j has a gap, this uses all five states. It has three local blocks
P_H, one spanning block F and one gap. Now F meets every i block.
It must meet the three selected H to give the second nonsingleton
marked state, and neither remaining i block can be covered by one gap.
Choose a selected H not containing the gap. Then H is partitioned into
P_H and its intersection with F. In every joint display of i and j an
edge of the bridge from P_H to F lies inside the hull of H, as seen by
taking a path to a leaf of F in H. Every other i block lies on the F
side since it meets F and its hull avoids H. Hence P_H is exposed as a
full split in all m − 1 omissions retaining i,j, impossible.

Thus all gaps are in columns j for which C₀ belongs to E_j. This gives
n ≤ 3L_{C₀} ≤ 18. But the four costly leaf counts sum to at least
3m − 2L_{C₀} ≥ 21. They are all at least three, and one is six.
A table on at most four taxa cannot have three essential columns in an
incompatibility, since a nonvacuous column on four labels forces one
binary tree. Hence the four costly blocks each have size at least four,
with one at least five by the dimension bound above.
Together with C₀ this gives n ≥ 19, a contradiction.

### An auxiliary lemma on at most one missing label per split

Suppose each nonvacuous column has two nonsingleton states and at most
one singleton. There is a common label r that is never singleton in
those columns, and the singleton labels that occur are distinct. If
every triple or smaller subfamily displays, the table displays.

Root at r. Each column asks for an edge cutting off a set A away
from r, or, when it has a singleton x, one of A and A plus x. Such
choices can be displayed together exactly when their sets are laminar,
meaning any two are disjoint or one contains the other. Sufficiency
follows by joining the sets in their inclusion hierarchy, with the
single leaves and the full set away from r adjoined.

Compare two columns after removing their at most two singleton labels
from both sets. Each remaining set is nonempty, since A always has
size at least two. If the two remaining sets are different, the
laminar relation is forced, by pair compatibility. It is either
disjointness or one specified containment. Enforcing that relation
only restricts individual choices, since at any label at most one
of the columns has an unknown membership. If the remaining sets
are equal and at least one column is fixed, all choices work. If
both are variable, the sets can differ only on the two singleton
labels. When the fixed memberships of the other singleton are 0
in both columns, they have the same lower option. When both are 1
they have the same upper option. In either case at least one column
must select the shared option, and this suffices. If the two fixed
memberships differ all choices work.

Form a bipartite graph with lower options on one side and upper
options on the other. A set occurring in both roles has separate
vertices for its two roles. Each variable column is the edge joining
its two options. The graph is a forest, since each edge flips a
distinct label and a cycle would have to flip every changed label
at least twice. At a vertex V of
degree at least two, no incident edge can be individually forbidden
to choose V by another column. Indeed any two incident edges together
force at least one selection of V. A column individually forbidding V has no option laminar with it. It is distinct from every incident edge and forbids V for all of them, giving a failing triple.

Orient each tree with at least two edges toward a vertex of degree
at least two and select the head of each edge. Every selected vertex
has degree at least two, and at most one edge at each vertex points
away from it, as required. For an isolated edge choose any option
permitted by the individual restrictions. If none existed, at most
two other columns would forbid its two choices, again a failing
triple. These choices give the desired laminar family.

### No clean block

Let p ≤ 1 count blocked blocks. Write d for the number of deficient
blocks and ε = sum L_H − 2m ≥ 0. Let J_B be the omissions with a
blocked member of E_j. There are at most p. Every other omission has
at least two costly members of E_j. Its column has at least two
local blocks and a spanning block, meaning a state meeting different
blocks of i. Indeed without a spanning block those two active members
would each require two local blocks and all other i blocks would
still need covering, exceeding five states.

Write G for the total number of singleton occurrences. The singleton
cover and the preceding bounds give

    2m + p ≥ G ≥ n ≥ 2p + sum over costly H of (L_H − 1 if deficient, L_H otherwise)
                    ≥ 2m + p + ε − d.

Write λ = 2m + p − G for the missing gap count and δ = G − n for
the repeated gap count. Thus λ + δ ≤ d − ε.

Call j ordinary if it is outside J_B and has two gaps. It has
exactly two local blocks on the two costly members of E_j, and
one spanning block F. To be active both those members must meet F.
If F misses an i block, that block consumes both singleton labels.
Otherwise each of the two local blocks needs a gap in its containing
i block. Indeed, without a gap there the bridge from the local block
to F would expose the local block as a full split. The cut lies in
that i block, and every other i block meets F on the far side.
This would expose a fixed split in every omission retaining i,j,
exceeding six. Thus on either active marked table the ordinary
column is binary with at most one gap and the marker in F.

Count incidences H in E_j for deficient H. There are 6d. The
ordinary columns contribute at most 2d + δ by the common-kernel
argument. Each such incidence needs exactly one marked gap since a gapless binary column on six labels would have dimension at least three. Their marked singleton labels must be singletons
of the original columns, in disjoint sets H. At most λ columns
outside J_B are not ordinary. They can contribute two incidences
each apart from the excess |E_j| − 2. Each column in J_B contributes
at most one apart from this same excess, since a blocked member
is present. Summing the excess once gives

    6d ≤ 2d + δ + 2λ + p + ε ≤ 4d + p − ε.

Thus 2d ≤ p − ε ≤ 1 and d = 0. Consequently λ = δ = ε = 0.

If p = 1 the sole omission in J_B must have a binary column with
three gaps, and all others are ordinary. Its other leaf is costly,
so one of its blocks must be local. Thus every column has at most
one spanning block, contradicting the two crossing states required
for a blocked block.

If p = 0 all columns other than i are ordinary and all singleton
labels are private. All i blocks are costly, of size at least three,
so none can be covered by two gaps. The spanning state meets every block, with one gap in each active block and vacuous marked columns elsewhere. On each costly marked table,
every nonvacuous column is binary with a single gap, with the marker
never a singleton, and all these gaps distinct. Choose H with
L_H ≥ 4, possible since the total is at least 22 across at most five
blocks. Every triple of its marked columns displays, since at least
one essential column can be deleted outside the triple. The
auxiliary lemma above gives a display of its
whole marked table, the final contradiction.

We now know every original column has at least two gaps.

## 5. Two free singletons

**Claim.** There is no original column i = A | B | x | y with two nonsingleton blocks A,B and singleton gaps x,y. Nor can an additional column of this form be admitted in eleven or more omissions.

### Counts and moves

Choose one binary display admitting i in each of N omissions. For an original i these are the N = k − 1 omissions retaining it. For an additional i take all admitting omissions, assumed to number at least eleven. There are at most twelve, since the two choices for x each have at most six omissions by §2. Choose one edge separating A from B in each display. Write AB when x is on A and y on B, and likewise AA, BA, BB. Let a,b,c,d count these four choices in the order AA, AB, BA, BB. A placement is available in an omission if some display and separating edge give it.

Each assignment of one specified gap occurs in at most six omissions by the one-gap cap. Hence each chosen marginal count is five or six, and each gap can change sides in at most one omission, with no changes when N = 12. In particular |a−d| and |b−c| are at most one and are zero for N = 12.

A placement is unblocked if no original column has two states crossing its split. Two admitting omissions suffice. Use the marked sides of a split as in the one-gap proof, with a marker r for the removed part. For a change between two unblocked placements differing on one gap, only the side losing the gap need be checked. It must merge that gap with its marker. On the other side the old marker can always expand to a cherry for the new marker and the arriving gap. We use the two-point move from the one-gap proof. If at most two points of the gap-to-marker path have labels branching off, the merge works. A projection group, consisting of all labels branching at one point on a path, is a clade when the path has just one off-path branch there, as in a binary tree. A clade here is one side of an edge split.

We also use a small size bound. On at most five labels, any failure has a witness of at most three columns. Replace columns by their quartet requirements. Inconsistent quartets on the same four labels already suffice. Two quartets on different four-sets having no common pair determine a unique binary five-leaf tree. Indeed of the five ways of adding the fifth leaf to the first quartet, three give the common pair on the second four-set, and one gives each other possibility. A third quartet suffices to rule out that tree. Otherwise the two-pair sets of the required quartets intersect pairwise. They have a common pair, since the only other possibility is a triangle of three pairs which would be pairwise disjoint as label pairs, needing six labels. A common cherry works. Consequently a placement available in at least four omissions cannot have both marked sides of size at most five. One marked side must fail, and its witness would have to contain all those omissions.

### Many mixed placements

First, no selection has m = b+c ≥ 9. Otherwise b,c ≥ 4, both mixed placements are unblocked, and we may take |B| ≥ 4 by the small size bound. Whenever we mark one side of a mixed placement, name its marker after the gap on the other side, so the two terminals on each marked tree are called x,y.

A separator is an original column in which x,y are in different nonsingleton states. Their other labels must be confined to the same side A or B. If one state met both sides, the other would cross with it in one mixed placement. Opposite attachments would likewise give two crossings. Call these A and B separators.

Suppose there are separators α on A and β on B. In at least m−2 ≥ 7 chosen mixed displays both are retained. In the marked B tree, α puts x,y together and β separates them using B labels. Thus B has at least two projections on x–y and each B state of α projects singly. Since |B| ≥ 4 and α has two anchors and at least two singleton states, its B labels consist of one block T and at most two singletons. No state can join A to B since one anchor already crosses. If T missed at most one label it would be a clade in all these displays, contradicting the split cap.

Write B = T + q + r. Its projection group containing T is T, T + q or T + r. Both enlarged forms must occur, since the one-gap cap bounds the combined occurrences of T and either enlargement by six. A group cannot meet both anchors of β. Thus their B labels are just q and r respectively. In β at least two states are needed on A by the same projection argument there. Its remaining state must be T. On the marked B tree the connected union of x–y and the two β anchor paths avoids T, by α and β respectively. Hence T itself is a clade in all seven or more omissions, impossible.

Now suppose there is no A separator. Then BB is unblocked, since a fixed crossing from A to B could not coexist with a separate anchor on A under both mixed placements. Of the chosen mixed omissions at most

    12 − (m + 2d) = 12 − N + a − d

can also admit BB, by counting assignments on B of both gaps. This is at most two, and at most one when m = 9. In all remaining mixed displays there must be at least three A projections on x–y, or one could merge the markers and get BB.

Take such an AB display. Moving x to the marker y must be obstructed by a column with x joined only to A and a different state spanning two A projections. If the x-state touched B it would already contain the marker. Here y must be singleton. A separate A anchor is excluded, a B anchor would block BA, and membership in the same state would permit the move in this column. No other state crosses A to B since BA is unblocked. The column has at most two B states. In a BA display retaining it, x and the marker are together, so B has at most two projections. Thus there must be a B separator. Otherwise AA is unblocked and the symmetric count gives a BA omission retaining this blocker and not admitting AA.

Fix a B separator β. In at least seven of the preceding mixed displays requiring three A projections, β is retained. Its at most three A states therefore project separately and are clades. All are singleton by the split cap, and the two anchors of β read xU,yV with U,V partitioning B. In every BA display retaining β and the AB blocker above, U and V must be the two B projection groups since they cannot share a projection. A reverse blocker obtained from a BA display not admitting BB gives the same two clades in AB displays. At least seven mixed choices retain all three columns. Indeed if m = 9, the chosen AA omission must delete β, so β is not one of the nine. This forces U,V singleton, impossible. If only the B separator is absent, the symmetric three-projection argument forces |B| = 3, also impossible.

### Minimize m among selections

Every chosen mixed omission now admits neither AA nor BB. Suppose 2 ≤ m ≤ 8. Both mixed choices occur. If both a,d ≥ 2, use one AB display. The attempt to move x to the exterior marker on A must be obstructed by a column with x anchored in A and a separate nonsingleton A state. Its y cannot be in a separate A state by BB. If anchored on B it blocks BA directly. If singleton it leaves at most two B states, and any BA display retaining it would permit AA by the two-point move on B. Thus every chosen BA omission must delete this blocker. Likewise the failure of AB to change to AA forces a blocker with y anchored in B and another nonsingleton B state, which every BA omission must delete. The two blockers must be the same column. It would have four nonsingleton states, impossible since the anchors preclude any further A–B crossing.

The only exception is N = 11, m = 8, a = 2, d = 1 up to symmetry, with b = c = 4. No chosen AA omission admits a mixed choice, or nine could be selected. Since AA is unblocked, moving the B-side gap to the marker in an AB display and a BA display gives two distinct blockers on B. Each has the moving gap joined only to B, a separate B residual and the other gap singleton, by the two mixed placements and AA. Each therefore has at most two A states. If BB were unblocked, a BA display retaining the y-blocker would admit BB by the two-point move on A. Hence the unique BB omission deletes a column with two distinct A anchors, one for each gap.

Take a chosen AA display retaining at least one B blocker. In its marked A tree consider the tripod with terminals x,y and the marker r. Write d_x,d_y,d_r for the respective counts of A projection points along its three open arms. The retained A separator gives d_x + d_y ≥ 1. Neither marker move giving a mixed placement is possible, so d_x + d_r ≥ 2 and d_y + d_r ≥ 2, counting the remaining gap as one further point on each path. Thus each of x–r and y–r has at least three projections of A alone. For instance if x–r had at most two, then d_y = 0 and d_x + d_r = 2, forcing d_r ≥ 2 and d_x = 0. This violates d_x + d_y ≥ 1 from the A separator. The other axis is symmetric. Both axes therefore have at least three A projections. This contradicts the retained B blocker, which pairs its active gap with r and has only two A states.

We have proved m ≤ 1. Thus a,d ≥ 5.

### Direct blockers of the mixed choices

With AA and BB unblocked there are exactly three possible types of column directly blocking a mixed choice by two crossings.

1. Separate states with x anchored in A and y in B.
2. Separate states with y anchored in A and x in B.
3. The state xy and a different state meeting A and B.

Indeed without a fixed A–B crossing both gaps must supply separate crossings. In its presence neither gap can be separately anchored on A or B.

In an AA display call the marked A side near and the marked B side far. Reverse sides for BB. In the near A tree take the tripod with terminals x,y,r. For each type one distinguished terminal is joined to A and the other two terminals are together as a separate pair. The distinguished terminal in types 1,2,3 is x,y,r respectively. In near B interchange x and y. For any type the numbers of states touching A and B sum to at most five. In type 3 the fixed crossing counts twice, balanced by omitting xy.

**Two different types cannot occur.** Suppose P,Q represent two types. At least eight same-side choices retain both. On each near tripod both distinguished arms are occupied, since each distinguished state avoids its paired path. Thus each column needs at least two states on each side.

Consider A and let X,Y be the A labels in the distinguished states of P,Q respectively. They are disjoint since the arms differ. Every residual A state R of P meeting Y is singleton. Indeed, suppose it is nonsingleton. There is at most one other A residual, and if present it must be a singleton q. Otherwise the column could not have two singleton states, since only one B residual slot remains. In the near tree R projects singly onto Q's distinguished arm, since it meets Y and avoids the paired path of P. There it cannot share a projection with X. Thus R, or possibly R + q, is a clade. In the far tree the marked P reads sX | R with the possible extra singleton q, giving the same alternatives. The full or one-gap cap contradicts eight such omissions. The same applies to Q residuals meeting X.

In particular each of X,Y has at most two labels. If |A| ≥ 5 they are both singleton, since two labels in Y would use both P residual slots leaving |X| ≥ 3. Then A minus X and Y is one state of both columns. Its hull avoids the entire near tripod by the two different paired paths and also avoids both anchor routes. In a far tree it avoids both marker-to-anchor routes. Thus it is a clade at least eight times, impossible. We have |A|,|B| ≤ 4.

If one blocker uses just two states on A its sole residual is singleton, so |A| ≤ 3. If both do, |A| = 2. Since each blocker uses just two states on at least one side, either one side has size two or both have size at most three. A size-two side is impossible, since putting both gaps there gives two marked tables on at most five labels in at least five omissions.

Hence |A| = |B| = 3. On each side one blocker uses two states and the other three. The former fixes two labels on its own arm and a single label on the other occupied arm. There are at most three marked near trees, according as those two labels attach together or in either order. Among at least eight same-side omissions retaining P,Q, four have the same orientation. Two give the same near tree, which therefore displays every marked column. The far table has only four labels and also displays globally by the small size bound, since that placement occurs at least five times. This contradicts incompatibility.

### Merging three markers

If type 1 is the only type present, AB is unblocked. Choose an AA omission retaining a representative and not admitting AB, possible since y can switch in at most one omission. There must be three or more projections of A + x on y–r. The x arm is occupied, so A alone has the same projection count. Since y,r are paired, at least three A states are necessary. A BB omission similarly requires three B states on x–r, too many. Type 2 is symmetric. Thus only type 3 can occur.

At least four AA choices do not admit BB, and conversely. In each, merging all three near terminals to one leaf must fail. Otherwise the opposite far tree expands to its near version by replacing its marker by a pendant subtree on x,y,r with x,y a cherry. Indeed at most one state per column connects to the rest of that tree. The only possible local conflict would require two terminals in a separate pair while the third connects to the exterior. These pair demands are exactly the three direct blocker types, and the sole possible demand is xy.

It follows that each such near tripod has at least three occupied points in total. With at most two, attach the merged marker between those points or at the only point. At most one state per column needs to extend to the marker. If it touches just the nearer point, any competing hull using the extension would span both points and already meet the anchor there. If it touches both, its hull already contains the join.

**No lone gap anchor with a competitor.** Suppose a column joins x to A only, with y singleton and a second A state. No other state can cross A to B by BB. There are at most two B states. In BB with this column retained, these avoid x–r. Choose a BB omission retaining it and not admitting AA, and additionally retaining a fixed representative C of type 3 if present. If no C exists choose the omission also not admitting AB.

Of the three or more occupied B points, at least two must lie on the y arm, since all project to at most two points on x–r. Thus adding y contributes no new projection. Without C we could merge x with r and obtain AB. With C, the r arm must be occupied, so there is just one point on it and none on the x arm. The xy pair of C now forces at least three B states.

Try merging the three terminals at the center. Only an anchor from y alone can be obstructed. The r arm has just one point, and a competing state reaching the center from the other occupied arm would have to hit that same point. A y-only obstruction requires x singleton, since a separate A anchor would be type 1 and a separate B anchor would block AA. This is the reverse lone anchor with an additional B state. In an AA omission retaining it and C and not admitting BB, the same argument forces three A states in C. This is impossible. The exclusion applies in all orientations.

**Final move.** Take an AA omission not admitting BB. Placing the merged marker at r must be obstructed. The obstruction can only come from a joint xy anchor touching A and missing B, with an A residual. In a BB omission retaining this column and not admitting AA, its B states avoid the entire tripod. The three or more occupied points force at least three B states, hence exactly two A states in this column. The argument works for every such joint anchor.

By symmetry obtain a joint B anchor of this kind. Take an AA omission retaining it and not admitting BB. Its A states avoid the whole tripod, giving exactly three occupied points. A joint A anchor obstructing the move toward r needs a residual spanning two points of the open r arm, since the anchor already contains x–y. Thus the three groups can be written U,V,W toward r, with only U possibly on a different arm.

As in the one-gap proof, merging between V and W can fail only through a joint A anchor touching just U with a residual spanning V and W. This gives sU | VW after merging. Merging between U and V on the open r arm then requires an r-anchor touching W with residual linking U and V. These two columns already give conflicting quartets. But at least five BB omissions display this merged table and one retains both. This finishes the two-gap exclusion.

### Consequence for all columns

Every binary column with two gaps would automatically have at least eleven admissions. This rules it out. Hence all remaining columns have five states. If an additional two-gap partial split were admitted in at least seven omissions, replacing each original by that split in turn would preserve seven-locality and decrease the total state count as in §2. We would get at least twelve admissions, a contradiction.

Thus every split with at most two free singletons has at most six admitting omissions. In particular a three-block column with two gaps would require at least 22 leaf occurrences, while its three possible leaf identities can supply only 18. We have reduced to a family in which each column has exactly two blocks and three gaps.

## 6. Large all-binary tables

### Frequencies and selected edges

For a fixed gap and a specified block of its column, at most six of
the k − 1 omissions retaining that column admit a separating edge
putting the gap with that block. Indeed the corresponding merger
strengthens the constraint and reduces the total state count. Some at
most seven columns fail, including the changed column and all possible
omitted indices. Every omission permits one side or the other, so each
side occurs at least five times. We need no uniqueness within an omission.

The two-by-two table of block intersections for two columns has at most
three occupied cells by pairwise compatibility. If exactly three are
occupied, with U and V the disjoint blocks, U is contained in the block
opposite V and V is contained in the block opposite U. Indeed if U had
a gap of the other column, assigning it to V in one of the at least
five omissions retaining that other column and allowing this choice,
also retaining the column of U, would fill the fourth cell.

For a missing column d, select a display of the other columns and one
separating edge for each. Minimize the number of retained columns whose
selected edge cuts both blocks of d, meaning both blocks have labels on
each side. The minimum is positive. Otherwise contract unselected internal
edges. The two hulls of d share no edge. If they meet at one vertex, split
the vertex to separate the incident branches used by the two hulls. All
selected splits persist and d displays too.

### Every column has a block of size at most three

Suppose d has blocks P,D both of size at least four. Let c supply a
selected edge cutting them both. Both rows of d in the c,d table have
a nongap of c. The three-cell rule prevents a cut through both rows if
there are three occupied cells. Hence each row meets exactly one block
of c. The two blocks so met need not differ.

Let M be the labels of P on the side opposite its c block. Define N
similarly for D. These are disjoint nonempty sets of c gaps, so one is
a singleton, say N = {v}. Call the side containing v S and the other
side T. Thus S contains no D label except v.

There must be a retained block F contained in S through v. Otherwise
move v to a subdivision of the selected edge. Every selected split has
one side L contained in S or T, including equality at the selected edge.
If L is in T, its split persists unchanged. For L contained in S let
the block on that side be H. It misses v by assumption. The split with
side L minus v still exists and separates H from its mate. One can keep
unsuppressed subdivisions during this operation. Every split treated
this way now has no D label on its indicated side and hence cannot cut
both blocks. This includes the selected split of c itself, for which we
take L = S. The number of offending selections has decreased.

Let F′ be the other block of the column f of F. It cannot meet D. If
it did, at least one of F,F′ would also meet P since |P| ≥ 4. If just F
met P the three-cell rule would give P contained in F, impossible as
P meets T. If just F′ met P the rule would give F contained in D,
impossible since F is nonsingleton. Four cells are impossible too.

Consequently all D except v are gaps of f. These use all three gaps,
so F′ contains the P labels in T. If F met P the three-cell rule
would force D contained in F. We have proved

    F = {v} ∪ V,     F′ = P ∪ (G minus V),

where G denotes the gaps of d and V is a nonempty subset of G in S.

Take any g in V. In every display retaining d and f, the path from g to v avoids the hull of P because P lies in F′. As v belongs to D and its hull avoids P too, the entire hull of D + g avoids P. Thus g can merge with D in all k − 2 ≥ 10 common omissions, contrary to §1.

### Rooting the displays

Write the blocks as A_i,B_i with A_i smaller, choosing arbitrarily in
a tie. Thus |A_i| ≤ 3 and |B_i| ≥ n−6. In any display of any subfamily
the admissible roots for i are the component R_i of the complement of
the hull of A_i containing the hull of B_i. Interior points of edges
are allowed. A root there puts every pair in A_i together below their
common ancestor with each single label of B_i. Equivalently, for every
a,a′ in A_i and b in B_i we have the rooted triple aa′|b.

These connected regions have a common point if they intersect pairwise,
by the subtree Helly property. One can subdivide every edge at its midpoint
and use the vertex sets of the regions. For a proof, temporarily root the
tree anywhere. Choose the deepest among the nearest vertices of the
regions to that root. Pairwise intersection puts this vertex in all
the regions by following root paths to an intersection with its region.

For any chosen separating edge let L_i denote the full set of labels on
its B_i side. The whole corresponding side subtree belongs to R_i. Thus
L_i meeting L_j suffices for the regions to meet. So does A_i contained
in L_j. Indeed the hull of A_i is then in R_j, and a short step outside
that hull toward the hull of B_i lies in both regions. Likewise if A_j
is contained in L_i. In particular disjoint regions imply disjoint B_i,B_j.
When n ≥ 10, both large blocks have at least four labels. If A_i,A_j
shared a label in this situation, each B would meet the opposite A since
at most three labels are gaps. The three-cell rule would force each B
into the opposite A, impossible. Therefore disjoint regions require at
least two distinct labels outside L_i and L_j, one from each A.
This is impossible for n ≥ 11 since |L_i|+|L_j| ≥ 2n−12.

#### The case n = 10

Suppose two regions are disjoint in a display of a subfamily. Their
large sides must have size four each, with exactly two labels x,y
outside, one from each small block. Thus L_i = B_i and L_j = B_j. Write

    A_i = U ∪ {x},     B_i = V ∪ Z,
    A_j = V ∪ {y},     B_j = U ∪ W,

with U,V,W,Z pairwise disjoint pairs. The two four-label sets B_i,B_j
are sides of edges in the display.

Move y to a subdivision of the edge separating B_i from its complement.
Consider any retained column e. If y is a singleton it moves freely.
If its block E meets B_i, its connections on the old tree only shrink.
If E is on the other side and its mate E′ lies wholly in B_i, the same
cut still separates the blocks, putting the new attachment outside B_i.
It remains to exclude the following pattern

    y ∈ E ⊆ B_j ∪ {x,y},     E′ meets both B_i and its complement.

Here E′ necessarily meets B_i since |B_i| = 4. If E meets A_i, then
E′ cannot also meet A_i. Otherwise putting y with B_i in an omission
retaining i,e cuts both E and E′. Thus E′ must meet W to have a label
outside B_i. If E also met B_j, the three-cell rule with j would force
A_j contained in E, impossible since E misses V. The only remaining
option in this case is E = {x,y}. Then E′ misses U, and it misses V too by assigning x to B_j while retaining e, since E′ meets W in B_j. This would require four gaps in e.

If E misses A_i, then E is contained in W ∪ {y} and meets both blocks
of j. Its mate cannot meet either block of j. Indeed the three-cell
rule would force one of B_j,A_j into E, and neither fits. Hence |E′| ≤ 3,
so e would have at least four gaps. This completes the move.

After the move the only four-label sides of edges are B_i,B_j. Indeed
the middle of the tree now has B_i, then y, then x, then B_j, suppressing
unlabelled degree-two vertices. Every edge internal to one of the two
four-label sides cuts off fewer than four labels there. Any new pair of
disjoint regions would therefore have these same large blocks. For any
column with large block B_i its small block must avoid y, since otherwise
it would share y with A_j in spite of their disjoint large blocks.
Likewise the small block opposite B_j must avoid x. Thus the midpoint
of the edge between the y and x attachments belongs to both regions
of every such pair. The modified display can be rooted as required.

### The rooted graph contradiction

For a set Y of at least two labels, make a graph on Y by taking the
clique of color i on A_i ∩ Y whenever B_i meets Y. Different colors
may supply the same edge. A family of the indicated rooted triples
displays exactly when every such graph is disconnected. In a display
the branches below the lowest common ancestor of Y separate it.
Conversely recursively separate the current set into graph components
and hang the subtrees below a new root. The two paired labels of any
required triple stay together until the third label separates. A tree
displaying all these rooted triples gives the unrooted columns, since
the lowest common ancestor of A_i has no B_i descendant, as witnessed
by any pair attaining that ancestor.

For n ≥ 10 all proper subfamilies admit such a rooting, whereas the full
family cannot. A connected graph on some Y therefore needs all k
colors in every spanning tree. In particular |Y| ≥ 13. If n = 13 no
small block can have three labels, since two edges of its clique could
be extended to a spanning tree with a repeated color. Then every large
block has at least eight labels. If n ≥ 14 the large blocks already
intersect in at least n−12 ≥ 2 labels. Hence in either case pairwise
intersection persists upon deleting any taxon, and every such restriction
has a rooted display. The connected graph forces Y to be the full taxon
set, since otherwise deleting an outside label preserves it. Now delete
a leaf of a spanning tree. Every remaining edge retains a witness in
its large block. The remaining tree is connected, a contradiction.

## 7. Eight and nine taxa

We have n ≤ 9. Apply the quartet dimension argument in §4 to the incompatible full table, in which every column is essential. A proper subfamily with k − 1 ≥ 11 columns gives 11 ≤ (n − 2)(n − 3)/2, so n ≥ 8. At n = 8 a fixed four-versus-four split is admitted in at most three omissions, since both marked tables have only five labels and the small size bound in §5 applies.

### Overlapping clades

Say a nontrivial clade is allowed if no original column has two blocks
crossing it. Occurrence in at least two different omissions suffices.
The following observation concerns allowed, nonnested clades K,L of
size at most four with

    |K ∩ L| ≥ 2,     |K ∪ L| < n−3.

When n = 8 we use this only for two triples. Write J = K ∩ L. In
**every omission admitting either clade one can expose J**.

Indeed each column has at least one block reaching outside K ∪ L,
since there are n−3 active labels. If both blocks meet J, a block reaching outside K ∪ L crosses both allowed cuts. Its mate must then lie wholly in J. Thus J is allowed too.
To expose J in a display admitting K it suffices to change the marked
tree on K and its exterior marker, preserving all retained columns.

If |J| = 3 then |K| = 4. In the marked table on J with one exterior
marker, any constraint pairs two members of J, with the third attached
to the exterior. Two different such pairs are impossible. The three J
labels give three occupied cells for their two columns, and the two
exterior-reaching blocks cannot be contained in the opposite internal
pairs as required by the three-cell rule. Thus the J table displays.
Collapsing J to one marker leaves only three labels in the K table,
which imposes no constraint. Glue at the marker to expose J.

If J is a pair, its two labels are unseparated, meaning no column puts
them in different blocks. Otherwise the block reaching outside K ∪ L
would meet J and its mate would have to fit inside the one remaining
label of J. Merge the two labels into a single one in the marked K
table, keeping their active state where applicable. A display expands
by making a cherry. With |K| = 3 there are only three labels after
merging. With |K| = 4 we have n = 9. On four labels a failure would
require two different quartet demands. Each uses the merged label, the
other two labels of K and the exterior marker. As the unmerged marked
table displays, they must use different single members of J. Otherwise
their shared member already witnesses a conflict.

In each of these two columns the marker-state contains at least three
of the five original exterior labels, since just three of the six active
labels are in K. The two marker-states therefore meet. Together with
the two other labels of K this gives the three intersections from the
three positions other than the merged label in two conflicting quartets.
These are three different cells, with the fourth being the cell of
the states at the merged label. The three-cell rule would force each
such state into the opposite block of the other column, impossible as
each uses a label of J that is a gap in the other column. This proves
the observation for K, and the same proof works for L.

In particular, suppose K,L are **original blocks** each occurring as
a clade in at least four omissions retaining its own column. Those two
sets of omissions intersect in at most one index. Indeed in a display
exposing K the block L crosses K. Its opposite block must lie on one
side of this cut. If outside, every member of K minus L is a gap of
the L column and must be placed with L, since the separating edge lies
outside K. If inside, use a gap outside K ∪ L, which likewise must go
with L. The indicated gap instead lies opposite L whenever L is exposed
as an isolated block. This gives the claimed bound by the one ambiguous
omission per gap. Hence the union would admit J in at least seven
omissions. Such two original blocks cannot exist.

### Prefer aligned placements separately

For any fixed gap the two possible assignments cover the k − 1 ≥ 11 retaining omissions with at most six each. Thus at most one omission admits both placements, even in different trees.

For each column i with blocks A,B and gaps x,y,z, choose a separating
edge in some display for each of its k − 1 retaining omissions.
Always choose an aligned placement, with all three gaps on one side,
if one is possible. **These choices are independent for different
columns.** We will return to simultaneous choices of edges only in the
last step.

If a preferred placement is mixed, one side has a solitary gap, say
x on A. Moving x to a subdivision of the separating edge would allow
an aligned placement with x on B. A retained column must prevent this
move. Its x-block has the form xU for a nonempty subset U of A,
since if it met the other side the move would only shrink its paths
on the old tree. Its other block must meet A or the new cut still
separates the blocks. It cannot also meet B, since then any placement
of x on B cuts both blocks in this column, contrary to the five
occurrences. Thus all B labels are gaps of this blocking column.
At least one of y,z is in the other block since |B| ≥ 2. If y is
there, x,y can both be on B only when the blocking column is omitted.
If |B| = 3 then both y,z are there, so **x is on B without being
solitary at most once**. In particular the reverse solitary placement
occurs at least four times.

At n = 8 let |A| = 3, |B| = 2. No gap can be solitary on B since the
reverse placement would expose a four versus four split at least four
times. Suppose some gap x is solitary on A. Let a_t count the placements
with gap t solitary on A, and m_A,m_B the two aligned counts.
By the blocker test, say m_B + a_z ≤ 1. We have

    5 ≤ m_A + a_t ≤ 6    for each t.

Thus m_A ≥ 4. At m_A = 4 each a_t is one or two and m_B = 0, giving
at most ten placements. At m_A ≥ 5 the sum of all counts is at most
m_A + 3(6−m_A) + 1 ≤ 9. So every preferred placement is aligned.

At n = 9 consider first |A| = 4, |B| = 2. A solitary gap on B would
require four gaps in its blocker. The same calculation therefore rules
out every mixed placement. In the remaining case |A| = |B| = 3, a
mixed placement with x solitary forces both directions of x solitary
at least four times each. In each direction the number of placements
with x on that side but not solitary is at most one. Thus the blocks

    K = A ∪ {x},     K′ = B ∪ {x}

are clades in at least four chosen placements each. At most two chosen
placements are aligned.

Choose blockers for both directions, writing their blocks and gaps as

    c = xU | yzV | B gaps,       U,V partition A,
    h = xP | yzQ | A gaps,       P,Q partition B.

Here juxtaposition denotes union and all indicated parts are nonempty.
In every omission retaining c,i, the c edge cuts A, so the three B gaps
must all stay together. Thus c has at least ten preferred aligned
placements. By the alternatives just proved all k − 1 are aligned.
Likewise for h. Their original blocks R = yzV and R′ = yzQ therefore
occur as clades at least five times each.

They overlap on y,z. The overlapping-clade observation forces
|R ∪ R′| ≥ 6, hence V,Q are pairs and U,P are singletons. Moreover
some column separates y,z. Otherwise the same pair-merging proof for
the marked four-label clades R,R′ would expose their common pair in
at least nine omissions. That proof for a pair uses only that the
pair is unseparated. The same argument limiting common indices applies since three labels remain outside the union.

Both blocks of a column separating y,z lie in R ∪ R′. A block reaching
outside would force its mate into the intersection, impossible as
before. Thus the six labels of the union are exactly its active labels.
By the two allowed cuts, neither block can meet both V and Q, since
then its mate would have to lie entirely inside the pair y,z. So up to
interchanging y,z the column is

    e = Vy | Qz | x,U,P as gaps.

If e has only aligned preferred placements then Vy is a clade at least
five times. It overlaps K on V with union of size five. If e has a
mixed placement, let its frequent solitary gap be t. For t in {x} ∪ U
use the clade Vy ∪ {t}, exposed at least four times, against K. Their
intersection is a triple and their union has size five. If t belongs
to P instead, use the symmetric comparison Qz ∪ {t} against K′.

In each comparison the two chosen sets of occurrences have at most one
index in common. Indeed exposing K puts **both** x and the label of U
with Vy in e. The block Vy crosses the K cut, while Qz lies outside.
The clade of e used in the comparison puts at least one specified
member of this pair on the other side. The argument for K′ is symmetric.
Thus the overlapping-clade observation gives at least seven occurrences
of the intersection, a contradiction. This proves that at n = 9 too
every preferred placement is aligned.

### Simultaneous repair

Every original block now occurs as a clade at least five times. In
particular no two distinct original triples share two labels, and at
n = 9 no two distinct original four-label blocks share three.

Take a display and selected separating cuts for the omission of d,
minimizing the number of distinct selected cuts that cut both d blocks.
The number is positive as before. Fix such a cut S | T. Consider
**all** retained columns separated by this cut. No one has an aligned
placement here, since that would isolate an allowed original block.
Each has a solitary gap on one side. We first show that on each side
there is at most one possible solitary gap label.

On a side of size four the block accompanying a solitary gap is a
triple, uniquely determined since two different triples would share
two labels. On a side of size five the block would have four labels,
so n = 9 and again there is uniqueness.

Consider a side S of size three. Each column separated here uses a pair
in S and a block H of size n−5 in T, since every placement is mixed.
Each such block meets at most one d block. Indeed its own clade is
allowed and the opposite side of S | T meets both d blocks.

For n = 8 the triple H has at most one active d label. If it had two
from one d block, that block also meets S, so would be a different
triple sharing two. For n = 9 the four-label H has at most two active
d labels, by the analogous comparison with a different four-label
block. Thus in either case H contains at least two d gaps and S contains
at most one. If S has no d gap, the only possible pair within S is its
two labels of the same d block. If S has one gap, all choices of H
contain both d gaps in T. At n = 8 this determines their triple. At
n = 9 each H must take two labels from a single four-label d block,
since a triple sharing two with H would violate the overlapping-clade
observation. That four-label d block has just three labels in T, so
two candidates H would share at least three labels and again coincide.

Two columns with the same block H cannot have different intersecting
opposite blocks. In every joint display the union of the latter blocks
has a connected hull disjoint from H, since their hulls intersect.
A label of the second block outside the first could therefore join the
first in at least ten omissions, contradicting the merger cap. Since any two
pairs in S intersect, this proves the required uniqueness in size three.

Now move the solitary gap on S, if present, to a new subdivision of
the S | T edge, and do likewise on T, with the two subdivisions in
their original side order. For every column separated by S | T select
the cut isolating the block on its solitary side. This cut exists by
the move and is allowed, so it does not cut both d blocks.

For any other retained column, its old selected cut has a side L
properly contained in S or in T, say S. Write E for its block in L
and E′ for its mate. If x was moved on S, it cannot belong to E.
Otherwise use a column i with x solitary on S, writing S = A ∪ {x}
and T = B ∪ {y,z} in that column. Then E contains x and an A label,
and E′ meets A since S | T did not separate E,E′. It also meets T
since T has at least four labels when |S| ≤ 5 and n = 9, or when
|S| ≤ 4 and n = 8. Indeed these are all possible solitary side sizes.
Hence E,E′ would both cross the frequently occurring aligned cut
isolating A, impossible.

Consequently the side L with the moved label deleted remains a
separating side, with at least the two labels of E. It cannot acquire
a new crossing of both d blocks since T already contained labels of
both. The same verification applies on the other side. Each old
selected cut different from S | T thus contributes at most one new
offending cut, and S | T contributes none. The minimum decreases, the
final contradiction.

## Conclusion

The two possible sizes k = 12 and k = 13 both lead to contradictions. Together with §1 this leaves k in {8, 9, 10, 11} for a smallest counterexample. The singleton cover gives n ≤ 3k ≤ 33. No new lower-bound example for f(5) is asserted.
