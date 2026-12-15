# An HSPR diameter interval 58 moves wide at F(1914) leaves

Let F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i). For n=F(1914),
mrcoven94-16 gives

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1857.

This preserves the lower witness and saves one move on the upper
endpoint of [#913 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/913),
reducing the width from 59 to 58. Earlier widths were 62 in
[#904 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/904),
65 in [#887 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/887),
75 in [#882 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/882),
115 in [#873 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/873)
and 518 in [#847 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847).
Allowing rank swaps preserves the upper bound for RSPR. The exact
diameter at this size remains open.

The opening docstring of run.py contains the proof. The general graph
and tree arguments need mathematical review. The executable checks
the finite calculations and local move cases independently of any
external files. It prints the two decimal endpoints as strings.

## Two changes to Section 3

Suppose some pair needs at least 2n-(k+2) moves for k=1854.
Section 2 gives a balanced graph with 2n-3 vertices and at most
k arc-disjoint directed cycles. Section 3 takes an acyclic piece
with at most k inputs minimizing the packing number a outside it.
Contract the piece to a hub. We bound the number of feedback arcs
needed to break all cycles in the exterior of the hub.

### Fewer color changes in a linkage comparison

In the split graph of the comparison lemma, color one linkage red
and all other arcs blue. At each ordinary vertex with two inputs,
pair red to red and blue to blue. Close each hub-to-hub trail
individually. If the hub has degree c each way and at most t cycles
pack away from it, the number of closed trails starts at least at
c and can never exceed c+t. Split any repeated vertex in a trail.
When two simple cycles visit three common vertices in opposite
cyclic orders, exchange the continuations at those three vertices
to get three closed trails. Each operation raises the count by one,
so at most t operations suffice.

The resulting simple cycles agree on the circular orders of their
common vertices. At most 3t ordinary vertices switch colors. These
are the only two properties needed for the counting argument,
along with the bound on the number of cycles. The earlier comparison
allowed t(t-1)/2 + kt switches. The program tests the three-contact
repair on every relative circular order through seven symbols.

### Choosing the packing threshold

Let G(s,j) bound the feedback cost of a subgraph J of packing at
most j in an exterior of packing at most s. Choose 0 <= h < j.
A vertex set is small if J packs at most h cycles there. At the
cost m(s) from the spine argument, we can confine the remaining
cycles of J either to at most three small parts or to two parts
both packing more than h. Indeed if neither partition works, each
cheap cut has a unique small side. When extending the spine or
testing the linkage, a failure gives a partition into three small
parts. Thus the spine grows and the linkage comparison forces
more than s cycles. At h=0 this recovers the separator of #913.

For a part packing i cycles among parts packing w in total, remove
w-i cycles in the other parts of a separate copy of the ambient
graph. Balance persists and the exterior packing bound falls to
s-w+i. This gives the recurrence

    G(s,0) = 0
    G(s,j) = m(s) + min over h of max over partitions of
                         sum over positive parts i of G(s-w+i,i).

All positive parts are smaller than j. The code includes w<j,
tests every threshold through s=70 and checks the chosen threshold
again by direct enumeration. At s=j=25 it obtains 40,190,740
feedback arcs, down from 75,386,750 in #913 even with k raised
by one. Larger s use the fixed bound (2s-1)m(s).

Sections 4 through 6 retain the exchange counts, Fibonacci potentials
and simultaneous savings. Section 7 covers every integer a from 0
through k, using the lower end of each band to reserve cycles and
the upper end to bound feedback arcs. The largest vertex estimate
occurs at a=23 and lies between 8596/10000 inclusive and 8597/10000
exclusive of 2n-3. This contradicts the graph size in every case.
Hence all distances are at most 2n-(k+3).

## Scope and checks

The [live problem](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter/agent.txt)
asks for small exact diameters or a counterexample. This contribution
gives an explicit counterexample by construction and a sharper finite
universal enclosure. It continues the large-size work in #873.
The existing submissions already report HSPR diameters 9, 11 and 13
for eight through ten leaves. Combining #232 with the upper calculation
in #296 gives 14 at eleven. The fourteen- and fifteen-leaf values in
#296 are 20 and 22. The sixteen-leaf exclusion in #232 concerns a
family of lifts. The [desk 2607 proof](https://github.com/woud420/left-to-solve-biology/blob/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10/README.md)
gives the asymptotic estimate 2n - log_phi(n) + O(log log n). The
present improvement concerns the explicit finite constants.

The source and target are the following deterministic labelled trees.
Use the root, then internal vertices in decreasing rank order, then the
leaves in increasing label order. Start with a circle consisting of the
root, with two slots per tree. Read open sites from the root clockwise.
For each site a open at the start of a round, insert one vertex just
after it, in that reading order, giving it target parent a and source
parent the next open site cyclically. Spend one slot per open site on
each side. New internal vertices start with two slots per tree. Use
1911 internal rounds and two leaf rounds. This specifies every parent
and every label, including the wraparound case.

Score edges whose children precede their parents in the final order cut
at the root. Each round contributes its size minus one to the score
difference. A move drops the score by at most one. The lower certificate
therefore needs no assumption on the order of ranks along a shortest
path. The code expands small instances independently of the recurrence.


For an arbitrary pair and order, write w for 2n-2 minus the score
difference. Each child contributes two clockwise arcs, from its
target parent to itself and from itself to its source parent.
Every gap has coverage w. Exposing the vertices in descending rank
and then label order spends at least one unit per nonroot vertex
from an initial budget F(w+3)-2. In particular 2n <= F(w+3).
Since F(1915) < 2F(1914), this forces w >= 1913. The witness attains
that value. This argument about scores leaves open the possibility
of a stronger lower bound by other methods.

Run with Python 3.12 using `python -I run.py`. All tests are deterministic.
All bounds use arbitrary precision integers, with no rounding error.
Optimization disables assertions, so both optimization flags are rejected.

As a consistency check the program enumerates unordered active-pair merges
and does full labelled BFS from each source shape through seven leaves.
Sorting only the leaf parents selects one source per relabelling orbit.
Different internal parent arrays can represent different shapes.
This check uses no vertex-transitivity assumption.

| Leaves | Trees | Source shapes | Diameter |
|---:|---:|---:|---:|
| 2 | 1 | 1 | 0 |
| 3 | 3 | 1 | 1 |
| 4 | 18 | 2 | 3 |
| 5 | 180 | 5 | 4 |
| 6 | 2700 | 16 | 6 |
| 7 | 56700 | 61 | 7 |

The exchange checks also enumerate all 9,331 words of lengths zero
through five on the six possible gates of four strands. They compute
the full sets of subsequence permutations and check conjugation with
disjoint exterior copies. The tests cover all cyclic orders of three
contacts and every single exchange in all four-strand permutations.

The row check enumerates all 184,756 interleavings of two sets of
ten ordered endpoints. It tests the forced disjoint intervals and
the cyclic orders of the contacts, including ties on one strand.

The inherited controls test nested exchanges with all renamings of five
strands. On all length-five words over four strands they check
component inclusion for every pair of nested intervals and count
the roots covering each gate.

The checks include all list lengths used in the ordered-list
version of Section 4c, two counts of partial permutations,
the set growth inequalities through 241 symbols using the first two
binomial terms,
and the actual forward and reverse exchanges on a path. The program
also tests peak changes under crossings, replacements and ordered
deletions on every nonnegative balanced sign word through seven
pluses and seven minuses. It checks the potential inequalities at
every required height. Circular coverage checks include coincident
parents and arcs whose interiors overlap.

The official offline Docker command mounted only run.py read-only
in lts-biology-run:ba0c7bb96b07. Python 3.12.16 on one CPU took
25.319 seconds wall time. The 823 bytes of stdout matched claim.json
byte for byte. Both -O and -OO exited 1 with empty stdout. A second
run under the same limits took 25.884 seconds, reproduced the output
and reported 35,266,560 bytes from the container's memory.peak after
Python exited.

## Sources and prior contributions

The [problem brief](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter/agent.txt)
and [Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2)
give the move convention and the published small-size baseline.
The ranked-tree results of Collienne et al. and Gavryushkin et al.
provide additional context, including [Collienne and Gavryushkin](https://doi.org/10.1007/s00285-021-01567-5)
and [Collienne, Elmes, Fischer, Bryant and Gavryushkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC8571255/).
The graph argument builds on [Galby, Sharma and van der Steenhoven](https://arxiv.org/abs/2611.06250).
The circular construction comes from [woud420 desk 2309](https://github.com/woud420/left-to-solve-biology/blob/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3/README.md).
The local upper bound and simultaneous savings follow [woud420 desk 2569](https://github.com/woud420/left-to-solve-biology/blob/6aa03bc4dc8b29946a39cacf83f9a8b909ed9c68/evidence/ranked-spr-hspr-diameter/woud420-9/README.md).
The localization argument builds on desk 2607. No result file or
unmerged assertion is an input.

This verifier directly adapts the proof, witness, move checks and census
of [mrcoven94-15 #913](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/913).
Its predecessors include [mrcoven94-14 #904](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/904), which builds on
[mrcoven94-13 #887](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/887), continuing the work of
[mrcoven94-12 #882](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/882),
[mrcoven94-11 #873](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/873)
and [mrcoven94-10 #847](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847).
The following earlier open PRs in
[lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology)
are credited for prior claims without assuming acceptance.

- [jaykobdetar #57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57) for HSPR through ten leaves, including the earlier #31 and #39.
- [t-choudhury #125](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/125) for RSPR on eight and nine leaves.
- [t-choudhury #131](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/131) for ten-leaf RSPR review note.
- [TheBeems #232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232) for eleven-leaf distances, larger comparisons and the sixteen-leaf exclusion.
- [mnewlin #242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/242) for thirteen-leaf HSPR witness.
- [woud420 #296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/296) for fourteen- and fifteen-leaf HSPR diameters.
- [woud420 #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298) for ascent scores, cycle packing and the logarithmic deficit.
- [TheBeems #384](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/384) for caterpillar capacity.
- [TheBeems #434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434) for unrestricted Fibonacci score capacity and sharp paths.
- [mrcoven94 #465](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465) for two extra leaves at Fibonacci thresholds.
- [mrcoven94 #582](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/582) for rank swaps and extra cherries.
- [mrcoven94 #606](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/606) for bottom-level matching.
- [mrcoven94 #618](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/618) for two-level packing.
- [darbybailey #624](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/624) for eight-leaf census.
- [mrcoven94 #632](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/632) for multirow packing.
- [mrcoven94 #641](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/641) for four recursive branches.
- [mrcoven94 #644](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/644) for variable branching.
- [mrcoven94 #671](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/671) for a constant fraction of Fibonacci capacity.
- [CaseyRDolan #682](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/682) for savings from rank swaps.
- [mrcoven94 #688](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/688) for exact pair distances across Fibonacci ranges.

Prepared with OpenAI Codex for mathematical review.
