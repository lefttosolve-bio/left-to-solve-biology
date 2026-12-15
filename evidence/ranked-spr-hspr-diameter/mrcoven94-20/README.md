# An HSPR diameter interval 47 moves wide at F(1914) leaves

Let F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i). At n=F(1914),
mrcoven94-20 gives

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1868.

The lower endpoint is unchanged. The upper endpoint improves by
two moves over [#928 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/928),
which gave width 49 with upper endpoint 2n - 1866. The width was 51 in
[#925 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/925)
and the previous width was 53 in
[#923 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/923).
The width was 58 in [#917 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/917). Earlier widths were 59 in
[#913 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/913),
62 in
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

## Where the two moves come from

Assume that a pair requires at least 2n-(k+2) moves for k=1865.
Its balanced graph in Section 2 has at most k arc-disjoint cycles.
As in #928, contract an acyclic piece with at most k+32 inputs
to a hub, minimizing the packing number a away from the hub.
The parameter a bounds the cost to break cycles. It also leaves
at most k-a cycles for the closure of any such piece. Section 7
uses those two bounds together.

### Averaging the overlap of two path families

The separator construction compares a family R of r paths with
several other families Q, one at a time. We seek a single R path
whose removal leaves enough paths in the other families. In #928
the comparison charged each possible start of a shared segment.
We count both ends and average over local pairings in an acyclic
R flow. All comparisons use the same set of pairing choices.

After the splits of Section 3, a vertex with a single R visit can
supply just one end. At double visits the pairing is still free.
The proof groups double visits into chains joined by pairs of
parallel routes. Within a chain Q can follow the R path entering
on the shared arc. Exactly half the choices give two ends at the
exit, and the others give none. The average cost of the chain is
therefore one end. The verifier enumerates all pairing choices for
chains through length twelve and checks the resulting recurrence
using doubled integer costs. The averaging argument uses no random
sampling.

For example the feedback table at exterior packing 25 gives
11,527,831 arcs at the new k. The corresponding entry at the
previous k was 21,846,010.

### Counting portions of the two changing strands

Section 4d divides a row into at most three runs. In the middle
run two unstable strands can enter or leave the set of strands
being counted. Any two inside portions fit in a piece, even when
they are on the same strand.

For each stable strand the new finite check tracks possible
inside labels and the permutations obtainable with at most one
outside gate. Its 1,194 reachable states show that either two
inside portions suffice or there is a choice with three portions
and a stretch where both changing strands can switch together
from inside to outside. In the latter case, another strand's
constraints may already require both to be inside there. Such
overlaps reduce the count when the labels are combined. Otherwise
the stretch provides a place to cut with both strands outside.
The proof accounts for both savings, including the two end runs.

With refinement parameter l, this reduces the ordinary piece count
from 3+3(l-2)+2 to 3+2(l-1). The full allowance for changes remains
in the overhead. The estimate applies to both the inner and outer
recurrences. The whole-run alternative from #928 is still available
in the outer calculation.

### Final comparison

The program checks bands covering every a from 0 through 1865.
The largest vertex estimate occurs in the singleton band a=20.
Dividing by the required 2n-3 vertices gives a ratio in
[888992/1000000,888993/1000000). Hence no graph reaches the
required size under the assumption on distance. Integrality
gives the upper bound 2n-(k+3).

The previous improvements from #928 are retained, including local
charges for oversized pieces and the use of McCuaig's theorem
as stated in [Guenin and Thomas, Packing Directed Circuits Exactly,
Theorem 2.2](https://thomas.math.gatech.edu/PAP/pack.pdf#page=3).
The latter is a mathematical input. Its application to a directed
line graph bounds the number of feedback arcs by three when the
packing number is one. The verifier tests the translation on 512
small arc subsets.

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
and runs labelled breadth-first search through seven leaves. A bit
per source shape propagates all searches together, one layer at a time.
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

Additional checks enumerate contact rows on five symbols through
four two-option completions, including singleton contacts on both
sides. They test the interval intersection arguments for three
repeated contacts and check the variation formula for a slide
across tied signs and for an eligible replacement. The integer
potential and all cut price differences are checked through k.

The official offline Docker command used lts-biology-run:ba0c7bb96b07
with only run.py mounted read-only, one CPU and Python 3.12.16.
The run took 9.465 seconds wall time. All 823 bytes of stdout
matched claim.json byte for byte. Both -O and -OO exited 1 with
empty stdout. A second run with the same isolation used a shell
to read the container's memory.peak after Python exited. It took
12.013 seconds, returned identical output and reported 42,876,928
bytes peak memory.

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
of [mrcoven94-19 #928](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/928), which builds on
[mrcoven94-18 #925](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/925),
which extends [mrcoven94-17 #923](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/923),
based on [mrcoven94-16 #917](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/917),
which continues [mrcoven94-15 #913](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/913).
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
