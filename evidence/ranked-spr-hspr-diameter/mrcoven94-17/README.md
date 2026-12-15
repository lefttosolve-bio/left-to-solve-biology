# An HSPR diameter interval 53 moves wide at F(1914) leaves

Let F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i). At n=F(1914),
mrcoven94-17 gives

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1862.

The lower witness is unchanged. This saves five moves on the
upper endpoint of [#917 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/917),
reducing the width from 58 to 53. Earlier widths were 59 in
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

## Where the five moves come from

Assume a pair needs at least 2n-(k+2) moves for k=1859. The
balanced graph of Section 2 has 2n-3 vertices and at most k
arc-disjoint cycles. Section 3 retains the separator, linkage
repairs and variable packing threshold of #917. We sharpen two
counts later in the proof.

### Which blocks can cost the most

Read one row for each strand. A block ends when the row can
exchange with two distinct strands of the same color. Set its
last gate aside. With z colors, each remaining block can then
offer at most z-1 neighbors. Call it dense if it offers at least
z-13. In the outer schedule at k=1859 we can charge at most
2,107 dense blocks per strand on average, using the more
expensive price T(k-1). We also allow 9,291 blocks per strand
on average at the lower price T(k-14).

The key is to use contacts in the first and last 16 dense
blocks of each row. At most 54 other colors can appear fewer
than ten times on either side, since each such color costs at
least seven of 384 possible omissions. For each other color,
m middle completions offer at least m+1 distinct strands. All
but at most two have two earlier and two later witnesses on
different strands from the one under consideration. The
three-contact restriction makes these interior symbols unique
across rows of one color. Section 4a finds one extra symbol if
needed, either inside a buffer or by using three repeated
contacts. It proves that this extra charge is also unique.

Inside a piece on at most k strands we count separately the e
colors on two strands that each cause two completions in a
given row. They cannot occur elsewhere in that row. Every
block misses at least max(0,e-1) colors. The program maximizes
the resulting price over e for each z and uses the exterior
packing reserve to cap z.

### Counting free slots at the birth of a tree component

Section 5 keeps permanent cuts so that each interval of the free
sign word rises and then falls. The height at a fixed gap can
only decrease. When a crossing at peak p installs a cut, both
adjacent intervals have maximum height at most P=p-1. This
continues to hold for all their descendants.

An interval with maximum M and end heights l,r has 2M-l-r signs.
Sum this identity across the intervals spanned by a group of
newborn trees. Pay twice the maximum of the interval containing
the fresh lock. At each crossed cut pay at most 2P minus twice
its height at birth. In reverse order of birth the heights
are at least 0,1,...,q-1 for q crossing groups, by disjointness
of their forest arcs. Section 5 handles simultaneous births
and locks crossing a new cut. The total cut charge is at most
q(2P-q+1). A single potential now pays for both the free slots
and the strict steps. At c=k the resulting vertex threshold
A(c) lies between 119 and 120 times F(c).

Section 6 supplies the simultaneous distance savings. Section 7
combines the estimates and covers every possible exterior packing
minimum a from 0 through k. The largest vertex bound occurs for
a=23. Dividing it by 2n-3 gives a value in [888142/1000000,
888143/1000000). This contradicts the required graph size and
gives distance at most 2n-(k+3).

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

The offline Docker run used lts-biology-run:ba0c7bb96b07 with only
run.py mounted read-only, one CPU and Python 3.12.16. The command
with timeout and python -I run.py took 19.251 seconds wall time.
All 823 bytes of stdout matched claim.json byte for byte. Both
-O and -OO exited 1 with empty stdout. A second run in the same
configuration used a shell to read the container's memory.peak
after Python exited. It took 16.309 seconds, returned the same
output and reported 42,004,480 bytes peak memory.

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
of [mrcoven94-16 #917](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/917),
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
