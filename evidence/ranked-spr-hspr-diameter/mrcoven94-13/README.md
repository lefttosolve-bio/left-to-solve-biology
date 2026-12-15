# An HSPR diameter interval 65 moves wide at F(1914) leaves

For F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i), put n=F(1914).
The interval for mrcoven94-13 is

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1850.

This saves 10 moves on the upper endpoint of mrcoven94-12
([2n-1915, 2n-1840]), 50 on [#873, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/873)
and 453 on [#847, mrcoven94-10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847).
The lower endpoint stays fixed. Section 1 of run.py explains why even
a different pair of trees cannot improve it using the same linear-order
score. The exact diameter remains open. Allowing rank swaps preserves
the upper bound for RSPR.

The opening docstring of run.py contains the mathematical proof.
The executable part checks the finite calculations and local moves.
The general graph and tree arguments require mathematical review.
The only input to the verifier is its own source.

## Where the ten moves come from

Suppose some distance is at least 2n-(k+2) for k=1847. Section 2
represents the pair as a balanced directed graph on 2n-3 vertices.
The cherry contractions give at most k arc-disjoint cycles. Among
acyclic pieces with at most k inputs that avoid the root, minimize
the maximum number a of cycles packed outside. We use a twice.
It limits the number of arcs that must be cut to make the graph
acyclic. It also leaves a budget of only k-a cycles when closing
any piece by exterior paths after reserving a exterior cycles.

Three estimates change relative to mrcoven94-12.

1. **Return paths in Section 3.** Each group gets its own segment
   of the spine. Select a group with the most surviving paths and
   compare its entire linkage with each of the others. Empty groups
   are harmless. For total s and g groups the largest size r lies
   between ceil(s/g) and min(L,s). The bound on paths consumed in
   one step is convex in r, so two integer evaluations suffice.
   The verifier replays each chosen length and group count through
   all removals. For a=27 the feedback bound is 419,427,099 arcs
   before cutting out the root and selected pieces.
2. **Longer paths in Section 4c.** In addition to the two exceptions
   in Section 4b, the program tries thresholds that can leave up
   to 2d exceptions. Partition a run whenever the component of the
   chosen strand reaches outside the allowed set. If the same list
   of m intermediate strands appears in 2m+1 disjoint parts, one
   edge per part gives a forbidden exchange. Counting these lists
   costs more per run but reduces the recursive argument by d+1.
   This permits multiplicities of 1,360 in the inner estimate and
   1,320 in the outer estimate.
3. **Tree components in Section 5.** Count free slots at the birth of
   each tree component. The old cut estimate now pays for levels
   one through three. For higher levels, follow a peak of the
   free-sign word until it disappears or changes height. A single
   fixed cut works throughout that time. At most p+2 relevant birth
   graphs can cross it at height p. A slot whose graph misses that
   cut has a separate charge to its own lock. One integer potential
   pays for both counts.

Section 6 supplies simultaneous savings from disjoint oversized
pieces. Section 7 combines the bounds over every possible a in
0 through 1847. Each band uses its lower endpoint to reserve cycles
and its upper endpoint for feedback. The largest vertex bound occurs
at a=27 and lies in [0.9695, 0.9696) times 2n-3 by integer division.
This contradicts the required graph size, so every distance is at
most 2n-(k+3).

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

The inherited controls test nested exchanges with all renamings of five
strands. On all length-five words over four strands they check
component inclusion for every pair of nested intervals and count
the roots covering each gate.

The checks include the ordered lists of every length used by
Section 4c, the two independent counts of partial permutations,
and the actual forward and reverse exchanges on a path. The program
also tests peak changes under crossings, replacements and ordered
deletions on every nonnegative balanced sign word through seven
pluses and seven minuses. It checks the potential inequalities at
every required height. Circular coverage checks include coincident
parents and arcs whose interiors overlap.

With only run.py mounted read-only, the one-CPU offline Docker image
lts-biology-run:ba0c7bb96b07 ran Python 3.12.16 in 9.09 seconds wall
time. The single stdout line was 823 bytes and matched claim.json
byte for byte. A separate replay under the same limits read 34,537,472
bytes from the container's memory.peak after Python exited. Both -O
and -OO exited 1 with empty stdout.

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
of mrcoven94-12, continuing the work of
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
