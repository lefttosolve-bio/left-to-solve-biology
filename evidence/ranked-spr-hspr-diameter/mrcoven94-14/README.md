# An HSPR diameter interval 62 moves wide at F(1914) leaves

Let F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i). For n=F(1914),
mrcoven94-14 gives

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1853.

This narrows the width from 65 to 62, keeping the lower witness
from [#887 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/887).
The upper endpoint saves 3 moves over #887, 13 over
[#882 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/882),
53 over [#873 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/873)
and 456 over [#847 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847).
Allowing rank swaps preserves the upper bound for RSPR. The exact
diameter at this size remains open.

The proof is in the opening docstring of run.py. Its general graph
and tree arguments need mathematical review. The executable part
checks the finite calculations and the local move cases using only
its own source. It prints the two decimal endpoints as strings.

## How the upper bound changes

Assume some pair needs at least 2n-(k+2) moves for k=1850. Section 2
encodes the pair by a directed graph with 2n-3 vertices. The cherry
contractions imply a maximum packing of at most k arc-disjoint cycles.
Section 3 uses a minimizing acyclic piece with at most k inputs. Write
a for the maximum number of cycles packable outside this piece. Any
such piece can be closed with packing at most k-a. The minimizing
piece also gives a bound on the arcs needed to break all cycles.

Sections 4 and 5 make four changes to the counts in #887.

1. When two strands of one color become available to a fixed strand
   in a time block, select one of them as a contact. After trimming
   two contacts at each end of each row, a common strand in different
   rows would force two incompatible cyclic orders. This reduces the
   outer block bound from (7(k-1)+1)h to (5(k-1)+1)h for h strands.
2. Within a block, mark the first gate at which the component of the
   fixed strand reaches outside its permitted set, then restart.
   For paths via one or two exceptional strands, short_paths checks
   all 16 choices of path and gate order. Six successive paths from
   the same stable strand force a forbidden exchange. In every
   surviving sequence of five, at least two outside gates occur
   before the end of their path. The terminal interval before each
   corresponding mark omits at least one strand, so it costs less.
   Section 4b also bounds the number of strands that can start these
   paths when only one side of the interval provides an exchange.
3. For more exceptions, group paths by the set of intermediate
   strands. A succession of connected gate sets on q symbols
   generates every permutation within 4q^4 blocks. The proof uses
   the growth of reachable sets under translations. This replaces
   the factorial count for large thresholds and permits multiplicities
   1470 and 1430 in the inner and outer estimates.
4. Count low free slots at the birth of tree components together
   when their new locks share a location. A deletion paying for
   births on both sides contains two distinct peaks of height at
   least two. Each pays for its own side. The second potential can
   therefore start with zero cost at height one. Levels five and
   above use the lifetime of a peak as in #887.

Section 6 gives simultaneous savings from disjoint oversized pieces.
Section 7 checks the full range from a=0 through a=k using the lower
end of each band to reserve cycles and the upper end to compute the
feedback bound. The largest vertex estimate, at a=27, is at least
9693/10000 and less than 9694/10000 of 2n-3. This contradicts the
graph size, leaving every distance at most 2n-(k+3).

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
the set growth inequalities through 241 symbols,
and the actual forward and reverse exchanges on a path. The program
also tests peak changes under crossings, replacements and ordered
deletions on every nonnegative balanced sign word through seven
pluses and seven minuses. It checks the potential inequalities at
every required height. Circular coverage checks include coincident
parents and arcs whose interiors overlap.

With only run.py mounted read-only in lts-biology-run:ba0c7bb96b07,
Python 3.12.16 completed the one-CPU offline run in 24.339 seconds
wall time. Its 823-byte output matched claim.json byte for byte.
A second run under the same limits took 33.561 seconds and read
34,988,032 bytes from the container's memory.peak after Python
exited. Both -O and -OO exited 1 with empty stdout.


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
of [mrcoven94-13 #887](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/887), continuing the work of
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
