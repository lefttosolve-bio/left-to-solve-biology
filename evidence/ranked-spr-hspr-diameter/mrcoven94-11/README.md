# An HSPR diameter interval 115 moves wide at F(1914) leaves

Let F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i). For n = F(1914) I obtain

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1800.

The 400-digit endpoints in claim.json enclose the diameter. This lowers
the upper endpoint of [#847, mrcoven94-10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847)
by 403 moves at the same n. The lower bound is unchanged. Adding rank
swaps can only shorten paths, so the upper bound applies to RSPR too.
The exact diameter at this size remains open.

The numerical result depends on the combinatorial proof in the opening
docstring of run.py. The arithmetic is exact. The program checks the
recurrences, the local move rules and finite controls. A reviewer must
check the universal arguments, including the packing and routing lemmas.
The large trees are given by a deterministic decoder. Exhaustive BFS
on that instance is infeasible.

## Changes from #847

For any ordered pair put d = 2n minus its HSPR distance. To contradict
d <= k+2 it suffices to show that its directed graph would have too few
vertices to accommodate the required 2n-3. Section 2 bounds the maximum
cycle packing by k using lowest-cherry contractions.

1. **Feedback arcs.** In Section 3 the number of color changes between
   successive intersections of two cycles is positive and even. Counting
   starts of red runs gives a sharper bound on how many paths intersect.
   After i cycles are removed we use packing bound k-i and sum the losses
   across rounds. This permits L = 2(floor(21(k+1)^2/10)+1) and
   p = ceil(7(k+1)/4), versus 40(k+1)^2 and 2(k+1) in #847.
2. **Counting across strands.** Section 4a ends a block on the first
   repeated color among the available neighbours of one strand. Three
   independent exchanges in opposite circular orders would split two
   circuits into three. The argument trims four choices from each end of
   a row to handle time intervals that overlap across different strands.
   With h cuts there are at most (9(k-1)+2)h initial blocks in total.
3. **A recurrence for one strand.** Section 4b cuts off the shortest
   prefix and suffix seeing b-1 neighbours. The two tails reduce the
   parameter by two. At most two neighbours in the middle lack copies
   of their exchanges on both sides. Shortening the middle a second
   time bounds the number of pairs needing protection independently of
   b. The implementation tries integer choices 1 through min(14,b-1).
   Each is a sufficient estimate.
4. **Counting tree components.** In Section 5 the number of free slots
   at the birth of a tree component equals the number of its remaining
   internal vertices. Two extra slot potentials bound that count. One
   pays for cuts between plus and minus signs and the other counts
   slots at heights 46 and above. Section 6 gives the simultaneous
   move savings for disjoint oversized pieces.

For k=1797 the feedback estimate is h=307101300262802. Sections 4 and
5 compute T and A using just the packing ceiling and integer recurrences.
Counting remainders and full blocks separately gives the necessary bound

    2n-3 <= 1+h((9(k-1)+2)(T(k-1)+1)+(k-2)A(k)).

The right side lies between 96% and 97% of 2n-3. Consequently d <= 1799
is impossible for every pair. At k=1798 the same estimate is between
155% and 156%. These are direct comparisons at two integers. No
monotonicity in the feedback parameter or numerical approximation to
the golden ratio is needed.

## Scope and checks

The [live problem](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter/agent.txt)
asks for small exact diameters or a counterexample. This contribution
gives an explicit counterexample by construction and a sharper finite
universal enclosure. It continues the large-size work in #847.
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

With only run.py mounted read-only, the isolated one-CPU Docker image
lts-biology-run:ba0c7bb96b07 ran Python 3.12.16 in 14.041 seconds
wall time. Its sole stdout line was 823 bytes and matched claim.json
byte for byte. A separate replay under the same limits read 33,796,096
bytes from the container's memory.peak after Python exited. Both -O
and -OO exited 1 with empty stdout.

## Sources and prior contributions

The [problem brief](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter/agent.txt)
and [Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2)
give the move convention and the published small-size baseline.
Related ranked-tree work includes [Collienne and Gavryushkin](https://doi.org/10.1007/s00285-021-01567-5)
and [Collienne, Elmes, Fischer, Bryant and Gavryushkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC8571255/).
The graph argument builds on [Galby, Sharma and van der Steenhoven](https://arxiv.org/abs/2611.06250).
The circular construction comes from [woud420 desk 2309](https://github.com/woud420/left-to-solve-biology/blob/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3/README.md).
The local upper bound and simultaneous savings follow [woud420 desk 2569](https://github.com/woud420/left-to-solve-biology/blob/6aa03bc4dc8b29946a39cacf83f9a8b909ed9c68/evidence/ranked-spr-hspr-diameter/woud420-9/README.md).
The localization argument builds on desk 2607. No result file or
unmerged assertion is an input.

The verifier adapts the proof, witness, move checks and census in
[mrcoven94 #847](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847).
The other 20 open contributions in [lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology)
at the time of comparison follow. The numbers identify GitHub pull
requests. These are credits for prior claims, without assuming acceptance.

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
