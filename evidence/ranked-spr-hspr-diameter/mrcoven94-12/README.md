# An HSPR diameter interval 75 moves wide at F(1914) leaves

For F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i), set n=F(1914).
My interval for the diameter is

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1840.

The upper endpoint improves [#873, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/873)
by 40 moves and [#847, mrcoven94-10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/847)
by 443 moves at the same n. The lower endpoint is unchanged. The
exact diameter remains open. Rank swaps can only shorten paths,
so the upper bound holds for RSPR too.

The opening docstring of run.py contains the proof. It is a
mathematical argument for review. The program checks the integer
bounds and finite controls, including the local HSPR moves. It
does not mechanically prove the universal graph lemmas or enumerate
trees on 400-digit numbers of leaves.

## How the new upper bound works

Write d=2n minus the distance of an arbitrary pair. Suppose d<=k+2
with k=1837. The graph in Section 2 has 2n-3 vertices and packs at
most k arc-disjoint directed cycles. A piece is an acyclic part of
the graph with at most k inputs and equally many outputs, avoiding
the root. Count the maximum number of cycles entirely outside it.
Let a be the minimum of this count over pieces. The same a controls
two different estimates.

* **Few exterior cycles.** Contract a minimizing piece to a hub
  and cut its inputs. Section 3 constructs a spine away from the
  hub. Its return paths need to produce only a+1 cycles. Two cycles
  through the hub cannot switch colors together in a minimum-switch
  decomposition, because one could exchange their segments at the
  switch and at the hub. The comparison counts a possible missing
  gap for each cycle pair when a bypass would pass through the hub.
* **Many exterior cycles.** Outside any piece, reserve a cycles.
  Route the remaining exterior arcs into paths and cycles. Joining
  the outputs to inputs along the paths closes the piece with
  packing at most k-a. This gives a second bound on the number
  of vertices in each piece, even when it has k inputs.

Section 7 first sets aside a maximal disjoint collection of pieces
at the Section 5 size threshold. Section 6 limits their number to
k-2 by simultaneous move savings. The remaining pieces admit both
size estimates above, with the local threshold used before computing
the second estimate.

For a schedule of H strands with z colors, Section 4a gives at most
7(z-1)H completed blocks. In one row of contacts the pattern s,t,s
would encounter the two s contacts in chronological order on the
same strand, reversing the order of the triple. Thus the chosen
strands are distinct. Trimming four contacts at the start and two
at the end suffices. Inside a closed piece the alternate bound
2H(H-z) is useful because only colors with repeated strands can
end a block.

Section 4b groups gates across intervals by their stable endpoint
and the side missing an exterior copy. In the case of two unstable
neighbors it also places marks inside each group's own span. With
refinement parameter l the charge for nonrecursive intervals is
at most (8(l-1)+5)E(b+1). The verifier tests a fixed list of
admissible choices through 80 and takes the cheapest valid estimate.

The count uses the entire connected component of each strand
within its terminal interval. Refine all strand partitions together.
In a common interval a component on at least D strands gets counted
at least D times. For small components and isolated marks the price
includes a reserve of 2hD A(D) per terminal interval, where h bounds
the number of strands. This pays for their full contribution even
after multiplying by D. The inner estimate uses D=450. The outer
estimate uses 430 or 370 depending on the exterior packing bound.

The program covers every possible a from 0 through 1837. On each
integer range it uses the smaller endpoint for closing pieces and
the larger for the feedback estimate. The largest vertex bound
occurs for a=29. Its ratio to 2n-3 is at least 0.9401 and strictly
below 0.9402 by integer division. Thus no case has enough vertices,
giving d>=1840.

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
It also checks why shortening this construction by one round fails.
A vertex with r rounds remaining can have at most F(r+1) descendant
leaves if it produces at most one child per round. Its two children
have at most r-1 and r-2 rounds left. At 1912 rounds this capacity
falls short of n. Other constructions may still do better.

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

The new controls test nested exchanges with all renamings of five
strands. On all length-five words over four strands they check
component inclusion for every pair of nested intervals and count
the roots covering each gate.

With only run.py mounted read-only, the one-CPU offline Docker image
lts-biology-run:ba0c7bb96b07 ran Python 3.12.16 in 11.294 seconds
wall time. Its sole stdout line was 823 bytes and matched claim.json
byte for byte. A separate replay under the same limits read 34,091,008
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

The verifier adapts the proof, witness, move checks and census of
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
