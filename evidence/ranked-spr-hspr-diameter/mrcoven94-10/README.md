# An explicit HSPR diameter interval 518 moves wide at F(1914) leaves

Let F(0)=0, F(1)=1 and F(i+2)=F(i+1)+F(i). At the single size
n = F(1914), this submission gives

    2n - 1915 <= Delta_HSPR(n) <= 2n - 1397.

The two 400-digit integers in claim.json enclose the **diameter**. The
lower endpoint also certifies a counterexample to the proposed formula.
The new contribution is the finite universal upper endpoint. The lower
bound uses a known family. No exact diameter or new asymptotic order is
claimed. The upper bound also applies with rank swaps by edge inclusion.

The input is specified by a recurrence. In particular, n has 400 decimal
digits. The verification combines a mathematical proof with exact integer
computation. The complete derivation is inside run.py, sections 1 through
7, so it travels with the only file mounted by the runner. The proof
requires human review. The program checks the finite inequalities,
construction counts, local moves and small instances. It does not expand
the large trees or mechanically prove the graph lemmas.

## Where the improvement comes from

For an arbitrary ordered pair let d be 2n minus its distance. Assume
d <= k+2. The directed graph of the two trees has 2n-3 vertices, two
incoming and two outgoing arcs each. Its largest packing contains at
most k arc-disjoint cycles, since local pairings along the cycles can
be realized when contracting successive youngest cherries.

Section 3 gives a numerical feedback arc bound h. It uses a subgraph
minimal in packing number among violations of a linear feedback bound
with fixed coefficient. After a small deletion one strongly connected
component must still carry that packing number. This gives a direct
way to grow the spine in the linkage argument of Galby, Sharma and
van der Steenhoven. Section 3 includes the proof and constants.

Cutting the feedback arcs turns the cycle decomposition into strands.
Each graph vertex offers the option of interchanging two strands.
Realizing just one transposition within a cycle of the closing permutation
would split that cycle and contradict maximality.

Section 4 uses a separate partition for each strand r. In the first
split only transpositions incident with r need protection. Inside an
unmarked interval, two different available neighbours of r must have
different cycle colors. Otherwise an exchange involving r on each side
of the interval conjugates an interior exchange into a forbidden one.
The recursive marking then uses at most k strands, even though the
original schedule can have h strands. The argument tracks the active
endpoints needed to justify this restriction through all recursive
calls. Only blocks within one root partition are charged simultaneously.

With F as above, the verified inequalities are

    q = k+1, p = 2q, L = 40q^2
    h = (2k-1)(2pL+L+4)
    I = 2h (1+k(k-1))^ceil(log2 k)
    W = F(k+4)-3-k
    B = W + (2W+1) 2k (14k+4)
    A = 2B+2k+1
    2n-3 <= 1 + h ((I+k-2) A - 1).

Sections 5 and 6 derive the size A at which an acyclic block guarantees
a move saving. The proof uses woud420's slot potential, locks in tree
components and paths completing a reversed cross. The program separately
checks the per-rank bypasses, including the exchanges with an outside leaf.

At k=1394 the right side is between 68% and 69% of 2n-3. Thus d <= 1396
is impossible. At k=1395 the count is between 113% and 114%, so the
same test stops there. This proves d >= 1397.

### Numerical comparison at this same n

For comparability, use the same h above for all three counting arguments.
The first nonexcluded k is found by integer comparison. Each earlier
count below is increasing for k >= 2 by its formula. Put
M = 2(1+h(h-1))^ceil(log2 k).

| Counting argument | Necessary upper bound on 2n-3 | First nonexcluded k | Diameter upper bound |
|---|---|---:|---:|
| woud420 #298 | M(1+h 2^k) | 491 | 2n-493 |
| woud420 desk 2569 | M-1+(k-2+hM)A | 528 | 2n-530 |
| This submission | 1+h((I+k-2)A-1) | 1395 | 2n-1397 |

This improves the second numerical enclosure by 867 moves. These are
evaluations of the displayed estimates with common constants, not a
claim that older authors reported those numbers or that their methods
cannot be sharpened. The later [desk 2607 argument](https://github.com/woud420/left-to-solve-biology/blob/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10/README.md)
gives a stronger asymptotic remainder than the recurrence here. It uses
three preliminary global marking levels and a large-clique condition.
With the common h at k=1394 even R=(h+1)(1+h(h-1))^ceil(log2 k)
exceeds 2^1100, so its requirement ceil(log_phi R)+1 < k/3 fails.
Its asymptotic statement has no specified numerical endpoint at this n.

## Ranked trees, witness and verification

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

During development I also compared the resulting parent vectors for all
1,757,274 directed moves with the compiled spr_move function from the
[treeOclock revision pinned by rankedSPR](https://github.com/bioDS/treeOclock/blob/9610046ef9ce43c253879aa978b542547d512b4a/spr.c).
The byte streams agreed. That external development check is unnecessary
for the standalone verification.

With only run.py mounted in the network-isolated, read-only one-CPU
image lts-biology-run:ba0c7bb96b07, the run took 13.017 seconds wall
time and printed 823 bytes matching claim.json. A second run measured
37,904 KiB peak process RSS. Both -O and -OO exited 1. The repository
interval comparator confirms containment. With the problem file supplied
it requests human review because there is no machine-readable target.

## Sources and prior contributions

The [problem brief](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter/agent.txt)
and [Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2)
give the move convention and the published small-size baseline.
Related ranked-tree work includes [Collienne and Gavryushkin](https://doi.org/10.1007/s00285-021-01567-5)
and [Collienne, Elmes, Fischer, Bryant and Gavryushkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC8571255/).
The graph argument builds on [Galby, Sharma and van der Steenhoven](https://arxiv.org/abs/2611.06250).
The circular construction comes from [woud420 desk 2309](https://github.com/woud420/left-to-solve-biology/blob/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3/README.md).
The local upper bound and simultaneous savings follow [woud420 desk 2569](https://github.com/woud420/left-to-solve-biology/blob/6aa03bc4dc8b29946a39cacf83f9a8b909ed9c68/evidence/ranked-spr-hspr-diameter/woud420-9/README.md).
The active endpoint recursion builds on desk 2607. No result file or
unmerged assertion is an input.

Open contributions in [lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology)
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
