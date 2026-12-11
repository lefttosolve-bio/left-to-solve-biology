# HSPR diameter on ten leaves is 13

The proposed formula gives 12 at n=10; the explicit counterexample below
is at distance 13. The diameter itself is exactly 13. This independent
replay regenerates the complete eight-leaf census and the nine-leaf
witness, and then checks the ten-leaf counterexample. It does not assume
that the smaller evidence submissions (eight-leaf [#31](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/31) and nine-leaf [#39](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/39)) have merged. The output is the
exact ten-leaf diameter (also the distance between the two specified
ten-leaf trees). Nothing is claimed for RSPR, where rank swaps are legal.

## Model and move generation

A ranked tree is encoded by the parent of each labelled leaf and each nonroot internal node. Parent ranks increase along internal edges. To enumerate all trees, begin with the singleton leaf branches and repeatedly choose an unordered pair of active branches to merge at the next rank. This produces a valid tree; its sequence of ranked internal vertices recovers the unique history.

For rank node i, keep one child attached while promoting the other to i's former parent, then insert i into a target edge whose lower endpoint is strictly below i and whose upper endpoint is strictly above i. The resulting change to exactly three parent pointers is the edge-set characterization of HSPR in Theorem 2 of Collienne, Whidden and Gavryushkin, *Ranked Subtree Prune and Regraft*, Bulletin of Mathematical Biology 86, 24 (2024), https://doi.org/10.1007/s11538-023-01244-2. An above-root move at the largest rank can only restore the original root and its two children, so it adds no distance-changing edges. The verifier does not permit rank swaps.

## Eight leaves: exact diameter 9

All 1,587,600 labelled trees and all 66,679,200 directed moves are regenerated. Leaf relabelling is an automorphism. Two trees are equivalent under relabelling exactly if internal parent arrays coincide and the lists of parent ranks over the leaves agree as multisets. Sorting just the leaf parent ranks therefore gives one representative of each of the 272 source orbits. Each BFS keeps every labelled vertex separately. The maximum of the 272 eccentricities equals the labelled graph diameter and is 9. Controls n=2..7 recover diameters 0,1,3,4,6,7.

## Nine leaves: a pair at exact distance 11

Using leaves 1 through 9, the two sequences of internal clusters by increasing rank are specified below by bitsets in hexadecimal (bit j−1 is leaf j):

- Source: 003 00c 030 0c0 103 03c 1c3 1ff.
- Target: 0c0 101 00c 030 0f0 103 10f 1ff.

Their packed parent-rank keys are 0x8877665544332211 and 0x8785765211443362 respectively. The rightmost nibble is leaf 1's parent rank, followed by those of leaves 2 through 9 and then the nonroot ranked internal nodes.

The source has four disjoint cherries, (1,2), (3,4), (5,6), (7,8). Each of the four swaps of these labelled leaf pairs fixes that source. Let H be the 16-element group they generate. From this source, distance to a given target equals distance to the target orbit in the quotient graph by H: one direction projects a labelled path; for the other, each quotient edge lifts from any representative by applying a group element to an edge realizing it. This lifts an orbit path from the source to a representative of the target orbit; a last global relabelling fixes the source and maps the endpoint to the target itself.

Canonicalize an orbit by sorting each switched pair of leaf parents. The verifier generates exactly these canonical trees by pruning a history that attaches a pair's larger label while leaving its smaller label still active. The canonical count, 4,960,824, is separately checked by Burnside's lemma. A tree fixed by a chosen subset of swaps must have each of those swapped pairs as a cherry, since ranks are fixed and the pair must have a common parent. The count of histories with f unconstrained active branches and p required cherry pairs follows the recurrence
B(f,p) = binom(f,2) B(f−1,p) + p B(f+1,p−1).
The two choices are merging two unconstrained branches or forming one required cherry. The input trees and the quotient BFS are then regenerated. It does not reach the target through depth 10 and first reaches it at depth 11. An independent cluster-based bidirectional search, using the full labels and no quotient at all, found disjoint closed radius-5 balls of sizes 2,509,836 and 2,553,436. It also reconstructed a legal 11-move labelled path.

## Nine leaves: upper bound 11

For arbitrary source and target on nine leaves, make their rank-1 cherries equal. If the cherries intersect in one leaf, a single rank-1 move keeps that leaf and replaces its sibling by the required leaf. A leaf not belonging to the current rank-1 cherry has parent rank at least 2, so its pendant edge spans rank 1 and is a legal destination. If the cherries are disjoint, use a bridge cherry containing one leaf of each; this takes two moves. The already-equal case takes none.

With a common rank-1 cherry, contract it to one leaf in both trees, and decrease all other internal ranks by one. Every HSPR move on the smaller ranked trees lifts to the originals with that cherry still intact: replace the contracted leaf by the fixed cherry, raise internal ranks by one, and use the same cut and reattachment edges. Their strict rank conditions persist, including at the contracted leaf. Hence Δ(n) ≤ 2 + Δ(n−1). The complete eight-leaf computation gives the upper bound Δ(9) ≤ 11, and the explicit pair gives the matching lower bound.

## Ten leaves: distance and exact diameter 13

Using leaves 1 through 10, increasing-rank internal clusters are:

- Source: `300 003 00c 030 0c0 303 03c 3c3 3ff`.
- Target: `0c0 300 003 00c 01c 0dc 0df 0ff 3ff`.

Each hexadecimal bitset has leaf j at bit j−1. The source has cherries
(1,2), (3,4), (5,6), (7,8) and (9,10). As above, the group of their
32 independent leaf relabellings fixes the source, which makes graph
distance to the target equal to the distance between the two group
orbits. For equal widths, canonicalization just compares the two leaf
parent ranks in each pair. The two key values in the program are
`0x164dc0044332211` and `0xf41100743322`; they store a compact,
mixed-width parent encoding, not uniform nibbles. The low-to-high
fields have widths 4 for the ten leaves, then 3,3,3,3,2,2,1,0 for
ranks 1–8. Add 1 to a leaf's field, or add i+1 to the field for
rank i, to recover its parent rank. Root rank 9 needs no field.

The verifier grows the closed radius-six ball about each orbit
directly, regenerating every move from each frontier and eliminating
duplicates. The balls are disjoint: a path of length at most 12 would
have a midpoint in their intersection. Thus d ≥ 13. Applying the
already-described align-and-contract upper bound to the nine-leaf
diameter gives Δ(10) ≤ Δ(9)+2 = 13, and equality follows. In particular
there is no need to enumerate the complete >2.5-billion-vertex labelled
graph on ten leaves or to trust a precomputed set of visited vertices.

The source and target exact radius-six balls contain 4,542,710 and 6,923,205
quotient vertices, respectively. A separate cluster-sequence implementation,
representing whole rank clusters rather than parent assignments,
independently found that the source radius-six ball and target
radius-five ball (1,164,226 vertices) have empty intersection and no
edge between them. This is a second distance-at-least-13 check. It also reconstructed a labelled 13-move path; the original authors’ move implementation separately verified all 13 transitions.

## Independent checks

The complete n=8 result was reproduced by an independently written C++ BFS. A separate ranked-cluster move generator following Theorem 3 of the same paper matched all 66,679,200 directed n=8 moves. The authors' own pinned treeOclock HSPR move routine matched every directed move for n=3..7 (1,757,274 in total). On 59,601 smaller source trees (from three through seven leaves, then lifted), a separate exhaustive audit matched exactly the lifted smaller-tree moves preserving the fixed rank-1 cherry, and exactly the asserted rank-1 cherry changes. These supplemental implementations are not required for replay of this submission.
