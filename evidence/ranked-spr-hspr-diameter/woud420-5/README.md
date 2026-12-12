# Exact HSPR diameters 20 and 22 on fourteen and fifteen leaves

I get **Δ(14) = 20 and Δ(15) = 22**. The submitted interval [22,22] is both the distance of the fifteen-leaf pair and the diameter at fifteen. These exceed the suggested values 18 and 19. The result concerns HSPR without rank swaps.

The fourteen-leaf lower bound has a short proof using an edge that cannot move along a shortest possible descent. On fifteen leaves two auxiliary orders suffice to cut off the search at the first two ranks. The upper bound uses a separate computation on smaller trees.

## Witnesses and moves

A leaf has identifier j−1 for label j. An internal vertex of rank i has identifier n+i−1, so identifiers n through 2n−2 are the internal vertices in order. Each row lists increasing-rank cluster masks in hexadecimal. Bit j−1 stands for leaf j.

    14 S   0003 000c 0030 00c0 0300 0c00 1030 0303 2c00 03c3 03cf 2fcf 3fff
    14 T   00c0 0c00 1004 1014 0003 2100 0c08 10d4 0203 0c28 2303 1cfc 3fff

    15 S   0003 000c 0030 00c0 0300 0c00 1030 20c0 0c0c 1033 0f0c 60c0 70f3 7fff
    15 T   0c00 0300 5000 7000 7040 000c 0003 0030 7340 734c 00b0 734f 0cb0 7fff

Each merge uses exactly two active clusters. Write p for the parent map. In the path lists PATH14 and PATH15, a triple (r,x,y) consists of vertex identifiers. Cut the sibling of x at r, promote x to h = p(r), and reattach the cut subtree as sibling of y. The new parent of r is k = p(y). Thus the new parents of x,r,y are h,k,r. The conditions x,y < r and p(x) = r < p(y) enforce a child and an outside edge spanning the move rank. These are all nontrivial HSPR moves, as in Theorem 2 of [Collienne, Whidden and Gavryushkin](https://doi.org/10.1007/s11538-023-01244-2). The root rank permits no change. The program replays both paths on the full labelled trees and checks their final parent maps.

## Ascent lower bound

Fix an arbitrary auxiliary linear order of all identifiers. In the formulas here write a < b for precedence in this auxiliary order. Score a tree by the number of edges whose child precedes its parent. Define

    B(x,r,h) = [x < r] + [r < h] − [x < h].

Transitivity gives B in {0,1}. The score drop of the move above is B(x,r,h) − B(y,r,k). Hence any endpoint score gap is a distance lower bound. The order may be chosen anew whenever bounding a remaining distance, since the bound applies to the entire continuation from that state.

## Fourteen leaves

The auxiliary order is

    14 7 6 17 4 23 5 16 12 2 20 3 15 11 10 26 24 19 13 8 22 9 25 18 1 0 21

The score gap is 19. Any path of at most 19 moves would have to drop the score by one at every step. In particular every move would have B(x,r,h) = 1 and B(y,r,k) = 0.

The lowest internal vertex 14 is first in the order and its source parent 21 is last. As long as that edge remains, a move at 14 has B(x,14,21) = 0. A higher move promoting 14 has B(14,21,h) = 0. A higher move taking 14 as its new child has B(14,r,21) = 1. Thus no strict descent can move at 14 or change this edge. Higher moves cannot change the children of 14. Those children must change from {0,1} to {6,7}, which proves distance at least 20. The labelled path gives equality.

## Fifteen leaves

By [Theorem 8 of Collienne, Whidden and Gavryushkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/), a shortest HSPR path exists with nondecreasing move ranks. Its hypotheses here are two rooted binary ranked trees on the same labelled leaf set, distinct strictly increasing internal ranks and HSPR moves at fixed rank. The histories and move test above implement precisely this setting. I use this theorem only for the fifteen-leaf lower bound.

Let u be the current parent map, q the target, and r the current move vertex. All vertices of earlier rank already have their target children, because a later move cannot change them. The two orders of internal identifiers used at this stage are

    28 17 26 21 15 24 20 23 16 19 27 25 18 22
    28 17 26 21 24 27 15 20 23 16 19 25 18 22

For each order write z for its position map. Hold fixed only the relative positions of r and the higher vertices. A vertex x of identifier below r either has equal parents in both trees or has both parents at least r. In the latter case place x immediately after its target parent in the auxiliary order, breaking ties arbitrarily. The score gap contribution from x is then precisely [z(q(x)) < z(u(x))]. Vertices with equal parents contribute zero regardless of placement. Such placements can be made simultaneously because every unequal record points to fixed vertices. The internal vertices at and above r contribute the ordinary score differences. The function bound computes this exact gap.

The search starts at rank one with 21 moves available. A state consists of the current rank and the full labelled parent list. If either bound exceeds the remaining budget, the state cannot reach the target in time. At every retained state generate all legal moves at that rank, each costing one. If the children at that rank match, also allow advancing one rank at zero cost. Further same-rank moves are still generated after a match. This covers every ordered shortest path, including ranks with no moves.

Zero-cost advances go to the front of a deque and unit-cost moves to the back, processing states by nondecreasing cost. Reaching an identical state again cannot improve its continuation budget. The retained counts are 26,255 at rank one, 972 at rank two and **zero at rank three**. A completed path could advance through every remaining matching rank for free with zero score gap. Thus the absence of an affordable rank-three start excludes all lengths through 21. The path of length 22 gives equality.

## Global upper bounds

The earlier [desk candidate #2145](https://github.com/woud420/left-to-solve-biology/tree/7d532cdb35a1086664c0ae1701d5d0b6830b0b8d/evidence/ranked-spr-hspr-diameter/woud420-1) established Δ(11) ≤ 14. This program includes its upper-bound calculation so that no earlier result file is needed. Any two lowest cherries can be aligned in at most two moves. Contract the matching cherry in both trees. A path on the smaller pair lifts by expanding that leaf and increasing all move ranks by one. This proves Δ(n+1) ≤ Δ(n)+2. Applying it three and four times gives Δ(14) ≤ 20 and Δ(15) ≤ 22.

The program first generates every ranked history for two through seven leaves by merging two active branches at each rank. For each source shape it performs full labelled breadth-first search with the moves above. Sorting the source leaf parents chooses a representative of each shape, while keeping all labelled targets. This gives diameters 0, 1, 3, 4, 6, 7. At seven there are 56,700 trees and 61 source shapes. The table stores distances by joint leaf records and internal parents, checking equality for repeated keys. For this calculation a parent rank i is coded by n−i, so surviving codes are invariant under contraction. A leaf record (x,y) is the byte 16x+y.

For n ≥ 7 set A(n) = 2n−7. This is an upper bound by the seven-leaf census and repeated cherry contraction. To reach A(n), a pair must have disjoint lowest cherries and every two-move alignment must contract to a pair reaching A(n−1). Otherwise a shorter path lifts. Keep a superset of such pairs. If the four special records are (r,a), (r,c), (b,r), (d,r), where r is the lowest cherry code and h,k are the parents of the two cherries, aligning in the indicated orders produces

    (h,a), (b,c), (d,k).

The routine extensions reverses this operation on three distinct records of a retained smaller pair and checks the other three orders of promotion and grafting. The two pairwise sort restrictions merely choose one of the four mandatory orders. Repeated values are allowed at distinct indices.

The routine short may discard a pair only by exhibiting an affordable route, using the census, the bound A, or explicit alignments followed by recursion. Besides the preceding two-move alignments it permits the following routes.

* With identical cherries contract at cost zero.
* With a common leaf and other records (r,a), (b,r), promote the unshared leaf and graft the missing one to give (h,a), (b,k) at cost one. Alternatively promote the shared leaf and graft the missing leaf, then promote the unshared leaf and graft the shared leaf back to give (h,k), (b,a) at cost two.
* With disjoint cherries take an additional leaf (u,w). Promote the two source children and then that leaf, grafting it first and then the two target children. This gives (h,a), (u,c), (b,w), (d,k) at cost three.

These routes need only suffice for elimination. Starting from 9,484 extremal ordered pair orbits at seven leaves, the numbers surviving at eight through eleven are 14,106, 6,390, 1,728 and zero. This excludes distance 15 at eleven.

## Reproduction and credit

Run python3 -I run.py with NumPy. The lower searches and replays use exact Python integer operations. In the upper calculation the maximum census size is 56,700, within the signed 32-bit array limits. There are no numerical tolerances.

I searched extensions of the thirteen-leaf construction from [desk candidate #2309](https://github.com/woud420/left-to-solve-biology/tree/d65452a23c4fcebdfc4b3d60050ed8c6d96cbd58/evidence/ranked-spr-hspr-diameter/woud420-3). The ascent score comes from that work. The previous fourteen-leaf pair in [#2248](https://github.com/woud420/left-to-solve-biology/tree/ff9addb94fd930e0b492c6fafd279c613da865e3/evidence/ranked-spr-hspr-diameter/woud420-2) had distance 19. Earlier work includes the cherry bound in [PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57) and the ordered search in [PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232). No earlier computed distances or files are required for this replay.
