# Exact ranked SPR distances from a circular order and two common root children

At 1,024 leaves the submitted pair has **HSPR distance 2,025** and **RSPR distance 1,005**. The interval in claim.json is its HSPR distance, exceeding the conjectured diameter 1,533. The two rankings describe the same labelled topology. These are pair distances. Larger unrestricted distances are possible.

The new lower bound for mixed paths settles the two-move uncertainty for the power-of-two second family of [CaseyRDolan, #682](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/682). For example, that pair at 65,536 leaves has HSPR distance 131,036 and RSPR distance **65,504**. A different last block gives the following new family.

| Leaves | Blocks | HSPR | RSPR |
|---:|---:|---:|---:|
| 1,024 | 15 | 2,025 | 1,005 |
| 1,536 | 16 | 3,048 | 1,516 |
| 4,096 | 19 | 8,165 | 4,073 |
| 10,000 | 22 | 19,970 | 9,974 |

For every n ≥ 6, the construction below gives H = 2n−8−b and R = n−4−b with b specified below. This proves a sharp saving **H−R = n−4** among pairs with two common internal root children and H certified by one ascent score. In contrast, [#1253](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1253) treats the maximum over *all* pairs, using another argument for H. The present result imposes two restrictions and does not use that theorem.

## A bound for paths mixing swaps and horizontal moves

Take n ≥ 5. The vertices have fixed identifiers, using the rank itself for each internal vertex. Suppose S and T have the same unordered pair of internal identifiers as root children. In a linear order of all vertices, let A count edges directed from child to parent on which the child precedes the parent. Then

    R(S,T) ≥ A(S) − A(T) − (n−4).

First, a horizontal move at v promotes child x to h, the old parent of v, and makes y a child of v where the previous parent of y was j above v. The new parent of v is j. For C(a,b) = [a precedes b], the score drop is

    B(x,v,h) − B(y,v,j),     B(a,b,c) = C(a,b) + C(b,c) − C(a,c).

Each B is zero or one by transitivity. The drop is at most one, even after applying any common relabelling to both trees in this one step. In particular H ≥ A(S) − A(T).

Take a path with s rank swaps and t horizontal steps. Relabel each intermediate tree by the product of the swaps still to come, applied in chronological order. A swap is a transposition of identifiers, so its two ends now coincide. The other steps still drop the score by at most one each, even if the relabelled intermediate trees violate rank order. Writing π for the product of all swaps, this proves A(πS) − A(T) ≤ t. The root and leaves are fixed by π.

The endpoint difference A(S) − A(T) is independent of the root position because the edges incident with the root agree. We will choose that position to ensure

    A(S) − A(πS) ≤ s + n−4.                                      (1)

Put the ordered points clockwise on a circle of circumference one, and let d(u,v) be clockwise distance in [0,1). For each vertex v let δ(v) = d(πv,v). For an edge u to v of S, write

    d(πu,πv) − d(u,v) = δ(u) − δ(v) + k(u,v),

where k is an integer by reduction modulo one. Distances between distinct points are strictly between zero and one, hence k ≤ 1, and k ≤ 0 for fixed v. If k = 1 then

    δ(v) > d(u,v) + δ(u).

In particular the closed clockwise arc from πu to u lies strictly inside the open arc from πv to v. For fixed v, if v lies strictly inside the arc from πu to u, then k = −1.

Summing the left side gives A(S) − A(πS). Indeed the distance is the coordinate difference plus one for a descending edge, and the summed coordinate differences agree by the common indegrees and outdegrees of each identifier. On the right the δ terms total −W where W is the sum of all δ, since every nonroot internal vertex has two children and one parent.

Write m = n−2, let f be the number of fixed nonroot internal vertices and l = m−f. A nontrivial permutation cycle contributes at least one to W, because its positive arc lengths sum to an integer. There are at least l−s such cycles, as a transposition merges at most two cycles. Thus

    A(S) − A(πS) = 2l − W − L ≤ l + s − L,

where L is the sum, over edges, of [v moved] − k(u,v), all nonnegative integers. It suffices to get f + L ≥ 2.

* For f ≥ 2 this holds already.
* For f = 1, some root child moves. Put the root strictly inside that child's arc, avoiding all other points. Its edge then contributes one to L.
* For f = 0 both root children move. If the two open arcs overlap, put the root in the overlap for two contributions. Otherwise put the root inside either arc for one. Suppose all nonroot-parent edges contribute zero. Then the arc of every other internal vertex lies strictly inside the arc of its top ancestor by the k = 1 condition. This is impossible. Away from endpoints the arc covering count is constant, since each moved vertex starts one arc and ends one arc. Just inside an end of one top arc the count is one, since the smaller arcs have strict containment and the top interiors are disjoint. Inside a smaller arc the count is at least two. A smaller arc exists because m ≥ 3. Thus at least one additional edge contributes.

This proves (1) and the path bound. The proof permits arbitrary swap positions and needs no normal form for shortest paths.

## Building the pairs

The starting tree, complete rounds, rotation paths and their score calculation are from #682. The two final block rules below let us stop at any desired size without an extra parent. The construction keeps both internal children of the root unchanged.

Start with a root above two cherries. Keep internal points in circular order. A leaf with target parent a and source parent c is represented by a wire a→c, a full turn when a = c. Place leaves just before their source parent in the final order. To measure the score gap, draw arcs from each target parent to its child and from the child to its source parent. The number crossing a fixed cut is 2n−2−A(S)+A(T), since each crossing is a target ascent or a source descent. The two arcs for each leaf combine into its wire.

In a block choose q ≥ 2 distinct leaves with wires a_i→c_i. Put new internal identifiers u_i, i = 0,…,q−1, in clockwise order so each segment u_i→u_{i+1} lies strictly within its chosen wire, indices cyclic. Give them consecutive new bottom ranks increasing in i. Replace leaf i by a cherry rooted at u_i in T and at u_{i+1} in S. The old wire is replaced by its two outer portions and two copies of the middle portion, one per new leaf. Thus the cut count increases by one full turn while n grows by q. The gap increases by 2q−1.

To align a block, move its lowest rank to the highest by q−1 adjacent swaps. The cherries are incomparable. A horizontal path of 2q−1 steps does the same. Let f,g be the initial children of u_0. At u_0 promote f then g, grafting successively at the children of u_1. At u_i for 1 ≤ i ≤ q−2 promote u_{i−1} then g, grafting at the children of u_{i+1}. In each pair of steps the next vertex is left with children u_i,g. At u_{q−1} promote u_{q−2} and graft at f. This puts f,g together in the old position of u_0. All original block parents are above the block, all original children below it. The moves therefore span the required ranks. Process newest blocks first. Contracting the aligned cherries recovers the older pair, so previous moves lift with the completed subtrees intact.

Start each complete round with d cyclically ordered points z_i and two copies of each wire z_i→z_{i+2}. Initially d = 2. Subscripts on the z's are modulo d. Use one copy of each in a block with points v_i in the gaps (z_i,z_{i+1}), then the other copies in a block with points w_i in (v_i,z_{i+1}). The new list v_0,w_0,v_1,w_1,… doubles d and has the same wire property. This ignores older points that no longer carry wires.

After t complete rounds, d = 2·2^t and the current leaf count is 2d. Take the least t ≥ 0 with n ≤ 6d. Then 3d ≤ n ≤ 6d.

* For n ≤ 4d take one last block. Use one copy of each old wire plus the second copy for the first n−3d wires. Give each use of wire i its own successive point in (z_i,z_{i+1}). Each segment ends in that gap or the next, strictly before z_{i+2}. This adds n−2d leaves, with b = 2t+1 blocks altogether.
* For n > 4d first take the v block as in a complete round. Keep the other copies of the old wires. For each i choose e_i in {0,1,2} totalling n−4d. In the final block take the remaining old wire i with point in (z_i,v_i), followed by e_i copies of v_i→v_{i+1} with successive points in (v_i,z_{i+1}). The next group's first point lies in (z_{i+1},v_{i+1}). Thus the segment for the old wire ends before z_{i+2} and all segments for the new wires end before v_{i+1}. The two blocks add d and n−3d leaves, with b = 2t+2 total blocks.

These constructions use n−4 new internal vertices. The horizontal path equals the score gap 2(n−4)−b, and the swap path costs (n−4)−b, attaining the mixed-path lower bound. The same argument makes the swap-only path in the complete-round family of #682 optimal even against mixed paths. In the new family H exceeds floor(3(n−2)/2) for n ≥ 19, since n > 10+2b in this range. For t = 1 this follows from b ≤ 4, and for t ≥ 2 it follows from n > 3d and 3d ≥ 14+4t.

## Reproduction and credit

Run python3 -I run.py with assertions enabled. The line before the final interval prints both parent arrays and the circular order. The root at index zero has null parent. Internal index i has rank n−1−i. Leaf index n−1+j has label j+1. Arithmetic and path checks are exact. The mathematical bound above requires review.

The code checks all sizes from 6 through 512 and the four table rows, including every move and endpoint score. As independent small tests it recovers the HSPR diameters 0,1,3,4,6,7 through seven leaves by simultaneous breadth-first search. Every merge history is a target. A common leaf permutation allows one source per sorted leaf-parent list. Each bit of a mask tracks reachability from a source, growing one edge per round. The code also tests (1) on all such source representatives with internal root children for n = 5,6,7, all nonroot internal permutations and orders, minimizing over root positions. Leaves immediately before source parents maximize the gap for a fixed internal order. This gives 108, 6,336 and 648,000 checks respectively.

The move conventions follow [Collienne, Whidden and Gavryushkin (2024)](https://doi.org/10.1007/s11538-023-01244-2). See [#298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298) for the ascent score, [#434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434) for its circular interpretation and [#682](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/682) for the two-partition construction. Prior counterexamples to the proposed diameter formula include [#39](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/39). The code here is an independent implementation.
