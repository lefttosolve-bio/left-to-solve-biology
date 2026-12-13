# A 65-character obstruction and all 196 repairable positions

On 87 taxa the program exhibits **65 complete characters with at most seven states** that admit no common perfect phylogeny. Removing any one character restores compatibility. It also classifies all 5,655 entries of the matrix. Exactly 196 locations allow a single change restoring compatibility. There is at least one on every row and in every column. In particular the obstruction is minimal in the taxa as well.

The interval [65,65] counts characters in this explicit seven-state witness. It does not assert a finite threshold. [PR 113 by flevmas](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113) supplied a six-state family on triples. [PR 228 by mt211211](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/228) subdivided selected pairs, obtaining 50 characters on 71 taxa at seven states. We subdivide **every** pair of one orientation. That requires placing new leaves inside existing state classes even when the two old endpoints differ. The special placement at a deleted link makes this work. The density approaches 3/4 from below, versus 12/17 in the earlier subdivision. The classification below gives both positive and negative repair decisions. The four- and five-state cases remain open here.

## Matrix

Use m ≥ 3 groups and length d ≥ 2. In group j, 0 ≤ j < m, use aⱼ, bⱼ, cⱼ with numbers 3j, 3j+1, 3j+2. Except in the last group add d−1 new taxa, numbered consecutively from 3m in group order. Write Zⱼ for the list of these taxa followed by cⱼ. Group j consists of aⱼ, bⱼ and Zⱼ. The final index is h = m−1. Set

    n = 3m + (m−1)(d−1),    k = 2 + (m−1)(d+1) = n−m.

Omit empty blocks. Each row of the following description specifies one partition, with the first block called its link.

* The start separates {a₀,b₀} from its complement.
* For each j < h take the route aⱼ followed by Zⱼ. There are d steps. For each consecutive pair, make that pair the link. Other blocks are the earlier groups excluding Z_(j−1), the entire set Rⱼ of later groups excluding a_(j+1), and Z_(j−1) itself when present. Give bⱼ, a_(j+1) and each unused route taxon separate singleton states.
* After the d steps at j take a bridge. Its link is {cⱼ,a_(j+1)}. The guard block is all earlier groups together with bⱼ and b_(j+1). Further blocks are Z_(j+1), the groups from j+2 onward excluding b_(j+2), and separate singletons for b_(j+2) if present, aⱼ and each new taxon in Zⱼ.
* The end separates {a_h,c_h} from its complement.

There are at most d+5 states per character. The submitted example uses m = 22, d = 2.

## Exact incompatibility check

A state occupies a connected subtree in any display. In particular its minimal hull, the union of paths among its observed taxa, is disjoint from each other state hull of that character. Conversely disjoint hulls can be extended to a labeling by growing into the remaining vertices.

A display can be made binary with taxa as leaves. Attach a labeled copy for any internal taxon, trim unlabeled terminal branches, replace a vertex of degree above three by a binary resolution carrying copies of its labels, and suppress redundant vertices of degree two. The hulls remain disjoint. An edge in such a tree has at most one crossing state in each character since a crossing state must occupy the edge.

The checker orients splits away from taxon zero. It branches on the side of an unassigned taxon. When a state already meets both sides, each other state of that character meeting a side is forced entirely onto it. Conflicts prune the branch. This enumerates all admissible clusters. In increasing size, mark singletons and unions of two disjoint marked children if the union is admissible. Rooting at leaf zero would force all the other taxa together to be marked. Of 271 admissible clusters only 208 are marked, and the required one is absent.

## Repairs and the obstruction that survives every other edit

An entry is repairable if a change at that entry alone permits a display. Equivalently it suffices to find a labeling after freeing that leaf value, since the original matrix is incompatible. Here is the complete list.

* In every column the two link entries are repairable.
* In every step and bridge at j, so is b_(j+1).
* In the first bridge add b₀. In every step at h−1 add c_h.

These give 3k+d−1 entries. The program produces a full labeling for each repair. The following argument excludes **every** alternative value at all remaining locations.

Assume the matrix is displayed after ignoring at most one unlisted entry. If an edge separates sides U,V and the path union of a route meets both sides, that connected union contains the edge. If a nonempty set W of taxa meets V and has hull disjoint from this union, W is inside one component off the union on the V side. The unique attachment of that component then separates all of U together with the route from W. We may use this even when each successive path is kept away from W by a different character.

Start with an edge separating a₀,b₀ on the left from the rest of the observed start complement on the right. At group j the route has aⱼ on the left and at least one member of Zⱼ on the right. This holds initially since d ≥ 2. Use W equal to the intersection of the d observed right blocks Rⱼ of the steps. All the route links are intact and their paths avoid the hull of W. The set W meets the preceding right side. Indeed consecutive right blocks are nested before removing the single entry and the smallest has two members. Thus a new edge separates the entire route and the earlier left side from W.

We still have b_(j+1) in W. The guard of this bridge includes it and an earlier left taxon, since b₀ is available or, after the first group, a₀ can replace it. Its hull crosses the new edge. The bridge link forces a_(j+1) to stay on the left with cⱼ. If j+1 < h, at least one member of Z_(j+1) remains on the right since it has d ≥ 2 members. At the final step both b_h and c_h remain on the right. This completes the induction.

Now a_h and c_h lie on opposite sides. The end complement normally crosses as well. The only possible exception is freeing b_h in this last column. In that case the last guard path b₀ to b_h crosses the edge, and c_(h−1) and a_h are together in a component off this path on the left by the last bridge. The paths from c_(h−1) to b₀ and from a_h to c_h must both use the attachment of this component. That contradicts the end partition as well. ### Independent simultaneous check

The program also decides all one-entry omissions by a separate calculation. Root at the last taxon. Each candidate cluster has one bit per omitted entry and a control bit for the unedited matrix. Join disjoint child clusters in increasing total size. Intersect their bit sets with each other and with the permissions of the new edge. Take the union over all ways to form the same cluster. Thus each bit has a single consistent omission all the way down its own tree.

An edge with no conflicting crossing states permits every bit. If there are two crossings in just one column, a permitted omission must eliminate one of them. This happens precisely by erasing a lone occurrence on one side of a crossing state. Three crossings or conflicts in two columns cannot be fixed with one omission. The full cluster of nonroot leaves gives exactly the predicted set of 196 positions, with no control bit. The explicit display checks above prove sufficiency for every one of these bits, so only necessity of the edge test is needed here.

## Explicit displays

For a list of groups of leaves, join the first two subtrees below a common parent, then join this subtree to the next one, and continue. A list Z is joined internally by the same rule. Use these two lists of subtrees, where a parenthesized pair denotes a single subtree.

    A = a₀, b₀, (Z₀,a₁), b₁, (Z₁,a₂), b₂, …, (Z_(h−1),a_h), b_h, c_h
    B = b₀, b₁, (a₀,Z₀), b₂, (a₁,Z₁), …, b_h, (a_(h−1),Z_(h−1)), a_h, c_h

Deleting the start uses B. Deleting the end uses A. For any deletion at j use the prefix of A through bⱼ, then the middle specified below, then the suffix of B strictly after (aⱼ,Zⱼ).

* For the bridge use Zⱼ, b_(j+1).
* For the step from position i to i+1 of the route (zero-based), use the first i members of Zⱼ joined together if i > 0, then b_(j+1), then the remaining members of Zⱼ joined together.

This places the guard between the two pieces of the interrupted route. The complete Zⱼ can span the guard in neighboring columns because b_(j+1) is then a singleton there. For the submitted instance the program checks every tree and every retained column directly, including all effects of the joins at the ends.

## Replay and output

Run python3 -I run.py. No random or floating-point computation is involved. The checker first tests several smaller instances including d = 3 and 4. On the submitted matrix it verifies 65 × 64 retained character labelings and 196 additional repair labelings. Parent indices strictly increase up to the single root, and every internal vertex has two children. In the induced forest for each state the number of edges must equal the number of vertices minus one. This checks connectedness independently of the labeling procedure.

The penultimate line of output is a JSON object. The matrix is in taxon order, with states numbered from one. Certificate i is an array of three items for omission of column i, with zero-based indices.

1. The parent array uses −1 at the root. The first n vertices are the labeled leaves.
2. The strings label all vertices for each retained column in increasing order. The character at position v is the state at vertex v.
3. Each key in the last object is a repairable taxon in column i. The string gives a complete replacement labeling for the omitted character, changing just that one observed entry. It is combined with the unchanged labelings in the preceding array.
