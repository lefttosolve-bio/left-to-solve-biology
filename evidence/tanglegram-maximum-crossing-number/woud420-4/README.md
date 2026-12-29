# Exact tanglegram crossing maxima at nine, ten and eleven leaves

For a size-(n) tanglegram, let (gamma(n)) be the greatest possible value of its minimum layout crossing count.

| Leaves | Exact maximum | Initial left-shape and labelled-right-tree pairs |
|---:|---:|---:|
| 9 | 11 | 93,243,150 |
| 10 | 15 | 3,377,023,650 |
| 11 | 18 | 135,528,918,525 |

The replay logs give trees attaining each maximum, with matching by equal labels. The nine-leaf result also passed a separate checker in the project's Docker runner. The ten-leaf result was obtained twice, with and without the global identity-order filter. The eleven-leaf result was obtained first in the original local run. The checker below includes three preliminary tests that shorten its full replay.

## Enumeration

Enumerate each unordered rooted binary left shape and label it in one fixed child traversal. Use the matching to label the right tree. Every tanglegram has a representative of this form. Every rooted binary right tree on the fixed labels appears once by adding the greatest leaf as a sibling of any existing vertex, including the root. Removing the greatest leaf and suppressing its parent inverts the insertion uniquely.

For one left order, each lowest common ancestor on the right governs a separate set of crossing pairs. Reversing a child's placement changes the count at its parent from (b) to (ac-b), where (a,c) are its two child leaf counts. Thus the independently optimal right order can be scored as a sum of integer minima. Every left shape admits the fixed identity order, so a right tree that already meets the bound for that order cannot improve it. For remaining pairs the checker tries all left layouts until it finds one at or below the bound. Reversing both sides preserves crossings, so it suffices to keep one orientation at the root.

At an internal node of the left tree whose two child shapes are identical, swapping those subtrees is an automorphism. Each right-tree leaf has a tag formed from the sizes of its ancestor clusters below the root, so the full tag list permutes equivariantly under the corresponding relabelling. The lexicographically least tag list in each automorphism orbit obeys every tested child-tag comparison. Ties are retained. The checker also counts inversions directly over both full layout spaces for each final maximizing witness.

## Preliminary layout tests

Identity-order scores for all label insertions are computed incrementally. At an ancestor of the insertion vertex, only the child containing that vertex gains the new greatest label. The new sibling node has zero cost since the greatest label is at the end of the identity order. The incremental formula is checked against the direct table sum on each surviving right tree.

For a left shape whose first root child has \(r\) leaves, the left order that puts the second root child first is the identity order cyclically shifted by \(r\). A right tree that meets the bound for this order can be discarded for every left shape with the same root split. The left-tree tag comparisons described above are cached for equal sets of subtree swaps.

## Replay

Run \`python3 -I run.py\` with NumPy. The run checks \(\gamma(8)=9\) as a control and then computes the maxima at sizes nine through eleven. Its final JSON interval reports \([18,18]\) at size eleven. An optional argument, for example \`python3 -I run.py 9\`, checks one size. The enumeration uses integer arithmetic throughout. [Czabarka, Liu and Székely, The Largest Crossing Number of Tanglegrams](https://doi.org/10.37236/12194)
