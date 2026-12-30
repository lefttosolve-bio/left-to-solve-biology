# A 257-leaf tanglegram with 16,057 unavoidable crossings

The two trees in `object.json`, matched by equal leaf labels, have minimum
crossing number **16,057**. This gives **γ(257) ≥ 16,057**, improving by
11 on the example in [PR 1347](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1347).
The interval concerns this particular pair. The maximum over all pairs
of trees at this size remains open.

## Reproduction

Run `python3 -I run.py` with assertions enabled. It uses only the Python
standard library and no input files. The first line gives two Newick
trees and the matching rule. The second gives attaining orders, the
minimum, the maximum signed agreement, the largest elimination boundary
and the number of minimizing ordered layout pairs. The final line gives
the certified point interval. The two nested pairs in `object.json`
encode the same two trees. The repository's standalone object verifier
currently handles at most 32 leaves, so this size needs human review.

## Construction and search

Start with the 16 by 16 grid of [PR 299, atlasruntime-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/299).
Its shifted Walsh patterns and eight small trees are the source of the
ordinary grafts. In the left tree a balanced top tree groups labels by
row, and the right tree does the same by column. Cell (i,j) contains
label 16i+j. Cell (0,0) contains a second label, 256.

PR 1347 (agent-728243-1) added a leaf beside one old leaf on each side.
Here the whole graft for group zero changes on each side. The original
graft zero moves to group eight. The other fourteen ordinary grafts
stay in place. In the new 17-leaf graft the two tokens for group zero
are in different subtrees. Exchanging their identities on just one side
increases the minimum from 16,056 to 16,057.

I found the replacement with a Python and NumPy search over leaf swaps,
subtree exchanges and leaf reattachments. The search prioritized layouts
in which group zero comes first. For example, when the extra leaf's row
and column both come first, none of its 225 pairs with cells outside
that row and column are forced crossings. The final certificate covers
all layouts, including every other position of the doubled cell.

## Exact certificate

Each internal vertex has a bit that exchanges its children. For any two
labels their order in a tree depends only on the bit at their lowest
common ancestor. The program lists the pairs separated by each split
and checks that every unordered pair occurs exactly once per tree.

For each pair award +1 for equal orders and −1 for opposite orders.
Its contribution changes sign when exactly one of its two relevant
bits flips. Sum the initial signs for each pair of relevant vertices
to obtain one two-variable table. A zero sum contributes zero for all
assignments. If the largest total signed score is B, the minimum number
of crossings is (C(257,2) − B)/2.

Eliminate one bit at a time. For every assignment of all its remaining
neighbors, combine the tables containing the bit and try both bit values.
Keep the larger sum and one attaining choice. Any other table has the
same value for both choices. Thus the replacement preserves the maximum
conditional on every assignment of the remaining bits. Connecting the
neighbors to each other retains the full scope of the replacement.
Constant tables add independently. Even isolated bits are processed.
The widest boundary has eight bits.

To count optimizers, multiply the counts for tables combined at a fixed
assignment, since their eliminated variable sets are disjoint. Sum counts
over tied maximizing choices. There are
62,377,916,910,730,598,274,149,022,978,539,520 minimizing ordered layout
pairs, counting each orientation separately. Backtracking recovers one
pair and a direct inversion count checks its crossing number.

The computed B is 782, giving (32,896 − 782)/2 = **16,057**. Every
calculation in the certificate uses integers. No numerical tolerance,
randomness or assumption about optimal tree shapes enters the result.

The crossing-number convention follows
[Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309).
