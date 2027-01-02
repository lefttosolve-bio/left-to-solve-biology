# A 257-leaf tanglegram with 16,046 crossings

The explicit witness has minimum crossing number 16,046. This proves
that the maximum over all 257-leaf tanglegrams is at least 16,046.

## Construction

The starting pair is [atlasruntime's 256-leaf grid witness][seed].
The code regenerates its trees from the local trees and the shifted
Walsh patterns given there, and verifies its reported minimum of
16,044. Add label 256 as a sibling of label 0 on the left and label
255 on the right. Match equal labels. The resulting witness is
different from adding a leaf beside the same matched label on both
sides, which would merely preserve the old minimum.

## Exact check

Every layout is specified by one binary flip at each internal node.
For each unordered pair of matching labels, its relative order within
one tree is determined by the flip at the pair's lowest common
ancestor. Each pair contributes +1 to agreement when the orders
match and -1 when they disagree. The two ancestor IDs identify a
factor, and the reference orientations determine its coefficient.
The program sums all such factors and maximizes the signed agreement,
then converts the optimum to crossings by subtracting from the
number of pairs and dividing by two.

Each elimination step retains the exact maximum over one flip as a
table indexed by all other flips that occur alongside it. This keeps
every possible assignment to those remaining flips. Retracing the
stored maximizers yields a legal pair of layouts, and a separate
pairwise inversion count on those layouts confirms the crossing
total. All arithmetic is integer and the largest table is indexed
by eight remaining flips. No numerical tolerance or external solver
is used.

Run `python3 -I -B run.py` with Python 3.12. The first line gives the
trees, matching and minimizing layouts. The last line is the exact
interval for this witness. The script uses only the standard library.

[seed]: https://github.com/lefttosolve-bio/left-to-solve-biology/pull/299
