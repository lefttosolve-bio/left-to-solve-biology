# The largest crossing number for nine-leaf tanglegrams is 11

A tanglegram draws two evolutionary trees side by side and connects their matching leaves. Swapping the two branches at a node changes the drawing without changing the tree. The crossing number is the fewest crossings left after choosing the branch order at every node. Write γ(n) for the largest such minimum among tanglegrams with n leaves per tree.

The exhaustive calculation gives γ(9) = 11 and reproduces the published γ(8) = 9. [Left to Solve problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) · [Czabarka, Liu and Székely, 2024](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57)

## An example that needs 11 crossings

Each label on the left matches the same label on the right. The nested parentheses give the two trees in Newick notation.

```text
((1,2),((3,4),((5,6),(7,(8,9)))));
((((1,8),3),5),((((2,7),4),6),9));
```

Direct enumeration of the leaf orders gives a minimum of 11 for this pair. One attaining layout uses the left order `1 2 3 4 5 6 7 8 9` and the right order `1 8 3 5 2 7 4 6 9`. The right order has 11 inversions relative to the left.

## Why the search covers every tanglegram

Fix an unlabelled left tree shape, label its leaves from left to right in one initial drawing, and transfer the labels across the matching. Every matching and right shape then correspond to some rooted binary tree on that label set. Every such right tree either is a single leaf or has a root that uniquely splits the labels into two nonempty subsets, each with its own tree. The separate verification described below checks all 46 left shapes and all 2,027,025 labelled right trees per shape. Relabelling can produce the same tanglegram more than once and does not affect its crossing number.

For a fixed left leaf order and a right node with child leaf sets A and B, let c count pairs in A × B where the member of B comes first on the left. This right node contributes either c or |A|·|B| − c crossings, depending on which child comes first on the right. Each leaf pair belongs to just one right node, where its leaves first share an ancestor. The best right layout therefore sums the smaller contribution at each node. Minimising that sum over left orders gives the crossing number.

`run.py` computes a vector of those sums, one entry per left order, for every right subtree. It retains one tree per distinct vector because a parent uses the subtree only through those sums and its leaf set. For each subset it also computes the largest available sum independently for each left order. If an entry in this upper-bound vector is already at most the incumbent, that branch cannot increase γ(n). The code packs the entries in an integer with one guard bit per entry. The entries count disjoint leaf pairs and stay at or below n(n−1)/2, so addition cannot carry between entries. Two reductions on the left preserve the minimum. Reversing both trees preserves every crossing, so the left root order can be fixed. Swapping two sibling leaves affects only their mutual pair, so each such pair can be made noncrossing and excluded from the sums.

A separate local NumPy implementation generated left shapes by inserting a new leaf above every possible node and removing duplicate shapes. It enumerated the right trees explicitly without profile deduplication or the sibling-pair reduction. For each left order it eliminated right trees that admitted a layout at or below the proposed upper bound. At sizes 8 and 9 every tree was eliminated. The main script also verifies the lower-bound examples by enumerating both trees' orders and counting paired leaves in opposite order.

## Reproduce

```sh
python3 -I run.py
```

The replay uses only Python's standard library. Its last line reports the exact interval `[11,11]` for the unrestricted maximum at nine leaves. The problem's machine-readable cells cover 16 and 32 leaves, so the nine-leaf result is for maintainer review.
