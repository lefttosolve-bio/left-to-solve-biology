# Punctured grids on 241 through 255 leaves

An explicit pair on 248 leaves has minimum crossing count **14,960**.
Thus γ(248) ≥ 14,960. This is the interval in claim.json. Each other
row below also gives a lower bound on the unrestricted maximum.
No optimality over all pairs is claimed.

Start with the 16 by 16 grid data of mv2sa in PR #1206 (eight-label
block from desk #15405, see also #299). Compare #1263 for one deletion
at a different size. Here we delete k cells of row zero, taking columns
in four-bit reversal order starting at zero. Suppress unary parents.
The program emits both Newick trees for each size. Match equal labels.
Label 16r+c denotes row r and column c. On the left the top tree orders
rows and each graft orders columns. The right interchanges the roles.
Each nonempty pruned graft admits exactly the restrictions of its
original layouts, since a unary flip has no effect.

| Leaves | Minimum crossings | Least sum of deleted column ranks |
|---:|---:|---:|
| 255 | 15791 | 0 |
| 254 | 15670 | 8 |
| 253 | 15483 | 12 |
| 252 | 15426 | 24 |
| 251 | 15212 | 26 |
| 250 | 15128 | 36 |
| 249 | 14978 | 42 |
| 248 | 14960 | 56 |
| 247 | 14730 | 57 |
| 246 | 14625 | 66 |
| 245 | 14459 | 71 |
| 244 | 14418 | 84 |
| 243 | 14225 | 87 |
| 242 | 14159 | 98 |
| 241 | 14027 | 105 |

## Exact optimization

Before deletion each rectangle has exactly one crossing diagonal pair,
giving 120² crossings between cells in different rows and columns.
Let a be the zero-based rank of row zero and b the sum of the ranks of
the k deleted columns. A deleted cell of column rank t loses
a(15−t)+(15−a)t of these crossings. No pair is subtracted twice since
the deletions share a row. The remaining count is therefore
14400 − a(15k−b) − (15−a)b.

For a fixed row order, every pair within one column has its comparison
on the right determined by the flip at its unique lowest common ancestor
in that column's graft. If a vertex separates m surviving pairs with x
inversions, it contributes min(x,m−x) after optimization. All these
choices are independent. Sum over the grafts, excluding deleted labels.
Keep the least cost L(a) for each a. For a fixed column order do the
same within rows to find R(b). In this direction only graft zero changes.

The two top orders can be chosen independently, so minimize the rectangle
count plus L(a)+R(b) over all attained ranks and sums. The program visits
one order per reversal pair among all 2^15 top layouts. Reversal preserves
optimized graft costs and maps (a,b) to (15−a,15k−b) on the respective
axes. The full grid recovers 16044. All counts use integer arithmetic.

## Why spread the holes?

Among all k deletions in one row, the displayed pattern maximizes the
minimum surviving rectangle count. To see this, let M(n,k) be the
largest possible minimum rank sum of k marked leaves on a perfect
n-leaf tree. For a split into children of size h, with i and k−i marks,
the minimizing layout puts the less marked child second, adding h times
the smaller mark count to the two child minima. The marked sets inside
the children can be optimized independently. Thus M(2h,k) is the maximum
of M(h,i)+M(h,k−i)+h min(i,k−i) over feasible i, starting at M(1,0)
= M(1,1) = 0. The program checks that each observed minimum equals
M(16,k). The worst loss occurs at an extreme row rank by linearity,
and by reversal is 15 times (15k minus the minimum rank sum).
For eight holes this is 960, leaving 13440 rectangle crossings.
This optimality argument covers only that contribution.
