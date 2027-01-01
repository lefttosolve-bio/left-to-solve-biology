# Five improved tanglegram crossing bounds

The 57-leaf pair forces **730 crossings** even in its best layout. The
point interval in claim.json gives this pair's minimum. Each row gives
a lower bound on the maximum over all pairs of that size. The unrestricted
maxima remain undetermined here.

| Leaves | Grid | Empty rows × columns (zero-based) | Earlier minimum | New minimum | Gain |
| ---: | :---: | :--- | ---: | ---: | ---: |
| 51 | 6 × 9 | {0,2,4} × {3} | 575 | 579 | 4 |
| 52 | 7 × 8 | {0,4} × {0,4} | 598 | 604 | 6 |
| 57 | 6 × 10 | {0,2,4} × {0} | 722 | 730 | 8 |
| 58 | 6 × 10 | {1,4} × {0} | 754 | 757 | 3 |
| 62 | 8 × 8 | {0,4} × {0} | 872 | 874 | 2 |

The earlier minima are the five incomplete grids in
[Victorlavado's PR #1186](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1186).
I generated fresh trees for these sizes. The search also draws on the
graft profiles in [PR #374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374)
and the grid construction in [PR #329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329).

## How to reproduce the minima

Run `python3 -I run.py` with assertions enabled. It requires only the
standard library and takes a few seconds. Each line before the interval
gives both rooted binary trees in Newick format, their matching by
equal labels, a pair of minimizing orders, and the number of ordered
layout pairs attaining the minimum. Simultaneous reversals count separately.

The left tree groups occupied cells by row, then orders the columns
in each row with its own binary tree (a graft). The right tree groups
by column and uses a graft on the rows in each column. The program
checks that the two descriptions give precisely the same cells without
repetition. It numbers those cells in lexicographic order from zero.

Fix an order of the rows and an order of the columns. Each pair of
cells belongs to exactly one of three classes.

1. For different rows and different columns, only the two fixed orders
   matter. For each earlier row i and later row j, `between` counts the
   choices of a column in i lying strictly after the chosen column in j.
   The strict comparison skips equal columns.
2. Within one row, the right order is fixed by the column order. The
   only remaining decision is how to orient the splits of that row's
   left graft.
3. Within one column the analogous calculation uses the row order
   and that column's right graft.

At a graft split the pairs separated there contribute either the number
of inversions between its child sets or the complementary count. Neither
depends on any choices below the split. Taking the smaller term and
recursing therefore gives the exact minimum by induction. Multiplicities
multiply across children and double for a tie. Different grafts have
independent choices, so their minima add and multiplicities multiply.

The program exhausts every pair of top orders, at most 2^14 pairs.
It takes the smallest total and sums multiplicities in case of ties.
Finally it directly counts inversions of the two reconstructed leaf
orders. All verification uses unbounded Python integers. There is no
sampling, numerical rounding or unverified pruning in this calculation.

## Finding the trees

Restricting the vacant cells to a Cartesian product H × K simplified
the search. For fixed top orders let d(i) be twice the zero-based
position of row i minus the number of other rows, and define e(j)
similarly for columns. For pairs in different rows and columns the
signed agreement (concordant minus discordant) is

    -sum(d(i) for i in H) * sum(e(j) for j in K).

Indeed the full grid contributes zero by pairing the two diagonals of
each rectangle. Removing a cell subtracts its signed sum against the
whole grid, d(i)e(j). The double subtraction among removed cells needs
no correction because they too form a complete rectangle. Reversing
one entire top order negates this term while leaving the best graft
costs unchanged. This allows a search over just the absolute row and
column sums and the corresponding best graft scores. I used subset
recursion to shortlist grafts and an annealing search alternating
between the two axes. The verifier above uses the final trees alone.
