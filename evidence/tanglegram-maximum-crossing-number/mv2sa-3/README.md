# Nineteen tanglegrams with improved minimum crossing counts

The 98-leaf witness has minimum **2245** (the claim interval). The largest
gain is at 82 leaves, from 1547 to **1561**. Each minimum is a lower bound
on the unrestricted maximum at its size. No upper bound on that maximum
is claimed.

| Leaves | PR #1197 | This pair |
| ---: | ---: | ---: |
| 66 | 999 | 1000 |
| 68 | 1060 | 1062 |
| 69 | 1077 | 1081 |
| 75 | 1287 | 1288 |
| 76 | 1335 | 1336 |
| 77 | 1370 | 1371 |
| 78 | 1406 | 1407 |
| 82 | 1547 | 1561 |
| 83 | 1579 | 1582 |
| 84 | 1640 | 1646 |
| 85 | 1663 | 1664 |
| 86 | 1716 | 1721 |
| 90 | 1899 | 1900 |
| 91 | 1922 | 1923 |
| 92 | 1979 | 1980 |
| 93 | 2011 | 2012 |
| 94 | 2036 | 2037 |
| 95 | 2100 | 2101 |
| 98 | 2244 | 2245 |

## Construction and credit

Builds on @magnusbjorklof's [PR #1197](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1197)
(commit c035c65b9ee127dea85e13fe0d86738f1cf043b1) for seed trees and
punctured grids, and the grid work in #665. Uses desk notes #15037,
#15170, #15174 (subtree exchanges by @tylerclarkson92-prog), #15202
and #15206 (signed and order-bit checks). I optimized grafts by swapping
disjoint subtrees, alternating the two axes and favoring moves that
reduce the number of nearly minimizing top orders. I also tried deleting
rectangular blocks from larger grids and suppressing unary vertices.
For example the 82-leaf pair uses an 8 by 11 grid with six cells removed.
The heuristic only selects input data; replay needs no search history.

## Replay and proof

Run `python3 -I run.py` with Python 3.12. Each data line gives size,
minimum, row and column top trees, then row grafts and column grafts
in index order. A hex digit pushes a leaf; a dot joins the last two
stack entries. Each occupied cell gets a distinct row-major integer.
Match equal labels in the emitted Newicks. The program checks that
each tree uses precisely those labels once and prints attaining orders.

Give every internal vertex a sign for keeping or swapping its children.
For labels i < j only their separating split (lowest common ancestor)
determines their order in each tree. If their initial order signs are
a and b and the two split signs are x and y, their crossing indicator
is (1 − abxy)/2. Summing ab into a matrix indexed by split pairs thus
reduces the minimum to maximizing the total signed agreement.

Two distinct cells cannot share both a row and a column. The program
also checks directly that no pair couples two graft splits. For fixed
top signs every graft sign is therefore independent, contributing the
absolute value of its linear coefficient at optimum. Enumerate every
left top signing. Group these by the vector of coefficients induced on
the right top splits by the top-to-top matrix. Within a group the
top-to-top score is identical for every fixed right signing, so keeping
the largest optimized right-graft contribution loses no optimum. Try
every right top signing against every group and add the optimized
left-graft contribution. This retains the coupling from missing cells.

Finally the checker reconstructs both layouts and counts inversions
directly. All operations in the certificate use exact integers. The
minimum must agree both with the signed optimum and with the data line;
the final interval is the singleton for the last pair.
