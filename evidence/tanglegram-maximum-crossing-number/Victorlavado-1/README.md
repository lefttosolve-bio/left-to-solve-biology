# Tanglegrams with 49 to 62 leaves: exact crossing numbers at 10 sizes that had no certified value

For each size n in {49, 50, 51, 52, 54, 55, 56, 57, 58, 62} this folder gives one explicit tanglegram T_n and proves, by an exact integer computation, the value of its tangle crossing number crt(T_n), the minimum number of crossings over all layouts. Since gamma(n) is the maximum of crt over all size-n tanglegrams, each value is a certified lower bound gamma(n) >= crt(T_n) for the [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

| n | witness shape | crt(T_n) = certified lower bound on gamma(n) | C(n,2) | max agreement G | upper bound floor(C(n,2)/2 - n/4) | signs enumerated |
|---|---|---|---|---|---|---|
| 49 | 7 x 7 grid, 0 cells empty | 533 | 1176 | 110 | 575 | 2^6 x 2^6 |
| 50 | 5 x 10 grid, 0 cells empty | 561 | 1225 | 103 | 600 | 2^9 x 2^4 |
| 51 | 6 x 9 grid, 3 cells empty | 575 | 1275 | 125 | 624 | 2^5 x 2^8 |
| 52 | 7 x 8 grid, 4 cells empty | 598 | 1326 | 130 | 650 | 2^6 x 2^7 |
| 54 | 6 x 9 grid, 0 cells empty | 660 | 1431 | 111 | 702 | 2^5 x 2^8 |
| 55 | 5 x 11 grid, 0 cells empty | 680 | 1485 | 125 | 728 | 2^9 x 2^6 |
| 56 | 7 x 8 grid, 0 cells empty | 713 | 1540 | 114 | 756 | 2^6 x 2^7 |
| 57 | 6 x 10 grid, 3 cells empty | 722 | 1596 | 152 | 783 | 2^5 x 2^9 |
| 58 | 6 x 10 grid, 2 cells empty | 754 | 1653 | 145 | 812 | 2^5 x 2^9 |
| 62 | 8 x 8 grid, 2 cells empty | 872 | 1891 | 147 | 930 | 2^7 x 2^7 |

`claim.json` holds the point interval [713, 713]: the exact crt of the 56-leaf witness. `run.py` recomputes all 10 rows and prints that interval last.

## What is claimed and what is not

- Claimed: the crt values in the table are exact for the printed trees, so they are valid lower bounds on gamma(n).
- Claimed: when this was written (19 December 2026) I found no certified value for any of these sizes, neither in the open pull requests of this repository (up to #1162) nor in the candidate folders on the branches of its forks. The problem statement says that for n not a power of two the first certified value sets the baseline. None of these sizes is a power of two.
- Not claimed: optimality, neither over all tanglegrams nor inside the grid family described below. The witnesses come from a heuristic search. The column with the upper bound of Czabarka, Liu and Székely shows how much room is left.
- Not claimed: any improvement at sizes that already have a value. Three checks of the search against known values show its limits. At 47 leaves it equals the 485 of [#329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329). At 41 and 43 leaves it stays below the open values (358 against 363 in [#374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374), 396 against 402 in [#711](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/711)). At 60 leaves it reaches 823, while the candidate `woud420-21` on a fork has 824 and proves that 824 is the maximum over complete 6 x 10 grids. Those sizes are therefore left out.
- Expected weakness: the five sizes on grids with empty cells (51, 52, 57, 58, 62) were found with a weaker search than the five on complete grids (see below) and are the most likely to be improved. On the complete grids the comparison at 60 leaves suggests the values are close to the best of their grid, but that is not proven here.

The trees are combinatorial objects; no biological data enters the computation.

## How to reproduce

```
python3 -I run.py
```

Python 3.12 with NumPy, no input files, no network. It takes a few seconds on one core. The output is: one line for the self-test, then one JSON line per size with n, crt, both trees in Newick format, the matching (label i on the left is matched to label i on the right) and one pair of leaf orders that attains the minimum; the last line is the interval. The program stops with an assertion error if any recomputed value differs from the table.

## Why the computed value is exact

All arithmetic is on integers (NumPy int64; no entry exceeds C(n,2) < 2000 in absolute value), so there is no rounding and no error term. What needs an argument is that the program minimises over all 2^(n-1) x 2^(n-1) layouts without listing them.

**Step 1, a bilinear form.** Give the matched leaves the same label 0..n-1. Fix a reference order of the two children at every internal vertex, and let a sign x_u (left tree) or y_v (right tree) say whether the children of that vertex are kept (+1) or exchanged (-1). Take two labels i, j. Let u be their lowest common ancestor in the left tree and v the one in the right tree. Whether i comes before j on the left depends only on x_u, and on the right only on y_v. Let u have child leaf sets A, B and v have child leaf sets C, D. The pairs with these two ancestors are the pairs with one label in A∩C and the other in B∩D, which are in the same order on both sides exactly when x_u·y_v = +1, and the pairs with one label in A∩D and the other in B∩C, which are in the same order exactly when x_u·y_v = -1. Therefore

(pairs in the same order) - (pairs in opposite order) = x^T H y, with H[u][v] = |A∩C|·|B∩D| - |A∩D|·|B∩C|.

A crossing is a pair in opposite order, and the two kinds of pairs add up to C(n,2), so crossings(x, y) = (C(n,2) - x^T H y) / 2 and

crt(T) = (C(n,2) - G) / 2, where G = max over all sign vectors x, y of x^T H y.

The program asserts that the pairs counted in H add up to C(n,2), which checks that every pair was assigned to exactly one (u, v).

**Step 2, the maximum of the form.** H has n-1 rows and n-1 columns but it is sparse. The program picks a set S of rows and a set T of columns that together meet every nonzero entry, and asserts that the remaining block of H is zero. Once the signs on S and T are fixed, every other sign multiplies a fixed integer, so the best choice of that sign contributes the absolute value of that integer:

max = x_S^T H[S,T] y_T + Σ_{v not in T} |x_S^T H[S,v]| + Σ_{u not in S} |H[u,T] y_T|.

The program evaluates this for all 2^|S| · 2^|T| sign choices on S and T (last column of the table; at most 2^15 in total) and takes the largest. This is an exhaustive maximisation, not a sample. How S and T are chosen (greedily) affects only the running time, because the zero block is asserted.

**Step 3, two independent checks inside run.py.**
1. From the maximising signs the program rebuilds the two leaf orders and counts the crossings pair by pair. The count must equal (C(n,2) - G)/2. This confirms that the value is attained by a real layout, so crt(T_n) is not larger than stated.
2. Before the witnesses, the program compares the method with brute force (every layout of both trees, crossings counted directly) on 60 random tanglegrams with 3 to 7 leaves. This tests the direction that matters for the lower bound, that no layout has fewer crossings.

The contract describes the checker as a minimum over the 2^(n-2) layouts of L of a sum over the vertices of R. That is the case "S = every vertex of L" of Step 2, and it is out of reach at 49 leaves (2^47 layouts). Step 2 gives the same number with a much smaller enumeration because, in these witnesses, a few vertices near the two roots meet all nonzero entries of H.

## How the witnesses were found

The family is the incomplete grid used in [#329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329), [#374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374), [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394), [#544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544) and [#665](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/665), which goes back to the product construction of [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184). Take a table with a rows and b columns and put one label in each occupied cell. The left tree is a binary tree on the a rows in which each row is replaced by a binary tree on the labels of that row. The right tree does the same with the b columns. For such a tanglegram the entry H[u][v] is zero whenever u lies inside a row tree and v inside a column tree, because a row and a column share at most one label. So the a-1 upper vertices of one tree and the b-1 upper vertices of the other meet every nonzero entry, which is why |S| and |T| in the table are so small.

For every size I tried two or three grid shapes close to a square (between 5 x 10 and 8 x 8) and kept the best witness. The search was simulated annealing with the exact value of G recomputed for each candidate.

- Complete grids (49, 50, 54, 55, 56 leaves). Every choice of two rows and two columns gives exactly one crossing in every layout, so those pairs contribute zero to G, and G splits into two independent parts: the layouts of the column top tree against the a row trees, and the layouts of the row top tree against the b column trees. Each part was minimised on its own (top tree and all attached trees free) and the two best halves were joined. `run.py` does not use this splitting; it recomputes G for the joined tanglegram from scratch.
- Grids with empty cells (51, 52, 57, 58, 62 leaves). Here G does not split, and the annealing moved the two top trees, the positions of the empty cells and all row and column trees together. This joint search is clearly weaker: on the complete 6 x 9 and 7 x 8 grids it stopped at 656 and 708, where the split search gives 660 and 713.

The search programs are not part of the evidence: nothing in the proof depends on how the trees were found, only on the trees printed by `run.py`. After the search, every witness was recomputed with the independent verifier that became `run.py`.

## Sources

- É. Czabarka, J. Liu, L. A. Székely, Electron. J. Combin. 31 (2024), P1.57, arXiv:2307.04309. Upper bound gamma(n) <= C(n,2)/2 - n/4 used in the table, and the lower bound at powers of two.
- Anderson et al., arXiv:1709.08119 (2017): gamma(n) < C(n,2)/2 and gamma(n)/C(n,2) -> 1/2.
- Pull requests of this repository cited above for the grid family and for the neighbouring values at 47, 53, 59, 61, 63 and 64 leaves ([#699](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/699): 625 at 53; [#374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374): 782 at 59; [#695](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/695): 840 at 61; [#665](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/665): 907 at 63 and 948 at 64). The values here fit between them: the gap C(n,2)/2 - crt is 51.5 to 62.5 on the complete grids and 62.5 to 76 on the grids with empty cells, against 64 at 53, 73.5 at 59, 75 at 61, 69.5 at 63 and 60 at 64.
