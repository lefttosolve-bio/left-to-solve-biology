# A 100-leaf tanglegram with 2,365 crossings at minimum

The interval [2365, 2365] measures the **minimum over layouts of the specified 100-leaf witness**. It implies γ(100) ≥ 2365. A second witness gives γ(26) ≥ 137. I also get a narrow interval for the maximum within one restricted class, namely 2365 to 2367 for complete 10-by-10 grids. The unrestricted maxima remain open.

The 100-leaf example improves on the 2318 witness in [PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) and the 2325 obtained by using two optimal ten-leaf examples from [PR 154](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/154) in a Cartesian construction. The 26-leaf example improves on 123 in [PR 385](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/385) and on 132 obtained by repeating the 13-leaf optimum reported in [PR 310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310). These comparisons refer to the reported computations, independent of their review status. See the [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309), and earlier grid constructions in [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) and [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256).

## Exact minimum

The matching identifies the cell (i,j) with label ni+j in an m-by-n rectangle. Both trees contain each cell once. The left tree groups by row and the right groups by column. Each group has its own binary subtree, called a graft. I searched for grafts whose cheap orders conflict, starting from cuts with high mean crossing costs against a common randomly oriented top tree. The replay needs only the final trees.

Consider a pair of rows and a pair of columns. Exactly one of the two diagonal cell pairs crosses, since whichever row and column come first, one diagonal has its two orders agreeing and the other has them disagreeing. This accounts for all pairs with distinct rows and distinct columns. It gives a fixed contribution of binom(m,2) binom(n,2).

For pairs in a common row, only the column top order and the individual row grafts matter. For each possible top order, optimize every graft by recursion. At a split into children X and Y, let c count pairs in X times Y that appear in reverse order in the top layout. The two possible local costs are c and |X||Y| − c. The cheaper choice adds to the optimized child costs, since each pair is counted only at its lowest common ancestor. Enumerating all top orders and minimizing the **sum** of the graft costs handles their shared constraint. The common-column calculation depends on the other top tree and the other grafts. Its choices are independent, so both minima can be attained at once.

The two exact totals are 2025 + 170 + 170 = 2365 and 78 + 59 + 0 = 137. The replay prints both pairs of Newick trees, their identity matching and attaining orders. It independently recounts all inversions in the attaining orders.

## Restricted upper bound

For any complete 10-by-10 grid, fix the column top shape and choose its nine flips independently and uniformly. At a split A|B of one row graft, each top split X|Y contributes the coefficient

    |A ∩ X| |B ∩ Y| − |B ∩ X| |A ∩ Y|

times its random sign to the difference of crossing costs between the two graft orders. Each pair has just one top ancestor at which it separates. The optimum cost at A|B is half of |A||B| minus half the absolute difference.

For each top shape, the program minimizes the sum of expected absolute differences over every possible graft using a subset recurrence. A singleton costs zero. For every unordered partition A|B of the set at the current node, add its expected absolute difference to the two optimal subset costs, then take the minimum. Every possible binary graft occurs in this recursion. Every top shape occurs by recursively joining two smaller shapes up to child swaps. Labels can be fixed in reference order because the graft recurrence permits all labelings. The 98 shapes give a minimum of 5472 in units of 1/512. For every graft, the expected optimized cost is therefore at most (45 − 5472/512)/2 = 17.15625. A minimizing shared top order costs at most its mean over all orders. Thus ten grafts cost at most floor(171.5625) = 171, and the identical argument for the other side gives 2025 + 171 + 171 = 2367.

All calculations in run.py use integers. The expectations sum over every sign pattern, omitting zero coefficients and multiplying back the exact power of two. There is no sampling error or numerical tolerance.
