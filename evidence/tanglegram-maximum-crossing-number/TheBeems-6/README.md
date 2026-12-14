# Four sharp grid constructions for tanglegrams

For each row of the table we give a pair of rooted binary trees with the indicated **minimum over layouts**. We also prove no other trees or attachments in the stated grid family improve on that minimum. The unrestricted maxima $\gamma(n)$ in the [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) are still open at these sizes.

| Leaves | Grid | Empty cells | Maximum agreement score of the witness | Minimum crossings |
|---:|:---:|:---|---:|---:|
| 26 | 4 × 7 | Two in the same column | 51 | **137** |
| 28 | 4 × 7 | None | 54 | **162** |
| 29 | 5 × 6 | One | 64 | **171** |
| 30 | 5 × 6 | None | 57 | **189** |

The 26-leaf example improves 123 in [#385](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/385). The 29-leaf example improves 167 in [#387](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/387). We found no earlier PR giving an explicit better witness at any of the four sizes. Each last-column value is a lower bound for the corresponding unrestricted maximum. The fourth row supplies the primary interval **[189,189]** for the 30-leaf witness in `claim.json`.

Run `python3 -I run.py` with assertions enabled and NumPy installed. The program includes the two Newick trees for each row and prints them together with the identity matching, the signed optimum and the crossing minimum. These examples are combinatorial objects. The construction does not use any observed phylogeny.

## Exact check of each witness

Give matched leaves the same label. Fix reference child orders and give each internal vertex a sign for keeping or reversing its order. Consider a left vertex with child label sets $A,B$ and a right vertex with child sets $C,D$. Their coefficient is
$$
 |A\cap C|\,|B\cap D|-|A\cap D|\,|B\cap C|.
$$
Each unordered pair of labels occurs exactly at its two lowest common ancestors. It contributes $+1$ for agreement and $-1$ for disagreement in the reference orders and changes sign under reversing either ancestor. Thus the sum of coefficients times the corresponding sign products equals $\binom n2-2c$ for a layout with $c$ crossings. Write $S$ for the maximum of this sum over all independent signs.

The verifier checks both leaf sets, counts every pair in the two products, and stores the nonzero coefficients as two-variable tables. At each step gather all tables containing one chosen variable. For each assignment to the other variables in them, replace the gathered sum by its maximum over the two values of that variable. This preserves the global maximum. Subtracting the minimum entry from a table and accumulating it as a constant allows constant tables to be dropped. The choice of smallest current neighborhood affects speed only. Saving the optimizing bit and tracing backwards recovers a maximizing assignment, with unconstrained bits set to zero. The verifier then forms the actual two leaf lists and counts disagreements directly. Four small tests compare the algorithm to enumeration of both sets of layouts.

The signed formulation follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). For related applications of elimination and rectangular constructions see [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184). Our search also tried pruning examples from [#321](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/321) and [#319](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/319). The proof depends only on the final trees and exhaustive grid bounds.

## What counts as a grid

Take a rectangular array and put one matched label in each occupied cell. On the left choose an arbitrary binary tree on the rows and replace each row leaf by an arbitrary binary tree on that row's occupied cells. On the right do the same for columns. All choices of orders, shapes, assignments within groups and allowed hole positions are included. In the 26-leaf class the two missing cells must lie in one column. The trees in the program use row-major labels starting at zero, with holes $(1,5),(3,5)$ for 26 and $(3,2)$ for 29. The verifier checks the row and column clades explicitly.

Fix the two top orders. Pairs in one row are optimized by that row's attachment against the top column order. Pairs in one column are optimized independently against the top row order. For the other pairs consider each two-by-two rectangle. A full rectangle has two diagonals, contributing opposite signs, so its score is zero. With all holes in one column a rectangle with two holes has no diagonal. A rectangle with one hole has one surviving diagonal.

Let $H$ be the set of rows missing a cell in the defective column. Sum the order signs comparing a row of $H$ with a row outside $H$, and take the absolute value $h$. Let $k$ be the absolute difference between the numbers of columns before and after the defective column. The total signed contribution of the surviving diagonals factors, up to sign, as the product of those two signed imbalances. Indeed each choice of a missing row, a complete row and another column contributes precisely one product of the two comparison signs, with the same overall sign convention. Reversing an entire top order negates this contribution without changing the optimized local scores. We may thus take the contribution to be $hk$.

At 26 leaves the two missing row positions $i,j$ give $h=|6-2(i+j)|$. At 29 the missing row position $i$ gives $h=|4-2i|$. Positions start at zero. In either case $h$ belongs to $\{0,2,4\}$. The defective column position $b$ gives $k=|6-2b|$ at 26 and $k=|5-2b|$ at 29.

## Enumerating attachment profiles

For a fixed top shape list all leaf orders with the top flip fixed. Every omitted order is the reversal of a listed one, with the same optimized score and absolute imbalance. Labeling the top leaves in reference order loses no choices since the attachment trees and missing positions range over all possibilities. Splitting shapes by child sizes and retaining one ordering at equal sizes gives 2, 3, 6 and 11 shapes on 4, 5, 6 and 7 groups respectively.

A profile lists the attachment's best agreement score against each top order. For an attachment split into disjoint nonempty sets $B,C$, count the $x$ pairs with the $B$ member earlier. With $m=|B|\cdot|C|$, add $|2x-m|$ to the sum of the two child scores. The absolute value implements the better root flip. A singleton starts at zero. Enumerating all bipartitions by giving the highest set bit to the first child and recursing on both parts therefore covers every labeled attachment. Duplicate profiles are interchangeable. A coordinatewise larger score profile may be discarded when minimizing the largest agreement. Some routines instead use local crossing counts $\min(x,|B|\cdot|C|-x)$ and then the dominance direction reverses.

The shape, layout and profile routines for the signed calculation adapt [our earlier #335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) under Apache-2.0. The present tests include two missing cells, an exact versus averaged split for one hole, and two full-grid bounds.

## Proving the four upper bounds

### 26 leaves

For every four-row top shape and every pair of missing rows, sum six full column profiles and add one for the two-leaf column. Full columns are interchangeable so multisets suffice. Group the resulting scores by $h=0,2,4$ and keep the maximum at each $h$. Retain the coordinatewise minimal triples $P$. There are eight. Missing groups are assigned $-1000$, too small to affect any maximum even with the imbalance correction.

To have $S\le51-2=49$, for any one such triple and every column order, the sum of the four row profiles must be at most
$$
 49-\max_h(P_h+hk).
$$
This is necessary because the two top orders can be chosen independently. The four rows are two full and two short ones, so group them into two pairs each consisting of one full and one short row. Let $L$ be the sum of the least coordinate totals for one full and one short row. If the total capacity is below $2L$, that case fails. Otherwise the excess over $2L$ bounds the excess of each row and of each pair over its own least total.

Enumerate every pair passing this filter. For each first pair, use a bit set per coordinate to mark the second pairs fitting the remaining capacity there. A nonempty intersection is necessary and sufficient for a fit. All intersections are empty. This checks 11 top shapes, seven possible defective columns and all eight triples. Since $S$ is odd, $S\ge51$ and the crossing number is at most 137.

### 28 leaves

Here the code works directly with crossing counts. Rectangles contribute exactly $\binom42\binom72=126$ crossings. Since the two top orders can be optimized separately, it suffices to bound the worst attainable minimum for each of the two local sums. The average over top orders gives an upper bound on the minimum. The best single-column average multiplied by seven and rounded down gives 10. For eight of the eleven seven-column shapes, the same test gives at most 26 for the sum of the four rows.

For the three remaining shapes test whether a sum of four row profiles can have every entry at least 27. Each of the 32 coordinates is one top order. If the maximum single-profile total is $M$, discard profiles with total below $32\cdot27-3M$. The three lists have 120, 120 and 256 entries before dominance pruning and 72, 96 and 112 after it. Search multisets in decreasing order of total. Stop a branch if the largest remaining total or the coordinatewise suffix maxima cannot reach the target, even with repetitions. The code packs one coordinate per byte. The largest sum is 40, so adding 128 in each byte and subtracting 27 causes neither a carry nor a borrow between coordinates. The high bit tests that coordinate. No sum passes. Thus at most $126+10+26=162$ crossings are needed.

### 29 leaves

On five rows form all sums of five full column profiles and one short column profile. Group by $h$ and take exact maxima as for 26 leaves. This time there are 28 undominated triples.

For the six-column order, first project each profile to its three sums over the groups $k=1,3,5$. Starting with a short row, add four full rows and discard dominated triples after every addition. For each nonempty group divide its total by the number of orders there. Round the result **up to the next even integer, allowing equality**. This lower bounds the group's maximum because the row score counts 70 pairs with signs and is even. The column score likewise counts 56 pairs. The missing-group convention is as above. After pruning there are 21 triples $Q$.

The maximum score is at least
$$
 \min_{P,Q}\max_{h,k}(P_h+Q_k+hk)=64.
$$
This proves a crossing upper bound of 171. Keeping exact maxima on the five-row side matters here. Using only rounded averages on both sides would give the weaker score bound 62.

### 30 leaves

The smallest full profile totals are 36 over eight orders of five rows and 88 over sixteen orders of six columns. The maximum column score is at least $6\cdot36/8=27$, hence at least 28 since 60 pairs give even parity. The maximum row score is at least $5\cdot88/16=27.5$, hence at least 29 since 75 pairs give odd parity. There is no imbalance term. The total score is at least 57, so at most 189 crossings are needed.

All calculations use Python integers or signed 64-bit NumPy arrays. Local scores are bounded by 21 in magnitude, group totals involve at most 32 orders and seven attachments, and the empty-group marker has magnitude 1000. All array arithmetic is within 100,000 in magnitude. Packed bit sets use arbitrary-precision integers. The four explicit witnesses attain the four class bounds.
