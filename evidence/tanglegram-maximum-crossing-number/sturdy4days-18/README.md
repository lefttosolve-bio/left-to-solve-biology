# How far can a six-by-seven grid go?

I get the following lower bounds for the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

$$
\gamma(37)\ge292,\qquad \gamma(38)\ge311,\qquad \gamma(39)\ge329.
$$

The 37-leaf example improves 290 in [PR 374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374). The 39-leaf example has **exactly 329** as its minimum over all layouts. This is the quantity in `claim.json`. The verifier also determines the exact best minimum in the following family at **every size from 37 to 42**, and which upper trees and holes can attain it.

Take a six-by-seven table, with a distinct matched label in each occupied cell and at most five vacant cells. The left tree has one arbitrary subtree per row, grafted to a binary tree with six leaves. The right tree does the same for columns. All trees are rooted and binary. Write $b(n)$ for the greatest minimum crossing number in this family. A **template** specifies the two upper trees and positions of the holes, up to isomorphisms of the two trees transporting the holes. The two axes are distinguished by their different sizes. We count a grid with its decomposition. We make no uniqueness assumption for decompositions of an unmarked tanglegram.

| Leaves | Holes | $b(n)$ | Optimal score $s$ | Attaining templates | Minimizing layout pairs in example A |
|--:|--:|--:|--:|--:|--:|
| 37 | 5 | 292 | 82 | 1 | 11,036,672 |
| 38 | 4 | 311 | 81 | 10 | 3,469,312 |
| 39 | 3 | 329 | 83 | 1 | 2,310,144 |
| 40 | 2 | 347 | 86 | 1 | 11,571,200 |
| 41 | 1 | 363 | 94 | 1 | 139,616,256 |
| 42 | 0 | 388 | 85 | 3 | 59,768,832 |

Uniqueness here concerns the template alone. Many graft choices are possible. At 39 the three holes can be placed in a single column. At 40 the restriction to six by seven **costs five crossings** compared with the 352 attained by both five by eight and four by ten in [desk #5689](https://github.com/sturdy4days/left-to-solve-biology/tree/c96c384de50a84c4491c3eed62c7f916df74f441/evidence/tanglegram-maximum-crossing-number/sturdy4days-16). All upper bounds in this submission concern $b$, and the examples give unrestricted lower bounds.

Run `python3 -I -B run.py` with NumPy 2.0 or later and assertions enabled. The computation uses no network, input files or optimization libraries. It checks all **17** representatives, then the extremal and classification claims, before printing the interval. Only the 39-leaf minimum is needed for the interval.

## 1. How to read the examples

`EXAMPLES` gives the two upper trees on row and column numbers, then the row grafts on column numbers and column grafts on row numbers. Number occupied cells in row-major order starting from zero. The program checks agreement of the two descriptions. Each JSON example line prints both trees in Newick notation, the matching by equal label, two attaining orders, the exact minimum, its multiplicity, the number of optimal upper order pairs and a crossing histogram starting at the minimum. The breakdown triples count crossings between distinct rows and columns, within a row and within a column, respectively.

Here are all the templates obtained. A dot is a leaf and parentheses join two children. The shape numbers use zero-based indexing into the two printed lists.

| Tree | Shape |
|---|---|
| 6.4 | `((..)((..)(..)))` |
| 6.5 | `((.(..))(.(..)))` |
| 7.8 | `((..)((..)(.(..))))` |
| 7.9 | `((.(..))(.(.(..))))` |
| 7.10 | `((.(..))((..)(..)))` |

Read leaves from left to right starting at zero. Cell $(i,j)$ has index $7i+j$.

| Example | Row shape | Column shape | Holes |
|:--|--:|--:|:--|
| 37A | 4 | 8 | 6, 12, 20, 26, 33 |
| 38A | 5 | 8 | 5, 12, 26, 33 |
| 38B | 5 | 8 | 6, 12, 27, 33 |
| 38C | 5 | 8 | 5, 13, 27, 33 |
| 38D | 5 | 8 | 13, 19, 27, 33 |
| 38E | 5 | 8 | 13, 19, 34, 40 |
| 38F | 5 | 9 | 8, 11, 29, 32 |
| 38G | 5 | 9 | 6, 12, 27, 33 |
| 38H | 5 | 9 | 5, 13, 27, 33 |
| 38I | 5 | 9 | 7, 12, 28, 33 |
| 38J | 5 | 9 | 8, 12, 29, 33 |
| 39A | 4 | 8 | 5, 19, 33 |
| 40A | 5 | 8 | 12, 33 |
| 41A | 4 | 8 | 19 |
| 42A | 4 | 8 | none |
| 42B | 4 | 9 | none |
| 42C | 4 | 10 | none |

For a fixed pair of upper orders, a pair in different rows **and** columns is already decided. Within one row the other side's order depends only on column order, so enumerate that row's graft layouts independently. The same holds for each column. No pair belongs to both kinds of graft. The program enumerates all $32\cdot64$ upper order pairs, adds the local minima, multiplies the local multiplicities, and sums over tied optima.

For the full distribution each block instead gives a polynomial with one monomial per layout, of degree equal to its crossing count. Multiply, shift by the number of already decided crossings and sum over upper orders. Integer evaluation at $2^{2n-1}$ encodes all the coefficients without carries because the total number of ordered layouts is $2^{2n-2}$. The program checks this mass, symmetry under reversing one side, agreement of the first nonzero coefficient with the minimum count, contiguity at every node of the attaining orders and their inversion count.

## 2. A separate calculation for the upper bounds

Represent a layout by independent signs on internal vertices. A pair contributes $+1$ for like order and $-1$ for opposite order. The maximum signed sum $G$ gives minimum crossings $(N-G)/2$ with $N=\binom n2$. In particular $G\equiv N\pmod2$.

For each row-tree split $A,B$ and column-tree split $C,D$ let $h(A,C)$ count occupied cells in that rectangle. Form the matrix
$$
H_{AB,CD}=h(A,C)h(B,D)-h(A,D)h(B,C).
$$
Each pair in different rows and columns contributes at its two lowest common ancestors. With upper signs $x,y$, their total signed agreement is $x^\top H y$.

For two child sets $E,F$ in a row graft, put
$$
f_{E,F}(y)=\left|\sum_{e\in E,\ f\in F}\operatorname{ord}_y(e,f)\right|,
$$
where the order sign is $+1$ when $e$ precedes $f$ in the column order and $-1$ otherwise. The absolute value optimizes this single graft sign. The program computes it by summing over column splits, just as for $H$. Let $X(y)$ sum these absolute values for all row grafts, and $Y(x)$ the analogous sum for all column grafts. All graft signs optimize independently. Reversing either entire upper order preserves both sums and allows either sign of the upper term. Thus exactly
$$
G=\max_{x,y}\{P(x,y)+X(y)+Y(x)\},\qquad P(x,y)=|x^\top H y|.
$$
Identify opposite sign vectors on each side. This leaves 16 choices of $x$ and 32 of $y$. This second calculation searches for small $G$, since the object is to maximize the minimum number of crossings.

## 3. Screening every possible template

Split the number of leaves into two positive sizes recursively, ordering children first by size and then shape code. This generates each unordered shape once. There are six choices on the left and eleven on the right. For each pair generate every choice of $42-n$ holes. No row or column can be empty.

A shape's automorphisms consist of automorphisms below its children, followed by a possible exchange if the children are isomorphic. For each pair of shapes take the **minimum** integer with bits at the hole indices under all these actions. To screen cheaply, first require only that no one exchange at equal siblings decreases this integer. Adjacent equal-sized children occupy two contiguous intervals of equal length on their axis. The swapped bits are translates by a fixed amount, so this is one masked comparison per exchange. A minimum always survives. `canonical` uses the full product of automorphism groups when identifying the remaining templates.

Consider testing $G\le s$. For each possible graft leaf set, compute the minimum **sum** of its profile over opposite sign choices. For a singleton it is zero. Otherwise minimize the two child minima plus $\sum_y f_{E,F}(y)$ over all unordered bipartitions. Write $a$ for the sum of these minima for the six row grafts and $b$ for the seven column grafts. In this section $b$ denotes the latter sum, separate from the function $b(n)$. Then
$$
\sum_y X(y)\ge a,\qquad \sum_x Y(x)\ge b.
$$
Also $X(y)\ge p_X=\sum_i\lfloor r_i/2\rfloor$ for row sizes $r_i$. Each split with both child sizes odd costs at least one by parity. Their number telescopes using the difference between the parent floor and the two child floors. Likewise $Y(x)\ge p_Y$.

The six counts printed by `sift` are survivors after these steps.

1. Apply the single-exchange inequalities.
2. Require $a+2b\le32s$ by averaging over uniform upper orders.
3. Couple distinct row-tree signs to distinct column-tree signs, greedily selecting entries of $H$ by magnitude. For a selected nonzero entry make the paired signs equal or opposite according to its sign, with independent fair signs for different pairs and the unused variables. Each side is still uniform. Every unselected bilinear term has expectation zero. Thus $\mathbb E P$ is at least the sum of selected magnitudes. Add 32 times this sum to the left side of step 2.
4. Require $\max P+p_X+p_Y\le s$. For fixed signs on one side, maximizing the bilinear form over the other is a sum of absolute values.
5. Each $X(y)$ is at most $s-\max\{p_Y+\max_x P(x,y),\lceil b/16\rceil\}$, since $P$ is nonnegative. The sum of these ceilings must accommodate $a$. Test the transpose too.
6. Pair each of the 32 choices of $y$ with one of two copies of each $x$, greedily. For the sum $g$ of the paired $P$ entries require $a+2b+g\le32s$. This holds for **every** pairing.

## 4. Completing the graft search

`exclude` first repeats step 6 with an assignment algorithm. Only the fact that the output is a bijection is used, and that is checked. Let $g$ now denote its paired sum. Any solution satisfies
$$
Y(x)\le \min\left\{s-p_X-\max_y P(x,y),\quad s-\left\lceil\frac{a+\sum_y P(x,y)}{32}\right\rceil\right\},
\qquad
\sum_x Y(x)\le \left\lfloor\frac{32s-g-a}{2}\right\rfloor.
$$
The first two bounds follow by maximizing or averaging at that $x$. The last follows by adding the paired inequalities.

`grafts` generates all profiles by adding the two child profiles and the split cost vector. At a fixed leaf set, discard duplicates and optionally discard profiles dominated coordinatewise by a smaller one. Replacement leaves the opposite tree and all costs above that subtree unchanged, so feasibility is preserved. The first 32 low-sum profiles are used for dominance tests. This limits comparisons and places no limit on the profiles retained.

`combinations_of` forms all possible sums subject to the coordinate and sum bounds. When considering one choice or partial sum, reserve at least the separate minima of the remaining sets in each coordinate and in total sum. These are necessary conditions even if the minima cannot be reached together. Remove exact duplicates after each addition. The memory guard aborts the program if exceeded.

For each surviving $Y$ there is a ceiling
$$
C(y)=s-\max_x\{Y(x)+P(x,y)\}.
$$
We need some $X\le C$. Drop ceilings of sum below $a$. At 41 leaves the three digit strings in `PRICES` propose nonnegative integer weights $w$ on the 32 coordinates. For each such vector **recompute** the left side of
$$
\sum_{\text{rows }i}\min_{\text{graft on }i} w\cdot X_i \ \le\ w\cdot C .
$$
Drop any ceiling violating it. This test alone finishes three cases. It requires only dot products and minima over the same profile sets.

Finally form the possible $X$ sums using the coordinatewise maximum of the surviving ceilings and the smaller of their largest sum and $32s-g-2b$ as bounds. Test each actual ceiling against the resulting profiles. Finding any feasible combination fails the proof at this stage.

Each attaining example is assigned to its template from its actual trees. Test at $s-2$ on those templates to exclude strict improvements, and at $s$ everywhere else to exclude every additional tie. The first screening at $s$ is valid for both. The last column below lists exclusions in order of reason code, from 0 to 5.

| $n$ | After single exchanges | Survive screening | Distinct tested | Assignment, no $Y$, no ceiling, prices, no $X$, incompatible |
|--:|--:|--:|--:|:--|
| 37 | 4,334,525 | 824 | 757 | 447, 63, 178, 0, 68, 1 |
| 38 | 693,396 | 124 | 120 | 38, 13, 35, 0, 29, 5 |
| 39 | 93,859 | 24 | 22 | 4, 6, 6, 0, 6, 0 |
| 40 | 10,605 | 38 | 38 | 6, 16, 10, 0, 5, 1 |
| 41 | 920 | 53 | 53 | 10, 25, 10, 3, 4, 1 |
| 42 | 66 | 6 | 6 | 0, 4, 0, 0, 2, 0 |

All arithmetic affecting the conclusion is integer. Cell masks use 42 bits of an unsigned 64-bit word. A single determinant, a signed partial sum over entries, or a sum of local costs involves at most $\binom{42}2=861$ pairs, each counted at most once. Signed 16-bit arrays suffice for these quantities and their differences. Profile totals over at most 32 coordinates use widened sums. The greedy penalty 2,000 exceeds every possible entry. Assignment potentials, encoded polynomials and multiplicities use Python integers.

## 5. Prior work and scope

TheBeems used product and incomplete grids in [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [PR 329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329) and [PR 335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335). In particular PR 329 gave 289 at 37 and 362 at 41. lucasfreund2-cmd used split profiles and dominance in [PR 374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374), reaching 290 and 363 respectively. The latter example belongs to the unique optimal 41-leaf template above. Credit for reaching 363 belongs to that contribution. At 42 the value also follows from the complete-grid calculations in desk #5689. The new calculation treats all hole placements, proves optimality in this family, and identifies every attaining template.

I used the upper-sign method of my earlier desk #5689. Exploratory searches included SciPy/HiGHS to propose grafts and separating weights. No solver status or numerical tolerance enters the verifier. Written by sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
