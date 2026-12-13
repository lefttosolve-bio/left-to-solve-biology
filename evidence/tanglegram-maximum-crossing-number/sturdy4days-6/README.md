# A new 28-leaf tanglegram and seven exact crossing maxima

The interval in this folder is **[163, 163]** for the minimum over layouts of the explicit 28-leaf example in `run.py`. This improves 162 in [TheBeems's #394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). The question is [the largest crossing number of a size-$n$ tanglegram](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The labels on both sides are 0 through 27, matched to themselves.

I also obtain seven exact values for the unrestricted maximum. The proof and its standalone replay follow the witness check.

## Checking the witness

Run `python3 -I run.py` in this folder. The file uses only the standard library. It prints the two trees in Newick format, the matching, the number of pairs of each kind, the optimum for each class of upper layouts as a histogram, one pair of minimizing orders, the multiplicity, and the interval.

Both trees have the same upper structure $((0,(1,2)),(3,(4,5)))$. Each number in this structure stands for a subtree. The sets of labels in a left subtree and a right subtree intersect as follows, in structure order.

```text
1 1 1 1 1 1
0 0 1 0 0 1
1 1 1 1 1 1
1 1 1 1 1 1
1 0 1 0 1 1
0 1 1 1 0 1
```

This is a six-by-six grid with eight cells missing. The two trees inside the grid are specified by the six grafts on each side. I found the grid by retaining the partial matchings that resisted the upper-bound search and reconstructing a pair of compatible score lists.

There are $2^5=32$ orders of the six subtrees on each side. For each of the 1,024 pairs of these orders the code minimizes the number of inverted pairs directly.

* For the 266 pairs of labels lying in different subtrees on both sides, both relative positions are fixed.
* For the 58 pairs in a common left subtree, the right upper order fixes their right positions relative to one another because no matrix entry exceeds one. For each left subtree try all its orders and minimize the number of such inversions.
* The 54 pairs in a common right subtree are handled by the same rule on the right.

The three sets are disjoint and have total size $\binom{28}{2}=378$. Every internal order is used in only one of the separate minimizations. Hence these minima add, their numbers of realizations multiply, and every complete pair of layouts is accounted for. There are $2^{54}$ pairs before minimization.

| Minimum for fixed upper orders | 163 | 165 | 167 | 169 | 171 | 173 | 175 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pairs of upper orders | 336 | 320 | 128 | 176 | 32 | 16 | 16 |

Exactly **63,488 pairs of complete layouts** achieve 163. The replay also counts inversions on one reconstructed pair of complete orders. This calculation uses no general bound on crossing numbers.

The grid method builds on [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233), [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) and #394, and on the grid calculations in [candidate #4950](https://github.com/sturdy4days/left-to-solve-biology/tree/1044b56925c546f089e2ce577ebfefa958d8025b/evidence/tanglegram-maximum-crossing-number/sturdy4days-2). The 28-leaf example and the replay here are new.

Contributed by sturdy4days with Codex, model gpt-6.3-astra, under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## Exact tanglegram crossing maxima at 23, 25, 26, 27, 28, 30 and 32 leaves

I obtain the following exact values by a computer-assisted proof.

$$
\begin{gathered}
\gamma(23)=102,\quad \gamma(25)=126,\quad \gamma(26)=137 \\
\gamma(27)=150,\quad \gamma(28)=163,\quad \gamma(30)=189 \\
\gamma(32)=220
\end{gathered}
$$

This is a finite proof for the [largest crossing number of a size-$n$ tanglegram](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The upper bounds include arbitrary binary tree shapes and all matchings. I give the new 28-leaf witness above and prove the universal upper bounds here. At the other sizes I use earlier examples by other authors. Section 6 credits their contributions and gives the results of a separate check of all seven witnesses.

The method is to leave whole subtrees unspecified on **both** sides. A table of intersection counts describes the matching to the depth currently needed. A split of one block replaces its row or column by a pair summing to it. Crucially, the table also supplies a bound on how much the unspecified subtrees can interfere with each other's contributions. I use that bound to choose correlated signs and to compare all possible score lists for the remaining small blocks.

The rest of this document is for human review. Both programs for the general result are included in Section 7. The automated interval check at the beginning concerns only the explicit 28-leaf witness.

## 1. Score and partial trees

Use equal labels for matched leaves. At a vertex of the first tree with child sets $A,B$ and a vertex of the second with child sets $C,D$, write
$$
H_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.
$$
Each unordered pair of labels contributes one unit with sign to a single entry, at its two lowest common ancestors. Choosing which children to swap amounts to independent sign choices at all vertices. Consequently, with $N=\binom n2$,
$$
G=\max_{\xi,\eta}\xi^{\mathsf T} H\eta,
\qquad
\operatorname{crt}=(N-G)/2 .
$$
All sign sums have the parity of $N$. To prove $\gamma(n)\le b$ it suffices to exclude $G\le s=N-2b-2$. We search for such an exception.

Stop both trees at arbitrary frontiers. Write $T_i$ for the blocks of the first frontier and $U_j$ for those of the second. Each is a subtree, possibly a single leaf. Vertices above a frontier will be called upper vertices. The data are the two upper trees with block sizes at their leaves, and the table $M_{ij}=|T_i\cap U_j|$. Put
$$
H=\begin{pmatrix}H_{00}&H_{01}\\ H_{10}&H_{11}\end{pmatrix}
$$
with upper vertices first on each side. The table determines $H_{00}$ exactly by summation over rectangles. Nothing within a block is required to be balanced, a grid or of a prescribed shape.

Let $x,y$ be signs for the upper vertices of the first and second tree. For any completion write
$$
 X(y)=\|H_{10} y\|_1,\qquad Y(x)=\|H_{01}^{\mathsf T}x\|_1,
 \qquad P(x,y)=|x^{\mathsf T} H_{00}y|.
$$
Each of these functions is unchanged by negating all the signs of either argument. In the replay a sign list represents one of each pair of global negatives. An empty sign list has one assignment.

## 2. Bounds valid at every frontier

Put $p_T=\sum_i\lfloor |T_i|/2\rfloor$ and define $p_U$ similarly. In a subtree of size $m$, the number of splits into two odd sizes is $\lfloor m/2\rfloor$. This follows by telescoping the floors at the children and their parent. For a split of sizes $a,b$ the signed row sum has parity $ab$, since it compares precisely those $ab$ leaf pairs. For any fixed $y$, choose **all** first-tree signs to maximize the part involving $y$, then optimize the remaining second-tree signs. Thus
$$
 G\ge\|H_{00}y\|_1+X(y)+p_U.                                      \tag{1}
$$
The same lower bound applies with the roles of the trees exchanged. In particular $G\ge\max P+\max(p_T,p_U)$. The sum of absolute values in a single row or column of $H_{00}$ is at most $\max P$. Averaging (1) over $y$ gives another necessary test applied before computing this maximum.

We strengthen this parity bound. Define
$$
 J=\sum_{ij}\left\lfloor M_{ij}/2\right\rfloor .
$$
Then **for every** $y$ one has $X(y)\ge p_T-J$. In fact a row inside a first-tree block with two odd child sizes gives at least one unless both children have odd counts in some common second-tree block. To see this, the parity of its sum over upper columns is the parity of the product of the two child sizes less the sum of the products within individual second-tree blocks. For a fixed cell, the number of internal splits of its row block giving two odd counts of labels in the cell is exactly the floor of half its entry, by the same telescoping argument. Summing over cells bounds the number of lost units by $J$. Thus (1) gives
$$
 G\ge\max P+p_T+p_U-J.                                           \tag{1a}
$$
The replay tests (1a) using the maximum of $\|H_{00}y\|_1$ or its transpose.

We also have
$$
 G\ge\max_y X(y)+\max_x Y(x).                                      \tag{2}
$$
Indeed these two maxima use disjoint sign variables. After attaining them, simultaneously negate the two sign sets used for the first maximum if necessary. This preserves both maxima and can make the sum of the two other terms nonnegative.

Write
$$
 K_T=\sum_i\binom{|T_i|}{2},\qquad
 R=\sum_{ij}\binom{M_{ij}}{2}.
$$
The block $H_{10}$ receives exactly $K_T-R$ pair contributions, so $\max X$ has this parity. A lower bound for the uniform mean of $X$ therefore rounds up to the next integer of that parity, including equality. Use the corresponding rule for $Y$ in (2).

### Bounding interference inside cells

At any internal split of a first-tree block let $a,b$ now be **vectors** giving the numbers of leaves in the two children by second-tree block. The upper part of this row is the vector $h$ with entries
$$
 h_v = a(C_v)b(D_v)-a(D_v)b(C_v),
$$
where $C_v,D_v$ are sets of second-tree blocks and $a(C)=\sum_{j\in C}a_j$. At most $d=\sum_j a_jb_j$ unit contributions of the row lie in $H_{11}$. Therefore, for **every** choice of the remaining second-tree signs, optimizing this row gives at least
$$
 \max\bigl\{|h\cdot y|-d,\ (\|a\|_1\|b\|_1)\bmod 2\bigr\}.
$$
Let $X_d(y)$ be the sum of these bounds over the internal vertices of all first-tree blocks, and define $Y_d(x)$ by transposition. For every pair of upper sign choices,
$$
 G\ \ge\ P(x,y)+\max\{X(y)+Y_d(x),\ X_d(y)+Y(x)\}.                 \tag{3}
$$
To see the first term, globally negate $x$ if needed to make the upper contribution positive or zero. First choose the lower first-tree signs to realize $X(y)$. Each remaining column can then be optimized and has the stated lower bound. The second term follows by interchanging the two sides. In particular the two appearances of $d$ in (3) account for interference in different orders of optimization.

### Coupling the two upper sign choices

All means here are uniform over signs. We can average (3) over **any** joint distribution with the two uniform marginals. If that distribution gives expected $P$ at least $g$, then
$$
 G\ge g+\max\{\overline X+\overline{Y_d},\ \overline{X_d}+\overline Y\}.    \tag{4}
$$

For a quick $g$ take a maximum-weight partial matching of the rows and columns of $H_{00}$ with weights $|(H_{00})_{ij}|$. Draw independent fair signs, using the same sign or its negative at paired coordinates according to the sign of their entry. Each side separately is still uniform. The expected signed sum is the matching weight because every other term has mean zero. This also bounds the expected absolute sum from below. The subset recursion in the program processes a row at a time, either skipping it or removing one available column.

For a second choice of $g$, list the upper sign representatives on each side, repeating the smaller list to match the larger one. Their lengths are powers of two. Pair the lists by an assignment with weights $P(x,y)$ and take the mean of those weights. Add independent global negations to recover uniform signs if needed. The replay uses a capacitated Hungarian algorithm. With $a\ge b$ representatives on the two sides, assign the $a$ items to the $b$ possible partners, each with capacity $a/b$. The code checks each assignment, the count at every partner and the dual inequalities for costs $-P$ when $b>1$. For $b=1$ the assignment is unique. Only feasibility matters for the bound. The mean is computed from the assigned entries, so a suboptimal assignment could only weaken the test.

In the early tests we can skip this calculation when a coupling cannot help. Its mean is at most the smaller of the two expectations of $\|H_{00}y\|_1$ and $\|H_{00}^{\mathsf T}x\|_1$ since either one-sided optimization dominates the joint score. We use the cheaper coordinate matching for fewer than eight frontier blocks in total. At the small-block stage we always use the sign-list assignment.

## 3. Minimizing over all unseen branches

Represent the contents of a subtree in a first-tree block by its vector $v$ of counts in the second-tree blocks. Every possible next split is a pair $a+b=v$ of nonzero nonnegative integer vectors. Swapping the pair only changes the sign of a row, so one representative of each unordered pair is enough. **Equal vectors are included.** The lower contributions at the split for $\overline X$ and $\overline{X_d}$ are
$$
 \mathbb E_y |h\cdot y|,\qquad
 \mathbb E_y\max\{|h\cdot y|-d,(\|a\|_1\|b\|_1)\bmod 2\}.
$$

For each of these objectives the price of $v$ is zero at a single leaf. Otherwise minimize the sum of the two child prices and the split contribution over $a+b=v$. At the frontier sum the prices of the rows of $M$, and analogously use the columns. Linearity of expectation permits the same signs in every split. The componentwise minima may choose different trees. A true completion has to pay at least each lower bound, which is all we use. The recurrence depends on the opposite upper tree shape and on $v$. The sizes of the opposite blocks enter through $v$, so identical unlabeled shapes can share the same memo table.

### An additional bound using all signs on one side

Consider a single split as above, including splits **above** the first frontier, whose child count vectors are already known. Give independent fair signs to *all* second-tree vertices and optimize the first-tree signs. The mean of the full absolute sum at the split is at least
$$
 \mathbb E\left|h\cdot y+\sum_{\ell=1}^{q}\epsilon_\ell\right|,
 \qquad q=\sum_j\bigl(a_j+b_j-\gcd(a_j,b_j)\bigr),                 \tag{5}
$$
where $\gcd(0,0)=0$ and the new signs are independent and fair.

For completeness, in the $j$-th opposite block count the labels from the two children of our split. At every merge of two nonnegative count vectors, the gcd of their sum plus their absolute determinant is at least the sum of their gcds. This is immediate for a zero vector or parallel vectors. Otherwise the determinant magnitude is at least the product of the two positive gcds, and the gcd of the sum is at least one. Telescope from the unit or zero leaf vectors. This gives at least $a_j+b_j-\gcd(a_j,b_j)$ total absolute coefficient mass in this block. Replacing an integer coefficient of magnitude $c$ by $c$ independent unit coefficients cannot increase the absolute moment. Conditional on the other signs, interpolate the convex function between the endpoints $-c,c$ and use the mean zero of the replacement. Removing any unused unit signs can only decrease the moment by Jensen's inequality. This proves (5), also when there are other upper coefficients.

Sum (5) directly for known upper splits and use the same minimum recurrence for each unresolved first-tree block. The result is a third lower bound for $G$. Repeat in the other direction. To save time, above a size cutoff of ten in the minimum recurrence we use zero for the first two objectives and a size-only price for the third. For the latter, forget the entire upper geometry in (5) and treat the whole opposite tree as one block. For each split of a size $m$ into $k,m-k$ add the mean absolute sum of $m-\gcd(k,m-k)$ unit signs to the two size-only child prices, minimizing over $k$. This remains a lower bound by the same argument. If a recursive call on a large block uses this shortcut, no refinement of that block is ruled out on its own.

## 4. Keeping the whole list of scores

When all blocks have at most seven leaves, store a pair of lists for each possible completion of a block. On the first side these lists have one entry per representative $y$ and record the contributions to **both** $X$ and $X_d$. At each unordered split of the count vector add, pointwise, one list pair from each child and the split's own pair of lists. At a singleton use an all-zero pair. Discard duplicate pairs of lists. This covers every assignment of colors to the leaves of every hidden shape. The same computation on the other side uses representatives $x$ and lists for $Y,Y_d$.

Sum these pairs over the blocks of one side, retaining the following necessary bounds. For the first side, let $m_Y$ denote the parity-rounded lower bound for $\max Y$ from (2). The notation $\operatorname{lb}$ means one of the lower bounds just obtained.
$$
\begin{aligned}
 X(y)&\le \min\{s-m_Y,\ s-p_U-\max_x P(x,y)\},\\
 \overline X&\le s-g-\operatorname{lb}(\overline{Y_d}),\\
 \overline{X_d}&\le s-g-\operatorname{lb}(\overline Y).
\end{aligned}
$$
The analogous bounds hold on the other side. Every individual list value must be at most $s$. At an intermediate step, add the sum of the **separate minima** of all unprocessed blocks for each coordinate or mean under test. For a single block this also tests its list pairs against the minima for all the others. Requiring all these bounds cannot lose a feasible choice. The sets of equal lists may again be merged.

For each surviving pair $X,X_d$ on the first side it remains to look for one pair $Y,Y_d$ on the second satisfying
$$
\begin{aligned}
 Y(x)&\le\min\{s-\max X,\ \min_y(s-P(x,y)-X_d(y))\},\\
 Y_d(x)&\le\min_y(s-P(x,y)-X(y))
\end{aligned}
$$
at every $x$. These are precisely (2) and (3) as upper limits on the second list pair. Negative limits or limits with means below the known lower bounds can be rejected at once. For each coordinate and integer limit the program stores a bit set of all second-side list pairs meeting that limit. Intersecting the sets asks whether **one and the same** pair works for all coordinates. An empty intersection for every first-side choice excludes this table. The profiles need not determine a complete matching. Whenever this test succeeds we still treat the table as a possible exception.

There is an instructive special case. If every entry of $M$ is zero or one, $H_{11}$ vanishes and the hidden trees chosen on the two sides can be realized simultaneously by matching the unique label in each occupied cell. Now $X_d=X$ and $Y_d=Y$. The exact value for those choices is $\max_{x,y}(P(x,y)+X(y)+Y(x))$. This is how the new 28-leaf example was found at the less restrictive cutoff 52. At its displayed table the two sides admit compatible lists, and reconstructing their hidden trees gives the witness checked directly at the start. I then used cutoff 50 to exclude all better examples.

## 5. Completeness of the search

Start with the single entry $n$. After the scalar bounds, split a largest remaining block until all blocks have size at most seven. A row split uses every pair $a,b$ of nonzero count vectors summing to the row. Replace it by those two rows, insert the split in the first upper tree and update the column vectors. A column split is symmetric. The code orders the smaller child first. At equal sizes the count-vector order picks the representative. All later choices of subtrees below **each** child remain available, even when the vectors agree.

There is a shortcut before constructing a child table. When splitting a row $v$ of the first frontier, the opposite upper tree stays fixed. The contributions to (5) of existing first-tree upper vertices and all other first-tree blocks are unchanged. So are their contributions to the mean of the first two terms of (1). Subtract the old price of $v$ from each total. For each possible split of $v$ the replacement price is the split's own contribution plus the two new block prices. If either test now exceeds $s$, this child can be skipped. The list of possible replacements is cached by the opposite topology and $v$, sorted by the first price. The transpose uses the same shortcut.

To justify this reduction, take a hypothetical complete exception. Keep its reference orders at vertices already exposed. At the next split one may still exchange the two children of the chosen vertex, since neither has been exposed. Its actual two count vectors occur up to exactly that exchange. If equal, use either order. Thus there is an extension representing the exception. All the bounds above are necessary for it. Induction proves that such an exception cannot disappear.

At the small-block stage apply the stronger tests of Section 4. If they succeed at a table with a cell larger than one, try to split a block containing such a cell. Any eligible choice of block suffices. The priority in the code favors several pairs inside cells and relatively few leaves. The newly exposed split uses the **same full enumeration** and all tests apply again. This is particularly useful when a single pair of lower signs could otherwise have influenced both sides of the inequality (3).

The implementation has room for ten frontier blocks on each side, including during the list tests. Whenever the search cannot refine a surviving case further, **including a capacity limit**, it counts an exception and the proof run fails. In particular it makes no assumption about a table of zeros and ones automatically being impossible. In the runs below the exception count is zero.

### Integer details

A table row is a 64-bit word with six bits per entry. There are at most ten entries with total at most 32. The same applies to a column. Componentwise sums over disjoint blocks and subtractions of subvectors do not carry or borrow between digits. To enumerate subvectors of $v$, count down from $v$, decreasing the lowest nonzero digit and restoring the lower digits to their individual maxima. Stop at the midpoint, including $v/2$ when all digits are even. The replay checks that it visited
$$
 \left\lfloor\frac{\prod_i(v_i+1)-1}{2}\right\rfloor
$$
unordered nontrivial splits. Each point in a list uses one byte per score. The number of pairs within blocks of size at most seven is at most $3n\le96$, which also bounds each discounted score.

For (5), tabulate $F_j(t)=\mathbb E|t+\epsilon_1+\cdots+\epsilon_j|$ by starting at $F_0(t)=t$ for $t\ge0$ and averaging the two values at $t+1$ and $|t-1|$ with one fewer sign. For the absolute moments fix the sign of the first nonzero coefficient if one exists and enumerate the remaining nonzero signs. Symmetry of $F_j$ gives the same mean as full enumeration. For any split whose selected size is $m$, suppose $k$ opposite blocks meet it. There are at most $k-1$ nonzero upper determinants after suppressing unary vertices and $\sum(a_j+b_j-\gcd(a_j,b_j))\le m-k$. The number of independent signs needed is at most $m-1$. A factor of $2^{32}$ therefore makes all means exact. The code checks divisibility in the shifted-moment calculation.

A single split compares at most $32^2/4=256$ leaf pairs. Its shift plus the number of added unit signs is below 400. Even summing 256 scaled values each bounded by $400\cdot2^{32}$ stays below $2^{49}$. Full scores are bounded by $\binom{32}{2}=496$. The assignment calculation uses at most 256 representatives per side with absolute costs at most 496. The subset matching has at most nine coordinates on a side. In the assignment loop the potentials and slacks are signed 64-bit integers. The code bounds each selected displacement in absolute value by 100,000. There are at most 256 insertions and the potential changes per insertion have magnitude at most 200,000. The bit sets use 64-bit words. With the checked bound of two million right-side profiles, their array has at most $2\cdot256\cdot81\cdot31{,}250$ words and word indices fit in a signed 32-bit integer. Times printed by the program never enter a comparison.

## 6. Attainment and numerical results

The Python program rebuilds the matrix directly from child sets and verifies that the two products in the entries account for all $N$ leaf pairs. In the bipartite graph of nonzero entries, an isolated sign is arbitrary. If a sign has just one neighbor it contributes the absolute edge weight at the optimum for either neighbor sign, with a unique optimizing choice. Remove it and reconstruct that sign later. On each remaining connected component enumerate the smaller side of its bipartition in Gray order, fixing one sign by simultaneous negation. For a fixed assignment each opposite sign optimizes a separate linear expression. Count both choices at zero and double for simultaneous negation. Add the component scores, multiply their multiplicities, recover minimizing leaf orders and count their inversions directly. The 28-leaf input is the example in this folder. The other inputs are the credited public examples. In the 32-leaf example I use the labels of the matched right leaves on the left tree to encode the permutation. The layout multiplicities concern these particular labeled examples.

| Leaves | Maximum $\gamma(n)$ | Minimum possible $G$ | Minimizing layout pairs in the example | Source of the example |
|---:|---:|---:|---:|---|
| 23 | **102** | 49 | 12,352 | [TheBeems, #335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) (second example) |
| 25 | **126** | 48 | 9,216 | [Darby Bailey, #256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) |
| 26 | **137** | 51 | 23,040 | [TheBeems, #394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394) |
| 27 | **150** | 51 | 57,344 | [pankajarm, #321](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/321) |
| 28 | **163** | 52 | 63,488 | This folder |
| 30 | **189** | 57 | 86,016 | [TheBeems, #394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394) |
| 32 | **220** | 56 | 262,144 | [jeremyfo, #16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/16) |

The upper program counts visits, including its initial table. Symmetric tables can occur at different visits. The column headed “refined” counts first visits to the small-block stage that pass its profile test and still need refinement. One such visit can require many further steps. The detailed per-layer counters are diagnostic. The count includes every table passed to the recursive routine. It excludes children skipped by the replacement-price shortcut in Section 5.

| Leaves | Excluded $G\le s$ | Visits | Refined | Exceptions | CPU seconds |
|---:|---:|---:|---:|---:|---:|
| 23 | 47 | 8,553,107 | 425 | 0 | 54.4 |
| 25 | 46 | 1,102,365 | 0 | 0 | 0.8 |
| 26 | 49 | 9,222,464 | 6 | 0 | 8.9 |
| 27 | 49 | 2,246,799 | 0 | 0 | 1.9 |
| 28 | 50 | 6,870,885 | 0 | 0 | 5.2 |
| 30 | 55 | 80,430,854 | 0 | 0 | 78.9 |
| 32 | 54 | 9,511,156 | 0 | 0 | 10.9 |

### Cross-checks

For comparison, a separate exhaustive calculation through eight leaves, using actual permutations, gave $0,1,2,4,5,9$ at sizes $3$ through $8$. Running this upper program with the optional small-block size set to two accepted a possible exception at the true minimum score in each case and excluded the next lower score of the same parity. I also tested the inequalities against known matchings in both directions and against 210 randomly generated pairs whose minimum was computed by direct layout enumeration. These tests are supplementary.

At 23 leaves I also ran the first stage separately, checking compatibility by explicit list comparisons. It left 425 cases. Running the refinement on those tables separately gave no survivor. At 25 leaves a separate calculation by tree-shape pairs, using the projections in #5174 followed by further block tests, also gave the bound 126. These are checks by the same contributor. The proof below does not rely on either calculation. The 25-, 26- and 28-leaf runs also passed with the optional table checks and GCC's undefined behavior sanitizer.

## 7. Credits and replay

The sign formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). I use the gcd estimate from t-choudhury's [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323), who also established previous finite bounds in [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) and [#309](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/309). The block argument builds on the two disjoint contributions in [my asymptotic note #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md). The colored projections and use of both directions were motivated by [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), [#310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310), [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) and [my 21- and 22-leaf note #5174](https://github.com/sturdy4days/left-to-solve-biology/blob/304869e8f3ee3048172d6a5af386eaea6a454a00/notes/tanglegram-maximum-crossing-number/sturdy4days-5.md). Related lists of scores for rectangular grids and grids with holes appear in TheBeems's #335 and [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). For graph elimination see also [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) and [#321](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/321). The programs below are my own implementations. No earlier computational result is required to reproduce the bounds.

Use the raw `README.md` from this folder. I used GCC 14.2 on 64-bit Linux and Python 3 with assertions enabled. Use GNU C++20 with its standard headers. The two source files below are self-contained. The flag `-march=native` is optional. The upper runs are independent and can be replayed in any order. They took about 2.7 CPU minutes in total here. The largest reported peak resident set was 400.2 MiB. The proof is independent of the timing and memory figures.

```sh
set -eu
awk '/^```cpp$/ {copy=1; next} /^```$/ {copy=0} copy' README.md > frontiers.cpp
awk '/^```python$/ {copy=1; next} /^```$/ {copy=0} copy' README.md > layouts.py
sha256sum -c <<'DIGESTS'
784964f9ff95fd4b6134552eeb72042334905f1208f352525bc083297bdf30bf  frontiers.cpp
eee31d33b63179628768bbe82d3c2e3dc8efa7fec2a4514891692c73cb9078d6  layouts.py
DIGESTS
python3 -I layouts.py
g++ -std=c++20 -O3 -march=native frontiers.cpp -o proof
./proof 23 47
./proof 25 46
./proof 26 49
./proof 27 49
./proof 28 50
./proof 30 55
./proof 32 54
```

The Python lines give the size, crossing number, multiplicity and one pair of minimizing layouts. Each successful C++ run ends in `exceptions=0` and its upper bound. Check the final lines against Section 6. An abort, an incomplete search or any unresolved table proves nothing. Add `-DCHECK_TABLES` at compilation to check every pair of table encodings and all margins at extra cost.

### Attaining examples and exact minimum layouts

```python
"""Verify minima and multiplicities for equal-label examples.

Credited examples at the bottom. Plain Python with assertions enabled.
"""


def splits(t, n):
    result = []

    def visit(a):
        if type(a) is int:
            return {a}
        x, y = map(visit, a)
        assert not x & y
        result.append((x, y))
        return x | y

    assert visit(t) == set(range(n)) and len(result) == n - 1
    return result


def order(tree, signs):
    def go(t):
        if type(t) is int:
            return [t]
        a, b = map(go, t)
        return a + b if next(signs) == 1 else b + a

    return go(tree)


def check(n, left, right):
    m = n - 1
    graph = {i: {} for i in range(2 * m)}
    rows, cols = splits(left, n), splits(right, n)
    total = 0
    for i, (a, b) in enumerate(rows):
        for j, (c, d) in enumerate(cols, m):
            u, v = len(a & c) * len(b & d), len(a & d) * len(b & c)
            total += u + v
            if u != v:
                graph[i][j] = graph[j][i] = u - v
    assert total == n * (n - 1) // 2
    signs = [0] * (2 * m)
    value, ways = 0, 1
    restore = []
    while graph:
        i = min(graph, key=lambda t: len(graph[t]))
        if not graph[i]:
            ways *= 2
            signs[i] = 1
            del graph[i]
            continue
        if len(graph[i]) == 1:
            ((j, w),) = graph.pop(i).items()
            del graph[j][i]
            value += abs(w)
            restore.append((i, j, 1 if w > 0 else -1))
            continue

        # Every remaining component has minimum degree at least two.
        vertices = [i]
        for a in vertices:
            vertices.extend(b for b in graph[a] if b not in vertices)
        x = [k for k in vertices if k < m]
        y = [k for k in vertices if k >= m]
        if len(x) > len(y):
            x, y = y, x
        x.sort(key=lambda t: len(graph[t]))
        adj = [[(y.index(j), 2 * w) for j, w in graph[k].items()] for k in x]
        field = [sum(graph[k].values()) for k in y]
        phase = [1] * len(x)
        best = -1
        for t in range(1 << (len(x) - 1)):
            if t:
                k = (t & -t).bit_length() - 1
                phase[k] *= -1
                for j, w in adj[k]:
                    field[j] += w * phase[k]
            score = sum(map(abs, field))
            if score > best:
                best = score
                count = 0
                for k, v in zip(x, phase):
                    signs[k] = v
                for k, v in zip(y, field):
                    signs[k] = 1 if v >= 0 else -1
            if score == best:
                count += 1 << (1 + field.count(0))
        value += best
        ways *= count
        for k in vertices:
            del graph[k]
    for i, j, factor in reversed(restore):
        signs[i] = signs[j] * factor
    assert all(abs(x) == 1 for x in signs)
    a = order(left, iter(signs[:m]))
    b = order(right, iter(signs[m:]))
    actual = sum(b.index(x) > b.index(y) for i, x in enumerate(a) for y in a[i + 1 :])
    assert total - 2 * actual == value
    return actual, ways, a, b


if __name__ == "__main__":
    assert __debug__
    examples = [
        # TheBeems, PR #335, second example
        (
            23,
            102,
            12352,
            [
                [
                    [[[14, 4], [[1, 17], 7]], [11, 10]],
                    [[[12, 13], [19, 21]], [[8, 20], [[6, 16], 22]]],
                ],
                [[2, 0], [[5, 18], [[3, 15], 9]]],
            ],
            [
                [[[14, [12, 2]], [11, [8, 3]]], [[1, [19, 5]], 6]],
                [[[[7, [21, 0]], [20, [4, 18]]], [13, [10, [22, 9]]]], [[17, 15], 16]],
            ],
        ),
        # Darby Bailey, PR #256
        (
            25,
            126,
            9216,
            [
                [[[0, 3], [[1, 2], 4]], [[[5, 7], 9], [6, 8]]],
                [
                    [[10, 14], [[11, 12], 13]],
                    [[[[15, 18], 17], [16, 19]], [[[20, 22], 24], [21, 23]]],
                ],
            ],
            [
                [[[0, 15], [[5, 10], 20]], [[[1, 11], 21], [6, 16]]],
                [
                    [[2, 22], [[7, 12], 17]],
                    [[[[3, 18], 13], [8, 23]], [[[4, 14], 24], [9, 19]]],
                ],
            ],
        ),
        # TheBeems, PR #394
        (
            26,
            137,
            23040,
            [
                [[[[[6, 0], 3], [4, 2]], [5, 1]], [[[12, 7], [10, 8]], [11, 9]]],
                [
                    [[19, 14], [[18, [16, 15]], [17, 13]]],
                    [[25, 22], [[24, 20], [23, 21]]],
                ],
            ],
            [
                [[[20, 0], [13, 7]], [[[21, 1], [14, 8]], [[22, 2], [15, 9]]]],
                [
                    [[23, 3], [16, 10]],
                    [[[24, 4], [17, 11]], [[5, 18], [[25, 12], [19, 6]]]],
                ],
            ],
        ),
        # pankajarm, PR #321
        (
            27,
            150,
            57344,
            [
                [[[18, 9], 24], [[14, [1, 8]], [[13, 2], 6]]],
                [
                    [[[[20, 4], 23], [[21, 0], 25]], [[26, 12], 7]],
                    [[[17, [5, 3]], [[22, 10], 16]], [[11, 15], 19]],
                ],
            ],
            [
                [[20, [14, 22]], [[21, [18, 5]], [[13, 11], 26]]],
                [
                    [[[24, [4, 19]], [[1, 0], 17]], [[2, 7], 10]],
                    [[[6, 23], 3], [[[9, 12], 16], [25, [8, 15]]]],
                ],
            ],
        ),
        # sturdy4days, this folder, eight missing cells
        (
            28,
            163,
            63488,
            [
                [[[[0, 3], [2, 4]], [1, 5]], [[6, 7], [[[8, 13], [9, 11]], [10, 12]]]],
                [
                    [[[14, 19], [16, 17]], [15, 18]],
                    [[[20, 23], [21, 22]], [[24, 27], [25, 26]]],
                ],
            ],
            [
                [
                    [[0, 14], [8, 20]],
                    [[[1, 15], [9, 24]], [[[2, 21], [6, 16]], [10, 25]]],
                ],
                [
                    [[3, 26], [11, 17]],
                    [[[4, 22], [12, 18]], [[[5, 27], [7, 19]], [13, 23]]],
                ],
            ],
        ),
        # TheBeems, PR #394
        (
            30,
            189,
            86016,
            [
                [[[[5, 0], [3, 2]], [4, 1]], [[[11, 6], [9, 8]], [10, 7]]],
                [
                    [[17, 13], [[16, 12], [15, 14]]],
                    [[[[23, 18], [21, 19]], [22, 20]], [[29, 26], [[28, 25], [27, 24]]]],
                ],
            ],
            [
                [
                    [[[24, 0], 12], [18, 6]],
                    [[[[25, 1], 13], [19, 7]], [[26, 2], [20, [14, 8]]]],
                ],
                [
                    [[27, 3], [21, [15, 9]]],
                    [[[28, 10], [22, [16, 4]]], [[29, [17, 11]], [23, 5]]],
                ],
            ],
        ),
        # jeremyfo, PR #16, complete trees, labels given by SIGMA32 and the identity
        (
            32,
            220,
            262144,
            [
                [
                    [[[30, 6], [11, 19]], [[12, 23], [3, 24]]],
                    [[[28, 5], [20, 15]], [[8, 17], [1, 27]]],
                ],
                [
                    [[[14, 25], [7, 18]], [[21, 2], [9, 29]]],
                    [[[4, 16], [13, 26]], [[0, 22], [10, 31]]],
                ],
            ],
            [
                [
                    [[[0, 1], [2, 3]], [[4, 5], [6, 7]]],
                    [[[8, 9], [10, 11]], [[12, 13], [14, 15]]],
                ],
                [
                    [[[16, 17], [18, 19]], [[20, 21], [22, 23]]],
                    [[[24, 25], [26, 27]], [[28, 29], [30, 31]]],
                ],
            ],
        ),
    ]
    for n, b, m, left, right in examples:
        answer = check(n, left, right)
        assert answer[:2] == (b, m)
        print(n, *answer)
```

### Exclusion of every better example

```cpp
// A frontier search for tanglegram crossing numbers.
// By sturdy4days with Codex, model gpt-6.3-astra. CC BY-SA 4.0.
// This is the complete upper-bound replay for the accompanying note.
// No data files, external libraries, random choices or numerical tolerances.
// Floating-point output is used only to report elapsed CPU time.
#ifdef NDEBUG
#error This calculation requires assertions enabled.
#endif
#include <bits/stdc++.h>
using namespace std;
static_assert(CHAR_BIT == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8);
using Mask = uint64_t;
using I = int64_t;
constexpr int B = 10, D = 1 << (B - 2), w = 6;
constexpr I unit = 1LL << 32;
int n, cut;
constexpr int priceLimit = 10;

// A count vector has up to ten base-64 digits in physical block order.
constexpr Mask one(int i) {
    return Mask(1) << (w * i);
}
constexpr Mask cell(Mask m, int i) {
    return (m >> (w * i)) & 63;
}
int sz(Mask m) {
    int a = 0;
    while (m) {
        a += m & 63;
        m >>= w;
    }
    return a;
}
int extra(Mask m) {
    int a = 0;
    while (m) {
        int z = m & 63;
        a += (z * (z - 1)) / 2;
        m >>= w;
    }
    return a;
}
int sum(Mask v, unsigned set) {
    int s = 0;
    while (set) {
        s += cell(v, __builtin_ctz(set));
        set &= set - 1;
    }
    return s;
}
int choose(int a) {
    return a * (a - 1) / 2;
}
using Vec = array<Mask, B>;
using List = array<int, B>;
using Signs = array<int, D>;
I shifted[36][400], freeprice[36];
int simple[36][36];
struct Split {
    int a, b;
    int det(Mask x, Mask y) const { return sum(x, a) * sum(y, b) - sum(x, b) * sum(y, a); }
};

// shifted[j][i] is E|i + sum of j independent signs| in units of 2^-32.
// The size-only price uses the gcd estimate with a single opposite block.
void setup() {
    for (int i = 0; i < 400; i++)
        shifted[0][i] = unit * i;
    for (int j = 1; j <= n; j++)
        for (int i = 0; i + j < 400; i++) {
            I s = shifted[j - 1][i + 1] + shifted[j - 1][abs(i - 1)];
            assert(s % 2 == 0);
            shifted[j][i] = s / 2;
        }
    for (int i = 0; i <= n; i++)
        for (int j = 0; i + j <= n; j++)
            simple[i][j] = i + j - gcd(i, j);
    for (int j = 2; j <= n; j++) {
        freeprice[j] = 1000 * unit;
        for (int i = 1; 2 * i <= j; i++)
            freeprice[j] = min(freeprice[j],
                               freeprice[i] + freeprice[j - i] + shifted[simple[i][j - i]][0]);
    }
}

// Minima of X, discounted X and the all-sign lower bound (5).
// Different entries are allowed to come from different completions.
struct Weight {
    I x, d, r;
    Weight operator+(const Weight &q) const { return {x + q.x, d + q.d, r + q.r}; }
    void take(Weight q) {
        x = min(x, q.x);
        d = min(d, q.d);
        r = min(r, q.r);
    }
};
long long computed = 0, lines = 0;
map<string, unordered_map<Mask, Weight>> prices;

// An upper tree with a positive size at each leaf. Its string uses
// 1..9 and a..w for sizes 1..32, and parentheses for binary vertices.
// Prices can be shared across size labels for the same upper shape.
// Each price query carries its own full color count vector.
struct Form {
    vector<Split> split;
    List sizes{};
    int m = 0, parity = 0, mass = 0;
    int z = 1;
    Mask all = 0;

    unordered_map<Mask, Weight> *memo;
    unsigned read(const char *&s) {
        if (*s != '(') {
            assert(isalnum(*s));
            int x = isdigit(*s) ? (*s - '0') : (*s - 'a' + 10);
            s++;
            assert(x > 0 && m < B);
            sizes[m] = x;
            mass += choose(x);
            parity += x / 2;
            all += one(m) * x;
            return 1u << m++;
        }
        ++s;
        int a = read(s), b = read(s);
        assert(*s == ')');
        s++;
        split.push_back({a, b});
        return a | b;
    }
    Form(string text) {
        const char *s = text.c_str();
        auto id = read(s);
        assert(!*s && sz(all) == n && id == (1u << m) - 1);
        z = 1 << max(0, m - 2);
        for (auto &c : text)
            if (isalnum(c))
                c = '.';
        memo = &prices[text];
        assert(int(split.size()) == m - 1);
    }
    void terms(List &v, Mask a, Mask b) const {
        for (int i = 0; i < m - 1; i++)
            v[i] = split[i].det(a, b);
    }

    // List signed sums, omitting zero coefficients and fixing one nonzero sign.
    // Only absolute moments are needed.
    int signedSums(const List &coeff, Signs &f) const {
        int k = 1;
        f[0] = 0;
        for (int i = 0; i < m - 1; i++) {
            int v = abs(coeff[i]);
            if (!v)
                continue;
            if (k == 1 && !f[0]) {
                f[0] = v;
                continue;
            }
            for (int j = 0; j < k; j++) {
                f[k + j] = f[j] - v;
                f[j] += v;
            }
            k += k;
        }
        assert(k <= z);
        return k;
    }

    // coeff lists the known upper determinants. dd is the number of
    // same-cell contributions and h is the unit count in (5).
    Weight evaluate(const List &coeff, Mask a, Mask b) const {
        int dd = 0, h = 0, sa = 0, sb = 0;
        while (a || b) {
            int i = a & 63, j = b & 63;
            dd += i * j;
            h += simple[i][j];
            sa += i;
            sb += j;
            a >>= w;
            b >>= w;
        }
        int parity = sa * sb & 1;
        Signs f;
        int len = signedSums(coeff, f);
        I x = 0, d = 0, r = 0;
        for (int j = 0; j < len; j++) {
            int v = abs(f[j]);
            assert(h <= n - 1 && v + h < 400);
            x += v;
            d += max(v - dd, parity);
            r += shifted[h][v];
        }
        assert(r % len == 0);
        return {x * (unit / len), d * (unit / len), r / len};
    }
    Weight price(Mask a, Mask b) const {
        List coeff;
        terms(coeff, a, b);
        return evaluate(coeff, a, b);
    }

    // Count down lexicographically, highest digit first. Borrow from the
    // lowest nonzero digit and restore all lower digits to their maxima.
    // Stop at the symmetry midpoint. The last case adds equal halves
    // exactly when every digit is even.
    template <class F> static void subsets(Mask m, F &&f) {
        assert(m > 0);
        Mask u = m;
        int visits = 0;
        while (u) {
            Mask rem = u, v = 1;
            while (!(rem & 63)) {
                v <<= w;
                rem >>= w;
            }
            u = u - v + (m & (v - 1));
            if (u <= m - u)
                break;
            visits++;
            f(u, m - u);
        }
        // Equal halves are allowed.
        if ((m & ((one(B) - 1) / 63)) == 0) {
            visits++;
            f(m / 2, m / 2);
        }
        int count = 1;
        for (auto x = m; x; x >>= w)
            count *= 1 + (x & 63);
        assert(visits == (count - 1) / 2);
    }

    // Minimize over hidden binary splits of v into two nonempty vectors.
    Weight best(Mask v) {
        int k = sz(v);
        if (k < 2)
            return {0, 0, 0};
        if (k > priceLimit)
            return {0, 0, freeprice[k]};
        auto [it, fresh] = memo->try_emplace(v);
        auto &r = it->second;
        if (fresh) {
            computed++;
            r = {1000 * unit, 1000 * unit, 1000 * unit};
            subsets(v, [&](Mask a, Mask b) {
                lines++;
                r.take(best(a) + best(b) + price(a, b));
            });
            assert(r.x <= unit * choose(k) && r.r <= unit * choose(k) &&
                   r.d <= unit * choose(k));
        }
        return r;
    }
};
struct Matrix {
    Vec rows{}, cols{};
};
struct Totals {
    List H[B]{};
    I x = 0, d = 0, r = 0, h = 0;
};
long long stage[12][12][20]{};
int roundup(I v, int p) {
    int r = (v + unit - 1) / unit;
    return r + ((r ^ p) & 1);
}

// For one direction compute the upper matrix and the three independent
// lower bounds. Apply (1), (5) and the bound from single rows.
bool amounts(const Form &A, Form &Bx, const Vec &M, Totals &y, long long *count) {
    int p = A.m - 1, q = Bx.m - 1;
    for (int i = p - 1; i >= 0; i--) {
        auto [l, r] = A.split[i];
        Mask a = 0, b = 0;
        while (l) {
            a += M[__builtin_ctz(l)];
            l &= l - 1;
        }
        while (r) {
            b += M[__builtin_ctz(r)];
            r &= r - 1;
        }
        Bx.terms(y.H[i], a, b);
        int z = 0;
        for (int j = 0; j < q; j++)
            z += abs(y.H[i][j]);
        if (z + max(A.parity, Bx.parity) > cut)
            return false;
        auto e = Bx.evaluate(y.H[i], a, b);
        y.r += e.r;
        y.h += e.x;
    }
    count[0]++;
    for (int i = 0; i < A.m; i++) {
        auto e = Bx.best(M[i]);
        y.x += e.x;
        y.d += e.d;
        y.r += e.r;
    }
    if (y.r > cut * unit || y.h + y.x > (cut - Bx.parity) * unit)
        return false;
    count[1]++;
    return true;
}
int sign_sums(const Form &A, const Form &Bx, const Totals &x) {
    int hi = 0;
    for (int i = 0; i < Bx.z; i++) {
        int k = 0;
        for (int j = 0; j < A.m - 1; j++) {
            int q = 0;
            for (int s = 0; s < Bx.m - 1; s++)
                q += (i >> s & 1) ? x.H[j][s] : -x.H[j][s];
            k += abs(q);
        }
        hi = max(hi, k);
    }
    return hi;
}

// Match distinct upper coordinates for (4). A descending subset loop
// ensures that the current row is used at most once.
int aligned(const Form &A, const Form &Bx, const Totals &x) {
    int g[1 << (B - 1)]{};
    int q = Bx.m - 1;
    for (int k = 0; k < A.m - 1; k++)
        for (int m = (1 << q) - 1; m > 0; m--)
            for (int t = m; t; t &= t - 1) {
                int v = __builtin_ctz(t);
                g[m] = max(g[m], abs(x.H[k][v]) + g[m ^ (1 << v)]);
            }
    return g[(1 << q) - 1];
}

namespace profiles {
I coupling(const Form &, const Form &, const Totals &);
}
// Check a partial table before extending it. The layer counters
// record work only. No intermediate count is needed for correctness.
bool valid(Form &A, Form &U, const Matrix &m, Totals &x, Totals &y) {
    auto out = stage[A.m][U.m];
    out[0]++;
    if (!amounts(A, U, m.rows, x, out + 1))
        return false;
    if (!amounts(U, A, m.cols, y, out + 3))
        return false;
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    if (roundup(x.x, A.mass - r) + roundup(y.x, U.mass - r) > cut)
        return false;
    out[5]++;

    // Number of disjoint pairs in cells, for the strengthened parity bound.
    int lost = 0;
    for (int i = 0; i < A.m; i++) {
        auto w = m.rows[i];
        while (w) {
            lost += int(w & 63) / 2;
            w >>= 6;
        }
    }
    assert(lost <= r && lost <= min(A.parity, U.parity));
    const int cap = cut - A.parity - U.parity + lost;
    for (int i = 0; i < A.m - 1; i++) {
        int w = 0;
        for (int j = 0; j < U.m - 1; j++)
            w += abs(x.H[i][j]);
        if (w > cap)
            return false;
    }
    if ((U.z <= A.z ? sign_sums(A, U, x) : sign_sums(U, A, y)) > cap)
        return false;
    out[6]++;
    I lim = cut * unit - max(x.x + y.d, y.x + x.d);
    // When either one-sided mean is already small enough no
    // uniform coupling can beat the remaining allowance.
    if (min(x.h, y.h) > lim) {
        if (A.m + U.m < 8) {
            if ((U.m <= A.m ? aligned(A, U, x) : aligned(U, A, y)) * unit > lim)
                return false;
        } else if ((U.z <= A.z ? profiles::coupling(A, U, x) : profiles::coupling(U, A, y)) >
                   lim)
            return false;
    }
    out[7]++;
    return true;
}

string label(int x) {
    return string(1, x <= 9 ? '0' + x : 'a' + x - 10);
}
long long hits = 0, primary = 0;
void report() {
    for (int i = 1; i <= B; i++)
        for (int j = 1; j <= B; j++)
            if (stage[i][j][0]) {
                cout << "layer " << i << "x" << j;
                for (int s = 0; s < 8; s++)
                    cout << " " << stage[i][j][s];
                cout << endl;
            }
    long long total = 0;
    for (int i = 1; i <= B; i++)
        for (int j = 1; j <= B; j++)
            total += stage[i][j][0];
    cout << "states " << total << " memo " << computed << " splits " << lines << " hits "
         << hits << " CPU " << double(clock()) / CLOCKS_PER_SEC << endl;
}
// For small frontiers enumerate joint distributions and test profile caps.
namespace profiles {
constexpr int Z = 256;
using Cost = array<array<int, Z>, Z>;
int value(const List &h, int mask, int len) {
    int v = 0;
    for (int i = 0; i < len; i++)
        v += (mask >> i & 1) ? h[i] : -h[i];
    return v;
}

// A permutation of repeated sign lists can be stored using buckets.
// Give each sign vector of the shorter list exactly n/m partners.
// Capacitated Hungarian algorithm. The lower bound needs only feasibility.
// c[i][j] is the value of assigning item i to bucket j. u,v are
// potentials for the costs -c. The insertion starts at a free item.
int quota(const Cost &c, int n, int m) {
    assert(m > 0 && n >= m && n <= Z && n % m == 0);
    if (m == 1) {
        int r = 0;
        for (int i = 0; i < n; i++)
            r += c[i][0];
        return r;
    }
    const int d = n / m;
    int count[Z]{}, belong[Z], which[Z], members[Z];
    I u[Z]{}, v[Z]{};
    const I huge = 100000;
    for (int i = 0; i < n; i++) {
        I slack[Z], delta = 0;
        int prev[Z], seen[Z], order[Z], used = 0;
        belong[i] = -1;
        for (int j = 0; j < m; j++) {
            slack[j] = -c[i][j] - v[j];
            prev[j] = i;
            seen[j] = 0;
        }
        // A visited full bucket gives access to all its d items.
        int b = 0;
        while (true) {
            I small = huge;
            for (int j = 0; j < m; j++)
                if (!seen[j] &&
                    (slack[j] < small || (slack[j] == small && count[j] < count[b]))) {
                    small = slack[j];
                    b = j;
                }
            assert(-huge < small && small < huge);
            delta = small;
            if (count[b] < d)
                break;
            seen[b] = 1;
            order[used++] = b;
            for (int k = 0; k < d; k++) {
                int a = members[d * b + k];
                for (int j = 0; j < m; j++)
                    if (!seen[j]) {
                        I w = delta - c[a][j] - u[a] - v[j];
                        if (w < slack[j])
                            slack[j] = w, prev[j] = a;
                    }
            }
        }
        u[i] = delta;
        for (int j = 0; j < used; j++) {
            int x = order[j];
            I change = delta - slack[x];
            v[x] -= change;
            for (int k = 0; k < d; k++)
                u[members[x * d + k]] += change;
        }
        // Backtrack along the augmenting path. The free slot moves
        // from the final bucket to the new item through its predecessors.
        int pos = b * d + count[b]++;
        for (int hops = 0;; hops++) {
            assert(hops < m);
            assert(b >= 0 && b < m);
            int k = prev[b];
            assert(k >= 0 && k <= i && pos >= 0 && pos < n);
            int next = belong[k];
            members[pos] = k;
            belong[k] = b;
            if (next == -1) {
                which[k] = pos;
                break;
            }
            b = next;
            swap(pos, which[k]);
        }
    }
    // Recompute the sum from assignments and verify every capacity.
    int score = 0;
    int verify[Z]{};
    for (int i = 0; i < n; i++) {
        int b = belong[i];
        assert(0 <= b && b < m);
        verify[b]++;
        score += c[i][b];

        for (int j = 0; j < m; j++)
            assert(u[i] + v[j] <= -c[i][j]);
        assert(u[i] + v[b] == -c[i][b]);
    }
    for (int j = 0; j < m; j++)
        assert(verify[j] == d);
    return score;
}

// Construct the rectangular table of absolute upper scores. Columns
// are the less numerous signs. Fix the last sign if the list is nonempty.
I coupling(const Form &A, const Form &U, const Totals &x) {
    assert(A.z >= U.z && A.z <= Z);
    Cost P;
    for (int j = 0; j < U.z; j++) {
        List h;
        for (int i = 0; i < A.m - 1; i++)
            h[i] = value(x.H[i], j, U.m - 1);
        int f[Z];
        f[0] = A.m <= 1 ? 0 : -h[A.m - 2];
        for (int k = 0; k < A.m - 2; k++) {
            for (int i = 0; i < (1 << k); i++) {
                f[i + (1 << k)] = f[i] + h[k];
                f[i] -= h[k];
            }
        }
        for (int i = 0; i < A.z; i++) {
            P[i][j] = abs(f[i]);
#ifdef CHECK_TABLES
            assert(P[i][j] == abs(value(h, i, A.m - 1)));
#endif
        }
    }
    return quota(P, A.z, U.z) * (unit / A.z);
}

// A pair of profiles at the actual number Z of sign representatives.
// For at most 32 leaves in blocks of size at most seven the total
// number of pairs within blocks is at most 96.
template <int Z> struct Point {
    array<unsigned char, Z> plain{}, disc{};
    auto operator<=>(const Point &) const = default;
    int sum(bool d) const {
        auto &v = d ? disc : plain;
        return accumulate(v.begin(), v.end(), 0);
    }

    void add(const Point &b) {
        for (int i = 0; i < Z; i++) {
            plain[i] += b.plain[i];
            disc[i] += b.disc[i];
        }
    }
    void subtract(const Point &b) {
        for (int i = 0; i < Z; i++) {
            plain[i] -= b.plain[i];
            disc[i] -= b.disc[i];
        }
    }
    bool fits(const Point &limit) const {
        for (int i = 0; i < Z; i++)
            if (plain[i] > limit.plain[i] || disc[i] > limit.disc[i])
                return false;
        return true;
    }
};
long long elements = 0, combinations = 0, filtered[6]{}, npairs = 0;
template <int Z> struct Bag {
    using P = Point<Z>;
    struct Item {
        P pt;
        int a, d;
    };
    struct Local {
        P low;
        int a, d;
        vector<Item> choices;
    };
    const Form &t;
    // A cache shared only by trees with the same upper topology.
    // Release entire tables only between calls to create().
    using Cache = map<Mask, vector<P>>;
    inline static map<const void *, Cache, less<const void *>> blocks;
    inline static size_t usage = 0;
    Cache &saved;
    vector<Local> parts;
    int lowA = 0, lowD = 0;
    P floor{};
    Bag(const Form &f) : t(f), saved(blocks[f.memo]) { assert(f.z == Z); }

    // One pair of score lists per colored tree, merging equal pairs.
    const vector<P> &block(Mask s) {
        auto [it, fresh] = saved.try_emplace(s);
        auto &out = it->second;
        if (!fresh)
            return out;
        if (sz(s) == 1) {
            out.push_back({});
            return out;
        }
        Form::subsets(s, [&](Mask a, Mask b) {
            List h;
            t.terms(h, a, b);
            int d = extra(s) - extra(a) - extra(b), par = sz(a) * sz(b) % 2;
            P term;
            for (int j = 0; j < Z; j++) {
                int w = abs(value(h, j, t.m - 1));
                term.plain[j] = w;
                term.disc[j] = max(w - d, par);
            }
            auto &x = block(a);
            auto &y = block(b);
            for (auto q : x) {
                q.add(term);
                for (auto &v : y) {
                    P w = q;
                    w.add(v);
                    out.push_back(w);
                }
            }
        });
        sort(out.begin(), out.end());
        out.erase(unique(out.begin(), out.end()), out.end());
        elements += out.size();
        usage += out.capacity() * sizeof(P) + 96;
        return out;
    }

    // Before summing the blocks, find the separate coordinate and total
    // minima in each. These lower bounds apply to every possible choice.
    void collect(const Vec &s, int count) {
        for (int i = 0; i < count; i++) {
            auto &pool = block(s[i]);
            Local p{};
            p.low.plain.fill(255);
            p.low.disc.fill(255);
            p.a = 100000;
            p.d = 100000;
            for (auto &q : pool) {
                for (int j = 0; j < Z; j++) {
                    p.low.plain[j] = min(p.low.plain[j], q.plain[j]);
                    p.low.disc[j] = min(p.low.disc[j], q.disc[j]);
                }
                int a = q.sum(false), d = q.sum(true);
                p.a = min(p.a, a);
                p.d = min(p.d, d);
                p.choices.push_back({q, a, d});
            }
            lowA += p.a;
            lowD += p.d;
            floor.add(p.low);
            parts.push_back(move(p));
        }
    }

    // Keep one pair of lists per distinct partial sum. For a candidate
    // add the lower bounds of all blocks still missing.
    vector<P> combine(int plain, int disc, P limits) {
        if (lowA > plain || lowD > disc || !floor.fits(limits))
            return {};
        for (auto &p : parts) {
            auto guard = limits;
            guard.subtract(floor);
            guard.add(p.low);
            erase_if(p.choices, [&](auto &u) {
                return u.a - p.a > plain - lowA || u.d - p.d > disc - lowD || !u.pt.fits(guard);
            });
            if (p.choices.empty())
                return {};
            sort(p.choices.begin(), p.choices.end(),
                 [](auto &a, auto &b) { return a.a < b.a; });
        }
        sort(parts.begin(), parts.end(),
             [](auto &a, auto &b) { return a.choices.size() < b.choices.size(); });
        vector<P> cur(1);
        for (auto &part : parts) {
            lowA -= part.a;
            lowD -= part.d;
            floor.subtract(part.low);
            P guard = limits;
            guard.subtract(floor);
            vector<P> next;
            for (auto &x : cur) {
                int a = plain - lowA - x.sum(false), d = disc - lowD - x.sum(true);
                for (auto &y : part.choices) {
                    if (y.a > a)
                        break;
                    if (y.d > d)
                        continue;
                    combinations++;
                    auto v = x;
                    v.add(y.pt);
                    if (v.fits(guard))
                        next.push_back(v);
                }
            }
            sort(next.begin(), next.end());
            next.erase(unique(next.begin(), next.end()), next.end());
            cur.swap(next);
            if (cur.empty())
                break;
        }
        return cur;
    }
};
// A bit in a row of words represents a single second-side profile pair.
// A row specifies a coordinate and an inclusive upper limit. Prefix
// unions give the sets of points meeting those limits.
template <int Z> struct Filter {
    const vector<Point<Z>> &p;
    int count;
    using Word = uint64_t;
    vector<Word> words;
    vector<int> size;
    int width;
    Filter(const vector<Point<Z>> &v) : p(v) {
        assert(!p.empty() && p.size() <= 2000000);
        count = int(p.size());
        width = (count + 63) / 64;
        size.assign((cut + 1) * Z * 2, 0);
        words.assign(size.size() * width, 0);
        for (int j = 0; j < 2 * Z; j++) {
            for (int k = 0; k < count; k++) {
                int x = j < Z ? p[k].plain[j] : p[k].disc[j - Z];
                int idx = (cut + 1) * j + x;
                assert(x <= cut);
                words[idx * width + k / 64] |= Word(1) << (k % 64);
                size[idx]++;
            }
            for (int i = 1; i <= cut; i++) {
                int idx = (cut + 1) * j + i;
                for (int k = 0; k < width; k++)
                    words[idx * width + k] |= words[(idx - 1) * width + k];
                size[idx] += size[idx - 1];
            }
        }
    }
    bool any(const Point<Z> &q) {
        int idx[2 * Z], n = 0;
        for (int i = 0; i < 2 * Z; i++) {
            int j = (cut + 1) * i + (i < Z ? q.plain[i] : q.disc[i - Z]);
            if (!size[j])
                return false;
            if (size[j] == count)
                continue;
            idx[n] = j;
            if (size[j] < size[idx[0]])
                swap(idx[n], idx[0]);
            n++;
        }
        npairs++;
        for (int k = 0; k < width; k++) {
            Word w = ~Word(0);
            for (int i = 0; i < n && w; i++)
                w &= words[idx[i] * width + k];
            if (w)
                return true;
        }
        return false;
    }
};
template <int Z>
vector<Point<Z>> create(const Form &t, const Vec &s, int n, I a, I d, const int *x,
                        const int *y) {
    Point<Z> p;
    for (int i = 0; i < Z; i++) {
        if (x[i] < 0 || y[i] < 0)
            return {};
        p.plain[i] = x[i];
        p.disc[i] = y[i];
    }
    if (Bag<Z>::usage > 64000000) {
        Bag<Z>::blocks.clear();
        Bag<Z>::usage = 0;
    }
    Bag<Z> bag(t);
    bag.collect(s, n);
    return bag.combine(a / (unit / Z), d / (unit / Z), p);
}
template <int Z>
// For each first-side point derive the joint limits from (2) and (3).
// All coordinates must permit the same second-side point.
bool compare(const vector<unsigned char> &L, int k, const vector<Point<Z>> &R, const Cost &P,
             I a, I d) {
    assert(L.size() % (2 * k) == 0 && L.size() / (2 * k) <= INT_MAX);
    int count = L.size() / (2 * k);
    Filter<Z> index(R);
    for (int j = 0; j < count; j++) {
        auto u = L.data() + size_t(2) * j * k;
        int hi = *max_element(u, u + k);
        Point<Z> lim;
        bool ok = true;
        for (int i = 0; i < Z; i++) {
            int pa = cut - hi, pd = cut;
            for (int h = 0; h < k; h++) {
                pa = min(pa, cut - P[i][h] - u[k + h]);
                pd = min(pd, cut - P[i][h] - u[h]);
            }
            if (pa < 0 || pd < 0) {
                ok = false;
                break;
            }
            lim.plain[i] = pa;
            lim.disc[i] = pd;
        }
        if (ok && lim.sum(false) * (unit / Z) >= a && lim.sum(true) * (unit / Z) >= d &&
            index.any(lim))
            return true;
    }
    return false;
}
template <class F> auto sized(int z, F f) {
    switch (z) {
    case 1:
        return f.template operator()<1>();
    case 2:
        return f.template operator()<2>();
    case 4:
        return f.template operator()<4>();
    case 8:
        return f.template operator()<8>();
    case 16:
        return f.template operator()<16>();
    case 32:
        return f.template operator()<32>();
    case 64:
        return f.template operator()<64>();
    case 256:
        return f.template operator()<256>();
    case 128:
        return f.template operator()<128>();
    default:
        abort();
    }
}

// Build the absolute upper scores, use (4), then check the lists.
// Declining the list test always retains a possible exception.
bool feasible(Form &A, Form &U, const Matrix &m) {
    assert(A.z <= Z && U.z <= Z);
    for (int a : A.sizes)
        if (a > 7)
            return true;
    for (int b : U.sizes)
        if (b > 7)
            return true;
    Totals x, y;
    long long tmp[2] = {};
    assert(amounts(A, U, m.rows, x, tmp) && amounts(U, A, m.cols, y, tmp));
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    I g = U.z <= A.z ? coupling(A, U, x) : coupling(U, A, y);
    if (g + max(x.d + y.x, x.x + y.d) > unit * cut) {
        filtered[0]++;
        return false;
    }
    int lx[Z], ly[Z];
    fill(lx, lx + Z, cut);
    fill(ly, ly + Z, cut);
    Cost P;
    for (int j = 0; j < U.z; j++) {
        List h;
        for (int t = 0; t < A.m - 1; t++)
            h[t] = value(x.H[t], j, U.m - 1);
        for (int i = 0; i < A.z; i++) {
            int v = abs(value(h, i, A.m - 1));
            assert(v <= cut);
            P[i][j] = v;
            lx[j] = min(lx[j], cut - U.parity - v);
            ly[i] = min(ly[i], cut - A.parity - v);
        }
    }
    int tx = cut - roundup(y.x, U.mass - r), ty = cut - roundup(x.x, A.mass - r);
    int dx[Z], dy[Z];
    for (int i = 0; i < Z; i++) {
        dx[i] = dy[i] = cut;
        lx[i] = min(lx[i], tx);
        ly[i] = min(ly[i], ty);
    }
    vector<unsigned char> L;
    sized(U.z, [&]<int Q>() {
        auto pool =
            create<Q>(U, m.rows, A.m, unit * cut - g - y.d, unit * cut - g - y.x, lx, dx);
        L.reserve(pool.size() * 2 * Q);
        for (auto &u : pool) {
            L.insert(L.end(), u.plain.begin(), u.plain.end());
            L.insert(L.end(), u.disc.begin(), u.disc.end());
        }
        return true;
    });
    if (L.empty()) {
        filtered[1]++;
        return false;
    }
    return sized(A.z, [&]<int Q>() {
        auto R = create<Q>(A, m.cols, U.m, unit * cut - g - x.d, unit * cut - g - x.x, ly, dy);
        if (R.empty()) {
            filtered[2]++;
            return false;
        }
        bool ok = compare<Q>(L, U.z, R, P, y.x, y.d);
        filtered[ok ? 4 : 3]++;
        return ok;
    });
}
void report() {
    cout << "profiles " << elements << " combinations " << combinations << " pairs " << npairs
         << " discarded";
    for (int i = 0; i < 4; i++)
        cout << " " << filtered[i];
    cout << " kept " << filtered[4] << endl;
}
} // namespace profiles

// Enumerate all pairs of size-labelled upper trees.
int threshold;
map<string, unique_ptr<Form>> cache;
Form &form(const string &s) {
    auto [it, fresh] = cache.try_emplace(s);
    if (fresh)
        it->second = make_unique<Form>(s);
    return *it->second;
}
int largest(const Form &a) {
    return max_element(a.sizes.begin(), a.sizes.begin() + a.m) - a.sizes.begin();
}
long long survived = 0;
set<pair<string, string>> endshapes;
int atindex(string s, int i) {
    for (int j = 0; j < int(s.size()); j++)
        if (isalnum(s[j]) && !(i--))
            return j;
    abort();
}
// Precompute the exact new contribution on the split side.
struct Move {
    Mask child;
    I r, mean;
};
using Moves = vector<Move>;
map<const void *, unordered_map<Mask, Moves>, less<const void *>> choices;

const Moves &moves(Mask v, Form &t) {
    auto [it, ok] = choices[t.memo].try_emplace(v);
    auto &r = it->second;
    if (ok) {
        Form::subsets(v, [&](Mask a, Mask b) {
            Weight c = t.best(a) + t.best(b) + t.price(a, b);
            r.push_back({a, c.r, c.x});
        });
        sort(r.begin(), r.end(), [](const auto &a, const auto &b) { return a.r < b.r; });
    }
    return r;
}
long long reportat = 10000;

// Split a largest block up to the small-block test, then refine
// only when needed. The transpose is handled by exchanging views.
// Every allocation to the two children is visited up to exchange.
void expand(const string &s, const string &t, const Matrix &m, bool refined = false) {
    Form &a = form(s), &b = form(t);
// A row and a column encode the same cell in two different words.
#ifdef CHECK_TABLES
    for (int j = 0; j < b.m; j++)
        assert(sz(m.cols[j]) == b.sizes[j]);
    for (int i = 0; i < a.m; i++) {
        assert(sz(m.rows[i]) == a.sizes[i]);
        for (int j = 0; j < b.m; j++)
            assert(cell(m.rows[i], j) == cell(m.cols[j], i));
    }
#endif
    Totals A0, U0;
    if (!valid(a, b, m, A0, U0))
        return;
    survived++;
    if (survived == reportat) {
        cout << "refined " << primary << " accepted_so_far " << survived << " hits " << hits
             << " keys " << cache.size() << " prices " << computed << " CPU "
             << double(clock()) / CLOCKS_PER_SEC << endl;
        reportat += reportat / 2;
    }
    int j0 = largest(a), j1 = largest(b);
    bool left = a.sizes[j0] >= b.sizes[j1];
    int i = left ? j0 : j1;
    int totalSize = left ? a.sizes[i] : b.sizes[i];
    if (totalSize <= threshold) {
        if (!profiles::feasible(a, b, m))
            return;
        if (!refined)
            primary++;
        // Break a block containing a repeated cell. The priority affects
        // order and time only. Never discard a case on this basis.
        int weight = -1000;
        i = -1;
        for (int j = 0; j < a.m; j++) {
            int v = extra(m.rows[j]);
            if (!v || a.m >= B)
                continue;
            int w = v * 10 - 7 * a.sizes[j] - 2 * a.m;
            if (w > weight)
                weight = w, i = j, left = true;
        }
        for (int j = 0; j < b.m; j++) {
            int v = extra(m.cols[j]);
            if (!v || b.m >= B)
                continue;
            int w = v * 10 - 7 * b.sizes[j] - 2 * b.m;
            if (w > weight)
                weight = w, i = j, left = false;
        }
        refined = true;
        if (i >= 0)
            totalSize = left ? a.sizes[i] : b.sizes[i];
    }
    int p = left ? a.m : b.m, q = left ? b.m : a.m;
    // A table left unresolved for any reason invalidates the exclusion.
    if (i < 0 || p == B) {
        ++hits;
        cout << "M " << s << " " << t;
        int R = 0;
        for (int k = 0; k < a.m; k++) {
            R += extra(m.rows[k]);
            cout << " ";
            for (int j = 0; j < b.m; j++)
                cout << label(cell(m.rows[k], j));
        }
        cout << " R " << R << endl;
        endshapes.emplace(s, t);
        return;
    }
    auto &f = left ? s : t;
    int at = atindex(f, i);
    auto &rows = left ? m.rows : m.cols;
    auto &cols = left ? m.cols : m.rows;
    Matrix child;
    auto &x = left ? child.rows : child.cols;
    auto &y = left ? child.cols : child.rows;
    Mask total = rows[i];
    assert(sz(total) == totalSize);
    for (int r = 0; r < p + 1; r++)
        if (r != i && r != i + 1)
            x[r] = rows[r - (r > i)];
    Mask mask = one(i) - 1;
    Vec tmp;
    for (int j = 0; j < q; j++)
        tmp[j] = (cols[j] & mask) + ((cols[j] & ~(one(i + 1) - 1)) << w);
    auto emit = [&](Mask z) {
        int first = sz(z);
        if (2 * first > totalSize) {
            first = totalSize - first;
            z = total - z;
        }
        x[i] = z;
        x[i + 1] = total - z;
        for (int j = 0; j < q; j++)
            y[j] = tmp[j] + one(i) * cell(z, j) + one(i + 1) * cell(total - z, j);
        string h = f.substr(0, at) + "(" + label(first) + label(totalSize - first) + ")" +
                   f.substr(at + 1);
        if (left)
            expand(h, t, child, refined);
        else
            expand(s, h, child, refined);
    };

    // In the split direction the opposite geometry does not change.
    // Subtract the old price and see how much is left for this split and
    // its two new blocks. Both comparisons are necessary. The first cost
    // is sorted, so once it is over budget we can stop scanning.
    auto &o = left ? b : a;
    auto &z = left ? A0 : U0;
    auto e = o.best(total);
    I limit = unit * cut - z.r + e.r;
    I mean = (cut - o.parity) * unit - z.x - z.h + e.x;

    for (const auto &a : moves(total, o)) {
        if (a.r > limit)
            break;
        if (a.mean <= mean)
            emit(a.child);
    }
}

int main(int argc, char **argv) {
    if (argc != 3 && argc != 4) {
        cerr << "Expected a leaf count and score cutoff, optionally a block size." << endl;
        return 2;
    }
    n = stoi(argv[1]);
    cut = stoi(argv[2]);
    threshold = argc == 4 ? stoi(argv[3]) : 7;

    assert(n >= 3 && n <= 32 && threshold >= 2 && threshold <= 7 && cut >= 0 && cut <= 80);
    assert((choose(n) - cut) % 2 == 0);
    setup();
    Matrix m;
    m.rows[0] = m.cols[0] = n;
    expand(label(n), label(n), m, false);
    report();
    profiles::report();
    cout << "signatures " << cache.size() << " primary " << primary << " finals "
         << endshapes.size() << endl;
    for (auto &[x, y] : endshapes)
        cout << "group " << x << " " << y << endl;
    if (hits)
        return 1;
    cout << "n=" << n << " cutoff=" << cut << " exceptions=" << hits
         << " upper=" << (choose(n) - cut - 2) / 2 << endl;
}
```
