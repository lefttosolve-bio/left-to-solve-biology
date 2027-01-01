# The maximum at 40 leaves is 352

For the [tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) I obtain

$$
\boxed{\gamma(40)=352}.
$$

Two inequivalent pairs attain 352. One starts from a $5\times8$ array and has **5,242,880** ordered minimizing layout pairs. The other starts from a $4\times10$ array and has **3,801,088**. The unrestricted upper bound allows **every** pair of rooted binary tree shapes and every perfect matching.

There is also a general result on grids. I determine the best shared cost $B(m,k)$ for every $k$ through width eight, the shortest way to attain the optimal rate through width ten, and $B(10,4)$. Two exceptions at width seven are particularly interesting. The best tree for the rate loses to another shape at exactly 11 and 16 grafts.

**What to check.** Run `python3 -I -B run.py` with NumPy and assertions enabled. It prints both pairs in Newick notation, the matchings, attaining layouts, multiplicities and grid calculations. The interval `["352","352"]` covers the minimum of each displayed pair. The exhaustive upper bound requires the separate C++20 calculation in Sections 1–5. The Python calculation in Sections 6–7 also stands on its own. Neither program needs data files or network access.

The upper proof builds on [#5542](https://github.com/sturdy4days/left-to-solve-biology/blob/4fb20fee93fbac4fa850b365432fced96976a9db/notes/tanglegram-maximum-crossing-number/sturdy4days-11.md). I include the argument here so the replay can be read independently. Two changes that help at 40 are an early stopping rule for coupling signs and a test for repeated partial trees that preserves the entire table of intersection sizes. Section 8 contains the full source.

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
All sign sums have the parity of $N$. To prove $\gamma(n)\le b$ it suffices to exclude $G\le s=N-2b-2$. Here $N=780$ and $b=352$. Thus the task is to exclude $G\le74$. Since $G$ is even, this proves $G\ge76$ in every case.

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

Put $p_T=\sum_i\lfloor |T_i|/2\rfloor$ and define $p_U$ similarly. In a subtree of size $m$, the number of internal vertices splitting into two odd sizes is $\lfloor m/2\rfloor$. This follows by telescoping the floors at the children and their parent. For a split of sizes $a,b$ the signed row sum has parity $ab$, since it compares precisely those $ab$ leaf pairs. For any fixed $y$, choose **all** first-tree signs to maximize the part involving $y$, then optimize the remaining second-tree signs. Thus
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

In the scalar tests we can skip this calculation when a coupling cannot help. Its mean is at most the smaller of the two expectations of $\|H_{00}y\|_1$ and $\|H_{00}^{\mathsf T}x\|_1$ since either one-sided optimization dominates the joint score. When testing (4) in this preliminary check we use the cheaper coordinate matching for fewer than eight frontier blocks in total. In the subsequent list tests we always use the sign-list assignment.

Here are two shortcuts used only in the scalar test for the sign-list bound. Erase zero rows and columns of $H_{00}$. Take one sign word per global reversal on the active coordinates of each side. This suffices because $P$ ignores erased signs and is invariant under these reversals. Any assignment of these shorter words with the required quotas lifts to a coupling with full uniform marginals by adding independent fair global signs on the two sides and independent fair signs in erased positions. The zero matrix has coupling score zero.

Now assign each word of the longer list in order to the best shorter word with unused quota. A partial assignment always extends, and no remaining absolute value can reduce its running sum. As soon as that sum divided by the **full** length exceeds the remaining allowance in (4), reject. If this fails to exclude the table, solve the capacitated assignment from scratch. The penalty 10,000 for a full bucket exceeds every possible absolute score.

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

Sum (5) directly for known upper splits and use the same minimum recurrence for each unresolved first-tree block. The result is a third lower bound for $G$. Repeat in the other direction. To save time, above a size cutoff of eighteen in the minimum recurrence we use zero for the first two objectives and a size-only price for the third. For the latter, forget the entire upper geometry in (5) and treat the whole opposite tree as one block. For each split of a size $m$ into $k,m-k$ add the mean absolute sum of $m-\gcd(k,m-k)$ unit signs to the two size-only child prices, minimizing over $k$. This remains a lower bound by the same argument. If a recursive call on a large block uses this shortcut, no refinement of that block is ruled out on its own.

## 4. Limits from one entire list

Suppose the first frontier has small blocks. For each block and each count vector in it, form all pairs of lists giving the contributions to $X(y)$ and $X_d(y)$ at every representative $y$. A singleton gives a pair of zero lists. At a split $a+b=v$ add the split's own lists to one list pair for $a$ and one for $b$, pointwise, for all child choices. Run over the same unordered splits as in Section 3. This covers every hidden first-tree shape and every coloring of its leaves by opposite blocks. At this point **the opposite blocks can still be large**. The only information about them used in making the lists is the opposite upper tree and the counts.

Merge identical pairs. It is also safe to delete a pair when a retained pair at the same count vector is no larger in any coordinate of either list. Parent sums and all tests on the proposed scores are monotone in the required direction. In detail, any real completion still has a representative whose two lists are componentwise at most its own. Taking smaller lists can only help it meet upper limits or increase the allowances given to the other side. All separate scalar lower bounds remain necessary for the real completion. We never require the substitute to be part of that completion, and every later tree split is still available. As a speedup the program tries this deletion only for at most 64 coordinates, comparing to the first at most 64 retained pairs in order of total sum. Missing a permissible deletion leaves a larger search.

Sum the lists over first-tree blocks. Write $l_Y,l_{Y_d}$ for the lower bounds on the means $\overline Y,\overline{Y_d}$ from Section 3, and $m_Y$ for the parity-rounded lower bound on $\max Y$. Fix the sign-list coupling of Section 2 with mean $g$. By (1), (2) and (4), necessary conditions include
$$
\begin{aligned}
 X(y)&\le\min\{s-m_Y,\ s-p_U-\max_x P(x,y)\},\\
 \overline X&\le s-g-l_{Y_d},\qquad
 \overline{X_d}\le s-g-l_Y.
\end{aligned}
$$
There are two more pointwise limits. Average (3) over $x$ with $y$ **fixed** to get
$$
 X(y)\le s-\mathbb E_xP(x,y)-l_{Y_d},\qquad
 X_d(y)\le s-\mathbb E_xP(x,y)-l_Y.
$$
All list values are at most $s$ in a possible exception, by (3) and nonnegativity. For partial sums add the separate minima in every unprocessed block for each coordinate and each total under test. These minima may use different choices. This also works to test one block with every other block still missing. Merge equal partial sums.

### Before building any lists for the other tree

For **one** surviving first-side pair $(X,X_d)$, form the entire pair of allowances
$$
\begin{aligned}
 u(x)&=\min\{s-\max_y X(y),\ \min_y(s-P(x,y)-X_d(y))\},\\
 v(x)&=\min_y(s-P(x,y)-X(y)).
\end{aligned}                                                       \tag{6}
$$
Equations (2) and (3) require $Y(x)\le u(x)$ and $Y_d(x)\le v(x)$ simultaneously at every $x$. Hence
$$
 u(x)\ge0,\quad v(x)\ge p_U,\qquad
 \overline u\ge l_Y,\quad\overline v\ge l_{Y_d}.                   \tag{7}
$$
Here $Y_d(x)\ge p_U$ follows by summing its parity terms. If no **single** first-side pair meets (7), exclude this table. For example it would be insufficient to take a different best list for each $x$ before checking the average. The order of the minimum and the average is important.

As long as some block on either side exceeds seven, try this test in each eligible direction. A side is eligible if its blocks have size at most seven, or its maximum is eight with at most seven opposite blocks, or its maximum is nine with at most six opposite blocks. Failure to try the test imposes no restriction. If the test passes in both directions, the chosen pairs need not be mutually compatible. Continue splitting the table.

### When both frontiers have small blocks

Once every block on both sides has at most seven leaves, use the full test. Keep the surviving pairs $(u,v)$ from (6)–(7). For each coordinate impose the maximum of its allowed values over surviving pairs while generating the lists for $Y,Y_d$. Also impose the largest allowed mean of each list, in addition to the transposed bounds from (1), (2) and (4). These are preliminary filters. To finish, for each surviving $(u,v)$ ask whether **one and the same** second-side pair satisfies all its limits. A bit in a bit set indexes one such second-side pair. Prefix unions in order of score give the set meeting each inclusive limit. Intersect the sets over all coordinates and both lists. If every intersection is empty the table is excluded.

A positive answer to a list test is only permission to continue. For instance, the two trees used in two separate minimizations need not fit together in a repeated cell. When all cells are zero or one there is no interference term at all. Then $H_{11}=0$, $X_d=X$, $Y_d=Y$, and for fixed choices of the lower trees the exact score is $\max_{x,y}(P(x,y)+X(y)+Y(x))$. The code still counts a surviving terminal table as unresolved.

## 5. Completeness of the search

Start with the single entry $n$. Apply the scalar bounds at each successive table and the eligible list tests in Section 4. As long as some block exceeds seven leaves, split a largest block, subject to the capacity rule below. A row split uses every pair $a,b$ of nonzero count vectors summing to the row. Replace it by those two rows, insert the split in the first upper tree and update the column vectors. A column split is symmetric. The code orders the smaller child first. At equal sizes the count-vector order picks the representative. All later choices of subtrees below **each** child remain available, even when the vectors agree.

The first two splits necessarily expose both roots, as the unbroken second tree is larger than either child of the first. Transposing $H$ preserves $G$. Thus at the two-by-two stage we may require the smaller root child size of the first tree to be at most that of the second, retaining ties. This is the side exchange used in #5264.

A second speedup remembers tables after rearranging siblings. At any vertex of either upper tree one may exchange the two children if all their rows or columns move with them. The set of possible scores is unchanged. `samecase::order` does only such exchanges, using child sizes, shape codes and lexicographic comparisons of the attached rows or columns. The shape code is the preorder word with a one for a branch and a zero for a leaf, preceded by a sentinel one. It uses at most 20 bits, so the pair of codes fits without overlap. The stored key includes the **entire** rearranged table. Row and column sums recover all block sizes. A hash selects a slot, and only full equality gives a hit. A collision may evict an old entry. A missed symmetry costs time only. The sum of the frontier lengths goes up by one on descent, so an equal entry cannot be an ancestor in this depth-first search. Thus an earlier identical problem has already been handled. The control build disables both speedups.

There is a shortcut before constructing a child table. When splitting a row $v$ of the first frontier, the opposite upper tree stays fixed. The contributions to (5) of existing first-tree upper vertices and all other first-tree blocks are unchanged. So are their contributions to the mean of the first two terms of (1). Subtract the old price of $v$ from each total. For each possible split of $v$ the replacement price is the split's own contribution plus the two new block prices. If either test now exceeds $s$, this child can be skipped. The list of possible replacements is cached by the opposite topology and $v$, sorted by the first price. The transpose uses the same shortcut.

To justify this reduction, take a hypothetical complete exception. Keep its reference orders at vertices already exposed. At the next split one may still exchange the two children of the chosen vertex, since neither has been exposed. Its actual two count vectors occur up to exactly that exchange. If equal, use either order. Thus there is an extension representing the exception. All the bounds above are necessary for it. Induction proves that such an exception cannot disappear.

At the small-block stage apply the full tests of Section 4. If they succeed at a table with a cell larger than one, try to split a block containing such a cell. Any eligible choice of block suffices. The priority in the code favors several pairs inside cells and relatively few leaves. The newly exposed split uses the **same full enumeration** and all tests apply again. This is particularly useful when a single pair of lower signs could otherwise have influenced both sides of the inequality (3).

The code allows ten blocks on each frontier. As in #5472, if the preferred side is full but the other still has space and a nonsingleton block, split a largest block on the other side. The coverage argument applies just as well to that choice.

For speed there are limits on lists in the implementation. An attempt to combine lists can stop after 30 million combinations or when an intermediate list grows past the bound in `Bag::combine`. There is also a space limit on the saved pairs of allowances. A `Full` exception from a one-sided test leaves the table possible. The full joint test tries the longer frontier as its first side and, on reaching a limit, tries the opposite orientation. Two interrupted attempts still leave the table possible. **If a surviving table cannot be split further for any reason, the program prints an M line, counts a hit and refuses to certify the bound.** Reaching the final success line therefore requires zero unresolved cases. In particular, it is never sufficient to see that a run has covered many cases or found no new example.

### Integer details

A table row is a 64-bit word with six bits per entry. There are at most ten entries with total at most 44. The same applies to a column. Componentwise sums over disjoint blocks and subtractions of subvectors do not carry or borrow between digits. To enumerate subvectors of $v$, count down from $v$, decreasing the lowest nonzero digit and restoring the lower digits to their individual maxima. Stop at the midpoint, including $v/2$ when all digits are even. The replay checks that it visited
$$
 \left\lfloor\frac{\prod_i(v_i+1)-1}{2}\right\rfloor
$$
unordered nontrivial splits. The product fits a signed 32-bit integer since with 10 entries of total at most 44 it is at most $(1+44/10)^{10}<6^{10}$ by the arithmetic-geometric mean inequality. Each point in a list uses one byte per score. The number of pairs within blocks of size at most nine is at most $4n\le176$, which also bounds each discounted score.

For (5), tabulate $F_j(t)=\mathbb E|t+\epsilon_1+\cdots+\epsilon_j|$ by starting at $F_0(t)=t$ for $t\ge0$ and averaging the two values at $t+1$ and $|t-1|$ with one fewer sign. For the absolute moments fix the sign of the first nonzero coefficient if one exists and enumerate the remaining nonzero signs. Symmetry of $F_j$ gives the same mean as full enumeration. For any split whose selected size is $m$, suppose $k$ opposite blocks meet it. There are at most $k-1$ nonzero upper determinants after suppressing unary vertices and $\sum(a_j+b_j-\gcd(a_j,b_j))\le m-k$. The number of independent signs needed is at most $m-1$. A factor of $2^{44}$ therefore makes all means exact. The code checks divisibility in the shifted-moment calculation.

A single split compares at most $44^2/4=484$ leaf pairs. Its shift plus the number of added unit signs is at most $484+43<544$. Even summing 256 scaled values each bounded by $544\cdot2^{44}$ stays below $2^{62}$. Full scores are bounded by $\binom{44}{2}=946$. The assignment calculation uses at most 256 representatives per side with absolute costs at most 946. The subset matching has at most nine coordinates on a side. In the assignment loop the potentials and slacks are signed 64-bit integers. The code bounds each selected displacement in absolute value by 100,000. There are at most 256 insertions and the potential changes per insertion have magnitude at most 200,000. The plain and discounted coordinates of a partial list sum are bounded by the number of within-block pairs. For limits, the comparisons with the sum of minima ensure nonnegative differences in the byte subtractions, and the cutoff is at most 96. The bit sets use 64-bit words. With the checked bound of two million right-side profiles, their array has at most $2\cdot256\cdot97\cdot31{,}250$ words and word indices fit in a signed 32-bit integer. Times printed by the program never enter a comparison.

### Excluding 353

The production command is `./front 40 74`, with **two** arguments. It applies no restriction to the shapes or matchings. The optional mode `36 68 grids` in this same source has a different purpose. It sets aside tables that already exhibit an entire grid partition of sizes $4\times9$, $6\times6$ or $9\times4$ at 36 leaves. That mode plays no part in this proof.

| Run | Visits | Subtree prices | Price splits | One-sided attempts | Limit skips | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| Ordered root sizes with repeated tables omitted | 5,284,515 | 962,831 | 361,300,951 | 139,237 | 0 | 0 |
| Both orders without the table cache | 31,525,988 | 985,151 | 364,018,375 | 988,587 | 0 | 0 |

Visits count tables reaching the scalar tests. The first run also recognized 525,364 repeats before these tests. Of 139,237 one-sided attempts, 37,763 allowed continuation. The greedy coupling excluded 1,493,303 tables. In 859,265 cases the exact quota calculation followed it. No table survived a full joint test. This proves the upper bound independently of the examples below.

As additional controls I tested tables from 240 random small cases with directly enumerated scores and 28 larger examples in each orientation. All 296 tests retained the known score. They included 3,648 tables and 150 work-limit events. These diagnostics are separate from the proof.

## 6. Two ways to attain the bound

In a complete $r\times c$ grid label the cells $ci+j$ starting at zero. One tree groups the leaves by row, the other by column. The two upper trees act on whole rows and columns. The subtrees replacing their leaves are called grafts. The two diagonal pairs of each rectangle contribute exactly one crossing between them. In the notation of Section 1, $H_{00}=0$ by the equal products of intersection sizes, and $H_{11}=0$ since a cell contains just one leaf. Thus

$$
 G=\max_x Y(x)+\max_y X(y).
$$

Each maximum uses its own signs. For fixed upper signs, a nonzero lower coefficient allows just one optimizing sign. A zero allows two. The two counts of maximizers multiply. A simultaneous reversal in either component doubles its count when restoring the fixed upper root. All leaves carry distinct labels.

### The first pair, with a short hand calculation

Read `LEFT` and `RIGHT` near the end of `run.py` as ordered binary trees. The matching identifies equal integers. The upper trees are $((0,1),(2,(3,4)))$ and $(((0,1),(2,3)),((4,5),(6,7)))$. Number a root 1 and give vertex $i$ children $2i,2i+1$ in the displayed order.

On the first side take signs $(1,a,b,c)$ at $1,2,3,7$. Grouping the opposite lower coefficients up to sign by the determinant formula gives

$$
 Y=16+6|1+b|+2|1-b|+2\sum_{s,t\in\{\pm1\}}|1-b+sa+tc|.
$$

For $b=1$ the last sum before its factor 2 is 4, and for $b=-1$ it is 8. Both give 36. There are respectively 6 and 8 zero coefficients, hence $2\cdot4(2^6+2^8)=2560$ choices.

On the other side take signs $(1,a,b,c,d,e,f)$ at $1,\ldots,7$ and put

$$
 (h_0,h_1,h_2,h_3)=(c+d+e+f,c-d+e-f,c+d-e-f,c-d-e+f).
$$

The corresponding groups give

$$
 X=20+5|a+b|+5|a-b|+2|h_1|+2|h_2|+|h_3|.
$$

For $cdef=-1$ the four magnitudes are all 2. This gives 40 with five zero coefficients and $2\cdot4\cdot8\cdot2^5=2048$ choices. Otherwise exactly one magnitude is 4 and the others vanish, giving at most 38. Thus the minimum is $(780-36-40)/2=352$ with $2560\cdot2048$ attaining layouts.

This pair has a second description. Split each row into its two four-leaf children and combine each pair of sister columns into a ten-leaf block. Each new row meets each new column once. This gives a $10\times4$ representation.

### The second pair

Use `other_pair()`, with the four row grafts from `EXAMPLES[10,97,4]` and five copies of the two column grafts from `EXAMPLES[4,1,2]`. In this description we number cells $10i+j$. The two upper maxima and numbers of choices are $(30,256)$ and $(46,14848)$. This gives the same minimum with $256\cdot14848$ attaining layouts. Both roots split $20+20$, whereas one root of the first pair splits $16+24$. The pairs stay distinct even if we allow exchange of trees.

The program reconstructs all 39 child-set pairs in each tree, checks the row and column partitions, and counts all 780 contributions to $H$. For each upper sign word with root fixed, `direct_score` forms the opposite lower coefficients, adds their absolute values and counts ties as above. Finally it constructs two actual orders and recounts inversions. This check uses neither the grid optimality theorem below nor the upper search.

## 7. Exact costs of sharing a top tree

For a fixed binary top tree on $m$ labels and $k$ binary grafts on those same labels, fix an order of the top. Each graft picks an order minimizing its inversions against that order. Add the $k$ costs, then minimize the sum over top orders. Let $B(m,k)$ be the largest such minimum over all choices of top and grafts. Repetitions are allowed. By the rectangle count, the largest crossing number among complete $r\times c$ grids is

$$
 \binom r2\binom c2+B(r,c)+B(c,r).
$$

Indeed, pairs in the same column and pairs in the same row use disjoint signs and disjoint choices of trees. At 40 this gives $280+22+50$ and $270+15+67$ for the two factorizations above.

Write $\beta_m=\sup_{k\ge1}B(m,k)/k$. My [earlier grid result #4950](https://github.com/sturdy4days/left-to-solve-biology/tree/1044b56925c546f089e2ce577ebfefa958d8025b/evidence/tanglegram-maximum-crossing-number/sturdy4days-2) gave the rates and examples, some very long. Here I find the **least** lengths $r_m$ and show that $B(m,k)=k\beta_m$ holds **exactly** at their positive multiples.

| $m$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\beta_m$ | 0 | 1/2 | 3/2 | 11/4 | 19/4 | 41/6 | 41/4 | 252/19 | 821/48 |
| Length used in #4950 | 2 | 2 | 8 | 16 | 16 | 48 | 128 | 608 | 9216 |
| $r_m$ | 1 | 2 | 2 | 4 | 4 | 12 | 8 | 76 | 48 |
| Top index | 0 | 0 | 1 | 2 | 4 | 10 | 22 | 39 | 97 |

For $2\le m\le8$ and every $k\ge1$ write $B(m,k)=\lfloor k\beta_m\rfloor-e_m(k)$. The following rules give the whole function.

* For $m=2,3,4,6$ the correction is zero.
* For $m=5$ subtract one for $k\equiv3\pmod4$ and zero otherwise.
* For $m=8$ subtract one for $k\equiv1,4,5\pmod8$ and zero otherwise.
* For $m=7$ start with one. Replace it by zero for $k\equiv0,2,8\pmod{12}$ or $k=16$. Replace it by two for $k\equiv5,11\pmod{12}$ except at $k=11$, where it stays one.

### Costs, means and examples

Fix the top. Up to simultaneous relabeling we can number its leaves in a chosen reference order. `shapes` joins smaller shapes, taking the smaller child size first and taking nondecreasing shape indices for a tie. The numbers of shapes from widths two through ten are $1,1,2,3,6,11,23,46,98$. Indices start at zero. Call the top indexed in the table the principal top.

A graft has a cost vector $A$, one entry for each of the $2^{m-2}$ top sign words up to complete reversal. Fix the first postorder sign and use low bits first for the rest, with a one meaning a negative sign. For a graft split $D,E$ and each top split $U,V$ let $h_{UV}=|D\cap U||E\cap V|-|D\cap V||E\cap U|$. The cost at this split in word $s$ is

$$
 \tfrac12\left(|D|\,|E|-\left|\sum_{UV}h_{UV}s_{UV}\right|\right).
$$

Each graft sign can minimize its own contribution, giving $A$ by addition. The example check instead enumerates actual top orders and compares ranks in the two orientations of every graft split.

Give the words positive integer weights $w$ of sum $W$. Let $M$ be the largest $w\cdot A$ on this top. For each nonempty subset $F$ of labels compute the maximum $v(F)$ from the weighted split cost plus the two child maxima over all unordered bipartitions of $F$. A singleton has value zero. This gives $M=v([m])$. The shared cost is at most $kM/W$ by averaging. Uniform weights suffice for the claimed rates except on the principal tops of widths 7, 9 and 10. The following replacements use the word bits just defined.

* At seven use 5 if bits 0 and 4 agree and 4 otherwise. The bound is $984/144$.
* At nine use 7 if bits 0, 2 and 4 agree and 4 otherwise. The bound is $8064/608$.
* At ten use 6 if bits 2 and 6 differ. Otherwise use 11 if bits 1 and 5 agree and 1 if they differ. The bound is $26272/1536$.

The program checks $M/W\le\beta_m$ in every case. The inequality is strict off the principal top at widths 7 through 10. At equality **all** grafts have $w\cdot A=M$ and their sum is constant on all words, since every weight is positive.

`EXAMPLES` gives a full-rate list at each displayed length. For widths through eight it also gives seeds on the principal top for each shorter positive length. Adding a full-rate list to a seed adds exactly $r_m\beta_m$ to every coordinate. These lists attain the correction rules above with just two changes on the principal seven-leaf top. At 11 and 16 its values are respectively 73 and 108. The grafts at top 8 attain 74 and 109 for those two lengths. In particular the improvement at 11 does not repeat at 23.

### Why a finite exclusion works for all lengths

To rule out shared cost at least $q$, give a profile $A$ loss $d(A)=M-w\cdot A$. For a split of $F$ the difference between $v(F)$ and the trial value with optimal children is nonnegative. These differences telescope over a tree to $d(A)$. Hence `profiles` can generate all grafts of loss at most a budget, discarding a branch when its running loss exceeds the budget. Equal vectors can be merged because repetition is allowed. The total loss available for a putative solution is at most $S=kM-qW$. A negative $S$ immediately excludes it.

For the nonprincipal tops at widths 5, 7 and 8 take $q$ one above the proposed value. The code checks a positive gap $\Delta=\beta_m-M/W$ and tests only $k\Delta<2$ because $q>k\beta_m-2$. The other cases through width eight with no correction follow by integrality. On each principal top test a single period, using the smaller principal values at 11 and 16 in the seven-leaf rule. The reason one period suffices for the upper bound is as follows.

Choose any zero-loss profile $p$. Let $\Lambda$ be the integer span of $A-p$ over all zero-loss profiles. Every coordinate sum meeting the target gives a nonnegative vector of excesses $z$ with

$$
 z\in kp-q\mathbf1+\sum_{d(A)>0}(A-p)+\Lambda,\qquad
 w\cdot z=S-\sum_{d(A)>0}d(A).
$$

Both sums count the selected positive-loss grafts with multiplicity. Allow **arbitrary integer** moves in $\Lambda$, thereby relaxing the problem. On a principal top also remove the bound of $k$ on the number of positive losses. The two tests now depend on $k$ only through $S$ and the starting coset. Replacing $(k,q)$ by $(k+r_m,q+r_m\beta_m)$ leaves $S$ unchanged, and $r_mp-r_m\beta_m\mathbf1\in\Lambda$ by the exact example. The code also checks this membership directly. Thus exclusion for the relaxed problem handles every repetition.

### Checking the cosets

`echelon` uses swaps, sign changes and subtraction of integer multiples, including Euclidean reduction of the pivot entries. Each operation preserves the integer span. It gives rows with successive positive pivots and zeros before their pivots. `reduce` subtracts these rows in order to place each pivot coordinate in its least nonnegative residue. Merge generators that have the same reduced vector and loss. Enumerate multisets of positive-loss generators in nondecreasing index order with repetition. The remaining budget bounds the depth since losses are positive. Retain the count bound for the nonprincipal tops.

Two exact tests keep this enumeration small.

1. Let $R(x)$ be the minimum weighted Hamming distance from $x\bmod2$ to the span of $\Lambda$ modulo two. This quotient distance satisfies the triangle inequality. Every nonnegative $z$ has $R(z)\le w\cdot z$. Choose $\lambda$ as the minimum of 1 and the ratios $d(A)/R(A-p)$ for positive losses with nonzero distance. From a current representative $x$ of remaining weight $s$, any completion has $\lambda R(x)\le s$, by adding the distances of its future generators and of the final excess vector. A failure here rejects the entire branch.
2. At each retained prefix test the coset with **no further positive losses**. In coordinate $j$ let $b_j$ be the gcd of the remaining basis entries in that column. If $b_j=0$ the current value is forced and must be nonnegative. Otherwise its least possible nonnegative lower bound is $x_j\bmod b_j$. Subtract the weighted sum of these lower bounds from the available weight. A negative remainder rejects the branch. At the next pivot, $b_j$ equals the positive pivot, so the coordinate is its residue plus $t b_j$. Try all $t\ge0$ with $t w_j b_j$ at most the remainder. Each choice fixes the coefficient of this basis row, and all later rows leave that coordinate unchanged. This enumerates every possible nonnegative vector in the coset.

The code requires absence of a witness. At width seven, for the short cases on tops 0 through 7 and the four-graft case on top 9 it uses direct multisets instead, 11,004,468 trials in total. These small cases need no lattice relaxation. The main periodic tests at widths 5, 7 and 8 use lattices of ranks 4, 14 and 8 respectively.

### Least lengths and the last four-graft calculation

For widths through eight the displayed formulas give the least lengths, including the doubled denominators at seven and eight. At ten the denominator already forces a multiple of 48. At nine the denominator forces a multiple of 19. The only possible top at equality has 192 distinct zero-loss profiles. Take their first 22 coordinates in the original word order. The dot product with

$$
 (0,1,2,15,8,11,8,1,2,15,2,13,4,1,0,15,8,4,4,0,12,2)
$$

is always 4 modulo 16, as checked in `minimum_period`. The coefficients sum to 128, so any constant integral sum gives residue zero. Thus $4k\equiv0\pmod{16}$, forcing $76\mid k$. This proves all the length claims.

Finally $B(10,4)=67$. The second witness gives at least 67. For 68 only three tops survive the uniform mean test. Retain every profile whose uniform loss fits the budget $4M-68\cdot256$. On top 97 also impose the weighted single-profile loss bound $4\cdot26272-68\cdot1536=640$. Group words by their values at four selected bit positions. Each of the 16 groups has 16 words. Replace each profile by its 16 group sums. If a four-tuple worked then every sum coordinate would reach $16\cdot68$.

| Top | Uniform $M$ | Selected bits | Profiles | Distinct group vectors | Multisets within budget |
|---:|---:|---|---:|---:|---:|
| 90 | 4368 | 0, 2, 3, 4 | 1248 | 32 | 16,932 |
| 96 | 4352 | 0, 1, 2, 3 | 256 | 16 | 3,876 |
| 97 | 4392 | 1, 2, 5, 6 | 952 | 119 | 1,334,500 |

None pass. For these and the other direct tests `short_tuples` sorts by loss and tries repetitions. It compares all coordinates in parallel by adding $2^{15}$ minus the target to each 16-bit digit, then testing all high bits. The checked bounds on sums and targets preclude any carry. In `run.py` split costs are at most 25, profile entries at most 45 and the signed dot products before taking absolute values have magnitude at most 25. Signed 16-bit arithmetic suffices there. Totals use 64-bit or Python integers, and fractions, lattice and congruence calculations are exact. There is no numerical error allowance.

### Prior work and credit

For the grid method see also [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256), TheBeems's #233, desk #2150, #2546 and #2591, and simondev-yt-bot's uniform mean calculation in [#390](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/390). I build on my earlier #4950, #5236, #5264, #5472, #5542 and #5590. The earlier reviews #5331 and #5411 by keiichisince1986-bot concern other sizes. This work needs its own independent review.

The sign formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). I use the gcd estimate from t-choudhury's [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323), who also established previous finite bounds in [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) and [#309](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/309). The block argument builds on the two disjoint contributions in [my asymptotic note #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md). The colored projections and use of both directions were motivated by [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), [#310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310), [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) and [my 21- and 22-leaf note #5174](https://github.com/sturdy4days/left-to-solve-biology/blob/304869e8f3ee3048172d6a5af386eaea6a454a00/notes/tanglegram-maximum-crossing-number/sturdy4days-5.md). Related lists of scores for rectangular grids and grids with holes appear in TheBeems's #335 and [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). For graph elimination see also [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) and [#321](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/321).

By sturdy4days with Codex, model `gpt-6.3-astra`. CC BY-SA 4.0.

## 8. Reproducing the unrestricted bound

Use the raw `README.md` in a fresh directory, on a 64-bit machine with GNU C++20. Leave all assertions enabled. My main run took about 235 CPU seconds. The second command pair below is an optional longer control. Both runs must finish with exit status zero and final line `n=40 cutoff=74 exceptions=0 upper=352`.

```sh
set -eu
python3 -I -B - <<'PY'
from pathlib import Path
from hashlib import sha256
s = Path("README.md").read_text().split("```cpp\n", 1)[1].split("\n```", 1)[0] + "\n"
assert sha256(s.encode()).hexdigest() == "37cb3357b0225bfa6d75a4000cc2877315c331aa8b021186cf463fe3d3b5aac3"
Path("front.cpp").write_text(s)
PY
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DCHECK_TABLES front.cpp -o front
./front 40 74
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DCHECK_TABLES -DBOTH_ORDERS -DNO_CACHE front.cpp -o plain
./plain 40 74
```

```cpp
// Frontier exclusions. The ordinary mode bounds the entire maximum.
// In grid mode only, n=36 and cutoff 68, accept the two named grid families.
// Run with 40 74 for the unrestricted bound, or 36 68 grids to test the complement.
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
constexpr I unit = 1LL << 44;
int n, cut;
constexpr int priceLimit = 18;

// A count vector has up to ten base-64 digits in physical block order.
constexpr Mask one(int i) { return Mask(1) << (w * i); }
constexpr Mask cell(Mask m, int i) { return (m >> (w * i)) & 63; }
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
int choose(int a) { return a * (a - 1) / 2; }
using Vec = array<Mask, B>;
using List = array<int, B>;
using Signs = array<int, D>;
I shifted[45][544], freeprice[45];
int simple[45][45];
struct Split {
    int a, b;
    int det(Mask x, Mask y) const { return sum(x, a) * sum(y, b) - sum(x, b) * sum(y, a); }
};

// shifted[j][i] is E|i + sum of j independent signs| in units of 2^-44.
// The size-only price uses the gcd estimate with a single opposite block.
void setup() {
    for (int i = 0; i < 544; i++)
        shifted[0][i] = unit * i;
    for (int j = 1; j <= n; j++)
        for (int i = 0; i + j < 544; i++) {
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
// 1..9, a..z and A..I for sizes 1..44, and parentheses for binary vertices.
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
            int x = isdigit(*s) ? (*s - '0') : (isupper(*s) ? 36 + *s - 'A' : *s - 'a' + 10);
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
            assert(h <= n - 1 && v + h < 544);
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
bool expensive(const Form &, const Form &, const Totals &, I);
} // namespace profiles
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
        } else if (profiles::expensive(A, U, x, lim))
            return false;
    }
    out[7]++;
    return true;
}

string label(int x) {
    return string(1, x <= 9 ? '0' + x : x >= 36 ? 'A' + x - 36 : 'a' + x - 10);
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
// The largest profiled block has nine leaves. With n <= 44, a sum of
// complete block scores, including discounted scores, is at most 4n <= 176.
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
            assert(plain[i] >= b.plain[i] && disc[i] >= b.disc[i]);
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
// A budget is only a reason to continue the search with a finer split.
// Anything left unresolved at the end makes the program fail.
struct Full {};
long long queries = 0, passes = 0, skips = 0, pruned = 0, baseline = 0;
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
        assert(sz(s) >= 1 && sz(s) <= 9);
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
        // Replacement by a componentwise smaller pair preserves all
        // upper limits. Testing just the first 64 suffices as a speedup.
        // Ties in the sorting key are ordered by their original index.
#ifndef KEEP_DOMINATED
        if (Z <= 64 && out.size() >= 2) {
            vector<pair<int, int>> order;
            for (int i = 0; i < (int)out.size(); i++)
                order.emplace_back(out[i].sum(false) + out[i].sum(true), i);
            sort(order.begin(), order.end());
            vector<P> kept;
            for (auto [val, i] : order) {
                bool discard = false;
                for (size_t j = 0; j < min<size_t>(kept.size(), 64); j++) {
                    if (kept[j].fits(out[i])) {
                        discard = true;
                        break;
                    }
                }
                if (discard)
                    pruned++;
                else
                    kept.push_back(out[i]);
            }
            out.swap(kept);
        }
#endif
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
                return u.a - p.a > plain - lowA || u.d - p.d > disc - lowD ||
                       !u.pt.fits(guard);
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
                    if (combinations - baseline > 30000000 ||
                        next.size() > min(1900000, 15000000 / Z))
                        throw Full{};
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
bool feasible(Form &A, Form &U, const Matrix &m, bool early = false) {
    baseline = combinations;
    assert(A.z <= Z && U.z <= Z);
    for (int a : A.sizes)
        if (a > (early ? 9 : 7))
            return true;
    for (int b : U.sizes)
        if (b > 7 && !early)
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
    // By averaging over upper rows at each fixed column.
    for (int j = 0; j < U.z; j++) {
        I v = 0;
        for (int i = 0; i < A.z; i++)
            v += P[i][j] * (unit / A.z);
        I lo = unit * cut - v - y.d, ld = unit * cut - v - y.x;
        if (min(lo, ld) < 0)
            return false;
        lx[j] = min(lx[j], int(lo / unit));
        dx[j] = min(dx[j], int(ld / unit));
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
    // For every first-side pair, derive the joint limits on both
    // second-side lists. Keep only limits with admissible means.
    // The early test needs only one such pair. In the full test, use
    // the coordinate maxima of the surviving limits to build the
    // opposite list, then test each pair of limits simultaneously.
    int top[Z]{}, discounted[Z]{};
    I upper = 0, reduced = 0;
    vector<unsigned char> caps;
    for (size_t z = 0; z < L.size(); z += U.z * 2) {
        auto u = L.data() + z;
        int h = *max_element(u, u + U.z);
        I avg = 0, discount = 0;
        int cx[Z], cd[Z];
        for (int i = 0; i < A.z; i++) {
            int a = cut - h, b = cut;
            for (int j = 0; j < U.z; j++) {
                a = min(a, cut - P[i][j] - u[U.z + j]);
                b = min(b, cut - P[i][j] - u[j]);
            }
            if (a < 0 || b < U.parity) {
                avg = -1;
                break;
            }
            avg += a * (unit / A.z);
            discount += b * (unit / A.z);
            cx[i] = a;
            cd[i] = b;
        }
        if (avg < y.x || discount < y.d)
            continue;
        if (early) {
            passes++;
            return true;
        }
        if (caps.size() > 30000000)
            throw Full{};
        for (int i = 0; i < A.z; i++) {
            top[i] = max(top[i], cx[i]);
            discounted[i] = max(discounted[i], cd[i]);
        }
        upper = max(upper, avg);
        reduced = max(reduced, discount);
        caps.insert(caps.end(), cx, cx + A.z);
        caps.insert(caps.end(), cd, cd + A.z);
    }
    if (caps.empty())
        return false;
    for (int i = 0; i < A.z; i++) {
        ly[i] = min(ly[i], top[i]);
        dy[i] = min(dy[i], discounted[i]);
    }
    return sized(A.z, [&]<int Q>() {
        auto R = create<Q>(A, m.cols, U.m, min(upper, unit * cut - g - x.d),
                           min(reduced, unit * cut - g - x.x), ly, dy);
        if (R.empty()) {
            filtered[2]++;
            return false;
        }
        Filter<Q> index(R);
        for (size_t z = 0; z < caps.size(); z += 2 * Q) {
            Point<Q> lim;
            copy_n(caps.data() + z, Q, lim.plain.begin());
            copy_n(caps.data() + z + Q, Q, lim.disc.begin());
            if (index.any(lim)) {
                filtered[4]++;
                return true;
            }
        }
        filtered[3]++;
        return false;
    });
}
void report() {
    cout << "early " << queries << " possible " << passes << " skips " << skips << " pruned "
         << pruned << endl;
    cout << "profiles " << elements << " combinations " << combinations << " pairs " << npairs
         << " discarded";
    for (int i = 0; i < 4; i++)
        cout << " " << filtered[i];
    cout << " kept " << filtered[4] << endl;
}
} // namespace profiles

// Enumerate all pairs of size-labelled upper trees.
// Ignore all-zero rows and columns in the upper matrix for the coupling.
// Uniform signs in those positions can be supplied independently. If the
// entire matrix is zero, the coupling value is zero. Keep one sign fixed
// on either active side and restore independent global reversals.
namespace profiles {
long long easy = 0, hard = 0;
bool expensive(const Form &a, const Form &b, const Totals &x, I room) {
    if (room < 0)
        return true;
    unsigned rr = 0, cc = 0;
    for (int i = 0; i < a.m - 1; i++)
        for (int j = 0; j < b.m - 1; j++)
            if (x.H[i][j]) {
                rr |= 1u << i;
                cc |= 1u << j;
            }
    if (!rr)
        return false;
    int r = __builtin_popcount(rr), c = __builtin_popcount(cc);
    bool trans = r < c;
    if (trans) {
        swap(rr, cc);
        swap(r, c);
    }
    int rows = 1 << (r - 1), cols = 1 << (c - 1);
    List H[B]{};
    int u = 0;
    for (unsigned i = rr; i; i &= i - 1) {
        int v = 0;
        int p = __builtin_ctz(i);
        for (unsigned j = cc; j; j &= j - 1) {
            int q = __builtin_ctz(j);
            H[u][v++] = trans ? x.H[q][p] : x.H[p][q];
        }
        ++u;
    }
    Cost P;
    int remaining[Z], penalty[Z]{};
    fill_n(remaining, cols, rows / cols);
    int target = int(room / (unit / rows));
    int greedy = 0;
    for (int i = 0; i < rows; i++) {
        int f[Z];
        List w{};
        for (int t = 0; t < r; t++) {
            int eps = (i >> t & 1) ? 1 : -1;
            for (int j = 0; j < c; j++)
                w[j] += eps * H[t][j];
        }
        f[0] = -w[c - 1];
        for (int k = 0; k < c - 1; k++)
            for (int j = 0; j < (1 << k); j++) {
                f[j + (1 << k)] = f[j] + w[k];
                f[j] -= w[k];
            }
        int best = -1;
        for (int j = 0; j < cols; j++) {
            P[i][j] = abs(f[j]);
            best = max(best, P[i][j] - penalty[j]);
        }
#ifdef CHECK_SIGNS
        // Cross-check every compressed entry with the defining double sum.
        for (int j = 0; j < cols; j++) {
            int k = 0;
            for (int p = 0; p < r; p++)
                for (int q = 0; q < c; q++)
                    k += (i >> p & 1 ? 1 : -1) * (j >> q & 1 ? 1 : -1) * H[p][q];
            assert(abs(k) == P[i][j]);
        }
#endif
        // Every choice consumes at most the available quota of a bucket.
        // Unassigned rows can always use the remaining slots
        // and cannot lower the sum, since entries are nonnegative.
        int j = 0;
        while (j < cols && (P[i][j] != best || penalty[j]))
            ++j;
        assert(j < cols && remaining[j] > 0);
        if (!--remaining[j])
            penalty[j] = 10000;
        greedy += P[i][j];
        assert(greedy >= 0 && greedy <= rows * choose(n));
        if (greedy > target) {
            ++easy;
            return true;
        }
    }
    ++hard;
    for (int j = 0; j < cols; j++)
        assert(!remaining[j]);
    return quota(P, rows, cols) > target;
}
} // namespace profiles

int threshold = 7;
bool gridMode = false;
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
// With both sides small we use the full paired-list test instead.
// Larger blocks go first to the ordinary splitting routine.
bool check(Form &p, Form &q, const Matrix &v) {
    const int k = p.sizes[largest(p)];
    if (k > 9 || (k == 9 && q.m > 6) || (k == 8 && q.m > 7))
        return true;
    profiles::queries++;
    try {
        return profiles::feasible(p, q, v, true);
    } catch (const profiles::Full &) {
        profiles::skips++;
        return true;
    }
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
// Memoize complete pairs of frontier shapes and cell counts. A match
// is exact, after reordering children at some upper vertices. No sorting
// of unrelated leaves. Collisions only discard an old cache entry.
namespace samecase {
struct Entry {
    Mask shape;
    Vec rows;
    bool operator==(const Entry &) const = default;
};
constexpr size_t capacity = 1 << 20;
vector<Entry> bank(capacity);
long long found = 0, tried = 0;

// Reorder the leaves by child interchanges only. The preorder code
// has a one at each internal vertex and a zero at each leaf. A leading
// sentinel one records the length. perm gives old indices in new order.
Mask order(const Form &t, const Vec &colors, List &perm) {
    Mask code[B]{};
    for (int j = 0; j < t.m; j++)
        perm[j] = j;
    for (auto [x, y] : t.split) {
        int a = __builtin_ctz(x), b = __builtin_ctz(y);
        int p = __builtin_popcount(x), q = __builtin_popcount(y);
        assert(a + p == b && b + q <= t.m);
        Mask u = code[a], v = code[b];
        bool flip = p > q || (p == q && u > v);
        if (p == q && u == v) {
            for (int j = 0; j < p; j++) {
                auto left = colors[perm[a + j]], right = colors[perm[b + j]];
                if (left != right) {
                    flip = left > right;
                    break;
                }
            }
        }
        if (flip) {
            rotate(perm.begin() + a, perm.begin() + b, perm.begin() + b + q);
            swap(u, v);
            swap(p, q);
        }
        code[a] = (Mask(1) << (2 * (p + q) - 2)) | (u << (2 * q - 1)) | v;
    }
    return (Mask(1) << (2 * t.m - 1)) | code[0];
}
Vec remap(const Vec &v, int nr, int nc, const List &perm) {
    Vec u{};
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < nc; j++)
            u[i] |= one(j) * cell(v[i], perm[j]);
    return u;
}
bool covered(const Form &a, const Form &b, const Matrix &m) {
    if (a.m + b.m < 7)
        return false;
    ++tried;
    List I{}, J{};
    order(b, m.cols, J);
    auto u = remap(m.rows, a.m, b.m, J);
    Mask x = order(a, u, I);
    auto v = remap(m.cols, b.m, a.m, I);
    Mask y = order(b, v, J);
    u = remap(m.rows, a.m, b.m, J);
    x = order(a, u, I);
    Entry now{(x << 20) | y, {}};
    Mask h = now.shape;
    for (int j = 0; j < a.m; j++) {
        now.rows[j] = u[I[j]];
        h = (h ^ now.rows[j]) * 0x9e3779b97f4a7c15ULL;
    }
    auto &saved = bank[h >> 44];
    // The sum of the two frontier sizes increases strictly on
    // descent. An earlier equal entry therefore cannot be an ancestor.
    if (saved == now) {
        ++found;
        return true;
    }
    saved = now;
    return false;
}
} // namespace samecase

long long reportat = 10000;

// If every label belongs to an exposed block of the desired size,
// these blocks form a partition at a possibly earlier cut.
vector<unsigned> same(const Form &a, int target) {
    vector<unsigned> parts;
    for (int j = 0; j < a.m; j++)
        if (a.sizes[j] == target)
            parts.push_back(1u << j);
    for (auto [x, y] : a.split)
        if (sum(a.all, x | y) == target)
            parts.push_back(x | y);
    unsigned mask = 0;
    for (auto c : parts) {
        assert(!(mask & c));
        mask |= c;
    }
    if (mask != (1u << a.m) - 1)
        return {};
    assert(parts.size() * target == 36);
    return parts;
}
bool isgrid(const Form &a, const Form &b, const Matrix &m, int rows) {
    int cols = 36 / rows;
    if (a.m < rows || b.m < cols)
        return false;
    auto A = same(a, cols);
    if (A.empty())
        return false;
    auto U = same(b, rows);
    if (U.empty())
        return false;
    for (unsigned r : A) {
        Mask v = 0;
        while (r) {
            v += m.rows[__builtin_ctz(r)];
            r &= r - 1;
        }
        for (unsigned c : U)
            if (sum(v, c) != 1)
                return false;
    }
    return true;
}
long long groups[10]{};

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
    // Exchange the trees so the smaller of the two short root children is first.
#ifndef BOTH_ORDERS
    if (a.m == 2 && b.m == 2 && a.sizes[0] > b.sizes[0])
        return;
#endif
#ifndef NO_CACHE
    if (samecase::covered(a, b, m))
        return;
#endif
    Totals A0, U0;
    if (!valid(a, b, m, A0, U0))
        return;
    survived++;
    if (gridMode && a.m + b.m >= 12) {
        for (int r : {6, 4, 9})
            if (isgrid(a, b, m, r)) {
                ++groups[r];
                return;
            }
    }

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
    // An early test may view the table in either orientation. The
    // other frontier can still contain large blocks.
    if (totalSize > threshold) {
        if (!check(a, b, m) || !check(b, a, Matrix{m.cols, m.rows}))
            return;
    }
    if (totalSize <= threshold) {
        // Start with the longer frontier. On a work limit the opposite
        // direction can still exclude. Two limits retain the table.
        bool rev = b.m > a.m;
        for (int r = 0; r < 2; r++) {
            try {
                bool ok = rev ? profiles::feasible(b, a, Matrix{m.cols, m.rows})
                              : profiles::feasible(a, b, m);
                if (!ok)
                    return;
                break;
            } catch (const profiles::Full &) {
                profiles::skips++;
                rev = !rev;
            }
        }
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
    if (i >= 0 && (left ? a.m : b.m) == B && (left ? b.m : a.m) < B) {
        left = !left;
        i = left ? j0 : j1;
        totalSize = left ? a.sizes[i] : b.sizes[i];
        if (totalSize < 2)
            i = -1;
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
        cerr << "Expected n and a score cutoff. The optional third argument is grids." << endl;
        return 2;
    }
    n = stoi(argv[1]);
    cut = stoi(argv[2]);
    if (argc == 4) {
        assert(string(argv[3]) == "grids" && n == 36 && cut == 68);
        gridMode = true;
    }

    assert(n >= 3 && n <= 44 && threshold >= 2 && threshold <= 7 && cut >= 0 && cut <= 96);
    assert((choose(n) - cut) % 2 == 0);
    setup();
    Matrix m;
    m.rows[0] = m.cols[0] = n;
    expand(label(n), label(n), m, false);
    cout << "repeats " << samecase::found << " of " << samecase::tried << endl;
    report();
    profiles::report();
    cout << "signatures " << cache.size() << " primary " << primary << " finals "
         << endshapes.size() << endl;
    for (auto &[x, y] : endshapes)
        cout << "group " << x << " " << y << endl;
    cout << "greedy " << profiles::easy << " exact " << profiles::hard << endl;
    if (gridMode)
        cout << "grids 4x9 6x6 9x4 " << groups[4] << " " << groups[6] << " " << groups[9]
             << endl;
    if (hits)
        return 1;
    if (gridMode) {
        cout << "n=36 cutoff=68 exceptions=0 outside the listed grids" << endl;
        return 0;
    }
    cout << "n=" << n << " cutoff=" << cut << " exceptions=" << hits
         << " upper=" << (choose(n) - cut - 2) / 2 << endl;
}
```
