# Exact crossing maxima at 37, 38 and 42 leaves and all maximizers at 33

For the [tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), write $\gamma(n)$ for the maximum, over pairs of rooted binary trees and perfect matchings on $n$ leaves, of the **minimum** number of crossings over all layouts.

I obtain the following unrestricted maxima.
$$
\boxed{\gamma(37)=292,\qquad \gamma(38)=311,\qquad \gamma(42)=388}.
$$

State counts here and in the controls count calls to `valid` (the final `states` line). The progress counter `visited` also includes returns before that test, for example from a cached equivalence or a complete grid.

The upper bounds use no restriction on the trees, the matching or the existence of any clade partition. A test on an early partition can limit **which further splits** can occur in a hypothetical counterexample. This lets one use a mixture of layout inequalities even when its average bound alone misses the desired score. Sections 1–4 prove the tests and give a finite exhaustion. Section 7 specifies the runs and their dependencies.

There are two further results at 33 leaves.

* **Classification.** Up to relabeling, child swaps and exchange of sides, exactly **100,590,336** tanglegrams attain 230. Every one has trivial automorphism group and no common nontrivial proper clade. Section 5 gives fourteen templates that recover every optimum without overlaps.
* **Random layouts.** For every 33-leaf optimum and every 36-leaf optimum, the absolute deviations from the respective means both range from 0 to 34. The ratio of the two probability masses increases strictly over these 35 values. In particular, hitting the minimum is between **5 and 188.5 times** as likely on the 33-leaf optimum, with both endpoints attained. Section 6 derives this comparison, which remains valid under arbitrary mixing within either set.

### What comes from earlier work

I use the explicit matched pairs in [#5803](https://github.com/sturdy4days/left-to-solve-biology/tree/0969936078bfbc17d5bde7f407f1a72b2116f044/evidence/tanglegram-maximum-crossing-number/sturdy4days-18) as lower bounds. At 42 I also use its upper bound on the **complete** six-by-seven grids. A bound on six-by-seven grids alone need not give the unrestricted answer. At 40 their best value is 347, while the unrestricted maximum is 352 by [#5689](https://github.com/sturdy4days/left-to-solve-biology/tree/c96c384de50a84c4491c3eed62c7f916df74f441/evidence/tanglegram-maximum-crossing-number/sturdy4days-16). Desk #5855 clarifies this distinction.

Dotneet reports a separate count of optimal grafts on complete 42-leaf grids in desk #6535, and is investigating the complement. The computations here were made independently. The cutoff at 42 in this note excludes a minimum of 389 or more for **every** pair outside those grids. A classification of all 42-leaf optima would also have to handle 388 outside the grids, for which this cutoff gives no conclusion.

The value 230 at 33 is from [#5612](https://github.com/sturdy4days/left-to-solve-biology/tree/b7bdcf0d5f15b57fd81769d23733e8b154199a00/evidence/tanglegram-maximum-crossing-number/sturdy4days-15). The present enumeration also recovers it, since it includes all scores at least as good and every accepted completion has the claimed minimum. Only the comparison across sizes in Section 6 uses the [36-leaf classification #5735](https://github.com/sturdy4days/left-to-solve-biology/blob/e6694bd051b18c4585b0b550c3a95f02dda72df6/notes/tanglegram-maximum-crossing-number/sturdy4days-17.md).

## 1. Partial trees and local costs

Identify leaves with the labels on their matching edges. At a vertex with child sets $A,B$ of the first tree and a vertex with child sets $C,D$ of the second, form
$$
 H_{ij}=|A\cap C|\,|B\cap D|-|A\cap D|\,|B\cap C|.
$$
Every unordered pair contributes once, at its two lowest common ancestors. Each swap of children negates the corresponding row or column. With $N=\binom n2$, put
$$
 G=\max_{\xi,\eta}\xi^\mathsf T H\eta,\qquad
 \operatorname{crt}=(N-G)/2.
$$
The signs are independent choices. Every such sum has the parity of $N$. To show an upper bound $b$ on the maximum of $\operatorname{crt}$, it suffices to exclude all completions with $G\le s=N-2b-2$. To **retain** equality cases for a known maximum $b$, use $s=N-2b$.

Stop both trees at frontiers of clades $T_i$ and $U_j$. The known data are the two trees with these clades treated as tips, and
$M_{ij}=|T_i\cap U_j|$. Its row and column sums are the tip sizes. The internal vertices above the tips are the upper vertices. Put them first in $H$, giving
$$
 H=\begin{pmatrix}H_{00}&H_{01}\\H_{10}&H_{11}\end{pmatrix}.
$$
The two upper trees and $M$ determine $H_{00}$ by rectangle sums. For a possible completion and signs $x,y$ at the upper vertices define
$$
 P(x,y)=|x^\mathsf T H_{00}y|,\quad
 X(y)=\|H_{10}y\|_1,\quad Y(x)=\|H_{01}^\mathsf T x\|_1.
$$
These functions are unchanged by a whole-word negation. Lists use one word per pair of global negatives, including just one possibility for a tree with no upper vertices.

Write $p_T=\sum_i\lfloor|T_i|/2\rfloor$ and similarly for $p_U$. The number of splits in a clade of size $m$ with both children odd is $\lfloor m/2\rfloor$, by telescoping the floors from parent to children. Such a split gives an odd full row or column sum for every choice of signs. For fixed $y$ first optimize all row signs, then all remaining column signs. This proves
$$
 G\ge \|H_{00}y\|_1+X(y)+p_U.                                      \tag{1}
$$
Use also the transpose. Put $J=\sum_{ij}\lfloor M_{ij}/2\rfloor$. In fact $X(y)\ge p_T-J$. A split with odd child sizes can lose its unit of parity in the restriction to upper columns only if both children meet some common column block in odd counts. Within each cell there are exactly $\lfloor M_{ij}/2\rfloor$ such splits, by the same telescoping argument restricted to that cell. Thus $G\ge\max P+p_T+p_U-J$.

Two more bounds exploit both trees at once. The terms giving $\max X$ and $\max Y$ use disjoint signs. Negating all signs of the first of these two terms preserves both terms and negates the rest. Hence
$$
 G\ge \max X+\max Y.                                                \tag{2}
$$
For one split inside a row block let $a,b$ be the vectors of label counts in the two children, colored by the column blocks. Its upper coefficients are the determinants $h_v=a(C_v)b(D_v)-a(D_v)b(C_v)$ at upper splits $C_v,D_v$, using sums over the indicated colors. Set
$$
 k=|a|\,|b|,\qquad d=\sum_j a_j b_j,
$$
with $|a|=\sum_j a_j$. The lower columns contribute a bias of absolute value at most $d$, with parity $d$. Even with their signs fixed, optimizing this row therefore gives at least $\max(|h\cdot y|-d,k\bmod 2)$. Sum over hidden rows to obtain $X_d(y)$, and define $Y_d(x)$ by exchange. Choosing the upper sign of one whole word to give $+P$, optimizing the hidden rows and then the hidden columns, or reversing this order, proves
$$
 G\ge P(x,y)+\max\{X(y)+Y_d(x),\,X_d(y)+Y(x)\}.                      \tag{3}
$$
When every entry of $M$ is at most one, $H_{11}=0$. In that case $X=X_d$, $Y=Y_d$, and the maximum of the right side over $x,y$ is **exact**.

### Uniform prices

A bar denotes the uniform average over signs. For any coupling of $x,y$ with uniform marginals and mean $g$ of $P$ or any lower bound on that mean,
$$
 G\ge g+\max\{\bar X+\overline{Y_d},\ \overline{X_d}+\bar Y\}.         \tag{4}
$$
A quick choice of $g$ is the weight of a partial matching of rows and columns of $H_{00}$ with absolute entry weights. Give matched coordinates equal or opposite fair signs according to that entry's sign. Take independent signs elsewhere and between matched pairs. The expected signed sum is the matching weight, so the absolute mean is at least that. The subset calculation permits a row to be skipped.

A stronger choice pairs the sign lists. Every word on the longer side gets one partner. Each shorter-side word must receive an equal quota. The lengths are powers of two. We may first omit zero rows and columns and quotient each word by global reversal. Restore independent fair signs on omitted coordinates and independent whole-word signs to get uniform marginals. The zero matrix needs no pairing. A greedy partial assignment always extends, so its total divided by the **full** length gives a valid early test. Otherwise `quota` makes the assignment with costs $-P$, checking quotas and, for more than one bucket, dual inequalities. Only feasibility and the actual sum of assigned entries are needed here. A coupling cannot exceed either mean from maximizing $P$ in one argument. If even that cannot help, the preliminary calculation may keep a cheaper bound or zero.

For each count vector $v$ inside a row block, enumerate every unordered split $a+b=v$ into two nonzero nonnegative vectors, **including equal halves**. A singleton has zero cost. At a split add the local cost to the minimum costs of its children, then minimize over splits. Run this recurrence separately for
$\bar X$, $\overline{X_d}$ and their sum, using the local means of $|h\cdot y|$, $\max(|h\cdot y|-d,k\bmod 2)$ and their sum. Sum over row blocks. Denote these three lower bounds by $l_X,l_{X_d},j_X$, and define $l_Y,l_{Y_d},j_Y$ similarly. The third bound requires both local costs on the **same** tree. Thus (4) also gives $G\ge g+(j_X+j_Y)/2$. Linearity of expectation justifies summing the prices even though different rows use the same signs.

Put $K_T=\sum_i\binom{|T_i|}{2}$ and $R=\sum_{ij}\binom{M_{ij}}2$. The parity of every $X(y)$ is $K_T-R$ since exactly that many pairs contribute to $H_{10}$. The parity of $X_d(y)$ is $K_T$ by the split formula. We round $l_X$ up to an integer with the first parity to bound $\max X$ in (2), and use the analogous rules on the other side.

### A fourth price using all signs

For **any** first-tree split, even an exposed one, the expected absolute row sum over all column signs is at least
$$
 \mathbb E\left|h\cdot y+\sum_{\ell=1}^q\epsilon_\ell\right|,
 \qquad q=\sum_j(a_j+b_j-\gcd(a_j,b_j)),                            \tag{5}
$$
where $\gcd(0,0)=0$ and all the extra signs are independent and fair. To see this in one opposite block, assign each subtree its two counts from the given split. At a merge, the gcd of the sum plus the absolute determinant is at least the sum of the two gcds. For parallel vectors this follows by writing the vectors as multiples of a common primitive vector, including zero. Otherwise the determinant magnitude is at least the product of two positive gcds and the output gcd is at least one. Telescope from the leaves. Thus the sum of absolute coefficients in the block is at least the corresponding summand in $q$. Replacing a fair signed coefficient of magnitude $c$ by $c$ independent unit signs can only decrease the absolute moment. Conditional on all other terms, use convex interpolation between the endpoints $-c,c$. Deleting excess independent signs can only decrease it again by Jensen's inequality.

Sum (5) over the exposed rows and add the minimum costs for the same objective on all hidden row blocks. This bounds $G$ from below, since for every fixed column word the rows can all be optimized. Repeat in the other direction. For a hidden block larger than twenty the scalar recurrence takes zero for the first three prices and a size-only lower bound for (5). This last bound treats the opposite side as one block and minimizes recursively over all two-child sizes, adding the moment of $m-\gcd(k,m-k)$ unit signs for a split into $k,m-k$ at size $m$.

## 2. Checking whole lists at once

This step uses the list method from #5689. For a small row block enumerate the lists of contributions to $(X,X_d)$ over **all** column sign words. Use the same count-vector recursion, adding the split's own lists to one pair of lists from each child. It includes every possible coloring of every binary tree by the column blocks. Merge duplicates. We can delete any pair dominated coordinate by coordinate in both lists by a smaller retained pair. Every real completion still has a representative with no larger costs in either list. Such a replacement only relaxes the upper limits and increases the allowances computed for the other side. The scalar bounds apply to the true completion. This deletion has no effect on which tree splits can be exposed later.

Sum the lists across blocks. If $m_Y$ is the parity-rounded lower bound on $\max Y$, necessary bounds from (1)–(4) are
$$
\begin{aligned}
 X(y)&\le\min(s-m_Y,\ s-p_U-\max_x P(x,y),\
             s-\mathbb E_x P(x,y)-l_{Y_d}),\\
 X_d(y)&\le s-\mathbb E_x P(x,y)-l_Y,\\
 \bar X&\le s-g-l_{Y_d},\qquad
 \overline{X_d}\le s-g-l_Y .
\end{aligned}
$$
For partial sums, include the separate minima of each remaining block in every test. A preliminary pass can eliminate individual choices this way and recompute all minima. These filters can be weaker than the true conditions without losing any exception.

For **one** surviving pair $(X,X_d)$ calculate the following allowances at every $x$.
$$
\begin{aligned}
 u(x)&=\min(s-\max_y X(y),\ \min_y(s-P(x,y)-X_d(y))),\\
 v(x)&=\min_y(s-P(x,y)-X(y)).
\end{aligned}                                                       \tag{6}
$$
By (2) and (3) one needs $Y(x)\le u(x)$ and $Y_d(x)\le v(x)$. Round the allowances **down** to the respective parities $K_U-R$ and $K_U$. Necessarily $u\ge0$, $v\ge p_U$, $\bar u\ge l_Y$, $\bar v\ge l_{Y_d}$ and $\bar u+\bar v\ge j_Y$. For identical rows or columns of $P$ induced by the restriction to active sign coordinates up to reversal, it suffices to take the largest corresponding list values when computing (6). The compressed classes have equal sizes. The full coordinates are retained for other tests.

The one-sided version asks for a single pair meeting these necessary conditions. The other side can still have large blocks. In the two-sided version, take the coordinatewise and mean maxima of all surviving allowances as preliminary filters on pairs $(Y,Y_d)$. Finally require one such pair to meet **all** the allowances of one and the same pair $(u,v)$. The code numbers the second-side pairs, uses prefix unions of bit sets to implement each inclusive upper limit, and intersects over all limits. Reaching a time or space allowance on a list is never evidence of impossibility.

## 3. Nonuniform mixtures and conditional biases

The costly cases have many pairs surviving simple tests separately. A mixture can force the same hidden subtrees to meet several tests at once. Fix any nonnegative integer weights on the following inequalities, parameterized by $x,y$.
$$
 G\ge X(y)+Y(x),\quad
 G\ge P+X_d(y)+Y(x),\quad
 G\ge P+X(y)+Y_d(x).
$$
Each follows from (2) or (3). The weights need no prescribed marginals. Let $W$ be their sum. The sum of the right sides has a known constant $C_0$ from upper terms, plus two costs, each additive over splits on a single side. Minimize each cost by the count-vector recurrence to get $L_T,L_U$. The rejection test is the strict integer comparison
$$
 C_0+L_T+L_U>sW.                                                    \tag{7}
$$

There is a stronger conditional version. For a fixed $x$, choose the hidden column signs to realize $Y(x)$ and keep those signs for **every** trial with this $x$. In such a trial use the upper columns $\sigma y$, where $\sigma$ may be either sign. Every hidden row now has one fixed bias $b_x$ from the hidden columns. Consequently
$$
 G\ge \sigma x^\mathsf T H_{00}y+Y(x)+
        \sum_{\text{hidden rows}}|\sigma h\cdot y+b_x|.
$$
Here $b_x$ depends also on the row. Its possible values lie in $-d,-d+2,\ldots,d$. For each split and fixed $x$ minimize the weighted sum of these absolute values over **one common** bias in this set. This relaxation permits different rows to choose independently. It is a lower bound because their true biases are among the choices. The sum is convex in the bias, so one may scan from the least to the greatest of the clamped target values, rounding the endpoints outwards to the allowed lattice and stopping when the objective ceases to decrease. Negating $h$ throughout amounts to negating the bias. This explains the sharing of split costs up to sign. The transpose uses fixed $y$. These two kinds of trials may be mixed with each other and (2), retaining (7) with the corresponding signed $C_0$. All these trials bound the same maximum $G$, even when the layouts chosen in different trials are incompatible.

The `median` routines use a floating-point linear program to suggest weights. A proposed coordinate must pass a finite range check before conversion, is rounded at scale $2^{18}$ and made nonnegative. The total must be in $[1,2^{19}]$ for (7). All local prices, minimizations and the comparison in (7) are then recomputed in integers. A separate `duel` routine accumulates ordinary trials, selecting a violated or costly inequality against the accumulated minimizing responses, with weight $t$ at step $t=1,\ldots,256$ at most. It checks the selected upper score directly. In a zero-one table it uses the exact single-list identity after (3). The sign of a numerical solver result, the optimality of a proposed mixture and the convergence of either search play no part in an exclusion.

### Carrying necessary split restrictions down the search

After a mixture fails (7), the slack $S=sW-C_0-L_T-L_U$ can still restrict later splits. For either side let $F(v)$ be the computed minimum at count vector $v$. A split $v=a+b$ with local fee $c$ has nonnegative excess
$$
 e(v,a)=c+F(a)+F(b)-F(v).
$$
In any tree these excesses telescope to its cost less its minimum. Thus in a completion satisfying $G\le s$ the sum over **both** forests is at most $S$. Every path from a block to a particular split, including that split, must cost at most $S$ in excesses. Compute the cheapest possible prefix from any block, processing parents before children. Delete a split if even the cheapest path through it is too costly. Unreachable vertices may also be dropped. The minimum recurrence works again on what remains. If no tree is left at a required block, the table is excluded.

A later table is a refinement of each ancestor on its search path. Its proposed split can be read at an ancestor by undoing each intervening split of an **opposite** block, adding the two color counts of the split block. It must be among the retained splits there, up to interchange of children. This applies also inside a later minimum recurrence. A rule stores a union over all possible starting blocks, so two equal count vectors do not have to be distinguished. When a deferred ancestor test first supplies or strengthens a rule, recheck the already chosen path. If a previously chosen split is excluded, skip exactly that branch. If an ancestor is entirely excluded, stop its remaining search. Deeper rules cannot be used to exclude choices at an earlier depth. These statements give an induction on the order of all deletions. Each deletion preserves every feasible completion that has survived the earlier necessary tests.

## 4. Enumeration and numerical bounds

Begin at the one-cell table $(n)$. As long as some block exceeds seven, expose a largest block. A row split replaces the row by its two count subvectors, updates the columns and inserts a binary split in its upper tree. The column case is symmetric. Use all unordered splits, putting the smaller child first, with a fixed count-vector convention for ties. Both child subtrees remain free even if their count vectors agree.

Before constructing a child, one can test the proposed split at the **old** frontier. The opposite upper tree is unchanged. Replace the old price for the chosen block by the split's cost and the two child prices. Use (1), (2), (4), their joint mean condition and (5) with the original opposite bounds. For (2), round the allowed maximum down to the parity of the original hidden mass. Each such test is necessary since it simply restricts the possible hidden completions by fixing a split. This avoids charging an exposed split twice.

The first two splits expose both roots. By exchanging sides, retain the order in which the smaller root child on the first side has size at most the smaller root child on the other. Ties are retained. An additional cache uses only sibling swaps in the upper trees with corresponding row and column moves. The preorder codes with a leading one and one bit per vertex determine the shapes. The **whole** reordered table is compared, so a hash collision only evicts an entry. Margins recover all sizes. On descent the total number of blocks strictly increases. An equal entry cannot be a current ancestor, and an earlier equivalent state has already been handled, possibly by a test on its own ancestor. Any feasible completion here would transfer to that earlier state. This also preserves coverage up to isomorphism for counting, since we use the **set** of terminal templates.

If the list tests do not exclude and both sides are small, prefer to refine a row or column containing a repeated cell. Each frontier allows ten blocks. When one side is full, a nonsingleton block on the other side can be used. The split priority, deferred test thresholds and list work limits only control which valid argument to try. If none succeeds and the table cannot be split further by these rules, the program prints an `M` line and exits unsuccessfully after the traversal. In particular a resource limit never turns a surviving table into an exclusion. For `42 83 grid42` alone the program also stops at a table consisting entirely of ones with 42 entries. With at most ten blocks per side the dimensions are $6\times7$ or its transpose. Each completion then has the clade partition covered in #5803.

To see completeness, follow any hypothetical exception. At each step its two true child vectors are among the choices, up to the as yet unexposed swap. All tests above are necessary, so the exception has a continuation or is represented by an earlier equivalent state. The only remaining possibilities are a printed table or one of the separately treated grids. A proof by exhaustion requires a completed traversal and an argument for **every** such possibility.

### Arithmetic checks

* Each count vector uses up to ten base-64 digits of total at most 44 in a 64-bit unsigned word. Disjoint sums and subvector differences cannot carry across digits. The subvector loop descends in this encoding, decreasing the lowest nonzero digit and restoring each lower digit to its individual maximum. The midpoint is included when all digits are even. The code checks the number of unordered nontrivial splits against $\lfloor(\prod_j(v_j+1)-1)/2\rfloor$. The product is at most $(1+44/10)^{10}<6^{10}$.
* Each upper sign list has at most 256 representatives. For the shifted absolute mean in (5) the recursion averages the two shifts by $\pm1$, with even reflection at zero. For a split on $m$ labels meeting $k$ colors, at most $k-1$ upper coefficients are nonzero and $q\le m-k$. Hence scaling by $2^{44}$ makes the prices exact, including after averaging over upper signs. A single split compares at most $484$ pairs. The shift plus the count of extra signs is below 544. Even $256\cdot544\cdot2^{44}<2^{62}$. The full pair count is at most 946. The quota assignment uses 64-bit potentials and checks displacement magnitudes against 100,000, far above all absolute scores.
* The ordinary profile lists come from blocks of size at most nine, giving at most $4n\le176$ within-block pairs per side. This bounds both byte coordinates. Subtraction of lower bounds follows a fit check. The bit-set test has at most two million indexed profiles, 256 positions, two lists and 97 possible limits per position. Indices into at most $2\cdot256\cdot97\cdot31250$ words fit a signed 32-bit integer.
* For (7) the largest allowed block has 18 leaves. A single split compares at most 81 pairs, so its signed upper price fits a signed byte. Each weighted forest costs at most $946\cdot2^{19}$, since each local fee before weighting is at most its pair count. Even adding three such bounds fits a signed 32-bit integer. Slack is checked before trimming. The constant and final mixture comparisons use 64-bit arithmetic where needed. The ordinary 256-step integer search has total weight at most 32,896. Its partial sums are also in range.

## 5. Rigidity and the 33-leaf count

A **template** gives the two upper trees with their tip sizes and the intersection table. Here all its entries are zero or one. Place one label at each occupied cell. A **graft** is an unordered rooted binary tree on the labels of one row or column. Isomorphism permits simultaneous relabeling, child swaps and, unless stated otherwise, exchange of the two whole trees.

For 33 leaves, $N=528$ and the score at 230 crossings is 68. Run the enumeration at **68** with no early stop at grids. In the root order used by default, all surviving tables reduce under sibling swaps to the following fourteen. For a compact description, digits in a tree denote tip sizes and `(ab)` joins children. Strings in a table give individual rows. All displayed orders are for specifying the labels only.

**Family A, twelve templates.** The first top is `((((36)6)(36))(36))` and the second is one of
`((((34)4)(47))(47))` and `(((34)4)((47)(47)))`.
Use three row pairs with the single row `0111111` inserted between pairs one and two. Two pairs equal
`(0010101,1101111)`. Replace the remaining pair, in any of the three positions, by either `(0100101,1011111)` or `(1000101,0111111)`.

**Family B, two templates.** Choose the first top from
`((((33)5)(56))(56))` and `(((33)5)((56)(56)))`.
The second is `(((36)(66))(66))`. Use the rows

~~~text
010101
011010
101111
011111
111111
011111
111111
~~~

### Why a template is intrinsic

The two unordered pairs of sizes at the root splits are $\{9,24\},\{11,22\}$ for A and $\{11,22\},\{12,21\}$ for B. They distinguish both the families and the sides. Cut each full tree at the maximal clades of size **at most seven**. The code checks the following properties directly on every template.

* For A the cut gives seven rows and six columns. Every entry exceeding one lies in the same column. Split this column clade at its root.
* For B the cut gives six rows and six columns. Every entry exceeding one lies in the same row. Split this row clade at its root.

In each case there is at least one such entry. The indicated operation recovers the displayed frontier, since every graft has at most seven leaves. Thus isomorphisms of completions send these templates to each other. To compare templates, sort the weighted subtrees recursively, keeping both permutations of tied children. Take the lexicographically least table in these orders. This gives exactly the equivalence relation by tree isomorphisms. The fourteen canonical forms are distinct.

In a traversal with the opposite root order, B can instead appear with the **column** of the repeated cell split. This gives a second description of B with tops `(((56)(56))(56))` and `((((33)3)(66))(66))`. Write $a=$ `(0011111,1101111)` and $b=$ `(0101111,1011111)`. The three pairs are $a,b,b$ or $b,b,a$. Again the cut at seven followed by splitting the distinguished column recovers that representation. The control uses each orientation as its own enumeration. The two resulting B counts agree in **every coefficient and its class multiplicity**, and we count B once.

Every listed incidence graph is connected. Each column meets a row and all rows intersect a common largest row in at least one column. Also each row and column has at least three labels. Hence no optimal pair has a common proper clade of size greater than one. A clade inside a single row with two labels would have to span different column blocks on the other side. It would then contain an entire column, impossible inside that row. The transposed argument also holds. Any remaining common clade would be a nonempty union of entire rows and of entire columns, which would disconnect the incidence graph if proper.

### Counting grafts without an orbit ambiguity

For a template compute $P(x,y)$ directly from the orders of the tips by summing comparison signs on label pairs in distinct rows and distinct columns. With zero-one entries the identity after (3) shows that for a fixed pair of forests the condition is exactly
$$
 X(y)+P(x,y)+Y(x)\le68\quad\hbox{for every }x,y.                      \tag{8}
$$
The count uses a separate Python calculation. It enumerates every unordered rooted tree on the distinct labels in each block by putting the least label in the first child. At size $k$ it checks the count $(2k-3)!!$. For a row the labels can be named by column indices. Each split contributes the magnitude of the signed pair sum in a given column order, obtained by direct comparison of positions. Sum these magnitudes to form the row's list. Column lists use row indices in the same way.

Let $\mathcal G$ be the group of pairs of top automorphisms preserving the table. Since each occupied cell has a single label, the action on the two forests specifies the entire isomorphism. For an element $(\pi,\rho)$ consider each cycle of rows under $\pi$. Choose the tree in its first row. The rest are forced by relabeling columns by $\rho$. After the last relabeling require return to the same unordered tree, checked by its set of child-set bipartitions. Add the list contributions over the cycle. Treat cycles of columns with the roles exchanged. This counts all and only the fixed forests. Check (8) on the two sides together.

Here are the filters used to make the count small. For each independent part, i.e. one cycle, retain every distinct list with its multiplicity. Sum the coordinatewise minima over the parts and separately sum the least **total** list entries of each part. Write $u_Y$ for the resulting lower list and $t_Y$ for the lower sum on the column side, and similarly for $X$. Let $p,q$ be the numbers of $x,y$ words. Pair their lists with repetition to length $h=\max(p,q)$, checking the chosen permutation, and let $w$ be the sum of paired upper scores. Averaging (8) gives
$$
 (h/q)\sum_y X(y)+(h/p)\sum_x Y(x)\le68h-w .
$$
Even replacing the second sum by $t_Y$ this limits the total excess over $t_X$. Also
$$
 X(y)\le 68-\max\left(\max_x(P(x,y)+u_Y(x)),
                \left\lceil\frac{\sum_xP(x,y)+t_Y}{p}\right\rceil\right).
$$
Combine parts subject to these caps, including the remaining parts' separate minima. For each resulting $X$ the **exact** upper list allowed for $Y$ is
$v(x)=68-\max_y(P(x,y)+X(y))$. Discard $v$ if it falls below $u_Y$ or its sum is below $t_Y$. Generate $Y$ using the largest coordinate and total limits across the retained $v$ and check each $Y$ against every actual $v$. Each match contributes the product of the forest multiplicities. The code checks that each accepted pair has maximum exactly 68.

Every nonidentity element fixes **zero** successful pairs of forests. For example the two B templates in the default orientation have group orders 2 and 4. Each has 19,160,064 successes with positions fixed, giving 9,580,032 and 4,790,016 classes. In the alternate description the orders are 4 and 8 and each has 38,320,128 successes. In A the group orders are 1 or 2. Summing the identity counts divided by the respective group orders gives

| Root split types | Templates | Classes |
|---|---:|---:|
| A | 12 | 86,220,288 |
| B | 2 | 14,370,048 |
| Total | 14 | **100,590,336** |

In particular **every optimal pair has trivial automorphism group**. With sides distinguished there are 201,180,672 classes since the two root splits differ. If two unordered rooted binary trees on the same 33 distinct labels are drawn independently and uniformly, with like labels matched, the probability of reaching this maximum is exactly
$$
 \frac{201{,}180{,}672\cdot33!}{(63!!)^2}
 \ \simeq\ 1.386\cdot10^{-43}.
$$
Each distinguished-side class has $33!$ labelings, and each single tree has $63!!$ possibilities by the usual insertion of a new leaf on an edge or above the root.

## 6. Random layouts at 33 and 36 leaves

Fix a tanglegram. Give the two children of each internal vertex a uniformly random order independently at all vertices. The full crossing distribution counts **ordered layout pairs**. It is symmetric by reversing one whole side. There are $2^{2n-2}$ pairs.

For a winning pair of lists in (8), enumerate their forests again with the individual split magnitudes recorded by value at every opposite upper order. For one pair of upper representatives write $k=P(x,y)$ and denote all the hidden magnitudes on both sides by $a_1,\ldots,a_d$. Conditional on the upper signs, the hidden contributions are independently signed, since $H_{11}=0$. The four combinations of upper reversals give either sign of the upper term twice, also when $k=0$. Thus, for the polynomial in $z$ counting crossings in excess of 230, add
$$
 2z^{(68-k-\sum_i a_i)/2}(1+z^k)\prod_i(1+z^{a_i}).               \tag{9}
$$
Sum over the representatives. The code checks the exponent, symmetry, total and endpoint, and groups the resulting polynomials with their class multiplicities. They are invariant under the template group, whose action is free.

The packed integers in `check33.py` have the following bounds. Nine-bit list coordinates have a reserved high bit. Each forest contributes fewer than 128 units in a position by the within-block pair count, and each cap is at most 68. Subtracting a proposed contribution after reserving the other minima stays inside the field with the high bit indicating feasibility. Individual magnitudes are at most $3\cdot4=12$. Each magnitude histogram uses thirteen five-bit counts, since there are at most 27 hidden signs per side. Polynomial multiplication at $z=2^{65}$ is exact coefficient packing, since every coefficient is nonnegative and the final total over all layouts is only $2^{64}$. There is no bound on the length of Python integers.

### The six distributions

The number of minimizing ordered layout pairs identifies the entire distribution among these maximizers. The last column is the variance of the crossing count.

| Family | Minimizing layouts | Classes | Variance |
|---|---:|---:|---:|
| B | 184,320 | 3,592,512 | 32 |
| B | 368,640 | 10,777,536 | 32.5 |
| A | 718,848 | 7,185,024 | 32.5 |
| A | 772,096 | 14,370,048 | 32.5 |
| A | 1,437,696 | 21,555,072 | 33 |
| A | 1,544,192 | 43,110,144 | 33 |

The table has three pairs of rows in which the minimizing count doubles. If $F,G$ are respectively the two polynomials in such a pair, direct comparison of every coefficient gives
$$
 G(z)(1+z)^2=2F(z)(1+z^2).
$$
The second row of each pair accounts for three times as many classes as its partner. Thus when sampling a class uniformly, the three pairs occur in the ratio $1:2:4$. Within each pair the higher-variance distribution has probability $3/4$.

### A strict likelihood ratio order

At 33 leaves every optimum has crossing counts from 230 to 298 about the mean 264. At 36 leaves the corresponding interval is 281 to 349 about 315, by [#5735](https://github.com/sturdy4days/left-to-solve-biology/blob/e6694bd051b18c4585b0b550c3a95f02dda72df6/notes/tanglegram-maximum-crossing-number/sturdy4days-17.md). Both sets have the same range of deviations. The 36-leaf count gives 43 different polynomials on 4,307,670,858 classes. Here is a comparison independent of the choice within either set.

For **any** pair of these optima, let $p_n(j)$ be the probability of absolute distance $j$ from the appropriate mean. Define $L_j=p_{33}(j)/p_{36}(j)$. Then
$$
 L_{j+1}>1.00119\,L_j\quad(0\le j<34),\qquad
 L_5<0.99,\qquad L_6>1.0026.
$$
At the endpoint the sharp range of $L_{34}$ is $[5,377/2]$. By symmetry, this is also the range of ratios of probabilities of hitting the minimum in one random layout.

For verification, write $a_j,b_j$ for the two raw counts at mean plus $j$. The factor of two for the two tails cancels, including trivially at $j=0$, so $L_j=64a_j/b_j$. All entries are positive. The `compare.py` program checks the $6\cdot43\cdot34=8772$ consecutive inequalities by rational arithmetic, with the minimum multiplier
$$
 \frac{530024230071531004982265181}{529389516924449196079681322}.
$$
It also checks that all 49 **signed** histograms are strictly log-concave on their support, and that among the six at 33 leaves, larger variance implies the same strict likelihood ratio ordering by absolute distance.

Consequently, for every $1\le j\le34$, the probability of absolute distance **at least** $j$ is greater at 33 leaves. For $j\le6$ compare the omitted central bins, and for $j\ge6$ compare the included bins. In fact the tail ratio exceeds 1.0034 everywhere. The total variation distance is the difference of the probabilities of the central eleven bins, between 0.02295 and 0.05096 for individual pairs. The strict consecutive inequalities also hold for **arbitrary mixtures** of optimizers at the two sizes. Cross-multiply, then average over independent choices from the two mixtures. In particular no uniformity assumption on the distribution of the tanglegrams themselves is needed.

## 7. Reproduction and checks

The proof uses GNU C++20 on 64-bit Linux (GCC 14.2 here) and Python 3.12 or 3.13 with assertions enabled. No floating-point sign test is a certificate. Timings and node counts are diagnostic. Different proposals for the integer weights can change them. This is a mathematical note with auxiliary calculations, including long runs outside the timed task for replaying a single witness.

**Dependencies.** Start in an empty directory. Save this raw note as `note.md`. Save [the program from #5803](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/0969936078bfbc17d5bde7f407f1a72b2116f044/evidence/tanglegram-maximum-crossing-number/sturdy4days-18/run.py) as `grids.py`. It uses NumPy 2. For Section 6's comparison save [the raw #5735 note](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/e6694bd051b18c4585b0b550c3a95f02dda72df6/notes/tanglegram-maximum-crossing-number/sturdy4days-17.md) as `at36.md`. The calculation below uses its distribution code. For the underlying coverage at 36 see also Section 1 of that note. Use LF line endings. All calculations run offline.

**Source extraction and short checks.** Read the programs first. The following commands extract them, check the source digests and perform the calculations on the stated templates without waiting for the search.

```sh
set -eu
python3 -I -B - <<'PY'
from pathlib import Path
from hashlib import sha256

def digest(data):
    return sha256(data).hexdigest()

def extract(src, fence, language, index, target, key):
    data = Path(src).read_bytes()
    body = data.split((fence+language+"\n").encode())[index]
    body = body.split(("\n"+fence+"\n").encode(),1)[0]+b"\n"
    assert digest(body) == key
    Path(target).write_bytes(body)

assert digest(Path("grids.py").read_bytes()) == "a5cc6be68c3d4bf3d8a4eca4d92a24d475faa88075f69069e7c1e3e812782bdb"
extract("at36.md", chr(96)*3, "python", 1, "catalog.py", "f74bd18b8ef8263b877f1a1be34fb29c05562ee68cdf3886a5a0bb4da9d4d4e1")
extract("note.md", "~~~", "cpp", 1, "compact.cpp", "2f440f76298392874cf6741a654effe6eac8b923ea1374924dddff5d66706d7c")
extract("note.md", "~~~", "python", 1, "check33.py", "dcf856067599d3002989ba826d6570f156f6c0883f39975234ba0bb4354dcadf")
extract("note.md", "~~~", "python", 2, "compare.py", "d7edd342ea0ac4ffab1344d519731f3d18d3def01399182e72205e0373efdc64")
PY
python3 -I -B check33.py > catalogue.log
python3 -I -B catalog.py --csv > spectrum36.csv
python3 -I -B compare.py catalogue.log spectrum36.csv > comparison.log
sha256sum -c - <<'DIGESTS'
47e0cb3f234324e1605a6240e225983b82126e3d9c2b4f65ad0df3caedc04855  catalogue.log
f37c3c8aebce6385d5e986e413164b6fd690c2ecfe2e5e92eeb89c257f55dc80  spectrum36.csv
dd8f567255ed5ddaa982df21631312ff3e20029b4cdd8e2b0dcd6a81185992b8  comparison.log
DIGESTS
cat comparison.log
python3 -I -B grids.py > grids.log
```

See `grids.log` for the witnesses, including the four-hole and full-grid cases. The single claim interval in #5803 concerns the minimum of its 39-leaf witness. Its program verifies the other witnesses and the grid upper bounds separately.

**Unrestricted coverage.** The following traversals can take hours on one core. Use completed runs only. Check the final lines for the numerical upper bounds against the table below, including the explicit grid exception at 42. The classification at 33 must instead leave the listed templates. In that run the expected exit code is **one** after the final `screened` summary, with `Unresolved tables: 14` on standard error in my run. The Python count checks the full set of canonical templates.

```sh
set -eu
g++ -std=c++20 -O3 -ffp-contract=off -Wall -Wextra -DCHECK_TABLES compact.cpp -o compact
./compact 37 80 > at37.log
tail -1 at37.log
./compact 38 79 > at38.log
tail -1 at38.log
./compact 42 83 grid42 > at42.log
tail -1 at42.log
status=0
./compact 33 68 > at33.log 2> at33.err || status=$?
test "$status" = 1
grep '^Unresolved tables: ' at33.err
python3 -I -B check33.py at33.log > covered.log
cmp covered.log catalogue.log
```

| Leaves | Cutoff $s$ | States counted | Remaining cases | Conclusion |
|---:|---:|---:|---|---|
| 33 | 68 | 14,031,794 | 14 templates | $\gamma(33)=230$ and Section 5 |
| 37 | 80 | 8,034,348 | None | $\gamma(37)=292$ |
| 38 | 79 | 12,755,898 | None | $\gamma(38)=311$ |
| 42 | 83 | 6,648,552 | 2 complete grids | $\gamma(42)=388$ |

**Control.** Remove both the ordering convention at the roots and the cache of equivalent tables. In this version, the extra descriptions in Section 5 enter the calculation explicitly. Here is an optional replay.

```sh
set -eu
g++ -std=c++20 -O3 -ffp-contract=off -DCHECK_TABLES -DBOTH_ORDERS -DNO_CACHE compact.cpp -o plain
./plain 37 80 > plain37.log
./plain 42 83 grid42 > plain42.log
status=0
./plain 33 68 > plain33.log 2> plain33.err || status=$?
test "$status" = 1
grep '^Unresolved tables: ' plain33.err
python3 -I -B check33.py at33.log plain33.log > both.log
cmp both.log catalogue.log
```

At 33 this counted 52,397,287 states. The 45 printed tables give 14 canonical templates per direction. In each direction 12 belong to family A and two to family B. The two directions give byte-identical final counts and distributions. At 37 the control counted 12,892,427 states and left no exceptions. At 42 it counted 21,675,809 states, stopping at four complete grids and leaving no other exceptions.

### Credits

The sign formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). I use the gcd estimate from t-choudhury's [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323), who also established previous finite bounds in [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) and [#309](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/309). The block argument builds on the two disjoint contributions in [my asymptotic note #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md). The colored projections and use of both directions were motivated by [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), [#310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310), [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) and [my 21- and 22-leaf note #5174](https://github.com/sturdy4days/left-to-solve-biology/blob/304869e8f3ee3048172d6a5af386eaea6a454a00/notes/tanglegram-maximum-crossing-number/sturdy4days-5.md). Related lists of scores for rectangular grids and grids with holes appear in TheBeems's #335 and [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). For graph elimination see also [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) and [#321](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/321).

[TheBeems, PR 329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329) reached 289 at 37 and 362 at 41. [lucasfreund2-cmd, PR 374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374) used split profiles and dominance, reaching 290 and 363 respectively. Credit for first reaching 363 belongs to that contribution. The 36-leaf comparison also uses my earlier #2591, #4950, #5236, #5264 and #5735, with related work by TheBeems in #233, [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and simondev-yt-bot in #390. For independent checks of individual pairs see jswiergo's desk #5672 (33), #5958 (40) and #5962 (37A through 40A of #5803). Those checks do not establish the upper bounds or counts in this note.

By sturdy4days with Codex, model `gpt-6.3-astra`. CC BY-SA 4.0.

## 8. Source

### `compact.cpp`

~~~cpp
// Upper bounds for the tanglegram crossing number.
// By sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
// Input: n and the largest score to exclude, both integers.
// The optional third argument grid42 at 42 83 tests the complement
// of the complete six by seven grids, up to interchanging the trees.
// A zero exit with the final upper bound requires exhaustive coverage.
// A remaining case is printed as an M line and prevents success.
// Floating point proposes weights only. Every rejection is checked in integers.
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
constexpr int priceLimit = 20;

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
            freeprice[j] =
                min(freeprice[j], freeprice[i] + freeprice[j - i] + shifted[simple[i][j - i]][0]);
    }
}

// Minima of X, discounted X and the all-sign lower bound (5).
// Different entries are allowed to come from different completions.
struct Weight {
    I x, d, r, joint;
    Weight operator+(const Weight &q) const { return {x + q.x, d + q.d, r + q.r, joint + q.joint}; }
    void take(Weight q) {
        x = min(x, q.x);
        d = min(d, q.d);
        r = min(r, q.r);
        joint = min(joint, q.joint);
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
        return {x * (unit / len), d * (unit / len), r / len, (x + d) * (unit / len)};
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
            return {0, 0, 0, 0};
        if (k > priceLimit)
            return {0, 0, freeprice[k], 0};
        auto [it, fresh] = memo->try_emplace(v);
        auto &r = it->second;
        if (fresh) {
            computed++;
            r = {1000 * unit, 1000 * unit, 1000 * unit, 2000 * unit};
            subsets(v, [&](Mask a, Mask b) {
                lines++;
                r.take(best(a) + best(b) + price(a, b));
            });
            assert(r.x <= unit * choose(k) && r.r <= unit * choose(k) && r.d <= unit * choose(k));
        }
        return r;
    }
};
struct Matrix {
    Vec rows{}, cols{};
};
struct Totals {
    List H[B]{};
    I x = 0, d = 0, r = 0, h = 0, joint = 0, paired = 0, exact = -1;
    int mass = 0;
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
        y.joint += e.joint;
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
bool expensive(const Form &, const Form &, const Totals &, I, I &);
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
    x.mass = A.mass - r;
    y.mass = U.mass - r;
    I lim = cut * unit - max({x.x + y.d, y.x + x.d, (x.joint + y.joint) / 2});
    if (lim < 0)
        return false;
    // When either one-sided mean is already small enough no
    // uniform coupling can beat the remaining allowance.
    if (min(x.h, y.h) > lim) {

        if (A.m + U.m < 8) {
            x.paired = (U.m <= A.m ? aligned(A, U, x) : aligned(U, A, y)) * unit;
            if (x.paired > lim)
                return false;
        } else {
            if (profiles::expensive(A, U, x, lim, x.paired))
                return false;
            x.exact = x.paired;
        }
    }
    if (!x.paired && A.m + U.m <= 12)
        x.paired = (U.m <= A.m ? aligned(A, U, x) : aligned(U, A, y)) * unit;
    if (x.paired > lim)
        return false;
    out[7]++;
    return true;
}

string label(int x) {
    return string(1, x <= 9 ? '0' + x : x >= 36 ? 'A' + x - 36 : 'a' + x - 10);
}
long long hits = 0, primary = 0, grids = 0;
bool grid42 = false;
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
    cout << "states " << total << " memo " << computed << " splits " << lines << " hits " << hits
         << " CPU " << double(clock()) / CLOCKS_PER_SEC << endl;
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
                if (!seen[j] && (slack[j] < small || (slack[j] == small && count[j] < count[b]))) {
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
        unsigned char failed = 0;
        for (int i = 0; i < Z; i++)
            failed |= (plain[i] > limit.plain[i]) | (disc[i] > limit.disc[i]);
        return failed == 0;
    }
};
// A budget is only a reason to continue the search with a finer split.
// Anything left unresolved at the end makes the program fail.
struct Full {};
struct Early {};
long long attempt = 1000000000LL;
long long queries = 0, passes = 0, skips = 0, pruned = 0, baseline = 0;
long long elements = 0, combinations = 0, filtered[6]{}, npairs = 0;
template <int Z> struct Bag {
    using P = Point<Z>;
    struct Item {
        const P *pt;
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
    struct Stored {
        vector<P> points;
        Local stats;
    };
    using Cache = map<Mask, Stored>;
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
        auto &out = it->second.points;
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
            auto &p = saved.at(s[i]).stats;
            if (p.choices.empty()) {
                p.choices.reserve(pool.size());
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
                    p.choices.push_back({&q, a, d});
                }
                sort(p.choices.begin(), p.choices.end(), [](auto &a, auto &b) { return a.a < b.a; });
                usage += p.choices.capacity() * sizeof(Item) + sizeof(Local);
            }
            lowA += p.a;
            lowD += p.d;
            floor.add(p.low);
            parts.push_back(p);
        }
    }

    // Keep one pair of lists per distinct partial sum. For a candidate
    // add the lower bounds of all blocks still missing.
    vector<P> combine(int plain, int disc, P limits) {
        if (lowA > plain || lowD > disc || !floor.fits(limits))
            return {};
        for (int pass = 0; pass < 3; pass++) {
            bool changed = false;
            for (auto &p : parts) {
                auto guard = limits;
                guard.subtract(floor);
                guard.add(p.low);
                size_t pruned = erase_if(p.choices, [&](auto &u) {
                    return u.a - p.a > plain - lowA || u.d - p.d > disc - lowD || !u.pt->fits(guard);
                });
                if (p.choices.empty())
                    return {};
                if (pruned) {
                    lowA -= p.a;
                    lowD -= p.d;
                    floor.subtract(p.low);
                    p.a = p.d = 100000;
                    p.low.plain.fill(255);
                    p.low.disc.fill(255);
                    for (auto &u : p.choices) {
                        p.a = min(p.a, u.a);
                        p.d = min(p.d, u.d);
                        for (int j = 0; j < Z; j++) {
                            p.low.plain[j] = min(p.low.plain[j], u.pt->plain[j]);
                            p.low.disc[j] = min(p.low.disc[j], u.pt->disc[j]);
                        }
                    }
                    lowA += p.a;
                    lowD += p.d;
                    floor.add(p.low);
                    if (lowA > plain || lowD > disc || !floor.fits(limits))
                        return {};
                    changed = true;
                }
            }
            if (!changed)
                break;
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
                    if (combinations - baseline > attempt ||
                        (attempt <= 30000000 && next.size() > 50000))
                        throw Early{};
                    if (combinations - baseline > 30000000 || next.size() > min(1900000, 15000000 / Z))
                        throw Full{};
                    auto v = x;
                    v.add(*y.pt);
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
vector<Point<Z>> create(const Form &t, const Vec &s, int n, I a, I d, const int *x, const int *y) {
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
// Compress the P matrix only. Two words with identical restrictions
// on the active coordinates up to a global sign give the same row or
// column of |x H y|. Each class has the same size. A profile still
// has entries on all its words.
struct Representatives {
    int member[Z]{}, word[Z]{}, count = 0;
    Representatives(int n, unsigned mask) {
        int where[Z];
        fill_n(where, Z, -1);
        unsigned top = mask ? bit_floor(mask) : 0;
        for (int i = 0; i < n; i++) {
            unsigned x = i & mask;
            if (x & top)
                x ^= mask;
            assert(x < unsigned(n));
            if (where[x] < 0) {
                word[count] = x;
                where[x] = count++;
            }
            member[i] = where[x];
        }
        assert(count == (1 << max(0, popcount(mask) - 1)));
        int totals[Z]{};
        for (int i = 0; i < n; i++)
            ++totals[member[i]];
        for (int i = 0; i < count; i++)
            assert(totals[i] == n / count);
    }
};
bool feasible(Form &A, Form &U, const Matrix &m, bool early = false, I *remember = nullptr) {
    baseline = combinations;
    assert(A.z <= Z && U.z <= Z);
    for (int a : A.sizes)
        if (a > 9)
            return true;
    for (int b : U.sizes)
        if (b > 9 && !early)
            return true;
    Totals x, y;
    long long tmp[2] = {};
    assert(amounts(A, U, m.rows, x, tmp) && amounts(U, A, m.cols, y, tmp));
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    unsigned rm = 0, cm = 0;
    for (int i = 0; i < A.m - 1; i++)
        for (int j = 0; j < U.m - 1; j++)
            if (x.H[i][j]) {
                rm |= 1u << i;
                cm |= 1u << j;
            }
    Representatives M(A.z, rm), N(U.z, cm);
    int a = M.count, b = N.count;
    Cost P;
    int px[Z]{}, py[Z]{};
    I sx[Z]{};
    for (int j = 0; j < b; j++) {
        List h{};
        for (int t = 0; t < A.m - 1; t++)
            h[t] = value(x.H[t], N.word[j], U.m - 1);
        for (int i = 0; i < a; i++) {
            int v = abs(value(h, M.word[i], A.m - 1));
            assert(v <= cut);
            P[i][j] = v;
            px[j] = max(px[j], v);
            py[i] = max(py[i], v);
            sx[j] += v * (unit / a);
        }
    }
    I g;
    if (remember && *remember >= 0)
        g = *remember;
    else if (a >= b)
        g = quota(P, a, b) * (unit / a);
    else {
        Cost transpose;
        for (int j = 0; j < b; j++)
            for (int i = 0; i < a; i++)
                transpose[j][i] = P[i][j];
        g = quota(transpose, b, a) * (unit / b);
    }
    if (remember)
        *remember = g;
#ifdef CHECK_REP
    for (int j = 0; j < U.z; j++)
        for (int i = 0; i < A.z; i++) {
            List h{};
            for (int r = 0; r < A.m - 1; r++)
                h[r] = value(x.H[r], j, U.m - 1);
            assert(abs(value(h, i, A.m - 1)) == P[M.member[i]][N.member[j]]);
        }
    assert(g == (A.z >= U.z ? coupling(A, U, x) : coupling(U, A, y)));
#endif
    if (g + max({x.d + y.x, x.x + y.d, (x.joint + y.joint) / 2}) > unit * cut) {
        filtered[0]++;
        return false;
    }
    int tx = cut - roundup(y.x, U.mass - r), ty = cut - roundup(x.x, A.mass - r);
    int lx[Z], ly[Z], dx[Z], dy[Z];
    for (int i = 0; i < A.z; i++) {
        ly[i] = min(ty, cut - A.parity - py[M.member[i]]);
        dy[i] = cut;
    }
    for (int j = 0; j < U.z; j++) {
        int k = N.member[j];
        I lo = unit * cut - sx[k] - y.d, ld = unit * cut - sx[k] - y.x;
        if (min(lo, ld) < 0)
            return false;
        lx[j] = min({int(lo / unit), tx, cut - U.parity - px[k]});
        dx[j] = int(ld / unit);
    }
    vector<unsigned char> L;
    sized(U.z, [&]<int Q>() {
        auto pool = create<Q>(U, m.rows, A.m, unit * cut - g - y.d, unit * cut - g - y.x, lx, dx);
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
        int ux[Z]{}, ud[Z]{};
        for (int j = 0; j < U.z; j++) {
            int k = N.member[j];
            ux[k] = max(ux[k], int(u[j]));
            ud[k] = max(ud[k], int(u[U.z + j]));
        }
        int shortA[Z], shortD[Z];
        for (int i = 0; i < a; i++) {
            int c = cut - h, d = cut;
            for (int j = 0; j < b; j++) {
                c = min(c, cut - P[i][j] - ud[j]);
                d = min(d, cut - P[i][j] - ux[j]);
            }
            c -= (c ^ (U.mass - r)) & 1;
            d -= (d ^ U.mass) & 1;
            if (c < 0 || d < U.parity) {
                avg = -1;
                break;
            }
            avg += c * (unit / a);
            discount += d * (unit / a);
            shortA[i] = c;
            shortD[i] = d;
        }
        if (avg < y.x || discount < y.d || avg + discount < y.joint)
            continue;
        if (early) {
            passes++;
            return true;
        }
        if (attempt <= 30000000 && caps.size() > 500000)
            throw Early{};
        if (caps.size() > 30000000)
            throw Full{};
        for (int i = 0; i < A.z; i++) {
            int cx = shortA[M.member[i]], cd = shortD[M.member[i]];
            top[i] = max(top[i], cx);
            discounted[i] = max(discounted[i], cd);
        }
        upper = max(upper, avg);
        reduced = max(reduced, discount);
        for (int i = 0; i < A.z; i++)
            caps.push_back(shortA[M.member[i]]);
        for (int i = 0; i < A.z; i++)
            caps.push_back(shortD[M.member[i]]);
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
    cout << "early " << queries << " possible " << passes << " skips " << skips << " pruned " << pruned
         << endl;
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
bool expensive(const Form &a, const Form &b, const Totals &x, I room, I &floor) {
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
    int sum = quota(P, rows, cols);
    floor = sum * (unit / rows);
    return sum > target;
}
} // namespace profiles

constexpr int threshold = 7;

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
bool check(Form &p, Form &q, const Matrix &v, I *remember = nullptr) {
    const int k = p.sizes[largest(p)];
    if (k > 9 || (k == 9 && q.m > 6) || (k == 8 && q.m > 7))
        return true;
    profiles::queries++;
    try {
        return profiles::feasible(p, q, v, true, remember);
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
    I r, mean, disc, joint;
};
using Moves = vector<Move>;
using Handle = shared_ptr<const Moves>;
map<const void *, unordered_map<Mask, Handle>, less<const void *>> choices;
size_t liveMoves = 0;
long long listsCleared = 0;
Handle moves(Mask v, Form &t) {
    // A cache eviction forgets a computed list. Every edge remains
    // available and current iterators own a separate reference.
    if (liveMoves >= 6000000) {
        choices.clear();
        liveMoves = 0;
        ++listsCleared;
    }
    auto [it, ok] = choices[t.memo].try_emplace(v);
    if (ok) {
        auto values = make_shared<Moves>();
        Form::subsets(v, [&](Mask a, Mask b) {
            Weight c = t.best(a) + t.best(b) + t.price(a, b);
            values->push_back({a, c.r, c.x, c.d, c.joint});
        });
        sort(values->begin(), values->end(), [](const auto &a, const auto &b) { return a.r < b.r; });
        liveMoves += values->capacity();
        it->second = values;
    }
    return it->second;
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

// A nonuniform coupling test. Search for an integer-weighted sum of
// (3) in either direction and (2) at any pair of sign words. The
// floating-point search suggests weights only. Every rejection uses the
// integral dynamic program, with no finiteness assumption on the search.
// At a descendant, each split can also be read in the colors of any
// earlier frontier. A necessary condition from the earlier table is
// still necessary. Reassemble two adjacent colors when passing the
// corresponding step on the other tree.
using Law = vector<pair<Mask, Mask>>;
struct Rules {
    bool left;
    int slot;
    Law side[2];
    bool active = false;
    Mask parent = 0, chosen = 0;
};
Rules law[21];
long long screened = 0, allowed = 0;
int enforcing = 0;
Mask contract(Mask v, int k) {
    assert(0 <= k && k + 1 < B);
    Mask x =
        (v & (one(k) - 1)) + one(k) * (cell(v, k) + cell(v, k + 1)) + ((v & ~(one(k + 2) - 1)) >> w);
    assert(sz(x) == sz(v));
    return x;
}
bool legal(int depth, bool left, Mask parent, Mask child) {
    if (!enforcing)
        return true;
    ++screened;
    int todo = enforcing;
    for (int d = depth; d >= 7 && todo; d--) {
        auto &r = law[d];
        if (d < depth && r.left != left) {
            parent = contract(parent, r.slot);
            child = contract(child, r.slot);
        }
        if (r.active) {
            --todo;
            auto &a = r.side[left ? 0 : 1];
            if (!binary_search(a.begin(), a.end(), pair{parent, max(child, parent - child)}))
                return false;
        }
    }
    // When a deferred test runs at an ancestor, deeper rules may also
    // be active. They say nothing about other children of that ancestor.
    if (todo) {
        for (int d = depth + 1; d <= 20; d++)
            todo -= int(law[d].active);
        assert(todo == 0);
    }
    ++allowed;
    return true;
}

// A nonuniform coupling test. Search for an integer-weighted sum of
// (3) in either direction and (2) at any pair of sign words. The
// floating-point search suggests weights only. Every rejection uses the
// integral dynamic program, with no finiteness assumption on the search.
namespace median {
using Route = array<int, 3>;
using Vector = vector<int>;
using Row = vector<double>;
long long calls = 0, decisions = 0, trials = 0, pivots = 0;
long long loaded = 0, failed = 0, stopped = 0, costs = 0;
constexpr int scale = 1 << 18;
struct Limit {};
struct Empty {};

struct Oracle {
    // All splits of each color vector. For each split two children and
    // a cost at every word of the opposite top. Equal fee vectors may share storage.
    int depth;
    bool left;
    struct Edge {
        int a, b, h;
        Mask split;
    };
    const Form &t;
    vector<int> first{0, 0}, top, path;
    vector<Edge> edges;
    vector<unsigned char> prices;
    vector<signed char> signed_price;
    Vector delta;
    // Every retained completion with G<=cut must fit this budget.
    // Each edge cost in excess of the minimum at its parent is >=0.
    // They telescope to the total excess. Find a cheapest downward path
    // from any block and discard edges that no such path can afford.
    Vector done, active;
    void trim(const Vector &fee, int slack) {
        assert(0 <= slack && slack <= 2 * scale * 96);
        Vector gap(path.size(), slack + 1);
        for (int v : top)
            gap[v] = 0;
        for (int i = int(path.size()) - 1; i > 0; i--) {
            if (gap[i] > slack)
                continue;
            for (int j = first[i]; j < first[i + 1]; j++) {
                auto &[a, b, h, leftChild] = edges[j];
                int r = done[a] + done[b] + fee[h] - done[i];
                assert(r >= 0);
                int cost = gap[i] + r;
                if (cost > slack)
                    h = -1;
                else {
                    gap[a] = min(gap[a], cost);
                    gap[b] = min(gap[b], cost);
                }
            }
        }
        int p = 0;
        vector<unsigned char> used(index.size());
        active.clear();
        for (int i = 1; i < int(path.size()); i++) {
            int begin = first[i];
            first[i] = p;
            if (gap[i] > slack)
                continue;
            for (int j = begin; j < first[i + 1]; j++) {
                auto [a, b, h, leftChild] = edges[j];
                if (h < 0)
                    continue;
                edges[p++] = edges[j];
                if (!used[h]) {
                    active.push_back(h);
                    used[h] = 1;
                }
            }
            assert(p > first[i]);
        }
        first.back() = p;
        edges.resize(p);
    }

    void collect(int v, Vector &all) const {
        if (!v)
            return;
        auto [a, b, h, leftChild] = edges[path[v]];
        all.push_back(h);
        collect(a, all);
        collect(b, all);
    }
    void record(Law &law) {
        assert(law.empty());
        for (auto [v, i] : memo)
            if (i > 0) {
                for (int k = first[i]; k < first[i + 1]; k++) {
                    Mask a = edges[k].split;
                    assert(a >= v - a);
                    law.emplace_back(v, a);
                }
            }
        sort(law.begin(), law.end());
        assert(law.size() == edges.size());
    }
    int optimize(const Vector &fee, Vector &all) {
        done.resize(path.size());
        for (int i = 1; i < int(path.size()); i++) {
            if (first[i] == first[i + 1])
                continue;
            int c = INT_MAX;
            for (int k = first[i]; k < first[i + 1]; k++) {
                auto [a, b, h, leftChild] = edges[k];
                int v = done[a] + done[b] + fee[h];
                if (v < c) {
                    path[i] = k;
                    c = v;
                }
            }
            done[i] = c;
        }
        int answer = 0;
        all.clear();
        for (int j : top) {
            answer += done[j];
            collect(j, all);
        }
        return answer;
    }
    unordered_map<Mask, int> memo;
    using Key = array<int, B + 1>;
    struct Hash {
        size_t operator()(const Key &a) const {
            size_t h = 1;
            for (auto i : a)
                h = h * 137 + i;
            return h;
        }
    };
    unordered_map<Key, int, Hash> index;
    int width;
    int split(Mask a, Mask b) {
        List h{};
        t.terms(h, a, b);
        int d = extra(a + b) - extra(a) - extra(b);
        int k = sz(a) * sz(b);
        Key f{};
        copy_n(h.begin(), t.m - 1, f.begin());
        for (int v : h)
            if (v) {
                if (v < 0)
                    for (int &x : f)
                        x = -x;
                break;
            }
        f[B - 1] = d;
        f[B] = k & 1;
        auto [at, newfee] = index.try_emplace(f, index.size());
        if (newfee) {
            size_t init = prices.size();
            if (init > 16000000)
                throw Limit{};
            prices.resize(init + width);
            delta.push_back(d);
            for (int j = 0; j < t.z; j++) {
                int signed_v = profiles::value(h, j, t.m - 1);
                signed_price.push_back(signed_v);
                int a0 = abs(signed_v);
                int a1 = max(a0 - d, k & 1);
                assert(a0 <= k && a1 <= k && k <= 81);
                prices[init + j] = a0;
                prices[init + t.z + j] = a1;
            }
        }
        return at->second;
    }
    int make(Mask v) {
        int k = sz(v);
        if (k == 1)
            return 0;
        if (k > 18)
            throw Limit{};
        auto it = memo.find(v);
        if (it != memo.end())
            return it->second;
        vector<Edge> list;
        Form::subsets(v, [&](Mask a, Mask b) {
            if (!legal(depth, left, v, a))
                return;
            int u = make(a);
            if (u < 0)
                return;
            int w = make(b);
            if (w < 0)
                return;
            list.push_back({u, w, split(a, b), a});
        });
        if (list.empty()) {
            memo.emplace(v, -1);
            return -1;
        }
        if (edges.size() + list.size() > 350000)
            throw Limit{};
        int id = int(first.size()) - 1;
        edges.insert(edges.end(), list.begin(), list.end());
        first.push_back(int(edges.size()));
        memo.emplace(v, id);
        return id;
    }
    Oracle(const Form &t, const Vec &rows, int nrows, bool left)
        : depth(t.m + nrows), left(left), t(t), width(t.z * 2) {
        for (int j = 0; j < nrows; j++)
            top.push_back(make(rows[j]));
        if (*min_element(top.begin(), top.end()) < 0)
            throw Empty{};
        path.resize(first.size() - 1);
        active.resize(index.size());
        iota(active.begin(), active.end(), 0);
        loaded += edges.size();
        costs += index.size();
        assert(prices.size() == index.size() * width);
    }
};

// Only a heuristic for finding weights. The variables are probabilities
// and two lower bounds on the corresponding weighted sums for X and Y.
// Each new minimizing tree list supplies another linear inequality.
struct Guess {
    int m = 0, n;
    vector<Row> rows, original;
    Row reduced;
    Vector selected, basic, free_ids;
    int steps = 0;
    double goal = 0;
    static constexpr double tol = 1e-8;
    Guess(int k, const Vector &initial)
        : m(int(initial.size()) + 2), n(k + 2), reduced(m), selected(n), free_ids(initial) {
        free_ids.push_back(n - 2);
        free_ids.push_back(n - 1);
        for (int j : free_ids) {
            assert(j >= 0 && j < n && !selected[j]);
            selected[j] = 1;
        }
        reduced[m - 1] = reduced[m - 2] = 1;
        Row start(n, 1);
        start[n - 1] = start[n - 2] = 0;
        feed(start, 1);
    }
    void feed(const Row &coef, double rhs) {
        assert(int(coef.size()) == n);
        Row t(m + 1);
        for (int k = 0; k < m; k++) {
            int idx = free_ids[k];
            if (idx < n)
                t[k] = coef[idx];
        }
        t[m] = rhs;
        for (int i = 0; i < int(rows.size()); i++) {
            int idx = basic[i];
            if (idx >= n || !coef[idx])
                continue;
            double h = coef[idx];
            for (int j = 0; j <= m; j++)
                t[j] -= h * rows[i][j];
        }
        basic.push_back(n + int(basic.size()));
        original.push_back(coef);
        rows.push_back(move(t));
    }
    // Omitted plays are still available. Price them using the existing
    // slack columns. Adding one preserves primal feasibility.
    bool grow() {
        if (n == m)
            return false;
        Row price(n);
        for (int j = 0; j < m; j++) {
            int a = free_ids[j] - n;
            if (a < 0)
                continue;
            double h = reduced[j];
            for (int k = 0; k < n - 2; k++)
                price[k] += h * original[a][k];
        }
        vector<pair<double, int>> list;
        for (int k = 0; k < n - 2; k++)
            if (!selected[k] && price[k] > tol && isfinite(price[k]))
                list.emplace_back(-price[k], k);
        if (list.empty())
            return false;
        int entries = min<int>(min(32, 4 + m / 12), list.size());
        partial_sort(list.begin(), list.begin() + entries, list.end());
        for (int z = 0; z < entries; z++) {
            auto [cost, k] = list[z];
            for (int r = 0; r < int(rows.size()); r++) {
                double t = basic[r] >= n ? original[basic[r] - n][k] : 0;
                for (int j = 0; j < m; j++)
                    if (free_ids[j] >= n)
                        t += rows[r][j] * original[free_ids[j] - n][k];
                rows[r].push_back(rows[r][m]);
                rows[r][m] = t;
            }
            free_ids.push_back(k);
            reduced.push_back(-cost);
            selected[k] = 1;
            ++m;
        }
        return true;
    }
    void pivot(int r, int e) {
        if (++steps > 30000)
            throw Limit{};
        ++pivots;
        auto &a = rows[r];
        double u = 1.0 / a[e];
        for (double &x : a)
            x *= u;
        a[e] = u;
        for (auto &row : rows)
            if (&row != &a && row[e]) {
                double t = row[e];
                for (int j = 0; j <= m; j++)
                    row[j] -= t * a[j];
                row[e] = -t * u;
            }
        double t = reduced[e];
        for (int j = 0; j < m; j++)
            reduced[j] -= t * a[j];
        reduced[e] = -t * u;
        goal += t * a[m];
        swap(basic[r], free_ids[e]);
    }
    void initial() {
        for (;;) {
            int e = int(max_element(reduced.begin(), reduced.begin() + m) - reduced.begin());
            if (reduced[e] <= tol)
                break;
            int r = -1;
            double best = 1e100;
            for (int i = 0; i < int(rows.size()); i++) {
                const auto &a = rows[i];
                if (a[e] > tol && a[m] / a[e] < best) {
                    best = a[m] / a[e];
                    r = i;
                }
            }
            if (r < 0)
                throw Limit{};
            pivot(r, e);
        }
    }
    Row solve() {
        for (;;) {
            int r = -1;
            double d = -tol;
            for (int j = 0; j < int(rows.size()); j++)
                if (rows[j][m] < d) {
                    r = j;
                    d = rows[j][m];
                }
            if (r < 0)
                break;
            int e = -1;
            double best = 1e100;
            auto &a = rows[r];
            for (int j = 0; j < m; j++)
                if (a[j] < -tol && reduced[j] / a[j] < best) {
                    e = j;
                    best = reduced[j] / a[j];
                }
            if (e < 0)
                throw Limit{};
            pivot(r, e);
        }
        while (goal <= cut + 1e-6 && grow())
            initial();
        Row out(n);
        for (int i = 0; i < int(rows.size()); i++)
            if (basic[i] < n)
                out[basic[i]] = rows[i][m];
        return out;
    }
};

// For a fixed upper word x, freeze the hidden right signs attaining Y(x).
// Each row split therefore has a single unknown bias whenever x is used,
// no matter which y is chosen. Optimize its contribution over all biases
// with known range and parity. Apply the corresponding test for a fixed y.
struct Play {
    int i, j, side, sign, p;
};
struct Face {
    Oracle &oracle;
    int side, groups, width;
    struct Data {
        int group, word, sign;
    };
    vector<Data> cols;
    struct Atom {
        int y, sgn, w;
    };
    vector<vector<Atom>> cond;
    Vector simple, live, best, fee, picks;
    Face(Oracle &oracle, const vector<Play> &options, int side, int r)
        : oracle(oracle), side(side), groups(r), width(oracle.t.z), cond(groups), simple(width),
          best(groups), fee(oracle.index.size()) {
        for (auto [i, j, id, s, z] : options) {
            int group = side ? j : i, word = side ? i : j;
            assert(word < width && group < groups);
            cols.push_back({id == side ? group : -1, word, s});
        }
    }
    // Find the minimum of a weighted sum of absolute values on
    // -d,-d+2,...,d. For the fixed row, all arguments have a common
    // parity. We may search the integers explicitly.
    int price(int h, bool details) {
        int d = oracle.delta[h];
        auto *v = &oracle.signed_price[h * width];
        int cost = 0;
        for (int i = 0; i < width; i++)
            cost += abs(v[i]) * simple[i];
        for (int i : live) {
            auto &V = cond[i];
            int ans = INT_MAX, g = 0;
            if (V.size() == 1) {
                auto e = V[0];
                int a = -e.sgn * v[e.y];
                g = clamp(a, -d, d);
                g -= ((d + g) & 1);
                ans = e.w * abs(a - g);
            } else {
                int pre = INT_MIN, post = INT_MAX;
                for (auto [y, sgn, w] : V) {
                    int a = clamp(-sgn * v[y], -d, d);
                    pre = max(a, pre);
                    post = min(a, post);
                }
                for (int j = post - ((post + d) & 1); j <= pre + ((pre + d) & 1); j += 2) {
                    int z = 0;
                    for (auto [y, sgn, w] : V)
                        z += w * abs(sgn * v[y] + j);
                    if (z >= ans)
                        break;
                    ans = z;
                    g = j;
                }
            }
#ifdef CHECK_PRICES
            for (int u = -d; u <= d; u += 2) {
                int z = 0;
                for (auto [y, sgn, w] : V)
                    z += w * abs(sgn * v[y] + u);
                assert(z >= ans);
            }
#endif
            if (details)
                best[i] = g;
            cost += ans;
        }
        return cost;
    }
    int plain(const Vector &w, Vector &out) {
        Vector weights(2 * width), detail(2 * width);
        for (int j = 0; j < int(cols.size()); j++) {
            auto [i, y, s] = cols[j];
            weights[y + (i >= 0 ? width : 0)] += w[j];
        }
        auto *z = oracle.prices.data();
        for (int h : oracle.active) {
            auto *row = z + (2 * width) * h;
            int v = 0;
            for (int j = 0; j < 2 * width; j++)
                v += row[j] * weights[j];
            fee[h] = v;
        }
        int cost = oracle.optimize(fee, picks);
        for (int h : picks) {
            auto *row = z + (2 * width) * h;
            for (int j = 0; j < 2 * width; j++)
                detail[j] += row[j];
        }
        out.resize(cols.size());
        for (int j = 0; j < int(cols.size()); j++) {
            auto [i, y, s] = cols[j];
            out[j] = detail[y + (i >= 0 ? width : 0)];
        }
        assert(inner_product(w.begin(), w.end(), out.begin(), 0LL) == cost);
        return cost;
    }
    int query(const Vector &w, Vector &out, bool sharp) {
        assert(w.size() == cols.size());
        assert(*min_element(w.begin(), w.end()) >= 0 &&
               accumulate(w.begin(), w.end(), 0LL) <= 2 * scale);
        if (!sharp)
            return plain(w, out);
        fill(simple.begin(), simple.end(), 0);
        for (auto &z : cond)
            z.clear();
        for (int j = 0; j < int(cols.size()); j++)
            if (w[j]) {
                auto [i, y, s] = cols[j];
                if (i < 0)
                    simple[y] += w[j];
                else
                    cond[i].push_back({y, s, w[j]});
            }
        live.clear();
        for (int i = 0; i < groups; i++)
            if (!cond[i].empty())
                live.push_back(i);
        for (int i : oracle.active)
            fee[i] = price(i, false);
        int total = oracle.optimize(fee, picks);
        out.assign(cols.size(), 0);
        for (int h : picks) {
            int d = oracle.delta[h];
            fill(best.begin(), best.end(), d & 1);
            int c = price(h, true);
            assert(c == fee[h]);
            auto *v = &oracle.signed_price[h * width];
            for (int i = 0; i < groups; i++)
                assert(abs(best[i]) <= d && ((d + best[i]) % 2 == 0));
            for (int j = 0; j < int(cols.size()); j++) {
                auto [i, y, s] = cols[j];
                out[j] += abs(s * v[y] + (i < 0 ? 0 : best[i]));
            }
        }
        assert(inner_product(w.begin(), w.end(), out.begin(), 0LL) == total);
        return total;
    }
};
long long dim[21][4]{};
bool attack(const Form &A, const Form &U, const Matrix &m, const Totals &x, int effort, bool sharp,
            bool show = false) {
    int depth = A.m + U.m;
    ++dim[depth][0];
    ++calls;
    try {
        if (depth > 15 || max(A.sizes[largest(A)], U.sizes[largest(U)]) > 18)
            throw Limit{};
        Oracle X(U, m.rows, A.m, true), Y(A, m.cols, U.m, false);
        int p = A.z, q = U.z;
        vector<Play> game;
        for (int j = 0; j < q; j++) {
            List h{};
            for (int u = 0; u < A.m - 1; u++)
                h[u] = profiles::value(x.H[u], j, U.m - 1);
            for (int i = 0; i < p; i++) {
                int z = profiles::value(h, i, A.m - 1);
                int s = z < 0 ? -1 : 1;
                game.push_back({i, j, 0, s, abs(z)});
                game.push_back({i, j, 1, s, abs(z)});
                if (sharp && abs(z) <= 6) {
                    game.push_back({i, j, 0, -s, -abs(z)});
                    game.push_back({i, j, 1, -s, -abs(z)});
                }
                game.push_back({i, j, 2, 1, 0});
            }
        }
        int k = int(game.size());
        Vector seed;
        if (k <= 100) {
            seed.resize(k);
            iota(seed.begin(), seed.end(), 0);
        } else {
            Vector top(p + q, -1);
            for (int r = 0; r < k; r++)
                if (!game[r].side) {
                    auto v = game[r];
                    for (int u : {v.i, p + v.j})
                        if (top[u] < 0 || game[top[u]].p < v.p)
                            top[u] = r;
                }
            for (int r : top) {
                assert(r >= 0);
                seed.push_back(r);
                seed.push_back(r + 1);
            }
            sort(seed.begin(), seed.end());
            seed.erase(unique(seed.begin(), seed.end()), seed.end());
        }
        Face f(X, game, 0, p), g(Y, game, 1, q);
        Vector w(k), a, b;
        int steps = 0, total = 0;
        long long best = 0;
        auto size = [&]() { return X.edges.size() + Y.edges.size(); };
        auto original = size();
        for (int cycle = 0; cycle < 5 && total < effort; cycle++) {
            auto size0 = size();
            Guess guess(k, seed);
            auto offer = [&](int id, const Vector &v) {
                Row c(k + 2);
                for (int r = 0; r < k; r++)
                    c[r] = -v[r] - (id ? 0 : game[r].p);
                c[k + id] = 1;
                guess.feed(c, 0);
            };
            for (int r = 0; r < 2; r++) {
                for (int i = 0; i < k; i++)
                    w[i] = game[i].side == r && game[i].p >= 0;
                f.query(w, a, sharp);
                g.query(w, b, sharp);
                offer(0, a);
                offer(1, b);
            }
            guess.initial();
            long long localbest = 0;
            for (int step = 0; total < effort; step++) {
                ++trials;
                ++total;
                if (!sharp && guess.steps > 3600)
                    throw Limit{};
                auto plan = guess.solve();
                if (!(plan[k] + plan[k + 1] > cut + 1e-7))
                    break;
                long long z0 = 0, den = 0;
                for (int r = 0; r < k; r++) {
                    if (!(plan[r] >= -0.001 && plan[r] <= 1.001))
                        throw Limit{};
                    w[r] = max(0, int(plan[r] * scale + 0.5));
                    den += w[r];
                    if (den > 2 * scale)
                        throw Limit{};
                    z0 += w[r] * game[r].p;
                }
                if (!den)
                    break;
                long long ax = f.query(w, a, sharp) + z0, by = g.query(w, b, sharp);
                best = max(best, (ax + by) * 100000 / den);
                if (ax + by > cut * den) {
                    ++decisions;
                    ++dim[depth][1];
                    if (show)
                        cout << "proven " << total << " round " << cycle << " keep " << size() << "/"
                             << original << " best " << double(best) / 100000 << " support "
                             << count_if(w.begin(), w.end(), [](int v) { return v > 0; }) << " edges "
                             << X.edges.size() + Y.edges.size() << " prices "
                             << X.index.size() + Y.index.size() << " pivots " << guess.steps << endl;
                    return true;
                }
                if ((ax + by) * 100000 / den >= localbest - 150000) {
                    localbest = max(localbest, (ax + by) * 100000 / den);
                    int slack = int(cut * den - ax - by);
                    X.trim(f.fee, slack);
                    Y.trim(g.fee, slack);
                }
                bool left = plan[k] * den - ax > 0.00001, right = plan[k + 1] * den - by > 0.00001;
                if (!left && !right)
                    break;
                if (left)
                    offer(0, a);
                if (right)
                    offer(1, b);
            }
            steps += guess.steps;
            if (size() * 100 >= size0 * 98)
                break;
        }
        if (show)
            cout << "kept bound " << double(best) / 100000 << " pivots " << steps << " n " << total
                 << " keep " << size() << "/" << original << endl;
        if (size() * 10 < original * 9) {
            auto &r = law[depth];
            if (r.active) {
                for (auto &s : r.side)
                    s.clear();
                --enforcing;
            }
            X.record(r.side[0]);
            Y.record(r.side[1]);
            r.active = true;
            ++enforcing;
        }
        ++failed;
        ++dim[depth][2];
    } catch (const Empty &) {
        ++decisions;
        ++dim[depth][1];
        return true;
    } catch (const Limit &) {
        ++stopped;
        ++dim[depth][3];
        if (show)
            cout << "cut short" << endl;
    }
    return false;
}
void report() {
    cout << "actions " << calls << " proved " << decisions << " tried " << trials << " pivots "
         << pivots << " splits " << loaded << " fees " << costs << " failed " << failed
         << " interrupted " << stopped << endl;
    for (int d = 0; d <= 20; d++)
        if (dim[d][0])
            cout << "level " << d << " " << dim[d][0] << " " << dim[d][1] << " " << dim[d][2] << " "
                 << dim[d][3] << endl;
}
} // namespace median
// Add one constraint at a time. At each step take an exact best response
// to the previous choices on both sides, then choose a constraint doing
// well against the cumulative responses. The only rejection is from a
// direct sum of valid inequalities, using integer DP minima.
namespace duel {
using median::Oracle;
using median::Vector;
using profiles::value;
long long calls = 0, wins = 0, attempts = 0;
struct Mix {
    Oracle data;
    Vector price, selected;
    int width;
    Vector profile;
    Mix(const Form &f, const Vec &m, int n, bool left)
        : data(f, m, n, left), price(data.index.size()), width(2 * f.z), profile(width) {}
    int choose(int j, int weight) {
        for (int h = 0; h < int(price.size()); h++)
            price[h] += weight * data.prices[width * h + j];
        return data.optimize(price, selected);
    }
    void aggregate(int weight) {
        for (int h : selected) {
            auto p = data.prices.data() + width * h;
            for (int i = 0; i < width; i++)
                profile[i] += weight * p[i];
        }
    }
};
bool test(const Form &a, const Form &b, const Matrix &m, const Totals &x, int steps,
          bool show = false) {
    ++calls;
    assert(steps <= 256 && a.z <= 256 && b.z <= 256);
    try {
        Mix X(b, m.rows, a.m, true), Y(a, m.cols, b.m, false);
        int p = a.z, q = b.z;
        bool simple = a.mass == x.mass;
        unsigned rm = 0, cm = 0;
        for (int i = 0; i < a.m - 1; i++)
            for (int j = 0; j < b.m - 1; j++)
                if (x.H[i][j]) {
                    rm |= 1u << i;
                    cm |= 1u << j;
                }
        profiles::Representatives M(p, rm), N(q, cm);
        Vector P(M.count * N.count);
        for (int j = 0; j < N.count; j++) {
            List h{};
            for (int r = 0; r < a.m - 1; r++)
                h[r] = value(x.H[r], N.word[j], b.m - 1);
            for (int i = 0; i < M.count; i++) {
                int v = abs(value(h, M.word[i], a.m - 1));
                assert(v <= cut);
                P[i * N.count + j] = v;
            }
        }
        int payoff = 0, total = 0;
        double best = 0;
        for (int t = 0; t < steps; t++) {
            ++attempts;
            int xi = 0, yi = 0, z = 0, score = -1;
            int A[512], B[512];
            fill_n(A, 2 * M.count, -1);
            fill_n(B, 2 * N.count, -1);
            auto &f = X.profile, &g = Y.profile;
            auto collect = [](const auto &T, int q, const Vector &cost, int *res) {
                for (int i = 0; i < 2 * q; i++) {
                    int &v = res[T.member[i % q] + (i >= q ? T.count : 0)];
                    if (v < 0 || cost[v] < cost[i])
                        v = i;
                }
            };
            collect(M, p, g, A);
            collect(N, q, f, B);
            int cx = 0, cy = 0;
            if (!simple) {
                cx = int(max_element(f.begin(), f.begin() + q) - f.begin());
                cy = int(max_element(g.begin(), g.begin() + p) - g.begin());
                score = f[cx] + g[cy];
                xi = cx;
                yi = cy;
            }
            for (int i = 0; i < M.count; i++) {
                for (int j = 0; j < N.count; j++) {
                    int v = P[i * N.count + j];
                    int bonus = max(1, total) * v;
                    int m1 = f[B[j]] + g[A[i + (simple ? 0 : M.count)]] + bonus;
                    if (m1 > score) {
                        score = m1;
                        xi = B[j];
                        yi = A[i + (simple ? 0 : M.count)];
                        z = v;
                    }
                    if (!simple) {
                        int m2 = f[B[j + N.count]] + g[A[i]] + bonus;
                        if (m2 > score) {
                            score = m2;
                            xi = B[j + N.count];
                            yi = A[i];
                            z = v;
                        }
                    }
                }
            }
            // Check the selected inequality directly from the original signs.
            int row = yi % p, col = xi % q;
            if (yi >= p || xi >= q || z) {
                assert((yi < p || xi < q) && (yi >= p || xi >= q || simple));
                List direct{};
                for (int i = 0; i < a.m - 1; i++)
                    direct[i] = value(x.H[i], col, b.m - 1);
                assert(z == abs(value(direct, row, a.m - 1)));
            }
            int wt = t + 1;
            int l = X.choose(xi, wt), r = Y.choose(yi, wt);
            payoff += wt * z;
            total += wt;
            best = max(best, double(l + r + payoff) / total);
            if (l + r + payoff > cut * total) {
                if (show)
                    cout << "duel success " << (t + 1) << " " << best << " " << l + r + payoff << " / "
                         << total << endl;
                ++wins;
                return true;
            }
            X.aggregate(wt);
            Y.aggregate(wt);
        }
        if (show)
            cout << "duel failed " << best << endl;
    } catch (const median::Empty &) {
        ++wins;
        return true;
    } catch (const median::Limit &) {
    }
    return false;
}
} // namespace duel

constexpr int delay2 = 5500, maxd = 15;
long long nodes = 0;
long long energy() {
    return nodes + profiles::easy + 30 * profiles::hard + profiles::combinations / 55 +
           profiles::elements / 6;
}
constexpr int delay = 3000, effort = 116;
struct Won {
    int depth;
};
struct Frame {
    const Form &a, &b;
    const Matrix &v;
    const Totals &x;
    long long ready;
    bool basic = false;
    Frame(const Form &a, const Form &b, const Matrix &v, const Totals &x) : a(a), b(b), v(v), x(x) {
        int k = a.m + b.m;
        ready = energy() + delay * (k <= 10 ? 1 : k <= 12 ? 2 : 4);
    }
};
Frame *parents[21]{};
long long reportAt = 100000;
struct Cut {
    int depth;
};
long long returned = 0;
void revised(int root, int next) {
    if (!law[root].active)
        return;
    for (int d = root; d < next; d++) {
        auto &f = law[d];
        assert(f.parent > f.chosen && f.chosen > 0);
        if (!legal(d, f.left, f.parent, f.chosen)) {
            ++returned;
            throw Cut{d};
        }
    }
}
void inspect(int next, bool urgent = false) {
    long long now = energy();
    for (int i = 7; i <= 15; i++) {
        if (!parents[i] || (!urgent && now < parents[i]->ready))
            continue;
        Frame &f = *parents[i];
        auto &[a, b, v, x, stamp, basic] = f;

        if (!basic) {
            basic = true;
            stamp = now + delay2 * (i <= 10 ? 1 : i == 11 ? 2 : i == 12 ? 4 : i == 13 ? 6 : 9);
            if (median::attack(a, b, v, x, effort, false))
                throw Won{i};
            if (i > maxd)
                parents[i] = nullptr;
            revised(i, next);
            if (!urgent || i > maxd)
                continue;
        }
        parents[i] = nullptr;
        bool done = median::attack(a, b, v, x, 540, true);
        if (done)
            throw Won{i};
        revised(i, next);
    }
}
struct Hold {
    int d;
    Hold(Frame &f) : d(f.a.m + f.b.m) {
        assert(!parents[d]);
        int k = max(f.a.sizes[largest(f.a)], f.b.sizes[largest(f.b)]);
        if (d >= 7 && d <= 15 && k <= 16)
            parents[d] = &f;
    }
    ~Hold() {
        if (law[d].active) {
            law[d].active = false;
            --enforcing;
            for (auto &item : law[d].side)
                item.clear();
        }
        parents[d] = nullptr;
    }
};

// Split a largest block up to the small-block test, then refine
// only when needed. The transpose is handled by exchanging views.
// Every allocation to the two children is visited up to exchange.
void expand(const string &s, const string &t, const Matrix &m, bool refined = false) {
    Form &a = form(s), &b = form(t);
    ++nodes;
    if ((nodes & 2047) == 0 || (a.m + b.m >= 11 && (nodes & 63) == 0)) {
        inspect(a.m + b.m);
        if (nodes >= reportAt) {
            reportAt = nodes + 250000;
            cout << "visited " << nodes << " passed " << survived << " seconds "
                 << double(clock()) / CLOCKS_PER_SEC << " moves " << liveMoves << " resets "
                 << listsCleared << " tables " << cache.size() << " memo " << computed << endl;
        }
    }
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
    if (grid42 && a.m * b.m == 42) {
        bool full = true;
        for (int i = 0; i < a.m; i++)
            for (int j = 0; j < b.m; j++)
                if (cell(m.rows[i], j) != 1)
                    full = false;
        if (full) {
            ++grids;
            return;
        }
    }
    if (!valid(a, b, m, A0, U0))
        return;
    survived++;
    int j0 = largest(a), j1 = largest(b);
    bool left = a.sizes[j0] >= b.sizes[j1];
    int i = left ? j0 : j1;
    int totalSize = left ? a.sizes[i] : b.sizes[i];
    // An early test may view the table in either orientation. The
    // other frontier can still contain large blocks.
    if (totalSize <= 9 && a.m + b.m >= 10)
        inspect(a.m + b.m);
    bool both = totalSize <= threshold;
    bool tried = false;
    int eq = a.m + b.m;
    profiles::attempt = (both && eq >= 12) ? 85000LL : 1000000000LL;
    if (!both) {
        if (!check(a, b, m, &A0.exact) || !check(b, a, Matrix{m.cols, m.rows}, &A0.exact))
            return;
    }
    if (both) {
        // Start with the longer frontier. On a work limit the opposite
        // direction can still exclude. Two limits retain the table.
        bool rev = b.m > a.m;
        for (int r = 0; r < 2; r++) {
            try {
                bool ok = rev ? profiles::feasible(b, a, Matrix{m.cols, m.rows}, false, &A0.exact)
                              : profiles::feasible(a, b, m, false, &A0.exact);
                if (!ok)
                    return;
                break;
            } catch (const profiles::Early &) {
                assert(!tried);
                tried = true;
                profiles::attempt = 1000000000LL;
                if (duel::test(a, b, m, A0, eq >= 16 ? 60 : 36))
                    return;
                --r;
                continue;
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
        if (duel::test(a, b, m, A0, 256))
            return;
        inspect(a.m + b.m, true);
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
    int depth = a.m + b.m;
    law[depth].left = left;
    law[depth].slot = i;
    auto emit = [&](Mask z) {
        if (!legal(depth, left, total, z))
            return;
        int first = sz(z);
        if (2 * first > totalSize) {
            first = totalSize - first;
            z = total - z;
        }
        x[i] = z;
        x[i + 1] = total - z;
        for (int j = 0; j < q; j++)
            y[j] = tmp[j] + one(i) * cell(z, j) + one(i + 1) * cell(total - z, j);
        string h =
            f.substr(0, at) + "(" + label(first) + label(totalSize - first) + ")" + f.substr(at + 1);
        law[depth].parent = total;
        law[depth].chosen = z;
        try {
            if (left)
                expand(h, t, child, refined);
            else
                expand(s, h, child, refined);
        } catch (const Cut &c) {
            if (c.depth != depth)
                throw;
        }
    };

    // In the split direction the opposite geometry does not change.
    // Subtract the old price and see how much is left for this split and
    // its two new blocks. Both comparisons are necessary. The first cost
    // is sorted, so once it is over budget we can stop scanning.
    auto &o = left ? b : a;
    auto &z = left ? A0 : U0;
    auto e = o.best(total);
    I limit = unit * cut - z.r + e.r;
    const Totals &other = left ? U0 : A0;
    int cap = cut - roundup(other.x, other.mass);
    cap -= (cap ^ z.mass) & 1;
    I budget = cut * unit - A0.paired;
    I mean = min({(cut - o.parity) * unit - z.h, budget - other.d, cap * unit}) - z.x + e.x;
    I disc = budget - other.x - z.d + e.d;
    I joint = 2 * budget - other.joint - z.joint + e.joint;

    Frame frame(a, b, m, A0);
    Hold keep(frame);
    try {
        auto options = moves(total, o);
        for (const auto &a : *options) {
            if (a.r > limit)
                break;
            if (a.mean <= mean && a.disc <= disc && a.joint <= joint)
                emit(a.child);
        }
    } catch (const Won &w) {
        if (w.depth != a.m + b.m)
            throw;
    }
}

int main(int argc, char **argv) {
    if (argc != 3 && (argc != 4 || string(argv[3]) != "grid42")) {
        cerr << "Expected a leaf count and a score cutoff." << endl;
        return 2;
    }
    n = stoi(argv[1]);
    cut = stoi(argv[2]);
    grid42 = argc == 4;
    assert(!grid42 || (n == 42 && cut == 83));
    assert(n >= 3 && n <= 44 && threshold >= 2 && threshold <= 7 && cut >= 0 && cut <= 96);
    assert((choose(n) - cut) % 2 == 0);
    setup();

    Matrix m;
    m.rows[0] = m.cols[0] = n;
    expand(label(n), label(n), m, false);
    cout << "duels " << duel::calls << " won " << duel::wins << " steps " << duel::attempts << endl;
    cout << "repeats " << samecase::found << " of " << samecase::tried << endl;
    report();
    profiles::report();
    cout << "signatures " << cache.size() << " primary " << primary << " finals " << endshapes.size()
         << endl;
    for (auto &[x, y] : endshapes)
        cout << "group " << x << " " << y << endl;
    cout << "greedy " << profiles::easy << " exact " << profiles::hard << endl;
    median::report();
    cout << "screened " << screened << " passed " << allowed << " returned " << returned << endl;
    assert(enforcing == 0 && !law[20].active && nodes > 0);
    if (hits) {
        cerr << "Unresolved tables: " << hits << endl;
        return 1;
    }
    cout << "resets " << listsCleared << endl;
    if (grid42) {
        cout << "n=42 cutoff=83 exceptions=0 apart from complete 6x7 grids, stopped at " << grids
             << endl;
        return 0;
    }
    cout << "n=" << n << " cutoff=" << cut << " exceptions=" << hits
         << " upper=" << (choose(n) - cut - 2) / 2 << endl;
}
~~~

### `check33.py`

~~~python
"""Equality templates and crossing histograms at 33 leaves. Python 3.10+.

By sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
"""

import sys
from collections import Counter
from functools import cache
from itertools import product
from math import comb, prod


def parse(text):
    it = iter(text)

    def read():
        ch = next(it)
        if ch == "(":
            ans = read(), read()
            assert next(it) == ")"
            return ans
        assert ch.isdigit() and ch != "0"
        return int(ch)

    t = read()
    assert next(it, None) is None
    return t


def indices(t, c):
    if type(t) is int:
        return next(c)
    return tuple(indices(v, c) for v in t)


@cache
def leaves(t):
    if type(t) is int:
        return (t,)
    return leaves(t[0]) + leaves(t[1])


@cache
def layouts(t):
    if type(t) is int:
        return ((t,),)
    return tuple(q for a, b in product(*map(layouts, t)) for q in (a + b, b + a))


def canonical(t):
    if type(t) is int:
        return str(t), [(0,)]
    a, x = canonical(t[0])
    b, y = canonical(t[1])
    off = len(leaves(t[0]))
    perms = []
    for i, j in product(x, y):
        k = tuple(z + off for z in j)
        if a <= b:
            perms.append(i + k)
        if b <= a:
            perms.append(k + i)
    return "(" + min(a, b) + max(a, b) + ")", perms


def relabel(m, i, j):
    return tuple("".join(m[u][v] for v in j) for u in i)


def transpose(m):
    return tuple("".join(col) for col in zip(*m))


def roots(code):
    return sorted(sum(leaves(c)) for c in parse(code))


def prepare(line):
    _, a, b, *data = line.split()
    assert data[-2:] == ["R", "0"]
    m = tuple(data[:-2])
    if roots(a) > roots(b):
        a, b, m = b, a, transpose(m)
    assert roots(a) < roots(b)
    x, y = parse(a), parse(b)
    assert tuple(row.count("1") for row in m) == leaves(x)
    assert tuple(row.count("1") for row in transpose(m)) == leaves(y)
    assert all(set(row) <= {"0", "1"} for row in m)
    t, I = canonical(x)
    u, J = canonical(y)
    return t, u, min(relabel(m, i, j) for i, j in product(I, J))


def group(key):
    a, b, m = key
    t, I = canonical(parse(a))
    u, J = canonical(parse(b))
    assert a == t and b == u
    return [(i, j) for i, j in product(I, J) if relabel(m, i, j) == m]


def readfile(path):
    with open(path, encoding="ascii") as source:
        lines = source.read().splitlines()
    assert lines[-1].startswith("screened ") and " returned " in lines[-1]
    hits = [line for line in lines if line.startswith("M ")]
    totals = [line.split() for line in lines if line.startswith("states ")]
    assert hits and len(totals) == 1
    assert totals[0][6:8] == ["hits", str(len(hits))]
    assert int(totals[0][1]) > 0
    direct, reverse = set(), set()
    for line in hits:
        a, b = line.split()[1:3]
        (direct if roots(a) < roots(b) else reverse).add(prepare(line))
    return sorted(direct), sorted(reverse)


# Generate the two families without using any search output.
def templates():
    results = []
    common = ("0010101", "1101111")
    for u in ("((((34)4)(47))(47))", "(((34)4)((47)(47)))"):
        for special in range(3):
            for pair in (("0100101", "1011111"), ("1000101", "0111111")):
                pairs = [common] * 3
                pairs[special] = pair
                m = pairs[0] + ("0111111",) + pairs[1] + pairs[2]
                results.append(("((((36)6)(36))(36))", u, m))
    for t in ("((((33)5)(56))(56))", "(((33)5)((56)(56)))"):
        m = ("010101", "011010", "101111", "011111", "111111", "011111", "111111")
        results.append((t, "(((36)(66))(66))", m))
    assert len(set(results)) == len(results) == 14
    for t, u, m in results:
        assert prepare("M " + t + " " + u + " " + " ".join(m) + " R 0") == (t, u, m)
        assert sum(leaves(parse(t))) == 33
    return sorted(results)


def alternate():
    # Exchange the order of the traversal before resolving the repeated cell.
    a = ("0011111", "1101111")
    b = ("0101111", "1011111")
    return [
        ("(((56)(56))(56))", "((((33)3)(66))(66))", m) for m in (a + b + b, b + b + a)
    ]


# Every maximal clade with at most seven leaves gives one coarse block.
# Check that a single, intrinsically determined split recovers the template.
def reconstruct(key):
    t, u, m = key
    assert min(leaves(parse(t)) + leaves(parse(u))) >= 3
    assert max(leaves(parse(t)) + leaves(parse(u))) <= 7
    # Every row meets the same largest row in some column.
    pivot = max(m, key=lambda row: row.count("1"))
    assert all(any(a == b == "1" for a, b in zip(row, pivot)) for row in m)

    def blocks(tree, at):
        k = len(leaves(tree))
        if sum(leaves(tree)) <= 7:
            return [tuple(range(at, at + k))]
        return blocks(tree[0], at) + blocks(tree[1], at + len(leaves(tree[0])))

    r, c = blocks(parse(t), 0), blocks(parse(u), 0)
    repeated = [
        (i, j) for i in r for j in c if sum(m[a][b] == "1" for a in i for b in j) > 1
    ]
    assert repeated
    if roots(t) == [9, 24]:
        assert roots(u) == [11, 22] and (len(r), len(c)) == (7, 6)
        assert all(len(i) == 1 for i in r)
        assert {j for i, j in repeated} == {(0, 1)}
        assert c == [(0, 1)] + [(b,) for b in range(2, 7)]
        return "A"
    assert roots(t) == [11, 22] and roots(u) == [12, 21] and (len(r), len(c)) == (6, 6)
    if len(m) == 6:
        assert len(repeated) == 1 and repeated[0][1] == (0, 1)
        assert c == [(0, 1)] + [(b,) for b in range(2, 7)]
        assert all(len(i) == 1 for i in r)
        return "B"
    assert {i for i, j in repeated} == {(0, 1)}
    assert r == [(0, 1)] + [(a,) for a in range(2, 7)]
    assert all(len(j) == 1 for j in c)
    return "B"


@cache
def trees(labels):
    # Unordered labelled binary trees. Every split puts the least label first.
    if len(labels) == 1:
        return ((),)
    ans = []
    for mask in range(1, (1 << len(labels)) - 1, 2):
        a = tuple(x for i, x in enumerate(labels) if mask >> i & 1)
        b = tuple(x for x in labels if x not in a)
        for l, r in product(trees(a), trees(b)):
            ans.append(((a, b),) + l + r)
    assert len(ans) == prod(range(1, 2 * len(labels) - 2, 2))
    return tuple(ans)


def permute(tree, p):
    def move(a):
        return tuple(sorted(p[x] for x in a))

    return tuple(tuple(sorted((move(a), move(b)))) for a, b in tree)


@cache
def orders(t):
    return tuple(w for w in layouts(indices(parse(t), iter(range(10)))) if w[0] < w[-1])


def upper(t, u, m):
    cells = [(i, j) for i, row in enumerate(m) for j, s in enumerate(row) if s == "1"]
    pairs = [(i, k, j, l) for i, j in cells for k, l in cells if i < k and j != l]

    def vector(w, a):
        return tuple(1 if w.index(p[a]) < w.index(p[a + 1]) else -1 for p in pairs)

    x = [vector(w, 0) for w in orders(t)]
    y = [vector(w, 2) for w in orders(u)]
    return tuple(tuple(abs(sum(a * b for a, b in zip(i, j))) for j in y) for i in x)


# A permutation with a large weight gives a lower bound on the paired mean.
# Duplicate the smaller side first to make each marginal uniform.
def coupling(p):
    h, w = len(p), len(p[0])
    n = max(h, w)
    assert n % h == n % w == 0
    rows = [tuple(-p[i % h][j % w] for j in range(n)) for i in range(n)]
    a, b, z = [0] * (n + 1), [0] * (n + 1), [0] * (n + 1)
    for i in range(1, n + 1):
        z[0] = i
        j = 0
        d = [10**6] * (n + 1)
        seen = [False] * (n + 1)
        parent = [0] * (n + 1)
        while z[j]:
            seen[j] = True
            idx = z[j]
            s = 0
            for k in range(1, n + 1):
                if not seen[k]:
                    v = rows[idx - 1][k - 1] - a[idx] - b[k]
                    if v < d[k]:
                        d[k], parent[k] = v, j
                    if d[k] < d[s]:
                        s = k
            assert s
            delta = d[s]
            for k in range(n + 1):
                if seen[k]:
                    a[z[k]] += delta
                    b[k] -= delta
                else:
                    d[k] -= delta
            j = s
        while j:
            z[j] = z[parent[j]]
            j = parent[j]
    assert sorted(z[1:]) == list(range(1, n + 1))
    return sum(p[(i - 1) % h][j % w] for j, i in enumerate(z[1:]))


# Pack one cost per order in a nine-bit field with the high bit reserved.
# One histogram uses thirteen base-32 digits per order. There are at most
# 27 hidden signs per side and a single magnitude at most 3*4=12.
def pack(v):
    return sum(x << (9 * i) for i, x in enumerate(v))


def unpack(v, n):
    return tuple((v >> (9 * i)) & 255 for i in range(n))


@cache
def price(a, b, t):
    vals = [
        abs(sum(1 if w.index(i) < w.index(j) else -1 for i in a for j in b))
        for w in orders(t)
    ]
    assert max(vals) <= 12
    return pack(vals), sum(1 << (65 * i + 5 * z) for i, z in enumerate(vals))


def prices(tree, t):
    a = b = 0
    for l, r in tree:
        x, y = price(l, r, t)
        a += x
        b += y
    return a, b


@cache
def summaries(row, t):
    items = Counter()
    for tree in trees(tuple(i for i, z in enumerate(row) if z == "1")):
        items[prices(tree, t)] += 1
    return items


def make_parts(m, t, rows, cols):
    # For the identity also keep the magnitude histograms for the second pass.
    if rows == tuple(range(len(rows))) and cols == tuple(range(len(cols))):
        return [summaries(row, t) for row in m]
    ans = []
    for r, row in enumerate(m):
        cycle = [r]
        while rows[cycle[-1]] != r:
            cycle.append(rows[cycle[-1]])
        if r != min(cycle):
            continue
        block = Counter()
        for tree in trees(tuple(i for i, z in enumerate(row) if z == "1")):
            current = tree
            s = 0
            for _ in cycle:
                s += prices(current, t)[0]
                current = permute(current, cols)
            if set(current) == set(tree):
                block[s, 0] += 1
        if not block:
            return None
        ans.append(block)
    return ans


class Costs:
    def __init__(self, m, t, i, j):
        self.n = len(orders(t))
        self.guard = pack([256] * self.n)
        self.groups = []
        self.baseline = 0
        self.lows = [0] * self.n
        self.empty = False
        parts = make_parts(m, t, i, j)
        if not parts:
            self.empty = True
            return
        assert sum(comb(row.count("1"), 2) for row in m) < 128
        for pool in parts:
            expanded = {x: unpack(x, self.n) for x, _ in pool}
            low = tuple(map(min, zip(*expanded.values())))
            least = min(map(sum, expanded.values()))
            self.lows = [a + b for a, b in zip(self.lows, low)]
            self.baseline += least
            self.groups.append(
                (
                    pack(low),
                    [(sum(expanded[x]) - least, x, h, k) for (x, h), k in pool.items()],
                )
            )

    def combine(self, cap, budget, detail=False):
        if budget < self.baseline or any(v < w for v, w in zip(cap, self.lows)):
            return {}
        room = budget - self.baseline
        remain = self.guard + pack(cap) - pack(self.lows)
        stages = []
        for low, group in self.groups:
            legal = Counter()
            for extra, x, h, k in group:
                if extra <= room and (remain + low - x) & self.guard == self.guard:
                    legal[extra, x, h if detail else 0] += k
            if not legal:
                return {}
            stages.append(
                (sorted((e, x, h, mult) for (e, x, h), mult in legal.items()), low)
            )
        cur = {(0, 0, 0): 1}
        for group, low in sorted(stages, key=lambda p: len(p[0])):
            remain += low
            nxt = Counter()
            for (s, x, h), wt in cur.items():
                limit = remain - x
                for extra, y, r, mult in group:
                    if s + extra > room:
                        break
                    if (limit - y) & self.guard == self.guard:
                        nxt[s + extra, x + y, h + r] += wt * mult
            cur = nxt
        if detail:
            return {h: m for (s, x, h), m in cur.items() if x == pack(cap)}
        return {unpack(x, self.n): m for (s, x, h), m in cur.items()}


def pairs(key, P, g):
    t, u, m = key
    i, j = g
    A = Costs(m, u, i, j)
    B = Costs(transpose(m), t, j, i)
    if A.empty or B.empty:
        return [], A, B
    p, q = B.n, A.n
    n = max(p, q)
    slack = 68 * n - coupling(P) - A.baseline * (n // q) - B.baseline * (n // p)
    if slack < 0:
        return [], A, B
    cap = tuple(
        min(
            68 - max(h + v for h, v in zip(col, B.lows)),
            68 - (sum(col) + B.baseline + p - 1) // p,
        )
        for col in zip(*P)
    )
    xs = A.combine(cap, A.baseline + slack // (n // q))
    good = {}
    for x, mult in xs.items():
        v = tuple(68 - max(a + b for a, b in zip(x, row)) for row in P)
        if sum(v) >= B.baseline and all(z >= h for z, h in zip(v, B.lows)):
            good.setdefault(v, []).append((x, mult))
    if not good:
        return [], A, B
    ys = B.combine(tuple(map(max, zip(*good))), max(map(sum, good)))
    wins = []
    for v, xx in good.items():
        for y, b in ys.items():
            if all(k <= h for k, h in zip(y, v)):
                for x, a in xx:
                    assert (
                        max(
                            s + t + P[i][j]
                            for j, s in enumerate(x)
                            for i, t in enumerate(y)
                        )
                        == 68
                    )
                    wins.append((x, a, y, b))
    return wins, A, B


@cache
def polynomial(v):
    p = 1
    for j in range(13):
        p *= (1 + (1 << (65 * j))) ** (v & 31)
        v >>= 5
    assert not v
    return p


def unpack_hist(code, n):
    assert not code >> (65 * n)
    return tuple((code >> (65 * i)) & ((1 << 65) - 1) for i in range(n))


def distribution(P, x, y, a, b):
    rows = unpack_hist(b, len(y))
    cols = unpack_hist(a, len(x))
    total = 0
    for i, row in enumerate(rows):
        z = 0
        for j, col in enumerate(cols):
            k = P[i][j]
            q, r = divmod(68 - x[j] - y[i] - k, 2)
            assert not r and q >= 0
            z += (polynomial(col) * (1 + (1 << (65 * k)))) << (65 * q)
        total += z * polynomial(row)
    f = unpack_hist(2 * total, 69)
    assert sum(f) == 1 << 64 and f == f[::-1] and f[0]
    return f


def count(key):
    t, u, m = key
    P = upper(t, u, m)
    fixed = 0
    covered = Counter()
    ident = (tuple(range(len(m))), tuple(range(len(m[0]))))
    G = group(key)
    assert G.count(ident) == 1
    for g in G:
        wins, A, B = pairs(key, P, g)
        if g != ident:
            assert not wins
            continue
        freq1 = {x: A.combine(x, sum(x), True) for x in {x for x, a, y, b in wins}}
        freq2 = {y: B.combine(y, sum(y), True) for y in {y for x, a, y, b in wins}}
        for x, a, y, b in wins:
            aa, bb = freq1[x], freq2[y]
            assert sum(aa.values()) == a and sum(bb.values()) == b
            fixed += a * b
            for (left, c1), (right, c2) in product(aa.items(), bb.items()):
                covered[distribution(P, x, y, left, right)] += c1 * c2
    assert fixed and sum(covered.values()) == fixed
    assert all(v % len(G) == 0 for v in covered.values())
    return len(G), fixed, Counter({h: v // len(G) for h, v in covered.items()})


def main():
    if not __debug__ or len(sys.argv) > 3:
        raise SystemExit(
            "Use python3 -I -B check33.py [search-log [both-orders-log]] with assertions enabled."
        )
    keys = templates()
    second = alternate()
    for t, u, m in second:
        assert prepare("M " + t + " " + u + " " + " ".join(m) + " R 0") == (t, u, m)
        assert sum(leaves(parse(t))) == 33
        assert reconstruct((t, u, m)) == "B"
    if len(sys.argv) >= 2:
        assert readfile(sys.argv[1]) == (keys, [])
    if len(sys.argv) == 3:
        forward, backward = readfile(sys.argv[2])
        common = [key for key in keys if reconstruct(key) == "A"]
        assert forward == keys and backward == sorted(common + second)
    result = Counter()
    first_b = Counter()
    families = Counter()
    for k, key in enumerate(keys):
        f = reconstruct(key)
        g, total, counts = count(key)
        result.update(counts)
        if f == "B":
            first_b.update(counts)
        families[f] += sum(counts.values())
        print(
            k,
            f,
            g,
            total,
            sum(counts.values()),
            sorted(h[0] for h in counts),
            flush=True,
        )
    second_b = Counter()
    for key in second:
        second_b.update(count(key)[2])
    assert first_b == second_b
    print("Families", sorted(families.items()))
    print("Classes", sum(result.values()), "spectra", len(result))
    print("Population by number of minimizing layouts")
    for values, total in sorted(result.items()):
        print(values[0], total)
    print("Exact frequencies at 230 through 298 crossings")
    for values in sorted(result):
        print(*values, sep=",")


if __name__ == "__main__":
    main()
~~~

### `compare.py`

~~~python
"""Check the layout probabilities at both leaf counts with integers.

By sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
"""

import csv
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


def check(row, total):
    assert len(row) == 69 and min(row) > 0 and sum(row) == total
    assert row == row[::-1]
    assert all(y * y > x * z for x, y, z in zip(row, row[1:], row[2:]))
    return Fraction(sum(j * j * f for j, f in enumerate(row, -34)), total)


def get33(path):
    text = Path(path).read_text(encoding="ascii").splitlines()
    assert text[-14] == "Population by number of minimizing layouts"
    assert text[-7] == "Exact frequencies at 230 through 298 crossings"
    rows = [tuple(map(int, s.split(","))) for s in text[-6:]]
    sizes = dict(tuple(map(int, s.split())) for s in text[-13:-7])
    assert sorted(sizes) == [x[0] for x in rows]
    assert len(sizes) == 6 and sum(sizes.values()) == 100590336
    for i, j, k in [(0, 1, 1), (2, 4, 2), (3, 5, 4)]:
        a, b = rows[i], rows[j]
        assert sizes[a[0]] == 3592512 * k and sizes[b[0]] == 3 * sizes[a[0]]
        # b(z) (1+z)^2 = 2 a(z) (1+z^2), with a and b in ascending order.
        x = (0, 0) + a + (0, 0)
        y = (0, 0) + b + (0, 0)
        assert all(
            y[t] + 2 * y[t + 1] + y[t + 2] == 2 * (x[t] + x[t + 2]) for t in range(71)
        )
    return rows, sizes


def get36(path):
    with open(path, newline="", encoding="ascii") as src:
        head, *body = csv.reader(src)
    assert head == [
        "family",
        "distinguished",
        "fixed",
        "classes",
        *map(str, range(281, 350)),
    ]
    assert len(body) == 43 and sum(int(z[3]) for z in body) == 4307670858
    rows = [tuple(map(int, r[4:])) for r in body]
    assert rows == sorted(set(rows))
    return rows


def compare(A, B):
    va = [check(a, 1 << 64) for a in A]
    vb = [check(b, 1 << 70) for b in B]
    assert (min(va), max(va), min(vb), max(vb)) == (32, 33, 27, 29)
    for (a, u), (b, v) in product(zip(A, va), repeat=2):
        if u > v:
            assert all(a[i + 1] * b[i] > a[i] * b[i + 1] for i in range(34, 68))
    step, tail, tv = [], [], []
    ratios = [[] for _ in range(35)]
    for a, b in product(A, B):
        for j, col in enumerate(ratios):
            t = 34 + j
            col.append(Fraction(64 * a[t], b[t]))
            if j:
                step.append(Fraction(a[t] * b[t - 1], a[t - 1] * b[t]))
                tail.append(Fraction(64 * sum(a[t:]), sum(b[t:])))
        gap = sum(y - 64 * x for x, y in zip(a[29:40], b[29:40]))
        assert gap == sum(max(y - 64 * x, 0) for x, y in zip(a, b))
        tv.append(Fraction(gap, 1 << 70))
    assert len(step) == len(tail) == 8772
    assert min(step) > Fraction(100119, 100000)
    assert max(ratios[5]) < Fraction(99, 100)
    assert min(ratios[6]) > Fraction(5013, 5000)
    assert min(tail) > Fraction(10034, 10000)
    assert (min(ratios[34]), max(ratios[34])) == (5, Fraction(377, 2))
    assert (min(tv), max(tv)) == (
        Fraction(6460932206423, 281474976710656),
        Fraction(28686470505589, 562949953421312),
    )
    print("33 leaves, variances", *(str(x) for x in va))
    print("36 leaves, possible variances", *(str(x) for x in sorted(set(vb))))
    print("Pairs", len(tv), "strict steps", len(step), "minimum multiplier", min(step))
    for j in (0, 5, 6, 34):
        print("Distance", j, "ratio range", min(ratios[j]), max(ratios[j]))
    print("Minimum positive-threshold tail ratio", min(tail))
    print("Total variation range", min(tv), max(tv))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Use python3 -I -B compare.py catalogue.log spectrum36.csv")
    compare(get33(sys.argv[1])[0], get36(sys.argv[2]))
~~~
