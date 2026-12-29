# A queue bound and weighted strips for fixed lattice animals

I propose the strict upper bound **$\lambda<4.15209979$** for [Klarner's constant](https://lefttosolve.com/biology/p/klarner-constant-lattice-animals). This is a computer-assisted bound for translation classes of square-lattice animals. The lower endpoint in `claim.json` is the published [Barequet–Rote–Shalah bound](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf). The new claim concerns only the upper endpoint.

Use the perimeter split $\rho=p/q=2294/1431$. At $P\le\rho n$, give priority to blocked sites and charge changes to the number of edges within the queue. This improves the coefficient of the cycle count $Z$ from $2/3$ in the exploration of #1149 to $7/9$, while retaining the $F+S$ constraint used by its code. At $P>\rho n$, jointly change the run, endpoint, site and edge prices of the width-16 transfer. Every comparison is recomputed with these prices. Most of the numerical improvement comes from the strip calculation.

Run `python3 -I run.py` with Python 3.12 and the repository's pinned NumPy, with assertions enabled. The program regenerates its tables offline, logs checks to stderr, and prints one JSON interval on stdout. All constants in the proof checks are rational. Approximate optimization was used only to select candidates.

### How to audit the bound

| Checks to review | Upper bound they imply |
| --- | ---: |
| Complete ordinary scan, endpoint tests and tails | $4.17$ |
| Also use the return deductions, including the exception for a root with one seam run | $4.1523$ |
| Also use the exploration inequalities and the perimeter split | $4.15209979$ |

The program checks each row with exact arithmetic. Only the strongest endpoint goes into the interval.

## Dependencies and credit

* The starting point is [mettavector-1, candidate 13762](https://github.com/mettavector/left-to-solve-biology/tree/39844956e3350b18323729c0faeedcd448a45488/evidence/klarner-constant-lattice-animals/mettavector-1), with upper endpoint $4.15417843$. See also desk notes 13636, 13641 and 14813. The earlier review applies to that earlier computation.
* [CaseyRDolan #1149](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1149) supplies the two-budget coding method and the height-14 restricted return construction. [Smart-turtle #1081](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1081) supplies the queue potential idea and an earlier upper transfer. The code adapts their work and [mrcoven94 #971](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/971), including earlier work in #961, #959, #951, #478 and TheBeems #400.
* The combinatorial strip lemmas used below are dependencies of the result. See the [pinned strip proof in #971](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b4a393df30db1311d9cd69954f7c093208da4dcb/evidence/klarner-constant-lattice-animals/mrcoven94-17/README.md#strip-decomposition-and-edge-weights) from “Strip decomposition and edge weights” through “Integer arithmetic and memory architecture in the strip calculation”, with the [height and subgraph changes in #1149](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/8725339fc066899002b6afbe015328265f3b5994/evidence/klarner-constant-lattice-animals/CaseyRDolan-1/README.md#a-smaller-graph-for-lower-sums) and the modifications here. The numerical estimates from those contributions are not used as premises.
* OpenAI Codex (GPT-6) developed this contribution. Review of the exploration proof, the inherited strip lemmas and their implementation is required in addition to reproducing the computation.

## Exploration with two priorities

Translate the lexicographically least site (compare row first) to the origin. The origin starts as the only labelled site, occupied and queued. A queued site is occupied but has yet to be processed. To process $u$, query its unlabelled neighbours once each in the order down, left, right, up, recording each as vacant or occupied. Enqueue the occupied answers and then move $u$ from the queue to the processed set. Terminate when the queue is empty.

Choose $u$ to maximize its number $m$ of processed neighbours. For $m=1$ write $u-f$ for that neighbour, where $f$ is a coordinate unit vector. Call $u$ **clean** when $u+f$ and its three neighbours other than $u$ are unlabelled. For ties at $m=1$ prefer a site that is not clean (a **blocked** site), then maximize the number of neighbours in the queue. Resolve remaining ties lexicographically. At $m\ge2$ break ties lexicographically.

All decisions use the previous answers only. Connectedness ensures that every occupied site is found. The transcript uniquely determines the translated animal, and no completed transcript is a proper prefix of another. The occupied site making a query is the parent of the site it discovers.

Write $P$ for the number of occupied-vacant edges, $I=2n-P/2$ for the internal edge count and $Z=I-(n-1)=n+1-P/2$. When querying a site, let $a,c$ count its already labelled occupied and vacant neighbours, respectively, excluding its parent. There are ten possible pairs, with $a+c\le3$. Write $F$ for the number of isolated queries ($a+c=0$) and $S$ for the number of occupied answers with $a>0$.

* Summing $a$ over occupied answers counts $Z$. Each internal edge other than a parent edge is counted at its later discovery.
* Summing $1+a$ over vacant answers and $c$ over occupied answers counts $P$. Again charge an edge at its later label.

### Two global inequalities

The two inequalities are
$$
 F+S\le n+3,\qquad 9F+7Z\le 9(n+3).
$$

The origin makes four isolated queries. For a query at $u+d$, if $u+r$ is processed with $r$ perpendicular to $d$, then $u+r+d$ is already labelled. Thus no query at $m\ge2$ can be isolated. At $m=1$ only the forward query at $u+f$ can be isolated, and it occurs and is isolated precisely when $u$ is clean. Other queries by $u$ cannot change that test because different neighbours of $u$ are nonadjacent.

After the origin, partition the processing order into blocks, each beginning with one $m=1$ step and containing all following $m\ge2$ steps up to the next $m=1$ step or termination. This works because the origin's neighbours are pairwise nonadjacent and every queued site has a processed neighbour. At either boundary of a block, every queued site has exactly one processed neighbour, and every unlabelled site has none. Hence any internal edge between different blocks is a parent edge. Indeed, at the end of the earlier block the later endpoint is queued, with the earlier endpoint as its only possible parent. The same holds for edges incident to the origin.

The first site of a block in **discovery order** has no extra known occupied neighbour when discovered. Such a neighbour would give a nonparent edge to an earlier discovery in that same block. Thus a block of size $b_C$ contributes at most $b_C-1$ to $S$, counting by the block of the discovered site. It contributes at most one to $F$, counting by the block of the querying site. This proves the first inequality.

For the second, let $p_0,p_1$ count the edges induced by the queue before and after a block $C$. Use the potential
$$
 \Psi(p)=\max(0,p-2),\qquad \Delta\Psi=\Psi(p_1)-\Psi(p_0).
$$
It is zero just after the origin and at termination. Let $Z_C$ count nonparent edges within $C$, and $f_C$ the number of isolated queries made by $C$. We show
$$
 7Z_C+\Delta\Psi\le 9(b_C-f_C). \tag{1}
$$

#### A blocked first step

Here $f_C=0$. Let $A$ be the previously processed set, $d$ the number of sites of $C$ unlabelled at entry, $e_C$ the number of internal edges of $C$, and $g_C$ the number of those edges already in the queue at entry. Let $H$ count edges from $C$ to the complement of $A\cup C$, including vacancies. There are $b_C-d$ edges to $A$, exactly one for each initially queued site of $C$. Each initially unlabelled site of $C$ has its parent in $C$. Therefore
$$
 4b_C=2e_C+b_C-d+H,\qquad Z_C=e_C-d,\qquad
 2Z_C=3b_C-H-d.
$$
Since at most $4d$ edges touch the initially unlabelled sites, $Z_C\le g_C+3d$.

We have $H\ge3$. If the highest and lowest rows of $C$ differ, each contributes at least two. The highest row has an upward edge per site and at least two horizontal end edges leaving $C$, of which at most one edge per site can go to $A$ in total. The lowest row has the corresponding downward edges. For a single row both vertical directions count, giving at least $b_C+2$.

At least $g_C$ old queue edges disappear. Each new site that remains queued has an edge to $C$, so there are at most $H$ such sites, each with at most three queued neighbours. This gives $p_1-p_0\le 3H-g_C$. If $p_1>2$ this also bounds $\Delta\Psi$. If $p_1\le2$, then $\Delta\Psi\le2-p_0\le2-g_C\le3H-g_C$. Consequently
$$
 7Z_C+\Delta\Psi
 \le 3(3b_C-H-d)+(g_C+3d)+(3H-g_C)=9b_C.
$$

#### A clean first step

Here $f_C=1$, and the priority rule makes **every** queued site clean at entry. Two adjacent queued sites must have their processed neighbours on the same side perpendicular to their common edge. A collinear direction would put a queued site in a processed or unlabelled position. Opposite perpendicular directions would put one processed site next to the other's forward site, also forbidden. It follows along edges that every queue component is a straight interval. Rotate so that the chosen interval is horizontal with its processed neighbours immediately below it.

This interval is the entire block. While a nonempty proper subset of the interval has been processed, some remaining site of the interval is adjacent to a processed site of the interval, giving it a second processed neighbour. No old queued site outside the interval touches it, and an initially unlabelled site has no neighbour in $A$ and at most one in the interval. Thus no site outside can be the first outside site processed at $m\ge2$. All $b_C-1$ interval edges are nonparent edges, giving $Z_C=b_C-1$.

The new queue can gain sites immediately above the interval and at its two lateral ends. The sites above have only previously unlabelled neighbours apart from their parents, and form at most $b_C-1$ new edges among themselves. The two possible lateral sites are adjacent neither to each other nor to those above. Each can have at most one old queued neighbour. To see this at the right end, put the endpoint at $(0,0)$ and the new site at $(1,0)$. Its upper neighbour $(1,1)$ was unlabelled by cleanness of the endpoint. If $(1,-1)$ was queued, its unique processed neighbour was $(0,-1)$, so its forward site $(2,-1)$ had $(2,0)$ unlabelled. This excludes simultaneous old queue neighbours below and to the right. Reflection handles the left end.

Hence $p_1-p_0\le2$ after losing the $b_C-1$ interval edges. If $b_C=1$, the secondary priority implies $p_0=0$, since otherwise a queued site with a queued neighbour would have been chosen. Then $p_1\le2$ and $\Delta\Psi=0$. For $b_C\ge2$, $\Delta\Psi\le2\le2(b_C-1)$. Both cases give (1).

Summing (1), using $\sum b_C=n-1$, $\sum f_C=F-4$ and $\sum Z_C=Z$, proves the second inequality. The empty sum covers $n=1$. The function `block_checks` verifies the finite direction cases and coefficients used here.

### Turning the inequalities into a count

Take the rationals
$$
 s=0.6050327,\quad x=(1-s)/s,\quad y=x+s,\quad
 \tau=1.1687876488350,\quad \eta=1.0049116975634,\quad \alpha=y/\eta^9.
$$
For a query use $D_0=y$ if isolated and $D_0=1$ otherwise. Assign branch weights
$$
 w_{\rm vac}=\frac{s^{1+a}}{D_0},\qquad
 w_{\rm occ}=\frac{x s^c\tau^a}{D_0\alpha^{[a>0]}}.
$$
The function `exploration` checks $0<s<1$, $x>0$, $\alpha,\eta,\tau>1$, and positive weights with sum at most one for all ten pairs. By induction on the finite decision tree, the weights of any finite prefix-free family sum to at most one. For each fixed size there are finitely many animals as each lies within graph distance $n-1$ of its origin.

The product along a transcript equals $x^{n-1}s^P\tau^Z/(y^F\alpha^S)$. The two inequalities give
$$
 y^F\alpha^S\eta^{7Z}
 =\alpha^{F+S}\eta^{9F+7Z}\le y^{n+3}.
$$
Put $R=\tau\eta^7$. At $P\le\rho n$ the transcript weight is at least
$$
 \frac{x^{n-1}s^P R^Z}{y^{n+3}}
 \ \ge\ \frac{R}{xy^3}\left(\frac{x}{y}s^\rho R^{1-\rho/2}\right)^n .
$$
Thus the reciprocal of the factor in parentheses bounds the limsup of the $n$th roots of the counts in this class.

## The complementary perimeter class

### From pieces to placement weights

Use strips of 16 rows between horizontal seams spaced $D=15$ rows apart. There are $D$ possible positions of the lowest row relative to the seams. For each of these placements, normalize the lowest row to a height from 0 to 14 and start at its leftmost occupied site in the strip from row 0 through row 15, as in #971. Take its connected component in the closed strip. Each newly visited maximal seam run calls the opposite strip once. There the marked run and the still unvisited sites determine the next component. Use the fixed order of #971, processing outwards from a mark on its seam. Runs are taken in full by horizontal connectivity, and a call consumes no previously visited sites except its mark. Finite connectedness gives coverage. The mark identifies the displacement of a child, so the resulting ordered pieces reconstruct the animal.

Charge $z_i$ per interior site, $h_i$ per internal horizontal edge in interior row $i$, and $v_i$ per vertical edge between rows $i-1$ and $i$. Charge a seam run of length $l$ once, at its mark, by $\beta^l/Q$. A separated pair of pieces could omit the charge on a seam-to-interior edge. This only increases the weight because $t=v_1=v_{15}\le1$. The endpoint tests of #971 restore only specified missing charges, at most once per edge.

Use the full reflected arrays, omitting the dummy entries at index zero. With $z_i=z_{15-i}$, $h_i=h_{15-i}$ and $v_i=v_{16-i}$, set
$$
 B=\left(\prod_{i=1}^{7}h_i v_i\right)^2v_8,\qquad
 J=\beta B\left(\prod_{i=1}^{7}z_i\right)^2,\qquad K=QB.
$$
The middle vertical price occurs once. The approximate values are $B=0.8620499314$, $J=5.32023917549\times10^{-10}$ and $K=0.9997003404$.

Multiply the actual placement weights over both orientations (original and transposed) and all $D$ phases. Each site receives all site prices twice, including $\beta$. Each internal edge receives $B$ once. The sum of horizontal and vertical run counts is $P/2$ by counting run ends. The product is therefore $J^{2n}K^{-P/2}$. Finiteness of each placement sum, proved below, implies by the arithmetic-geometric mean inequality
$$
 \sum_{\text{animals}}J^{n/D}K^{-P/(4D)}<\infty .
$$
Since $0<K<1$, animals with $P>\rho n$ have growth rate at most $J^{-1/D}K^{\rho/(4D)}$.

Even dropping the perimeter factor yields a useful check. Since $K^{-P/(4D)}\ge 1$, the strip argument alone gives $\lambda\le J^{-1/D}$. The verifier also checks $(4.1523)^D J>1$. The sharper endpoint in the claim uses both perimeter classes.

### Changes to the scan

The strip price arrays appear in `run.py` just before `allows`. The original arrays and the price adjustments of #971 are followed by `rescale_prices`. Each new multiplier has denominator $10^8$. The program rebuilds both reflected halves and recomputes $c_1=p_7/p_1$ and $c_2=p_7/p_2$. In the strip calculation $a$ is a run price, distinct from the earlier neighbour count. Here $p_i$ denotes `pr[i]`, distinct from the numerator $p$ of the perimeter split. The seam constants are $\beta=0.28730509$, $Q=1.159678$ and $b=0.28730509260854$. Only the normalization of a continuation uses $b$.

For a marked call use the endpoint tests in [#971, “Passing a restriction to the next call”](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b4a393df30db1311d9cd69954f7c093208da4dcb/evidence/klarner-constant-lattice-animals/mrcoven94-17/README.md#passing-a-restriction-to-the-next-call). With $d$ denoting `discount`, propose the price
$$
 A(1)=a,\quad A(l)=ag e^{l-2}\ (l\ge2),\qquad
 X(l,i,j)=A(l)p_i p_j d^{[l=1]([i\in\{1,2,7\}]+[j\in\{6,8\}])}.
$$
Call a gap short if one or two vacant sites separate consecutive runs, and wide otherwise, including an end with no further run. The first endpoint index ranges over $0,1,2,3,4,5,7$ and the second over $0,3,4,5,6,8$. The ordinary transfer charges the appropriate $X$ on every unmarked run, with the mark itself unpaid. Reflecting left and right moves the wide-end prices to one side and singleton discounts to the other, squaring them there. The geometric mean gives the original price and is bounded by the arithmetic mean of the directional scans. In the modified scan let $f$ be $a$ at a wide start or $a p_r p_{4+2r}$ at a start after $r=1,2$ vacancies, and let $C$ be $1$ or $d^2$ respectively. The two alternatives at a start have prices $f(C-g/e)$ and $fg/e$. Only the latter can continue, at cost $e$ per further site. This sums to $fC$ for a singleton and $fg e^{l-2}$ for longer runs. The condition $g/e<d^2\le1$ makes both weights nonnegative. The code checks positivity, symmetry, $t,c_1,c_2\le1$, and the required allowance for an index-4 forced singleton,
$$
 (\beta/Q)^2\le(315/2000)\big(a p_1 d^2\min_{j\in\{0,3,4,5,6,8\}}p_j\big)^2.
$$

The complete width-16 transfer retains the partition of occupied frontier sites by connectivity in the scanned part, along with the two seam histories. Adding a cell joins the touching classes. On closure of a class, accept if no other class survives and reject otherwise. The scan starts in the first nonempty column. In the geometry list the terminal indices are $-1$ for acceptance and $-2$ for rejection. The grouped upper scan remaps them to array offsets $m$ and $m+1$ for a group of size $m$. All nonterminal images are checked against the next list by packed-word equality, including at the end of the column. This proves closure of the state space from the empty state even if the initial list contains unreachable states.

For the forward transfer the source at the empty state is one. The backward pass starts just after the bottom pair, assigning one at termination and zero at rejection. Each pass uses a nonnegative affine map $T$. To construct proposals, the program adds two full cycles of five integer Richardson steps with leading numerators 800000 forward and 800000 backward and denominator $100000$, followed by five full ordinary perturbed passes. The earlier triangular shortcut is used only while proposing the forward vector. For certification, the complete unperturbed transfer is applied, rounding up, to a checked nonnegative vector $x$. Its rounded image $y$ must satisfy $T(x)\le y\le x$ entrywise. Then $T(y)\le T(x)\le y$, so the retained image is a supersolution. No convergence assumption or estimated eigenvalue enters the proof. Iteration from zero and monotonicity bound finite prefix and suffix sums and hence the unmarked root sum.

For a mark of length $l$ with left test $i$ and right test $j$, let $S_i$ be the prefix through its first pair, and $T_{j,l}$ the suffix with $l-1$ normalized continuations. Write $M$ for one backward continuation including the factor $b/e$. The mark stays present, making this a nonnegative linear map on the marked slice. The rounded vectors satisfy $M T_{j,l}\le T_{j,l+1}$. The directional sum is bounded by
$$
 (e/b)^{l-1} S_i\cdot T_{j,l}.
$$
I continue each of the **nine suffixes separately** through length 21, using one suffix at a time. This replaces the common upper vector used for eight of the suffixes from length ten in #971. At 21 the implementation checks, for every $j$, that the rounded next vector is no larger on every ordinary entry. Thus $M T_{j,21}\le T_{j,21}$ and each vector bounds its normalized suffix indefinitely. There are no deductions at or beyond length 21, since even the code-7 corrections stop at 20. When $l$ increases by one, the frozen bound gains $e/b$, its price denominator gains $e$ and the seam payment gains $\beta$. The resulting multiplier $\beta/b\le1$ proves the inequalities for the whole tail.

### A check before any return deductions

Let $H_0(l,i,j)$ be the mean of the two directional estimates before the return deductions. For a separate, weaker estimate, keep all ordinary scan contributions. Write $Q_0$ for the maximum of $Q$ and the 882 uncorrected ratios $\beta^l H_0(l,i,j)/X(l,i,j)$, still using the exact isolated index-7 singleton. The same tail tests cover all further lengths. Raising the denominator from $Q$ to $Q_0$ reduces the actual seam charge, so the forced singleton allowance stays valid. The ordinary prices, histories and supersolutions are unchanged. The elementary depth induction of #971 now applies directly, without any of the deductions in `reflection_gain` or the departure hypothesis.

Let $K_0=BQ_0$. Every animal of size $n$ has at least $n-1$ internal edges, so $P\le2n+2$. With $M=\max(1,K_0)$,
$$
 J^{n/D}K_0^{-P/(4D)}
 \ \ge\ M^{-1/(2D)}\left(J^{1/D}M^{-1/(2D)}\right)^n .
$$
The program verifies $(4.17)^{2D}J^2>M$ before computing any lower sums. This gives a check of the underlying method against the problem's target using the full upper scan alone. The sharper result below uses the return deductions and the original $Q$.

### Return deductions and depth induction

The bound on the ordered return with codes $(i,j)$ uses the arithmetic mean of the two directional estimates for $(i,j)$ and $(j,i)$. The code applies the same forced-singleton, impossible-leaf, restart, neighbour and list deductions as #971 and #1149. The rules specifying which configurations can be removed or repriced, and which savings can be added simultaneously, are exactly those in the pinned strip proof. All price-dependent tables are regenerated. In particular `upper_bound` starts from the raw ratios, recomputes the initial rebates, revises the one-run prices, and recomputes the separate list and final deductions using the new $Q$. No old table or numerical slack is imported.

Only the nonnegative **lower** sums for these deductions use a restricted graph. In `reflection_gain` the connected base occupies rows 0 through 13, with row 14 available for extension and row 15 vacant. An anchor on row 13 receives its own column and, if the preceding column has no anchor, that column as well. These blocks are disjoint. The code enumerates attached subsets on row 14, using $\min(1,h_{14})$ on the left boundary as in #1149. Removing row 14 recovers the base, and the tests at the marked seam are unchanged.

The `thin_returns` sweeps rank states and keep at most 214,000 per layer, including the empty state. A retained transition has the original price and target under a strictly increasing renumbering. A transition leaving the subset goes to rejection, with acceptance distinct. Every retained path lifts to its original path. The same restriction is used for corresponding sums in each pass, including terms that are cancelled and replaced. A discarded path gives no saving. Selection scores are used only to choose the subgraph.

Let $\widehat H(l,i,j)$ denote the directional mean after the justified deductions, with the blocked index-7 singleton handled exactly. The program checks all $21\cdot7\cdot6=882$ inequalities
$$
 \beta^l\widehat H(l,i,j)\le Q X(l,i,j).
$$
Induct on the depth allowed for the tree of calls **whose supplying piece connects the run to another seam run**. Every non-root supplier has its own mark, so this hypothesis holds for its children. Under the smaller-depth bounds, summing siblings from last to first permits the endpoint changes and savings of the strip lemmas, so each inequality bounds the subtree by $X$. At depth zero the available sum for a required child is zero.

There is one root exception, as in [the departure argument of #971](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b4a393df30db1311d9cd69954f7c093208da4dcb/evidence/klarner-constant-lattice-animals/mrcoven94-17/README.md#path-and-restart-refinements-from-mrcoven94-14). A root with no seam run has no calls. With at least two seam runs, each connects to another within the piece. With **exactly one seam run**, that connection is not guaranteed. Use the directional mean $H_0$ before return deductions for this call and the already established $X$ bounds for its descendants. Both incoming ends are wide, with indices in $\{0,3,4,5\}$. The program additionally checks
$$
 \beta^l H_0(l,i,j)\le 2Q X(l,i,j)
$$
for all $21\cdot4\cdot4=336$ such comparisons. The same tail argument extends them to every length. Only the single child of this exceptional root pays a factor of two. Thus the placement sum at any bounded depth is at most twice the finite unmarked ordinary sum. Increasing depth gives the desired finiteness by nonnegativity.

## Rounding and the final bound

The integer kernels and their range arguments are inherited from the pinned calculation, with the smaller lower graph and return precision of #1149. The distinctions that matter for this certificate are as follows.

* Full-scan coefficients use upper multiples of $2^{-21}$. Discounted prefix multipliers round up again after the discount. Forward entries are in units of $2^{-39}$ and backward entries in units of $2^{-29}$. Products of nonnegative quantities round up. The code checks coefficient and input ranges before fixed-width multiplication, using a quotient and remainder split where needed. When packing backward entries the code rounds the 26-bit mantissa upward and checks that decoding dominates each input. The marked dot products use limbs and Python integer recombination.
* Range checks are applied to the new prices and vectors. Unsigned views bound the magnitudes and exclude negative inputs. The forward mass check uses the sum of lengths plus the sum of entries shifted down by 24, bounding total mass by $2^{59}$. At a seam there are at most six alternatives per source and each coefficient is at most two. Interior layers use the checked unit choice and an occupied multiplier at most $3/10$, refreshing the mass bound when necessary. Backward ranges are bounded by maxima, with a starting cap of $2^{58}$ and explicit checks before a multiply and ceiling increment. The final supersolution tests apply to the actual proposals and are independent of their quality.
* In the lower sums, transitions use units $2^{-24}$ and vectors $2^{-34}$. Nonnegative products round down. The selection sweeps operate on separate integer scores with clipping, and actual lower sums start afresh. In `exact_dot_vec`, a bound $S$ on the left sum determines the limb width $k$ so that $2^k S<2^{63}$. Each nonnegative limb dot fits a signed 64-bit integer and the full result is recombined in Python integers with denominator $2^{68}$.
* `fractions.Fraction` handles the local branch inequalities, rational prices, final deductions and growth comparisons. The code separately checks the reflected product identities for $B$ and the site prices. The displayed approximations are for orientation only.

At $U=4.15209979$ the two final strict tests are
$$
 (Ux)^{2q}s^{2p}(\tau\eta^7)^{2q-p}>y^{2q},\qquad
 U^{4Dq}J^{4q}>K^p,\qquad 0<K<1.
$$
They give upper estimates of approximately 4.1520959143 and 4.1520997515 for the two exponential growth rates. Since the total count is at most twice the larger count at each $n$, its limsup growth rate is at most the larger of the two bounds. This gives $\lambda<U$.
