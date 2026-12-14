# Repeated intersections and triangle corrections for the maximum ESS problem

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell=1.497513504500,\quad B=981,\quad K=64,\quad n=28KB=1757952,
\qquad m_*=1+\lfloor\ell^{1792}\rfloor,\quad N_*=m_*^B.
$$

The explicit symmetric integer matrix below has at least $N_*$ distinct strict local maxima on the simplex. Thus

$$
1.497513504500 < N_*^{1/n}\le\gamma\le 2.
$$

The lower endpoint increases by 0.000000201700 over [#627 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627). This submission (`mrcoven94-8`) keeps its matrix. The new count lets a wide correction meet a tree at several points when their coefficients have nonzero sum. Three grids can also use all three sides of a triangle to correct two edges. We retain the resulting surplus on lines with two edges, sharpen the Gaussian comparison and use parity cancellation in the tilted variance estimate.

The checker and proof build on #627, [#613 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#605 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605) and [#592 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592). The transportation, multiplier and penalty construction draws on [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#445 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445), [#420 (TheBeems-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), #380 and #350 by TheBeems, [#53 (jaykobdetar-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) and woud420. The 31104 twelve-cell supports use the double adjustment idea of @brownjasonlee (desk #7250 and #7258). Credit also goes to Broom–Cannings–Vickers for earlier work on the maximum ESS problem.

Run `python3 -I run.py` under Python 3.12. The program rejects optimized execution, constructs the first support, checks the common certificate for all supports, and proves the lower bound on the length of the lazy list. All numerical bounds use integers and fractions. The Gaussian estimates below are explicit inequalities. No limit theorem is needed to count the supports.

## Matrix

Use the $N=109$ residues modulo 109 as points. For every nonzero sixth power $u$ with representative below $109/2$, and every residue $t$, sort the four entries of $t+u(0,1,3,60)$ reduced modulo 109. Deduplicate and sort these lines lexicographically. The code checks directly that there are 981 lines, each pair occurs exactly once and each point is on 36 lines. Group $g$ is the line of zero-based index $g$. Each group has slots $p=0,\ldots,63$, each with a four by seven grid in column-major order. Indices start at zero.

For grid masses $x$, let $b_j(x)$ sum rows 0 and 1 in column $j$, and let $Z=b_0+b_1+b_2$. Assign columns to the four positions in the line using colors $(0,1,2,0,1,2,3)$, adding $p$ modulo four. The sign of a slot is $+1$ for $p<32$ and $-1$ otherwise. Use $r=628932$ rows in $Mx=b$.

1. For each grid, prescribe seven column sums of 16 and the first three row sums of 28. The remaining row sum is 28 too. Write $C_I$ for this local matrix restricted to a cell set $I$, using $C$ alone later for a scalar.
2. For each group prescribe total $Z=1534$.
3. At each point except point zero prescribe zero total signed mass $b_j$ over columns assigned to that point in all groups.
4. Split the groups by $g\bmod 3$ into three parts of $n_0=327$ lines each. Let $Y$ on a grid sum rows 0 and 2 in columns 0, 3 and 4. Prescribe total $Y=24Kn_0+1$ in each part.

Let $L=112KB$. The symmetric reward $Q$ is block diagonal over individual columns. For entries $(a,b,c,d)$ in column $j$ the quadratic form is

$$
w_j((a-b)^2+(c-d)^2)+6(a+b-c-d)^2,
\qquad w_j=21\ (j<3),\quad w_j=22\ (j\ge3).
$$

Put $q=64$, $h=10000r^2\cdot20^{18}$ and

$$
T=1+h^2q+(3h+1)h^2q^2 L,\qquad
A=L^2Q-T(LM-b\mathbf1^T)^T(LM-b\mathbf1^T).
$$

The functions `rhs`, `column` and `game` specify every entry. In variables $x=Lp$ for a simplex vector $p$, the payoff is $x^TQx-T\|Mx-b\|^2$. The reference arrays satisfy $Mx=b$. The last section constructs the exact stationary points.

## Local certificates

For an ordinary grid use four columns with 16 in a single row, one per row. The remaining columns correspond to the three edges of a tree on the four rows. For edge $il$, delete the edge and let $d$ be the size of the component containing $l$. Put $4d$ in row $i$ and $16-4d$ in row $l$ of its column. The code checks the margins. It selects the first three columns from these seven, then applies every permutation within the two column classes. The latter permutations preserve the reward and $Z$. The code computes the other charges and slopes after permutation.

The ten positive cells $I$ form a tree on the four row and seven column nodes, by subdividing the three tree edges and attaching four leaves. Thus $C_I$ is invertible with inverse entries of magnitude at most one. Indeed, negate the row equations to get a reduced incidence matrix. For a unit right side the unique solution sends one unit along the path to the omitted node, with signs given by orientation.

In this local test $m$ denotes a multiplier, separate from the integer in the definition of $N_*$. For each absent cell $e$ add one there and alternate signs starting at minus one along the path between its endpoints. This direction $D_e$ satisfies $CD_e=0$ and has no other entry off $I$. For $m\in\{-12,-4,4,12\}$ define

$$
s_e=ZD_e,\qquad g_e(x)=m s_e-D_e^TQx.
$$

Solving $C_I^T\pi=(Qx)_I-m Z_I^T$ gives $g_e(x)=C_e^T\pi+m Z_e-(Qx)_e$. The multipliers on the point and part rows are zero. All 80640 ordinary labeled arrays $v$ have every gap positive for all four multipliers.

For one extra cell $e$ use $x=v+tD_e$ with $t=g_e(v)/(D_e^TQD_e)$ a positive integer, even except in the new list below. For two extra cells $i,j$, solve the two by two system with Gram entries $D_i^TQD_j$ and right side $(g_i(v),g_j(v))$. Add the two directions with the resulting positive even integer coefficients. In both cases the checker tests positive determinant, nonnegative masses with exactly the enlarged number of positive cells, zero gaps at the extra cells and strictly positive gaps at every remaining absent cell. The equality extends the active stationarity equations. All positive masses and strict gaps are at least one.

For a direction write its color slope for the vector obtained by summing $b_j$ by color. Slot orientation rotates it by $p$ and multiplies by the slot sign. The following are the local lists, with all slopes before orientation unless specified.

* $V$ consists of ordinary grids.
* $E_m$ has one extra cell with $Z$ slope one and $t=2\pmod4$.
* $F_{m,e}$ has one extra cell with $Z$ slope zero and color slope with nonzero set $e$ of size 2, 3 or 4, positive at its least index. Its entries sum to zero.
* $H_m$ has one extra cell with $Z$ slope two.
* $P_e$ has two extra cells, $\max(|s_i|,|s_j|)=1$, and $Z(x)=2\pmod4$. The direction $s_iD_j-s_jD_i$ has color slope supported on $e$, with entries $1,-1$ in some order. Keep just the first occurrence per mask across all multipliers. Partition the retained entries by their multiplier as $P_{m,e}$ (`DOUBLE`).
* $J_m$ (`AUX` in the program) uses odd $t$ with every $b_j(D_e)=0$ and $Y(D_e)=1$ after labeling. Its extra direction leaves $Z$ and all color charges unchanged. The checker obtains 11520 distinct masks per multiplier.

| Absolute multiplier | $E_m$ | $F_{m,e}$ excluding color 3 | $F_{m,e}$ including color 3 | $H_m$ |
|---:|---:|---:|---:|---:|
| 12 | 28800 | 13728 | 5952 | 0 |
| 4 | 23040 | 13344 | 5952 | 1728 |

The two $F$ columns in the table refer to pairs. For either absolute multiplier a triple has 576 choices if it excludes color 3 and 192 otherwise. The full set has 1152 choices. The corresponding $P_e$ counts are 6720 and 3648 per pair. These lists are built from scratch in `cat`.

## Lazy list and invertibility

Take a forest on the $N=109$ points with $k+1$ components, $0\le k\le18$. One component, called the giant, must have $i=N-j$ vertices with $0\le j\le79$ and be strictly larger than each other component. Mark each of the $R-k=108-k$ forest edges on its unique line. For each other component choose a line and a subset of it of size three or four meeting that component and its complement. Call the subset a wide mark. Require all wide marks to be on distinct lines.

Start with the giant ready. A component can become ready when all points of its wide mark outside that component are in ready components. Require that this process reaches all components. Each wide mark meets its assigned component in exactly one point except that one of the largest non-giant components may receive a mark meeting it in two or three points. A mark with exactly two points inside and two outside is called split. The generator encodes it by appending the two inside indices to the full four-tuple. A point of the line outside the mark is unrestricted. A line has at most three marks in total, since a line with a wide mark meets at least two forest components and thus contains at most two forest edges.

Use the same multiplier $m$ within a line, assign the indicated roles to distinct slots in every possible way and match all nonzero sets after rotation. The separate rule uses one $E_m$ and an $F_{m,e}$ for every mark $e$. On a split line insist on the separate rule and use a full $F$ with equal slope entries at the two inside indices. In `SPECIAL` the program groups the full $F$ list by the other index whose sign agrees with index zero. The checked slopes are permutations of $(-1,-1,1,1)$, with 384 choices per partition at each multiplier. Undo the slot rotation and use the pair or its complement containing zero. On other marked lines allow these alternatives.

* Choose one mark, necessarily the wide one if there is one. Replace the $E$ and that mark's $F$ by an $E,H_m$ pair whose oriented slope difference $H-2E$ has exactly the chosen nonzero set. Keep separate $F$ slots for the other marks.
* If all marks are pairs, choose one of them and replace the $E$ and its $F$ by a single $P_{m,e}$ for that pair. Again keep the other $F$ slots.
* With exactly two marks, both pairs, use three $E_m$ slots. One has zero color slope, and the other two have slopes supported exactly on the respective pairs. The corresponding sublists of $E_m$ are called `TRI`.
* For exactly two incident pair marks and no other marks, take three $E_m$ slots with slopes supported on the three different edges of their triangle. In the generator use this option only when the two marks are the lexicographically first two sides. The count below shares this option equally among all three possible paths.

In each of the three parts choose one line with at most two marks, all pairs. On it use only the separate rule and give one remaining slot to $J_m$. Fill all spare slots with ordinary grids.

In all cases there is a direction of absolute $Z$ slope one for the group correction. Outside the triangle case, for each mark there is a direction preserving $Z$, given by $F$, the stated $P$ combination, $D_H-2D_E$, or the difference between that edge's $E$ direction and the zero-color $E$ direction. Its point vector has nonzero integer entries exactly on the mark and sums to zero. Its sum on the assigned component for a wide mark cannot vanish. Either the intersection or its complement has size one, or the split rule gives sum $\pm2$.

For the triangle, orient the three sides cyclically. Use the direction of any one grid for the group correction. The program checks that each pair-supported $E$ slope is a signed unit incidence vector. Let the three signs relative to this cyclic orientation be $\sigma_i$. To route a unit along one side $i$, take coefficient $\sigma_i$ on its grid and zero elsewhere, then subtract $\sigma_i(\sigma_1,\sigma_2,\sigma_3)/(\sigma_1+\sigma_2+\sigma_3)$. The denominator is odd. This change has zero point effect by the cycle relation, and makes the coefficient sum zero, preserving $Z$. Each slot receives at most two in absolute value on the requested side and at most one on the others. Thus for the two requested edges each slot has combined absolute coefficient at most three.

For counting put $u_j=b_j(x)/2-4$, $z=Z(x)/2-12$ and $w=(u_0+u_3,u_1+u_4,u_2+u_5,u_6)$. These are integers, with $\sum u_j=0$. Require $\sum z=-1$ per group and total oriented $w$ zero at every point. Also require that the offsets $Y-24$ sum to 1 in each part. Together these tests give $Mx=b$ because the subtracted constants cancel by pairing slots 32 apart and the point charges sum to zero. The parity of $z$ is odd on $E,P$ and even elsewhere.
The offset is odd on $J$ and even elsewhere. `OFFSET` is indexed by the tuple $(\mathrm{mask},z,w)$ and checked for consistency as the lists are built.

The generator `supports` enumerates these choices with a stack and filters by the equations. Its first tree grows from point zero, using distinct lines. The first entry per line uses multiplier $-12$, an $E$ in slot 0, and an $F$, $J$ or ordinary entry in slot 32 with the same $w$ and complementary $z$ for sum $-1$. Other slots use a single ordinary entry with $z=0$ and zero offset. The line offset is one on the selected lines and zero elsewhere. The program looks these up in the certified lists, verifies their charges, moves them to the front without repetition and tests the first complete support. It also checks a second full support with two components and one wide mark. For single wide marks the same starting rule works with multiplier $-4$ for triples and $-12$ for the full set. In a third support, `check_three` takes three $E$ entries of multiplier $-12$ in slots 0, 4 and 8 with the three sides of the first triangle on line zero. Their $z$ charges are $7,-3,-5$. They have zero combined point charge, as do the three ordinary entries in the opposite slots. Paired ordinary entries fill the rest. The checker verifies the line sums including the offset and grows the rest of the tree on distinct lines.

A fourth support in `check_special` takes the first two points of line zero and joins both to the first point outside it by two edges. The other 106 points form a tree built on unused lines. On line zero the full mark has equal signs at its first two points by membership in `SPECIAL[-12,1]`. The checker uses an $E$ in slot zero and that $F$ in slot 32. Their $z$ values are $3,-4$ and their unrotated point charges agree. Both examples finish by placing the three auxiliary grids on unused lines and checking all balances and total support size.

A mask bit at cell $j$ of slot $p$ on line $g$ stands for coordinate $28(64g+p)+j$.

Every retained support $S$ has $10KB+B+108+3=r$ cells. Solve an arbitrary system on $M_S$ using the local trees and then the group corrections. Complete the remaining point discrepancies by giving the omitted point the negative sum of the others. In reverse readiness order, zero the sum of discrepancies in each non-giant component with its wide direction. Divide by the nonzero integer sum on that component. Changes outside the component affect only earlier components. The remaining discrepancies now sum to zero on each tree, including the giant. Route them along forest edges by signed cut sums divided by their nonzero incidence multipliers. Finally solve the three part discrepancies using their separate $J$ directions of unit slope. Thus the square matrix is invertible.

For a unit right side the local solve has entries bounded by one in at most one grid. The group correction has amplitude at most six in at most one group. The sum of discrepancies on any point subset has absolute value at most $1+14(1+6)=99$ since only fourteen cells per grid contribute to colors. For a subset containing the omitted point use its complement. The code checks that each primitive direction has point vector of absolute sum at most four before grouping by color. Thus a wide direction has absolute sum at most twelve. Each elimination multiplies the bound on subset sums by at most $1+12<20$. Every marked direction therefore needs coefficient at most $99\cdot20^{18}$. Its cell entries are bounded by three, and the marked directions have disjoint slots except under the three-$E$ rule. With a zero-color slot the two directions use at most one each there. The triangle calculation above also gives the bound three for the sum of absolute entries. Before the part solve this gives a cell bound $D_0=7+3\cdot99\cdot20^{18}$. Each remaining discrepancy has magnitude at most $1+rD_0$. Adding the unit-entry corrections in disjoint slots gives an inverse entry bound $1+(1+r)D_0$, giving $\|M_S^{-1}\|_2\le h$ by the Frobenius norm.

For eleven cells the local kernel has a unique primitive integer direction up to sign, with absolute $Z$ slope distinguishing $E,H$ and the zero-slope case. In the latter case the color slope separates $F$ from $J$. For $E,H$ orient by positive $Z$ slope. The nonzero set of the combined direction is intrinsic. With three $E$ slots a zero color vector singles out the first construction and the others give the two pairs. Otherwise the three sides determine the canonical pair of edges used by the generator. An $H$ always goes with the only $E$ on its line. For twelve cells the local kernel intersected with zero $Z$ slope is one-dimensional and determines the pair too. Consequently the support identifies all marks and the forest. It also identifies the assignment of wide marks to components. Order the non-giant components by any successful readiness order and put the assigned marks in the same order. The matrix indicating which components each mark meets is triangular with diagonal ones. Its only perfect matching is the diagonal. This recovers the entire intersection in each case, including the extra indices in the split code. A pivot used in counting below is never part of a generated entry. The generator tests readiness without listing orders. Invertibility forces identical reference masses on repeated supports. The program checks uniqueness of $(\mathrm{mask},z,w)$ in $V$, across all $E$ lists, and for $F$ and $H$ within each multiplier. The $E$ entry fixes the multiplier when needed. The $P$ masks are unique directly and determine their recorded multiplier and the $J$ masks are unique within each multiplier.

## Count before the charge tests

Let $D=64\cdot103680\cdot80640^{63}$. Write $W$ for the count of a line's choices divided by $D$ before selecting any $J$ slots or testing balances. In `weight`, `place` counts ordered placements by rotation. At every step multiply the number of free positions of that rotation by the catalogue size. Under the separate rule the $F$ slots are placed first and $64-a$ positions remain for $E$ when there are $a$ marks. For $P$ place it first and count the remaining $F$ slots at the recorded multiplier. Multiply by 80640 in the common numerator with denominator $64\cdot103680\cdot80640^a$, because this option leaves one more ordinary slot. The three-$E$ rules use `place` on the three sublists in role order. For the triangle give each path on those vertices one third of the count. Indeed replacing the two forest edges by either other path preserves acyclicity and all components, hence readiness and all intersection conditions. Other lines and all balances are unchanged and that line has no auxiliary slot. For any number $t$ of triangle options, the $3^t$ path descriptions each have weight $3^{-t}$ and exactly one is generated. The assignment of special components used below depends only on component sizes and sets, so this sharing also preserves its weight. We can therefore count with these fractional weights, choosing line tuples independently in proportion to weight once the forest, marks and auxiliary lines are fixed.

For the joint rule `pair_check` groups positions by rotation and sign, with eight slots per class. Two prescribed classes give 64 ordered placements, or 56 for equal classes. The table `JOINT` sums over compatible slopes and signs at fixed rotations and multiplier. Remove both positions in `place` for the remaining marks. For one mark the joint rule contributes $253/7200$ per pair, $241/4800$ per triple and $199/1200$ for the full set. A lone pair gets an additional $5184/103680$ from $P$. Write
$$
w_2=1841/240+253/7200,\qquad w_3=1321/4800,\qquad w_4=1279/1200.
$$
These are the full single-mark weights. For a split mark use $w'_4=3/10$, since the separate contribution $w_4-199/1200=9/10$ is divided by three. On a split line place the pair slots first, then the full slot (384 choices at any position) and the $E$. Use $w'_4$ for this mark in the product below. For $b$ forest edges and $f\in\{0,1\}$ wide marks, the checker enumerates every allowed set of marks and verifies
$$
W\ge \left(\prod_{e\text{ marked}} w_{|e|}\right)
(1.01)^{\mathbf1_{b=2,f=0}}(0.953)^{\mathbf1_{b=3}}(0.96)^{bf}.
$$

Let $X$ count pairs of forest edges on one line, and $Y_c$ pairs of a forest edge and a wide mark on one line. Let $T_c$ be the number of lines with three tree edges. For the three auxiliary selections take out a factor
$$
P_*=(n_0\,63\cdot11520/80640)^3.
$$
This would be exact if all lines were unmarked. A single pair gives a fraction at least $(62/63)(88/89)>0.97$ of its nominal contribution, by the relative weight of the separate option in `weight`. Two pairs retain at least $(61/63)0.95>0.90$ since all alternatives have combined proportion at most 0.05 by `weight`. A wide mark or three pairs make a line unavailable. Write $d_b$ for the sum of the fractional shortfalls in part $b$. With $R=N-1=108$,
$$
\sum d_b\le k+0.03(R-k)+0.1X+T_c,\qquad
\sum d_b\le k+(R-k)/2\le63.
$$
The latter holds since each line without a wide mark loses at most half its number of pairs. By $-\log(1-x)\le x/(1-x)$ the factor remaining after $P_*$ is at least $\exp(-(k+0.03(R-k)+0.1X+T_c)/264)$.

### Probability of successful attachments

For the count choose a uniform pivot in each non-giant component. Each pivot has 36 lines and on each can choose three triples and one full set containing it. Sample independently in proportion to the usual single-mark weights, of total $A=36(3w_3+w_4)$ per pivot. Given a line, each particular other point is omitted with probability $s=w_3/(3w_3+w_4)$. Thus any particular point other than the pivot is required with probability $u=(1-s)/36$.

For $k>0$ designate one largest non-giant component $D$ of size $l$ before uniformly labeling the abstract components. In a tie one can choose uniformly among the tied components. Require a single hit at each component other than $D$. For $D$ let $h$ be the number of hits of its assigned mark on $D$. Reject a mark contained in $D$. Otherwise retain it with probability $1/h$, multiplied in the split case by $\rho=w'_4/w_4$. Thus when counting rooted components the $h$ possible pivots count the intersection only once and the split weight is correct. Averaging the designation in a tie can only decrease the count relative to allowing any one tied component a multiple hit.

Write $r'=j-l$. Given $v$ ready vertices outside $D$ chosen without reference to the labels, the probability of successful attachment of $D$ including retention under uniform labeling is
$$
H(v)=3s\frac{\binom v2+(l-1)v/2}{\binom R2}
+(1-3s)\frac{\binom v3+\rho(l-1)\binom v2/2+\binom{l-1}2v/3}{\binom R3}.
$$
Indeed, conditional on the pivot label and its mark, distribute the other labels uniformly. Among the other marked points choose zero, one or two from the remaining $l-1$ vertices of $D$ and the rest from the ready vertices. The respective retention factors for full marks are $1,\rho/2,1/3$. For triples the factors are $1,1/2$. Interpolate $H$ linearly between integers. It is convex by the successive differences of the binomial coefficients and the nonnegative coefficients.

We use the following parent comparison for any collection of small components of total size $t$ with $(t-1)u<1$. Treat its complement as already ready, or as one or more roots. Replace the dependencies of each component in the collection other than $D$ in turn by one parent. When $D$ is still awaiting attachment keep its own rule, including its retention coin. Give each other component in the collection of size $v$ probability $vu$, the component itself probability $(v-1)u$ for its own size $v$, and the ready root probability $1-(t-1)u$.

To see why this can only reduce success, fix all other choices. If declaring this component ready immediately would not suffice, success is impossible. Otherwise run the process with this component withheld until it stalls. Let $U$ be all remaining unready components, including the withheld one. Success requires and suffices that its dependencies avoid $U$. The pivot itself cannot occur among its other required points. Thus the failure probability is at most $u(\sum_{C\in U}|C|-1)$ by a union bound. The replacement attains this upper bound. This also applies with $t=j$ when $D$ retains its own mark and only the other components undergo replacement.

With $d$ replaced components and a single ready root of probability $c$, successful parents form a tree directed to the root. Its probability is $c(1+u)^{d-1}$ for $d\ge1$. The Prüfer code gives this by summing products of off-diagonal destination weights, whose total including each component's full weight $vu$ and the root once is $1+u$. Each exponent is the degree less one plus the root indicator.

For $(j-1)u<1$ and $k>1$, replace all but $D$ with $t=j$. Stop the parent paths when they hit either the giant or $D$, with respective weights $a=1-(j-1)u$ and $b=lu$. Merging the two roots, all paths reach a root with probability $(a+b)(1+u)^{k-2}$. Conditional on the merged tree, each edge to that root independently chooses the giant with probability $a/(a+b)$. Thus the expected number of vertices ready without $D$ is $i+r'a/(a+b)$. These parent rules depend only on sizes. After uniformly labeling, the ready set conditional on its size and the special pivot label is uniform outside the pivot. The special mark succeeds if it passes the retention rule and all of its points outside $D$ lie in the ready set. Conditional on the ready size, the ready vertices and the other $l-1$ members of $D$ are disjoint uniform sets, so the success probability is given by $H$ above. By convexity a lower probability is
$$
p_0=(a+b)(1+u)^{k-2}H(i+r'a/(a+b)).
$$

Otherwise require $D$ to attach directly to the giant. This gives $p_0=H(i)$ for $k=1$. For $k>1$ and $(r'-1)u<1$ use $p_0=H(i)(1+u)^{k-2}(1-(r'-1)u)$ by treating $D$ and the giant as ready, then applying the comparison with $t=r'$. Discard the other cases.

Two pivots select the same line with probability $1/36^2$. On actual success at least one must then omit the other. Subtract $\binom{k}{2}2s/1296$ from $p_0$, round down to a multiple of $10^{-12}$ and replace negative bounds by zero. For $k=0$ use one.

### Overlaps and forest sum

For each $j,k$, let $D_{jk}$ count forests on $j$ labels with $k$ rooted trees of size at most 54. For $D_{00}$ use one. The table `F` incorporates sizes $l=1,\ldots,54$ in order. Adding $r$ trees of size $l$ multiplies the previous count on $j-rl$ labels with $k-r$ components by
$$
\frac{j!}{(j-rl)!(l!)^r r!}(lT_l)^r,\qquad T_l=l^{l-2},\quad T_1=1.
$$
This chooses disjoint label sets without ordering the new trees and counts a rooted tree on each. Descending $j$ uses the previous table for the smaller argument. New terms with $r>0$ have maximum size exactly $l$. Use the average $p$ of the preceding rounded success bounds weighted by these counts, assigning zero to $l\ge i$ and discarded cases and dividing by all $D_{jk}$. This counts only strict giants on success. Every smaller component of such a forest has size at most 54. Skip zero averages.

For fixed component sizes choose a uniform labeling, a uniform tree in each component, uniform pivots and then the marks as above. Averaging over those sizes and conditioning on success with distinct lines and a strict giant,
$$
\begin{aligned}
\mathbb E X &\le x_* = 4+2(j-k)/i+\left(3j/107+2\binom{j-k}{2}/(107\cdot106)\right)/p,\\
\mathbb E Y_c &\le y_* =k\left(6/i+\big(6j/(108\cdot107)+6s/108\big)/p\right)+\mathbf1_{k>0}\frac{3}{108p}.
\end{aligned}
$$

In a uniform tree of size $l$, one edge has probability $2/l$ and two given incident or disjoint edges have joint probabilities $3/l^2$ or $4/l^2$. This follows by contracting prescribed edges and summing endpoint choices by the Prüfer code, since a contracted component of size $d$ contributes $d$ choices per incident edge. The internal trees remain uniform under conditioning on labels, component sets, pivots and successful marks.

Within the giant there are at most $2\binom i2$ incident candidate pairs on one line and $\binom i2/2$ disjoint ones, since an edge has at most four incident partners and one disjoint partner on its line. This gives the term 4. Each of the $j-k$ small edges has at most one possible giant partner. For small edges alone, before conditioning the expected number of incident pairs is at most $3j/2$ by the tree formula. Under random labeling, incident pairs share a line with probability $2/107$ and disjoint pairs with probability $2/(107\cdot106)$. Divide these contributions by $p$ to condition.

For $Y_c$ consider one pivot. Of the three pairs among the other three points on its line, each has probability at most $2/i$ of being a giant tree edge even after conditioning, since readiness and line choices do not inspect internal tree edges. Before conditioning, the expected number of small-component tree edges among those three pairs is at most $3j/\binom{108}2$ by uniform labeling of the other 108 vertices given the pivot. For an incident tree edge on this line the other endpoint must be omitted from the mark on success except at the distinguished component. Each of the three other points has probability at most $2/108$ of being adjacent to the pivot, by its expected tree degree, and the omission probability is $s$. At the distinguished component an included neighbor requires a multiple hit, with retention probability at most one half. This adds at most $3/108$ before conditioning. Divide these unconditional bounds by $p$.

A line containing three tree edges must have all four points in one tree. Given four vertices of a uniform tree of size $v$, the probability of this event is $16\cdot4/v^3$ by the same contraction argument, summing over 16 trees on the four points. At most $\binom i2/6$ lines are inside the giant. For a smaller component of size $v$, the probability a given line is inside it before conditioning is $(v)_4/(N)_4$, using falling factorials. Summing with $(v)_4\le v^4$ gives
$$
\mathbb E T_c\le t_*=\frac{16}{3i}+\frac{64Bj}{(N)_4 p}.
$$

Let $Z_2$ count lines carrying exactly two tree edges and no wide mark, before selecting auxiliary lines. Put
$$
P=\max(0,4B-108j+\binom j2-4k),\quad I=\max(0,B-36j-k).
$$
At least $P$ triples and $I$ complete lines lie inside the giant on lines free of wide marks. Indeed a line with $d$ vertices outside the giant contributes $\binom{4-d}3\ge4-3d+\binom d2$ triples. Sum using the 36 incidences per vertex and unique lines for pairs. Each triple supports three candidate incident edge pairs, and each full line three disjoint pairs. Their probabilities in the giant tree remain $3/i^2$ and $4/i^2$ conditional on all the attachment data. Remove three pairs per line with three edges. Hence
$$
\mathbb E Z_2\ge z_* = \max(0,(9P+12I)/i^2-3t_*).
$$

The Fourier argument retains a further factor $e^{-0.0029(X+Y_c)-0.0035k}$. Collect the losses using
$$
L_{jk}=(1/2640+0.0029)x_*+(4/96+0.0029)y_*+
(47/953+1/264)t_*+(k+0.03(R-k))/264+0.0035k.
$$
Use $\log(1.01)\ge1/101$. Jensen's inequality for the exponential applied to the combined log bound, together with $-\log(1-x)\le x/(1-x)$, gives a conditional average correction of at least $e^{-L_{jk}+z_*/101}\ge(1+z_*/101)e^{-L_{jk}}$. Thus the count before charge tests, weighted by the indicated Fourier factor, is at least $P_*D^B$ times `forest_bonus`, which bounds the following sum from below,
$$
\sum_{k=0}^{18}\sum_{j=k}^{79}\binom Nj T_{N-j}D_{jk}\,w_2^{108-k}A^k p\,(1+z_*/101)e^{-L_{jk}}.
$$
In this formula $z_*/101$ and $L_{jk}$ stand for their rounded values. The code rounds $z_*/101$ down and $L_{jk}$ strictly up on a mesh of $10^{-10}$. Terms with rounded $L_{jk}>10$ or $p=0$ are discarded.

## Joint Fourier count

Fix a successful forest, marks and the three lines selected for $J$. For the analysis only, count a $J$ as one extra mark and treat it as wide for moment bounds. Thus $a$ now counts effective marks, at most three on a line, with at most one wide. First impose only the $z,w$ tests. Independently on each line choose in proportion to weight among the tuples counted before the charge tests. Use one angle per point with angle zero at point zero. Integrate the others with measure $d\theta/(2\pi)$ on the circle. For each line define

$$
F(\theta)=\frac1\pi\int_{-\pi/2}^{\pi/2}
\mathbb E\exp\left(i t(1+\sum z)+i\theta\cdot\sum w_{\rm oriented}\right)\,dt.
$$

Here $\theta$ on the right is restricted to the four points of this line. The first frequency is always even, so this integral tests its vanishing exactly. Swapping the two halves of the slots preserves all mark tests and negates every oriented color charge. Thus $F$ is real. Orthogonality of the other integer frequencies shows that the probability of passing all tests is the integral of $\prod F$.

Write

$$
v_0=172/7,\qquad C=64v_0/2,\qquad g=(\pi C)^{-1/2},
\qquad c_a=C-(1+a)43/3.
$$

The code uses $G\le g$ by rounding down. We give bounds uniform in this choice. Conditional on exceptional types, multiplier and positions, all ordinary slots are independent and uniform. So are the separate exceptional slots except for the joint $E,H$ test. For this option condition on the two positions, multiplier and prescribed mark, averaging over all compatible choices at those positions. With three $E$ slots use the independent sublists conditional on their roles. On a plain line with no effective marks we can mix the multipliers before taking the exceptional expectation.

### Ordinary characteristic function

For ordinary $u$ the program verifies symmetry under negation and every permutation (adjacent swaps suffice), even entries, zero sum and squared norm at most 96. For a coefficient vector $y$ subtract its mean first. Then

$$
q=\mathbb E(u\cdot y)^2=\tfrac{43}3\|y\|^2,\qquad
m_4(y)=\mathbb E(u\cdot y)^4
=\tfrac{22108}{35}\|y\|^4-\tfrac{7684}{15}\sum y_j^4
\le \tfrac{11}4 q^2.
$$

Indeed symmetric homogeneous polynomials of degree four on the zero-sum subspace are spanned by the fourth power sum and the squared second power sum, by the power sum basis. The checker evaluates two independent examples for the fourth moment. The quadratic identity also follows by symmetry and either example. The last inequality uses $7\sum y_j^4\ge\|y\|^4$.

For one slot let $x$ be the four point angles after subtracting their mean, undoing the rotation and applying the slot sign. Put $R_x=\|x\|^2$, $s=t^2+R_x$. With positions numbered from zero the coefficients before centering are $(x_0+t,x_1+t,x_2+t,x_0,x_1,x_2,x_3)$. Thus

$$
q=\tfrac{43}3\left(2s-\tfrac87(x_3+t/2)^2\right),\qquad
\tfrac{86}7 s\le q\le\tfrac{86}3s.
$$

Here $x_3^2\le3R_x/4$. Summing over all 64 orientations gives $\sum q=2Cs$, including the hypothetical ordinary terms at exceptional positions.

The ordinary characteristic function $V(y)$ is real. Reduce coefficients modulo $\pi$ since ordinary entries are even. If any pair has circular distance $d\ge0.255$, averaging its two possible orders gives

$$
|V(y)|\le (18+14|\cos d|+11|\cos 2d|+16|\cos 3d|+25|\cos 4d|)/84\le0.79.
$$

The weights are the checked frequencies for absolute differences $0,2,4,6,8$. On each interval $[j,j+1]/1000$ from 255 through 1570, `global_decay` uses the midpoint Taylor polynomial through degree 31 with error at most $|hd|^{32}/32!$ at the midpoint, and adds $h/2000$ for the variation of $\cos(hd)$.

When two disjoint matched pairs have the same circular distance $d\ge0.255$, average over both swaps. The absolute expectation is bounded by the average product of the two absolute cosine factors, at most the mean square for one factor by Cauchy–Schwarz. The same interval computation with squared upper bounds gives $0.71$.

If every distance is below 0.255 the seven coefficients have consistent lifts of diameter below $0.255$ (lift relative to one coefficient). Their centered squared norm is at most $(12/7)0.255^2$ by convexity on the box, maximizing at a corner. Thus $q\le1.61$ and
$$
0<1-q/2\le V(y)\le 1-q/2+11q^2/96.
$$
Up to $q=0.46$ this upper bound is at most $e^{-q/2}$ by the cubic Taylor lower bound on the exponential. From there to 1.61 both endpoint values are below $e^{-0.23}$, so convexity suffices.

### Exceptional moments

The exceptional phase includes $+t$ once. Write $H$ for its raw second moment conditional on positions, multiplier and roles. With $f$ indicating a wide mark (including $J$ here), use
$$
H\le h_{af}s,\qquad h_{af}=27+31a+7f
$$
except for three $E$ slots where we use 121. The bounds come from raw moment matrices on $(z,w)$ with one added to $z$ for the primary role. The checker verifies matrix bounds by symmetric elimination. The table gives upper bounds, with norms for the Euclidean metric. All hold at fixed multiplier. The joint row is checked by `pair_check` for every prescribed mark and pair of position classes by expanding the outer product of a sum after binning by slope.

| Role | Matrix norm | Squared first coordinate in expectation | Spatial trace | Norm of mean |
|---|---:|---:|---:|---:|
| $E$ | 27 | 21.3 | 70 | 1.5 |
| Pair $F$ | 30 | 25 | 62 | 0.15 |
| Wide $F$ or $J$ | 37 | 31 | 79 | 0.15 |
| $P$ | 43 | 33 | 80 | 3.2 |
| Joint $E,H_m$ | 58 | 38 | 133 | 3 |

Signs and rotations preserve the bounds. For $E$ with separate slots the cross terms cost at most $2a(1.5)(0.15)+a(a-1)0.02$ in each bound on second moments, by independence and the checked squared mean bound 0.02 for $F,J$. For either of the last two primary roles we add $a-1$ pair slots, so the cross terms cost at most $2(a-1)(3.2)(0.15)+(a-1)(a-2)0.02\le a-1$. This proves the stated matrix bounds. For $a>0$ use
$$
z_{af}=21.3+25.5a+6f,\qquad U_{af}=70+63a+17f
$$
as upper bounds on the first diagonal entry and spatial trace after averaging the choices. For a single ordinary pair mark improve $z_{10}$ to 44.4. For the separate rule `check_moments` sums the exact second moment of $1+z_E+z_F$ over all four rotations of $F$ and all multipliers weighted by the two list sizes. There are equally many choices of position for $E$ in each case. The other two options satisfy this bound directly. On plain lines use $z_{00}=302/15$ and $U_{00}=64$ from the combined $E$ pool.

For both three-$E$ alternatives, `triangle_check` computes the conditional covariances and means of the three independent roles for every multiplier and position class, including $+1$ once on the first role, which may now be a side of the triangle. In units with denominator $(l n r)^2$ for the three list sizes, the raw moment matrix is the sum of their covariances plus the outer product of their summed mean. A common signed rotation preserves the bounds and puts the first slot in class zero. All choices of the remaining two distinct pairs are checked. When these pairs share an endpoint the checker also tries their missing triangle side as the first role. The raw matrix is bounded by $121I$, its first diagonal entry by 65 and its spatial trace by 249. Thus $z_{20}$ still suffices. Since `weight` bounds the combined share of these alternatives by $1/36$, replace $U_{20}=196$ by 198 for the average. The lower bound on the small interval below works even for $h=127$, checked at $(a,f)=(3,1)$.

## Upper bounds away from the origin

First reduce point angles modulo $\pi$. If a line has two reduced points at distance at least 0.255, all ordinary slots give modulus at most $e^{-0.23}$ since the last four columns use all colors. Otherwise take coherent lifts of the four points and center them. If $|t|\ge0.255$ the matched columns at distance $|t|$ give the same bound. For smaller $|t|$ the seven displayed coefficients have diameter at most 0.51, so their ordinary distances are circular distances. Together the previous estimates give a bound $\exp(-\min(q/2,0.23))$ in this case, even if a coefficient pair already triggers the modulus bound.

If no term is capped, the product over ordinary slots is bounded by $e^{-c_a s}$. If some term is capped, $s\ge0.46/(86/3)$. Since all $q\le (86/3)s$, summing the capped exponents over the 64 slots gives at least $0.23\cdot64\cdot6/7$ by scaling all the $q/2$ down by $0.46/((86/3)s)$. Remove at most $1+a$ slots. For $s\ge1/25$ every term is capped by the lower bound on $q$. Thus the contribution of all capped cases to the line integral divided by $g$ is at most

$$
\epsilon_a=\frac{0.4 e^{-0.23(64\cdot6/7-1-a)}/\pi+e^{-0.23(63-a)}}{g}
\le0.00011.
$$

The first interval has length at most 0.4 in $t$. The bound covers the large distance cases as well. For the uncapped part, extending the Gaussian integral to the line gives $\sqrt{C/c_a}\,e^{-c_a R_x}$ in the same units. For $|t|>d$ one may instead use $e^{-c_a R_x}J(c_a,d)$ where

$$
J(b,d)=e^{-bd^2}/(\pi bdg).
$$

This follows by inserting $|t|/d$ in the tail integral. The functions `eps` and `mills` round these bounds up.

### Other lifts and the complete graph

Let $D_2=0.0051$ and let $d_{ij}$ denote reduced circular distances. Define $r'=\tfrac14\sum_{i<j}\min(d_{ij}^2,D_2)$ on one line. Then $r'\le0.00765$ and $r'\le R_x$ for coherent lifts. When the reduced points are close, the original angles differ from those lifts by multiples of $\pi$. Call the line mixed if these multiples have different parities. We claim

$$
|F|\le g\sqrt{C/c_a}\, e^{-708r'}
\begin{cases}0.383&\text{mixed, no wide forest attachment},\\
0.48&\text{mixed, wide forest attachment},\\1.00012&\text{otherwise}.\end{cases}
$$

For the unmixed bound use $c_a>728$ and maximize $e^{-20r'}+0.00011 e^{708r'}$ at the two endpoints by convexity. If the line has no coherent close lifts the capped bound alone suffices for either choice.

For a mixed line take a separate $E$ slot, fixing the other exceptional placements and multiplier. Let $\eta$ be $(-1)$ to the sum of the selected coordinates of $w$. The checker bounds the pair $(|\mathbb E\eta|,\|\mathbb E[\eta(z+1,w)]\|)$ by $(0,0.53)$ for two versus two, $(0.44,1.7)$ for singleton color 3 or its complement, and $(2/15,1.1)$ otherwise. For bounds $(A,D)$ the constant and linear Taylor terms together have modulus at most $\sqrt{A^2+D^2s}$ because the first is real and the second imaginary. The quadratic remainder costs at most $13.5s$. For $A>0$ use $\sqrt{A^2+D^2s}\le A+D^2s/(2A)$, giving $A+19s$ altogether. Average over at least 61 equally likely $E$ positions, at most 16 putting the singleton at color 3. This gives $0.216+19s$, also valid for the two versus two split by $0.53\sqrt{s}\le0.216+5.5s$.

Use the common uncapped ordinary envelope extended to all $t$. Its normalized Gaussian has second moment $1/(2c_a)\le1/1456$. With $y=R_x+1/1456$ the multiplier of $e^{-708r'}$ after including the capped error and taking out $g\sqrt{C/c_a}$ is at most

$$
(0.216+19y)e^{-728R_x+708r'}+0.00011 e^{708r'}.
$$
Use $r'\le\min(R_x,0.00765)$. The checker bounds this by 0.35 up to 0.00765 on intervals of width $10^{-4}$ using the lower endpoint for the decaying factor and upper endpoint for increasing terms. Above that cutoff the first term with fixed $r'=0.00765$ decreases by the derivative check in `tails`. Use the unsplit envelope for all alternatives to the separate rule. The checker bounds their total fraction by 0.05 on a line without a wide mark and 0.19 with one, giving $0.95(0.35)+0.05(1.00012)<0.383$ and $0.81(0.35)+0.19(1.00012)<0.48$. The $J$ placements use only the separate rule.

Multiply the envelopes. The square root factors times $1.00012^B$ are at most
$$
P_0=1.00012^B(C/c_0)^{(B-40)/2}(C/c_3)^{40/2}
$$
by convexity of $-\log c_a$ and $\sum a=111\le120$. The exponent now uses every pair exactly once, with coefficient 177.

For precision about the lifts, integrate on the circle of length $\pi$ with measure $dx/(2\pi)$ and sum over both lifts of each variable except the pinned point. On a region of reduced diameter at most $\sqrt{D_2}$ all lifts relative to zero are coherent. For a split with smaller part $i$ there are $\binom{N}{i}$ choices since the pinned lift is fixed. At least $\lceil i(N-i)/4\rceil$ mixed lines are needed to cover crossing pairs, with denominator 3 for $i=1$. Thus `par` bounds the sum of mixed weights for all nonconstant lifts. In this sum we allow a further factor $(0.48/0.383)^{18}$ to cover the at most 18 wide forest attachments. The three extra $J$ slots use only the separate rule. For arbitrary reduced configurations the same sum including constant lifts is at most $1+\texttt{par}$. Indeed the local parity labels may now have fixed offsets depending on the line. For this comparison bound each relative weight by $b+(1-b)\mathbf1_{\rm locally\ constant}$ with $b=0.383$ or $0.48$ according to the mark type, after taking out the common factor $1.00012$. Expand the product. Each term counts solutions of binary difference equations with fixed offsets. This number is zero or exactly the homogeneous count, which proves the upper bound. For widely separated lines one may use any fixed offsets.

For $n'$ points with one pinned, the full real Gaussian integral of $e^{-b\sum_{i<j}(x_i-x_j)^2}$ in the same measure is
$$
M(n',b)=\left((4\pi b)^{n'-1}(n')^{n'-2}\right)^{-1/2}.
$$
The reduced matrix $n'I-\mathbf1\mathbf1^T$ has eigenvalues 1 and $n'$ with multiplicities 1 and $n'-2$. This gives the formula and bounds the integral at diameter at most $\sqrt{D_2}$ from above.

For larger diameter remove one pair at distance above $\sqrt{D_2}$. Each remaining vertex has two distances to that pair whose sum is at least $\sqrt{D_2}$, hence their capped squared sum is at least $D_2/2$. This costs at most $A(n')=\binom{n'}2 e^{-(177/2) D_2(n'-2)}$ including the choice of the pair. The remaining integral can again be taken with one point pinned by translation invariance, dropping any extra total measure factors at most one. If needed repeat twice. For the remaining 103 points take the geometric mean of the 103 star products, each spoke raised to power $t=103/2$, since each pair occurs twice. The arithmetic mean dominates it, and integration of one star separates over the 102 spokes. Each spoke integral is at most $(4\pi\cdot177t)^{-1/2}+e^{-177tD_2}$ by extending the Gaussian part to the real line.

Consequently, in units $g^B M(N,C/4)$, the absolute contribution from larger diameter or nonconstant lifts is at most `tails()`. It divides the following expression by $M(N,C/4)$ and rounds outwards.

$$
P_0\left[\texttt{par}\ M(N,177)+(1+\texttt{par})A(N)
\left(M(107,177)+A(107)\left[M(105,177)+A(105)\left((4\pi\cdot177t)^{-1/2}+e^{-177tD_2}\right)^{102}\right]\right)\right].
$$

## Lower bound for the constant lift

On the remaining region choose lifts of diameter at most $\sqrt{D_2}$ about the pinned zero. Then $R_x\le D_2$ on every line, by the variance bound for four numbers in an interval. We first prove that each line integral is positive there. The ordinary factors are real and the real part of the exceptional expectation is at least $1-H/2$. For $|t|\le0.09$ all these lower bounds are positive, using $h_{af}\le127$. For $|t|\le0.03$ the exceptional bound exceeds $1/2$ and $q/2<0.11$. Since $1-u\ge\exp(-u/(1-u))$ for $0\le u<1$, the ordinary product is at least $e^{-Cs/0.89}$. Integrating over this smaller interval and dividing by $g e^{-728R_x}$ gives at least
$$
\frac{0.03}{\pi g}\exp\left(-C(D_2+0.03^2)/0.89+728D_2\right).
$$
The function `positivity` checks that this exceeds $J(728,0.09)+\epsilon_3 e^{728D_2}$, an upper bound on the absolute outer part in the same units. This justifies discarding any portion of this angular region in a lower estimate.

Restrict now to the core $R_x\le r_0=0.0012$ on all lines. In real coordinates these inequalities already force every pair distance at most $\sqrt{2r_0}<\sqrt{D_2}$. On each line first retain $|t|\le d_a=(13-a)/100$ and take the real part. Call this truncated integral $I$. It is at least $g/5$. In fact on $|t|\le d_0'=0.03$ we have $q/2<0.031$, so with $c_*=1000/969$,
$$
I\ge \frac{2d_0'}\pi(1-c_*C(d_0')^2/3)e^{-c_*Cr_0}
(1-h_{af}(r_0+(d_0')^2)/2).
$$
This integrates $e^{-c_*Ct^2}\ge1-c_*Ct^2$, and up to $d_a$ the omitted integrand is nonnegative by $q<0.53$ and $h_{af}(r_0+d_a^2)<2$. Thus $F\ge(1-\rho_a)I$ using $\rho_a=5(\epsilon_a+J(c_a,d_a))$ for $a=2,3$.

For $a\le1$ the real integrand stays nonnegative through $|t|=0.165$ since $h_{af}\le65$. From there through $0.255$,
$$
0.58\le v_0t^2-(344/21)|t|\sqrt{3r_0/4}\le q\le(86/3)(t^2+r_0)<2.
$$
The quadratic lower bound is increasing there as a function of $|t|$. The ordinary factor is positive and at most 0.76 by the quartic estimate at the endpoints of $[0.58,2]$ and convexity. For larger $|t|$ use the two disjoint matched pairs, since their coefficient differences equal $t$. Thus for these lines take
$$
\rho_a=5\left(0.76^{63-a}\,2(0.255-0.165)/\pi+0.71^{63-a}\right)/G.
$$

### Logarithmic losses

Compare with $e^{-Cs}$ for the full set of 64 ordinary slots. For a retained ordinary slot the log loss relative to $e^{-q/2}$ is at most
$$
q^2/8-m_4/24+q^3/24-qm_4/48+(1+q/2)m_6/720+q^4/(64(1-c/2)),
$$
where $c=0.53$, and $m_i$ are phase moments. The cosine bound through degree six improves $1-q/2$ by at least $m_4/24-m_6/720$. For positive improvement, the gain in log is at least this increment times $1+q/2$, since $(1+q/2)(1-q/2+11q^2/96)\le1$ on $[0,c]$. For a negative increment use the original cosine bound. Expand $-\log(1-q/2)$ through degree three and bound the remaining series by $q^4/(64(1-c/2))$. The displayed polynomial is nonnegative even off the core, since it dominates $q^2(1/96-q/64+q^2/64)$ by the fourth moment bound. Thus we can charge it on each retained ordinary slot (at most 63 per line) and average it under an unrestricted Gaussian for an upper bound after dividing by the retained probability.

At exceptional positions subtract the missing ordinary terms $\sum q/2$ from this loss. For the exceptional expectation itself, with $y_a=r_0+d_a^2$, the bound from the negative log series is
$$
-\log(1-H/2)\le H/2+h_{af}^2 s^2/8+
\frac{h_{af}^3 s^3}{24(1-h_{af}y_a/2)}.
$$
These inequalities are pointwise for the stated conditional laws. Average the exponentials of the negative losses over the choices of positions, roles and multipliers using their pre-test probabilities. For joint pairs keep the two slots and multiplier fixed and use the joint expectation checked in `pair_check`. For three $E$ slots substitute 121 for $h_{af}$ throughout the pointwise estimates.

When $a=0$, subtract also the fourth phase moment of the exceptional slot divided by 24 and add its sixth moment divided by 720. This is valid by the same cosine improvement, since a positive increment in the real part up to 1 increases the log by at least that increment.

### Gaussian averages

The comparison product is
$$
\exp\left(-C\sum_{\rm lines} t^2 - (C/4)\sum_{i<j}(x_i-x_j)^2\right),
$$
since $4R_x$ equals the sum of six squared pair differences on a line. Its integral over the real spaces, with the above measures, is $g^BM(N,C/4)$. Under the corresponding probability law the $t$ variables are independent centered normals of variance $T_2=1/(2C)$. The centered four-vector on a line has covariance $X_2 I$ on its three-dimensional zero-sum subspace, $X_2=4T_2/N$. Indeed one can start from independent point normals of variance $X_2$ and subtract the pinned coordinate, which gives the inverse reduced quadratic form. Centering within a line removes this common translation.

The core excludes probability at most
$$
\delta=32 B e^{-0.45 r_0/X_2},
$$
by the union bound and $\mathbb E e^{0.45R_x/X_2}=10^{3/2}<32$ from the Gaussian integral. Each $t$ truncation excludes at most $l_a=J(C,d_a)$. Under the joint restriction, the marginal of a line depends only on the common core event and its own $t$ restriction by independence. Thus nonnegative local expectations increase by at most the factor $1/((1-\delta)(1-l_a))$. By integration by parts the conditional second moment of $t$ is at least
$$
T_{\min,a}=T_2\left(1-\frac{2d_a e^{-Cd_a^2}}{\pi g(1-l_a)}\right).
$$

Here are the moments used in `center`. Put $M_k=\mathbb E s^k$. The function `moment` expands the binomial, using $\mathbb E t^{2i}=(1\cdot3\cdots(2i-1))T_2^i$ and $\mathbb E R_x^j=(3\cdot5\cdots(2j+1))X_2^j$, from one- and three-dimensional Gaussian integration. The mean of $m_4(y)$ is the catalogue average of $3(T_2 z^2+X_2\|w\|^2)^2$, by fixing the ordinary grid first. For the quadratic form $q$ use
$$
\mathbb E q^2=t_1^2+2t_2,\quad \mathbb E q^3=t_1^3+6t_1t_2+8t_3,\quad
\mathbb E q^4\le105t_1^4.
$$
Here $t_i=\operatorname{tr}(D^i)$ for $D$ the positive semidefinite matrix of $q$ after scaling to independent standard normals. These identities follow by diagonalization and the moments of independent squared normals. The bound follows by convexity after dividing by the trace. The code `moments_of_forms` uses the similar matrix $\mathbb E[xx^T]W$ with $x=(z,w)$ from $V$ and $W=\operatorname{diag}(T_2,X_2,X_2,X_2,X_2)$. A redundant normal along the all-ones spatial axis has no effect since $w$ sums to zero.

For $v=W^{1/2}x$ put $a'=v^Tv$, $b'=v^TDv$. The fourth and sixth moments averaged over the Gaussian are $3(a')^2,15(a')^3$. For $qm_4$ and $qm_6$ respectively average
$$
3(a')^2 t_1+12a'b',\qquad 15(a')^3 t_1+90(a')^2 b'
$$
over $V$. Rotate $v$ onto the first coordinate. In the latter case, the diagonal term there uses the eighth moment 105 instead of the sixth moment 15, giving the coefficient 90. These formulas give the upper mean ordinary loss $V_c$. For $a=0$ compute $e_4,e_6$ by the same fourth and sixth moment formulas on $(z+1,w)$ over the combined $E$ lists. Conditioning retains at least $0.99 e_4$ by Cauchy–Schwarz applied for each vector, since $105(\delta+l_0)<9(0.01)^2$ and the eighth moment is $105(a')^4$.

The unconditional average of $H$ is at most $z_{af} T_2+U_{af} X_2$, using the spatial trace bounds above. Mixed terms vanish. For the missing ordinary contribution we also retain the spatial variance. The spatial quadratic part has expectation $(516/7)X_2$ and second moment at most three times the squared mean by the same convexity argument. Cauchy–Schwarz gives a loss on the excluded core event of at most $\sqrt{3\delta}<0.004$ times the mean. The mixed term has conditional expectation zero by symmetry in $t$. Thus the expected missing contribution is at least
$$
b_a\left(v_0T_{\min,a}+0.996(516/7)X_2\right)/2,
$$
with $b_0=1$, $b_1=2-1/150$ and $b_a=1+a-0.02$ for $a\ge2$. Only a $P$ slot saves one ordinary slot relative to removing $1+a$. Its proportion is less than $1/150$ for one mark and at most 0.02 otherwise by `weight`.

Apply Jensen's inequality to the exponential of the negative sum of losses under the restricted Gaussian and the pre-test choices. Include the truncation and relative factors using $-\log(1-u)\le u/(1-u)$. An upper bound on the loss per line is
$$
\begin{aligned}
L_{af}={}&
\frac{63V_c+(z_{af} T_2+U_{af} X_2)/2+R_{af}}
{(1-\delta)(1-l_a)}\\
&-b_a(v_0T_{\min,a}+0.996(516/7)X_2)/2+
\frac{\rho_a}{1-\rho_a}+\frac{l_a}{1-l_a}.
\end{aligned}
$$
Here $R_{af}=r_a(h_{af})$ with
$$
r_a(h)=h^2 M_2/8+h^3 M_3/(24(1-hy_a/2)).
$$
For $(1,0)$ replace the term $h^2M_2/8$ by
$$
h\left(z_{10}T_2(3T_2+3X_2)+133X_2(T_2+5X_2)\right)/8.
$$
Indeed $H^2\le hsH$. In the Gaussian average of $sH$ the time coordinate has fourth moment $3T_2^2$, and any unit spatial coordinate squared times the squared spatial norm has mean $5X_2^2$ by independence in three dimensions. Cross terms vanish.

For $(2,0)$ add $(r_2(121)-r_2(89))/36$ for the three-$E$ alternatives. For $(0,0)$ instead use $\mathbb E H^2/8+\mathbb E H^3/(24(1-27y_0/2))$, bounding only the denominator by $H\le27y_0$. These full Gaussian expectations use the same quadratic trace identities as for $q$, with the matrix formed from the pooled shifted $E$ lists. Indeed, given the single exceptional position, its multiplier need not be fixed since the ordinary slots have the same law for all multipliers.

On the unmarked lines adjust this by $e_6/(720(1-\delta)(1-l_0))-0.99e_4/24$ as proved above. Set $d=L_{10}-L_{00}$ and $b=L_{11}-L_{10}$. The code checks $0<b<0.0035$ and
$$
L_{af}\le L_{00}+ad+fb+0.0029\binom a2.
$$
The total number of effective marks is $R+3$ and their pair overlaps sum to at most $X+Y_c+6$ since each auxiliary slot adds at most two overlaps. Thus an upper bound on total loss is $L_*+D_*$, where
$$
L_*=BL_{00}+(R+3)d+3b+6(0.0029),\qquad D_*=0.0029(X+Y_c)+0.0035k.
$$
Since each original line has at most three marks, $X+Y_c\le R$. In particular $e^{D_*}<2$. The checker bounds $(1-\delta)e^{-L_*}$ from below by `center` using the degree eleven partial sum with $0<-L_*<2$. Take out $e^{-D_*}$ as already charged in the forest sum. The $z,w$ success probability is then at least
$$
e^{-D_*}g^B\,\texttt{lower\_mass}\,\texttt{keep},
\qquad \texttt{keep}=\texttt{center}-2\,\texttt{tails}>0.
$$
Here `lower_mass` rounds $M(N,C/4)$ down. The factor 2 on the tails allows for taking out $e^{-D_*}$.

## The three extra balances

### Conditional signs

In any one grid we can swap rows 0 and 1, rows 2 and 3, or both. `sign_checks` tests closure by mask in every list, keeping $(z,w)$ and any stored slopes fixed. It tests that the simultaneous swap negates the offset. Thus these involutions preserve the uniform law after $z,w$ success, even in the joint option. They act independently across grids. On an orbit, including multiplicities if some swaps fix a member, let $x$ be the offset and $x'$ its value after swapping the first pair. Its random value has the law
$$
\pm (x+x')/2 \ \pm (x-x')/2
$$
with independent fair signs. The checker verifies both amplitudes are integers of magnitude at most 14. The sum of their squares is at most 296. Absolute amplitudes are invariant under these swaps. In each part there are an odd number of odd amplitudes. Indeed their sum modulo two is the offset sum modulo two, and the unique $J$ slot in the part is the only grid with odd offset. An individual grid of even offset can contribute two odd amplitudes. For an ordinary grid the amplitudes are half the two absolute row differences on columns 0, 3 and 4, hence even. Their frequency table with $z$ is recomputed by `sign_checks`.

### Exceptional events

Write $V_b$ for the sum of squared amplitudes in part $b$, $V_b^{\rm ord}$ for the contribution of its ordinary slots alone, and $D_b$ for the number of ordinary slots there with an amplitude of magnitude 2. Discard the events
$$
\sum_b V_b>102.9KB,\qquad D_b<2400,\qquad V_b^{\rm ord}<10^6.
$$
Write $C_0=102.9KB$. We bound the first event jointly with both $z$ and point success. For the last six events we need only $z$ success. All bounds are uniform in the forest and the three selected lines.

For the lower tails let $v$ denote the squared amplitude sum of an ordinary grid and $d$ the indicator of an amplitude of magnitude 2. For $h=1,e^{-d},e^{-v/150}$ form the histogram $\mathbb E[h\mathbf1_{z=j}]$. The routine `tilted` bounds the largest coefficient $U(h)$ of its 60-fold convolution with upward rounding. Fix the exceptional roles, positions and entries. Each line has at least 60 ordinary slots, whose required total $z$ is fixed given the rest. For either lower-tail test use these slots alone in the indicated part. With $h=e^{-d},e^{-v/150}$ respectively the exponential Markov bounds including $z$ success are
$$
U(h)^{n_0}U(1)^{B-n_0}\,3^q,\qquad q=2400,6667,
$$
since $e<3$. Both are below $G^B10^{-300}$.

For the upper tail use exponential weights $e^{v/2400}$. Let $P_v,P_e$ bound their means for ordinary grids and for the pooled $E$ list, computed by reciprocal lower bounds on negative exponentials in `tilt_bound`. Choose $B'_0=B-R-3$ plain lines. On these, tilt the ordinary and pooled $E$ distributions. Elsewhere first bound the total variance of all exceptional slots by $296\cdot2(R+3)$, since each of the other $R+3$ lines has at most one plus its effective mark count. Tilt just the ordinary slots on these lines. Every line has at least one exceptional position, so there are at most $KB-B$ ordinary positions. An upper bound for the normalization including the Markov factor is
$$
P_v^{KB-B}P_e^{B'_0}\exp(-(C_0-296\cdot2(R+3))/2400).
$$
For precision, condition first on the exceptional placement and type choices outside the selected plain lines. In their nonnegative balance probabilities after tilting, bound the normalization by the common upper bound before averaging over these choices. This keeps the original mixture proportions among options.

A tilted ordinary law contains an unweighted fraction at least $1/P_v$. If the original modulus is bounded by $e^{-a}$ with $0\le a\le0.23$, the new modulus is at most
$$
e^{-a}(1+(1-1/P_v)(e^a-1))\le e^{-0.95a}.
$$
Use the chord $e^a-1\le1.13a$ and the checked bound on $P_v$. Apply the ordinary product estimates at rate 0.95 with cutoff 0.004 in $r'$. The capped contribution divided by $g$ is bounded by
$$
\epsilon=\left(0.4e^{-0.95\cdot0.23(64\cdot6/7-4)}/\pi+e^{-0.95\cdot0.23\cdot60}\right)/G<0.0003.
$$
Since $0.95c_3>690$ and $r'\le0.006$, convexity at the endpoints gives $e^{-50r'}+\epsilon e^{640r'}\le1+\epsilon$. A line costs at most $g(1+\epsilon)\sqrt{C/(0.95c_a)}e^{-640r'}$.

On mixed lines the tilted pooled primary law retains at least 0.95 of the original pooled law since $P_e<1.05$. Its parity estimate therefore costs at most 0.05 extra. On all other separate options the primary distribution is unchanged. In both cases average the primary placement among the free positions after taking the common ordinary envelope, exactly as for the untilted calculation. In the preceding mixed-line argument the uncapped factor is now bounded by
$$
(0.216+19(R_x+1/1380)+0.05)e^{-690R_x+640r'}.
$$
For $R_x\le0.006$ bound the exponential by one. Above this value substitute $r'=0.006$ and use monotonic decrease in $R_x$. Including $\epsilon e^{640\cdot0.006}$ gives at most 0.45. The relative factor on mixed lines is thus at most $0.81(0.45)+0.19<0.6$, also covering incoherent lines by the capped estimate. The same binary difference argument bounds the sum of lift factors by $1+\sum_{i=1}^{54}\binom Ni 0.6^{\lceil i(N-i)/4\rceil}<2$.

Use the earlier convexity bound for the square root factors with the new rate. For reduced points use coefficient 160 instead of 177 in the three pair removals and final star estimate, including the small-diameter term $M(N,160)$. The function `high_variance` multiplies these bounds by the normalization with the exponential split into 100 equal factors. It verifies an upper probability $g^B\,\texttt{lower\_mass}\,10^{-6}$ jointly with both charge tests. Work first in units $g^B$ and decrease $g$ to $G$ after subtracting errors in the positive result. The lower-tail errors in units $G^B$ also satisfy their bounds in units $g^B$.

### One-dimensional inversion

Fix a surviving orbit. To obtain offset sum 1 in part $b$, write $a_j$ for the absolute amplitudes there. Fourier inversion and symmetry give probability
$$
\frac{2}{\pi}\int_0^{\pi/2}\cos t\prod_j\cos(a_j t)\,dt.
$$
Indeed the product including $\cos t$ is even and $\pi$-periodic because the extra cosine brings the number of odd frequencies to an even number. Let $V=V_b+1$, including the extra cosine, and $d_0=0.009$. On $[0,d_0]$ the integrand is at least
$$
\exp(-Vt^2/2)(1-26Vt^4).
$$
Use $\cos x\ge1-x^2/2$, $-\log(1-u)\le u+u^2/(2(1-u))$ and $\sum a_j^4+1\le196V$. The normalized Gaussian integral through $d_0$ therefore gives at least $\sqrt{2/(\pi V)}(1-78/10^6-10^{-16})$, by the fourth moment and the Gaussian tail bound $e^{-10^6 d_0^2/2}$ (insert $t/d_0$ in the tail).

For $d_0\le t\le0.1$ use $|\cos x|\le e^{-x^2/2}$ for $|x|\le\pi/2$, from $\tan x\ge x$ for positive $x$ there. On $[0.1,\pi/4]$ use the 2400 factors of frequency 2. For the other half of the interval reflect $t$ about $\pi/4$, writing $u=\pi/2-t$. The even frequencies have the same absolute factors at $u$. Throughout the reflected range we can keep every ordinary factor, since their frequencies are even. For $d_0\le u\le0.1$ their variance sum is at least $10^6>999000$, and for $0.1\le u\le\pi/4$ the same 2400 factors of frequency 2 apply. For $u\le d_0$ retain one odd factor together with $\cos t$, of joint magnitude at most $14u^2$ by the sine bound. Drop any other exceptional factors at cost at most one and apply the Gaussian upper bound to the ordinary factors with variance sum at least 999000. Extending this last Gaussian integral to infinity, the absolute error outside the first interval is bounded by
$$
2e^{-2400\cdot 2(0.1)^2}+2e^{-999000 d_0^2/2}
+14\sqrt{2/\pi}\,999000^{-3/2}.
$$
The checker uses the looser bound $V\le392Kn_0+1$ to obtain at least $0.9997\sqrt{2/(\pi V)}$ after subtraction. The three parts are independent under the swaps. By the arithmetic and geometric mean inequality their product is at least
$$
S_* = \left(0.9997\sqrt{6/(\pi(C_0+3))}\right)^3,
$$
rounded down by `extra_balance`. Subtracting the discarded events as above and using $e^{D_*}<2$, the combined survival factor is at least
$$
e^{-D_*}G^B S_*\left(\texttt{lower\_mass}\,(\texttt{keep}-2\cdot10^{-6})-12\cdot10^{-300}\right).
$$

## Exact comparison

All decimals in the proof are rationals. The checker encloses $\pi$ between 3.141592653589 and 3.141592653590 by the alternating arctangent series in $16\arctan(1/5)-4\arctan(1/239)$, using the tangent addition identity. Square roots are rounded out by integer square roots at scale $S=10^{48}$. For $e^{-x}$ with $x\ge0$, `exp_hi` evaluates a lower bound on the degree 160 partial sum for $e^x$ by Horner evaluation rounded down, then takes its reciprocal rounded up. The odd Taylor polynomial of degree 39 at $-x$ gives the lower bound `exp_lo` by the sign of the remainder. Lower exponential bounds used as divisors are positive on the ranges used, also following from $x\le7$ there and the degree 40 remainder bound.

The program returns from `count` two positive rational factors $A_0,B_0$. Combining the forest count with the uniform survival estimate gives at least the following number of listed supports.

$$
A_0 B_0^B,\qquad
A_0=\texttt{forest\_bonus}\,P_*S_*\left(\texttt{lower\_mass}\,(\texttt{keep}-2\cdot10^{-6})-12\cdot10^{-300}\right),
\qquad B_0=D G.
$$
With $j=\lfloor S B_0/m_*\rfloor$, the integer comparison $j^B\operatorname{num}(A_0)\ge S^B\operatorname{den}(A_0)$ proves that the list has at least $m_*^B$ entries. Finally the strict integer comparison $\ell^{1792}<m_*$ raised to power $B$ gives the claimed endpoint.

## Simultaneous rational face test

Write $H_S=M_S^{-1}$ and $u$ for the reference point, extended by zero. By the local gap tests the vector $\lambda=H_S^T(Qu)_S$ satisfies

$$
M_S^T\lambda=(Qu)_S,\qquad M_e^T\lambda-(Qu)_e\ge1\quad(e\notin S).
$$

The code checks $\|Q\|_2\le q$ via absolute row sums and $\|M_e\|_2\le3$ since a column has at most two local entries, one group entry, one point entry and one part entry, all of magnitude one. Let $c$ select the column-sum equations, so $c^TM=\mathbf1^T$ and $c^Tb=L$. Write $P=I-cc^T/(c^Tc)$. In coordinates $x_S=u_S+H_S d$ we need $c^Td=0$. The objective on that hyperplane, up to a constant, is

$$
2\lambda^Td+d^TH_S^T Q_{SS}H_S d-Td^Td.
$$

With $\beta=T-h^2q>0$ the exact rational solution is

$$
d=(TI-PH_S^TQ_{SS}H_SP)^{-1}P\lambda,\qquad
p_S=(u_S+H_S d)/L,\qquad v=p_S^TA_{SS}p_S.
$$

The matrix in the inverse dominates $\beta I$ and preserves the hyperplane. This solves $A_{SS}p_S=v\mathbf1$, $\mathbf1^Tp_S=1$ uniquely. For the leading principal minors use the tangent basis of differences with the last support coordinate. For any prefix $J$ of $k$ basis columns put $G=LM_S J$. Then

$$
-J^TA_{SS}J=G^T(TI-H_S^TQ_{SS}H_S)G\succeq\beta G^TG,
\qquad \det(-J^TA_{SS}J)\ge\beta^k\det(G^TG)\ge\beta^k>0.
$$

The determinant comparison follows by conjugating by a Gram factor of $G^TG$. Its determinant is a positive integer because $G$ has independent integral columns. This checks every required leading minor with a common exact bound, proving strict negative definiteness.

Since $\|u\|_2\le L$, the change in active masses is at most $D=h^2qL/\beta<1$. All active entries therefore remain positive. For inactive $e$ take the direction with one at $e$ and $-H_S M_e$ on the support. It preserves $Mx$ and total mass. The negative half derivative in $x$ coordinates is $M_e^T H_S^T(Qx)_S-(Qx)_e$. Its change from the reference gap is at most $(3h+1)qD<1$. Thus $(Ap)_e<v$ strictly. Both inequalities are checked with rational arithmetic. The three face tests give a strict local maximum on the simplex for each support.

Finally subtract a common integer larger than every entry of $A$ from all entries. This leaves the maxima unchanged and makes their values negative. In a block diagonal game of $k$ copies, for any tuple of these maxima with shifted values $v_i<0$, the block masses proportional to $-1/v_i$ strictly maximize $\sum_i v_i m_i^2$ on the mass simplex. They are positive and varying any within-block proportions locally decreases that block's normalized payoff. Thus $U_{kn}\ge N_*^k$, giving the claimed asymptotic bound.

For completeness, two strict local maxima cannot have nested supports. The larger support's relative interior maximum has strictly negative quadratic part on every nonzero tangent direction in that face, since along a tangent line its linear term vanishes and the maximum is strict. The restriction is therefore strictly concave and has no other local maximum in the face. This also excludes two different maxima on the same support. Counting subsets alone gives $U_n\le 2^n$, proving the upper endpoint.
