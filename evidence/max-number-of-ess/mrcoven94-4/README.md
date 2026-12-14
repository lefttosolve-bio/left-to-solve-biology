# Four colors on projective lines for the maximum ESS problem

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell=1.497504412200,\quad B=1210,\quad K=64,\quad n=28KB=2168320,
\qquad m_*=1+\lfloor\ell^{1792}\rfloor,\quad N_*=m_*^B.
$$

The explicit symmetric integer matrix below has at least $N_*$ distinct strict local maxima on the simplex. Thus

$$
1.497504412200 < N_*^{1/n}\le\gamma\le 2.
$$

This improves [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572) by 0.000002281200. Its two graph balances used separate trees. Here four colors share one complete graph. Three independent contrasts fit in a group, and every pair of colors is available for routing an adjustment. A design on 121 points assigns each of the 7260 edges to exactly one group. The count uses a joint Fourier integral with bounds on every region, including the other parity choices. The checker also uses 31104 distinct twelve-cell supports following @brownjasonlee's double adjustment idea (desk #7250/#7258).

I reused transportation grids, rewards, multipliers, sign reversal and the common face proof from #572 and [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483).
The construction also uses [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#445 (Nyovelt)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445) and [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350) by TheBeems for the charge, transportation, multiplier and penalty methods. Credit also goes to jaykobdetar and woud420.

Run `python3 -I run.py` under Python 3.12. The program constructs the first support, checks the common certificate for all supports, and proves the lower bound on the length of the lazy list. All numerical bounds use integers and fractions. The Gaussian estimates below are explicit inequalities. No limit theorem is needed to count the supports.

## Matrix

Take the 121 points of projective 4-space over the field of three elements, in lexicographic order of their representatives with first nonzero component one. Each pair of representatives $u,v$ determines the four points represented by $u,v,u+v,u+2v$. Sort each line by point index, deduplicate and sort the lines. The program checks the pair partition directly. Use one group per line, with slots $p=0,\ldots,63$. Each slot has a four by seven grid in column-major order, with row and column indices starting at zero.

For grid masses $x$, let $b_j(x)$ sum rows 0 and 1 in column $j$, and let $Z=b_0+b_1+b_2$. Assign columns to the four positions in the line using colors $(0,1,2,0,1,2,3)$, adding $p$ modulo four. The sign of a slot is $+1$ for $p<32$ and $-1$ otherwise. Use $r=775730$ rows in $Mx=b$.

1. For each grid, prescribe seven column sums of 16 and the first three row sums of 28. The remaining row sum is 28 too. Write $C_I$ for this local matrix restricted to a cell set $I$, using $C$ alone later for a scalar.
2. For each group prescribe total $Z=1534$.
3. At each point except point zero prescribe zero total signed mass $b_j$ over columns assigned to that point in all groups.

Let $L=112KB$. The symmetric reward $Q$ is block diagonal over individual columns. For entries $(a,b,c,d)$ in column $j$ the quadratic form is

$$
w_j((a-b)^2+(c-d)^2)+6(a+b-c-d)^2,
\qquad w_j=21\ (j<3),\quad w_j=22\ (j\ge3).
$$

Put $q=64$, $h=1000r$ and

$$
T=1+h^2q+(2h+1)h^2q^2 L,\qquad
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

Solving $C_I^T\pi=(Qx)_I-m Z_I^T$ gives $g_e(x)=C_e^T\pi+m Z_e-(Qx)_e$. The multipliers on the point rows are zero. All 80640 ordinary labeled arrays $v$ have every gap positive for all four multipliers.

For one extra cell $e$ use $x=v+tD_e$ with $t=g_e(v)/(D_e^TQD_e)$ a positive even integer. For two extra cells $i,j$, solve the two by two system with Gram entries $D_i^TQD_j$ and right side $(g_i(v),g_j(v))$. Add the two directions with the resulting positive even integer coefficients. In both cases the checker tests positive determinant, nonnegative masses with exactly the enlarged number of positive cells, zero gaps at the extra cells and strictly positive gaps at every remaining absent cell. The equality extends the active stationarity equations. All positive masses and strict gaps are at least one.

For a direction write its color slope for the vector obtained by summing $b_j$ by color. Slot orientation rotates it by $p$ and multiplies by the slot sign. The following are the local lists, with all slopes before orientation unless specified.

* $V$ consists of ordinary grids.
* $E_m$ has one extra cell with $Z$ slope one and $t=2\pmod4$.
* $F_{m,e}$ has one extra cell with $Z$ slope zero and color slope supported on the pair $e$, positive at the lower index. The two entries are opposite.
* $H_m$ has one extra cell with $Z$ slope two.
* $P_e$ has two extra cells, $\max(|s_i|,|s_j|)=1$, and $Z(x)=2\pmod4$. The direction $s_iD_j-s_jD_i$ has color slope supported on $e$, with entries $1,-1$ in some order. Keep just the first occurrence per mask across all multipliers. This list will be used without any other exceptional slot.

| Absolute multiplier | $E_m$ | $F_{m,e}$ excluding color 3 | $F_{m,e}$ including color 3 | $H_m$ |
|---:|---:|---:|---:|---:|
| 12 | 28800 | 13728 | 5952 | 0 |
| 4 | 23040 | 13344 | 5952 | 1728 |

The corresponding $P_e$ counts are 6720 and 3648 per pair. These lists are built from scratch in `cat`.

## Lazy list and invertibility

Choose a spanning tree on the 121 points. Each line has $a$ marked pairs from this tree, $0\le a\le3$. Take one $E_m$ slot and one $F_{m,e}$ slot for each mark, using the same $m$, matching the pair after rotation. Take all assignments to distinct slots. If $a=1$ also allow either of the following alternatives.

* Use a single $P_e$ slot matching the mark.
* Use an $E_m$ and an $H_m$ in distinct slots. Require that the oriented color slope of $H$ minus twice that of $E$ have exactly the marked pair as support.

All remaining slots are ordinary. In every case a unit of group correction can be applied along a single direction with unit absolute $Z$ slope. For each marked pair we have an independent direction preserving $Z$, namely the $F$ direction, the stated $P$ combination or $D_H-2D_E$. Its oriented color change is a nonzero integral multiple of the edge incidence vector.

For counting put $u_j=b_j(x)/2-4$, $z=Z(x)/2-12$ and $w=(u_0+u_3,u_1+u_4,u_2+u_5,u_6)$. These are integers, with $\sum u_j=0$. Require $\sum z=-1$ per group and total oriented $w$ zero at every point. This is exactly $Mx=b$ because the subtracted constants cancel by pairing slots 32 apart and the point charges sum to zero. The parity of $z$ is odd on $E,P$ and even elsewhere.

The generator `supports` enumerates these choices with a stack and filters by the equations. Its first tree grows from point zero, using distinct lines. The first entry per line uses multiplier $-12$, an $E$ in slot 0, and an $F$ or ordinary entry in slot 32 with the same $w$ and complementary $z$ for sum $-1$. Other slots use a single ordinary entry with $z=0$. The program looks these up in the certified lists, verifies their charges, moves them to the front without repetition and tests the first complete support. A mask bit at cell $j$ of slot $p$ on line $g$ stands for coordinate $28(64g+p)+j$.

Every retained support $S$ has $10KB+B+120=r$ cells. Solve an arbitrary system on $M_S$ first using only the local trees, then fixing each group equation as above. Route the remaining point discrepancies on the marked tree with point zero absorbing the sum. Each edge flow is the signed cut sum, realized by dividing by the nonzero incidence multiplier. This proves invertibility. For a unit right side the first solve has entries bounded by one in at most one grid. The group correction has amplitude at most six in at most one group. Each cut thus requires at most $1+14(1+6)=99$, since fourteen cells per grid contribute to colors. A marked adjustment uses at most three units of direction amplitude per unit flow. In a line with several marks the $F$ slots are disjoint. Hence each inverse entry has absolute value at most $7+3\cdot99<1000$, and the Frobenius norm gives $\|M_S^{-1}\|_2\le1000r$.

For eleven cells the local kernel has a unique primitive integer direction up to sign, with absolute $Z$ slope identifying $E,F,H$. For $E,H$ orient by positive $Z$ slope, so the marked pair of their combination is intrinsic. For twelve cells the local kernel intersected with zero $Z$ slope is one-dimensional and determines the pair too. Thus the support identifies the tree and roles. Invertibility forces identical reference masses on repeated supports. The program checks uniqueness of $(\mathrm{mask},z,w)$ in $V$, across all $E$ lists, and for $F$ and $H$ within each multiplier. The $E$ entry therefore fixes the multiplier when needed. The $P$ masks are unique directly.

## Count before the charge tests

Let $D=64\cdot103680\cdot80640^{63}$. Write $W$ for the count of a line's choices divided by $D$ before testing either balance. In `weight` the $F$ slots are assigned first by their residues modulo four, with 16 positions per residue and previously used positions removed. There are $64-a$ positions left for $E$. A single mark gets an additional $5184/103680$ from $P$ and $253/7200$ from the $E,H$ option. For the latter, `pair_check` groups slots by rotation and sign, with eight slots per class. Two prescribed classes give 64 ordered placements, or 56 for equal classes. It counts compatible pairs by their oriented slopes. For each of the possible mark sets the checker obtains

$$
W\ge w_*^a(0.96)^{\binom a2},\qquad w_*=1841/240+253/7200.
$$

There are $N^{N-2}$ trees on $N=121$ points by the Prüfer code. In a uniform tree the probability of containing two given edges is $3/N^2$ for incident edges and $4/N^2$ for disjoint edges. Indeed contract the prescribed forest including isolated vertices, of component sizes $s_i$. A tree of the components with degrees $d_i$ has $\prod s_i^{d_i}$ choices of endpoints, summing by the Prüfer code to $N^{N-4}\prod s_i$ for these two edges. A line has 12 incident and 3 disjoint pairs of edges. Thus the expected sum of $\binom a2$ is less than four. By Jensen, summing the products of counts over trees gives at least $D^B$ times `tree_bonus`, namely $N^{N-2}w_*^{120}(0.96)^4$.

## Joint Fourier count

Fix the tree. Independently on each line choose uniformly among the tuples counted before the charge tests. Use one angle per point with angle zero at point zero. Integrate the others with measure $d\theta/(2\pi)$ on the circle. For each line define

$$
F(\theta)=\frac1\pi\int_{-\pi/2}^{\pi/2}
\mathbb E\exp\left(i t(1+\sum z)+i\theta\cdot\sum w_{\rm oriented}\right)\,dt.
$$

Here $\theta$ on the right is restricted to the four points of this line. The first frequency is always even, so this integral tests its vanishing exactly. Swapping the two halves of the slots preserves all pair tests and negates every oriented color charge. Thus $F$ is real. Orthogonality of the other integer frequencies shows that the probability of passing all tests is the integral of $\prod F$.

Write

$$
v_0=172/7,\qquad C=64v_0/2,\qquad g=(\pi C)^{-1/2},
\qquad c_a=C-(1+a)43/3.
$$

The code uses $G\le g$ by rounding down. We give bounds uniform in the tree. Conditional on exceptional types, multiplier and positions, all ordinary slots are independent and uniform. So are the separate exceptional slots except for the joint $E,H$ test. For this option condition on the two positions and the prescribed edge, averaging over all compatible choices including multipliers.

### Ordinary characteristic function

For ordinary $u$ the program verifies symmetry under negation and every permutation (adjacent swaps suffice), even entries, zero sum and squared norm at most 96. For a coefficient vector $y$ subtract its mean first. Then

$$
q=\mathbb E(u\cdot y)^2=\tfrac{43}3\|y\|^2,\qquad
m_4(y)=\mathbb E(u\cdot y)^4
=\tfrac{22108}{35}\|y\|^4-\tfrac{7684}{15}\sum y_j^4
\le \tfrac{11}4 q^2.
$$

Indeed symmetric homogeneous polynomials of degree four on the zero-sum subspace are spanned by the fourth power sum and the squared second power sum, by the power sum basis. The checker evaluates two independent examples. The last inequality uses $7\sum y_j^4\ge\|y\|^4$.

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

Otherwise the seven coefficients have consistent lifts of diameter below $0.255$ (lift relative to one coefficient). Their centered squared norm is at most $(12/7)0.255^2$ by convexity on the box, maximizing at a corner. Thus $q\le1.61$ and
$$
0<1-q/2\le V(y)\le 1-q/2+11q^2/96.
$$
Up to $q=0.46$ this upper bound is at most $e^{-q/2}$ by the cubic Taylor lower bound on the exponential. From there to 1.61 both endpoint values are below $e^{-0.23}$, so convexity suffices.

### Exceptional moments

Include the constant $+1$ in the frequency of $E$ or $P$. Write $H$ here for the second moment of the entire exceptional phase, including that constant times $t$. Then
$$
H\le h_a s,\qquad h_a=27+31a.
$$
To see this, `moments` uses the five coordinates $(z+1,w)$ for $E,P$ and $(z,w)$ for $F$. Symmetric elimination checks upper bounds $27I,32I,30I$ respectively on the raw second moment matrices. Signs and rotations preserve these bounds. For $E,F$ the mean vectors have squared norms at most $2.25,0.02$. Thus the cross terms from independent slots cost at most $(2a\cdot1.5\cdot0.15+a(a-1)0.02)s$. For a joint $E,H_m$ pair, `pair_check` bins each role by slope, combines the first and second moments by expanding the outer product of a sum, and checks the bound $58I$ for each edge and ordered slot class pair.

The coefficient of $t^2$ in $H$ is on average at most $z_a=22+26a$ for $a>0$, since the individual bounds are 22 for $E$, 25 for $F$, 26 for $P$ and 35 for a joint pair. The same cross term estimate applies. For $a=0$ the exact average over the $E$ list is $z_0=302/15$.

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

Let $D_2=0.08^2$ and let $d_{ij}$ denote reduced circular distances. Define $r'=\tfrac14\sum_{i<j}\min(d_{ij}^2,D_2)$ on one line. Then $r'\le0.0096$ and $r'\le R_x$ for coherent lifts. When the reduced points are close, the original angles differ from those lifts by multiples of $\pi$. Call the line mixed if these multiples have different parities. We claim

$$
|F|\le g\sqrt{C/c_a}\, e^{-688r'}
\begin{cases}0.46&\text{mixed},\\1.00012&\text{otherwise}.\end{cases}
$$

For the second bound use $c_a>728$ and maximize $e^{-40r'}+0.00011 e^{688r'}$ at the two endpoints by convexity. If the line has no coherent close lifts the capped bound alone suffices for either choice.

For the first bound take a separate $E$ slot and fix the $F$ placements and multiplier. With parity signs $\eta=(-1)^{\text{sum of selected colors of }w}$ the constant term $|\mathbb E\eta|$ vanishes for a two versus two split. For a singleton or its complement the bound is 0.44 if the singleton is local color 3 and $2/15$ otherwise. This is checked for every split, as is $\|\mathbb E[\eta(z+1,w)]\|\le1.7$. The $E$ position is uniform among at least 61 slots, with at most 16 putting the singleton at 3. Hence the mean constant bound is below 0.216. Taylor's inequality $|e^{iy}-1-iy|\le y^2/2$ bounds the averaged modulus by $0.216+1.7\sqrt{s}+13.5s$. This averaging uses the same ordinary upper envelope for every placement, extending it in each case to all $t$.

Integrate against $e^{-c_a t^2}$ and use concavity of square root. With $y=R_x+1/1456$ the resulting multiplier of $e^{-688r'}$ is at most
$$
(0.216+1.7\sqrt y+13.5y)e^{-728R_x+688r'}+0.00011 e^{688r'}.
$$
Use $r'\le\min(R_x,0.0096)$. The checker bounds this by 0.45 up to 0.0096 on intervals of width $10^{-4}$ using the lower endpoint for the decaying factor and upper endpoint for increasing terms. Above that cutoff the first term with fixed $r'=0.0096$ decreases by the derivative check in `tails`. The two single-mark alternatives together have weight less than $1/88$ of the separate $E,F$ weight. Using the unsplit bound on them proves the stated 0.46.

Multiply the envelopes. The square root factors times $1.00012^B$ are at most
$$
P_0=1.00012^B(C/c_0)^{(B-40)/2}(C/c_3)^{40/2}
$$
by convexity of $-\log c_a$ and $\sum a=120$. The exponent now uses every pair exactly once, with coefficient 172.

For precision about the lifts, integrate on the circle of length $\pi$ with measure $dx/(2\pi)$ and sum over both lifts of each variable except the pinned point. On a region of reduced diameter at most 0.08 all lifts relative to zero are coherent. For a split with smaller part $i$ there are $\binom{N}{i}$ choices since the pinned lift is fixed. At least $\lceil i(N-i)/4\rceil$ mixed lines are needed to cover crossing pairs, with denominator 3 for $i=1$. Thus `par` bounds the sum of mixed weights for all nonconstant lifts. For arbitrary reduced configurations the same sum including constant lifts is at most $1+\texttt{par}$. Indeed the local parity labels may now have fixed offsets depending on the line. Write each weight as $0.46+0.54\,\mathbf1_{\rm locally\ constant}$. Expand the product. Each term counts solutions of binary difference equations with fixed offsets. This number is zero or exactly the homogeneous count, which proves the upper bound. For widely separated lines one may use any fixed offsets.

For $n'$ points with one pinned, the full real Gaussian integral of $e^{-b\sum_{i<j}(x_i-x_j)^2}$ in the same measure is
$$
M(n',b)=\left((4\pi b)^{n'-1}(n')^{n'-2}\right)^{-1/2}.
$$
The reduced matrix $n'I-\mathbf1\mathbf1^T$ has eigenvalues 1 and $n'$ with multiplicities 1 and $n'-2$. This gives the formula and bounds the integral at diameter at most 0.08 from above.

For larger diameter remove one pair at distance above 0.08. Each remaining vertex has two distances to that pair whose sum is at least 0.08, hence their capped squared sum is at least $D_2/2$. This costs at most $A(n')=\binom{n'}2 e^{-86 D_2(n'-2)}$ including the choice of the pair. The remaining integral can again be taken with one point pinned by translation invariance, dropping any extra total measure factors at most one. If needed repeat once. For the remaining 117 points take the geometric mean of the 117 star products, each spoke raised to power $t=117/2$, since each pair occurs twice. The arithmetic mean dominates it, and integration of one star separates over the 116 spokes. Each spoke integral is at most $(4\pi\cdot172t)^{-1/2}+e^{-172tD_2}$ by extending the Gaussian part to the real line.

Consequently, in units $g^B M(N,C/4)$, the absolute contribution from larger diameter or nonconstant lifts is at most `tails()`. It divides the following expression by $M(N,C/4)$ and rounds outwards.

$$
P_0\left[\texttt{par}\ M(N,172)+(1+\texttt{par})A(N)
\left(M(119,172)+A(119)\left((4\pi\cdot172t)^{-1/2}+e^{-172tD_2}\right)^{116}\right)\right].
$$

## Lower bound for the constant lift

On the remaining region choose lifts of diameter at most 0.08 about the pinned zero. Then $R_x\le D_2$ on every line, by the variance bound for four numbers in an interval. We first prove that each line integral is positive there. The ordinary factors are real and the real part of the exceptional expectation is at least $1-H/2$. For $|t|\le0.09$ all these lower bounds are positive, using $h_a\le120$. For $|t|\le0.03$ the exceptional bound exceeds $1/2$ and $q/2<0.11$. Since $1-u\ge\exp(-u/(1-u))$ for $0\le u<1$, the ordinary product is at least $e^{-Cs/0.89}$. Integrating over this smaller interval and dividing by $g e^{-728R_x}$ gives at least
$$
\frac{0.03}{\pi g}\exp\left(-C(D_2+0.03^2)/0.89+728D_2\right).
$$
The function `positivity` checks that this exceeds $J(728,0.09)+\epsilon_3 e^{728D_2}$, an upper bound on the absolute outer part in the same units. This justifies discarding any portion of this angular region in a lower estimate.

Restrict now to the core $R_x\le r_0=0.0012$ on all lines. In real coordinates these inequalities already force every pair distance at most $\sqrt{2r_0}<0.08$. On each line first retain $|t|\le d_a=(13-a)/100$ and take the real part. Call this truncated integral $I$. It is at least $g/5$. In fact on $|t|\le d_0'=0.03$ we have $q/2<0.031$, so with $f=1000/969$,
$$
I\ge \frac{2d_0'}\pi(1-fC(d_0')^2/3)e^{-fCr_0}
(1-h_a(r_0+(d_0')^2)/2).
$$
This integrates $e^{-fCt^2}\ge1-fCt^2$, and up to $d_a$ the omitted integrand is nonnegative by $q<0.53$ and $h_a(r_0+d_a^2)<2$. Thus $F\ge(1-\rho_a)I$, where $\rho_a=5(\epsilon_a+J(c_a,d_a))<0.01$.

### Logarithmic losses

Compare with $e^{-Cs}$ for the full set of 64 ordinary slots. For a retained ordinary slot the log loss relative to $e^{-q/2}$ is at most
$$
q^2/8-m_4(y)/24+0.06q^3.
$$
Indeed $|u\cdot y|^2\le96(3/43)q$, so the cosine lower bound through degree six gives
$$
V(y)\ge 1-q/2+(m_4(y)/24)(1-96\cdot3q/(43\cdot30)).
$$
The increment in log from $1-q/2$ is at least the increment in value divided by the final value. This final lower polynomial is at most $1-q/2+11q^2/96\le1-96\cdot3q/(43\cdot30)$, so the increment in log is at least $m_4/24$. The remaining log series from degree three costs at most $q^3/(24(1-q/2))\le0.06q^3$. The displayed loss bound is nonnegative and can be charged on every slot.

At the exceptional positions subtract the missing ordinary terms $\sum q/2$ from the loss. For the exceptional expectation itself, $-\log(1-H/2)$ is at most
$$
H/2+\frac{h_a^2 s^2}{8(1-h_a(r_0+d_a^2)/2)}.
$$
All these inequalities are pointwise for the stated conditional laws. Averaging the exponentials of the negative losses over the choices of positions, roles and multipliers is valid because these are exactly the pre-test probabilities. For joint pairs keep the two slots fixed and use the joint expectation checked in `pair_check`.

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

Here are the moments used in `center`. Put $M_k=\mathbb E s^k$. The function `moment` expands the binomial, using $\mathbb E t^{2i}=(1\cdot3\cdots(2i-1))T_2^i$ and $\mathbb E R_x^j=(3\cdot5\cdots(2j+1))X_2^j$, from one- and three-dimensional Gaussian integration. The mean of $m_4(y)$ is the catalogue average of $3(T_2 z^2+X_2\|w\|^2)^2$, by fixing the ordinary grid first. For the mean of $q^2$ use
$$
\mathbb E q^2=(\operatorname{tr}J)^2+2\operatorname{tr}(J^2)
$$
where $J$ is the matrix of $q$ after scaling to independent standard normal coordinates. This follows by diagonalization and the normal fourth moment. In the formula for $q$, the spatial block before scaling has eigenvalues $86/3,86/3,344/21$, since the projected coordinate functional $x_3$ has squared norm $3/4$. Its cross block with $t$ has squared norm $(3/4)(172/21)^2$ and the $t$ diagonal is $v_0$. These give `tr` and `tr2`. Hence the unconditional average ordinary loss is bounded by
$$
V_c=\mathbb E(q^2/8-m_4/24)+0.06(86/3)^3M_3.
$$

The unconditional average of $H$ is at most $z_a T_2+3h_a X_2$, with mixed terms vanishing. The missing ordinary contribution has conditional expectation at least $b_a v_0 T_{\min,a}/2$ since the spatial term is nonnegative and the cross term averages to zero by symmetry in $t$. Here $b_a=1+a$ except $b_1=2-1/150$, because the $P$ option has proportion less than $1/150$.

Apply Jensen's inequality to the exponential of the negative sum of losses under the restricted Gaussian and the pre-test choices. Include the truncation and relative factors using $-\log(1-u)\le u/(1-u)$. The resulting charge per line is at most
$$
L_a=
\frac{64V_c+(z_a T_2+3h_a X_2)/2+h_a^2 M_2/(8(1-h_a(r_0+d_a^2)/2))}
{(1-\delta)(1-l_a)}
-b_a v_0T_{\min,a}/2+
\frac{\rho_a}{1-\rho_a}+\frac{l_a}{1-l_a}.
$$
There are 120 marks, so $L_{\rm all}=B L_0+120\max_{1\le a\le3}(L_a-L_0)/a$ suffices. The core therefore contributes at least $(1-\delta)e^{-L_{\rm all}}$ in units $g^B M(N,C/4)$. Subtracting the absolute outer bound gives a positive lower bound `keep`. This proves the required uniform probability estimate without an asymptotic approximation.

## Exact comparison

All decimals in the proof are rationals. The checker encloses $\pi$ between 3.141592653589 and 3.141592653590 by the alternating arctangent series in $16\arctan(1/5)-4\arctan(1/239)$, using the tangent addition identity. Square roots are rounded out by integer square roots at scale $S=10^{48}$. For $e^{-x}$ with $x\ge0$, `exp_hi` evaluates a lower bound on the degree 160 partial sum for $e^x$ by Horner evaluation rounded down, then takes its reciprocal rounded up. The odd Taylor polynomial of degree 39 at $-x$ gives the lower bound `exp_lo` by the sign of the remainder. Lower exponential bounds used as divisors are positive on the ranges used, also following from $x\le7$ there and the degree 40 remainder bound.

The program returns from `count` two positive rational factors $A_0,B_0$. Combining the tree count with the uniform survival estimate gives at least the following number of listed supports.

$$
A_0 B_0^B,\qquad
A_0=\texttt{tree\_bonus}\cdot\texttt{lower\_mass}\cdot\texttt{keep},
\qquad B_0=D G.
$$
With $j=\lfloor S B_0/m_*\rfloor$, the integer comparison $j^B\operatorname{num}(A_0)\ge S^B\operatorname{den}(A_0)$ proves that the list has at least $m_*^B$ entries. Finally the strict integer comparison $\ell^{1792}<m_*$ raised to power $B$ gives the claimed endpoint.

## Simultaneous rational face test

Write $H_S=M_S^{-1}$ and $u$ for the reference point, extended by zero. By the local gap tests the vector $\lambda=H_S^T(Qu)_S$ satisfies

$$
M_S^T\lambda=(Qu)_S,\qquad M_e^T\lambda-(Qu)_e\ge1\quad(e\notin S).
$$

The code checks $\|Q\|_2\le q$ via absolute row sums and $\|M_e\|_2\le2$ since a column has at most two local entries, one group entry and one point entry, all of magnitude one. Let $c$ select the column-sum equations, so $c^TM=\mathbf1^T$ and $c^Tb=L$. Write $P=I-cc^T/(c^Tc)$. In coordinates $x_S=u_S+H_S d$ we need $c^Td=0$. The objective on that hyperplane, up to a constant, is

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

Since $\|u\|_2\le L$, the change in active masses is at most $D=h^2qL/\beta<1$. All active entries therefore remain positive. For inactive $e$ take the direction with one at $e$ and $-H_S M_e$ on the support. It preserves $Mx$ and total mass. The negative half derivative in $x$ coordinates is $M_e^T H_S^T(Qx)_S-(Qx)_e$. Its change from the reference gap is at most $(2h+1)qD<1$. Thus $(Ap)_e<v$ strictly. Both inequalities are checked with rational arithmetic. The three face tests give a strict local maximum on the simplex for each support.

Finally subtract a common integer larger than every entry of $A$ from all entries. This leaves the maxima unchanged and makes their values negative. In a block diagonal game of $k$ copies, for any tuple of these maxima with shifted values $v_i<0$, the block masses proportional to $-1/v_i$ strictly maximize $\sum_i v_i m_i^2$ on the mass simplex. They are positive and varying any within-block proportions locally decreases that block's normalized payoff. Thus $U_{kn}\ge N_*^k$, giving the claimed asymptotic bound.

For completeness, two strict local maxima cannot have nested supports. The larger support's relative interior maximum has strictly negative quadratic part on every nonzero tangent direction in that face, since along a tangent line its linear term vanishes and the maximum is strict. The restriction is therefore strictly concave and has no other local maximum in the face. This also excludes two different maxima on the same support. Counting subsets alone gives $U_n\le 2^n$, proving the upper endpoint.
