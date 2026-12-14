# Three simultaneous balances for the maximum ESS problem

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) take

$$
\ell=1.497502131000,\quad B=53248,\quad n=1792B=95420416,\qquad
m=1+\lfloor\ell^{1792}\rfloor,\quad N=m^B.
$$

The symmetric integer matrix below has $U(A)\ge N$, so

$$
1.497502131000 < N^{1/n} \le \gamma \le 2.
$$

This raises the lower endpoint of [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483) by 0.000006062759. I reused its ordinary grids, reward, Cayley graph, integer circulation estimate and face argument. The new ingredient is a third charge. Some exceptional grids have zero slope for both older charges and a nonzero slope for the new one. They can route a second family of tree flows without changing either old balance. Taking 64 slots per group permits a sign reversal that makes the characteristic functions real. Fourier integration and tree averaging then certify a gain over 35 blocks of 1520 groups.

The construction also uses [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#445 (Nyovelt)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445) and [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350) by TheBeems for the charge, transportation, multiplier and penalty methods. Credit also goes to jaykobdetar and woud420.

Run `python3 -I run.py` under Python 3.12. The program constructs the first support, checks the common certificate for all supports, and proves the lower bound on the length of the lazy list. All numerical bounds use integers and fractions. The Gaussian estimates below are explicit inequalities. No limit theorem is needed to count the supports.

## Matrix

Take the 12-bit vectors, numbered $0,\ldots,4095$. For each of the 26 entries $g$ of `GEN` in order, take all edges $(v,v\mathbin{\mathrm{xor}}g)$ in increasing $v$ for which the first endpoint is smaller. Use this orientation throughout. The graph is simple and connected since the generators are distinct, nonzero and include every coordinate bit. Put $R=4095$. Each edge carries a group of $K=64$ ordered grids, giving 3407872 grids in total. Each grid has 28 cells. Cell $4j+i$ is in row $i$ and column $j$, numbered from zero. Define $z$ and $y$ as the sums in the first two rows over columns $\{0,1,2\}$ and $\{0,3,4\}$ respectively.

Define the third charge $j$ by the same two rows over columns $\{1,3,5\}$. Partition the first 53200 groups in order into 35 blocks of 1520. Each block labels the edges of its own complete multigraph on vertices $0,\ldots,19$, in eight successive copies of the lexicographically ordered pairs $(a,b)$ with $a<b$. Orient each pair towards $b$. The last 48 groups do not belong to a small graph.

Use the following $r=34136728$ equations $Mx=b$.

1. In every grid the seven column sums equal 16 and the first three row sums equal 28. Write $C$ for this local matrix. The remaining row sum is also 28.
2. On each edge the sum of $z$ over the group is 1534.
3. At each vertex except zero the incoming sum minus the outgoing sum of $\sum_{\rm group} y-1536$ is zero.
4. At each nonzero vertex of each small graph the incoming sum minus the outgoing sum of the signed group charge is zero. A group takes the sum of $j$ on its first 32 grids minus that on its last 32.

Let $L=112KB$. The symmetric reward $Q$ is block diagonal over individual columns. For entries $(a,b,c,d)$ in column $j$ the quadratic form is

$$
w_j((a-b)^2+(c-d)^2)+6(a+b-c-d)^2,
\qquad w_j=21\ (j<3),\quad w_j=22\ (j\ge3).
$$

Put $q=64$, $h=1000Br$ and

$$
T=1+h^2q+(3h+1)h^2q^2 L,\qquad
A=L^2Q-T(LM-b\mathbf1^T)^T(LM-b\mathbf1^T).
$$

The functions `rhs`, `column` and `game` specify every entry. In variables $x=Lp$ for a simplex vector $p$, the payoff is $x^TQx-T\|Mx-b\|^2$. The reference arrays satisfy $Mx=b$. The last section constructs the exact stationary points.

## Local certificates

For an ordinary grid use four columns with 16 in a single row, one per row. The remaining columns correspond to the three edges of a tree on the four rows. For edge $il$, delete the edge and let $d$ be the size of the component containing $l$. Put $4d$ in row $i$ and $16-4d$ in row $l$ of its column. The code checks the margins. It selects the first three columns from these seven, then applies every permutation within the two column classes. The latter permutations preserve the reward and $z$. The code computes the other charges and slopes after permutation.

The ten positive cells $I$ form a tree on the four row and seven column nodes, by subdividing the three tree edges and attaching four leaves. Thus $C_I$ is invertible with inverse entries of magnitude at most one. Indeed, negate the row equations to get a reduced incidence matrix. For a unit right side the unique solution sends one unit along the path to the omitted node, with signs given by orientation.

In this local test $m$ denotes a multiplier, separate from the integer in the definition of $N$. For each absent cell $e$ add one there and alternate signs starting at minus one along the path between its endpoints. This direction $D_e$ satisfies $CD_e=0$ and has no other entry off $I$. For $m\in\{-12,-4,4,12\}$ define

$$
s_e=zD_e,\qquad g_e(x)=m s_e-D_e^TQx.
$$

Solving $C_I^T\pi=(Qx)_I-m z_I^T$ gives $g_e(x)=C_e^T\pi+m z_e-(Qx)_e$. The multipliers on both families of vertex rows are zero. All 80640 ordinary labeled arrays $v$ have every gap positive for all four multipliers.

An exceptional grid adds one cell $e$. The code checks $D_e^T Q D_e>0$ and takes $x=v+tD_e$ where $t=g_e(v)/(D_e^T QD_e)$ is a positive even integer. It requires all eleven masses positive, $g_e(x)=0$ and every other gap strictly positive. The new equality extends the active stationarity equations to the enlarged support. The remaining gaps are integers at least one. Write $s=zD_e$ and $a=yD_e$. The four types are

* $E$ with $s=1$ and $t\equiv2\pmod4$,
* $F$ with $s=0$ and $a>0$,
* $H$ with $s=2$,
* $D$ with $s=a=0$ and positive third slope.

Each group has exactly one $E$. Mark a spanning tree in the Cayley graph. Each marked group has one additional $F$ or $H$. If its slopes are $(s,c)$ and those of the $E$ are $(1,a)$, require $c-sa\ne0$. Independently choose one spanning tree per small multigraph. Each group on such a tree also has a $D$ grid, the last column of the following table. Here $D$ denotes the extra type stored as `A[m]` in the program. It has $zD_e=yD_e=0$ and $jD_e>0$, where $j$ denotes the third charge. All exceptional grids within a group use the same multiplier and occupy distinct labeled slots. Other slots are ordinary.

| Multiplier | E | F | H | D |
| ---: | ---: | ---: | ---: | ---: |
| -12 | 28800 | 40896 | 0 | 20064 |
| -4 | 23040 | 40128 | 1728 | 19680 |
| 4 | 23040 | 40128 | 1728 | 19680 |
| 12 | 28800 | 40896 | 0 | 20064 |

## The compressed support list

A grid has degrees $(i,b)=(\lfloor z/4\rfloor,y/2)$ and centered integer charge $u=j/2-12$, with $|u|\le12$. Only $E$ has a nonzero remainder modulo four for $z$, always two. In each group impose
$$
\sum i=383,\qquad k=\sum b-768,\quad |k|\le240,\qquad
w=\sum_{p=0}^{63}\epsilon_p u_p,
$$
where $\epsilon_p$ is positive one on the first half and negative one on the second. Retain exactly the tuples in which $k$ is a circulation on the Cayley graph and $w$ is a circulation on every small graph. These conditions give the stated matrix equations, since the two centered flows are half the raw balances.

The generator `marks` tries all tree choices by cycle rejection. For each choice `supports` takes the product of the corresponding local lists, tests the circulations and yields the masks, with bit $j$ in grid $i$ standing for coordinate $28i+j$. A known entry of each local list is moved to the front. The first Cayley tree clears the lowest set bit of each nonzero vertex. The small trees start with stars at zero. The first groups use multiplier $-12$, all second degrees 12, and all $u=-2$ except that an extra mark changes two positive-half values to $-5,1$. The program looks up the masks in the checked catalogs and verifies the first degrees, both zero flows, mask sizes and total support size. Distinctness is proved below.

## Counts and conditional moments

Use monomials $X^iY^b$. Let $V$ count ordinary grids. For the two possible Cayley marks $a=0,1$ and small marks $d=0,1$, let $P_{ad}$ count just the exceptional tuples in their prescribed roles, summed over common multipliers. These are $E$, compatible $E(F+H)$, $ED$ or compatible $E(F+H)D$, as constructed by `polynomials`. For $t=1+a+d$, the full group counts are
$$
C_{ad}(k)=(64)_t [X^{383}Y^{768+k}]V^{64-t}P_{ad},
$$
where the falling factorial assigns ordered positions. For all 481 values of $k$ the program checks positivity and
$$
C_{01}\ge15.536 C_{00},\qquad C_{11}\ge15.288 C_{10}.
$$

The checks use upper as well as lower bounds. To compute $V^{60}$, halve the ordinary second degrees, all even. Each row of first degree stores second coefficients in radix $2^{112}$. Begin with $2^{76}$ and external scale $2^{-76}$. Each step divides each digit by $2^{16}$ rounding down and increases the external scale by $2^{16}$. Before step $l$ is rounded, the unscaled total is bounded by $80640^l 2^{76-16(l-1)}<2^{112}$, checked directly. The mask therefore extracts 96 valid bits per digit. A row is discarded only if it cannot reach first degree 383 with the remaining factors, each of degree at most 12. In particular every predecessor of a retained row that can have a nonzero coefficient is retained. The error of any retained digit, in current units, is at most
$$
e_0=0,\qquad e_{l+1}=1+\lceil80640 e_l/65536\rceil.
$$
This follows by convolving the preceding error with the nonnegative coefficients. The final scale is $2^{884}$. The function `finish` restores the doubling of the second degrees and convolves with four remaining factors combined into $f$. Its radix exceeds $2^{96}\sum f$, so there are no carries. Add $e_{60}\sum f$ to any output digit to obtain an upper bound in the same units. These rules apply to all the nonnegative weights below. Write $U_k,W_k$ for the scaled lower bounds for $C_{00},C_{10}$.

Fix either mark status for each graph and any allowed $k$. Give the complete group list with these conditions uniform probability. Conditional on its grids before assignment to slots, their order is uniform, since permutations preserve the conditions. Thus $w$ is symmetric and
$$
\mathbb E w^2=\mathbb E\frac{64\sum u_p^2-(\sum u_p)^2}{63}
\le\frac{64}{63}\mathbb E\sum u_p^2\le S=1602.
$$
Indeed for any two distinct grids $\mathbb E[\epsilon_p\epsilon_q]=-1/63$ under random assignment. To check the final inequality, `polynomials` pairs each count with the sum of $u^2$ over its exceptional entries, using the product rule. In `groups`, the ordinary part uses one distinguished ordinary factor weighted by $u^2$, multiplied by $64-t$. The code compares the upper moment numerator with the lower count.

## Decay away from the central arc

Write $\phi(x)=\mathbb E e^{ixw}$ for any of the group laws above. It is real. For $|x|\le\pi$ we prove
$$
\phi(x)\ge1-Sx^2/2,\qquad
|\phi(x)|\le 1-0.47\min\{(x/\delta)^2,1\},\qquad \delta=35/1000.
$$
The first follows from the cosine inequality. For the second, condition on the roles, multiplier, slots, local degrees and second slopes. Within these conditions each grid is independently uniform in its bin. For an ordinary bin of size $n_0$ let $d_h$ count pairs of entries with positive difference $h$ in $u$. The differences are even. The squared modulus of its characteristic function is
$$
1-\frac{2}{n_0^2}\sum_{h>0}d_h(1-\cos hx).
$$
For $|x|\le\pi-\delta$ the sum is at least $b\min\{(x/\delta)^2,1\}$, with $b$ from `decay`. Here are the checks for this claim.

* By evenness and period $\pi$ of the sum, use distance to the nearest multiple of $\pi$. Up to $\delta$, $|hx|\le24\delta$ in these reduced coordinates. The inequality $1-\cos y\ge y^2/2-y^4/24$ gives the candidate $b=0.46\delta^2\sum h^2d_h$.
* Between $0.035$ and $0.450$, take intervals $[k,k+1]/1000$. For each $h$, a lower bound on the distance of $hx$ to $2\pi\mathbb Z$ in thousandths is the minimum distance of $[kh,(k+1)h]$ to the intervals $[6283q,6284q]$ for $q=0,1,2$. They enclose the only possible nearest multiples since $0\le hx\le10.8$. The cosine loss is increasing in distance up to $\pi$. At the lower distance $r/1000$ use the Taylor lower bound $r^2(12\cdot10^6-r^2)/(24\cdot10^{12})$.
* Between $0.450$ and $\pi/2$, the $h=2$ term gives at least $2d_2(0.42)^2$ since $\sin(0.45)\ge0.45-0.45^3/6>0.42$. A failed comparison in either range simply sets $b=0$ for the bin.

With $z=\min\{(x/\delta)^2,1\}$ the bin modulus is at most $1-bz/n_0^2$ by the square root inequality. At least 61 ordinary grids occur. Keep 61 of them, ignoring other modulus factors bounded by one. The product is bounded by the arithmetic mean of the 61st powers. By convexity,
$$
(1-bz/n_0^2)^{61}\le 1-z\left[1-(1-b/n_0^2)^{61}\right].
$$
Ordinary slots are exchangeable. The polynomial returned by `decay` weights one ordinary bin by its size times the bracket, scaled by $10^6$ and rounded down. The `drop` test compares this numerator with the upper group count and proves the mean bracket is at least $0.47$.

For $\pi-\delta\le |x|\le\pi$, the $E$ grid alone suffices. The code verifies equally many even and odd $u$ in every $E$ bin, including the slope condition. Its characteristic function vanishes at $\pi$ and has derivative bounded by 12, so its modulus is at most $12\delta=0.42$. This completes the bound after averaging all conditional laws.

## Counting the small circulations

Fix the large tree and every $k$ in a large-graph circulation. For now also fix one small tree per block. Choose groups independently with the prescribed marks and $k$. Put $v=20$, $p=8$. For each small graph Fourier orthogonality gives the probability of conservation as
$$
\int\prod_{e=(a,b)}\phi_e(x_b-x_a)\,d\mu(x),
$$
where $x_0=0$ and the other angles are independent uniform on $[-\pi,\pi]$. Indeed integrating a nonzero integer frequency gives zero. Use circular distances between angles.

On the region of all distances at most $\delta$, factors are positive since $S\delta^2/2<1$. The angles are then within $\delta$ of zero so ordinary differences apply. Set $y_e=S(x_b-x_a)^2/2$. For $0\le y\le1$, $(1-y)e^y\ge1-y^2$. Hence the integral on this region is at least the integral over $\mathbb R^{v-1}$ of
$$
(2\pi)^{1-v} e^{-\sum y_e}(1-\sum y_e^2)_+,
$$
with no restriction needed. In fact, if any ordinary difference exceeds $\delta$, its $p$ parallel copies alone have $\sum y_e^2\ge p(S\delta^2/2)^2>1$. Everywhere else these points are in the central region.

The reduced Laplacian is $p(vI-\mathbf1\mathbf1^T)$ with determinant $p^{v-1}v^{v-2}$ and inverse $(I+\mathbf1\mathbf1^T)/(pv)$. The integral without the positive-part factor is
$$
M_0=((2\pi S p)^{v-1}v^{v-2})^{-1/2}.
$$
Under this normalized Gaussian each difference has variance $2/(Spv)$ by the inverse, including differences from zero. Its fourth moment is three times the variance squared by integration by parts. Thus each $y_e^2$ has mean $3/(pv)^2$. Using $(1-x)_+\ge1-x$ yields a central lower bound $M_0(1-3(v-1)/(2pv))$.

For possible negative contributions outside, select a pair at distance greater than $\delta$. Its $p$ factors cost at most $0.53^p$ in absolute value. For every other vertex the two distances to this pair sum to at least $\delta$. The sum of their squared distances divided by $\delta^2$, each capped at one, is at least $1/2$ by Cauchy-Schwarz. By $1-x\le e^{-x}$ these paths contribute at most $e^{-0.235p(v-2)}$ altogether.

On the remaining $v-2$ vertices majorize each single factor by the even function $f(x)=e^{-383x^2}$ for $|x|\le\delta$ and $0.53$ elsewhere on the circle. This uses $383\delta^2\le0.47$. The complete product of $f^p$ is the geometric mean over the $v-2$ stars of their products of $f^t$, with $t=p(v-2)/2=72$, since every pair belongs to two stars. Bound this by the arithmetic mean and integrate. One can use all vertices uniform by rotational invariance, so each star factors after conditioning on its center. Each spoke integral is at most $(4\pi\cdot383t)^{-1/2}+0.53^t$ by extending its Gaussian part to the line. Summing over bad pairs gives the absolute tail bound
$$
T_0=\binom v2\,0.53^p e^{-0.235p(v-2)}
\left((4\pi\cdot383t)^{-1/2}+0.53^t\right)^{v-3}.
$$

The small graph has $\tau_0=p^{v-1}v^{v-2}$ spanning trees by the reduced determinant argument below. Each edge occurs in a uniform tree with probability $(v-1)/1520$ by symmetry. Summing over the trees multiplies the baseline product of $C_{a0}$ by at least the tree count times the conservation bound times the mean product of count ratios on the tree. Apply the arithmetic-geometric mean inequality to this last mean across the independent choices of all 35 trees. At most $4095$ of the $35\cdot1520$ edges have the large mark, less than $1/12$. Since $15.536^{11}\cdot15.288\ge15.51^{12}$, the mean product is at least $15.51^{35(v-1)}$. The extra 48 groups have no small mark or small equation.

Consequently for each fixed large tree and large circulation the count is at least
$$
F_0^{35}\prod_e C_e(k_e),\qquad C_e=U\text{ or }W
$$
according to the large mark. The function `extra_factor` returns $F_0$ by rounding down a lower bound on
$$
\tau_0\,15.51^{v-1}\big[M_0(1-3(v-1)/(2pv))-T_0\big].
$$
It uses integer square roots at scale $10^{100}$, rounding the mass down and the spoke bound up. The exponential and $\pi$ bounds are specified below. The computed upper tail is less than a thousandth of the lower mass. The remaining count is the weighted sum over large circulations and large trees.

## Tree count and Gaussian mass

For the large graph let $D$ be the incidence matrix with vertex zero removed and $\Lambda=\{f\in\mathbb Z^B:Df=0\}$. A maximal minor vanishes if the edges contain a cycle. Otherwise the edges form a spanning tree and leaf elimination gives determinant $\pm1$. Thus $\tau=\det(DD^T)$ counts trees by Cauchy-Binet. The full Laplacian has eigenbasis $(-1)^{v\cdot x}$ for binary dot products, with eigenvalues twice the number of generators $g$ with $v\cdot g=1$. Only the constant character has eigenvalue zero. The coefficient of $t$ in the determinant after adding $tI$ is both the product of nonzero eigenvalues and the sum of the $R+1$ identical principal cofactors. This proves `tree_count`.

Partition $D=[D_0,D_1]$ with $D_0$ a tree block. Put $J=D_0^{-1}D_1$. The columns of $(-J^T,I)^T$ form an integer basis of $\Lambda$ because the non-tree coordinates are free integers. Their Gram determinant is

$$
\det(I+J^TJ)=\det(I+JJ^T)=\det(DD^T)=\tau.
$$

Use $s=1529$ and $G(k)=\exp(-k^2/(2s))$. Give $f\in\Lambda$ probability proportional to $\prod_e G(f_e)$. Its normalizing sum $Z$ satisfies

$$
Z\ge (\sqrt{2\pi s})^{B-R}/\sqrt{\tau}.
$$

Here are both Gaussian lattice facts used in this proof. For any lattice of full rank in its own Euclidean span of dimension $d$, sum the Gaussian $\exp(-\|x\|^2/(2s))$ over its translate by $u$ in that span. The resulting periodic function has Fourier coefficients

$$
\frac{(2\pi s)^{d/2}}{\operatorname{covol}(\Lambda')}
\exp(-2\pi^2s\|w\|^2),\qquad w\in (\Lambda')^*,
$$

where $\Lambda'$ denotes the lattice in question. Integrating over a fundamental cell and unfolding its translates gives the ordinary Gaussian Fourier integral, which factors in orthonormal coordinates. The series converges absolutely. Its coefficients are positive, so the sum is largest at zero and there is at least the constant term at zero. Applying the latter to $\Lambda$ gives the displayed bound.

## Edge marginals

For an edge $e$ write $p_k=\Pr(f_e=k)$ and $\rho_k=p_k/p_0$. The following bounds hold on every edge, without any independence assumption.

* To bound $\rho_k$ from above, the slice $f_e=k$ is a translate of the sublattice with $f_e=0$. Its real affine span is the real flow slice since the equations are rational and an integral solution exists by the detours below. The minimum squared norm on this slice is at least $k^2+2k^2/25$. Indeed the 25 remaining incident edges at each endpoint carry signed sum of magnitude $|k|$, and the two sets are disjoint. Project the origin onto the affine span. The Gaussian factors into the cost of that perpendicular distance and the Gaussian on a translate in the parallel subspace. The translate bound above gives $\rho_k\le\exp(-27k^2/(50s))$.
* Write $e=\{u,u+g\}$ in the binary vector space. The 25 paths $(u,u+h,u+h+g,u+g)$ for $h\ne g$ in `GEN` are edge-disjoint. The only possible repeated middle edge would require $h'=h+g$ also a generator, excluded by the check in `tree_count`. Outer edges are distinct and have generator different from $g$. Send $k$ on $e$ and return it along the paths, splitting $|k|=25q+r$ into $25-r$ parts $q$ and $r$ parts $q+1$. The resulting circulation $a$ has squared norm $d_k=k^2+3((25-r)q^2+r(q+1)^2)$. Translating the zero slice by $a$ gives the full slice at $k$. Pairing $f,-f$ on the zero slice gives a factor $\cosh(\langle f,a\rangle/s)\ge1$ after extracting the cost of $a$. Hence $\rho_k\ge\exp(-d_k/(2s))$.

Write $l_k,h_k$ for the computed lower and upper bounds on $\rho_k$, expressed here after division by `PREC`. Set $H=\sum_{|k|\le240}l_k$. Then $p_0\le1/H$. From $j=241$ on, successive upper Gaussian terms have ratio at most $e^{-x}$ for $x=27(2j+1)/(50s)$. The two tails together have relative mass at most $2e^{-27j^2/(50s)}(1+x)/x$ by $e^x\ge1+x$. The code rounds this up to $F$. For the event $\mathcal B$ that every edge is inside the window, the union bound gives $\Pr(\mathcal B)\ge P_0=1-BF/H>0$.

## Comparing the actual counts with Gaussian weights

Take one of the two arrays $C$ and its positive integer amplitude $a_C$ from `log_loss`. Inside the window define

$$
d_C(k)=\frac12\left(\frac{(a_C\overline G(k))^2}{C(k)C(-k)}-1\right),
$$

using the computed upper bound $\overline G(k)$ on $G(k)$. Set $d_C(k)=0$ outside. The code checks positivity of both counts and $d_C(k)\ge-1/200$. By $\log x\le x-1$,

$$
\tfrac12\sum_{j\in\{+1,-1\}}
\log\frac{a_C G(jk)}{C(jk)}\le d_C(k)
\quad(|k|\le240).
$$

An upper bound $x_C$ on $\mathbb E[d_C(f_e)]$ is the positive part of the following sum divided by $H$,

$$
\sum_{|k|\le240}d_C(k)
\begin{cases}h_k & d_C(k)\ge0,\\ l_k & d_C(k)<0.\end{cases}
$$

Indeed first bound the sum against $\rho_k$, then multiply by $p_0\le1/H$, replacing any negative upper bound by zero. The implementation rounds each summand upward before dividing. Restricting to $\mathcal B$ may remove negative costs, increasing the unnormalized expectation by at most $(1-P_0)/200$ per edge. The conditional distribution is still invariant under $f\mapsto-f$. Thus the conditional expected sum of log losses is at most

$$
E_0=\frac{(B-R)x_U+R x_W+B(1-P_0)/200}{P_0}.
$$

Apply Jensen's inequality to the exponential of the negative sum of log losses on $\mathcal B$. Multiplying by the Gaussian normalizer, the box probability and the amplitudes, then summing over $\tau$ trees, gives the lower bound

$$
\sqrt{\tau}\, (a_U\sqrt{2\pi s})^{B-R}a_W^R\,P_0 e^{-E_0}.
$$

All transcendental bounds here have rational certificates. `exp_bounds` divides the nonnegative argument by 32, uses odd and even Taylor polynomials of degrees 23 and 24 for the exponential at the negated argument, then squares five times. Each Horner step and squaring rounds outwards at scale $S=10^{25}$ (reusing $S$ here for the arithmetic scale). The alternating terms decrease on $[0,1]$. The bounds $3.141592653589<\pi<3.141592653590$ follow by the alternating arctangent series in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, also immediate from the tangent addition formula and the angle range. Thus $\texttt{ROOT}/S\le\sqrt{2\pi s}$ by integer square root.

Finally `verify` uses $p=\lfloor a_U\,\texttt{ROOT}/m\rfloor$, $q=\lfloor a_W S/m\rfloor$ and a positive rational $c_0\le F_0^{35}P_0 e^{-E_0}$. The exact integer comparison after clearing denominators is

$$
\tau\,(p^{B-R}q^R c_0)^2\ge S^{2B}.
$$

This proves the count is at least $m^B$. The integer check $1497502131000^{1792}<m\,10^{12\cdot1792}$ raised to the power $B$ proves $\ell^n<N$. Equivalently one can take just the first $N$ entries of the lazy list.

## Where the count changes

The checks in `verify` separate the choice of local grids from the cost of enforcing balances. These figures concern this particular list and the stated count certificate. They do not give a universal ceiling on all games of this form.

| Quantity | Checked interval |
| --- | --- |
| Ordinary growth $80640^{1/28}$ | $(1.497041870,1.497041871)$ |
| Before the group equation, $C_*^{1/1792}$ with $C_*=64\cdot103680\cdot80640^{63}$ | $(1.500730698,1.500730699)$ |
| After the group equation, $(\sum U)^{1/1792}$ using rounded counts | $(1.497463786,1.497463787)$ |
| Fraction $\sum U/C_*$ | $(0.02013,0.02014)$ |
| Marked multiplicity $\sum W/\sum U$ | $(32.13,32.14)$ |
| Marked amplitude $a_W/\sum U$ after Gaussian normalization | $(0.3278,0.3279)$ |
| Tree count per large balance $\tau^{1/R}$ | $(25,26)$ |
| Rounded box and log-loss factor for the entire large graph | $(0.07,0.08)$ |
| Geometric gain $F_0$ per small block | $(62782,62783)$ |

The raw count ignores a necessary equation and is only a comparison. The window excludes less than one billionth of the rounded unmarked mass per edge. Each of the $R$ marked edges pays the amplitude cost but also gets a factor $\tau^{1/(2R)}>5$ once trees and the lattice volume are combined. Increasing degree decreases $R/B$ and thus the frequency of this net gain. The third balance uses previously unused zero-slope directions and preserves the large graph's count as a factor. The common penalty test retains every listed support.

## Invertibility and distinctness

Each resulting support $S$ has ten cells per grid, one additional cell per group, 4095 more for the large tree, and $35\cdot19$ more for the small trees. Thus $|S|=r$. To solve $M_S x=d$ for any right side, solve each local tree system with the extra cells initially zero. Adjust the $E$ direction in each group to satisfy the group row, using its slope one. For any remaining vertex discrepancy, route it on the marked spanning tree, with vertex 0 absorbing the total imbalance. A tree edge flow is a signed sum over the corresponding cut. For a required change $u$ in the edge's raw second charge, add

$$
\frac{u}{c-sa}(D_{\rm second}-sD_E).
$$

This leaves the group equation fixed. Finally route the remaining discrepancies on each small tree. Change the $D$ grid by its direction times the required raw change divided by its signed third slope. The denominator is a nonzero integer and the two older balances are unchanged. This proves invertibility over the rationals. For a unit right side the initial entries are bounded by one and confined to at most one grid. The first adjustment has magnitude at most six and affects at most one group. Each cut sum has magnitude at most $1+6(1+6)=43$, because the adjusted edge contributes at most once to a cut. The denominator has magnitude at least one. Before the small correction the sum of absolute adjustment amplitudes per group, including the initial local solve counted as one unit, is at most $b_0=1+6+3\cdot43$. Each term affects at most six cells of the third charge with coefficients of magnitude at most its amplitude. Thus every small cut requires at most $1+6Bb_0$, and every final entry is bounded by $b_0+1+6Bb_0\le1000B$, giving $\|M_S^{-1}\|_2\le h$ by the Frobenius norm.

In a grid with eleven cells the primitive integer kernel direction is unique up to sign, since the tree has one added edge with coefficient one. The absolute first slope identifies $E$ and $H$ by values one and two. At first slope zero the second slope distinguishes $F$ from $D$ by being nonzero. Thus the support recovers both families of tree marks, even when they overlap. Invertibility now forces any two appearances of the same support to have the same reference masses $M_S^{-1}b$, hence both degrees in every grid. The checker rejects repeated (mask, first degree, second degree) keys for ordinary grids and across all $E$ catalogs. Thus $E$ fixes the multiplier. The same key check within each multiplier resolves $F,H,D$. This proves distinctness of the full list.

## Simultaneous rational face test

Write $H_S=M_S^{-1}$ and $u$ for the reference point, extended by zero. By the local gap tests the vector $\lambda=H_S^T(Qu)_S$ satisfies

$$
M_S^T\lambda=(Qu)_S,\qquad M_e^T\lambda-(Qu)_e\ge1\quad(e\notin S).
$$

The code checks $\|Q\|_2\le q$ via absolute row sums and $\|M_e\|_2\le3$ since a column has at most two local entries, one group entry and two entries per graph, all of magnitude one. Let $c$ select the column-sum equations, so $c^TM=\mathbf1^T$ and $c^Tb=L$. Write $P=I-cc^T/(c^Tc)$. In coordinates $x_S=u_S+H_S d$ we need $c^Td=0$. The objective on that hyperplane, up to a constant, is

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

Finally subtract a common integer larger than every entry of $A$ from all entries. This leaves the maxima unchanged and makes their values negative. In a block diagonal game of $k$ copies, for any tuple of these maxima with shifted values $v_i<0$, the block masses proportional to $-1/v_i$ strictly maximize $\sum_i v_i m_i^2$ on the mass simplex. They are positive and varying any within-block proportions locally decreases that block's normalized payoff. Thus $U_{kn}\ge N^k$, giving the claimed asymptotic bound.

For completeness, two strict local maxima cannot have nested supports. The larger support's relative interior maximum has strictly negative quadratic part on every nonzero tangent direction in that face, since along a tangent line its linear term vanishes and the maximum is strict. The restriction is therefore strictly concave and has no other local maximum in the face. This also excludes two different maxima on the same support. Counting subsets alone gives $U_n\le 2^n$, proving the upper endpoint.
