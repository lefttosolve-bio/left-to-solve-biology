# More evolutionarily stable strategies from integer flows on a binary Cayley graph

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), set

$$
\ell=1.497496068241,\quad B=53248,\quad
n=1764B=93929472,\quad
m=1+\lfloor\ell^{1764}\rfloor,\quad N=m^B.
$$

I give a symmetric integer matrix $A$ with $U(A)\ge N$. In particular

$$
1.497496068241 < N^{1/n} \le \gamma \le 2.
$$

This adds 0.000012316262 to the lower endpoint of [#462, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462). That construction counted flows recursively on a fan. Its graph restricted which groups could carry the extra grid needed to route a balance correction. The new 26-regular graph on 4096 vertices raises the fraction of groups carrying that extra grid from $12/252$ to $4095/53248$. A Gaussian sum on the integer flow lattice gives a rigorous lower bound on the weighted count for every tree. The program bounds the error separately at each possible flow value. No normal approximation or limit theorem is assumed.

I adapted the local enumeration, mask generation and simultaneous face proof from #462. The reward weights change from $(22,24,7)$ to $(21,22,6)$, increasing the catalog of second exceptions while preserving all 103680 first exceptions. Credit also goes to [#445, Nyovelt](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445) for the related hierarchical charge construction, and to TheBeems for [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380) and [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350) on the transportation grids, multipliers and penalty approach. This builds on the earlier work credited there, including jaykobdetar and woud420.

Run `python3 -I run.py` with Python 3.12. The program uses integers and fractions. It checks a compressed list by local enumeration, a common rational certificate for all its faces and a lower bound on the list length. It also generates the first support. The output interval is for the asymptotic growth rate.

## Matrix

Take the 12-bit vectors, numbered $0,\ldots,4095$. For each of the 26 entries $g$ of `GEN` in order, take all edges $(v,v\mathbin{\mathrm{xor}}g)$ in increasing $v$ for which the first endpoint is smaller. Use this orientation throughout. The graph is simple and connected since the generators are distinct, nonzero and include every coordinate bit. Put $R=4095$. Each edge carries a group of $K=63$ ordered grids, giving 3354624 grids in total. Each grid has 28 cells. Cell $4j+i$ is in row $i$ and column $j$, numbered from zero. Define $z$ and $y$ as the sums in the first two rows over columns $\{0,1,2\}$ and $\{0,3,4\}$ respectively.

Use the following $r=33603583$ equations $Mx=b$.

1. In every grid the seven column sums equal 16 and the first three row sums equal 28. Write $C$ for this local matrix. The remaining row sum is also 28.
2. On each edge the sum of $z$ over the group is 1510.
3. At each vertex except zero the incoming sum minus the outgoing sum of $\sum_{\rm group} y-1512$ is zero.

Let $L=112KB$. The symmetric reward $Q$ is block diagonal over individual columns. For entries $(a,b,c,d)$ in column $j$ the quadratic form is

$$
w_j((a-b)^2+(c-d)^2)+6(a+b-c-d)^2,
\qquad w_j=21\ (j<3),\quad w_j=22\ (j\ge3).
$$

Put $q=64$, $h=200r$ and

$$
T=1+h^2q+(3h+1)h^2q^2 L,\qquad
A=L^2Q-T(LM-b\mathbf1^T)^T(LM-b\mathbf1^T).
$$

The functions `rhs`, `column` and `game` specify every entry. In variables $x=Lp$ for a simplex vector $p$, the payoff is $x^TQx-T\|Mx-b\|^2$. The reference arrays satisfy $Mx=b$. The last section constructs the exact stationary points.

## Local certificates

For an ordinary grid use four columns with 16 in a single row, one per row. The remaining columns correspond to the three edges of a tree on the four rows. For edge $il$, delete the edge and let $d$ be the size of the component containing $l$. Put $4d$ in row $i$ and $16-4d$ in row $l$ of its column. The code checks the margins. It selects the first three columns from these seven, then applies every permutation within the two column classes. The latter permutations preserve the reward and $z$. The code computes $y$ and its slope after permutation.

The ten positive cells $I$ form a tree on the four row and seven column nodes, by subdividing the three tree edges and attaching four leaves. Thus $C_I$ is invertible with inverse entries of magnitude at most one. Indeed, negate the row equations to get a reduced incidence matrix. For a unit right side the unique solution sends one unit along the path to the omitted node, with signs given by orientation.

In this local test $m$ denotes a multiplier, separate from the integer in the definition of $N$. For each absent cell $e$ add one there and alternate signs starting at minus one along the path between its endpoints. This direction $D_e$ satisfies $CD_e=0$ and has no other entry off $I$. For $m\in\{-12,-4,4,12\}$ define

$$
s_e=zD_e,\qquad g_e(x)=m s_e-D_e^TQx.
$$

Solving $C_I^T\pi=(Qx)_I-m z_I^T$ gives $g_e(x)=C_e^T\pi+m z_e-(Qx)_e$. The multiplier on each vertex balance row is zero. All 80640 ordinary labeled arrays $v$ have every gap positive for all four multipliers.

An exceptional grid adds one cell $e$. The code checks $D_e^T Q D_e>0$ and takes $x=v+tD_e$ where $t=g_e(v)/(D_e^T QD_e)$ is a positive even integer. It requires all eleven masses positive, $g_e(x)=0$ and every other gap strictly positive. The new equality extends the active stationarity equations to the enlarged support. The remaining gaps are integers at least one. Write $s=zD_e$ and $a=yD_e$. The types used are

* $E$ with $s=1$ and $t\equiv2\pmod4$,
* $F$ with $s=0$ and $a>0$,
* $H$ with $s=2$.

| Multiplier | E | F | H |
| ---: | ---: | ---: | ---: |
| -12 | 28800 | 40896 | 0 |
| -4 | 23040 | 40128 | 1728 |
| 4 | 23040 | 40128 | 1728 |
| 12 | 28800 | 40896 | 0 |

An unmarked group uses one $E$ and 62 ordinary grids. A marked group uses one $E$ and one $F$ or $H$ at a different position, with the same multiplier, and 61 ordinary grids. If the second grid has slopes $(s,c)$ and $E$ has slopes $(1,a)$, require $c-sa\ne0$. Thus we can change the second charge while preserving the first, even for an $H$ grid.

## The compressed support list

Use monomials $X^{\lfloor z/4\rfloor}Y^{y/2}$ for local arrays. Only $E$ has nonzero first-charge remainder, always two. Write $V$ for the ordinary polynomial, $E$ for the sum over multipliers and $P$ for the sum of products of compatible exceptional pairs at common multiplier. With $[X^{377}]$ imposing the group equation, the unmarked and marked group polynomials are

$$
U=63[X^{377}]V^{62}E,\qquad W=63\cdot62[X^{377}]V^{61}P.
$$

The positional factors assign one or two distinct labeled slots. In `power`, divide ordinary second degrees by two since ordinary $y$ is divisible by four. For each first degree use one integer with radix $2^{96}$ for the second degree. Start at $2^{60}$ with external scale $2^{-60}$. After each multiplication discard the lowest 16 bits of every digit and multiply the scale by $2^{16}$. The shift and mask retain the upper 80 bits of each original digit. Just before division at step $j$ the total unscaled coefficient mass is at most $80640^j/2^{16(j-1)-60}<2^{96}$, checked at each step. Thus no intermediate carries affect the result. Dropping a first degree outside the indicated range and rounding down can only decrease the coefficients. After step 61 the external scale is integral. Restore the original second degrees and multiply by $VE$ or $P$ before extracting the group coefficient. Below, $U_k,W_k$ denote the resulting integer lower bounds at second degree $756+k$.

The list in `supports` uses every spanning tree of the graph, marking exactly its edges. Take all integer circulations $f$ with $|f_e|\le240$, so the net flow at each vertex is zero. Put a group on each edge from `group_list` with $\sum y/2=756+f_e$ and the prescribed mark. The net flow condition imposes the vertex equations. The bit sets in `reachable` skip only impossible ordinary degree pairs, by the recurrence of adding one monomial at a time. The list uses full local catalogs, even where the count discarded terms. A tuple of masks specifies the support by taking bit $j$ of grid $i$ to mean coordinate $28i+j$. The proof of distinctness below applies to this whole list.

For each fixed tree the list length is at least

$$
\sum_{f\in\Lambda,\ \max|f_e|\le240}\ \prod_e C_e(f_e),
\quad C_e(k)=\begin{cases}W_k & e\text{ marked},\\ U_k & e\text{ unmarked},\end{cases}
$$

where $\Lambda$ is the lattice of integer circulations. The next sections give the same lower bound for every tree.

## Tree count and Gaussian mass

Let $D$ be the incidence matrix with vertex zero removed. A maximal minor vanishes if the edges contain a cycle. Otherwise the edges form a spanning tree and leaf elimination gives determinant $\pm1$. Thus $\tau=\det(DD^T)$ counts trees by Cauchy-Binet. The full Laplacian has eigenbasis $(-1)^{v\cdot x}$ for binary dot products, with eigenvalues twice the number of generators $g$ with $v\cdot g=1$. Only the constant character has eigenvalue zero. The coefficient of $t$ in the determinant after adding $tI$ is both the product of nonzero eigenvalues and the sum of the $R+1$ identical principal cofactors. This proves `tree_count`.

Partition $D=[D_0,D_1]$ with $D_0$ a tree block. Put $J=D_0^{-1}D_1$. The columns of $(-J^T,I)^T$ form an integer basis of $\Lambda$ because the non-tree coordinates are free integers. Their Gram determinant is

$$
\det(I+J^TJ)=\det(I+JJ^T)=\det(DD^T)=\tau.
$$

Use $s=1505$ and $G(k)=\exp(-k^2/(2s))$. Give $f\in\Lambda$ probability proportional to $\prod_e G(f_e)$. Its normalizing sum $Z$ satisfies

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

All transcendental bounds here have rational certificates. `exp_bounds` divides the nonnegative argument by 32, uses odd and even Taylor polynomials of degrees 23 and 24 for the exponential at the negated argument, then squares five times. Each Horner step and squaring rounds outwards at scale $S=10^{25}$. The alternating terms decrease on $[0,1]$. The lower bound on $\pi$ follows by the alternating arctangent series in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, also immediate from the tangent addition formula and the angle range. Thus $\texttt{ROOT}/S\le\sqrt{2\pi s}$ by integer square root.

Finally `verify` uses $p=\lfloor a_U\,\texttt{ROOT}/m\rfloor$, $q=\lfloor a_W S/m\rfloor$ and a positive rational $c_0\le P_0 e^{-E_0}$. The exact integer comparison after clearing denominators is

$$
\tau\,(p^{B-R}q^R c_0)^2\ge S^{2B}.
$$

This proves the count is at least $m^B$. The integer check $1497496068241^{1764}<m\,10^{12\cdot1764}$ raised to the power $B$ proves $\ell^n<N$. Equivalently one can take just the first $N$ entries of the lazy list.

## Invertibility and distinctness

Each resulting support $S$ has ten cells per grid, one additional cell per group, and 4095 more for the marked edges. Thus $|S|=r$. To solve $M_S x=d$ for any right side, solve each local tree system with the extra cells initially zero. Adjust the $E$ direction in each group to satisfy the group row, using its slope one. For any remaining vertex discrepancy, route it on the marked spanning tree, with vertex 0 absorbing the total imbalance. A tree edge flow is a signed sum over the corresponding cut. For a required change $u$ in the edge's raw second charge, add

$$
\frac{u}{c-sa}(D_{\rm second}-sD_E).
$$

This leaves the group equation fixed. It proves invertibility over the rationals. For a unit right side the initial entries are bounded by one and confined to at most one grid. The first adjustment has magnitude at most six and affects at most one group. Each cut sum has magnitude at most $1+6(1+6)=43$, because the adjusted edge contributes at most once to a cut. The denominator has magnitude at least one. Hence inverse entries have magnitude at most $1+6+3\cdot43<200$, giving $\|M_S^{-1}\|_2\le h$ by the Frobenius norm.

The support determines the marked groups by counting occupied cells. In a grid with eleven cells the primitive integer kernel direction is unique up to sign, since the tree has one added edge with coefficient one. The absolute first slope distinguishes $E,F,H$. Invertibility now forces any two appearances of the same support to have the same reference masses $M_S^{-1}b$, hence both degrees in every grid. The checker rejects repeated (mask, first degree, second degree) keys for ordinary grids and across all $E$ catalogs. Thus $E$ fixes the multiplier. The same key check within each multiplier resolves $F$ and $H$. This proves distinctness of the full list.

## Simultaneous rational face test

Write $H_S=M_S^{-1}$ and $u$ for the reference point, extended by zero. By the local gap tests the vector $\lambda=H_S^T(Qu)_S$ satisfies

$$
M_S^T\lambda=(Qu)_S,\qquad M_e^T\lambda-(Qu)_e\ge1\quad(e\notin S).
$$

The code checks $\|Q\|_2\le q$ via absolute row sums and $\|M_e\|_2\le3$ from the column types. Let $c$ select the column-sum equations, so $c^TM=\mathbf1^T$ and $c^Tb=L$. Write $P=I-cc^T/(c^Tc)$. In coordinates $x_S=u_S+H_S d$ we need $c^Td=0$. The objective on that hyperplane, up to a constant, is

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
