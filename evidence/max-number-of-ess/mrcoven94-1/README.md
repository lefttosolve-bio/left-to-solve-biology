# A fan of transportation grids improves the ESS growth bound

For one symmetric integer game I obtain

$$
n=444528,\qquad U_n\ge N=96948777707\cdot 2^{258919},
\qquad \gamma\ge N^{1/n}>1.497483751979.
$$

This improves the bound 1.497478929825 in [TheBeems, PR 420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420). I used its description of the transportation grids, group multipliers, local cycles and penalty method, including the earlier work it credits to jaykobdetar, woud420 and [PR 350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350) and [PR 380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380).

Here the groups are edges of a graph. Twelve simultaneous balance equations replace a single global equation. The groups with a second exceptional grid form a spanning tree. This gives many choices of which groups can correct the balances. I also allow a second exceptional grid with first-charge slope two, paired with a slope-one grid by a determinant test. I use only four group multipliers and no twelve-cell grids.

Run `python3 -I run.py` with Python 3.12. The program constructs a compressed list, expands its first support, checks the local data and uniform bounds below, and tests the strict power inequality using integers. The count is for a specified subset. The interval is for the growth rate, whose upper bound 2 follows from the support antichain bound in the [problem](https://lefttosolve.com/biology/p/max-number-of-ess).

## Matrix

Use vertices 0 through 12. Add 14 directed edges from 0 to 1. In order for each $i=2,\ldots,12$, add 14 edges from $i-1$ to $i$, then 7 edges from 0 to $i$ (14 for $i=12$). Parallel edges are individually labeled. There are 252 edges. Each edge carries one group of 63 ordered grids. A grid has 28 coordinates, with cell $4j+i$ in row $i$ and column $j$, numbered from zero. Define $z$ and $y$ as sums in the first two rows over columns $\{0,1,2\}$ and $\{0,3,4\}$ respectively.

Use the following $r=159024$ equations $Mx=b$.

1. In every grid the seven column sums equal 16 and the first three row sums equal 28. Write $C$ for this local matrix. The remaining row sum is also 28.
2. On each edge the sum of $z$ over the group is 1510.
3. For each nonzero vertex, the incoming sum minus the outgoing sum of $\sum_{\rm group} y-1512$ is zero. Each traversal uses the edge's indicated direction.

Let $L=112\cdot63\cdot252$. The symmetric reward $Q$ is block diagonal over individual columns. For entries $(a,b,c,d)$ in column $j$ the quadratic form is

$$
w_j((a-b)^2+(c-d)^2)+7(a+b-c-d)^2,
\qquad w_j=22\ (j<3),\quad w_j=24\ (j\ge3).
$$

Put $q=64$, $h=200r$ and

$$
T=1+h^2q+(3h+1)h^2q^2 L,\qquad
A=L^2Q-T(LM-b\mathbf1^T)^T(LM-b\mathbf1^T).
$$

The functions `rhs`, `column` and `game` specify every entry. In variables $x=Lp$ for a simplex vector $p$, the payoff is $x^TQx-T\|Mx-b\|^2$. All reference arrays below satisfy $Mx=b$. The actual stationary points are obtained by the exact correction at the end.

## Local certificates

For an ordinary grid use four columns with 16 in a single row, one per row. The remaining columns correspond to the three edges of a tree on the four rows. For edge $il$, put four times the size of the component containing $l$ after deletion at $i$, and the complementary mass at $l$. The code checks the margins. It selects the first three columns from these seven, then applies every permutation within the two column classes. The latter permutations preserve the reward and $z$. The code computes $y$ and its slope after permutation.

The ten positive cells $I$ form a tree on the four row and seven column nodes, by subdividing the three tree edges and attaching four leaves. Thus $C_I$ is invertible with inverse entries of magnitude at most one. Indeed, negate the row equations to get a reduced incidence matrix. For a unit right side the unique solution sends one unit along the path to the omitted node, with signs given by orientation.

For each absent cell $e$ add one there and alternate signs starting at minus one along the path between its endpoints. This direction $D_e$ satisfies $CD_e=0$ and has no other entry off $I$. For $m\in\{-24,-8,8,24\}$ define

$$
s_e=zD_e,\qquad g_e(x)=m s_e-D_e^TQx.
$$

Solving $C_I^T\pi=(Qx)_I-m z_I^T$ gives $g_e(x)=C_e^T\pi+m z_e-(Qx)_e$. The multiplier on each balance row is zero. All 80640 ordinary labeled arrays $v$ have every gap positive for all four multipliers.

An exceptional grid adds one cell $e$. The code checks $D_e^T Q D_e>0$ and takes $x=v+tD_e$ where $t=g_e(v)/(D_e^T QD_e)$ is a positive even integer. It requires all eleven masses positive, $g_e(x)=0$ and every other gap strictly positive. The new equality extends the active stationarity equations to the enlarged support. The remaining gaps are integers at least one. Write $s=zD_e$ and $a=yD_e$. The types used are

* $E$ with $s=1$ and $t\equiv2\pmod4$,
* $F$ with $s=0$ and $a>0$,
* $H$ with $s=2$.

| Multiplier | E | F | H |
| ---: | ---: | ---: | ---: |
| -24 | 28800 | 39168 | 0 |
| -8 | 23040 | 38976 | 1728 |
| 8 | 23040 | 38976 | 1728 |
| 24 | 28800 | 39168 | 0 |

An unmarked group uses one $E$ and 62 ordinary grids. A marked group uses one $E$ and one $F$ or $H$ at a different position, with the same multiplier, and 61 ordinary grids. If the second grid has slopes $(s,c)$ and $E$ has slopes $(1,a)$, require $c-sa\ne0$. Thus we can change the second charge while preserving the first, even for an $H$ grid.

## Exact count and list

Use monomials $X^{\lfloor z/4\rfloor}Y^{y/2}$ for the local arrays. Only $E$ has nonzero first-charge remainder, always two. Write $V$ for the ordinary polynomial, $E$ for the sum over multipliers, and $P$ for the sum of products of compatible exceptional pairs with the determinant restriction. The unmarked and marked group polynomials are

$$
U=63[X^{377}]V^{62}E,\qquad W=63\cdot62[X^{377}]V^{61}P.
$$

In `power`, the ordinary second degrees are halved again. Divide out the gcd $d$ of ordinary coefficients and pack the second variable in radix $2^b$ with $b$ the bit length of $(80640/d)^{61}$. The sum of coefficients bounds every intermediate digit, so no carries occur. A first degree is pruned only if the target is exceeded or unreachable even with the maximum 12 per remaining grid. The code restores $d^{61}$ and the original second degrees before finishing the counts.

On edge $e$ use signed integer flow $f_e=\sum y/2-756$. Require conservation at every vertex and require the marked edges to form a spanning tree. These two conditions interact only through the local choices. The following recursion counts them together.

For each two-terminal subgraph, store two arrays indexed by net flow from source to sink. Internal vertices are balanced. State 0 is a spanning forest of two components separating the terminals. State 1 is a spanning tree. A single edge has arrays $(U,W)$ shifted by 756. In series the flows agree and in parallel they add. The allowed state pairs are

| Composition | Result 0 | Result 1 |
| --- | --- | --- |
| Series | (0,1), (1,0) | (1,1) |
| Parallel | (0,0) | (1,0), (0,1) |

Indeed, two separated forests in series trap an internal component, and two trees in parallel create a cycle. In either operation an internal component missing both child terminals could never join the final tree. This proves the recursion by gluing components and also shows that every retained choice has a unique decomposition. Starting with the first bundle, compose in series with the next path bundle, then in parallel with the new bundle from vertex 0. Use state 1 and flow zero at the end.

All truncations select actual prefixes. On one edge keep $|f_e|\le155$ and take the largest multiple of $2^{998}$ no larger than each count. After a composition keep absolute flows at most 480. If the two child scales are $D_1,D_2$, the counts before compression are $D_1D_2$ times the integer array entries. For a node let $b$ be the maximum of zero and the largest entry's bit length minus 38. Each entry $c$ becomes $\lfloor c/2^b\rfloor$ and the scale acquires a factor $2^b$. This retains the indicated number of choices from the start of the ordered list in each bin. The same rule applies at leaves after the initial division. No omitted choices contribute to $N$.

The functions `group_list`, `Node.split` and `supports` define the list in full. A product is ordered with the right child varying fastest. The root count including its scale is exactly $N$. For expansion, `reachable` just skips impossible ordinary degree pairs. The expansion is unnecessary for the uniform certificate.

## Invertibility and distinctness

Each resulting support $S$ has ten cells per grid, one additional cell per group, and twelve more for the marked edges. Thus $|S|=r$. To solve $M_S x=d$ for any right side, solve each local tree system with the extra cells initially zero. Adjust the $E$ direction in each group to satisfy the group row, using its slope one. For any remaining vertex discrepancy, route it on the marked spanning tree, with vertex 0 absorbing the total imbalance. A tree edge flow is a signed sum over the corresponding cut. For a required change $u$ in the edge's raw second charge, add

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
