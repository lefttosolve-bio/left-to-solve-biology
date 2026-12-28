# Thirteen hyperbolic limit cycles in one reversible trimolecular network

For [planar-mass-action-hilbert-number](https://lefttosolve.com/biology/p/planar-mass-action-hilbert-number), the rational network in `run.py` has **at least 13 distinct hyperbolic limit cycles** in the open positive quadrant. All thirteen surround the same equilibrium. Seven are repelling and six are attracting, alternating from the inside out. This proves

$$
W(3)\ge 13,\qquad M(3)\ge 13,\qquad S(3)\ge 13.
$$

The interval `["13", "13"]` counts the cycles certified here, one per disjoint annulus. The system may have other cycles. No upper bound is claimed.

Run `python3 -I run.py` with Python 3.12. The verifier uses only standard-library integers and exact fractions. It rejects optimized execution because assertions are part of the proof. The reaction table and all certificate parameters are in the script.

## From reactions to a rotating field

Each row of `REACTIONS` gives two distinct complexes $a,b$ and the positive integer numerators of the forward and reverse rates $k,l$, both with denominator `DEN`. For $z=(x,y)^T$ put $z^a=x^{a_1}y^{a_2}$. The row contributes

$$
(b-a)(k z^a-l z^b)
$$

to the mass-action field. The verifier sums these contributions, checks all rates and both ends of every reaction, and checks that every directed edge has its reverse. Breadth-first search from each vertex reaches all ten complexes $(i,j)$ with $i,j\ge0$ and $i+j\le3$. Thus the 30 reactions form a reversible network with one strongly connected component. The program also checks that the coefficients on the two coordinate boundaries are strictly positive and that the sum of the two field coefficients at every cubic monomial is strictly negative.

Use $w=(X,Y)^T=T(z-z_*)$, where

$$
z_* =10^{-5}(118700,105260)^T,\qquad
T=10^{-5}\begin{pmatrix}85760&-4000\\-51430&168880\end{pmatrix}.
$$

The verifier checks both inverse identities for $U=T^{-1}$. It substitutes $z=z_*+Uw$ into the assembled field and multiplies by $T$ to get $A=(F,G)^T$. The constant term vanishes exactly. The linear term is $(\mu X-Y,X+\mu Y)^T$ with $-10\cdot10^{-323}<\mu<-9\cdot10^{-323}$. 

Write $r^2=X^2+Y^2$, $R=10^{-10}$ and $\epsilon=10^{-8}$. Each component of $z_*$ exceeds $R$ times the absolute row sum of $U$ in that component. This places the entire closed disk $r\le R$ strictly inside the positive quadrant after undoing the coordinate change.

A subscript $d$ denotes the homogeneous part of degree $d$, and $\|B_d\|_1$ is the sum of the absolute values of its coefficients. Then $|B_d(w)|\le\|B_d\|_1r^d$. The checker verifies

$$
\sum_{d=2}^3(\|F_d\|_1+\|G_d\|_1)R^{d-1}<\epsilon.
$$

Since the linear term contributes $r^2$ to $XG-YF$, the angular speed is greater than $1-\epsilon$ on the punctured disk. This excludes equilibria there and gives a transverse ray for a return map.

## Two polynomial tests

Let $\mathcal L B=F B_X+G B_Y$. The program constructs rational polynomials $H,V$ through degree 34. They serve different purposes.

* $H$ starts with $H_2=r^2/2$. The first test uses $P=\mathcal L H$ to prove strict crossing of two closed curves per annulus.
* $V$ starts in degree one. The second test uses $D=\operatorname{div} A+\mathcal L V$ to prove hyperbolicity throughout each annulus.

For either polynomial, the construction takes the negative of the already known degree-$d$ contributions from $A_2,A_3$ and, for $V$, the divergence term. It removes the circle mean in even degree by subtracting a multiple of $r^d$. For the resulting row $B$, it solves $(-Y\partial_X+X\partial_Y)h=B$. With index $j$ the exponent of $Y$, the recurrence is

$$
(j+1)h_{j+1}-(d-j+1)h_{j-1}=B_j
$$

with missing entries zero. The code checks this identity before rounding each coefficient to a multiple of $10^{-390}$ by exact rational arithmetic. The rounding defines the test polynomials. The proof uses the complete expressions $P,D$ recomputed from those polynomials, including the linear dilation and degrees 35 and 36. It needs no assumption about truncation or the accuracy of the search.

## Geometry of the annuli

The verified inequality

$$
\sum_{d=3}^{34} d\|H_d\|_1R^{d-2}<\epsilon
$$

implies $XH_X+YH_Y\ge(1-\epsilon)r^2$ and $(1-\epsilon)r^2\le 2H\le(1+\epsilon)r^2$. In particular $H$ is strictly increasing along each ray for $0<r\le R$.

For $i=0,\ldots,12$, set

$$
m_i=2^i10^{-14},\qquad \delta_i=10^{-5}m_i,\qquad e_i=10^{-7}m_i.
$$

Take the levels $2H=\rho^2$ for $\rho=m_i-\delta_i$ and $\rho=m_i+\delta_i$. For both choices the checker proves

$$
(1+\epsilon)(\rho-e_i)^2<\rho^2<(1-\epsilon)(\rho+e_i)^2.
$$

Each level therefore meets every ray exactly once inside $|r-\rho|<e_i$. The nonzero radial derivative and the implicit function theorem give smooth star-shaped Jordan curves. The two curves bound a closed annulus inside $|r-m_i|<2\delta_i$. The verifier checks that the thirteen larger radial intervals are strictly separated, avoid zero and lie below $R$.

## Signs, existence and hyperbolicity

For each of $P,D$, the checker writes each even-degree row as $L_d r^d+E_d$, taking $L_d$ from the coefficient of $X^d$ and subtracting the binomial expansion. Odd rows go entirely into $E_d$. On $a\le r\le b$, each radial term lies between the ordered endpoints $L_da^d,L_db^d$. Sum those intervals and widen on both sides by $\sum_d\|E_d\|_1b^d$.

All 39 resulting intervals exclude zero. Each distance from zero exceeds $10^{-357}$ and $10^8$ times its widening. The signs are

| Expression and radial interval | Even $i$ | Odd $i$ |
| --- | --- | --- |
| $P$ within $e_i$ of the inner level radius | negative | positive |
| $P$ within $e_i$ of the outer level radius | positive | negative |
| $D$ within $2\delta_i$ of $m_i$ | positive | negative |

Thus each annulus traps trajectories in forward time for odd $i$ and backward time for even $i$. In that direction the angular bound gives a continuous one-turn return map on the closed segment cut out by the positive $X$ ray. Strict crossing sends both endpoints into the interior. A fixed point gives a periodic orbit in the open annulus. Equivalently, Poincaré–Bendixson applies since there are no equilibria in the annulus.

For any such orbit of period $\tau$ in original time, $\int_0^\tau\mathcal L V\,dt=0$ by periodicity. The planar variational equation has a unit tangent multiplier, so Liouville's formula gives the transverse multiplier

$$
\exp\left(\int_0^\tau\operatorname{div}A\,dt\right)
=\exp\left(\int_0^\tau D\,dt\right).
$$

It is greater than one for even $i$ and less than one for odd $i$. The cycles are hyperbolic and hence isolated. Disjointness and isolation persist under the invertible affine map.

## Search and credit

The starting point was [#425, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/425), which certified twelve cycles. This verifier adapts its graph, coordinate and polynomial checks. Earlier work on the same problem includes [#282, dr-jun-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/282), [#109, sobrien032-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/109), [#99, chambersmason-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/99) and [#438, DataCraftsmanAU-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/438).

Numerical continuation in cubic fields with normalized linear rotation located a crossing of the twelfth nonlinear focal value while the first eleven were constrained to vanish. A high-precision solve targeted a radial derivative proportional to $r^2\prod_{i=0}^{12}(r^2-m_i^2)$ through degree 28. A rational coordinate change and positive rational rates then gave the network above. Only the explicit rational example enters the proof. No claim about an exact degenerate focus, its rank or its cyclicity is needed.

[Craciun and Erban, Table 1 (2024/25)](https://arxiv.org/html/2406.05057v2) provides the chemical Hilbert number definitions and historical comparisons. See also [Boros and Hofbauer (2022)](https://arxiv.org/abs/2202.10406) for deficiency-one networks. The count matches the classical general cubic example of C. Li, C. Liu and J. Yang, “A cubic system with thirteen limit cycles,” Journal of Differential Equations 246 (2009), 3609–3619. Shi Songling's four-cycle quadratic example (1980) concerns the separate quadratic question. This certificate makes no quadratic claim or claim of optimality for general cubics.
