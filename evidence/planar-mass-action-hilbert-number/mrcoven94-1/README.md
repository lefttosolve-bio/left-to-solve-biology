# Twelve limit cycles in a reversible trimolecular network

For [planar-mass-action-hilbert-number](https://lefttosolve.com/biology/p/planar-mass-action-hilbert-number), the single rational network in `run.py` has at least **12 distinct isolated periodic orbits** in the open positive quadrant. Thus
$$
W(3) \ge 12,\qquad M(3) \ge 12,\qquad S(3) \ge 12.
$$
The interval `["12", "12"]` counts the twelve certified annuli, with one cycle guaranteed in each. The total number of cycles of the example and the three maxima could be larger.

Run `python3 -I run.py` with Python 3.12. The check takes about a second locally and uses only the standard library. All arithmetic in the certificate uses integers and exact fractions. The program refuses optimized execution because it needs assertions.

## Network and coordinates

Each row of `REACTIONS` specifies two reactions. The complexes are exponent pairs, and the two numerators divided by `DEN` are the rates in the listed and reverse directions. In particular a row with complexes $a,b$ and rates $k,l$ contributes
$$
(b-a)(k x^{a_1} y^{a_2}-l x^{b_1} y^{b_2}).
$$
The checker sums these terms, checks positivity, molecularities and reverse edges, and runs breadth-first search from every vertex. All 30 directed reactions belong to one strongly connected component on the ten complexes of molecularity at most three. The checker also verifies the strict boundary coefficient inequalities.

Write $z=(x,y)^T$, $w=(X,Y)^T=T(z-z_*)$, where
$$
z_*=10^{-5}(158176,21684)^T,\qquad
T=10^{-5}\begin{pmatrix}77740&15093\\-62901&733069\end{pmatrix}.
$$
After checking both inverse identities, the program substitutes $z=z_*+T^{-1}w$ into the assembled field and multiplies by $T$. The transformed field $(F,G)$ has zero constant term and linear part $(\mu X-Y,X+\mu Y)$ with $7\cdot10^{-226}<\mu<8\cdot10^{-226}$. This verifies the exact equilibrium and explains why working precision matters here.

## The disk and the thirteen curves

Put $r^2=X^2+Y^2$, $\rho_j=10^{-10}(3/2)^j$ for $0\le j\le12$, and $R=2\rho_{12}$. The row sums of absolute values of $T^{-1}$, multiplied by $R$, are strictly smaller than the corresponding entries of $z_*$. Hence the closed disk maps into the open positive quadrant.

Use $\|B_d\|_1$ for the sum of absolute coefficients of a homogeneous polynomial of degree $d$. Then $|B_d(w)|\le\|B_d\|_1r^d$. The linear contribution to $XG-YF$ is exactly $r^2$, and the checker bounds
$$
\sum_{d=2}^3(\|F_d\|_1+\|G_d\|_1)R^{d-1}<10^{-6}.
$$
Consequently $\dot\theta>1-10^{-6}$ everywhere on the punctured disk. There are no other equilibria there.

The program constructs $H=r^2/2+\sum_{d=3}^{30} H_d$ deterministically. Degree by degree it takes the negative contribution of the quadratic and cubic field to the derivative so far. In even degrees it subtracts the circle mean times $r^d$. For the resulting right hand side $B$ it solves
$$
(-Y\partial_X+X\partial_Y)H_d=B
$$
by the recurrence $(j+1)h_{j+1}-(d-j+1)h_{j-1}=B_j$, indexed by the exponent of $Y$, with missing coefficients zero. It checks this identity before rounding the coefficients to multiples of $10^{-270}$. This rounding defines the actual rational polynomial used below. The verifier differentiates it afresh against the full field, so the proof needs no approximation assumption about the recurrence or the rounding.

Set $b_d=\|H_d\|_1 R^{d-2}$ for $d\ge3$. The checked bound $\sum d b_d<10^{-6}$ gives $XH_X+YH_Y>(1-10^{-6})r^2$ for $0<r\le R$. Also, for $\eta=2\sum b_d$,
$$
(1-\eta)r^2\le 2H\le(1+\eta)r^2.
$$
On the outer circle $(1-\eta)R^2>\rho_{12}^2$. For each $j$ the checker sets $l_j=9999\rho_j/10000$, $u_j=10001\rho_j/10000$ and verifies
$$
(1+\eta)l_j^2<\rho_j^2<(1-\eta)u_j^2.
$$
The shells are strictly separated and contained in the disk. Strict radial monotonicity and the implicit function theorem give one smooth star-shaped Jordan curve $C_j$ in the disk at each level $H=\rho_j^2/2$, with radius strictly between $l_j$ and $u_j$ on every ray.

## Exact sign test and isolation

The complete Lie derivative $P=H_XF+H_YG$ has degree at most 32. For even $d$ the program takes $L_d$ to be the coefficient of $X^d$ in $P_d$ and subtracts $L_d(X^2+Y^2)^{d/2}$ using binomial coefficients. Write $E_d$ for the remaining polynomial, including the whole of every odd degree. In particular the calculation retains the effects of $\mu$ and both degrees above 30.

On shell $j$, bound each radial term by the ordered endpoints $L_dl_j^d,L_du_j^d$. Add these intervals and widen by $e_j=\sum_d\|E_d\|_1u_j^d$ on both sides. The resulting interval has sign $(-1)^j$ and its distance from zero exceeds both $10^{-246}$ and $10^8 e_j$ on every shell. Thus the field crosses the entire inner curve outward and outer curve inward for each even $j$ paired with $j+1$. For odd $j$ the same statement holds in reversed time.

Each closed annulus is therefore trapping in the indicated time direction and contains no equilibrium. Poincaré–Bendixson gives a periodic orbit in its interior. For isolation, take the return map on the positive $X$ ray after one turn in that time direction. The angular speed bound guarantees a full turn in finite time, and strict crossing sends both endpoints into the open radial interval. The map is analytic by analytic dependence of the polynomial flow and transversality. It is strictly increasing by uniqueness of solutions using angle as independent variable. Hence every periodic orbit there gives a fixed point, since an increasing map has no higher-period points. The displacement has opposite endpoint signs and cannot vanish identically. Its interior zeros are isolated. The twelve open annuli are disjoint, and the invertible affine map preserves isolation and distinctness.

## Origin and credit

[Craciun and Erban (2025)](https://arxiv.org/abs/2406.05057) introduced the chemical Hilbert numbers studied here. Earlier submissions include [#99 by chambersmason](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/99) for $M(3)\ge5$, [#109 by sobrien032](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/109) for $W(3)\ge9$, and [#282 by dr-jun](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/282) for $W(3)\ge10$.

The search started from the field in #282 and used its approach of testing alternating polynomial barriers. Numerical continuation in cubic coefficients with a normalized rotating linear part led to a candidate with eleven vanishing nonlinear focal values. A high-precision perturbation targeted twelve positive roots in squared radius, between the selected levels. A rational affine map and rational rates then gave the table above. The search used floating point and multiprecision arithmetic. No search output other than the explicit rational data is needed to check the bound, and no claim about an exact degenerate focus or unfolding rank enters the proof.
