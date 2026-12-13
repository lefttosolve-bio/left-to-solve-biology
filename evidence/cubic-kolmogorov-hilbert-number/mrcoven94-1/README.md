# Nine limit cycles in a single rational cubic Kolmogorov system

This certificate proves $H_K(3)\ge 9$. All nine isolated cycles surround
$(1,1)$ and lie in $(1/2,3/2)^2$. The integer in `claim.json` counts the
nine disjoint intervals certified to contain cycles. Additional cycles
are possible.

## Exact witness

Let $u=x-1$, $v=y-1$. Divide the nine signed integers in `NUM` in
`run.py`, in order, by $10^{240}$ to get
$(a,b,\mu,p_{20},p_{11},p_{02},q_{20},q_{11},q_{02})$.
The system is $\dot x=xp$, $\dot y=yq$ with

$$
p=(\mu+a)u-bv+p_{20}u^2+p_{11}uv+p_{02}v^2,
$$

$$
q=\frac{1+a^2}{b}u+(\mu-a)v+q_{20}u^2+q_{11}uv+q_{02}v^2.
$$

These formulas and the integers specify every coefficient exactly.
The checker verifies the equilibrium and degrees and multiplies out
the two population factors. Set $X=u$, $Y=-au+bv$. The inverse is
$u=X$, $v=(aX+Y)/b$. Both matrix products are checked. In these
coordinates the field $(F,G)$ has linear part
$(\mu X-Y,X+\mu Y)$ with $\mu<0$. Write $r^2=X^2+Y^2$.
For $\rho_i=2^i/10^{12}$, $0\le i\le9$, take $R=2\rho_9$.
Each absolute row sum of the inverse times $R$ is less than $1/2$.
This puts the entire closed disk inside the stated square. Only one
focus is used.

## Polynomial barriers and error bounds

Run `python3 run.py` with assertions enabled. All numerical checks use
integers and standard-library `Fraction` arithmetic.

The checker builds $H=r^2/2+\sum_{d=3}^{24}H_d$ in homogeneous rows.
At degree $d$ it negates the contribution from lower rows paired with
the nonlinear field, removes the circular mean times $r^d$ for even
$d$, and solves the rotation equation with operator
$-Y\partial_X+X\partial_Y$. It verifies this equation before rounding
the new row to multiples of $10^{-240}$. This is just a construction
of a particular rational polynomial. The proof uses the resulting
coefficients directly.

Write $\|\cdot\|_1$ for the sum of absolute coefficients. A homogeneous
row of degree $d$ is bounded in absolute value by its norm times $r^d$.
The checker verifies

$$
\sum_{d=3}^{24} d\|H_d\|_1 R^{d-2}<10^{-6},
\qquad
\delta=\sum_{k=2}^3(\|F_k\|_1+\|G_k\|_1)R^{k-1}<10^{-6}.
$$

Thus $r H_r\ge(1-10^{-6})r^2$ and $XG-YF\ge(1-\delta)r^2$.
Both are strictly positive on the punctured disk. In particular
$\dot\theta>0$ and there is no other equilibrium there.

Set $\eta=2\sum_{d=3}^{24}\|H_d\|_1R^{d-2}$. Then
$(1-\eta)r^2\le2H\le(1+\eta)r^2$. For each $i$ the code checks
$(1+\eta)l_i^2<\rho_i^2<(1-\eta)h_i^2$, where
$l_i=(1-10^{-4})\rho_i$ and $h_i=(1+10^{-4})\rho_i$.
Consequently $C_i=\{2H=\rho_i^2\}$ in the disk meets every ray
exactly once, strictly inside its shell $[l_i,h_i]$. The implicit
function theorem gives smooth star-shaped Jordan curves. The ten
closed shells are strictly separated.

The checker recomputes $P=H_XF+H_YG$ from scratch through degree 26,
including the dilation, the rounding effects and all top-degree terms.
For even $d$, take $L_d$ to be the coefficient of $X^d$ in $P_d$ and
subtract $L_d r^d$ to get the remainder $B_d$. For odd $d$ take
$B_d=P_d$. On each entire shell, sum the intervals with endpoints
$L_dl_i^d,L_dh_i^d$ and enlarge both ends by
$E_i=\sum_d\|B_d\|_1h_i^d$. No series tail is discarded.
The resulting intervals have signs

$$
-,\ +,\ -,\ +,\ -,\ +,\ -,\ +,\ -,\ +.
$$

Their distances from zero each exceed $10^{-230}$, $10^{10}E_i$
and $\sum_d |L_d|h_i^d/20$ (sum over even degrees).
Adjacent barriers therefore trap an annulus in forward or backward
time. A periodic orbit cannot cross any barrier since every crossing
would have the same direction.

## Route A with an analytic enclosure of the one-turn flow

For each $0\le i<9$ the rational transversal is
$(x,y)=(1+s,1+as/b)$, or $(X,Y)=(s,0)$, restricted to

$$
I_i=[(20001/20000)\rho_i,\ (19999/20000)\rho_{i+1}].
$$

The program checks strict separation and $2s<R$ on these intervals.
The linear rotation contributes zero to $\dot r$ and the dilation
contributes zero to $\dot\theta$. For the radial bound one must
include the dilation. With $\epsilon=\delta+|\mu|$ we have
$|\dot r|\le\epsilon r$ and $\dot\theta\ge1-\delta$.
Until a first exit from $[s/2,2s]$, integration over at most
$2\pi<7$ radians gives

$$
|r-s|\le D s,\qquad D=14\epsilon/(1-\delta)<1/50000.
$$

This excludes a first exit and ensures a full turn in finite time
inside the disk. The checker also verifies that for either endpoint
$s$ the whole enclosure $[(1-D)s,(1+D)s]$ lies in its respective
sign shell. Integration of $\dot H=P$ along the turn preserves that
strict sign for the change in $H$. Since $H$ increases strictly along
the ray, the one-turn displacement has opposite signs at the two
endpoints of each interval.

The return map is real analytic near each closed interval by analytic
dependence of the polynomial flow and transversality. Its displacement
has an interior zero and cannot vanish identically, so the zero is
isolated. Uniqueness of solutions of the scalar radial equation in
$\theta$ makes the return map strictly increasing, excluding higher
periods near a fixed point. Each such zero thus gives an isolated
limit cycle. Each fixed orbit crosses the positive ray once per turn,
so the disjoint intervals count distinct cycles. At their initial
points the orbits lie between the corresponding two levels of $H$
by the strict radial bounds, and they cannot touch those barriers.
No hyperbolicity assumption is needed.

## Discovery and credit

After fixing the positive equilibrium by spatial scaling and fixing
one time scale, the cubic family has nine parameters. Setting the trace
to zero leaves eight. Starting from the cubic seed of
[PR #290](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/290)
(dr-jun-1, eight cycles), I freed the linear frequency, explored the
locus of six vanishing focal quantities and followed branches with
seven vanishing quantities to a zero of the eighth. High-precision
Newton refinement and a perturbation targeting radial roots near
$r^2=2\rho_i^2$ suggested the integers above. The proof needs no
accuracy assumption about that search or any claim about the limiting
weak focus. The barrier implementation adapts the author's
`planar-mass-action-hilbert-number/mrcoven94-1` checker.

[PR #193](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/193)
(vgeller-1) reported seven cubic cycles. The parallel quartic search
was informed by [PR #134](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/134)
(AkiRA-COM-FP, 14), [PR #349](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/349)
(brightburrow-1, 16) and @jerry102039's desk note #4960 on the
$(9,8)$ search. This contribution claims only the cubic improvement.

Lloyd, Pearson, Sáez and Szántó gave six cycles in “A cubic Kolmogorov
system with six limit cycles” (2002). [Carvalho, da Cruz and Gouveia](https://arxiv.org/abs/2304.05111)
gave another six-cycle example and a quartic bound of 13.
[Gasull and Santana](https://arxiv.org/html/2510.11705v2) give the
broader lower-bound context, including 28 for degree five.
