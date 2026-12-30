# Seven hyperbolic limit cycles in Zeeman class 28

For the normalized competitive system $\dot x_i=x_i\sum_j A_{ij}(1-x_j)$,
**one explicit strictly positive rational class 28 matrix has at least seven
distinct hyperbolic cycles in the open positive orthant**. The checker
isolates a full-rank order-seven weak focus and verifies seven disjoint
solid tori for a specific rational unfolding. Each torus contains a
periodic orbit. The interval in `claim.json` counts those seven orbits
only. It gives a lower bound on the number present.

There is a second result for a different matrix. A rational class 27
system has eight small hyperbolic cycles and an attracting finite-amplitude
cycle. The outer cycle also exists at the order-eight weak focus.
The nine-cycle total matches the preprint benchmark. The ten-cycle
question remains open here.

| Check | Primary result | Supplementary result |
|---|---|---|
| Matrix in `run.py` | `rational_matrix28()` | `rational_matrix27()` |
| Weak focus order $m$ | 7 | 8 |
| Rank on the Hopf surface | 6 | 7 |
| $\operatorname{Re}L_m$ at the isolated focus | $(1.4738,1.4739)\cdot10^{-9}$ | $(3.1014,3.1015)\cdot10^{-16}$ |
| Small cycles at the rational matrix | 7 | 8 |
| Additional cycles certified by integration | 0 | 1 |

Run `python3 -I run.py` with the standard library. The two proofs share
the same local checker. A failure in either proof stops execution before
the final line `{"interval": ["7", "7"]}`. Optimized mode is rejected.

## Prior results and search

The [problem statement](https://lefttosolve.com/biology/p/competitive-lv3-limit-cycles)
lists five cycles for class 28, following
[Wang, Shao and Dai, v2](https://arxiv.org/abs/2611.29524v2).
[PR #227, Sy-Zhang-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/227)
reports order six in classes 28 and 26. Its discussion of continuation
across class boundaries motivated the search. I followed a curve on
which the first six real normal form coefficients vanish. Two different
axial invasion rates change sign so close together that a coarse step
appears to jump from class 27 to class 26. Reducing the step resolved
a class 28 segment between the crossings. Freezing $A_{23}=0.13654873$
there left a nonsingular six-variable problem.

The local arithmetic, recursion and torus proof adapt
[PR #430, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/430),
which treats eight cycles in class 26. Other class 26 contributions include
[PR #326, brightburrow-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/326)
at order seven and
[PR #230, rterzini-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/230)
and [PR #449, marko-vasic](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/449)
at order six. Earlier work includes Lu and Luo, Comput. Math. Appl. 44
(2002), 51–66, Yu, Han and Xiao, J. Math. Anal. Appl. 436 (2016), 521–555,
and [Hu, Lu and Luo](https://arxiv.org/abs/2301.06809).

For class 27 I used the order-eight parameters from
[Li, Tian and Yu, Appendix B](https://arxiv.org/abs/2611.41209)
as a numerical seed, exchanging axes 2 and 3 and normalizing time and
the sign convention. The checker independently verifies a rational
unfolding and resolves the outer multiplier by a section calculation.
Wang, Shao and Dai obtain nine via seven local and two finite cycles.
The two matrices here have separate cycle counts. No search computation
or external certificate is trusted.

## Exact matrices and class signs

Use the finite decimals `WITNESS28` and `ALPHA28`, or `WITNESS27` and
`ALPHA27`, without shortening them. In each case the seven coordinates
are $(b,d,e,f,g,h,i)$ and the scalar is $\alpha$. Define

$$
A=\begin{pmatrix}1&b&c\\d&e&f\\g&h&i\end{pmatrix},\quad
t=1+e+i,\quad \rho=t+2\alpha,\quad
S_0=e+i+ei-bd-fh,\quad D_0=ei-fh-b(di-fg),
$$

$$
c=\frac{\rho(S_0+2\alpha\rho)-D_0}{dh+(1+i+2\alpha)g},\qquad
\omega^2=S_0-cg+2\alpha\rho-\alpha^2.
$$

These rational expressions specify the matrices uniquely. For orientation
the primary matrix rounds to

$$
\begin{pmatrix}
1 & 6.679639847 & 0.773458674\\
0.231617875 & 1.386677029 & 0.136548730\\
0.926671632 & 6.313385452 & 0.729182235
\end{pmatrix}.
$$

By expansion the characteristic polynomial of $-A$ is
$(u+\rho)((u-\alpha)^2+\omega^2)$. Use the positive square root.
Setting $\alpha=0$ gives the Hopf chart. Implicit differentiation there
gives $\partial_c\operatorname{Re}\lambda=(dh+(1+i)g)/(2(t^2+\omega^2))>0$.
Thus $\alpha$ provides a transverse parameter.

Use [Zeeman's stable nullcline classification](https://doi.org/10.1080/02681119308806158).
Let $R_j$ be row sum $j$. The rate at which species $k$ invades axis
$j$ is $I_{jk}=R_k-A_{kj}R_j/A_{jj}$. On edge $jk$ let

$$
M=A_{jj}A_{kk}-A_{jk}A_{kj},\quad
u=A_{kk}R_j-A_{jk}R_k,\quad v=A_{jj}R_k-A_{kj}R_j.
$$

Then $v,u$ have the signs of $I_{jk},I_{kj}$ and the face equilibrium has
coordinates $(u/M,v/M)$. The missing species rate there is
$R_l-A_{lj}u/M-A_{lk}v/M$. The code checks all entries and $\det A$
strictly positive. The primary signs hold on the whole critical box and
at the rational witness, where the tests use exact fractions.

| Edge | $I_{jk}$ | $I_{kj}$ | $M$ | Invasion at positive face equilibrium |
|---|---|---|---|---|
| 12 | negative | negative | negative | negative |
| 13 | positive | negative | positive | no positive equilibrium |
| 23 | negative | positive | positive | no positive equilibrium |

After ordering the axes as $(2,1,3)$ the inhibition signs (opposite to
invasion) in order $12,21,23,32,31,13$ are $(+,+,-,+,-,+)$, with positive
inhibition on the new edge 12. This is the class 28 pattern in Hu, Lu
and Luo and PR #227. As a cross-check `calibration()` repeats the
classification on the truncated class 28 parameters in Wang, Shao and
Dai's `anc/data/classes/class_28_order_5.json` after the same swap.
In the reference's original order it also encloses $2\operatorname{Re}L_5$
between $7.2343\cdot10^{-7}$ and $7.2344\cdot10^{-7}$.
For class 27 the positive directions are $1\to2\to3\to1$ with all three
reverse invasions negative. The product of expanding rates exceeds the
product of contracting magnitudes. No boundary argument enters the count.

## Local certificate for both systems

### Polynomial coordinates

In coordinates $u=x-\mathbf1$ the vector field is
$F(u)=-Au+u\odot(-Au)$, where $\odot$ denotes componentwise multiplication.
Write $\lambda=\alpha+\mathrm i\omega$ and
$\mu=(\lambda,\bar\lambda,-\rho)$. The columns of $T$ solve
$(A+\mu_l I)q_l=0$ with first component 1. Solving the last two rows
suffices by the characteristic identity and the nonzero minor.
The normalized cross products give $U=T^{-1}$. Write $v_*$ for column 3.

Use ordinary monomials and treat $z,\bar z$ independently during
differentiation. Write $X=TY$, with linear part $T(z,\bar z,0)^t$,
$H=-AX$, and $G=z\sum_m L_m(z\bar z)^m$, $L_0=\lambda$.
Through degree $N$ solve $F(X)=DX(G,\bar G)^t$. For $j+k=n\ge2$,
$j\ge k$, form

$$
B=U[X\odot H]_{jk}-
\sum_{a=1}^{\min(k,\lfloor(n-2)/2\rfloor)}
((j-a)L_a+(k-a)\bar L_a)Y_{j-a,k-a}.
$$

Divide $B_l$ by $j\lambda+k\bar\lambda-\mu_l$ to obtain $Y_{jk,l}$,
except when $l=1$ and $j=k+1$. Then set $Y_{jk,1}=0$ and $L_k=B_1$,
retaining this convention off Hopf. This accounts for the derivative
of the linear term. The conjugate relation swaps exponents and the first
two eigenvector coordinates. It supplies the missing half and gives
real $X$ on the real slice. All divisors are checked.

### Weak focus and rank

At $\alpha=0$ use the appropriate `CRITICAL` array as center $p_0$ and
radius $r_0=10^{-85}$ in every active coordinate. In class 28 fix $f$
exactly as above and vary $b,d,e,g,h,i$. In class 27 vary all seven.
On this box $B$ the degree $2m+1$ calculation encloses
$\operatorname{Re}L_m$ as in the opening table. Forward interval
differentiation encloses $DF_0(B)$ for
$F_0=(\operatorname{Re}L_1,\ldots,\operatorname{Re}L_{m-1})$.
With $M$ the exact rational inverse of the midpoint Jacobian the checker proves

$$
\|I-MDF_0(B)\|_\infty<10^{-6},\qquad
\|MF_0(p_0)\|_\infty<r_0/10.
$$

Thus $p\mapsto p-MF_0(p)$ contracts the closed box into its interior,
giving a unique zero and full rank. On a sufficiently smooth local center
manifold the stable Taylor coefficients are forced by the invariance
equation since the stable divisors have positive real part. The center
projection is locally invertible. Consequently this jet gives the first
nonzero radial drift $\operatorname{Re}L_m |z|^{2m+1}$ at the root.
The rank and transverse crossing give the Bautin unfolding. We check
the cycles at the specified rational parameters directly below.

### Bounds at the rational unfoldings

Take $N=19$. Set $\epsilon=10^{-48}$ in class 28 and $10^{-45}$ in
class 27. Write $d_*=\epsilon^{2m+2}$ and use

$$
z=\epsilon r e^{\mathrm i\theta},\quad u=X(z,\bar z)+d_*s v_*,
\qquad 1/10\le r\le2,\quad |s|\le1.
$$

For fixed angle use the submultiplicative norm
$\|a\|=\sup |a|+\sup|\partial_r a|+\sup|\partial_s a|$ uniformly in
angle. Use maximum component norm for vectors and maximum row sum for
matrices, with this scalar norm on each entry. For degree $n$ denote by
$x_n,h_n$ the sums over monomials of maximum absolute component sizes
for $X,H$, respectively. Define $B(x)=\sum_n(n+1)(2\epsilon)^n x_n$,
and likewise for $h$. These bound polynomial norms by differentiation.

The Jacobian $J=[X_z,X_{\bar z},v_*]$ before polar scaling satisfies

$$
\|J-T\|\le\sum_{n=2}^{19}2n^2 x_n(2\epsilon)^{n-1}.
$$

The right side times $\|U\|$ is below $1/2$, so the Neumann series bounds
$\|J^{-1}\|$ by $2\|U\|$. The value bound also holds on the full disk.
After applying $U$, the coordinate map differs from the identity by a
map of Lipschitz constant below $1/2$ on the convex disk times interval,
so it is injective. Also $B(x)+2d_*\|v_*\|<1/100$. All local tubes lie
within max distance $1/100$ of $\mathbf1$.

The defect $F(X)-DX(G,\bar G)^t$ cancels through degree 19.
`low_defect` recomputes those coefficients in physical coordinates and
adds their interval norm bound, below $d_*10^{-60}$, to the tail. Each
remaining degree $k\ge20$ contributes at most

$$
(k+1)(2\epsilon)^k
\left(\sum_{n+l=k}x_n h_l+
\sum_{n+2a=k,\ a\ge1} n x_n |L_a|\right).
$$

Here $1\le n,l\le19$ and $a\le9$. The derivative factors sum to $n$.
Adding $w=d_*s v_*$ to $X$ contributes the linear term $-\rho w$ and
$w\odot H-\rho X\odot w-\rho w\odot w$. The latter three terms have
combined norm at most

$$
2d_*\|v_*\|\left(B(h)+\rho B(x)+2d_*\rho\|v_*\|\right).
$$

Multiplication by $J^{-1}$ bounds the correction to
$(G,\bar G,-\rho d_*s)$ by $d_*10^{-32}$ in the stated norm.
Define

$$
P(r)=r\sum_{a=0}^9\operatorname{Re} L_a\,\epsilon^{2a-2m}r^{2a}.
$$

The equations therefore satisfy

$$
\dot r=\epsilon^{2m}(P+E_r),\quad
\dot s=-\rho s+E_s,\quad
\dot\theta=\omega+E_\theta
$$

with norm bounds $e_r=\epsilon10^{-32}$, $e_s=10^{-32}$ and
$e_\theta=10^{-40}+110\epsilon^{2m+1}e_s$. The radial and angular
bounds follow by rotation and division by $\epsilon$ and $\epsilon r$.
The norm of $1/r$ is at most 110. The code bounds the nonlinear
imaginary part of $G/z$ by $10^{-40}$. It checks $1<\rho<10$ and
$0.02<\dot\theta<1$.

### Disjoint periodic orbits and hyperbolicity

For each $1\le j\le m$ take $[a,b]=j/8+[-10^{-9},10^{-9}]$,
$|s|\le1$, and all angles. With $\sigma=(-1)^{m-j}$, interval Horner
evaluation proves

$$
\sigma P(a)<-10^{-36},\quad \sigma P(b)>10^{-36},\quad
\sigma P'([a,b])>10^{-28},\quad |P([a,b])|<1.
$$

The stable walls point inward. The two radial walls both point outward
for $\sigma=1$ and inward otherwise. Use angle as time, extending the
two-dimensional field outside the rectangle by clamping each argument to
its interval. This bounded Lipschitz periodic field has a continuous
one-turn displacement. On inward faces it points inward, since a
trajectory cannot recross an inward face. On an outward face the clamped
field keeps moving the corresponding coordinate strictly farther out.
Poincaré–Miranda gives a zero inside. Such a trajectory cannot leave
and return, so it solves the original equation throughout. Injectivity
and positive angular speed make one turn minimal, with period in
$(2\pi,100\pi)$. The disjoint radial bands distinguish the cycles.

Let $D$ be the spatial Jacobian in angle time. Both rows are strictly
diagonally dominant in absolute value. With $c_0=0.03-e_\theta$ the
checker verifies

$$
c_0(10^{-28}-2e_r)>2(1+e_r)e_\theta,\qquad
c_0(1-2e_s)>2(10+e_s)e_\theta.
$$

These follow the quotient rule after multiplying each row by squared
angular speed and removing $\epsilon^{2m}$ from row one. The left sides
bound the diagonal advantage from numerator derivatives. The right
sides bound the cost of differentiating the denominator.

A unit-modulus multiplier would give a nonzero complex variational
solution $y$ with $y(\theta+2\pi)=\mu y(\theta)$ and $|\mu|=1$.
Choose a component attaining the largest modulus over both components
and a period. There $(|y_i|^2)'=0$ by periodicity, impossible because
$2D_{ii}|y_i|^2$ strictly dominates the other term in that derivative.
Thus the two section multipliers avoid the unit circle. The same
argument applied to two periodic solutions via the averaged Jacobian on
their connecting segments, using the fixed diagonal signs, gives
uniqueness of the one-turn solution in each band.

## Supplementary class 27 outer cycle

The three rationals `ORBIT` specify $u,v,T$. Use the section
$x=(u',u',v')$, crossing $g=x_1-x_2=0$ downwards, in the closed
max-norm box of radius $10^{-45}$ around $(u,v)$. The period interval is
$[T-10^{-37},T+10^{-37}]\subset(13,14)$. The estimates cover **every**
matrix differing entrywise from `rational_matrix27()` by at most
$10^{-83}$. The checker verifies that this cube contains the full image
of the class 27 critical box.

### Validated Taylor integration

Divide $[0,T]$ into 192 steps and normalize each step to $0\le t\le1$.
For the matrix under consideration let $B=(T/192)A$,
$H(y)=B(\mathbf1-y)$ and $f(y)=y\odot H(y)$ within a step. The true
$\|B\|_\infty<2$. The integer array `B` in the program holds the scaled,
rounded nominal matrix. In the remainder of this section real bounds
are given after division by $S=2^{400}$ for quantities stored in
fixed point.

`series` forms a degree-85 state polynomial $P$ about the current
dyadic point and a matrix polynomial $V$ with $V(0)=I$. It uses the
coefficient recurrence for $P'=P\odot H(P)$ and, column by column,
$V_j'=V_j\odot H(P)-P\odot BV_j$. These polynomials need only be
approximate solutions. `bound_step` certifies a common residual bound
$D$ for $P'-f(P)$ and every column of $V'-Df(P)V$ as follows.

* Use the sum of absolute coefficients for each scalar polynomial.
  All state and tangent entries and their stored $H$ or $-BV_j$
  entries have norm below 100. For the nominal matrix each entry
  of $B$ is rounded down within $1/S$. Therefore a degree coefficient
  of a stored $H$ or $-BV_j$ differs from the nominal value by at most
  $(3\cdot101+1)/S$, including division rounding. Multiplying by
  polynomial entries costs at most $2\cdot100\cdot201\cdot304/S$ for
  both products. Rounding the integrated coefficients costs at most
  $\sum_{k=1}^{200}k/S$ in the derivative. The allowance $10^8/S$
  covers these errors and rounding down the high-degree sum.
* For degrees at least $N=85$ the polynomial derivative is zero.
  For each product of stored polynomials $X,H$ the code sums
  $\sum_i |X_i|\sum_{l\ge N-i}|H_l|$, including the last coefficient
  of $H$. This covers the entire remaining product through degree $2N$.
* Parameter variation changes each exact scaled matrix entry by less
  than $10^{-84}$. Its contribution is bounded by
  $2\cdot100\cdot3\cdot101\cdot10^{-84}<10^{-79}$, added separately.

Let $X_*,H_*$ denote the checked maximum polynomial norms. On a tube of
radius $10^{-3}$ around $P$, use
$L=H_*+2X_*+\lfloor S/100\rfloor/S$ as a Lipschitz bound. Indeed
$Df(y)=\operatorname{diag}H(y)-\operatorname{diag}(y)B$,
and its change from $P$ is bounded by $4\cdot10^{-3}$, leaving
room for the above rounding and parameter errors in $H(P)$.
Set $G=3^{\lceil L\rceil}\ge e^L$.

For componentwise input deviations bounded by $d_i$, let
$d=\max_i d_i$. Gronwall gives $\|y-P\|_\infty\le E=G(d+D)$ for the
whole step. The check $E<10^{-3}$ closes the tube by first exit.
To reduce wrapping, subtract $V(t)(y(0)-P(0))$ from $y-P$. The
remaining error starts at zero. Its equation has linear part $Df(P)$,
residual at most $D+3dD\le2D$, and quadratic term bounded by $2E^2$.
Thus endpoint radii are updated by

$$
d'_i=\sum_j |V_{ij}(1)|d_j+G(2D+2E^2)
$$

with outward rounding. One propagation starts at the rational center
with only dyadic rounding error, the other includes the whole box.
For a true local derivative column $Z_j$, the difference $Z_j-V_j$
has linear part $Df(y)$ and forcing bounded by $D+4E\cdot100$.
The code encloses each entry of the local flow derivative within
$G(D+400E)$ of $V(1)$ using the full box. Multiplication of the
interval matrices in time order encloses the fixed-time derivative.

### First return, contraction and multipliers

Each step tube encloses the polynomial by summing negative and positive
nonconstant coefficients separately on $[0,1]$, then adding the error
$E$. Every component stays positive. At least one component stays
outside $[0.99,1.01]$ on each step, separating the tube from all eight
local cycles. The verified sequence is one step with $\dot g<0$,
106 with $g<0$, one with $\dot g>0$, 83 with $g>0$, and one with
$\dot g<0$. Here derivatives use the original time. This verifies one
opposite crossing and excludes any early downward return.

Put $\delta=10^{-37}$. At $T$ the full endpoint enclosure is within
$\delta/2$ of the section center and $|g|<\delta$. In the neighborhood
of radius $100\delta$ around that center the unscaled speed is below
10 in max norm and $\dot g<-2$. The neighborhood is positive and
separated from the small cycles. These bounds keep the entire event
bracket in that neighborhood by first exit, and force exactly one
downward crossing in it. For the center alone $|g(T)|<10^{-67}$, so
its time correction is bounded by $10^{-67}$. The earlier step signs
prove minimality for a fixed point.

In this neighborhood the original vector field $F$ has
$\|DF\|_\infty\le30$ since the matrix row sums are below 10 and
$0<x_i<2$. Each fixed-time derivative column at $T$ has norm below 20,
so extending by at most $\delta$ changes each entry by at most
$20\cdot30\delta e^{30\delta}<2000\delta$.
For the resulting flow derivative enclosure $W$, take
$Y=[W_1+W_2,W_3]$ using column indices starting at 1. With
$n=(1,-1,0)^t$, implicit differentiation of the event gives the
return Jacobian $DP$ by keeping rows 1 and 3 of

$$
Y-F\frac{n^tY}{n^tF}.
$$

The checker uses $M$ equal to the rational inverse of the midpoint of
$DP-I$. For the displacement $H=P-\mathrm{id}$, the box and its center
satisfy

$$
\|I-MDH\|_\infty<1/100,\qquad
\|MH(u,v)\|_\infty<10^{-45}/100.
$$

The second bound includes the center time correction using the enclosed
field. Thus the Krawczyk map contracts strictly into the box, giving a
unique fixed point. The characteristic polynomial of $DP$ has opposite
signs at the endpoints of each of the two disjoint intervals

$$
(-10^{-24},10^{-24}),\qquad
(1-2.0217\cdot10^{-16},\,1-2.0214\cdot10^{-16}).
$$

Both multipliers lie strictly inside the unit circle. This proves
hyperbolicity and attraction even though the larger multiplier is
extremely close to one.

## Arithmetic and reproducibility

`Fraction` parses exact inputs and performs rational arithmetic, including
matrix inversion. The interval class stores integer endpoints divided
by a common power of two. Sums are exact. Products take the four endpoint
products and round down and up by integer shifts. Reciprocals reverse
endpoints with directed division and reject zero-containing intervals.
Square roots use integer square root with an extra upper unit. Complex
values use rectangles and the jets apply the derivative rules to interval
arguments. Fractional bit counts are 600 for calibration, 900 for critical
boxes, 3100 for local witnesses and 400 for the outer integration.

For discovery, numerical continuation and high-precision Newton refinement
targeted the coefficients of a polynomial proportional to
$r\prod_{j=1}^m(r^2-j^2/64)$ after scaling. A numerical shooting solve
provided the outer section center and period estimate. Verification uses
only the embedded rationals, integers and rigorous error bounds.

The check runs offline in `lts-biology-run:ba0c7bb96b07` with one CPU,
2 GiB memory and Python 3.12. No external packages or data are required.

