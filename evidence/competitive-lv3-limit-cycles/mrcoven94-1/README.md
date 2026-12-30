# Eight hyperbolic limit cycles for one rational matrix in Zeeman class 26

For the system $\dot x_i=x_i\sum_j A_{ij}(1-x_j)$, the matrix returned by
`rational_matrix()` has at least **eight distinct hyperbolic limit cycles**
in the positive orthant. Each lies in its own explicitly specified solid
torus. The checker also isolates a full-rank order-eight weak focus in
class 26. These are two different parameter points. The cycle proof uses
the exact rational point directly and needs no unspecified small perturbation.

The interval in `claim.json` counts the eight certified cycles. It gives a
lower bound. There could be other cycles outside these tori.

## Comparison

[Wang, Shao and Dai, arXiv:2611.29524v2](https://arxiv.org/abs/2611.29524v2),
Tables 2 and 4, report five in class 26. The open submissions
[#227](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/227)
and [#230](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/230)
report six there, and
[#326](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/326)
reports seven via an order-seven focus. PR #227 also reports six in class 28.
This contribution raises the class 26 lower bound to eight. The overall
nine-cycle claims in class 27 by Wang, Shao and Dai and by
[Li, Tian and Yu](https://arxiv.org/abs/2611.41209) remain higher. The
ten-cycle question and the upper bound remain open here.

## Exact input and spectrum

Use the seven finite decimal strings in `WITNESS`, in the order
$b,d,e,f,g,h,i$, and the rational constant $\alpha$ named `ALPHA` in
`run.py`. Use the supplied precision. The following rational expressions complete
the specification of a single matrix, with no root selection or search.

$$
 A=\begin{pmatrix}1&b&c\\d&e&f\\g&h&i\end{pmatrix},
 \quad t=1+e+i,\quad \rho=t+2\alpha,\quad
 S_0=e+i+ei-bd-fh,\quad D_0=ei-fh-b(di-fg),
$$

$$
 c=\frac{\rho(S_0+2\alpha\rho)-D_0}{dh+(1+i+2\alpha)g},
 \qquad \omega^2=S_0-cg+2\alpha\rho-\alpha^2.
$$

For orientation only, this is approximately

$$
 \begin{pmatrix}
 1&0.214559451&0.130440870\\
 0.241259256&0.120958818&0.207088845\\
 0.526743548&0.050962158&0.014602153
 \end{pmatrix}.
$$

The characteristic polynomial of $-A$ is
$(u+\rho)((u-\alpha)^2+\omega^2)$ by expansion.
We take $\omega>0$. The witness has $1<\rho<2$ and
$0.07<\omega<0.09$. The same chart with $\alpha=0$ parametrizes the
Hopf surface. Implicit differentiation there gives
$\partial_c\operatorname{Re}\lambda=(dh+(1+i)g)/(2(\omega^2+t^2))>0$.

## Class verification

Use the stable nullcline classification of
[M. L. Zeeman (1993)](https://doi.org/10.1080/02681119308806158).
Here a positive sign means successful invasion. Thus these signs are
opposite to the signs of resident inhibition minus growth, as used for
$R_{ij},Q_{kk}$ in [Hu, Lu and Luo, section 3](https://arxiv.org/abs/2301.06809).
Write $R_j=\sum_k A_{jk}$ and $I_{jk}=R_k-A_{kj}R_j/A_{jj}$ for
invasion of axis $j$ by $k$. For each pair $j<k$ define

$$
 M=A_{jj}A_{kk}-A_{jk}A_{kj},\quad
 u=A_{kk}R_j-A_{jk}R_k,\quad v=A_{jj}R_k-A_{kj}R_j.
$$

The signs of $v,u$ are those of $I_{jk},I_{kj}$. The two face coordinates
are $u/M,v/M$. The code checks all entries and $\det A$ strictly positive
and obtains the following strict signs, both by exact fractions at the
witness and on the entire critical box by interval arithmetic.

| Pair | $I_{jk}$ | $I_{kj}$ | $M$ | Missing species invasion at positive face equilibrium |
| --- | --- | --- | --- | --- |
| 12 | + | + | + | + |
| 13 | − | − | − | − |
| 23 | + | − | − | No positive equilibrium |

The missing species rate is $R_l-A_{lj}u/M-A_{lk}v/M$.
Thus on the simplex axis 3 attracts, axis 2 repels, and axis 1 and the two
open-edge equilibria are saddles. In the axis order $(3,1,2)$ the inhibition
signs in order $12,21,23,32,31,13$ are $(+,+,-,-,-,+)$, with missing
species inhibition signs $+,-$ on the new edges 12 and 23. This is the
class 26 pattern in PR #227. As a check of the class number, `benchmark()`
applies the same invasion tests to the class 26 point from Wang, Shao and
Dai's ancillary file `anc/data/classes/class_26_order_5.json`, truncated and
reordered as $(3,1,2)$ to match our table. The minor on an edge without a
positive equilibrium need not share its sign. In the reference's original
order we also reproduce its $2\operatorname{Re}L_5$ to the stated interval.
Our two tests $R_1>R_3>R_2$ and $I_{12},I_{21}>0$ exclude both equal
intrinsic rates and pairwise antisymmetric invasions for our parameters.

## Polynomial reduction

In shifted coordinates $u=x-\mathbf1$ the vector field is
$f(u)=-Au+u\odot(-Au)$ with componentwise product. Write
$\lambda=\alpha+\mathrm i\omega$ and
$\mu=(\lambda,\bar\lambda,-\rho)$. For each $\mu_l$ solve the last
two rows of $(A+\mu_l I)q=0$ with $q_1=1$. The nonzero denominators and
the characteristic identity give all three rows. Let $T$ have these
three columns and $U=T^{-1}$, computed by normalized cross products.
Write $v_*=T_{\cdot 3}$ for the real stable eigenvector.

The polynomial $X(z,\bar z)=TY(z,\bar z)$ has linear part
$T(z,\bar z,0)^T$. In ordinary monomials we solve through total degree $N$

$$
 f(X)=D X\,(G,\bar G)^T+O(|z|^{N+1}),\qquad
 G=z\sum_{m=0}^{(N-1)/2}L_m(z\bar z)^m,\qquad L_0=\lambda .
$$

The variables $z,\bar z$ are formally independent in derivatives.
For $n=j+k\ge2$, $j\ge k$, set $H=-AX$ and compute

$$
 B=U[X\odot H]_{jk}
 -\sum_{1\le m\le\min(k,\lfloor(n-2)/2\rfloor)}
 ((j-m)L_m+(k-m)\bar L_m)Y_{j-m,k-m}.
$$

The sum contains only previously determined nonlinear coefficients.
Divide $B_l$ by $j\lambda+k\bar\lambda-\mu_l$ to obtain $Y_{jk,l}$,
except for $l=1,j=k+1$, when $Y_{jk,1}=0$ and $L_k=B_1$.
Here the omitted derivative of the linear term contributes exactly $L_k$.
We keep this choice also for nonzero $\alpha$. Conjugation exchanges the
first two eigenvector coordinates and swaps the exponents, giving the
other half of the coefficients and reality of $X$ on the real slice.
All divisions are checked. This recursion follows by comparing coefficients
and does not require convergence of an infinite normal form.

## Order-eight weak focus

With $\alpha=0$ take the seven rational coordinates `CRITICAL` as $p_0$
and radius $r_0=10^{-65}$ in the maximum norm. Let
$F=(\operatorname{Re} L_1,\ldots,\operatorname{Re}L_7)$.
The degree-17 computation on the closed box $B$ gives
$-1.823<\operatorname{Re}L_8<-1.822$.
Forward differentiation through the recursion encloses $DF(B)$.
Let $M$ be the exact rational inverse of the midpoint of that interval
matrix. The code verifies

$$
 \|I-M DF(B)\|_\infty<10^{-6},\qquad
 \|M F(p_0)\|_\infty<r_0/10.
$$

Consequently $p\mapsto p-MF(p)$ is a contraction into the interior of
$B$ with a unique fixed point, and $DF$ is nonsingular throughout.
The finite normal form at this root gives an order-eight weak focus.
Indeed on a sufficiently smooth local center manifold the stable Taylor
coefficients are uniquely determined by the invariance equation, since
their divisors have positive real part. The center coordinates have an
invertible linear part, so the computed parametrization gives the reduced
jet in those coordinates. The first radial drift is
$\operatorname{Re}L_8 |z|^{17}$. Together with the transverse crossing
this gives eight independent unfolding parameters. The rest of the proof
checks an actual unfolding without relying on a qualitative size estimate.

## Explicit cycle proof

Set $\epsilon=10^{-40}$, $d_*=\epsilon^{18}$, and use $N=19$ at
`WITNESS`. In the following coordinates the stable variable is $s$.

$$
 z=\epsilon r e^{\mathrm i\theta},\qquad
 u=X(z,\bar z)+d_*s v_*,\qquad
 1/10\le r\le 2,\quad |s|\le 1.
$$

We give the estimates used by `bounds()` to control the actual
three-dimensional flow. For each fixed angle use the scalar norm
$\|a\|=\sup |a|+\sup |\partial_r a|+\sup |\partial_s a|$,
uniformly in angle. Use maximum component norm for vectors and maximum
row sum of scalar norms for matrices. The scalar norm is submultiplicative.
A monomial of degree $n$ in $z,\bar z$ has norm at most
$(n+1)(2\epsilon)^n$. For each degree let $x_n,h_n$ be sums over
monomials of the maximum component magnitudes of the coefficients of
$X,H$. Denote $B(x)=\sum_n(n+1)(2\epsilon)^n x_n$, likewise for $h$.

Before polar scaling, the derivative with respect to $(z,\bar z,d_*s)$ is
$J_*=[X_z,X_{\bar z},v_*]$. Its distance from $T$ is bounded by
$\sum_{n=2}^{19} 2 n^2 x_n (2\epsilon)^{n-1}$, by differentiating each
monomial. The code checks that this times $\|U\|$ is below $1/2$.
The Neumann series gives $\|J_*^{-1}\|\le2\|U\|$ in the same norm.
The value bound also holds on the full disk $|z|\le 2\epsilon$.
After applying $U$, the coordinate map differs from the identity by a
map of Lipschitz constant below $1/2$ on the convex disk times interval,
so it is injective. Also $B(x)+2d_*\|v_*\|<1/2$, ensuring all physical
coordinates stay positive.

### Defect and derivative control

First subtract $DX(G,\bar G)^T$ from $f(X)$. Through degree 19 the
coefficients cancel algebraically. As a separate check, `low_defect()`
recomputes these residuals in physical coordinates, enclosing their
total norm by $d_*10^{-60}$. The code adds its computed enclosure to the higher-degree bound. For every remaining degree $k\ge20$, the norm contribution
is bounded by

$$
 (k+1)(2\epsilon)^k
 \left(\sum_{n+m=k} x_n h_m+
 \sum_{n+2m=k,\ m\ge1} n x_n |L_m|\right).
$$

Only $1\le n\le19$ occur, and the second sum uses $m\le9$.
The factor $n$ includes both derivatives since $j+k'$ equals the
degree of $z^j\bar z^{k'}$. These finite sums cover the full residual.
Putting $w=d_*s v_*$ adds the linear term $-\rho w$, already accounted
for by stable decay, and the products
$w\odot H-\rho X\odot w-\rho w\odot w$.
Their total norm is bounded by

$$
 2d_*\|v_*\|\big(B(h)+\rho B(x)+2d_*\rho\|v_*\|\big).
$$

Multiplication of the defect by $J_*^{-1}$ therefore bounds the
correction to $(G,\bar G,-\rho d_*s)$ by $d_*10^{-22}$, including
first derivatives in $r,s$. Define

$$
 P(r)=r\sum_{m=0}^{9}\operatorname{Re}L_m\,\epsilon^{2m-16}r^{2m}.
$$

The polar equations now have the form

$$
 \dot r=\epsilon^{16}(P+E_r),\qquad
 \dot s=-\rho s+E_s,\qquad
 \dot\theta=\omega+E_\theta.
$$

The norms of these errors are bounded respectively by
$e_r=\epsilon 10^{-22}$, $e_s=10^{-22}$ and
$e_\theta=10^{-40}+110\epsilon^{17}10^{-22}$.
Indeed the real and imaginary components after rotation divide by
$\epsilon$ and $\epsilon r$, and $\|1/r\|\le110$.
The $10^{-40}$ term bounds the nonlinear imaginary part of $G/z$,
as checked by `angular`. In particular $\dot\theta>0.06$.

### Eight disjoint tori

For $j=1,\ldots,8$ let $[a_j,b_j]=j/8+[-10^{-8},10^{-8}]$,
$\sigma_j=(-1)^{j+1}$. Each torus uses this radial interval, all angles,
and $-1\le s\le1$. Interval Horner evaluation proves

$$
 \sigma_j P(a_j)<-10^{-17},\quad \sigma_j P(b_j)>10^{-17},
 \quad \sigma_j P'([a_j,b_j])>10^{-9},\quad |P([a_j,b_j])|<1.
$$

Hence both stable walls point inward. Both radial walls point outward
for odd $j$ and inward for even $j$. With angle as time, extend the
right hand side of the $(r,s)$ equations to the plane by evaluating
at the coordinatewise clamp to the rectangle. This gives a bounded,
Lipschitz, periodic field. Its one-turn displacement is continuous.
On the stable walls the displacement points inward. On each radial wall
it has the indicated direction, since inward trajectories cannot leave,
and on an outward side a trajectory starting there moves strictly farther
out under the clamped extension. Poincaré–Miranda gives a zero in the
interior. Such a solution never exits, since any outward exit prevents
return. It is a true periodic orbit of the original field. Injectivity
and the strictly advancing angle make one turn minimal and the disjoint
radial intervals distinguish the orbits.

### Hyperbolicity

Let $D$ be the two by two spatial Jacobian of the angle-time equations.
Both rows are strictly diagonally dominant in absolute value. In fact,
writing $c_0=0.07-e_\theta$, the checker verifies

$$
 c_0(10^{-9}-2e_r)>2(1+e_r)e_\theta,\qquad
 c_0(1-2e_s)>2(2+e_s)e_\theta .
$$

The quotient rule gives the row inequalities as follows. Multiply
each row by the positive squared angular speed and remove the common
$\epsilon^{16}$ from the first row. The numerator derivative contributes
at least the left side to diagonal magnitude minus off-diagonal magnitude.
Differentiating the denominator costs at most the right side.

If a return multiplier had modulus one, a nonzero complex solution $y$
of the variational equation would satisfy $y(\theta+2\pi)=\mu y(\theta)$
with $|\mu|=1$. Take a component attaining the largest modulus over all
components and one period. There $|y_i|^2$ has derivative zero by
periodicity, impossible since the diagonal term
$2D_{ii}|y_i|^2$ strictly dominates the remaining term in that derivative.
This excludes the unit circle for both section multipliers. The orbits
are isolated and hyperbolic in three dimensions. The same maximum
argument applied to differences, using the averaged Jacobian along the
segment and the fixed diagonal signs, also gives uniqueness within each
rectangle.

## Arithmetic, search and reproduction

The exploratory search used random positive Hopf charts, projection onto
successive focal equations and continuation along the six-equation curve
until the seventh real coefficient changed sign. High-precision Newton
refinement gave the critical input. For the witness I targeted the lower
coefficients of a radial polynomial proportional to
$r\prod_{j=1}^8(r^2-j^2/64)$ in the scaled radius. The search and its
floating-point approximations play no role in verification.

Run `python -I run.py` with the standard library. The script rejects
optimized execution. `Fraction` handles input, exact signs, scalar bounds
and the matrix inverse. Intervals have integer endpoints divided by a
common power of two, with 600 fractional bits for the benchmark and
critical box and 2800 for the witness. Addition is exact. Products use
the four endpoint products rounded down and up. Reciprocal reverses the
endpoints with directed integer division and rejects zero in the interval.
Square roots use integer square root and add one unit to the upper bound.
Complex arithmetic uses rectangular enclosures. All derivative rules are
applied to the enclosing intervals. No floating-point literals or external
packages are used by the checker.

In the network-disabled, one-CPU, 2 GiB Docker image
`lts-biology-run:ba0c7bb96b07` with Python 3.12.16, a timed run of the same
script via `runpy` took 4.183 seconds with peak process RSS 18,432 KiB
(Linux `getrusage`). The final line is `{"interval": ["8", "8"]}`.
