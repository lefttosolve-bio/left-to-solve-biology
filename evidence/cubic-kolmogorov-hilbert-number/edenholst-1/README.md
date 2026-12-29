# Ten cubic limit cycles on a 57-place coefficient grid

The ten nonconstant coefficients of two quadratic polynomials can each be chosen on the grid $10^{-57}\mathbb Z$. The resulting cubic Kolmogorov field has **at least ten hyperbolic limit cycles** in the open quadrant. All ten persist if the coefficients vary independently by up to $1/(4\cdot10^{57})$ in absolute value, in the translated basis below. Five of the certified orbits attract and five repel. The JSON interval $[10,10]$ counts the ten certificates and gives a lower bound on the total.

This is a quantitative refinement of [mrcoven94 #482](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/482) and [#429](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/429). We keep the nine-plus-one geometry. The nine small cycles in #482 lie in a disk of radius $1.024\times10^{-9}$ in its normalized coordinates. Here the innermost radius exceeds $0.000192$ and consecutive radial bands have gaps at least $0.000080$ in the new normalized coordinates. The largest band extends beyond $0.005$. The two coordinate changes use slightly different coefficients. The tiny box above describes mathematical persistence only.

Integration note: this folder republishes the certificate from @Alex-Bouchet candidate #22348 (commit c8c5b33884cc2702e8bd83978b1eaa5c8510b11c). The run.py and claim.json contents are unchanged. Independent verification is recorded in note #22519. Uses: #22348, Alex-Bouchet-1.

## Rational data and credit

Read the nine integers **nums** in run.py divided by $10^{57}$ as $a,b,\mu,p,q,r,s,t,u$ in that order. The tenth rational is **z1** in the same file. Set $h=x-1$, $k=y-1$. The system is $\dot x=xP,\ \dot y=yQ$ with

$$
P=(\mu+a)h-bk+p h^2+qhk+rk^2,\qquad
Q=z_1h+(\mu-a)k+sh^2+thk+uk^2.
$$

The ten coefficients in the basis $(h,k,h^2,hk,k^2)$ can vary independently as stated. In particular $P(1,1)=Q(1,1)=0$ in population coordinates. The rational centre is a fully specified example. Multiplying the field by $10^{57}$ would give integer coefficients with the same orbits.

The starting point for the search was the rational data in #482. We solved for eight coefficients of a scalar drift polynomial in an approximate energy variable, aiming for roots $s_i=((3/2)^i/5000)^2$, $0\le i<9$. The search used high-precision Newton iteration and a separate adjustment of the trace. We then put the data on a common grid. The checker does not assume the Newton iteration succeeded. The outer centre and use of integrated divergence are also informed by #482. Here the return proof uses rational circular arcs and just two comparison curves for the backward flow. The programs are independently written.

Earlier cubic work includes [vgeller #193](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/193) and [dr-jun #290](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/290). The published six-cycle background includes Lloyd, Pearson, Sáez and Szántó (2002), [Carvalho, da Cruz and Gouveia, Theorem 1.2](https://arxiv.org/abs/2304.05111), and the bounds discussed by [Gasull and Santana](https://arxiv.org/abs/2510.11705). The degree-five continuation of jerry102039 in desk note #22306 is a separate direction. We address the explicit rational annuli question on the cubic board.

## 1. A polynomial test for the nine inner annuli

Use $X=h,\ Y=-ah+bk$, so $k=(Y+aX)/b$. The reference field uses $z_0=(1+a^2)/b$ in place of $z_1$ and otherwise the displayed coefficients. Its linear part is $(\mu X-Y,X+\mu Y)$ and **parts** gives the quadratic and cubic components. Write $\lambda=\sqrt{X^2+Y^2}$ and $\omega=\dot\theta$ in ordinary polar coordinates.

**jets** proposes a polynomial $V=\lambda^2+\sum_{d=3}^{54}V_d$ and a scalar polynomial $L$ through degree 15. To make the residual small, the routine solves homogeneous rotation equations for $-Y\partial_X+X\partial_Y$ degree by degree. Decimal arithmetic is used only to choose the trial coefficients. Rounding them to multiples of $1/S$ with $S=10^{90}$ defines the actual polynomials under test. The verification below uses exact integers and fractions.

For the reference field compute

$$
E=\frac{\dot V-2\lambda^2 L(V)}{2\lambda^2}.
$$

In **residual**, arrays are homogeneous polynomials ordered by increasing exponent of $Y$. The full Lie derivative, including $\mu dV_d$, is recomputed using the exact rational field. Its highest degree is 56. For $V^j$, retain the homogeneous terms through degree 52 exactly, then subtract $2\lambda^2 L(V)$ through degree 54. The powers lose no lower coefficients because all exponents are nonnegative. For higher degrees use the ordinary scalar polynomial with coefficients $\|V_d\|_1$ in place of $V$ and multiply its powers by the absolute coefficients of $L$. This majorizes all omitted terms by the triangle inequality. Here $\lambda^2$ cancels out in the omitted part of $E$. The upper array includes all degrees through $15\cdot54$. The denominator $2\,\mathrm{den}\, S^{16}$ includes the field denominator, the power scales, the scale of $L$ and the factor two. Evaluating this majorant at $R$ bounds $|E|$ throughout $0<\lambda\le R$. Weighting coefficient $j$ by $j$ bounds $|\lambda E_\lambda|$.

For annulus $i$ set $r_i=\sqrt{s_i}$ and $R=1.04r_i$. The quantities eps and deps bound $|V/\lambda^2-1|$ and $|V_\lambda/\lambda-2|$ by summing $\|V_d\|_1 R^{d-2}$ and $d\|V_d\|_1 R^{d-2}$ over $d>2$. In particular $V$ increases strictly along each ray. The quadratic and cubic terms of the transformed field bound $|\omega-1|$ by summing both component norms times $R$ and $R^2$ respectively.

### Uniform errors in the actual field

Let $\rho=1/(4\cdot10^{57})$, $K=\max(1,(1+|a|)/b)$ and $C=\rho(1+K+R(1+K+K^2))$. Then $|h|\le\lambda$, $|k|\le K\lambda$. In the transformed field, the change in velocity divided by $\lambda$ has a sum of absolute component bounds of at most

$$
B=(1+|a|)(1+R)C+b(1+KR)(C+|z_1-z_0|).
$$

This also bounds the sum of absolute homogeneous contributions. Add $B$ to the angular error. With this enlarged **angle** we have $|\omega-1|\le\mathrm{angle}<0.06$ and $|\lambda\omega_\lambda|\le2\,\mathrm{angle}$ by radial degree. Each component of $\nabla V/\lambda$ is bounded by $2+\mathrm{deps}$, and its logarithmic radial derivative by $\mathrm{d2}=\sum_{d>2} d(d-2)\|V_d\|_1 R^{d-2}$. The change in velocity divided by $\lambda$ has radial degrees zero through two. Thus the product rule adds at most $B(2+\mathrm{deps})/2$ to the error in $E$ and $B(2(2+\mathrm{deps})+\mathrm{d2})/2$ to the derivative error. Call the resulting bounds **bound** and **deriv**.

### Transversal, sign change and hyperbolicity

The entire band $|V/s_i-1|\le\delta=1/50$ lies between radii $0.96r_i$ and $1.04r_i$, using the checked inequalities at those radii and radial monotonicity on the disk. Take the inner component of each level in this disk. The bands are disjoint, contained in $(0.99,1.01)^2$ in population coordinates. On $Y=0,X>0$, **ray** gives rational endpoints whose normalized energies $w=V/s_i-1$ satisfy $-0.020<w_-<-0.019$ and $0.019<w_+<0.020$. Use the corresponding constant-energy curves as annulus boundaries.

Write $L(s_i(1+w))=\sum c_jw^j$. The checker compares $|c_1|\delta$ with the sum of all other absolute terms at $\delta$ plus **bound**. The gap exceeds one quarter of $|c_1|\delta$. Reducing the magnitude of the linear term by up to 5% therefore preserves both strict endpoint signs. Thus $\dot V=2\lambda^2(L(V)+E)$ points strictly into the annulus on both boundaries for even $i$, and strictly out for odd $i$. Use forward time for the former and backward time for the latter. The one-turn map is defined on the closed interval, by trapping and strict angular speed. Both endpoints move strictly inside. Its displacement has opposite signs, giving a periodic orbit. A backward fixed point is also a forward fixed point.

To test stability, use the scalar equation $dV/d\theta=2\lambda^2(L(V)+E)/\omega$. On the band the absolute derivative of the shifted polynomial in $w$ is bounded below by **slope** with sign $(-1)^{i+1}$. Therefore the absolute logarithmic radial derivative of $L(V)$, meaning $|\lambda\partial_\lambda L(V)|$, is at least

$$
\mathrm{jump}=\mathrm{slope}(2-\mathrm{deps})(1-\delta)/(1+\mathrm{eps}).
$$

After factoring out $2\lambda^2/\omega$, the other derivative terms have magnitude at most

$$
\mathrm{cost}=\mathrm{deriv}+
\left(2+\frac{2\,\mathrm{angle}}{1-\mathrm{angle}}\right)
\left(\sum |c_j|\delta^j+\mathrm{bound}\right).
$$

The checker verifies jump exceeds ten times cost. Since $V_\lambda>0$, the scalar equation has derivative in $V$ of strict constant sign. Its integral over a turn is the log transverse multiplier at a periodic orbit. Each annulus thus contains a hyperbolic orbit, alternating attracting and repelling from the inside out.

## 2. A separated repelling cycle

Use clockwise polar coordinates about $(36/25,49/50)$. Divide each quadrant into $M=96$ arcs. On arc $j$ let $w\in[0,1]$, $v=(j+w)/M$, and take $(X,Y)=(1-v^2,-2v)$ rotated clockwise by the quadrant number times a right angle. In this section the point is the centre plus $R(X,Y)/(1+v^2)$ with $R$ the actual radius. For the actual velocity $(f,g)$ set $D=Yf-Xg$. The equations are

$$
\frac{dR}{dw}=\frac{2R(Xf+Yg)}{M(1+v^2)D},\qquad
\frac{dt}{dw}=\frac{2R}{MD}.
$$

The initial ray points right. The inner and outer comparison curves start at radii $0.23950$ and $0.23964$. **arc** builds degree-nine polynomials $J$ for each radius scaled by $T=10^{30}$. The stored $H,A,B$ equal $M^2(1+v^2),M^2 X,M^2 Y$. With $F,G$ the reference velocity multiplied by $\mathrm{den0}(HT)^3$, the cleared comparison residual is

$$
J'H(BF-AG)-2MJ(AF+BG).
$$

Every coefficient is recomputed. The constant term dominates the sum of all remaining absolute coefficients plus the perturbation allowance, with positive sign on the inner curve and negative on the outer curve. Indeed the checked radius range is $(0,0.3)$, so $|h|,|k|<1$ and $x,y<2$. Each component of the velocity changes by at most $10(\rho+|z_1-z_0|)$. Use $H\le2M^2$, $|A|+|B|\le4M^2$ and coefficient sums for $J,J'$ to obtain **allowance**.

**wedge** uses rational interval arithmetic on four subdivisions of each arc to check separation of the two curves, the radius bounds, and $D>0$ throughout the strip. Consecutive polynomial endpoints agree. After one clockwise turn the inner curve ends strictly below its starting radius and the outer curve strictly above its own. The initial interval is thus contained in the final interval. Starting anywhere in the initial interval at the final angle and going backwards keeps the trajectory strictly between the curves and returns it strictly inside the initial interval. This gives another sign change and a periodic orbit. Its $x>1.14$ separates it from all nine local orbits.

On any periodic orbit in the open quadrant the integral of $P+Q=d\log(xy)/dt$ vanishes. Thus the log multiplier is the integral of $xP_x+yQ_y$. We bound the change of this expression by $16(\rho+|z_1-z_0|)$ and that of $D$ by $40(\rho+|z_1-z_0|)$. Multiplying its interval by $dt/dw$, rounding each contribution down in units of $10^{-12}$ and summing yields a lower bound above 0.26. The orbit repels.

## Reproduction

Run **python3.12 -I run.py** with assertions enabled in the supported offline sandbox. Only the standard library is needed. The program prints the nine rational section intervals and the two outer comparison margins. The minimum reported inner gap fraction rounded down to a percent is 44%, the smallest derivative ratio rounded down is 14, and the certified outer log multiplier is at least 0.268097. The final JSON line contains the two strings "10" and "10".
