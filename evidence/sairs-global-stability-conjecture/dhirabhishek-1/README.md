# A force-of-infection Lyapunov function for SAIRS

This is a candidate for [certified progress on Conjecture 15](https://lefttosolve.com/biology/p/sairs-global-stability-conjecture) of [Ottaviano, Sensi and Sottile (2022)](https://arxiv.org/abs/2109.05122). The claim covers three closed rational boxes. The sufficient condition used here leaves part of the conjecture open.

**Result.** For the constant-rate model with all eight rates positive and $R_0>1$, the argument below gives global asymptotic stability relative to the unit simplex with $A+I>0$ whenever

$$
\beta_A(\alpha+\delta_A-\delta_I) \ge \alpha\beta_I.
$$

The code checks this sufficient condition, the remaining inequalities and the equilibrium bounds uniformly on the following boxes. It also checks the polynomial identities behind the Lyapunov argument. The scalar in the claim is the exact eight-dimensional volume of their union, in the stated coordinates. Scaling every rate changes that volume by the eighth power of the scale. The useful comparison is which rate **ratios** the argument covers.

| Rate | Figure5 | Slow | Fast |
|---|---|---|---|
| $\mu$ | [1/100000, 1/10000] | [1/1000000, 1/1000] | [1/1000000, 1] |
| $\nu$ | [9/1000, 11/1000] | [1/1000000, 1/1000] | [1/1000000, 1] |
| $\gamma$ | [9/1000, 11/1000] | [1/1000, 1] | [1, 5] |
| $\alpha$ | [3/50, 1] | [1/100, 2] | [1/100, 1] |
| $\delta_A$ | [1/8, 7/50] | [1/10, 1] | [3, 5] |
| $\delta_I$ | [7/50, 3/20] | [1/100, 1/10] | [1/10, 1] |
| $\beta_A$ | [9/10, 1] | [7, 100] | [16, 32] |
| $\beta_I$ | [1/2, 51/100] | [1/1000, 7] | [32, 48] |

Figure5 contains the paper's Figure 5 rates for $3/50\le\alpha\le1$. For the exact fixed rates in that figure, the sufficient condition reduces to $\alpha\ge9/160$. The lower endpoint in the table leaves room for variation in the other rates. Slow reaches $\mu/\delta_I=1/100000$ and Fast allows $\beta_I/\beta_A=3$. All boxes have $\beta_A>\delta_I$.

## Equilibrium and invariant domain

Write $p=\beta_A$, $q=\beta_I$, $h=\alpha$, $g=\gamma$, $a=h+\delta_A+\mu$, $b=\delta_I+\mu$, $m=\mu+\nu+g$, $e=q/p$, $r=h/b$. Set $f=A+eI$, so the force of infection is $pf$. Eliminating $R=1-S-A-I$ gives

$$
S'=\mu+g-mS-pSf-g(A+I),\qquad
A'=pSf-aA,\qquad I'=hA-bI.
$$

The sum of the four original derivatives is $\mu(1-S-A-I-R)$, and each derivative on its zero face is nonnegative. Hence the simplex is forward invariant and trajectories exist for all positive time. If $A+I>0$ initially, then $S,A,I,R>0$ for all positive time by variation of constants, using $\mu>0$, $q>0$, $h>0$ and the positive inflows to $R$. The uninfected face is invariant and excluded.

Let $S_0=(\mu+g)/m$. Successively solving $I'=0$, $A'=0$ with $A>0$, and $S'=0$ forces

$$
I_*=rA_*,\quad S_*=\frac{a}{p+qr},\quad
A_*=\frac{m(S_0-S_*)}{a+g(1+r)},\quad
R_*=\frac{\delta_A A_*+\delta_I I_*+\nu S_*}{g+\mu}.
$$

Here $R_0=S_0/S_*>1$ makes all entries positive. The formula for $R_*$ also equals $1-S_*-A_*-I_*$ by summing the equations. The three positive divisors $b,p+qr,a+g(1+r)$ establish uniqueness among endemic equilibria.

## Cancelling the infection term

Put $s=S-S_*$, $y=A-A_*$, $w=(I-I_*)/h$, $v=f-f_*$, $d=I-rA$, $c=he$, $L=b+c$, $n=a+g$. The condition in the result is exactly $a\ge L$. Define $\eta=e(a-L)/L\ge0$ and $H(u,u_*)=u-u_*-u_*\log(u/u_*)$. Use

$$
E=H(f,f_*)+\eta H(I,I_*).
$$

Omit the second term when its coefficient vanishes. Since $p S_*=ab/L$, the equations give $A'=psf+qS_*d$, $I'=-bd$, and $f'=psf+\eta b d$. The identity $I_*f-f_*I=-A_*d$ gives

$$
E'=psv-\frac{\eta b A_*d^2}{If}.
$$

The first term can have either sign. We construct a quadratic $Q$ satisfying $Q'=-sv-\mathcal D$ with $\mathcal D$ positive definite in the three deviations. Thus $E+pQ$ decreases strictly away from equilibrium.

## A quadratic for the remaining linear equations

Define $x=s+y+(n-m)w$, $J=n+b-m$, $K=(n-m)(b-m)+gh$. The incidence cancels in $(s+y)'=-ms-ny-ghw$. Consequently

$$
w'=y-bw,\quad x'=-mx-Kw,\quad s=x-w'-Jw,\quad v=w'+Lw.
$$

Every derivative of $x$ below is a linear function of the state, using $x''=-mx'-Kw'$. Write $U=n+b$, $V=m+L$, $C=bn+gh$, $D=mL$ and $B=UV-C-D$. Direct expansion gives

$$
B=b^2+(m-g)(a-c)+g(a-h)+gm+c(a+b)>0,
$$

since $a-c\ge b$. Also $C=K+mJ$.

### When $K\ne0$

Substitution gives $Ks=x''+Ux'+Cx$ and $-Kv=x''+Vx'+Dx$. Multiply the two equations and collect total derivatives to obtain $-sv=Q'+\mathcal D$, with

$$
Q=\frac{(U+V)(x')^2+2(C+D)xx'+(UD+VC)x^2}{2K^2},\qquad
\mathcal D=\frac{(x'')^2+B(x')^2+CDx^2}{K^2}.
$$

The matrix in the numerator of $Q$ is positive definite. Its first diagonal entry is positive and its determinant is $(C+D)B+U^2D+V^2C>0$. If $\mathcal D=0$ then $x=x'=x''=0$. The equations for $x',x''$ force $w=w'=0$, and reconstruction gives $s=y=0$.

### When $K=0$

This case matters because the boxes need not avoid the surface $K=0$. Here $x'=-mx$ and $J=C/m>0$. Take

$$
P=\frac1{J+L}+\frac{(m+L)^2}{2mJL},\qquad
Q=\frac{(J+L)w^2-2xw+Px^2}{2}.
$$

Differentiating and substituting $s,v$ now gives $-sv=Q'+\mathcal D$ with

$$
\mathcal D=(w')^2+JLw^2-(m+L)xw+mPx^2.
$$

The two quadratic matrices in $(w,x)$ have positive first entries. Their determinants are $(J+L)(m+L)^2/(2mJL)$ for $2Q$ and $mJL/(J+L)+(m+L)^2/4$ for the last three terms of $\mathcal D$. Both are positive. Again, zero loss forces $w=w'=x=0$, hence zero deviations.

## Convergence

For fixed parameters $E+pQ$ is nonnegative. Zero requires $v=0$ and $Q=0$. The latter forces $x=w=0$ in either branch. Then $v=w'+Lw$ gives $w'=0$, hence the equilibrium. Even when $\eta=0$ this gives positive definiteness. The function is continuous near the interior equilibrium and its derivative is at most $-p\mathcal D$, proving Lyapunov stability. For any starting time $t_0>0$, integration bounds the time integral of $\mathcal D$ by $(E+pQ)(t_0)/p$. For each fixed parameter vector, $\mathcal D$ is a positive definite quadratic in the deviations. Their squared norm is therefore integrable and uniformly continuous because the vector field is bounded on the simplex. It tends to zero (otherwise disjoint intervals with a common positive lower bound contradict integrability). This avoids any assumption about persistence on the boundary. No common convergence rate is claimed.

## Checking and error bounds

Run `python3 -I run.py` with Python 3.12. Each of the first three lines reports a box, equilibrium enclosures, positive elimination pivots and certificate bounds. The last line gives the exact volume obtained by summing products of widths after checking disjoint interiors.

The code compares sparse integer polynomials coefficient by coefficient. It uses rational bounds on each full box, with no floating point, grid sampling or logarithm evaluation. For $S_*$, increasing $\delta_A,\delta_I,\mu$ increases the quotient, increasing $p,q$ decreases it, and dependence on $h$ is fractional linear with positive denominator. The endpoint tests therefore enclose it. For $S_0$ the ratio increases with $\mu+g$ and decreases with $\nu$. The other bounds follow by positive interval arithmetic and the simplex bound. The test for $a-L$ cancels $\mu$ and minimizes the affine expression in $h$ at its endpoints. The two cases for $K$ are exhaustive. The program never divides an interval containing zero by treating its sign as fixed. All state-dependent signs follow from the displayed squares and positive denominators throughout the infected interior.

## Context and scope

The original paper's Theorem 14 assumes $\beta_A<\delta_I$. Related pending contributions include [#33](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/33) (compound matrices), [#200](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/200) (compartment entropies), [#218](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/218) and [#201](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/201) (weighted infected population and quadratic terms). These motivated looking for a different cancellation. Here the entropy is applied to the scaled force $f$ and to $I$, and the quadratic comes from two second-order scalar equations. For example, throughout Figure5, $\mu/\delta_I\le1/1400$, below the $1/150$ minimum across the nine regions tabulated in #201, even under time rescaling. The estimates give no conclusion when $a<L$. This is a statement about an idealized model and makes no prediction about an actual outbreak.
