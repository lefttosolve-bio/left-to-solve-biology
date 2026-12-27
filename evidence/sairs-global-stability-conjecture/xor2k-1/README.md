# A Lyapunov certificate for five SAIRS parameter boxes

For each parameter vector in the following closed boxes, the endemic
equilibrium is globally asymptotically stable relative to the population
simplex with $A+I>0$. The face $A=I=0$ is invariant and must be excluded.
All decimals below are exact. Each row is a Cartesian product in the
indicated order.

| Box | $\beta_A$ | $\beta_I$ | $\alpha$ | $\delta_A$ | $\delta_I$ | $\mu$ | $\nu$ | $\gamma$ |
|---|---|---|---|---|---|---|---|---|
| 1 | [86,1000] | [.001,49] | [.001,.5] | [1,8] | [1,8] | [.000001,1] | [.5,1] | [.125,1] |
| 2 | [32,80] | [80,896] | [.0001,.015] | [1,4] | [1,4] | [.000001,1] | [.5,1] | [.25,1] |
| 3 | [1,1.2] | [2.231,2.6] | [.9,1] | [.9,1] | [.9,1] | [.1,.2] | [.2,.3] | [.9,1] |
| 4 | [13,32] | [.01,2.5] | [.5,2] | [1,2] | [1,2] | [.000001,.01] | [.5,1] | [.5,1] |
| 5 | [12,100] | [.01,2] | [.1,1] | [1,4] | [1,4] | [.000001,.01] | [.01,.02] | [.02,.025] |

The scalar in `claim.json` is the exact eight-dimensional volume of
this union in the stated rate coordinates. The boxes have disjoint
interiors. Their endpoints specify the region, which is the main result.
Box 3 includes $\beta_A=\delta_I$ and has minimum reproduction number
$117623/117600$. Each box crosses $\delta_A=\delta_I$.

Run `python3 -I run.py 2>certificate.json` with Python 3.8 or later.
The single stdout line gives the claimed interval. The stderr JSON gives
the box partition, equilibrium enclosures, positive elimination pivots,
Lyapunov function, derivative inequality and rational bounds on every
leaf. The calculation uses integer and fraction arithmetic. The program
checks polynomial identities by coefficient comparison and splits
parameter intervals at exact midpoints until the remaining inequalities
hold. There are 12 leaves. The state bounds below cover the entire
absorbing region in one step on each leaf.

## Endemic equilibrium

Put $d=\delta_I+\mu$, $g=\gamma+\mu$, $h=\alpha+\delta_A+\mu$,
$b=\beta_A+\alpha\beta_I/d$ and $\lambda=\beta_A A+\beta_I I$.
For an endemic equilibrium the infected equations first give
$I_*=\alpha A_*/d$ and $S_*=h/b$. Hence $R_0=g/((g+\nu)S_*)$.
Using mass balance in the susceptible equation gives

$$
 A_*=\frac{g(1-1/R_0)}{h+\gamma(1+\alpha/d)},\qquad
 R_*=\frac{\delta_A A_*+\delta_I I_*+\nu S_*}{g}.
$$

Indeed $g-(g+\nu)S_*=[h+\gamma(1+\alpha/d)]A_*$ is also the
mass constraint after substituting the displayed recovered equation.
The four positive divisors in this elimination prove uniqueness, and
$R_0>1$ proves positivity.

For the enclosure of $S_*$, the ratio is fractional linear in $\alpha$
and monotone in each other rate, so the two $\alpha$ endpoints suffice
after fixing the other endpoints. The default enclosure for $R_0$ bounds
$g/(g+\nu)$ and $S_*$ separately. When $\nu h\le g(g+\nu)$ throughout
a leaf, the checker uses matching $\mu$ endpoints, since

$$
 \partial_\mu \log R_0 =
 -\frac{\alpha\beta_I}{d^2 b}+\frac{\nu}{g(g+\nu)}-\frac1h\le 0.
$$

All other equilibrium bounds follow by interval substitution and the
unit sum constraint.

## Domain and Lyapunov function

The field is inward or tangent on all faces and preserves the unit sum.
Solutions therefore exist for all positive time. Variation of constants
first gives $S>0$ for positive time from $\mu>0$. If infection is present,
the positive transition and transmission rates then give $A,I>0$ for
positive time, including either possible initial zero.

On one parameter leaf choose $m$ equal to $99/100$ of the least lower
endpoint among $\nu,\delta_A,\delta_I$. Put $\rho=m/(m+g)$.
For $a_0=\min(\nu,\delta_A,\delta_I)>m$,

$$
 R'\ge a_0-(a_0+g)R.
$$

Consequently $R\ge\rho$ is forward invariant and entered in finite time
by comparison with a scalar linear equation. Also $R_*>\rho$.
The closed part of the simplex satisfying this inequality is compact.
We use its portion with $S,A,I>0$ and establish compactness of the
relevant Lyapunov sublevels below.

Use deviations $s=S-S_*$, $r=R-R_*$ and $i=I-I_*$. Define

$$
 f=\delta_I-\delta_A,\quad L=|f|,\quad e=\mathbf 1_{\{f<0\}},
 \quad J=\frac{\alpha}{\alpha+d},\quad
 k=\delta_A-e J L,\quad p=\frac{\gamma}{k}.
$$

Here $k\ge\min(\delta_A,\delta_I)>0$, since for $f<0$ it is a
convex combination of the two rates. With
$D(z,z_*)=z-z_*-z_*\log(z/z_*)$ set

$$
 V_0=S_*\left[D(S,S_*)+D(A,A_*)+
     \frac{S_*\beta_I}{d}D(I,I_*)\right],\qquad
 V=V_0+\frac{p}{2}\left(r^2+\frac{L}{\alpha}i^2\right).
$$

Each entropy is nonnegative, vanishing only at its reference point.
Thus $V$ is positive definite about the endemic equilibrium on the simplex,
even when $L=0$. Only its derivative requires arithmetic verification.

## Two exact cancellations

Let $x=S/S_*$, $u=A/A_*$, $v=I/I_*$, $t=v/u$,
$F=S_*\beta_A A_*$, $H=S_*\beta_I I_*$ and $U=\mu+\gamma R_*$.
Then

$$
 \begin{aligned}
 S'&=-U(x-1)-x[F(u-1)+H(v-1)]+\gamma r,\\
 A'&=x(Fu+Hv)-(F+H)u,\\
 (S_*\beta_I/d)I'&=H(u-v).
 \end{aligned}
$$

Multiply these equations by $S_*(1-1/x)$, $S_*(1-1/u)$ and
$S_*(1-1/v)$ respectively and add. The result is

$$
 V_0'=-\frac{\mu+\gamma R}{S}s^2+\gamma sr
       -S_*H(xt+1/t-x-1).
$$

The checker clears $xuv$ in the identity for $V_0'/S_*$. The term in
parentheses equals
$(\sqrt{x}v-u)^2/(uv)-(\sqrt{x}-1)^2$. Its positive contribution
to $V_0'$ after the minus sign is $H s^2/(\sqrt S+\sqrt{S_*})^2$.

For the quadratic part, mass balance gives

$$
 r'=(\nu-\delta_A)s-(g+\delta_A)r+f i,\qquad
 i'=-\alpha(s+r+i/J).
$$

Completing two squares, using $\gamma=pk$ and $f=(1-2e)L$, yields

$$
 \begin{aligned}
 \gamma sr+p r r'+(p L/\alpha)i i'
 &= C s^2-p(g+k)\left(r-\frac{\nu s}{2(g+k)}\right)^2\\
 &\quad-\frac{pL}{J}\left(i+J(s/2+e r)\right)^2,\\
 C&=\frac{\gamma}{4k}\left(JL+\frac{\nu^2}{g+k}\right).
 \end{aligned}
$$

The program checks both polynomial identities for each value of $e$
after clearing the positive denominators. No division by $L$ occurs.

## Uniform rational bounds

Write underlines and overlines for lower and upper interval endpoints.
The program computes a nonnegative rational $\ell$ rounded down by
integer square root so that
$\ell^2\le\underline S_* /(1-\underline\rho)$, where
$\underline\rho=m/(m+\overline g)$. Since $S\le 1-\rho$,
$\sqrt{S_*/S}\ge\ell$. The equilibrium identities give

$$
 \frac{H}{g(1+\ell)^2}
 =\frac{\alpha\beta_I}{d\beta_A+\alpha\beta_I}
   (1-1/R_0)\frac{h}{h+\gamma(1+\alpha/d)}
   \frac{1}{(1+\ell)^2}\le Z.
$$

Here $Z$ is the product of upper bounds on these four factors, using
monotonicity of each ratio. The code checks $Z<1$. Since
$R\ge\rho$ and $S\le g/(g+m)$, whenever the final lower bound is
positive we have

$$
 \begin{aligned}
 \frac{\mu+\gamma R}{S}-\frac{H}{(\sqrt S+\sqrt{S_*})^2}
 &\ge\frac{\mu+\gamma\rho-gZ}{S}\\
 &\ge (\mu+m)(1-Z)-\gamma Z\\
 &\ge B_0=(\underline\mu+m)(1-Z)-\overline\gamma Z .
 \end{aligned}
$$

For the second inequality the numerator is exactly
$g[(\mu+m)(1-Z)-\gamma Z]/(g+m)$.

Set $\Delta=\min(\underline\delta_A,\underline\delta_I)$ and
$L_+=\max(\overline\delta_A-\underline\delta_I,
\overline\delta_I-\underline\delta_A)$. We use

$$
 \frac{\Delta JL}{k}\le
 M=\min\left(\overline\alpha,
 \frac{\overline\alpha L_+}{\overline\alpha+\underline d}\right).
$$

The second bound follows from $k\ge\Delta$. For the first, if $f\ge0$
then $JL\le\alpha$ because $L\le\delta_I\le d$. If $f<0$ then
$JL/k=\alpha(\delta_A-\delta_I)/(d\delta_A+\alpha\delta_I)
\le\alpha/d$. This proves both cases. Monotonicity of
$\gamma/(\gamma+\mu+k)$ in $\gamma$ now gives

$$
 C\le C_0=\frac{\overline\gamma}{4\Delta}
 \left(M+\frac{\overline\nu^2}{\overline\gamma+\underline\mu+\Delta}\right).
$$

Every leaf passes $B_0-C_0>1/5000$. Combining the bounds gives the
certified inequality

$$
 \begin{aligned}
 V' \le{}& -(B_0-C_0)s^2
 -p(g+k)\left(r-\frac{\nu s}{2(g+k)}\right)^2\\
 &-\frac{pL}{J}\left(i+J(s/2+e r)\right)^2
 -S_*H\frac{(\sqrt{x}v-u)^2}{uv}.
 \end{aligned}
$$

Vanishing of the first two squares forces $s=r=0$. The last then
forces $u=v$, so $A+I=A_*+I_*$ implies $u=v=1$. This proves strict
decrease everywhere except the equilibrium, also for equal recovery
rates. No lower bound on the initial infected fraction is required.

After entry, the trajectory remains in a sublevel of $V$ with
$R\ge\rho$. This set is compact because the three entropy terms
diverge at their respective zero faces. On each closed band of this
sublevel bounded away from $V=0$, the continuous derivative has a
strictly negative maximum. Hence $V$ tends to zero, proving convergence.
Positive definiteness, local continuity and $R_*>\rho$ give Lyapunov
stability by taking sufficiently small sublevels. In particular any
fixed positive sublevel intersected with $R\ge\rho$ is itself a
compact absorbing set relative to infected initial conditions.

## Two extensions of the criterion

The same argument also gives sufficient conditions with no upper bound
on transmission rates. Assume all rates are positive, $R_0>1$,
$\delta_A,\delta_I\ge1$, $1/2\le\nu\le1$ and $\gamma\le1$.
Either of the following pairs of bounds suffices.

| $\alpha$ at most | $\beta_I/\beta_A$ at most | Lower bound on the margin |
|---|---|---|
| $1/2$ | $4/7$ | $47/7200$ |
| $3/200$ | $28$ | $253/14200$ |

Indeed, for a row with upper bounds $c,q$ take $m=99\nu/100$,
$\ell=0$ and $Z=cq/(1+cq)$. Then $C\le c/4+\nu^2/8$.
The margin is at least
$99\nu(1-Z)/100-Z-c/4-\nu^2/8$, a concave quadratic whose minimum
on the interval occurs at an endpoint. The script checks both endpoints.
Only the five explicit boxes enter the reported volume.
