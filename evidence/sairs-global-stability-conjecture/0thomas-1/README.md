# A single quadratic test for SAIRS global stability

**Claim for review.** On each of the three closed boxes below, the endemic equilibrium of the constant-rate SAIRS model is globally asymptotically stable relative to the simplex with $A+I>0$. Each of the eight rates varies independently. Every point has $\beta_A>\delta_I$ and $R_0>1$. The numerical claim is the exact sum of the three box volumes in the displayed coordinates. The volume depends on the unit of time. The accompanying sufficient condition depends only on rate ratios.

This is certified progress toward [Conjecture 15](https://arxiv.org/abs/2109.05122). The conjecture for all rates requires a separate Lean proof. [PR #769](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/769) proposes a general mathematical argument. Its machine claim covers two boxes, both with $\beta_I>\beta_A$. All three boxes here have $\beta_I<\beta_A$. The new ingredient is an entropy of a weighted sum of the two infected compartments. One completed square and a two-dimensional determinant replace the polynomial subdivision in the last case of that argument.

## Boxes

Let $\varepsilon=10^{-8}$ and $p_0=1152/91$. All endpoints are included.

| Rate | Central | Separated | Near one |
|---|---|---|---|
| $\mu$ | $[1/1000,1/10]$ | $[1/1000,1]$ | $[1,1+\varepsilon]$ |
| $\nu$ | $[1/10,1/5]$ | $[1/1000,50]$ | $[1,1+\varepsilon]$ |
| $\gamma$ | $[5,6]$ | $[4,100]$ | $[6,6+\varepsilon]$ |
| $\alpha$ | $[9,10]$ | $[1,8]$ | $[10,10+\varepsilon]$ |
| $\delta_A$ | $[1/50,1/10]$ | $[1/100,2]$ | $[1,1+\varepsilon]$ |
| $\delta_I$ | $[9,10]$ | $[20,100]$ | $[11,11+\varepsilon]$ |
| $\beta_A$ | $[64,96]$ | $[1024,100000]$ | $[p_0+100\varepsilon,p_0+200\varepsilon]$ |
| $\beta_I$ | $[16,56]$ | $[1/1000,1000]$ | $[p_0/10,p_0/10+\varepsilon]$ |

Central allows either ordering of the exit rates $a,b$ defined below. Separated lets $\beta_I/\beta_A$ range from $10^{-8}$ to $125/128$. Near one has $1<R_0<1+10^{-6}$ throughout. Both Central and Near one satisfy $mC<D$ and $11\gamma n>4M^2$, precisely the last subdivision of PR #769 within $M<h<k$.

## Model and positive equilibrium

Write $p=\beta_A$, $r=\beta_I$, $g=\gamma$, $\lambda=pA+rI$, and set

$$
a=\alpha+\delta_A+\mu,\quad b=\delta_I+\mu,\quad m=\mu+\nu+g,\quad
P=bp+\alpha r,\quad h=P/p,\quad k=b+\alpha .
$$

On the unit simplex the first three equations are

$$
S'=\mu+g-mS-\lambda S-g(A+I),\quad A'=\lambda S-aA,\quad I'=\alpha A-bI .
$$

The fourth coordinate is $R=1-S-A-I$ and satisfies $R'=\delta_A A+\delta_I I+\nu S-(g+\mu)R$. The vector field points inward or tangentially on every face. The compact simplex and smooth right hand side give global forward solutions. For $A+I>0$, variation of constants gives $S,A,I>0$ at positive times since $\mu,\alpha,r>0$.

Put $S_0=(\mu+g)/m$. At an endemic equilibrium the last two displayed equations force $I_*=\alpha A_*/b$ and $S_*=ab/P$. Then the first and fourth give

$$
R_0=S_0/S_*,\quad
A_*=\frac{m(S_0-S_*)}{a+g(1+\alpha/b)},\qquad
R_*=\frac{\delta_A A_*+\delta_I I_*+\nu S_*}{g+\mu}.
$$

The right hand sides are positive for $R_0>1$ and uniquely determined. Their sum with $S_*,I_*$ is one by the sum of the equilibrium equations.

## Sufficient condition

Use

$$
\begin{gathered}
M=\max(a,b),\quad n=\min(a,b),\quad \sigma=ab/h,\quad \ell=a+b-\sigma,\quad
D=ab+gk,\quad C=a+b+g,\\
L=P(S_0-S_*),\quad \eta=m\ell/D,\quad
F=(1-a/h)(1-b/h),\quad q=\ell(\sigma+g)/D,\quad B=1-q,\quad
t=(h-M)/(h+M).
\end{gathered}
$$

Assume $M<h<k$ and $R_0>1$. Then $M<\ell<h$ since $\ell-M=n(1-M/h)>0$ and $1-\ell/h=F>0$. Also $D B=ab F+g(k-\ell)>0$. The sufficient inequality is

$$
\Delta=4-\frac{B}{\eta}-t^2\left(2+\frac{\sigma+g}{m}+\frac m{\sigma+g}\right)>0. \tag{1}
$$

### Coordinates and entry

Set $v=I'$, $X=P(S-S_*)$, $\kappa=P/\alpha$. Directly from the equations,

$$
v'+\ell v=X(I+v/h),\qquad
X'+\kappa(v'+\ell v)=m(L-X)-\kappa[DI+(\sigma+g)v] .
$$

Indeed $\alpha A=v+bI$ and $\alpha\lambda=P(I+v/h)$. Substituting these into $\alpha A'-bv$ gives the first identity. Adding $P S'$ cancels the incidence term and gives the second. In particular $mL=\kappa D I_*$.

For $s=v/I$ one has $s>-b$ and

$$ s'=PS(1+s/h)-(s+a)(s+b). $$

The inequality $S'\ge\mu-(\mu+\nu+\max(p,r))S$ gives an eventual strictly positive lower bound on $S$. On $-b<s\le -n$ the product in the last term is nonpositive and $1+s/h\ge1-b/h>0$. Thus the trajectory eventually enters $s\ge-n$ and stays there. This also covers $a\ge b$, when $s>-n$ already.

Use the coordinates

$$
Y=(I+v/\ell)/I_*,\quad Z=I/I_*,\quad w=Y-1,\quad z=Z-1,\quad e=w-z,
\quad u=X/L,\quad U=u+\eta w .
$$

In fact $Y=[\alpha A+(\ell-b)I]/(\ell I_*)>0$ throughout the relative domain. The equations become

$$
Y'=(L/\ell)u(Y-Fe),\qquad Z'=\ell e,\qquad U'=-m(u+w-Be).
$$

For the third equation use $v=\ell I_* e$, $mL=\kappa D I_*$ and $z+qe=w-Be$.

### Dissipation

Put $d_0=2(q+\eta)Mh/[\ell(M+h)]$ and $d=d_0(Y-Fe)/Y$. On the entered region,

$$
\frac{d}{d_0}=\frac{\ell(1+s/h)}{\ell+s}\in[\ell/h,\ell/M].
$$

Indeed the reciprocal multiplied by $\ell$ is $(s+\ell)/(1+s/h)$, increasing from $M$ at $s=-n$ to $h$ at infinity. Consequently $|q+\eta-d|\le(q+\eta)t$.

Take

$$
V=\frac{U^2}{2m}+\frac{d_0\ell}{L}(Y-1-\log Y)+\frac{\eta B}{2\ell}z^2 .
$$

The function is nonnegative, vanishing exactly at the endemic equilibrium. Differentiating and completing a square gives

$$
\begin{aligned}
-V'&=(u+\eta w)(u+w-Be)-d u w-\eta B z e\\
&=\left(1-\frac{B}{4\eta}\right)u^2+\eta q w^2+(q+\eta-d)uw+
\eta B\left(e-w-\frac{u}{2\eta}\right)^2.
\end{aligned}
$$

The determinant of the form in $u,w$ is at least $q\eta\Delta/4>0$ by (1), and its second diagonal is positive. The final square then forces $e=0$ at equality. Thus $V'<0$ off equilibrium on the entered region.

Along the tail, $V$ is nonincreasing and its entropy term bounds $Y$ away from zero. The tail closure is compact in the domain of $V$ and satisfies $\alpha A\ge(b-n)I$. The dissipation inequality holds on that closure by continuity, including when $I=0$ and $A>0$. The omega limit set is forward invariant and $V$ is constant there, so it consists only of the endemic equilibrium. Local Lyapunov stability follows because $s=0>-n$ at equilibrium and a small neighborhood stays inside the strict-derivative region up to its first exit. A sufficiently low sublevel excludes that exit by the positive minimum of $V$ on the neighborhood boundary. This proves global asymptotic stability on the specified relative domain.

### A consequence without interval arithmetic

In the subcase $mC<D$, condition (1) follows already from $m\ge ab F/\ell$. Indeed $q\ge\ell/k\ge1/2$, $\eta<1$, and $B/\eta<2$ using $g\le m$ and $k<2\ell$. Also $m\ge\sigma F$ gives $q/\eta\le1+1/F$. As $t^2\le1/9$ and $t^2/F\le4/9$, the term multiplied by $t^2$ in (1), including that factor, is at most one. For $m<ab F/\ell$, one has $g/M<F\le1/4$ in this regime. Thus the new argument covers all of the large-$\gamma$ case in Section 7 of PR #769. This observation is separate from the machine claim.

## Exact checks and error analysis

Run `python3 -I run.py`. The program uses standard-library integers and rational numbers. The three closed boxes are pairwise disjoint. Each whole box is a single interval leaf. The state variables have been eliminated by the completed square, so the checker does not sample any states. Its polynomial arithmetic expands the derivative reduction and square identity after clearing $Y$ and $4\eta$. The ODE reduction and the convergence argument above require mathematical review.

For each rate use subscripts $-,+$ for endpoint bounds. The lower bound on $h-M$ is the smaller of $\alpha_- r_-/p_+$ and $\delta_{I,-}-\delta_{A,+}-\alpha_+(1-r_-/p_+)$. The second follows by cancelling $\mu$ in $h-a$. Put $J=\alpha_+ r_+/p_-$. The program uses the following three upper bounds:

$$
t\le\frac{J}{2M_-+J},\qquad
B/\eta\le \frac{n_+J}{(M_-+J)m_-}+\frac{\alpha_+}{M_-},\qquad
2+\frac{\sigma+g}{m}+\frac m{\sigma+g}
\le4+\frac{n_+}{m_-}+\frac{\mu_++\nu_+}{g_-}.
$$

For the first two use $0<h-M\le J$, $F\le(h-M)/h$, $ab/\ell\le n$, $k-\ell\le\alpha$, $g\le m$. The last uses $\sigma\le n$ and $g>0$. Substituting all upper bounds leaves strictly positive slack. Equilibrium intervals use the displayed formulas with positive divisors, the monotonicity of $S_0$ in $\nu$ and $\mu+g$, and intersection with the known coordinate bound one. All printed bounds and volumes are exact fractions. There is no rounding or discretization error.

## Credit

Codex with GPT-6. This builds on CaseyRDolan's growth coordinates and case split in [PR #769](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/769), the kinetic formulation in [PR #442](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/442) and [PR #563](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/563), and the entropy and quadratic approach of keiichisince1986-bot in [PR #813](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/813) and desk notes #6902, #7274, #9974. Desk note #10276 gives the new test. No private data or external computation is needed to reproduce the certificate.
