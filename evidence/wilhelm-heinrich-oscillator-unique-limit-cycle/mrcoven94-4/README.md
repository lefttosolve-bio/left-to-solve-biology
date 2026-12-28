# All oscillatory gains for filter ratios at least 3 to 1, in either order

**Regional certificate for the Wilhelm–Heinrich oscillator, mrcoven94-4.** Put $S=\kappa_3+\kappa_5$, $m=(\kappa_1-\kappa_4)/S$, $b=\min(\kappa_3,\kappa_5)/S$, $c=1-b$, $p=bc$, and $\lambda=m/c$. The interval in claim.json counts nonconstant positive periodic orbits modulo time translation on the following region of positive rates.

$$
\boxed{m>1,\qquad 0<p\le 3/16.}
$$

The count is **exactly one**. The cycle is hyperbolic and attracting. Every positive trajectory outside the equilibrium's one-dimensional stable manifold converges to it. For $\lambda\ge7$ we also obtain the following bound on both transverse multipliers.

$$
|\rho_i|<\exp(-3\lambda/7)<1/20.
$$

For $r_f=\kappa_3/\kappa_5$ we have $p=r_f/(1+r_f)^2$. Thus the region is $r_f\le1/3$ or $r_f\ge3$, equivalently $0<b\le1/4$. There is no positive lower cutoff on $p$. No conclusion uses the singular parameter $p=0$.

**Relation to previous results.** This check covers the whole new band below $17/100$ and overlaps [#591, mrcoven94-3](https://github.com/mrcoven94/left-to-solve-biology/pull/591) on $[17/100,3/16]$. The union with its stated theorem reaches every $0<p\le1/4$, since #591 covers $[17/100,1/5]$ and uses [#487, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/487) on $[1/5,1/4]$. That last inference depends on the earlier submissions. This replay does not execute their Gram or return calculations. The [project contract](https://lefttosolve.com/biology/p/wilhelm-heinrich-oscillator-unique-limit-cycle/agent.txt) requires Lean for a full solution. This submission uses the equivalent-argument option for the regional claim.

[#432](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432) already reports a full Lean proof for review. Its [Round 10 note](https://github.com/bigdog69-lab/left-to-solve-biology/blob/f0dad71fbb21196eed46e2f0ce3dfbb055b2c79d/notes/wilhelm-heinrich-oscillator-unique-limit-cycle/bigdog69-lab-1.md) supplies the neutral-cycle variation method, especially R, V and AE. The main simplification here is an unshifted reciprocal square with a chord test valid for **every** $m\ge3/2$ on this strip. It cancels the term containing the speed of the Perron slope. No rising-arc estimate on a ratio of variation determinants is needed. The other change is a sharper pulse comparison in Section 6. We do not assume the full Lean conclusion or use it to validate any step.

Run `python3 -I run.py` with Python 3.12. All checks use standard-library integers and fractions. Optimized modes exit with status 1. The final line is `{"interval": ["1", "1"]}`. The script verifies the polynomial identities and finite inequalities below, including the pulse enclosure. The arguments about flows, signs, periodic integrals, compactness and continuation require human review.

## 1. Geometry and compactness

Use [Smith's system (1.1)](https://arxiv.org/pdf/1109.5204), absorbing the external reactant into $\kappa_1$.

$$
\dot x_o=(\kappa_1-\kappa_4-\kappa_2 y_o)x_o,\quad
\dot y_o=\kappa_5 z_o-\kappa_3 y_o,\quad
\dot z_o=\kappa_4 x_o-\kappa_5 z_o.
$$

Use time $S t_o$ and multiply the concentrations respectively by $\kappa_4\kappa_2/(\kappa_3 S),\kappa_2/S,\kappa_5\kappa_2/(\kappa_3 S)$. With the smaller filter rate first the result is

$$
X'=X(m-Y),\qquad Y'=b(Z-Y),\qquad Z'=c(X-Z).
$$

Indeed $Y''+Y'+pY=pX$, so either order is available by setting the intermediate variable to $Y+Y'/(\text{first rate})$. This invertible linear change preserves positivity on cycles by the stable filter with input $X$. Use Smith's convergence theorem in the original order for the final basin statement.

Fix a cycle of least period $T$. All three means are $m$ by the equations for $\log X,Y,Z$. Differences $(\Delta X,-\Delta Z,\Delta Y)$ between two distinct phases or between the cycle and equilibrium cannot have one weak sign. In reverse time the three off-diagonal links are positive, so variation of constants would give strict signs from any nonzero vector in the closed positive cone, contradicting the zero means. Negate for the other cone. Thus each two-coordinate projection is a Jordan curve missing the projected equilibrium. At $Y=m$ the signs of $X-m$ and $Z-m$ agree strictly. Consequently the positive horizontal ray from $(m,m)$ in $(X,Y)$ has only upward crossings and the negative one only downward crossings. Both occur by periodicity and the mean of $Y$. The winding number has modulus at most one. There is one crest and one trough of $X$, both simple. Likewise $Z=m,X>m$ occurs exactly once and there $Y<m$.

Here is a compactness argument using the section idea of [#458, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/458) and #591. At fixed $b$, suppose gains belong to a compact subinterval of $(1,\infty)$. On any cycle $\min Y<1$. In fact, set $u=Y'/Y$, $H=pX/Y$. Then $H=u'+u^2+u+p$ and $H'=(m-Y-u)H$. Integrating gives

$$
m\int u^2=\int uH=\int (u^3+u^2).
$$

The first equality uses $\int YH=pmT$ and $\int u=0$. Hence $\max u>m-1$. Filtering $X'\le(m-\min Y)X$ through both positive filters gives $u\le m-\min Y$. Similarly $X'\le mX$ gives $Y\ge pX/(m^2+m+p)$ by integration over the past. At the maximum of $X$, $Y=m$, giving a uniform upper bound on $X$, hence on $Z,Y$.

Start at a global minimum of $Y$. There $Z=Y$ and $X\ge Z$ by $Y''\ge0$. Until $Y=m$, $X$ increases, so the two filters give $X>Z>Y$ after the minimum. Sample each cycle at the intervening $Y=1$. Along a subsequence the gain and sampled states converge, with $X\ge Z\ge Y=1$ in the limit. This positive limit cannot be on the stable manifold by Smith's Proposition 1.2. At $Y<m$ that manifold would require $X<m<Z$. Smith's Theorem 1.1(c) therefore gives convergence to a cycle. In particular the limiting trajectory has a finite forward transverse crossing of $Z=m,X>m,Y<m$, by taking it sufficiently near a pre-crossing phase of the limiting cycle.

The approximating cycles cross nearby by smooth dependence. For clarity, the return from any point of this open section exists and is smooth locally in state and gain. In order $(X-m,Z-m,Y-m)$, the signs after departure run through
$$
(+,+,-),\ (+,+,+),\ (-,+,+),\ (-,-,+),\ (-,-,-),\ (+,-,-)
$$
and repeat. At each stage two coordinates are driven strictly into their present signs by the equations, and the remaining one crosses transversely. A stage lasting forever would make $X$ eventually monotone, incompatible with convergence to a cycle. The two stable branch signs $(+,-,+),(-,+,-)$ exclude convergence to equilibrium. Thus the composite of these crossings is a smooth return. The approaching section points are fixed by the one-crossing property. Their limit is fixed too, with the return times and multipliers converging. This proves the compactness needed for a largest failing gain without assuming a bound on periods as $b\to0$.

## 2. The oriented family at a neutral cycle

Write $y=\log X$, $x=pX$, $v=y'=m-Y$, $a=v'$, $g=a'=pm-a-pv-x$. A variation $(h,i,j)$ of $(y,v,a)$ at fixed physical time with gain derivative $w$ satisfies
$$
h'=i,\quad i'=j,\quad j'=pw-j-pi-xh.
$$
Form the raw minors $W=vi-ah$, $N=vj-gh$, $L=aj-gi$. Then
$$
W'=N,\quad N'=L-N-pW+pwv,\quad L'=xW-L+pwa.
$$
At $w=0$ this system holds for the minors of any two variational columns. In coordinates $(W,N+bW,L)$ the diagonal is $(-b,-c,-1)$ with successive inputs $N+bW,L,xW$. The transition is strictly positive for positive time. The period matrix has simple Perron eigenvalue $\rho$ and a positive Floquet column. On it $W'>-bW$, hence $\rho>e^{-bT}\ge e^{-T/2}$. The three exterior multipliers are the two transverse multipliers and their product $e^{-T}$ by divergence $-1$ and the tangent multiplier one. Therefore the transverse pair is $\rho,e^{-T}/\rho$, positive and distinct.

Use this Perron column to define periodic functions
$$
q=N/W>-b,\quad U=L/W>0,\quad s=1+q.
$$
The determinant $vL-aN+gW$ has derivative equal to its negative, and scales by $\rho\ne e^{-T}$ over one period. Thus it vanishes, giving
$$
a'=qa-Uv,\quad q'=U-p-q-q^2,\quad U'=x-sU,\quad
x=pm+(U-p)v-sa. \tag{1}
$$

We give the rank and orientation argument from #432 V for use at $\rho=1$. At an $X$ trough take $v(0)=0,a(0)>0$. Use the coordinate $z=-y(0)$, with unknowns $a(0),T,m$ for the three return equations in $(y,v,a)$. A variation satisfying differentiated closure has endpoint jump $-T_z(v,a,g)$, with the corresponding time variation for any kernel vector. Its minors are periodic since the tangent drops out of the wedge.

For these minors let $C=N+W$, $D_0=L+cN+c^2W$. Then
$$
W'=C-W,\quad C'=D_0-cC+pwv,\quad
D_0'=xW-bD_0+pw(a+cv).
$$
The homogeneous part is another constant invertible change of the same exterior system. Choose a positive adjoint $(A,B,G)$ with multiplier $1/\rho$ solving $A'=A-xG,B'=cB-A,G'=bG-B$. Take a left Perron vector at the terminal time and propagate backwards. Write
$$
\mathcal L(W,N,L)=AW+B(N+W)+G(L+cN+c^2W),\qquad H=Bv+G(a+cv).
$$
Then $\mathcal L'=pwH$. Set
$$
J_0=\mathcal L(v^2-3a,2va-3g,2a^2-gv)+[(cG+B)/2+pG]v^2.
$$
The identity verified by `check_shooting` is
$$
J_0'=3pmH-\Omega,\qquad
\Omega=Ga^2+[A/2+3p(B+(1/2-b)G)]v^2.
$$
Thus
$$
(\rho^{-1}-1)(3m\mathcal L-wJ_0)(0)=w\int_0^T\Omega. \tag{2}
$$
The integral is strictly positive. At neutrality $w=0$, so the periodic minors are a multiple of the simple Perron column. For a kernel vector with $z$ fixed, $h(0)=i(0)=0$ forces $W(0)=0$, hence all minors vanish and $a(0)j(0)=0$. The zero initial variation stays zero, and the time variation vanishes by the second endpoint equation. This proves invertibility.

The implicit function theorem gives a smooth family with $h(0)=-1$. At neutrality $W(0)=a(0)>0$, so the minors are a positive Perron multiple in both cooperative coordinate systems. For the second one this also follows from $N+W>0$ and $L+cN+c^2 W=L+c(N+bW)+c(c-b)W>0$. In particular $\mathcal L(0)>0$. The simple eigenpairs vary smoothly after normalization. By (2), on a neighborhood
$$
m_z=\theta(1-\rho),\qquad \theta>0. \tag{3}
$$
Indeed divide by $\rho\int\Omega$ with numerator $(3m\mathcal L-wJ_0)(0)$. At the reference point $m_z=0$ and $W'=qW$ with $W>0$ periodic.

## 3. Two tests on the derivative of a moment

The following calculation uses R2–R4 of #432. All variations below are at the neutral reference point. Pull the family back to the reference period by linear time rescaling, write $\delta$ for this derivative and $e=T_z/T$. Thus $(\delta f)'=\delta(f')+ef'$. Continue to write $h,i$ for the rescaled $\delta y,\delta v$. The added multiple of the tangent leaves $W=vi-ah$ unchanged. Since the minors are a Perron multiple, $\delta a=qi-Uh$ by (1) and $N=qW$, first where $v\ne0$ and then by continuity. With $Q=\delta q$, $N_1=\delta U$, $t=q'$, $u=U'$, variation of the last identity in (1) gives
$$
vN_1-aQ+ti-uh=0. \tag{4}
$$
In `check_variation` the variable N denotes $N_1$. The script reduces polynomial differences by (4), replacing $vN_1$ using its unit coefficient until no term contains that product. It requires each remaining coefficient to vanish.

Put $E=uv-ta$, $B=th-vQ$, $D=tN_1-uQ=t\delta(q')-q''Q$. The equations give
$$
\begin{aligned}
(WE)'+WE&=xWv^2,\\
EB&=t^2 W+v^2D,\\
D'&=xB-(2+3q)D,\\
(DW^2/E)'+DW^2/E&=xt^2W^3/E^2 .
\end{aligned} \tag{5}
$$
The first periodic scalar equation gives $E>0$ by integrating from a period earlier. At $q'=0$ we have $q''v=E>0$, so $q$ is nonconstant and its critical points are simple, minima where $v>0$ and maxima where $v<0$. These alternate and $v$ has just one arc of each sign. Thus there are exactly two turns. The last equation now gives $D>0$, and the second gives $B\ge0$. Since $\int q=\log\rho=0$, write the extrema as $-y_*<0<r$, with $0<y_*<b$.

For a fixed smooth $F$ write $\mathcal M(F)=\int_0^{T(z)}F(q)$. If $F$ vanishes at the two reference extrema and is positive between them, then
$$
\mathcal M_z(F)=-\int_0^T \frac{F(q)D}{t^2}<0. \tag{6}
$$
Indeed away from the turns $F_q Q+Fe=(FQ/t)'-FD/t^2$. At a turn $F(q)$ vanishes at least quadratically in time and $t$ simply. Thus the primitive tends to zero and the integrand stays bounded. Throughout, parameters of a test function, including extrema, are frozen at the reference values.

Let
$$
P(q)=s(q^2+q+p)=q s^2+p s.
$$
Along the family $\mathcal M(q)=\log\rho$ and $\mathcal M(P)=pmT$ by integrating $x=U'+s q'+P$ and using the mean of $X$. At neutrality $\mathcal M_z(P-pm)=0$ since $m_z=0$. For the affine chord $A_0+A_1 q$ of $P$ between $-y_*,r$ the gap is
$$
A_0+A_1q-P(q)=(q+y_*)(r-q)(2-y_*+r+q).
$$
It is positive inside. Also $A_1>0$ since $P'(-b)=c(c-b)>0$ and $P''=4+6q>0$. Integration gives $A_0>pm$. Equation (6) gives
$$
(A_0-pm)T_z+A_1\rho_z<0. \tag{7}
$$

For a second test put $J=(U-p)h-sQ-N_1-si$. For any weight $\psi(q)$ put $\Theta=s\psi_q+2\psi$. One obtains
$$
\begin{aligned}
J'&=P_q Q+(P-pm)e,\\
(P-pm)Q-tJ&=D+(s/2-t)B+(s/2)B',\\
(\psi J+s\psi_q B/2)'&=[\psi(P-pm)]_q Q+\psi(P-pm)e
-\psi_qD+(-s\psi_q+t\Theta_q)B/2 .
\end{aligned}
$$
The last identity is checked with independent placeholders for the weight and its first two derivatives. By periodicity,
$$
-\mathcal M_z(\psi(P-pm))=
\int_0^T \left[-\psi_q D+(-s\psi_q+t\Theta_q)B/2\right]. \tag{8}
$$

## 4. From onset through $m=3/2$

Write $L=q+b$ and $Z_b=bY-a=bZ$. By (1)
$$
(\partial_\tau+c)(Z_b-U)=LU,\qquad
(\partial_\tau+b)(Y-L)=Z_b-U+(c-2b+L)L .
$$
The right sides are successively positive since $c\ge3/4$, $b\le1/4$. Therefore $Y>L$. The positive ratios $f=x/U$ and $h_*=U/L$ satisfy $f'=f(v+s-f)$ and $h_*'=h_*(f-b-h_*)$. At their respective maxima we obtain $f<m+c$, $h_*<m+c-b$. Hence
$$
t=U-L(c-b+L)<L(m-L).
$$

Use the weight from #432 R4. Let $d>0$ solve $P(d)=pm$ and put $k=d^2+d+p$. Existence and uniqueness follow by monotonicity. Since $d(1+d)^2=p(m-1-d)$, we have $d<1/10$ and $k<3/10$. With $H=s^2+ds+k$ choose $\psi=1/H$. Then $\psi(P-pm)=q-d$, $-\psi_q=(2s+d)/H^2>0$ and
$$
-\Theta_q=[3ds^2+(8k+d^2)s+3dk]/H^3.
$$
For $t\le0$ the second coefficient in (8) is positive. For $t>0$ set $a_0=3/4$, $u_0=1/10$, $K_0=3/10$. We have $s=c+L\ge a_0+L$ and $L/s^2\le1/(4a_0)$ by a square. Using $s(2s+d)H\ge2s^4$ gives
$$
t\frac{-\Theta_q}{-s\psi_q}
\le \frac{3/2}{8a_0}
\left(3u_0+\frac{8K_0+u_0^2}{a_0}+\frac{3u_0K_0}{a_0^2}\right)<1.
$$
Consequently (8) gives $\rho_z<dT_z$. If $\rho_z\ge0$ then $T_z>0$, contradicting (7). This proves $\rho_z<0$.

## 5. An unshifted chord for every $m\ge3/2$

Take $\psi=s^{-2}$. Now $\Theta=0$ identically and (8) immediately gives
$$
\mathcal M_z(F)<0,\qquad F(q)=(P(q)-pm)/s^2=q+p/s-pm/s^2.
$$
We show how to extract the sign of $\rho_z$ without any upper gain bound. In this section set $y=y_*$, $A=1-y$, $C=1+r$, $d_0=m-1$, $L_0=pm-P(-y)$, $R_0=P(r)-pm$. The chord gap at zero satisfies
$$
yR_0-rL_0=(r+y)(A_0-pm)>0.
$$
The corresponding weighted expression has the opposite sign, since
$$
rL_0C^2-yR_0 A^2=p[ry(C^2-A^2)+d_0(rC^2+yA^2)]>0.
$$
Thus we may set
$$
\alpha=\frac{rL_0 C^2-yR_0 A^2}{A^2C^2(yR_0-rL_0)}>0,\qquad
K=\frac{(A^{-2}+\alpha)L_0}{y}>0 .
$$
The function $G(q)=Kq-F(q)-\alpha(P(q)-pm)$ vanishes at both endpoints. At the left endpoint direct differentiation gives
$$
y A^3 G'(-y)=p[d_0(1-3y)-2y^2]+\alpha A^3[pd_0+2y^2A]>0.
$$
Indeed $d_0\ge1/2$ and $y<b\le1/4$. The first bracket is bounded below by $\tfrac12(1-3/4)-2(1/4)^2=0$. This is the reason for the simple cutoff $3/16$ in $p$.

For the interior the exact interpolation remainder is
$$
\frac{G(q)}{(q+y)(r-q)}
=\alpha(2-y+r+q)-\frac{p}{AsC}
\left[m\left(\frac1A+\frac1s+\frac1C\right)-1\right].
$$
The script clears the positive denominators and checks the two chord identities coefficient by coefficient. The square bracket is positive and decreasing because $m/A>1$ and $s=1+q$. The whole right side is strictly increasing, with left limit $G'(-y)/(r+y)>0$. Thus (6) applies and gives
$$
K\rho_z<\mathcal M_z(F)<0
$$
using $\mathcal M_z(P-pm)=0$. This establishes the same strict orientation as Section 4.

## 6. A stronger high-gain bound on this strip

Use the [threshold-seven version of #432, Part C](https://github.com/bigdog69-lab/left-to-solve-biology/blob/3feef13f7af5d9231e34fb17f9e173f180a989b2/evidence/wilhelm-heinrich-oscillator-unique-limit-cycle/bigdog69-lab-1/README.md). We use C1–C4 for pulse entry and the tail arguments of C5. The full 78-rectangle calculation with the original constants is retained as `check_pulse(False)`. Below is the strengthened calculation `check_pulse(True)`, with a different decay rate, a second diagonal loss and a gain-dependent target.

### Pulse inputs

This section uses its own time and variables. Put $\mu=b/c\in(0,1/3]$, take time $t=c\tau$ where $\tau$ was the normalized time above, and let $x=pX/c^3$, $V=Y/c$, $y=V'+\mu V$. Then $x'=(\lambda-V)x$, $y'=x-y$, $V'=y-\mu V$. Write $T$ for the period in these units. For $\lambda\ge7$, C2–C4 give $\max (\lambda-V)/\lambda>0.98$. Specifically, `check_slope` verifies the four implications through $0.82,0.91,0.96,0.98$ from the initial bound $1-2/7>0.70$ on ten closed $\mu$ intervals. The lower estimates in C3 use 20 Jensen subintervals. The exponential bounds use either the odd degree-nine lower Taylor bound at $-t/32$ followed by five downward-rounded squarings, or degree 48 for $e^t$ with the remaining tail bounded by the degree-49 term divided by $1-t/50$ for $0\le t<50$.

In fast time $\sigma=\lambda t$ let $a_*=1/\lambda$, $b_*=\mu/\lambda$, $u=x/\lambda^3$, $v=y/\lambda^2$, $w=V/\lambda$. Then
$$
\dot u=(1-w)u,\quad \dot v=u-a_*v,\quad \dot w=v-b_*w.
$$
As in C5 choose $\sigma=0$ at $u=1/100$ on the rise from $\min w<1/50$. The inequalities at entry are
$$
\frac{u}{1+a_*}\le v\le \frac{b_*}{50}+\frac{u}{0.9+a_*},\qquad
\frac{u}{(1+a_*)(1+b_*)}\le w\le \frac1{50}+\frac{u}{(0.9+a_*)(0.9+b_*)}.
$$
The lower bounds filter $\dot u\le u$ over the past. At minimum $w$ we have $v=b_*w$ and hence $u<1/100$. Until $w=0.1$ the growth rate is at least $0.9$, giving the upper bounds by variation of constants and showing $u=1/100$ comes first. In particular $w(0)<1/30$.

Set $R=\lambda/7\ge1$, $d=(5/2)\log R$, $r_*=\mu/100$. On $[-7-d,0]$, $u\le0.01 e^{0.9\sigma}$ by tracing $w$ backwards with $b_*(7+d)\le1$. The period exceeds the length of $[-7-d,12+d]$ by C5 (Wirtinger's inequality gives $T\ge2\pi/\sqrt\mu$). The enclosure below gives $w(12)>7/2$, $u(12)<10^{-5}$ and $\int_0^{12}u\,d\sigma\ge F_0>1$. In particular $\mu T\ge\lambda F_0$ by integrating the equations. The tail estimate (P3) of C5 gives
$$
10\int_{\text{outside }[-7-d,12+d],\ x>r_*} x\,dt<1/50.
$$
Here the interval endpoints are in fast time. The needed decay on the first $d$ units after 12 follows from $w\ge w(12)e^{-1/2}>2$ for $1/(2b_*)$ units, longer than $d$. Both extension intervals of length $d$ have $u\le10^{-4}$.

### Comparison and exact propagation

As in C6 use the positive exterior column in time $t$ satisfying
$$
G_1'=-\mu G_1+G_2,\quad G_2'=-G_2+G_3,\quad G_3'=xG_1-(1+\mu)G_3 .
$$
These are the minors in coordinates $(\log x,\lambda-V,y)$ with signs $+,-,-$ in order $12,13,23$. Choose
$$
\nu=49\mu/50,\quad \alpha=1/(1-\nu),\quad
\beta=\alpha/(1+\mu-\nu),\quad H=e^{\nu t}G,\quad
L_*=H_1+\alpha H_2+\beta H_3.
$$
Here $1\le\beta\le\alpha\le3/2$. Thus $L_*'=(\beta x-\mu/50)H_1\le 10x\mathbf1_{x>r_*}L_*$. This explains why the original tail estimate still suffices.

Divide $[0,1/7]^2$ into squares of side $1/84$ for $(a_*,b_*)$, using endpoints $a_-,a_+,b_-,b_+$. The 30 retained closed cells have $3b_-<a_+$. They cover $3b_*\le a_*$ since equality at an omitted corner with $3b_-=a_+$ is shared with the cell immediately below. Put $R_0=1/(7a_+)$. Take $B=3/2$ except when $3b_+<a_-$, where we take $B=1/(1-49b_+/(50a_-))$. In both cases $B\ge\alpha$.

For $Z=(H_1,H_2/\lambda,H_3/\lambda^2)$ the fast-time dynamics are dominated entrywise on nonnegative vectors by
$$
\dot Z_1=Z_2,\qquad \dot Z_2=Z_3-(2a_-/3)Z_2,\qquad
\dot Z_3=uZ_1-a_- Z_3.
$$
In fact $(1-\nu)/\lambda\ge2a_-/3$ and $(1+\mu-\nu)/\lambda\ge a_-$. Define
$$
M(Z)=Z_1+7Z_2+49Z_3,\qquad E(Z)=Z_1+B(7Z_2+49Z_3).
$$
We have $M\le L_*\le R^2 E$. When $u\le10^{-4}$, both forms have fast derivative at most one seventh of themselves by substitution.

For reproducibility the step is $h=1/500$ and the grid denominator is $588\cdot10^{14}$. Every division in a lower endpoint rounds down, and every upper endpoint rounds up, using integer floor and negated floor. From mesh bounds $u_-,u_+$ etc., whole-step upper bounds are
$$
\bar u=u_+/(1-h),\quad \bar v=v_++h\bar u,\quad \bar w=w_++h\bar v .
$$
Whole-step lower bounds are $\underline u=u_-(1-h\bar w)$, $\underline v=v_-(1-ha_+)$, $\underline w=w_-(1-hb_+)$. They follow by dropping positive or negative terms as appropriate and $1+s\le e^s\le1/(1-s)$ for $s<1$. At the next endpoint use
$$
\begin{aligned}
u&\in[u_-(1+h(1-\bar w)),\ u_+/(1-h(1-\underline w))],\\
v&\in[(v_-+h\underline u)(1-ha_+),\ v_+/(1+ha_-)+h\bar u],\\
w&\in[(w_-+h\underline v)(1-hb_+),\ w_+/(1+hb_-)+h\bar v].
\end{aligned}
$$
The last two are variation of constants. Sum $h\underline u$ for $F_0$.

For each linear step let $z$ bound $u$ throughout the step. Use $\bar u$ from zero onward. On $[-7,0]$ use the right endpoint of the increasing exponential majorant, propagated backwards by division by $1+0.9h$ with upward rounding. From upper components $(l,s,t)$ use
$$
l_*=(l+hs+h^2t)/(1-h^3z),\qquad t_*=t+hz l_*.
$$
These bound components one and three throughout the step. Dropping the diagonal losses gives a nonnegative matrix whose cube is $zI$, so the geometric series bounds the exponential entrywise for $h^3 z<1$. The new endpoint upper bounds are
$$
l_*,\qquad s/(1+2ha_-/3)+ht_*,\qquad t/(1+ha_-)+hz l_* .
$$
The last two retain the indicated losses on the initial data using variation of constants. Propagate the three axes normalized by $M=1$ from $-7$ to $12$. The maximum of the three final upper bounds on $E$ gives $C$ such that $E(Z(12))\le C M(Z(-7))$ by linearity and positivity.

On every retained rectangle the checker requires
$$
C R_0^3 < \exp\left((343 F_0/50-3)R_0-1/50\right)
$$
using the degree-40 Taylor sum at a positive argument as a lower bound. In particular, for the Perron multiplier, allowing for both extensions and the outside tails,
$$
\log\rho\le-\nu T+\log C+2\log R+2d/7+1/50
\le -(343/50) F_0 R+\log C+3\log R+1/50<-3R.
$$
The last comparison holds at $R_0$ and remains strict because $343 F_0/50-3>3\ge3/R$ for $R\ge R_0\ge1$. Finally $e^3>20$ by a rational partial sum. This proves the advertised quantitative bound on both transverse multipliers.

## 7. Closing the gain interval

Fix $b$ and suppose some cycle has $\rho\ge1$ at $m_0>1$. Section 6 excludes $m\ge7c$. On $[m_0,7c]$ Section 1 gives a largest gain with such a cycle. If $\rho>1$ there, neither transverse multiplier equals one. The local return therefore continues smoothly to slightly larger gains with $\rho>1$, a contradiction.

At $\rho=1$ use Section 2. Sections 4 and 5 show $\rho_z<0$. At slightly smaller $z$ the multiplier exceeds one, and (3) gives $m_z<0$ there. Integrating back to that smaller $z$ gives a strictly larger gain, again a contradiction. These nearby closed trajectories remain positive and nonconstant by continuity and the strict trough. Even if a return has a shorter least period, its transverse multipliers over the return are powers of the primitive ones. Thus expansion still witnesses failure.

Every cycle is now hyperbolic and attracting. Apply Smith's Theorem 1.1(c) in the original filter order. The positive orthant minus the equilibrium stable manifold is nonempty and path connected. For a fixed endpoint outside the manifold, possible endpoints of segments hitting the manifold lie in a countable union of null sets obtained by extending rays through compact smooth arcs of the manifold by bounded factors. Each is a Lipschitz image of a two-dimensional bounded set in three dimensions. Join any two endpoints through a common intermediate point outside both null sets. The disjoint open basins of the cycles cover this connected complement, so there is exactly one.

### Endpoint and replay audit

* The low-gain argument works for $1<m\le3/2$. The independent Part A bound $1<m\le1+p/(5+32p)$ is contained in it for all $0<p\le3/16$ by monotonicity. At $p=17/100$ its width is exactly $17/1044$. The threshold $m=1$ is excluded. The reference Part B wedge is also inside this range on the strip.
* At $m=3/2$ both orientation arguments apply. At $\lambda=7$ we have $m=7c\ge21/4>3/2$ and Section 6 includes equality. At $p=17/100$ and $3/16$ the overlap with #591 is closed. The proof for this region works for each fixed $b>0$, with no compactness assertion uniform down to zero.
* `check_identity`, `check_strip`, `check_wedge`, `check_boxes`, `check_slope` and the original pulse replay retain the finite checks of #432 A/B/C via [#591's checker](https://github.com/mrcoven94/left-to-solve-biology/blob/155e23e0ad075d383112566eadd085787efe4ae6/evidence/wilhelm-heinrich-oscillator-unique-limit-cycle/mrcoven94-3/run.py). A and B are redundant cross-checks. Only the Part C input and the strengthened pulse argument are needed above.
* An offline run with only run.py mounted read-only in `lts-biology-run:ba0c7bb96b07`, one CPU, 2 GiB, no swap and Python 3.12.16 returned the stated interval in 15.792 seconds. A separate replay measured 13,184 KiB peak child RSS. Both `-O` and `-OO` exited with status 1. No solver output, floating-point coefficient or external data file enters the check.

### Credit

The model is due to Wilhelm and Heinrich (1995). [H. L. Smith (2011 preprint, published 2012)](https://arxiv.org/abs/1109.5204) supplies the global dynamics. [#458](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/458), [#487](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/487) and [#591](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/591) developed the section and projective approach used here. The analytic foundations and the original endpoint checker are due to bigdog69-lab in [#432](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432), with antecedents including [#508, rahmanyoonus-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/508), RossRichardson's rate-exchange observations and [ipitchford's large-gain manuscript](https://github.com/ipitchford/wilhelm-heinrich-large-gain).
