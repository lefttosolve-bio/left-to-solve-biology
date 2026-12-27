# Global stability in the reduced prion model for $p+\gamma\ge1$ or $\delta\ge\mu$

**bdolan02 · 12 December 2026 · Updated 15 December 2026 · Research note for human review**

**[Erratum of 15 December 2026](https://github.com/bdolan02/reduced-prion-stability/blob/c3c308d67522b100a7acfa29acf9af5ebb3504d0/ERRATUM-2026-12-15.md).** The written trapping estimate must also subtract $0.0009|Yq|$. The original calculation includes this term. The erratum clarifies the order of the boundary and maximum tests, the use of $e$ in Section 6.1 and the resolution of the upper fold on the example line with $p=0$. The conclusions and original verification hashes are unchanged.

For the [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability), consider only the autonomous limit of the moment equations in [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7). The result below is partial. The sign and derivative identities in Sections 2 and 3 have companion Lean proofs for the normalized equations. Section 6 adds a filter argument for the remaining exponents when $\delta\ge\mu$. Its algebraic identity and two supporting inequalities have companion Lean proofs. Section 7 extends the filter argument to a rate interval below one. Sections 4 and 7 and the arguments about trajectories are written proofs.

Section 9 summarizes the companion stability results and identifies the first loss of global attraction along a line through Taprooted’s periodic example.

## 1. Statement and normalization

Let $\lambda,\delta,\mu,\tau,\gamma>0$, $h=\omega M_p\ge0$, $p\ge0$, $R_0=\lambda\tau/(\delta\mu)>1$ and $f(I)=\tau/(1+hI)$. Consider

$$
\begin{aligned}
\dot V&=\lambda-\delta V-f(I)VW^{1/\gamma}Q,\\
\dot W&=\gamma W(f(I)V-\mu W),\\
\dot Q&=\mu Q(W-1),\qquad I=W^{p/\gamma}Q .
\end{aligned}
$$

The positive equilibrium is $(V_*,1,Q_*)$, where

$$
V_*=\frac{\mu+\lambda h}{\tau+\delta h},\qquad
Q_*=\frac{R_0-1}{\tau/\delta+h}.
$$

Indeed the three equilibrium conditions give $W=1$, $\tau V_*=\mu(1+hQ_*)$ and $\lambda=\delta V_*+\mu Q_*$. These determine the displayed point uniquely.

**Theorem.** Put $a=\delta/\mu$ and $b=Q_*/V_*$. Every positive initial condition gives a positive forward solution converging to the endemic equilibrium, which is Lyapunov stable, in each of the following regions.

1. $p\ge1$, for every $\gamma>0$.
2. $0\le p<1$ and $\gamma\ge1-p$.
3. $0\le p<1$ and $\theta=1-p-\gamma>0$, provided $\theta\le a+b$ and the following condition holds. Write $v=(\theta-p)/\gamma$ and $s=(1-p)/\gamma$. If $v>1$, require $s\ge\max\{v(v+1)/2,2v-1/v\}$. For $v\le1$ there is no further restriction.
4. $a\ge1$ for all $p\ge0$ and $\gamma>0$.
5. $0<a<1$, $0\le p<1$, $0<\gamma\le1$ under condition (A) of Section 7.

Combining the five cases, for $0<\gamma\le1$ and all $p\ge0$ it suffices that $a\ge2/(2+\gamma^3)$, or that $a\ge23/25$ and $\gamma\ge1/4$.

Zero saturation ($h=0$) is covered for every $p,\gamma$ in the problem. The first two regions impose no comparison between $\delta$ and $\mu$. In region 3 the second inequality holds automatically when $p\ge1/2$.

Use time $\mu$ times the original time and write

$$
\begin{gathered}
x=V/V_*,\quad y=W^{1/\gamma}Q/Q_*,\quad z=Q/Q_*,\quad
w=(y/z)^\gamma=W,\quad r=y^p z^{1-p},\\
\alpha=(1+hQ_*)^{-1},\quad\beta=1-\alpha,\quad
D=\alpha+\beta r,\qquad P=x/D .
\end{gathered}
$$

The logarithmic derivative of $W^{1/\gamma}Q$ in original time is $f(I)V-\mu$. Since $I=Q_*r$, the normalized equations are

$$
x'=a(1-x)+b(1-yP),\qquad
(\log y)'=P-1,\qquad
(\log z)'=w-1. \tag{1}
$$

Conversely, $V=V_*x$, $Q=Q_*z$, and $(\log w)'=\gamma(P-w)$ recover the original equations. This is a smooth bijection with smooth inverse on the positive orthant.

Write $L(q)=q-1-\log q$. It is nonnegative, vanishes only at 1 and diverges as $q$ tends to zero or infinity. Sections 2–4 take $\beta>0$.

## 2. Above one, a relative entropy centered at a moving value

Suppose $p>1$. Define

$$
C=\frac{1+(p-1)w}{p},\quad
g(v)=\log\left(\frac{1+(p-1)v^{\gamma/p}}p\right),\quad
J(t)=\int_1^t g(v)\,dv,\quad I_1(t)=t g(t)-J(t).
$$

The key observation is that $r'=pr(P-C)$, and $w=(r/z)^{\gamma/p}$ gives $g(r/z)=\log C$. Thus a primitive with this derivative can cancel the term containing $r'\log P$ up to a signed remainder. Since $g$ increases strictly and $g(1)=0$, one has $0\le J(t)\le(t-1)g(t)$ for both orders of the endpoints. For $t>1$, $I_1(t)\ge g(t)>0$. For $0<t<1$, $I_1(t)\le tg(t)<0$.

Take

$$
\mathcal E=D L(P)+bL(y)+\frac{a\beta}{p}\big[L(r)+(p-1)L(z)\big]+\beta zJ(r/z).
$$

This function is positive off $(1,1,1)$, where it is zero. Its sublevels first bound $y,z$ above and away from zero, hence also $D$, then $P$ and $x$. They are compact inside the orthant.

Differentiating $DL(x/D)$ gives $(1-1/P)x'-D'\log P$. Substitute $D'=\beta r'$ and $x'=a+b-(aD+by)P$ to obtain

$$
\begin{aligned}
(DL(P))'={}&-(a+b)(P-1)^2/P\\
&-[a\beta(r-1)+b(y-1)](P-1)-\beta r'\log P,\\
\left(bL(y)+\frac{a\beta}p[L(r)+(p-1)L(z)]\right)'={}&
[a\beta(r-1)+b(y-1)](P-1)\\
&-\frac{a\beta(p-1)}p(r-z)(w-1),\\
(\beta zJ(r/z))'={}&\beta r'\log C-\beta z(w-1)I_1(r/z).
\end{aligned}
$$

Adding gives four nonpositive terms,

$$
\begin{aligned}
\mathcal E'={}&-(a+b)(P-1)^2/P-\beta pr(P-C)(\log P-\log C)\\
&-\frac{a\beta(p-1)}p(r-z)(w-1)-\beta z(w-1)I_1(r/z).
\end{aligned} \tag{2}
$$

For the last two signs, $w-1$ has the sign of $r/z-1$. Equality holds precisely when $P=1$ and $r=z$. This is a curve. A trajectory remaining on it has constant $y=z$ and $x=D$. Then $0=x'=-(a\beta+b)(y-1)$, leaving only the equilibrium invariant. Section 5 finishes the argument.

## 3. Below one with $\gamma\ge1-p$

Set $s=(1-p)/\gamma\in(0,1]$, $t=p/\gamma\ge0$, $k=s+t=1/\gamma$. Thus $r=zw^t$ and $y=rw^s$. For real $u$ let

$$
B_u(w)=\int_0^{\log w}e^{uv}\,dv
=\begin{cases}(w^u-1)/u & u\ne0,\\ \log w & u=0.\end{cases}
$$

For fixed $w>0$ this increases weakly with $u$, including for $w<1$ by reversal of the integration limits. Write $B=B_t(w)$. Define

$$
\mathcal V=L(x)/b+\alpha L(y)+\beta\big[sL(z)+kz(B_k(w)-B_t(w))\big].
$$

Each term is nonnegative. The first three entropy terms give compact sublevels and the unique minimum at the equilibrium. Using $kB_k(w)=w^k-1$ and $\partial_{\log w}B=w^t$ gives

$$
\partial_{\log y}\mathcal V=y-D,\qquad
\partial_{\log z}\mathcal V=\beta s(z-1-zB).
$$

The mixed terms cancel by the identity

$$
(1-1/x)(1-xy/D)+(y-D)(x/D-1)
=-(x-1)^2/x-(D-1)(y/D-1).
$$

Consequently

$$
\mathcal V'=-(1+a/b)(x-1)^2/x-\beta E,\qquad
E=(r-1)(y/D-1)+s(zB-z+1)(w-1).
$$

Use $r(r-1)/D=(r-1)+\alpha(r-1)^2/D$ to write

$$
E=\frac{\alpha w^s(r-1)^2}{D}+1+s(w-1)-w^s+
sz\big[w^t B_s(w)+(B-1)(w-1)\big]. \tag{3}
$$

The middle remainder follows from concavity of $w^s$ at 1. The last bracket equals

$$
(w\log w-w+1)+w(B-\log w)+(w^t\log w-B)+w^t(B_s(w)-\log w).
$$

All four terms are nonnegative since $\log w\le B_u(w)\le w^u\log w$ for $u\ge0$, by the defining integral. The first is positive for $w\ne1$. At $w=1$ equality in (3) requires $r=1$. Hence $\mathcal V'<0$ off the equilibrium. The logarithmic case $p=0$ is included.

## 4. An extension below the line $p+\gamma=1$

Here $\theta=1-p-\gamma>0$. Keep $s=(1-p)/\gamma>1$ and $t=p/\gamma$. Put $\ell=\theta/\gamma=s-1$, $u=t-\ell$ and $v=-u$. Thus $s+u=1+t$ and $y^\theta=z^\theta w^\ell$. Introduce

$$
H(d)=\int_1^d q^{-\theta}(q-1)\,\frac{dq}{q}.
$$

The weight is chosen to move the tangent point of the power inequality in (3) from 1 to $w$. Consider

$$
\mathcal U=y^{-\theta}L(x)/b+\alpha H(y)+\beta s H(z)+
\beta\int_z^y q^{-\theta}(q-q^p z^{1-p})\,\frac{dq}{q}.
$$

The last integral is nonnegative since its integrand has the sign of $q-z$. The function $H$ is nonnegative with unique zero at 1 and diverges at both ends because $0<\theta<1$. Sublevels first bound $y,z$ above and away from zero, then $x$. The unique zero of $\mathcal U$ is the equilibrium.

The moving lower endpoint contributes zero. Using $\int_z^y q^{p-\theta}dq/q=z^{p-\theta}B_u(w)/\gamma$ gives

$$
\partial_{\log y}\mathcal U=y^{-\theta}(y-D-\theta L(x)/b),\quad
\partial_{\log z}\mathcal U=\beta s z^{-\theta}(z-1-zB_u(w)).
$$

Substitution into (1), using the same cancellation as in Section 3, gives

$$
\begin{aligned}
y^\theta\mathcal U'&=-\frac{(a+b-\theta+\theta P)L(x)+(a+b)L(1/x)}b-\beta E_\theta,\\
E_\theta&=(r-1)(y/D-1)+s w^\ell(zB_u(w)-z+1)(w-1)\\
&=\frac{\alpha w^s(r-1)^2}{D}
  +1-w^s+s w^{s-1}(w-1)+z w^\ell Q(w),\\
Q(w)&=w^u(w^s-1)-s(w-1)+sB_u(w)(w-1).
\end{aligned} \tag{4}
$$

Since $a+b\ge\theta$ and $P>0$, the first line's entropy cost is positive unless $x=1$. Strict convexity gives $1-w^s+s w^{s-1}(w-1)>0$ for $w\ne1$ by comparing the tangent at $w$ with the value at 1.

**Sign of $Q$.** For $u\ge0$ we have $w^u(w^s-1)\ge w^s-1\ge s(w-1)$ and $B_u(w)(w-1)\ge0$. This includes the logarithmic case $u=0$.

For $u=-v<0$, let $T_j(w)=w^j-1-j(w-1)$. If $0<v\le1$, expansion gives

$$
Q(w)=T_{1+t}(w)+(s/v-1)(1-w^{-v})(w-1)-T_{1-v}(w)\ge0
$$

by convexity, $s>v$ and concavity, respectively.

Now suppose $v>1$. For $0<w\le1$, $Q(1)=Q'(1)=0$ and

$$
w^{v+2}Q''(w)=t(t+1)w^s-s(v-1)w+(s-v)(v+1)
\ge 2s-v(v+1)\ge0 .
$$

Thus $Q(w)\ge0$ on that side. For $w\ge1$, put $F(w)=w^v Q(w)$. Direct differentiation gives

$$
\frac{F'(w)}{s w^{v-1}}
=w^{s-v}-1-(v-1/v)(w-1)+\frac{1-w^{1-v}}{v}.
$$

Use $s-v=1+t\ge1$ and $s-v\ge v-1/v$ to see that this is nonnegative. Hence $F(w)\ge F(1)=0$. This proves the sign on both sides and completes the proof of strict decrease in (4).

For example, $p=1/4,\ \gamma=1/8$ gives $s=6$, $v=3$, $\theta=5/8$. The argument works for $a+b\ge5/8$. At $p=0$ it works when $\gamma\ge(3-\sqrt5)/2$ and $a+b\ge1-\gamma$ in this section.

## 5. Continuation, stability and the planar boundary cases

In Sections 2–4 the vector field is smooth on the positive orthant. The initial compact sublevel traps each local solution, so it extends forward for all time. The energy tends to a limit. If a sequence of states at times tending to infinity converges to a point, the forward orbit of that point stays on the limiting energy level by flow continuity. In Section 2 the only such orbit is the equilibrium by the invariant-set calculation. In Sections 3 and 4 strict decrease gives the same conclusion. Compactness now implies convergence. On any sufficiently small sphere about the equilibrium the energy has a positive minimum. Starting sufficiently close to the equilibrium puts the energy below this minimum and prevents exit, proving Lyapunov stability.

If $\beta=0$ or $p=1$, then $D=1+\beta(y-1)$. Directly from (1),

$$
\frac{d}{dt}\left(L(x)/b+\alpha L(y)\right)
=-(1+a/b)(x-1)^2/x-\alpha\beta(y-1)^2/D .
$$

The planar function has compact positive-domain sublevels. If $x$ stays at 1, then $x'=0$ forces $y=D$, hence $y=1$ since $\alpha>0$. Thus the same argument proves convergence and stability for $x,y$. The remaining equation $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ expresses $z^\gamma$ as an exponentially weighted average of its initial value and $y^\gamma$. It stays positive, converges to 1, and stays near 1 when both inputs stay near 1. The inverse change of variables and the constant time rescaling preserve both conclusions.

## 6. All exponents when $\delta\ge\mu$

Sections 2–5 already handle $p+\gamma\ge1$, zero saturation, and the part below the line with $p\ge1/2$ when $a\ge1$. Indeed in this last case $a+b>1>\theta$ and $v\le0$. It remains to treat positive saturation and

$$
a\ge1,\qquad 0\le p\le\tfrac12,\qquad 0<\gamma\le1-p .
$$

The main idea is to track the exponential average of $y$ as a second filter alongside $z^\gamma$. Dividing its contribution to the energy by $D$ cancels the term coupling this average to the current $y$. Differentiating the denominator costs one extra term. The bound at a maximum of $y$ controls it even for strong saturation.

### 6.1. Limit set and the linear filter

Use the notation

$$
r=y^p z^{1-p},\quad D=\alpha+\beta r,\quad P=x/D,\quad Y=y^\gamma,\quad Z=z^\gamma,\quad W=Y/Z.
$$

The equations are

$$
x'=a(1-x)+b(1-yP),\quad (\log y)'=P-1,\quad (\log z)'=W-1.
$$

Every positive forward orbit has compact closure inside the orthant. The identity $(x+by)'=a+b-ax-by$ bounds $x,y$ above. The filter for $z^\gamma$ then bounds $z$ above. With a common upper bound $B_0$, the inequalities $x'\ge a+b-(a+bB_0/\alpha)x$, $y'\ge-y$ and $z'\ge-z$ ensure continuation and bound $x$ away from zero.

Choose $0<e<\min(\alpha,1/2)$. During each excursion with $y\le e$, comparison with $x'\ge a+b-(a+be/\alpha)x$ forces $x>1$ after a uniform time if the excursion lasts that long. While $z\ge2e$ on the excursion, $(\log z)'\le2^{-\gamma}-1<0$, so $z$ reaches $2e$ from above in bounded time and cannot cross back up. Thus after a fixed time $T$, one has $r\le2e<1$ and $y'>0$ until exit. Before time $T$ use $y'\ge-y$ from the entrance to each excursion. This gives $y\ge\min(e,y(0))\exp(-T)$. The filter then bounds $z$ away from zero.

Write $K$ for the compact omega-limit set of a given solution. Each point of $K$ lies on a complete trajectory contained in $K$, obtained by taking limits of time translates on compact time intervals and using uniqueness.

Let $d=b/a$, $k=b(1-1/a)=(a-1)d$, $\eta=(a-1)/a$. Here $f$ denotes a filtered coordinate, distinct from the incidence function in Section 1. The bounded solution of the sum equation $(x+by)'=a+b-ax-by$ gives

$$
x-1=-b(y-1)+k(f-1),\qquad
f(t)=\int_0^\infty a e^{-au}y(t-u)\,du,\qquad f'=a(y-f).
$$

For $a>1$, $f$ is a continuous function of the state by this identity. For $a=1$ it drops out of the energy and derivative. Thus

$$
D(\log y)'=-d(y-1)-k(y-f)-\beta(r-1). \tag{5}
$$

At a maximum $M$ of $y$ on $K$, $f\le M$ and the left side of (5) vanishes. Consequently $d(M-1)\le\beta$ and

$$
d(f-1)\le\beta \qquad\text{throughout }K. \tag{6}
$$

### 6.2. The dissipation identity

Set $G(q)=q^\gamma-1$, $H(q)=\int_1^q G(v)\,dv$, $r_1=z^{1-p}$, $D_1=\alpha+\beta r_1$. Use

$$
U=\int_1^y G(q)\frac{dq}{q}
+\frac{k}{aD}H(f)
+\beta\int_1^z \frac{q^{1-p}-1}{\alpha+\beta q^{1-p}}q^{\gamma-1}\,dq .
$$

Every term is nonnegative. On $K$ their simultaneous vanishing means $y=z=1$, also $f=1$ if $k>0$, and hence $x=1$ by the sum identity. Define

$$
A=G(y)(y-1),\quad B=(G(y)-G(f))(y-f),\quad
R=\frac{(r-r_1)G(y)}{D_1}
+\frac{D}{D_1}(r_1-1)(Z-1).
$$

All three are nonnegative. Using (5), the filter equation and $(r-1)-(D/D_1)(r_1-1)=(r-r_1)/D_1$, we obtain

$$
-\frac{D}d U'= A+(a-1)B+\frac{\beta}{d}R-\eta C H(f),
\quad C=-D'/D=\sigma[p(1-P)+(1-p)(1-W)],
\quad \sigma=\beta r/D . \tag{7}
$$

In particular $C<1$. If $a=1$ or $C\le0$, the desired sign follows immediately. Otherwise take $a>1$, $0<C<1$. The following inequality controls the cross terms.

$$
A+(a-1)B\ge\eta\left(A+B+2\sqrt{AB}\right),
\tag{8}
$$

because the difference is $(\sqrt A-(a-1)\sqrt B)^2/a$.

### 6.3. Bounding the only adverse term

**Cases outside $f>y>1$.** If $f$ lies between $1$ and $y$, then $H(f)\le A$. If 1 lies between $f$ and $y$, then $H(f)\le(f-1)G(f)\le B$. If $f<y<1$, then

$$
H(f)\le A+B+|G(y)|(y-f)\le A+B+\sqrt{AB}.
$$

The last inequality follows from $(G(y)-G(f))/(y-f)\ge |G(y)|/(1-y)$ by concavity. These bounds suffice by (8).

**Suppose $f>y>1$.** Set $\Delta=f-y>0$. By monotonicity,

$$
H(f)\le A+B+G(y)\Delta . \tag{9}
$$

*If $f\le16$*, then $G(f)-G(y)\ge \gamma\Delta/16$ and $G(y)\le\gamma(y-1)$. Therefore $p G(y)\Delta\le2\sqrt{AB}$ for $p\le1/2$. The factor multiplying the cross term in (9) satisfies

$$
C\le p\sigma+(1-W)_+ .
$$

The part associated to $p\sigma$ fits within (8). To handle the other part, whenever $W<1$ we have $z>y>1$, $D\ge D_1$, $r_1\ge Z$ by $\gamma\le1-p$, $Z-1\ge G(y)$ and $r_1-1\ge Z-1\ge1-W$. Thus, using $\Delta\le\beta/d$ by (6),

$$
\frac{\beta}{d}\frac{D}{D_1}(r_1-1)(Z-1)
\ge (1-W)_+ G(y)\Delta . \tag{10}
$$

This inequality holds trivially for $W\ge1$.

*If $y\ge4$*, then $1-y^{-p}\ge1-4^{-p}\ge p$ on $0\le p\le1/2$, by concavity and the two endpoints. Thus $(r-r_1)/D_1\ge p r/D_1\ge p\sigma$. The first term of $(\beta/d)R$ therefore covers $p\sigma G(y)\Delta$, and the other term covers $(1-W)_+G(y)\Delta$ by (10). Use (8) for $A+B$.

*The remaining case is $1<y<4$, $f>16$.* Here $f>y^2$, so $G(f)\ge2G(y)$ and $B\ge G(y)\Delta$. Since $p\le1/2$,

$$
2C-1\le(1-W)_+.
$$

Indeed if $W\ge1$ then $C\le p\le1/2$, while if $W<1$ then $C\le1-(1-p)W\le1-W/2$. Consequently

$$
C\big(B+G(y)\Delta\big)
\le B+(1-W)_+G(y)\Delta.
$$

Use (10) and (8) again.

### 6.4. Convergence and stability

The estimates imply $U'\le0$ on $K$. To see strictness, when $0<C<1$ and $a>1$ all cases retain the positive margin $\eta(1-C)A$ if $A>0$, since $CA$ was bounded by $A$. If $y=1$, the first cases give $H(f)\le B$ and $a-1>\eta C$. Thus equality forces $y=1$, $f=1$ when $k>0$, and $R=0$, so $z=1$. The cases $C\le0$ or $a=1$ also require these equalities, with no restriction on $f$ at $a=1$. The sum identity then forces $x=1$.

At a point maximizing $U$ on $K$, the derivative of $U$ along a complete trajectory in $K$ is zero. This point is therefore the equilibrium. The maximum is zero, so $K$ is the singleton equilibrium. Compactness gives convergence. For local stability, the characteristic polynomial at equilibrium in coordinates $x+by,y,z$ is

$$
(X+a)[(X+b+p\beta)(X+\gamma)+\gamma\beta(1-p)]-(a-1)b(X+\gamma).
$$

Its three coefficients below the leading term are

$$
c_1=a+b+\gamma+p\beta,\qquad c_2=(a+b)\gamma+ap\beta+b+\beta\gamma,\qquad c_3=\gamma(a\beta+b).
$$

All are positive. The products $a\cdot\beta\gamma$ and $\gamma\cdot b$ in $c_1c_2$ already sum to $c_3$ with positive terms remaining. The cubic Hurwitz criterion gives local exponential stability. This completes the proof.

## 7. A rate interval below one

Now the filter coefficient in (5) changes sign. We compensate by allowing different weights above and below the filter's equilibrium value. Take $0<a<1$, $0<\gamma\le1$, $0\le p<1$, $b>0$, $0<\alpha,\beta<1$, $\alpha+\beta=1$. Define

$$
\kappa=\frac{a}{1-a},\qquad \eta=1-\frac{1}{a(1+\gamma)}.
$$

A sufficient condition for global asymptotic stability is $\eta>0$ and existence of $c\ge1$ with

$$
\kappa>\max\left\{\frac{1}{4\gamma\eta},\,c,\,\frac{c}{4\eta},\,
\frac{(1+1/(c\eta))^{1/\gamma}-1}{4}\right\}. \tag{A}
$$

Use $D=\alpha+\beta r$, $r=y^p z^{1-p}$, $P=x/D$, $w=(y/z)^\gamma$. Along a complete orbit on the compact limit set, put $Y=y-1$, $f=\int_0^\infty ae^{-at}y(\cdot-t)\,dt$, $F=f-1$ and $\ell=b/\kappa$. The sum equation gives $x-1=-bY-\ell F$ and $f'=a(Y-F)$. In particular $f>0$ is a continuous state function on the limit set.

Let $G(t)=t^\gamma-1$, $H(t)=\int_1^t G(q)\,dq$, and $m(f)=1$ for $f\le1$, $m(f)=c$ for $f>1$. The product $m(f)H(f)$ is $C^1$ with derivative $m(f)G(f)$, including at 1. Use

$$
U=\int_1^y G(q)\frac{dq}{q}
+\frac{\ell}{aD}m(f)H(f)
+\beta\int_1^z\frac{q^{1-p}-1}{\alpha+\beta q^{1-p}}q^{\gamma-1}dq .
$$

Set $r_1=z^{1-p}$, $D_1=\alpha+\beta r_1$, $A=Y G(y)$, $B=F G(f)$ and

$$
R=\frac{(r-r_1)G(y)}{D_1}
 +\frac D{D_1}(r_1-1)G(z)\ge0,\quad
C=-D'/D=\frac{\beta r}D [p(1-P)+(1-p)(1-w)]<1 .
$$

Since $z^{\gamma-1}z'=G(y)-G(z)$ and $(r-1)-(D/D_1)(r_1-1)=(r-r_1)/D_1$, differentiation gives

$$
-\frac D\ell U'=\kappa A + F G(y)-mY G(f)+mB-\frac{m}{a}C H(f)+\frac{\beta}{\ell}R .
$$

Concavity gives $B-(1+\gamma)H(f)=1+\gamma(f-1)-f^\gamma\ge0$. Thus it suffices to prove positivity of

$$
Q=\kappa A+m\eta B+F G(y)-mY G(f)
$$

unless $y=f=1$. If either variable equals 1, this follows immediately from $\kappa,\eta>0$.

* For $y,f<1$, the only adverse term is $-Y G(f)$. On $(0,1)$ the ratio $G(t)/(t-1)$ lies between $\gamma$ and 1. Thus $|Y G(f)|\le\sqrt{AB/\gamma}$, covered strictly by the first bound in (A).
* For $y>1>f$, the last two terms together are nonnegative since $G(y)/Y\le\gamma\le G(f)/F$.
* For $y,f>1$ and $F\le Y$, one has $Y G(f)\le A$. For $F>Y$, write $t=F/Y>1$. If $\eta F\ge Y$ the two terms containing $G(f)$ sum to a nonnegative quantity. Otherwise $G(f)\le tG(y)$ by concavity, hence $(Y-\eta F)G(f)\le t(1-\eta t)A\le A/(4\eta)$. The second and third bounds of (A) suffice in these cases.
* For $y<1<f$, the only adverse term is $F G(y)$. If $G(f)\ge1/(c\eta)$, then $c\eta B\ge F> F|G(y)|$. Otherwise let $M=(1+1/(c\eta))^{1/\gamma}$. Then $f<M$ and concavity gives $G(f)/F\ge G(M)/(M-1)=1/[c\eta(M-1)]$. Since $|G(y)|\le|Y|$,

$$
 F |G(y)|\le\sqrt{c\eta(M-1) A B}.
$$

The last bound in (A) gives strict positivity by the arithmetic-geometric mean inequality.

We conclude $U'<0$ unless $y=f=1$ and $R=0$. The second term of $R$ forces $z=1$ since $p<1$, and then the sum equation gives $x=1$. The energy is nonnegative with unique zero at equilibrium on the limit set. The derivative at a maximum on that set must vanish along a complete trajectory, forcing the set to be the singleton equilibrium. The positive orbit bounds and local stability calculation in Section 6 apply unchanged for every $a>0$.

For instance at $a=23/25$, $\gamma=1/4$, $c=5$ we have $\kappa=23/2$ and $\eta=3/23$. The four bounds are $23/3$, $5$, $115/12$, and $((38/15)^4-1)/4<23/2$. No bound on $b,\alpha$ beyond positivity and $0<\alpha<1$ enters here.

The same $c=5$ works for $23/25\le a<1$ and $1/4\le\gamma\le1$. Indeed $\kappa,\eta$ do not decrease as either parameter increases. The base and the exponent of the power in (A) do not increase, and the base exceeds one. The region therefore includes every $p\ge0$ at these rates and exponents by Sections 2 and 5.

There is also a simple formula for every $0<\gamma\le1$. If $2/(2+\gamma^3)<a<1$, then $\kappa>2/\gamma^3$ and

$$
\eta=\frac{\gamma-1/\kappa}{1+\gamma}\ge\gamma/4 .
$$

Choose $c=2/\gamma^2$. The first three bounds in (A) are at most $2/\gamma^3$. For the last one,

$$
(1+1/(c\eta))^{1/\gamma}\le(1+2\gamma)^{1/\gamma}\le\exp(2)<9,
$$

which suffices. At $a=2/(2+\gamma^3)$ and $\gamma<1$ we still have $\eta>\gamma/4$ and $c<2/\gamma^3$, so all four inequalities are strict. At $\gamma=1$, $a=2/3$ take $c=1$. Then $\kappa=2$, $\eta=1/4$ and the four bounds equal 1. In particular there is a whole interval below $a=1$ at each fixed exponent, uniformly in $b$ and $\alpha$.

## 8. Scope and relation to other work

The sufficient conditions in Sections 1–7 leave part of $0<a<1,\ 0\le p<1,\ 0<\gamma<1-p$ undecided. Failure of a sufficient inequality supplies no evidence of a periodic orbit. These statements concern the autonomous ordinary differential equations. They imply no experimental observation, clinical conclusion or stability result for the full growth-fragmentation equation.

- [Gabriel, 2015, Proposition 12](https://doi.org/10.3934/mbe.2015.12.789) establishes the cooperative case $p\ge1,\ \delta\ge\mu$ and supplies the moment coordinates.
- [Sy-Zhang's note](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221/files) includes the planar boundary cases, equal rates, $p\ge1$ with $\delta>\mu/2$, and a restricted range below one. Section 2 includes positive saturation with $p>1$ and $0<\delta\le\mu/2$ for every $\gamma>0$. Section 6 reaches all $0\le p<1/2$ at $\delta\ge\mu$, including small $\gamma$ and positive saturation.
- [Taprooted's public desk notes 1803, 1852, 1920 and 1935](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) describe a conditional result on the line, a band reaching both sides, a conditional $p=0$ result and an extension to a restricted open set above the line. Section 3 covers the entire upper side including the line without those extra inequalities. The rate intervals in Sections 6 and 7 include arbitrarily strong positive saturation. The exact overlap below the line depends on the auxiliary conditions in the desk notes.
- The proposed statements [PR 32](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32/files) and [PR 78](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/78/files) differ in their solution domains and conclusions. This note treats positive forward solutions, including continuation and Lyapunov stability. It makes no claim of priority or formal settlement.

The contributor used OpenAI Codex (GPT-6) with parallel mathematical analysis and separate internal checks. The [companion repository](https://github.com/bdolan02/reduced-prion-stability) contains the Lean files and reproducible calculations. In Section 2 the Lean variable named $V$ denotes $C$, and its $k$ is $\gamma/p$. In Section 3 the Lean parameters are $s,t$ as defined there. The reciprocal energy calculation is in the Lean namespace $\mathrm{Reciprocal}$. Each formal derivative theorem assumes the normalized rates, including the derivative of the auxiliary coordinate. The full sign argument in Section 6, the change of variables, compactness and convergence are written arguments. Independent external review is welcome.

## 9. Companion results by bdolan02

**15 December 2026.** The [companion proofs and calculations](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/README.md) extend the sufficient conditions in Sections 1–7. They also study where global attraction fails in the same autonomous system. The statements below use Section 1's normalization and $R_0>1$.

### 9.1. Varying one exponent through the periodic example

[Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386#issuecomment-7657971705) found a positive periodic solution at $\gamma=1/640$ and supplied the [contracting charts and Lean proof](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). That example refutes universal attraction. We fixed the other parameters at

$$
 \lambda=\mu=M_p=1,\qquad \delta=1/16384,\qquad
 \tau=1/8192,\qquad \omega=512,\qquad p=0 .
$$

Thus $R_0=2$, $a/b=513$, $b=1/8404992$ and $\beta=256/513$. The equilibrium stays locally asymptotically stable for every $\gamma>0$. Varying only $\gamma$ gives the following results.

[Our strengthened energy estimate](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/ENERGY.md) gives global attraction through $64b=1/131328$. We also [validate a fold](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/PROOF.md) at $\gamma_f\approx0.0008287658914376085$. For **every** $\gamma_f<\gamma\le1/640$, an attracting periodic orbit and a saddle periodic orbit coexist with the locally stable equilibrium. These [two branches](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/CONTINUATION.md) meet at the fold. In particular, their least periods at $\gamma=1/800$ are approximately $1762.157$ and $1509.153$ in the same order.

**14 December 2026 · The first failure equals the fold.** On the line $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, $p=0$ through Taprooted’s example, [we identify the exact threshold](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/THEOREM.md)
$$
 \gamma_\ast=\gamma_f,\qquad
 0.000828765891437608503154<\gamma_f<0.000828765891437608503155 .
$$
The equilibrium attracts every positive solution for all $0<\gamma<\gamma_f$. A [closed interval proof](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/upper-strip/EXTENSION.md) reaches $13/16000$. On the rest of the gap a minimum over crossings of a section rules out every compact invariant obstruction. At equality the fold cycle is the only nonempty compact invariant set in the positive octant disjoint from the equilibrium. Every positive solution approaches the equilibrium or that cycle.

We prove [exactly two cycles](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/TWO_CYCLES.md) for $\gamma_f<\gamma\le0.00082882080078125$, with the stable set of the saddle cycle forming the [common basin boundary](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/BASINS.md). At and just above the fold this [boundary is a smooth cylinder](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/GEOMETRY.md). We give a [sharp entrance-time estimate below the fold](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/PROFILE.md), [persistence on nearby lines](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/NEARBY.md) without an explicit radius and [four threshold derivatives](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/SENSITIVITY.md). Separately, at $\gamma=1/640$ and varying $p$, [two periodic branches](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/incidence/README.md) persist for $0\le p<p_c$ and meet at $p_c\approx0.00706475660828$. This last result does not classify all orbits or establish global attraction beyond $p_c$.

The [reproduction guide](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/fold-threshold/VERIFICATION.md) includes two complete computational routes. These written, computer-assisted results by bdolan02 with OpenAI Codex (GPT-6) and separate AI reviews concern the autonomous limiting equations of Gabriel. Taprooted supplied the earlier counterexample and scaled coordinates. No new Lean proof, human peer review or leaderboard credit is claimed.

**Earlier bounds.** The energy and continuation arguments alone gave
$$
 1/131328<\gamma_\ast\le\gamma_f<0.000828765891437608503155.
$$
Those arguments alone did not exclude an earlier obstruction elsewhere in phase space.

**Global attraction below the fold.** On this same line in Gabriel’s reduced autonomous ODE, we [prove global asymptotic stability](https://github.com/bdolan02/reduced-prion-stability/blob/14c5aff05a879f8a7cc71f07941fd6a4f9abfc99/first-loss/ATTRACTION.md) throughout $3/4000\le\gamma\le1/1250$, including $\gamma=1/1280$. A [local attracting region](https://github.com/bdolan02/reduced-prion-stability/blob/14c5aff05a879f8a7cc71f07941fd6a4f9abfc99/first-loss/TRAP.md) forces any nontrivial minimal set away from equilibrium to make a large excursion. At a maximum on such a set, the entire past must respect the same bound. An energy comparison and [validated integration](https://github.com/bdolan02/reduced-prion-stability/blob/14c5aff05a879f8a7cc71f07941fd6a4f9abfc99/first-loss/VERIFICATION.md) exclude all candidates, including nonperiodic ones.

**Extension to smaller exponents.** On the same line through Taprooted’s example in Gabriel's limiting ODE, our [lower interval proof](https://github.com/bdolan02/reduced-prion-stability/blob/b13e79c55b41aed0d1b97a22d8dbe3f28a31cbe5/lower-band/LOWER.md) gives global asymptotic stability for $1/2500\le\gamma\le3/4000$. In the coordinates of that proof, let $M$ be the maximum of $x$ on the candidate minimal set. For $M\le3$, a visit to $y<-18$ forces an earlier crossing of $y=-18$ satisfying the energy test. The [validated cover](https://github.com/bdolan02/reduced-prion-stability/blob/b13e79c55b41aed0d1b97a22d8dbe3f28a31cbe5/lower-band/VERIFICATION.md) first excludes the admissible crossings. The maximum calculation then uses that exclusion. Joining the two theorems gives $1/2500\le\gamma\le1/1250$.

**Further extension through $1/4500$.** On the same parameter line we [prove global asymptotic stability](https://github.com/bdolan02/reduced-prion-stability/blob/75c8d7b47d6b9ac8051b79439a10190b7fe99aa3/lower-extension/EXTENSION.md) for $71/320000\le\gamma\le1/2500$. A [new entry estimate](https://github.com/bdolan02/reduced-prion-stability/blob/75c8d7b47d6b9ac8051b79439a10190b7fe99aa3/lower-extension/ENTRY.md), a squared-speed comparison and a [finite interval calculation](https://github.com/bdolan02/reduced-prion-stability/blob/75c8d7b47d6b9ac8051b79439a10190b7fe99aa3/lower-extension/VERIFICATION.md) extend the combined closed interval to $0.000221875\le\gamma\le0.0008$. This AI-assisted written extension by bdolan02 has been replayed locally, with no independent reviewer sign-off or Lean certification.

**14 December 2026 · Global attraction down to $1/10000$.** On the same fixed line, [the next interval](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/ten-thousand/EXTENSION.md) is $1/10000\le\gamma\le71/320000$. A [revised energy estimate](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/ten-thousand/ENTRY.md) and [36 verified cases](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/ten-thousand/VERIFICATION.md) prove global asymptotic stability throughout this closed interval. A [second calculation](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/ten-thousand/rescaled/README.md) uses a different time variable and a separate crossing estimate. Joined to the earlier results, this gives $0.0001\le\gamma\le0.0008$. The [sharp common decay rate](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/ten-thousand/RATE.md) on compact sets of positive starting states is approximately $0.00005001315$ in the original model time. This is an AI-assisted written proof by bdolan02 with a local replay and separate AI reviews. There is no Lean certification or human peer review of the extension.

**14 December 2026 · Connecting the full lower interval.** On the same fixed line, [a new comparison and proof](https://github.com/bdolan02/reduced-prion-stability/blob/22d74115d7d2843eb1b6b80741e6be3bc991d76d/lower-gap/EXTENSION.md) establish global asymptotic stability for $1/131328\le\gamma\le53/525312$. This joins the small-exponent result to the preceding interval. Every positive solution now has a convergence proof for $0<\gamma\le1/1250$. The [replay](https://github.com/bdolan02/reduced-prion-stability/blob/22d74115d7d2843eb1b6b80741e6be3bc991d76d/lower-gap/VERIFICATION.md) checks the new 90 starting rectangles and the earlier calculations. A [separate computation](https://github.com/bdolan02/reduced-prion-stability/blob/22d74115d7d2843eb1b6b80741e6be3bc991d76d/lower-gap/rescaled/README.md) covers the new segment using another time variable. We also give the [sharp rate](https://github.com/bdolan02/reduced-prion-stability/blob/22d74115d7d2843eb1b6b80741e6be3bc991d76d/lower-gap/RATE.md) and show how [the optimal multiplier](https://github.com/bdolan02/reduced-prion-stability/blob/22d74115d7d2843eb1b6b80741e6be3bc991d76d/lower-gap/UNIFORMITY.md) depends on the compact set of initial states as $\gamma$ tends to zero. The [perturbation argument](https://github.com/bdolan02/reduced-prion-stability/blob/22d74115d7d2843eb1b6b80741e6be3bc991d76d/lower-gap/ROBUSTNESS.md) gives one neighborhood of the normalized parameters, including positive $p$, where stability persists for all $0<\gamma\le1/1250$. It gives no numerical radius. This computer-assisted proof by bdolan02 used OpenAI Codex and received two separate AI reviews. It has no Lean certification or human peer review. At that stage the first failure on the original fixed line was confined to
$$
 1/1250<\gamma_\ast\le\gamma_f<0.000828765891437608503155.
$$
No monotonicity in $\gamma$ is assumed. A separate [local passage theorem](https://github.com/bdolan02/reduced-prion-stability/blob/14c5aff05a879f8a7cc71f07941fd6a4f9abfc99/first-loss/passage/PASSAGE.md) gives an exit within $130/\sqrt{6400(\gamma_f-\gamma)}$ returns from the specified neighborhood for every $0<\gamma<\gamma_f$. It allows later re-entry. These are computer-assisted written proofs by bdolan02 with OpenAI Codex (GPT-6), building on Taprooted’s coordinates. No new Lean certification, external peer review or leaderboard award is claimed.

The [chart comparison](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/ROW00.md) links the attracting branch at $1/640$ to our earlier tube through Taprooted’s example. [Numerical comparisons](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/NUMERICS.md) credit 147as001’s section calculation. The [reproducible checks](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/VERIFICATION.md) cover 174 connected parameter intervals, with a separate implementation for the fold and four regular orbits. This update is AI-assisted work by bdolan02 with OpenAI Codex (GPT-6) on the autonomous reduced ODE. It has no new Lean certification or external peer review.

**Earlier bounds and method.**

1. [Global attraction](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/STABILITY.md) holds for $0<\gamma\le32b=1/262656$. A hyperbolic tangent comparison bounds the upper excursion of $\log z$ on complete trajectories. Keeping the sign of an exponential term in the energy derivative then gives strict dissipation away from equilibrium.
2. There is a [least value of $\gamma$ at which global attraction fails](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/TRANSITION.md#4-existence-of-a-first-loss). It satisfies $1/262656<\gamma_\ast<0.001562492$. At $\gamma_\ast$ a compact invariant set avoids a neighborhood of the equilibrium. Uniform bounds on omega-limit sets and a common local attracting neighborhood for nearby parameters make the set of failures closed on $[32b,1/640]$.
3. For every $0.001562492\le\gamma\le0.001562508$, a [hyperbolic attracting periodic orbit](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/TRANSITION.md) coexists with the attracting equilibrium. Its least period is strictly between $1839.5$ and $1840.2$ in original time units. We enlarged the two transverse widths of Taprooted’s 27 charts by a factor of 96 and bounded the return map derivatives over the parameter interval. A section crossed exactly once per circuit proves minimality of the period. Persistence of the orbit gives the strict upper bound in item 2.

The earlier arguments did not assume a cycle at $\gamma_\ast$. For $p=0$ global attraction holds at least for $\gamma\ge1$ by Sections 2–5. The earlier argument left the last failure undetermined. Section 9.1.2 locates it. [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) reported numerical evidence of attraction and a period near $1839.867152$ at the central parameter. Our [two exact implementations](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/VERIFICATION.md) agree on all 135 outward-rounded chart bounds and check all 243 seam equalities without using that numerical estimate.

#### 9.1.1. Varying both exponents connects the two folds

Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ as in [Taprooted’s example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Now vary both $\gamma>0$ and $p\ge0$ in [Gabriel’s reduced equations](https://doi.org/10.3934/mbe.2015.12.789). The [certified curve and diagram](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/README.md) connect the first loss at $p=0$ to the incidence fold at $\gamma=1/640$. Its height $p_f(\gamma)$ has a unique quadratic maximum $p_m\approx0.00706850636$ at $\gamma\approx0.00154876739$. Thus the incidence fold lies on the descending side. The curve reaches $p=0$ twice, at $\gamma_-\approx0.00082876589$ and $\gamma_+\approx0.00213044560$.

A [compact component of periodic orbits](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/surface/README.md), with time shifts identified, forms a disk. It projects to $\gamma_-\le\gamma\le\gamma_+$ and $0\le p\le p_f(\gamma)$. Every fixed $0\le p<p_m$ gives a closed loop of solutions. There are two cycles in this component between the two folds, one cycle at each fold, and just one at the peak when $p=p_m$. The attracting cycle has a [longer least period](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/QUANTITATIVE.md) than the saddle. Both coexist with a locally attracting equilibrium throughout $0.001\le\gamma\le0.002$ and $0\le p\le0.002$. The [period range and loop diagram](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/periods/README.md) identify the unique shortest and longest cycles in the component. Both have $p=0$, with least periods approximately $1484.08889$ and $1918.74383$. The [fixed-power result](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/POWER.md) also gives a loop for each integer $p/\gamma$ from one to four.

The [geometry persists](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/ROBUSTNESS.md) under small changes of the fixed rates, without a numerical radius. This component calculation alone does not exclude other components. We give a [criterion for global recovery](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/BOUNDARY.md). The next result settles recovery on this line. The [checks](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/VERIFICATION.md) cover 85 curve segments and 693 surface rectangles, with a [different clock](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-connection/alternate/README.md) at ten points. These are computer-assisted written proofs by bdolan02 using OpenAI Codex (GPT-6) and separate AI reviews. We credit Taprooted for the counterexample and coordinates and 147as001 for earlier numerical return work. There is no new Lean proof, human peer review or leaderboard claim.

#### 9.1.2. Global attraction returns immediately above the upper fold

At $p=0$ the [classification for every $\gamma>0$](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/last-gap/README.md) gives global asymptotic stability precisely outside the [closed interval](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/WINDOW.md) $[\gamma_-,\gamma_+]$. The upper endpoint satisfies
$$
 0.002130445601290245481065<\gamma_+<0.002130445601290245481067 .
$$
At $\gamma_+$ the only nonempty compact invariant set in the positive octant disjoint from the equilibrium is the fold cycle. [Global asymptotic stability returns](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/THEOREM.md) on $\gamma_+<\gamma\le171/80000=0.0021375$. A [maximum principle](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/longer-recovery/README.md) continues the proof through $1/400$. [Sharper comparisons](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/last-gap/ESTIMATES.md) and [eight integer covers](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/last-gap/VALIDATION.md) extend it through $1/20$. A [separate energy argument](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/LARGE.md) covers all larger exponents. Thus a nonconstant positive periodic orbit exists precisely at the parameters where global attraction fails on this line. The result for $\gamma\ge1/20$ [holds for every $p\ge0$](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/INCIDENCE.md) at these rates and [throughout the region](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/REGION.md) $a/b\ge512$, $b\le2^{-23}$, $a+b\le514\cdot2^{-23}$ and $0\le\beta\le1/2$.

On $10907/5120000\le\gamma<\gamma_+$ [exactly two cycles](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/PAIR.md) exist in the whole octant. Each positive solution approaches one of them or the equilibrium. The stable set of the saddle cycle separates the other basins. Near [both endpoints](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/BOTH_ENDS.md), the compact global attractor on the inside is a [disk of states](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/DISK.md), bounded by the attracting cycle or by the single cycle at a fold. The [global count](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/interior-count/README.md) now extends across the whole interior. There are precisely two nonconstant positive periodic orbits for each $\gamma_-<\gamma<\gamma_+$, counted up to phase and repetitions. There is one at each endpoint and none outside. Every positive solution tends to the equilibrium or approaches a listed cycle in distance. Between the folds the saddle cycle's stable cylinder is the common boundary of the two attracting basins. The [motion on the attractor](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/interior-count/DYNAMICS.md) admits an explicit disk model after a change of time.

A [separate count around the periodic witness](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/witness-count/README.md) covers $|\gamma-1/640|\le1/20480000$. The full interior proof uses [245 pairs of local rectangles](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/interior-count/local/CHARTS.md), [two end charts](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/fold-seams/README.md) and [742 global comparison domains](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/interior-count/CHECKS.md). It rules out extra cycles of arbitrary period and other limiting sets.

The [period theorem](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/period-fibers/README.md) gives exactly two $\gamma$ values for every least period strictly between the minimum and maximum on the original $p=0$ line. At each extreme there is one. We [enclose six examples](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/period-fibers/examples.txt) at three prescribed exact periods. The same inverse counts hold within the continued component on every fixed-$p$ loop below its peak. This extends to [fixed power and a family of convex profiles](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/period-paths/README.md), including every nonnegative affine choice $p=p_0+\kappa\gamma$. For small profiles the global count applies. At larger $p$ other components are not excluded. A [sampling corollary](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/period-fibers/SAMPLING.md) characterizes all cases on the original line where equally spaced samples have no limiting empirical measure. It also counts resonant exponents and proves exact separation in a finite example.

The thresholds [persist for nearby parameters](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/ROBUSTNESS.md). The full classification holds with both endpoints moving on a sufficiently small common neighborhood. Its size is unspecified. At either original endpoint increasing $p$ slightly restores attraction. We also give a [uniform settling-time formula](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/TRANSITION.md) along paths crossing either threshold and a [distance law](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/RELAXATION.md) for approach to the disk. The [proof guide](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/README.md) includes two global enclosure calculations and an [integer verification](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/right-recovery/fixed/README.md) of every terminal region.

For [small profiles](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/last-gap/PROFILES.md) of the form $p=P(\gamma)$ we give a sharp slope condition for preserving a single interval. Each equation is autonomous. In either specified four-parameter convention, fixed $p$ or fixed $p/\gamma$, the locations and calibrated periods at both folds [locally identify the normalized parameters](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/observables/README.md). We include a [separate calculation of the derivatives](https://github.com/bdolan02/reduced-prion-stability/blob/1ef80e9086bd188dbc3e71a8a70340958d01780f/observables/GRAPH.md) in different coordinates. This is a result about the ODE with exact data.

These are computer-assisted results by bdolan02 with OpenAI Codex (GPT-6) and separate AI checks. They carry no new Lean, human peer review or leaderboard claim.

### 9.2. Additional sufficient conditions

Each row independently guarantees Lyapunov stability and convergence of every positive solution. Unless restricted in that row, $a,b,\gamma>0$, $p\ge0$ and $0\le\beta<1$ are arbitrary subject to the original parameter definitions.

| Sufficient condition | Proof |
| --- | --- |
| $a\ge1/14$ | [Uniform rate bound](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/uniform-rates/strip/FOURTEENTH.md) and [computer-assisted checks](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/uniform-rates/strip/REPLAY.md) |
| $b\ge0.216216595502\max(1-\gamma,0)$ | [Divided differences](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/DIVIDED.md) |
| $\gamma\le\max(10^{-7}b^4,10^{-9}b^3)$ | [Fourth-power](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/uniform-rates/POLYNOMIAL.md) and [cubic](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/uniform-rates/CUBIC.md) bounds |
| $a\le b$ and $\gamma\le a/200$ | [Proportional bound](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/simultaneous/analysis/LINEAR.md) |
| $a\le10^{-10}$, $1\le a/b\le2$ and $\gamma\le b/200$ | [Simultaneous small rates](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/simultaneous/analysis/TWO.md) |
| $3/4\le a/b\le5/4$ and $\gamma\le b/4$ | [Full saturation range and every incidence exponent](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/saturation-interval/PROOF.md) |
| $a=b$, $p=0$, $\beta\le1/2$ and $\gamma\le b/2$ | [Equal rates with a larger exponent range](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/half-coupling/PROOF.md) |

The [simultaneous-rate results](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/simultaneous/README.md) also include $\gamma\le a/16$ when $p=0$ and $a\le b$. For any fixed positive lower bound on $\gamma$, [uniform estimates](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/uniform-rates/UNIFORM_RATES.md) cover sufficiently small coupling and neighborhoods of both saturation endpoints. The [combined estimates](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/uniform-rates/SMALL_EXPONENT.md) imply that along any sequence of counterexamples with $\min(b,\gamma,\beta,1-\beta)\to0$, all three of $a,b,\gamma$ must tend to zero.

These are written arguments for human review. Some use computer-assisted inequalities. The [verification guide](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/saturation-interval/VERIFICATION.md) identifies where the full-saturation result uses the one-fourteenth theorem. The new results have no Lean formalization. The [separate scalar Lean comparison](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/extras/SecantLog.lean) verifies one step in an earlier argument. This addendum was prepared by [bdolan02](https://github.com/bdolan02) with OpenAI Codex (GPT-6).
