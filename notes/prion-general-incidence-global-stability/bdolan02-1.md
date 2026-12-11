# Global stability in the reduced prion model for $p+\gamma\ge1$ or $\delta\ge\mu$

**bdolan02 · 12 December 2026 · Research note for human review**

For the [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability), consider only the autonomous limit of the moment equations in [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7). The result below is partial. The sign and derivative identities in Sections 2 and 3 have companion Lean proofs for the normalized equations. Section 6 adds a filter argument for the remaining exponents when $\delta\ge\mu$. Its algebraic identity and two supporting inequalities have companion Lean proofs. Section 7 extends the filter argument to a rate interval below one. Sections 4 and 7 and the arguments about trajectories are written proofs.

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

Choose $0<e<\min(\alpha,1/2)$. During each excursion with $y\le e$, comparison with $x'\ge a+b-(a+b\epsilon/\alpha)x$ forces $x>1$ after a uniform time if the excursion lasts that long. While $z\ge2e$ on the excursion, $(\log z)'\le2^{-\gamma}-1<0$, so $z$ reaches $2e$ from above in bounded time and cannot cross back up. Thus after a fixed time $T$, one has $r\le2e<1$ and $y'>0$ until exit. Before time $T$ use $y'\ge-y$ from the entrance to each excursion. This gives $y\ge\min(e,y(0))\exp(-T)$. The filter then bounds $z$ away from zero.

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

The proofs leave part of $0<a<1,\ 0\le p<1,\ 0<\gamma<1-p$ undecided. Failure of a sufficient inequality supplies no evidence of a periodic orbit. These statements concern the autonomous ordinary differential equations. They imply no experimental observation, clinical conclusion or stability result for the full growth-fragmentation equation.

- [Gabriel, 2015, Proposition 12](https://doi.org/10.3934/mbe.2015.12.789) establishes the cooperative case $p\ge1,\ \delta\ge\mu$ and supplies the moment coordinates.
- [Sy-Zhang's pending note](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221/files) includes the planar boundary cases, equal rates, $p\ge1$ with $\delta>\mu/2$, and a restricted range below one. Section 2 includes positive saturation with $p>1$ and $0<\delta\le\mu/2$ for every $\gamma>0$. Section 6 reaches all $0\le p<1/2$ at $\delta\ge\mu$, including small $\gamma$ and positive saturation.
- [Taprooted's public desk notes 1803, 1852, 1920 and 1935](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) describe a conditional result on the line, a band reaching both sides, a conditional $p=0$ result and an extension to a restricted open set above the line. Section 3 covers the entire upper side including the line without those extra inequalities. The rate intervals in Sections 6 and 7 include arbitrarily strong positive saturation. The exact overlap below the line depends on the auxiliary conditions in the desk notes.
- The proposed statements [PR 32](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32/files) and [PR 78](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/78/files) differ in their solution domains and conclusions. This note treats positive forward solutions, including continuation and Lyapunov stability. It makes no claim of priority or formal settlement.

The contributor used OpenAI Codex (GPT-6) with parallel mathematical analysis and separate internal checks. The [companion repository](https://github.com/bdolan02/reduced-prion-stability) contains the Lean files and reproducible calculations. In Section 2 the Lean variable named $V$ denotes $C$, and its $k$ is $\gamma/p$. In Section 3 the Lean parameters are $s,t$ as defined there. The reciprocal energy calculation is in the Lean namespace $\mathrm{Reciprocal}$. Each formal derivative theorem assumes the normalized rates, including the derivative of the auxiliary coordinate. The full sign argument in Section 6, the change of variables, compactness and convergence are written arguments. Independent external review is welcome.
