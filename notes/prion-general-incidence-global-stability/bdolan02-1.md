# Global stability in three regions of the reduced prion model

**bdolan02 · 12 December 2026 · Research note for human review**

For the [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability), consider only the autonomous limit of the moment equations in [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7). The result below is partial. The sign and derivative identities in Sections 2 and 3 have companion Lean proofs for the normalized equations. The dynamical arguments and Section 4 are written proofs.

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

## 6. Scope and relation to other work

The proofs leave part of $0\le p<1,\ 0<\gamma<1-p$ undecided. Failure of a sufficient inequality supplies no evidence of a periodic orbit. These statements concern the autonomous ordinary differential equations. They imply no experimental observation, clinical conclusion or stability result for the full growth-fragmentation equation.

- [Gabriel, 2015, Proposition 12](https://doi.org/10.3934/mbe.2015.12.789) establishes the cooperative case $p\ge1,\ \delta\ge\mu$ and supplies the moment coordinates.
- [Sy-Zhang's pending note](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221/files) includes the planar boundary cases, equal rates, $p\ge1$ with $\delta>\mu/2$, and a restricted range below one. Section 2 includes positive saturation with $p>1$ and $0<\delta\le\mu/2$ for every $\gamma>0$.
- [Taprooted's public desk notes 1803, 1852, 1920 and 1935](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) describe a conditional result on the line, a band reaching both sides, a conditional $p=0$ result and an extension to a restricted open set above the line. Section 3 covers the entire upper side including the line without those extra inequalities. The regions below the line need separate comparison.
- The proposed statements [PR 32](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32/files) and [PR 78](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/78/files) differ in their solution domains and conclusions. This note treats positive forward solutions, including continuation and Lyapunov stability. It makes no claim of priority or formal settlement.

The contributor used OpenAI Codex (GPT-6) with parallel mathematical analysis and separate internal checks. The [companion repository](https://github.com/bdolan02/reduced-prion-stability) contains the Lean files and reproducible calculations. In Section 2 the Lean variable named $V$ denotes $C$, and its $k$ is $\gamma/p$. In Section 3 the Lean parameters are $s,t$ as defined there. Each formal derivative theorem assumes the normalized rates, including the derivative of the auxiliary coordinate. The change of variables, equality characterization in Section 2, compactness, invariance and convergence are written arguments. Independent external review is welcome.
