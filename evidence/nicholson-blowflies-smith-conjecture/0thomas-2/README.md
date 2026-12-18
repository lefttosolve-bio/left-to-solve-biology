# Smith’s conjecture for Nicholson’s equation

**0thomas with OpenAI Codex · 13 December 2026.** A proposed computer-assisted proof for [the Left to Solve problem](https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture). Independent mathematical review is requested. The JSON claim is the exact area of a finite collection of rational rectangles.

## 1. Statement

Consider the scalar delay equation

$$
 x'(t)=-x(t)+f(x(t-\tau)),\qquad f(x)=x e^{K-x},\qquad K=\log q>0.
$$

Put $c=K-1$. The proposed result is that every solution with nonnegative, continuous, nonzero history converges to $K$ under either of the following conditions.

* $c\le1$ and the delay is finite.
* $c>1$ and
$$
 0\le \tau\le T_c=\frac{\arccos(-1/c)}{\sqrt{c^2-1}} .
$$

This includes the first imaginary-root crossing. It is an assertion about attraction of the nonlinear equation. The linearized equation is not asymptotically stable at equality.

**Finite area certificate.** For $c>1$ put
$$
 L(c)=c\log\frac{c^2+c}{c^2+1},\qquad \tau_L(c)=-\log L(c).
$$
The lower boundary of the specified gap comes from [Liz, Tkachenko and Trofimchuk, Theorem 2.1, (2.2)](https://arxiv.org/pdf/math/0112047#page=4). The checker verifies **1,000,000 closed rational rectangles with disjoint interiors** strictly inside $\tau_L(c)<\tau<T_c$, with $1<c\le50$. Their total area is exactly

$$
 \frac{242139744037726929776094995705588053769167}
 {125000500000750000500000125000000000000000}
 =1.937110203849377\ldots
$$

This exceeds 99.99% of the gap area **on that finite gain range**, by an upper sum including the missing singular endpoint. The rectangles overlap earlier certificates. Their areas are counted here only once. The general attraction argument applies also between the rectangles, above $c=50$ and at the critical delay. The JSON does not count any of those extensions.

**Replay.** Run `python3 -I run.py` with assertions enabled, using the project’s NumPy. The optional `--boxes` flag emits each rectangle as four integers giving its left, right, bottom and top coordinates with the denominators specified in Section 10. Normal replay also forms and hashes all records. All tests use integer arithmetic. The final line contains the exact interval.

## 2. Published dynamical reduction

Zero delay follows by the sign of $f(x)-x$. Take $\tau>0$. The method of steps and variation of constants give a global nonnegative solution, positive after one delay and bounded since $f\le e^{K-1}$. Its derivative is eventually bounded. The solution stays away from zero at late times. Indeed choose an upper bound $B_x>K+1$ and a small $\epsilon>0$ below the minimum on an already positive history, below $\min(1,K)$ and below $f(B_x)$. On $[\epsilon,B_x]$ unimodality gives $f>\epsilon$. A first downward hit of $\epsilon$ is impossible.

We use the following published results.

1. [Liz and Röst (2009), Lemma 7, equation (2.3), proof of Theorem 8 and Corollary 9, p. 1220](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf#page=6). For $K>1$ the interval between the positive liminf $a$ and limsup $b$ contains $K$, is contained in its own image by $g_1=K+(1-e^{-\tau})(f-K)$, and lies in $[g_1(g_1(1)),g_1(1)]$. Their critical point is 1 and $\mu=1$. The unimodality assumptions follow from $f(0)=0$, $f'(0)=e^K>1$, $f'=(1-x)e^{K-x}$ and $f''=(x-2)e^{K-x}$.
2. [Liz and Röst (2010), Definition 1 on p. 1423 and Section 2.2 on p. 1424](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf#page=3), in particular the scalar form of the [Poincaré–Bendixson theorem of Mallet-Paret and Sell, JDE 125 (1996), 441–489](https://doi.org/10.1006/jdeq.1996.0037) stated there. A bounded solution has a compact invariant omega limit set. With an S-map the alternatives stated there are a fixed point and a nonconstant periodic orbit.

Here and below the limit set is in the space of histories. Its maximum and minimum for current evaluation are $b$ and $a$ by equicontinuity and subsequence extraction. Invariance supplies bounded complete solutions through extrema. For the finite windows used below it also suffices to take a preimage far enough in the past. Such trajectories are smooth by the equation.

**The easy range.** If the limit set is nonconstant in current evaluation, $a<K<b$. In fact, if $a\ge K$ and $b>K$, then $f(x)<b$ on $[a,b]$, impossible at a maximum of a complete trajectory. The minimum argument is identical with the inequalities reversed. If $K\le1$ then $b\le e^{K-1}\le1$ and $f$ is increasing on the range, also impossible at $b$. If $1<K\le2$, unimodality and $f(a)>a$ give $a\ge f(b)\ge f(e^{K-1})\ge1$. The last step follows by concavity of $2K-1-e^{K-1}$ and its endpoint signs. Thus $b\le f(a)$ and $a\ge f(f(a))$. But for $r=K-a>0$,
$$
 \log\frac{K+r}{K-r}>\frac{2r}{K}\ge r,
$$
so $a+f(a)<2K$, which gives $f(f(a))>a$. This proves the assertion for $c\le1$.

**Application when $c>1$.** Section 3 verifies $a>1$ for every parameter under consideration. Thus the original solution eventually stays in a strictly decreasing part of the feedback. To check the S-map hypothesis literally, choose $1<\beta<\min(2,a)$. On $[\beta,\infty)$ put
$$
 w(x)=\frac{1}{\sqrt{-f'(x)}}=\frac{e^{(x-K)/2}}{\sqrt{x-1}} .
$$
We have $w'(\beta)<0$ and $w''>0$ since $(\log w)''>0$. Continue $w$ to the left by its quadratic Taylor polynomial at $\beta$. The continuation is positive, strictly convex and $C^2$. Integrate $-1/w^2$ from the value $f(\beta)$ to define a $C^3$ decreasing map on $\mathbb R$. Its Schwarzian is $-2w''/w<0$ and its right limit is zero. It has the sole fixed point $K$ and matches the original feedback above $\beta$. A sufficiently late restart therefore satisfies exactly the published S-map hypotheses with damping one. Every history in the limit set still uses the original feedback.

It remains to exclude the periodic alternative. Sections 4–8 do this by finite pointwise tests and Parseval’s identity over **any** period. Section 9 also gives a direct proof on complete trajectories, avoiding any issue about the precise dynamical alternatives at a neutral root.


## 3. Bounds on the limit set

Let $d=1/c$, $\nu=\sqrt{1-d^2}$, $\phi=\arccos(-d)$, $\psi=\pi-\phi$, $P=\phi/\nu$, $H=c\tau$. We have $0<d<1$ and $0<H\le P$. Endpoints in the checks are included by continuous enclosure. Put $z(s)=x(s/c)-K$ and
$$
 T(u)=1+d-(1+d+du)e^{-u},\qquad R(u)=u-T(u).
$$
Then
$$
 z'(s)+d z(s)=-T(z(s-H)),\qquad T'(u)=(1+du)e^{-u}. \tag{1}
$$
In the code `q` stands for $\nu$ from here on. We show on the limit set that
$$
 -m\le z\le M,\qquad dm<1. \tag{2}
$$
The last inequality gives $x\ge K-m>1$. The upper targets used in the polynomial tests can be looser than the actual caps in (2).

**Initial bounds.** Partition $d$ into 1,000 closed intervals $[r,R_1]$ of width $1/1000$. Write $\theta\le e^{-dH}$ and $V\ge(1-e^{-dH})/d$. For $r<0.9$ use a lower bound for $e^{-R_1P(R_1)}$ and an upper bound for $\int_0^{P(R_1)}e^{-rt}\,dt$, respectively. Both follow from monotonicity of $P$. For $r\ge0.9$ use $0,1/r$.

In reversed time $Y(u)=-z(s_*-Hu)$ the feedback becomes
$$
 F_d(y)=-T(-y)=(1+d-dy)e^y-(1+d),\qquad
 Y'=H(dY+F_d(Y(u+1))).
$$
Here $F'_d(y)=(1-dy)e^y$ and $\partial_d F_d(y)=(1-y)e^y-1\le0$. The interval inclusion of Section 2 and $f\ge0$ give $m=(1+R_1)V$ as a first cap. When $R_1m<1$, monotonicity gives $M=V F_r(m)$. Otherwise set $C=1/r$ rounded up and use
$$
 M=(1-\theta)(e^C-C-1),\qquad m=V(-F_{R_1}(-M)).
$$
These are the bounds from $g_1(1),g_1(g_1(1))$. Indeed $e^c-c-1$ increases and $-F_d(-M)$ is increasing in $d,M$. Each cap is rounded upwards.

**Improvement.** We give the details because the first upper bound on $Y$ can extend across the critical point of the feedback. Assume the desired caps have not yet been reached. The check $F_{R_1}(m)>0$ implies $F_d(y)>0$ for $0<y\le m$ by unimodality. Thus the feedback still has the sign of its argument on the full range. To improve $m$ take $\sigma=-1$, $D_-=m$, $D_+=M$. To improve $M$ take $\sigma=1$, $D_-=M$, $D_+=m$ **after** verifying $R_1m<1$. Choose a trajectory for which $v=\sigma Y$ has its actual global minimum $-b_*$ at zero, and put $J(t)=\sigma F_d(\sigma t)$. We have
$$
 v'=H\{dv+J(v(u+1))\},\qquad
 0\le p=v(1)\le D_+,\qquad J(p)=d b_*,\qquad 0\le b_*\le D_- .
$$
This follows by zero derivative and the sign just checked. On $[0,D_+]$, $J$ is increasing in both cases. Write $J^-,J^+$ for lower and upper functions at the two $d$ endpoints. For $\sigma=-1$ the upper function uses $R_1$ and for $\sigma=1$ it uses $r$. On negative arguments in the state range $J$ is nonpositive.

Start with $p_+=D_+$. A trial $w$ with $J^-(w)\ge R_1D_-$ is an upper bound on $p$, so it can decrease $p_+$. Choose $b_+\ge J^+(D_+)$. The integrating factor on the interval starting at time 1 gives, with $t=(1-e^{-dHu})/d$ for $0\le u\le1$,
$$
 v(1+u)\le Z(t)=\min\left(D_+,\frac{p_++b_+t}{1-R_1t}\right).
$$
We check $R_1 V<1$ whenever this operation is used. On the preceding interval the same integrating factor then gives
$$
 b_*+e^{-dH}p=\int_0^1 H e^{-dHu}J(v(1+u))\,du
 \le \int_0^V J^+(Z(t))\,dt\le I. \tag{3}
$$
The changing part ends at $\min(V,(D_+-p_+)/(b_++R_1D_+))$. Round this cut down to $l$ and charge $b_+$ on the rest. Over $[0,l]$ use 24 equal trapezoids with outward-rounded values. There $0\le Z'\le (b_++R_1D_+)/(1-R_1l)=S$, $Z''\ge0$ and $(J^+)''\ge-\gamma$. Take $\gamma=1$ for the negative sign since $(1-R_1+R_1y)e^{-y}\le1$ for $y\ge0$. For the positive sign use $\gamma=\max(0,r(1+D_+)-1)e^{D_+}$. Therefore the integrand has second derivative at least $-\gamma S^2$ and an upper integral is obtained by adding $\gamma S^2l^3/(12\cdot24^2)$ to the trapezoid sum.

For any $w\in[0,p_+]$ satisfying $J^+(w)\le r(I-\theta w)$ we get $b_*\le I-\theta w$. Indeed $p\le w$ uses the equation at zero and $p\ge w$ uses (3). The right side is nonnegative, and $w=0$ always works. Both bisections propose points only. Intersect the new bound with the old one. The largest number of pairs of updates is 15. There is no assumption that the iteration converges.

For $d\le3/5$, the targets on each band are the smaller of the two neighboring entries for each side in `ROWS`, in thousandths. For $d\ge3/5$, the upper target is $9/5$ and the lower-side targets $m$ are $1.3,1.2,1.1,1.0$ on the consecutive bands with ends $0.6,0.8,0.85,0.9,1$. In every case the actual caps also satisfy $R_1m<1$.

## 4. How the finite inequalities exclude a period

Use a complete periodic solution in the limit set. All integrals in Sections 4–6 are over one period. Write $A_0=\psi/\nu$, $\theta_0=H+A_0$, $\kappa=1/(P+d)$ and let $S$ denote translation by $-\theta_0$. Equation (1) is equivalent to
$$
 {\cal B} z(t)=z(t)+d z(t+H)+z'(t+H)=R(z(t)).
$$
On Fourier modes of frequency $\omega$ this operator has symbol
$$
 B=1+(d+i\omega)e^{i\omega H}.
$$
Write $h=\cos(\theta_0\omega)$. The following test uses real constants $k,L,G,A,C$ depending on $d$ only. The first is called `K` in the multiplier code. For all real frequencies require
$$
 Q=(k+L\omega^2+G(1-h))|B|^2
       +(C(1+h)-1)\operatorname{Re}B+\kappa\omega\operatorname{Im}B-A(1+h)\ge0. \tag{4}
$$
For $d\le3/5$ use the table, and for $d\ge3/5$ put
$$
 \alpha=3d/2,\quad k=4/3-2\alpha,\quad L=3/8,\quad
 G=A=\alpha,\quad C=2\alpha .
$$
Either choice works at $3/5$. Sections 7 and 8 verify (4).

Multiply (4) at each Fourier frequency by the squared modulus of the coefficient of $z$ and sum. All uses of Parseval are valid by smoothness. The mixed frequency term integrates to $\kappa\int z'R(z)=0$ by a primitive. With $r=R(z)$, set
$$
 \begin{aligned}
 E(u,v)={}&uR(u)+vR(v)-k(R(u)^2+R(v)^2)\\
 &-G(R(u)-R(v))^2+A(u+v)^2-C(u+v)(R(u)+R(v)).
 \end{aligned}
$$
Since $|1\pm e^{-i\theta_0\omega}|^2=2(1\pm h)$, the result is
$$
 \int E(z,Sz)\ \le\ 2L\int R'(z)^2(z')^2. \tag{5}
$$
Thus the period is arbitrary. No period bounds or assumptions about zeros of the solution enter this calculation.


## 5. The nonlinear test for $0\le d\le3/5$

On a band of width $1/50$, linearly interpolate each coefficient between the consecutive rows using $\lambda=50d-j$ on band $j$, $j=0,\ldots,29$. After the three state and parameter columns, the remaining integers in each row are in units of $10^{-10}$. In order they specify

* $k,L,G,A,C$ in (4),
* $D(u)$, with coefficients for $u^n$, $n=4,\ldots,7$,
* $F(u,v)$, with coefficients for $u^i v^{n-i}$, first by increasing $n=4,\ldots,7$ then increasing $i=1,\ldots,n-1$,
* $W(u,v)$, in the same order with $i=0,\ldots,n$.

These numbers were proposed by linear programming on samples. Only the rational list matters for the proof. Let $g=R'$, $U=-du-T(v)$, $V=-dv-T(w)$. The two tests, on the full product of the state intervals from Section 3, are
$$
 D(u)+F_u(u,v)U+F_v(u,v)V+W(u,v)-W(v,w)
    \ge L g(u)^2 U^2, \tag{6}
$$

$$
 E(u,v)-D(u)-D(v)\ge 10^{-7}(u^4+v^4). \tag{7}
$$

In (6) take $(u,v,w)=(z(t),z(t-H),z(t-2H))$. The two terms in $F$ are a total derivative. The terms in $W$ cancel by translation after integration. Consequently
$$
 L\int g(z)^2(z')^2\le\int D(z).
$$
In (7) take $(u,v)=(z,Sz)$. The shift here is **different**. With (5) we obtain $\int z^4=0$. This proves the required exclusion for these gains. The auxiliary functions in (6) allow the derivative term in (4) without losing its benefit to a large pointwise upper bound for $z'$.

## 6. The nonlinear test for $3/5\le d<1$

Here put $f_0=T(z)$, $g=R'(z)$, $b=(1-d)/2$ and $\alpha=3d/2$. Let $a=5/2$ for $3/5\le d\le7/10$ and $a=5/4$ thereafter. At the common endpoint both estimates are checked. The scalar test on the required state interval, with $t=T(u)$ and $g_u=R'(u)$, is
$$
 \begin{aligned}
 uR(u)-\frac43 R(u)^2
 &-\frac38\left(a g_u^4+\frac{t^4}{4a}-d^2u^2g_u^2\right)\\
 &\ge b t^3+\frac{9b^2}{8\alpha}t^4+10^{-7}u^4 .
 \end{aligned} \tag{8}
$$
Now (5) becomes
$$
 \int\left(zR(z)-\frac43R(z)^2-\frac38g^2(z')^2\right)
   +\frac{\alpha}{2}\|f_0+Sf_0\|_2^2\le0 .
$$
A primitive gives $\int g^2 z z'=0$. Squaring (1) and using Young’s inequality before translating the fourth power gives
$$
 \int g^2(z')^2\le\int\left(a g^4+\frac{f_0^4}{4a}-d^2z^2g^2\right).
$$
Set $N=\|f_0+Sf_0\|_2$ and $J=\int f_0^4$. The sum-of-cubes identity and Cauchy–Schwarz give
$$
 2\left|\int f_0^3\right|
 \le N\|f_0^2-f_0 Sf_0+(Sf_0)^2\|_2\le 3N\sqrt J.
$$
With (8) this proves
$$
 10^{-7}\int z^4+\frac{\alpha}{2}
 \left(N-\frac{3b}{2\alpha}\sqrt J\right)^2\le0 .
$$
Again $z$ is zero. This completes the dynamical deduction subject to the frequency signs and finite inequalities.

## 7. Frequency verification for $0\le d\le3/5$

By evenness take $\omega\ge0$. Use the coordinates
$$
 u=\omega H/\phi,\quad v=\omega(P-H)/\phi,\quad
 s=u+v,\quad \omega=\nu s,\quad p=\phi u,\quad r=\pi u+\psi v.
$$
They give $p=\omega H$ and $r=\omega\theta_0$. For $\omega\ge4$, $|B|\ge\omega-1$. Divide (4) by $|B|^2$. The check
$$
 k+16L>\frac{\max(1,|2C-1|)+4\kappa}{3}+\frac{2A}{9}
$$
suffices since $G,L,A\ge0$. For the remaining frequencies $s<6$. The initial cover in `Freq.run` consists of unit squares with nonnegative lower indices summing to at most 5. Their closed union covers this triangle.

Write $B=X+iY$, $M=X^2+Y^2$, $a=k+L\omega^2+G(1-\cos r)$, $b=C(1+\cos r)-1$. We bound $Q=aM+bX+\kappa\omega Y-A(1+\cos r)$ directly, or by first derivatives on subboxes in $(d,u,v)$. For clarity the partial derivatives with respect to the intermediate variables $\omega,p,r$ are
$$
 \begin{aligned}
 h_1&=2aX+b,\qquad h_2=2aY+\kappa\omega,\\
 Q_\omega&=2L\omega M+\kappa Y-h_1\sin p+h_2\cos p,\\
 Q_p&=h_2(X-1)-h_1Y,\qquad Q_r=(GM-CX+A)\sin r .
 \end{aligned}
$$
Thus the derivatives in $u,v$ are $\phi Q_p+\pi Q_r+\nu Q_\omega$ and $\psi Q_r+\nu Q_\omega$. To differentiate in $d$, add the coefficient derivatives, $h_1\cos p+h_2\sin p$ and $(uQ_p-vQ_r-sdQ_\omega)/\nu$. In particular $\kappa'=-d/(\nu(\phi+d\nu))-2\kappa^2$. The piecewise affine coefficients have their exact slopes on each closed band using the extension of that band.

If a derivative has fixed sign, use the minimizing endpoint for that coordinate. For every other coordinate use its midpoint and subtract the supremum of the absolute derivative times the larger radius. A positive remainder suffices by the mean value theorem.

**Contact.** At $(u,v)=(1,0)$, $B=0$, $B_u=-\nu^2-i(\phi+d\nu)$ and $r=\pi$, so $Q=Q_u=0$. On a contact box check $Q_v\ge0$ all the way down to $v=0$ and $Q_{uu}>0$ there on the hull of the $u$ interval and 1. This proves nonnegativity. The second derivative uses $B_{uu}=-2\nu\phi e^{ip}-\phi^2(B-1)$ and the product rule. Each undetermined box is split into closed halves. The calculation covers the whole domain with 85,248 terminal boxes, of which 360 use the contact test.


## 8. Frequency verification for $3/5\le d<1$

This multiplier also appears in [Mackey–Glass note 6111](https://github.com/0thomas/left-to-solve-biology/blob/8d77730a354d32ea543101f4572b9aa8676e0769/notes/mackey-glass-decreasing-local-implies-global/0thomas-3.md). We give the verification here so the argument is self-contained. The parameterization avoids a degenerating estimate as $d$ tends to one.

Use $s=\omega/\nu$, $\Lambda=\phi+d\nu$, $\kappa=\nu/\Lambda$, $p=\nu^2/\Lambda$, $\alpha=3d/2$, and write
$$
 M=d^2+\omega^2,\qquad K_0=4/3+3\omega^2/8,\qquad k_0=2K_0-1.
$$
Since $|1-B|^2=M$, (4) reduces to
$$
 Q=K_0|B|^2-\operatorname{Re}B+\kappa\omega\operatorname{Im}B-\alpha M(1+\cos(\omega\theta_0)).
$$
Set
$$
 \begin{aligned}
 C_0&=K_0-1+(K_0-\alpha)M,\\
 U&=k_0d+p\nu s^2,\qquad V=(k_0\nu-pd)s,\\
 Z&=U+iV-\alpha M e^{i\psi s}.
 \end{aligned}
$$
Then $Q=C_0+\operatorname{Re}(Z e^{i\omega H})$. We have $C_0>0$. Indeed if $K_0<\alpha$, then $K_0-\alpha\ge-1/6$ and $\omega^2<4/9$, giving $C_0\ge1/3-13/54$.

**Low frequencies.** Put $\rho=\tan(\psi/2)$,
$$
 d=\frac{1-\rho^2}{1+\rho^2},\qquad \nu=\frac{2\rho}{1+\rho^2},\qquad
 c_0=\frac{3(1+\rho^4)}{4\pi\Lambda(5/3+3\nu^2/4-\alpha)},\qquad W_0=1+c_0\nu^2 .
$$
Use 192 equal intervals on $0\le\rho\le1/2$. The endpoint $\rho=0$ is included by continuous enclosure. We check $c_0>0$, $\kappa<2/3$, $W_0<6/5$ and $\phi c_0\nu<A_0$, whence $\phi W_0<\pi$ when $\nu>0$. For $0<s\le W_0$ it suffices to check
$$
 k_0-\kappa d-\alpha M A_0>0,\qquad
 Y=U\sin(\phi s)+V\cos(\phi s)-\alpha M\sin(\pi s)>0. \tag{9}
$$
Indeed the first expression times $\nu s$ bounds $\operatorname{Im} Z$ from below. The second is $\operatorname{Im}(Z e^{i\phi s})$. The initial argument is in $(0,\pi)$. After adding $\phi s<\pi$ its sine is still positive, so it remains below $\pi$. Consequently the minimum over delays occurs at $H=P$. At zero frequency the expression is independent of the delay. It remains to check
$$
 J=C_0+U\cos(\phi s)-V\sin(\phi s)-\alpha M\cos(\pi s)\ge0 .
$$
On $[0,4/5]$ verify $J>0$ and $Y/s>0$, using $\operatorname{sinc}(x)=\sin(x)/x$ with its value 1 at zero. On $[4/5,1]$ and $[1,W_0]$ check $Y'<0$ and $J''>0$. On $[1,W_0]$ check also $1/\Lambda+c_0 Y'>0$. Since $Y(1)=\nu^2/\Lambda$, these signs give (9) even after the full possible drop to $W_0$. The contact calculation in Section 7 gives $J(1)=J'(1)=0$, so convexity proves the assertion. The derivatives used in `Band.low` are
$$
 \begin{aligned}
 Y'={}&(U'-\phi V)\sin(\phi s)+(V'+\phi U)\cos(\phi s)\\
       &-\alpha(M'\sin(\pi s)+\pi M\cos(\pi s)),\\
 J''={}&C_0''+(U''-2\phi V'-\phi^2U)\cos(\phi s)\\
       &-(V''+2\phi U'-\phi^2V)\sin(\phi s)\\
       &-\alpha((2\nu^2-\pi^2M)\cos(\pi s)-2\pi M'\sin(\pi s)).
 \end{aligned}
$$

**Higher frequencies.** For $\omega\ge4$ use $R_0=\sqrt M\ge4$ and $R_0-1\le |B|\le R_0+1$. Then
$$
 Q/M\ge(22/3)(9/16)-1/4-1/16-2/3-3>0 .
$$
Here $|\operatorname{Im}B|\le R_0$. For $s\ge W_0$ with $x=\omega-\nu\in[c_0\nu^3,4]$ we prove $C_0>|Z|$, sufficient at every phase.

Put $v=A_0x$, $\Delta=x(2\nu+x)=M-1$ and $z_0=x/(2\nu+x)$. Define
$$
 \begin{aligned}
 r_1 &=\nu\cos v+d\sin v-\frac{A_0^2x}{2}\operatorname{sinc}^2(v/2),\\
 j_1 &=d\cos v-A_0(1+\nu x)\operatorname{sinc}v .
 \end{aligned}
$$
Thus $e_0=(d+i\omega)e^{-i A_0\omega}=1+x(r_1+ij_1)$ using $e^{-iA_0\nu}=d-i\nu$. Rotate $Z$ to get $|Z|=|(k_0-i\kappa\omega)e_0-\alpha M|$. Expanding and using $2(\operatorname{Re}e_0-1)=\Delta-|e_0-1|^2$ gives the comparison checked in `Band.high`,
$$
 \begin{aligned}
 \frac{C_0^2-|Z|^2}{M\Delta}
 ={}&k_0-\alpha+(K_0-1)^2\frac{\Delta}{1+\Delta}
       -\alpha k_0z_0(r_1^2+j_1^2)\\
 &+\alpha\kappa(1+z_0)j_1-\kappa^2-\frac{\nu^4}{\Lambda^2\Delta}>0 .
 \end{aligned} \tag{10}
$$
To handle the limiting parameter use $0\le z_0\le1$ and $\nu^4/\Delta\le1/(2c_0)$ from $x\ge c_0\nu^3$. Where division is safe use the smaller of this and the direct upper bound. The checker bisects $[0,4]$ in $x$, intersecting with the necessary lower bound on $x$. Every part either is excluded by this lower bound or gives a positive lower bound in (10).

## 9. A direct check on complete trajectories

This alternative deduction does not need a periodic orbit. It also checks the endpoint where exponential stability cannot be invoked. On an arbitrary complete trajectory in the limit set, replace $z$ by the compactly supported function
$$
 v(t)=\chi(|t|-N)z(t),
$$
where $\chi=1$ on $(-\infty,0]$, $\chi=0$ on $[1,\infty)$ and $\chi(s)=1-3s^2+2s^3$ in between. All state constraints are preserved. For fixed parameters let
$$
 \epsilon_N=\sup_{\left||t|-N\right|\le 5(1+P+\pi/\nu)}|z(t)|.
$$
The error $e=\mathcal B v-R(v)$ and its weak derivative vanish off two strips of bounded length at the ends. There they are $O(\epsilon_N)$. In fact (1) and its derivative bound $z'$ and $z''$ by a constant times the supremum of $|z|$ at distances up to $2H$. The cutoff has matching first derivatives and bounded second derivatives almost everywhere. Its product with $z$ belongs to $H^2$. The neighborhood used for $\epsilon_N$ also covers the necessary shifts by $H$ and $\theta_0\le\pi/\nu$.

Apply Plancherel on the line to (4) with $v$. Replacing $\mathcal B v$ and its derivative by $R(v)$ and $R'(v)v'$ costs $O(\epsilon_N^2)$ in the integrated quadratic expression. Thus (5) holds with this additive error. In (6) the substituted first derivatives differ from the actual derivatives of the cutoff trajectory by translates of $e$. The terms multiplying them vanish at zero, so the integrated derivative bounds have the same error. The terms in $W$ still cancel exactly. In Section 6 the square of the equation changes by the same order on the strips. All primitive identities hold by compact support. We obtain
$$
 \int_{-N}^N |z(t)|^4\,dt\le C_* \epsilon_N^2
$$
with $C_*$ independent of $N$. The right side is bounded, so $z\in L^4(\mathbb R)$. Bounded derivative implies convergence to zero at both ends of the line by disjoint intervals. Therefore $\epsilon_N\to0$, and applying the estimate again forces $z=0$ identically. All current values on the invariant limit set are $K$, which gives convergence of the original solution.


## 10. Measuring a finite part of the gap

The function $L$ is strictly increasing with $0<L<1$. Indeed with $y=(c-1)/(1+c^2)$, $L<cy<1$ and
$$
 L'(c)\ge\frac{y+cy'}{1+y}
 =\frac{c^2+2c-1}{(1+c^2)^2(1+y)}>0.
$$
Both $\tau_L(c)$ and $T_c$ decrease. Set $n=1000001$, $G_0=n^4$ and $D_0=10^{18}$. Put $c_j=1+49 j^4/G_0$ for $j=1,\ldots,n$. For each $j<n$ the horizontal span is $[c_j,c_{j+1}]$. On the vertical grid with denominator $D_0$ take the ceiling of the upper enclosure of $\tau_L(c_j)$ plus one grid unit and the floor of the lower enclosure of $T_{c_{j+1}}$ minus one grid unit. The program checks positive height. These closed boxes are strictly inside the gap and have disjoint interiors. The output order is left, right, bottom, top with denominators $G_0,G_0,D_0,D_0$. The exact sum of areas is the claimed fraction.

For an upper sum on these same spans use $T_{c_j}-\tau_L(c_{j+1})$, rounded outwards. For the omitted part from 1 to $c_1$ use $T_c\le\pi/\sqrt{2(c-1)}$, with integral less than $10\pi/n^2$. The upper sum is less than $1.937235$. The program checks by integer comparison that the ratio of the inner area to the upper sum exceeds $9999/10000$.

## 11. Error analysis and reproducibility

**Angles and arithmetic.** Unless indicated otherwise closed intervals have scale $B=10^{12}$. Use integer floor and ceiling, the four endpoint products and positive divisors. Square roots use integer square root below and the same plus one above. Machin’s identity gives $\pi=16\arctan(1/5)-4\arctan(1/239)$. For arguments below $1/2$ use adjacent alternating sums through powers 31 and 33. Use $\phi=\pi/2+2\arctan(d/(1+\nu))$ or $\pi-2\arctan(\nu/(1+d))$. In Section 8 use $\psi=2\arctan\rho$ or $\pi/2-2\arctan((1-\rho)/(1+\rho))$. Near zero evaluate $A_0=(1+\rho^2)\arctan(\rho)/\rho$ with the quotient enclosed by $1-\rho^2/3+\rho^4/5-\rho^6/7+[0,\rho^8/9]$.

For trigonometric functions reduce the rounded midpoint by a multiple of $\pi/2$ to $[-1,1]$. Evaluate sine through degree 17 and cosine through 16 by interval Horner arithmetic. The first omitted terms have magnitude at most $1/18!<1/B$. Enlarge by one grid unit and the larger half-width by the Lipschitz bound, and rotate by the quadrant. In `trig` one can also bound the derivative by the magnitude of the other function at the midpoint plus the radius. For $0\le x\le1$ use $1-x^2/6\le\operatorname{sinc}(x)\le 1-x^2/6+x^4/120$ or a direct enclosure away from zero.

**Exponential tables in Section 3.** Split the absolute grid index in base $10^4$. On the three basic steps $0<t\le10^{-4}$ use the exponential through degree 9 and that sum plus $2t^{10}/10!$. Form tables of successive powers by outward integer arithmetic on scale $10^{30}$. Multiply the three enclosures and invert with exchanged endpoints for negative arguments. The feedback calculation checks the positive multiplier before use. In the quadrature we round the argument up before using the increasing function, clipping at $D_+$.

**Polynomial replacement.** For (6)–(8) use the degree 19 Taylor polynomials for $T(u)$ and $g(u)=R'(u)$. The coefficients at positive index $j$ are $(-1)^{j+1}(1-(j-1)d)/j!$ and $(-1)^{j+1}(1-jd)/j!$. For $|u|\le2$ both errors are bounded by
$$
 |u|^4\sum_{j=20}^\infty \frac{2^{j-4}}{(j-1)!} < 10^{-12}|u|^4 .
$$
Both the exact and truncated functions have absolute values at most $2e^2<16$ by absolute summation. Thus $|U|,|V|,|R|\le18$ also for the polynomial versions. We verify (6) with a guard of $10^{-6}(u^4+v^4+w^4)$ and (7) with $10^{-6}(u^4+v^4)$ in place of its stated margin. For (8) multiply by $d$, so the fourth-power coefficient $9db^2/(8\alpha)$ becomes $3b^2/4$, and use a guard of $10^{-5}u^4$.

Here are explicit bounds for the replacement losses. In units of $10^{-12}$ times the sum of input fourth powers, each derivative of $F$ has size at most $18\cdot2\cdot7\cdot2^6=16128$. The contribution from $Lg^2U^2$ is at most $3(32\cdot18^2+36\cdot16^2)$. These sum to less than $10^5$ even counting both partial derivatives. In (7) the loss is at most $2+6\cdot36+6\cdot72+6\cdot4$, using the checked bounds on the coefficients. In (8) after multiplication by $d$ the loss is below $10^5$ by $|p^j-q^j|\le j16^{j-1}|p-q|$ for the powers of $g,T$ and $|R|\le18$. All three guards therefore suffice.

**Bernstein verification.** The checker constructs the guarded polynomials exactly with rational coefficients. For the pair write the guarded polynomial as
$$
 A(u+v)^2+(u+v)J+P_4,\qquad
 J=\frac{1-d}{2}\big[u^2-uv+v^2-C(u^2+v^2)\big].
$$
The remainder has state degree at least four. Since $A>0$, either positivity of the original polynomial or positivity of $4A P_4-J^2$ suffices. The latter avoids a zero on the antidiagonal at vanishing scale.

On each orthant write the state variables as $e_i t a_i$ where $e_i$ is the signed endpoint of that side, $0\le t,a_i\le1$, and one $a_i=1$. This covers the box by taking $t$ to be the largest normalized magnitude. By symmetry of the pair only the first anchor is needed there when all signs are traversed. Divide by $t^2$ for the pair and $t^4$ for the completed square and triple. Zero states are covered by continuity. A lower array is obtained by rounding each coefficient down in units $2^{-35}$, since all remaining variables including the interpolation parameter are nonnegative. A coefficient rounded to $-1$ can be charged against the constant term. The scalar test uses the same direct rounding after removal of the fourth power.

Convert each axis to Bernstein form. For $p(x)=a_0+xq(x)$ of degree at most $k$, the Bernstein coefficient of index $i$ is $a_0+(i/k)b_{i-1}(q)$, taking the second term to be zero for $i=0$. Round down at each recurrence. The Bernstein basis is nonnegative and sums to one. Thus strictly positive coefficients prove positivity throughout a box. Otherwise subdivide by de Casteljau’s algorithm at one half, rounding each average down. Both subboxes must pass. The original and completed-square forms use the same subboxes. Failure to resolve within the depth limit aborts.

The symbolic operations use unbounded integers. In signed 64-bit arrays the initial absolute entries are below $2^{60}$ plus at most $2^{40}$ for the charge to the constant. With starting maximum magnitude $B_0$ and degree $n$, intermediate magnitudes at step $k$ of Bernstein conversion are at most $(k+1)B_0$, since the rounded scaling by $i/k$ cannot increase an integer magnitude. The check $(n+1)^2B_0<2^{62}$ protects the multiplication. Every halving checks both initial extrema against $\pm2^{61}$ and cannot increase the maximum absolute value. No machine floating-point operation is used for a sign decision.

**Rectangle geometry.** Use a separate scale $Z=10^{54}$. In `log_ratio` evaluate $2\operatorname{atanh}(v/w)$ for $0\le v/w\le1/3$ by the positive odd series. The downward error in the rounded square is at most two units. In each odd power it is at most three units by induction, so the loss per divided term is at most four. Before the factor two, the omitted tail is at most twice the first omitted power, bounded by the stored power plus three units. For $L$ take $v/w=y/(2+y)$ with $y$ as in Section 10. To enclose $-\log L$, double the two endpoints until the scaled lower endpoint $l$ lies in $(Z/2,Z]$. Evaluate the logarithm there with argument $(Z-l)/(Z+l)$ and the corresponding multiple of $\log 2$. The scaled upper endpoint $h$ changes the result by at most $(h-l)/l$ in real units.

For the upper boundary use
$$
 T_c=\frac{\pi-2\arctan x}{\sqrt{c^2-1}},\qquad x=\sqrt{\frac{c-1}{c+1}} .
$$
Above the half threshold use $\arctan x=\pi/4-\arctan((1-x)/(1+x))$. Integer square root gives width one unit. Changing $x$ by one unit changes the reduced argument by at most two units, and its own division rounds down by at most one. For each exact grid argument in $[0,1/2]$, the alternating sum through degree 51 has 26 terms. Powers from the downward recurrence lose at most three units each. Allow 156 units for all roundings and add the first omitted term bounded above by the stored power divided by 53 plus one unit. The more accurate Machin bound uses 28 terms of each series, one unit per division and the first omitted term. The final division uses a positive lower bound for the denominator.

## 12. Sources, scope and checks

This work builds on the trapping and sector arguments of [andreasfp96-stack, PR 185](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185) and [TheBeems, PR 191](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191), the scaled contact in [woud420, candidate 3456](https://github.com/woud420/left-to-solve-biology/commit/1e0017aecdf7acfff09e44177ae92ed84229b459), the two-delay propagation of [rahmanyoonus, candidate 4801](https://github.com/rahmanyoonus/left-to-solve-biology/commit/a38c2007a48540da7d0f001160b29f47e1021a70) and the invariant-set approach in [mrcoven94, PR 461](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461). See also PRs [391](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391) and [454](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454) for earlier parameter results. Desk checks 6124, 6126 and 6131 concern the earlier finite lists. The present argument extends our [partial certificate 6165](https://github.com/0thomas/left-to-solve-biology/commit/a76bfb9fb9d0dd6b4777b6bb278300bba076149a).

The Fourier and shift arguments build on [jaykobdetar, PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93), [woud420, candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e), our [Mackey–Glass candidate 5876](https://github.com/0thomas/left-to-solve-biology/commit/faee6a15d5a7c946b27ab39f4b0d28222e123b18) and its real-exponent extension cited in Section 8. This adaptation is offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

The central additions are the signed pair inequality, the three-state polynomial estimate, the delay-dependent frequency test in Section 7 and their combination with the decreasing-branch bounds. The table was generated by numerical optimization and rounded to integers. Other implementations by the same author checked the caps by integration with the exponential integral, the frequency tests using Arb series, the state tests with FLINT rational polynomials and a different expansion, and the actual million-box stream using Arb. These checks do not constitute an independent reviewer’s sign-off. The program certifies finite inequalities. The inference to the general result is supplied for mathematical review under the published-theorem route of the problem.

