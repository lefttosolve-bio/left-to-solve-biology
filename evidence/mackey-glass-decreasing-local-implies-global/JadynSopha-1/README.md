# A delay threshold for decreasing Mackey–Glass feedback

**Mathematical candidate for review · 28 December 2026**

Consider the scalar blood-cell production model
$$
x'(t)=-x(t)+\frac{p}{1+x(t-\tau)^n}
$$
with a continuous nonnegative initial history. A longer delay can produce oscillation. The question is whether every history settles to the equilibrium all the way up to the first critical delay of the linearization.

### Proposed result

Let $n\ge7$ be real and $K>0$ solve $K(1+K^n)=p$. Assume $2/3\le q=K^n\le5/4$. Define
$$
c=q^{-1}-1,\qquad b=\frac{2+c}{n},\qquad
\Omega=\sqrt{1-b^2},\qquad H=\frac{\arccos(-b)}{\Omega}.
$$
Then every such history converges to $K$ if and only if $0\le\tau\le T=bH$. Here “only if” means that above $T$ some strictly positive histories fail to converge to $K$. The claim at equality is about attraction.

The range includes **every** $n\ge7$ and $5/3\le p\le9/4$, since $(1+q)q^{1/n}$ increases from below $5/3$ to above $9/4$ across the stated $q$ interval. For the [Left to Solve question](https://lefttosolve.com/biology/p/mackey-glass-decreasing-local-implies-global), $p=2$, $n=20$, so $K=1$, $b=1/10$ and
$$
T=\frac{\arccos(-1/10)}{\sqrt{99}}
\in [0.167938175462350165,\ 0.167938175462350166].
$$
The lower endpoint alone gives an explicit rational delay above the site's prior bound of approximately $0.158294$.

### Scope and credit

The motivation is [Liz and Röst, Example 2 and Conjecture 1(a)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf). Earlier project work includes [jaykobdetar, PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93) and [0thomas, PR 506](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/506). The complete-trajectory, Fourier, cutoff and expanding-cone arguments below build on PR 506. The shift draws on [discussion notes 3410 and 6059](https://lefttosolve.com/api/desk/board?problem=mackey-glass-decreasing-local-implies-global) by woud420 and 0thomas. [0thomas, supplement 6111](https://github.com/0thomas/left-to-solve-biology/blob/8d77730a354d32ea543101f4572b9aa8676e0769/notes/mackey-glass-decreasing-local-implies-global/0thomas-3.md) already claims all positive powers for $p=2$.

The proposed extension here varies $p$. It uses a shift bound on the state itself and a weighted cubic term that compensates for asymmetry when $K$ varies. The computation verifies specific inequalities. The analytical proof requires independent review.

## 1. Reduction to bounded complete solutions

The derivative of the feedback at $K$ is $-1/b$. Put $D=\tau/b$ and $z(t)=(x(bt)/K-1)/b$. Direct substitution gives
$$
z'(t)=-bz(t)-F(z(t-D)),\qquad R(z)=z-F(z),
$$
$$
F(z)=1-\frac1{L(z)},\qquad
L(z)=1+\frac{(1+bz)^{(2+c)/b}-1}{2+c}.
$$
For $z\ge-1/b$ we have $-q\le F(z)\le1$. The function $F$ is strictly increasing, $F(0)=0$ and $F'(0)=1$. Here $-1/5\le c\le1/2$ and $0<b\le5/14<0.36$.

The method of steps and variation of constants give a unique nonnegative solution and $x(t)\le p+x(0)e^{-t}$ for $t\ge0$. For zero delay the vector field points toward $K$ on either side, giving convergence directly. Fix $0<D\le H$.

If convergence failed, there would be $t_i\to\infty$ with $|z(t_i)|$ bounded below by a positive constant. The translates $z(t_i+\cdot)$ are eventually uniformly bounded with bounded derivatives on each compact interval. A diagonal Arzelà–Ascoli argument and passage to the integrated equation give a bounded solution on the whole real line, still in the physical domain and nonzero at zero. Thus it suffices to exclude every nonzero bounded complete solution in that domain.

### A common range for the nonlinearity

A bounded complete solution satisfies
$$
z(t)=-\int_{-\infty}^t e^{-b(t-s)} F(z(s-D))\,ds .
$$
If $z(t)\ne0$, there must be a last preceding zero. Otherwise the entire past has the same strict sign as $z(t)$, contrary to the integral. During the first $D$ units after that zero the forcing lies in $[-1,q]$. During any remaining time up to $t$ it opposes the current sign. Consequently
$$
-A\le z(t)\le qA,\qquad A=\frac{1-e^{-bH}}b<\frac85 .
$$
Section 5 checks the strict inequality. In particular $-8/5\le z\le2$ and $(1+c)z\le8/5$. This range also contains the segment between each allowed value and zero, as needed when cutting off a solution.

## 2. A frequency inequality up to the endpoint

For real $v\in H^1(\mathbb R)$ put $Bv(t)=v(t)+bv(t+D)+v'(t+D)$. A complete solution satisfies $Bz=R(z)$ pointwise. Write $E=(b+iw)e^{iwD}$, so the symbol of $B$ is $1+E$. With $j=(1+b)/(b+H)$ we need
$$
\begin{aligned}
Q(w,D)&=|1+E|^2-(1+b)\Re(1+E)+jw\Im E\\
&=w^2-b(1-b)+(1-b)\Re E+jw\Im E\ \ge0.
\end{aligned}
$$
Use evenness to take $w\ge0$. Set $W^2=1/(1-j^2)-b^2$, $\eta=1-b-bj$. Section 5 verifies $0<j<1$, $W>\Omega$, $W^2>b(1-b)$, $\eta>0$ and $H>j/(1-b)$. For $w\ge W$ the positive term $w^2-b(1-b)$ dominates the oscillatory part because the difference of their squared magnitudes, using the latter's maximum amplitude, is
$$
[w^2-b(1-b)]^2-(b^2+w^2)[(1-b)^2+j^2w^2]
=w^2[(1-j^2)(w^2+b^2)-1]\ge0 .
$$

For $0\le w\le W$ the oscillatory part equals its amplitude times the cosine of
$$
\phi_D=wD+\arctan(w/b)-\arctan(jw/(1-b)).
$$
It has $0\le\phi_D\le\phi_H$ by $\eta>0$. The derivative of $\phi_H$ is positive by $H>j/(1-b)$. At $W$ the arctangent difference is $\arctan r$ with $r=W\eta/[b(1-b)+jW^2]$. Concavity gives $\phi_H(W)\le HW+\pi/4+(r-1)/2<\pi$, checked in Section 5. Hence $Q(w,D)\ge Q(w,H)$.

Put $u=(wH)^2$, $U=(WH)^2$. Expanding the sine and cosine gives
$$
\frac{Q(w,H)}{w^2}=1+\sum_{m\ge0}\frac{(-1)^m u^m A_m}{(2m)!},\qquad
A_m=j-\frac{\eta H}{2m+1}-\frac{b(1-b)H^2}{(2m+1)(2m+2)} .
$$
This series extends to $u=0$. For $m\ge2$ the coefficients $A_m$ increase from $A_2>0$ to $j$. In the second derivative the absolute ratio of successive terms is
$\frac{m+1}{m-1}\frac{u}{(2m+1)(2m+2)}\frac{A_{m+1}}{A_m}$.
It is below one for $u>0$ by $UA_3<10A_2$ and $Uj<28A_3$ for the first and all later ratios respectively. Thus the series defines a convex function. At $w=\Omega$, $D=H$, one has $E=-1$, $\partial_w E=-\Omega-i(b+H)$. Both $Q$ and $\partial_w Q$ vanish there. Convexity proves the claim, with $Q(0,D)=0$ directly.

## 3. Pairing a state with a shifted state

Let $\theta=\arccos(b)/\Omega$, $\ell=D+\theta$, and $Sv(t)=v(t-\ell)$. Then
$$
\|(I+S)v\|_2\le C\|Bv\|_2,\qquad C=\frac{2}{1+b}.
$$
To see this, solve the forced oscillator equation for $e^{iwt}$ with initial data $(1,iw)$ and frequency $\Omega$. Since $\cos(\Omega\theta)=b$ and $\sin(\Omega\theta)=\Omega$,
$$
e^{iw\theta}-(b+iw)=(\Omega^2-w^2)
\int_0^\theta e^{iwr}\frac{\sin(\Omega(\theta-r))}{\Omega}\,dr .
$$
The sine kernel is nonnegative with integral $1/(1+b)$. Put $h=b+iw$, $\rho=|h|$, $e=e^{iw\theta}$. Thus $|e-h|\le C|1-\rho^2|/2$. Now $C^2(1+\rho^2)-2\ge0$ by $\rho\ge b$, and
$$
[C^2(1+\rho^2)-2]^2-4|C^2 h-e|^2
=C^2\big[C^2(1-\rho^2)^2-4|h-e|^2\big]\ge0 .
$$
Expanding both squares, this implies $C^2|1+h e^{iwD}|^2\ge |1+e^{iw\ell}|^2$ since the difference is at least $C^2(1+\rho^2)-2-2|C^2h-e|$. Apply Plancherel.

### Compensating for the quadratic term in the feedback

Choose $(k,d)$ once per trajectory. Either adjacent choice works on a shared boundary.
$$
(k,d)=
\begin{cases}
(3/5,3/2) & c\le1/4,\ b\le1/8,\\
(4/5,3/2) & c\le1/4,\ b\ge1/8,\\
(11/20,4)& c\ge1/4.
\end{cases}
$$
Write $a=(b-c)/2$, $\lambda=k(1+b)/2$, $g=(1+k)/(1+b)$ and
$$
P(z)=\frac{z^2}{1+dz^2},\quad \Phi(z)=zP(z),\quad
J=\frac{9a^2}{8\lambda}+\frac1{1000}.
$$
The nonlinear certificate in Sections 5 and 6 proves throughout the range in Section 1 that
$$
U_0(z):=zR(z)-gR(z)^2\ \ge\ a\Phi(z)+JP(z)^2. \tag{1}
$$
The cubic term can have either sign. Pairing two times lets us control it with the shift inequality and keep a strictly positive fourth-order term.

## 4. Why no oscillation can persist

For any $x,y$ the sum $\Phi(x)+\Phi(y)$ equals
$$
(x+y)\frac{x^2-xy+y^2+dx^2y^2}{(1+dx^2)(1+dy^2)} .
$$
Its magnitude is at most $\tfrac32|x+y|(P(x)+P(y))$ by $2|xy|\le x^2+y^2$. Completing the square in $|x+y|$ costs at most
$9a^2(P(x)+P(y))^2/(16\lambda)$, bounded by $9a^2(P(x)^2+P(y)^2)/(8\lambda)$. Thus (1) gives
$$
U_0(x)+U_0(y)+\lambda(x+y)^2\ge
\frac{P(x)^2+P(y)^2}{1000}. \tag{2}
$$

### Applying the inequalities to a complete trajectory

For $M>10$ let $v=\chi_M z$, where $\chi_M=1$ on $[-M,M]$ and decreases linearly to zero over one unit at both ends, remaining zero outside. Write
$$
\delta_M=\sup_{||t|-M|\le8}|z(t)|,\qquad e_M=Bv-R(v).
$$
The error vanishes unless $||t|-M|\le 1+D$. On these strips $v,v',R(v),Bv,e_M$ are all $O(\delta_M)$ almost everywhere. Indeed the equation for $z'$ only needs values within an additional $D$ of the strips, $1+2D<8$, and $F,R$ vanish at zero and are Lipschitz on the band. Constants may depend on the parameters, independently of $M$.

With integrals over the real line, Section 2 and Plancherel give
$$
0\le\int\big[(Bv)^2-(1+b)vBv+jv'Bv\big].
$$
Substituting $R(v)+e_M$ for $Bv$ incurs an error $O(\delta_M^2)$ because the strips have bounded length. The integral of $v'R(v)$ vanishes by taking a primitive. Therefore
$$
\int\left(vR(v)-\frac{R(v)^2}{1+b}\right)\le O(\delta_M^2).
$$
Conversely integrate (2) with $x=v(t)$, $y=Sv(t)$ and divide by two. The added shift term is at most $\lambda C^2\|Bv\|_2^2/2$. Since $\lambda C^2/2=k/(1+b)$, replacing $\|Bv\|_2^2$ by $\int R(v)^2+O(\delta_M^2)$ gives a lower bound of $\int P(v)^2/1000-O(\delta_M^2)$ for the same integral.

Thus $\int_{-M}^M z^4\le C_1\delta_M^2$ for a fixed $C_1$, since $1+dz^2$ is bounded. First, boundedness yields $z\in L^4(\mathbb R)$. Uniform continuity then gives $z(t)\to0$ at both ends, since repeated separated excursions would have infinite fourth-power integral. Now $\delta_M\to0$, so the same estimate forces $z\equiv0$. This proves attraction including equality.

## 5. Reproducing the interval certificate

Run **python3 -I -S run.py** with Python 3.12 and assertions enabled. Only the standard library is used. The final line gives the enclosure in claim.json. Every interval has integer endpoints in units of $10^{-24}$. Products take extrema over corners, squares include zero when necessary, and reciprocals require strict positivity. Lower and upper operations use floor and ceiling. The integer square root brackets each scaled root between its floor and the next integer.

### Frequency and range checks

The routine check_frequency covers $[0,0.36]$ with 360 closed intervals of width $1/1000$. It tests every scalar condition in Section 2, including the three inequalities controlling convexity. It uses
$$
H=\big(\pi/2+2\arctan(b/(1+\Omega))\big)/\Omega,\qquad
\pi=16\arctan(1/5)-4\arctan(1/239).
$$
For each arctangent the argument lies in $[0,1/2]$. The alternating series through degree 89 has error at most $2^{-91}/91<10^{-24}$. The program adds one unit on each side. It verifies $H<3$, $bH<1$ and
$$
A\le H\sum_{r=0}^{10}\frac{(-bH)^r}{(r+1)!}<8/5
$$
by the alternating exponential expansion. At $b=1/10$ it rounds $bH$ outward to 18 decimal places.

### Nonlinear checks

For each parameter slab in Section 3 start with $z\in[-8/5,2]$. Bisect closed boxes until proved or strictly outside $7b\le2+c$, $(1+c)z\le8/5$. An unresolved box at the width guard raises an error. The three traversals visit 2,177, 5,403 and 2,919 boxes, including splits and exclusions.

Write $L=\sum d_i z^i$. Here $d_0=d_1=1$ and $d_{i+1}=d_i(2+c-ib)/(i+1)$ for $i\ge1$, with the continuous exponential limit at $b=0$. From $i=20$ onward $|z(2+c-ib)|/(i+1)\le0.72$, so the tail from degree 20 is at most $4|d_{20}||z|^{20}$ in magnitude.

For $|z|\ge1/2$, enclose $L$ by opposite corners. It increases in $z,c$ and decreases in $b$. Indeed $s=\log(1+bz)/b$ decreases in $b$ by concavity, and $L-1=(e^{(2+c)s}-1)/(2+c)$ increases with $s$ and with $2+c$ by convexity of the exponential. Enclose $X=R/z$ and minimize the concave $X-gX^2$ at interval endpoints, then compare to $az/(1+dz^2)+Jz^2/(1+dz^2)^2$.

## 6. Cancellation near zero and sharpness

For $|z|\le1$ the alternative test evaluates the removable quotient
$$
V=\frac{R-az^2}{z^3}=\frac{(z-1-az^2)L+1}{Lz^3}.
$$
The numerator coefficients through degree two vanish since $d_2=1-a$. With the degree-19 polynomial for $L$, the divided numerator has coefficients $d_{i+2}-d_{i+3}-ad_{i+1}$ for $0\le i\le18$, taking $d_{20},d_{21}$ as zero **only in this polynomial**. Add the omitted tail divided by $z^3$, bounded by $4|d_{20}||z|^{17}$, multiplied by $z-1-az^2$. Also include the original tail in $L$. The code tests (1) after division by $z^4$ via
$$
V-g(a+zV)^2+\frac{adz}{1+dz^2}-\frac{J}{(1+dz^2)^2}>0 .
$$
At zero (1) holds by equality. The two tests overlap, so either can certify a box.

### Above the threshold

Fix $D>H$. The function $w(u)=\sqrt{e^{-2Du}-(u+b)^2}$ decreases from $\Omega$ to zero on its nonnegative real domain for $u\ge0$. The phase $Dw(u)+\arctan(w(u)/(u+b))$ starts above $\pi$ and ends at zero. At a crossing, $\mu=u+iw(u)$ satisfies $\mu+b=-e^{-D\mu}$ with $u>0$.

On the open set of continuous histories $v>-1/b$ over $[-D,0]$ the time-$D$ map is
$$
(\mathcal T v)(s)=e^{-b(s+D)}v(0)-\int_{-D}^s e^{b(r-s)}F(v(r))\,dr .
$$
This map preserves the open set and is continuously differentiable. Its derivative at zero is compact by equicontinuity, and $e^{\mu s}$ gives the complex multiplier $e^{D\mu}$ of modulus greater than one.

Split the real space by compact-operator spectral projections into a nonzero finite-dimensional unstable space (all moduli above one) and its invariant complement. Choose $1<\beta<\alpha$ below the smallest unstable modulus. Equivalent norms give expansion at least $\alpha$ on the unstable part and operator norm at most $\beta$ on the complement. Indeed for the restrictions $A_u,A_c$ take suprema over $m\ge0$ of $\alpha^m\|A_u^{-m}x\|$ and $\beta^{-m}\|A_c^m y\|$, finite by the spectral radius formula. Use the maximum product norm.

## 7. Why some histories fail to converge

Take a small closed ball about zero within the open set, where the nonlinear remainder of $\mathcal T$ has Lipschitz constant $\epsilon<(\alpha-\beta)/2$. For a difference $(x,y)$ with $\|x\|\ge\|y\|$, the next unstable component has norm at least $(\alpha-\epsilon)\|x\|$ and the other at most $(\beta+\epsilon)\|x\|$. Thus the cone of such differences is invariant while both orbits stay in the ball. Nonzero differences in this cone expand by a factor above one.

Let $G$ consist of histories whose iterates, including the initial history, stay in the ball. It is relatively closed and cannot contain two distinct points with difference in the cone. To transfer this property to earlier times, we need dense derivative range.

For every strictly admissible history $v$, the range of $\mathcal T'(v)$ contains each continuously differentiable $W$ satisfying
$$
W'(0)+bW(0)=-F'(v(0))W(-D).
$$
Indeed $F'(v)>0$ throughout the history. Use the input $h=-(W'+bW)/F'(v)$, which has $h(0)=W(-D)$, and differentiate the integral formula. Such $W$ are dense in the uniform norm. Approximate by a polynomial and correct its derivative at zero with a multiple of $s(1+s/D)^N$. This term has zero endpoint values, derivative one at zero and norm tending to zero. Thus every iterate has dense derivative range by the chain rule and continuity of the factors.

If $(\mathcal T^m)^{-1}G$ contained an open ball, at its center one could choose a direction whose image under the derivative of $\mathcal T^m$ lies strictly inside the cone. A small nonzero step would then give two points of $G$ with a forbidden difference. Every such preimage is therefore closed relative to the open set and nowhere dense there. By the Baire category theorem their countable union cannot cover that open set. Every convergent solution tending to zero in the shifted variable would eventually have all its histories in the ball. Hence some strictly positive initial histories in the original variables fail to converge to $K$.

### Review boundary

The program checks the finite inequalities and the decimal enclosure. The trajectory reduction, Fourier identities, pairing argument and above-threshold reasoning are mathematical arguments for a reviewer to inspect. This draft makes no claim of priority, formal Lean verification or empirical validation.
