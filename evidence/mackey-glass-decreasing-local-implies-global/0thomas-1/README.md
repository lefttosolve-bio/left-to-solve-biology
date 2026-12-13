# An exact delay dichotomy for the decreasing Mackey–Glass equation

For the specific equation in [Liz & Röst, Example 2 and Conjecture 1(a)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf), set

$$
 x'(t)=-x(t)+\frac{2}{1+x(t-h)^{20}},\qquad
 \omega=\sqrt{99},\qquad T=\frac{\arccos(-1/10)}{\omega}.
$$

**Claim.** For continuous nonnegative histories, convergence to 1 from every history holds **if and only if** $0\le h\le T$.

* On this closed interval the attraction is uniform over delays and over histories bounded by any fixed constant. The equilibrium is also Lyapunov stable, including at the critical delay, where the linearization has imaginary roots.
* For **each** $h>T$, including later imaginary-root crossings, the nonconvergent histories contain a dense countable intersection of open sets in the nonnegative history space. The proof uses differences of solutions and the dense range of the derivative of the time-$h$ map. Linear instability alone would leave a gap.

Thus $T$ is the largest delay itself, as well as the end of the first interval of attraction. The certificate encloses it in a rational interval of width $10^{-64}$. All statements concern this scalar mathematical model.

**Relation to existing work.** [PR 93 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93) treats $h<T$ with a Fourier multiplier. [Candidate 3410 by woud420](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e) uses a half-period shift and cutoffs through equality and constructs a branch just above $T$. I use both ideas. The new choice of multiplier coefficient, 11, creates an extra zero at frequency zero. Dividing it out gives a convexity proof with no frequency grid. Bounding the combined nonlinear expression on the full one-excursion interval removes the iterative trapping calculation. The argument on the other side covers every larger delay. No uniqueness or stability of periodic orbits is asserted.

## 1. Reduce to bounded complete trajectories

Write $y=x-1$, $g(u)=2/(1+(1+u)^{20})-1$ and $R(u)=10u+g(u)$. We have

$$
 y'+y=g(y(t-h)),\qquad |g|\le 1,\qquad ug(u)\le0\quad(u\ge-1).
$$

The method of steps (an ODE if $h=0$) and variation of constants give a global solution with $0\le x(t)\le 2+x(0)e^{-t}$. A strictly positive history stays strictly positive.

For $h\in[0,T]$ it suffices to show that every bounded solution defined for all real times with $x\ge0$ is constant. Indeed, failure of uniform attraction would give delays $h_n\to h$ after extraction, uniformly bounded initial histories and times $t_n\to\infty$ with $|y_n(t_n)|$ bounded below by a positive constant. The translates by $t_n$ are uniformly bounded and equicontinuous on each fixed compact interval for large $n$ by the equation. Diagonal compactness gives local uniform convergence along a subsequence. Passing to the integral equation, including the varying shifts, gives a bounded complete solution nonzero in $y$ at zero. Pointwise-in-time uniform attraction also gives uniform attraction in the segment supremum norm since $h\le T$. Uniform Lyapunov stability follows by combining this result on a fixed bounded neighborhood with finite-time continuous dependence: if $L$ bounds $|g'|$ on the relevant compact range, the running supremum of $|y|$ up to time $t$ is at most $\|y_0\|_\infty e^{(1+L)t}$ by Grönwall.

For a bounded complete solution, if $y(t)\ne0$ it has a last zero $s<t$. Otherwise it would have constant strict sign throughout its past, contradicting
$y(t)=\int_{-\infty}^t e^{r-t}g(y(r-h))\,dr$.
Over the first delay after $s$, the forcing bound gives $|y|\le1-e^{-h}$. From $s+h$ until the next zero the forcing opposes the sign, so $|y|$ cannot increase. Consequently

$$
 |y(t)|\le 1-e^{-T}<a=31/200.
 \tag{1}
$$

The strict bound uses $T<H=21/125$ and $1-e^{-H}\le H-H^2/2+H^3/6$. This argument includes zero delay.

## 2. A frequency inequality with an extra zero

For $0\le h\le T$ let

$$
 \mathcal B_h v(t)=10v(t)+v(t+h)+v'(t+h),\qquad
 B=10+E,\quad E=(1+iw)e^{iwh},\qquad j=\frac{11}{1+100T}.
$$

With modes $e^{iwt}$ the symbol is $B$. We need the following inequality for all real $w$:

$$
 Q(w,h)=|B|^2-11\operatorname{Re} B+jw\operatorname{Im} B
       =w^2-9+9\operatorname{Re} E+jw\operatorname{Im} E\ \ge 0.
 \tag{2}
$$

By evenness take $w\ge0$. The exact checks below use $8/13<j<5/8$ and $31/10<\pi<63/20$.

**High frequencies.** For $w\ge13$, $w^2-9>0$ dominates the phase-dependent term by Cauchy–Schwarz, since

$$
 (w^2-9)^2-(1+w^2)(81+j^2w^2)
 =w^2\big[(1-j^2)w^2-99-j^2\big]>0.
$$

**Low frequencies.** The phase-dependent term is a positive amplitude times
$\cos(\arctan w+wh-\arctan(jw/9))$.
The angle is nonnegative, increases with $h$ for $w>0$, and at $h=T$ is increasing in $w$ because $T>j/9$. Even at $w=13,h=T$ it is below $\pi$. Indeed with $z=8/9$ we have

$$
 13T-\arctan(13j/9)<13H-(z-z^3/3)<31/20<\pi/2.
$$

Thus it suffices to prove (2) at $T$ on $[0,13]$.

**Convexity after division.** At $w=0$ we have $Q(0,T)=0$. For $w>0$ put $u=T^2w^2$. Expanding the sine and cosine in
$Q(w,T)=w^2-9+(9+jw^2)\cos(wT)-(9-j)w\sin(wT)$ gives

$$
 F(u)=\frac{Q(w,T)}{w^2}
 =1+\sum_{m\ge0}\frac{(-1)^m u^m}{(2m)!}A_m,\qquad
 A_m=j-\frac{(9-j)T}{2m+1}-\frac{9T^2}{(2m+1)(2m+2)}.
$$

For $m\ge2$ the coefficients increase from $A_2>j/2$ toward $j$. For $0<u\le (13T)^2<5$ the second derivative series alternates from a positive term, with successive absolute ratios

$$
 \frac{m+1}{m-1}\frac{u}{(2m+1)(2m+2)}\frac{A_{m+1}}{A_m}
 <\frac{3\cdot5\cdot2}{5\cdot6}=1,\qquad m\ge2 .
$$

So $F''>0$, also at zero by its constant term. At $w=\omega$, $h=T$, we have $E=-10$ and
$\partial_w E=-\omega/10-i(1/10+10T)$.
It follows directly from the first expression in (2) and the definition of $j$ that $Q=\partial_w Q=0$ there. Thus $F$ has a stationary zero at $99T^2$ and is nonnegative throughout the required range.

We also use the shift $Sv(t)=v(t-\pi/\omega)$. For any real $v\in H^1(\mathbb R)$, Plancherel gives

$$
 \|(I+S)v\|_2\le\frac7{20}\|\mathcal B_h v\|_2 .
 \tag{3}
$$

In fact $|1+e^{-iw\pi/\omega}|\le(\pi/\omega)\,||w|-\omega|$ by the Lipschitz bound at the nearer critical frequency. By convexity of $r\mapsto\sqrt{1+r^2}$ on $r\ge0$, the secant between $|w|$ and $\omega$ has slope at least the slope $9/\omega$ from 0 to $\omega$. Hence
$|B|\ge|\sqrt{1+w^2}-10|\ge(9/\omega)\,||w|-\omega|$, and $\pi/9<7/20$.

## 3. Combined nonlinear bound

On the entire interval $[-a,a]$ the program proves

$$
 |R(y)|\le28y^2,\qquad
 yR(y)-R(y)^2/11\ge5y^3+75y^4 .
 \tag{4}
$$

Put $D=1+(1+y)^{20}$, $M=((10y-1)D+2)/y^2$, $V=(M-5D)/y$.
The divisions are exact polynomial cancellations including at zero, so $R=y^2M/D$ and $R-5y^2=y^3V/D$. The three polynomials checked for positivity are

$$
 28D+M,\qquad 28D-M,\qquad 11DV-M^2-825D^2 .
$$

For each polynomial $P$ of degree $n$ the checker forms
$[200(1+z)]^n P(31(z-1)/(200(z+1)))$
by homogeneous Horner evaluation. All coefficients are strictly positive integers. This proves positivity on $[-a,a)$ by $0\le z<\infty$ and at $a$ by the leading coefficient. In particular no mesh resolution or floating-point evaluation is involved.

## 4. Elimination of bounded complete solutions other than the equilibrium

Take a bounded complete solution and $L>3$. Extend its restriction to $[-L,L]$ linearly to zero at $-L-1,L+1$ and by zero farther out. Denote the resulting $H^1$ function by $v$ and write

$$
 I=\int_{\mathbb R}v^4,\qquad
 d_L=\sup_{\left||t|-L\right|\le 2}|y(t)|,\qquad e=\mathcal B_h v-R(v).
$$

The equation shifted forward by $h$ makes $e=0$ on $[-L,L-h]$. The remaining support is contained in $[-L-1-h,-L]\cup[L-h,L+1]$. On these two intervals $|v|,|v'|,|e|\le C d_L$ almost everywhere, with $C$ independent of $L$. This follows from the linear ramps and the equation, since $h<1/2$, $g(0)=0$ and $g$ is Lipschitz on the band (1). Thus $\|e\|_2\le C d_L$ and
$\|\mathcal B_h v\|_2\le28\sqrt I+C d_L$.

The half-period shift controls the cubic term. Writing $b=Sv$ and using (3),

$$
 2\left|\int v^3\right|
 =\left|\int(v+b)(v^2-vb+b^2)\right|
 \le3\sqrt I\,\|v+b\|_2
 \le3\sqrt I\,\frac7{20}(28\sqrt I+C d_L).
 \tag{5}
$$

Integrate (2) against $|\widehat v|^2$ using unitary Fourier normalization. The mixed term has the indicated sign since $\operatorname{Re}(B\overline{iw})=w\operatorname{Im} B$. Also $\int R(v)v'=0$ by a primitive and compact support. All terms containing $e$ cost at most $C d_L^2$ by the support bounds. Equations (4) and (5) now give

$$
 \begin{aligned}
 0&\le \|\mathcal B_hv\|_2^2-11\int v\mathcal B_hv+j\int v'\mathcal B_hv\\
  &\le -11\left(75 I+5\int v^3\right)+C d_L^2\\
  &\le -11\left(75-5\cdot\frac32\cdot\frac7{20}\cdot28\right)I
          +C d_L\sqrt I+C d_L^2 .
 \end{aligned}
$$

The remaining coefficient inside parentheses is $3/2>0$. Absorbing the mixed term gives

$$
 \int_{-L}^L |y|^4\le I\le C d_L^2 .
 \tag{6}
$$

First, $d_L$ is bounded, so $y\in L^4(\mathbb R)$. Its bounded derivative then implies $y(t)\to0$ at **both** ends of the line: otherwise there would be disjoint intervals of fixed positive length on which $|y|$ stays bounded below. Hence $d_L\to0$. Applying (6) a second time gives $y\equiv0$. Section 1 proves uniform global attraction and stability.

## 5. Why attraction fails at every larger delay

Fix any $h>T$. Work in the real Banach space $X=C([-h,0])$ with positive histories represented by the open set $U=\{v:\min v>-1\}$ in the $y$ variable. The time-$h$ map $P:U\to U$ is

$$
 (Pv)(s)=e^{-(s+h)}v(0)+\int_{-h}^s e^{r-s}g(v(r))\,dr .
$$

It is continuously Fréchet differentiable. Its derivative applied to $q$ replaces $v(0)$ by $q(0)$ and $g(v(r))$ by $g'(v(r))q(r)$. In particular $L=DP(0)$ is compact by the uniform $C^1$ bound on the image of the unit ball.

**An expanding spectral subspace.** Put $b(a)=\sqrt{100e^{-2ha}-(1+a)^2}$ for $a\ge0$ up to the unique zero of the radicand. The continuous function $hb(a)+\arctan(b(a)/(1+a))$ goes from $h\omega+\arctan\omega>\pi$ to 0. At an interior point it equals $\pi$. The modulus and phase then give
$\lambda+1=-10e^{-h\lambda}$ for $\lambda=a+ib(a)$ with $a>0$. Substituting $q(s)=e^{\lambda s}$ in the complexified derivative gives eigenvalue $e^{h\lambda}$ of modulus greater than one.

By the spectral decomposition of compact operators, split $X=E\oplus Y$ into the nonzero finite-dimensional spectral subspace for moduli greater than one and the remaining invariant subspace (use conjugate pairs for the real splitting). Unit-modulus eigenvalues, if any, go into $Y$. Choose $1<\beta<\alpha$ below the smallest unstable modulus. Use equivalent norms on the two subspaces,

$$
 \|u\|_E=\sup_{n\ge0}\alpha^n\|(L|_E)^{-n}u\|_\infty,\qquad
 \|v\|_Y=\sup_{n\ge0}\beta^{-n}\|L^n v\|_\infty ,
$$

and their maximum on $X$. The spectral radius formula makes both suprema bounded by constants times the original norm. Consequently $L$ expands $E$ by at least $\alpha$ and has norm at most $\beta$ on $Y$.

**A set with no expanding secants.** Choose a small closed ball $B_0$ about zero in this norm, inside $U$, on which $P-L$ is Lipschitz with constant $\varepsilon<(\alpha-\beta)/2$. For a difference $u+v\ne0$ of two points in the ball with $\|u\|_E\ge\|v\|_Y$, the image difference has $E$ part of size at least $(\alpha-\varepsilon)\|u\|_E$ and $Y$ part of size at most $(\beta+\varepsilon)\|u\|_E$. The cone of such differences is preserved, and distances in it strictly expand by a fixed factor greater than one. Therefore the relatively closed set
$K=\bigcap_{m\ge0}P^{-m}(B_0)$
has no two distinct points with difference in that cone.

**Pulling the conclusion back.** For each $v\in U$, $DP(v)$ has dense range. Indeed $g'(v(s))$ is nowhere zero. Every $w\in C^1([-h,0])$ satisfying

$$
 w'(0)+w(0)=g'(v(0))w(-h)
$$

is an output, by taking $q=(w'+w)/g'(v)$, so $q(0)=w(-h)$. Such $w$ are dense: approximate first by a polynomial, then correct its derivative at zero without changing either endpoint value by adding a multiple of $s(1+s/h)^N$, whose derivative at zero is 1 and whose supremum tends to zero. A finite composition of bounded linear maps with dense range still has dense range, so $D(P^n)(v)$ has dense range for every $n\ge0$.

Each $P^{-n}(K)$ is relatively closed with empty interior in $U$. Otherwise at an interior point some direction would map under the derivative of $P^n$ into the open strict cone $\|u\|_E>\|v\|_Y$. Small positive steps in that direction would give two distinct points of $K$ with a forbidden difference. Every history converging to the equilibrium belongs to $\bigcup_{n\ge0}P^{-n}(K)$, since its segments eventually stay in $B_0$. By Baire's theorem the complement is dense and is a countable intersection of open sets. Each of these open dense subsets of $U$ is also open and dense in the space of nonnegative histories, since $U$ is open and dense in that space. This completes the dichotomy.

## 6. Reproduction and error analysis

Run `python3 -I run.py` with the Python standard library. The calculation takes less than a second locally. It checks all numerical inequalities above with unbounded integers and exact fractions. The rational interval in `claim.json` bounds $T$ itself. The analytical implications in Sections 1–5 require mathematical review.

For $q>1$ define $S(q)=\sqrt q\arctan(1/\sqrt q)$. In the series $\sum_{m\ge0}(-1)^m/((2m+1)q^m)$ the first 60 terms give a lower bound and adding term 61 gives an upper bound. Use Machin's identity $\pi=16S(25)/5-4S(239^2)/239$ and

$$
 T=\frac{\pi}{2\sqrt{99}}+\frac{S(99)}{99}.
$$

The latter follows from $\arccos(-1/10)=\pi/2+\arctan(1/\sqrt{99})$. The square root is bounded by an integer square root at scale $10^{80}$ with both squared endpoints checked. The program rounds the final lower endpoint down and the upper endpoint up at scale $10^{64}$ and verifies that the two integers are consecutive. The other scalar tests are rational comparisons, including $A_2>j/2$ by substituting the lower bound on $j$ and the upper bound on $T$ into $A_2-j/2$.

Developed with OpenAI Codex. Builds on jaykobdetar-1 (PR 93) and woud420-1 (desk candidate 3410, review 5230). See the linked sources above for the separate earlier arguments. The code and write-up here are new.
