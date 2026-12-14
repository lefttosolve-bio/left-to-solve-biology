# Nicholson global attraction up to and including first Hopf for every $c>1$

Route (b) for `nicholson-blowflies-smith-conjecture`, contribution `mrcoven94-9`. Normalize time by the death rate. Write $c=\log(p/\delta_{\rm death})-1$, $K=1+c$, $\tau=\delta_{\rm death}h$, $r=1/c$ and $s=c\tau$.

**Claim.** For every $c>1$, every continuous nonnegative initial history other than the identically zero history gives a solution converging to $K$ whenever
$$
0<\tau\le T(c)=\frac{\arccos(-1/c)}{\sqrt{c^2-1}},\qquad
0<s\le H(r)=\frac{\arccos(-r)}{\sqrt{1-r^2}} .
$$
The two inequalities are equivalent. The final stability argument also gives Lyapunov stability, including at the first imaginary-root value. We make no claim here about rates of convergence or the dynamics beyond this boundary.

The predecessor `mrcoven94-8` covered $c\ge2$. The new proof for $1<c\le2$ pairs the state at two times separated by half a period of a related critical linear equation. The sum of these states vanishes on its critical sinusoid. A quadratic integral involving the nonlinear remainder and its time derivative has opposite bounds in time and frequency. These force fourth-power integrability on the tail. The argument covers the unbounded delay limit with no positive lower cutoff on $c-1$. In particular $L(c)\sim(c-1)/2$ tends to zero, so $-\log L(c)$ diverges only logarithmically, while $T(c)\sim\pi/\sqrt{2(c-1)}$.

## Finite area

Only finite rational rectangles with disjoint interiors in $(c,\tau)$ count. Each lies strictly above the Liz–Tkachenko–Trofimchuk (LTT) delay bound and strictly below Hopf. The proof of attraction covers additional area, including the entire boundary. No infinite tail enters the count.

| $c$ interval | Rectangles | Exact area |
|---|---:|---:|
| $1+10^{-16}$ to 2 | 22,321 | 1.5197220882174216764514801736830214411 |
| 2 to 500 | 4,352 | 0.5698885018108017228645110942303628728 |
| 500 to $500\cdot2^{250000}$ | 134,217,728,000,000 | 12268.06312932635123121313065923449583351612091064453125 |

The exact area through 500 is **2.0896105900282233993159912679133843139**. The total for all 134,217,728,026,673 rectangles is **12270.15273991637945461244665050240921783002091064453125**. Both increase by **0.1286412761036288273115431943069143139** over `mrcoven94-8`. The grid through 500 is new. The dyadic families beyond 500 are unchanged.

Run `python -I run.py` in Python 3.12. All verification uses standard library integer and rational arithmetic. Both optimized modes are rejected. The last line reports the area as two identical rational strings. The inherited part checks 50 small-trajectory intervals, 2,446 signed profile tests and 802 weighted cells. Only the first 17 of the predecessor's weighted bands are needed.

With only the staged `run.py` mounted read-only in the offline image `lts-biology-run:ba0c7bb96b07` on one CPU, `python -I run.py` finished in 155.07 seconds. Output was 1,265 bytes. Its final line matched `claim.json` byte for byte. Both `-O` and `-OO` exited with status 1. A separate one-CPU measurement by `runpy` on the identical file in the same image took 192.90 seconds with peak RSS 91,216 KiB and cgroup peak 88,674,304 bytes. Its verifier output agreed exactly.

Additional development checks used another expansion at the critical frequency and a bilinear evaluation of the Bernstein coefficients with separate trigonometric bounds. They covered the three compact frequency domains on 301, 924 and 845 terminal boxes. A second pointwise check used series through index 26, scale $10^{15}$ and the unsimplified Young bound. Separate checks recomputed all 1,000 limiting-bound panels, the 26,673 finite columns using logarithm series and degree-70 cosine bounds, and the dyadic knot sums. The inherited calculations were checked using Taylor jets for the derivative recurrence, direct polynomial transport and boundary residuals, independent scalar tail sums, seven rational unit-phase tests, 800-panel translated kernels, full graph enumeration for weighted tests, and a profile replay with full-scale signed dot products and direct vertex minimization. These are arithmetic cross-checks. The mathematical reasoning in this document still requires review.

## Published sufficient conditions

Write $x'=-x+f(x(t-\tau))$, $f(x)=x e^{K-x}$. By steps and variation of constants, the solution exists globally, stays nonnegative and is positive after one delay. Indeed a history positive anywhere is positive on an interval, giving positive forcing for a nontrivial interval if needed. The forcing on the nonnegative axis is bounded.

* [Liz, Tkachenko and Trofimchuk, SIAM J. Math. Anal. 35 (2003), Theorem 2.1, (2.2), p. 599](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) gives attraction for $e^{-\tau}>L(c)=c\log((c^2+c)/(c^2+1))$. We use the strict sufficient side at the lower ends of the delay ranges. Every counted rectangle satisfies the opposite strict inequality.
* [Liz–Röst (2009), DCDS 24, Lemma 7, (2.3), Theorem 8 proof and Corollary 9, p. 1220](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf#page=6), with $\mu=1$, give positive finite limiting endpoints and inclusion of their interval in its image under $g_1=K+(1-e^{-\tau})(f-K)$. Here (U) holds since $f(0)=0$, $f\ge0$ on the positive half-line, $f(\infty)=0$, $f'(x)=(1-x)e^{K-x}$ and $f''(x)=(x-2)e^{K-x}<0$ up to the peak at 1. Also $f'(0)>1$, $K>1$. As in the proof of Theorem 8 the limiting interval contains $K$ and is contained in $[g_1^2(1),g_1(1)]$.
* [Hale–Verduyn Lunel (1993), Introduction to Functional Differential Equations](https://doi.org/10.1007/978-1-4612-4342-7), Chapter 4, Lemma 1.3 on p. 103, Definition 2.2 on p. 104 and Lemma 2.1 on p. 105, give an attracting compact invariant omega limit set for this orbit, with a complete trajectory in the set through each point. In the continuous history space the solution maps form a continuous semiflow by steps. The right hand side is Lipschitz on bounded sets and takes bounded sets into relatively compact subsets of the real line. Boundedness gives a uniform derivative bound on the tail, hence precompactness by Arzelà-Ascoli. Equivalently the attraction step uses Chapter 5, Definition 3.1 and Theorem 3.1, p. 143, with the constant zero functional on the compact orbit closure. The extrema of current evaluation on the omega limit set equal the two limiting endpoints, by precompactness. Every complete trajectory there is smooth by repeated differentiation on the entire line.

One can also construct the required complete trajectories directly. For any limit history choose times $t_j\to\infty$ realizing it. The translates $x(t_j+\cdot)$ are uniformly bounded and eventually uniformly Lipschitz on each bounded time interval. A diagonal Arzelà-Ascoli subsequence converges on compact intervals. The integral equation passes to the limit by continuity and every translated history of this limit is itself a limit history. If convergence to $K$ fails, some sequence of current values stays a fixed distance away, yielding such a limit history with current value different from $K$.

For a direct verification of the limiting bounds, first choose a constant $a_0$ strictly below both the minimum on $[\tau,2\tau]$ and $K e^{-\tau}$, with $a_0>0$. At a first subsequent hit of $a_0$ from above, the delayed value is at least $a_0$ and at most $e^\tau a_0<K$ since $x'\ge-x$. Its image under $f$ is strictly greater than $a_0$, making such a hit impossible. Thus the limiting minimum $m_0$ is positive. Let $M_0$ be the limiting maximum. Each is attained on a complete limiting trajectory, and stationarity there equates it to $f$ of a point in $[m_0,M_0]$. If $M_0\le K$ and $m_0<K$ the minimum equation is impossible because $f(z)>z$ below $K$ on the positive axis. If $m_0\ge K$ and $M_0>K$ the maximum equation is impossible by decrease above $K$. Thus in the nonconstant case $m_0<K<M_0$.

At the maximum the delayed point must be below $K$, and at the minimum it must be above $K$. Integration over one delay to those extrema gives $M_0\le\max_{[m_0,M_0]}g_1$ and $m_0\ge\min_{[m_0,M_0]}g_1$. On $[m_0,K]$, $g_1$ is strictly greater than $m_0$. On $[K,M_0]$ it is decreasing. Consequently $M_0\le g_1(1)$ and $m_0\ge g_1(M_0)\ge g_1(g_1(1))$, as required.

Linearization at $K$ in normalized time gives characteristic equation $\zeta+1+c e^{-\tau\zeta}=0$. At $\zeta=i\omega$ with $\omega>0$ this gives $\omega=\sqrt{c^2-1}$ and $\omega\tau=\arccos(-1/c)$ modulo $2\pi$, giving the stated first Hopf product. The argument below proves convergence also at this first imaginary-root value.

The test below checks that the only possible current value on this invariant set is $K$. Invariance then makes every history there constant, which gives convergence by the cited theorem. The computations are finite necessary inequalities for an extremum in that theorem. Extrema of different signs need not occur on the same trajectory.

## A paired integral inequality for $1<c\le2$

In this section time has the normalized mortality scale. Use
$$
u=K-x,\quad F_c(z)=(1+c-z)e^z-1-c,\quad W(z)=F_c(z)/c,\quad n(z)=W(z)-z.
$$
Then $u'=-u-cW(u(t-\tau))$. Below we also write $W,n$ for the signals obtained by evaluating these functions at $u$. A prime on a signal is a time derivative. Use $n_z$ for the derivative of the scalar function.

### Choice of a critical equation and bounds on the tail

$T(c)$ is continuous and strictly decreasing from infinity to zero. By `controls` we have $e^{-T(6c/5)}>L(c)$ everywhere in this section. Thus LTT covers $\tau\le T(6c/5)$. Otherwise choose the unique $C$ with $T(C)=\tau$, so $c\le C\le6c/5$. Put
$$
\beta=\arccos(1/C),\quad p=\sin\beta,\quad R=\cos\beta,\quad
\theta=\pi-\beta,\quad w=p/R=\sqrt{C^2-1},\quad
\ell=\pi/w,\quad q=1/(1+\tau C^2).
$$
Here $p$ is a sine, unrelated to the original birth parameter. In particular $w\tau=\theta$. The auxiliary frequency $w$ varies with the actual delay.

Use the following closed ranges. Columns $d,m$ give bounds $-d\le u\le m$ holding eventually, with strict slack. The final five numbers are coefficients in the integral. Endpoints common to two rows may use either row.

| $c$ | $d$ | $m$ | $\beta$ | $A$ | $B$ | $k$ | $D$ | $e$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| 1 to 1.10 | 1 | 1 | 0 to 0.75 | 1.50 | 0 | 0 | 0.04 | 0 |
| 1.10 to 1.20 | 1.56 | 1.15 | 0.42 to 0.98 | 1.30 | 0 | 1 | 0.26 | 0 |
| 1.20 to 1.47 | 1.56 | 1.31 | 0.42 to 0.98 | 1.30 | 0 | 1 | 0.26 | 0 |
| 1.47 to 1.54 | 2.30 | 1.35 | 0.81 to 1.15 | 0.50 | -1.15 | 1.55 | 0.45 | 0.13 |
| 1.54 to 2 | 2.30 | 1.47 | 0.81 to 1.15 | 0.50 | -1.15 | 1.55 | 0.45 | 0.13 |

All entries in `REGIONS` are in hundredths. The cosine tests use the least $c$ and greatest $6c/5$ in each row. For LTT, subdivide $c$ in thousandths $[a,b]$. Compare a lower bound for $\exp(-T(6a/5))$ to an upper bound for $L(b)$. The elementary function bounds and monotonicities are given below.

For a lower bound $v$ on $e^{-\tau}$ use $\exp(-T(a))$ rounded down, or zero at $a=1$ or when the upper delay estimate exceeds 7. In this section let $D_0,M_0$ bound the limiting magnitudes of negative and positive $u$ respectively. Initially take
$$
D_0=(1-v)F_b(b),\qquad M_0=-(1-v)F_b(-D_0).
$$
To justify these bounds and all subsequent updates, denote the actual limiting interval of $x$ by $[x_-,x_+]$. We may suppose $x_-<K<x_+$. At a limiting minimum the delayed population must be above $K$, since $f(y)>x_-$ on $[x_-,K]$. By stationarity and decrease above $K$, $f(x_+)\le x_-$. Thus the minimum of $f$ on the entire limiting interval is $f(x_+)$. Equivalently the minimum of $F_c$ on the actual limiting interval of $u$ occurs at $K-x_+$. This argument allows the initial positive cap for $u$ to extend past the turning point of $F_c$. For the opposite bound, $F_c$ is nonpositive on the negative axis and has global maximum at $c$. For either sign $\sigma$, $\sigma F_c(\sigma z)$ is nondecreasing in $c$ for $z\ge0$ by differentiation. These facts give the initial bounds by integration over one delay as above and continue to give the forcing bounds below whenever the current caps enclose the limiting interval.

At an extremum $u(0)=-\sigma Y$ on a limiting trajectory put $P=\sigma u(-\tau)\ge0$. Let $z=D_0$ for $\sigma=-1$, or $z=\min(b,M_0)$ for $\sigma=1$. Write $J(t)=\sigma F_b(\sigma t)$. Stationarity and variation of constants give
$$
Y=\sigma F_c(\sigma P),\qquad Y\le S-vP,\quad S=(1-v)J(z).
$$
For $\sigma=-1$, use $x_+-K\le D_0$ and the minimum property just proved. For $\sigma=1$, maximize $F_b$ up to $M_0$ by stopping at $b$ if needed. The bound on $P$ from below follows from the delayed population signs at the two extrema. Choose any $0\le a_*\le z$ with $J(a_*)+va_*\le S$, using the rounded upper $S$ in both places. For $P\ge a_*$ use the integral inequality. For $P\le a_*$ use stationarity and monotonicity up to $a_*$. Either way $Y\le S-va_*$. Zero always works. Thirteen bisection steps propose better cuts, retaining a positive cut only with an outward comparison. Intersect with the old bound and use up to 60 pairs of updates. Strict slack for both limiting magnitudes implies the stated eventual bounds. Here `f` in `controls` allows two units at scale $10^9$ for the exponential evaluation and floor, justified by the exponential estimate below. Its coefficient has magnitude at most 11 on the checked domain.

### The two inequalities

Write $z_\ell(t)=z(t-\ell)$ for a shifted signal. On a sufficiently late interval $[t_0,T_*]$, consider the integral of
$$
un + A n^2+B n n_\ell-k n\big(u+(u_\ell+u_{-\ell})/2\big)
-\frac D2 (u+u_\ell)^2 - q n u' +\frac e{w^2}(n')^2.                 \tag{1}
$$
We first show that the integral is at most $O(1)-\epsilon\int_{t_0}^{T_*}u^4$ for some $\epsilon>0$. Constants in this proof may depend on $c,\tau$ and the orbit but are independent of $T_*$. The frequency argument will bound the same integral below by $-O(1)$.

The $nu'$ term has a bounded primitive. If $e>0$, square $u'+u=-cW(u(t-\tau))$ and multiply by $n_z(u)^2$. The mixed term integrates to a bounded endpoint difference by the chain rule. Apply $ab\le(t a^2+b^2/t)/2$ with $a=n_z^2$, $b=c^2W(u(t-\tau))^2$, $t=c^2/(1-r)^2$. A fixed translation of a bounded integrand changes the integral by $O(1)$. Using $w^2\ge c^2-1$ first on the nonnegative derivative square gives
$$
\frac1{w^2}\int(n')^2\le\int J_c(u)+O(1),\qquad
J_c(x)=\frac{n_z(x)^4/(1-r)^2+(1-r)^2W(x)^4-2r^2 n_z(x)^2 x^2}{2(1-r^2)} .
$$
When $e=0$ omit $J_c$ throughout.

The pointwise assertion verified by `pair_test` is that for $x,y\in[-d,m]$, $a_1=n(x),a_2=n(y)$,
$$
x a_1+y a_2+A(a_1^2+a_2^2)+2B a_1a_2-k(a_1+a_2)(x+y)
-D(x+y)^2+e(J_c(x)+J_c(y))\le-\epsilon(x^4+y^4).                   \tag{2}
$$
Integrate with $x=u(t)$, $y=u_\ell(t)$ and divide by two. Translating the mixed term $n_\ell u$ gives $n u_{-\ell}$ up to bounded endpoint integrals. This proves the required upper bound for (1).

### Checking (2) including the origin

By symmetry take $|y|\le |x|$. If $x=0$ both are zero. Otherwise let $v=y/x$, $|v|\le1$, $z=(1+v)/x$. Put
$$
a=(1-r)/2,\quad b(x)=\sum_{j\ge3}\frac{1-(j-1)r}{j!}x^{j-3},\quad
g(x)=a+xb(x),\quad P(x)=1-r+x\sum_{j\ge3}\frac{j(1-(j-1)r)}{j!}x^{j-3}.
$$
Then $n(x)=x^2g(x)$ and $n_z(x)=xP(x)$ by direct expansion of $W$. Use
$$
V(x)=b(x)+Ag(x)^2+e\frac{P(x)^4/(1-r)^2+(1-r)^2(1+xg(x))^4-2r^2P(x)^2}{2(1-r^2)} .
$$
Since $1+v^3=(1+v)(1-v+v^2)$, the left side of (2) divided by $x^4$ is $M+zL-Dz^2$, where
$$
L=a(1-v+v^2)-k(g(x)+v^2g(y)),\qquad M=V(x)+v^4V(y)+2Bv^2g(x)g(y).
$$
The code multiplies $L,M,D$ by 100. On each hundredth of $c$, invert the endpoints to bound $r$. Start with either sign of $x$ and the entire range of $v$. Clip $y=xv$ at $m$ and discard empty intersections. The lower end is automatic since $d\ge m$. Accept a box if the upper endpoint is strictly negative for any of
$$
M+L^2/(4D),\qquad x^2 M+(1+v)(xL-D(1+v)),\qquad M+z(L-Dz).
$$
The first uses the vertex. The second is $x^2$ times the desired expression and $x^2\le d^2$. The third is used only off $x=0$. Otherwise bisect the longer side and require both children. The finite collection of strict margins, together with $x^4+y^4\le2x^4$, supplies $\epsilon>0$.

The two series use Horner evaluation from degree index 24 down to 3. For the omitted series after factoring out $x^{22}$ both absolute bounds are at most $2\cdot25^2/25!<10^{-12}$ since $|x|\le2.3$ and successive majorants have ratio at most $2.3(j+1)/j^2<1/2$ from $j=25$. Thus start both Horner accumulators at $[-1,1]$ on scale $10^{12}$. The specialized multiplication for $x\le0$ uses the upper accumulator endpoint for the lower product and conversely. Take the smaller or larger of the two products with the endpoints of $x$ as appropriate.

### Frequency lower bound for (1)

Use Plancherel on the whole line with derivative multiplier $i\omega$. First consider a real compactly supported input $W$ with square-integrable weak derivative. Set
$$
u(t)=-c\int_0^\infty e^{-s}W(t-\tau-s)\,ds,\qquad n=W-u.
$$
The transforms of $u,n$ are the input transform times $U_0,1-U_0$, respectively. By symmetry take $\omega\ge0$ and put
$$
x=\omega/w,\quad \lambda=C/c\in[1,6/5],\quad
U_0=-\frac{e^{-i\theta x}}{\lambda(R+i p x)},\quad
h=R^2+p^2x^2,\qquad L+iM=(R+i p x)e^{i\theta x}.
$$
Write $S=1+\cos(\pi x)$, $a=A+B(S-1)+e x^2$, $Q_*=p^2/(\theta+Rp)$, so $q\omega=Q_*x$. We have $U_0=(-L+iM)/(\lambda h)$ and
$$
N=\lambda^2 h|1-U_0|^2=1+2\lambda L+\lambda^2 h.
$$
Multiply the real spectral density in (1) per unit squared input by $\lambda^2 h$. The $un$ term gives $-(1+\lambda L)$, the two shifted cross terms together with the unshifted $-k nu$ give $k S(1+\lambda L)$, and the negative square gives $-D S$. The derivative cross term gives $q\omega\lambda M$ since $\Re(\overline{1-U_0}\,i\omega U_0)=-\omega\Im U_0$. The remaining terms give $aN$. Thus we require
$$
\Phi=aN+(k S-1)(1+\lambda L)-D S+Q_*x\lambda M\ge0 .                 \tag{3}
$$

Here is why the whole-line calculation suffices. Multiply the original signals $W,u$ by the same smooth cutoff between zero and one, equal to one on $[t_0,T_*]$ and zero outside $[t_0-1,T_*+1]$, with uniformly bounded derivative. Take $t_0$ late enough for all the equations and bounds, including all shifts used here. The cut $u$ solves the linear equation with the cut input up to a bounded residual supported in intervals of total length bounded independently of $T_*$. Indeed the errors come from the cutoff derivative and the difference of cutoff values one delay apart. The stable kernel $e^{-s}$ on $s\ge0$ maps this residual to a uniformly bounded function of uniformly bounded $L^1$ norm. Its derivative has the same two bounds by the equation. Consequently replacing the cut $u$ by the convolution above, and the cut $n$ by cut input minus this convolution, changes the whole-line integral of (1) by $O(1)$. Each product difference uses one bounded factor and one difference bounded in $L^1$, also after translation or differentiation as needed. All signals and their first derivatives on the original tail are bounded. Cutting itself changes the integral over the specified interval by only bounded endpoint terms, including the portions of length $\ell$ affected by translation. These lengths are fixed for each individual equation.

By (3) the convolution integral is nonnegative. The upper bound already proved therefore yields $\int_{t_0}^\infty u^4<\infty$. Since $u'$ is bounded, any sequence tending to infinity on which $|u|$ stays bounded away from zero would give disjoint subintervals of fixed positive length contradicting this integral. This proves convergence once (3) is certified.

### The finite frequency check

Write $y=\lambda-1$. The coefficients of (3) in increasing powers of $y$ are
$$
c_0=a((1+L)^2+M^2)+(k S-1)(1+L)-D S+Q_*xM,
$$
$$
c_1=2a(h+L)+(k S-1)L+Q_*xM,\qquad c_2=ah .
$$
On $0\le y\le1/5$ the Bernstein coefficients are $c_0,c_0+c_1/10,c_0+c_1/5+c_2/25$ by expansion using $5y$ as the unit coordinate. The basis $(1-5y)^2,10y(1-5y),25y^2$ is nonnegative. The verifier multiplies all coefficients by 100.

Use $d=x-1$, $t=\theta d$, so that $S=1-\cos(\pi d)$ and
$$
 L+iM=-(1+p^2d+iRp d)e^{it}.
$$
This follows by factoring out the value at $x=1$. At $d=0$ the constant coefficient has a double zero. On panels with $|\pi d|\le1$ put
$$
s_1(t)=\sin(t)/t,\quad s_2(t)=(1-\cos t)/t^2,\quad s_3(t)=(t-\sin t)/t^3,
$$
using continuous values. Define
$$
J=\theta^2s_2(t),\quad K_3=\theta^3s_3(t),\quad S_2=\pi^2s_2(\pi d),
$$
$$
R_2=(1+p^2d)J+Rp\theta s_1(t),\qquad
M_2=dK_3-p^2\theta s_1(t)+Rp dJ .
$$
Expansion gives $1+L=dR_d$, $M=dM_d$ with $R_d=-p^2+dR_2$, $M_d=-(\theta+Rp)+dM_2$. Since $Q_*(\theta+Rp)=p^2$ the linear terms cancel, leaving
$$
 c_0=d^2\{a(R_d^2+M_d^2)+(k(1+L)-D)S_2-R_2-p^2+Q_*xM_2\}.
$$
Require the brace strictly positive, then multiply by the interval square to recover the enclosure for $c_0$. Elsewhere require $c_0$ strictly positive directly. Always check the other two Bernstein coefficients, allowing zero for the middle one. The routine `spectrum` starts with each distinct coefficient row and its full angle range, subdivides $x$ initially at integers, then bisects the longer side until all checks pass. The first row goes through $11/4$, the other two through 9.

All `Box` arithmetic uses closed intervals on scale $10^{12}$, taking minima and maxima of the endpoint products, zero as the square minimum if applicable, and enclosing the reciprocal of a positive interval before multiplying. The constants for $\pi$ follow from the sine checks below. In `sc`, halve the midpoint argument until its absolute value is at most 1. Compute signed powers divided by factorials through degree 16 by recurrence with downward rounding. Each term loses less than three units since the propagated errors sum to at most $\sum 1/j!<3$. There are at most eight inexact terms per sum and the Taylor remainder is at most $1/17!$. Forty units suffice. Apply the exact doubling identities in interval arithmetic. For an argument differing from the midpoint by $u$, `wave` uses the first derivative and an error at most $u^2/2$. For $s_j$ use $\sum_{i=0}^8(-t^2)^i/(2i+j)!$ with the first omitted coefficient enclosed by one unit before Horner evaluation, valid by the alternating remainder on $|t|\le1$.

### The unbounded frequencies and the limit $\beta\to0$

For the last two coefficient choices, $x\ge9$ gives $v=px\ge 0.4x\ge3.6$ since $\sin(0.42)>0.4$ by its cubic lower bound. We have $\sqrt N\ge v-1$, $|1+\lambda L|,|\lambda M|\le\sqrt N$ and $Q_*x\le0.51v$ since $\theta\ge\pi-1.15$. The total adverse contribution divided by $N$ in (3) is at most
$$
\frac{\max(1,2k-1)+0.51v}{v-1}+\frac{2D}{(v-1)^2}.
$$
Both terms decrease. At $v=3.6$ their sum is below 1.3 for the middle choice and below $-0.65+0.13\cdot9^2$ for the last. These are lower bounds on $a$.

For the first choice take $x\ge11/4$, $d=x-1\ge7/4$, $0<\beta\le0.75$ and put $T_1=\lambda^2h-1>0$. Then
$$
 \Phi=N+T_1/2+Q_*x\lambda M-0.04S.
$$
The ratio $Q_*x\lambda\sqrt h/T_1$ is greatest at $\lambda=1$ since $z/(z^2-1)$ decreases for $z>1$. At that endpoint it is bounded by $x^2/(\theta(x^2-1))<1/2$ using $\sqrt h\le x$ and $\theta>2.39$. It remains to control $S$ even when $N$ is small near higher odd harmonics. For $N\ge1/10$, $0.04S\le0.08<N$. Otherwise $T_1\le(2+\sqrt N)\sqrt N$ by the triangle inequality. Also
$$
\begin{aligned}
 \sqrt{2S}&=|e^{-it}-e^{i\beta d}|\\
 &\le\sqrt N+(\lambda-1)\sqrt h+
       p^2d+(\beta-Rp)d+(\beta d)^2/2\\
 &\le2\sqrt N+p^2d(2+d)\le 2\sqrt N+T_1.
\end{aligned}
$$
Indeed $\sqrt N=|e^{-it}-\lambda(1+p^2d+iRp d)|$, $(\lambda-1)\sqrt h\le\sqrt N$ and the second-order remainder for $e^{iz}$ after its linear term is at most $z^2/2$. Here $p\ge\beta(1-\beta^2/6)\ge0.9\beta$, and $0\le\beta-Rp=\beta-\sin(2\beta)/2\le2\beta^3/3\le p^2$. Finally $h-1=p^2d(d+2)$. Thus $2S\le(4+\sqrt N)^2N<25N$, more than sufficient. This completes (3), uniformly through the singular end of the parameter range.

## The range $c\ge2$

The following argument and verification routines retain the corresponding part of `mrcoven94-8`. Time is now rescaled to delay units where indicated. Local notation is independent of the preceding integral proof.

## Enclosing extrema in product coordinates

Take backward time $Y(u)=K-x(t_*-\tau u)$, $s=c\tau$, $r=1/c$. For $a>0$, $y=Y/a$ satisfies

$$
y'=s\{r y+G(a,r,y(u+1))\},\quad
G(a,r,z)=\int_0^z(1-rav)e^{av}\,dv
=\frac{(1+r)(e^{az}-1)-raz e^{az}}a .
$$

Use $G(0,r,z)=z$. Write $G=A+rB$. Here $A=\int_0^z e^{av}dv$ and $B=-a\int_0^z v e^{av}dv\le0$ even at negative $z$. We work on $-b\le z\le1$ with $ra<1$, where $G$ is increasing in $z$. At an extremum at zero, $G(a,r,y(1))=-r y(0)$.

### Finite initial bounds

In `caps` use $a=1$ for the unnormalized variable $Y$. On a small interval $[r_0,R]$ let $S$ bound $s$ above. Put $h\ge\int_0^s e^{-rv}dv$ using $S,r_0$ and $\theta\le e^{-rs}$ using $S,R$. Write $[-d,m]$ for bounds on $Y$. Nonnegative forcing and Lemma 7 give $m\le h(1+R)$ in the sense of an upper cap. If this fails to be below $1/R$, use Corollary 9. First bound $d$ by $h(r_0 e^{1/r_0}-1-r_0)$, since $G(1,r,z)$ decreases in $r$ and has its maximum at $z=1/r$. The second iterate gives $m\le-hG(1,R,-d)$. We check the resulting cap is below $1/R$, then take $d=hG(1,r_0,m)$ by Lemma 7. Thus all actual arguments of the unscaled feedback lie on its increasing branch in $Y$ coordinates. The artificial endpoint $r_0=0$ uses only the first cap.

For an extremum $Y(0)=-\sigma D$, $\sigma=\pm1$, put $P=\sigma Y(1)$ and $J(z)=\sigma G(1,r,\sigma z)$. Let $A_*$ be the opposite magnitude cap, so $0\le P\le A_*$ and $J(P)=rD$. Lower and upper bounds $J_-,J_+$ use the endpoints in $r$, with the order reversed between signs. The first bisection bounds $P$ above by $P_+$, lowering the right endpoint only when $J_-(z)>R$ times the current cap for $D$.

Integrate with the factor $e^{-rsu}$ and set $v=(1-e^{-rsu})/r$. Then

$$
D=-e^{-rs}P+\int_0^{(1-e^{-rs})/r}\sigma G(1,r,Y(1+u(v)))\,dv .
$$

Starting at 1, the signed derivative is at most $s(r\sigma Y+J_+(A_*))$. Integration gives an upper bound for $\sigma Y(1+u)$ of

$$
\min\{A_*,P_++(RP_++J_+(A_*))v/(1-Rv)\}.
$$

Indeed $(e^{rsu}-1)/r=v/(1-rv)$. The denominator is checked positive. Apply $J_+$ to this cap, also valid when the actual signed value is negative. Extend the nonnegative increasing majorant to $h$ and use 64 right endpoints (128 at the higher scale). Call this upper sum $I$. We have $D\le I-\theta P$. A second bisection retains a left cut $z$ only when $J_+(z)\le r_0(I-\theta z)$ with outward rounding. For $P\le z$ this implies $D\le I-\theta z$ by stationarity, since actual $r>0$. For $P\ge z$ the integral gives the same bound. An initial zero cut always works. Intersect with the old cap and repeat for both signs up to 22 times (38 on the new grids). The loop may stop as soon as both requested bounds hold. No convergence assumption on these updates is needed.

### Sharpening the cap by looking ahead

On the profile scale the checker sometimes uses 24 additional levels, only with $R\le1/5$ and $A_*,B\le2$, where $B$ bounds $D$. Work in backward time $t=su$ measured from the stationarity sample one delay back, with $y(t)=\sigma Y(1+t/s)$ and $z(t)=y(t+s)$. Here $y$ is unnormalized. Then $y'=ry+J(z)$ and $z'\ge rz-K_1$, where $K_1$ is the positive upper bound in code variable `K` for $-J(-B)$. The upper and lower envelopes in this argument mean the exact endpoint functions in the reciprocal parameter, with outward rounding applied when evaluated.

Suppose $y(t)\ge0$ and $z(t)\ge p>0$. For $0\le q\le p/K_1$, $z(t+q)\ge p-K_1q$ by integration until the first zero. Thus $y(t+q)\ge y(t)$ there. Integration again gives
$$
 (1+r_0p/K_1)y(t)\le A_*-K_1^{-1}\int_0^p J_-(v)\,dv.
$$
At $p=kA_*/24$ use a lower left sum on the first $k$ panels of width $A_*/24$, rounding nodes down and replacing negative lower estimates by zero. The resulting upper cut is stored in `levels`. A negative numerator rules out every nonnegative $y$ for that level, even if downward rounding of the denominator makes the cut more negative.

Start an upper envelope at $P_+$. Whenever its current height $Y_+$ strictly exceeds a cut, throughout the region $y\ge Y_+$ one has $z<p$ and hence $y'\le RA_*+J_+(p)$. Use the smallest passed level, starting at $A_*$, rounding the level upward for this speed. Earlier successful cuts remain valid as the envelope increases. On the next panel in $v$ add this speed times an upper bound on elapsed $t$, namely the upward-rounded panel width divided by a lower bound on $1-Rv_{\rm right}$, since $dt/dv=1/(1-rv)$. This works even if $y$ starts below the envelope, by integrating from its last crossing of $Y_+$. Stop the envelope at $A_*$. Intersect its right values with the earlier increasing majorant before the right sum. If the integration range ends within a panel, the panel bound covers that shorter interval as well. This argument needs no assumption about the location of a second extremum.

### Propagating conditional height bounds

For every profile row use `first` on reciprocal subintervals. Its upper product is the outer chord at the right end rounded upward. This bounds all products under consideration since the chord is increasing. First run `caps` at scale $10^{14}$, stopping early if the two heights are at most 1.1 and 1.694. Then apply up to 36 pairs of the following updates (`phase`). These updates use the starting height when bounding the speed. All symbols for quantities in this section are in real units.

Take the same $D,B,A_*,P,J$ as above. Write $A=A_*$ just here, $y(t)=\sigma Y(1+t/s)$, $z(t)=y(t+s)$, in backward time. Then $y'=ry+J(z)$, $z'\ge rz-K_1$ with $K_1=-J_-(-B)$ in code, including downward rounding of $J_-$. We check $K_1>RA$. Throughout, $J$ is increasing on $[-B,A]$ by the initial caps. As above, compute an upper bound $P_+$ by bisection.

The first loop computes numbers $L(p)\ge0$ so that
$$
z(t)\ge p\quad\Longrightarrow\quad y(t)\le A-L(p).
$$
Start at $p=-\min(B,\lfloor A/2\rfloor_Q)$ with zero loss. The floor with subscript $Q$ rounds to multiples of $1/Q$. Take $n$ equal increments $d$ by rounding the distance from this initial point to $A$ divided by $n$ down. A possible leftover sliver at the right is harmless because the initial speed uses the full $A$.

Suppose $z(t)\ge p+d$. For elapsed time $u$ set $v=(1-e^{-ru})/r$. Then $z(t+u)\ge(p+d-K_1v)/(1-rv)\ge p$ until $v=d/(K_1-rp)$. This value is attained at a finite time since $K_1>r(p+d)$. The preceding bound therefore applies at the end of this interval. Variation of constants gives
$$
 y(t)\le (1-rv)(A-L(p))-vJ(p).
$$
Also $y(t)\le A-L(p)$ by the old implication. Consequently a valid increment of loss is
$$
\left\lfloor\frac{d\,[r_0 A+J_-(p)-R L(p)]_+}{K_1-\min(r_0 p,Rp)}\right\rfloor_Q .
$$
The code clips $r_0A+J_-(p)$ to zero before subtracting $RL(p)$, which has no effect after the outer clipping. This proof works even when $A-L(p)$ is negative. Store the resulting descending cuts together with upper bounds for $J(p)$.

The second loop uses $z_0=P_+$ as an upper bound on the height at time zero and subdivides $[P_+,A]$ into $n$ panels with nodes rounded down. Here $z_i$ denotes a height for $y$, distinct from the delayed function $z(t)$. If $z_i>A-L(p)$ then $z(t)<p$ whenever $y(t)\ge z_i$, so there $y'\le ry+V_i$, where $V_i=J_+(p)$. Use the smallest passed level, or $J_+(A)$ if none has passed. For a crossing to $z_{i+1}$ from $z_i$, integrating from the last time at the lower height gives
$$
 z_{i+1}-z_i\le (rz_{i+1}+V_i)(1-e^{-r\Delta t})/r .
$$
Nonpositive speed at the upper height makes a strict rise impossible. Start $w_0=0$ and accumulate lower bounds on first passage times in the $v$ variable, clipped at $h$, by the recurrence
$$
 w_{i+1}=\min\left(h,w_i+\left\lfloor
 \frac{(1-Rw_i)(z_{i+1}-z_i)}{\max(1/Q^2,Rz_{i+1}+V_i)}
 \right\rfloor_Q\right).
$$
Indeed the composition of two increments is $w+(1-rw)v_{\rm inc}$, increasing in $w$ for the actual second increment. Use the actual increment before applying its lower bound. If a height is never reached, all higher ones are also out of reach by continuity. Thus $J(y)$ is bounded above on each intervening time panel by $J_+(z_{i+1})$, with the full upper value after the last panel. The code sums this staircase by starting at $hJ_+(P_+)$ and adding $(h-w_i)(J_+(z_{i+1})-J_+(z_i))$. The differences are checked nonnegative. This is a nonnegative upper sum since $P_+\ge0$, so extending the upper envelope to $h$ is valid. The same integral and stationarity cut as before now reduce $B$. This is a finite induction using only a complete trajectory, without any order assumption on its extrema.


### The common amplitude parameter

For each fixed reciprocal parameter and delay, use a continuous, nondecreasing piecewise linear $b(a)\ge1$. Its knots come from the integer witnesses. The program verifies the individual panel inequalities. The covering argument below specifies how the panels join. The initial bounds give $m\le a_{\max}$, $d\le a_{\max}b(a_{\max})$, $R a_{\max}<1$. Take the least $a$ such that all current values lie in $[-ab(a),a]$. If positive, one face is attained, either $y_0=1$ or $y_0=-b(a)$, where $y_i=y(i/n)$. These alternatives are excluded by the tests below, using the small-trajectory lemma near Hopf. The amplitude intervals that start at zero include that endpoint by continuity. For the interpolated LP test it suffices to use $b_0=b(l)$ and $b=b(t)$ on $l\le a\le t$. For the profile test $b$ is affine in amplitude at fixed reciprocal parameter and affine in reciprocal parameter at fixed amplitude. In that test $b_0,b$ bound the entire cell from below and above respectively.

In `bracket`, bisect from $[-b,1]$ using stationarity. The right hand side $-r y_0$ belongs to $[-R,-r_0]$ or $[r_0 b_0,Rb]$. A point can be discarded to the left if the upper bound for $G$ there is below this interval, and to the right if its lower bound is above. Only monotonicity of the true $G$ is needed. An empty intersection excludes that face. From $y_n\in[L,U]$ and $-D\le y'\le V$, intersect each global sample range with

$$
[L+\min(jV,-jD),U+\max(jV,-jD)],\qquad j=(i-n)/n .
$$

Here $V=S(R+G^+(1))$ and $D=S(Rb-G^-(-b))$ use the feedback bounds below.

### Feedback, high derivatives and quadrature

At fixed $r$, $G_{zz}=a(1-r-raz)e^{az}$. The routine `gain` takes absolute upper bounds on the factors, using $t$ for $a$ and the sample endpoints for the signed products. If $r(1+t)\le1$, $G$ is convex in $z$ and nondecreasing in $a$ by integrating $v(1-r-rav)e^{av}$ with the proper orientation. Otherwise, or when convenient, interpolate in $a$. For $|z|\le Z$, $z\le1$, `ca` bounds the error by

$$
(t-l)^2 Z^3(1+RtZ)e^{t\min(1,Z)}/24.
$$

This follows by integrating $v^2(1-2r-rav)e^{av}$ and using $|1-2r|\le1$. For any scalar twice differentiable function the error from its chord on width $h$ is bounded by $h^2\sup|f''|/8$, by the two-node interpolation remainder. Thus endpoints with these errors suffice even where convexity changes.

For $j=0,\ldots,5$ (through 8 for the nine-node test), direct differentiation gives
$$
\partial_z^{j+1} G = a^j(1-jr-rx)e^x,\qquad x=az.
$$
In particular $G_z(0,r,z)=1$. The routine `derivatives` bounds $s|\partial_z^{j+1}G|$ by $f_{j+1}$, using $S t^j$ times a bound for $|(1-jr-rx)e^x|$, $x=az$. The negative part is at most $\max(0,R(j+t)-1)e^t$. When $j+x<0$ the positive part is at most $(1-x)e^x\le1$. Otherwise use $r_0$ for $r$. If $r_0(j+1+t)\le1$ the expression increases up to $t$, and otherwise its maximum on the whole line is $r_0\exp(1/r_0-j-1)$ by differentiation. Starting with $D_1=\max(D,V)$, compute

$$
B_{00}=1,\quad B_{m0}=0\ (m>0),\quad
B_{mk}=\sum_{i=1}^{m-k+1}\binom{m-1}{i-1}D_i B_{m-i,k-1},\quad
D_{m+1}=SR D_m+\sum_{k=1}^m f_k B_{mk}.
$$

These bound absolute derivatives by the chain rule. In differentiating a composition, each partition of the $m$ derivative labels into $k$ blocks contributes one product of inner derivatives times the outer derivative of order $k$. Inductively a new derivative joins a block or forms a singleton. Group by the size $i$ of the block containing label one to obtain the recursion.

Both tests combine panel residuals

$$
T_i=y_{i+1}-y_i-\sum_j C_{ij}s(r y_j+G(a,r,y_{j+n})).
$$

The entries of $C$ are interpolatory quadrature weights for the integral of $y'$ over panel $i$. For nodes $J$ relative to $i$, the weight at $j=i+h$ is $n^{-1}\int_0^1\prod_{v\in J\setminus\{h\}}(x-v)/(h-v)\,dx$. With $d$ nodes the error is at most $D_{d+1}/(d!n^{d+1})$ times the integral of $|\prod_{v\in J}(x-v)|$. This is the polynomial interpolation remainder, obtained by subtracting a multiple of the node product to add a zero at the evaluation point and applying Rolle's theorem $d$ times. The product has constant sign on the open panel. The exact rows and absolute error factors after division by $d!$ are

| $J$ | Numerators in increasing order | Denominator before $n$ | Error factor |
|---|---|---:|---:|
| $0,\ldots,4$ | 251, 646, -264, 106, -19 | 720 | 3/160 |
| $0,\ldots,5$ | 475, 1427, -798, 482, -173, 27 | 1440 | 863/60480 |
| $-1,\ldots,4$ | -27, 637, 1022, -258, 77, -11 | 1440 | 271/60480 |
| $-2,\ldots,3$ | 11, -93, 802, 802, -93, 11 | 1440 | 191/60480 |

Reflected rows reverse the list with the same error. For weights $w$, put $q_j=\sum_i w_i C_{ij}$, zero outside its support. A weighted sum of residuals is bounded in absolute value by the sum of the panel errors times $|w_i|$.

## Profile bounds on stationary histories

The current face and the stationarity constraint one delay back together bound a sequence of earlier values. There is no assumption that the opposite peak occurs at a prescribed time.

The profile test uses a fixed reciprocal interval, a sloping product strip, a panel of amplitudes and one of the two faces. To bound $y_j$, add $\sum_i w_i T_i$ to it. Choose reference constants $p$ and $d_i$ near $sr$ and $sG_z(a,r,y_i)$. Define

$$
f_i={\bf1}_{i=j}+w_{i-1}-w_i-pq_i-d_i q_{i-n},\quad
V_i=(sr-p)y_i+sG(a,r,y_{i+n})-d_{i+n}y_{i+n}.
$$

Then $y_j$ lies within the weighted quadrature error of $\sum f_i y_i-\sum q_i V_i$. All out-of-support weights are zero. In `solve` the weights come from forward substitution to make most $f_i$ small. Two free impulses at 0 and $n$ are combined with the target impulse to suppress two tail coefficients. This only suggests integers. The checker recomputes every coefficient including the uncancelled tail, allowing arbitrary choices of weights and reference slopes.

Keep $f_0 y_0$ and $f_n y_n$ and bound all other terms by $b|f_i|$. For the signed $y_n$ term use the exact identity, with any positive $d$,

$$
y_n=(-r y_0-G(a,r,y_n)+d y_n)/d .
$$

Use the current sample ranges on the right. At fixed parameters bound each linear term by endpoints and each nonlinear term by its endpoint range with the chord remainder. In $V_i$ the nonlinear expression is convex on this domain, so the chord error is needed only below. The code uses twice the center and twice the radius of each interval for $V_i$, and `yl,yh` for the stationarity expression. Multiplication by $-q_i$ reverses the bounds for positive $q_i$.

For fixed samples on the right, the retained $y_0$ varies bilinearly. The stationarity substitution includes the product $r y_0$, which receives a separate chord allowance below. The other terms at fixed $s$ are affine in $r$. Interpolate in amplitude with a second derivative bound for each $G$. In $V_0$ the current sample can simply vary independently over its full interval. All these intervals are common to the parameter box, so taking the worst corner after adding the terms is valid. For ordinary sample targets bound $y_j$ directly and intersect with the resulting ranges simultaneously. For the off-grid target only, add $b(a)$ on the positive face before taking extrema over parameters, using affinity in amplitude. On the negative face leave the target unchanged. An empty range, an upper bound below zero for $y_j+b(a)$, or a lower bound above 1 for $y_j$ is a contradiction. Reducing the number of target samples in the final sweep is harmless. The test succeeds only on a strict contradiction.

### Quadrature and observation time

Use $Q=10^{14}$ and $T=kn$ panels. At panel $i$ take $h=\min(i,3)$ and the nine nodes $-h,\ldots,8-h$ relative to $i$. The four rows in `ROW9` have denominator $3628800n$. In order of increasing $h$ the absolute errors are at most
$$
\frac{D_{10}}{7257600 n^{10}}\,(57281,10625,3969,2497)_h .
$$
The program integrates all the bases and node products exactly. All samples, including the extra positions out to $T+n+4$, have the same global bounds. The last panel starts at $T-1$ and has last node $T+4$.

The test tries an off-grid observation time $(j+\xi)/n$ chosen near the expected opposite peak. The estimate uses a truncated approximation to $\pi/\arccos(-r)$, with a signed correction depending on amplitude. Its accuracy is irrelevant. We check $3\le j\le T-3$, $|\xi|\le1/2$. In the target impulse replace the single unit entry by the following coefficients at $j+i$, given by
$$
 c_i=\frac1Q\left\lfloor Q\prod_{-3\le h\le3,\ h\ne i}\frac{\xi-h}{i-h}\right\rfloor,\qquad -3\le i\le3.
$$
The additional absolute allowance is
$$
 \frac{D_7}{7!n^7}\left|\prod_{h=-3}^3(\xi-h)\right|+16/Q.
$$
This follows by Lagrange interpolation with the seventh derivative of the sample function. The floors cost at most $14/Q$ because $|y|\le2$. A successful test proves the opposite amplitude bound is violated at this particular time. There is no need to locate the true opposite peak.

The integer proposals in `solve` use descending elimination in the upper band of three positions followed by forward substitution, with a truncation after twelve positions in one part of the calculation. Sine-like initial slopes can be shared by neighboring tests. For the last sweep each test recalculates the reference slopes using the midpoints of its current sample bounds. The checker recomputes every coefficient of the residual using these proposals. Ordinary sweeps test all indices $1\le l<n\max(4,k-2-j)$ other than $n$, where $j$ counts earlier sweeps. Keep the old bounds elsewhere. The final sweep needs only the off-grid target. A digit of `SWEEPS` gives the total number of sweeps. In eleven cases the digit is zero, which adds two to $n$, one to $k$ and one sweep to the grid default and uses the box center as the initial reference. None of the digits authorize skipping a test.

### Controlling the curvature

Throughout the profile cells $0\le a\le t\le1$ and $0\le r_0\le r\le R\le1/2$. Hence $G_{zz}\ge0$. In addition to the local upper bound at fixed amplitude on a sample interval $[l,u]$,
$$
a[1-\min(r_0(1+al),R(1+al))]\exp(au),
$$
use the global bound
$$
 G_2=t\begin{cases}
 (1-r_0(1+t))e^t,&r_0(2+t)\le1,\\
 r_0\exp(1/r_0-2),&r_0(2+t)>1.
 \end{cases}
$$
Indeed for $x=az\ge-1$ the worst parameter in $(1-r(1+x))e^x$ is $r_0$. Its derivative changes sign at $1/r_0-2$ for $r_0>0$. For $x<-1$ the function increases up to $-1$ for all these $r$, so its value there is at most $1/e$, below the value at zero. Using the smaller of the two upper bounds avoids multiplying unrelated large factors across wide sample intervals.

Let $z_1,z_2$ denote the evaluated endpoints of $sG(a,r,y)-d y$, and let $C$ dominate $s\sup G_{zz}(u-l)^2/8$. At normalized position $v$ the expression is bounded below by
$$
 (1-v)z_1+vz_2-4Cv(1-v)
$$
up to a uniform endpoint evaluation error. The lower bound for ordinary sweeps subtracts $C$ from the smaller endpoint. For the final sweep, minimizing the displayed quadratic gives the smaller endpoint less
$$
 \frac{[4C-|z_1-z_2|]_+^2}{16C}
$$
when $C>0$, with zero deduction when $C=0$. This is the value used with outward rounding. The interpolation of the endpoint errors costs at most their maximum. Convexity still gives the larger endpoint as an upper bound with that same allowance.

### Covering the first Hopf curve

The coefficients of $H$ are $c_0=\pi/2,c_1=1,c_j=(j-1)c_{j-2}/j$, since $(1-r^2)H'=1+rH$ and the convergent series solves this initial value problem on $|r|<1$. They are positive and at most one from degree one onward. For $r\le1/2$, `roof` uses 1.570796327 in place of $c_0$, keeps terms through degree 26, adds $3r^{27}$ above the omitted tail, then rounds up. Convexity puts $H$ strictly below the chord of these rounded values over any tested reciprocal interval.

Take 25 outer rows $i=0,20,\ldots,480$ with $j=i+20$, in thousandths of $r$. Let $P$ be the chord on this row and $d=\texttt{dep}[i/20]/1000$. We prove attraction for $P-d\le s\le H$. Initial caps use $P$. The reciprocal steps for `first` in thousandths are 5 below 220, 4 from 220 to below 280 and 2 thereafter. The level counts for `phase` are 84 below 200, 100 up to 260, 172 at 280 and 300, 240 at 320 and 340, 172 from 360 to 460 and 260 at 480.

Write $x=1000a$. At $r=i/1000,j/1000$ the shape at a knot is $1+Bx/10^6+Cx^2/10^9$. Here $B$ is the nearest integer to
$$
500\frac{1-r}{1+r}\left(1+\frac{1+2r-2r^2}{5-4r}\right).
$$
This expression comes from the real quadratic coefficients in the local expansion below. For real $z=\pm\rho$, the quadratic correction at the current endpoint is $(U_{11}+2\Re U_{20})\rho^2$. Dividing the two opposite magnitudes to first order in $a\sim 2\rho$ suggests $B/1000\approx-(U_{11}+2\Re U_{20})/2$. Only the checked shape values enter the proof. The integer $C$ starts at $\lfloor B^2/1000\rfloor$ and receives the corrections in `knot`. These are witness choices. Interpolate the shape at each knot affinely across the row, then affinely between consecutive amplitude knots. The program checks that the reciprocal subdivisions use this same interpolation exactly, and that both endpoint shapes are nondecreasing in amplitude and at least one in value. At the terminal knot `mas[i//20]` the smaller shape is at the right endpoint. The initial cap check uses that smaller value.

For a given $s$ let $v=10^6(P-s)$. Each `line` uses its own local chord in computing the offset. The code checks by endpoint comparison that it is below the outer chord by at most 600 millionths. Thus the local offset is nonnegative and between $v-600$ and $v$.

* For $27000\le v\le10^6d$ use the two whole-row lists starting at offset 27000. They join at $x=380$ and cover from zero to the terminal knot.
* For $v<27000$ take the lists on $[280,380]$ and from 380 to the terminal knot starting at zero offset. These cover local offsets at least through 28000.
* To reach 280 in the latter case when $v\ge8000$, use the list on $[0,280]$ from offset 7300 through 29000. When $v<8000$, use the upper list from its first knot $x_0$ to 280, at local offsets zero through 8000. Extend this shape linearly back to $(0,1)$. Here $x_0$ is 80 below row 100, 92 up to 180 and 108 thereafter. The code bounds $x_0 b(x_0/1000)$ by 86, 98 and 114 respectively, using the larger shape at the left end of the row. Thus if the least amplitude lies below the first knot the small-trajectory lemma applies, since $0\le H-s\le0.008$.

The selected lists therefore join before the least amplitude is taken. Both faces use the same knots. Different delay regions may have different intermediate knots.

On a sloping edge at fixed local offset, $sr$ differs from its chord by at most $\Delta r\,\Delta s/4$. In $V_i$ its coefficient is $y_i+B(a,y_{i+n})$, bounded by $b+t\max(b^2,e^t)/2$ in magnitude. This gives the error in `base`. In the stationarity substitution allow $\Delta r\,|\Delta b|/4$ in the numerator for $r y_0$, at each amplitude endpoint, since $y_0$ is affine there. The independent $y_0$ inside $V_0$ can use its whole sample range. Interpolate in amplitude first, then along $r$ and finally in offset. All allowances are uniform or interpolated upper bounds. At fixed parameters, narrowing a sample by the result of an ordinary sweep preserves every feasible trajectory.

## Small complete trajectories through Hopf

**Lemma.** Suppose $0<r\le1/2$ and $0\le\delta=H-s\le D$. If a compact invariant limiting set as above satisfies $|K-x|\le X_*$, it consists of the equilibrium. The radius $M$ enters the polynomial estimates.

| Reciprocal interval | $D$ | $X_*$ | $M$ |
|---|---:|---:|---:|
| $[0,0.10]$ | 0.008 | 0.086 | 0.061 |
| $[0.10,0.20]$ | 0.009 | 0.098 | 0.070 |
| $[0.20,0.50]$ | 0.010 | 0.114 | 0.080 |

Either row applies at a shared endpoint.

The interval calculations also include the limiting value $r=0$. Set $w=\sqrt{1-r^2}$, $h=\arcsin r$, $\theta=\pi/2+h$, $H=\theta/w$, $\lambda=i\theta$, $\eta=e^{-\lambda}=-r-iw$ and $J=1-H\eta$. The sine sums through degrees 55 and 37 give $2\,\text{HALF}<\pi<3.141592654$. Use $r+r^3/6\le h\le r+r^3/6+r^5/8$. Indeed integrating the binomial series of $(1-r^2)^{-1/2}$ gives the series of arcsine. From degree five on, the coefficients are at most $3/40$, and $(3/40)/(1-0.5^2)<1/8$. The interval for $H$ in `model` is obtained by dividing the angle interval for $\theta$ by the positive interval for $w$.

Use forward time in units of one delay and put $X=K-x$, $X_t(v)=X(t+v)$, $-1\le v\le0$. Write
$$
X'=-s(rX+G(1,r,X(t-1))),\qquad
G(1,r,u)=\sum_{k\ge1}\frac{1-(k-1)r}{k!}u^k=u+N(u).
$$
For $|u|\le t<1$ and reciprocal lower end $r_0$, use
$$
 |N|\le N_0(t)=t^2((1-r_0)/2+t/(6(1-t))),\qquad
 |N'|\le N_1(t)=(1-r_0)t+t^2/(2(1-t)).
$$
Indeed the absolute coefficient of degree $k\ge3$ is at most $1/6$, and after differentiation at most $1/2$. This follows directly at $k=3,4$ and from $|1-(k-1)r|\le k-1$ thereafter. After degree six the tail is at most $2t^7/(7!(1-t))$, since the seventh coefficient is at most $2/7!$ in magnitude and for $k\ge8$ one may use $k/k!$.

### A projection estimate with a first moment

Define $P_0\phi=\phi(0)-H\eta\int_{-1}^0 e^{-\lambda v}\phi(v)\,dv$. Its norm is at most $1+H$. Integration by parts gives
$$
P_0\phi'=\lambda P_0\phi+\phi'(0)+H(r\phi(0)+\phi(-1)).
$$
It sends $e^{\lambda v}$ to $J$ and the conjugate to zero. For a real history of zero projection, put $u=-v$, $\alpha(u)=\theta u-h$. The real part gives the current value as the integral against $H\sin\alpha$. The integral against $H\cos\alpha$ vanishes by the imaginary part.

Suppose $R(t,v)=X_t(v)-U(v,z(t))$ has zero projection at all times of a complete trajectory, and $|\partial_tR-\partial_v R|\le T$. Along characteristics,
$$
 |R(t,-u)-R(t-u,0)|\le uT.
$$
Take $d=7/20$, and write $A(u)=\sin\alpha(u)-a\cos\alpha(u)$, $B(u)=b\cos\alpha(u)$ on $[0,1]$, extending both by zero. Use $(a,b)=(0.35,0.40)$ on intervals ending at or below 0.12, $(0.25,0.45)$ on the next intervals through 0.20, $(0.15,0.50)$ through 0.34, $(-0.03,0.60)$ through 0.42, and $(-0.09,0.61)$ through 0.50. Subtract a multiple of the imaginary constraint at time $t-d$ as well as at $t$. This gives
$$
 R(t,0)=H\int_0^1[A(u)R(t,-u)-B(u)R(t-d,-u)]\,du .
$$
Set $E(t,v)=\partial_tR(t,v)-\partial_vR(t,v)$. For $u\in[0,1]$ we have
$$
 R(t,-u)=R(t-u,0)+\int_0^u E(t-u+z,-z)\,dz.
$$
In the shifted term change the integration variable so the coefficient is $B(u-d)$, supported on $[d,1+d]$. Its history $R(t-d,-(u-d))$ starts at the same $R(t-u,0)$ and integrates exactly the same integrand up to $u-d$. On this common portion subtract the coefficients before taking absolute values. Only the part from $u-d$ to $u$ in the unshifted integral remains unpaired when both terms occur. Thus $C=\sup|R(t,0)|$ satisfies $C\le\kappa C+\mu T$, where
$$
 \kappa=H\int_0^{1+d}|A(u)-B(u-d)|\,du,
$$
$$
 \mu=H\int_0^{1+d}\left(\min(u,d)|A(u)|+(u-d)_+|A(u)-B(u-d)|\right)\,du .
$$
This also covers $u<d$ and $u>1$ by zero extension. Hence $W=\sup|R(t,v)|\le fT$, with $f=1+\mu/(1-\kappa)$.

In `kernel` use the upper bound for $H$. At each endpoint of the enclosing $h$ interval of width at most 0.02 use 400 equal panels per unit, putting the shift at 140 panels. Evaluate kernels at midpoints and use right endpoints for the nonnegative increasing weights of the moment. In either integral the total weight on the error in each kernel is at most one wherever that kernel is supported. In particular $\min(u,d)+(u-d)_+=u\le1$ on the support of $A$. The midpoint error is at most $(1+|a|+b)2.12/800$ since $\theta<2.12$ and each support has length one. Interpolate the signed kernels in $h$ before taking absolute values. Since $\alpha=(\pi/2)u+(u-1)h$ on the unit support, the integrated chord error is at most $(1+|a|+b)0.02^2/8$. The same estimate holds in shifted coordinates.

For the midpoint angles use `HALF` and truncate toward zero at scale $10^{10}$. The angle error is below $10^{-9}$. Generate terms through degree 20 by multiplying the previous term by the angle, dividing by the new index and flooring on that scale. The argument has modulus below 2, so each term error is below $e^2/10^{10}<8/10^{10}$ by summing propagated units. Here $e^2<8$ follows by summing through degree 6 and bounding the rest by twice its first term. The Taylor remainder is at most $2^{21}/21!$. Hence $10^{-7}$ per trigonometric value covers all evaluation errors, and adding 0.006 to each unscaled integral covers all three approximations combined. The two bounds at an interior angle are thus at most the same convex combination of the inflated endpoint bounds. Both endpoint masses after multiplication by the upper bound on $H$ are below one. Taking the larger endpoint ratio $\mu/(1-\kappa)$ is valid by multiplying through by the positive denominators.

First apply this to the linear coordinate $z_0=P_0X_t/J$ and $U=e^{\lambda v}z_0+\mathrm{c.c.}$, with c.c. denoting the complex conjugate. Integration by parts gives
$$
|z_0'-\lambda z_0|\le e_0=\frac{D(1+r)X_*+H N_0(X_*)}{|J|}.
$$
Thus $T=2e_0$. At any time rotate $z_0$ to the real axis by a time shift of absolute value at most $\pi/(2\theta)\le1$. The actual shifted coordinate differs from this rotation by at most $e_0$ by integrating in rotating coordinates. At that time twice the absolute real part is at most $X_*+C$. This proves $|z_0|\le X_*/2+f e_0$. This preliminary estimate avoids the loss from bounding the initial coordinate by the full projection norm.

### Polynomial construction

Take the appropriate $M$ above. In `model` construct a real history $U$ and a complex field $F=\lambda z+V$. All derivatives in $z$ are real derivatives in the plane. Give $z,\bar z$ weight one and $\delta$ weight two. The history terms indexed by $(i,j,l,b)$ are
$$
u_{ijlb} z^i\bar z^j\delta^l v^b e^{(i-j)\lambda v}.
$$
The field correction contains only $V_{pqm}z^p\bar z^q\delta^m$ with $p=q+1$, starting at weight three. Start $U$ with $e^{\lambda v}z+\mathrm{c.c.}$ and cancel, through weight six, both defects
$$
U_zF-U_v,\qquad U_z(0)F+(H-\delta)(rU(0)+G(1,r,U(-1))).
$$
Weight one cancels because $\lambda+H(r+\eta)=0$.

Here are the full recurrences for each weight $n=2,\ldots,6$.

1. Rotation cancels the history phase derivative. Compute the weight $n$ part $T$ of $U_z V$ using already known terms. Each history term and field term contribute $u_{ijlb}(iV_{pqm}+j\overline{V_{pqm}})$ at $(i+p-1,j+q,l+m,b)$, since $p=q+1$. Integrating $T$ in the polynomial factor adds the coefficient $T_{ijlb}/(b+1)$ at $(i,j,l,b+1)$. This cancels transport at this order apart from a still unknown field term.
2. Evaluate the current polynomials $C=U(0)$ and $L=U(-1)$, using $(-1)^b\eta^{i-j}$ at the delayed end, and compute $G(L)$ by convolution through weight $n$. For $i+j+2l=n$, $i\ge j$, $i+j\ge1$, form
$$
a=T_{ijl0}+H G(L)_{ijl}-(rC+G(L))_{i,j,l-1}
$$
with absent terms zero. This is the uncancelled boundary coefficient. At weight $n$ there is as yet no constant-in-$v$ term of that weight, so $HrC$ and the rotation derivative there vanish.
3. For $i-j\ne1$ add the history coefficient $-a/((i-j)\lambda+H(r+\eta^{i-j}))$ at $b=0$. The denominator is exactly its linear contribution to the boundary. For $i-j=1$ instead add $V_{ijl}=-a/J$ to the field and the same coefficient at $b=1$ in the history. Its explicit $v$ derivative cancels the new transport term, and its boundary multiplier is $1-H\eta$. Include conjugate history terms for $i\ne j$. The diagonal coefficients are real by conjugate symmetry. These updates do not affect any other coefficient of weight at most $n$ except the conjugates, since the remaining products have higher weight. This proves the cancellations by induction.

### Sign of the resonant cubic for every $0\le r<1$

This local calculation holds also on the parameter range of the paired integral argument. Write $U_{20}$ and $U_{11}$ for the quadratic coefficients at $v=0$. The second-order equation gives
$$
 U_{11}=-\frac{1-r}{1+r},\qquad
 U_{20}=-\frac{1-r}{2}\frac{\eta^2}{2iw+r+\eta^2}.
$$
In the delayed quadratic terms the phases are $1,\eta^2$. At the resonant cubic, products with the linear terms therefore have common phase $\eta$, since $|\eta|=1$. The recurrence yields
$$
 V_{210}=\frac{-H\eta}{J}B,\qquad B=\frac{1-2r}{2}+(1-r)(U_{11}+U_{20}).
$$
The prefactor equals $H(H+r+iw)/|J|^2$. Multiplication by the conjugate gives
$$
 \frac{\eta^2}{2iw+r+\eta^2}=\frac{1+2r-2r^2+2iw(1-r)}{(1+r)(5-4r)}.
$$
Consequently the sign of $\Re V_{210}$ is the sign of
$$
 -(H+r)\big[(1-3r+4r^2)(5-4r)+(1-r)^2(1+2r-2r^2)\big]+2w^2(1-r)^3 .
$$
The second term in the bracket is positive. For $r\le1/2$ the first is at least $(7/16)3$ by completing the square. Multiplying by $H+r>1.57$ gives more than 2. For $r\ge1/2$ the first is at least $1/2$, whereas $2w^2(1-r)^3\le1/4$. This proves strict negativity throughout. Also $V_{101}=-iw/J$ has negative real part. The sign alone does not bound the higher terms or exclude large complete trajectories.

### Bounding all higher terms

Use 50 closed intervals of width 0.01 in $r$. The class `I` rounds endpoints outward to multiples of $10^{-16}$ at each operation. Complex multiplication is rectangular and division uses the conjugate and an interval for the squared modulus checked strictly positive. For square roots use integer square root after scaling by $10^{28}$ and flooring. Adding one to the integer root gives an upper bound after division by $10^{14}$.

Let $u_n,d_n,v_n$ be sums of absolute coefficient bounds at weight $n$ for $U,U_z,V$ respectively, including factors $M^{i+j}D^l$ and for $d_n$ the additional factor $(i+j)/M$. Since $|v|\le1$ and phases have modulus one these are uniform majorants. The derivative series retains the original index $n$. Denote the three arrays by $u,d,v_*$, their sums by $t,d_*,v_{\rm sum}$ and polynomial multiplication by convolution. Write $[p]_{>k}$ for the sum of entries with index greater than $k$. Form
$$
g=u+\sum_{k=2}^6 \gamma_k u^k/k!,\quad R_7=2t^7/(7!(1-t)),\quad q=M\min(M^2,D).
$$
For any $|z|\le\rho\le M$ let $K_0=\rho(\delta+\rho^2)$. Each omitted monomial contains at least one $z$ or $\bar z$. If it contains $\delta$, its ratio to the majorant at $M,D$ is at most $\rho\delta/(MD)$. Otherwise it has at least three amplitude factors and the ratio is at most $\rho^3/M^3$. Hence one may multiply all tail bounds by $K_0/q$. This also holds termwise for the exponential series majorized by $R_7$.

For example, each monomial in the transport remainder comes from differentiating one history term and multiplying by a field term. The field term always contains at least one amplitude factor. This ensures the scaling by $K_0$ remains valid also for terms containing powers of $\delta$ and only one amplitude factor.

The two defects are bounded by $a_T K_0,a_B K_0$ respectively, with
$$
a_T=[d v_*]_{>7}/q,\qquad
a_B=a_T+\{(H+D)R_7+H[g]_{>6}+D(r[u]_{>4}+[g]_{>4})\}/q .
$$
The derivative in $U_z V$ lowers weight by one, so the first omitted index in this convolution is eight. The scalar bound uses $\gamma_k=\max(|1-(k-1)r_0|,|1-(k-1)R|)$ on the reciprocal interval $[r_0,R]$. Convexity of the absolute value makes this sufficient even at degree six where it can exceed one. The shifted cutoff four accounts for multiplication by $\delta$. The computed inward coefficient
$$
m=\min(-\Re V_{101},-\Re V_{210})-[v_*]_{>3}/q>0.1
$$
gives $\Re(\bar z F)\le-m\rho K_0$ at $|z|=\rho$.

### Inverting the projection and excluding a maximum

Solve $P_0 X_t=P_0 U(\cdot,z)$ by moving the terms after $Jz$ to the right and dividing by $J$. On $|z|\le M$ this maps into the interior and is a contraction. The code verifies
$$
X_*/2+f e_0+(1+H)(t-2M)/|J|<M,\qquad
I_*=(|J|-(1+H)(d_*-2))^{-1}>0.
$$
Thus the solution depends continuously on the history, is differentiable along complete trajectories by the inverse function theorem, and the inverse derivative has norm at most $I_*$. In particular the nonlinear part has derivative bounded by $d_*-2$, so after applying the projection and dividing by $J$ the Lipschitz constant is strictly below one. The code uses upper bounds for positive numerator quantities and a lower bound for $|J|$ throughout.

Let $\rho$ be the maximum of $|z|$ on the compact invariant set, $E_0=\sup|z'-F|$ and $W$ the history error above. These suprema are finite by the inverse bound and bounded derivatives. The characteristic estimate gives $W\le f(a_TK_0+d_*E_0)$. Differentiate the projection equality and apply integration by parts to $X_t-U$ with zero projection. In detail, writing $A=U_zF-U_v$, $B=U_z(0)F+s(rU(0)+G(1,r,U(-1)))$, we obtain
$$
 (P_0U_z)(z'-F)=-B+H\eta\int_{-1}^0 e^{-\lambda v} A(v)\,dv
 +\delta\{rR(t,0)+R(t,-1)\}-s\{N(X_t(-1))-N(U(-1))\}.
$$
The linear feedback at $H$ cancels. The current part of the transport defect is already in the boundary defect, leaving only its integral part of norm at most $H$. Since $X_*\le t<1$, the remaining feedback difference is bounded by $LW$, $L=D(1+r)+H N_1(t)$. Therefore
$$
E_0\le I_*((a_B+Ha_T)K_0+LW),\qquad
E_0\le\frac{I_*(a_B+Ha_T+Lfa_T)}{1-I_*Lfd_*}K_0 .
$$
All denominators are checked positive and the last factor is strictly below 0.1 on every interval. At a maximizer with $\rho>0$ a complete trajectory has zero derivative of $|z|^2/2$, yet this derivative is strictly less than $(-0.1+0.1)\rho K_0=0$. Thus $\rho=0$, forcing $E_0=W=0$. This includes $\delta=0$.

## Interpolated weighted tests, $0.16\le r\le0.50$

The bands have the form $s=P(r)-v$, $0\le v\le w$, with affine nondecreasing $P$. For each smaller amplitude and offset box, `lp` uses four weight vectors and four scalar multipliers, one per corner in $r,v$. Use their bilinear interpolation. The expression to rule out is

$$
\mathcal R=\sum w_i T_i+\lambda\{r y_0+G(a,r,y_n)\}.
$$

It must be at least minus the weighted absolute error. We show that even after adding that error it is strictly negative. Here $w_i$ denote weights, distinct from the band thickness $w$. The rows use $5n$ panels, the centered six-node formula except at the first two and last two panels, where they use the shifted formulas.

At a corner collect per sample $X y_i+Z G(a,r,y_i)$, with

$$
X=w_{i-1}-w_i-sr q_i+{\bf1}_{i=0}\lambda r,\qquad
Z=-s q_{i-n}+{\bf1}_{i=n}\lambda .
$$

Use $y_0=1$ or $[-b,-b_0]$. At $n$ use the stationarity bracket and chord errors in $a,z$ directly. Otherwise use the linear bound when $Z=0$, or `table` with $M=32$ panels over $[-b,1]$, snapping the sample bounds out. If the test is inconclusive redo the entire cell with $M=256$. A strict negative upper bound is required at one resolution. Table knots are rounded down in $1/Q$ units. The lower index remains at or below the integer lower endpoint. The upper index is the ceiling of the ideal index and its rounded knot is still at or above the integer upper endpoint. Spacing is at most $\lceil Q(1+b)/M\rceil/Q$. Upper and lower values include the chord errors, using one-sided convexity when available. Maxima of linear interpolants occur at knots. When the whole table is used, `hulls` discards a middle point whenever it lies on or below the chord of the other two in the signed graph (use the negative of the lower graph if $Z<0$). The discarded linear objective cannot exceed the larger endpoint value, by linearity. The retained slopes strictly decrease in the signed graph by the cross-product test on each last triple. Consequently the sign of the successive objective differences can only change from positive to nonpositive, and binary search gives the same maximum as enumeration. Adding separate upper bounds is valid without independence assumptions.

### Controlling variation between the corners

Write the expression as a scalar product of weights (including $\lambda$) and residuals. On a normalized edge coordinate $x$, replacing the product of two linear interpolants by the interpolant of the two products costs at most $x(1-x)$ times the absolute scalar product of the differences. This follows by expansion. Absolute quadrature errors use convexity of absolute value and need no extra term.

Use $A_* = \max(b,e^t)$ and $B_*=t\max(b^2,e^t)/2$ as bounds for $|A|,|B|$, by the integral formulas. For changes $\Delta r,\Delta s$ in absolute value put $D_p=R\Delta s+S\Delta r$. The edge penalty, expressed at its maximum $x(1-x)=1/4$, is bounded by

$$
\frac14\left[
\|\Delta q\|_1\{D_p(b+B_*)+\Delta s A_*\}
+|\Delta\lambda|\Delta r(b+B_*)
+\max\|q\|_1\Delta r\Delta s(b+B_*)\right].
$$

Indeed the state differences $y_{i+1}-y_i$ do not vary with the parameters when testing a common sample vector. The forcing is $sr(y_i+B)+s A$, and stationarity has variation at most $\Delta r(b+B_*)$. The last term is for the difference between $sr$ and its chord along a sloping edge, bounded by $x(1-x)\Delta r\Delta s$. The checker rounds the norms up, allowing for rounding of $q$.

Interpolate first along $r$ at the two delay levels and add the larger penalty to both. For interpolation in delay at fixed $r$, the difference vectors are convex combinations of those on the two vertical edges. The delay widths agree. Thus the larger vertical penalty $E_s$ suffices, since all coefficient upper bounds use the global $R,S$ and $\Delta r=0$ here. If $L,U$ are the resulting bounds at the bottom and top, the final bound is

$$
\min_{z\in\{0,0.1,\ldots,1\}}\max\{L+4E_s z^2,U+4E_s(1-z)^2\}.
$$

This uses $x(1-x)\le(1-x)z^2+x(1-z)^2$ by $(x-z)^2\ge0$. Offsets in the data run downward from $P(r)$, so the larger offset gives the lower delay. `covering` sweeps every amplitude endpoint and checks exact adjacency of offset intervals separately on each face.

### Integer witness format

The inherited LP search used SciPy/HiGHS on sampled graphs, then tried progressively finer integer grids. Only the resulting integers matter. To fit the evidence size limit, `PACKED` is whitespace-separated Base85 text containing one LZMA stream of signed integers. Each integer uses little-endian base 128 with continuation bit, mapping nonnegative $x$ to $2x$ and negative $x$ to $-2x-1$. There is no executable content in the encoding. The decoder reads

1. Band count, then per band $r_0,R,P(r_0),P(R),w,a_{\max}$, initial enclosure step and cell count.
2. Per cell $l,t,b_0,b$, the two offsets, face, $n$ and integer weight unit.
3. Four rows in order lower $r$ then higher $r$, lower $s$ then higher $s$ within each. Two cumulative sums per row recover $5n$ weights and a multiplier, all scaled by the unit divided by $10^7$.

The units here are $1/Q$ with $Q=10^9$. The program checks the band and face tilings, common amplitude knots, bounds and every weighted test after decoding, and rejects surplus data.

## Coverage and rectangle arithmetic

The LTT function $L(c)=c\log(1+(c-1)/(c^2+1))$ increases for $c>1$. Differentiate and use $\log(1+z)\ge z/(1+z)$. Clearing positive denominators leaves the lower-bound numerator $(c-1)(c^2+1)+c(1+2c-c^2)=c^2+2c-1>0$. Also $T(c)$ decreases since its numerator decreases and its denominator increases.

### Joining the large-parameter bands

For each weighted band $[r_0,R]$, $P(r)-w\le s\le P(r)$, the checker also verifies $P(R)<H(r_0)$ by comparing $P(R)\sqrt{1-r_0^2}$ to $3.14159<\pi$ and bounding its cosine below by the degree-30 sum, which must exceed $-r_0$. This lower bound follows by the alternating remainder. To extend attraction below the weighted floor, subdivide $r$ into intervals $[i,j]$ of width at most $10^{-5}$ and compare a lower bound for $\exp(-j(P(j)-w))$ with an upper bound for $L(1/i)$. Both endpoint choices follow by monotonicity. For this logarithm use $x=i(1-i)/(2+i+i^2)$ and the positive series for $2\operatorname{atanh}x$ through power 19 with twice the next power inside the factor two. The check $x<1/8$ justifies the geometric tail. Upper powers and divisions round up on scale $E=10^{21}$.

For $0<r\le0.50$, alternating logarithm bounds give $L(c)\le1-3r/2+r^2/3+r^3/2$. This is strictly below $1-3r/2+9r^2/8-9r^3/16\le\exp(-3r/2)$, since $1/3+0.50(1/2+9/16)<9/8$. Thus LTT covers all products up to 1.5. For $r\le0.16$ the program checks that each outer bottom is either at most 1.5 or covered by LTT, using intervals of width $10^{-4}$ with the upper chord rounded up at both ends and the same logarithm test as above. On $[0.16,0.50]$ the outer bottom is checked no higher than the corresponding weighted ceiling at both ends of each interval. Both are affine. Together with the verified lower ends of the weighted bands this proves the first Hopf assertion. 

### Rational columns through 500

Use integer abscissae on scale $d=10^{16}$ and delay coordinates on scale $E$. Starting at $m=d+1$, advance to
$$
M=\min\{bd,m+\max(1,\lfloor(m-d)/700\rfloor)\}
$$
until reaching $b=2$, then continue to $b=500$. Each rectangle has endpoints $m/d,M/d$, bottom `loghi(ltt(m,d,False))` divided by $E$ and top `hopf(M,d,False)` divided by $E$. The first is strictly above $-\log L(m/d)$, the second strictly below $T(M/d)$. All heights are checked positive. Thus the whole closed rectangle lies in the gap by monotonicity. Sum products of integer widths and heights, then divide by $dE$.

For `ltt` put $x=(c-1)/(2(c^2+1)+c-1)$ and compute
$$
L(c)=2c\sum_{j\ge0}x^{2j+1}/(2j+1).
$$
This identity follows by integrating the geometric series. Use terms through power 21 with downward rounding for the lower bound. For the upper bound used by `controls`, round upward and include twice the next power before multiplying by $2c$, since $0<x<1/8$. To bound $-\log(t/E)$ above for a positive lower bound $t/E$ on $L$, double $t$ until $E/2\le t\le E$. Charge $0.693147180559945309418$ per doubling. This exceeds $\log 2$ by the same series at $1/3$ through power 49, with tail below $3/3^{51}$. For the remaining logarithm use $x=(E-t)/(E+t)\le1/3$ through power 41, with twice the next power inside the factor two. All upper powers and divisions round up. Add one integer unit for strictness.

For `hopf`, write $v=\sqrt{(c-1)/(c+1)}$ and $z=v/(1+\sqrt{1+v^2})$. The half-angle identity gives
$$
T(c)=\frac{\pi-4\arctan z}{\sqrt{c^2-1}}.
$$
Use floor integer square roots after scaling the radicands by $E^2$ and flooring. Adding one to the root provides an upper bound in those units. The function of $v$ giving $z$ increases. For an upper delay use the lower $v$, rounding the new denominator up, then the quotient down. For a lower delay use the upper $v$ with opposite rounding. Both arctangent arguments are checked below $1/2$. The alternating series through power 41 is an upper bound, subtracting the full next power makes a lower bound. Evaluate odd powers by rounded multiplication by $z^2$, using the lower or upper power according to the sign and direction needed. Use $3.141592653589793238460<\pi<3.141592653589793238480$ by the sine polynomials through degrees 55 and 57 respectively. The verifier also checks the looser bounds used in the inherited argument. Rounding the final division inward for counting is strict because the bound on $\pi$ is strict. For delay caps and the LTT comparison in `controls` use the upper delay.

## Stability at the endpoint

The exclusion arguments also give Lyapunov stability, including at first Hopf. Here are details to distinguish stability from attraction. Where we use the strict LTT condition, its cited theorem already gives global asymptotic stability. For the remaining parameters, first take any bounded entire solution with population bounded away from zero. Its translates have compact closure in the topology of uniform convergence on bounded intervals, by the same derivative bound and diagonal argument as before. Every element of the closure solves the equation on the line. Evaluation at time zero attains the infimum and supremum over all translates, and the set of histories is compact and invariant with a complete trajectory through every point. The stationary extremum arguments apply verbatim to this set. In particular the profile and small-trajectory exclusions for $c\ge2$ force the solution to be constant, and the bounds in `controls` for $1<c\le2$ now hold everywhere.

In the paired integral range apply both estimates for (1) on $[-T_*,T_*]$. All endpoint bounds are uniform in $T_*$. Thus $u\in L^4(\mathbb R)$, and bounded derivative gives $u(t)\to0$ at both ends. The equation implies $u'\to0$ there as well. Repeat the estimates. Every endpoint error now tends to zero. Indeed primitive differences converge to zero, and each translation error integrates products tending to zero on intervals of fixed length. For the cutoff argument the linear equation residual tends to zero in both supremum and $L^1$ norms because its support is confined to endpoint intervals of bounded length where $W,u$ tend to zero. The convolution and derivative estimates then give errors tending to zero as well. Hence $\epsilon\int_{-T_*}^{T_*}u^4\le o(1)$, forcing $u\equiv0$.

If stability failed, take histories tending uniformly to $K$ and solutions reaching a fixed small distance $\eta\in(0,K/2)$ from $K$ for the first time. A first exit in the history norm is realized by the current value since all earlier values were closer. These times tend to infinity by continuous dependence on finite intervals. Translate each exit to zero. Bounded forcing gives uniform upper bounds after the exits, and the first-exit bound gives uniform bounds before them. A subsequence converges on compact intervals to an entire solution with $|x(0)-K|=\eta$ and $|x(t)-K|\le\eta$ for $t\le0$. This solution stays positive forward by variation of constants and converges to $K$ by the attraction result already proved. Consequently its infimum is positive. This contradicts the exclusion of nonconstant entire solutions above. The argument concerns Nicholson's equation and does not assert the broader conjecture for general feedback functions.

### Dyadic families with rational subdivision

For $j=0,\ldots,249999$ put $d=2^{\min(j,16)}$ and $\ell_j=3/2+1/(625d)$. For $0<r\le1/(500d)$ alternating expansions give
$$
L(c)\ge1-3r/2+r^2/3-r^3/4,\qquad
\exp(-\ell_j r)\le1-\ell_j r+\ell_j^2 r^2/2 .
$$
The program checks $\ell_j-3/2>(\ell_j^2/2-1/3+1/(2000d))/(500d)$ for all possible $d$. Hence the lower product $\ell_j$ is strictly in the gap. Let $P_*=1.57079632679489661923<\pi/2$. For $j\le16$ put $p_j=P_*+1/(1000d)$ and afterwards use $p_j=P_*$. On $500\cdot2^j\le c\le1000\cdot2^j$ this is strictly below $H(r)$ since $H(r)\ge\pi/2+r$. Thus the large parameter theorem covers the entire product interval.

Here is an explicit specification of every rectangle. In template coordinates $x=c/2^j$, $y=2^j\tau$ let $n=131072$, $B=4096$, $D=10^{23}$ and $x_m=500m/n$ for $n\le m\le2n$. Define integer knots
$$
L_m=\lceil D\ell_j/x_m\rceil,\qquad
U_m=\lfloor Dp_j/x_m\rfloor-\lceil2D/(500n^2)\rceil .
$$
On each coarse interval $[x_m,x_{m+1}]$ linearly interpolate both integer sequences and divide by $D$ to obtain $L(x),U(x)$. Divide the same coarse interval into $B$ equal consecutive closed intervals $[a,b]$. For each take
$$
[2^j a,2^j b]\times[2^{-j} L(a),2^{-j}U(b)] .
$$
The lower chord majorizes $\ell_j/x$ by convexity. The upper chord before the correction exceeds $p_j/x$ by at most $p_j(500/n)^2/(4\cdot500^3)$ by the interpolation remainder, so the downward correction suffices. Both interpolants decrease and $0<L_{m+1}\le L_m<U_{m+1}\le U_m$ is checked. This proves positive height and product containment. It also covers every #642 tail rectangle. The lower knots are unchanged, the upper knots can only increase, and every old subdivision interval is the union of four new ones. Monotonicity of both interpolants gives containment on all four.

Areas are unchanged by the coordinate scaling. Twice the sum of the $B$ heights on a coarse interval, in units of $1/D$, equals
$$
(B-1)(U_m-L_{m+1})+(B+1)(U_{m+1}-L_m)
$$
by summing the arithmetic progressions. The code collects both endpoint terms and uses $2B(U_m-L_m)$ at each interior knot. Multiply this integer by $500/(2nBD)$ for the area. There are 18 templates. The first 17 occur once each and the last occurs 249,983 times, contributing exactly 0.049072255843235764883095636428333818912506103515625 per doubling. The shared endpoints at 500, at each dyadic join and within each grid give disjoint interiors.

## Arithmetic audit

The cosine endpoint sums use Horner evaluation with integer numerators. For $p/q$ as argument, the update $A/B\mapsto c+(p/q)A/B$ clears the denominator $qB$ and that of $c$. All powers, floor divisions, comparisons, sums, products and rational divisions in the proof are exact. The tables handle transcendental functions through the following explicit error allowances. In this section a unit on a scale means the reciprocal of that scale.

* `exp` takes $x$ in units of $1/Q$ and returns an integer on scale $E=10^{21}$. For the actual argument $-8\le x\le3$ evaluate through degree 20 at $x/16$ by nested multiplication with downward rounding. Since $|x/16|\le1/2$, the truncation error is at most $2(1/2)^{21}/21!$ and the accumulated rounding at most $2/E$. Square four times. Before each squaring the exact value is at most $e^{3/2}<5$ (sum through degree 6 and bound the remaining tail by twice its first term). While the error is below $10^{-10}$, one step therefore multiplies the error by at most 11 and adds $1/E$. Four steps give less than $10^{-16}$, validating the intermediate condition too. Adding or subtracting 100,000 integer units encloses the result. In `raw`, the exponential coefficient $1+r-rz$ has absolute value at most 10 and the two nested integer floors are equivalent to one final floor since the subtracted term is an integer. Two $Q$-scale units suffice.
* `terms` computes $A=\sum v_k$, $B=-\sum k v_k$ with $v_k=z(az)^k/(k+1)!$. It starts with exact $v_0$ on scale $E$ and floors each recurrence. For $|az|\le4$, each term error is at most $e^4/E<55/E$ by summing the propagated unit errors, since a product of $j$ successive factors is bounded by $4^j/j!$. The bound $e^4<55$ follows by summing through degree 16 and bounding the remaining tail by twice its first term. Up to index 36 the accumulated error for either sum is under $37000/E$. If a computed term is at most one unit in magnitude, the exact term is at most $56/E$, hence the omitted tail of either sum is at most $56(36+4)55/E$, by the same factorial majorant including the index factor. Otherwise the first omitted term is at most $3\cdot4^{37}/38!$ for $A$ and 37 times this for $B$ and the ratios including the index factor are below $1/4$. Thus each error before conversion is less than $0.02/Q$. After downward conversion of both sums and flooring the product $rB$, the allowance $4/Q$ encloses $G$.
`ceil` is upward integer division.

* The profile routines use $Q=10^{14}$. In `fast` the nearest multiple of 0.001 uses the same exponential table. For the residual of magnitude at most $1/2000$ use the fourth Taylor polynomial with a single downward rounding of the nonlinear part. The linear term is exact since $Q$ divides $E$. As $e^3<21$ (sum through degree 15 and bound the tail by twice its first term), a bound for the total error after multiplying is
$$
1.001\cdot10^{-16}+21\left(\frac{2}{2000^5\,5!}+1/E\right)+1/E<2\cdot10^{-16}.
$$
  Thus the two-unit allowance for `fr` is sufficient on $|z|\le3$, where the exponential coefficient has absolute value at most 5. The profile uses one million additional units on scale $E$ for upper exponentials rounded up in their arguments. In `parts` the exponent $az$ is rounded down by less than $1/Q$, costing at most $3/Q$ by the mean value theorem. For $a>0$, $a\ge0.02$. The error in $A=(e^{az}-1)/a$ including its final floor is below $155/Q$. In $B=A-ze^{az}$ it is below $163/Q$ since $|z|\le2$. Thus the feedback error at each corner after flooring $rB$ is below $240/Q$. At zero amplitude the two components are exact.
* For profile weights, flooring each $q_i$ changes the expression by at most $|s(ry_i+G)|/Q$ per index. Here $s\le2.5$, $b\le2$, $a\le1$, $r\le0.50$, so $|G|\le\max(2(1+2r),e)\le4$ by the integral. The two additional floors in $f_i$ cost at most $2b/Q$. Hence $100/Q$ per index suffices. The slopes and proposed weights need no accuracy assumptions. The reference terms are added back algebraically.
* For $V_i$ charge $2/Q$ for flooring $sr$ and $2.5\cdot240/Q$ for the feedback evaluation. The lower estimate uses the smaller endpoint less the convex chord error and the upper uses the larger endpoint. The code computes twice the midpoint by adding the two endpoints and subtracting the chord error, and twice the radius by adding the absolute endpoint difference and the chord error. The linear term has the corresponding sum and absolute difference. The two floors after this calculation cost at most one unit each. The allowance of 2000 units in `base` covers all these errors. In addition to the sloping edge error, `eps` uses the amplitude chord estimate with the sharper factor $(1-2r_0+RtZ)\exp(t\max(0,u))$ in place of $(1+RtZ)\exp(t\min(1,Z))$ for delayed sample interval $[l,u]$, $Z=\max(|l|,|u|)$. This follows by the same integral and $R\le1/2$. The sample curvature at fixed amplitude uses the upper bound $a(1-\min(r_0(1+al),R(1+al)))\exp(au)$. Convexity holds since $R(1+t)\le1$. The stationarity substitution uses the original four-unit feedback bound from `g`, eight units of slack, and outward division by a checked positive slope. The extra product allowance for $r y_0$ is applied before the division. All dot products are exact integer sums of integer products.

* Ordinary sweeps shorten the dot product operands to scale $10^8$. Let $e=10^{-8}$. Each coefficient $q$ satisfies $|q|\le1$ by a check before shortening, so the shortened $q'$ also has magnitude at most one. For the doubled center $C$ and doubled radius $D$ the program checks $|C|+D\le70$ before shortening. Replacing $q$ by $q'$ in both products for a signed endpoint costs at most $70e$, since $||q|-|q'||\le|q-q'|$. Shortening $C,D$ costs at most $2e$ more. After halving, the loss is at most $36e$ per index. The added term in the sum of discarded coefficients is $37e$ per index, multiplied by $b\ge1$ in the error bound. The exact full coefficients are used to compute the linear residual before this rounding. The final sweep uses the original scale throughout. Both extrema are rounded outward. Minima with a large positive sentinel can only decrease a lower bound and maxima with a large negative sentinel can only increase an upper bound.
* In `lp` the coefficient scale is $W=10^7$. The floor of $q$ costs at most $S(Rb+|G|)/W$ per sample. For the verified ranges $S\le4$, $b\le3$, $R\le0.72$, $t\le2$, the integral gives $|G|\le\max(e^2,b(1+Rt b))\le16$. Thus this costs at most $76/W$. The two remaining linear coefficient floors (including the possible multiplier) and the nonlinear coefficient floor cost at most $(2b+16)/W$, so $100/W$ suffices. The edge estimate adds an extra unit per rounded coefficient per vector in the norms. Values of $G$ in this test already include their four-unit allowances. Errors for the weighted panel sums are rounded up separately.

## Scope and credit

This computation concerns the conjecture of H. L. Smith. See [Smith (2011), An Introduction to Delay Differential Equations with Applications to the Life Sciences](https://doi.org/10.1007/978-1-4419-7646-8) for background and [Liz–Tkachenko–Trofimchuk (2003), Section 2](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) for the stability criterion and the broader conjecture.

The direct predecessor `mrcoven94-8` supplied the proof for $c\ge2$, including cancellation on shared characteristics, the curvature bounds, moving observations, and the verifier and proof text adapted here. [#657 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/657) proved attraction through first Hopf for $c\ge50/17$. It supplied the conditional height and passage-time bounds, moving observation rule, and the earlier verifier. [#651 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/651) supplied the global proof to $r=0.20$, the signed profiles, two translated kernels, preliminary look-ahead and the all-parameter cubic calculation. [#648 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/648) supplied the sixth-degree construction, the first moment projection bound, shifted tests and the unchanged dyadic family. This contribution builds on [#642 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/642), which introduced the cubic projection argument, the earlier exact Hopf tail, sloping profile bands, raised low columns and dyadic subdivision. It also uses [#612 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/612), including its corrected derivative indexing, compressed witness tables and nine-node rules. Earlier work includes [#562 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/562), including its profile tests, bridge data, tip grid and geometry. [#509 (rahmanyoonus-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/509) also treats the finite gap with invariant bounds and a Popov test. [#461 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461) supplied the backward-time normalization, weighted residual method, Bernstein frequency check and initial LOW data.

Credit for earlier sector, Popov and rectangle work goes to [#454 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), [#391 (simondev-yt-bot-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391), [#191 (TheBeems-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191) and [#185 (andreasfp96-stack-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185). We also acknowledge @n-shevko and the earlier global attractivity work of Győri–Trofimchuk (1999), Dynamic Systems and Applications 8, 197–210. For clarity on attribution, [#425 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/425) is a separate planar mass-action contribution. The Nicholson predecessor with that identifier is #461.
