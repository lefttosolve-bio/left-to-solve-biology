# Nicholson global attraction through first Hopf for $c\ge20$

Route (b) for `nicholson-blowflies-smith-conjecture`, contribution `mrcoven94-5`. Write $c=\ln(p/\delta_{\rm death})-1$, $\tau=\delta_{\rm death}h$ for the normalized delay, $K=1+c$, $s=c\tau$ and $r=1/c$. If mortality is normalized to one, $c=\ln p-1$. The theorem concerns convergence to $K$ for every continuous nonnegative history that is not identically zero.

**Result.** For every $c\ge20$, global attraction holds at every positive delay up to and including the first Hopf value
$$
0<s\le H(r)=\frac{\arccos(-r)}{\sqrt{1-r^2}}.
$$
The uniform result from #642 also holds here. For every $c\ge25/18$ the interval $1.5\le s\le\pi/2$ is covered. The first Hopf product decreases to $\pi/2$ as $c\to\infty$. The Liz–Tkachenko–Trofimchuk (LTT) product boundary tends to $3/2$ since $L(c)=(\log(1+r)-\log(1+r^2))/r=1-3r/2+O(r^2)$.

The threshold drops by a factor of 625 from $c=12500$ in #642. Two estimates had to meet there. Its cubic history expansion was used up to absolute deviation 0.00271 and the final near-Hopf profile band had reciprocal width 0.00008. To move that join we first bound the linear coordinate by rotating to a real phase and use a first moment in the estimate for the zero-projection error. We cancel the transport and boundary defects through weighted degree six. This permits deviation 0.063. An interpolated target follows the shift in the opposite peak, allowing the finite calculations to reach the enlarged analytic neighborhood. No periodicity assumption is needed. The mathematical reduction and proof are for review. The program checks the numerical inequalities with integers and rationals.

**Remaining gap.** This is partial progress on Smith's conjecture. Some delays below and at Hopf remain unproved here for $1<c<20$. For example at $c=10$ the bridge reaches $s=1.651$ while $H(0.1)>1.67$. The finite grid starts at $1+10^{-33}$.

## Finite area and comparison

The exact area of the specified rational rectangles in $(c,\tau)$ is **12269.87888367038947155933510730810230351612091064453125**. Every rectangle lies strictly above the LTT delay criterion and strictly below Hopf. Neither the curve itself nor an infinite tail contributes to this count.

| $c$ interval | Rectangles | Exact area |
|---|---:|---:|
| $1+10^{-33}$ to 1.39 | 6,747 | 1.22697762022603864850444807360647 |
| 1.39 to 2.4 | 4,371 | 0.1900874045064943267 |
| 2.4 to 5 | 5,873 | 0.0689154370167636855 |
| 5 to 10 | 5,546 | 0.046450103920896827 |
| 10 to 50 | 12,877 | 0.1169239986739083251 |
| 50 to 500 | 18,422 | 0.1663997796941385334 |
| 500 to $500\cdot2^{250000}$ | 134,217,728,000,000 | 12268.06312932635123121313065923449583351612091064453125 |

The 134,217,728,053,836 rectangles have disjoint interiors. Through 500 the area increases from 1.78521712130869059600444807360647 to **1.81575434403824034620444807360647**. At the identical final cutoff as #642 the gain is **0.03281402919627921544784754523076117038726806640625**. The remaining gain beyond 500 comes from higher dyadic product tops and a fourfold subdivision. At #612's cutoff $500\cdot2^{10000}$ the total is **492.53748129380589961638236450798576451465606689453125**. Both the previous and current strips have infinite area by integration of a positive constant times $1/c$.

Run `python -I run.py` on Python 3.12 with the standard library. The program rejects optimized execution. It checks 99 original and 432 additional signed profile cells, 2,350 weighted cells, frequency inequalities, the small-amplitude constants and all rectangle families. The last line is the exact singleton interval in rational strings.

Offline Docker replay in `lts-biology-run:ba0c7bb96b07` with one CPU and only `run.py` mounted took 94.75 seconds and emitted 1,613 bytes. A separate isolated replay with `runpy` took 75.80 seconds, measured 82,988 KiB peak process RSS and 80,392,192 bytes cgroup peak memory, and reproduced the same interval. The image returned status 1 for both `-O` and `-OO`.

Additional local checks evaluated both polynomial defects directly on each of the ten reciprocal intervals, using the exponential form of the feedback and differentiating the two complex variables separately. Every coefficient through weight six enclosed zero. Four tests with rational unit phases gave exact zero coefficients. The scalar tail bounds were checked by subtracting low-degree terms from full majorants. These tests supplement the algebraic cancellation proof below.

An independent Taylor-series convolution checked the Bell derivative bounds, and full knot enumeration checked all weighted tests without hull deletion. Moment checks covered every quadrature row and all 268 shifted targets. All 531 profile tests passed with direct signed endpoint sums. The inherited frequency witnesses also passed without coefficient shortening or the second-derivative shortcut. Recalculating the 47,089 columns from 1.39 to 500 with rational delay expressions showed that every column contains its #642 predecessor, with 25,754 strictly enlarged. Separate knot sums checked the two dyadic totals, and Machin's identity checked the lower bound for $\pi/2$.

## Published sufficient conditions

Write $x'=-x+f(x(t-\tau))$, $f(x)=x e^{K-x}$. By steps and variation of constants, the solution exists globally, stays nonnegative and is positive after one delay. Indeed a history positive anywhere is positive on an interval, giving positive forcing for a nontrivial interval if needed. The forcing on the nonnegative axis is bounded.

* [Liz, Tkachenko and Trofimchuk, SIAM J. Math. Anal. 35 (2003), Theorem 2.1, (2.2), p. 599](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) gives attraction for $e^{-\tau}>L(c)=c\log((c^2+c)/(c^2+1))$. We use the strict sufficient side only to extend the product strip. Every counted rectangle satisfies the opposite strict inequality.
* [Liz–Röst (2009), DCDS 24, Lemma 7, (2.3), Theorem 8 proof and Corollary 9, p. 1220](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf#page=6), with $\mu=1$, give positive finite limiting endpoints and inclusion of their interval in its image under $g_1=K+(1-e^{-\tau})(f-K)$. Here (U) holds since $f(0)=0$, $f\ge0$ on the positive half-line, $f(\infty)=0$, $f'(x)=(1-x)e^{K-x}$ and $f''(x)=(x-2)e^{K-x}<0$ up to the peak at 1. Also $f'(0)>1$, $K>1$. As in the proof of Theorem 8 the limiting interval contains $K$ and is contained in $[g_1^2(1),g_1(1)]$.
* [Hale–Verduyn Lunel (1993), Introduction to Functional Differential Equations](https://doi.org/10.1007/978-1-4612-4342-7), Chapter 4, Lemma 1.3 on p. 103, Definition 2.2 on p. 104 and Lemma 2.1 on p. 105, give an attracting compact invariant omega limit set for this orbit, with a complete trajectory in the set through each point. In the continuous history space the solution maps form a continuous semiflow by steps. The right hand side is Lipschitz on bounded sets and takes bounded sets into relatively compact subsets of the real line. Boundedness gives a uniform derivative bound on the tail, hence precompactness by Arzelà-Ascoli. Equivalently the attraction step uses Chapter 5, Definition 3.1 and Theorem 3.1, p. 143, with the constant zero functional on the compact orbit closure. The extrema of current evaluation on the omega limit set equal the two limiting endpoints, by precompactness. Every complete trajectory there is smooth by repeated differentiation on the entire line.

One can also construct the required complete trajectories directly. For any limit history choose times $t_j\to\infty$ realizing it. The translates $x(t_j+\cdot)$ are uniformly bounded and eventually uniformly Lipschitz on each bounded time interval. A diagonal Arzelà-Ascoli subsequence converges on compact intervals. The integral equation passes to the limit by continuity and every translated history of this limit is itself a limit history. If convergence to $K$ fails, some sequence of current values stays a fixed distance away, yielding such a limit history with current value different from $K$.

Linearization at $K$ in normalized time gives characteristic equation $\zeta+1+c e^{-\tau\zeta}=0$. At $\zeta=i\omega$ with $\omega>0$ this gives $\omega=\sqrt{c^2-1}$ and $\omega\tau=\arccos(-1/c)$ modulo $2\pi$, giving the stated first Hopf product. The argument below proves convergence also at this first imaginary-root value.

The test below checks that the only possible current value on this invariant set is $K$. Invariance then makes every history there constant, which gives convergence by the cited theorem. The computations are finite necessary inequalities for an extremum in that theorem. Extrema of different signs need not occur on the same trajectory.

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

Indeed $(e^{rsu}-1)/r=v/(1-rv)$. The denominator is checked positive. Apply $J_+$ to this cap, also valid when the actual signed value is negative. Extend the nonnegative increasing majorant to $h$ and use 64 right endpoints. Call this upper sum $I$. We have $D\le I-\theta P$. A second bisection retains a left cut $z$ only when $J_+(z)\le r_0(I-\theta z)$ with outward rounding. For $P\le z$ this implies $D\le I-\theta z$ by stationarity, since actual $r>0$. For $P\ge z$ the integral gives the same bound. An initial zero cut always works. Intersect with the old cap and repeat for both signs up to 22 times (32 on the new grids). The loop may stop as soon as both requested bounds hold. No convergence assumption on these updates is needed.

### The common amplitude parameter

Each band has a continuous, nondecreasing piecewise linear $b(a)\ge1$. Its knots come from the integer witnesses. The program checks consistency, monotonicity and coverage, and checks $m\le a_{\max}$, $d\le a_{\max}b(a_{\max})$, $R a_{\max}<1$. Take the least $a$ such that all current values lie in $[-ab(a),a]$. If positive, one face is attained, either $y_0=1$ or $y_0=-b(a)$, where $y_i=y(i/n)$. These alternatives are excluded by the tests below, using the small-trajectory lemma in the last corner near Hopf. Their amplitude intervals include zero as an endpoint by continuity. For the interpolated LP test it suffices to use $b_0=b(l)$ and $b=b(t)$ on $l\le a\le t$. For the profile test $b$ is affine within each tested cell.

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

This step is what permits the higher ceiling even at very small amplitudes. The direct single inequality at the current peak loses accuracy when nearby samples are treated as unrelated. Here two fixed data, the current face and the stationarity constraint one delay back, are used to bound a whole sequence of earlier values successively. There is no assumption that the opposite peak occurs at a prescribed time.

`PROFILE` specifies $r,s$ rectangles by their four corners, amplitude ends and $b$ ends in units $1/Q$, $Q=10^9$, followed by face, $n$, number of delays and iteration limit. The ceiling is 1.568 and the floor is 1.5. Each sweep uses the five-node forward row over $T=7n$ panels, with all required samples including the last four extra positions under the same global bounds. To bound $y_j$, add $\sum_i w_i T_i$ to it. Choose reference constants $p$ and $d_i$ near $sr$ and $sG_z(a,r,y_i)$. Define

$$
f_i={\bf1}_{i=j}+w_{i-1}-w_i-pq_i-d_i q_{i-n},\quad
V_i=(sr-p)y_i+sG(a,r,y_{i+n})-d_{i+n}y_{i+n}.
$$

Then $y_j$ lies within the weighted quadrature error of $\sum f_i y_i-\sum q_i V_i$. All out-of-support weights are zero. In `adjoints` the weights come from forward substitution to make most $f_i$ small. Two free impulses at 0 and $n$ are combined with the target impulse to suppress two tail coefficients. This only suggests integers. The checker recomputes every coefficient including the uncancelled tail, allowing arbitrary choices of weights and reference slopes.

Keep $f_0 y_0$ and $f_n y_n$ and bound all other terms by $b|f_i|$. For the signed $y_n$ term use the exact identity, with any positive $d$,

$$
y_n=(-r y_0-G(a,r,y_n)+d y_n)/d .
$$

Use the current sample ranges on the right. At fixed parameters bound each linear term by endpoints and each nonlinear term by its endpoint range with the chord remainder. In $V_i$ the nonlinear expression is convex on this domain, so the chord error is needed only below. `vl,vh` enclose the $V_i$, and `yl,yh` enclose the stationarity expression. Multiplication by $-q_i$ reverses the bounds for positive $q_i$.

For fixed samples on the right, after substituting the prescribed $y_0$ in the two retained terms, the expressions are separately affine in $s,r$ and are interpolated at the two amplitude ends with the error `ca` on each $G$. In $V_0$ the current sample can simply vary independently over its full interval. All these intervals are common to the parameter box, so taking the worst corner after adding the terms is valid. For the positive face, bound $y_j+b(a)$ directly, taking advantage of affine $b$. For the negative face bound $y_j$. Intersect all samples with the resulting ranges simultaneously, subtracting the full interval for $b$ if it was added. An empty range, an upper bound below zero for $y_j+b(a)$, or a lower bound above 1 for $y_j$ is a contradiction. Reducing the number of target samples in the final sweep is harmless. The test succeeds only on a strict contradiction.

### The nine-node extension

The calculation in `extra` uses the same identity with a different quadrature matrix. At panel $i$ take $h=\min(i,3)$ and use the nine nodes $-h,\ldots,8-h$ relative to $i$. The four rows in `ROW9` have common denominator $3628800n$. In order of increasing $h$ the absolute panel errors are at most

$$
\frac{D_{10}}{7257600 n^{10}}\,(57281,10625,3969,2497)_h .
$$

`quadrature` independently integrates all four Lagrange bases and the node products as rational polynomials. The shift keeps the last five extra positions after $T$ and reduces the error throughout the interior. With $n\ge8$ the delayed column $i-n$ only involves panels strictly before $i$, so the adjoint proposal still uses a forward recurrence. In the check, `cols` holds every nonzero contribution of a panel to a column. The full sample indices are $0,\ldots,T+n+4$. For example, the last panel has index $T-1$, its last node is $T+4$, and the delayed evaluation there has index $T+n+4$. A sweep may restrict its targets to a shorter prefix or just the vicinity of the opposite peak. Untested positions retain their previous enclosures except for the interpolation step below. Every selected target still uses the full quadrature matrix and tail error.

The bit string `SPARSE` selects a shortcut in preliminary sweeps. It is indexed by the 432 extension cells in execution order, then the 99 original cells. For a selected cell only even sample indices are targeted in ordinary nonfinal sweeps. Intersect the odd samples between them, including the first sample between indices 0 and 2, with the average of their neighbors enlarged in both directions by $D_2/(2n^2)$. This is the two-node interpolation error on width $2/n$. All residuals continue to include every column. The bits only select which inequalities to try.

### Off-grid targets and the new covering

Starting after two ordinary sweeps the checker can test a time between nodes before the next sweep. It uses this test alone at the final iteration of a shifted cell. The opposite peak shifts with both reciprocal parameter and amplitude. The shift is only a proposal. No extremum is assumed at the proposed time. For the new cells use $2+\xi/n$ with $|\xi|\le3$, choosing $Q\xi$ in `m` by an integer approximation to $Qn(\text{side}\cdot a_{\rm mid}/4-1.27r_{\rm mid})$. At indices $2n+i$, $-3\le i\le3$, use the coefficients
$$
c_i=Q^{-1}\left\lfloor Q\prod_{-3\le h\le3,\ h\ne i}\frac{\xi-h}{i-h}\right\rfloor .
$$
Replace the target impulse by this vector in the formula for $f$. By Lagrange interpolation and $|y|\le2$, include the additional absolute error
$$
\frac{D_7}{7!n^7}\left|\prod_{h=-3}^3(\xi-h)\right|+16/Q.
$$
Here $D_7$ bounds the derivative of the sample function itself. The seven coefficient floors cost at most $14/Q$. The vector used in the adjoint proposal can be arbitrary. For this target use $p$ near $sr$ and four corrections by subtracting estimates of $pq$ from the target for the forward substitution. Each final residual uses the original rounded interpolation vector and the computed weights. Only a strict contradiction is used. An unsuccessful off-grid trial never updates a range. Ordinary nine-node sweeps keep $p=0$. For speed the two extrema of a linear form on independent intervals are computed using twice the center and twice the radius.

Put $P(r)=1.570796327+r+0.85r^2$. Write $P_{ij}$ for its chord on $[i/1000,j/1000]$. We prove below that $H<P$. All new grids in `extra` use $Q=10^{14}$ after clearing scale-dependent caches. The variable $x$ in the knot list denotes $a=x/1000$. Use $b(a)=1+(B/1000)a+0.32a^2$ at the knots, with both added terms rounded down on scale $Q$. Join by straight lines. Use the following closed bands, with endpoints rounded only as specified by the code.

* For large amplitudes use $(i,j)=(0,25),(25,50)$, from $x=240$ by steps of 40 through 600 and 640 respectively. Take $B=588,565$ respectively. The ceiling is $P_{ij}$. The width rounds the right ceiling minus 1.568 up to the next multiple of $10^{-6}$, so the floor is at most 1.568 everywhere. The initial caps use the same upper chord with reciprocal steps 0.002 and 0.004 respectively, 128 right endpoints and up to 32 iterations. Use $(n,k,\text{iterations})=(9,8,7)$.
* Use the lower band on successive intervals cut at $0,12,25,35,43,50$ in thousandths. The ceiling is $P_{ij}-0.0037$, with width calculated as for the large cells from this ceiling. Take $x=0,30,60,90,120,160,200,240$, $B=594-\lfloor45(i+j)/100\rfloor$ below 240 and the corresponding large-grid $B$ at 240. Use $(8,8,6)$.
* Use the upper band on ten intervals of length 0.005 with ceiling $P_{ij}$ and width 0.0038. Use $x=60,71,85,102,124,150,180,210,240$, $B=599-\lfloor45(i+j)/100\rfloor$ below 240 and the same large-grid join. Use $(8,9,5)$. Extend to zero by a line from $(0,1)$. If the least amplitude is at most 0.060, then $|K-x(t)|\le0.060 b(0.060)\le0.063$, and the lemma below applies since $0\le H-s\le0.0038$ for the requested points in this band.

The high-band chord exceeds $P$ by at most $0.85(0.005)^2/4<0.0001$, so its floor never exceeds the lower-band ceiling. The lower ceiling and the upper ceiling are both bounded by the large-amplitude chord by convexity on nested intervals. For each parameter pair choose one applicable smaller-amplitude grid and join it to the large grid in the same half at 240. The program checks all consecutive knot pairs for monotonicity. This proves coverage from 1.568 through $H$.

On $0.05\le r\le0.24$ retain the five rows of `MIDDLE` from #642. The two lower product ends are joined by a line and the upper line adds the specified constant width. All four reciprocal and product endpoints and the width use thousandths. The maximum amplitude is the last entry divided by 100. Use steps of 0.04 with knot values $1+(\text{base}/100)a+0.26a^2$ rounded as above. The preliminary caps here use respective reciprocal steps 0.006, 0.004, 0.002, 0.004, 0.001 with 128 right endpoints and up to 32 iterations. All tested profile amplitudes satisfy $r(1+a)<1$.

For sloping bands, at fixed vertical offset, $sr$ differs from its endpoint chord by at most $\Delta r\,\Delta s/4$, where $\Delta s$ is the rise of the top line. Its coefficient in $V_i$ is $y_i+B(a,y_{i+n})$, bounded in magnitude by $b+4$ by the integral formula. This explains `perr`. The other dependence on $r$ is affine and vertical interpolation at fixed $r$ is exact. The stationarity substitution has no $s$ dependence. The uppermost product and largest reciprocal provide common derivative bounds.

## Small complete trajectories through Hopf

**Lemma.** For $0<r\le0.05$ and $0\le\delta=H-s\le D=0.0045$, any compact invariant limiting set as above with $|K-x|\le X_*=0.063$ consists of the equilibrium.

The interval calculations also include the limiting value $r=0$. Set $w=\sqrt{1-r^2}$, $h=\arcsin r$, $\theta=\pi/2+h$, $H=\theta/w$, $\lambda=i\theta$, $\eta=e^{-\lambda}=-r-iw$ and $J=1-H\eta$. The sine sums through degrees 55 and 37 give $2\,\text{HALF}<\pi<3.141592654$. Using $r\le h\le r/w$, $w>0.9987$ and $1/w-1=r^2/(w(1+w))$ gives
$$
\text{HALF}+r+0.785r^2<H<P(r)<1.623 .
$$
For the lower bound use $1/w\ge1+r^2/2$. For the upper bound the quadratic coefficient beyond $1.570796327+r$ is at most $1.570796327/(w(1+w))+r/w^2<0.85$.

Use forward time in units of one delay and put $X=K-x$, $X_t(v)=X(t+v)$, $-1\le v\le0$. Write
$$
X'=-s(rX+G(1,r,X(t-1))),\qquad
G(1,r,u)=\sum_{k\ge1}\frac{1-(k-1)r}{k!}u^k=u+N(u).
$$
For $|u|\le t<1$, $|N|\le t^2/(2(1-t))$ and $|N'|\le t/(1-t)$ by the series. Indeed the absolute coefficients for $k\ge2$ are at most $1/2$ and after differentiation at most 1, using $|1-(k-1)r|\le k-1$. After degree six the tail is at most $t^7/(7!(1-t))$, since the seventh coefficient is at most $1/7!$ in magnitude and for $k\ge8$ one may use $k/k!$.

### A projection estimate with a first moment

Define $P_0\phi=\phi(0)-H\eta\int_{-1}^0 e^{-\lambda v}\phi(v)\,dv$. Its norm is at most $1+H$. Integration by parts gives
$$
P_0\phi'=\lambda P_0\phi+\phi'(0)+H(r\phi(0)+\phi(-1)).
$$
It sends $e^{\lambda v}$ to $J$ and the conjugate to zero. For a real history with zero projection take the real part plus half the imaginary part. With $u=-v$, the absolute kernel is
$$
k(u)=H|{-}\sin(\theta u-h)+\tfrac12\cos(\theta u-h)|.
$$
On the angle interval $[0,\pi/2]$ the absolute trigonometric factor integrates to $\sqrt5-3/2$ by splitting at $\arctan(1/2)$. The extra interval $[-h,0]$ costs at most $h/2+h^2/2$. Divide by $w$ to obtain $\int_0^1 k<0.77$. Also $k\le H\sqrt5/2<1.82$. Hence $\int_0^1 uk(u)du\le0.77-0.77^2/(2\cdot1.82)<0.61$. This follows by comparing with density 1.82 on the rightmost interval of length $0.77/1.82$ and zero elsewhere, integrating the difference against $u$ minus the left endpoint of that interval.

Suppose $R(t,v)=X_t(v)-U(v,z(t))$ has zero projection, and $|\partial_t R-\partial_v R|\le T$ on complete trajectories. Along the characteristic from $(t-u,0)$ to $(t,-u)$ the difference is at most $uT$. With $C=\sup |R(t,0)|$, projection gives $C\le0.77 C+0.61 T$. Consequently
$$
W=\sup|R(t,v)|\le fT,\qquad f=1+0.61/(1-0.77).
$$

First apply this to the linear coordinate $z_0=P_0X_t/J$ and $U=e^{\lambda v}z_0+\mathrm{c.c.}$, with c.c. denoting the complex conjugate. Integration by parts gives
$$
|z_0'-\lambda z_0|\le e_0=\frac{D(1+r)X_*+H X_*^2/(2(1-X_*))}{|J|}.
$$
Thus $T=2e_0$. At any time rotate $z_0$ to the real axis by a time shift of absolute value at most $\pi/(2\theta)\le1$. The actual shifted coordinate differs from this rotation by at most $e_0$ by integrating in rotating coordinates. At that time twice the absolute real part is at most $X_*+C$. This proves $|z_0|\le X_*/2+f e_0$. This preliminary estimate avoids the loss from bounding the initial coordinate by the full projection norm.

### Polynomial construction

Use $M=0.045$. In `model` construct a real history $U$ and a complex field $F=\lambda z+V$. All derivatives in $z$ are real derivatives in the plane. Give $z,\bar z$ weight one and $\delta$ weight two. The history terms indexed by $(i,j,l,b)$ are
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

### Bounding all higher terms

Use ten closed intervals of width 0.005 in $r$. The class `I` rounds endpoints outward to multiples of $10^{-16}$ at each operation. Complex multiplication is rectangular and division uses the conjugate and an interval for the squared modulus checked strictly positive. For square roots use integer square root after scaling by $10^{28}$ and flooring. Adding one to the integer root gives an upper bound after division by $10^{14}$.

Let $u_n,d_n,v_n$ be sums of absolute coefficient bounds at weight $n$ for $U,U_z,V$ respectively, including factors $M^{i+j}D^l$ and for $d_n$ the additional factor $(i+j)/M$. Since $|v|\le1$ and phases have modulus one these are uniform majorants. The derivative series retains the original index $n$. Denote the three arrays by $u,d,v_*$, their sums by $t,d_*,v_{\rm sum}$ and polynomial multiplication by convolution. Write $[p]_{>k}$ for the sum of entries with index greater than $k$. Form
$$
g=\sum_{k=1}^6 u^k/k!,\quad R_7=t^7/(7!(1-t)),\quad q=M\min(M^2,D).
$$
For any $|z|\le\rho\le M$ let $K_0=\rho(\delta+\rho^2)$. Each omitted monomial contains at least one $z$ or $\bar z$. If it contains $\delta$, its ratio to the majorant at $M,D$ is at most $\rho\delta/(MD)$. Otherwise it has at least three amplitude factors and the ratio is at most $\rho^3/M^3$. Hence one may multiply all tail bounds by $K_0/q$. This also holds termwise for the exponential series majorized by $R_7$.

For example, each monomial in the transport remainder comes from differentiating one history term and multiplying by a field term. The field term always contains at least one amplitude factor. This ensures the scaling by $K_0$ remains valid also for terms containing powers of $\delta$ and only one amplitude factor.

The two defects are bounded by $a_T K_0,a_B K_0$ respectively, with
$$
a_T=[d v_*]_{>6}/q,\qquad
a_B=a_T+\{(H+D)R_7+H[g]_{>6}+D(r[u]_{>4}+[g]_{>4})\}/q .
$$
The derivative in $U_z V$ lowers weight by one, so the first bound conservatively includes index seven as well as all larger indices. The shifted cutoff four accounts for multiplication by $\delta$. The computed inward coefficient
$$
m=\min(-\Re V_{101},-\Re V_{210})-[v_*]_{>3}/q>0.25
$$
gives $\Re(\bar z F)\le-m\rho K_0$ at $|z|=\rho$.

### Inverting the projection and excluding a maximum

Solve $P_0 X_t=P_0 U(\cdot,z)$ by moving the terms after $Jz$ to the right and dividing by $J$. On $|z|\le M$ this maps into the interior and is a contraction. The code verifies
$$
X_*/2+f e_0+(1+H)(t-2M)/|J|<M,\qquad
I_*=(|J|-(1+H)(d_*-2))^{-1}>0.
$$
Thus the solution depends continuously on the history, is differentiable along complete trajectories by the inverse function theorem, and the inverse derivative has norm at most $I_*$. In particular the nonlinear part has derivative bounded by $d_*-2$, so after applying the projection and dividing by $J$ the Lipschitz constant is strictly below one. The code uses upper bounds for positive numerator quantities and a lower bound for $|J|$ throughout.

Let $\rho$ be the maximum of $|z|$ on the compact invariant set, $E_0=\sup|z'-F|$ and $W$ the history error above. These suprema are finite by the inverse bound and bounded derivatives. The characteristic estimate gives $W\le f(a_TK_0+d_*E_0)$. Differentiate the projection equality and apply integration by parts to $X_t-U$ with zero projection. The linear feedback at $H$ cancels. The current part of the transport defect is already in the boundary defect, leaving only its integral part of norm at most $H$. Since $X_*\le t<1$, the remaining feedback difference is bounded by $LW$, $L=D(1+r)+Ht/(1-t)$. Therefore
$$
E_0\le I_*((a_B+Ha_T)K_0+LW),\qquad
E_0\le\frac{I_*(a_B+Ha_T+Lfa_T)}{1-I_*Lfd_*}K_0 .
$$
All denominators are checked positive and the last factor is below 0.11 on every interval. At a maximizer with $\rho>0$ a complete trajectory has zero derivative of $|z|^2/2$, yet this derivative is at most $(-0.25+0.11)\rho K_0<0$. Thus $\rho=0$, forcing $E_0=W=0$. This includes $\delta=0$.

## Interpolated weighted tests, $0.04\le r\le0.72$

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

The LP search used SciPy/HiGHS on sampled graphs, then tried progressively finer integer grids. Only the resulting integers matter. To fit the evidence size limit, `PACKED` is whitespace-separated Base85 text containing one LZMA stream of signed integers. Each integer uses little-endian base 128 with continuation bit, mapping nonnegative $x$ to $2x$ and negative $x$ to $-2x-1$. There is no executable content in the encoding. The decoder reads

1. Band count, then per band $r_0,R,P(r_0),P(R),w,a_{\max}$, initial enclosure step and cell count.
2. Per cell $l,t,b_0,b$, the two offsets, face, $n$ and integer weight unit.
3. Four rows in order lower $r$ then higher $r$, lower $s$ then higher $s$ within each. Two cumulative sums per row recover $5n$ weights and a multiplier, all scaled by the unit divided by $10^7$.

The units here are $1/Q$ with $Q=10^9$. The program checks the band and face tilings, common amplitude knots, bounds and every weighted test after decoding, and rejects surplus data.

## Small parameters through $c=1.39$

Use $F_c(z)=(1+c-z)e^z-1-c$. For $[L,C]\times[t_0,t]$, take $0\le\theta\le e^{-t}$. Corollary 9 gives caps $d=(1-\theta)(e^C-1-C)$, $m=-(1-\theta)F_C(-d)$ as above. Both expressions for the magnitudes are nondecreasing in the upper parameter and in $1-\theta$ since $F_c$ increases on the negative axis and $\partial_c F_c=e^z-1$. The checker takes $\theta=0$ if $t>7$. Near the tip, $C\le1+10^{-10}$, the check $e^C<2.75$ implies $d<0.75$ and $m\le Cd<1$ by the negative sector estimate below. On the other columns the program checks $m<L$ directly.

In forward time $u=K-x$ satisfies $u'=-u-F_c(u(t-\tau))$. For $z<0$, $0<F_c(z)/z\le c$ by averaging $(c-v)e^v$ on $[z,0]$, where this integrand is increasing. For $0<z\le m$, the quotient is positive and bounded by
$$
F_C(z)/z=\sum_{j\ge0}(C-j)z^j/(j+1)! .
$$
The polynomial through degree 20 is an upper bound since all omitted terms are negative. It is concave for $z\ge0$ since $C<2$. Evaluate its tangent at the recorded trial and maximize at the two ends. For trial zero use the sharper quadratic calculation. The second derivative of $(C-v)e^v$ for $v\ge0$ is at most $C-2$. Averaging its Taylor majorant gives $C+(C-1)z/2+(C-2)z^2/6$, bounded above by $C+3(C-1)^2/(8(2-C))$.

All checks put this sector bound strictly below $k$. By continuity choose a cutoff slightly above $m$ and below $c$ still in sector. The limiting bounds put every sufficiently late history below it. Extend $F_c$ above that cutoff by the line through the origin and the cutoff value, giving a globally Lipschitz $W$ satisfying $0\le zW(z)\le kz^2$ and agreeing on the tail.

For the Popov argument see also [Wigren, manuscript pp. 9–10, Definition 4, Lemma 2 and (37)](https://www.diva-portal.org/smash/get/diva2%3A1869830/FULLTEXT01.pdf#page=9). Here is the direct energy argument. If $u$ eventually has one weak sign then $(|u|)'\le-|u|$ almost everywhere after another delay. Otherwise restart one delay after a sufficiently late zero. For $v(t)=u(t-\tau)$ the feedback relation is $v=u_2-g*W(v)$ on the positive half-line with $g(t)={\bf1}_{t\ge\tau}\exp(-(t-\tau))$ by variation of constants. Here $u_2$ equals the delayed initial history up to $\tau$ and $\exp(-(t-\tau))u(0)$ thereafter. The pieces join continuously and $u_2(0)=0$, so its zero extension and weak derivative are square integrable.

Take $f_T={\bf1}_{[0,T]}W(v)$. By the sector and the chain rule,
$$
\int_0^T f_T(v+qv')\,dt\ge \|f_T\|_2^2/k +q\int_0^{v(T)}W(z)\,dz\ge\|f_T\|_2^2/k .
$$
In this integral one can use the truncated input in the convolution by causality, also for its derivative since $g'=\delta_\tau-g$. Move the convolution to the left and apply Plancherel on the line. The multiplier is the frequency expression below after taking the real part. Its uniform positive lower bound $\epsilon$ yields $\epsilon\|f_T\|_2^2\le \|f_T\|_2\|u_2+qu_2'\|_2$. Thus $W(v)\in L^2$ and $v\in L^2$ by convolution with $g\in L^1$. The bounded derivative on the tail implies convergence to zero, since otherwise disjoint intervals of fixed positive length contribute a fixed positive amount each to the squared integral.

### Popov and the two grids

Check
$$
1/k+\operatorname{Re}[(1+iq\omega)e^{-i\omega\tau}/(1+i\omega)]>0.
$$
For $0\le q<1/k$ the modulus decreases to $q$ and is $1/k$ at $\omega=\sqrt V$, $V=(k^2-1)/(1-k^2q^2)$. Strict positivity up to this endpoint gives a uniform margin by continuity and the strict limit.

For the 2,070 tip columns take 90 equal widths per decade of $c-1$ from $10^{-33}$ to $10^{-10}$, $k=C+(C-1)^2$, $q=0$ and $t=\lfloor3.14159/\sqrt V\rfloor-3$. This is an integer square-root calculation. The phase magnitude on the band is at most $(t+1)\sqrt V\le\pi-2\sqrt V$. The cosine is at least $-\cos(2\sqrt V)>-1/k$ by the checked degree-four cosine bound. The modulus is at most one. Thus the strict test holds, also for sufficiently small positive $q$ since the change is at most $q$ uniformly. For Hopf, $\sqrt{C^2-1}\le\sqrt V$ and $\arctan\omega\le\omega$, so the local boundary phase $\pi$ is not reached. The lower delay is 80. The positive Taylor sum gives $e^{80}>10^{34}$, while $L(c)\ge c(c-1)/(c^2+c)>10^{-34}$ by $\log(1+z)\ge z/(1+z)$.

The remaining 2,489 columns use the first part of the LOW witnesses from #461. The same Base85, LZMA and signed integer encoding stores these five columns in sequence. Apply four successive prefix sums per column to undo differencing, then transpose to obtain the rows. Each row encodes $C-1,t_0,t,k$ and the trial in units of $10^{-14},10^{-9},10^{-9},10^{-15},10^{-9}$. The last right end is clipped to 1.39 after checking the full column. Take $q=1/(1+tk^2)$. The phase magnitude $\omega\tau+\arctan\omega-\arctan(q\omega)$ is nonnegative and increases with delay. At $\tau=t$ it increases in frequency because $t>q$. The checks $t\sqrt V<\pi$ and
$$
(1+qV)t\,\operatorname{sinc}(t\sqrt V)+(1-q)\cos(t\sqrt V)>0
$$
place the final phase below $\pi$ since it is below $3\pi/2$ and its sine is positive. Here $\operatorname{sinc}(x)=\sin(x)/x$ with value 1 at zero. The worst delay is therefore $t$. Multiplying the frequency expression by $1+\omega^2$ and setting $x=\omega^2/V$, $Z=t^2V$, gives
$$
(1+Vx)/k+(1+qVx)\cos\sqrt{Zx}
-(1-q)tVx\,\operatorname{sinc}\sqrt{Zx}.
$$
The alternating tails give cosine through degree 30 from below, and sine through degree 29 from above or 31 from below as required. The code clears denominators. To reduce integer sizes it then divides all coefficients by the same power of two, rounding down. This preserves a lower bound on $[0,1]$. For a degree-$d$ Bernstein basis, $x^i$ has coefficients $\binom ji/\binom di$ for $j\ge i$ and zero otherwise by the binomial theorem. The conversion scales by $d!$. Positive coefficients imply positivity since the basis is nonnegative and sums to one. If the smallest second difference $m$ of the current Bernstein row is positive, the polynomial on its normalized interval has second derivative at least $d(d-1)m$, by twice differentiating the basis. The inward endpoint derivatives are $d(b_1-b_0)$ and $d(b_{d-1}-b_d)$. At either end with value $a>0$ and inward derivative $b$, the lower Taylor quadratic is positive on the interval if $b\ge0$ or $b^2<2ad(d-1)m$. Otherwise midpoint de Casteljau subdivision by consecutive averages gives coefficients on both closed halves (expand the Bernstein basis after each affine substitution). The integer row sums scale each child by $2^d$. Unresolved nodes raise an error.

For zero-based indices 300 through 2488 except 989, raise the top on the left half of the original, unclipped column. With left and right endpoints $L,C$, use $C'=(L+C)/2$, keeping $t_0$ unchanged. The two trial and gain parameters are averages of the preceding and current ones. The new top is 45 percent of the preceding top plus 55 percent of the current top. These are only proposals. The program rechecks the cap $m<L$ at the new top and $C'$, the sector on the larger interval $[0,C']$, and every frequency and Hopf inequality at the new corner. The original LTT check applies unchanged. The new top is strictly higher in each case. Index 989 is kept at the original top because the averaged trial did not certify that improvement. The final clipped column still includes its original midpoint. Count one rectangle over each half, using the old top on the right.

## Gap geometry, projection and counting

$L(c)$ increases for $c>1$. Differentiate $c\log(1+z)$ with $z=(c-1)/(c^2+1)$ and use $\log(1+z)\ge z/(1+z)$. After clearing positive factors the lower bound has numerator $(c-1)(c^2+1)+c(1+2c-c^2)=c^2+2c-1>0$. The Hopf delay decreases since its numerator decreases and its denominator increases. Thus LOW checks the LTT inequality at the lower left using the alternating logarithm through degree 18 and the positive exponential through degree 96. At the upper right it checks $t\sqrt{C^2-1}<3.14159$ and $\cos(t\sqrt{C^2-1})>-1/C$. The checker brackets $\pi$ between 3.14159 and 3.1415926536 by opposite strict sine signs using the lower degree-31 and upper degree-33 Taylor bounds and $3<\pi<4$.

For each inherited scaled band $[r_0,R]$, $s\in[P(r)-w,P(r)]$, the top product is bounded by $S=P(R)$. The Hopf product $\arccos(-r)/\sqrt{1-r^2}$ increases. The same squared-angle and cosine tests at $(r_0,S)$ give strict separation on the whole band. For the product strip we check $P(r_0)\ge1.568$. If the lower product is above 1.5, LTT covers everything up to and including that lower product. In detail, subdivide the reciprocal parameter in intervals $[i,j]$ of width at most $10^{-5}$ and compare a lower bound for $\exp(-j(P(j)-w))$ with an upper bound for $L(1/i)$. This works by monotonicity. The zero-end band has floor 1.5. Thus the uniform theorem uses published LTT only where its strict hypothesis was verified.

Both logarithm checks in `geometry` and `gap_floor` use
$$
\log((1+x)/(1-x))=2\sum_{k\ge0}x^{2k+1}/(2k+1)
$$
by integration of the geometric series. Use $x=(c-1)/(2(c^2+1)+c-1)=r(1-r)/(2+r+r^2)$ and multiply by $c$. The upper test uses $x<1/8$ with the series through power 19 and twice the next power inside the factor 2. For the rectangle floor take the lower truncation $L_-$ and repeat with $y=(1-L_-)/(1+L_-)<3/4$, through power 79 with three times the next power. These tails follow by geometric summation. Upper computations round up at every multiplication and division, lower ones round down. Adding one more unit gives a strict upper bound for $-\log L(c)$.

Starting at 1.39, take the next right end $C=c+10^{-7}\lfloor10^7 c/8000\rfloor$ clipped at each table endpoint through 500. In each band intersected by $[1/C,1/c]$, let $x,y$ be the left and right ends of the intersection. The delay floor is at least $y(P(y)-w)$ and the ceiling at most $xP(x)$ since both products increase. Take the maximum of all floors and the strict LTT lower delay evaluated at $c$, and the minimum of all ceilings, rounded inward to $10^{-12}$. The code checks positive heights, covers all intervening bands and adds width times height.

For $r\le0.05$ the inherited bands and LTT give $[1.5,1.568]$. The additional profiles and the lemma reach $H$ as proved above. For $0<r\le0.05$, $L(c)\le1-1.5r+r^2/3+r^3/2$ by alternating logarithms. This is strictly below $1-1.5r+9r^2/8-9r^3/16\le\exp(-1.5r)$. Thus LTT covers all smaller products, completing the large parameter assertion. In the first band of `join`, `geometry` uses product floor 1.5 and ceiling $\text{HALF}+r+0.785r^2$ from the lemma. These replace the affine expressions above. The integer implementation clears denominators using the exact reciprocal endpoints. For the affine bands the delay at $z$ is $z(A+Bz)/D$ with $A=sR-Sr$, $B=Q(S-s)$, $D=Q(R-r)$ in the program's scaled variables. For the lower delay subtract $w(R-r)$ from $A$.

For $0.05\le r\le0.24$, `join` checks that the new bottom lies at or below the previous top and the new top strictly above it. These comparisons at every endpoint of the common subdivision suffice by affinity. Comparison of both new top endpoints with $\pi/2+r$ certifies strict separation from Hopf. For geometry the nominal width is the right top minus 1.5, so the nominal bottom is at most 1.5. Any portion below the previously tested range follows from the verified strict LTT inequality at the old bottom. The old bands from 0.24 to 0.72 have left ceilings above 1.57084. This proves the uniform assertion. For intervals crossing band boundaries use the smallest ceiling from all intersected pieces of positive width.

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

The logarithm, sector polynomial and trigonometric sums use Horner evaluation with integer numerators. For $p/q$ as argument, the update $A/B\mapsto c+(p/q)A/B$ clears the denominator $qB$ and that of $c$. For the sector derivative, the companion update is $P_{new}'(x)=xP_{old}'(x)+P_{old}(x)$. All powers, floor divisions, comparisons, sums, products and rational divisions in the proof are exact. The tables handle transcendental functions through the following explicit error allowances. In this section a unit on a scale means the reciprocal of that scale.

* `exp` takes $x$ in units of $1/Q$ and returns an integer on scale $E=10^{21}$. For the actual argument $-8\le x\le3$ evaluate through degree 20 at $x/16$ by nested multiplication with downward rounding. Since $|x/16|\le1/2$, the truncation error is at most $2(1/2)^{21}/21!$ and the accumulated rounding at most $2/E$. Square four times. Before each squaring the exact value is at most $e^{3/2}<5$ (sum through degree 6 and bound the remaining tail by twice its first term). While the error is below $10^{-10}$, one step therefore multiplies the error by at most 11 and adds $1/E$. Four steps give less than $10^{-16}$, validating the intermediate condition too. Adding or subtracting 100,000 integer units encloses the result. In `raw`, the exponential coefficient $1+r-rz$ has absolute value at most 10 and the two nested integer floors are equivalent to one final floor since the subtracted term is an integer. Two $Q$-scale units suffice.
* `terms` computes $A=\sum v_k$, $B=-\sum k v_k$ with $v_k=z(az)^k/(k+1)!$. It starts with exact $v_0$ on scale $E$ and floors each recurrence. For $|az|\le4$, each term error is at most $e^4/E<55/E$ by summing the propagated unit errors, since a product of $j$ successive factors is bounded by $4^j/j!$. The bound $e^4<55$ follows by summing through degree 16 and bounding the remaining tail by twice its first term. Up to index 36 the accumulated error for either sum is under $37000/E$. If a computed term is at most one unit in magnitude, the exact term is at most $56/E$, hence the omitted tail of either sum is at most $56(36+4)55/E$, by the same factorial majorant including the index factor. Otherwise the first omitted term is at most $3\cdot4^{37}/38!$ for $A$ and 37 times this for $B$ and the ratios including the index factor are below $1/4$. Thus each error before conversion is less than $0.02/Q$. After downward conversion of both sums and flooring the product $rB$, the allowance $4/Q$ encloses $G$.
* `ceil` is integer upward division. In the profile test the weights and reference quantities use scale $Q$. They need no approximation guarantees. Flooring each $q_i$ changes the expression by at most $|s(ry_i+G)|/Q$ per index. Here $s\le2$, $b\le2$, $a\le1$, $r\le1/4$, so $|G|\le\max(2(1+2r),e)\le3$ by the integral. The two additional floors in $f_i$ cost at most $2b/Q$ per index. The allowance $100/Q$ per sample covers both. For $V_i$ the rounded product $sr$ costs at most $b/Q$, the feedback error at most $8/Q$, and the two endpoint floors at most $2/Q$. The code includes 30 units plus extra product slack. The stationarity replacement allows eight units before division by its positive slope and rounds outward at division. The initially wide accumulators for minima and maxima are only sentinels. With $n\le12$, $T\le18n$, $|q_i|\le10$ and slopes bounded by 5, the enclosure has ample headroom. Even if a sentinel were active, taking a minimum with a positive sentinel only decreases a lower bound, and taking a maximum with a negative sentinel only increases an upper bound.
* In `lp` the coefficient scale is $W=10^7$. The floor of $q$ costs at most $S(Rb+|G|)/W$ per sample. For the verified ranges $S\le4$, $b\le3$, $R\le0.72$, $t\le2$, the integral gives $|G|\le\max(e^2,b(1+Rt b))\le16$. Thus this costs at most $76/W$. The two remaining linear coefficient floors (including the possible multiplier) and the nonlinear coefficient floor cost at most $(2b+16)/W$, so $100/W$ suffices. The edge estimate adds an extra unit per rounded coefficient per vector in the norms. Values of $G$ in this test already include their four-unit allowances. Errors for the weighted panel sums are rounded up separately.

## Scope and credit

This computation concerns the conjecture of H. L. Smith. See [Smith (2011), An Introduction to Delay Differential Equations with Applications to the Life Sciences](https://doi.org/10.1007/978-1-4419-7646-8) for background and [Liz–Tkachenko–Trofimchuk (2003), Section 2](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) for the stability criterion and the broader conjecture.

This contribution builds on [#642 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/642), which introduced the cubic projection argument, the earlier exact Hopf tail, sloping profile bands, raised low columns and dyadic subdivision. It also uses [#612 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/612), including its corrected derivative indexing, compressed witness tables and nine-node rules. Earlier work includes [#562 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/562), including its profile tests, bridge data, tip grid and geometry. [#509 (rahmanyoonus-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/509) also treats the finite gap with invariant bounds and a Popov test. [#461 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461) supplied the backward-time normalization, weighted residual method, Bernstein frequency check and initial LOW data.

Credit for earlier sector, Popov and rectangle work goes to [#454 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), [#391 (simondev-yt-bot-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391), [#191 (TheBeems-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191) and [#185 (andreasfp96-stack-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185). We also acknowledge @n-shevko and the earlier global attractivity work of Győri–Trofimchuk (1999), Dynamic Systems and Applications 8, 197–210. For clarity on attribution, [#425 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/425) is a separate planar mass-action contribution. The Nicholson predecessor with that identifier is #461.
