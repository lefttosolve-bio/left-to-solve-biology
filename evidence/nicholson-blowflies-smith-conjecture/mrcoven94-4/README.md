# Nicholson global attraction through first Hopf for $c\ge12500$

Route (b) for `nicholson-blowflies-smith-conjecture`, contribution `mrcoven94-4`. Write $c=\ln(p/\delta_{\rm death})-1$, $\tau=\delta_{\rm death}h$ for the normalized delay, $K=1+c$, $s=c\tau$ and $r=1/c$. If mortality is normalized to one, $c=\ln p-1$. The theorem concerns convergence to $K$ for every continuous nonnegative history that is not identically zero.

**Large parameter result.** For every $c\ge12500$, global attraction holds for all positive delays up to and including the first Hopf value
$$
0<s\le H(r)=\frac{\arccos(-r)}{\sqrt{1-r^2}} .
$$
**Uniform result.** For every $c\ge25/18$, global attraction holds throughout $1.5\le s\le\pi/2$. This reaches the limiting product exactly. The first Hopf product decreases to $\pi/2$ as $c\to\infty$. The LTT product boundary tends to $3/2$ since $L(c)=(\log(1+r)-\log(1+r^2))/r=1-3r/2+O(r^2)$.

The proof combines finite integer tests with an analytic argument for small oscillations. Near Hopf the linear margin disappears, leaving no uniform room for an absolute quadrature error. A polynomial family of histories and a strict estimate on histories with zero complex projection give a cubic inward derivative even at equality. The coefficient bounds are checked with exact rationals. The argument applies on a compact invariant set without presuming a periodic solution. The analytic lemma and reductions to finite inequalities are mathematical proofs for review. The program checks their numerical hypotheses.

**Remaining gap.** This is partial progress on Smith's conjecture. For $1<c<12500$ some delays between the certified top and Hopf remain outside this proof. For example at $c=10$ the previous bridge reached $s=1.62138$. The new bound is $1.651$, while $H(0.1)>1.67$. Near $c=1$ the sector test loses sharpness and the finite grid starts at $1+10^{-33}$. At $500<c<12500$ the constant ceiling 1.57084 still falls short of the varying Hopf product. The old uniform bound 1.570796326 left a nonzero limiting deficit even arbitrarily far out.

## Finite area and comparison

The exact area of the specified rational rectangles in $(c,\tau)$ is **12269.846069641193192343887259762871542345733642578125**. All counted rectangles lie strictly above the Liz–Tkachenko–Trofimchuk (LTT) delay criterion and strictly below Hopf. No boundary curve or infinite tail is counted.

| $c$ interval | Rectangles | Exact area |
|---|---:|---:|
| $1+10^{-33}$ to 1.39 | 6,747 | 1.22697762022603864850444807360647 |
| 1.39 to 2.4 | 4,371 | 0.1900874045064943267 |
| 2.4 to 5 | 5,873 | 0.0689154370167636855 |
| 5 to 10 | 5,546 | 0.046450103920896827 |
| 10 to 50 | 12,877 | 0.0976103340040215824 |
| 50 to 500 | 18,422 | 0.1551762216344755259 |
| 500 to $500\cdot2^{250000}$ | 33,554,432,000,000 | 12268.060852519884501747882811689265072345733642578125 |

The 33,554,432,053,836 rectangles have disjoint interiors. At #612's identical cutoff $500\cdot2^{10000}$ the total is **492.505696829316634389134088855374136339874267578125**, an increase of **0.099600048663143588679402928252041339874267578125**. Through 500 alone the total rises from 1.74431695912218634042889857360647 to 1.78521712130869059600444807360647. This part uses 2,188 raised half-columns and five new sloping bands. The remaining same-cutoff gain includes finer approximation of the curved tail. Both the previous and current strips have infinite area by integration of a positive constant times $1/c$. Most of the 24.92-fold finite total comes from the longer cutoff.

Run `python -I run.py` on Python 3.12 with the standard library. The program rejects optimized execution. It checks 99 original and 370 additional signed profile cells, 2,350 weighted cells, frequency inequalities, the small-amplitude constants and all rectangle families. The last line is the exact singleton interval in rational strings.

Local offline Docker replay in `lts-biology-run:ba0c7bb96b07` with one CPU and only `run.py` mounted took 77.70 seconds and emitted 1,794 bytes. A second isolated replay via `runpy` took 103.28 seconds and measured 83,024 KiB peak process RSS. Both returned the same interval. The image exited with status 1 for each of `-O` and `-OO`.

Separate local checks summed the template knots with endpoint corrections instead of summing by coarse panels, checked the lower bound for $\pi/2$ by Machin's formula, and regenerated the quadrature error factors by moments. Recomputing the delay lines as $A/c+B/c^2$ showed all 47,089 columns between 1.39 and 500 contain their predecessors, with 12,551 strictly enlarged. These cross-checks are independent of the replay requirements.

As an additional local audit, every weighted cell passed with full knot enumeration in place of the convex hull search. For the derivative recurrences, differentiating the linear factor times the exponential gives $1-jr-rx$ at order $j+1$. A second calculation used exact rational polynomial convolution of the derivative majorants divided by factorials, verifying that the Bell bounds dominate the corresponding Taylor coefficients for the weighted and profile cells.

## Published sufficient conditions

Write $x'=-x+f(x(t-\tau))$, $f(x)=x e^{K-x}$. By steps and variation of constants, the solution exists globally, stays nonnegative and is positive after one delay. Indeed a history positive anywhere is positive on an interval, giving positive forcing for a nontrivial interval if needed. The forcing on the nonnegative axis is bounded.

* [Liz, Tkachenko and Trofimchuk, SIAM J. Math. Anal. 35 (2003), Theorem 2.1, (2.2), p. 599](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) gives attraction for $e^{-\tau}>L(c)=c\log((c^2+c)/(c^2+1))$. We use the strict sufficient side only to extend the product strip. Every counted rectangle satisfies the opposite strict inequality.
* [Liz and Röst, DCDS 24 (2009), Lemma 7, (2.3), Theorem 8 proof and Corollary 9, p. 1220](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf#page=6), with $\mu=1$, give positive finite limiting endpoints and inclusion of their interval in its image under $g_1=K+(1-e^{-\tau})(f-K)$. Here (U) holds since $f(0)=0$, $f\ge0$ on the positive half-line, $f(\infty)=0$, $f'(x)=(1-x)e^{K-x}$ and $f''(x)=(x-2)e^{K-x}<0$ up to the peak at 1. Also $f'(0)>1$, $K>1$. As in the proof of Theorem 8 the limiting interval contains $K$ and is contained in $[g_1^2(1),g_1(1)]$.
* [Hale and Verduyn Lunel, Introduction to Functional Differential Equations (1993)](https://doi.org/10.1007/978-1-4612-4342-7), Chapter 4, Lemma 1.3 on p. 103, Definition 2.2 on p. 104 and Lemma 2.1 on p. 105, give an attracting compact invariant omega limit set for this orbit, with a complete trajectory in the set through each point. In the continuous history space the solution maps form a continuous semiflow by steps. The right hand side is Lipschitz on bounded sets and takes bounded sets into relatively compact subsets of the real line. Boundedness gives a uniform derivative bound on the tail, hence precompactness by Arzelà-Ascoli. Equivalently the attraction step uses Chapter 5, Definition 3.1 and Theorem 3.1, p. 143, with the constant zero functional on the compact orbit closure. The extrema of current evaluation on the omega limit set equal the two limiting endpoints, by precompactness. Every complete trajectory there is smooth by repeated differentiation on the entire line.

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

Indeed $(e^{rsu}-1)/r=v/(1-rv)$. The denominator is checked positive. Apply $J_+$ to this cap, also valid when the actual signed value is negative. Extend the nonnegative increasing majorant to $h$ and use 64 right endpoints. Call this upper sum $I$. We have $D\le I-\theta P$. A second bisection retains a left cut $z$ only when $J_+(z)\le r_0(I-\theta z)$ with outward rounding. For $P\le z$ this implies $D\le I-\theta z$ by stationarity, since actual $r>0$. For $P\ge z$ the integral gives the same bound. An initial zero cut always works. Intersect with the old cap and repeat for both signs 22 times. No convergence assumption on these updates is needed.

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

The calculation in `extra` uses the same identity with $p=0$ and a different quadrature matrix. At panel $i$ take $h=\min(i,3)$ and use the nine nodes $-h,\ldots,8-h$ relative to $i$. The four rows in `ROW9` have common denominator $3628800n$. In order of increasing $h$ the absolute panel errors are at most

$$
\frac{D_{10}}{7257600 n^{10}}\,(57281,10625,3969,2497)_h .
$$

`quadrature` independently integrates all four Lagrange bases and the node products as rational polynomials. The shift keeps the last five extra positions after $T$ and reduces the error throughout the interior. With $n\ge8$ the delayed column $i-n$ only involves panels strictly before $i$, so the adjoint proposal still uses a forward recurrence. In the check, `cols` holds every nonzero contribution of a panel to a column. The full sample indices are $0,\ldots,T+n+4$. For example, the last panel has index $T-1$, its last node is $T+4$, and the delayed evaluation there has index $T+n+4$. A sweep may restrict its targets to a shorter prefix or just the vicinity of the opposite peak. Untested positions retain their previous enclosures. Every selected target still uses the full quadrature matrix and tail error.

### Extension grids and the sloping bands

In `extra` clear all scale-dependent caches and raise $Q$ from $10^9$ to $10^{14}$. The four intervals in `EXTENSIONS` use billionths. At each amplitude knot use $1+3a/5+8a^2/25$, rounding the two nonconstant terms down independently on scale $Q$. Use linear interpolation between knots. The upper amplitude is 0.6. Initial caps use reciprocal steps of at most 0.002. The grids in the code list amplitudes in millionths. Each call to `grid` excludes both faces on each consecutive interval.

* On $0.002\le r\le0.05$, test from 1.568 up to the constant top for each interval (1.572, 1.578, 1.600). Prepend 0 and 20000 to `large`.
* For $0\le r\le0.002$ use `large` from 54000 onward, up to product 1.570877. On $0.00008\le r\le0.002$ use `medium` and the first panel of `large` below 54000, up to product 1.57084.
* For $0\le r\le0.00008$, up to product 1.5707, use `medium` and the first panel of `large` below 54000. The remaining products up to Hopf lie in the sloping band $1.57062+r\le s\le1.570796334+r$. Use `end` between 2700 and 54000. For least amplitude at most 0.0027 apply the lemma below, extending the knot function to zero by a line from $(0,1)$. The largest absolute deviation is then at most $0.0027 b(0.0027)<0.00271$.
* On $0.05\le r\le0.24$ use the five rows of `MIDDLE`. The two lower product ends are joined by a line and the upper line adds the specified constant width. All four reciprocal and product endpoints and the width use thousandths. The maximum amplitude is the last entry divided by 100. Use steps of 0.04 with knot values $1+(\text{base}/100)a+0.26a^2$ rounded as above. The preliminary caps here use reciprocal steps 0.001, 128 right endpoints and 32 iterations. All tested amplitudes satisfy $r(1+a)<1$.

Choose one applicable grid per parameter pair, with either choice on shared edges. All amplitude joins use identical endpoint values within that choice. For sloping bands, corner evaluation of $V_i$ needs one additional allowance. At fixed vertical offset, $sr$ differs from its endpoint chord by at most $\Delta r\,\Delta s/4$, where $\Delta s$ is the rise of the top line. Its coefficient is $y_i+B(a,y_{i+n})$, bounded in magnitude by $b+4$ by the integral formula. This explains `perr`. The other dependence on $r$ is affine, and vertical interpolation at fixed $r$ is exact. The stationarity substitution has no $s$ dependence. The uppermost product and largest reciprocal provide common derivative bounds.

## Small complete trajectories at the first Hopf curve

This argument avoids a fixed numerical margin from Hopf. It applies to $0\le r\le0.00008$. Put
$$
w=\sqrt{1-r^2},\quad \theta=\pi/2+\arcsin r,\quad H=\theta/w,\quad
\lambda=i\theta,\quad \eta=\exp(-\lambda)=-r-iw,\quad J=1-H\eta.
$$
Here $\eta$ denotes the complex phase. Since $r\le\arcsin r\le r/w$, the bounds in `normal` give
$$
\pi/2+r\le H<1.570796334+r.
$$
The routine brackets $\pi$ between twice `HALF` and 3.141592654 by the degree 55 lower and degree 37 upper sine sums. In particular the product range still to be handled has $0\le\delta=H-s\le0.00018$.

**Lemma.** If the entire compact invariant limiting set has $|K-x|\le0.00271$ in this range, it consists of the equilibrium.

Use forward time in units of one delay. Write $X=K-x$, $X_t(v)=X(t+v)$ for $-1\le v\le0$. Then
$$
X'=-s(rX+G(1,r,X(t-1))),\quad
N(u)=G(1,r,u)-u=\beta u^2+\gamma u^3+\cdots,
\quad \beta=(1-r)/2,\quad \gamma=(1-2r)/6 .
$$
Define the complex linear functional
$$
P\phi=\phi(0)-H\eta\int_{-1}^0 \exp(-\lambda v)\phi(v)\,dv
$$
where exponentials with variable exponent have their usual meaning. Its norm is at most $1+H<2.58$. For any differentiable history, integration by parts gives
$$
P\phi'=\lambda P\phi+\phi'(0)+H(r\phi(0)+\phi(-1)).
$$
Thus $P$ sends $\exp(\lambda v)$ to $J$ and its conjugate to zero. For real histories with $P\phi=0$ there is a useful strict estimate
$$
|\phi(0)|\le0.75\|\phi\|_\infty .
$$
Indeed take the real part plus half the imaginary part. With $u=-v$ the integral kernel is
$\theta(-\sin(\theta u)+\cos(\theta u)/2)+Hr(\cos(\theta u)+\sin(\theta u)/2)$.
The first part has absolute integral through angle $\pi/2$ equal to $\sqrt5-3/2$ by splitting at $\arctan(1/2)$. The excess is at most $1.5r/w$ and the second part costs at most $1.5Hr$.

### A polynomial family of histories

Use a complex coordinate $z$ with real differentiation on the plane, writing c.c. for the conjugate of the preceding term. Set
$$
\begin{aligned}
\Delta_j&=j\lambda+H(r+\eta^j),&
 h_{11}&=-2\beta/(1+r),&
 h_{20}&=-H\beta \eta^2/\Delta_2,\\
 h_{30}&=-H\eta^3(2\beta h_{20}+\gamma)/\Delta_3,&
 A&=(r+\eta)/J,& B&=-H\eta[2\beta(h_{20}+h_{11})+3\gamma]/J,\\
 D(z)&=A\delta z+Bz|z|^2,& F(z)&=\lambda z+D(z).
\end{aligned}
$$
In these coefficient formulas $\eta^j$ means the phase raised to the integer $j$. Put $Z=\exp(\lambda v)z$ and define
$$
U(v,z)= Z+\bar Z + h_{11}|z|^2+(h_{20}Z^2+\mathrm{c.c.})
 +(h_{30}Z^3+\mathrm{c.c.})+v(\exp(\lambda v)D(z)+\mathrm{c.c.}).
$$
Rational rectangle arithmetic in `normal` encloses real and imaginary parts separately. Complex division multiplies by the conjugate and divides by an enclosure of the squared modulus with positive lower end. It gives
$$
|J|>1.85,\quad |h_{11}|\le1,\quad |h_{20}|<0.24,\quad |h_{30}|<0.15,
\quad |A|,|B|<0.6,\qquad \Re A,\Re B<-0.30 .
$$

For $|z|\le\rho\le M=0.004$, put $d=\delta+\rho^2$, $K_0=\rho d$. Then $|D|\le0.6K_0$, $\|D'\|\le1.8d$. The derivative in $z$ of all terms of $U$ after the linear pair has norm at most $3\rho+0.9\rho^2+3.6d<0.013$. Hence $\|U_z\|<2.02$ and $|U|\le2\rho+1.5\rho^2+1.5K_0\le2.01\rho$.

Define $z(t)$ by $P X_t=P U(\cdot,z(t))$. This has a unique solution in the disk of radius $M$. Transfer the terms after $Jz$ to the right and divide by $J$. The Lipschitz constant is at most $2.58(0.013)/1.85$ and the map sends the disk into its interior since $2.58(0.00271)<(1.85-2.58(0.013))M$. The inverse derivative has norm at most $1/(1.85-2.58(0.013))<0.56$. Thus $z$ is continuous in the history and differentiable along complete trajectories.

### Two defects

Write $U_v$ for the history derivative. We claim
$$
\|U_z F-U_v\|_\infty\le0.008K_0,\qquad
|U_z(0)F+s(rU(0)+G(1,r,U(-1)))|\le0.08K_0 .
$$
In the first identity, rotation generates exactly the $v$ derivative except for the explicit factor $v$, because $D$ commutes with rotations. That extra derivative cancels the linear pair applied to $D$. What remains costs at most $0.013(0.6)K_0$.

For the second, put $L=\eta z+\mathrm{c.c.}$, $Q_2=h_{11}|z|^2+(h_{20}\eta^2z^2+\mathrm{c.c.})$, $U(-1)=L+Q_2+R$. Then $|Q_2|\le1.5\rho^2$ and $|R|\le1.5K_0$. Expand the boundary expression with linear coefficient $H$, retaining $H[\beta L^2+2\beta L Q_2+\gamma L^3]$ and $-\delta(r(z+\bar z)+L)$. The linear terms cancel by $\Delta_1=0$. Each harmonic $z^j$ from the polynomial contributes $\Delta_j h_{j0}$ and the constant quadratic term contributes $H(1+r)h_{11}|z|^2$. These cancel the second, third and constant harmonics by definition. The secular term at $v=-1$ combines with the derivative at zero to give $JD+\mathrm{c.c.}$. Its two coefficients cancel $-\delta(r+\eta)z$ and $H\eta(2\beta(h_{11}+h_{20})+3\gamma)z|z|^2$ and their conjugates.

Here are bounds for all discarded terms. On $|u|\le2.01\rho$ one has $|N'|\le2.02\rho$, $|N|\le2.1\rho^2$ and the Taylor remainder after cubic is at most $1.02|u|^4/24$. Indeed $G''=(1-r-ru)\exp u$, $G^{(4)}=(1-3r-ru)\exp u$. For the derivative bound use $G'(u)=(1-ru)\exp u$, hence $|N'|\le\exp(2.01\rho)-1+2.01r\rho\exp(2.01\rho)$, with $\exp t\le1+t+t^2/(2(1-t))$ for $0\le t<1$. The omitted nonlinear terms cost, before multiplication by $H$, at most
$$
2.02\rho\,1.5K_0+
\left(1.5^2/2+3(2.01)^2\,1.5/6+1.02(2.01)^4/24\right)\rho^4
\le8.1\rho K_0 .
$$
These bounds remove $R$ first, then bound the square of $Q_2$, the cubic difference and the Taylor tail. The discarded $\delta$ terms cost at most $\delta(3.61\rho^2+1.5K_0)$ using $r\le0.00008$ and $|U(0)-z-\bar z|\le1.5\rho^2+0.3\rho^3$. Derivatives after the linear pair applied to $D$ add at most $0.008K_0$. This gives the stated bound.

### Control on the entire invariant set

Now let $\rho$ be the maximum of $|z|$ over that set. Let $W$ be the supremum of $\|X_t-U(\cdot,z(t))\|_\infty$ and $E_0$ the supremum of $|z'-F(z)|$ there. Differentiate the projection equality, apply the integration by parts identity to the history difference with zero projection and insert both defects. The linear part at $H$ cancels. The remaining feedback difference is bounded by $[\delta(1+r)+s\sup|N'|]W<0.015W$ when $W>0$, since both histories are within 0.00804 and $|N'|\le2.02M$. The projected transport defect uses only the integral part, since the boundary defect already uses $U_z(0)F$. Therefore
$$
E_0\le0.56(0.093K_0+0.015W).
$$
On each characteristic from $(t+v,0)$ to $(t,v)$ the model history changes by at most $0.008K_0+2.02E_0$, by the transport estimate and $|v|\le1$. The actual history is constant along it. At its start the current error is at most $0.75W$ by the strict projection estimate. Completeness supplies all such starting points. Hence $W\le4(0.008K_0+2.02E_0)$, and even replacing 4 by 9 gives $E_0\le0.07K_0$ by substitution (the affine coefficient of $E_0$ is less than one).

If $\rho>0$, take a complete trajectory through a maximizer. The derivative of $|z|^2/2$ there is zero, yet it is at most $-0.30\rho^2(\delta+\rho^2)+0.07\rho K_0<0$. Thus $\rho=0$, which also forces $E_0=W=0$. This proves the lemma, including $\delta=0$. It requires neither a periodicity assumption nor a center manifold with an unspecified domain.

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
The alternating tails give cosine through degree 30 from below, and sine through degree 29 from above or 31 from below as required. The code clears denominators. For a degree-$d$ Bernstein basis, $x^i$ has coefficients $\binom ji/\binom di$ for $j\ge i$ and zero otherwise by the binomial theorem. The conversion scales by $d!$. Positive coefficients imply positivity since the basis is nonnegative and sums to one. Otherwise midpoint de Casteljau subdivision by consecutive averages gives coefficients on both closed halves (expand the Bernstein basis after each affine substitution). The integer row sums scale each child by $2^d$. Unresolved nodes raise an error.

For zero-based indices 300 through 2488 except 989, raise the top on the left half of the original, unclipped column. With left and right endpoints $L,C$, use $C'=(L+C)/2$, keeping $t_0$ unchanged. The two trial and gain parameters are averages of the preceding and current ones. The new top is 45 percent of the preceding top plus 55 percent of the current top. These are only proposals. The program rechecks the cap $m<L$ at the new top and $C'$, the sector on the larger interval $[0,C']$, and every frequency and Hopf inequality at the new corner. The original LTT check applies unchanged. The new top is strictly higher in each case. Index 989 is kept at the original top because the averaged trial did not certify that improvement. The final clipped column still includes its original midpoint. Count one rectangle over each half, using the old top on the right.

## Gap geometry, projection and counting

$L(c)$ increases for $c>1$. Differentiate $c\log(1+z)$ with $z=(c-1)/(c^2+1)$ and use $\log(1+z)\ge z/(1+z)$. After clearing positive factors the lower bound has numerator $(c-1)(c^2+1)+c(1+2c-c^2)=c^2+2c-1>0$. The Hopf delay decreases since its numerator decreases and its denominator increases. Thus LOW checks the LTT inequality at the lower left using the alternating logarithm through degree 18 and the positive exponential through degree 96. At the upper right it checks $t\sqrt{C^2-1}<3.14159$ and $\cos(t\sqrt{C^2-1})>-1/C$. The checker brackets $\pi$ between 3.14159 and 3.1415926536 by opposite strict sine signs using the lower degree-31 and upper degree-33 Taylor bounds and $3<\pi<4$.

For each scaled band $[r_0,R]$, $s\in[P(r)-w,P(r)]$, the top product is bounded by $S=P(R)$. The Hopf product $\arccos(-r)/\sqrt{1-r^2}$ increases. The same squared-angle and cosine tests at $(r_0,S)$ give strict separation on the whole band. For the product strip we check $P(r_0)\ge1.568$. If the lower product is above 1.5, LTT covers everything up to and including that lower product. In detail, subdivide the reciprocal parameter in intervals $[i,j]$ of width at most $10^{-5}$ and compare a lower bound for $\exp(-j(P(j)-w))$ with an upper bound for $L(1/i)$. This works by monotonicity. The zero-end band has floor 1.5. Thus the uniform theorem uses published LTT only where its strict hypothesis was verified.

Both logarithm checks in `geometry` and `gap_floor` use
$$
\log((1+x)/(1-x))=2\sum_{k\ge0}x^{2k+1}/(2k+1)
$$
by integration of the geometric series. Use $x=(c-1)/(2(c^2+1)+c-1)=r(1-r)/(2+r+r^2)$ and multiply by $c$. The upper test uses $x<1/8$ with the series through power 19 and twice the next power inside the factor 2. For the rectangle floor take the lower truncation $L_-$ and repeat with $y=(1-L_-)/(1+L_-)<3/4$, through power 79 with three times the next power. These tails follow by geometric summation. Upper computations round up at every multiplication and division, lower ones round down. Adding one more unit gives a strict upper bound for $-\log L(c)$.

Starting at 1.39, take the next right end $C=c+10^{-7}\lfloor10^7 c/8000\rfloor$ clipped at each table endpoint through 500. In each band intersected by $[1/C,1/c]$, let $x,y$ be the left and right ends of the intersection. The delay floor is at least $y(P(y)-w)$ and the ceiling at most $xP(x)$ since both products increase. Take the maximum of all floors and the strict LTT lower delay evaluated at $c$, and the minimum of all ceilings, rounded inward to $10^{-12}$. The code checks positive heights, covers all intervening bands and adds width times height.

For $r\le0.05$ the inherited bands and LTT give $[1.5,1.568]$. The additional profiles start at 1.568. For the first reciprocal interval the constant 1.57084 applies only down to $r=0.00008$, where $H(r)\ge\pi/2+r>1.57084$. Below that point we use the actual $H(r)$ as explained in the lemma and grid construction. For $0<r\le0.002$, $L(c)\le1-1.5r+r^2/3+r^3/2$ by alternating logarithms. This is strictly below $1-1.5r+9r^2/8-9r^3/16\le\exp(-1.5r)$. Thus LTT covers all smaller products there. This completes the large parameter assertion. The finite geometry through $c=500$ only uses $r\ge0.002$.

For $0.05\le r\le0.24$, `join` checks that the new bottom lies at or below the previous top and the new top strictly above it. These comparisons at every endpoint of the common subdivision suffice by affinity. Comparison of both new top endpoints with $\pi/2+r$ certifies strict separation from Hopf. For geometry the nominal width is the right top minus 1.5, so the nominal bottom is at most 1.5. Any portion below the previously tested range follows from the verified strict LTT inequality at the old bottom. The old bands from 0.24 to 0.72 have left ceilings above 1.57084. This proves the uniform assertion. For intervals crossing band boundaries use the smallest ceiling from all intersected pieces of positive width.

### Dyadic families with rational subdivision

For $j=0,\ldots,249999$ put $d=2^{\min(j,16)}$ and $\ell_j=3/2+1/(625d)$. For $0<r\le1/(500d)$ alternating expansions give
$$
L(c)\ge1-3r/2+r^2/3-r^3/4,\qquad
\exp(-\ell_j r)\le1-\ell_j r+\ell_j^2 r^2/2 .
$$
The program checks $\ell_j-3/2>(\ell_j^2/2-1/3+1/(2000d))/(500d)$ for all possible $d$. Hence the lower product $\ell_j$ is strictly in the gap. Let $P_*=1.57079632679489661923<\pi/2$. For $j\le16$ put $p_j=P_*+\min(1/25000,1/(1000d))$ and afterwards use $p_j=P_*$. On $500\cdot2^j\le c\le1000\cdot2^j$ this is strictly below $H(r)$ since $H(r)\ge\pi/2+r$. It is also below 1.57084. Thus the uniform strip, constant tops and large parameter theorem cover the entire product interval.

Here is an explicit specification of every rectangle. In template coordinates $x=c/2^j$, $y=2^j\tau$ let $n=131072$, $B=1024$, $D=10^{23}$ and $x_m=500m/n$ for $n\le m\le2n$. Define integer knots
$$
L_m=\lceil D\ell_j/x_m\rceil,\qquad
U_m=\lfloor Dp_j/x_m\rfloor-\lceil2D/(500n^2)\rceil .
$$
On each coarse interval $[x_m,x_{m+1}]$ linearly interpolate both integer sequences and divide by $D$ to obtain $L(x),U(x)$. Divide the same coarse interval into $B$ equal consecutive closed intervals $[a,b]$. For each take
$$
[2^j a,2^j b]\times[2^{-j} L(a),2^{-j}U(b)] .
$$
The lower chord majorizes $\ell_j/x$ by convexity. The upper chord before the correction exceeds $p_j/x$ by at most $p_j(500/n)^2/(4\cdot500^3)$ by the interpolation remainder, so the downward correction suffices. Both interpolants decrease and $0<L_{m+1}\le L_m<U_{m+1}\le U_m$ is checked. This proves positive height and product containment. It also preserves every #612 rectangle. The first lower knot rounds the same quantity on a finer divisible scale. At the right upper knot the product gain above 1.570796326 exceeds $4/n^2+1000/D$ as checked. The old upper knot was rounded down on a coarser scale. More explicitly the new floor before correction is at least the old integer height in new units plus $\lfloor D(p_j-1.570796326)/x_{m+1}\rfloor$, sufficient for the integer correction.

Areas are unchanged by the coordinate scaling. Twice the sum of the $B$ heights on a coarse interval, in units of $1/D$, equals
$$
(B-1)(U_m-L_{m+1})+(B+1)(U_{m+1}-L_m)
$$
by summing the arithmetic progressions. Multiply this integer by $500/(2nBD)$ for the area. There are 18 templates. The first 17 occur once each and the last occurs 249,983 times, contributing exactly 0.0490722515533828189914781382121145725250244140625 per doubling. The shared endpoints at 500, at each dyadic join and within each grid give disjoint interiors.

## Arithmetic audit

The logarithm, sector polynomial and trigonometric sums use Horner evaluation with integer numerators. For $p/q$ as argument, the update $A/B\mapsto c+(p/q)A/B$ clears the denominator $qB$ and that of $c$. For the sector derivative, the companion update is $P_{new}'(x)=xP_{old}'(x)+P_{old}(x)$. All powers, floor divisions, comparisons, sums, products and rational divisions in the proof are exact. The tables handle transcendental functions through the following explicit error allowances. In this section a unit on a scale means the reciprocal of that scale.

* `exp` takes $x$ in units of $1/Q$ and returns an integer on scale $E=10^{21}$. For the actual argument $-8\le x\le3$ evaluate through degree 20 at $x/16$ by nested multiplication with downward rounding. Since $|x/16|\le1/2$, the truncation error is at most $2(1/2)^{21}/21!$ and the accumulated rounding at most $2/E$. Square four times. Before each squaring the exact value is at most $e^{3/2}<5$ (sum through degree 6 and bound the remaining tail by twice its first term). While the error is below $10^{-10}$, one step therefore multiplies the error by at most 11 and adds $1/E$. Four steps give less than $10^{-16}$, validating the intermediate condition too. Adding or subtracting 100,000 integer units encloses the result. In `raw`, the exponential coefficient $1+r-rz$ has absolute value at most 10 and the two nested integer floors are equivalent to one final floor since the subtracted term is an integer. Two $Q$-scale units suffice.
* `terms` computes $A=\sum v_k$, $B=-\sum k v_k$ with $v_k=z(az)^k/(k+1)!$. It starts with exact $v_0$ on scale $E$ and floors each recurrence. For $|az|\le4$, each term error is at most $e^4/E<55/E$ by summing the propagated unit errors, since a product of $j$ successive factors is bounded by $4^j/j!$. The bound $e^4<55$ follows by summing through degree 16 and bounding the remaining tail by twice its first term. Up to index 36 the accumulated error for either sum is under $37000/E$. If a computed term is at most one unit in magnitude, the exact term is at most $56/E$, hence the omitted tail of either sum is at most $56(36+4)55/E$, by the same factorial majorant including the index factor. Otherwise the first omitted term is at most $3\cdot4^{37}/38!$ for $A$ and 37 times this for $B$ and the ratios including the index factor are below $1/4$. Thus each error before conversion is less than $0.02/Q$. After downward conversion of both sums and flooring the product $rB$, the allowance $4/Q$ encloses $G$.
* `ceil` is integer upward division. In the profile test the weights and reference quantities use scale $Q$. They need no approximation guarantees. Flooring each $q_i$ changes the expression by at most $|s(ry_i+G)|/Q$ per index. Here $s\le2$, $b\le2$, $a\le1$, $r\le1/4$, so $|G|\le\max(2(1+2r),e)\le3$ by the integral. The two additional floors in $f_i$ cost at most $2b/Q$ per index. The allowance $100/Q$ per sample covers both. For $V_i$ the rounded product $sr$ costs at most $b/Q$, the feedback error at most $8/Q$, and the two endpoint floors at most $2/Q$. The code includes 30 units plus extra product slack. The stationarity replacement allows eight units before division by its positive slope and rounds outward at division. The initially wide accumulators for minima and maxima are only sentinels. With $n\le12$, $T\le18n$, $|q_i|\le10$ and slopes bounded by 5, the enclosure has ample headroom. Even if a sentinel were active, taking a minimum with a positive sentinel only decreases a lower bound, and taking a maximum with a negative sentinel only increases an upper bound.
* In `lp` the coefficient scale is $W=10^7$. The floor of $q$ costs at most $S(Rb+|G|)/W$ per sample. For the verified ranges $S\le4$, $b\le3$, $R\le0.72$, $t\le2$, the integral gives $|G|\le\max(e^2,b(1+Rt b))\le16$. Thus this costs at most $76/W$. The two remaining linear coefficient floors (including the possible multiplier) and the nonlinear coefficient floor cost at most $(2b+16)/W$, so $100/W$ suffices. The edge estimate adds an extra unit per rounded coefficient per vector in the norms. Values of $G$ in this test already include their four-unit allowances. Errors for the weighted panel sums are rounded up separately.

## Scope and credit

This computation concerns the conjecture of H. L. Smith. See [Smith (2011), An Introduction to Delay Differential Equations with Applications to the Life Sciences](https://doi.org/10.1007/978-1-4419-7646-8) for background and [Liz–Tkachenko–Trofimchuk (2003), Section 2](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) for the stability criterion and the broader conjecture.

This contribution adapts the code and proof of [#612 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/612), including its corrected derivative indexing, compressed witness tables and nine-node rules. It adds the projection lemma, the Hopf tail, sloping profile bands, the raised low columns and the subdivided dyadic construction. Earlier work includes [#562 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/562), including its profile tests, bridge data, tip grid and geometry. [#509 (rahmanyoonus-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/509) also treats the finite gap with invariant bounds and a Popov test. [#461 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461) supplied the backward-time normalization, weighted residual method, Bernstein frequency check and initial LOW data.

Credit for earlier sector, Popov and rectangle work goes to [#454 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), [#391 (simondev-yt-bot-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391), [#191 (TheBeems-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191) and [#185 (andreasfp96-stack-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185). We also acknowledge @n-shevko and the earlier global attractivity work of Győri–Trofimchuk (1999), Dynamic Systems and Applications 8, 197–210. For clarity on attribution, [#425 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/425) is a separate planar mass-action contribution. The Nicholson predecessor with that identifier is #461.
