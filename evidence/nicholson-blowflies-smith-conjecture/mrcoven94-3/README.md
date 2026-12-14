# Nicholson global attraction up to a product of 1.570796326

Route (b) for `nicholson-blowflies-smith-conjecture`, contribution `mrcoven94-3`. For every continuous nonnegative nonzero history, the solution converges to $K=c+1$ on the rational rectangles specified below. Their exact total area in $(c,\tau)$ is **492.406096780653490800454685927122095**.

The main improvement is a uniform sufficient condition. For every $c\ge25/18$, global attraction holds throughout

$$
1.5\le c\tau\le 1.570796326.
$$

To see the limiting scale, set $r=1/c$. The LTT expression $L(c)=(\log(1+r)-\log(1+r^2))/r$ is $1-3r/2+O(r^2)$, so $-\log(L(c))/r\to3/2$. The Hopf product $\arccos(-r)/\sqrt{1-r^2}$ tends to $\pi/2$.

The upper endpoint is less than $8\cdot10^{-10}$ below $\pi/2$. This covers over 99.999998% of the limiting product gap, since $\pi<3.1415926536$. The bound in #562 was 1.568. At some finite $c$, part of the strip follows from the strict Liz–Tkachenko–Trofimchuk (LTT) criterion. Every counted rectangle is strictly above that criterion's delay boundary and strictly below the first Hopf delay. This is partial progress on Smith's conjecture. The remaining gap can be much larger at finite $c$.

## What changed

* Nine-node quadrature and up to 18 delays of history give tighter enclosures at a stationary point. Small amplitude, small $1/c$ and near-critical delay are refined together. The largest new upper products for $c$ in $[20,25]$, $[25,100]$, $[100,500]$ and $[500,\infty)$ are respectively 1.600, 1.578, 1.572 and 1.570796326. Either bound applies at a shared endpoint.
* With $x=az$ in the normalized feedback defined below, the derivative calculation in #562 used $1-jr-rx$ for derivative order $j$. The correct factor is $1-(j-1)r-rx$. Here the index in the code starts at zero for the first derivative. With this correction, 23 of the 2,350 inherited weighted tests were inconclusive on a 32-panel feedback table. All 23 close with 256 panels. Every old inequality used here is checked again.
* The finite total is sensitive to the horizontal cutoff. Both #562's stated strip and this one extend indefinitely with infinite area. At **the same cutoff** $500\cdot 2^{1000}$ the program gives **50.808498946048009103372166395872095**, up by **3.819045661415289207243267822265625** (8.13% rounded) over #562's reported 46.98945328463271989612889857360647. The rest of the increase comes from extending the explicit finite list to 10,000 doublings. No area from other submissions is added.
* Even the new substrip $1.5681\le c\tau\le1.570796326$ at $c\ge500$ lies strictly in the gap. It alone has infinite area by integration of a positive constant times $1/c$. Thus the vertical improvement persists regardless of the finite cutoff.

| $c$ interval | Rectangles | Exact area |
|---|---:|---:|
| $1+10^{-33}$ to 1.39 | 4,559 | 1.22608926042812870612889857360647 |
| 1.39 to 2.4 | 4,371 | 0.1900874045064943267 |
| 2.4 to 5 | 5,873 | 0.0662603779214011531 |
| 5 to 10 | 5,546 | 0.029483626423780879 |
| 10 to 50 | 12,877 | 0.0772200682079057496 |
| 50 to 500 | 18,422 | 0.1551762216344755259 |
| 500 to $500\cdot2^{10000}$ | 1,310,720,000 | 490.661779821531304460025787353515625 |

The 1,310,771,648 rectangles have pairwise disjoint interiors and contiguous horizontal projection. There are 51,648 columns through 500, of total area 1.74431695912218634042889857360647. The last family is indexed explicitly below. Only 17 distinct templates need checking.

Run `python -I run.py` in Python 3.12. The checker uses standard-library integers and fractions, rejects optimized execution, and prints both endpoints of the exact singleton interval as rational strings. It checks 99 original and 252 new signed profile cells, 2,350 weighted cells, the frequency tests and all rectangle families. The program takes no inputs. No numerical search, simulation or floating-point computation is needed to replay it.

In the offline image `lts-biology-run:ba0c7bb96b07` with one CPU and only `run.py` mounted, the isolated run took 47.54 s. A separate run of the same file under `runpy` returned the same interval and reached 83,308 KiB peak process RSS. Both `-O` and `-OO` exited with status 1. These measurements describe local replay.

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

Each band has a continuous, nondecreasing piecewise linear $b(a)\ge1$. Its knots come from the integer witnesses. The program checks consistency, monotonicity and coverage, and checks $m\le a_{\max}$, $d\le a_{\max}b(a_{\max})$, $R a_{\max}<1$. Take the least $a$ such that all current values lie in $[-ab(a),a]$. If positive, one face is attained, either $y_0=1$ or $y_0=-b(a)$, where $y_i=y(i/n)$. Both are excluded by the two tests below. Their amplitude intervals include zero as an endpoint by continuity. For the interpolated LP test it suffices to use $b_0=b(l)$ and $b=b(t)$ on $l\le a\le t$. For the profile test $b$ is affine within each tested cell.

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

The new calculation in `extra` uses the same identity with $p=0$ and a different quadrature matrix. At panel $i$ take $h=\min(i,3)$ and use the nine nodes $-h,\ldots,8-h$ relative to $i$. The four rows in `ROW9` have common denominator $3628800n$. In order of increasing $h$ the absolute panel errors are at most

$$
\frac{D_{10}}{7257600 n^{10}}\,(57281,10625,3969,2497)_h .
$$

`quadrature` independently integrates all four Lagrange bases and the node products as rational polynomials. The shift keeps the last five extra positions after $T$ and reduces the error throughout the interior. With $n\ge8$ the delayed column $i-n$ only involves panels strictly before $i$, so the adjoint proposal still uses a forward recurrence. In the check, `cols` holds every nonzero contribution of a panel to a column. The full sample indices are $0,\ldots,T+n+4$. For example, the last panel has index $T-1$, its last node is $T+4$, and the delayed evaluation there has index $T+n+4$. A sweep may restrict its targets to a shorter prefix or just the vicinity of the opposite peak. Untested positions retain their previous enclosures. Every selected target still uses the full quadrature matrix and tail error.

The small cells require finer integer units. Before `extra`, all cached values that depend on $Q$ are discarded and $Q$ increases from $10^9$ to $10^{14}$. The four reciprocal intervals and their constant ceilings are encoded by `EXTENSIONS` in billionths. The lower product is always 1.568. The preliminary caps use reciprocal subintervals of width at most 0.002 with $a_{\max}=0.6$ and $b(a_{\max})=1.4752$. At each knot use $1+3a/5+8a^2/25$ rounded down term by term on scale $Q$, and interpolate the resulting values linearly. Only the interpolant is used.

Here is the full subdivision rule. Each named grid is the consecutive list of amplitude knots in millionths in `extra`. Both faces are tested on every adjacent pair. For each fixed $r,s$ choose one applicable branch, using either one at a shared boundary.

* For $0.002\le r\le0.05$ use the corresponding ceiling in `EXTENSIONS`, prepend 0 and 20000 to `large` and test the entire amplitude range.
* For $0\le r\le0.002$ the ceiling is 1.570796326. On $[0.042,0.6]$ use `large`. Below 0.042 use `medium` if $r\ge0.00008$, or if $r\le0.00008$ and $s\le1.5707$.
* In the remaining corner $r\le0.00008$, $s\ge1.5707$, use `end` between 0.002 and 0.042. Between 0 and 0.002 use `start` for $r\ge0.000002$, or for $r\le0.000002$ and $s\le1.570794$.
* In the innermost corner $r\le0.000002$, $s\ge1.570794$, use `tiny` on $[0,0.0004]$ with 12 panels per delay and 18 delays. Use `micro` on $[0.0004,0.002]$ with 9 panels per delay and 15 delays.

All divisions are closed. The shared amplitude endpoints give the same value of $b$ on either side, so the chosen grids define one continuous increasing amplitude bound for those parameters. No continuity in $r,s$ is required. In particular there is no assumption on a lower bound for a nonzero oscillation.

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

Apply [Wigren, manuscript pp. 9–10, Definition 4, Lemma 2, Fig. 4 and (37)](https://www.diva-portal.org/smash/get/diva2%3A1869830/FULLTEXT01.pdf#page=9), [published in IET Control Theory & Applications](https://doi.org/10.1049/iet-cta.2015.0580), citing Vidyasagar's Theorem 6.7.63. If $u$ eventually has one weak sign then $(|u|)'\le-|u|$ almost everywhere after another delay. Otherwise restart one delay after a sufficiently late zero. For $v(t)=u(t-\tau)$ the feedback relation is $v=u_2+g*(0-W(v))$, with $g(t)={\bf1}_{t\ge\tau} e^{-(t-\tau)}$ by variation of constants. Here $u_2$ equals the delayed initial history up to $\tau$ and $e^{-(t-\tau)}u(0)$ thereafter. The pieces join continuously, $u_2(0)=0$, and the history is differentiable, so $u_2$ and its causal weak derivative are square integrable. Both $g$ and $g'=\delta_\tau-g$ belong to Definition 4. The loop is well posed by steps. With the strict uniform frequency margin below, Lemma 2 yields $v\in L^2$. Its bounded derivative on the tail implies convergence to zero, since otherwise disjoint intervals of fixed positive length would contribute a fixed positive amount each to the squared integral.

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

## Gap geometry, projection and counting

$L(c)$ increases for $c>1$. Differentiate $c\log(1+z)$ with $z=(c-1)/(c^2+1)$ and use $\log(1+z)\ge z/(1+z)$. After clearing positive factors the lower bound has numerator $(c-1)(c^2+1)+c(1+2c-c^2)=c^2+2c-1>0$. The Hopf delay decreases since its numerator decreases and its denominator increases. Thus LOW checks the LTT inequality at the lower left using the alternating logarithm through degree 18 and the positive exponential through degree 96. At the upper right it checks $t\sqrt{C^2-1}<3.14159$ and $\cos(t\sqrt{C^2-1})>-1/C$. The checker brackets $\pi$ between 3.14159 and 3.1415926536 by opposite strict sine signs using the lower degree-31 and upper degree-33 Taylor bounds and $3<\pi<4$.

For each scaled band $[r_0,R]$, $s\in[P(r)-w,P(r)]$, the top product is bounded by $S=P(R)$. The Hopf product $\arccos(-r)/\sqrt{1-r^2}$ increases. The same squared-angle and cosine tests at $(r_0,S)$ give strict separation on the whole band. For the product strip we check $P(r_0)\ge1.568$. If the lower product is above 1.5, LTT covers everything up to and including that lower product. In detail, subdivide the reciprocal parameter in intervals $[i,j]$ of width at most $10^{-5}$ and compare a lower bound for $\exp(-j(P(j)-w))$ with an upper bound for $L(1/i)$. This works by monotonicity. The zero-end band has floor 1.5. Thus the uniform theorem uses published LTT only where its strict hypothesis was verified.

Both logarithm checks in `geometry` and `gap_floor` use
$$
\log((1+x)/(1-x))=2\sum_{k\ge0}x^{2k+1}/(2k+1)
$$
by integration of the geometric series. Use $x=(c-1)/(2(c^2+1)+c-1)=r(1-r)/(2+r+r^2)$ and multiply by $c$. The upper test uses $x<1/8$ with the series through power 19 and twice the next power inside the factor 2. For the rectangle floor take the lower truncation $L_-$ and repeat with $y=(1-L_-)/(1+L_-)<3/4$, through power 79 with three times the next power. These tails follow by geometric summation. Upper computations round up at every multiplication and division, lower ones round down. Adding one more unit gives a strict upper bound for $-\log L(c)$.

Starting at 1.39, take the next right end $C=c+10^{-7}\lfloor10^7 c/8000\rfloor$ clipped at each table endpoint through 500. In each band intersected by $[1/C,1/c]$, let $x,y$ be the left and right ends of the intersection. The delay floor is at least $y(P(y)-w)$ and the ceiling at most $xP(x)$ since both products increase. Take the maximum of all floors and the strict LTT lower delay evaluated at $c$, and the minimum of all ceilings, rounded inward to $10^{-12}$. The code checks positive heights, covers all intervening bands and adds width times height.

For $r\le0.05$, the inherited bands and the LTT extension first give $[1.5,1.568]$. The new profile checks start at 1.568. The geometry computation uses the resulting constant upper product in each new band and the floor 1.5. From $r=0.05$ to 0.72 the remaining sloping bands have left ceilings at least 1.570796326. Every new ceiling also passes the direct Hopf test at the left end of its reciprocal interval. This proves the stated uniform bound. Where adjacent bands give different ceilings, the rectangle construction uses only the minimum over all nontrivial band intersections.

### Explicit dyadic families

For $j=0,\ldots,9999$ let $d=2^{\min(j,16)}$ and $\lambda_j=3/2+1/(625d)$. For $0<r\le1/(500d)$ the alternating expansions give
$$
L(c)=\frac{\log(1+r)-\log(1+r^2)}r\ge1-3r/2+r^2/3-r^3/4,\qquad
e^{-\lambda_j r}\le1-\lambda_j r+\lambda_j^2r^2/2.
$$
The program checks the strict inequality
$$
\lambda_j-3/2>(\lambda_j^2/2-1/3+1/(2000d))/(500d)
$$
for all 17 possible values of $d$. Thus $e^{-\tau}<L(c)$ throughout the columns below. The upper product $P=1.570796326$ lies below $\pi/2$ by the cosine test at $r=0$.

Set $n=131072$, $H=10^{18}$. For each $m=n,\ldots,2n-1$ put $l=500m/n$, $u=500(m+1)/n$. The rectangle for $(j,m)$ is

$$
[2^j l,2^j u]\ \times\
\left[\frac{\lceil H\lambda_j/l\rceil}{2^j H},
      \frac{\lfloor HP/u\rfloor}{2^j H}\right].
$$

The product corners and positive heights are checked for every distinct template. For the scaled copies $r\le1/(500\cdot2^j)\le1/(500d)$, and the scale factors cancel in both products and area. Each template contributes $500/(nH)$ times its integer height sum. The first 16 templates are used once each and the last is used 9,984 times. The last contributes exactly 0.04906639975940060907745361328125 per doubling. The comparison at 1,000 doublings uses 984 copies of the last template. Within each doubling, consecutive $c$ endpoints agree. Across doublings $1000\cdot2^j=500\cdot2^{j+1}$. The first left endpoint is 500, the previous family's right endpoint, proving disjointness of interiors throughout. No area beyond the final finite endpoint is counted.

## Arithmetic audit

The logarithm, sector polynomial and trigonometric sums use Horner evaluation with integer numerators. For $p/q$ as argument, the update $A/B\mapsto c+(p/q)A/B$ clears the denominator $qB$ and that of $c$. For the sector derivative, the companion update is $P_{new}'(x)=xP_{old}'(x)+P_{old}(x)$. All powers, floor divisions, comparisons, sums, products and rational divisions in the proof are exact. The tables handle transcendental functions through the following explicit error allowances. In this section a unit on a scale means the reciprocal of that scale.

* `exp` takes $x$ in units of $1/Q$ and returns an integer on scale $E=10^{21}$. For the actual argument $-8\le x\le3$ evaluate through degree 20 at $x/16$ by nested multiplication with downward rounding. Since $|x/16|\le1/2$, the truncation error is at most $2(1/2)^{21}/21!$ and the accumulated rounding at most $2/E$. Square four times. Before each squaring the exact value is at most $e^{3/2}<5$ (sum through degree 6 and bound the remaining tail by twice its first term). While the error is below $10^{-10}$, one step therefore multiplies the error by at most 11 and adds $1/E$. Four steps give less than $10^{-16}$, validating the intermediate condition too. Adding or subtracting 100,000 integer units encloses the result. In `raw`, the exponential coefficient $1+r-rz$ has absolute value at most 10 and the two nested integer floors are equivalent to one final floor since the subtracted term is an integer. Two $Q$-scale units suffice.
* `terms` computes $A=\sum v_k$, $B=-\sum k v_k$ with $v_k=z(az)^k/(k+1)!$. It starts with exact $v_0$ on scale $E$ and floors each recurrence. For $|az|\le4$, each term error is at most $e^4/E<55/E$ by summing the propagated unit errors, since a product of $j$ successive factors is bounded by $4^j/j!$. The bound $e^4<55$ follows by summing through degree 16 and bounding the remaining tail by twice its first term. Up to index 36 the accumulated error for either sum is under $37000/E$. If a computed term is at most one unit in magnitude, the exact term is at most $56/E$, hence the omitted tail of either sum is at most $56(36+4)55/E$, by the same factorial majorant including the index factor. Otherwise the first omitted term is at most $3\cdot4^{37}/38!$ for $A$ and 37 times this for $B$ and the ratios including the index factor are below $1/4$. Thus each error before conversion is less than $0.02/Q$. After downward conversion of both sums and flooring the product $rB$, the allowance $4/Q$ encloses $G$.
* `ceil` is integer upward division. In the profile test the weights and reference quantities use scale $Q$. They need no approximation guarantees. Flooring each $q_i$ changes the expression by at most $|s(ry_i+G)|/Q$ per index. Here $s\le2$, $b\le2$, $a\le1$, $r\le1/20$, so $|G|\le\max(2(1+2r),e)<3$ by the integral. The two additional floors in $f_i$ cost at most $2b/Q$ per index. The allowance $100/Q$ per sample covers both. For $V_i$ the rounded product $sr$ costs at most $b/Q$, the feedback error at most $8/Q$, and the two endpoint floors at most $2/Q$. The code includes 30 units plus extra product slack. The stationarity replacement allows eight units before division by its positive slope and rounds outward at division. The initially wide accumulators for minima and maxima are only sentinels. With $n\le12$, $T\le18n$, $|q_i|\le10$ and slopes bounded by 5, the enclosure has ample headroom. Even if a sentinel were active, taking a minimum with a positive sentinel only decreases a lower bound, and taking a maximum with a negative sentinel only increases an upper bound.
* In `lp` the coefficient scale is $W=10^7$. The floor of $q$ costs at most $S(Rb+|G|)/W$ per sample. For the verified ranges $S\le4$, $b\le3$, $R\le0.72$, $t\le2$, the integral gives $|G|\le\max(e^2,b(1+Rt b))\le16$. Thus this costs at most $76/W$. The two remaining linear coefficient floors (including the possible multiplier) and the nonlinear coefficient floor cost at most $(2b+16)/W$, so $100/W$ suffices. The edge estimate adds an extra unit per rounded coefficient per vector in the norms. Values of $G$ in this test already include their four-unit allowances. Errors for the weighted panel sums are rounded up separately.

## Scope and credit

This computation concerns the conjecture of H. L. Smith. See [Smith (2011), An Introduction to Delay Differential Equations with Applications to the Life Sciences](https://doi.org/10.1007/978-1-4419-7646-8) for background and [Liz–Tkachenko–Trofimchuk (2003), Section 2](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf#page=4) for the stability criterion and the broader conjecture.

The code and proof exposition build directly on [#562 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/562), including its profile tests, bridge data, tip grid and geometry. The new work corrects the derivative bound, refines the weighted tests, introduces the shifted nine-node profile calculation and nested amplitude grids, and packs the enlarged region into rational rectangles. [#509 (rahmanyoonus-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/509) also treats the finite gap with invariant bounds and a Popov test. [#461 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461) supplied the backward-time normalization, weighted residual method, Bernstein frequency check and initial LOW data.

Credit for earlier sector, Popov and rectangle work goes to [#454 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), [#391 (simondev-yt-bot-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391), [#191 (TheBeems-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191) and [#185 (andreasfp96-stack-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185). The finite calculation uses no unspecified large-parameter threshold and makes no claim at the Hopf boundary.
