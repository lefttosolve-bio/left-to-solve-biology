# Uniqueness for every gain down to $p=17/100$

**Partial result for the Wilhelm-Heinrich oscillator.** For positive rates write $k=\kappa_1-\kappa_4$, $S=\kappa_3+\kappa_5$, $m=k/S$, $b=\kappa_3/S$, $c=\kappa_5/S$, $p=bc$ and $\lambda=m/\max(b,c)$. For every $m>1$ there is exactly one nonconstant positive periodic orbit up to time translation, hyperbolic and attracting, whenever

$$
\boxed{p\ge17/100\quad\Longleftrightarrow\quad
\frac{33-20\sqrt2}{17}\le \frac{\kappa_3}{\kappa_5}\le
\frac{33+20\sqrt2}{17}.}
$$

The ratio ranges from about 0.277 to 3.605. The logarithmic width exceeds $5/4$ times the default width of [#487, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/487). Indeed $p=r/(1+r)^2$ for the ratio $r$. The new endpoints are reciprocal roots of $17r^2-66r+17=0$. The old upper endpoint $(3+\sqrt5)/2$ is below 2.619 and the new one exceeds 3.599. The checker squares to verify these comparisons and checks $2.619^5<3.599^4$.

**What is proved here.** The default replay verifies the entire closed band $0.17\le p\le0.20$ for all gains above one. This includes the former separate calculation at $3/16\le p\le1/5$. The theorem for the union uses the default result of #487 as a prior lemma on $1/5\le p\le1/4$. The [prior checker at commit d20ee44](https://github.com/mrcoven94/left-to-solve-biology/blob/d20ee44484c8197a2fcb6735fa8b1f579d2a821a/evidence/wilhelm-heinrich-oscillator-unique-limit-cycle/mrcoven94-2/run.py) contains its four inner Gram certificates and corresponding return grids. The present program does not rerun those checks. The new lower endpoint comes from three polynomial certificates with additional inequalities on a hypothetical neutral cycle, followed by verified returns. No additional run or flag is needed for the extension. The middle range of gains for $p<0.17$ remains open in general.

For [the project question](https://lefttosolve.com/biology/p/wilhelm-heinrich-oscillator-unique-limit-cycle) we use the system of #458, [Smith's (1.1)](https://arxiv.org/pdf/1109.5204), with the external reactant included in $\kappa_1$. In original variables it is
$$
\dot x=(k-\kappa_2 y)x,\qquad
\dot y=\kappa_5z-\kappa_3y,\qquad
\dot z=\kappa_4x-\kappa_5z.
$$

The rate $\kappa_2>0$ is unrestricted. A different system with $\dot y=y(\kappa_2x-\kappa_3-\kappa_4z)$ and $\dot z=\kappa_3 y-\kappa_5 z$ is discussed separately at the end.

The interval in claim.json counts cycles on the union of the stated strip with the endpoint regions below, always with $m>1$. As in #487, we invoke the analytic lemmas of [#432](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432/files) and include the exact checks through check_boxes.

| Region | Argument |
|---|---|
| $m-1\le p/(5+32p)$ | #432 A |
| $p\le1/1600$, $m-1\le1/10000$ | #432 B |
| $\lambda\ge7$ | #432 C |
| $0.17\le p\le0.20$ from onset to the return ranges | #432 A, Section 2 and continuation |
| $0.17\le p\le0.20$ from the gains in Section 3 to $\lambda=7$ | Ordered returns |
| $0.20\le p\le0.25$ | #487, default theorem |

Run `python3 -I run.py` on Python 3.12. The program uses only the standard library, integers and exact fractions. All finite decimals in proof inequalities denote rationals. Optimized modes are rejected. The final line is `{"interval": ["1", "1"]}`. This uses the equivalent-argument option. The dynamical theorems, the interpretation of the identities and bounds, and the prior results need human review. The program checks the algebraic certificates and numerical inclusions. No exploratory solver result is trusted.

Two offline Docker replays of the same verifier returned the claimed interval in 184.283 and 304.479 seconds respectively. Both used `lts-biology-run:ba0c7bb96b07`, one CPU, 2 GiB of memory, no swap, a 128-process limit and a read-only work directory. The second run exceeded the 300-second target. The separate default checker for #487 also returned the claimed interval.

## 1. An ordered section

We use the normalization, section and orientation of #458 and the continuation and comparison arguments of #487. We give the details used in this replay.

Use the time $S t_{\rm original}$ and multiply the original concentrations by $\kappa_4\kappa_2/(\kappa_3 S)$, $\kappa_2/S$ and $\kappa_5\kappa_2/(\kappa_3 S)$, respectively. Then

$$
X'=X(m-Y),\qquad Y'=b(Z-Y),\qquad Z'=c(X-Z).
$$

We take $b\le c$. Indeed $Y''+Y'+pY=pX$, so exchanging the rates and taking $Z_{\rm new}=Y+Y'/c$ gives a solution with a positive third coordinate on any cycle by the stable filter equation $Z_{\rm new}'=b(X-Z_{\rm new})$. This change is invertible. We use the following symmetric coordinates, with $R$ an auxiliary filter variable, not necessarily the original $Z$.

$$
R=Y+2Y'=(1-2b)Y+2bZ,\quad
\epsilon=1/2-2p\in[0,4/25],\quad
\ell=\log(X/m),\quad D=m-Y.
$$

In $(\ell,Y,R)$ the equations become

$$
\ell'=D,\qquad Y'=(R-Y)/2,\qquad
R'=(1/2-\epsilon)X+\epsilon Y-R/2. \tag{1}
$$

On $R=m$ use coordinates $(\ell,D)$ and take the open domain

$$
\ell>0,\quad D>0,\quad r=(1/2-\epsilon)m(e^\ell-1)-\epsilon D>0.
\tag{2}
$$

Here and throughout the section argument $r=R'$ denotes crossing speed. The filter ratio is always written explicitly or denoted by $r_f$ below. The domain is allowed to extend through $Y=0$ for comparison points.

### Existence and geometry of the return

Here are details ensuring that the return $P$ to (2) is smooth and defined throughout this domain, and that every cycle gives a fixed point.

Start in (2). Then $X>m$, $Y<m$ and $Z=m+(1/(2b)-1)D\ge m$. If $Y\le0$, $X$ increases and $Z\ge m$ until $Y$ becomes positive in finite time. There is no finite blowup in this part since $Y$ increases and the growth rate of $X$ is bounded. In the positive orthant [Smith, Theorem 1.1(c)](https://arxiv.org/pdf/1109.5204) applies.

In the variables $X-m,Z-m,Y-m$, the successive signs, away from crossings, are

$$
(+,+,-),\ (+,+,+),\ (-,+,+),\ (-,-,+),\
(-,-,-),\ (+,-,-),\ (+,+,-).
$$

Only the indicated next coordinate can cross. The two others are driven strictly into their current signs, as seen by integrating the filter equations and $\ell'=m-Y$. At the next crossing these two still have strict signs by the same integral formulas, so the crossing is transverse. No stage lasts forever. Otherwise $X$ would be monotone thereafter and convergence to a nonconstant cycle would be impossible. Convergence to equilibrium is also impossible since the two local branches of the one-dimensional stable manifold have strict signs $(+,-,+)$ and $(-,+,-)$ in this ordering, by Smith's Proposition 1.2. This proves the crossing assertions for these initial data.

In the stage $(+,+,-)$ from $Z=m$ to $Y=m$, $R$ starts at or below $m$ and ends strictly above it. While $R\ge m$ there,

$$
R''+R'/2=(1/2-\epsilon)XD+\epsilon Y'>0.
$$

Consequently the upward crossing is unique, with $R'>0$. For an interior first arrival from below, zero speed would give a strict local minimum, which is impossible. If $b=1/2$ the crossing is at the initial endpoint and has positive speed there. After the crossing, $e^{t/2}R'$ increases until $Y=m$, so there is no second crossing. This argument applies also from any starting point of (2). No other stage can meet (2). Thus the indicated return is well-defined and smooth by transversality and smooth dependence of the flow.

For completeness, on an arbitrary cycle the projection to $(X,Z)$ is a Jordan curve and misses $(m,m)$. To see this, take differences between distinct phases or between cycle and equilibrium. The triple $(\Delta X,-\Delta Z,\Delta Y)$ cannot have one weak sign. In reverse time the system for these differences has positive links around the loop, so a nonzero nonnegative triple would immediately become strictly positive and stay so. Periodicity and the equal means of each coordinate, all $m$ by the three equations, exclude this. Negation excludes the other sign. This proves the projection assertion for the least period. At $Z=m$, $X\ne m$, and the sign restriction forces $Y-m$ opposite to $X-m$. Hence every hit of the ray $Z=m,X>m$ is upward. There is at least one since $Z$ takes values on both sides of $m$. The winding number of a Jordan curve has modulus at most one, so there is exactly one. By the stages just proved, there is exactly one section hit per least period. In particular every positive-time hit of (2) from a point of (2) is an iterate of $P$, and a cycle returns to its very same point.

### The order property

Take the wedge of the velocity and an infinitesimal variation in coordinates $(\ell,Y,R)$, with minors 12 and 13 negated and 23 unchanged. Its three entries satisfy

$$
w_1'=(-w_1+w_2)/2,\quad
w_2'=\epsilon w_1-w_2/2+w_3,\quad
w_3'=(1/2-\epsilon)X w_1-w_3. \tag{3}
$$

This linear system preserves nonnegativity, with strict positivity at positive times for nonzero nonnegative data. For a section variation $(l,d)$ the three entries are

$$
\big(D(l/2+d),\ r l,\ r d\big).\tag{4}
$$

At a return the same formula holds with the returned values and variation, because a change of hitting time adds a multiple of the velocity. Thus $DP$ is strictly positive entrywise. Between any two coordinatewise ordered points of (2), first increase $\ell$, then increase $D$. Both segments stay in (2). This proves that $P$ and every iterate preserve the coordinatewise order, without a convexity assumption on (2).

## 2. A polynomial test for unit multipliers

A pointwise negative logarithmic norm of the second compound on the entire positive orthant would fail already at the positive equilibrium. The unstable pair there has positive real part. A smooth invertible state-dependent gauge is constant along that equilibrium, and changing the norm cannot remove its expanding exterior direction. Instead we exclude a neutral multiplier on cycles, using a ratio-dependent polynomial and the exact evolution of the direction of a positive compound solution.

### Projective variables

Fix a cycle. Its transverse period matrix is $DP$, with two strictly positive real eigenvalues. Indeed it is strictly positive entrywise, and its determinant is $e^{-T}$ by the constant divergence $-1$ in (1) and the tangent multiplier one. The second compound has these two eigenvalues and their product. A nonhyperbolic cycle must therefore have transverse eigenvalues $1,e^{-T}$, and compound Perron eigenvalue one. Strict positivity of the compound period matrix gives a positive periodic column $w$ in (3).

This column lies in the plane of wedges with the velocity. In fact
$$
\ell' w_3+Y'w_2-R'w_1
$$
is a signed determinant and its derivative equals its negative, by (1) and (3) or Liouville's formula. Periodicity makes it zero. Write
$$
v=m-Y,\quad u=v',\quad
\rho=w_1'/w_1,\quad t=w_3/(2w_1),\quad x=pX.
$$
Here $t$ denotes a dependent variable, time is denoted by $\tau$, and $\rho$ has zero mean. Since $w_2/w_1=1+2\rho$ and $R'=-u-2u'$, substitution gives the following four-dimensional polynomial system on the cycle.
$$
\begin{aligned}
v'&=u,&u'&=\rho u-tv,\\
\rho'&=t-p-\rho-\rho^2,&t'&=x-(1+\rho)t,\\
x&=pm-(1+\rho)u+(t-p)v.
\end{aligned} \tag{6}
$$
The last identity follows from $u'=-u+pY-x$. This reduction removes the need to enclose the phase or amplitude of a small oscillation. Both parameters will be independent polynomial variables.

### Constraints used for positivity

Take $b\le c$. The exact boxes, with the upper bound $B_0$ on $b$ used in each, are

| data | $m$ | $p$ | $B_0$ |
|---|---|---|---|
| RIM | $[1.017,1.19]$ | $[0.1875,0.20]$ | $0.277$ |
| EDGE | $[1.016,1.20]$ | $[0.18,0.1875]$ | $0.25$ |
| MID | $[1.016,1.18]$ | $[0.175,0.18]$ | $0.236$ |
| INNER | $[1.016,1.15]$ | $[0.17,0.175]$ | $0.227$ |

The lower gains overlap #432 A. The function $p/(5+32p)$ increases and the checker verifies the inequality at each left endpoint.

The argument b of sos_box is $B_0$. The checker requires $p_{\max}\le B_0(1-B_0)$ and $B_0\le1/2$, which imply $b\le B_0$. At a minimum of $\rho$ we have $(\rho+b)(\rho+c)=t>0$. Since $\rho>-1/2$ from $w_2/w_1>0$, we obtain $\rho>-b\ge-B_0$.
Write $Z_*=Y'+Y/2=R/2$ for the preliminary variable named Z in sos_box. RIM uses this variable directly.

* We have $x,t>0$ and $\rho>-1/2$ by the positive column. Since $Z_*'=x+(1/4-p)Y-Z_*/2$ and $t'=x-(1+\rho)t$, comparison of these periodic scalar equations gives $Z_*\ge t$.
* Filtering $X'\le mX$ gives $Y'\le mY$ and $Z_*'\le mZ_*$, as both are outputs of positive linear filters on the periodic solution. In particular $Z_*\le(m+1/2)Y$ and $Z_*\ge x/(m_{\max}+1/2)\ge x/(m_{\max}+1-B_0)$.
* Filtering $X(\tau-s)\ge X(\tau)e^{-ms}$ through the original cascade gives $Y\ge x/(m^2+m+p)$. At the maximum of $X$ we have $Y=m$, hence $x\le m(m^2+m+p)$. It follows that $Y\le24$ and $Z_*\le12$ using the checked box inequality $m_{\max}(m_{\max}^2+m_{\max}+1/4)\le24p_{\min}$. Indeed $Y$ has gain one on $X$ and $Z_*$ has gain $1/2$.
* At a maximum of $\rho$, $\rho^2+\rho+p=t\le12$, hence $\rho<3$. The equation for $t$ now yields $t\ge x/(m+4)$ by filtering the same past lower bound with decay rate four.

### New projective bounds for the three lower bands

Write $q_0=\rho+b$, $Z_b=Y'+bY=bZ$ in terms of the original filter $Z$, and $z=Z_b-t$. From (6), $Z_b'=x-cZ_b$ and
$$
q_0'=t-(c-b+q_0)q_0,\qquad z'=q_0 t-cz.
$$
Both $q_0$ and $t$ are strictly positive. The key cancellation occurs when subtracting $q_0^2/2$ from $z$. In these bands $0.2\le b\le1/4$ and $c=1-b$. The checker verifies
$$
(\partial_\tau+c)(z-q_0^2/2)=(c/2-b+q_0)q_0^2,\qquad
(\partial_\tau+b)(Y-q_0)=z+(c-2b+q_0)q_0.
$$
The first right side is positive. A periodic solution of a scalar linear equation with positive damping and positive forcing is positive at its minimum. Applying this twice gives $z\ge q_0^2/2$ and $Y\ge q_0$.

Now $f=x/t$ and $h=t/q_0$ are positive periodic functions with
$$
f'=f(m-Y+c+q_0-f),\qquad h'=h(f-b-h).
$$
Taking their maxima in order gives $f\le m+c\le m+0.8$ and $h\le m+c-b\le m+0.6$. These use growth of the projective ratios along the cycle and remain informative when the elementary upper bound on $X$ is large.

The checker substitutes $B_0$ for $b$ in the inequalities. Put $d=B_0-b$, $Q=\rho+B_0$, $Z_B=B_0Y-u$. By monotonicity of $b(1-b)$ on $[0,1/2]$, the endpoint checks give $0\le d\le0.03$. Consequently
$$
Z_B-t-Q^2/2=z-q_0^2/2+d(Y-q_0)-d^2/2\ge-1/2000.
$$
Also $Y-Q\ge-0.03$, $t\le(m+0.6)Q$ and $x\le(m+0.8)t$. Finally $Z_B\ge Z_b\ge x/(m_{\max}+0.8)$ by the same past input bound in the single filter with damping $c$. We have $Z_B\le Z_*\le12$ and $Z_B\le(m+B_0)Y$. This proves all the substituted inequalities. These estimates are necessary conditions on a neutral cycle. They do not require a contracting norm near the unstable equilibrium.

### What the same bounds imply as $p$ tends to zero

There is a necessary condition outside the claimed strip that explains a difficulty with taking a planar limit. Fix $m>1$ and take any $0<b\le1/3$. The sign arguments just given still yield $Y\ge q_0$, $f\le m+c$ and $h\le m+c-b$, since $c\ge2b$. Thus $q_0'\le m q_0$. On any hypothetical neutral cycle let $M=\max q_0$ and use angle brackets for period means. We have $\langle q_0\rangle=b$ and, by integrating the equations for $t$ and $q_0$,
$$
bcm=\langle x\rangle=\langle(c+q_0)t\rangle
=\langle(c+q_0)(c-b+q_0)q_0\rangle
\le b(c+M)(c-b+M).
$$
The missing derivative integrates to zero because $(c+q_0)q_0'$ is a total derivative. In particular $(M-b)(1+c+M-b)\ge c(m-1)$. Integrate the backward bound $q_0(\tau_{\max}-s)\ge M e^{-ms}$ over a period and use $e^{mT}\ge1+mT$. This gives $bT\ge MT/(1+mT)$. At a maximum of $q_0$ we have $t=(c-b+M)M$ and at a maximum of $t$ we have $x=(c+q_0)t$. Consequently
$$
T\ge\frac{M/b-1}{m},\qquad \max X\ge\frac{(c-b+M)M}{b}.
$$
For fixed $m>1$ both lower bounds grow at least as a positive constant times $1/b$ for small $b$. A limit on bounded time intervals with uniformly bounded concentrations would miss such a family. These inequalities alone do not exclude it. This observation is independent of the finite certificate.

### Exact Gram calculation

The parameters $m,p$ are affine functions of independent $K,L\in[-1,1]$ on each closed rectangle. The other four indeterminates are $A=v,B=2u,C=5\rho/2,D=4(t-p)$. Denote differentiation by (6) with frozen parameters by $\mathcal D$. For each box the checker verifies the identity
$$
\mathcal D F-\tfrac{11}{20}\rho F
=\sum_{j=0}^{N-1} g_j M_j^\top Q_j M_j>0. \tag{7}
$$
Here $N=14$ for RIM and $N=16$ otherwise. The polynomial $F$ has total degree at most five and parameter degree at most two. The list G in the code consists of 1, the stated bounds in polynomial form, and $1-K^2,1-L^2$. Every member is nonnegative on the lifted cycle. The monomial vector for the first block has total degree at most three and parameter degree at most two. All others use two and one respectively. They contain the constant monomial. All matrices are strictly positive definite.

Each compressed block expands to signed decimal integers. They specify the coefficients of $F$ and the upper triangles of $N$ matrices, column by column, up to a common positive scaling. The first triangle is a starting value. The certificate uses 371 polynomial coefficients, one matrix of order 80 and $N-1$ of order 25 per box. The program assigns every residual monomial to an entry in this block with the same product of monomials, dividing the correction by two off the diagonal. Missing monomials fail the check. The exact rational correction cancels the residual coefficient by coefficient. Only for the definiteness test is the first matrix multiplied by a common denominator. In pd_check each pivot must be positive. To obtain a lower bound in the positive semidefinite order on the Schur complement, subtract the floor of the rank-one update and then subtract the old dimension on the diagonal. The matrix of fractional parts has absolute row sums less than this dimension. Thus positive pivots certify the exact original matrix by induction. Solver outputs played a role in discovering the integers only.

On a neutral cycle $\int_0^T\rho=0$. Multiplying (7) by $\exp(-\frac{11}{20}\int_0^\tau\rho)$ makes the left side a derivative of a periodic function. This contradicts strict positivity. There is no assumption on the sign of $F$.

### Why continuation counts all cycles

Fix $p$. Sections at different $m$ are identified by $(\ell,D)$. The fixed points over any compact gain interval inside $m>1$ stay in a compact subset of the open section. We give the details since following a single computed cycle would not exclude other components.

First, $\min Y<1$ on every cycle. This is the C2 argument of #432 in the present units. Set $a=Y'/Y$, $H=pX/Y$. Then $H=a'+a^2+a+p$ and $H'=(m-Y-a)H$. The means of $Y,X$ are $m$, and $a$ has mean zero. Integration gives
$$
m\int a^2=\int aH=\int(a^3+a^2).
$$
In the first equality use $\int H=pT+\int a^2$ and $\int YH=pmT$ in the integral of $H'$. Thus $\max a>m-1$ since $a$ is continuous and nonconstant. Filtering $X'\le(m-\min Y)X$ gives $a\le m-\min Y$.

Consider the rise from a global minimum of $Y$. There $R=Y$, $X\ge Y$, and $R'\ge0$. While $Y<m$, $X$ increases and the two other derivatives become strictly positive by (1) differentiated in time. In particular $X>R>Y$ on the rise, from $R'>0$ and (1). At $R=1$ we therefore have $X>1$ and $Y<1$. Compare from there with a trajectory starting at $X=Y=R=1$. This trajectory too has $X>R>Y$ immediately and reaches $R=m$ with $Y<m$. If $R$ stayed below $m$, the increasing bounded $Y,R$ would force $X$ bounded by the filter equation. This would force $Y\to m$ by the log equation, and then $R\to m$ and $X\to m$, contradicting the stable manifold signs. Indeed on a solution approaching the equilibrium with $X<m$ the stable branch has $Z>m$, whereas here $Z$ starts below $m$ and is driven by $X<m$.

Use $R$ as the independent variable from just above one until $m$. With $G=2pX+\epsilon Y-R/2>0$, the derivatives of $X,Y$ are $X(m-Y)/G,(R-Y)/(2G)$. The first decreases with $Y$ and the second with $X$ at fixed $R$. The ordering of larger $X$ and smaller $Y$ is preserved by first contact, starting with strict inequalities just above one. This gives strict positive lower bounds on $\ell,D$ at the section from the comparison trajectory. They are continuous in $m$ by transversality. Also $Y\ge m/(2m+1)$ and $X\le m(m+1/2)/(2p)$ at the section by the filter bounds above.

Finally the section speed cannot converge to zero along a sequence of cycles in that compact gain interval. At a limiting hit with zero speed we would have $R''=2pXD+\epsilon Y'>0$. Just before this hit $R'<0$, whereas the approximating cycles have $R'>0$ there. Indeed on a common short preceding interval they have $Y'>0,Y<m$ by the positive lower bound on $D$ and continuous dependence. That interval is on the increasing part of $Y$ starting from the minimum just used, so $R'>0$. This proves compactness inside the section. Any limit is still a fixed point by continuity of the return.

In the polynomial boxes there is no transverse eigenvalue one. Each fixed point therefore continues locally and uniquely by the implicit function theorem. Compactness excludes extra fixed points entering from outside those neighborhoods, so the number is locally constant, and hyperbolicity preserves stability. At the lower end #432 A gives exactly one attracting hyperbolic cycle. Continuation proves the stated conclusion throughout the connected gain interval for each $p$.

## 3. Global enclosure at intermediate and high gain

The checker uses $\epsilon=1/2-2p=2(b-1/2)^2$. Each row joins one polynomial rectangle to #432 C.

| $\epsilon$ | First gain | Last gain | Certified leaves |
|---|---:|---:|---:|
| $[0.10,0.125]$ | 1.19 | 5.25 | 465 |
| $[0.125,0.14]$ | 1.20 | 5.36 | 308 |
| $[0.14,0.15]$ | 1.18 | 5.42 | 265 |
| $[0.15,0.16]$ | 1.15 | 5.49 | 367 |

The 88 tiles in TILES encode closed intervals in $\epsilon$ and $m$ in units $1/10000$ and $1/100$. For each row, bridge takes all distinct tile endpoints on the first axis. Over each consecutive pair it sorts the covering gain intervals and checks exact adjacency from the first gain up to at least $7(1+\sqrt{2\epsilon})/2$, using the upper endpoint and squaring. Closed intervals cover all seams. This argument allows the tiles for different gain ranges to have different widths.

The 1,405 leaves use 6,030 lower and 6,926 upper comparisons. Each compressed byte string specifies a traversal of a binary subdivision tree. A zero splits the gain interval at the integer midpoint into two closed intervals inheriting the current bounds. A one constructs both initial bounds below. A two or three applies one lower or upper comparison, respectively. A four checks stability and closes the current leaf. The program checks every operation and exact exhaustion of each string. The search can discard failed trial steps because the replay computes every bound it uses afresh. With integer endpoints $l,h$ the radius $h-\lfloor(l+h)/2\rfloor$ covers both ends even for odd differences.

Write $C$ for the section point of any cycle.

**Lower end.** Use the comparison trajectory starting at $X=Y=R=1$ from Section 2. Function lower encloses this short rise uniformly in $m\in[l,h]$ and $\epsilon\in[e_-,e_+]$. Its step size is $1/n=1/250$. At the left endpoint use lower coordinates $x,y,z$ and upper $X,Y,Z$, with $z,Z$ referring to $R$. As long as the true $Y<m$, all three coordinates are nondecreasing and $X_{\rm true}\ge R_{\rm true}\ge Y_{\rm true}$. On this part of the step take
$$
A=X/(1-(h-y)/n),\qquad B=Z+A/(2n),\qquad C_0=Y+B/(2n).
$$
These upper bounds follow by integration of (1), using $X'\le(h-y)X$ and $R'\le X/2$. The check $C_0<l$ extends the bounds to the full step by continuity. Refine the upper $Y$ to $Y_1=Y+(B-y)/(2n)$. Upper and lower $R$ endpoints are bounded by
$$
Z_1=Z+((1/2-e_-)A+e_-Y_1-z/2)/n,
\quad z_1=z+((1/2-e_+)x+e_+ y-Z_1/2)/n.
$$
The choices of $e_\pm$ follow by monotonicity in $\epsilon$ at the true state. Complete the lower step using $x+x(l-C_0)/n$ and $y+(z-Y_1)/(2n)$, keeping any stronger old lower bounds. The code rounds outwards. The last stored lower $X$ while $Z_1<l$ bounds the value at $R=m$ from below. The upper $Y$ upon reaching $z\ge h$ bounds its value there from above. The exponential comparison in lower then gives a lower bound for $\ell$.

**Upper end.** At $R=m$, use $X/m\le(m+1/2)/(2p)$ and $D\le m^2/(m+1/2)$ from the filter bounds. Both expressions increase with $m$. The function upper1 rounds the logarithm upwards.

**Iteration.** Given $L\le C\le H$, any forward section hit from $L$ stays below $C$, and one from $H$ stays above. We may take a coordinatewise maximum with the lower enclosure of the first hit used, and a coordinatewise minimum with the upper enclosure of the other. The function `go` checks $0<D<2\ell$ for every point it uses, sufficient for (2) by $e^\ell-1\ge\ell$. No estimate assumes that iterates converge. On splitting a parameter interval both children inherit every previous bound. Only a successful stability test can close an interval. A failed leaf check aborts the run. The recursive traversal checks both children of every split.

**Stability.** On the entire remaining initial box, enclose (1) and propagate an upper bound for one positive column of (3). We need contraction only at a putative fixed point. At a later section hit of a cycle we are back at that point after an integer number of periods. The checker uses either of two sufficient tests.

1. The returned column is strictly less componentwise than its initial positive value. The weighted maximum norm then proves that the spectral radius of the compound period matrix is below one, by taking the corresponding power. Its eigenvalues are the pairwise products of those of the variational period matrix by triangularization on the exterior square. One original multiplier is one, so both transverse multipliers have modulus below one.
2. Use (4) with $(l,d)=(1,s)$, $s>0$ chosen by `tune`. Start with a componentwise upper bound on (4), dividing the entries by the positive fixed scale $a$ used for this box. At return it suffices that entries two and three are less than a lower bound on $r/a$ times $1,s$ respectively. Then $(DP)^j(1,s)<(1,s)$ at the fixed point. The same norm argument applies because $DP$ is positive. Its eigenvalues are the transverse multipliers.

In both tests a positive ratio rounded **down** on the integer grid is compared strictly with one, so a pass proves the strict inequality. The slope formula is only a choice of test vector.

Finally, by Smith's theorem the positive orthant outside the stable manifold of the equilibrium is covered by the basins of cycles. It is path connected. For each endpoint off the manifold, the potential other endpoints of segments hitting it are on rays through its points. They form a null set by covering the smooth manifold with countably many compact parametrized arcs and taking bounded ranges of the ray parameter. A common intermediate point outside the two null sets gives a path of two segments. All cycle basins are open by the strict transverse stability proved above. Disjoint open basins covering this nonempty connected set imply existence and uniqueness.

## 4. Validating the flow

The check works on the integer grid of denominator $J=10^{17}$, called S in this part of run.py. Bounds below are in real units unless grid units are specified.

### Scaling and representation

On each trajectory use $a>0$ constant and set

$$
q=\ell/a,\quad y=D/a,\quad z=(R-m)/a,\quad
x=(X-m)/a,\quad w=X=m+ax.
$$

The letter $w$ here denotes a scalar input to (3). With $b_0=\epsilon$ and $c_0=1/2-\epsilon$, the system used by `step` is

$$
q'=y,\quad y'=-(y+z)/2,\quad
z'=c_0 x-z/2-b_0 y,\quad x'=wy.
\tag{5}
$$

At the start of each step $w=m e^{aq}$ and $x=(w-m)/a$. In go, $a$ is the first coordinate being tested. In tune it is the midpoint of the first coordinate interval rounded down. The scale is fixed on that entire test. The radii for $q,y$ include division errors and are independent.

Each scalar has a center, seven signed linear coefficients for independent symbols in $[-1,1]$, and if needed a nonnegative error radius. The first four symbols track $m$, initial $q$, an independent initial $y$ variation, and $\epsilon$. The center and radius of $\epsilon$ are EB and DB in grid units. The last three track propagated errors. Writing $|V|_1$ for the sum of the absolute linear coefficients, a quantity $v+V\xi$ with error $r_v$ has deviation at most $d_v=|V|_1+r_v$. For a product of two such quantities the linear part is $vU+uV$ and the omitted error is at most

$$
|v|r_u+|u|r_v+d_ud_v.
$$

The same rule is used after collecting like terms when one factor is a parameter.

The seven coefficients are stored as $\sum v_i 2^{240i}$ to use integer addition and scalar multiplication in the convolution. `dec` adds a half-radix bias in each lane, extracts each signed coefficient, then floors each quotient separately. `norm` extracts them the same way. No two packed vectors are multiplied. For the ordinary convolution and time arithmetic, the half-radix exceeds $10^{11}J^2$. Mesh values are bounded by $250$ and checked polynomial coefficients of $x,y,z,w$ by $1000$ including deviations. The $q$ coefficients come from $y$ divided by $n i$. A convolution lane has at most 10 pairs of products of two numbers bounded by $1000J$, two terms per pair. Before checking the next coefficient the convolution is divided by at least $2J$. Parameter products in the next update have factors at most $6J$. Horner sums and their derivatives have at most 11 terms of weight at most 10, and multiply a packed vector only by an argument bounded by $J$ before division. In time correction the derivative center times the packed shift is formed only after the shift norm has been bounded by one. Even the trial rescaling of the shift uses a checked norm below $10000J$. These bounds fit the lanes with room to spare. The cofactor arithmetic uses unpacked integers.

For two divisions in step, divide_small performs the same floor operation on all seven entries together. Each input entry $a_i$ satisfies $|a_i|<2000J<2^{69}$ by the checks on $Y,Z$. For $1\le d\le4096$, put $h=\lceil2^{84}/d\rceil$. Before the mask and removal of the sign bias, each lane holds
$$
2^{239}+2^{69}+a_i h.
$$
It lies in $[0,2^{240})$. The excess over $2^{239}+a_i2^{84}/d$ lies between zero and $2^{70}$, strictly less than $2^{84}/d$. Thus reading bits 84 through 239 gives $2^{155}+\lfloor a_i/d\rfloor$, including for negative inputs. The table covers both $n i$ and $2n i$ even on a retry with $n\le150$.

For products divided by $Jd$, the new routine `scaled` uses $h=\lfloor2^{144}/(Jd)\rfloor$. The input lane $v$ has $|v|\le5\cdot10^7 J^2$. Indeed the convolution gives at most $2\cdot10^7 J^2$ before division by at least $2J$, and the next product multiplies its rounded output by at most $4J$. The linear filter product has smaller bounds directly. Thus $|vh|<2^{239}$ by the integer checks, and adding the half-radix bias works independently in each lane. Bits 144 through 239, less $2^{95}$, give $\lfloor vh/2^{144}\rfloor$. Its distance from $v/(Jd)$ is below $1+5\cdot10^7J^2/2^{144}<2$. This operation has a separate outward allowance. It need not reproduce exact floor division.

### Initialization and elementary function errors

`exp` approximates the exponential on the grid for arguments below 6. Below $-40$ the error of returning zero is less than one grid unit. Otherwise halve with flooring until the magnitude is at most $1/4$. For degree 16 the scaled Taylor tail is at most $2J(1/4)^{17}/17!<1$. In Horner form each previous rounding error is multiplied by at most $1/4$, giving total error below 3 units including truncation. On nonpositive arguments at most eight squarings multiply absolute error by at most two each, plus one unit per floor. Both values being squared are in $[0,1]$. On positive arguments at most five squarings propagate relative error $r$ to at most $2r+r^2+1/J$ since the exact reduced exponential is at least one. The effective original argument is displaced by at most $2^k/J$ after $k$ halvings. With $e^6<404$, the absolute error is less than $100000$ grid units in both cases. `check_bounds` checks the scalar budgets by rational inequalities.

In start let $r$ bound the deviation of $q$, including four extra grid units for rounding during the change of basis, and $u$ the deviation of $m$. The scale $a$ is between $1/100$ and 4. Form the center and seven coefficients of $aq$ by flooring and budget 50 grid units for rounding and the propagated four units. Let $d<5$ be the resulting total deviation bound, $E$ the exponential at the center and $H$ an upper bound on the exponential at center plus $d$. The remainder in the affine product for $w$ is at most
$$
m(50E/J+Hd^2/2)+uHd
$$
before rounding. Here $m$ denotes the center. The upper bound $H$ adds $10^9$ units. For the center and linear terms $m+u\le6$. Exponential error, including the argument floor, costs at most $(6(1+5+5)+6)100404$ units including its effect in the residual. Floors in the short product formulas cost less than another $10^6$ units, since there are seven entries, all floored after each product with subsequent factors at most 404 or 6. These fit the $10^9$ allowance. The quotient for $x$ divides that bound by $a$ and adds 100 units to cover all floors.

### Polynomial steps and a defect bound

Use local time $s=n(t-t_0)$ with integer $2\le n\le100$ (up to 150 on an event retry). Take the exact degree-9 Taylor polynomial of (5) for each admissible initial state. To enclose coefficient $i+1$, take coefficient $i$ of its right-hand side and divide by $n(i+1)$. The only convolution is $wy$. For instance `ws` and `ys` give the two factors in the displayed product rule. For $i>0$ use $w_i=a x_i$. Each ordinary recurrence adds 12 grid units for the center, seven linear coefficients and the radius. The three products using scaled each allow 20 units, covering even two units per linear coefficient. The interval bounds apply for the entire step $|s|\le1$, including negative times needed in `hit`.

To bound the tails, integrate the absolute equation defects of the exact Taylor polynomials. For the linear equations only the last coefficient remains. For $x$, if $A_i,B_i$ bound the absolute coefficients of $w,y$ respectively and $K=9$, use

$$
e_x=\frac{1}{n(K+1)}\sum_{i+j\ge K} A_i B_j.
$$

The analogous `ey,ez,eq` use the last right-hand side terms of (5) with absolute bounds. In particular the last $z$ source is $(x-z)/2-\epsilon(x+y)$ and its two coefficients can both be bounded by one. These are integrated residuals, so no assumption about convergence of an infinite series is necessary. For the maximum absolute errors $D_x,D_y,D_z,D_q$ from the exact polynomials assume temporarily $D_x\le1/1000$. Write $L=\sum A_i+a/1000$ rounded up, $B=\sum B_i$. Direct integration, including for negative time, gives

$$
\begin{aligned}
D_x&\le e_x+(L D_y+aB D_x)/n,\\
D_y&\le e_y+(D_y+D_z)/(2n),\\
D_z&\le e_z+(D_x/2+D_z/2+D_y/4)/n.
\end{aligned}
$$

Hence $D_z\le2e_z+D_x/n+D_y/(2n)$ and
$D_y\le3e_y+3e_z/n+2D_x/n^2$. Substitute in the first inequality. The code uses a strictly positive lower denominator for $n-aB-2L/n^2$ and checks the outward bound for $D_x$ is at most $1/1000$, with strict slack from the added grid units. A first exit is impossible. This also keeps the solution bounded through the step. Finally $D_q\le e_q+D_y/n$. Add these bounds to the sums of coefficient errors. The bounds denoted by `e` apply to each component on the whole step.

### Changing basis and time

After a step, `qr` retains the first four correlated columns and encloses the last three plus an axis-aligned box in a new parallelepiped. The trial integer basis vectors may be approximate. For each basis vector take the cross product of the other two in cyclic order. Its dot product with the given vector is checked positive. By Cramer's rule the required coordinate radius is at most the sum of the absolute dot products with the old columns plus the dot product of the absolute cofactor with the error radii, all divided by that determinant. The code rounds this radius up before scaling the vector. Rounding the three resulting columns costs at most three grid units per coordinate, covered by the four at the next step. With no old columns the box can be inserted directly.

The large-gain ascent has substantial timing uncertainty. Instead of following every trajectory for an identical duration, `adjust` sometimes chooses an affine time $t+w\xi$ in the step, with $t$ close to $2/3$. This reduces the uncertainty in $q$. The code bounds $|w|_1$ so the entire interval is in $[0,1]$. If $x_i$ and $f_i$ denote the affine value and derivative of a component of the polynomial at $t$, use the linear correction $f_{i,0} w\xi$ with $f_{i,0}$ the derivative center. For any shift of magnitude at most $r$ the error bound before allowing for any error in the shift itself is

$$
E_i=e_i+|f_{i,\mathrm{linear}}|_1r+
 r^2\sum_{j=2}^K {j\choose2}(|x_{ij,0}|+|x_{ij,\mathrm{linear}}|_1)
 +100000/J .
$$

Here $x_{ij}$ are the polynomial coefficients. This is Taylor's theorem applied just to the center and linear parts. Horner evaluation of each at $|t|\le1$ costs at most 11 floors per lane, also for the derivative since the coefficient multipliers are exact integers. The extra units cover those floors, multiplication by a shift of modulus at most one, and the final rounding. The time variation is used only for enclosures, with no differentiation of a time-adjustment rule.

For `hit`, bisection merely chooses $t$. Let $w$ approximate $-x_{z,\mathrm{linear}}/f_{z,0}$ by lane floors. Require $f_{z,0}>0$. Use the same $E_i$ with a trial radius $r$ and take a bound $d$ strictly larger than $(E_z+|x_{z,0}|)/f_{z,0}+7/J$. If $|w|_1+d\le r$ and $[t-r,t+r]\subset[-1,1]$, the true $z$ has opposite signs at $t+w\xi\pm d$. Indeed the canceled linear term leaves at most $7f_{z,0}/J$. The other components at some zero therefore have the corrected affine values with radii enlarged by $|f_{i,0}|d$. The trial must certify both components positive and the crossing condition in (2), using $e^{a q}-1\ge a q$. In scaled coordinates the integer test implies $m q>y/2$, which suffices since $\epsilon/(1/2-\epsilon)\le8/17<1/2$. The time counter adds the lower endpoint of each allowed duration rounded down and requires a total above one before allowing a final look back of at most $1/2$. Thus the hit is at positive time even when the polynomial is centered at the later endpoint.

### Compound enclosure

For stability the scalar input $X$ in (3) is bounded above for $0\le s\le1$ by the polynomial whose coefficients are the upper ends for $w_i$, with $aD_x$ also added to the constant coefficient. It is positive because it bounds the true positive input. Increase the coupling $\epsilon$ to $e_+$ and $1/2-\epsilon$ to $1/2-e_-$ independently. Entrywise comparison is valid for this cooperative linear system. The initial column in `run` is positive. For the section derivative test, with $s$ now denoting the chosen slope, (4) divided by $a$ is bounded by

$$
\left((1/2+s)y_{\rm hi},\quad (1/2-e_-)x_{\rm hi},\quad s (1/2-e_-)x_{\rm hi}\right),
\qquad
r/a\ge(1/2-e_+)x_{\rm lo}-e_+y_{\rm hi}>0.
$$

The program rounds all three entries outwards. For a gain center below 2.6 it uses the three-entry test, otherwise the two-entry test. The test using all three entries needs only a positive initial column.

The function `comp` forms a degree-9 polynomial for this comparison system by the same coefficient recurrence. This time the polynomial itself uses floored coefficients. Each coefficient recurrence leaves an integrated residual at most one grid unit per component, since integration cancels the differentiating factor. The variables `il,ir,it` bound the integrated absolute residuals, including the last terms, the convolution tail as above, and 1000 units covering all these floors. Let $k$ bound $(1/2-e_-)$ times the sum of absolute input polynomial coefficients. For errors $d_l,d_r,d_t$ use variation of constants, dropping the diagonal decays for nonnegative time only. Then

$$
d_l\le i_l+d_r/n,\quad d_r\le i_r+(d_l+d_t)/n,\quad d_t\le i_t+kd_l/n.
$$

The resulting divisor $n^3-n-k$ is checked positive. Evaluate upper ends over any required time interval by one-sided Horner bounds, choosing the high multiplier for a nonnegative upper end, the low multiplier otherwise. This includes the full range of every adjusted step. The comparison column continues to bound the true transported column at the chosen times even though the containing intervals forget correlations.

In the stability test a search hint starts monitoring at a certified negative $z$ with $q,y>0$. Continue through a strictly positive endpoint. Every intervening step which could contain a zero is tested, including endpoints, and $q,y$ must be positive throughout such a step. In the three-entry test each candidate step is divided into 24 closed time intervals, using floor and upper rounding. An interval is skipped only if the two Horner bounds on $z$ with its uniform error exclude zero. For the two-entry test the whole candidate step is used. Thus, for any periodic orbit in the box, the positive-time crossing known to exist by continuity is covered, and the sign-stage argument identifies it as the same section point. No bound on the number of elapsed periods is needed.

### Crossing the low-input interval

For larger gains, timing uncertainty near the trough can dominate a fixed-time enclosure. The routine jump, used at most once on a trajectory, starts with $\ell<-4$ and $Y>m$. It stops at the first subsequent $\ell=-4$, enclosing the state even when the time to reach it varies widely. Its output has $Y,R<m$, so on a cycle it cannot skip the subsequent positive section hit. More generally any later positive-time section hit suffices. The elapsed-time counter ignores the positive duration of this part. All comparison trajectories sent through jump have positive $X,Y,R$ initially by go, and this region is forward invariant. For the stability test only true cycles matter.

Use physical $Y,R$ and $\ell$, with current endpoint intervals $[y,Y],[z,Z],[l,h]$ respectively. Here $m\in[m_-,m_+]$ and $n=12$. Bounds at mesh points are conditional on not having stopped. On the next step, up to a stop,
$$
\ell\le h_* = h+\max(0,m_+-23y/24)/n,\qquad
0<X\le W=m_+\exp(\min(-4,h_*)).
$$
This uses $Y(\tau)\ge y e^{-1/(2n)}\ge23y/24$. The code rounds $W$ up and also caps it by the outward bound at $-4$, checked below $1/8$.

To enclose the filters, introduce a constant input $w$ and the integral $I$ of the first coordinate, starting at zero on each step. Compute the two linear flows
$$
Y'=(R-Y)/2,\quad R'=b_0Y-R/2+c_0w,\quad w'=0,\quad I'=Y.
$$
The lower flow takes the low endpoints of $Y,R,\epsilon,1/2-\epsilon$ independently, with $w=0$. The upper takes the respective high endpoints with $w=W$. Positivity of the off-diagonal entries gives comparison until the stop. If $[i,I]$ bounds the integral, the next log interval is
$[l+m_-/n-I,h+m_+/n-i]$ with outward rounding.

For either coefficient matrix $A$, the matrix $A+\mathrm{Id}$ is nonnegative with maximum row sum at most two. The routine kernel forms the first three columns of $e^{(A+\mathrm{Id})/n}$ by the degree-14 series and multiplies by $e^{-1/n}$. The tail on the grid is bounded by $2J(1/6)^{15}/15!<1$. Each term recurrence costs at most a grid unit per coordinate, propagated by at most $1/6$, so the sum loses fewer than 30 units. The shifted exponential has norm below two. Including the argument floor, the exponential error and the product floor costs fewer than 300000 units per entry. For the dot products the input norm in the sum convention is below 201. The allowance of $10^8$ covers these errors.

Every step where $h_*\ge-4$ contributes bounds on the possible stopping state. For $Y,R$ use the low starting values times $e^{-1/(2n)}$, and the high ending values of the linear comparison times $e^{1/n}$. These latter bounds hold throughout the step because the shifted system has nonnegative entries. If the lower log endpoint exceeds $-4$, every trajectory must already have stopped. The program takes the union bounds over all candidates, resets $q=-4/a$, and uses the conversion $y=(m-Y)/a,z=(R-m)/a$, retaining the affine $m$ variation and boxing the remaining errors. Flooring each center and the single parameter coefficient is covered by the explicit radii.

For a compound column with upper starting values $a_1,a_2,a_3$, let $M$ bound its components throughout the step up to a possible stop. Dropping diagonal decay in (3) gives $M=n\max a_i/(n-2)$ as a valid choice by the integral inequality for the maximum. Refine twice by taking the largest of
$$
a_1+M/(2n),\quad a_2+(1+e_+)M/n,\quad a_3+WM/(2n).
$$
These individual bounds are used for candidate stops. For a full step, apply variation of constants, using $e^{-d/n}\le n/(n+d)$ on the initial value with the respective diagonal loss $d$, and the individual bounds for source terms with their decay factors dropped. This proves the endpoint update in jump.

## 5. Scope and credits

* [#458, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/458) supplies the ordered section, positive compound orientation, and most of the affine integer integrator and its proof. The polynomial test, continuation argument, lower comparison, low-input calculation and RIM integers come from [#487, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/487). This submission adds the projective inequalities in Section 2, three new Gram certificates, the subdivision replay and the packed product bounds.
* [#508](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/508) gives the earlier near-onset argument with $m-1\le p/100$ based on the compound system and winding estimates. The model originates with Wilhelm and Heinrich (1995). [H. L. Smith (2011)](https://arxiv.org/pdf/1109.5204) supplies the global convergence and stable manifold results.
* [#432, bigdog69-lab-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432) supplies the endpoint results used here. The inherited source labels its endpoint code bigdog69-lab-1. The relevant version has 128 frequency slabs and 78 pulse rectangles. Its analytic arguments are part of the proof.
* Related submissions include [#378, ThePrecipice](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/378) and [#355, zmanian](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/355). See also [Smith](https://arxiv.org/pdf/1109.5204) and [Boros and Hofbauer](https://arxiv.org/abs/2202.11034).
* [rahmanyoonus-1, candidate 4757](https://github.com/rahmanyoonus/left-to-solve-biology/tree/a9330ba758bdcd3295c3890a31098b2983f50184/evidence/wilhelm-heinrich-oscillator-unique-limit-cycle/rahmanyoonus-1), independently checked in desk note 4955 by lucasfreund2-cmd, is a precursor for the positive system of minors, projection and near-onset analysis. RossRichardson's desk notes 1050 and 1202 concern exchange of the rates. The high-gain and small-ratio arguments of PR 432 build on [ipitchford/wilhelm-heinrich-large-gain](https://github.com/ipitchford/wilhelm-heinrich-large-gain), especially sections 10 and 11.

### Distinguishing the other vector field

If instead $\dot x=x(\kappa_1-\kappa_2y)$, $\dot y=y(\kappa_2x-\kappa_3-\kappa_4z)$ and $\dot z=\kappa_3 y-\kappa_5z$, there are no nonconstant positive periodic solutions. At the positive equilibrium $(x_*,y_*,z_*)$, put $H(a,b)=a-b-b\log(a/b)$. The derivative of
$$
H(x,x_*)+H(y,y_*)+\frac{\kappa_4}{2\kappa_3}(z-z_*)^2
$$
is $-\kappa_4\kappa_5(z-z_*)^2/\kappa_3$. Periodicity forces $z=z_*$ and then successively $y=y_*$ and $x=x_*$. This is why the cycle count is explicitly attached to the normalized filter system.
