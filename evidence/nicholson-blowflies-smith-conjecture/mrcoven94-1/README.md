# Global attraction on 67,395 closed rectangles in the Nicholson gap

For the rescaled equation with $K=c+1$ and $f(x)=x e^{K-x}$, the certificate gives convergence to $K$ for every continuous nonnegative nonzero history on each rectangle. The main computation also gives the uniform sufficient condition

$$
c\ge 50,\qquad 3/2\le c\tau\le 77/50 .
$$

Only finite families strictly inside the gap count toward the claim. The total area in $(c,\tau)$ is exactly **14.1155776696476866042147**. This is the area of the union in this submission. There is overlap with prior work at small $c$. Smith's full conjecture remains open in this calculation.

| Family | Horizontal extent | Count | Exact area |
|---|---|---:|---:|
| LOW | $1+10^{-10}$ to $1.65$ | 2,829 | 1.2853918420176866042147 |
| MIDDLE | $1.65$ to $2.4$ | 150 | 0.00938582763 |
| First scaled family | 50 to 500 | 416 | 0.0208 |
| Second scaled family | 500 to $500\cdot 2^{1000}$ | 64,000 | 12.8 |

The last endpoint is a finite cutoff chosen for this certificate. Each doubling of $c$ in the second family adds exactly $0.0128$. The strip itself has unbounded area inside the gap. The certificate leaves $2.4<c<50$ uncovered.

Run `python3 -I run.py` with Python 3.12. The last line is JSON with the exact area twice. The inputs in `run.py` are integer witnesses. The checker uses integer and Fraction arithmetic, requires no solver, and rejects a failed test even under Python optimization. The LP search for weights and the search for low-parameter endpoints used approximate arithmetic outside the checker. No optimizer status or approximate result is trusted.

## Published criteria and phase space

Use [Liz and Röst, DCDS 24 (2009), Lemma 7, equation (2.3) and Corollary 9](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf), with $\mu=1$. Hypothesis (U) holds since $f(0)=0$, $f$ is nonnegative on the positive half-line, $f'(x)=(1-x)e^{K-x}$ and $f''(x)=(x-2)e^{K-x}<0$ on $[0,1]$. Also $f'(0)>1$ and $K>1$. The solution exists by steps, is nonnegative by variation of constants, and is positive after one delay even if the value at zero vanishes. Lemma 7 gives positive finite limiting bounds and includes the interval between the liminf and limsup in its image under $g_1(x)=K+(1-e^{-\tau})(f(x)-K)$. In particular the interval contains $K$, since $g_1(x)-x$ has the sign of $K-x$ for $x>0$.

The convergence criterion for the large strip is the invariance principle in [Hale and Verduyn Lunel, Introduction to Functional Differential Equations, Springer 1993](https://doi.org/10.1007/978-1-4612-4342-7), Chapter 5, Definition 3.1 and Theorem 3.1, p. 143. Use the constant functional zero on the closure of a bounded late positive orbit in the space of continuous histories. The functional derivative vanishes there. The right hand side is continuous, maps bounded sets to relatively compact subsets of the real line and is locally Lipschitz on bounded sets. The solution maps are continuous by steps. The orbit closure is compact by boundedness of the derivative on the tail and Arzelà-Ascoli. The theorem gives attraction to the largest invariant subset. Equivalently, Chapter 4, Definition 2.2 and Lemma 2.1, pp. 104-105, give a nonempty compact invariant omega limit set attracting this orbit, with a complete trajectory through every point. We use this latter formulation throughout. The extrema of current evaluation on this compact set are the liminf and limsup, by precompactness and the definition of omega limit. All complete trajectories in the set are smooth by the equation, repeatedly differentiating on the whole line.

Thus the invariant-set test is to exclude a nonzero current extremum on this compact set in shifted coordinates. Every extremum used below is attained on a complete trajectory, with zero derivative. The two endpoints may occur on different trajectories. The computations enclose samples of those trajectories directly. They need no periodicity, oscillation-frequency assumption, or continuation from a limiting equation.

Use backward time measured in delays, $Y(u)=K-x(t_* -\tau u)$, and define

$$
F_c(z)=(1+c-z)e^z-(1+c),\qquad
Y'(u)=\tau\{Y(u)+F_c(Y(u+1))\}.
$$

Write $[-d,m]$ for bounds on all current values of $Y$ in the invariant set. The map $F_c$ increases up to $z=c$ and vanishes at zero. All subsequent extremum calculations take place where $m<c$. At an extremum placed at zero, $F_c(Y(1))=-Y(0)$.

## Finite invariant-set test for the large strip

Set $s=c\tau$, $r=1/c$, $S=77/50$, $R=1/50$. The verification includes the extra endpoint $r=0$. For a positive amplitude $a$, $y=Y/a$ satisfies

$$
y'(u)=s\{r y(u)+G(a,r,y(u+1))\},\qquad
G(a,r,z)=\int_0^z(1-rav)e^{av}\,dv
=\frac{(1+r)(e^{az}-1)-raz e^{az}}{a}.
$$

At $a=0$ use $G=z$. On the domains used here $|az|\le7$, $0\le r\le R$. The function increases in $z$, decreases weakly in $r$ and increases weakly in $a$. For the last two assertions the respective integrands after differentiation are $-av e^{av}$ and $v(1-r-rav)e^{av}$, with reversed integration orientation for negative $z$. Also $G_{zz}=a(1-r-raz)e^{az}\ge0$. Its derivative in $z$ is nonnegative, so for $z\le1$ it is at most $a e^a$. For $z\le1$, $G_z\le e^a$ as well.

### Initial enclosure

In `initial_bounds`, Lemma 7 and $1-e^{-\tau}\le\tau$ give $Y\le \tau K\le S(1+R)<8/5$ from nonnegative forcing. On this side of the critical point the same inclusion gives $-Y\le S G(1,0,8/5)<7$. Start with those two rational caps. Given $[-d,m]$, enclose $-D\le Y'\le U$ with

$$
D=S(-G(1,R,-d)+R d),\qquad U=S(G(1,0,m)+R m).
$$

For a positive maximum at zero, choose a zero $q\in[0,1]$ using the sign of $Y(1)$. Integrate from 0 to $q$. For $0\le u\le q$, $Y(1+u)\ge-\min(d,D(1+u-q))$ by the derivative bound starting at $q$. Substituting $v=1+u-q$ and extending the nonnegative majorant from $[1-q,1]$ to $[0,1]$ gives the new cap

$$
S\left(Rd+\int_0^1 -G(1,R,-\min(d,Dv))\,dv\right).
$$

For the negative minimum the bound on its magnitude is $S(Rm+\int_0^1 G(1,0,\min(m,Uv))\,dv)$ by the upper derivative bound from its zero. A zero extremal magnitude needs no improvement. Both integrands are nondecreasing, so 256 right endpoints give upper sums. Sixteen simultaneous intersections give $m\le 7/10$ and $d\le (7/10)b(7/10)$, where $b(a)=1+33a/50+a^2/4$.

### Two faces and the grid residuals

Take the least $a\in[0,7/10]$ with every current value in $[-a b(a),a]$. Both magnitudes of this interval increase continuously from zero. If $a>0$, compactness supplies a trajectory with either $y(0)=1$ or $y(0)=-b(a)$. The code rules out both faces. This normalization also covers arbitrarily small positive amplitudes.

Each row of `ROWS` gives $(1000l,1000h,1000s_0,1000s_1)$ and two lists of 160 signed integers. The check in `strip` verifies that $[l,h]$ tiles the amplitude range separately over both halves of the $s$ range. Use $H=b(h)$, so $-H\le y\le1$. At the positive face $-21R/20\le y(1)\le0$ by the checked $G(h,0,-21R/20)<-R$. At the negative face $0\le y(1)\le RH$, since convexity gives $G(a,r,z)\ge z$. The code intersects the global range of each sample with the bounds from this interval at 1 using the following two derivative bounds.

$$
-D\le y'\le U,\quad
D=s_1(-G(l,R,-H)+RH),\quad U=s_1(G(h,0,1)+R).
$$

For $E=s_1 e^h$, $p=s_1R$, valid absolute derivative bounds of orders 1 through 3 are

$$
D_1=\max(D,U),\quad D_2=(p+E)D_1,\quad
D_3=(p+E)D_2+h E D_1^2 .
$$

These follow by differentiating the displayed equation twice. All bounds apply on the entire trajectory. With $N=32$ and $z_i=y(i/N)$, form the 160 quantities for $0\le i<5N$

$$
T_i=z_{i+1}-z_i-\frac{s}{2N}
\left[r(z_i+z_{i+1})+G(a,r,z_{i+N})+G(a,r,z_{i+N+1})\right].
$$

The one-panel trapezoidal error for integrating $y'$ gives $|T_i|\le D_3/(12N^3)$. For any real weights $w_i$ and face sign $\sigma=\pm1$,

$$
\sigma z_0\le \left(\sigma z_0+\sum_i w_i T_i\right)
+\frac{D_3}{12N^3}\sum_i |w_i|.
$$

This is the finite inequality checked by `peak_test`. The stored weights are divided by $10^7$. They were found using linear programming with upper chords and lower tangents, but the test allows arbitrary weights.

For fixed samples and amplitude the parenthesis is affine in each of $s,r$ separately. Check the four corners of $[s_0,s_1]\times[0,R]$ using the same sample bounds. Collect terms by sample, obtaining $Xz+YG(a,r,z)$ per sample, with $X,Y$ here denoting coefficients. For $Y>0$ set $a=h$ and take the larger endpoint by convexity. For $Y<0$ set $a=l$, use 32 equal panels of the sample interval, and add $|Y|h e^h$ times the squared panel length divided by 8 to the largest grid value. This is the linear interpolation remainder from the second derivative bound. A linear term alone needs only endpoints. Summing the separate upper bounds relaxes all dependence between samples. Integer coefficients in the code use a common denominator, and sample endpoints are rounded out on the $10^{-10}$ grid before subdivision.

In every case the total upper bound including both errors is less than the face target ($1$ or $b(l)$) by more than $10^{-4}$. Hence the invariant set has only current value zero in the shifted coordinate. Invariance makes every history there zero in that coordinate. The cited attraction theorem yields convergence for the full strip.

## The two families below 2.4

The small-parameter computation uses the sector and Popov approach of [TheBeems-1, PR 191](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191). The frequency check below uses integer Bernstein coefficients. MIDDLE also integrates a time-dependent bound on the preceding history.

For a rectangle $[L,C]\times[t_0,t]$, choose $\theta\le e^{-t}$ nonnegative and put $h=1-\theta$. From Corollary 9 and the proof of Theorem 8 of Liz and Röst, valid caps are

$$
d=h F_C(C),\qquad m=-h F_C(-d).
$$

Indeed the initial upper bound for $x-K$ is $(1-e^{-\tau})(e^c-K)$, increasing in both parameters. The lower bound then uses the decreasing branch of $f$ above $K$. The magnitude of $F_c$ at either fixed signed argument in use increases in $c$. The checker rounds the caps up and checks $m<L$. For $t>7$ it simply uses $\theta=0$.

### The additional history check in MIDDLE

Use the complete trajectories from Chapter 4, Lemma 2.1 as above. Let $\sigma=\pm1$, and place an extremum of sign $-\sigma$ and magnitude $B$ at zero. Write $P=\sigma Y(1)\ge0$ and $J_c(v)=\sigma F_c(\sigma v)$ for this sign. Then $B=J_c(P)$. On the side of sign $\sigma$ let the current magnitude cap be $A$ (the variable `other`). Thus $0\le P\le A$ and $J_c$ increases on $[0,A]$. The first bisection in `tighten` bounds $P$ above by $P_+$, starting at $A$ and lowering it only when $J_L(v)$ exceeds the current bound for $B$.

Integrating the backward equation with its integrating factor gives

$$
B=-e^{-\tau}P+\int_0^1\tau e^{-\tau u}\sigma F_c(Y(1+u))\,du.
$$

Since $\sigma F_c(Y(2+u))\le J_C(A)$, variation of constants starting at 1 gives

$$
\sigma Y(1+u)\le \min\{A,P_++(P_++J_C(A))(e^{\tau u}-1)\}.
$$

Change variables to $v=1-e^{-\tau u}$. Replace $e^{\tau u}-1$ by $v/(1-v)$ in the last bound, and apply $J_C$ to the resulting nonnegative cap. This dominates the signed integrand after substitution, including when the actual signed state is negative. The bound increases with $v$. Extend to $[0,h]$ and use a right sum with 32, 64 or 96 panels. Call the resulting upper bound $I$.

It remains to upper bound $\min(J_C(P), I-\theta P)$. In the second bisection, moving the right endpoint to $v$ uses an upper estimate of $J_C(v)$ at least $I-\theta v$. To see why this is safe even with rounding, each such discarded right part has bound $I-\theta v$, and each discarded left part has bound at most $I-\theta v$ at its cut. At termination with bracket $[a,b]$ the code uses $\max(J_C^+(b), I-\theta a)$, where the superscript denotes the computed upper estimate. More explicitly, if the last left cut was at $a$, every $P\le a$ has $J_C(P)\le J_C^+(a)<I-\theta a$ and every $P\ge a$ has the second bound. If no left cut occurred, $I$ alone suffices. Thus no assumption on the accuracy of the approximate crossing is needed. Each update intersects with the old cap. The number of updates need not imply convergence of the iteration.

### Sector and convergence

In forward time put $u=K-x$, so $u'=-u-F_c(u(t-\tau))$. For negative $z$, $0<F_c(z)/z\le c$ by averaging $(c-v)e^v$ between $z$ and zero. For $0<z\le m$, the quotient is positive and bounded above by

$$
\frac{F_C(z)}{z}=\sum_{j\ge0}\frac{(C-j)z^j}{(j+1)!}.
$$

When the trial is zero, $C<2$ and the integrand $(C-v)e^v$ for $v\ge0$ has second derivative at most $C-2$. Averaging its quadratic majorant and maximizing gives $C+3(C-1)^2/(8(2-C))$. Otherwise truncate through degree 20 to obtain an upper polynomial $P$, since all omitted terms are negative. For $C\le2$ it is concave on the positive axis, so its tangent at the given trial bounds it on $[0,m]$. For $2<C\le2.4$ we have $P''\le(C-2)/3$. The check $P'(m)\ge(C-2)m/3$ implies $P'\ge0$ throughout, giving the cap $P(m)$.

The sector upper endpoint $k$ is strictly larger than the bound. Since $m<L$, continuity permits a slightly larger positive cutoff still below $c$ and still in sector. Every sufficiently late history lies below that cutoff by the bound on the limiting interval. Extend $F_c$ above the cutoff by the line through the origin and its value there. This gives a globally Lipschitz static map $W$ with $0\le zW(z)\le kz^2$ that agrees on the tail.

Apply [Wigren, Lemma 2, Fig. 4, equation (37) and Appendix (A.3)](https://www.diva-portal.org/smash/get/diva2%3A1869830/FULLTEXT01.pdf), [IET Control Theory & Applications (2016)](https://doi.org/10.1049/iet-cta.2015.0580), citing Vidyasagar's Theorem 6.7.63. If $u$ is eventually of one sign, then $(|u|)'\le-|u|$ almost everywhere after one more delay. Otherwise restart one delay after a sufficiently late zero, with a differentiable history. For $v(t)=u(t-\tau)$ use the causal input-output relation

$$
v=u_2+g*(u_1-W(v)),\quad u_1=0,\quad
g(t)=\mathbf 1_{t\ge\tau}e^{-(t-\tau)}.
$$

Here $u_2(t)=u(t-\tau)$ for $0\le t<\tau$ and $u_2(t)=e^{-(t-\tau)}u(0)$ thereafter. The pieces join continuously and $u_2(0)=0$, so $u_2$ and its causal weak derivative are square integrable. Both $g$ and $g'=\delta_\tau-g$ belong to Definition 4 of Wigren. The loop is well posed by steps. With the strict uniform frequency bound below, Lemma 2 gives $v\in L^2$. Its derivative is bounded on the tail, hence uniform continuity implies $v\to0$.

### Frequency inequality

Use $q=1/(1+tk^2)$ as Popov multiplier, with $t$ the upper delay. For transfer $e^{-\tau s}/(1+s)$ the required expression is

$$
1/k+\operatorname{Re}\left[(1+iq\omega)e^{-i\omega\tau}/(1+i\omega)\right].
$$

The modulus of the complex term decreases to $q<1/k$ and equals $1/k$ at $\omega=\sqrt V$, $V=(k^2-1)/(1-k^2 q^2)$. It thus suffices to prove strict positivity on $[0,\sqrt V]$, including the endpoint. Continuity and the strict tail limit give a uniform positive margin.

The phase magnitude $\omega\tau+\arctan\omega-\arctan(q\omega)$ is nonnegative and increases with delay. At $\tau=t$ it increases in frequency because $t>q$. The checks $t\sqrt V<\pi$ and

$$
(1+qV)t\,\operatorname{sinc}(t\sqrt V)+(1-q)\cos(t\sqrt V)>0
$$

put the final phase below $\pi$ since it is below $3\pi/2$ and has positive sine. Here $\operatorname{sinc}(x)=\sin(x)/x$ with value 1 at zero. The worst delay on this compact band is therefore $t$.

Multiply the frequency expression by $1+\omega^2$ and set $x=\omega^2/V$, $Z=t^2 V$. The result is

$$
(1+Vx)/k+(1+qVx)\cos\sqrt{Zx}
-(1-q)tVx\,\operatorname{sinc}\sqrt{Zx}.
$$

On this angle range use the cosine polynomial through degree 30 from below and the sine polynomial through degree 29 divided by its argument from above. For the phase test use sine through 31 from below. These bounds follow by alternating tails. The code clears denominators and checks the resulting lower polynomial on $[0,1]$ in Bernstein form. A power $x^i$ has degree-$d$ Bernstein coefficients $\binom ji/\binom di$ at indices $j\ge i$ and zero otherwise. The conversion scales by $d!$. A positive minimum coefficient suffices by the convex hull property. Otherwise midpoint de Casteljau subdivision with integer row sums scales both children by $2^d$ and covers both closed halves. The depth limit raises an error on an unresolved node.

## Geometry and exact arithmetic

Use the [LTT threshold](https://arxiv.org/abs/math/0112047) $L(c)=c\log((c^2+c)/(c^2+1))$. Strict gap membership means $e^{-\tau}<L(c)$ and $\tau<\tau_c(c)$.

For LOW, columns give the next right endpoint minus one in units of $10^{-14}$, the two delays in units of $10^{-9}$, $k$ in units of $10^{-15}$ and the sector trial in units of $10^{-9}$. MIDDLE gives the right endpoint in thousandths and delays in billionths. Each left endpoint equals the preceding right endpoint, starting at $1+10^{-10}$. For example the last MIDDLE rectangle is $[2.395,2.4]\times[0.796776482,0.797068255]$.

Through $2.4<1+\sqrt2$, both factors of $c\log(1+(c-1)/(c^2+1))$ increase. At the lower left the checker shows $e^{t_0}L(L_{\rm left})>1$ by the lower Taylor sum through degree 96 for the exponential and the alternating logarithm sum through 18. At the upper right it checks $0<t\sqrt{C^2-1}<\pi$ and $\cos(t\sqrt{C^2-1})>-1/C$. The Hopf delay decreases in $c$. For a rational lower bound on $\pi$, the program checks a positive lower sine sum at $3.14159$ and uses $3<\pi<4$.

For each large family put $B$ equal to its starting $c$ and $\lambda$ equal to the lower product, respectively $(50,1.52)$ and $(500,1.502)$. For $0<r=1/c\le1/B$,

$$
L(c)=\frac{\log(1+r)-\log(1+r^2)}r
\ge 1-\tfrac32 r+\tfrac13 r^2-\tfrac14 r^3,
\quad e^{-\lambda r}\le1-\lambda r+\tfrac12\lambda^2r^2.
$$

The checked inequality $\lambda-3/2>(\lambda^2/2-1/3+1/(4B))/B$ strictly separates these bounds. Also $c\tau_c(c)>\pi/2>S$. Consequently every closed rectangle with $c\ge B$ and $\lambda\le c\tau\le S$ passes both strict gap tests and lies in the verified strip.

For index $i$ starting at zero write $i=n j+k$ with $0\le k<n$, take $w=B2^j/n$, $l=(n+k)w$, and use

$$
[l,l+w]\times[\lambda/l,\lambda/l+A/w].
$$

The pairs $(n,A)$ are $(128,1/20000)$ and $(64,1/5000)$. The checker constructs every rectangle, verifies the two product corners and adjacency in $c$, and sums areas. All four families have disjoint interiors by their ordered horizontal intervals.

Finally, `g_floor` evaluates the degree-$n$ sum of $z\sum_{k\ge0}(1-rk)(az)^k/(k+1)!$ with a common integer denominator. Since $|1-rk|\le k+1$, $|z|\le7$, and $|az|\le D$, the absolute remainder is at most $14D^{n+1}/(n+1)!$ when $2D\le n+2$. The program checks this is below $1/Q$, $Q=10^{10}$, for $(D,n)=(2,22),(7,48)$. If $v$ is the floor of $Q$ times the partial sum then $(v-1)/Q\le G\le(v+2)/Q$. The case $a=1,r=0$ supplies $e^z-1$ for the other bounds. All roundings in the enclosure updates are outward. The exact area is independent of these rounding grids.
