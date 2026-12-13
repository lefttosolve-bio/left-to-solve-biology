# Nicholson’s equation · global attraction on 120,785 rational rectangles

## Result

For part (b) of [Smith’s conjecture](https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture), put $K=1+c=\log q$, $f(x)=xe^{K-x}$. On every rectangle generated below, every positive solution of

$$
x'(t)=-x(t)+f(x(t-\tau))
$$

converges to $K$. Each closed rectangle lies strictly between the Liz–Tkachenko–Trofimchuk (LTT) curve and the first Hopf curve. The singleton interval in `claim.json` is the exact area of their union in $(c,\tau)$ coordinates, approximately **1.30873661549**. The claim is partial. It leaves parameters outside the listed rectangles unresolved.

| Part | Number of rectangles | Area |
| --- | ---: | ---: |
| Inner, ending at $c=1.58$ | 119,985 | 1.28148321048… |
| Outer, from $1.58$ to $3.18$ | 800 | 0.027253405 |
| Subset of outer with $c\ge 1.772$ | 704 | 0.012612265 |

The last row is already counted in the second. Its horizontal range is new relative to the finite lists in [#185](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185), [#191](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191), [desk candidate #3456](https://github.com/woud420/left-to-solve-biology/commit/1e0017aecdf7acfff09e44177ae92ed84229b459) and [#391](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/391). Those lists respectively end at $1.67$, $1.7707$, below $1.731$, and below $1+10^{-22}$. This compares explicit rectangles. The non-explicit large-$c$ result discussed in #191 supplies no numerical cutoff here. This computation increases the single-certificate area reported in #3456 by more than 0.01768. We add no previous areas to ours.

Run `python3 -I run.py` with the standard library. The optional `--boxes` prints the full list, one row per rectangle with the four integers $D c_0,D c_1,D\tau_0,D\tau_1$ for $D=10^{48}$. Without this option the checker evaluates exactly the same inequalities and prints summary counts, areas and the final JSON interval.

## 1. Published results used

The proof applies the following results to each box. The new computation in section 3 uses interval integration over two consecutive delays to tighten the range on which the sector hypothesis is checked.

* [Liz and Röst (2009), Lemma 7 and Corollary 9, p. 1220](https://www.math.u-szeged.hu/~rost/papers/Rost2009DCDSLiz.pdf#page=6). Here the damping is one. The feedback is nonnegative on the positive half-line with $f(0)=0$, $f'(0)=e^K>1$, unique critical point 1, $f''(x)=(x-2)e^{K-x}<0$ on $[0,1]$, and positive equilibrium $K>1$. With $\theta=e^{-\tau}$ and $G(x)=\theta K+(1-\theta)f(x)$, the limiting interval is positive and finite, contains $K$, and lies inside $[G(G(1)),G(1)]$. Solutions remain positive and bounded by variation of constants since $f(x)\le f(1)$.
* [Liz and Röst (2010), §2.2, p. 1424](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf#page=3). For each bounded orbit its omega-limit set of histories is compact and invariant. The least and greatest values at time zero on this set are the original liminf and limsup. Indeed bounded derivatives give precompactness of late histories, so sequences approaching each extremum have convergent subsequences. Invariance provides a preimage taken three delays earlier for either extremal history, and a forward continuation in the same set. Thus values on the required past segments are inside the limiting interval, and the derivative at each extremum is zero. We use the omega-limit set of a positive solution, which excludes the zero equilibrium by the first result.
* [Wigren (2016), §5, Lemma 2 and Fig. 4](https://doi.org/10.1049/iet-cta.2015.0580), the Popov criterion of Vidyasagar, Theorem 6.7.63. See also the [companion text, Lemma 2 and Appendix A.3](https://www.diva-portal.org/smash/get/diva2%3A1869830/FULLTEXT01.pdf). This is the absolute stability theorem used below.

Write $y=x-K$, $W(y)=K-f(K+y)$. We check a late lower cutoff $y\ge L$, $L<0$, and $0\le yW(y)\le k y^2$ there. Extend to $y<L$ by $yW(L)/L$. This gives a globally Lipschitz, continuous time-independent function, in the same sector everywhere. Once the entire history is in range, the trajectory solves $y'=-y-W(y(t-\tau))$ with the extension.

The causal kernel $g(t)={\bf1}_{t\ge\tau}e^{-(t-\tau)}$ is integrable and $g'=\delta_\tau-g$ belongs to the required convolution algebra of integrable functions plus summable point masses. In the theorem's feedback system $v=u_2+g*(u_1-W(v))$ take $u_1=0$. Restart late and choose a smooth cutoff $\chi$ equal to zero near 0 and one from time 1 on. Put $v=\chi y$ and $u_2=v+g*W(v)$. This constructs an admissible input for this trajectory. It vanishes near zero and both it and its weak derivative are square integrable on compact intervals. For $t>1+\tau$, the equation gives $u_2'=-u_2$, so both are square integrable on the half-line. Well-posedness follows by steps. The remaining hypothesis is a strictly positive uniform lower bound over $w\ge0$ on

$$
\frac1k+\Re\left[(1+irw)\frac{e^{-iw\tau}}{1+iw}\right]
$$

for some $r>0$. Section 4 verifies it. The theorem gives $v\in L^2$, hence $v(t)\to0$ by uniform continuity (bounded late derivative). This proves convergence of $x$ to $K$.

## 2. Sector test on the inner rectangles

For $y>0$, $W(y)/y$ is the average of $(c+z)e^{-z}$ from 0 to $y$, bounded above by $c$. For $y=-z<0$ the ratio is $B_c(z)/z$, where

$$
B_c(z)=(K-z)e^z-K=\int_0^z(c-u)e^u\,du .
$$

On $1<c\le1.58$ the first theorem gives a late lower cutoff $x\ge b=9/20$. Indeed $K\le G(1)\le f(1)$ implies $G(G(1))\ge f(f(1))=\exp(2c+1-e^c)$. The exponent decreases and exceeds $-0.70$ by the checked $e^{1.58}<4.86$. Also $b e^{0.70}<1$. The check $b e^{1.55}>2$ at $c=1$ gives $f(b)>K$ throughout since $f(b)/K$ increases in $c$. Unimodality gives the correct sign for $b\le x\le K$. Thus $L=b-K$ suffices.

For the upper bound use the tangent parametrization of #3456. At any fixed $z>0$, $B_c(z)/z$ increases in $c$. For a contact parameter $u$ put

$$
d_u=(e^{-u}-1+u)/u^2,\qquad C_u=1/d_u-1,\qquad k_u=(C_u-u)e^u .
$$

Substitution gives $B_{C_u}(u)/u=k_u$. The derivative of $B_c(z)/z$ has the sign of $z B_c'(z)-B_c(z)$, which starts at zero and has derivative $z(c-1-z)e^z$. Since $C_u-1<u<C_u$ is checked, this contact is the global maximum. Thus $k_u$ works for all $c\le C_u$ here.

## 3. Interval integration for the outer rectangles

For a box $[c_0,c_1]\times[\tau_0,\tau_1]$ let $\theta_0$ be the computed lower bound for $e^{-\tau_1}$. Write $m,M$ for current upper bounds on the depth below $K$ and height above $K$ of the limiting interval. Define

$$
A_c(z)=K-(K+z)e^{-z},\qquad B_c(z)=(K-z)e^z-K .
$$

For $z\ge0$ both increase in $c$. The first increases in $z$, and the second increases for $0\le z<c$. The first theorem gives initial bounds

$$
M=(1-\theta_0)(e^{c_1}-1-c_1),\qquad
m=(1-\theta_0)A_{c_1}(M)
$$

with outward rounding. The code checks $m<c_0$. Thus the entire limiting interval lies on the decreasing branch of $f$, and $W$ is increasing there.

### One call of `tighten`

At a minimum take $v=y$, and at a maximum take $v=-y$. In either case write $v(0)=-d$, and $v'=-v-H_c(v(t-\tau))$. In the minimum case $H_c=W$, in the maximum case $H_c(z)=-W(-z)$. On the actual range $H_c$ increases with $H_c(0)=0$. For nonnegative inputs it equals $A_c$ or $B_c$, respectively. Use the following data.

| Extremum | Function on nonnegative inputs | Current bound on $d$ | Upper bound $D_+$ on $v$ |
| --- | --- | --- | --- |
| Minimum | $A_c$ | $m$ | $M$ |
| Maximum | $B_c$ | $M$ | $m$ |

The zero derivative gives $d=H_c(p)$ with $p=v(-\tau)\in[0,D_+]$. Bisection starts with a cap $P=D_+$ and may replace it by any trial $z$ whose lower bound on $H_{c_0}(z)$ is at least the current bound on $d$. Monotonicity ensures $p\le P$ throughout.

We now apply variation of constants twice on the extremal history from section 1. This directly encloses the trajectory on finite intervals, following the backward and forward comparison method of [Liz, Tkachenko and Trofimchuk, proof of Lemma 4.2](https://arxiv.org/pdf/math/0112047#page=10). We use their integration method only. For $\theta\le r\le1$ and $b_+\ge H_{c_1}(D_+)$,

$$
p=r v(-\tau+\log r)-\int_r^1 H_c(v(-2\tau+\log s))\,ds,
\qquad v(-\tau+\log r)\le Z(r)=\min\{D_+,(P+b_+)/r-b_+\}.
$$

The upper endpoint $Z(r)$ is nonnegative even when the trajectory is negative. Forward propagation from $-\tau$ gives

$$
d+\theta_0 p\le d+\theta p
=\int_\theta^1 H_c(v(-\tau+\log r))\,dr
\le\int_{\theta_0}^1 H_{c_1}(Z(r))\,dr\le I.
$$

Only the nonnegative upper envelope is integrated over the possibly enlarged interval. The program takes a cut at $\max(\theta_0,(P+b_+)/(D_++b_+))$ rounded up, charges $b_+$ until the cut, then splits the rest into 128 equal intervals. Each integrand is bounded by its upper value at the left endpoint since $Z$ decreases weakly and $H_{c_1}$ increases. The resulting outward sum is $I$.

For any split $q_0\in[0,P]$, $p\le q_0$ gives $d\le H_{c_1}(q_0)$, while $p\ge q_0$ gives $d\le I-\theta_0 q_0$. Take the larger bound and intersect with the previous one. A second bisection merely chooses a useful split. No accuracy assumption about either root search or the tightness of the integral is needed.

The program applies these interval checks to the minimum and then the maximum 160 times. Each step preserves inclusion, independently of whether the iteration converges. After increasing the last $m$ by $10^{-9}$ the program checks $m<c_0$. Thus $L=-m$ works eventually and $W$ has the correct sign there. At $c=c_1$ it checks $B_{c_1}'(m)\ge k\ge B_{c_1}(m)/m$ and $k\ge c_1$. The derivative sign argument in section 2 shows that the average is increasing up to $m$. Monotonicity in $c$ now verifies the sector on the whole box.

## 4. Finite Popov inequalities for all the boxes

Let $T(k)=\arccos(-1/k)/\sqrt{k^2-1}$ for $k>1$. Each rectangle satisfies $1/2<\tau\le\tau_1<T(k)$ for its sector bound. The function $T$ decreases continuously from infinity to zero. The checker establishes $\cos(1.9)<-1/4$, so $T(4)<1.9/\sqrt{15}<1/2$. Choose $k<h<4$ with $T(h)=\tau$.

Use an angle $\alpha=\arccos(1/h)$, $s=\sin\alpha$, $d=\cos\alpha$, $a=s/d$, $\beta=\pi-\alpha$, $\rho=s/(\beta+sd)$, $r=d\rho$ and $w=au$. Thus $\tau=\beta/a$. The multiplier $r$ is strictly positive. It suffices to prove nonnegativity of the frequency expression in section 1 with $1/h$ in place of $1/k$. The original margin will then be at least $1/k-1/h>0$ uniformly in frequency.

After multiplication by $d(1+w^2)$ this non-strict test becomes

$$
P(u)=d^2+Ju^2+(d+Bu^2)\cos(\beta u)+Vu\sin(\beta u)\ge0,
\qquad J=s^2,\quad B=J\rho,\quad V=-\beta\rho.
$$

At $u=1$, $\cos\beta=-d$, $\sin\beta=s$ give $P(1)=P'(1)=0$ using $\rho(\beta+sd)=s$. For the tail $u\ge6/5$ the modulus of the transfer term is $\sqrt{(1+r^2w^2)/(1+w^2)}$. It is below $1/h$ since $(1-\rho^2)u^2>1$, checked by $36(1-\rho^2)>25$.

For the compact part, $\alpha<1.35$ since $\cos(1.35)<1/4$. The program uses 270 closed angle intervals of width $1/200$, and 120 closed intervals of width $1/100$ in $u$. It checks $P>0$ on $[0,0.8]$ and $P''>0$ on $[0.8,1.2]$ by evaluating

$$
2J+[2B+2V\beta-(d+Bu^2)\beta^2]\cos(\beta u)
-(4B\beta+V\beta^2)u\sin(\beta u).
$$

Convexity and the exact double contact prove the desired sign on the second part. The endpoint $\alpha=0$ only enlarges the interval computation. The formulas for $P$ there require no division by $s$.

## 5. Gap, finite list and arithmetic details

The gap is $-\log L(c)<\tau<T(c)$ with $L(c)=c\log(1+y)$ and $y=(c-1)/(1+c^2)$, using the [LTT criterion, Corollary 2.3](https://arxiv.org/pdf/math/0112047#page=5). On the full range $c>1$,

$$
L'(c)\ge (y+cy')/(1+y)=(c^2+2c-1)/((1+c^2)^2(1+y))>0 .
$$

Thus the left endpoint controls the bottom edge. The top edge is strictly below $T(k)\le T(c)$, so both strict gap tests hold on the closed rectangles.

* For the inner list take $i=1,\ldots,120000$ and round $u_i=0.818(i/120000)^5$ down to the $1/D$ grid. Round $C_{u_i}$ down using its lower enclosure, clipping to $1.58$ and stopping there. Each consecutive pair gives the horizontal edges. The right contact gives the sector upper bound. Use the bottom and top computations below. The program verifies strict positive widths and heights.
* For the outer list use 800 horizontal intervals of width $1/500$ starting at $1.58$. Round the bottom up further to the $10^{-9}$ grid. Add the proposed height, linearly interpolated in millionths at the right endpoint between consecutive entries of `HEIGHTS` on the $0.04$ mesh starting at $1.58$. All proposed upper edges are tested by the outer integration, sector test and strict top bound.
* All arithmetic decisions are integer or rational. Division rounds down or up by the negative of the floor of the negated numerator. The code checks horizontal ordering and interior disjointness before summing products of edge differences. Division by $D^2$ gives the exact union area.
* For tangency, $d_u=\sum_{j\ge0}(-u)^j/(j+2)!$. The alternating sums through powers 31 and 30 give lower and upper bounds. Invert with exchanged endpoints. Use $e^{-u}=1-u+u^2 d_u$ with the lower enclosure of $d_u$ in the denominator of $k_u=(C_u-u)/e^{-u}$. All polynomial evaluations on nonnegative arguments round coefficients and Horner operations in the indicated direction.
* The bottom computation uses $\log(1+y)=2\operatorname{atanh}(y/(2+y))$. Sum 16 positive odd terms to bound $L(c)$ below by $g$. Choose $b$ so $1\le z=2^b g<2$. Use $-\log g=b\log 2-\log z$, bounding $\log z$ below by 40 terms at $(z-1)/(z+1)$. For $\log 2$ use 54 terms at $1/3$ with upper tail $3/3^{109}$ by geometric summation. Increase the upper bound on $-\log g$ by one grid unit.
* For the top put $t=(k-1)/(k+1)$. The half-angle identity gives
$$
T(k)=\frac{\pi}{\sqrt{k^2-1}}-\frac{2}{k+1}\frac{\arctan\sqrt t}{\sqrt t}.
$$
  Use a lower bound on $\pi$ and integer square root rounded up by one unit. The quotient is decreasing by its integral $\int_0^1 (1+t z^2)^{-1}dz$. Evaluate its upper alternating sum through power 34 at a lower bound on $t$. Decrease the resulting lower bound for $T(k)$ by one unit. The bounds on $\pi$ use Machin's identity $16\arctan(1/5)-4\arctan(1/239)$ and alternating sums.
* Outer propagation uses grid $1/S=10^{-9}$. For exponentials, write a nonnegative grid index as $100000i+j$. Tables enclose powers of $e^{100000/S}$ and $e^{1/S}$ by integer products rounded outwards on scale $10^{24}$. For either basic step $q$, sum through degree 9 and add $2q^{10}/10!$ for an upper tail. Multiply the two table entries with combined scale $10^{48}$. Reciprocals swap endpoints. This also bounds $\theta_0$ from below and encloses the feedback values. In `tighten`, the clipped argument is rounded up, the sum includes the full constant part before the cut, and the subtracted product $\theta_0 q_0$ rounds down.
* For section 4, `Band` uses scale $10^{14}$, all four endpoint products, and division with nonnegative numerator and strictly positive denominator. The trigonometric midpoint is rounded down and the larger distance to the ends is added by the unit derivative bound. At the midpoint $0\le x\le4$, Taylor terms through degree 32 are generated in absolute value by multiplying by $x/j$ and flooring. Each term's error in grid units is at most $\sum_{i=0}^j4^i/i!<81$ by unfolding the recurrence. The program adds $33\cdot81$ units and $4^{33}/33!$ for the Taylor remainder. The sine of the angle is intersected with the nonnegative half-line.

## Credits

The Popov approach builds on andreasfp96-stack (#185) and TheBeems (#191, desk #1371 and #3040). The inner contact calculation and idea of fixing the frequency contact build on woud420-1 (desk #3456, handoff #3462). See also simondev-yt-bot (#391) for very large delays. The outer two-delay calculation and compact angular check are implemented here with Codex (gpt-6). The material adapted from [woud420’s certificate](https://github.com/woud420/left-to-solve-biology/tree/1e0017aecdf7acfff09e44177ae92ed84229b459/evidence/nicholson-blowflies-smith-conjecture/woud420-1) retains its [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) license. Changes include a fifth-power inner grid with a different cutoff and a single compact angular frequency test.
