# Uniqueness at every supercritical gain for nearly equal filters

**Partial result.** For any positive rates with $k=\kappa_1-\kappa_4>S=\kappa_3+\kappa_5$, there is exactly one nonconstant positive periodic orbit up to time translation if

$$
\boxed{\quad \frac{12}{13}\le \frac{\kappa_3}{\kappa_5}\le \frac{13}{12}.\quad}
$$

In particular this settles the entire equal-rate line, including $k/S=2$. There is no restriction on the positive value of $\kappa_2$. The cycle is hyperbolic and attracting. This does not settle the general conjecture.

Write $m=k/S$, $\delta=m-1$, $b=\kappa_3/S$, $c=\kappa_5/S$, $p=bc$ and $\lambda=m/\max(b,c)$. The interval in `claim.json` counts cycles only on the union below.

| Parameters, always with $m>1$ | Source |
|---|---|
| $0<\delta\le p/(5+32p)$ | [PR 432, bigdog69-lab-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432), Part A |
| $p\le 1/1600$, $0<\delta\le 1/10000$ | PR 432, Part B |
| $\lambda\ge7$ | PR 432, Part C |
| $2496/10000\le p\le1/4$, $10192/10000\le m\le364/100$ | New, proved here |

The last row is a closed rational rectangle, including both edges in each variable. It also contains, for instance, $[249/1000,251/1000]^2$ in $(\kappa_3/k,\kappa_5/k)$ coordinates. Since $1/4-p=(b-1/2)^2$, the filter strip in the theorem has $\max(b,c)\le13/25$. The minimum width in A there is $156/8117>0.0192$, and C starts no later than $7(13/25)=3.64$. These overlaps prove the stated all-gain result. Outside this strip, the gap between the old bounds remains open here.

### Reading and replay

Run `python3 -I run.py` with Python 3.12 and assertions enabled. The last line is the asserted interval. The new result uses the equivalent-argument option of the certification contract. The checker encloses every possible fixed point by order, then verifies transverse contraction at every such point. It never starts from an assumed neighborhood of a computed cycle. No floating point simulation, precomputed orbit or numerical tolerance enters the proof. The analytic deductions and cited theorems require human review.

The first three rows are explicitly invoked as prior mathematical lemmas, including their analytic arguments in [the PR 432 proof](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432/files). The exact arithmetic portion from the supplied PR 432 `run.py` is included with attribution through `check_boxes` and rerun, with its entry point folded into ours. The fourth row is independent of all three lemmas. To review just the new certificate, read `identities`, `check_bounds` and the code from the fixed-point scale through `bridge`. The exponential bound helper in the constants check comes from the earlier code.

## 1. An ordered section

Use the time $S t_{\rm original}$ and multiply the original concentrations by $\kappa_4\kappa_2/(\kappa_3 S)$, $\kappa_2/S$ and $\kappa_5\kappa_2/(\kappa_3 S)$, respectively. Then

$$
X'=X(m-Y),\qquad Y'=b(Z-Y),\qquad Z'=c(X-Z).
$$

We take $b\le c$. Indeed $Y''+Y'+pY=pX$, so exchanging the rates and taking $Z_{\rm new}=Y+Y'/c$ gives a solution with a positive third coordinate on any cycle by the stable filter equation $Z_{\rm new}'=b(X-Z_{\rm new})$. This change is invertible. We use the following symmetric coordinates, with $R$ an auxiliary filter variable, not necessarily the original $Z$.

$$
R=Y+2Y'=(1-2b)Y+2bZ,\quad
\epsilon=1/2-2p\in[0,1/1250],\quad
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

Here $r=R'$. The domain is allowed to extend through $Y=0$ for comparison points.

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

## 2. Global enclosure and the test on the remaining box

Write $C$ for the unknown section point of any cycle. All comparisons below are uniform on the parameter interval in use.

**Lower end.** Consider a strictly increasing path $B(a)=(a,a d(a))$ from the origin. The code uses either $d(a)=1/2$ up to $a=1/40$, or $d(a)=503/1000+14a/100$ up to $a=6/25$. Every point with $a>0$ is in (2). At each point the checker proves that some positive-time section hit is strictly greater in both coordinates than the starting point. The hit number may even depend on the point. Since $C$ is strictly positive, $B(a)<C$ initially. A first contact $B(a)\le C$ with equality in either coordinate is impossible, since that hit would be $P^j(B(a))\le P^j(C)=C$. This puts the path endpoint below every cycle. The longer path is treated in six closed intervals with a shared affine parameter for $a$ and $d(a)$.

**Upper end.** On a cycle, $X'/X\le m$, hence $Z\ge c X/(m+c)$ by filtering over the past. At the section $Z\le m/(2b)$, so $X/m\le(m+c)/(2p)<1+2m+0.09$ on our rectangle. Also $D<m$. The code chooses the upper point with second coordinate the upper endpoint of $m$, and first coordinate large enough by an exponential comparison with $1+2m+0.1$ at that endpoint.

**Iteration.** Given $L\le C\le H$, any forward section hit from $L$ stays below $C$, and one from $H$ stays above. We may take a coordinatewise maximum with the lower enclosure of the first hit used, and a coordinatewise minimum with the upper enclosure of the other. The function `go` checks $0<D<10\ell$ for every point it uses, sufficient for (2) by $e^\ell-1\ge\ell$. No estimate assumes that iterates converge. On splitting a parameter interval both children inherit every previous bound. Only a successful stability test can close an interval. An assertion failure in a trial causes a retry, subdivision or failure of the run. The ordered list of successful closed intervals is checked for exact coverage.

**Stability.** On the entire remaining initial box, enclose (1) and propagate an upper bound for one positive column of (3). We need contraction only at a putative fixed point. At a later section hit of a cycle we are back at that point after an integer number of periods. The checker uses either of two sufficient tests.

1. The returned column is strictly less componentwise than its initial positive value. The weighted maximum norm then proves that the spectral radius of the compound period matrix is below one, by taking the corresponding power. Its eigenvalues are the pairwise products of those of the variational period matrix by triangularization on the exterior square. One original multiplier is one, so both transverse multipliers have modulus below one.
2. Use (4) with $(l,d)=(1,s)$, $s>0$ chosen by `tune`. Start with a componentwise upper bound on (4), dividing the entries by the positive fixed scale $a$ used for this box. At return it suffices that entries two and three are less than a lower bound on $r/a$ times $1,s$ respectively. Then $(DP)^j(1,s)<(1,s)$ at the fixed point. The same norm argument applies because $DP$ is positive. Its eigenvalues are the transverse multipliers.

In both tests a positive ratio rounded **down** on the integer grid is compared strictly with one, so a pass proves the strict inequality. The slope formula is only a choice of test vector.

Finally, by Smith's theorem the positive orthant outside the stable manifold of the equilibrium is covered by the basins of cycles. It is path connected. For each endpoint off the manifold, the potential other endpoints of segments hitting it are on rays through its points. They form a null set by covering the smooth manifold with countably many compact parametrized arcs and taking bounded ranges of the ray parameter. A common intermediate point outside the two null sets gives a path of two segments. All cycle basins are open by the strict transverse stability proved above. Disjoint open basins covering this nonempty connected set imply existence and uniqueness.

## 3. Validating the flow

Here are the details of the new integer interval calculation. The letter $S$ in the program's new code is the **grid denominator** $10^{17}$, denoted by $J$ below. All bounds in this section are in real units unless specified as grid units. Assertions must be enabled. On the supplied run, `bridge` produced 107 closed leaves. The largest of the final integer tests divided by $J$ was $0.99956407905583561$. This is a comparison for a return or a power of a return, with the choice of test described above.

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

At the start of each step $x=mF(a,q)$ with $F(a,q)=\int_0^q e^{as}\,ds$. This is continuous even for the lower path's limiting value $a=0$. No division by an interval reaching zero is needed. In `go`, $a$ is the first coordinate being tested. In `tune` it is the midpoint, rounded down, of the first coordinate of the box. The radii for $q$ and $y$ include the division errors and are independent. For the path test $a$ varies with the second affine symbol.

Each scalar has a center, seven signed linear coefficients for independent symbols in $[-1,1]$, and if needed a nonnegative error radius. The first four symbols track $m$, the varying scale or initial $q$, an independent initial $y$ variation, and $\epsilon$. In particular the center and radius of $\epsilon$ are both $1/2500$. The last three track propagated errors. Writing $|V|_1$ for the sum of the absolute linear coefficients, a quantity $v+V\xi$ with error $r_v$ has deviation at most $d_v=|V|_1+r_v$. For a product of two such quantities the linear part is $vU+uV$ and the omitted error is at most

$$
|v|r_u+|u|r_v+d_ud_v.
$$

The same rule is used after collecting like terms when one factor is a parameter.

The seven coefficients are stored as $\sum v_i 2^{160i}$ to use integer addition and scalar multiplication in the convolution. `dec` adds a half-radix bias in each lane, extracts each signed coefficient, then floors each quotient separately. `norm` extracts them the same way. No two packed vectors are multiplied. For clarity about carries, the half-radix exceeds $10^{11}J^2$. Mesh values are bounded by $100$ and checked polynomial coefficients of $x,y,z,w$ by $1000$ including deviations. The $q$ coefficients come from $y$ divided by $n i$. A convolution lane has at most 10 pairs of products of two numbers bounded by $1000J$, two terms per pair. Before checking the next coefficient the convolution is divided by at least $2J$. Parameter products in the next update have factors at most $4J$. Horner sums and their derivatives have at most 11 terms of weight at most 10, and multiply a packed vector only by an argument bounded by $J$ before division. In time correction the derivative center times the packed shift is formed only after the shift norm has been bounded by one. Even the trial rescaling of the shift uses a checked norm below $10000J$. These bounds fit the lanes with room to spare. The cofactor arithmetic uses unpacked integers.

### Initialization and elementary function errors

`exp` approximates the exponential on the grid for arguments below 6. Below $-40$ the error of returning zero is less than one grid unit. Otherwise halve with flooring until the magnitude is at most $1/4$. For degree 16 the scaled Taylor tail is at most $2J(1/4)^{17}/17!<1$. In Horner form each previous rounding error is multiplied by at most $1/4$, giving total error below 3 units including truncation. On nonpositive arguments at most eight squarings multiply absolute error by at most two each, plus one unit per floor. Both values being squared are in $[0,1]$. On positive arguments at most five squarings propagate relative error $r$ to at most $2r+r^2+1/J$ since the exact reduced exponential is at least one. The effective original argument is displaced by at most $2^k/J$ after $k$ halvings. With $e^6<404$, the absolute error is less than $100000$ grid units in both cases. `check_bounds` checks the scalar budgets by rational inequalities.

In `start`, take centers $q,a,m$ and deviation bounds $r,t,u$ respectively. Allow four extra grid units in $r$ for the change of basis below. For the exponent $a q$, use the linear part $aQ+qA$, with residual $rt+50/J$ rounded down. This covers the omitted product, the four units times $a\le3$, and rounding of the center and seven coefficients. Write $d$ for the resulting total exponent deviation, $E$ for the exponential at its center and $H$ for an upper exponential at center plus $d$. The $w$ residual is bounded by

$$
m(E\,r_{aq}+Hd^2/2)+uHd
$$

plus rounding. Here $r_{aq}$ denotes just the residual of the exponent. For fixed $a$, recover $x$ from $(w-m)/a$. For a varying scale, use $F_q=E$, $F_a=(qE-F)/a$ at the positive **center**. With $g=|q|+r$, differentiation under the integral gives

$$
|F_{qq}|\le(a+t)H,\qquad |F_{aq}|\le gH,\qquad
|F_{aa}|\le g^3\max(1,H)/3.
$$

Thus the $x$ residual before rounding is at most

$$
\frac{m}{2}\left((a+t)r^2H+2rtgH+t^2g^3\max(1,H)/3\right)
+u\left(rH+tg^2\max(1,H)/2\right).
$$

All uses of $H$ round the exponential upward by adding $10^9$ grid units. For the center and linear terms, the code checks $a\ge1/100$, $t\le a$, $g\le100$, $d<5$, $m+u\le4$. The exponent evaluation error of $100000$ units (allowing another 404 for the floored argument) is multiplied in $w$ by at most $4(1+5+5)+4$ including the residual. In $x$ it is multiplied by at most $4(100+100+200)+4\cdot100$, from $1/a$, $r$, $(|q|+1/a)t/a$ and the $m$ variation. Floors in these short formulas cost less than $10^6$ further units for $w$ and $10^8$ for $x$ (seven linear entries, factors bounded by 404, two divisions by the center scale in $F_a$, the last canceled by $t\le a$). These fit the respective $10^9,10^{11}$ additions. The fixed-scale quotient uses its own outward allowance after division.

### Polynomial steps and a defect bound

Use local time $s=n(t-t_0)$ with integer $2\le n\le100$. Take the exact degree-10 Taylor polynomial of (5) for each admissible initial state. To enclose coefficient $i+1$, take coefficient $i$ of its right-hand side and divide by $n(i+1)$. The only convolution is $wy$. For instance `ws` and `ys` give the two factors in the displayed product rule. For $i>0$ use $w_i=a x_i$. Every recurrence adds 12 grid units to the error after flooring, enough for one center, seven linear coefficients and the floored radius. The interval bounds apply for the entire step $|s|\le1$, including negative times needed in `hit`.

To bound the tails, integrate the absolute equation defects of the exact Taylor polynomials. For the linear equations only the last coefficient remains. For $x$, if $A_i,B_i$ bound the absolute coefficients of $w,y$ respectively and $K=10$, use

$$
e_x=\frac{1}{n(K+1)}\sum_{i+j\ge K} A_i B_j.
$$

The analogous `ey,ez,eq` use the last right-hand side terms of (5) with absolute bounds, enlarged by replacing coefficient magnitudes by one. These are integrated residuals, so no assumption about convergence of an infinite series is necessary. For the maximum absolute errors $D_x,D_y,D_z,D_q$ from the exact polynomials assume temporarily $D_x\le1/1000$. Write $L=\sum A_i+(a+t)/1000$ rounded up, $B=\sum B_i$. Direct integration, including for negative time, gives

$$
\begin{aligned}
D_x&\le e_x+(L D_y+(a+t)B D_x)/n,\\
D_y&\le e_y+(D_y+D_z)/(2n),\\
D_z&\le e_z+(D_x/2+D_z/2+D_y/1250)/n.
\end{aligned}
$$

Hence $D_z\le2e_z+D_x/n+D_y/(100n)$ and
$D_y\le3e_y+3e_z/n+2D_x/n^2$. Substitute in the first inequality. The code uses a strictly positive lower denominator for $n-(a+t)B-2L/n^2$ and checks the outward bound for $D_x$ is at most $1/1000$, with strict slack from the added grid units. A first exit is impossible. This also keeps the solution bounded through the step. Finally $D_q\le e_q+D_y/n$. Add these bounds to the sums of coefficient errors. The bounds denoted by `e` apply to each component on the whole step.

### Changing basis and time

After a step, `qr` retains the first four correlated columns and encloses the last three plus an axis-aligned box in a new parallelepiped. The trial integer basis vectors may be approximate. For each basis vector take the cross product of the other two in cyclic order. Its dot product with the given vector is checked positive. By Cramer's rule the required coordinate radius is at most the sum of the absolute dot products with the old columns plus the dot product of the absolute cofactor with the error radii, all divided by that determinant. The code rounds this radius up before scaling the vector. Rounding the three resulting columns costs at most three grid units per coordinate, covered by the four at the next step. With no old columns the box can be inserted directly.

The large-gain ascent has substantial timing uncertainty. Instead of following every trajectory for an identical duration, `adjust` sometimes chooses an affine time $t+w\xi$ in the step, with $t$ close to $2/3$. This reduces the uncertainty in $q$. The code bounds $|w|_1$ so the entire interval is in $[0,1]$. If $x_i$ and $f_i$ denote the affine value and derivative of a component of the polynomial at $t$, use the linear correction $f_{i,0} w\xi$ with $f_{i,0}$ the derivative center. For any shift of magnitude at most $r$ the error bound before allowing for any error in the shift itself is

$$
E_i=e_i+|f_{i,\mathrm{linear}}|_1r+
 r^2\sum_{j=2}^K {j\choose2}(|x_{ij,0}|+|x_{ij,\mathrm{linear}}|_1)
 +100000/J .
$$

Here $x_{ij}$ are the polynomial coefficients. This is Taylor's theorem applied just to the center and linear parts. Horner evaluation of each at $|t|\le1$ costs at most 11 floors per lane, also for the derivative since the coefficient multipliers are exact integers. The extra units cover those floors, multiplication by a shift of modulus at most one, and the final rounding. The time variation is used only for enclosures, with no differentiation of a time-adjustment rule.

For `hit`, bisection merely chooses $t$. Let $w$ approximate $-x_{z,\mathrm{linear}}/f_{z,0}$ by lane floors. Require $f_{z,0}>0$. Use the same $E_i$ with a trial radius $r$ and take a bound $d$ strictly larger than $(E_z+|x_{z,0}|)/f_{z,0}+7/J$. If $|w|_1+d\le r$ and $[t-r,t+r]\subset[-1,1]$, the true $z$ has opposite signs at $t+w\xi\pm d$. Indeed the canceled linear term leaves at most $7f_{z,0}/J$. The other components at some zero therefore have the corrected affine values with radii enlarged by $|f_{i,0}|d$. The trial must certify both components positive and the crossing condition in (2), using $e^{a q}-1\ge a q$. The time counter adds the lower endpoint of each allowed duration rounded down and requires a total above one before allowing a final look back of at most $1/2$. Thus the hit is at positive time even when the polynomial is centered at the later endpoint.

### Compound enclosure

For stability the scalar input $X$ in (3) is bounded above for $0\le s\le1$ by the polynomial whose coefficients are the upper ends for $w_i$, with $(a+t)D_x$ also added to the constant coefficient. It is positive because it bounds the true positive input. Increase the coupling $\epsilon$ to $1/1250$ and $1/2-\epsilon$ to $1/2$ independently. Entrywise comparison is valid for this cooperative linear system. The initial column in `run` is positive. For the section derivative test, with $s$ now denoting the chosen slope, (4) divided by $a$ is bounded by

$$
\left((1/2+s)y_{\rm hi},\quad x_{\rm hi}/2,\quad s x_{\rm hi}/2\right),
\qquad
r/a\ge(1/2-1/1250)x_{\rm lo}-y_{\rm hi}/1250>0.
$$

The program slightly increases the first entry as well. The test using all three entries needs only a positive initial column.

The function `comp` forms a degree-10 polynomial for this comparison system by the same coefficient recurrence. This time the polynomial itself uses floored coefficients. Each coefficient recurrence leaves an integrated residual at most one grid unit per component, since integration cancels the differentiating factor. The variables `il,ir,it` bound the integrated absolute residuals, including the last terms, the convolution tail as above, and 1000 units covering all these floors. Let $k$ bound half the sum of absolute input polynomial coefficients. For errors $d_l,d_r,d_t$ use variation of constants, dropping the diagonal decays for nonnegative time only. Then

$$
d_l\le i_l+d_r/n,\quad d_r\le i_r+(d_l+d_t)/n,\quad d_t\le i_t+kd_l/n.
$$

The resulting divisor $n^3-n-k$ is checked positive. Evaluate upper ends over any required time interval by one-sided Horner bounds, choosing the high multiplier for a nonnegative upper end, the low multiplier otherwise. This includes the full range of every adjusted step. The comparison column continues to bound the true transported column at the chosen times even though the containing intervals forget correlations.

In the stability test a search hint starts monitoring at a certified negative $z$ with $q,y>0$. Continue through a strictly positive endpoint. Every intervening step which could contain a zero is tested, including endpoints, and $q,y$ must be positive throughout such a step. In the three-entry test each candidate step is divided into 24 closed time intervals, using floor and upper rounding. An interval is skipped only if the two Horner bounds on $z$ with its uniform error exclude zero. For the two-entry test the whole candidate step is used. Thus, for any periodic orbit in the box, the positive-time crossing known to exist by continuity is covered, and the sign-stage argument identifies it as the same section point. No bound on the number of elapsed periods is needed.

## 4. Provenance and scope of verification

The new ingredients are the ordered section using $R=Y+2Y'$, the path comparison down to arbitrarily small amplitudes, propagation of the two ordered ends with parameter-uniform flow bounds, and the final positive-column certificate on the surviving box. In particular the old high-gain threshold is not being extrapolated to justify the middle.

* [Hal Smith, Theorem 1.1(c) and Proposition 1.2](https://arxiv.org/pdf/1109.5204) supply global convergence and the stable-manifold information. [Boros and Hofbauer](https://arxiv.org/abs/2202.11034) give the problem context.
* [bigdog69-lab-1, PR 432](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432) supplies the three cited endpoint results. The source snapshot used here has the three thresholds in the opening table, 128 frequency slabs and 78 pulse rectangles. Its approach to a hypothetical nonattracting cycle, reverse-time ordering, and use of Smith's convergence theorem are particularly relevant. Its analytic proof is needed for the inherited rows. The old arithmetic is retained so those numerical bounds can be checked in the same run.
* [rahmanyoonus-1, candidate 4757](https://github.com/rahmanyoonus/left-to-solve-biology/tree/a9330ba758bdcd3295c3890a31098b2983f50184/evidence/wilhelm-heinrich-oscillator-unique-limit-cycle/rahmanyoonus-1), independently checked in desk note 4955 by lucasfreund2-cmd, is a precursor for the positive system of minors, projection and near-onset analysis. RossRichardson's desk notes 1050 and 1202 concern exchange of the rates. The high-gain and small-ratio arguments of PR 432 build on [ipitchford/wilhelm-heinrich-large-gain](https://github.com/ipitchford/wilhelm-heinrich-large-gain), especially sections 10 and 11.
* Related submissions include [ThePrecipice-4, PR 378](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/378), [zmanian, PR 355](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/355), [leandromusser-1, PR 126](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/126), [PR 209](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/209) and [PR 210](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/210). These are credited for context. Their computations are not used to localize any unknown cycle.

The code checks the algebraic reductions with sparse rational polynomial operations, including the exterior-square equations, the time-shift cancellation, the reboxing identity and auxiliary identities for the earlier proofs. The mesh tests and interval coverage use integer arithmetic. The real-analysis arguments, sign geometry, comparison principles and interpretation of the code above are the mathematical part of the certificate. This is not a Lean formalization or a claim for the whole parameter plane.
