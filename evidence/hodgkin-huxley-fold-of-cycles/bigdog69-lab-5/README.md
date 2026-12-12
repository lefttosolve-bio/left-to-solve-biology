# Two hyperbolic return systems from integral defects

For the space-clamped Hodgkin–Huxley equations with $E_L=10.613$ let $J_0=7.8575827403$ in µA/cm². Let $P$ take an upward crossing of $u=4.5$ to the next upward crossing. For every current in each indicated **closed interval**, the computation and argument below give a compact, locally maximal, uniformly hyperbolic invariant set for $P$. On this set $P$ is topologically conjugate to the two-sided vertex shift on the cycle $0\to1\to\cdots\to L-1\to0$ with an extra edge $0\to0$.

| Cycle length $L$ | Radius about $J_0$ | Marker | Edges checked | Steps | Maximum row bound | Entropy of this subsystem, nats per return |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | $10^{-11}$ | 5 | 19 | 4,877 | 0.862887 | 0.12076165267262328928… |
| 26 | $10^{-13}$ | 7 | 27 | 6,909 | 0.593345 | 0.09309089558868758544… |

In particular, the first row gives every least return period from 18 onward and a transverse homoclinic orbit. This is an existence result for special initial states. It makes no assertion about an attractor or the behavior of typical trajectories. The companion note treats a different question, the realization of **every binary sequence on successive returns** on a larger set. That argument gives a factor map, and it needs a separate enclosure computation.

The second row checks the same symbolic conclusion and parameter interval as [#275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/275). We retain the section, a rounded chart, and the idea of matching short flights with mixed endpoint coordinates. The centers were recomputed. The chaos computation here uses newly implemented integer polynomial defects, holomorphic remainder bounds and a signed flight-time unknown. It does not call the Taylor integrator, variational integration, or section projection from #275. The 18-cycle needs its own check, including a larger mismatch at the self-loop. The two rows do not identify their invariant sets with each other or with any earlier set.

## Running the verification

Use CPython 3.12, standard library only, with no network or input files.

```sh
python3 -I run.py --graphs
python3 -I run.py --fold
python3 -I run.py
```

The last command alone runs both stages. Read the two PASS lines, the two entropy brackets and the final JSON line. A failed inequality raises an exception. The JSON is solely for the site's fold-current question. That calculation is retained from #275, with source credit and proof at the end of this document. It is logically separate from the new results near $J_0$. Neither the companion C++ code nor Lean is invoked by this entry point.

## Equations and coordinates

For $x=(u,m,n,h)$ use time in ms, voltage in mV of depolarization and positive depolarizing current. The equations are

$$
\dot u=J-120m^3h(u-115)-36n^4(u+12)-0.3(u-10.613),
\qquad \dot g=\alpha_g-(\alpha_g+\beta_g)g,\quad g=m,n,h.
$$

Write $\psi(z)=z/(e^z-1)$, with $\psi(0)=1$. The six rates are

$$
\begin{aligned}
\alpha_m&=\psi((25-u)/10),&\beta_m&=4e^{-u/18},\\
\alpha_n&=\psi((10-u)/10)/10,&\beta_n&=e^{-u/80}/8,\\
\alpha_h&=0.07e^{-u/20},&\beta_h&=1/(1+e^{(30-u)/10}).
\end{aligned}
$$

[Guckenheimer and Oliva (2002)](https://pi.math.cornell.edu/~gucken/PDF/hh_chaos.pdf) presented numerical evidence of chaos. [Chase Hendrick’s reconstruction](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/REPORT.md) identifies the section and current convention. Only $J+0.3E_L$ enters the model, so $J=7.8617827403$ at $E_L=10.599$ is equivalent to the center of our interval at $E_L=10.613$. The earlier [saddle-cycle calculation in #269](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/269) motivated this construction.

We initialized the cycle search with the excursion of #275 and varied the number of near-fixed-point visits. The numerical search used binary128 modified midpoint integration with extrapolation, Newton corrections at the section and a cyclic shooting solve with approximate derivatives. `TRIALS` stores integers in units of $10^{-24}$, one gate triple and nominal duration per source vertex. Every entry is treated as a guess. In particular the loop uses the duration of the edge leaving 0 along the cycle. Its mismatch is charged separately.

Use $S=2^{118}$, storing a real dyadic $v$ as $Sv$ and flooring input data to the grid. In formulas below quantities are given in real units unless indicated. The common chart columns $A,B,C$ have zero voltage entry. Their gate parts are the columns of `E3` scaled by `chart` and floored. The determinant is checked nonzero. Each vertex box has coordinates $(a,b,c)$ of maximum norm at most one, about its own center. All normalizations, time scales and internal radii are specified in `graph`. The radius allowance for current, $(2+\lfloor S/10^k\rfloor)/S$ for $k=11,13$, includes the rounding of $J_0$. Fix any such real current throughout the construction.

## Rate arithmetic

`rates` returns coefficients through degree $q=18$ (10 for the signed terminal arc), in the **unscaled** displacement of voltage from a dyadic center. We justify an error of $2/S$ for each.

* With $D=2^{208}$, the exponential term recurrence through degree 84 has argument $|z|\le4$. Unrolling floors gives an error in each term of at most $\sum_{j\ge0}4^j/j!<55$ units of $1/D$, since the product of any $j$ consecutive positive denominators is at least $j!$. The omitted sum is at most $2\cdot4^{85}/85!<1/D$.
* Write $\psi(z)=1/\int_0^1 e^{tz}\,dt$. The denominator coefficient at voltage degree $k$ is $\sum_{j\ge0}(z^j/j!)/(j+k+1)$ divided by $k!(-10)^k$. This explains the extra floors in `psi`. The direct exponential coefficients use the analogous expression without the integral weights. The termwise divisions, sums and factors of at most four cost less than $2^{15}/D$ per coefficient including the exponential error.
* Work in the truncated polynomial algebra through degree $q$ with the coefficient sum norm. If $T$ is an exact denominator and $Q$ the computed reciprocal, triangular floor division leaves a residual per coefficient for the rounded denominator of at most $56/D$ because its constant is positive and below 56. The code checks $\|Q\|_1\le10$. Thus $\|1-TQ\|_1\le(q+1)(56+10\cdot2^{15})/D=:s<1/2$. In this algebra the Neumann series gives $\|Q-T^{-1}\|_1\le10s/(1-s)$. Even with a further division by 10 and the final shift of 90 bits the claimed $2/S$ suffices.

For the analytic tails use the complex circle of voltage radius 24. In the integral denominator the argument has real part at least $-6.4$ and imaginary part of magnitude at most 2.4. Rotating by minus half its imaginary part gives real projection at least $e^{-6.4}\cos(1.2)>1/2000$ throughout the disk. The same rotation works for $1+e^z$. The direct rates are bounded by $4e^{4+24/18}<2000$. Thus all six functions are holomorphic and their coefficients are bounded by $2000/24^k$. At displacement at most $w\le3$, with $r=w/24$, the function and derivative tails after degree $q$ are bounded respectively by

$$
2000r^{q+1}/(1-r), \qquad (2000/24)(q+2)r^q/(1-3/24)^2 .
$$

These follow by summing the geometric series and its derivative. The derivative bound is also used with the constant term to bound each rate on a tube.

## Independent verification of one step

Normalize time to $t\in[0,1]$ on a step of physical duration $d\le1/16$ ms. At each internal node let $R$ be the diagonal matrix of its four physical radii. We enclose the step from $x+2R\delta$ for complex $|\delta_i|\le1$. This doubling is needed for derivatives. The polynomial $X(t)$ has degree $q$, affine in the four inputs. `polyfield` builds its trial coefficients by integrating a rounded, truncated field one coefficient at a time. We then bound the **integral defect** of that very polynomial on the entire domain.

For a scalar polynomial use the sum of absolute coefficients as norm and keep a separate uniform error $e$. In `conv` only the constant and four linear input coefficients through time degree $q$ survive. For factors $A,B$ the discarded part is charged as follows.

1. Add $e_A(\|B\|+e_B)+\|A\|e_B$ and the product of the norms of the two linear parts, covering every quadratic input term.
2. Add all products of total time degree above $q$ of types constant–constant, constant–linear and linear–constant. `Poly.prod` computes these by suffix sums. Charge $5(q+1)/S$ for rounding the retained entries.
3. For powers of voltage displacement, a product of $j$ factors with input degree at most one needs time degree at least $j-1$, since the scalar time-zero displacement vanishes. This permits the triangular shortcut. For a rate with stored coefficients $c_j$ and computed powers $P_j$, add $\sum_j (|c_j|e_j+2(\|P_j\|+e_j)/S)$, the analytic tail and the floors of the final affine coefficients.

Apply the same product rule to the actual conductances, driving forces and gates. The voltage error includes the factors 120 and 36, floors in the leak term and an extra unit. Let $E_i$ be these field errors, adding the current allowance for voltage only. With $F_{i,q}$ the final retained field coefficient, the uniform error in $X_i(t)-X_i(0)-d\int_0^t f_i(X(s))ds$ is bounded by

$$
D_i=5q/S+d(E_i+\|F_{i,q}\|/(q+1)).
$$

Indeed the lower terms are integrated with one floor per affine entry (nested positive integer divisions combine), while the last field term has no degree $q+1$ term in $X$. Integer upper bounds are rounded outwards.

The enclosing box about $x$ has radii $w_i$ equal to the coefficient variations of $X$ plus padding $\lfloor S/10^8\rfloor/S$. `lipschitz` bounds the absolute Jacobian $L$ there. For $M,N,H$ the upper magnitudes of $m,n,h$, and $V_1,V_2$ those of $115-u,u+12$, its voltage row is bounded by

$$
(120M^3 H+36N^4+0.3,\ 360M^2 H V_1,\ 144N^3 V_2,\ 120M^3 V_1).
$$

For a gate $g$ use $|\alpha'_g||1-g|+|\beta'_g||g|$ and $|\alpha_g|+|\beta_g|$ in the voltage and gate columns. `error_budget` exhibits positive radii $r$ below the padding with $D+dLr<r$ componentwise. The integral operator therefore maps the closed tube about $X$ strictly inside itself and contracts in the maximum norm weighted by $r$. This proves existence and the uniform enclosure on the step. Picard iteration converges uniformly for the complex inputs, so the solution depends holomorphically on the open polydisk and continuously on its closure.

At $t=1$ sum the coefficients. Halve the linear columns to use normalized variables of radius two, charging each odd remainder for the floor. `launch` substitutes the three chart variables at departure, checking row sums against $R$ and adding $24/S$ for twelve floors per output on the doubled domain. The resulting endpoint is an affine function plus a holomorphic error bounded by the recorded radius. **This also bounds the derivative of that error** on the real unit cube in the maximum norm. At any point there and any real direction of norm at most one, apply one-variable Cauchy to the complex line in that direction on circles of radius tending to one. Taking the supremum over directions bounds the absolute derivative row sum without an extra dimension factor.

## The clock and the first crossing

Let $T$ be the trial duration and $\eta$ the clock radius. Match the last endpoint to the target section state flowed forward for signed time $\eta\tau$. Thus the intended hit occurs at $T-\eta\tau$. On the doubled domain, the target offsets have upper magnitudes $B_i^0=2(|A_i|+|B_i|+|C_i|)$. For $v$ the rounded central field, `terminal` exhibits a box satisfying

$$
w_i>B_i^0+2\eta(|v_i|+s_i),\qquad s_i=(Lw)_i+10^9/S+\mathbf1_{i=0}\Delta J .
$$

This bounds the flow up to normalized time one for the complex field $\eta\tau f$ by first exit and continuation. Holomorphic dependence follows by local Picard iteration along that segment. Retain the initial state and the column $F=\lfloor S\eta v\rfloor/S$ times $\tau$, with error at most $2\eta s_i+2/S$. The same Cauchy argument applies. The constant allowance $10^9/S$ bounds central field evaluation also in `one_step`. Indeed $|u|\le65$ from the rate centers, the central gates are in $[0,1]$ (each is checked on departure), and each of the conductance powers costs at most three units before multiplication by a driving force of magnitude below 200. Even $120(3\cdot200+1)+36(3\cdot200+1)+2<10^5$ units suffice for voltage. Two rate errors and the gate product floor cost under ten units.

For a matched real trajectory, any step whose enclosure can touch the section has a strictly signed speed by the central field and $Lw$ bound. The first step leaves upward. Before the final increasing stretch, `shooting` tests signs at both ends of possible crossing steps with the full input and output radii, and counts one downward crossing. Entry to the final stretch is from strictly below and all later steps are increasing. The short target arc is increasing too. Its matching point at $T$ and uniqueness put the desired upward crossing on this final stretch, extended if needed. The last step is longer than $\eta$ and $15<T-\eta<T+\eta<19$. Thus the signed clock never skips an intervening upward crossing. These statements concern the matched orbits.

## A simultaneous contraction

Index steps by $0,\ldots,N-1$. For each edge the normalized unknowns are

$$
Y=(a,b',c',\tau,z_1,\ldots,z_{N-1}),\qquad p=(b,c,a').
$$

Here primes indicate arrival, $z_j$ is a four-vector and $p$ is supplied by neighbors. Define $\mathcal F_j$ as the actual endpoint of step $j$ minus the next shooting state, with the last one subtracting the signed target arc. Its affine part has blocks $M_0(a,b,c)$ or $M_j z_j$, and $-R z_{j+1}$ except at the end, where the extra terms are $d-Aa'-Bb'-Cc'-F\tau$ for nominal final mismatch $d$. Nominal internal mismatches vanish by construction. The last error radius includes both flights.

Use $Y+G\mathcal F$ with block row $(h_0,\ldots,h_{N-1})$ of $G$ for each scalar output $\ell$. The inverse and propagated columns in `verify_edge` only propose $h_{N-1}$. Choose earlier rows by downward grid rounding of $(h_j M_j+e_{\ell,j})R^{-1}$, where $e_{\ell,j}$ selects the output coordinate if it belongs to $z_j$ and is zero otherwise. This cancels the internal coefficients up to that rounding. In integer units the identity contributes $S^2$ and each step leaves an absolute sum at most the sum of the four stored radii, all divided by $S^2$.

Writing $H=h_{N-1}$ and $r_j$ for the endpoint errors, the remaining cost of the row is

$$
|Hd|+|HA|+\sum_{k=1}^3|\mathbf1_{\ell=k}-H[B,C,F]_k|
+\sum_{j=0}^{N-1}|h_j|r_j
+\|h_0 M_0+(\mathbf1_{\ell=0},0,0)\|_1 .
$$

Add the internal rounding costs just derived. This directly bounds the value on the unit cube. Separately, omitting the constant term and using Cauchy on the remainders bounds the derivative row sum by the same number. No mean-value estimate spends the error budget twice. The reported maximum, rounded upward to parts per million, is $q_*<1$ after rescaling. In particular $\|I+GD_Y\mathcal F\|_\infty<1$, so $G$ is nonsingular since it is square.

Take a distinct unknown for each edge occurrence of any two-sided path. Use $b,c$ from the preceding arrival and $a'$ from the next departure, simultaneously. On the complete supremum-norm product of unit cubes these projections have norm one. The row test gives a strict self-map and a uniform contraction. Its unique fixed point satisfies every matching equation because each $G$ is nonsingular. Duration bounds give a full trajectory in both directions.

## Recovering the symbolic path

The section state at index zero depends continuously on the path. Indeed, any converging sequence of paths eventually agrees on each finite block. Compactness of each closed cube and diagonal extraction give a subsequential limit of all shooting coordinates, solving the limiting equations by continuity. Uniqueness identifies the limit. Reindexing commutes with the return.

Equal section states imply identical forward and backward sequences of hits by flow uniqueness and the first-return property. The marked box is separated in $h$ by more than $10^{-6}$ from every other box. The times of its occurrence identify all nonzero symbols, since each marker forces the entire block $1,\ldots,L-1$ containing it and every nonzero symbol belongs to such a block. Fill the remaining positions with zeros. This proves injectivity even for paths without markers. Compactness gives a homeomorphism $\mathcal C$ from the path space onto the invariant set $K$.

The graph is mixing by the arbitrary wait at 0. A trip around the cycle and any number of loops has exactly one marker per repetition, hence every least period at least $L$ occurs. The positive eigenvector with entries $v_0=1$, $v_i=\rho^{i-L}$ for $1\le i<L$ gives growth $\rho$ when $\rho^L=\rho^{L-1}+1$. Comparing the all-ones vector to positive multiples of $v$ bounds word counts above and below by constant multiples of $\rho^n$. Distinct words give separated orbit segments and agreement on a fixed wider block gives arbitrarily small distance in the product metric. The entropy is therefore $s=\log\rho$. The code brackets the root of $e^{-s}+e^{-Ls}=1$ by odd and even Taylor polynomials at rational endpoints, using the sign of the exponential remainder.

## Uniform hyperbolicity on the coded return set

The row bounds also test cones of the section derivative. Use $a$ for the first gate-chart coordinate and $b$ for the other two, with the voltage fixed on the section. Equip tangent coordinates with the maximum norm after dividing by the corresponding box radii. The fixed nonsingular chart matrix and positive radii make this norm uniformly equivalent to the physical norm.

At a coded point, nearby section initial states have a smooth first-return map for the leg. The flight has transverse departure and arrival, and the only intermediate crossing is transverse and downward. Away from small neighborhoods of the crossings the voltage is bounded away from the section by compactness. Thus the implicit function theorem and smooth dependence exclude any change in crossing order near this point. The first-return derivative is invertible, since reverse flight gives its smooth local inverse.

Write $(a_-,b_-)$ and $(a_+,b_+)$ for the normalized **tangent** coordinates at the departure and arrival of an actual leg, related by $DP$. Let $q<1$ be a positive upper bound on all the certified weighted derivative row sums, including the input columns. The bound for the value of the simultaneous update is also a derivative bound. With $U$ the norm of the variation of the leg's internal unknowns, including its departure $a_-$, arrival $b_+$, the clock and shooting nodes, the differentiated matching equations imply

$$
\max(|a_-|,\|b_+\|)\le U\le q\max(U,\|b_-\|,|a_+|).
$$

Indeed, vary the departing section state, propagate all intermediate nodes and vary the arrival by the section projection. The matching residual remains zero, hence differentiating the preconditioned identity update gives this estimate. The estimate uses the derivative at the validated orbit only. It does not require all nearby actual trajectories to remain coded. Since $q<1$ it gives

$$
\max(|a_-|,\|b_+\|)\le q\max(\|b_-\|,|a_+|).
$$

If $|a_-|\ge\|b_-\|$ and the tangent is nonzero, the right maximum must be $|a_+|$. Thus $\|b_+\|\le q|a_+|$ and the norm expands by at least $1/q$. Likewise if $\|b_+\|\ge |a_+|$ the inverse derivative sends this stable cone strictly inside itself and expands by at least $1/q$.

For completeness, at any coded point the space of forward-bounded tangent vectors is linear. A nonzero member never enters the unstable cone, since it would then grow without bound. Consequently $\|DPv\|\le q\|v\|$ at every forward step, by the stable-cone estimate in reverse. The space has dimension at most two since it misses the horizontal line. It has dimension at least two as well. Pull the vertical plane $a=0$ at the $n$th forward point back by $DP^{-n}$ and extract a convergent subsequence of these planes in the compact Grassmannian. On each such plane the first $n$ forward steps contract by the stated estimate. Each fixed finite segment of these inequalities passes to the limit, so the limiting plane consists of forward-bounded vectors. The reversed argument gives a one-dimensional space of backward-bounded vectors.

These spaces are invariant, have zero intersection by their disjoint strict cones, and vary continuously. Indeed the same compactness argument for any converging sequence of coded points forces every subsequential limit of the bounded spaces to lie in the corresponding bounded space at the limiting point. Equality follows by dimension. The derivative along each finite segment varies continuously by the transverse crossing argument. This proves a uniformly hyperbolic splitting on $K$ with one expanding and two contracting directions for the return map.

### Local maximality, a full shift and a transverse homoclinic orbit

The compact sets $K_i=\mathcal C(\{\omega:\omega_0=i\})$ are disjoint. Take disjoint neighborhoods to label nearby section points. There is a neighborhood $U$ of $K$ so small that whenever $x,Px\in U$, their labels form an allowed edge and their flight, sampled at that edge's shooting times, satisfies all its box constraints. Otherwise take a sequence of offending pairs approaching $K$, pass to a fixed pair of labels and a convergent subsequence, and use continuity of the transverse first return. The limiting pair is coded, so its labels form an edge. Every required section coordinate and intermediate node of this flight lies strictly inside its own box by the strict self-map bounds. The signed clock also lies strictly inside its allowed range. Continuity at the finitely many sampling times gives the same properties for the sequence eventually, a contradiction. Every full return orbit in $U$ therefore solves an allowed matching system and belongs to $K$ by uniqueness. Thus $K$ is locally maximal for the return map.

On the closed subset of paths formed by concatenating the two length-$L$ words $0^{L}$ and $(0,1,\ldots,L-1)$ with boundaries at multiples of $L$, the $L$th power of the shift is conjugate to the full two-sided shift on two symbols. This gives a full binary shift for $P^{L}$ on a compact invariant subset.

The path with a single excursion amidst zeros gives a nontrivial point homoclinic to the fixed point of the all-zero path, by continuity of the coding in both directions. It is a transverse intersection. Indeed the stable manifold theorem for the smooth local diffeomorphism at the fixed point gives local stable and unstable disks of dimensions two and one. Tangents on the stable disk contract under forward iteration after the disk is made small enough, by continuity and the strict contraction on its tangent plane at the fixed point. The analogous statement holds backwards on the unstable disk. The two tails of the homoclinic orbit eventually lie on these disks. Transport their tangent spaces back to the homoclinic point by the intervening derivative maps. They consist respectively of forward-bounded and backward-bounded vectors, so by dimension they equal the two complementary subspaces established above.

## Separate verification of the fold current

The project’s numerical target concerns the current of the nondegenerate fold of firing cycles near 6.260321274514 µA/cm². We retain the [local fold check from #269](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/269) to supply this interval. The fold check uses a different section and has its own local arithmetic definitions. The proof above of a hyperbolic invariant set uses none of its conclusions.

The function `verify_local_fold()` uses the local code and trial data of AkiRA-COM-FP's [PR #176](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/176), pinned to [commit 54ac40e](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/run.py). It retains the original integer arithmetic, shooting, derivatives, section projection and contraction routines. Relative to #176, it narrows the trial radii and raises the order of the derivative calculation. This is a second set of parameter choices using the same kernel, so a shared software error could affect both.

### Local verification argument

The calculation finds one local nondegenerate fold of periodic orbits at the original leak reversal 10.613 mV. The upstream [mathematical notes](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/README.md) give the detailed definitions and arithmetic for sections 1 through 5. The argument has five steps.

1. Solve a closed chain of 48 time integrations coupled to a neutral vector transported around the orbit. The first point lies in the section at 20 mV with increasing voltage. The final integration stops at the next rising crossing. The three free starting gates, one current, three starting tangent entries and 47 pairs of four-dimensional state and tangent vectors give 383 unknowns. The tangent has h component one at the section.
2. Bound both the residual at the trial center and the derivative of this system on a narrow box. The state and tangent radii are $2^{-92}$, as is the current radius. The extra trial bound on the current component of the tangent is $2^{-128}$ and contains zero. The derivative calculation uses Taylor order 23 over 345 steps and 128 fractional bits. The residual uses order 34 over 690 half-steps and 192 bits. The projected crossing time and derivatives use the implicit equation for reaching 20 mV. All intermediate upward crossings are excluded, giving the least period.
3. For the equations $G(z)=0$, a computed matrix $R$ and component radii $r>0$, the strict componentwise inequality $|RG(z_c)|+\sup|I-RDG|r<r$ proves the contraction of $z\mapsto z-RG(z)$ in the maximum norm weighted by $r$. It implies $R$ is nonsingular and gives an actual solution. Residual size alone would not establish existence.
4. The section derivative has multiplier one by the transported tangent equation. The two other multipliers have a sum of modulus less than one, namely $|\lambda_2+\lambda_3|<1$, and product between zero and one. The latter follows from the strictly negative divergence and Liouville’s formula because the flow multiplier is one. The quadratic Schur conditions thus hold and the unit multiplier is simple. For the 20 mV return map $P_{20}(y,J)$ with gate vector $y$, section tangent $v$ and left eigenvector $\ell$ normalized by $\ell v=1$, the check gives $\tfrac12\ell (P_{20})_{yy}[v,v]=a<0<b=\ell(P_{20})_J$. This proves nondegeneracy and the direction toward larger current.
5. The period enclosure adds the variation in arrival time due to the certified errors in the last shooting node and the current. This variation is bounded by the corresponding derivative magnitudes times the error bounds. All earlier arcs have fixed durations. The final current interval uses the trial current and its certified fixed-point error. The checker verifies it lies in $(6,6.5)$ and reports exact rational endpoints.

## Source notice for the return chart

The return chart uses a subset of the numerical data from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos). This verifier uses a rounded basis matrix, omits sampled returns, and includes new trial points for the long cycle. The companion note and its numerical tests also use the origin, matrix and polynomial coefficients at their published precision, extracting the required fields and omitting sampled returns. The following notice and license concern that material.

```text
Hopf Bifurcations and Bistability in the Hodgkin-Huxley Equations at the 1952 Parameters:
programs and data.
Copyright 2026 Chase Hendrick
```

<details>
<summary>Apache License, Version 2.0</summary>

```text
                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

</details>
