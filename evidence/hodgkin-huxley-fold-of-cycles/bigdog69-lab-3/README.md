# A hyperbolic invariant set in the Hodgkin–Huxley equations

The project’s `claim.json` and final JSON output enclose the fold current near 6.260321274514 µA/cm², verified again at the end. The new result concerns deterministic chaos at a higher current in the same model.

For every constant applied current in the closed interval

$$
7.8575827402999\le J\le 7.8575827403001
\qquad (\mu\mathrm{A}/\mathrm{cm}^2)
$$

consider the 1952 space-clamped model at 6.3 °C, leak reversal 10.613 mV. Let $P$ be first return to $u=4.5$ mV with voltage increasing. The following is a proposed computer-assisted proof, with both the mathematical argument and the program open to review.

**Result.** There is a nonempty compact invariant set $K$ on which $P$ is topologically conjugate to the two-sided path shift on the 26-cycle with one additional self-loop at vertex 0. The set is locally maximal and has one expanding and two contracting directions, uniformly. The fixed point corresponding to the self-loop has a transverse homoclinic orbit. The return dynamics on $K$ are mixing with dense periodic points, including orbits of every least return period $n\ge26$. On a compact subset, $P^{26}$ is conjugate to the full two-sided shift on two symbols. The lift to continuous time is hyperbolic with the flow direction added and has positive entropy.

The entropy per return of this particular set, in nats, lies in

$$
[0.09309089558868758544,\,0.09309089558868758545].
$$

This gives a lower bound on the entropy of any larger compact return system containing it. It does not estimate the size of a basin of attraction, show that typical initial conditions are chaotic, or cover the larger conjectured two-symbol return regions in a single step.

**Companion result.** The [full-region covering proof](../../../notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-3.md) supplies two additional verifiers for manual replay. They address the stronger word count conjectured from the numerical regions of Hendrick. In the wider range $|J-7.8575827403|\le10^{-8}$ the proposed conclusion is a full binary shift as a factor of one return, with short and long returns distinguished by time alone. This yields at least $\log 2$ nats per return on a compact invariant set. The two entropy statements have different scopes. For the hyperbolic subset here the coding is one-to-one, whereas the covering argument for the larger set guarantees existence for every binary code and allows multiple realizations.

## Reproduction

Run `python3 -I run.py` with Python 3.12. The checker has no external dependencies or input files. It gives a bound for each of 27 directed edges, the maximum in parts per million and a rational bracket for the entropy per return on $K$. The local fold check supplies the final JSON interval for the project. Require a successful exit and all 27 edges. The fold interval alone cannot validate the chaos result. The maximum row bound is 0.761135, attained on the edge from 7 to 8. Check the printed step counts described under continuous-time entropy for the sharpened time estimate. The marker, directed graph, crossing, derivative and matching tests are part of the checker. The deductions from these inequalities to the invariant set and its entropy are given below for human review.

The central idea is to spend a variable number of returns near the same saddle. A second route takes 26 returns, passes a distinguishable marker, and comes back very close to the saddle. To validate arbitrary concatenations we solve for one **departure** gate coordinate and two **arrival** gate coordinates on each leg. Trying to push an entire tiny box forward through a very expanding region would rapidly lose precision. The mixed boundary conditions make the relevant estimates contractive.

## Model and trial data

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

To find trial points, we used [Hendrick’s chart](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json). A candidate cyclic itinerary with seven A visits, one B visit, then eighteen A visits seeded floating-point multiple shooting. Newton iteration used approximate DOP853 returns and variational equations. The verifier takes a rounded linear chart and 26 rounded trial gate triples as its only geometric data. It makes no assumption about the accuracy of the guesses, exact periodicity of the centers or the earlier numerical classification of A and B.

## Validated individual steps

The dyadic ball arithmetic and Taylor kernel adapt [AkiRA-COM-FP’s #176](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/README.md) to the section at 4.5 mV. The implementation in `kernel` retains the arithmetic and rate-series recurrences. The new boundary conditions, orbit boxes and graph checks are specific to this result.

1. Let $S=2^{92}$. A ball `(c,r)` denotes $[c-r,c+r]/S$ with integer data. Products use $|c_1|r_2+|c_2|r_1+r_1r_2$ before rescaling. Rounding the center and flooring the rescaled radius with two spare units encloses the result. Dot products accumulate exactly before this rounding. Reciprocals use outward floor and ceiling, only after excluding zero. The ball for $J$ adds $\lfloor S/10^{13}\rfloor+1$ radius units to the enclosure of the exact midpoint. All bounds hold simultaneously over this ball.
2. Elementary functions work initially with 32 additional fractional bits. Exponentials use reduction to $|y|\le1/8$, a Taylor sum and repeated squaring. The omitted tail is bounded by the magnitude bound for the final retained term, by the geometric ratio. For the removable singularities use $\psi=1/L$ and

   $$
   L(z)=\int_0^1 e^{tz}\,dt,\qquad
   L^{(k)}(z)/k!=\frac1{k!}\sum_{j\ge0}\frac{z^j}{j!(j+k+1)}.
   $$

   Each derivative is increasing on the real axis. The code checks $|z|\le12$ and bounds the tail starting at index $j\ge24$ by twice the magnitude bound for $z^j/j!$ before division by $k!$. Voltage subintervals of width at most 0.5 mV, endpoint bounds and reciprocal series give enclosures of the rate coefficients.
3. Each microstep has nominal duration $\Delta=1/16$ ms. Use normalized time $s\in[0,1]$. For the four state coordinates plus their four first-derivative columns, the algebra has basis $1,e_1,\ldots,e_4$ with $e_i e_j=0$ for all $i,j$. Identity tangent columns give derivatives with respect to that step’s initial state. The coefficient of degree $k+1$ is $\Delta/(k+1)$ times degree $k$ of the vector field, with products by convolution and rates expanded in $(u-u_0)/16$ around the trajectory’s own starting voltage. At time degree $k$, powers strictly higher than $k+1$ vanish because the constant term of this voltage difference is nilpotent. A separate scalar calculation uses no derivative columns.
4. For Taylor degree $p$, `Step` bounds the polynomial over $[0,1]$ and adds positive padding to every component, forming a rectangular tube $W$. Repeating the recurrence with initial values in $W$ bounds the scaled derivative of order $p+1$ divided by $(p+1)!$ everywhere on that tube. Its magnitude must be strictly smaller than the padding component by component. Taylor’s theorem up to a hypothetical first exit gives a contradiction, so the tube and remainder hold for the whole step. Smoothness and boundedness on the tube give continuation. The calculation uses $p=10$ on the boxes and 18 at the centers, raised to 11 and 24 respectively for the edge from 7. All gate values on the box tubes stay strictly between 0 and 1.
5. The first step departs upwards. Every tube that can touch the section has strictly signed voltage derivative, checked using the degree-one coefficient on $W$. The code tests both endpoint sides except for the prescribed initial section point. There is exactly one downward crossing and no other upward crossing before the final step, which rises from strictly below to strictly above. Thus any trajectory whose nodes match the boxes has the prescribed **first** upward return. Its duration lies between 15 and 19 ms. No assertion about long flights from unused parts of the initial box is needed.
6. For the final step a trial time $s$ gives a certified hit-time enclosure $s-(u(s)-4.5)/(\Delta\dot u(W))$ by the mean value theorem. The optional approximate Newton iteration merely chooses $s$. Evaluate the Taylor enclosure at the certified time interval and set the voltage to 4.5 exactly. If $w$ is a derivative column at fixed time and $f$ the vector field at the hit, implicit differentiation gives $w-f w_u/f_u$ for the derivative of the hit map. This is `project`.

## Mixed shooting equations for a single edge

For vertex $i$ write $x_i=(4.5,\bar x_i)$ for its trial center and $E=\operatorname{diag}(1,E_g)$ for the common chart. The integers in `X3` and `E3` are divided by $10^{16}$ and floored to the $1/S$ grid, defining $\bar x_i$ and $E_g$ exactly. Interval elimination in `solve` checks nonzero pivots and encloses $E^{-1}$. The section set $X_i$ consists of

$$
x_i+E(0,a_i,b_i,c_i)^\top .
$$

Put $R=\lfloor S/10^{11}\rfloor$ and $D=\lfloor R/12\rfloor$. The three coordinate radii are $(D,R,D)/S$. The label $i$ specifies a box, with each occurrence of that label allowed its own coordinates. The code `check_marker` verifies a gap greater than $10^{-6}$ in the physical $h$ gate between $X_7$ and every other section box by summing the absolute contributions from the last row of $E$.

On an edge $i\to j$ prescribe the three external coordinates $p=(b_i,c_i,a_j)$. For $N$ microsteps use $4N$ unknowns in blocks

$$
y_0=(d,a_i,b_j,c_j),\qquad y_1,\ldots,y_{N-1}\in\mathbb R^4 .
$$

Here $d$ is an auxiliary variable. The initial state uses voltage 4.5 regardless of $d$. Each interior $y_t$ is an offset in physical state coordinates about the next trial node. The trial node is formed by taking the ball centers of the preceding scalar step at zero offset. The vector of **integer** radii for $y_0$ is $R_0=(R,D,R,D)$. Interior radii are $R_t=R(8000,80,9,20)$, replaced by $R(8500,88,18,30)$ on edges from vertices 7 and 8. Divide all by $S$ for real radii. The input radii are $(R,D,D)/S$.

Let $\phi_t$ be the step map in offsets, with the following endpoint conventions. The first step acts on the initial chart state above, using $a_i$ from the unknowns and $b_i,c_i$ from $p$. Every ordinary step subtracts the following trial node. The final step returns to the section and expresses the hit relative to $x_j$ in the chart $E^{-1}$. Let $H=\operatorname{diag}(1,0,1,1)$. The required equations are

$$
\begin{aligned}
F_t&=y_{t+1}-\phi_t,\quad 0\le t<N-1,\\
F_{N-1}&=Hy_0+(0,a_j,0,0)^\top-\phi_{N-1}.
\end{aligned}
$$

The first component of the final equation enforces $d=0$. There are exactly $4N$ equations. Each `ds[t]` stores a derivative hull of $\phi_t$ on the box and an enclosure of its value at zero offsets. The first and last linear coordinate changes are applied in `bind`. Derivatives there are already those of the final section hit whenever $t=N-1$. At the first node the physical hull `shape` encloses the entire section parallelepiped by summing the absolute chart contributions.

## The row test and its integer implementation

For each edge choose a constant square matrix $G$. The code verifies for every output coordinate $\ell$ that

$$
|(GF(0,0))_\ell|
 +\sum_k \sup|(I-GF_y)_{\ell k}|\,r_k
 +\sum_m \sup|(GF_p)_{\ell m}|\,s_m
 \le q\,r_\ell,\qquad q<1,
$$

where $r$ denotes unknown radii and $s$ external radii. The derivative suprema are over the closed boxes. The same estimates hold for every fixed current in the specified interval. In particular $GF_y$ is invertible by the norm test on $I-GF_y$, so $G$ is invertible.

Here are details to check this inequality directly against `bind`. Write $A_t$ for the integer derivative centers in `A0`. At $t=0$ keep only column 1, using indices $0,1,2,3$. The auxiliary variable has zero column. Store columns 2 and 3 separately as `p0` because they are derivatives with respect to the two external departure coordinates. Denote the integer derivative radii before moving these two columns by $B_t$ and the value centers and radii by $z_t,w_t$. Thus $-F_t(0,0)$ is enclosed by $(z_t\pm w_t)/S$.

For scalar output row $(i,k)$ write the row blocks of $G$ as $v_t/S$, with integer vectors $v_t$. The last block is a trial row from `g`. The initial `g` approximates the inverse of $H-(A_{N-1}/S)\cdots(A_0/S)$, then advances by left multiplication by $A_i/S$ with flooring for each next output block. This is only a choice of trial matrix. The following defect computation certifies it independently of the quality of this approximation.

* For $t>0$ the center of the corresponding block of $I-GF_y$ has numerator

  $$
  Z_t-Sv_{t-1},\qquad Z_t=\mathbf 1_{i=t} S^2 e_k^\top+v_t A_t
  $$

  over $S^2$. Choose $v_{t-1}=\lfloor Z_t/S\rfloor$ componentwise. Each numerator error is less than $S$. This accounts for `sum(R[t])*S` in the integer bound, whose units throughout are $1/S^3$.
* For $t=0$ the numerator is $Z_0-Sv_{N-1}H$. The code computes it directly, weights absolute components with $R_0$, and adds the result as `wrap`. The external departure columns contribute `inp` from $v_0$ times `p0` with the appropriate weights. The external arrival column contributes `out` equal to $S D |v_{N-1,1}|$.
* Center displacement contributes $S|\sum_t v_t z_t|$ with the signed sum taken before the absolute value. All residual and derivative radii contribute at most $\sum_t |v_t|\,\eta_t$ with $\eta_t=S w_t+B_tR_t$. This last formula uses the equal radii of the two external departure coordinates and their corresponding terminal coordinates at block zero.
* The code compares this total with $S^2R_{i,k}$. It rounds each ratio upwards in millionths and checks that the maximum is below one million.

## One orbit for each bi-infinite path

Fix the current and any bi-infinite path in the directed graph. Take a separate unknown vector $y$ for **each occurrence of an edge**, even if consecutive labels coincide. Use the product of the closed boxes with the supremum norm weighted by each coordinate’s radius. This is a complete metric space. On each edge update $y$ by $y-GF(y,p)$. Supply $b_i,c_i$ from the preceding edge’s arrival coordinates and $a_j$ from the following edge’s departure coordinate, all before updating. Hence each external variable has exactly its stated radius.

The row test and the mean value inequality show that the simultaneous update maps this product strictly inside itself and has Lipschitz constant at most the same $q<1$. There are only 27 edge types, so the bound is uniform. By the contraction theorem the path has a unique solution in these boxes, since a fixed point forces each $F=0$ by invertibility of the corresponding $G$. The endpoint conventions make the actual section states on neighboring edges agree. Each matched internal node is an actual flow point and the last step gives the first upward return. The time bounds ensure trajectories extend to all positive and negative times.

## From the closed shooting boxes to symbolic dynamics

Use the graph with edges $i\to i+1\pmod {26}$ and $0\to0$. Let $\Sigma$ consist of all bi-infinite allowed vertex sequences with the product topology, and let $\sigma$ be the left shift. Only the following certified properties are used here.

* Each $\omega\in\Sigma$ determines a unique solution of the matching equations in the prescribed **closed** boxes for that path, including its internal shooting nodes. Uniqueness is only required subject to those constraints.
* Each leg of such a solution is a trajectory segment from one upward crossing of $u=4.5$ to the next. Both endpoints are transverse and its duration lies in $[15,19]$ ms.
* The compact section box $X_7$ is disjoint from the union of all the others. Other boxes may overlap.

Write $\xi_j(\omega)$ for the section state at leg index $j$, $r_j(\omega)$ for the following leg duration and $C(\omega)=\xi_0(\omega)$. The matching system is unchanged by reindexing, so uniqueness gives $\xi_j(\omega)=C(\sigma^j \omega)$. Each allowed path specifies all local constraints, including which internal boxes and which final crossing map to use.

**Continuity.** The path space is compact, since it is closed in the product of copies of a finite discrete alphabet. If paths converge, every fixed finite block of edges is eventually unchanged. From any subsequence of their solutions, compactness of the corresponding closed boxes and a diagonal extraction give a further subsequence converging on every fixed finite block of shooting variables. Each local matching equation passes to the limit by continuity on its prescribed boxes, including the final crossing by transversality. The limit solves the matching problem for the limiting path, so uniqueness identifies it. This proves continuity of $C$ and $r_0$. No claim about continuity of a first-return map on an arbitrary union of unused parts of the boxes is needed.

**Injectivity.** Two paths with the same $\xi_0$ give identical forward and backward section states by uniqueness of the autonomous flow and the first-return property. In particular two different previous hit times would place an intermediate upward crossing on the longer leg. The full list of times in the *return index* when the state is in $X_7$ can therefore be read from either orbit. These indices are precisely the occurrences of symbol 7. For each such index $k$, vertices $1,\ldots,25$ are forced at indices $k-6,\ldots,k+18$ in that order. Every occurrence of a nonzero symbol belongs to such a block, since its predecessors or successors leading to 7 are forced. All remaining symbols must be 0. This also handles paths with finitely many markers or none. Thus the paths coincide.

Consequently $C$ is a homeomorphism onto the compact invariant set $K=C(\Sigma)$, and the first upward return $P$ on $K$ satisfies $P\circ C=C\circ\sigma$. This is a conjugacy on the constructed set.

### Periods and entropy per return

The graph is strongly connected, and the loop at 0 permits an arbitrarily long wait. Any two finite allowed words can therefore be joined with every sufficiently large intervening length, and any one can be closed periodically. This gives topological mixing and density of periodic points on $K$. For each $n\ge26$, a single trip around the 26-cycle and $n-26$ self-loops give a cyclic word with exactly one marker, hence least return period $n$. Its orbit in continuous time has exactly $n$ upward section crossings per least period by the first-return property.

Let $M$ be the adjacency matrix with rows indexed by the source. There is a unique $\rho>1$ with $\rho^{25}(\rho-1)=1$, by strict increase from zero to infinity. Put $v_0=1$ and $v_i=\rho^{i-26}$ for $1\le i\le25$. Then $Mv=\rho v$. By comparing the all-ones vector componentwise with positive multiples of $v$, the number $\mathbf 1^\top M^{n-1}\mathbf 1$ of length-$n$ words lies between fixed positive multiples of $\rho^{n-1}$. Every word extends to a bi-infinite path. In the usual product metric on $\Sigma$, words differing on $[0,n-1]$ give a fixed positive separation at some iterate before $n$. Conversely, for each fixed tolerance, agreement on $[-L,n-1+L]$ gives closeness at all $n$ iterates if $L$ is large enough, independently of $n$. The word count and conjugacy therefore give

$$
h_{\rm top}(P|_K)=\log\rho,\qquad \rho^{26}=\rho^{25}+1.
$$

Here and below logarithms are natural. To enclose this entropy, `entropy` brackets $\rho$ by exact rational substitution. For $x>1$, put $z=(x-1)/(x+1)$. The first twelve terms of $2\sum_{k\ge0}z^{2k+1}/(2k+1)=\log x$ are a lower bound, and the remaining terms sum to at most $2z^{25}/(25(1-z^2))$. Applying these bounds to the respective endpoints verifies the printed interval using only rational operations.

### Positive entropy of the continuous-time system

Write $\Phi^t$ for the flow. The union $Y$ of all segments from $C(\omega)$ through time $r_0(\omega)$ is compact by continuity and invariant by concatenation. The compact sets $C(\{\omega:\omega_0=i\})$ for the different symbols are disjoint by injectivity, even when the containing boxes overlap. Let $d>0$ be their minimum pairwise distance.

For the quantitative estimate, check the `steps` values in the output. The count $N$ is 254 on every edge except those departing 7, 8, 9, 10, which have 294, 262, 256, 255 steps respectively. A leg takes strictly less than $N/16$ ms. Occurrences of each exceptional departure are at least 26 legs apart. Thus the first $n$ positive hits of any coded trajectory starting on $K$ occur within

$$
L_n=\frac{254n+(40+8+2+1)(n/26+1)}{16}=\frac{6655}{416}n+\frac{51}{16}
$$

milliseconds. The simpler estimate $19n$ also suffices for positivity.

Choose a common $0<b<5$ ms so that during times $[-b,b]$ about any hit of an orbit in $K$, voltage has strictly positive derivative and the state moves by less than $d/3$. Such a choice follows from compactness and uniform transversality. At the two offsets $-b,b$ the voltage has a uniform strictly positive margin below and above the section respectively. The derivative also has a uniform positive lower bound on these short intervals.

If two trajectories starting on $K$ stay sufficiently close throughout $[0,L_n+b]$, every one of the first $n$ positive hits of either trajectory has an upward hit of the other within $b$. This follows from the uniform margins and continuity of the voltage derivative as a function of the state. The partner hits are unique and ordered, since successive hits are at least 15 ms apart. For $k\le n$, the $k$th positive hit of either trajectory has a partner of index at least $k$. If its partner had larger index, the other trajectory's $k$th hit would precede it by at least $15-b$ ms, which contradicts the partner bound in the other direction. Thus paired indices agree. By taking the closeness tolerance below $d/3$, corresponding hit states differ by less than $d$ after allowing for the time offset, so both trajectories have identical symbols through index $n$.

By uniform continuity of $\Phi^t$ for $0\le t\le1$ on $Y$, closeness at integer times up to $\lceil L_n+b\rceil$ with a sufficiently small fixed tolerance implies the preceding continuous-time closeness. Taking one trajectory per length-$n$ word gives separated sets of the same exponential size as above. For time in milliseconds,

$$
h_{\rm top}(\Phi^1|_Y)\ge\frac{416}{6655}\log\rho>0.005819.
$$

The entropy bound concerns an invariant subset of the model. It makes no assertion of a chaotic attractor or of frequent visits by typical initial conditions.

## Uniform hyperbolicity on the coded return set

The row bounds also test cones of the section derivative. Use $a$ for the first gate-chart coordinate and $b$ for the other two, so the voltage dummy coordinate is omitted. Equip tangent coordinates with the maximum norm after dividing by the corresponding box radii. The fixed nonsingular chart matrix and positive radii make this norm uniformly equivalent to the physical norm.

At a coded point, nearby section initial states have a smooth first-return map for the leg. The flight has transverse departure and arrival, and the only intermediate crossing is transverse and downward. Away from small neighborhoods of the crossings the voltage is bounded away from the section by compactness. Thus the implicit function theorem and smooth dependence exclude any change in crossing order near this point. The first-return derivative is invertible, since reverse flight gives its smooth local inverse.

Write $(a_-,b_-)$ and $(a_+,b_+)$ for the normalized **tangent** coordinates at the departure and arrival of an actual leg, related by $DP$. Let $q<1$ be a positive upper bound on all the certified weighted derivative row sums, including the input columns. The bound for displacement plus derivative used in the contraction test is also a derivative bound. With $U$ the norm of the variation of the leg's internal unknowns, including its departure $a_-$, arrival $b_+$ and shooting nodes, the differentiated matching equations imply

$$
\max(|a_-|,\|b_+\|)\le U\le q\max(U,\|b_-\|,|a_+|).
$$

Indeed, vary the departing section state, propagate all intermediate nodes and vary the arrival by the section projection. The matching residual remains zero, hence differentiating the preconditioned identity update gives this estimate. The voltage dummy has zero variation. The estimate uses the derivative at the validated orbit only. It does not require all nearby actual trajectories to remain coded. Since $q<1$ it gives

$$
\max(|a_-|,\|b_+\|)\le q\max(\|b_-\|,|a_+|).
$$

If $|a_-|\ge\|b_-\|$ and the tangent is nonzero, the right maximum must be $|a_+|$. Thus $\|b_+\|\le q|a_+|$ and the norm expands by at least $1/q$. Likewise if $\|b_+\|\ge |a_+|$ the inverse derivative sends this stable cone strictly inside itself and expands by at least $1/q$.

For completeness, at any coded point the space of forward-bounded tangent vectors is linear. A nonzero member never enters the unstable cone, since it would then grow without bound. Consequently $\|DPv\|\le q\|v\|$ at every forward step, by the stable-cone estimate in reverse. The space has dimension at most two since it misses the horizontal line. It has dimension at least two as well. Pull the vertical plane $a=0$ at the $n$th forward point back by $DP^{-n}$ and extract a convergent subsequence of these planes in the compact Grassmannian. On each such plane the first $n$ forward steps contract by the stated estimate. Each fixed finite segment of these inequalities passes to the limit, so the limiting plane consists of forward-bounded vectors. The reversed argument gives a one-dimensional space of backward-bounded vectors.

These spaces are invariant, have zero intersection by their disjoint strict cones, and vary continuously. Indeed the same compactness argument for any converging sequence of coded points forces every subsequential limit of the bounded spaces to lie in the corresponding bounded space at the limiting point. Equality follows by dimension. The derivative along each finite segment varies continuously by the transverse crossing argument. This proves a uniformly hyperbolic splitting on $K$ with one expanding and two contracting directions for the return map.

### Local maximality, a full shift and a transverse homoclinic orbit

The compact sets $K_i=C(\{\omega:\omega_0=i\})$ are disjoint. Take disjoint neighborhoods to label nearby section points. There is a neighborhood $U$ of $K$ so small that whenever $x,Px\in U$, their labels form an allowed edge and their flight, sampled at that edge's shooting times, satisfies all its box constraints. Otherwise take a sequence of offending pairs approaching $K$, pass to a fixed pair of labels and a convergent subsequence, and use continuity of the transverse first return. The limiting pair is coded, so its labels form an edge. Every required section coordinate and intermediate node of this flight lies strictly inside its own box by the strict self-map bounds. The last hit also lies strictly inside its time step. Continuity at the finitely many sampling times gives the same properties for the sequence eventually, a contradiction. Every full return orbit in $U$ therefore solves an allowed matching system and belongs to $K$ by uniqueness. Thus $K$ is locally maximal for the return map.

On the closed subset of paths formed by concatenating the two length-26 words $0^{26}$ and $(0,1,\ldots,25)$ with boundaries at multiples of 26, the 26th power of the shift is conjugate to the full two-sided shift on two symbols. This gives a full binary shift for $P^{26}$ on a compact invariant subset.

The path with a single excursion amidst zeros gives a nontrivial point homoclinic to the fixed point of the all-zero path, by continuity of the coding in both directions. It is a transverse intersection. Indeed the stable manifold theorem for the smooth local diffeomorphism at the fixed point gives local stable and unstable disks of dimensions two and one. Tangents on the stable disk contract under forward iteration after the disk is made small enough, by continuity and the strict contraction on its tangent plane at the fixed point. The analogous statement holds backwards on the unstable disk. The two tails of the homoclinic orbit eventually lie on these disks. Transport their tangent spaces back to the homoclinic point by the intervening derivative maps. They consist respectively of forward-bounded and backward-bounded vectors, so by dimension they equal the two complementary subspaces established above.

### Hyperbolicity for the flow

The corresponding flow set also has a hyperbolic splitting, with the flow direction added. Write $T$ for the smooth return time near $K$, $f$ for the vector field and $\Phi^t$ for the flow. For a section vector $v$ in the stable or unstable subspace at $x$, respectively, set

$$
\beta_s(x,v)=\sum_{j=0}^{\infty}DT_{P^j x}D(P^j)_x v,
\qquad
\beta_u(x,v)=-\sum_{j=-\infty}^{-1}DT_{P^j x}D(P^j)_x v.
$$

Both series converge uniformly on unit vectors by the contraction inequalities and boundedness of $DT$ on $K$. Lift each vector to $v+\beta(x,v)f(x)$ with the appropriate coefficient. Differentiating $P(x)=\Phi^{T(x)}(x)$ shows that the fixed-time flow derivative at time $T(x)$ takes this lift to the lift of $DP_x v$, since $\beta(Px,DP_x v)=\beta(x,v)-DT_xv$. Transport the lifted spaces between successive crossings by the flow derivative. The identity at crossings makes this well defined and continuous. Transversality yields a direct sum with the flow direction. Return times lie between 15 and 19 ms, and derivatives and inverse derivatives over a single return are uniformly bounded by compactness. Hence geometric contraction at returns gives exponential contraction in continuous time in the appropriate direction.

## Optional location check against the two published numerical regions

There is a precise interpretation of the coded subsystem in terms of the regions $N_A,N_B$ proposed in [Hendrick’s reconstruction](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json). The compact set $K$ realizes **every bi-infinite word on A and B with at least 25 A's between consecutive B's**. It realizes only those words. This conclusion is restricted to $K$. For words without this restriction see the separate covering proof in the companion note.

Here the additional calculation uses the chart with the original decimal values of `A`, `E` and the polynomial coefficients in `hsets` from the JSON file linked above, SHA-256 `c7404054f7f83f96ceba2dfe281196ae2d3ed8c03859b1a245f48c998c4ffbda`. These fields are reproduced below with the original precision and interpreted as rationals. The original matrix is called $F_g$ here to distinguish it from the dyadically rounded matrix in the main checker. For a gate vector $x$ solve $x=A+F_g(a,b,c)^\top$ and set

$$
s=(b+0.002)/0.0028,\qquad \zeta=10^6c,\qquad
\xi_j=(a-z_j(s))/w_j(s),\quad j=A,B.
$$

The region $N_j$ requires all three coordinates $s,\zeta,\xi_j$ in $[-1,1]$. The snippet below checks $|s|<0.72$ and $|\zeta|<0.034$ on every $X_i$. It also checks $|\xi_j|<0.33$ for the assigned label and $|\xi_{j'}|>10$ for the other label. The assigned label is B at vertex 7 and A everywhere else. The radius `h` encloses the physical gate offsets from each trial center, as in the main checker. Interval elimination with the original chart and Horner evaluation enclose these coordinates on the entire box. All widths are checked positive there.

The B symbols are exactly the markers in the conjugacy proof. Consecutive occurrences of vertex 7 are separated by at least 26 returns. Conversely any such marker locations determine a valid path by placing vertices 1 through 25 from six positions before each marker through eighteen positions after it, and filling every unused position with 0. The prescribed gap leaves at least one zero between blocks, including the shortest allowed gap. This constructs the claimed coding and its continuous inverse.

For this optional algebraic check, save the following code in the same directory as `run.py` under the name `membership.py` and execute `python3 membership.py`. It uses only the main checker’s definitions and the standard library. The main proof of chaos is independent of this check. The source notice and license for the return chart apply to the numerical data below.

```python
from run import K, S, E, X, Z, U, Q, solve, radii, add, sub, bmul, need

def ball(decimal):
    x = Q(decimal)
    return K.rat(x.numerator, x.denominator)

def row(data):
    return [ball(t) for t in data.split()]

def polynomial(coeff, x):
    y = Z
    for d in reversed(coeff):
        y = add(d, bmul(y, x))
    return y

A = row("0.08508337679997968 0.37698374722391487 0.43727280151327774")
F = [[U, Z, Z, Z],
     [Z] + row("-0.03471111563696471 0.017288667914616557 0.9972341638577219"),
     [Z] + row("-0.19172658145319724 0.12514163129176065 0.06653703415285836"),
     [Z] + row("-0.9808343674726676 0.9919882429138841 -0.03311865820246419")]
z0 = row("5.835445253503095e-06 -1.645657236275609e-05 1.1784435295728329e-05 "
         "-3.0212264358436116e-07 8.133111471922402e-08 -4.327616250486811e-10 "
         "-1.4293962429941098e-08 -5.377319542431261e-08 4.269050323074407e-08 ")
w0 = row("2.5e-06 ")
z1 = row("2.341853944412306e-05 -4.337233511389157e-06 1.2736080237999294e-05 "
         "-5.070230774168565e-08 -7.473377941296209e-08 3.1221604187533014e-10 "
         "1.4296017451670677e-08 5.3773201025085406e-08 -4.269048964468951e-08 ")
w1 = row("1.0325612255568681e-07 -9.139630431196906e-08 5.601463354360232e-08 "
         "-3.580016461401824e-08 2.324104496720695e-08 -1.084526549273834e-10 "
         "-4.2884362077108405e-09 -1.6131986306516422e-08 1.280710817589424e-08 ")

need(len(X) == 26, "number of boxes")
for i, x in enumerate(X):
    r = radii(i)[1:]
    h = [sum(abs(a[0])*b for a,b in zip(t[1:],r)) // S + 1 for t in E[1:]]
    rhs = [Z] + [sub((x[j][0],h[j]),A[j]) for j in range(3)]
    _, a, b, c = solve(F, rhs)
    s = bmul(add(b,ball("0.002")),K.inv(ball("0.0028")))
    need(100*K.mag(s) < 72*S and 10**9*K.mag(c) < 34*S, "s or c")
    for j,(z,w) in enumerate(((z0,w0),(z1,w1))):
        t = polynomial(w,s)
        need(K.lo_(t) > 0, "positive width")
        xi = bmul(sub(a,polynomial(z,s)),K.inv(t))
        if j == int(i == 7):
            need(100*K.mag(xi) < 33*S, "interior")
        else:
            need(K.hi_(xi) < -10*S or K.lo_(xi) > 10*S, "exterior")
print("All 26 chart checks passed.")
```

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

The return chart uses a subset of the numerical data from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos). This verifier uses a rounded basis matrix, omits sampled returns, and includes new trial points for the long cycle. The optional location check and companion note also use the origin, matrix and polynomial coefficients at their published precision, extracting the required fields and omitting sampled returns. The following notice and license concern that material.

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
