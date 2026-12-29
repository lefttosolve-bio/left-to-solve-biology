# A firing fold, local delay, and four saddle cycles in the 1952 Hodgkin–Huxley model

We consider the [space-clamped equations at leak reversal 10.613 mV](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles). The exact interval in `claim.json` encloses the current of the nondegenerate fold near 6.260321274514 µA/cm². The interval follows the earlier result of [AkiRA-COM-FP in #176](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/176). We check it locally with different trial radii and Taylor order, bound delay and recovery coefficients, and study the firing dynamics at fixed model parameters. The prior sensitivity calculation [#258](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/258) varied the parameters instead.

## Reproduce and interpret the checks

Run the following commands separately in Python 3.12. The default check uses Python 3.12’s `math.sumprod` with integer inputs. Each check needs only the supplied `run.py`, the standard library and a successful exit. No network access is needed.

| Command | Scope |
|---|---|
| `python3 -I run.py` | Primary project check. Proves enclosure of four saddle cycles and their chart locations, then checks the local fold, period, transversality, quadratic coefficient and delay constants. The final JSON interval concerns the fold current. |
| `python3 -I run.py --frequency` | Supplemental global check. Reruns the baseline fold and equilibrium proof, joins 97 continuation patches, checks stable firing and bounds the frequency derivative. Read both derivative minima as specified below. |
| `python3 -I run.py --points` | Supplemental point checks. Encloses four periods using selected shooting patches, including the 60 Hz inversion test. |

The project runner calls the first command. The other two checks are separate because the global calculation alone came close to the ten-minute budget on the test machine. The mathematical arguments and their interpretation require review. A successful numerical comparison of the fold interval cannot validate all three results by itself.

**Joint consequence of the three checks.** At exactly 7.8575827403 µA/cm², the stable cycle on the branch from the fold has period in (16.138877300740, 16.138877300742) ms. Its period interval is disjoint from all four saddle intervals below. The same current is in the open interval of stable rest and stable firing. Thus the same differential equations have at least five distinct periodic solutions and a stable equilibrium there. The two crossing sections specify where we measure a complete period. The periods are intrinsic to the orbits. These results neither classify all possible solutions nor prove chaos.

The [companion note](../../../notes/hodgkin-huxley-fold-of-cycles/bigdog69-lab-2.md) derives the limit laws for a small sudden current drop, gives the logarithmic time correction and includes a separate numerical illustration. The exact checks of the constants run in the primary command. The double-precision illustration does not enter the certificate.

### Runtime and precision of the default check

On one logical CPU with Python 3.12, networking disabled and a 2 GiB address-space limit, the default run took 102 seconds versus 214 seconds for `d150308` on the same host. These are local wall times. Runner load and hardware affect the time.

The saddle output, including the four contraction bounds and chart coordinates, matched that revision byte for byte. All six delay and recovery intervals were identical. The new enclosures of the trace minus one, quadratic coefficient, current transversality, period, period derivative and fold current lie strictly inside their earlier intervals. In particular, the width of the computed fold-current interval decreased from approximately $3.47 \times 10^{-39}$ to $2.29 \times 10^{-40}$ µA/cm². Both runs satisfy the same `claim.json`. Neither supplemental mode changed.

### How the default check evaluates the rates

Both local calculations share work across derivative directions. For a rate $f$ expanded in $d=(u-u_0)/16$, write $d=D+H$. The scalar time series $D$ has zero constant term. The remaining terms $H$ carry the derivative directions. For the saddle calculation and the fold residual, $H^2=0$. The mixed derivatives of the fold use $H^3=0$. Thus the following formula is exact in these algebras.

$$f(D+H)=f(D)+f'(D)H+f''(D)H^2/2.$$

In the mixed calculation, $H^2/2$ has coefficient $H_e H_j$ in direction $e n_j$ because $e^2=n_i n_j=0$. The term $f'(D)H$ still includes the mixed input. Since $D(0)=0$, the coefficient of time degree $k$ uses scalar powers only through $D^k$. For the second derivative this requires rate coefficients through $k+2$. The code forms each row of scalar powers before appending it to the stored series. For squares, swapping factors and reversing the time index gives identical integer sums for both centers and radii. The code doubles these paired contributions before outward rounding.

The saddle calculation uses the same 1,817 steps and the same box radii as revision `d150308`. The function `orders` chooses separate Taylor orders for the center and derivative calculations by orbit and step. The orders only choose the polynomial degree. Each step still bounds its own remainder on the full proposed tube and requires strict inclusion. Every row of the contraction test is checked.

## Local fold and delay coefficients

The function `verify_local_fold()` uses the local code and trial data of AkiRA-COM-FP's [PR #176](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/176), pinned to [commit 54ac40e](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/run.py). It retains the integer ball arithmetic, shooting system, section projection and contraction tests. It evaluates the derivatives as described above, narrows the trial radii, raises the Taylor orders and adds exact rational checks of the asymptotic delay and recovery coefficients. The two calculations share substantial code, so a software error could affect both.

### Local verification argument

The calculation finds one local nondegenerate fold of periodic orbits at the original leak reversal 10.613 mV. The upstream [mathematical notes](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/README.md) give the detailed definitions and arithmetic for sections 1 through 5. The argument has five steps.

1. Solve a closed chain of 48 time integrations coupled to a neutral vector transported around the orbit. The first point lies in the section at 20 mV with increasing voltage. The final integration stops at the next rising crossing. The three free starting gates, one current, three starting tangent entries and 47 pairs of four-dimensional state and tangent vectors give 383 unknowns. The tangent has h component one at the section.
2. Bound both the residual at the trial center and the derivative of this system on a narrow box. The state and tangent radii are $2^{-92}$, as is the current radius. The extra trial bound on the current component of the tangent is $2^{-128}$ and contains zero. The derivative calculation uses Taylor order 24 over 345 steps and 128 fractional bits. The residual uses order 35 over 690 half-steps and 192 bits. The projected crossing time and derivatives use the implicit equation for reaching 20 mV. All intermediate upward crossings are excluded, giving the least period.
3. For the equations $G(z)=0$, a computed matrix $R$ and component radii $r>0$, the strict componentwise inequality $|RG(z_c)|+\sup|I-RDG|r<r$ proves the contraction of $z\mapsto z-RG(z)$ in the maximum norm weighted by $r$. It implies $R$ is nonsingular and gives an actual solution. Residual size alone would not establish existence.
4. The section derivative has multiplier one by the transported tangent equation. The two other multipliers have a sum of modulus less than one, namely $|\lambda_2+\lambda_3|<1$, and product between zero and one. The latter follows from the strictly negative divergence and Liouville’s formula because the flow multiplier is one. The quadratic Schur conditions thus hold and the unit multiplier is simple. The normalized left eigenvector and second derivatives give $a<0<b$. This proves nondegeneracy and the direction toward larger current.
5. The derivative of the period with respect to the initial h gate along the branch comes from the last arrival time applied to the transported tangent. Every prior arc has fixed duration and the current derivative vanishes at the fold. Further interval operations use rational arithmetic. Integer square roots rounded outward control $\sqrt{-ab}$. Machin's identity and alternating arctangent sums enclose $\pi$. For the mathematics of the limiting coefficients, see the accompanying delay proof.

The supplemental frequency mode supplies the global continuation and equilibrium checks. Its output interval is the current of the fold. The interpretation of the inequalities and the limiting formulas requires mathematical review.

## Four saddle cycles at one input current

At the exact current **J = 7.8575827403 µA/cm²** and leak reversal 10.613 mV, the 1952 space-clamped Hodgkin–Huxley system at 6.3 °C has at least four distinct saddle periodic orbits. Each has one expanding and two contracting transverse directions. The labels follow Chase Hendrick. The table gives open bounds for minimal periods and two transverse multipliers over one full period.

| Orbit | Upward returns | Minimal period in ms | Weakly contracting multiplier | Expanding multiplier |
|---|---:|---:|---:|---:|
| A | 1 | (15.850307654, 15.850307655) | (0.2838, 0.2839) | (33, 34) |
| B | 1 | (17.802115355, 17.802115356) | (−0.1902, −0.1901) | (−511, −509) |
| C | 1 | (22.655239853, 22.655239854) | (0.00046, 0.00048) | (28,141,000, 28,142,000) |
| AB | 2 | (34.523101724, 34.523101725) | (−0.0449, −0.0448) | (−57,340, −57,339) |

The third transverse multiplier is in (0, 0.0001) for every orbit. The autonomous flow has phase multiplier 1. For C, an infinitesimal perturbation parallel to the expanding eigenvector grows by a factor exceeding 28 million over one period in the linear approximation.

### Current convention and prior work

[Guckenheimer and Oliva (2002)](https://pi.math.cornell.edu/~gucken/PDF/hh_chaos.pdf) give numerical evidence for chaos. [Hendrick’s reconstruction](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/REPORT.md) identifies the section direction and current convention. We refine [his numerical points](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/hp_points.json) for initial guesses. No priority for identifying the cycles is claimed. The section here is the upward crossing of u = 4.5 mV in depolarization coordinates. Input and leak reversal enter the voltage equation only through J + 0.3 Eₗ. Thus 7.8617827403 at Eₗ = 10.599 gives exactly 7.8575827403 at Eₗ = 10.613 in the positive depolarizing-current convention.

### Verification in `verify_saddles()`

All four checks and the return-region test below use the embedded data and standard library only. Require one PASS per orbit and a final PASS for chart membership. The seeds are trial centers with no proof authority.

1. **Integration.** This function adapts the [dyadic interval and Taylor kernel from AkiRA-COM-FP’s #176](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/README.md), with the section at 4.5 mV. Ball centers and radii have denominator S = 2¹⁶⁴. First-order jets propagate four derivatives. The Taylor remainder on the entire proposed tube gives a strict enclosure test at each step for the center and the box with derivatives. On the last step, strict crossing and positive voltage derivative give a unique arrival. A fixed-time derivative w there is projected to w − f wᵤ/fᵤ using the vector field f.

2. **Closure.** Use one four-dimensional unknown per step, indexed 0 through N−1 cyclically. Set Fⱼ(x) = xⱼ₊₁ − Φⱼ(xⱼ). Each map is fixed-time flow except for the final section crossing. The first map fixes the initial voltage at 4.5, so its derivative has a zero first column. The final equation enforces that same voltage at the solution. The next center is the rounded scalar flow except on the last step, which returns to the first center. The code encloses F at the center and DF on the full box of common radius ρ = R/S. It evaluates derivatives with identity initial data and imposes the zero first column afterward.

3. **Contraction.** The routine `bind` constructs a point preconditioner G one block row at a time. For every scalar row l it directly checks

   |(G F(center))ₗ| + ρ ∑ₖ |(I − G DF)ₗₖ| < ρ.

   To verify the scaling, fix output block i and coordinate k. Let vⱼ be the corresponding row’s block j of G. For derivative centers Dⱼ, block j of that row of I − G DF is 𝟙(i=j) eₖᵀ + vⱼ Dⱼ − vⱼ₋₁. Starting with vₙ₋₁, the code floors the first two terms to the 1/S grid to choose the preceding row vector. The four coordinate errors total at most 4/S. The wraparound residual is checked explicitly. Each entry in `eta` bounds the absolute center residual plus ρ times the corresponding row sum of derivative radii in units of 1/S². Thus `worst` bounds the row expression above in units of 1/S³ and is compared with RS². The map x ↦ x − G F(x) contracts the product box into itself. The strict derivative bound implies G is invertible, so the unique fixed point in this box solves F = 0.

4. **Minimal periods.** Each nonterminal step either avoids 4.5 or has strict voltage monotonicity and endpoints determining all crossings. The initial departure is upwards. A, B and C have no other upward crossing before the final one. AB has a single intermediate upward crossing strictly outside the possible half-period interval. A proper repetition would have to be a double traversal with a crossing at half the period. The four disjoint period intervals then distinguish the orbits.

5. **Stability.** Let p(z) = z³ − t z² + c z − d be the characteristic polynomial of the full-period return derivative on the section. Multiplying the constrained step derivatives gives that three-dimensional derivative augmented with a zero voltage row and column. Its trace is t. The trace of its second exterior power is c. The checker multiplies the exterior powers of the individual steps to retain precision. Liouville’s formula gives d = exp(∫ div f dt) because the start and end have the same transverse speed. On the checked tubes the gates are positive and u < 36, so βₘ = 4 exp(−u/18) > 1/2 and div f < −0.3 − 1/2. Every period exceeds 15 ms, giving 0 < d < exp(−12) < 0.0001. Thus p(0) < 0. The verifier checks p(0.0001) > 0 and opposite strict signs at the endpoints of each other listed multiplier interval. This accounts for all three roots.

### What the two proposed regions establish

The embedded A, E and hsets fields come from [Hendrick’s horseshoe_Jgo.json](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json), SHA-256 `c7404054f7f83f96ceba2dfe281196ae2d3ed8c03859b1a245f48c998c4ffbda` for the full source file. Each decimal in these fields is interpreted exactly. The sampled returns are unused.

For the gate vector x solve x = A + E c. The region coordinates are ξ = (c₁ − z(s))/w(s), s = (c₂ + 0.002)/0.0028 and ζ = c₃/0.000001, with coefficients for z and w in ascending powers of s. All three coordinates must be in [−1,1]. The checker uses exact rational inversion and dyadic interval evaluation on each certified section box. For the second point of AB it saves the starting center of step 261 when it verifies the intermediate upward crossing. It encloses the full node box at that same center with a separate order-32 integration and projects to the crossing.

A is strictly inside N_A only, B strictly inside N_B only and C outside both. AB visits the interiors of N_A then N_B, each time outside the other region. Thus all four individual one-step transitions occur. These examples leave arbitrary sequences of transitions unproved. Proving a horseshoe by covering relations would require control over entire regions. No proof of chaos is claimed.

## Firing frequency along the branch from the fold

Consider the [space-clamped 1952 Hodgkin–Huxley model](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles), with leak reversal 10.613 mV and time in milliseconds. Write $F$ for the current of the fold near 6.260321274514 µA/cm². Use $T$ for the minimal period and $f=1000/T$ for firing frequency in Hz.

On the stable firing branch that starts at this fold, **frequency is strictly increasing for every current $F<J\le 9.81$**. The calculations bound $df/dJ$ from below by **2.5 Hz per µA/cm²** everywhere in that interval. The unstable branch has the opposite sign on the two-branch interval $F<J\le 6.2604$. Thus the same current just above the fold gives two nearby firing orbits, one faster and one slower than the fold orbit. The faster orbit is stable.

A consequence is that the firing rate locates a unique current on the stated stable branch. For example, exactly **60 Hz** corresponds to a current strictly between **7.358080536479 and 7.358080536483 µA/cm²**. The proof covers every current in an interval, including the gaps between the chosen numerical examples.

| Position on the stable branch or its closure | Frequency in Hz, rounded |
|---|---:|
| Fold, $J=F$ | 50.263277256 |
| $J=7.358080536481$ | 60.000000000 |
| $J=7.8575827403$ | 61.962178742 |
| $J=8$ | 62.469886376 |
| First loss of equilibrium stability, $J\approx 9.775438$ | 67.748038441 |
| $J=9.81$ | 67.837628621 |

The fold orbit itself has a neutral multiplier. For every current strictly between the fold and the first loss of resting stability, stable resting and firing solutions coexist. An observation of rest therefore cannot determine the current by inverting this firing curve. No claim is made about all orbits in phase space, all currents, all initial conditions, or real neurons.

[AkiRA-COM-FP's #176](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/176) supplies the fold, the connected stable branch, and the equilibrium check. The additions here enclose the derivative of the period over that branch, refine local fold coefficients, and invert the firing curve for a selected frequency. The earlier [#258](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/258) varied model parameters to study the two current thresholds. This calculation keeps the original parameters fixed. These are proposed computer-assisted results with no priority or independent peer-review claim.

### Shape at onset

Set $\Delta =J-F>0$, using numerical current values in µA/cm². Let $s=h$ at the rising crossing of $u=20$ mV. Write $\lambda$ for the eigenvalue of the three-dimensional return derivative tending to 1 at the fold. In the following expressions the top signs describe the stable branch. The coefficients shown are rounded. Each formula with its exact coefficient has an $O(\Delta )$ remainder.

| Observable | Leading expression |
|---|---|
| $s-s_*$ | $\pm 0.10267161446413\sqrt{\Delta}$ |
| $T-T_*$ in ms | $\mp 4.58040074817130\sqrt{\Delta}$ |
| $f-f_*$ in Hz | $\pm 11.57191089435270\sqrt{\Delta}$ |
| $\lambda -1$ | $\mp 8.16178095334093\sqrt{\Delta}$ |

Consequently the linear relaxation time $-T/\log \lambda$ of the stable cycle along this mode grows as $2.43761022579000/\sqrt{\Delta}$ ms. The frequency has a finite positive limit at the fold while its derivative diverges. The limiting coefficients do not bound the error at a particular finite $\Delta$.

### Derivation of the coefficients

Let $P$ be the first return map on the section, $v$ a right eigenvector for 1 normalized by $v_h=1$, and $\ell$ the left eigenvector with $\ell v=1$. At the fold define

$$
a=\tfrac12\ell P_{yy}[v,v],\qquad b=\ell P_J,\qquad C=\sqrt{b/(-a)},\qquad M=2\sqrt{-ab}.
$$

The baseline encloses a simple unit multiplier and two strictly contracting multipliers. It proves smoothness of the branch in $s$ and $a<0<b$. Differentiating the fixed point equations gives $J_s=0$, $y_s=v$, and $J_{ss}=-2a/b$. Thus $s-s_*=\pm C\sqrt{\Delta}+O(\Delta )$. Differentiating the simple eigenvalue of $P_y$ at the fold gives $\lambda_s=2a$. The multiplier coefficient has magnitude $M$, and the relaxation coefficient is $T_*/M$.

For the period, the first 47 shooting arcs have constant lengths. Only the arrival time $\tau$ of arc 48 varies. Its derivative with respect to the starting state of that arc is computed by implicit differentiation of the crossing equation in #176. Because $J_s=0$, the period derivative is $T_s=\tau_y v_{47}$, where $v_{47}$ is the four-component tangent at the start of the last arc, indexed from zero. Numerically $T_s$ is about $-44.61214301613443$. The period and frequency coefficients have magnitudes $-T_s C$ and $-1000 T_s C/T_*^2$.

The code first proves the original contraction. Its componentwise error bounds place the same root within $2^{-90}$ of every center coordinate. The additional derivative pass uses this smaller box with one extra unit of rounding at 128 fractional bits and time Taylor order 28. It retains the original checks of transversality and first return. Positive square roots are enclosed with integer square roots on a decimal grid. The printed time-delay coefficients are $\pi /M$, $\pi T_*/M$ and their multiples by 3/2 for the two local switching protocols. The code bounds $\pi$ with Machin's identity and alternating arctangent sums. The separate logarithmic correction coefficient $T_s/(2a)$ lies between 0.56120113665833 and 0.56120113665835 ms.

### Why the global derivative check works

See [the original verification argument](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/README.md) for the interval arithmetic, crossing checks, continuation and stability tests.

1. For each validated patch the independent variable $t$ ranges over $[-1,1]$. Its physical coordinate, either $s$ or $J$, increases affinely. The vector $z(t)$ of shooting unknowns includes the duration of the final arc. Earlier durations are affine in $t$. The baseline already encloses the current derivative of each arc on $s$ patches. A new variational column solves the same forced linear system on $J$ patches. Since the current is the independent variable there, its radius as an unknown is zero. The extra column is removed from the matrices used for the original shooting and stability checks.
2. Write $E(z,t)=0$ for the matching equations and $\widehat z$ for their affine predictor. At the true solution, let $g=E_z\widehat z_t+E_t$. Each component is computed from state sensitivities, current sensitivities, endpoint velocities times duration slopes, and the next node's predictor derivative. Using the original preconditioner $R$ gives $z_t=\widehat z_t-(R E_z)^{-1}R g$. The componentwise enclosure $G\ge |I-R E_z|$ satisfies $G r\le \rho r$ for a positive vector $r$ and $\rho <1$. If $|Rg|\le \mu r$, the magnitude of the correction is at most $\mu r/(1-\rho )$. Eight rounds of the componentwise estimate $x\le |Rg|+Gx$ sharpen the enclosure. In the final row, adding all predicted arc-time slopes and subtracting the correction encloses $T_t$. The original solver also bounds $J_t$ on $s$ patches. On $J$ patches $J_t$ is known exactly.
3. For each patch let $U$ be an upper bound on $T_t$, $D$ an upper bound on $|J_t|$, and $B$ an upper bound on $T$. Every patch gives $U<0$. The lower bound $1000(-U)/(B^2 D)$ for $|df/dJ|$ applies wherever $J_t\ne0$. The calculation never divides by a possibly vanishing $J_t$. The smallest lower bounds rounded down to six decimal places are 23.201457 on the 33 section-coordinate patches and 2.515051 on the 64 current patches. The program explicitly checks a conservative 2.4 threshold and prints the tighter minimum on each group. To verify the stated bound, require both printed minima to exceed 2,500,000 in units of one millionth. The sign of $J_t$ follows from the original curvature and continuation tests. On the stable branch the sign is positive. On the local unstable branch it is negative.

### Inverting the curve at 60 Hz

The supplemental check uses current patch 41, counting from zero. It takes the exact rational current $J_0=7.358080536481$. At this current a numerical search suggested a period near $50/3$ ms. That estimate serves only to choose the rational trial current. The interval argument uses the patch's original uniqueness box and five successive corrections. For each shifted predictor $z_0$ the code checks that it remains in the box, evaluates the residual with halved microsteps, and applies the mean value theorem to obtain the enclosure

$$
  |z-z_0|\le |R E(z_0,t)|+G|z-z_0|.
$$

Starting from the box radii plus the shift magnitudes, 40 monotone upper-bound iterations enclose the final duration. The other arc times are affine. The computed frequency satisfies $|f(J_0)-60|<3\cdot 10^{-12}$ Hz. Moving either way by $2\cdot 10^{-12}$ in current changes frequency by more than $5\cdot 10^{-12}$ Hz. Continuity and strict monotonicity give the stated unique current bracket. On patch 47 it also encloses the period of the stable orbit at $J=7.8575827403$ between 16.138877300740 and 16.138877300742 ms. This interval is disjoint from the four saddle periods checked by the saddle calculation. The same method on current patch 63 encloses the frequency at $J=9.81$ and at the first equilibrium crossing.

### Reproducing the frequency and current checks

The two additional modes live in the same file and use only Python 3.12 and its standard library. Both work offline. The global mode embeds the certificate and interval routines from [AkiRA-COM-FP's original verifier](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/54ac40e7de20057b06de5b132125d40605571084/evidence/hodgkin-huxley-fold-of-cycles/AkiRA-COM-FP-1/run.py) at commit `54ac40e7de20057b06de5b132125d40605571084`, SHA-256 `2c33feb3e6e594629057af8e2226a0c9745aa601960d075df3678a0851be1574`. It extends the patch derivatives as described above. An error in the shared interval implementation could affect all checks that use it.

```sh
python3 -I run.py --frequency
python3 -I run.py --points
```

Require a successful exit from each command. The first reruns the original fold, equilibrium, stability and continuation checks with the derivative extension. It prints the fold current interval as JSON and the patch counts, derivative minima and local coefficients on the diagnostic stream. Look for the counts 33 and 64 and lower bounds 23,201,457 and 2,515,051, respectively, in millionths of Hz per µA/cm². The second command prints enclosures for the four selected inputs or input intervals and ends with `All supplemental checks passed.` It contracts the required shooting patches independently. Its interpretation as an inversion on the connected stable branch relies on the global calculation.

These modes are separate from the default run to respect the 600-second project budget. In local testing the unbundled global calculation took 577.2 CPU seconds and the four point checks took about 47 seconds. Runtimes vary by host. A pass of the default command alone does not establish these global or pointwise extensions.

## Source notice for the return chart

The return chart uses a subset of the numerical data from [Chase Hendrick's hh-dynamics](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos). The verifier embeds the chart definitions, omits the sampled returns, and uses refined trial points for the four cycles. The following notice and license concern that material.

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
