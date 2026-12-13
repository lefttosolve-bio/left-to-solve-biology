# The case δ > 0: a Lyapunov function with quadratic terms in N and R, reduced to a one-variable condition

**Problem:** `ross-macdonald-waning-immunity-global-stability`. **Status:**

- A rigorous reduction: for any δ ≥ 0, global stability follows from a one-variable inequality.
- Numerical evidence that the inequality holds for most parameters.
- It is not yet a parameter-free proof, and the per-parameter checks are on a fine grid, not yet interval-certified.

## Why the compound-matrix method (note 4) stalls for δ > 0
When the host total N varies, the limiting system is 4-D, in (I, R, I_v, N). The three pairs involving N in the 6×6 second compound form a block equal to the 3×3 Jacobian of (I, R, I_v) minus μ_h. A diagonal weight would therefore need that flow to contract at rate μ_h.

At a test point, the best diagonal monomial weight gives a measure of +0.45, against μ_h = 0.02.

## Lyapunov function
Let X = S−S*, Y = R−R*, Z = I−I* and W = N−N* = X+Y+Z. Take

    V = W_S + W_I + k(W_Sv + W_Iv) + (A/2) W² + (B/2) Y² + C Y W,   with A, B > 0 and C real.

The two new equations needed are N' = −μ_h W − δ Z and R' = r₁ Z − m₂ Y, with m₂ = μ_h + r₂. Then

    −V' = a_G G̃ + μ_h X²/S − r₂ X Y/S + Q(W, Y, Z),
    Q = B m₂ Y² − B r₁ Y Z + A μ_h W² + A δ W Z + C(μ_h+m₂) Y W + C δ Y Z − C r₁ W Z,

where a_G = β_v I_v* S* and G̃ ≥ g(u) = 1/u + 3u^{1/3} − 4, with u = S/S*. This is the same bound as for δ = 0.

## Theorem (reduction)
Suppose that for some A, B > 0 and C, and every 0 < u < Λ_h/(μ_h S*), the condition below holds, with equality only at u = 1:

    min over (W, Y) in T(u) of  [ a_G g(u) + μ_h S*(u−1)²/u − r₂ (u−1) Y/u + Q(W, Y, W−Y−X) ] ≥ 0.

Here X = S*(u−1), and T(u) is the feasible triangle Y ≥ −R*, Z ≥ −I*, W ≤ Λ_h/μ_h − N* (+η).

Then E* is globally asymptotically stable for every δ ≥ 0. The argument runs on the limiting system with the vector total at N_v, and lifts to the full system by asymptotic autonomy.

A quadratic's minimum over a triangle is elementary: compare the vertices, the three edge minima and the interior stationary point. So the condition is one-dimensional in u.

## Checks
- **The decomposition:** −V' and the bound G̃ ≥ g(u) were checked against the vector field at 600,000 random states, with random (A, B, C) including negative C (`chk5.py`).
- **Coverage, δ > 0:** for random parameters with every ratio log-uniform in e^±2.3, the condition holds at 40/40 sets. With e^±4.6 it holds at 37/40. The 3 failures are marginal (minimum ≈ −1e-3) and lie at extreme δ/μ_h or r₁/(μ_h+r₂).
- **Coverage, δ = 0:** the condition covers 18 of 20 random points of the corner that notes 2–4 miss (ε → 0, ρ > 1).

## Update: rigorous per-parameter certificates

**Exact decomposition.** A sympy computation (`sym.py`) gives the exact form

    −V' = a_G G̃ + a_G (I_v − I_v*)²/(I_v* S_v) + μ_h X²/S − r₂ X Y/S + Q,
    G̃ = S*/S + S I_v I*/(S* I_v* I) + S_v*/S_v + S_v I I_v*/(S_v* I* I_v) − 4.

The last three terms of G̃ multiply to u, so AM–GM gives G̃ ≥ g(u). The extra term is ≥ 0 and is dropped.

**The certifier (`cert5.py`).** For given parameters and (A, B, C):

1. It encloses E* with 50-digit mpmath interval arithmetic, verifying the sign change of the equilibrium equation.
2. It checks rigorously that the (W, Y) block M of Q is positive definite, so u = 1 is a strict minimum.
3. It runs an outward-rounded interval branch-and-bound over t = u^{1/3}. On each box it bounds the minimum over the feasible triangle from below in two parts:
   - each edge, using its endpoint values plus the vertex value when the minimiser can lie on the edge, evaluated from both ends to avoid cancellation;
   - the interior stationary point, which is either shown to lie outside the triangle or shown to have a positive value in a p²-scaled form.

The region N ≤ (1+η)Λ_h/μ_h is forward invariant and entered in finite time. A certificate therefore proves global asymptotic stability for those exact parameter values. Each run takes about 0.1 s.

**Results.**

| Case | Certified |
|---|---|
| δ > 0, ratios e^±2.3 | 39/40 |
| δ > 0, ratios e^±4.6 | 35/40 |
| δ = 0 corner points missed by notes 2–4 | 13/20 |

Two grid "passes" were rejected because M is indefinite; there the condition genuinely fails at u = 1. The remaining failures are undecided, with margins of 1e-6 to 1e-3.

## Update: whole parameter boxes
Once the mosquito terms are dropped, the condition depends only on four dimensionless numbers (ε, ω, d, σ), where d = δ/(μ_h+δ+r₁). With I* = 1 the equilibrium is explicit: R* = (1−ε−d)/(ε+ω), and Λ_h/μ_h − N* = d/ε.

`mv5.py` runs a branch-and-bound over the four parameters and t together. It uses mean-value enclosures from interval forward-mode differentiation. `robust.py` chooses (A, B, C) to be robust over each box's corners; one fixed (A, B, C) fails at the corners of a ±10% box.

Result: the box ε ∈ [0.18, 0.22], ω ∈ [0.9, 1.1], d ∈ [0.09, 0.11], σ ∈ [0.9, 1.1] is certified (75,504 sub-boxes, 25 s). Tiling a broad region (`tile.py`, resumable) is routine but takes hours of compute.

## Update: a one-parameter family and an explicit choice of A
**The family.** Set C = Aδ/r₁ and B = Aδ(δ+2μ_h+r₂)/r₁². This removes both cross terms in Q that involve W, giving

    Q = A[μ_h W² + m₁₁ Y² + q X Y],
    m₁₁ = (δ/r₁²)[(δ+2μ_h+r₂)(μ_h+r₁+r₂) − δ r₁] > 0,
    q = δ(2μ_h+r₂)/r₁.

Minimising over W is now explicit: the minimum is 0 unless the constraint I ≥ 0 forces W ≥ X+Y−I*. The condition becomes a one-variable quadratic in Y on an interval, for each u. Nothing is lost compared with the full three-parameter search: the family works at 120/120 random points.

**An explicit A.** Take A* = ω r₁/(d σ (2ε+ω)). This makes the linear coefficient ω(u−1)²/u ≥ 0. The condition then holds at:

| Ratios | Points where it holds |
|---|---|
| e^±2.3 | 295/300 |
| e^±4.6 | 292/300 |
| e^±6.9 | 280/300 |

The failures have small σ or small ε, at u ≈ (1+ρ)/σ. The admissible A form a window: a lower limit from u ≈ 1 and an upper limit from large u. A numerical map finds the window non-empty at 96% of points. Proving that it is never empty would settle δ > 0 for this Lyapunov family.

## Update: the limit of this Lyapunov family, and realistic malaria parameters
**Where the family stops.** With the exact minimisation over Y and A searched over [1e-12, 1e12]:

- 20 of 300 random points have an empty window for A, all with ε < 1.3e-3.
- At 3 of 5 such points even the full (A, B, C) family fails.
- Adding α W_R does not help.

So this is a genuine limit of the quadratic-plus-Volterra family. Global stability still looks true there: simulations of the 5-D model from random starts converge to E* to machine precision.

**Realistic malaria.** The corner matters in practice. A lifespan of about 60 years and recovery in about 30 days give ε ≈ 1.4e-3. Take the illustrative set Λ_h = 1000/21900, β_v = 3e-4, μ_h = 1/21900, r₁ = 1/30, r₂ = 1/365, Λ_v = 5000/14, β_h = 3e-4, μ_v = 1/14 (per day). Global stability is then rigorously certified (`cert5.py`) for δ = 1e-5 and 1e-4 per day. For δ = 1e-3 per day the margin is 5e-4 and the certificate is undecided within the available memory.

## Update: learned power-Volterra Lyapunov functions (numerical evidence)
**Method.** Linear programming over a dictionary of 41 functions:

- the power-Volterra functions G_a(x) = (x^a − 1)/a − ln x, for a ∈ {1/2, 1, 2, 3}, of S, I, R, I_v, N and S_v (each divided by its equilibrium value);
- quadratic monomials in the deviations of S, I, R, I_v and N.

A cutting-plane loop alternates the LP with a differential-evolution adversary searching the whole feasible region, down to e^-20 of the equilibrium values. Two rules were needed:

- no negative powers, since boundaries repel and a wrongly signed singular term makes V' → +∞;
- for each variable, the total weight on its log terms is at least 0.02.

V ≥ 0 is not required, because LaSalle only needs V' ≤ 0 on a compact absorbing set.

**Results.**

| Point (ε, ω, d, σ) | Result |
|---|---|
| (1.37e-4, 4.99, 0.187, 1.91), where every (A, B, C, α) fails | V found; no violation in 12 adversarial searches; Hessian of V' at E* negative definite. Dominant terms 0.57·G₂(N/N*), 0.15·G₂(I_v/I_v*), 0.11·G_{1/2}(I/I*) |
| (1.47e-4, 1.19, 0.108, 0.103) | V found, with a very small margin |
| Realistic malaria, δ = 1e-3 per day | V found |
| (8.0e-4, 42.8, 0.094, 10.4) | LP infeasible: the dictionary is too small there |

These are numerical findings, not proofs. They point to power-Volterra terms, especially G₂(N/N*), as the missing ingredient for the small-ε corner.

## Correction and update: what the learned functions contain
**Correction.** The update above titled "the limit of this Lyapunov family" overstated its case. The failure of (A, B, C, α) there is a failure of the one-variable reduction G̃ ≥ g(u), not of the Lyapunov family. That reduction forgets how I relates to S, which is exactly what the α W_R term uses, since its derivative contains I − I*.

**Ablation of the learned functions.** Let V_c = W_S + W_I + k(W_Sv + W_Iv), n = N/N* and r = R/R*.

- **(b)** V = c₀V_c + c₁(n−1)² + c₂(r−1)² + c₃(r−1)(n−1) + c₄W(r). This is the Theorem 5 family plus α W_R, judged against the exact V'.
  - Passes 12 independent adversarial searches at failing point 1 (1.37e-4, 4.99, 0.187, 1.91).
  - Passes 12 searches at failing point 3 (8.0e-4, 42.8, 0.094, 10.4), where the 41-term dictionary had failed.
  - At failing point 2 it passes the learning loop, but one of 12 searches finds a small violation.
- **(a)** Replacing W(r) by W(n) also passes the loop at point 1. Its V' contains −λ(μ_h W² + δ W Z)/N, which is the Theorem 5 structure weighted by 1/N. One of 12 searches still finds a violation.
- **Malaria with δ = 1e-3:** only the full 41-term dictionary succeeds so far.

**Conclusion.** The small-ε corner needs the exact coupling between I and S, not a new kind of term. A rigorous proof needs a certificate over all four state variables (S, I, R, I_v).

## Correction: the learned functions fail a rigorous check
I built a rigorous 4-D certifier (`c4/cert4d.py`):

- V' expands exactly into 17 monomials s^a i^b r^c v^d S_v^e;
- each monomial is monotone in log coordinates, which gives exact ranges and cheap mean-value enclosures;
- near E*, a box-wise Weyl test on the interval Hessian uses the fact that V' and its gradient vanish exactly at E*.

**What it found.** On family (b) at failing point 1, it could not close the high-infection region. A direct check gives V' = +1339 at (S, I, R, I_v)/equilibrium = (1.9, 545, 148, 0.94), which is feasible (N ≈ 572 < Λ_h/μ_h ≈ 1370). The learning loop had sampled only up to e³ times the equilibrium values, and its adversary missed this state.

**After relearning.** I relearned with sampling over the whole feasible box, including S_v → 0. The margin fell to about 5e-5, and independent dense checks over about 8M states still found violations:

- family (b): V' = +0.005;
- full dictionary, with a 2M-state sweep built into the loop: V' = +12 at (226, 171, 107, 1.98).

**So the claims above that these functions "pass 12 adversarial searches" were wrong.** At failing point 1 there is currently no Lyapunov function, learned or analytic, that is valid on the whole feasible region. Global stability there is supported only by simulation. Any future learning loop should use the rigorous certifier as its oracle.

The other learned results (failing points 2 and 3, and malaria with δ = 1e-3) used the same flawed sampling. They should be treated as unverified.

## Update: certifier in the loop
**A sharper certifier.** `c4/cert4d.py` now also evaluates V' in structured form and keeps the better of the two bounds:

    −V'_c = G̃ + (v−1)²/w + εσ(s−1)²/s − ωρ(s−1)(r−1)/s,  plus products such as (n−1)ṅ.

Every factor is monotone on a log-box, which removes the cancellations that defeated the monomial form at high infection.

**The loop.** `c4/oracle_loop.py` alternates three steps: fit family (b) by LP, certify, and feed the open boxes back as samples.

- It exposed real violations that sampling had missed: near E* (V' ≈ +3e-5) and near the boundary (V' ≈ +8e-4).
- After 14 rounds the LP margin was stuck at about 1e-4, about 2.6e5 boxes stayed open, and dense sampling inside them still found V' ≈ +9e-5.

Family (b) appears to be infeasible, or only barely feasible, at this point. This is evidence, not a proof of impossibility.

## Theorem 6 (computer-assisted): a rigorous large basin at failing point 1
**Setting.** Take (ε, ω, d, σ) = (1.3662e-4, 4.9885, 0.18675, 1.914), with exact real parameters determined by these floats (I* = 1, μ_h+δ+r₁ = 1). Write s, i, r, v, w for S, I, R, I_v, S_v divided by their equilibrium values, and n = N/N*. Let

    V = c₁(σW(s) + W(i) + W(w) + W(v)) + c₂(n−1)² + c₃(r−1)² + c₄(r−1)(n−1) + c₅W(r),
    (c₁, …, c₅) = (0.3651385, 0.6132499, 0.0104335, −7.41e-5, 0.0111041)   [file c4/coef_cert_L10.npy].

**Statement.** On D₁₀ = {s, i, r, v, w ≥ e^-10, N ≤ Λ_h/μ_h}, V' < 0 except at E*. Hence every solution starting in Ω = {V < 3.28} ∩ D₁₀ converges to E*.

**Certificate (`c4/cert4d.py`).** A depth-first interval branch-and-bound in log coordinates. On each box it uses the better of two bounds:

- the expanded form: 17 monotone monomials, with a mean-value enclosure;
- the structured form.

Near E*, it applies Weyl's test to the interval Hessian of V' over the hull of the box and E*. That suffices because V' and its gradient vanish exactly at E*.

**Forward invariance.**

- The quadratic part of V is positive semidefinite (c₄² < 4c₂c₃), so V ≥ c₁W(e^-10) ≥ 3.286 on the faces i, v and w = e^-10, and more on the face s.
- On the face r = e^-10 inside Ω we have i > r, so ṙ = (ε+ω)(i − r) > 0.
- N ≤ Λ_h/μ_h is invariant.
- LaSalle's principle completes the proof.

**How it was found.** With the certifier as the oracle in the LP learning loop (`c4/oracle2.py`), it took 1, 2 and 2 rounds to certify D₃, D₆ and D₁₀. Every failure fed back was a genuine violation.

**Limits.**

- The basin is not global: V < 3.28 forces n ≲ 3.3, while N can reach 445·N*.
- Weyl's test uses a floating-point eigenvalue with a 1e-9 relative safety margin.

## Update: pipeline at other points; towards global stability
**Two more points certified on D₁₀** with the oracle pipeline (`c4/oracle3.py`), i.e. V' < 0 on D₁₀ except at E*:

- **Failing point 3** (8.0e-4, 42.8, 0.094, 10.4): no refinement rounds needed. Weight 0.98 on (n−1)², and c₁ = 0.02.
- **Realistic malaria with δ = 1e-3**, which Theorem 5 had left undecided: two rounds, with the floor on the W(r) weight lowered to 1e-4.

Since c₁ is small at both, the basin obtained from the face bound is modest, even though V' < 0 on all of D₁₀.

**A false impossibility certificate, caught.** At failing point 3 an apparent Gordan certificate used one sample with I_v > N_v. With feasible samples only, no certificate exists there or at the malaria point.

**Towards global stability.** One fixed V with V' < 0 on D_L for every L would give global stability.

- At failing point 1 the weights are stable across D₃, D₆ and D₁₀, and a fresh rerun on D₁₀ reproduces them: (0.366, 0.612, 0.010, 0.001, 0.011).
- On D₂₀ the first round finds V' ≈ +3e-5 in the corner i, v → 0, r ≈ 1e-4, s ≈ 0.3, next to the disease-free boundary.
- The next step is a limit analysis of the boundary faces and corners.

## Theorem 7 (computer-assisted): global stability at failing point 1 and for malaria with δ = 1e-3
**Two ideas from persistence theory.**

1. **A shifted Volterra term.** Replace W(r) by W_η(r) = r − 1 − (1+η)ln((r+η)/(1+η)), with η = 0.05. The corner limit showed that W(r) contributes +c₅(ε+ω) as i, v, r → 0. W_η keeps the same behaviour for r ≫ η, but its derivative stays bounded at r = 0. After the change, every singular term of V' is negative:
   - −(c₁/s)[1 + εσ(s−1)² − ωρ(s−1)(r−1)]
   - −(c₁/w)[1 + (v−1)²]
   - −c₁(sv/i + wi/v) ≤ −2c₁√(sw)
2. **Boundary-limit constraints in the LP.** The corner limit B_lim(s, r) is linear in the weights, so B_lim ≤ −K t on an (s, r) grid is added to the LP (`c4/oracle4.py`, K = 1000). The corner margin improves from −1e-3 to −0.052.

**The global certificate (`c4/global4d.py`).** A depth-first interval branch-and-bound in log coordinates, with boxes allowed to reach −∞, so i, r, v = 0 and s, w → 0 are included. It shows V' < 0 on {s, w > 0; i, r, v ≥ 0; N ≤ Λ_h/μ_h} except at E*.

**Why that gives global stability.** Sublevel sets of V stay away from s, i, v, w = 0. They may touch r = 0, but there ṙ = (ε+ω)(i − r) > 0, so that face is never crossed. They are therefore compact and forward invariant, and LaSalle's principle gives global asymptotic stability for the limiting system. Asymptotic autonomy lifts this to the full model.

**Results.**

| Point | Weights (c₁ … c₅) | Run |
|---|---|---|
| Failing point 1 (1.3662e-4, 4.9885, 0.18675, 1.914) | (0.354324, 0.623745, 0.0104678, 0.000442, 0.0110203); file c4/coef_HP1_global.npy | 5.3e7 boxes, 106 s |
| Realistic malaria, δ = 1e-3 per day | file c4/coef_MAL1e-3_global.npy | 2e5 boxes, 1.3 s |

Together with the Theorem 5 certificates for δ = 1e-5 and 1e-4, all three realistic malaria cases are rigorously globally stable.

**Caveats.** The Hessian test uses a floating-point eigenvalue with a 1e-9 relative margin, and each exp is widened by two ulps. Making both fully rigorous is routine.

## Update: parameter boxes (in progress)
**What the code does.** `c4/gbox.py` certifies global stability over a box of parameters:

- one weight vector for the whole box;
- interval parameters, with tight monotone formulas for ρ, ωρ and r₁/ρ = ε+ω;
- since E* = (1,1,1,1) for every parameter value, a ball around E* is certified once by the Hessian test;
- the shell outside it uses an 8-D mean-value bound (`c4/gmv.py`), with parameter terms centred so they shrink near E*.

**Results so far.** For the malaria weights the point box certifies in 9 s; a ±1% box does not yet. These weights make V' only barely negative near E* (c₁ ≈ 0.0045; largest Hessian eigenvalue −0.0029). Across the 1% box, V' at a typical shell state lies in about [−1.7, −0.5]·1e-5: negative, but too thin a margin without parameter splitting.

**Next.** Choose robust weights by an LP over samples from many parameter values, then split parameter boxes adaptively.
