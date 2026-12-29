# Ross-Macdonald SIRS-SI model with waning immunity: the endemic equilibrium is unique and locally stable for all parameters (Lean-checked), globally stable when δ = 0 (proof on paper), and globally stable on a parameter region with δ > 0 (Lyapunov function, exact computer check)

Problem: `ross-macdonald-waning-immunity-global-stability`
(https://lefttosolve.com/biology/p/ross-macdonald-waning-immunity-global-stability).

**Status: partial results. This note does not prove the formal statement.** The statement proposed in
pull request #38 says: for every legal parameter set with `R0 > 1` there is exactly one endemic
equilibrium `E*`, and it is globally asymptotically stable in the interior. Four things are done here
(the fourth was added in the second version of this note).

1. **Lean-checked:** the first conjunct, word for word (`∃! e, EndemicEq P e`).
2. **Lean-checked:** at `E*` every eigenvalue of the Jacobian has negative real part, for every legal
   parameter set (every `r2 > 0`, every `δ ≥ 0`). The problem page lists local stability for `r2 > 0` as
   a sub-target that the source does not prove. It also means that a counterexample cannot come from a
   Hopf bifurcation of `E*`: if the conjecture fails, it fails by a periodic orbit (or another invariant
   set) coexisting with a stable `E*`.
3. **On paper, not formalized:** for `δ = 0`, the "first target" of the problem page, `E*` is globally
   asymptotically stable for all parameters with `R0 > 1`. The argument is the Li-Muldowney second
   compound criterion on the three-dimensional limiting system, with two different coordinate systems
   for `r1 ≤ r2` and `r2 ≤ r1`. It rests on four standard theorems that are not in Mathlib, so it is
   offered for human review and is not a machine-checked result.

4. **On paper, with the inequalities checked in exact arithmetic by the script at the end:** a
   Lyapunov function for the full five-dimensional system, `V = ½ uᵀQu + c (W − W* − W* ln(W/W*))` with
   `W = I + κZ`, `κ = β S*/μ_v`, proves global asymptotic stability whenever eight explicit 5×5 matrix
   inequalities in `(Q, c)` hold. They are verified for every parameter set with
   `4 ≤ βΛ_v/(μ_v μ) ≤ 8`, `4 ≤ β_hΛ_h/μ² ≤ 8`, `1 ≤ μ_v/μ ≤ 2`, `1/4 ≤ δ/μ ≤ 4`, `1 ≤ r1/μ ≤ 2`, `1 ≤ r2/μ ≤ 2`:
   the first global result with `δ > 0` and `r2 > 0`. Numerically the inequalities hold for about 90 %
   of parameter sets with comparable rates, and fail when vectors turn over much faster than hosts
   recover and lose immunity, which includes most realistic malaria parameters.

Open after this note: global attraction when `δ > 0` outside the range of item 4 (in particular for
fast vectors), and a formal proof of global attraction in any case.

Notation: hosts `S, I, R` (`= x 0, x 1, x 2`), vectors `X = S_v, Z = I_v` (`= x 3, x 4`),
`μ = μ_h`, `β = β_v`, `a = μ + δ + r1`, `b = r2 + μ`, `N = Λ_h/μ`, `M = Λ_v/μ_v`.

## What is proved in Lean

With the definitions of pull request #38 copied unchanged (`State`, `Params`, `Params.Legal`,
`InInterior`, `field`, `R0`, `EndemicEq`, and the stability definitions, which are not used), the Lean
file at the end of this note proves, with no `sorry` and only the axioms `propext`,
`Classical.choice`, `Quot.sound`:

```lean
theorem endemicEq_existsUnique (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    ∃! e : State, EndemicEq P e

theorem EndemicEq.R0_gt_one {P : Params} (hP : P.Legal) {e : State} (he : EndemicEq P e) :
    1 < R0 P

noncomputable def jacobian (P : Params) (x : State) : Matrix (Fin 5) (Fin 5) ℝ :=
  !![ -P.betav * x 4 - P.muh, 0, P.r2, 0, -P.betav * x 0;
      P.betav * x 4, -(P.muh + P.delt + P.r1), 0, 0, P.betav * x 0;
      0, P.r1, -(P.r2 + P.muh), 0, 0;
      0, -P.betah * x 3, 0, -P.betah * x 1 - P.muv, 0;
      0, P.betah * x 3, 0, P.betah * x 1, -P.muv ]

theorem hasFDerivAt_field (P : Params) (x : State) :
    HasFDerivAt (field P) (Matrix.toLin' (jacobian P x)).toContinuousLinearMap x

theorem endemicEq_linearly_stable (P : Params) (hP : P.Legal) (e : State) (he : EndemicEq P e)
    (z : ℂ) (v : Fin 5 → ℂ) (hv : v ≠ 0)
    (hzv : ((jacobian P e).map (algebraMap ℝ ℂ)).mulVec v = z • v) : z.re < 0
```

`endemicEq_existsUnique` is exactly the first half of `statement`. `EndemicEq.R0_gt_one` is the
converse (an endemic equilibrium exists only if `R0 > 1`), so the threshold in the statement is the
right one. `endemicEq_linearly_stable` says: every complex eigenvalue of the Jacobian at an endemic
equilibrium lies in the open left half-plane.

## How to check it

Copy the Lean block at the end of this note into a file, say `Check.lean`, in a clone of this
repository (Lean v4.33.1, Mathlib v4.33.1, the pins of `lean-toolchain` and `lake-manifest.json`),
append the line
`#print axioms Bio.ross_macdonald_waning_immunity_global_stability.endemicEq_linearly_stable`
and run `lake env lean Check.lean`. It takes about 45 seconds once Mathlib is built and prints
`[propext, Classical.choice, Quot.sound]`. The file is 880 lines, imports only Mathlib, and uses no
`native_decide`, no `decide`, no custom axioms or options.

## The endemic equilibrium (`endemicEq_existsUnique`)

At an interior zero of the field, `R = r1 I / b`, `X = Λ_v/(β_h I + μ_v)`, `Z = β_h X I/μ_v`, and
dividing `β Z S = a I` by `I > 0` gives `S = a μ_v (β_h I + μ_v)/(β β_h Λ_v)`. The first equation is then
linear in `I`:

    I · β_h (β Λ_v (a b − r1 r2) + μ a μ_v b) = b (β_h β Λ_h Λ_v − μ μ_v² a).

The bracket on the left is positive (`a b − r1 r2 = μ r2 + μ² + δ r2 + δ μ + r1 μ`), and the right side
is positive exactly when `R0 > 1` (`R0_gt_one_iff`). This gives the closed form `endemicPoint`, its
five equations (`endemicEq_endemicPoint`), and uniqueness (`EndemicEq.eq_endemicPoint`).

## Local stability for all parameters (`endemicEq_linearly_stable`)

Put `p = β Z*` (force of infection on hosts) and `q = β_h I*` (force of infection on vectors), both
positive. The map from legal parameters with `R0 > 1` to `(μ, δ, r1, r2, μ_v, p, q)` hits every
point with positive entries (and `δ ≥ 0`), so nothing is lost by working with these seven numbers.

1. **Characteristic polynomial.** The last two rows of the Jacobian add up to `−μ_v` times the sum
   of the last two coordinates, so `−μ_v` is an eigenvalue. The two cross-infection entries
   `B = β S*` and `C = β_h X*` enter the determinant only through `B C`, and the equilibrium
   equations give `B C = a μ_v`. So `det(z − J) = (z + μ_v)(z⁴ + c1 z³ + c2 z² + c3 z + c4)` with

       c1 = 3μ + δ + r1 + r2 + μ_v + p + q,
       c4 = μ³q + μ²δq + μ²r1q + μ²r2q + μ²μ_v p + μ²pq + μδr2q + μδμ_v p + μδpq + μr1r2q
            + μr1μ_v p + μr1pq + μr2μ_v p + μr2pq + δr2μ_v p + δr2pq,

   and `c2` (18 monomials), `c3` (27 monomials) in the Lean file; all coefficients are positive
   integers. In Lean this is done without determinants: for each coordinate `i`, the product
   `(z + μ_v)(z⁴ + …) · v i` is an explicit combination of the five eigenvector equations (the row of
   the adjugate), checked by `linear_combination` (`eigen_re_neg`).

2. **Routh-Hurwitz.** `c1 c2 c3 − c3² − c1² c4`, expanded in `(μ, δ, r1, r2, μ_v, p, q)`, has 534
   monomials and every one has a positive coefficient (`hurwitz3`, `hurwitz3_eq` by `ring`,
   `hurwitz3_pos` by `positivity`). So all Routh-Hurwitz conditions hold identically
   (`routh_hurwitz`).

3. **From Routh-Hurwitz to the half-plane** (`quartic_re_neg`). Mathlib has no Routh-Hurwitz theorem,
   so the quartic case is proved directly. If `z = x + i y` is a root with `x ≥ 0`: for `y = 0` the
   polynomial is positive; for `y ≠ 0` the imaginary part gives `(4x + a1) y² = 4x³ + 3a1x² + 2a2x + a3`,
   and substituting into `(4x + a1)²` times the real part gives

       64x⁶ + 96a1x⁵ + 16(3a1² + 2a2)x⁴ + 8a1(a1² + 4a2)x³ + 4(2a1²a2 + a1a3 + D)x²
         + 2a1(a1a3 + D)x + H = 0,   D = a2² − 4a4,   H = a1a2a3 − a3² − a1²a4,

   which is impossible because `H > 0` and `D > 0` (`a1² D = (a1a2 − 2a3)² + 4H`).

A random search for an unstable endemic equilibrium (485,000 parameter sets with `R0 > 1`, each
parameter log-uniform in `[10⁻⁴, 10⁴]`, about 30% of them with `δ = 0`) had found none before this was
proved.

## Global stability when δ = 0 (proof on paper, not formalized)

**Claim.** Let the parameters be legal with `δ = 0` and `R0 > 1`. Then every forward solution in the
sense of the statement converges to `E*`, and `E*` is Lyapunov stable. That is, the statement of pull
request #38 holds for all parameter sets with `δ = 0`.

**Step 0: totals.** `(S + I + R)' = Λ_h − μ (S + I + R)` and `(X + Z)' = Λ_v − μ_v (X + Z)`. So the affine
3-plane `𝓜 = {S + I + R = N, X + Z = M}` is invariant and attracts every solution exponentially.

**Step 1: the limiting system.** On `𝓜`, with `S = N − I − R` and `X = M − Z`,

    I' = β Z (N − I − R) − a I,     R' = r1 I − b R,     Z' = β_h (M − Z) I − μ_v Z,

on `D = {I > 0, R > 0, Z > 0, I + R < N, Z < M}`, which is open, convex and positively invariant, with
compact closure. Its equilibria in the closure are `P0 = (0, 0, 0)` and the point of `E*`, which is
the only one in `D` (an equilibrium in `D` is an endemic equilibrium of the full system, so the Lean
theorem applies).

*Persistence.* An orbit in the boundary of `D` that stays in the boundary lies in `{I = Z = 0}`, where
`R' = −bR`, so the largest invariant set in the boundary is `{P0}`. No orbit starting in `D` tends to
`P0`: near `P0`, `(I, Z)' ≥ A_ε (I, Z)` componentwise with
`A_ε = [[−a, β(N − ε)], [β_h(M − ε), −μ_v]]`, whose determinant is negative for small `ε` because
`R0² = β β_h N M/(a μ_v) > 1`; with a positive left eigenvector `w` for its positive eigenvalue `λ`,
`(w·(I, Z))' ≥ λ w·(I, Z)`. By the standard persistence theorems (Freedman, Ruan and Tang 1994,
Theorem 4.3; Thieme 1993) the system is uniformly persistent, so there is a compact absorbing set
`K ⊂ D`.

**Step 2: the Bendixson criterion of Li and Muldowney.** Theorem 3.5 of Li and Muldowney (SIAM J. Math.
Anal. 27 (1996) 1070-1083): if `D` is simply connected, there is a compact absorbing set `K ⊂ D`, the
equilibrium in `D` is unique, and for some `C¹` invertible matrix function `P` and some vector norm

    q̄ = limsup_{t→∞} sup_{x0 ∈ K} (1/t) ∫₀ᵗ μ(B(x(s, x0))) ds < 0,    B = P_f P⁻¹ + P J^[2] P⁻¹,

then the equilibrium is globally asymptotically stable in `D`. Here `J^[2]` is the second additive
compound of the Jacobian, for a 3×3 matrix

    J^[2] = [[j11 + j22, j23, −j13], [j32, j11 + j33, j12], [−j31, j21, j22 + j33]],

`P_f` is the derivative of `P` along the flow and `μ` is the Lozinskii measure of the norm. In both
cases below `P = diag(1, I/Z, I/Z)`, so `P_f P⁻¹ = diag(0, θ, θ)` with `θ = I'/I − Z'/Z`, and the
identities `β S Z/I = I'/I + a`, `β_h X I/Z = Z'/Z + μ_v` are used.

*Case `r1 ≤ r2`: coordinates `(I, R, Z)`, supremum norm.*

    J = [[−βZ − a, −βZ, βS], [r1, −b, 0], [β_h X, 0, −β_h I − μ_v]],

    B = [[−βZ − a − b,   0,                        −βSZ/I],
         [0,             −βZ − a − β_h I − μ_v + θ, −βZ],
         [−β_h X I/Z,    r1,                       −b − β_h I − μ_v + θ]].

The Lozinskii measure of the supremum norm is the largest of the three sums (diagonal entry plus
absolute values of the rest of the row):

    row 1:  I'/I − βZ − μ − r2,
    row 2:  I'/I − μ − r1 − β_h I − β_h X I/Z,
    row 3:  I'/I − μ − (r2 − r1) − β_h I.

So `μ(B) ≤ I'/I − μ` when `r1 ≤ r2`. (Any `r1 < r2 + μ` would do.)

*Case `r2 ≤ r1`: coordinates `(S, I, Z)` with `R = N − S − I`, norm `‖(u, v, w)‖ = max(|u|, |v| + |w|)`.*

    J = [[−βZ − μ − r2, −r2, −βS], [βZ, −a, βS], [0, β_h X, −β_h I − μ_v]],

    B = [[−βZ − μ − r2 − a,  βSZ/I,                          βSZ/I],
         [β_h X I/Z,         −βZ − μ − r2 − β_h I − μ_v + θ,  −r2],
         [0,                 βZ,                             −a − β_h I − μ_v + θ]].

For this norm `μ(B) ≤ max(g1, g2)` with `g1 = b11 + max(|b12|, |b13|)` and
`g2 = |b21| + |b31| + max(b22 + |b32|, b33 + |b23|)` (the estimate used by Li and Muldowney for the
SEIR model, Math. Biosci. 125 (1995) 155-164). Here

    g1 = I'/I − βZ − μ − r2,
    g2 = I'/I − β_h I − μ − min(r2, r1 − r2).

So `μ(B) ≤ I'/I − μ` when `r2 ≤ r1`. (Any `r2 < r1 + μ` would do.)

Every pair `(r1, r2)` is in one of the two cases. In both, along any solution in `K`,

    (1/t) ∫₀ᵗ μ(B) ds ≤ (1/t) ln(I(t)/I(0)) − μ,

and `I` is bounded above and away from zero on `K`, so `q̄ ≤ −μ < 0`. By the theorem, the endemic
equilibrium attracts all of `D` for the limiting system.

Why this model is easier than SEIRS, where the same question was open for a long time: the vector
compartment `Z` plays the role of the exposed class, but it is not part of the host population, so
the waning flow `r2 R` never involves `Z` and the unbounded term that appears for SEIRS is absent.

**Step 3: from the limiting system to the full system.** Let `x(t)` be a forward solution in the open
orthant. It is bounded, so its ω-limit set `Ω` is nonempty, compact, invariant, internally chain
transitive, and by Step 0 it lies in `𝓜`, where the flow is that of Step 1 on the closure of `D`.
There, every orbit converges to `P0` or to `E*` (orbits in the boundary outside `{I = Z = 0}` enter
`D` at once), `E*` is asymptotically stable, and no orbit other than `P0` itself is both backward and
forward asymptotic to `P0` (on `{I = Z = 0}`, `R(t) = R(0) e^{−bt}` is unbounded backward). So the two
equilibria form no cycle, and an internally chain transitive set must be one of them (Hirsch, Smith
and Zhao 2001; Zhao, *Dynamical Systems in Population Biology*, Theorem 1.2.2; this is the usual
route for asymptotically autonomous systems, Mischaikow, Smith and Thieme 1995). `Ω = {P0}` is
impossible by the eigenvector argument of Step 1 applied to `x(t)` itself (`I(t), Z(t) > 0`, and
`S → N`, `X → M` if `(I, R, Z) → 0`). Hence `x(t) → E*`.

**Step 4: Lyapunov stability.** By `endemicEq_linearly_stable` and `hasFDerivAt_field` the
linearization at `E*` is a stable matrix, so `E*` is asymptotically stable by the principle of
linearized stability.

**What a formal version would need.** Steps 0 and 4 are within reach of Mathlib today except for
the linearization principle. Steps 1 to 3 use the Li-Muldowney theorem (which rests on Pugh's closing
lemma), persistence theory and chain transitivity; none is in Mathlib. The two matrix computations in
Step 2 are elementary and were checked symbolically and numerically (below).

## Global stability for `δ > 0` on a parameter region (Lyapunov function; proof on paper, matrix inequalities checked in exact arithmetic)

This section was added in the second version of the note. It gives a Lyapunov function for the full
five-dimensional system, a criterion (eight 5×5 matrix inequalities) under which that function proves
global asymptotic stability of `E*` in the sense of the formal statement, and an exact computer check of
the criterion on a box of parameters with `δ > 0`. It uses no compound matrices, no persistence theory
and no limiting system. **It is not a proof of the formal statement**: the criterion fails for part of
the parameter space (see "Where the criterion fails").

### The function

Let `κ = β S*/μ_v` and `W = I + κ Z`. For a symmetric 5×5 matrix `Q` and a number `c > 0` put

    V = ½ uᵀ Q u + c (W − W* − W* ln(W/W*)),
    u = (S − S*, I − I*, R − R*, X − X*, Z − Z*) = (s, i, r, x, z),      W* = I* + κ Z*.

`V` is defined and continuously differentiable where `W > 0`, in particular on the interior.

**(L1) Why this `W`.** At `E*`, `β S* Z* = a I*` and `β_h X* I* = μ_v Z*`, hence `κ μ_v = β S*` and
`κ β_h X* = β S* β_h X*/μ_v = β S* Z*/I* = a`. So the linear terms of `W'` cancel:

    W' = β Z S − a I + κ (β_h X I − μ_v Z) = β Z (S − S*) + κ β_h I (X − X*).

**(L2) The deviation solves a linear system with state-dependent coefficients.** Since
`Z S − Z* S* = Z s + S* z` and `X I − X* I* = I x + X* i`,

    s' = −(μ + β Z) s + r2 r − β S* z
    i' = β Z s − a i + β S* z
    r' = r1 i − b r
    x' = −β_h X* i − (μ_v + β_h I) x
    z' = β_h X* i + β_h I x − μ_v z

that is `u' = A(Z, I) u` with `A(Z, I) = A₀ + Z A_Z + I A_I`,

    A₀ = [ −μ     0    r2     0    −βS* ]      A_Z = β (e_i − e_s) e_sᵀ,     A_I = β_h (e_z − e_x) e_xᵀ.
         [  0    −a     0     0     βS* ]
         [  0    r1    −b     0     0   ]
         [  0  −β_hX*   0   −μ_v    0   ]
         [  0   β_hX*   0     0    −μ_v ]

**(L3) The derivative of `V` is a quadratic form in `u`.** With `θ = κ Z/W ∈ (0, 1)` one has
`β Z/W = θ β/κ` and `κ β_h I/W = (1 − θ) κ β_h`, so by (L1)

    d/dt (W − W* − W* ln(W/W*)) = (W − W*) W'/W = (i + κ z) (θ (β/κ) s + (1 − θ) κ β_h x),

and with (L2), along every solution in the interior,

    V' = uᵀ 𝒩(Z, I, θ) u,      𝒩(Z, I, θ) = sym(Q A(Z, I)) + c (θ C₁ + (1 − θ) C₂),
    C₁ = (β/κ) sym((e_i + κ e_z) e_sᵀ),   C₂ = κ β_h sym((e_i + κ e_z) e_xᵀ),   sym(B) = (B + Bᵀ)/2.

For a fixed vector `u`, the number `uᵀ 𝒩(Z, I, θ) u` is affine in each of `Z`, `I`, `θ` separately.

### Theorem

Let `P` be legal with `R0 > 1`, `N = Λ_h/μ`, `M = Λ_v/μ_v`. Suppose there are a symmetric positive
definite `Q` and a number `c > 0` such that the eight matrices

    𝒩(Z, I, θ),    Z ∈ {0, M},  I ∈ {0, N},  θ ∈ {0, 1}

are negative definite. Then `E*` is globally asymptotically stable in the sense of the formal statement
(`LyapunovStable` and `GloballyAttracting`), and every forward solution converges to `E*` exponentially.

### Proof

*Step 1 (the inequality on a neighbourhood of the absorbing set).* Let `η₀ > 0` be the smallest
eigenvalue of the eight matrices `−𝒩` at the vertices. A function on a box that is affine in each
variable separately attains its maximum at a vertex, so `uᵀ 𝒩(Z, I, θ) u ≤ −η₀ |u|²` for all
`(Z, I, θ) ∈ [0, M] × [0, N] × [0, 1]` and all `u`. Let `L = ‖sym(Q A_Z)‖ + ‖sym(Q A_I)‖`, choose `ε > 0`
with `ε L ≤ η₀/2` and put `η = η₀/2`. Since `𝒩` is affine in `Z` and in `I`,

    uᵀ 𝒩(Z, I, θ) u ≤ −η |u|²     for 0 ≤ Z ≤ M + ε,  0 ≤ I ≤ N + ε,  0 ≤ θ ≤ 1.

Let `K` be the set of interior states with `S + I + R ≤ N + ε` and `X + Z ≤ M + ε`. On `K`, `Z ≤ M + ε`
and `I ≤ N + ε`, so by (L3)

    V' ≤ −η |u|²   along every solution, as long as it is in K.                                   (1)

*Step 2 (`K` is forward invariant and absorbing).* For a forward solution (which stays in the interior
by definition) `H = S + I + R` satisfies `H' = Λ_h − μ H − δ I ≤ −μ (H − N)` and `T = X + Z` satisfies
`T' = −μ_v (T − M)`. So `H(t) − N ≤ (H(0) − N) e^{−μ t}` and `T(t) − M = (T(0) − M) e^{−μ_v t}`: a solution
that is in `K` stays in `K`, and every forward solution is in `K` from some time `t₀` on. `E*` lies in
`K`, with `H* = N − δ I*/μ < N + ε` and `X* + Z* = M < M + ε`, so a neighbourhood of `E*` is contained
in `K`.

*Step 3 (bounds for `V`).* Let `0 < λ ≤ Λ` be the extreme eigenvalues of `Q`. The function
`g(W) = W − W* − W* ln(W/W*)` is nonnegative, vanishes only at `W*`, tends to infinity as `W → 0+` and as
`W → ∞`, and `g(W)/(W − W*)²` extends to a continuous positive function on `(0, ∞)`. Hence
`V ≥ (λ/2) |u|²` everywhere, and for every compact interval `J ⊂ (0, ∞)` there is `C_J` with

    V ≤ C_J |u|²   whenever W ∈ J                                                                 (2)

(use `(W − W*)² = (i + κ z)² ≤ (1 + κ²) |u|²`).

*Step 4 (Lyapunov stability).* Fix a ball `B` around `E*` contained in `K` on which `W ∈ J₀` for a compact
`J₀ ⊂ (0, ∞)`. Given `eps > 0` choose `d > 0` so small that the `d`-ball lies in `B` and
`C_{J₀} d² < (λ/2) eps²`. A forward solution that starts in the `d`-ball stays in `K` (Step 2), so `V`
does not increase along it by (1), and `(λ/2) |u(t)|² ≤ V(t) ≤ V(0) ≤ C_{J₀} d² < (λ/2) eps²` (with `V(t)` the value of `V` along the solution) for all
`t ≥ 0`. (The formal statement uses the supremum norm; the two norms are equivalent.)

*Step 5 (global attraction).* Take a forward solution and `t₀` as in Step 2, and let `v(t)` be the value of
`V` along it. For `t ≥ t₀` the function `v` is nonincreasing by (1), so `c g(W(t)) ≤ v(t₀)`, and therefore `W(t)` stays in a
compact interval `J ⊂ (0, ∞)`. By (2) and (1), `v' ≤ −η |u|² ≤ −(η/C_J) v`, so
`v(t) ≤ v(t₀) e^{−(η/C_J)(t − t₀)}` and `|u(t)|² ≤ 2 v(t)/λ → 0`.  ∎

The proof uses only the differential inequality (1), the two linear inequalities of Step 2 and Gronwall's
lemma. For fixed numerical parameters and a fixed certificate `(Q, c)` it should be within reach of Lean;
a Lean proof for a whole region would need certificates in closed form, which I do not have.

### An exactly verified parameter region with `δ > 0`

*Rescaling.* Measure time in units of `1/μ`, hosts in units of `N` and vectors in units of `M`. The
system keeps its form with `Λ_h = μ = 1`, `Λ_v = μ_v`, and six parameters remain:

    b_v = β Λ_v/(μ_v μ),   b_h = β_h Λ_h/μ²,   m = μ_v/μ,   d = δ/μ,   ρ₁ = r1/μ,   ρ₂ = r2/μ,

with `R0² = b_v b_h/(m (1 + d + ρ₁))`. Global asymptotic stability is not affected by this linear change
of variables and of the time scale.

**Result (exact arithmetic).** For every legal parameter set with

    4 ≤ b_v ≤ 8,   4 ≤ b_h ≤ 8,   1 ≤ m ≤ 2,   1/4 ≤ d ≤ 4,   1 ≤ ρ₁ ≤ 2,   1 ≤ ρ₂ ≤ 2

the hypotheses of the theorem hold, so `E*` is globally asymptotically stable. On this region `R0²`
ranges from `8/7` to `256/9`, the disease-induced death rate from a quarter of the natural death rate
to four times it, and `r2 > 0` throughout: it lies entirely in the case that the first version of this
note left open.

*How it is checked.* The region is cut into 256 cells (two intervals per parameter, eight for `d`, cut
points in the script). Each cell has one certificate `(Q, c)` with rational entries, found by
semidefinite programming in floating point and then rounded; the floating-point search is not part of
the proof. The script at the end of this note proves, with integers and rationals only, that `Q` is
positive definite, `c > 0`, and the eight matrices of the theorem are negative definite for *every*
parameter vector of the cell:

* In the rescaled form the entries of `𝒩` at a vertex are affine functions of the "extended
  variables" `d, ρ₁, ρ₂, m, b_v, b_h` and of the derived quantities `T₁ = b_v S*`, `T₂ = b_h X*`,
  `G₁ = b_v/κ`, `H₁ = κ b_h`, `H₂ = κ² b_h`. A matrix that is affine in these variables is negative definite
  on a box as soon as it is negative definite at the vertices of the box (a convex combination of
  negative definite matrices is negative definite). So it is enough to enclose the derived quantities in
  intervals and to test the vertices of the box of extended variables (at most 1,024 per vertex type,
  Sylvester's criterion with fraction-free elimination on integer matrices).
* Enclosures. With `y = b_h I*` the closed form of `E*` gives

      y = (1 + ρ₂)(b_h b_v − m a)/(b_v((1 + d)(1 + ρ₂) + ρ₁) + a (1 + ρ₂)),   a = 1 + d + ρ₁,   T₂ = b_h m/(y + m),
      T₁ = a m/T₂ = a (y + m)/b_h,   G₁ = b_v T₂/a,   H₁ = a b_h/T₂ = a (1 + y/m),   H₂ = H₁²/b_h.

  `y` is increasing in `b_v`, `b_h`, `ρ₂` and decreasing in `m`, `d`, `ρ₁`; `T₂` is increasing in `b_h`, `m`,
  `d`, `ρ₁` and decreasing in `b_v`, `ρ₂` (proofs below), so their exact ranges over a box are two corner
  values. The other quantities are enclosed by evaluating the displayed expressions, which are monotone in
  each of `a, b_v, b_h, m, y, T₂`, at the ends of the ranges (two expressions each, the intersection is
  used), rounded outward to multiples of `2⁻⁴⁰`.
* If the vertex test fails on a box, the box is bisected along the parameter with the largest ratio of
  its ends, and both halves are tested again. `R0 > 1` on a box is certified by
  `b_h b_v > m a` at the worst corner.

The run verifies all 256 cells (142,138 boxes tested, counting those that were bisected) in 24 minutes
with `--jobs=4` on a four-core machine, about four times that on one core. The script also checks, at random rational points
and exactly, the identities (L1) and (L3) for arbitrary parameters, `Q`, `c` and states, the closed form
of `E*`, and that the affine form it uses for `𝒩` agrees with the definition.

*Monotonicity of `y` and `T₂`.* Write `D = (1 + d)(1 + ρ₂) + ρ₁` and `b = 1 + ρ₂`, so
`y = b (b_h b_v − m a)/(b_v D + a b)` with a positive numerator when `R0 > 1`. The numerator increases
with `b_h` and decreases with `m`, `d`, `ρ₁`, and the denominator increases with `d`, `ρ₁`; this gives the
claims for `b_h`, `m`, `d`, `ρ₁`. In `b_v`: `∂y/∂b_v = b a (b_h b + m D)/(b_v D + a b)² > 0`. In `ρ₂`:
`y = (b_h b_v − m a)/(b_v (1 + d) + a + b_v ρ₁/b)` increases with `b`. For `T₂ = b_h/(1 + y/m)`: it decreases
when `y` increases with the other entries fixed, which covers `b_v`, `ρ₂`, `d`, `ρ₁`; `y/m` decreases with
`m`; and `m/T₂ = (y + m)/b_h = b b_v/(b_v D + a b) + (m/b_h) b_v D/(b_v D + a b)` decreases with `b_h`.

### How far the criterion reaches (floating point, not part of the proof)

The eight inequalities are a semidefinite feasibility problem in `(Q, c)`. Solved numerically
(Clarabel) for random parameter sets with `R0² > 1.05`:

| parameter sets | feasible |
|---|---|
| all nine rates log-uniform in `[10^−1.5, 10]`, `δ > 0` | 181 of 200 |
| the same with `δ = 0` | 196 of 200 |
| `m, d, ρ₁, ρ₂` log-uniform in `[0.1, 10]`, `R0²` in `[1.2, 100]`, `b_v/b_h` in `[0.1, 10]` | 186 of 200 |
| slow host demography, as for malaria: `m` in `[300, 5000]`, `ρ₁` in `[100, 3000]`, `ρ₂` in `[10, 500]`, `d` in `[0.1, 30]`, `R0²` in `[1.6, 100]` | 13 of 100 |

Along single-parameter rays through the centre of the verified region (`b_v = b_h = 5.6`, `m = ρ₁ = ρ₂ = 1.4`,
`d = 0.7`) the problem stays feasible for `d` from `0.01` to `11` and `ρ₁` from `0.02` to `5.6` (beyond that
`R0 < 1`), for `ρ₂` from `0.02` to `360`, for `m` from `0.02` to `5.6`, and for `b_v` up to about `350` and `b_h` up
to about `1400`. So the criterion covers most parameter sets whose rates are comparable, including `δ = 0`,
where it gives a second proof that is independent of the Li-Muldowney argument above.

### Where the criterion fails

The criterion fails when vectors turn over much faster than hosts recover and lose immunity. Feasibility
of the eight inequalities (floating point) for `d = 0.7`, `R0² = 6.5`, `b_v = b_h`, rows `m = μ_v/μ`, columns
`ρ₁ = ρ₂`:

| `m` \ `ρ₁ = ρ₂` | 1.4 | 5.6 | 22 | 90 | 360 | 1400 |
|---|---|---|---|---|---|---|
| 1.4, 5.6 | yes | yes | yes | yes | yes | yes |
| 22 | no | yes | yes | yes | yes | yes |
| 90 | no | no | no | yes | yes | yes |
| 360 | no | no | no | no | yes | yes |
| 1400 | no | no | no | no | no | yes |
| 5600 | no | no | no | no | no | no |

With `b_v/b_h = 1/16` each "no/yes" boundary moves one column to the left. Raising `ρ₁` alone does not
help (`m = 22`, `ρ₂ = 1.4` is infeasible for every `ρ₁` up to 360), raising `ρ₂` alone helps a little (`m = 22` becomes feasible for `ρ₂ ≥ 5.6`, `m = 90` does not
for `ρ₂` up to 360). Slow host demography by itself is not an obstacle, and neither is a large `δ`: at
`m = 1.4` the inequalities stay feasible for `d` up to 180 together with `ρ₂` up to 360. For malaria, where a
mosquito lives weeks and immunity wanes over months or years, `μ_v` is well above `r2`, and most
realistic parameter sets are out of reach (last row of the first table: in the 13 feasible sets
`μ_v/r2` lies between 0.7 and 17, median 3.6; in the 87 infeasible ones between 1.3 and 300, median 30).

This is a limit of the family of functions and not of the eight-vertex relaxation:

* imposing the inequality only on the true set `θ = κZ/(I + κZ)` (sampled at 80 to 120 points of its
  boundary curve, plus the segment `Z = I = 0`) instead of the whole box makes no additional parameter set
  feasible among 65 realistic ones, and replacing `M`, `N` by the endemic values of the comparison system
  changes two results in 300;
* at `m = 22`, `ρ₁ = ρ₂ = 1.4` already the two states `(Z, I, θ) = (0, 0, 0)` and `(M, 0, 1)` (no infection;
  all vectors infected and no infected host) cannot be served by one matrix `Q`;
* for 11 infeasible parameter sets with comparable rates, a linear program over sampled states finds no
  function `½ uᵀ Q u + c g(W)` with negative derivative at all sample points; with the Volterra terms of
  `S`, `R`, `X`, `I`, `Z` added to the family the program is feasible for 8 of the 11, and only 4 of those
  functions pass a test on fresh sample points; none of them is covered by the proof above.

Simulations of infeasible sets still converge to `E*` (5 sets, 12 initial states each, relative
distance below `10⁻¹³`), so nothing here points to a counterexample; a different function is needed
when vectors are fast. One natural candidate is a function built on the reduced system in which the
vector population is at its quasi-steady state `Z = β_h M I/(β_h I + μ_v)`, corrected for the fast
variable. I have not found one.

## What is open, and what did not work

* **`δ > 0` by compound matrices** (the Lyapunov function of the previous section covers part of this
  case; what follows is the attempt that failed). The host total is no longer asymptotically constant, the limiting system is
  four-dimensional and its second compound is 6×6. In coordinates `(N_h, I, R, Z)` the compound has
  the block form `[[J₃ − μ, −δ E], [βZ F, J₃^[2]]]`, where `J₃` is the 3×3 Jacobian above and `E`, `F`
  are 0-1 matrices. The
  lower right block is the one handled in Step 2, but the upper left block asks the first variational
  equation of the three-dimensional subsystem to contract at rate `μ`, and with the weights
  `diag(1, 1, I/Z, 1, I/Z, I/Z)` its row sums are `I'/I − μ`, `r1 + δ − 2μ − r2` and
  `I'/I − μ + δ − β_h I` (checked symbolically). So this choice can only work when `δ < μ` and
  `r1 + δ < r2 + 2μ`, and even then one more row (the pair `I, Z`, with sum
  `I'/I + βZ − a − β_h I − β_h X I/Z`) needs a block norm. I found no weights that work for all
  parameters. A possibly
  useful identity: `W = S + I + (1 + δ/r1) R` satisfies `W' = Λ_h − μ W − (δ r2/r1) R`, so for `r2 = 0`
  the reduction to three dimensions survives `δ > 0`, and the full problem is a perturbation of a
  reducible system in the single quantity `δ r2/r1`.
* **A Volterra-type Lyapunov function** (superseded by the previous section where its criterion
  holds). `V = Vol(S) + Vol(I) + (β S*/μ_v)(Vol(X) + Vol(Z)) + (C/2)(R − R*)²
  + (D/2)(S + I + R − N)²` with `Vol(u) = u − u* − u* ln(u/u*)` (for `δ = 0`) has derivative

      −μ (S − S*)²/S − β S* (X − X*)²/X + a I* (4 − S*/S − S Z I*/(S* Z* I) − X*/X − X I Z*/(X* I* Z))
        + (r2/S − C r1)(S − S*)(R − R*) − C (r1 + b)(R − R*)² + C r1 (S + I + R − N)(R − R*) − D μ (S + I + R − N)².

  The cross term `(r2/S − C r1)(S − S*)(R − R*)` vanishes only at one value of `S`, so the quadratic
  part is negative only when `S` stays within a bounded ratio: with `κ = μ (r1 + r2 + μ)/(r1 r2)` the
  condition is `1 + β Λ_v/(μ_v μ) < (√κ + √(1 + κ))⁴` (hand computation; a version with a slightly
  smaller constant was tested on 1,072 random parameter sets with no positive value of `V'`). This
  would be formalizable in Lean, but it covers only weak transmission or fast host turnover, and
  Step 2 supersedes it on paper. It is the place to start for a machine-checked global result in a
  parameter regime.
* **A formal proof of global attraction**, even for `δ = 0`: blocked by the missing theory listed
  above, not by the model.

## Checks that were run

* `lake env lean` on the Lean file below: no error, no warning; `#print axioms` on
  `endemicEq_existsUnique`, `endemicEq_linearly_stable`, `hasFDerivAt_field` and
  `EndemicEq.R0_gt_one` shows only `propext`, `Classical.choice`, `Quot.sound`.
* Eigenvalues of the 5×5 Jacobian against `−μ_v` and the eigenvalues of the reduced 4×4 matrix, on
  random parameter sets (2,000 draws, those with `R0 > 1` kept): relative difference at most `1.4·10⁻¹⁴`.
* Step 2, symbolically (sympy): the three row sums and `g1`, `g2` minus `I'/I` are exactly the
  expressions displayed. Numerically: the Lozinskii measure of `B`, computed from a finite-difference
  Jacobian and the extreme points of the unit ball, never exceeded the bound `I'/I − min(…)` on 136,000
  random parameter sets and states for each case (largest excess `1.6·10⁻⁹` of the matrix scale).
* Simulation (Radau, relative tolerance `10⁻⁹`): 150 random parameter sets with `δ = 0` and 300 with
  `δ > 0`, random initial states spread over several orders of magnitude: all converged to `E*`
  (relative error below `10⁻¹³`). So no sign of a counterexample for `δ > 0` either.

* Lyapunov section. `python3 verify_rm_lyapunov.py --jobs=4` (the script below): self-test passed
  (identities (L1), (L3), the closed form of `E*` and the affine form, exact at 150 random rational
  samples), 256 of 256 cells verified, 142,138 boxes tested, 24 minutes on four cores. The enclosures of the
  derived quantities were also tested at 18,400 random rational points of random boxes (no value
  outside). Floating point, not part of the proof: the reach table, the feasibility table, the tests
  with the sharper vertex sets, the sampled linear programs and 60 simulations of infeasible parameter
  sets.

## Credits

The formal statement and all definitions are those of pull request #38 (@theopavlove). The model,
the uniqueness of `E*` and the local stability for `r2 = 0` are in Djaoue, Richard, Perasso and
Damakoa (arXiv:2603.15201). The global argument uses M. Y. Li and J. S. Muldowney, *A geometric
approach to global-stability problems* (1996). I have not searched the literature beyond the source
paper for the `δ = 0` result or for the Lyapunov function of the `δ > 0` section; the combination of a
quadratic form with a logarithmic term in a linear combination of the infected classes is the one I
used for the SAIRS problem of this track (`sairs-global-stability-conjecture`).

## Lean source

```lean
import Mathlib

/-!
# Ross-Macdonald SIRS-SI model with waning immunity: two parts of the conjecture, checked

Problem `ross-macdonald-waning-immunity-global-stability`
(https://lefttosolve.com/biology/p/ross-macdonald-waning-immunity-global-stability).

The definitions below (`State`, `Params`, `Params.Legal`, `InInterior`, `field`, `R0`,
`EndemicEq`, `ForwardSolution`, `LyapunovStable`, `GloballyAttracting`,
`GloballyAsymptoticallyStable`) are copied unchanged from the proposed formal statement
(pull request 38 of the biology repository). This file does NOT prove that statement. It proves:

* `endemicEq_existsUnique`: for every legal parameter set with `R0 > 1` there is exactly one
  endemic equilibrium. This is the first conjunct of the statement, word for word.
* `endemicEq_linearly_stable`: at an endemic equilibrium of any legal parameter set (every
  `r2 > 0`, every `delta >= 0`) all eigenvalues of the Jacobian have negative real part. So the
  endemic equilibrium is locally asymptotically stable for all parameters, and a counterexample
  to the conjecture cannot come from a Hopf bifurcation of the endemic equilibrium.
* `hasFDerivAt_field`: the matrix called `jacobian` is the derivative of the vector field.

What is still open is global attraction (see the accompanying note for a proof on paper when
`delta = 0`, which is not formalized here).
-/

namespace Bio.ross_macdonald_waning_immunity_global_stability

/-- The state `(S_h, I_h, R_h, S_v, I_v)` of the model, as the five coordinates. -/
abbrev State : Type := Fin 5 → ℝ

/-- The parameters of one instance of the model: the recruitments, the transmission rates, the
death rates, the disease-induced death rate, the recovery rate and the waning rate. -/
structure Params where
  Lamh : ℝ
  Lamv : ℝ
  betah : ℝ
  betav : ℝ
  muh : ℝ
  muv : ℝ
  delt : ℝ
  r1 : ℝ
  r2 : ℝ

/-- The legal range of the parameters: the recruitments, the transmission rates, the death rates,
the recovery rate and the waning rate are positive; the disease-induced death rate is nonnegative.
-/
def Params.Legal (P : Params) : Prop :=
  0 < P.Lamh ∧ 0 < P.Lamv ∧ 0 < P.betah ∧ 0 < P.betav ∧ 0 < P.muh ∧ 0 < P.muv ∧
    0 ≤ P.delt ∧ 0 < P.r1 ∧ 0 < P.r2

/-- The interior of the feasible region: all five components positive. -/
def InInterior (x : State) : Prop := ∀ i : Fin 5, 0 < x i

/-- The vector field of the model, in the order `S_h, I_h, R_h, S_v, I_v`. -/
noncomputable def field (P : Params) (x : State) : State :=
  ![ P.Lamh - P.betav * x 4 * x 0 - P.muh * x 0 + P.r2 * x 2,
     P.betav * x 4 * x 0 - (P.muh + P.delt + P.r1) * x 1,
     P.r1 * x 1 - (P.r2 + P.muh) * x 2,
     P.Lamv - P.betah * x 3 * x 1 - P.muv * x 3,
     P.betah * x 3 * x 1 - P.muv * x 4 ]

/-- The basic reproduction number `R0`, the spectral radius of the next-generation matrix at the
disease-free state: `R0^2 = beta_h beta_v Lambda_h Lambda_v / (mu_h mu_v^2 (mu_h + delta + r1))`. -/
noncomputable def R0 (P : Params) : ℝ :=
  Real.sqrt (P.betah * P.betav * P.Lamh * P.Lamv /
    (P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1)))

/-- An endemic equilibrium: a zero of the vector field in the interior of the feasible region. -/
def EndemicEq (P : Params) (e : State) : Prop :=
  field P e = 0 ∧ InInterior e

/-- A forward solution of the model: an integral curve on `[0, infinity)` that stays in the
interior of the feasible region. -/
def ForwardSolution (P : Params) (x : ℝ → State) : Prop :=
  IsIntegralCurveOn x (fun _ : ℝ => field P) (Set.Ici 0) ∧ ∀ t ∈ Set.Ici 0, InInterior (x t)

/-- Lyapunov stability of the point `e` in the interior: for every `eps > 0` there is `d > 0` such
that every forward solution starting within `d` of `e` stays within `eps` of `e` for all
`t >= 0`. -/
def LyapunovStable (P : Params) (e : State) : Prop :=
  ∀ eps : ℝ, 0 < eps → ∃ d : ℝ, 0 < d ∧
    ∀ x : ℝ → State, ForwardSolution P x → dist (x 0) e < d →
      ∀ t ∈ Set.Ici 0, dist (x t) e < eps

/-- Global attraction of the point `e`: every forward solution converges to `e`. -/
def GloballyAttracting (P : Params) (e : State) : Prop :=
  ∀ x : ℝ → State, ForwardSolution P x → Filter.Tendsto x Filter.atTop (nhds e)

/-- Global asymptotic stability of the point `e`. -/
def GloballyAsymptoticallyStable (P : Params) (e : State) : Prop :=
  LyapunovStable P e ∧ GloballyAttracting P e


/-! ## Part 1. The endemic equilibrium exists and is unique -/

/-- `R0 > 1` in polynomial form. -/
theorem R0_gt_one_iff (P : Params) (hP : P.Legal) :
    1 < R0 P ↔ P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1) <
      P.betah * P.betav * P.Lamh * P.Lamv := by
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  have hden : 0 < P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1) := by positivity
  unfold R0
  rw [Real.lt_sqrt (by norm_num), one_pow, lt_div_iff₀ hden, one_mul]

/-- The infected host level at the endemic equilibrium. -/
noncomputable def Istar (P : Params) : ℝ :=
  (P.r2 + P.muh) * (P.betah * P.betav * P.Lamh * P.Lamv -
      P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1)) /
    (P.betah * (P.betav * P.Lamv * ((P.muh + P.delt + P.r1) * (P.r2 + P.muh) - P.r1 * P.r2) +
      P.muh * (P.muh + P.delt + P.r1) * P.muv * (P.r2 + P.muh)))

/-- The endemic equilibrium, in closed form. -/
noncomputable def endemicPoint (P : Params) : State :=
  ![ (P.muh + P.delt + P.r1) * P.muv * (P.betah * Istar P + P.muv) /
        (P.betav * P.betah * P.Lamv),
     Istar P,
     P.r1 * Istar P / (P.r2 + P.muh),
     P.Lamv / (P.betah * Istar P + P.muv),
     P.betah * P.Lamv * Istar P / (P.muv * (P.betah * Istar P + P.muv)) ]

theorem Istar_den_pos (P : Params) (hP : P.Legal) :
    0 < P.betah * (P.betav * P.Lamv * ((P.muh + P.delt + P.r1) * (P.r2 + P.muh) - P.r1 * P.r2) +
      P.muh * (P.muh + P.delt + P.r1) * P.muv * (P.r2 + P.muh)) := by
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  have h1 : (P.muh + P.delt + P.r1) * (P.r2 + P.muh) - P.r1 * P.r2 =
      P.muh * P.r2 + P.muh ^ 2 + P.delt * P.r2 + P.delt * P.muh + P.r1 * P.muh := by ring
  rw [h1]
  positivity

theorem Istar_pos (P : Params) (hP : P.Legal) (hR : 1 < R0 P) : 0 < Istar P := by
  have hden := Istar_den_pos P hP
  have hR' := (R0_gt_one_iff P hP).mp hR
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  unfold Istar
  apply div_pos _ hden
  apply mul_pos (by linarith)
  linarith

theorem Istar_spec (P : Params) (hP : P.Legal) :
    Istar P * (P.betah * (P.betav * P.Lamv *
        ((P.muh + P.delt + P.r1) * (P.r2 + P.muh) - P.r1 * P.r2) +
      P.muh * (P.muh + P.delt + P.r1) * P.muv * (P.r2 + P.muh))) =
    (P.r2 + P.muh) * (P.betah * P.betav * P.Lamh * P.Lamv -
      P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1)) := by
  unfold Istar
  exact div_mul_cancel₀ _ (Istar_den_pos P hP).ne'

/-- The closed-form point is an endemic equilibrium. -/
theorem endemicEq_endemicPoint (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    EndemicEq P (endemicPoint P) := by
  have hI := Istar_pos P hP hR
  have hspec := Istar_spec P hP
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  have hb : 0 < P.r2 + P.muh := by linarith
  have ha : 0 < P.muh + P.delt + P.r1 := by linarith
  have hk : 0 < P.betah * Istar P + P.muv := by positivity
  constructor
  · funext i
    fin_cases i
    · show P.Lamh - P.betav *
          (P.betah * P.Lamv * Istar P / (P.muv * (P.betah * Istar P + P.muv))) *
          ((P.muh + P.delt + P.r1) * P.muv * (P.betah * Istar P + P.muv) /
            (P.betav * P.betah * P.Lamv)) -
          P.muh * ((P.muh + P.delt + P.r1) * P.muv * (P.betah * Istar P + P.muv) /
            (P.betav * P.betah * P.Lamv)) + P.r2 * (P.r1 * Istar P / (P.r2 + P.muh)) = 0
      field_simp
      linear_combination -hspec
    · show P.betav * (P.betah * P.Lamv * Istar P / (P.muv * (P.betah * Istar P + P.muv))) *
          ((P.muh + P.delt + P.r1) * P.muv * (P.betah * Istar P + P.muv) /
            (P.betav * P.betah * P.Lamv)) - (P.muh + P.delt + P.r1) * Istar P = 0
      field_simp
      ring
    · show P.r1 * Istar P - (P.r2 + P.muh) * (P.r1 * Istar P / (P.r2 + P.muh)) = 0
      field_simp
      ring
    · show P.Lamv - P.betah * (P.Lamv / (P.betah * Istar P + P.muv)) * Istar P -
          P.muv * (P.Lamv / (P.betah * Istar P + P.muv)) = 0
      field_simp
      ring
    · show P.betah * (P.Lamv / (P.betah * Istar P + P.muv)) * Istar P -
          P.muv * (P.betah * P.Lamv * Istar P / (P.muv * (P.betah * Istar P + P.muv))) = 0
      field_simp
      ring
  · intro i
    fin_cases i
    · show 0 < (P.muh + P.delt + P.r1) * P.muv * (P.betah * Istar P + P.muv) /
        (P.betav * P.betah * P.Lamv)
      positivity
    · exact hI
    · show 0 < P.r1 * Istar P / (P.r2 + P.muh)
      positivity
    · show 0 < P.Lamv / (P.betah * Istar P + P.muv)
      positivity
    · show 0 < P.betah * P.Lamv * Istar P / (P.muv * (P.betah * Istar P + P.muv))
      positivity

/-- The five equilibrium equations, unpacked. -/
theorem EndemicEq.eqs {P : Params} {e : State} (he : EndemicEq P e) :
    P.Lamh - P.betav * e 4 * e 0 - P.muh * e 0 + P.r2 * e 2 = 0 ∧
    P.betav * e 4 * e 0 - (P.muh + P.delt + P.r1) * e 1 = 0 ∧
    P.r1 * e 1 - (P.r2 + P.muh) * e 2 = 0 ∧
    P.Lamv - P.betah * e 3 * e 1 - P.muv * e 3 = 0 ∧
    P.betah * e 3 * e 1 - P.muv * e 4 = 0 :=
  ⟨congrFun he.1 0, congrFun he.1 1, congrFun he.1 2, congrFun he.1 3, congrFun he.1 4⟩

/-- Every endemic equilibrium is the closed-form point. -/
theorem EndemicEq.eq_endemicPoint {P : Params} (hP : P.Legal) {e : State}
    (he : EndemicEq P e) : e = endemicPoint P := by
  obtain ⟨h0, h1, h2, h3, h4⟩ := he.eqs
  have hspec := Istar_spec P hP
  have hden := Istar_den_pos P hP
  have e0 := he.2 0
  have e1 := he.2 1
  have e2 := he.2 2
  have e3 := he.2 3
  have e4 := he.2 4
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  have hb : 0 < P.r2 + P.muh := by linarith
  have ha : 0 < P.muh + P.delt + P.r1 := by linarith
  -- cancel `e 1` to get the susceptible level from the vector equations
  have hS : P.betav * P.betah * e 3 * e 0 = (P.muh + P.delt + P.r1) * P.muv := by
    have h : e 1 * (P.betav * P.betah * e 3 * e 0) =
        e 1 * ((P.muh + P.delt + P.r1) * P.muv) := by
      linear_combination P.muv * h1 + P.betav * e 0 * h4
    exact mul_left_cancel₀ e1.ne' h
  have hS' : P.betav * P.betah * P.Lamv * e 0 =
      (P.muh + P.delt + P.r1) * P.muv * (P.betah * e 1 + P.muv) := by
    linear_combination (P.betah * e 1 + P.muv) * hS + P.betav * P.betah * e 0 * h3
  -- the linear equation for `e 1`
  have hI : e 1 = Istar P := by
    have h : e 1 * (P.betah * (P.betav * P.Lamv *
        ((P.muh + P.delt + P.r1) * (P.r2 + P.muh) - P.r1 * P.r2) +
        P.muh * (P.muh + P.delt + P.r1) * P.muv * (P.r2 + P.muh))) =
        (P.r2 + P.muh) * (P.betah * P.betav * P.Lamh * P.Lamv -
          P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1)) := by
      linear_combination -((P.r2 + P.muh) * P.betah * P.betav * P.Lamv) * h0 -
        (P.r2 + P.muh) * P.betah * P.betav * P.Lamv * h1 -
        P.r2 * P.betah * P.betav * P.Lamv * h2 - P.muh * (P.r2 + P.muh) * hS'
    have h' := h.trans hspec.symm
    exact mul_right_cancel₀ hden.ne' h'
  have hk : 0 < P.betah * Istar P + P.muv := by
    have := hI ▸ e1
    positivity
  funext i
  fin_cases i
  · show e 0 = (P.muh + P.delt + P.r1) * P.muv * (P.betah * Istar P + P.muv) /
        (P.betav * P.betah * P.Lamv)
    rw [eq_div_iff (by positivity)]
    rw [← hI]
    linear_combination hS'
  · exact hI
  · show e 2 = P.r1 * Istar P / (P.r2 + P.muh)
    rw [eq_div_iff hb.ne', ← hI]
    linear_combination -h2
  · show e 3 = P.Lamv / (P.betah * Istar P + P.muv)
    rw [eq_div_iff hk.ne', ← hI]
    linear_combination -h3
  · show e 4 = P.betah * P.Lamv * Istar P / (P.muv * (P.betah * Istar P + P.muv))
    rw [eq_div_iff (by positivity), ← hI]
    linear_combination -(P.betah * e 1 + P.muv) * h4 - P.betah * e 1 * h3

/-- **First half of the statement.** For legal parameters with `R0 > 1` there is exactly one
endemic equilibrium. -/
theorem endemicEq_existsUnique (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    ∃! e : State, EndemicEq P e :=
  ⟨endemicPoint P, endemicEq_endemicPoint P hP hR, fun _ he => he.eq_endemicPoint hP⟩

/-- An endemic equilibrium can only exist when `R0 > 1`. -/
theorem EndemicEq.R0_gt_one {P : Params} (hP : P.Legal) {e : State} (he : EndemicEq P e) :
    1 < R0 P := by
  rw [R0_gt_one_iff P hP]
  have hspec := Istar_spec P hP
  have hden := Istar_den_pos P hP
  have hI : 0 < Istar P := by
    have h := congrFun (he.eq_endemicPoint hP) 1
    have h1 := he.2 1
    rw [h] at h1
    exact h1
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  have hb : 0 < P.r2 + P.muh := by linarith
  have hpos : 0 < (P.r2 + P.muh) * (P.betah * P.betav * P.Lamh * P.Lamv -
      P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1)) := by
    rw [← hspec]
    exact mul_pos hI hden
  have := (pos_iff_pos_of_mul_pos hpos).mp hb
  linarith

/-! ## Part 2. The endemic equilibrium is linearly stable for all parameters -/

/-- A real quartic `z^4 + a1 z^3 + a2 z^2 + a3 z + a4` with positive coefficients and positive
Routh-Hurwitz determinant `a1 a2 a3 - a3^2 - a1^2 a4` has all its complex roots in the open left
half-plane. -/
theorem quartic_re_neg (a1 a2 a3 a4 : ℝ) (h1 : 0 < a1) (h2 : 0 < a2) (h3 : 0 < a3) (h4 : 0 < a4)
    (hH : a3 ^ 2 + a1 ^ 2 * a4 < a1 * a2 * a3) (z : ℂ)
    (hz : z ^ 4 + (a1 : ℂ) * z ^ 3 + (a2 : ℂ) * z ^ 2 + (a3 : ℂ) * z + (a4 : ℂ) = 0) :
    z.re < 0 := by
  by_contra hneg
  push Not at hneg
  obtain ⟨x, y⟩ := z
  have hx : 0 ≤ x := hneg
  have hre := congrArg Complex.re hz
  have him := congrArg Complex.im hz
  simp [pow_succ] at hre him
  have hre' : x ^ 4 - 6 * x ^ 2 * y ^ 2 + y ^ 4 + a1 * (x ^ 3 - 3 * x * y ^ 2) +
      a2 * (x ^ 2 - y ^ 2) + a3 * x + a4 = 0 := by linear_combination hre
  have him' : y * (4 * x ^ 3 + 3 * a1 * x ^ 2 + 2 * a2 * x + a3 - (4 * x + a1) * y ^ 2) = 0 := by
    linear_combination him
  obtain ⟨D, hD0, hD⟩ : ∃ D : ℝ, 0 < D ∧ D = a2 ^ 2 - 4 * a4 := by
    refine ⟨_, ?_, rfl⟩
    by_contra hcon
    push Not at hcon
    nlinarith [sq_nonneg (a1 * a2 - 2 * a3), mul_nonneg (sq_nonneg a1) (neg_nonneg.mpr hcon)]
  obtain ⟨H, hH0, hHd⟩ : ∃ H : ℝ, 0 < H ∧ H = a1 * a2 * a3 - a3 ^ 2 - a1 ^ 2 * a4 :=
    ⟨_, by linarith, rfl⟩
  rcases eq_or_ne y 0 with hy | hy
  · subst hy
    have hpos : 0 < x ^ 4 + a1 * x ^ 3 + a2 * x ^ 2 + a3 * x + a4 := by positivity
    nlinarith
  · have him'' : 4 * x ^ 3 + 3 * a1 * x ^ 2 + 2 * a2 * x + a3 - (4 * x + a1) * y ^ 2 = 0 :=
      (mul_eq_zero.mp him').resolve_left hy
    have hpos : 0 < 64 * x ^ 6 + 96 * a1 * x ^ 5 + 16 * (3 * a1 ^ 2 + 2 * a2) * x ^ 4 +
        8 * a1 * (a1 ^ 2 + 4 * a2) * x ^ 3 + 4 * (2 * a1 ^ 2 * a2 + a1 * a3 + D) * x ^ 2 +
        2 * a1 * (a1 * a3 + D) * x + H := by positivity
    have hzero : 64 * x ^ 6 + 96 * a1 * x ^ 5 + 16 * (3 * a1 ^ 2 + 2 * a2) * x ^ 4 +
        8 * a1 * (a1 ^ 2 + 4 * a2) * x ^ 3 + 4 * (2 * a1 ^ 2 * a2 + a1 * a3 + D) * x ^ 2 +
        2 * a1 * (a1 * a3 + D) * x + H = 0 := by
      linear_combination (-(4 * x + a1) ^ 2) * hre' -
        (4 * x ^ 3 + 3 * a1 * x ^ 2 + 2 * a2 * x + a3 + (4 * x + a1) * y ^ 2 -
          (6 * x ^ 2 + 3 * a1 * x + a2) * (4 * x + a1)) * him'' +
        (4 * x ^ 2 + 2 * a1 * x) * hD + hHd
    linarith

/-- The cubic coefficient of the quartic factor of the characteristic polynomial at the endemic
equilibrium, in the variables `m = mu_h`, `d = delta`, `n = mu_v`, `p = beta_v I_v*` (force of
infection on hosts) and `q = beta_h I_h*` (force of infection on vectors). -/
def c1 (m d r1 r2 n p q : ℝ) : ℝ :=
    3 * m + d + r1 + r2 + n + p + q

/-- The quadratic coefficient of the quartic factor of the characteristic polynomial at the endemic
equilibrium, in the variables `m = mu_h`, `d = delta`, `n = mu_v`, `p = beta_v I_v*` (force of
infection on hosts) and `q = beta_h I_h*` (force of infection on vectors). -/
def c2 (m d r1 r2 n p q : ℝ) : ℝ :=
    3 * m ^ 2 + 2 * m * d + 2 * m * r1 + 2 * m * r2 + 2 * m * n + 2 * m * p + 3 * m * q +
      d * r2 + d * p + d * q + r1 * r2 + r1 * p + r1 * q + r2 * n + r2 * p + r2 * q + n * p +
      p * q

/-- The linear coefficient of the quartic factor of the characteristic polynomial at the endemic
equilibrium, in the variables `m = mu_h`, `d = delta`, `n = mu_v`, `p = beta_v I_v*` (force of
infection on hosts) and `q = beta_h I_h*` (force of infection on vectors). -/
def c3 (m d r1 r2 n p q : ℝ) : ℝ :=
    m ^ 3 + m ^ 2 * d + m ^ 2 * r1 + m ^ 2 * r2 + m ^ 2 * n + m ^ 2 * p + 3 * m ^ 2 * q +
      m * d * r2 + m * d * p + 2 * m * d * q + m * r1 * r2 + m * r1 * p + 2 * m * r1 * q +
      m * r2 * n + m * r2 * p + 2 * m * r2 * q + 2 * m * n * p + 2 * m * p * q + d * r2 * p +
      d * r2 * q + d * n * p + d * p * q + r1 * r2 * q + r1 * n * p + r1 * p * q + r2 * n * p +
      r2 * p * q

/-- The constant coefficient of the quartic factor of the characteristic polynomial at the endemic
equilibrium, in the variables `m = mu_h`, `d = delta`, `n = mu_v`, `p = beta_v I_v*` (force of
infection on hosts) and `q = beta_h I_h*` (force of infection on vectors). -/
def c4 (m d r1 r2 n p q : ℝ) : ℝ :=
    m ^ 3 * q + m ^ 2 * d * q + m ^ 2 * r1 * q + m ^ 2 * r2 * q + m ^ 2 * n * p +
      m ^ 2 * p * q + m * d * r2 * q + m * d * n * p + m * d * p * q + m * r1 * r2 * q +
      m * r1 * n * p + m * r1 * p * q + m * r2 * n * p + m * r2 * p * q + d * r2 * n * p +
      d * r2 * p * q

/-- Part 0 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part0 (m d r1 r2 n p q : ℝ) : ℝ :=
    8 * m ^ 6 + 20 * m ^ 4 * r1 * n + 17 * m ^ 3 * d ^ 2 * r2 + 32 * m ^ 3 * d * n * q +
      32 * m ^ 3 * r1 * n * q + 18 * m ^ 3 * n ^ 2 * p + 8 * m ^ 2 * d ^ 2 * r2 ^ 2 +
      54 * m ^ 2 * d * r1 * r2 * q + 34 * m ^ 2 * d * r2 * q ^ 2 +
      19 * m ^ 2 * r1 ^ 2 * r2 * p + 69 * m ^ 2 * r1 * r2 * p * q +
      21 * m ^ 2 * r2 ^ 2 * n * p + 4 * m ^ 2 * n ^ 3 * p + 2 * m * d ^ 3 * q ^ 2 +
      22 * m * d ^ 2 * r2 * p * q + 12 * m * d * r1 ^ 2 * p * q + 2 * m * d * r1 * p ^ 3 +
      16 * m * d * r2 * n * p ^ 2 + 6 * m * d * p * q ^ 3 + 24 * m * r1 ^ 2 * r2 * p * q +
      14 * m * r1 * r2 ^ 2 * n * q + 8 * m * r1 * n ^ 2 * p * q + 4 * m * r2 ^ 2 * n ^ 2 * q +
      11 * m * r2 * p ^ 2 * q ^ 2 + d ^ 3 * n * p * q + 2 * d ^ 2 * r2 ^ 2 * n * p +
      3 * d ^ 2 * n * p ^ 2 * q + d * r1 * r2 ^ 3 * p + 2 * d * r1 * n ^ 2 * p ^ 2 +
      3 * d * r2 ^ 2 * n * p ^ 2 + d * n ^ 3 * p ^ 2 + r1 ^ 2 * r2 ^ 3 * q +
      3 * r1 ^ 2 * n * p ^ 2 * q + 5 * r1 * r2 ^ 2 * p * q ^ 2 + 3 * r1 * n * p ^ 2 * q ^ 2 +
      2 * r2 ^ 2 * p ^ 2 * q ^ 2

theorem hurwitz3_part0_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part0 m d r1 r2 n p q := by
  unfold hurwitz3_part0
  positivity

/-- Part 1 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part1 (m d r1 r2 n p q : ℝ) : ℝ :=
    16 * m ^ 5 * d + 30 * m ^ 4 * r1 * p + 6 * m ^ 3 * d ^ 2 * n + 17 * m ^ 3 * d * p ^ 2 +
      17 * m ^ 3 * r1 * p ^ 2 + 10 * m ^ 3 * n ^ 2 * q + 9 * m ^ 2 * d ^ 2 * r2 * n +
      22 * m ^ 2 * d * r1 * n * p + 12 * m ^ 2 * d * n ^ 2 * p + 27 * m ^ 2 * r1 ^ 2 * r2 * q +
      34 * m ^ 2 * r1 * r2 * q ^ 2 + 22 * m ^ 2 * r2 ^ 2 * n * q + 10 * m ^ 2 * n ^ 2 * p ^ 2 +
      3 * m * d ^ 2 * r1 * r2 ^ 2 + 11 * m * d ^ 2 * r2 * q ^ 2 + 6 * m * d * r1 ^ 2 * q ^ 2 +
      20 * m * d * r1 * p ^ 2 * q + 31 * m * d * r2 * n * p * q + m * r1 ^ 3 * r2 ^ 2 +
      11 * m * r1 ^ 2 * r2 * q ^ 2 + 5 * m * r1 * r2 ^ 2 * p ^ 2 + 4 * m * r1 * n * p ^ 3 +
      9 * m * r2 ^ 2 * n * p ^ 2 + 6 * m * r2 * p * q ^ 3 + d ^ 3 * p ^ 2 * q +
      2 * d ^ 2 * r2 ^ 2 * n * q + 2 * d ^ 2 * n * p * q ^ 2 + 2 * d * r1 * r2 ^ 3 * q +
      2 * d * r1 * n ^ 2 * p * q + 6 * d * r2 ^ 2 * n * p * q + d * n ^ 2 * p ^ 3 +
      2 * r1 ^ 2 * r2 ^ 2 * n * p + 2 * r1 ^ 2 * n * p * q ^ 2 + r1 * r2 ^ 2 * q ^ 3 +
      r1 * p ^ 3 * q ^ 2 + r2 ^ 2 * p * q ^ 3

theorem hurwitz3_part1_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part1 m d r1 r2 n p q := by
  unfold hurwitz3_part1
  positivity

/-- Part 2 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part2 (m d r1 r2 n p q : ℝ) : ℝ :=
    16 * m ^ 5 * r1 + 40 * m ^ 4 * r1 * q + 17 * m ^ 3 * d ^ 2 * p + 58 * m ^ 3 * d * p * q +
      58 * m ^ 3 * r1 * p * q + 18 * m ^ 3 * n * p ^ 2 + 26 * m ^ 2 * d ^ 2 * r2 * p +
      16 * m ^ 2 * d * r1 * n * q + 4 * m ^ 2 * d * n ^ 2 * q + 11 * m ^ 2 * r1 ^ 2 * n * p +
      12 * m ^ 2 * r1 * n ^ 2 * p + 8 * m ^ 2 * r2 ^ 2 * p ^ 2 + 16 * m ^ 2 * n ^ 2 * p * q +
      10 * m * d ^ 2 * r1 * r2 * p + 2 * m * d ^ 2 * n ^ 2 * p + 2 * m * d * r1 * r2 ^ 3 +
      22 * m * d * r1 * p * q ^ 2 + 10 * m * d * r2 * n * q ^ 2 + 2 * m * r1 ^ 3 * r2 * p +
      2 * m * r1 ^ 2 * n ^ 2 * p + 24 * m * r1 * r2 ^ 2 * p * q + 17 * m * r1 * n * p ^ 2 * q +
      20 * m * r2 ^ 2 * n * p * q + 2 * m * n ^ 3 * p ^ 2 + d ^ 3 * p * q ^ 2 +
      2 * d ^ 2 * r2 ^ 2 * p ^ 2 + d ^ 2 * p ^ 3 * q + 4 * d * r1 * r2 ^ 2 * n * p +
      2 * d * r1 * n * p ^ 3 + 2 * d * r2 ^ 2 * n * q ^ 2 + 3 * d * n ^ 2 * p ^ 2 * q +
      2 * r1 ^ 2 * r2 ^ 2 * n * q + r1 ^ 2 * p ^ 3 * q + r1 * r2 * n ^ 3 * p +
      r1 * p ^ 2 * q ^ 3 + r2 * n ^ 3 * p ^ 2

theorem hurwitz3_part2_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part2 m d r1 r2 n p q := by
  unfold hurwitz3_part2
  positivity

/-- Part 3 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part3 (m d r1 r2 n p q : ℝ) : ℝ :=
    16 * m ^ 5 * r2 + 10 * m ^ 4 * r2 ^ 2 + 22 * m ^ 3 * d ^ 2 * q + 32 * m ^ 3 * d * q ^ 2 +
      32 * m ^ 3 * r1 * q ^ 2 + 48 * m ^ 3 * n * p * q + 27 * m ^ 2 * d ^ 2 * r2 * q +
      16 * m ^ 2 * d * r1 * p ^ 2 + 20 * m ^ 2 * d * n * p ^ 2 + 8 * m ^ 2 * r1 ^ 2 * n * q +
      4 * m ^ 2 * r1 * n ^ 2 * q + 27 * m ^ 2 * r2 ^ 2 * p * q + 4 * m ^ 2 * n * p ^ 3 +
      12 * m * d ^ 2 * r1 * r2 * q + 7 * m * d ^ 2 * n * p ^ 2 + 6 * m * d * r1 * r2 ^ 2 * n +
      4 * m * d * r1 * q ^ 3 + 4 * m * d * r2 * p ^ 3 + 4 * m * r1 ^ 3 * r2 * q +
      7 * m * r1 ^ 2 * n * p ^ 2 + 11 * m * r1 * r2 ^ 2 * q ^ 2 + 13 * m * r1 * n * p * q ^ 2 +
      5 * m * r2 ^ 2 * n * q ^ 2 + 2 * m * n ^ 2 * p ^ 3 + 2 * d ^ 2 * r1 * r2 ^ 2 * p +
      4 * d ^ 2 * r2 ^ 2 * p * q + 2 * d ^ 2 * p ^ 2 * q ^ 2 + 4 * d * r1 * r2 ^ 2 * n * q +
      6 * d * r1 * n * p ^ 2 * q + d * r2 ^ 2 * p ^ 3 + 2 * d * n * p ^ 3 * q +
      5 * r1 ^ 2 * r2 ^ 2 * p * q + 2 * r1 ^ 2 * p ^ 2 * q ^ 2 + 3 * r1 * r2 * n ^ 2 * p ^ 2 +
      r2 ^ 3 * n ^ 2 * p + r2 * n ^ 2 * p ^ 3

theorem hurwitz3_part3_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part3 m d r1 r2 n p q := by
  unfold hurwitz3_part3
  positivity

/-- Part 4 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part4 (m d r1 r2 n p q : ℝ) : ℝ :=
    16 * m ^ 5 * n + 30 * m ^ 4 * r2 * n + 6 * m ^ 3 * d * r1 ^ 2 + 2 * m ^ 3 * r1 ^ 3 +
      2 * m ^ 3 * r2 ^ 3 + 16 * m ^ 3 * n * q ^ 2 + 11 * m ^ 2 * d ^ 2 * n * p +
      54 * m ^ 2 * d * r1 * p * q + 42 * m ^ 2 * d * n * p * q + 8 * m ^ 2 * r1 ^ 2 * p ^ 2 +
      20 * m ^ 2 * r1 * n * p ^ 2 + 14 * m ^ 2 * r2 ^ 2 * q ^ 2 + 24 * m ^ 2 * n * p ^ 2 * q +
      3 * m * d ^ 2 * r1 * n * p + 11 * m * d ^ 2 * n * p * q + 15 * m * d * r1 * r2 ^ 2 * p +
      2 * m * d * r2 ^ 3 * n + 22 * m * d * r2 * p ^ 2 * q + m * r1 ^ 3 * n * p +
      11 * m * r1 ^ 2 * n * p * q + 13 * m * r1 * r2 * n ^ 2 * p + 4 * m * r1 * p ^ 3 * q +
      m * r2 ^ 2 * p ^ 3 + 6 * m * n ^ 2 * p ^ 2 * q + 3 * d ^ 2 * r1 * r2 ^ 2 * q +
      2 * d ^ 2 * r2 ^ 2 * q ^ 2 + d ^ 2 * p * q ^ 3 + 3 * d * r1 * r2 ^ 2 * p ^ 2 +
      4 * d * r1 * n * p * q ^ 2 + 4 * d * r2 ^ 2 * p ^ 2 * q + 3 * d * n * p ^ 2 * q ^ 2 +
      2 * r1 ^ 2 * r2 ^ 2 * q ^ 2 + r1 ^ 2 * p * q ^ 3 + 5 * r1 * r2 * n ^ 2 * p * q +
      r2 ^ 3 * n * p ^ 2 + 3 * r2 * n ^ 2 * p ^ 2 * q

theorem hurwitz3_part4_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part4 m d r1 r2 n p q := by
  unfold hurwitz3_part4
  positivity

/-- Part 5 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part5 (m d r1 r2 n p q : ℝ) : ℝ :=
    16 * m ^ 5 * p + 30 * m ^ 4 * r2 * p + 34 * m ^ 3 * d * r1 * r2 +
      17 * m ^ 3 * r1 ^ 2 * r2 + 17 * m ^ 3 * r2 ^ 2 * n + 2 * m ^ 3 * p ^ 3 +
      8 * m ^ 2 * d ^ 2 * n * q + 28 * m ^ 2 * d * r1 * q ^ 2 + 12 * m ^ 2 * d * n * q ^ 2 +
      27 * m ^ 2 * r1 ^ 2 * p * q + 42 * m ^ 2 * r1 * n * p * q + 3 * m ^ 2 * r2 * n ^ 3 +
      20 * m ^ 2 * n * p * q ^ 2 + 3 * m * d ^ 2 * r1 * p ^ 2 + 2 * m * d ^ 2 * n * q ^ 2 +
      20 * m * d * r1 * r2 ^ 2 * q + 4 * m * d * r2 ^ 3 * p + 24 * m * d * r2 * p * q ^ 2 +
      m * r1 ^ 3 * p ^ 2 + 2 * m * r1 ^ 2 * n * q ^ 2 + 4 * m * r1 * r2 * n ^ 2 * q +
      11 * m * r1 * p ^ 2 * q ^ 2 + 10 * m * r2 ^ 2 * p ^ 2 * q + 4 * m * n * p ^ 3 * q +
      d ^ 2 * r1 * r2 * n * p + 2 * d ^ 2 * r2 * n * p ^ 2 + d * r1 ^ 2 * r2 ^ 2 * p +
      9 * d * r1 * r2 ^ 2 * p * q + 2 * d * r1 * p ^ 3 * q + 4 * d * r2 ^ 2 * p * q ^ 2 +
      d * p ^ 3 * q ^ 2 + 2 * r1 ^ 2 * r2 * n ^ 2 * p + r1 * r2 ^ 3 * n * p +
      2 * r1 * r2 * n * p ^ 3 + 2 * r2 ^ 3 * n * p * q + 2 * r2 * n * p ^ 3 * q

theorem hurwitz3_part5_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part5 m d r1 r2 n p q := by
  unfold hurwitz3_part5
  positivity

/-- Part 6 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part6 (m d r1 r2 n p q : ℝ) : ℝ :=
    24 * m ^ 5 * q + 40 * m ^ 4 * r2 * q + 12 * m ^ 3 * d * r1 * n + 6 * m ^ 3 * r1 ^ 2 * n +
      17 * m ^ 3 * r2 ^ 2 * p + 22 * m ^ 3 * p ^ 2 * q + 8 * m ^ 2 * d ^ 2 * p ^ 2 +
      3 * m ^ 2 * d * r2 ^ 3 + 3 * m ^ 2 * d * p ^ 3 + 14 * m ^ 2 * r1 ^ 2 * q ^ 2 +
      12 * m ^ 2 * r1 * n * q ^ 2 + 23 * m ^ 2 * r2 * n ^ 2 * p + 4 * m ^ 2 * p ^ 3 * q +
      12 * m * d ^ 2 * r1 * p * q + m * d ^ 2 * p ^ 3 + 20 * m * d * r1 * r2 * n * p +
      4 * m * d * r2 ^ 3 * q + 6 * m * d * r2 * q ^ 3 + 4 * m * r1 ^ 3 * p * q +
      m * r1 ^ 2 * p ^ 3 + 19 * m * r1 * r2 * n * p ^ 2 + 6 * m * r1 * p * q ^ 3 +
      11 * m * r2 ^ 2 * p * q ^ 2 + 6 * m * n * p ^ 2 * q ^ 2 + 2 * d ^ 2 * r1 * r2 * p ^ 2 +
      3 * d ^ 2 * r2 * n * p * q + 3 * d * r1 ^ 2 * r2 ^ 2 * q + 4 * d * r1 * r2 ^ 2 * q ^ 2 +
      4 * d * r1 * p ^ 2 * q ^ 2 + d * r2 ^ 2 * q ^ 3 + d * p ^ 2 * q ^ 3 +
      4 * r1 ^ 2 * r2 * n * p ^ 2 + r1 * r2 ^ 3 * n * q + 8 * r1 * r2 * n * p ^ 2 * q +
      r2 ^ 3 * p ^ 2 * q + 3 * r2 * n * p ^ 2 * q ^ 2

theorem hurwitz3_part6_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part6 m d r1 r2 n p q := by
  unfold hurwitz3_part6
  positivity

/-- Part 7 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part7 (m d r1 r2 n p q : ℝ) : ℝ :=
    10 * m ^ 4 * d ^ 2 + 10 * m ^ 4 * n ^ 2 + 34 * m ^ 3 * d * r1 * p +
      17 * m ^ 3 * r1 ^ 2 * p + 22 * m ^ 3 * r2 ^ 2 * q + 32 * m ^ 3 * p * q ^ 2 +
      27 * m ^ 2 * d ^ 2 * p * q + 16 * m ^ 2 * d * r2 ^ 2 * n + 27 * m ^ 2 * d * p ^ 2 * q +
      3 * m ^ 2 * r1 * r2 ^ 3 + 3 * m ^ 2 * r1 * p ^ 3 + 13 * m ^ 2 * r2 * n ^ 2 * q +
      14 * m ^ 2 * p ^ 2 * q ^ 2 + 6 * m * d ^ 2 * r1 * q ^ 2 + 10 * m * d ^ 2 * p ^ 2 * q +
      16 * m * d * r1 * r2 * n * q + 3 * m * d * r2 ^ 2 * n ^ 2 + m * d * n ^ 3 * p +
      2 * m * r1 ^ 3 * q ^ 2 + 10 * m * r1 ^ 2 * p ^ 2 * q + 38 * m * r1 * r2 * n * p * q +
      m * r2 ^ 3 * n ^ 2 + 2 * m * r2 ^ 2 * q ^ 3 + 2 * m * p ^ 3 * q ^ 2 +
      6 * d ^ 2 * r1 * r2 * p * q + d ^ 2 * r2 * n * q ^ 2 + 2 * d * r1 ^ 2 * r2 * n * p +
      2 * d * r1 * r2 * n ^ 2 * p + 2 * d * r1 * p * q ^ 3 + 2 * d * r2 * n ^ 2 * p ^ 2 +
      r1 ^ 3 * r2 ^ 2 * q + 6 * r1 ^ 2 * r2 * n * p * q + 2 * r1 * r2 ^ 3 * p * q +
      7 * r1 * r2 * n * p * q ^ 2 + r2 ^ 3 * p * q ^ 2 + r2 * p ^ 3 * q ^ 2

theorem hurwitz3_part7_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part7 m d r1 r2 n p q := by
  unfold hurwitz3_part7
  positivity

/-- Part 8 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part8 (m d r1 r2 n p q : ℝ) : ℝ :=
    20 * m ^ 4 * d * r1 + 28 * m ^ 4 * n * p + 44 * m ^ 3 * d * r1 * q +
      22 * m ^ 3 * r1 ^ 2 * q + 17 * m ^ 3 * r2 * n ^ 2 + 8 * m ^ 3 * q ^ 3 +
      14 * m ^ 2 * d ^ 2 * q ^ 2 + 26 * m ^ 2 * d * r2 ^ 2 * p + 34 * m ^ 2 * d * p * q ^ 2 +
      16 * m ^ 2 * r1 * r2 ^ 2 * n + 27 * m ^ 2 * r1 * p ^ 2 * q +
      23 * m ^ 2 * r2 * n * p ^ 2 + 8 * m ^ 2 * p * q ^ 3 + m * d ^ 2 * r2 ^ 3 +
      11 * m * d ^ 2 * p * q ^ 2 + 15 * m * d * r1 * r2 * p ^ 2 + 14 * m * d * r2 ^ 2 * n * p +
      6 * m * d * n ^ 2 * p ^ 2 + m * r1 ^ 2 * r2 ^ 3 + 11 * m * r1 ^ 2 * p * q ^ 2 +
      10 * m * r1 * r2 * n * q ^ 2 + 3 * m * r2 ^ 3 * n * p + 4 * m * r2 * n ^ 3 * p +
      2 * m * p ^ 2 * q ^ 3 + 3 * d ^ 2 * r1 * r2 * q ^ 2 + d ^ 2 * r2 * p ^ 3 +
      d * r1 ^ 2 * r2 * p ^ 2 + 6 * d * r1 * r2 * n * p ^ 2 + d * r2 ^ 3 * n * p +
      2 * d * r2 * n ^ 2 * p * q + r1 ^ 3 * r2 * n * p + r1 ^ 2 * r2 * n * q ^ 2 +
      r1 * r2 ^ 3 * q ^ 2 + 2 * r1 * r2 * p ^ 3 * q + r2 ^ 2 * n ^ 3 * p + r2 * p ^ 2 * q ^ 3

theorem hurwitz3_part8_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part8 m d r1 r2 n p q := by
  unfold hurwitz3_part8
  positivity

/-- Part 9 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part9 (m d r1 r2 n p q : ℝ) : ℝ :=
    30 * m ^ 4 * d * r2 + 32 * m ^ 4 * n * q + 17 * m ^ 3 * d * r2 ^ 2 +
      17 * m ^ 3 * r1 * r2 ^ 2 + 44 * m ^ 3 * r2 * n * p + 3 * m ^ 2 * d ^ 3 * r2 +
      9 * m ^ 2 * d * r1 ^ 2 * r2 + 27 * m ^ 2 * d * r2 ^ 2 * q + 8 * m ^ 2 * d * q ^ 3 +
      19 * m ^ 2 * r1 * r2 ^ 2 * p + 34 * m ^ 2 * r1 * p * q ^ 2 +
      56 * m ^ 2 * r2 * n * p * q + m * d ^ 3 * r2 ^ 2 + 3 * m * d ^ 2 * r2 ^ 2 * n +
      2 * m * d ^ 2 * q ^ 3 + 46 * m * d * r1 * r2 * p * q + 14 * m * d * r2 ^ 2 * n * q +
      8 * m * d * n ^ 2 * p * q + 3 * m * r1 ^ 2 * r2 ^ 2 * n + 2 * m * r1 ^ 2 * q ^ 3 +
      2 * m * r1 * r2 * p ^ 3 + 3 * m * r2 ^ 3 * n * q + 9 * m * r2 * n ^ 2 * p ^ 2 +
      d ^ 3 * r2 ^ 2 * p + 3 * d ^ 2 * r1 * n * p ^ 2 + 4 * d ^ 2 * r2 * p ^ 2 * q +
      6 * d * r1 ^ 2 * r2 * p * q + 9 * d * r1 * r2 * n * p * q + d * r2 ^ 3 * n * q +
      2 * d * r2 * n * p ^ 3 + 2 * r1 ^ 3 * r2 * p * q + 5 * r1 ^ 2 * r2 * p ^ 2 * q +
      3 * r1 * r2 ^ 2 * n ^ 2 * p + 5 * r1 * r2 * p ^ 2 * q ^ 2 + 2 * r2 ^ 2 * n ^ 2 * p ^ 2

theorem hurwitz3_part9_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part9 m d r1 r2 n p q := by
  unfold hurwitz3_part9
  positivity

/-- Part 10 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part10 (m d r1 r2 n p q : ℝ) : ℝ :=
    20 * m ^ 4 * d * n + 10 * m ^ 4 * p ^ 2 + 34 * m ^ 3 * d * r2 * n +
      34 * m ^ 3 * r1 * r2 * n + 48 * m ^ 3 * r2 * n * q + 3 * m ^ 2 * d ^ 3 * p +
      9 * m ^ 2 * d * r1 ^ 2 * p + 9 * m ^ 2 * d * r2 * n ^ 2 + 3 * m ^ 2 * r1 ^ 3 * r2 +
      27 * m ^ 2 * r1 * r2 ^ 2 * q + 8 * m ^ 2 * r1 * q ^ 3 + 18 * m ^ 2 * r2 * n * q ^ 2 +
      4 * m * d ^ 3 * r2 * p + 10 * m * d ^ 2 * r2 ^ 2 * p + 3 * m * d * r1 ^ 2 * r2 ^ 2 +
      22 * m * d * r1 * r2 * q ^ 2 + 10 * m * d * r2 ^ 2 * p ^ 2 + 4 * m * d * n * p ^ 3 +
      5 * m * r1 ^ 2 * r2 ^ 2 * p + 2 * m * r1 * r2 ^ 3 * n + 24 * m * r1 * r2 * p ^ 2 * q +
      m * r2 ^ 3 * p ^ 2 + 14 * m * r2 * n ^ 2 * p * q + d ^ 3 * r2 ^ 2 * q +
      3 * d ^ 2 * r1 * n * p * q + 4 * d ^ 2 * r2 * p * q ^ 2 + 3 * d * r1 ^ 2 * r2 * q ^ 2 +
      2 * d * r1 * r2 * n * q ^ 2 + d * r2 ^ 3 * p ^ 2 + 6 * d * r2 * n * p ^ 2 * q +
      r1 ^ 3 * r2 * q ^ 2 + 5 * r1 ^ 2 * r2 * p * q ^ 2 + r1 * r2 ^ 2 * n ^ 2 * q +
      3 * r1 * r2 * p * q ^ 3 + 3 * r2 ^ 2 * n ^ 2 * p * q

theorem hurwitz3_part10_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part10 m d r1 r2 n p q := by
  unfold hurwitz3_part10
  positivity

/-- Part 11 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part11 (m d r1 r2 n p q : ℝ) : ℝ :=
    30 * m ^ 4 * d * p + 40 * m ^ 4 * p * q + 52 * m ^ 3 * d * r2 * p +
      45 * m ^ 3 * r1 * r2 * p + 17 * m ^ 3 * r2 * p ^ 2 + 4 * m ^ 2 * d ^ 3 * q +
      12 * m ^ 2 * d * r1 ^ 2 * q + 41 * m ^ 2 * d * r2 * n * p + 3 * m ^ 2 * r1 ^ 3 * p +
      9 * m ^ 2 * r1 * r2 * n ^ 2 + 3 * m ^ 2 * r2 ^ 3 * n + 3 * m ^ 2 * r2 * p ^ 3 +
      4 * m * d ^ 3 * r2 * q + 10 * m * d ^ 2 * r2 ^ 2 * q + 8 * m * d * r1 ^ 2 * r2 * p +
      4 * m * d * r1 * n ^ 2 * p + 22 * m * d * r2 ^ 2 * p * q + 17 * m * d * n * p ^ 2 * q +
      10 * m * r1 ^ 2 * r2 ^ 2 * q + 2 * m * r1 * r2 ^ 3 * p + 27 * m * r1 * r2 * p * q ^ 2 +
      4 * m * r2 ^ 3 * p * q + 4 * m * r2 * n * p ^ 3 + d ^ 3 * r2 * p ^ 2 +
      3 * d ^ 2 * r1 * p ^ 2 * q + d ^ 2 * r2 * q ^ 3 + 3 * d * r1 ^ 2 * n * p ^ 2 +
      d * r1 * r2 * p ^ 3 + 2 * d * r2 ^ 3 * p * q + 4 * d * r2 * n * p * q ^ 2 +
      r1 ^ 3 * n * p ^ 2 + r1 ^ 2 * r2 * q ^ 3 + 4 * r1 * r2 ^ 2 * n * p ^ 2 +
      r1 * n ^ 3 * p ^ 2 + r2 ^ 2 * n * p ^ 3

theorem hurwitz3_part11_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part11 m d r1 r2 n p q := by
  unfold hurwitz3_part11
  positivity

/-- Part 12 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part12 (m d r1 r2 n p q : ℝ) : ℝ :=
    40 * m ^ 4 * d * q + 24 * m ^ 4 * q ^ 2 + 58 * m ^ 3 * d * r2 * q +
      58 * m ^ 3 * r1 * r2 * q + 58 * m ^ 3 * r2 * p * q + 9 * m ^ 2 * d ^ 2 * r1 * r2 +
      16 * m ^ 2 * d * r1 * r2 ^ 2 + 40 * m ^ 2 * d * r2 * n * q + 4 * m ^ 2 * r1 ^ 3 * q +
      43 * m ^ 2 * r1 * r2 * n * p + 3 * m ^ 2 * r2 ^ 3 * p + 27 * m ^ 2 * r2 * p ^ 2 * q +
      m * d ^ 3 * n * p + 9 * m * d ^ 2 * r2 * n * p + 12 * m * d * r1 ^ 2 * r2 * q +
      14 * m * d * r1 * n * p ^ 2 + 11 * m * d * r2 ^ 2 * q ^ 2 + 13 * m * d * n * p * q ^ 2 +
      11 * m * r1 ^ 2 * r2 * n * p + 4 * m * r1 * r2 ^ 3 * q + 6 * m * r1 * r2 * q ^ 3 +
      2 * m * r2 ^ 3 * q ^ 2 + 20 * m * r2 * n * p ^ 2 * q + 2 * d ^ 3 * r2 * p * q +
      3 * d ^ 2 * r1 * p * q ^ 2 + d ^ 2 * n ^ 2 * p ^ 2 + 3 * d * r1 ^ 2 * n * p * q +
      9 * d * r1 * r2 * p ^ 2 * q + d * r2 ^ 3 * q ^ 2 + 2 * d * r2 * p ^ 3 * q +
      r1 ^ 3 * n * p * q + r1 ^ 2 * n ^ 2 * p ^ 2 + 8 * r1 * r2 ^ 2 * n * p * q +
      r1 * n ^ 2 * p ^ 3 + 4 * r2 ^ 2 * n * p ^ 2 * q

theorem hurwitz3_part12_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part12 m d r1 r2 n p q := by
  unfold hurwitz3_part12
  positivity

/-- Part 13 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part13 (m d r1 r2 n p q : ℝ) : ℝ :=
    10 * m ^ 4 * r1 ^ 2 + 2 * m ^ 3 * d ^ 3 + 6 * m ^ 3 * d * n ^ 2 + 6 * m ^ 3 * r1 * n ^ 2 +
      32 * m ^ 3 * r2 * q ^ 2 + 9 * m ^ 2 * d ^ 2 * r1 * p + 18 * m ^ 2 * d * r1 * r2 * n +
      26 * m ^ 2 * d * r2 * p ^ 2 + 8 * m ^ 2 * r1 ^ 2 * r2 ^ 2 +
      40 * m ^ 2 * r1 * r2 * n * q + 4 * m ^ 2 * r2 ^ 3 * q + 34 * m ^ 2 * r2 * p * q ^ 2 +
      m * d ^ 3 * p ^ 2 + 8 * m * d ^ 2 * r2 * n * q + 3 * m * d * r1 ^ 2 * n * p +
      22 * m * d * r1 * n * p * q + 9 * m * d * r2 * n ^ 2 * p + 4 * m * d * p ^ 3 * q +
      8 * m * r1 ^ 2 * r2 * n * q + 3 * m * r1 * r2 ^ 2 * n ^ 2 + m * r1 * n ^ 3 * p +
      m * r2 ^ 2 * n ^ 3 + 16 * m * r2 * n * p * q ^ 2 + d ^ 3 * r2 * q ^ 2 +
      d ^ 2 * r2 ^ 3 * p + d ^ 2 * n ^ 2 * p * q + 3 * d * r1 ^ 2 * p ^ 2 * q +
      9 * d * r1 * r2 * p * q ^ 2 + 2 * d * r2 ^ 2 * n ^ 2 * p + 4 * d * r2 * p ^ 2 * q ^ 2 +
      r1 ^ 3 * p ^ 2 * q + r1 ^ 2 * n ^ 2 * p * q + 2 * r1 * r2 ^ 2 * n * q ^ 2 +
      3 * r1 * n ^ 2 * p ^ 2 * q + 3 * r2 ^ 2 * n * p * q ^ 2

theorem hurwitz3_part13_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part13 m d r1 r2 n p q := by
  unfold hurwitz3_part13
  positivity

/-- Part 14 of the expanded Routh-Hurwitz determinant (see `hurwitz3`). -/
def hurwitz3_part14 (m d r1 r2 n p q : ℝ) : ℝ :=
    30 * m ^ 4 * r1 * r2 + 6 * m ^ 3 * d ^ 2 * r1 + 33 * m ^ 3 * d * n * p +
      33 * m ^ 3 * r1 * n * p + 2 * m ^ 3 * n ^ 3 + 12 * m ^ 2 * d ^ 2 * r1 * q +
      45 * m ^ 2 * d * r1 * r2 * p + 66 * m ^ 2 * d * r2 * p * q +
      9 * m ^ 2 * r1 ^ 2 * r2 * n + 19 * m ^ 2 * r1 * r2 * p ^ 2 + 8 * m ^ 2 * r2 ^ 2 * n ^ 2 +
      8 * m ^ 2 * r2 * q ^ 3 + 4 * m * d ^ 3 * p * q + 10 * m * d ^ 2 * r2 * p ^ 2 +
      3 * m * d * r1 ^ 2 * p ^ 2 + 4 * m * d * r1 * n * q ^ 2 + 4 * m * d * r2 * n ^ 2 * q +
      11 * m * d * p ^ 2 * q ^ 2 + 5 * m * r1 ^ 2 * r2 * p ^ 2 + 15 * m * r1 * r2 ^ 2 * n * p +
      6 * m * r1 * n ^ 2 * p ^ 2 + 9 * m * r2 ^ 2 * n ^ 2 * p + 4 * m * r2 * p ^ 3 * q +
      d ^ 3 * n * p ^ 2 + d ^ 2 * r2 ^ 3 * q + d ^ 2 * n * p ^ 3 + 3 * d * r1 ^ 2 * p * q ^ 2 +
      2 * d * r1 * r2 * q ^ 3 + d * r2 ^ 2 * n ^ 2 * q + 2 * d * r2 * p * q ^ 3 +
      r1 ^ 3 * p * q ^ 2 + r1 ^ 2 * n * p ^ 3 + 5 * r1 * r2 ^ 2 * p ^ 2 * q +
      2 * r1 * n * p ^ 3 * q + r2 ^ 2 * p ^ 3 * q

theorem hurwitz3_part14_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3_part14 m d r1 r2 n p q := by
  unfold hurwitz3_part14
  positivity

/-- The Routh-Hurwitz determinant `c1 c2 c3 - c3^2 - c1^2 c4` of that quartic, expanded: all of
its 534 monomials have a positive coefficient. It is split into 15 parts only to keep each
definition small. -/
def hurwitz3 (m d r1 r2 n p q : ℝ) : ℝ :=
    hurwitz3_part0 m d r1 r2 n p q + hurwitz3_part1 m d r1 r2 n p q +
      hurwitz3_part2 m d r1 r2 n p q + hurwitz3_part3 m d r1 r2 n p q +
      hurwitz3_part4 m d r1 r2 n p q + hurwitz3_part5 m d r1 r2 n p q +
      hurwitz3_part6 m d r1 r2 n p q + hurwitz3_part7 m d r1 r2 n p q +
      hurwitz3_part8 m d r1 r2 n p q + hurwitz3_part9 m d r1 r2 n p q +
      hurwitz3_part10 m d r1 r2 n p q + hurwitz3_part11 m d r1 r2 n p q +
      hurwitz3_part12 m d r1 r2 n p q + hurwitz3_part13 m d r1 r2 n p q +
      hurwitz3_part14 m d r1 r2 n p q

theorem hurwitz3_eq (m d r1 r2 n p q : ℝ) :
    c1 m d r1 r2 n p q * c2 m d r1 r2 n p q * c3 m d r1 r2 n p q - c3 m d r1 r2 n p q ^ 2 -
      c1 m d r1 r2 n p q ^ 2 * c4 m d r1 r2 n p q = hurwitz3 m d r1 r2 n p q := by
  unfold c1 c2 c3 c4 hurwitz3 hurwitz3_part0 hurwitz3_part1 hurwitz3_part2 hurwitz3_part3 hurwitz3_part4 hurwitz3_part5 hurwitz3_part6 hurwitz3_part7 hurwitz3_part8 hurwitz3_part9 hurwitz3_part10 hurwitz3_part11 hurwitz3_part12 hurwitz3_part13 hurwitz3_part14
  ring

theorem hurwitz3_pos (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) : 0 < hurwitz3 m d r1 r2 n p q := by
  unfold hurwitz3
  have := hurwitz3_part0_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part1_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part2_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part3_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part4_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part5_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part6_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part7_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part8_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part9_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part10_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part11_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part12_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part13_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  have := hurwitz3_part14_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
  linarith

/-- The Routh-Hurwitz conditions hold for every admissible value of the seven quantities. -/
theorem routh_hurwitz (m d r1 r2 n p q : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1) (hr2 : 0 < r2)
    (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) :
    0 < c1 m d r1 r2 n p q ∧ 0 < c2 m d r1 r2 n p q ∧ 0 < c3 m d r1 r2 n p q ∧
      0 < c4 m d r1 r2 n p q ∧
      c3 m d r1 r2 n p q ^ 2 + c1 m d r1 r2 n p q ^ 2 * c4 m d r1 r2 n p q <
        c1 m d r1 r2 n p q * c2 m d r1 r2 n p q * c3 m d r1 r2 n p q := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · unfold c1; positivity
  · unfold c2; positivity
  · unfold c3; positivity
  · unfold c4; positivity
  · have h := hurwitz3_eq m d r1 r2 n p q
    have hpos := hurwitz3_pos m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
    linarith

/-- Eigenvalues of a matrix with the sign pattern of the Jacobian at an endemic equilibrium:
the five rows of `J v = z v` are `E0`-`E4`, and `B C = (m + d + r1) n` is the relation that the
equilibrium equations force on the two cross-infection entries. -/
theorem eigen_re_neg (m d r1 r2 n p q B C : ℝ) (hm : 0 < m) (hd : 0 ≤ d) (hr1 : 0 < r1)
    (hr2 : 0 < r2) (hn : 0 < n) (hp : 0 < p) (hq : 0 < q) (hBC : B * C = (m + d + r1) * n)
    (z : ℂ) (v : Fin 5 → ℂ) (hv : v ≠ 0)
    (E0 : (-(p : ℂ) - (m : ℂ)) * v 0 + (r2 : ℂ) * v 2 - (B : ℂ) * v 4 = z * v 0)
    (E1 : (p : ℂ) * v 0 - ((m : ℂ) + (d : ℂ) + (r1 : ℂ)) * v 1 + (B : ℂ) * v 4 = z * v 1)
    (E2 : (r1 : ℂ) * v 1 - ((r2 : ℂ) + (m : ℂ)) * v 2 = z * v 2)
    (E3 : -(C : ℂ) * v 1 - ((q : ℂ) + (n : ℂ)) * v 3 = z * v 3)
    (E4 : (C : ℂ) * v 1 + (q : ℂ) * v 3 - (n : ℂ) * v 4 = z * v 4) : z.re < 0 := by
  have hBC' : (B : ℂ) * (C : ℂ) = ((m : ℂ) + (d : ℂ) + (r1 : ℂ)) * (n : ℂ) := by
    exact_mod_cast hBC
  have hdet : ∀ i : Fin 5, (z + (n : ℂ)) *
      (z ^ 4 + ((c1 m d r1 r2 n p q : ℝ) : ℂ) * z ^ 3 + ((c2 m d r1 r2 n p q : ℝ) : ℂ) * z ^ 2 +
        ((c3 m d r1 r2 n p q : ℝ) : ℂ) * z + ((c4 m d r1 r2 n p q : ℝ) : ℂ)) * v i = 0 := by
    intro i
    unfold c1 c2 c3 c4
    push_cast
    fin_cases i

    · show _ * v 0 = 0
      linear_combination (-(((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)*(-(B : ℂ)*(C : ℂ) + (d : ℂ)*(n : ℂ) + (d : ℂ)*(q : ℂ) + (d : ℂ)*z + (m : ℂ)*(n : ℂ) + (m : ℂ)*(q : ℂ) + (m : ℂ)*z + (n : ℂ)*(r1 : ℂ) + (n : ℂ)*z + (q : ℂ)*(r1 : ℂ) + (q : ℂ)*z + (r1 : ℂ)*z + z ^ 2))) * E0 +
        (-(((n : ℂ) + z)*(-(B : ℂ)*(C : ℂ)*(m : ℂ) - (B : ℂ)*(C : ℂ)*(r2 : ℂ) - (B : ℂ)*(C : ℂ)*z + (n : ℂ)*(r1 : ℂ)*(r2 : ℂ) + (q : ℂ)*(r1 : ℂ)*(r2 : ℂ) + (r1 : ℂ)*(r2 : ℂ)*z))) * E1 +
        (-((r2 : ℂ)*((n : ℂ) + z)*(-(B : ℂ)*(C : ℂ) + (d : ℂ)*(n : ℂ) + (d : ℂ)*(q : ℂ) + (d : ℂ)*z + (m : ℂ)*(n : ℂ) + (m : ℂ)*(q : ℂ) + (m : ℂ)*z + (n : ℂ)*(r1 : ℂ) + (n : ℂ)*z + (q : ℂ)*(r1 : ℂ) + (q : ℂ)*z + (r1 : ℂ)*z + z ^ 2))) * E2 +
        (-(-(B : ℂ)*(q : ℂ)*((d : ℂ)*(m : ℂ) + (d : ℂ)*(r2 : ℂ) + (d : ℂ)*z + (m : ℂ) ^ 2 + (m : ℂ)*(r1 : ℂ) + (m : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*z + (r1 : ℂ)*z + (r2 : ℂ)*z + z ^ 2))) * E3 +
        (-(-(B : ℂ)*((n : ℂ) + (q : ℂ) + z)*((d : ℂ)*(m : ℂ) + (d : ℂ)*(r2 : ℂ) + (d : ℂ)*z + (m : ℂ) ^ 2 + (m : ℂ)*(r1 : ℂ) + (m : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*z + (r1 : ℂ)*z + (r2 : ℂ)*z + z ^ 2))) * E4 +
        (-(-((m : ℂ) + z)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)) * v 0) * hBC'
    · show _ * v 1 = 0
      linear_combination (-((p : ℂ)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E0 +
        (-(((n : ℂ) + z)*((m : ℂ) + (p : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E1 +
        (-((p : ℂ)*(r2 : ℂ)*((n : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E2 +
        (-((B : ℂ)*(q : ℂ)*((m : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z))) * E3 +
        (-((B : ℂ)*((m : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E4 +
        (-(-((m : ℂ) + z)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)) * v 1) * hBC'
    · show _ * v 2 = 0
      linear_combination (-((p : ℂ)*(r1 : ℂ)*((n : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E0 +
        (-((r1 : ℂ)*((n : ℂ) + z)*((m : ℂ) + (p : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E1 +
        (-(((n : ℂ) + z)*(-(B : ℂ)*(C : ℂ)*(m : ℂ) - (B : ℂ)*(C : ℂ)*z + (d : ℂ)*(m : ℂ)*(n : ℂ) + (d : ℂ)*(m : ℂ)*(q : ℂ) + (d : ℂ)*(m : ℂ)*z + (d : ℂ)*(n : ℂ)*(p : ℂ) + (d : ℂ)*(n : ℂ)*z + (d : ℂ)*(p : ℂ)*(q : ℂ) + (d : ℂ)*(p : ℂ)*z + (d : ℂ)*(q : ℂ)*z + (d : ℂ)*z ^ 2 + (m : ℂ) ^ 2*(n : ℂ) + (m : ℂ) ^ 2*(q : ℂ) + (m : ℂ) ^ 2*z + (m : ℂ)*(n : ℂ)*(p : ℂ) + (m : ℂ)*(n : ℂ)*(r1 : ℂ) + 2*(m : ℂ)*(n : ℂ)*z + (m : ℂ)*(p : ℂ)*(q : ℂ) + (m : ℂ)*(p : ℂ)*z + (m : ℂ)*(q : ℂ)*(r1 : ℂ) + 2*(m : ℂ)*(q : ℂ)*z + (m : ℂ)*(r1 : ℂ)*z + 2*(m : ℂ)*z ^ 2 + (n : ℂ)*(p : ℂ)*(r1 : ℂ) + (n : ℂ)*(p : ℂ)*z + (n : ℂ)*(r1 : ℂ)*z + (n : ℂ)*z ^ 2 + (p : ℂ)*(q : ℂ)*(r1 : ℂ) + (p : ℂ)*(q : ℂ)*z + (p : ℂ)*(r1 : ℂ)*z + (p : ℂ)*z ^ 2 + (q : ℂ)*(r1 : ℂ)*z + (q : ℂ)*z ^ 2 + (r1 : ℂ)*z ^ 2 + z ^ 3))) * E2 +
        (-((B : ℂ)*(q : ℂ)*(r1 : ℂ)*((m : ℂ) + z))) * E3 +
        (-((B : ℂ)*(r1 : ℂ)*((m : ℂ) + z)*((n : ℂ) + (q : ℂ) + z))) * E4 +
        (-(-((m : ℂ) + z)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)) * v 2) * hBC'
    · show _ * v 3 = 0
      linear_combination (-(-(C : ℂ)*(p : ℂ)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z))) * E0 +
        (-(-(C : ℂ)*((n : ℂ) + z)*((m : ℂ) + (p : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z))) * E1 +
        (-(-(C : ℂ)*(p : ℂ)*(r2 : ℂ)*((n : ℂ) + z))) * E2 +
        (-(-(B : ℂ)*(C : ℂ)*(m : ℂ) ^ 2 - (B : ℂ)*(C : ℂ)*(m : ℂ)*(r2 : ℂ) - 2*(B : ℂ)*(C : ℂ)*(m : ℂ)*z - (B : ℂ)*(C : ℂ)*(r2 : ℂ)*z - (B : ℂ)*(C : ℂ)*z ^ 2 + (d : ℂ)*(m : ℂ) ^ 2*(n : ℂ) + (d : ℂ)*(m : ℂ) ^ 2*z + (d : ℂ)*(m : ℂ)*(n : ℂ)*(p : ℂ) + (d : ℂ)*(m : ℂ)*(n : ℂ)*(r2 : ℂ) + 2*(d : ℂ)*(m : ℂ)*(n : ℂ)*z + (d : ℂ)*(m : ℂ)*(p : ℂ)*z + (d : ℂ)*(m : ℂ)*(r2 : ℂ)*z + 2*(d : ℂ)*(m : ℂ)*z ^ 2 + (d : ℂ)*(n : ℂ)*(p : ℂ)*(r2 : ℂ) + (d : ℂ)*(n : ℂ)*(p : ℂ)*z + (d : ℂ)*(n : ℂ)*(r2 : ℂ)*z + (d : ℂ)*(n : ℂ)*z ^ 2 + (d : ℂ)*(p : ℂ)*(r2 : ℂ)*z + (d : ℂ)*(p : ℂ)*z ^ 2 + (d : ℂ)*(r2 : ℂ)*z ^ 2 + (d : ℂ)*z ^ 3 + (m : ℂ) ^ 3*(n : ℂ) + (m : ℂ) ^ 3*z + (m : ℂ) ^ 2*(n : ℂ)*(p : ℂ) + (m : ℂ) ^ 2*(n : ℂ)*(r1 : ℂ) + (m : ℂ) ^ 2*(n : ℂ)*(r2 : ℂ) + 3*(m : ℂ) ^ 2*(n : ℂ)*z + (m : ℂ) ^ 2*(p : ℂ)*z + (m : ℂ) ^ 2*(r1 : ℂ)*z + (m : ℂ) ^ 2*(r2 : ℂ)*z + 3*(m : ℂ) ^ 2*z ^ 2 + (m : ℂ)*(n : ℂ)*(p : ℂ)*(r1 : ℂ) + (m : ℂ)*(n : ℂ)*(p : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*(n : ℂ)*(p : ℂ)*z + (m : ℂ)*(n : ℂ)*(r1 : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*(n : ℂ)*(r1 : ℂ)*z + 2*(m : ℂ)*(n : ℂ)*(r2 : ℂ)*z + 3*(m : ℂ)*(n : ℂ)*z ^ 2 + (m : ℂ)*(p : ℂ)*(r1 : ℂ)*z + (m : ℂ)*(p : ℂ)*(r2 : ℂ)*z + 2*(m : ℂ)*(p : ℂ)*z ^ 2 + (m : ℂ)*(r1 : ℂ)*(r2 : ℂ)*z + 2*(m : ℂ)*(r1 : ℂ)*z ^ 2 + 2*(m : ℂ)*(r2 : ℂ)*z ^ 2 + 3*(m : ℂ)*z ^ 3 + (n : ℂ)*(p : ℂ)*(r1 : ℂ)*z + (n : ℂ)*(p : ℂ)*(r2 : ℂ)*z + (n : ℂ)*(p : ℂ)*z ^ 2 + (n : ℂ)*(r1 : ℂ)*(r2 : ℂ)*z + (n : ℂ)*(r1 : ℂ)*z ^ 2 + (n : ℂ)*(r2 : ℂ)*z ^ 2 + (n : ℂ)*z ^ 3 + (p : ℂ)*(r1 : ℂ)*z ^ 2 + (p : ℂ)*(r2 : ℂ)*z ^ 2 + (p : ℂ)*z ^ 3 + (r1 : ℂ)*(r2 : ℂ)*z ^ 2 + (r1 : ℂ)*z ^ 3 + (r2 : ℂ)*z ^ 3 + z ^ 4)) * E3 +
        (-(-(B : ℂ)*(C : ℂ)*((m : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z))) * E4 +
        (-(-((m : ℂ) + z)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)) * v 3) * hBC'
    · show _ * v 4 = 0
      linear_combination (-((C : ℂ)*(p : ℂ)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z))) * E0 +
        (-((C : ℂ)*((n : ℂ) + z)*((m : ℂ) + (p : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z))) * E1 +
        (-((C : ℂ)*(p : ℂ)*(r2 : ℂ)*((n : ℂ) + z))) * E2 +
        (-((q : ℂ)*((d : ℂ)*(m : ℂ) ^ 2 + (d : ℂ)*(m : ℂ)*(p : ℂ) + (d : ℂ)*(m : ℂ)*(r2 : ℂ) + 2*(d : ℂ)*(m : ℂ)*z + (d : ℂ)*(p : ℂ)*(r2 : ℂ) + (d : ℂ)*(p : ℂ)*z + (d : ℂ)*(r2 : ℂ)*z + (d : ℂ)*z ^ 2 + (m : ℂ) ^ 3 + (m : ℂ) ^ 2*(p : ℂ) + (m : ℂ) ^ 2*(r1 : ℂ) + (m : ℂ) ^ 2*(r2 : ℂ) + 3*(m : ℂ) ^ 2*z + (m : ℂ)*(p : ℂ)*(r1 : ℂ) + (m : ℂ)*(p : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*(p : ℂ)*z + (m : ℂ)*(r1 : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*(r1 : ℂ)*z + 2*(m : ℂ)*(r2 : ℂ)*z + 3*(m : ℂ)*z ^ 2 + (p : ℂ)*(r1 : ℂ)*z + (p : ℂ)*(r2 : ℂ)*z + (p : ℂ)*z ^ 2 + (r1 : ℂ)*(r2 : ℂ)*z + (r1 : ℂ)*z ^ 2 + (r2 : ℂ)*z ^ 2 + z ^ 3))) * E3 +
        (-(((n : ℂ) + (q : ℂ) + z)*((d : ℂ)*(m : ℂ) ^ 2 + (d : ℂ)*(m : ℂ)*(p : ℂ) + (d : ℂ)*(m : ℂ)*(r2 : ℂ) + 2*(d : ℂ)*(m : ℂ)*z + (d : ℂ)*(p : ℂ)*(r2 : ℂ) + (d : ℂ)*(p : ℂ)*z + (d : ℂ)*(r2 : ℂ)*z + (d : ℂ)*z ^ 2 + (m : ℂ) ^ 3 + (m : ℂ) ^ 2*(p : ℂ) + (m : ℂ) ^ 2*(r1 : ℂ) + (m : ℂ) ^ 2*(r2 : ℂ) + 3*(m : ℂ) ^ 2*z + (m : ℂ)*(p : ℂ)*(r1 : ℂ) + (m : ℂ)*(p : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*(p : ℂ)*z + (m : ℂ)*(r1 : ℂ)*(r2 : ℂ) + 2*(m : ℂ)*(r1 : ℂ)*z + 2*(m : ℂ)*(r2 : ℂ)*z + 3*(m : ℂ)*z ^ 2 + (p : ℂ)*(r1 : ℂ)*z + (p : ℂ)*(r2 : ℂ)*z + (p : ℂ)*z ^ 2 + (r1 : ℂ)*(r2 : ℂ)*z + (r1 : ℂ)*z ^ 2 + (r2 : ℂ)*z ^ 2 + z ^ 3))) * E4 +
        (-(-((m : ℂ) + z)*((n : ℂ) + z)*((m : ℂ) + (r2 : ℂ) + z)) * v 4) * hBC'
  obtain ⟨i, hi⟩ : ∃ i, v i ≠ 0 := by
    by_contra hcon
    push Not at hcon
    exact hv (funext hcon)
  have hprod := (mul_eq_zero.mp (hdet i)).resolve_right hi
  rcases mul_eq_zero.mp hprod with h | h
  · have hz : z = -(n : ℂ) := by linear_combination h
    rw [hz]
    simpa using hn
  · obtain ⟨hc1, hc2, hc3, hc4, hH⟩ := routh_hurwitz m d r1 r2 n p q hm hd hr1 hr2 hn hp hq
    exact quartic_re_neg _ _ _ _ hc1 hc2 hc3 hc4 hH z h

/-- The Jacobian matrix of the vector field at the state `x`. -/
noncomputable def jacobian (P : Params) (x : State) : Matrix (Fin 5) (Fin 5) ℝ :=
  !![ -P.betav * x 4 - P.muh, 0, P.r2, 0, -P.betav * x 0;
      P.betav * x 4, -(P.muh + P.delt + P.r1), 0, 0, P.betav * x 0;
      0, P.r1, -(P.r2 + P.muh), 0, 0;
      0, -P.betah * x 3, 0, -P.betah * x 1 - P.muv, 0;
      0, P.betah * x 3, 0, P.betah * x 1, -P.muv ]

/-- **Local stability for all parameters.** At an endemic equilibrium of a legal parameter set
(any `r2 > 0`, any `delta >= 0`), every complex eigenvalue of the Jacobian has negative real
part. In particular no Hopf bifurcation of the endemic equilibrium occurs anywhere in parameter
space. -/
theorem endemicEq_linearly_stable (P : Params) (hP : P.Legal) (e : State) (he : EndemicEq P e)
    (z : ℂ) (v : Fin 5 → ℂ) (hv : v ≠ 0)
    (hzv : ((jacobian P e).map (algebraMap ℝ ℂ)).mulVec v = z • v) : z.re < 0 := by
  obtain ⟨h0, h1, h2, h3, h4⟩ := he.eqs
  have e0 := he.2 0
  have e1 := he.2 1
  have e3 := he.2 3
  have e4 := he.2 4
  obtain ⟨hLh, hLv, hbh, hbv, hmu, hmv, hdl, hr1, hr2⟩ := hP
  have hBC : (P.betav * e 0) * (P.betah * e 3) = (P.muh + P.delt + P.r1) * P.muv := by
    have h : e 1 * ((P.betav * e 0) * (P.betah * e 3)) =
        e 1 * ((P.muh + P.delt + P.r1) * P.muv) := by
      linear_combination P.muv * h1 + P.betav * e 0 * h4
    exact mul_left_cancel₀ e1.ne' h
  have E0 := congrFun hzv 0
  have E1 := congrFun hzv 1
  have E2 := congrFun hzv 2
  have E3 := congrFun hzv 3
  have E4 := congrFun hzv 4
  simp [jacobian, Matrix.mulVec, dotProduct, Fin.sum_univ_five] at E0 E1 E2 E3 E4
  refine eigen_re_neg P.muh P.delt P.r1 P.r2 P.muv (P.betav * e 4) (P.betah * e 1)
    (P.betav * e 0) (P.betah * e 3) hmu hdl hr1 hr2 hmv (mul_pos hbv e4) (mul_pos hbh e1) hBC
    z v hv ?_ ?_ ?_ ?_ ?_
  · push_cast; linear_combination E0
  · push_cast; linear_combination E1
  · linear_combination E2
  · push_cast; linear_combination E3
  · push_cast; linear_combination E4

/-- The matrix `jacobian P x` is the derivative of the vector field at `x`. -/
theorem hasFDerivAt_field (P : Params) (x : State) :
    HasFDerivAt (field P) (Matrix.toLin' (jacobian P x)).toContinuousLinearMap x := by
  have d0 := hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 5) x
  have d1 := hasFDerivAt_apply (𝕜 := ℝ) (1 : Fin 5) x
  have d2 := hasFDerivAt_apply (𝕜 := ℝ) (2 : Fin 5) x
  have d3 := hasFDerivAt_apply (𝕜 := ℝ) (3 : Fin 5) x
  have d4 := hasFDerivAt_apply (𝕜 := ℝ) (4 : Fin 5) x
  rw [hasFDerivAt_pi']
  intro i
  fin_cases i
  · have h := ((((hasFDerivAt_const P.Lamh x).sub ((d4.const_mul P.betav).mul d0)).sub
      (d0.const_mul P.muh)).add (d2.const_mul P.r2))
    convert h using 1
    · ext v
      simp [field]
    · ext v
      simp [jacobian, dotProduct, Fin.sum_univ_five]
      ring
  · have h := (((d4.const_mul P.betav).mul d0).sub (d1.const_mul (P.muh + P.delt + P.r1)))
    convert h using 1
    · ext v
      simp [field]
    · ext v
      simp [jacobian, dotProduct, Fin.sum_univ_five]
      ring
  · have h := ((d1.const_mul P.r1).sub (d2.const_mul (P.r2 + P.muh)))
    convert h using 1
    · ext v
      simp [field]
    · ext v
      simp [jacobian, dotProduct, Fin.sum_univ_five]
      ring
  · have h := (((hasFDerivAt_const P.Lamv x).sub ((d3.const_mul P.betah).mul d1)).sub
      (d3.const_mul P.muv))
    convert h using 1
    · ext v
      simp [field]
    · ext v
      simp [jacobian, dotProduct, Fin.sum_univ_five]
      ring
  · have h := (((d3.const_mul P.betah).mul d1).sub (d4.const_mul P.muv))
    convert h using 1
    · ext v
      simp [field]
    · ext v
      simp [jacobian, dotProduct, Fin.sum_univ_five]
      ring

end Bio.ross_macdonald_waning_immunity_global_stability
```

## Verification script for the Lyapunov criterion (`verify_rm_lyapunov.py`)

Python 3, standard library only, exact arithmetic. Save the block as `verify_rm_lyapunov.py` and run
`python3 verify_rm_lyapunov.py --jobs=4`. The lines of `DATA` are the cut points of the grid and, per cell,
the indices of the cell, `c` and the upper triangle of `Q` (row by row), all multiplied by 100000.

```python
"""Exact check of the Lyapunov criterion of the note (section "Global stability for delta > 0 on a parameter region")
for the Ross-Macdonald SIRS-SI model with waning immunity.  Python 3 standard library only, exact rational and
integer arithmetic, no floating point.  Usage:  python3 verify_rm_lyapunov.py [--jobs=4]

What it does:
 1. self-test: the identity V' = u^T N(Z, I, theta) u, the identity W' = beta_v Z s + kappa beta_h I x, the
    formulas for the endemic point and the affine form used below, at random rational points;
 2. for each cell of a grid of parameter boxes: reads a certificate (Q, c), checks Q > 0 and c > 0, and proves
    that the 8 matrices N(Z, I, theta), Z in {0, M}, I in {0, N}, theta in {0, 1}, are negative definite for
    EVERY parameter vector of the cell (vertices of a box of extended variables, with bisection).

Dimensionless form: time in units of 1/mu_h, hosts in units of N = Lambda_h/mu_h, vectors in units of
M = Lambda_v/mu_v.  Six parameters remain:  p = (bv, bh, muv, delta, r1, r2)  with
    bv = beta_v M / mu_h,  bh = beta_h N / mu_h,  muv = mu_v/mu_h,  delta, r1, r2 in units of mu_h.
State deviation u = (s, i, r, x, z) from the endemic point; a = 1 + delta + r1, b = 1 + r2.

    M(E, F) = [[-1-E, 0, r2, 0, -T1], [E, -a, 0, 0, T1], [0, r1, -b, 0, 0], [0, -T2, 0, -muv-F, 0], [0, T2, 0, F, -muv]]
    N = sym(Q M(E, F)) + c * (theta * C1 + (1 - theta) * C2)
    C1 = G1 sym(e_i e_s^T) + bv sym(e_z e_s^T),   C2 = H1 sym(e_i e_x^T) + H2 sym(e_z e_x^T)
with E = bv Z in [0, bv], F = bh I in [0, bh], theta in [0, 1] and the derived quantities
    T2 = bh X*,  T1 = bv S* = a muv / T2,  G1 = bv/kappa = bv T2 / a,  H1 = kappa bh = a bh / T2,  H2 = kappa^2 bh = a^2 bh / T2^2.
N is affine in the "extended variables" (delta, r1, r2, muv, T1, T2, bv, bh, G1, H1, H2) at each of the 8 vertex
types (E in {0, bv}, F in {0, bh}, theta in {0, 1}), so -N > 0 at all vertices of a box that encloses the
extended variables proves -N > 0 for every parameter in the piece and every (Z, I, theta) in the unit box.
All arithmetic is exact (Python integers and Fractions)."""
from fractions import Fraction as Fr
from itertools import product

NAMES = ('bv', 'bh', 'muv', 'delta', 'r1', 'r2')
DDEN = 2**40

def down(x): return Fr((x.numerator*DDEN)//x.denominator, DDEN)
def up(x): return Fr(-((-x.numerator*DDEN)//x.denominator), DDEN)

def y_of(bv, bh, muv, delta, r1, r2):
    """y = bh I*  (closed form of the endemic point)"""
    a = 1 + delta + r1; b = 1 + r2
    return b*(bh*bv - muv*a)/(bv*((1 + delta)*b + r1) + a*b)

def T2_of(bv, bh, muv, delta, r1, r2):
    """T2 = bh X* = bh muv / (y + muv)"""
    return bh*muv/(y_of(bv, bh, muv, delta, r1, r2) + muv)

def derived_ranges(box):
    """box: dict name -> (lo, hi) of Fractions.  Returns None if R0 > 1 is not certain on the box, else a dict of
    enclosures (lo, hi) of the extended variables.
    y and T2 are monotone in each parameter (y: increasing in bv, bh, r2, decreasing in muv, delta, r1;
    T2: increasing in bh, muv, delta, r1, decreasing in bv, r2), so their ranges are exact corner values.
    The other derived quantities are written as functions that are monotone in each of (a, bv, bh, muv, y, T2),
    with y and T2 treated as independent variables in their ranges: a valid (not tight) enclosure."""
    (bvl, bvh), (bhl, bhh), (ml, mh), (dl, dh), (r1l, r1h), (r2l, r2h) = [box[n] for n in NAMES]
    al, ah = 1 + dl + r1l, 1 + dh + r1h
    if bhl*bvl - mh*ah <= 0: return None            # R0^2 = bh bv/(muv a) > 1 everywhere on the box
    ylo = y_of(bvl, bhl, mh, dh, r1h, r2l); yhi = y_of(bvh, bhh, ml, dl, r1l, r2h)
    assert 0 < ylo <= yhi
    T2 = (down(T2_of(bvh, bhl, ml, dl, r1l, r2h)), up(T2_of(bvl, bhh, mh, dh, r1h, r2l)))
    assert 0 < T2[0] <= T2[1]
    def meet(*ivs):
        lo = max(iv[0] for iv in ivs); hi = min(iv[1] for iv in ivs); assert lo <= hi; return (down(lo), up(hi))
    T1 = meet((al*(ylo + ml)/bhh, ah*(yhi + mh)/bhl), (al*ml/T2[1], ah*mh/T2[0]))            # T1 = a (y + muv)/bh = a muv/T2
    G1 = meet((bvl*T2[0]/ah, bvh*T2[1]/al), (bvl*bhl/(ah*(1 + yhi/ml)), bvh*bhh/(al*(1 + ylo/mh))))   # G1 = bv T2/a = bv bh/(a (1 + y/muv))
    H1 = meet((al*(1 + ylo/mh), ah*(1 + yhi/ml)), (al*bhl/T2[1], ah*bhh/T2[0]))              # H1 = a (1 + y/muv) = a bh/T2
    H2 = (down(H1[0]*H1[0]/bhh), up(H1[1]*H1[1]/bhl))                                        # H2 = H1^2/bh
    return dict(delta=(dl, dh), r1=(r1l, r1h), r2=(r2l, r2h), muv=(ml, mh), T1=T1, T2=T2, bv=(bvl, bvh), bh=(bhl, bhh), G1=G1, H1=H1, H2=H2)

def unit(j, k):
    m = [[Fr(0)]*5 for _ in range(5)]; m[j][k] = Fr(1); return m

def madd(*terms):
    out = [[Fr(0)]*5 for _ in range(5)]
    for coef, m in terms:
        for j in range(5):
            for k in range(5): out[j][k] += coef*m[j][k]
    return out

def sym_QM(Q, Mk):
    QM = [[sum(Q[j][l]*Mk[l][k] for l in range(5)) for k in range(5)] for j in range(5)]
    return [[(QM[j][k] + QM[k][j])/2 for k in range(5)] for j in range(5)]

def symunit(j, k):
    m = [[Fr(0)]*5 for _ in range(5)]; m[j][k] += Fr(1, 2); m[k][j] += Fr(1, 2); return m

S_, I_, R_, X_, Z_ = range(5)
# dM/d(variable): the matrix M above is  M_const + sum_var var * MVAR[var]
M_CONST = madd((-1, unit(S_, S_)), (-1, unit(I_, I_)), (-1, unit(R_, R_)))
MVAR = {
    'delta': madd((-1, unit(I_, I_))),
    'r1':    madd((-1, unit(I_, I_)), (1, unit(R_, I_))),
    'r2':    madd((1, unit(S_, R_)), (-1, unit(R_, R_))),
    'muv':   madd((-1, unit(X_, X_)), (-1, unit(Z_, Z_))),
    'T1':    madd((-1, unit(S_, Z_)), (1, unit(I_, Z_))),
    'T2':    madd((-1, unit(X_, I_)), (1, unit(Z_, I_))),
    'E':     madd((-1, unit(S_, S_)), (1, unit(I_, S_))),
    'F':     madd((-1, unit(X_, X_)), (1, unit(Z_, X_))),
}

def affine_pieces(Q, c, E, F, th):
    """constant matrix and dict var -> coefficient matrix of N for one vertex type (E, F, th in {0,1})"""
    const = sym_QM(Q, M_CONST)
    co = {v: sym_QM(Q, MVAR[v]) for v in ('delta', 'r1', 'r2', 'muv', 'T1', 'T2')}
    bvm = [[Fr(0)]*5 for _ in range(5)]; use_bv = False
    if E: bvm = madd((1, bvm), (1, sym_QM(Q, MVAR['E']))); use_bv = True
    if th:
        bvm = madd((1, bvm), (c, symunit(Z_, S_))); use_bv = True
        co['G1'] = madd((c, symunit(I_, S_)))
    else:
        co['H1'] = madd((c, symunit(I_, X_))); co['H2'] = madd((c, symunit(Z_, X_)))
    if use_bv: co['bv'] = bvm
    if F: co['bh'] = sym_QM(Q, MVAR['F'])
    return const, co

def posdef_int(A):
    """A: 5x5 symmetric integer matrix (list of lists).  Sylvester's criterion by fraction-free elimination."""
    n = len(A); A = [row[:] for row in A]; prev = 1
    for k in range(n):
        if A[k][k] <= 0: return False
        for i in range(k+1, n):
            for j in range(k+1, n):
                A[i][j] = (A[i][j]*A[k][k] - A[i][k]*A[k][j])//prev
        prev = A[k][k]
    return True

def lcm_den(vals):
    from math import lcm
    d = 1
    for v in vals: d = lcm(d, v.denominator)
    return d

def check_piece(Q, c, box):
    """True if -N > 0 at every vertex of the extended box, for the 8 vertex types.  False otherwise (or if R0 > 1 is not certain)."""
    rng = derived_ranges(box)
    if rng is None: return False
    for E, F, th in product((0, 1), repeat=3):
        const, co = affine_pieces(Q, c, E, F, th)
        names = sorted(co)
        # integer scaling: common denominator of everything
        flat = [const[j][k] for j in range(5) for k in range(5)]
        lo = {v: rng[v][0] for v in names}; hi = {v: rng[v][1] for v in names}
        terms0 = madd((1, const), *[(lo[v], co[v]) for v in names])          # all variables at their lower ends
        steps = {v: madd((hi[v] - lo[v], co[v])) for v in names}             # add to move a variable to its upper end
        allv = [terms0[j][k] for j in range(5) for k in range(5)] + [steps[v][j][k] for v in names for j in range(5) for k in range(5)]
        D = lcm_den(allv)
        cur = [[-int(terms0[j][k]*D) for k in range(5)] for j in range(5)]    # -N, integers
        st = [[[-int(steps[v][j][k]*D) for k in range(5)] for j in range(5)] for v in names]
        n = len(names); state = [0]*n
        if not posdef_int(cur): return False
        for g in range(1, 1 << n):                                           # Gray code walk over the 2^n vertices
            bit = (g & -g).bit_length() - 1
            sgn = 1 if state[bit] == 0 else -1; state[bit] ^= 1
            sb = st[bit]
            for j in range(5):
                cj = cur[j]; sj = sb[j]
                for k in range(5): cj[k] += sgn*sj[k]
            if not posdef_int(cur): return False
    return True

def certificate_ok(Q, c):
    """Q symmetric positive definite, c > 0"""
    if c <= 0: return False
    if any(Q[j][k] != Q[k][j] for j in range(5) for k in range(5)): return False
    D = lcm_den([Q[j][k] for j in range(5) for k in range(5)])
    return posdef_int([[int(Q[j][k]*D) for k in range(5)] for j in range(5)])

SPLIT_ORDER = NAMES
MAXDEPTH = 30

def verify_box(Q, c, box, depth=0, stats=None):
    """Verify the certificate on the box, bisecting the widest parameter (relative width) when the vertex test fails."""
    if stats is not None: stats['pieces'] = stats.get('pieces', 0) + 1
    if check_piece(Q, c, box): return True
    if depth >= MAXDEPTH: return False
    n = max(NAMES, key=lambda v: box[v][1]/box[v][0])
    lo, hi = box[n]; mid = (lo + hi)/2
    for part in ((lo, mid), (mid, hi)):
        b2 = dict(box); b2[n] = part
        if not verify_box(Q, c, b2, depth+1, stats): return False
    return True

DATA = '''
cuts bv 4 28/5 8
cuts bh 4 28/5 8
cuts muv 1 7/5 2
cuts delta 1/4 7/20 1/2 7/10 1 7/5 2 14/5 4
cuts r1 1 7/5 2
cuts r2 1 7/5 2
0 0 0 0 0 0|9243|52913 35928 15791 -13023 11196 52080 2057 -6014 16219 65034 366 -1525 72760 36805 48853
0 0 0 0 0 1|8770|50813 35881 15632 -12419 11644 47961 8288 -5847 16638 62545 -1007 -1865 73080 36967 47686
0 0 0 0 1 0|8318|48722 36398 16959 -12116 11612 50677 7840 -8472 17528 50191 627 -2096 73119 36814 48828
0 0 0 0 1 1|7824|48130 35990 17307 -12022 12126 48887 9169 -7750 16588 56874 -382 -2044 72264 37410 48726
0 0 0 1 0 0|9283|52715 35785 15855 -12997 11537 52760 157 -6725 16480 68391 614 -1326 72879 36733 49049
0 0 0 1 0 1|8834|50635 35916 15119 -12474 11999 48796 6167 -6518 16912 66995 -674 -1692 73302 36817 47883
0 0 0 1 1 0|8341|48472 36131 17097 -12079 11959 51168 6651 -9061 17794 52035 672 -1834 73279 36692 48990
0 0 0 1 1 1|7882|47863 35850 17131 -12047 12402 49000 8844 -8185 16860 57956 -251 -2053 72501 37199 48945
0 0 0 2 0 0|9314|52313 35533 15945 -12923 12024 53830 -2233 -7652 16688 73016 892 -1126 72971 36631 49446
0 0 0 2 0 1|8900|50338 35945 14395 -12600 12526 50098 2729 -7525 17346 74392 17 -1560 73668 36556 48203
0 0 0 2 1 0|8355|47983 35867 17030 -12052 12370 51511 6089 -9674 18079 53394 767 -1748 73535 36444 49312
0 0 0 2 1 1|7942|47450 35641 16932 -12078 12777 49187 8261 -8814 17250 59698 -65 -2032 72803 36922 49255
0 0 0 3 0 0|9262|51093 35232 16411 -12672 12056 53192 -816 -8252 16738 73906 924 -1286 72561 36726 50113
0 0 0 3 0 1|8953|48826 34891 15969 -12148 12619 50051 4342 -8103 16979 72049 -410 -876 73464 36515 49008
0 0 0 3 1 0|8300|46634 34717 18567 -11752 12602 50129 8305 -10169 17868 55491 800 -1379 73711 36140 49985
0 0 0 3 1 1|7979|46771 35253 16833 -12091 13255 49688 6940 -9678 17716 63573 324 -1996 73213 36559 49649
0 0 0 4 0 0|8966|47168 32761 20548 -11988 10955 47487 9344 -7871 16382 63268 -567 250 71804 37117 50407
0 0 0 4 0 1|8796|46106 32876 18817 -11709 11802 47179 9695 -7961 16631 67798 -865 -589 72375 36863 50085
0 0 0 4 1 0|8061|44462 32437 21815 -11522 11493 46427 12355 -9507 16737 58776 376 -306 72483 36708 50670
0 0 0 4 1 1|7875|43984 33024 19139 -11553 12803 46751 10874 -9863 17322 66506 644 -1986 73062 36355 50610
0 0 0 5 0 0|8499|40941 27376 23947 -11229 8451 40924 12191 -7331 14006 74063 387 1299 70335 38130 50297
0 0 0 5 0 1|8347|40993 28625 22884 -11096 9771 42490 13461 -7735 15044 70677 -657 1114 70937 37714 50523
0 0 0 5 1 0|7624|39104 27660 25207 -10781 9262 41032 16485 -8630 14156 66588 790 964 71494 37386 50549
0 0 0 5 1 1|7483|38593 28455 22410 -10831 10590 41939 15517 -9160 15131 71450 1395 -1032 72329 36725 50988
0 0 0 6 0 0|7825|30663 18340 21014 -10575 4718 30421 7840 -7073 9929 82657 1197 565 68550 39403 49358
0 0 0 6 0 1|7717|31462 20004 22217 -10385 5950 33371 9519 -7188 10814 87555 723 1731 69074 39092 49786
0 0 0 6 1 0|7062|27977 18567 22754 -9175 4333 32424 14351 -7232 9245 86200 4321 -2459 70324 38547 48999
0 0 0 6 1 1|6949|28817 19769 22125 -9530 6185 34456 12767 -8111 10461 86675 2769 -926 70767 38128 49613
0 0 0 7 0 0|6786|21605 11662 15029 -9476 1922 22022 5496 -5445 6488 85157 3360 -3399 66324 40681 49471
0 0 0 7 0 1|6725|21780 12135 15895 -9576 2558 23166 3767 -6398 7045 92933 2933 -2034 66868 40382 49530
0 0 0 7 1 0|6202|20516 12068 17570 -8629 2072 22412 10554 -5818 6180 88647 6148 -5897 67851 39713 49853
0 0 0 7 1 1|6136|20522 12465 17106 -8921 2959 24019 8359 -6988 6893 94411 5933 -5314 68769 39106 49995
0 0 1 0 0 0|15088|63676 33379 18937 -12497 2026 57306 -3140 3670 12556 62206 -1811 -528 62488 38262 54342
0 0 1 0 0 1|13856|60527 34298 19295 -12203 2281 53381 1688 4891 15235 60174 -5758 -2346 62390 37866 51503
0 0 1 0 1 0|14994|57866 32776 21242 -11553 4771 59217 325 135 11129 58128 -2538 868 65620 38165 54432
0 0 1 0 1 1|14395|57711 35735 17869 -10626 4676 54942 677 -1419 13322 63195 -2224 -2264 64848 38892 53342
0 0 1 1 0 0|15607|63705 33088 19327 -12121 2397 58738 -4925 3200 11463 64526 -1814 366 62498 38367 55132
0 0 1 1 0 1|14313|60654 34060 19615 -11956 2562 55401 -1455 3606 13844 64254 -4798 -557 62153 38327 53184
0 0 1 1 1 0|14833|56537 31863 22587 -11386 4733 59443 680 225 10440 61143 -2482 1716 65382 38263 54872
0 0 1 1 1 1|14039|56392 33689 20844 -10788 5106 60775 -7275 -2558 11898 76378 -948 1218 65218 38955 54179
0 0 1 2 0 0|16262|61483 33591 18907 -12273 3457 61028 -7235 2050 10688 70238 -2559 2332 63925 38177 55062
0 0 1 2 0 1|15076|60825 33506 20034 -11556 3118 60052 -7249 2176 10899 72242 -3362 2308 62355 38720 55341
0 0 1 2 1 0|14560|54908 30577 24097 -11278 4743 57401 3494 448 10015 61419 -2601 2135 65010 38318 55446
0 0 1 2 1 1|13906|53969 31783 22801 -10607 4979 60648 -4535 -1747 10573 75713 -1563 2376 65090 38833 54901
0 0 1 3 0 0|16245|57785 30769 22095 -12312 5450 61412 -4948 2214 7882 73173 -3554 4769 65143 37198 57568
0 0 1 3 0 1|15628|57389 31685 22236 -11303 5384 60572 -4915 1661 8704 71404 -5133 4383 64072 37889 57053
0 0 1 3 1 0|14101|52407 29041 25443 -11408 4791 54418 6275 336 9865 63000 -2724 2951 64752 38472 55660
0 0 1 3 1 1|13574|50980 29328 24495 -10500 4706 56366 1260 -1099 10024 74143 -1209 1949 64927 38670 55553
0 0 1 4 0 0|15514|53147 28789 23817 -12655 5898 54867 994 678 9579 71678 -4194 5815 65323 37767 56433
0 0 1 4 0 1|15007|52196 28673 23972 -11475 5265 57998 -218 1727 8002 74926 -3826 4502 64606 37646 57645
0 0 1 4 1 0|13460|48750 26930 26503 -11839 4949 49922 8630 -570 9979 66525 -2826 4489 64854 38733 55285
0 0 1 4 1 1|13023|47389 26795 25759 -10699 4462 51156 5542 -1149 9842 74295 -1385 2689 64580 38902 55580
0 0 1 5 0 0|14170|46991 25066 25225 -12202 3859 46184 7266 1161 8734 75930 -2374 4970 64494 38458 55880
0 0 1 5 0 1|13965|46031 26155 24531 -11898 4734 47413 6363 -643 10555 76234 -3293 5076 64662 38803 55234
0 0 1 5 1 0|12376|44064 24339 27468 -11270 2857 36686 16259 -1385 11317 69108 159 1841 63889 39802 53846
0 0 1 5 1 1|12162|42141 23942 25751 -11407 3920 42677 10382 -2199 10278 76519 -1105 3646 64871 39269 54349
0 0 1 6 0 0|12454|39392 20376 24431 -10690 407 30089 18109 1309 9716 79091 3653 -2458 62719 40321 53391
0 0 1 6 0 1|12261|37937 19197 22638 -11269 1163 31454 11949 -255 9348 85918 3515 -1385 63682 39770 53849
0 0 1 6 1 0|11066|37401 20301 26984 -9925 87 30399 19765 91 8436 75367 3841 -1772 62752 40622 53392
0 0 1 6 1 1|10848|36056 19263 25499 -10708 979 30242 14892 -2226 9326 81609 3247 -384 63707 40280 53169
0 0 1 7 0 0|10468|28609 13537 17705 -9665 -1348 23647 13522 377 5913 75501 4440 -5889 60256 41856 53191
0 0 1 7 0 1|10303|28493 12792 18811 -9685 -971 22356 8197 -814 6266 93059 5832 -3846 60232 42077 53515
0 0 1 7 1 0|9579|27020 13696 21903 -8894 -1673 23184 17717 362 4673 86505 7362 -5665 62106 41586 52406
0 0 1 7 1 1|9442|26309 12882 20039 -9272 -1084 22381 12314 -1567 5584 90569 8058 -6398 62894 40996 52868
0 1 0 0 0 0|8271|49838 38049 14733 -11556 9641 50437 11645 -4646 15294 47811 -357 -2173 73520 37746 44647
0 1 0 0 0 1|7760|48740 37149 16182 -11189 9810 48134 14571 -4131 14816 50072 -1486 -1991 72763 38293 44531
0 1 0 0 1 0|7475|47173 37831 16866 -10700 9802 51931 12258 -6403 14848 42081 27 -1578 72421 38479 45562
0 1 0 0 1 1|6910|46411 36952 18153 -10621 10055 49669 14628 -5547 13938 46556 -1133 -1465 71214 39152 45894
0 1 0 1 0 0|8372|49433 38034 14656 -11430 9811 51178 10501 -5190 15468 49594 -307 -1845 73604 37741 44678
0 1 0 1 0 1|7887|48442 37203 15855 -11118 10030 48952 13105 -4714 15022 52886 -1304 -1729 72959 38216 44557
0 1 0 1 1 0|7551|46814 37639 16862 -10595 10067 52567 11488 -6898 15045 43417 74 -1360 72628 38376 45565
0 1 0 1 1 1|7013|46205 36748 18156 -10579 10326 50326 13539 -6061 14127 48608 -966 -1278 71450 39004 45988
0 1 0 2 0 0|8491|48850 37880 14778 -11243 10102 52269 8888 -5950 15654 51840 -298 -1296 73720 37711 44792
0 1 0 2 0 1|8044|47999 37217 15585 -11007 10342 50171 10915 -5531 15271 56704 -1120 -1249 73177 38126 44647
0 1 0 2 1 0|7642|46405 37297 17009 -10478 10436 53338 10481 -7540 15273 45076 78 -1017 72805 38255 45697
0 1 0 2 1 1|7143|45683 36554 17870 -10468 10739 51409 12113 -6824 14455 51550 -778 -1029 71893 38785 45928
0 1 0 3 0 0|8602|48026 37576 15199 -10973 10477 53649 6937 -6907 15875 54181 -372 -512 73843 37681 44928
0 1 0 3 0 1|8201|47299 37137 15521 -10825 10706 51784 8210 -6543 15546 61043 -972 -564 73397 38038 44771
0 1 0 3 1 0|7727|45846 36780 17362 -10315 10909 54282 9196 -8350 15545 47272 28 -505 72999 38118 45858
0 1 0 3 1 1|7277|45140 36172 17912 -10359 11198 52503 10506 -7676 14775 54497 -666 -608 72221 38568 46071
0 1 0 4 0 0|8652|46482 37060 15411 -10396 11211 55127 5677 -8356 16013 57635 -355 -82 73929 37577 45464
0 1 0 4 0 1|8334|46320 36727 15901 -10569 11302 54073 4620 -7850 15788 66058 -1008 535 73611 37900 45097
0 1 0 4 1 0|7787|45035 35975 17909 -10117 11586 55367 7853 -9379 15830 49920 -134 197 73175 37926 46216
0 1 0 4 1 1|7402|44257 35424 18398 -10145 11827 54228 7920 -8833 15095 58921 -709 261 72579 38310 46300
0 1 0 5 0 0|8473|44709 35057 19153 -10023 11558 54646 5789 -9393 16026 58367 -1594 2120 73310 37845 46161
0 1 0 5 0 1|8268|43047 34552 18796 -9598 11589 53033 6608 -9331 15895 67083 -1460 1536 73489 37871 45752
0 1 0 5 1 0|7664|42561 34028 20746 -9469 11547 54431 9968 -10059 15440 52408 -1121 1707 72580 38161 46837
0 1 0 5 1 1|7424|41117 33541 20716 -9167 11680 53622 9050 -10021 15131 62216 -1048 1400 72625 38249 46526
0 1 0 6 0 0|8100|39841 29673 24058 -9184 10205 47305 12815 -9300 14776 64981 -1594 2619 71999 38381 47279
0 1 0 6 0 1|7949|38968 30108 24204 -8957 10598 47638 13184 -9680 15050 62603 -2168 3239 72429 38234 46910
0 1 0 6 1 0|7373|37161 29331 24537 -8298 9671 48330 17497 -9406 13759 59394 -897 1761 71567 38648 47424
0 1 0 6 1 1|7193|36516 29145 24710 -8306 10285 48295 14510 -10000 14010 64048 -1462 2690 71852 38558 47161
0 1 0 7 0 0|7247|30601 21488 17516 -8497 7289 40719 10355 -8134 11626 63531 -1036 64 69447 39539 48415
0 1 0 7 0 1|7194|30544 21935 19064 -8331 7698 40694 12082 -8354 11855 60021 -2006 975 69647 39495 48200
0 1 0 7 1 0|6650|27615 19763 15336 -8137 6222 38360 10344 -7725 10189 41723 -1481 -856 68236 40148 48708
0 1 0 7 1 1|6577|27970 20404 18219 -7941 7017 39443 10724 -8302 10534 52336 -2091 696 68828 39933 48397
0 1 1 0 0 0|13068|63294 36052 7389 -12413 5854 50966 13221 -1411 7153 55611 7808 -1170 63316 39092 55792
0 1 1 0 0 1|12313|61519 35354 10587 -11780 5142 50069 14924 -42 8115 52907 2599 -1592 62304 40260 55393
0 1 1 0 1 0|14202|61675 34501 12482 -12589 5313 54206 12755 818 8675 42015 2889 -1264 65737 38967 53256
0 1 1 0 1 1|13301|60477 33873 13614 -12121 5438 54033 13180 1168 8473 48443 1186 -1728 65062 39618 52861
0 1 1 1 0 0|13371|63405 36072 6554 -12561 6037 51566 12180 -1835 7203 59588 8493 -1040 63232 38908 55863
0 1 1 1 0 1|12597|61549 35548 9912 -11999 5080 50725 13549 -494 8213 56204 3236 -972 62327 40193 55391
0 1 1 1 1 0|14378|61183 34406 13277 -12280 5371 55292 11078 173 8758 42743 2592 -484 65863 39082 53055
0 1 1 1 1 1|13490|59988 34026 14082 -11914 5418 54906 11403 487 8575 50002 1229 -940 65192 39691 52728
0 1 1 2 0 0|13818|63339 36020 6194 -13007 5820 52045 11670 -1546 8011 60750 8272 -948 63744 38720 55263
0 1 1 2 0 1|13037|61228 35967 9551 -12308 4665 51285 11877 -785 8819 59048 3672 -117 62673 40064 54812
0 1 1 2 1 0|14633|60237 34406 14952 -11678 5321 56860 7879 -907 9080 44206 2018 776 66052 39298 52628
0 1 1 2 1 1|13764|59122 34272 15046 -11540 5366 56341 8331 -520 8805 52649 1165 201 65436 39785 52451
0 1 1 3 0 0|14431|62683 36168 6820 -12839 5690 52861 9926 -1566 8900 61756 6828 -1021 64327 38847 54818
0 1 1 3 0 1|13638|60566 36490 9629 -12250 4467 52402 8915 -1256 9396 63275 3582 628 63303 39957 54098
0 1 1 3 1 0|14860|58964 34565 16870 -10989 5420 58467 3504 -2164 10065 48116 918 1160 66467 39404 52172
0 1 1 3 1 1|14099|57786 34549 16810 -10957 5294 58651 3328 -1819 9250 57125 839 1602 65848 39873 51984
0 1 1 4 0 0|15267|62258 34732 9733 -12393 6269 57388 4308 -1566 9014 65035 3978 -503 65306 38898 54514
0 1 1 4 0 1|14518|60133 36037 10636 -11886 5066 55665 4259 -1789 9243 68409 2680 1399 64253 39750 53786
0 1 1 4 1 0|14572|56154 35586 17963 -10602 5830 58405 622 -3724 12791 51702 -1120 -154 67543 38984 51457
0 1 1 4 1 1|14281|55417 35586 18582 -10038 5593 60913 -4531 -3770 11148 68464 -313 1228 66602 39773 51488
0 1 1 5 0 0|15052|57380 35358 17358 -11426 5918 60429 -6004 -3205 12737 67010 -1403 821 66985 38765 52285
0 1 1 5 0 1|14904|56815 35861 17190 -10844 5391 62875 -11190 -2877 10938 82590 -1375 2923 65752 39586 52608
0 1 1 5 1 0|13214|52767 34137 18813 -11001 7786 61299 -629 -6137 14688 54507 -1637 -338 69353 37982 51459
0 1 1 5 1 1|13088|52488 34748 19638 -10358 7412 61473 -4272 -6223 14179 66504 -1209 -262 68496 38589 51398
0 1 1 6 0 0|13460|51512 30223 24126 -11075 6421 52434 5559 -3419 13171 65277 -1744 1454 66753 38896 52706
0 1 1 6 0 1|13167|50945 31209 23841 -10799 7029 54539 330 -4908 14276 71058 -1690 1396 67391 38676 52521
0 1 1 6 1 0|12162|48240 29165 25596 -10592 6588 51513 9424 -4950 13026 61752 -1203 1533 67094 39042 52541
0 1 1 6 1 1|11850|47688 30387 24761 -10245 7405 54369 2881 -6911 14580 70282 -400 670 68414 38534 52122
0 1 1 7 0 0|11713|40204 21084 21150 -10733 3075 39299 3740 -3431 9891 89825 1960 541 64033 40847 52030
0 1 1 7 0 1|11622|40102 21553 22779 -10530 3748 40337 932 -4402 10086 89173 1180 1579 64327 40708 52281
0 1 1 7 1 0|10761|36979 20249 21798 -10260 2838 38134 7679 -4067 9234 77560 1855 -1324 64742 40567 51580
0 1 1 7 1 1|10612|37308 20731 24109 -10061 3839 39095 4028 -5677 9925 87567 1896 797 65155 40494 51908
1 0 0 0 0 0|7665|57958 29605 26698 -11073 7396 46300 1099 -461 9539 62575 -4092 4353 64113 40107 53661
1 0 0 0 0 1|7130|56511 31392 23823 -10893 7790 50141 -2553 -1395 9373 73184 -2135 2257 65003 39538 54100
1 0 0 0 1 0|6718|56581 32225 24223 -11912 9469 47015 4113 -4528 12262 56403 -1268 554 66014 39334 53533
1 0 0 0 1 1|6221|54118 33549 21269 -12132 11048 48335 1907 -6430 13651 68604 1210 -2594 68431 38021 53488
1 0 0 1 0 0|7747|56432 28618 27330 -11066 7464 44556 2235 -775 9743 63971 -4138 4762 64443 40086 53382
1 0 0 1 0 1|7233|54964 30060 24827 -10723 7656 46989 290 -1576 9872 72510 -2088 2162 65088 39646 53743
1 0 0 1 1 0|6776|55371 31310 25222 -11745 9297 45894 5055 -4476 12026 58355 -1444 1185 66027 39401 53431
1 0 0 1 1 1|6284|53590 32686 21893 -12062 10822 46669 3233 -6296 13498 70230 1783 -2920 68400 37916 53819
1 0 0 2 0 0|7862|53387 27734 27647 -10717 7323 45685 5547 -499 8418 64061 -4160 4828 65050 39730 53678
1 0 0 2 0 1|7353|52870 28483 25708 -10567 7466 43675 2699 -1936 10323 73011 -2047 2362 65245 39793 53264
1 0 0 2 1 0|6850|51479 29667 26698 -10749 8257 44781 8275 -4194 10739 61699 -1394 1766 65845 39684 53233
1 0 0 2 1 1|6368|52329 31372 22979 -11856 10429 45120 4192 -6120 13102 71783 1516 -2098 68122 38112 53811
1 0 0 3 0 0|7788|49253 25891 27953 -10537 6939 42577 8090 -1361 8327 68107 -3563 5059 65384 39832 53245
1 0 0 3 0 1|7471|48100 26643 26345 -9779 6810 43945 5521 -2157 8714 74605 -2253 3171 65450 39886 53202
1 0 0 3 1 0|6740|48522 27607 27538 -10837 7945 41986 9241 -4564 10503 66364 -1183 2611 66023 39734 52934
1 0 0 3 1 1|6441|47395 28558 24863 -10560 8683 43109 7432 -5637 11331 74283 1119 -731 67383 38828 53337
1 0 0 4 0 0|7520|44657 22915 27495 -10914 6448 37963 8104 -2545 8277 75364 -2755 5639 65802 39902 52564
1 0 0 4 0 1|7268|43868 23657 26296 -10188 6429 39368 6197 -3141 8667 78996 -2054 4196 65659 40023 52669
1 0 0 4 1 0|6550|44041 24547 28167 -10749 6931 37223 10100 -5214 10096 72650 -480 3159 66241 39907 52167
1 0 0 4 1 1|6293|43429 25539 25190 -10721 7938 39359 8225 -5931 10675 78798 1249 290 67366 38980 52968
1 0 0 5 0 0|7054|37740 18977 25296 -10554 3948 29590 6881 -4262 8477 85379 211 3276 65657 40622 50712
1 0 0 5 0 1|6862|37012 19287 23522 -10460 4490 31470 5695 -4624 8438 87760 528 2436 66147 40245 51099
1 0 0 5 1 0|6244|37360 20868 28443 -9631 4135 29976 15700 -4710 8823 76054 2029 850 66637 40064 50964
1 0 0 5 1 1|6046|36300 20904 25299 -9965 5330 31953 12899 -5570 9210 82053 2990 -878 67796 39116 51730
1 0 0 6 0 0|6439|29798 14343 15791 -10238 1831 23289 6073 -4416 6938 50089 -1685 -2509 64347 40730 50958
1 0 0 6 0 1|6354|30040 15305 18758 -9986 2388 24745 8266 -4824 7320 59171 -1206 -1930 64963 40461 50922
1 0 0 6 1 0|5794|28125 14373 18794 -9720 1567 22794 9445 -5065 6343 54468 -210 -2014 65012 40710 50488
1 0 0 6 1 1|5677|28455 15258 21641 -9417 2653 25894 8110 -5785 6977 76130 1260 -1065 66305 40082 50748
1 0 0 7 0 0|5604|22748 10386 13713 -9059 4 18163 8919 -2738 4997 65489 2161 -5221 62736 41938 50747
1 0 0 7 0 1|5546|22865 10546 15024 -9199 432 18160 6852 -3777 5384 69564 1368 -4154 63097 41726 50687
1 0 0 7 1 0|5141|20566 9871 14115 -8568 -369 17804 9341 -2995 3824 62411 3704 -6639 63831 41431 50645
1 0 0 7 1 1|5069|20777 10072 15133 -8862 289 17802 7152 -4446 4575 70441 3463 -5952 64554 40977 50663
1 0 1 0 0 0|12695|64581 33418 21871 -10028 2054 51672 1717 4866 11332 48314 -5683 -2338 57528 39601 56762
1 0 1 0 0 1|11719|61793 32954 23643 -8916 2087 54950 -2107 4886 9432 60164 -5813 -426 56700 39746 58034
1 0 1 0 1 0|13012|58276 32031 23596 -10925 5106 53288 5128 1642 9759 52696 -4004 1062 63820 38676 55729
1 0 1 0 1 1|12199|56090 32282 23612 -9969 5108 54518 630 -68 10204 65531 -3223 1360 63862 39294 54900
1 0 1 1 0 0|13097|64185 33594 21643 -10241 2469 51618 1436 4220 11566 49550 -5516 -2072 58229 39598 56418
1 0 1 1 0 1|12113|61497 33103 23377 -9126 2452 54814 -2277 4204 9756 61177 -5545 -327 57341 39778 57664
1 0 1 1 1 0|12911|57180 30820 25031 -10869 5347 50919 6342 1382 9701 55413 -3736 1531 63583 38744 56211
1 0 1 1 1 1|12191|54735 30936 24443 -10013 5242 51794 3010 -154 10205 67396 -2163 778 64148 39025 55403
1 0 1 2 0 0|13681|63495 33717 21396 -10551 3243 52244 628 3180 11441 51490 -5364 -1227 59226 39596 56254
1 0 1 2 0 1|12695|61090 33239 23045 -9468 3033 55175 -3115 3278 9871 63143 -5233 279 58363 39782 57275
1 0 1 2 1 0|12759|55390 30139 25690 -11124 5521 47846 9717 966 10432 54609 -3540 1494 63932 38727 55894
1 0 1 2 1 1|12088|53016 29119 25775 -9990 5233 48153 5900 -24 10038 67691 -1981 926 63862 39023 55929
1 0 1 3 0 0|14262|60612 34063 21061 -11485 4881 50866 3469 1142 12670 50515 -5202 -590 61859 39255 55177
1 0 1 3 0 1|13401|59249 33617 22359 -10233 4202 56996 -4799 1814 9402 67308 -5210 2374 60475 39562 56919
1 0 1 3 1 0|12464|52805 29642 25930 -11542 5548 44231 14378 390 11445 53411 -2807 1006 64723 38597 55221
1 0 1 3 1 1|11846|50715 27542 26798 -9999 5094 45221 8377 11 9835 68149 -2031 1306 63378 39208 56240
1 0 1 4 0 0|13850|54970 31569 23712 -11853 6001 45309 11531 527 13551 53262 -4702 38 63495 38918 54775
1 0 1 4 0 1|13497|52860 31000 23989 -11127 6198 47842 9946 465 12548 58921 -4806 274 64028 38647 55062
1 0 1 4 1 0|11922|49579 28369 27171 -11184 4536 38422 17900 -860 12514 56117 -1678 974 63697 39796 54038
1 0 1 4 1 1|11510|47135 26062 26678 -10770 5222 44051 11812 588 8860 69002 -1842 1833 64699 38419 56457
1 0 1 5 0 0|12771|49903 28464 26742 -10505 4226 37855 19016 1511 12207 57476 -929 -2576 62584 39542 55129
1 0 1 5 0 1|12540|47242 27150 26426 -10883 5223 39192 15913 -195 12518 64744 -1547 -555 63902 39181 54951
1 0 1 5 1 0|11064|45389 25757 28948 -9745 2694 33800 20908 277 10513 61209 1028 -1353 62622 40355 54352
1 0 1 5 1 1|10734|42259 23179 27365 -10345 3405 35036 13810 -1400 9907 74318 -250 1833 62715 40465 54507
1 0 1 6 0 0|11373|40655 23664 23510 -9504 1705 34769 24406 2918 9604 61614 3314 -7752 63566 39338 54246
1 0 1 6 0 1|11017|38733 19831 19708 -10751 2069 27620 9872 -1047 10347 43190 -4087 -6006 60848 39958 54176
1 0 1 6 1 0|9970|36165 20193 20813 -9890 217 29135 17943 578 7688 45710 -152 -6020 61780 40314 53799
1 0 1 6 1 1|9710|35793 19251 24331 -9780 843 27117 16656 -830 8347 63940 1283 -3809 62018 40637 53561
1 0 1 7 0 0|9426|29150 14963 14800 -10010 803 22309 10736 -1941 8734 41966 -2446 -6460 60325 41141 53672
1 0 1 7 0 1|9156|29052 14131 16173 -9500 530 21718 9994 -1635 8832 53520 -969 -7086 60179 41036 53920
1 0 1 7 1 0|8446|26572 13721 15330 -9386 -377 21287 12050 -2219 6361 41646 -949 -6474 59841 41632 53702
1 0 1 7 1 1|8156|26253 12595 15022 -9451 -854 20120 9311 -2362 6049 40672 -1875 -7758 59348 41297 53968
1 1 0 0 0 0|6725|54674 36218 16358 -11832 10427 50160 7818 -4123 13949 51921 -89 -2423 72994 37075 47673
1 1 0 0 0 1|6288|52110 35787 17058 -11356 10800 46437 12908 -3925 14395 53311 -1325 -2701 73066 37241 46866
1 1 0 0 1 0|6095|50284 37354 17239 -10772 10332 49683 10460 -6708 15411 45855 843 -2876 73331 37339 46972
1 1 0 0 1 1|5611|48959 36396 18003 -10817 10970 46901 14820 -5833 14506 48244 -242 -3275 72434 37667 47644
1 1 0 1 0 0|6814|54413 36158 16353 -11764 10616 50661 6730 -4677 14193 53983 45 -2227 73075 37069 47700
1 1 0 1 0 1|6398|51933 35797 16767 -11349 11021 47039 11478 -4478 14639 56245 -1150 -2436 73218 37186 46898
1 1 0 1 1 0|6164|50078 37117 17450 -10720 10565 50072 9584 -7167 15616 47410 798 -2532 73404 37311 47010
1 1 0 1 1 1|5701|48637 36376 17699 -10766 11186 47518 13889 -6359 14832 50214 -87 -3162 72727 37541 47543
1 1 0 2 0 0|6921|54007 35994 16502 -11673 10893 51371 5305 -5401 14462 56440 82 -1804 73132 37072 47797
1 1 0 2 0 1|6535|51639 35761 16581 -11323 11293 47903 9287 -5282 14964 60422 -892 -1987 73374 37134 46990
1 1 0 2 1 0|6247|49758 36759 17748 -10679 10907 50531 8617 -7746 15849 49015 610 -1965 73457 37274 47130
1 1 0 2 1 1|5816|48301 36189 17569 -10718 11522 48370 12338 -7073 15166 53197 83 -2868 73004 37388 47594
1 1 0 3 0 0|7028|53314 35551 17481 -11503 11211 51931 3374 -6317 14793 59366 -327 -567 73092 37193 47793
1 1 0 3 0 1|6682|50872 35356 17391 -11115 11450 48525 6984 -6256 15304 64369 -938 -931 73408 37203 47044
1 1 0 3 1 0|6328|49054 36032 18751 -10478 11203 50920 8256 -8386 15953 49496 54 -873 73446 37288 47263
1 1 0 3 1 1|5938|47753 35808 17793 -10604 11866 49356 10471 -7937 15513 56627 148 -2268 73238 37266 47665
1 1 0 4 0 0|7121|51366 33677 21398 -10772 10884 50240 3749 -7219 14571 62287 -1175 1381 72226 37739 48248
1 1 0 4 0 1|6831|48727 33691 20183 -10467 11218 47819 8377 -7057 15204 63408 -1236 113 73258 37263 47490
1 1 0 4 1 0|6406|48381 34062 21926 -10273 11188 49221 9360 -8743 15585 50618 -819 782 72794 37512 48016
1 1 0 4 1 1|6063|46512 33691 21032 -10151 11924 49543 8488 -8796 15172 60798 -645 116 73004 37412 47965
1 1 0 5 0 0|7063|47663 30684 25433 -9968 9591 44696 10793 -6984 13779 59999 -1230 1757 71315 38184 48767
1 1 0 5 0 1|6858|45799 30780 24178 -9726 10167 45092 11288 -7355 14193 63087 -1376 1276 72014 37867 48421
1 1 0 5 1 0|6370|45304 30118 26493 -9539 10055 44584 12971 -8469 13664 56865 -1004 2189 71521 38118 48827
1 1 0 5 1 1|6144|43385 30451 24537 -9378 10657 45234 11925 -8843 14135 64060 -582 1012 72152 37811 48559
1 1 0 6 0 0|6841|38935 22811 23645 -9661 6606 36205 7250 -6532 10667 77188 -146 1588 69064 39555 48719
1 1 0 6 0 1|6724|39084 24045 24977 -9393 7367 37861 8611 -6819 11275 71140 -1402 2340 69330 39435 48707
1 1 0 6 1 0|6179|36992 22830 26165 -8883 6446 36295 12535 -7282 10296 76040 1336 627 69534 39410 48530
1 1 0 6 1 1|6047|36943 23670 26522 -8832 7618 37302 11293 -7970 11152 75265 -88 1925 69964 39178 48587
1 1 0 7 0 0|6049|31306 16766 17784 -9445 4606 29127 3220 -6656 9162 75055 -140 -442 66757 40537 49479
1 1 0 7 0 1|6004|31034 17154 19214 -9313 4994 29553 3550 -6972 9224 73685 -963 281 67064 40403 49335
1 1 0 7 1 0|5554|28168 15520 15412 -9245 3856 27330 5095 -6781 8038 48557 -1237 -2059 66201 40737 49432
1 1 0 7 1 1|5490|28237 16147 17244 -9190 4499 28404 4483 -7424 8286 51170 -2332 -779 66773 40478 49174
1 1 1 0 0 0|10219|64902 32514 20969 -10539 1911 56973 -925 5670 10084 52950 -4696 -1534 60032 39294 54584
1 1 1 0 0 1|9434|61287 33249 22068 -10547 2044 56240 -1158 5674 11233 59523 -5848 -411 60957 39169 52767
1 1 1 0 1 0|10698|62924 33368 19267 -11117 3699 55482 2793 1127 11067 49160 -126 -1546 65330 38870 52987
1 1 1 0 1 1|9865|60016 34988 18310 -11229 3812 52838 3373 -255 11668 58822 1026 -964 65468 39303 52496
1 1 1 1 0 0|10484|64828 32472 21150 -10464 2103 57180 -1320 5445 10035 53026 -5028 -1288 60060 39303 54642
1 1 1 1 0 1|9691|61297 33199 22236 -10388 2219 57251 -2779 5040 10762 61354 -5640 279 60807 39360 53328
1 1 1 1 1 0|10970|62862 33127 19892 -10809 3769 56453 1363 1011 10867 50459 -818 -1154 65123 39007 53007
1 1 1 1 1 1|10072|60076 34667 18967 -11008 3963 54230 1258 -423 11625 60722 492 -700 65433 39318 52563
1 1 1 2 0 0|10867|64464 32400 21138 -10560 2593 57829 -1799 4827 9877 53961 -4974 -910 60557 39268 54727
1 1 1 2 0 1|10070|61446 32948 22186 -10221 2618 59555 -5596 4191 9533 65554 -4966 1297 60708 39540 54458
1 1 1 2 1 0|11381|62815 32874 20319 -10500 3909 57715 -206 974 10522 52412 -1506 -871 65022 39063 53041
1 1 1 2 1 1|10416|60136 34209 19998 -10627 4133 56203 -1675 -634 11440 63093 -297 -189 65373 39358 52615
1 1 1 3 0 0|11394|63870 32426 21030 -10743 3214 58339 -2184 4043 9909 55070 -4905 -490 61399 39186 54533
1 1 1 3 0 1|10598|61446 32475 22249 -10009 3133 63161 -9199 3487 7630 70898 -4311 2665 60774 39637 55725
1 1 1 3 1 0|11838|61464 32609 21292 -10192 4735 59508 -1852 1047 9390 55823 -3351 222 64769 38955 53814
1 1 1 3 1 1|10980|60292 33419 21459 -9868 4431 58962 -5259 -711 10604 66371 -1395 286 64980 39436 53053
1 1 1 4 0 0|12178|63179 32599 20748 -11049 3958 58606 -2883 3079 10169 56962 -4717 253 62831 39008 53910
1 1 1 4 0 1|11372|60908 32624 21809 -10316 3841 63671 -10115 2327 7951 73189 -3832 3098 62103 39523 55167
1 1 1 4 1 0|11784|57581 30659 23031 -11260 6818 58266 439 448 8730 63287 -3057 2393 66848 37965 54447
1 1 1 4 1 1|11205|56534 30976 24215 -9731 6054 58518 -4010 -775 8980 70945 -3156 2829 65405 39036 54288
1 1 1 5 0 0|12637|58290 31671 22106 -11434 5827 55896 381 1234 10306 64336 -3876 2188 65365 38574 53822
1 1 1 5 0 1|12217|57439 32535 22047 -10679 5739 60230 -5870 265 9748 72003 -4146 3043 64795 38982 53954
1 1 1 5 1 0|11165|53882 28188 26330 -10957 5816 48813 4983 -421 9838 65986 -2832 3686 64993 39251 54214
1 1 1 5 1 1|10794|51921 28010 25257 -10597 6450 54609 -158 -901 8439 74836 -2631 3984 66033 38728 54596
1 1 1 6 0 0|11481|51673 25970 24567 -10312 4122 39792 7946 46 10746 59584 -3041 -406 62299 40241 53840
1 1 1 6 0 1|11279|49905 25652 25761 -10181 4639 42420 2993 -578 10109 78492 -1613 3020 63296 40212 54242
1 1 1 6 1 0|10198|48190 24883 27594 -9528 3051 39821 13930 759 8976 68602 267 259 62840 40577 53812
1 1 1 6 1 1|9983|46553 23958 27398 -10093 4337 40138 5652 -2217 9500 77271 -827 3189 63662 40367 53937
1 1 1 7 0 0|9857|41727 21194 22990 -8774 1034 35667 20758 2905 9164 75955 3778 -5502 61791 41254 52690
1 1 1 7 0 1|9618|40741 19300 23008 -8933 1493 32560 13896 1389 9111 83580 4390 -4371 61981 41245 53059
1 1 1 7 1 0|8960|38617 19379 23482 -8916 352 32177 17772 1432 7255 68458 2389 -4203 61172 41637 52719
1 1 1 7 1 1|8749|37556 17658 24076 -8890 1095 30375 9797 -950 7181 86451 4361 -2395 61747 41670 53184
'''

# ---------------------------------------------------------------------------------------------------------------
# Self-tests (exact): the model, the identity for V', and the affine form used by the box test
# ---------------------------------------------------------------------------------------------------------------
def field(x, p):
    S, I, R, X, Z = x
    return [p['Lh'] - p['bv']*Z*S - p['mu']*S + p['r2']*R, p['bv']*Z*S - p['a']*I, p['r1']*I - p['b']*R,
            p['Lv'] - p['bh']*X*I - p['muv']*X, p['bh']*X*I - p['muv']*Z]

def endemic(p):
    a, b = p['a'], p['b']
    I = b*(p['bh']*p['bv']*p['Lh']*p['Lv'] - p['mu']*p['muv']**2*a)/(p['bh']*(p['bv']*p['Lv']*(a*b - p['r1']*p['r2']) + p['mu']*a*p['muv']*b))
    R = p['r1']*I/b; X = p['Lv']/(p['bh']*I + p['muv']); Z = p['bh']*X*I/p['muv']; S = a*p['muv']*(p['bh']*I + p['muv'])/(p['bv']*p['bh']*p['Lv'])
    return [S, I, R, X, Z]

def direct_matrices(p, xs):
    """A0, A_Z, A_I, C1, C2, kappa of the note, for arbitrary (not rescaled) parameters"""
    Ss, Is, Rs, Xs, Zs = xs; kap = p['bv']*Ss/p['muv']; o = Fr(0)
    A0 = [[-p['mu'], o, p['r2'], o, -p['bv']*Ss], [o, -p['a'], o, o, p['bv']*Ss], [o, p['r1'], -p['b'], o, o],
          [o, -p['bh']*Xs, o, -p['muv'], o], [o, p['bh']*Xs, o, o, -p['muv']]]
    AZ = [[-p['bv'], o, o, o, o], [p['bv'], o, o, o, o], [o]*5, [o]*5, [o]*5]
    AI = [[o]*5, [o]*5, [o]*5, [o, o, o, -p['bh'], o], [o, o, o, p['bh'], o]]
    C1 = madd((p['bv']/kap, symunit(I_, S_)), (p['bv'], symunit(Z_, S_)))
    C2 = madd((kap*p['bh'], symunit(I_, X_)), (kap*kap*p['bh'], symunit(Z_, X_)))
    return A0, AZ, AI, C1, C2, kap

def N_direct(Q, c, mats, Z, I, th):
    A0, AZ, AI, C1, C2, _ = mats
    return madd((1, sym_QM(Q, madd((1, A0), (Z, AZ), (I, AI)))), (c*th, C1), (c*(1 - th), C2))

def self_test(n=150, seed=1):
    import random
    rnd = random.Random(seed)
    def rq(lo, hi, dmax): return Fr(rnd.randint(lo, hi), rnd.randint(1, dmax))
    for trial in range(n):
        # (1) identity V' = u^T N(Z, I, theta) u at a random state of the positive orthant, arbitrary parameters, Q, c
        while True:
            Lh, mu, bv, bh, r1, r2, delta, Lv, muv = [rq(1, 400, 60) for _ in range(9)]
            p = dict(Lh=Lh, mu=mu, bv=bv, bh=bh, r1=r1, r2=r2, delta=delta, Lv=Lv, muv=muv, a=mu+delta+r1, b=r2+mu)
            if bh*bv*Lh*Lv > mu*muv**2*p['a']: break
        xs = endemic(p)
        assert all(t > 0 for t in xs) and all(t == 0 for t in field(xs, p))
        mats = direct_matrices(p, xs); kap = mats[5]
        assert kap*p['bh']*xs[3] == p['a']                           # kappa beta_h X* = a
        Q = [[Fr(0)]*5 for _ in range(5)]
        for j in range(5):
            for k in range(j, 5): Q[j][k] = Q[k][j] = rq(-50, 50, 9)
        c = rq(1, 50, 9)
        x = [rq(1, 500, 40) for _ in range(5)]; f = field(x, p); u = [x[j] - xs[j] for j in range(5)]
        W = x[1] + kap*x[4]; Ws = xs[1] + kap*xs[4]; th = kap*x[4]/W
        assert f[1] + kap*f[4] == p['bv']*x[4]*u[0] + kap*p['bh']*x[1]*u[3]        # W' = bv Z s + kappa bh I x
        lhs = sum(u[j]*Q[j][k]*f[k] for j in range(5) for k in range(5)) + c*(1 - Ws/W)*(f[1] + kap*f[4])
        Nm = N_direct(Q, c, mats, x[4], x[1], th)
        assert lhs == sum(u[j]*Nm[j][k]*u[k] for j in range(5) for k in range(5))
        # (2) rescaled parameters: the affine form of the box test equals the direct matrix at the 8 vertex types
        while True:
            pv = dict(bv=rq(1, 300, 30), bh=rq(1, 300, 30), muv=rq(1, 300, 30), delta=rq(1, 300, 30), r1=rq(1, 300, 30), r2=rq(1, 300, 30))
            a = 1 + pv['delta'] + pv['r1']
            if pv['bv']*pv['bh'] > pv['muv']*a: break
        p = dict(Lh=Fr(1), mu=Fr(1), bv=pv['bv'], bh=pv['bh'], r1=pv['r1'], r2=pv['r2'], delta=pv['delta'], Lv=pv['muv'], muv=pv['muv'], a=a, b=1 + pv['r2'])
        xs = endemic(p); mats = direct_matrices(p, xs); kap = mats[5]
        args = [pv[nm] for nm in NAMES]
        y = y_of(*args); T2 = T2_of(*args)
        assert y == pv['bh']*xs[1] and T2 == pv['bh']*xs[3]
        vals = dict(pv, T1=pv['bv']*xs[0], T2=T2, G1=pv['bv']/kap, H1=kap*pv['bh'], H2=kap*kap*pv['bh'])
        assert vals['T1'] == a*pv['muv']/T2 and vals['G1'] == pv['bv']*T2/a and vals['H1'] == a*pv['bh']/T2 and vals['H2'] == vals['H1']**2/pv['bh']
        for E, F, th in product((0, 1), repeat=3):
            const, co = affine_pieces(Q, c, E, F, th)
            Naff = madd((1, const), *[(vals[v], co[v]) for v in co])
            assert Naff == N_direct(Q, c, mats, Fr(E), Fr(F), Fr(th))
        # (3) the enclosures of the derived quantities contain the true values (random box around pv, random point in it)
        box = {nm: (pv[nm]*(1 - Fr(rnd.randint(0, 30), 100)), pv[nm]*(1 + Fr(rnd.randint(0, 30), 100))) for nm in NAMES}
        rng = derived_ranges(box)
        if rng is not None:
            for _ in range(5):
                q = {nm: box[nm][0] + (box[nm][1] - box[nm][0])*Fr(rnd.randint(0, 16), 16) for nm in NAMES}
                args = [q[nm] for nm in NAMES]; aq = 1 + q['delta'] + q['r1']; T2q = T2_of(*args)
                tv = dict(T2=T2q, T1=aq*q['muv']/T2q, G1=q['bv']*T2q/aq, H1=aq*q['bh']/T2q, H2=aq*aq*q['bh']/(T2q*T2q))
                assert all(rng[k][0] <= tv[k] <= rng[k][1] for k in tv)
    return n

# ---------------------------------------------------------------------------------------------------------------
# The certified region: cut points per parameter, and one certificate per cell
# ---------------------------------------------------------------------------------------------------------------
QDEN = 100000

def parse_cells():
    cuts = {}; cells = []
    for line in DATA.strip().splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith('cuts'):
            _, nm, rest = line.split(None, 2); cuts[nm] = [Fr(t) for t in rest.split()]
            continue
        idx, cs, qs = line.split('|')
        idx = [int(t) for t in idx.split()]; qv = [int(t) for t in qs.split()]
        assert len(idx) == 6 and len(qv) == 15
        box = {nm: (cuts[nm][i], cuts[nm][i+1]) for nm, i in zip(NAMES, idx)}
        Q = [[Fr(0)]*5 for _ in range(5)]; t = 0
        for j in range(5):
            for k in range(j, 5):
                Q[j][k] = Q[k][j] = Fr(qv[t], QDEN); t += 1
        cells.append((tuple(idx), box, Q, Fr(int(cs), QDEN)))
    return cuts, cells

def do_cell(cell):
    idx, box, Q, c = cell
    st = {}
    ok = certificate_ok(Q, c) and verify_box(Q, c, box, stats=st)
    return idx, ok, st.get('pieces', 0)

def main():
    import sys, time
    jobs = 1
    for arg in sys.argv[1:]:
        if arg.startswith('--jobs='): jobs = int(arg.split('=')[1])
    t0 = time.time()
    print("self-test: identities exact at %d random rational samples" % self_test(), flush=True)
    cuts, cells = parse_cells()
    # the cells listed are exactly the cells of the product grid, each once
    want = set(product(*[range(len(cuts[nm]) - 1) for nm in NAMES]))
    assert len(cells) == len(want) and {c[0] for c in cells} == want
    if jobs > 1:
        import multiprocessing
        with multiprocessing.Pool(jobs) as pool: res = pool.map(do_cell, cells, chunksize=1)
    else:
        res = []
        for n, cell in enumerate(cells):
            res.append(do_cell(cell))
            if (n + 1) % 16 == 0: print("  %d of %d cells, %.0f s" % (n + 1, len(cells), time.time() - t0), flush=True)
    bad = [r[0] for r in res if not r[1]]
    print("cells: %d, verified: %d, pieces: %d, time %.0f s" % (len(res), len(res) - len(bad), sum(r[2] for r in res), time.time() - t0))
    if bad:
        print("FAILED cells:", bad); sys.exit(1)
    print("region: " + ", ".join("%s in [%s, %s]" % (nm, cuts[nm][0], cuts[nm][-1]) for nm in NAMES))
    print("RESULT: for every parameter vector in the region the matrix inequalities of the theorem hold with the listed certificates")

if __name__ == '__main__':
    main()
```
