# Analytic strengthening: (n+1)·γ_n converges to 1/2

A supplementary note for maintainer review on the problem
`luria-delbruck-dsd-threshold` (the Luria–Delbrück threshold problem of Pakes,
*Axioms* **11**(11) (2022) 584). It builds on the statement PR #4 and the proof
PR #6 of the main statement, and records the analytic strengthening raised in
review of #6: that the canonical thresholds satisfy (n+1)·γ_n → 1/2,
equivalently n·γ_{n−1} → 1/2. This pull request adds the note only — no proof
file, no statement file, no change to existing evidence — and claims no formal
settlement of the problem; the pending proof of the main statement (#6) remains
the contribution of record. It is complementary to the open note #692, which
treats high differences of the thresholds and reciprocal-power mixture
enclosures: that is a different object, and nothing here duplicates it.

## Setup

For real g and x > 0 write

    psi_g(x) = x * (x^(-g) - (x+1)^(-g)).

The canonical thresholds γ_i are the values in (0,1) satisfying

    psi_{γ_i}(i+1) = psi_{γ_i}(i+2).                                (*)

Existence and uniqueness of such γ_i is board subgoal #1 and is not claimed
here. The formalized theorem takes an arbitrary sequence γ : ℕ → (0,1)
satisfying (*) and proves

    theorem tendsto_succ_mul_gamma
      (γ : ℕ → ℝ) (hγ : ∀ i, γ i ∈ Set.Ioo (0:ℝ) 1)
      (hroot : ∀ i, psi (γ i) ((i:ℝ)+1) = psi (γ i) ((i:ℝ)+2)) :
      Tendsto (fun n : ℕ => ((n:ℝ)+1) * γ n) atTop (𝓝 (1/2)).

Reindexing shows this is the same as n·γ_{n−1} → 1/2. Once subgoal #1 is
settled, the actual Pakes sequence satisfies the hypotheses, and the limit
applies to it.

## Outline of the proof (as formalized)

Write I and J for the auxiliary integrals

    I(g,x) = ∫ u in 0..1, (1 + u/x)^(-(g+1)),
    J(g,x) = ∫ u in 0..1, u * (1 + u/x)^(-(g+2)),

both with closed forms (verified in the file):

    I(g,x) = (x/g) * (1 - r^g),
    J(g,x) = x^2 * ((1 - r^g)/g - (1 - r^(g+1))/(g+1)),     r = x/(x+1).

1. **Rolle.** psi_g is differentiable on (i+1, i+2) and takes equal values at
   the endpoints by (*), so there is a stationary point x_i ∈ (i+1, i+2):

       (1-γ_i) * x_i^(-γ_i) - (x_i+1)^(-γ_i) + γ_i * x_i * (x_i+1)^(-γ_i-1) = 0.

2. **Bridge identity.** For g ≠ 0, g ≠ -1, x > 0 the stationarity condition is
   equivalent to

       g * x * I(g,x) = (g+1) * J(g,x),

   applied at (γ_i, x_i) this gives γ_i * x_i * I(γ_i,x_i) = (γ_i+1) *
   J(γ_i,x_i). Positivity I(γ_i,x_i) > 0 follows from the closed form of I.

3. **Pointwise identity.** Cancelling the nonzero factor x_i * I(γ_i,x_i) in
   the bridge identity:

       (i+1) * γ_i = (γ_i + 1) * (J(γ_i,x_i) / I(γ_i,x_i)) * ((i+1) / x_i).

4. **Uniform bounds.** J(γ_i,x_i) ≤ 1/2: the integrand is at most u on [0,1],
   and ∫ u du = 1/2 on [0,1]. I(γ_i,x_i) ≥ 1/4: since x_i ≥ 1, the integrand
   is at least 2^(-(γ_i+1)) ≥ 2^(-2) = 1/4 because γ_i < 1. These give the
   squeeze

       (i+1) * γ_i  ≤  γ_i * x_i  ≤  4 * (γ_i * x_i * I)  =  4 * (γ_i+1) * J  ≤  2 * (γ_i+1)  ≤  4,

   hence 0 < γ_i ≤ 4/(i+1): the middle equality is the bridge identity, the
   third inequality uses J ≤ 1/2 together with γ_i < 1, and the last uses
   γ_i < 1.

5. **γ_i → 0** follows from the squeeze of step 4.
6. **x_i ~ i+1**: from i+1 < x_i < i+2, (i+1)/x_i → 1 and 1/x_i → 0.
7. **I(γ_i,x_i) → 1**: the integrand is squeezed between the constant
   (1+1/x_i)^(-(γ_i+1)) → 1 and 1.
8. **J(γ_i,x_i) → 1/2**: the integrand is squeezed between
   u·(1+1/x_i)^(-(γ_i+2)), whose integral over [0,1] is exactly
   (1/2)·(1+1/x_i)^(-(γ_i+2)) → 1/2, and u, whose integral is 1/2.
9. **Assembly.** In the pointwise identity of step 3, (γ_i+1) → 1, J/I → 1/2
   and (i+1)/x_i → 1, so (i+1)·γ_i → 1·(1/2)·1 = 1/2.

## Exact stationary relation

From

    psi'_g(x) = (1-g) * x^(-g) - (x+1)^(-g) + g * x * (x+1)^(-g-1)

multiplying by x^g * (x+1)^(g+1) gives

    (1-g) * (x+1)^(g+1) + g * x^(g+1) = x^g * (x+1),

and dividing by (1-g) * x^g (legitimate since γ_i ∈ (0,1), so g ≠ 1) gives the
exact relation

    (x+1) * (1 + 1/x)^g = x + 1/(1-g).                                 (**)

valid at every stationary point of psi_g. Numerically, in double precision:
for γ_0 = 0.283775526169968 the stationary point in (1,2) is
x_0 = 1.406242873002, and (**) holds to within 1e-15; similarly for i = 1, 2,
3 with x_i = 2.441043138272, 3.456709726915, 4.465731210249. The Lean proof
does not use (**): it uses the integral form of the bridge identity. But (**)
is the cleanest exact handle on the stationary points and may be useful for
follow-up work on subgoal #1.

## Asymptotics (numerical evidence)

The γ_i were computed by bisection on (*), evaluating psi in a
cancellation-free form via expm1 and log1p. The computed γ_0 agrees with the
value 0.2837755261699678 recorded in the problem statement to 15 digits, and
the computed γ_1, …, γ_5 agree with the approximations recorded there
(0.179404, 0.131621, 0.104042, 0.086053, 0.073382).

| i | γ_i | (i+1)·γ_i |
|---|-----|-----------|
| 0 | 0.283775526169968 | 0.283775526170 |
| 1 | 0.179404207956246 | 0.358808415912 |
| 2 | 0.131620697665666 | 0.394862092997 |
| 3 | 0.104042084022013 | 0.416168336088 |
| 4 | 0.086053298731834 | 0.430266493659 |
| 5 | 0.073382294938048 | 0.440293769628 |
| 6 | 0.063970604749183 | 0.447794233244 |
| 7 | 0.056702197314831 | 0.453617578519 |
| 8 | 0.050918940286694 | 0.458270462580 |
| 9 | 0.046207392082950 | 0.462073920830 |
| 10 | 0.042294664924616 | 0.465241314171 |
| 11 | 0.038993334385679 | 0.467920012628 |
| 12 | 0.036170391844660 | 0.470215093981 |
| 13 | 0.033728822015798 | 0.472203508221 |
| 14 | 0.031596193586933 | 0.473942903804 |
| 15 | 0.029717332820990 | 0.475477325136 |

The products increase monotonically toward 1/2; at n = 256,
256·γ_255 = 0.498378725167431.

A least-squares fit of 1/2 - n·γ_{n-1} = c₁/n + c₂/n² + c₃/n³ + c₄/n⁴ over
n = 64..256 gives

    c₁ = 0.4166666670,  c₂ = -0.4166655745,  c₃ = 0.4802,  c₄ = -0.5918

with maximum residual 2.3e-11: c₁ agrees with 5/12 = 0.4166666667 to within
3e-10 and c₂ agrees with -5/12 to within 1.1e-6. Refitting over n = 16..64,
32..128 and 32..256 gives the same two leading coefficients to within 1.2e-6
(c₁) and 1.5e-4 (c₂); c₃ and c₄ drift with the window (0.474–0.480 and -0.50
to -0.59) and are not claimed. Richardson extrapolation of
d_n = n·(1/2 - n·γ_{n-1}) over the triples (32, 64, 128) and (64, 128, 256)
gives 0.4166645 and 0.4166664, consistent with 5/12; the individual values
d_64 = 0.4103, d_128 = 0.4134, d_256 = 0.4150 rise toward it. Adding a
ln(n)/n² basis term changes nothing (fitted coefficient -3.8e-4), so no
logarithmic term is needed. Numerically, then,

    n * γ_{n-1} = 1/2 - 5/(12n) + 5/(12n^2) + O(n^-3),
    γ_{n-1}     = 1/(2n) - 5/(12n^2) + 5/(12n^3) + O(n^-4),

with only the first two coefficients confirmed. These are evidence, not proof;
the proved statement remains the limit above.

## Lean verification

The complete proof is embedded below. It was compiled with the standalone Lean
4.33.1 elaborator against Mathlib v4.33.1 (commit 0df444a3), with
`set_option autoImplicit false` in the file. The file is self-contained: it
defines psi, I and J in its own namespace and imports nothing but `Mathlib`. It
contains no `sorry`, no `native_decide`, no `#eval`, no axiom declarations and
no metaprogramming. The axiom audit is part of the file:

    #print axioms tendsto_succ_mul_gamma
    -- 'LuriaLimit.tendsto_succ_mul_gamma' depends on axioms:
    --   [propext, Classical.choice, Quot.sound]

The theorem assumes only γ : ℕ → ℝ, γ i ∈ (0,1) for all i, and psi_γ(i+1) =
psi_γ(i+2) for all i; nothing else. Because this pull request adds a note only,
CI does not compile the embedded block; the compile status is reported here, as
in #692.

```lean
import Mathlib
set_option autoImplicit false

noncomputable section

open Filter Set Real MeasureTheory intervalIntegral Topology

namespace LuriaLimit

/-
The Luria-Debrueck threshold problem (Pakes, Axioms 11(11) (2022) 584).

For `g > 0` let
  psi g x = x * (x^(-g) - (x+1)^(-g)),
and for each `i` let `gamma_i` be the unique positive solution of
  psi (gamma_i) (i+1) = psi (gamma_i) (i+2)   (uniqueness: PR #6).

This file proves the analytic strengthening raised in review of PR #6:
  lim_{n -> infinity} (n+1) * gamma_n = 1/2.
-/

/-- The gap function of the Luria-Debrueck threshold problem. -/
def psi (g x : ℝ) : ℝ := x * (x ^ (-g) - (x + 1) ^ (-g))

/-- `I g x = ∫ u in 0..1, (1 + u/x)^(-(g+1))`. -/
def I (g x : ℝ) : ℝ := ∫ u in (0:ℝ)..1, (1 + u / x) ^ (-(g + 1))

/-- `J g x = ∫ u in 0..1, u * (1 + u/x)^(-(g+2))`. -/
def J (g x : ℝ) : ℝ := ∫ u in (0:ℝ)..1, u * (1 + u / x) ^ (-(g + 2))

variable (g x : ℝ)

/-- Integrability of `u ↦ (x+u)^p` on `[0,1]`. -/
lemma integrable_xpu (hx : 0 < x) (p : ℝ) :
    IntervalIntegrable (fun u => (x + u) ^ p) volume (0:ℝ) 1 := by
  refine ContinuousOn.intervalIntegrable_of_Icc zero_le_one ?_
  refine (continuousOn_const.add continuousOn_id).rpow_const ?_
  intro u hu
  have hu0 : (0:ℝ) ≤ u := hu.1
  have hpos : (0:ℝ) < x + u := by linarith
  exact Or.inl (ne_of_gt hpos)

lemma integrable_I (hx : 0 < x) :
    IntervalIntegrable (fun u => (1 + u / x) ^ (-(g + 1))) volume (0:ℝ) 1 := by
  refine ContinuousOn.intervalIntegrable_of_Icc zero_le_one ?_
  refine (continuousOn_const.add (continuousOn_id.div_const x)).rpow_const ?_
  intro u hu
  have hu0 : (0:ℝ) ≤ u := hu.1
  have hux : (0:ℝ) ≤ u / x := div_nonneg hu0 (le_of_lt hx)
  have hpos : (0:ℝ) < 1 + u / x := by linarith
  exact Or.inl (ne_of_gt hpos)

lemma integrable_J (hx : 0 < x) :
    IntervalIntegrable (fun u => u * (1 + u / x) ^ (-(g + 2))) volume (0:ℝ) 1 := by
  refine ContinuousOn.intervalIntegrable_of_Icc zero_le_one ?_
  refine continuousOn_id.mul ((continuousOn_const.add (continuousOn_id.div_const x)).rpow_const ?_)
  intro u hu
  have hu0 : (0:ℝ) ≤ u := hu.1
  have hux : (0:ℝ) ≤ u / x := div_nonneg hu0 (le_of_lt hx)
  have hpos : (0:ℝ) < 1 + u / x := by linarith
  exact Or.inl (ne_of_gt hpos)

/-- Closed form of `I`:  `I g x = (x/g) * (1 - (x/(x+1))^g)`. -/
lemma I_closed (hg : g ≠ 0) (hx : 0 < x) :
    I g x = x / g * (1 - (x / (x + 1)) ^ g) := by
  have hkey : (∫ u in (0:ℝ)..1, (1 + u / x) ^ (-(g + 1)))
      = -(x / g) * (1 + (1:ℝ) / x) ^ (-g) - -(x / g) * (1 + (0:ℝ) / x) ^ (-g) := by
    refine integral_eq_sub_of_hasDerivAt (f := fun u => -(x/g) * (1 + u/x) ^ (-g)) ?hderiv ?hint
    · intro u hu
      have hu0 : (0:ℝ) ≤ u := by
        rw [Set.uIcc_of_le zero_le_one] at hu; exact hu.1
      have hb : (0:ℝ) < 1 + u / x := by
        have hux : (0:ℝ) ≤ u / x := div_nonneg hu0 (le_of_lt hx)
        linarith
      have h1 : HasDerivAt (fun u => 1 + u / x) (1 / x) u := by
        have key := (hasDerivAt_const (x := u) (c := (1:ℝ))).add ((hasDerivAt_id u).div_const x)
        have key' : HasDerivAt (fun u => (1:ℝ) + u/x) (0 + 1/x) u := key
        rw [zero_add] at key'
        exact key'
      have hcomp : HasDerivAt ((fun y : ℝ => y ^ (-g)) ∘ fun u => 1 + u / x)
          ((-g) * (1 + u/x) ^ (-g-1) * (1/x)) u :=
        HasDerivAt.comp u (hasDerivAt_rpow_const (Or.inl (ne_of_gt hb))) h1
      have h4 : -(x / g) * ((-g) * (1 + u / x) ^ (-g - 1) * (1 / x))
          = (1 + u / x) ^ (-(g + 1)) := by
        rw [show (-(g + 1) : ℝ) = -g - 1 by ring]
        have hx0 : x ≠ 0 := ne_of_gt hx
        field_simp [hg, hx0]
      have h3 := HasDerivAt.const_mul (-(x/g)) hcomp
      rw [h4] at h3
      exact h3
    · exact integrable_I g x hx
  rw [show I g x = ∫ u in (0:ℝ)..1, (1 + u/x) ^ (-(g+1)) from rfl, hkey]
  have h1 : (1:ℝ) + (0:ℝ)/x = 1 := by simp
  have h3 : (1:ℝ) + 1/x = (x+1)/x := by field_simp
  have h4 : ((x+1)/x : ℝ) ^ (-g) = (x/(x+1)) ^ g := by
    rw [show ((x+1)/x : ℝ) = (x/(x+1))⁻¹ by field_simp,
      inv_rpow (by positivity : (0:ℝ) ≤ x/(x+1)),
      rpow_neg (by positivity : (0:ℝ) ≤ x/(x+1)), inv_inv]
  rw [h1, h3, h4]
  simp only [one_rpow]
  ring

/-- Closed form of `J`:
`J g x = x^2 * ((1 - r^g)/g - (1 - r^(g+1))/(g+1))` with `r = x/(x+1)`. -/
lemma J_closed (hg : g ≠ 0) (hg1 : g + 1 ≠ 0) (hx : 0 < x) :
    J g x = x ^ 2 * ((1 - (x / (x + 1)) ^ g) / g - (1 - (x / (x + 1)) ^ (g + 1)) / (g + 1)) := by
  -- Step 1: pull out the constant factor x^(g+2).
  have hstep1 : J g x = x ^ (g + 2) * ∫ u in (0:ℝ)..1, u * (x + u) ^ (-(g + 2)) := by
    show (∫ u in (0:ℝ)..1, u * (1 + u / x) ^ (-(g+2)))
        = x ^ (g + 2) * ∫ u in (0:ℝ)..1, u * (x + u) ^ (-(g + 2))
    have hcong : (∫ u in (0:ℝ)..1, u * (1 + u / x) ^ (-(g+2)))
        = ∫ u in (0:ℝ)..1, x ^ (g+2) * (u * (x + u) ^ (-(g+2))) := by
      refine intervalIntegral.integral_congr ?_
      intro u hu
      show u * (1 + u / x) ^ (-(g+2)) = x ^ (g+2) * (u * (x + u) ^ (-(g+2)))
      have hu0 : (0:ℝ) ≤ u := by
        rw [Set.uIcc_of_le zero_le_one] at hu; exact hu.1
      have hxu : (0:ℝ) < x + u := by positivity
      have hbase : (1:ℝ) + u/x = (x+u)/x := by field_simp
      rw [hbase, div_rpow (le_of_lt hxu) (le_of_lt hx), rpow_neg (le_of_lt hx),
        div_eq_mul_inv, inv_inv]
      ring
    rw [hcong, intervalIntegral.integral_const_mul]
  -- Step 2: split u = (x+u) - x and apply the fundamental theorem twice.
  have hFTC1 : ∫ u in (0:ℝ)..1, (x+u) ^ (-(g+1)) = (x^(-g) - (x+1)^(-g)) / g := by
    have hder : ∀ u ∈ Set.uIcc (0:ℝ) 1,
        HasDerivAt (fun u => (-(1/g)) * (x+u)^(-g)) ((x+u) ^ (-(g+1))) u := by
      intro u hu
      have hu0 : (0:ℝ) ≤ u := by
        rw [Set.uIcc_of_le zero_le_one] at hu; exact hu.1
      have hxu : (0:ℝ) < x + u := by positivity
      have hxu' : HasDerivAt (fun u => x + u) 1 u := by
        have key := (hasDerivAt_const (x := u) (c := x)).add (hasDerivAt_id u)
        have key' : HasDerivAt (fun u => x + u) (0 + 1) u := key
        rw [zero_add] at key'
        exact key'
      have h1 : HasDerivAt ((fun y : ℝ => y ^ (-g)) ∘ fun u => x + u)
          ((-g) * (x+u) ^ (-g-1) * 1) u :=
        HasDerivAt.comp u (hasDerivAt_rpow_const (Or.inl (ne_of_gt hxu))) hxu'
      have h4 : (-(1/g)) * ((-g) * (x+u) ^ (-g-1) * 1) = (x+u) ^ (-(g+1)) := by
        rw [show (-(g+1):ℝ) = -g-1 by ring]
        field_simp [hg]
      have h3 := HasDerivAt.const_mul (-(1/g)) h1
      rw [h4] at h3
      exact h3
    have hft := integral_eq_sub_of_hasDerivAt (f := fun u => (-(1/g)) * (x+u)^(-g)) hder
      (integrable_xpu x hx (-(g+1)))
    rw [hft]
    simp only [add_zero]
    field_simp [hg]; ring
  have hFTC2 : ∫ u in (0:ℝ)..1, (x+u) ^ (-(g+2)) = (x^(-g-1) - (x+1)^(-g-1)) / (g+1) := by
    have hder : ∀ u ∈ Set.uIcc (0:ℝ) 1,
        HasDerivAt (fun u => (-(1/(g+1))) * (x+u)^(-(g+1))) ((x+u) ^ (-(g+2))) u := by
      intro u hu
      have hu0 : (0:ℝ) ≤ u := by
        rw [Set.uIcc_of_le zero_le_one] at hu; exact hu.1
      have hxu : (0:ℝ) < x + u := by positivity
      have hxu' : HasDerivAt (fun u => x + u) 1 u := by
        have key := (hasDerivAt_const (x := u) (c := x)).add (hasDerivAt_id u)
        have key' : HasDerivAt (fun u => x + u) (0 + 1) u := key
        rw [zero_add] at key'
        exact key'
      have h1 : HasDerivAt ((fun y : ℝ => y ^ (-(g+1))) ∘ fun u => x + u)
          ((-(g+1)) * (x+u) ^ (-(g+1)-1) * 1) u :=
        HasDerivAt.comp u (hasDerivAt_rpow_const (Or.inl (ne_of_gt hxu))) hxu'
      have h4 : (-(1/(g+1))) * ((-(g+1)) * (x+u) ^ (-(g+1)-1) * 1) = (x+u) ^ (-(g+2)) := by
        rw [show (-(g+2):ℝ) = -(g+1)-1 by ring]
        field_simp [hg1]
      have h3 := HasDerivAt.const_mul (-(1/(g+1))) h1
      rw [h4] at h3
      exact h3
    have hft := integral_eq_sub_of_hasDerivAt
      (f := fun u => (-(1/(g+1))) * (x+u)^(-(g+1))) hder (integrable_xpu x hx (-(g+2)))
    rw [hft]
    simp only [add_zero]
    rw [show (-(g+1):ℝ) = -g-1 by ring]
    field_simp [hg1]; ring
  have hsplit : (∫ u in (0:ℝ)..1, u * (x+u) ^ (-(g+2)))
      = (∫ u in (0:ℝ)..1, (x+u) ^ (-(g+1)))
        - ∫ u in (0:ℝ)..1, x * (x+u) ^ (-(g+2)) := by
    have hcong : (∫ u in (0:ℝ)..1, u * (x+u) ^ (-(g+2)))
        = ∫ u in (0:ℝ)..1, ((x+u) ^ (-(g+1)) - x * (x+u) ^ (-(g+2))) := by
      refine intervalIntegral.integral_congr ?_
      intro u hu
      show u * (x+u) ^ (-(g+2)) = (x+u) ^ (-(g+1)) - x * (x+u) ^ (-(g+2))
      have hu0 : (0:ℝ) ≤ u := by
        rw [Set.uIcc_of_le zero_le_one] at hu; exact hu.1
      have hxu : (0:ℝ) < x + u := by positivity
      have h1 : (x+u) ^ (-(g+1)) = (x+u) * (x+u) ^ (-(g+2)) := by
        rw [show (-(g+1):ℝ) = 1 + -(g+2) by ring, rpow_add hxu, rpow_one]
      calc u * (x+u) ^ (-(g+2))
          = ((x+u) - x) * (x+u) ^ (-(g+2)) := by ring
        _ = (x+u) * (x+u) ^ (-(g+2)) - x * (x+u) ^ (-(g+2)) := by ring
        _ = (x+u) ^ (-(g+1)) - x * (x+u) ^ (-(g+2)) := by rw [h1]
    rw [hcong, intervalIntegral.integral_sub
      (integrable_xpu x hx (-(g+1)))
      (IntervalIntegrable.const_mul (integrable_xpu x hx (-(g+2))) x)]
  rw [hstep1, hsplit, intervalIntegral.integral_const_mul, hFTC1, hFTC2]
  -- Step 3: assemble the algebraic identity.
  have hA : x^(g+2) * (x^(-g) - (x+1)^(-g)) = x^2 * (1 - (x/(x+1))^g) := by
    have h1 : x^(g+2) * x^(-g) = x^2 := by
      calc x^(g+2) * x^(-g) = x^(2:ℝ) * x^g * x^(-g) := by
            rw [show (g+2:ℝ) = 2+g by ring, rpow_add hx]
        _ = x^(2:ℝ) * (x^g * x^(-g)) := by ring
        _ = x^(2:ℝ) * x^(g + -g) := by rw [← rpow_add hx]
        _ = x^(2:ℝ) := by
            rw [show (g:ℝ) + -g = 0 by ring, rpow_zero, mul_one]
        _ = x^2 := by rw [rpow_two]
    have h2 : x^(g+2) * (x+1)^(-g) = x^2 * (x/(x+1))^g := by
      calc x^(g+2) * (x+1)^(-g) = x^(2:ℝ) * x^g * (x+1)^(-g) := by
            rw [show (g+2:ℝ) = 2+g by ring, rpow_add hx]
        _ = x^(2:ℝ) * (x^g * ((x+1)^g)⁻¹) := by
            rw [rpow_neg (by positivity : (0:ℝ) ≤ x+1)]
            ring
        _ = x^(2:ℝ) * (x^g / (x+1)^g) := by rw [div_eq_mul_inv]
        _ = x^(2:ℝ) * (x/(x+1))^g := by
            rw [div_rpow (le_of_lt hx) (by positivity : (0:ℝ) ≤ x+1)]
        _ = x^2 * (x/(x+1))^g := by rw [rpow_two]
    calc x^(g+2) * (x^(-g) - (x+1)^(-g))
        = x^(g+2)*x^(-g) - x^(g+2)*(x+1)^(-g) := by ring
      _ = x^2*(1 - (x/(x+1))^g) := by rw [h1, h2]; ring
  have hB : x^(g+2) * (x * (x^(-g-1) - (x+1)^(-g-1))) = x^2 * (1 - (x/(x+1))^(g+1)) := by
    have h1 : x^(g+2) * x * x^(-g-1) = x^2 := by
      calc x^(g+2) * x * x^(-g-1)
          = x^(g+2) * x^(1:ℝ) * x^(-g-1) := by rw [rpow_one]
        _ = x^((g+2:ℝ) + 1) * x^(-g-1) := by rw [← rpow_add hx]
        _ = x^(2:ℝ) * x^(g+1) * x^(-g-1) := by
            rw [show (g+2:ℝ) + 1 = 2 + (g+1) by ring, rpow_add hx]
        _ = x^(2:ℝ) * (x^(g+1) * x^(-g-1)) := by ring
        _ = x^(2:ℝ) * x^((g+1) + (-g-1)) := by rw [← rpow_add hx]
        _ = x^(2:ℝ) := by
            rw [show (g+1:ℝ) + (-g-1) = 0 by ring, rpow_zero, mul_one]
        _ = x^2 := by rw [rpow_two]
    have h2 : x^(g+2) * x * (x+1)^(-g-1) = x^2 * (x/(x+1))^(g+1) := by
      calc x^(g+2) * x * (x+1)^(-g-1)
          = x^(g+2) * x^(1:ℝ) * (x+1)^(-g-1) := by rw [rpow_one]
        _ = x^((g+2:ℝ) + 1) * (x+1)^(-(g+1)) := by
            rw [← rpow_add hx, show (-(g+1):ℝ) = -g-1 by ring]
        _ = x^(2:ℝ) * x^(g+1) * (x+1)^(-(g+1)) := by
            rw [show (g+2:ℝ) + 1 = 2 + (g+1) by ring, rpow_add hx]
        _ = x^(2:ℝ) * (x^(g+1) * ((x+1)^(g+1))⁻¹) := by
            rw [rpow_neg (by positivity : (0:ℝ) ≤ x+1)]
            ring
        _ = x^(2:ℝ) * (x^(g+1) / (x+1)^(g+1)) := by rw [div_eq_mul_inv]
        _ = x^(2:ℝ) * (x/(x+1))^(g+1) := by
            rw [div_rpow (le_of_lt hx) (by positivity : (0:ℝ) ≤ x+1)]
        _ = x^2 * (x/(x+1))^(g+1) := by rw [rpow_two]
    calc x^(g+2) * (x * (x^(-g-1) - (x+1)^(-g-1)))
        = x^(g+2)*x*x^(-g-1) - x^(g+2)*x*(x+1)^(-g-1) := by ring
      _ = x^2*(1 - (x/(x+1))^(g+1)) := by rw [h1, h2]; ring
  have hx3 : x^(g+2) * ((x^(-g)-(x+1)^(-g))/g - x*((x^(-g-1)-(x+1)^(-g-1))/(g+1)))
      = (x^(g+2)*(x^(-g)-(x+1)^(-g)))/g
        - (x^(g+2) * (x*(x^(-g-1)-(x+1)^(-g-1))))/(g+1) := by ring
  rw [hx3, hA, hB]
  ring

/-- The derivative of `psi g` at a positive point. -/
lemma hasDerivAt_psi (hx : 0 < x) :
    HasDerivAt (psi g) ((1-g) * x^(-g) - (x+1)^(-g) + g * x * (x+1)^(-g-1)) x := by
  have hx1 : (0:ℝ) < x + 1 := by linarith
  have h1 : HasDerivAt (fun y : ℝ => y^(-g)) ((-g) * x^(-g-1)) x :=
    hasDerivAt_rpow_const (Or.inl (ne_of_gt hx))
  have hinner : HasDerivAt (fun y : ℝ => y + 1) 1 x := by
    have key := (hasDerivAt_id x).add (hasDerivAt_const (x := x) (c := (1:ℝ)))
    have key' : HasDerivAt (fun y : ℝ => y + 1) (1 + 0) x := key
    rw [add_zero] at key'
    exact key'
  have h2key : HasDerivAt ((fun y : ℝ => y^(-g)) ∘ fun y => y + 1)
      ((-g) * (x+1)^(-g-1) * 1) x :=
    HasDerivAt.comp x (hasDerivAt_rpow_const (Or.inl (ne_of_gt hx1))) hinner
  have h2 : HasDerivAt (fun y : ℝ => (y+1)^(-g)) ((-g) * (x+1)^(-g-1)) x := by
    have key' : HasDerivAt (fun y : ℝ => (y+1)^(-g)) ((-g) * (x+1)^(-g-1) * 1) x := h2key
    rw [mul_one] at key'
    exact key'
  have hsub : HasDerivAt (fun y : ℝ => y^(-g) - (y+1)^(-g))
      ((-g) * x^(-g-1) - (-g) * (x+1)^(-g-1)) x := h1.sub h2
  have hmul : HasDerivAt (fun y : ℝ => y * (y^(-g) - (y+1)^(-g)))
      (1 * (x^(-g) - (x+1)^(-g)) + x * ((-g) * x^(-g-1) - (-g) * (x+1)^(-g-1))) x :=
    (hasDerivAt_id x).mul hsub
  have hxmul : x * x^(-g-1) = x^(-g) := by
    have e : x^((1:ℝ) + (-g-1)) = x^(1:ℝ) * x^(-g-1) := rpow_add hx 1 (-g-1)
    have e2 : (1:ℝ) + (-g-1) = -g := by ring
    rw [e2, rpow_one] at e
    exact e.symm
  have hval : 1 * (x^(-g) - (x+1)^(-g)) + x * ((-g) * x^(-g-1) - (-g) * (x+1)^(-g-1))
      = (1-g) * x^(-g) - (x+1)^(-g) + g * x * (x+1)^(-g-1) := by
    have key2 : 1 * (x^(-g) - (x+1)^(-g)) + x * ((-g) * x^(-g-1) - (-g) * (x+1)^(-g-1))
        = (x^(-g) - (x+1)^(-g)) + (-g) * (x * x^(-g-1)) + g * (x * (x+1)^(-g-1)) := by ring
    rw [key2, hxmul]
    ring
  have key : HasDerivAt (psi g)
      (1 * (x^(-g) - (x+1)^(-g)) + x * ((-g) * x^(-g-1) - (-g) * (x+1)^(-g-1))) x := hmul
  rw [hval] at key
  exact key

/-- Bridge: at a stationary point of `psi g` the two integral functionals satisfy
`g * x * I g x = (g+1) * J g x`. -/
lemma bridge (hg : g ≠ 0) (hg1 : g + 1 ≠ 0) (hx : 0 < x)
    (hpsi : (1-g) * x^(-g) - (x+1)^(-g) + g * x * (x+1)^(-g-1) = 0) :
    g * x * I g x = (g+1) * J g x := by
  have hx1 : (0:ℝ) < x + 1 := by linarith
  have hx1n : (x+1:ℝ) ≠ 0 := ne_of_gt hx1
  have hAn : x^(-g) ≠ 0 := ne_of_gt (rpow_pos_of_pos hx (-g))
  have hBn : (x+1)^(-g) ≠ 0 := ne_of_gt (rpow_pos_of_pos hx1 (-g))
  have hp1 : (x+1)^(-g-1:ℝ) = (x+1)^(-g) / (x+1) := by
    rw [rpow_sub hx1, rpow_one]
  rw [hp1] at hpsi
  have hxg : x^g = (x^(-g))⁻¹ := by rw [← rpow_neg (le_of_lt hx), neg_neg]
  have hxg1 : (x+1)^g = ((x+1)^(-g))⁻¹ := by rw [← rpow_neg (le_of_lt hx1), neg_neg]
  have hr1 : (x/(x+1))^g = (x+1)^(-g) / x^(-g) := by
    rw [div_rpow (le_of_lt hx) (le_of_lt hx1), hxg, hxg1]
    field_simp [hAn, hBn]
  have hr2 : (x/(x+1))^(g+1:ℝ) = (x+1)^(-g) * x / (x^(-g) * (x+1)) := by
    have e1 : x^(g+1:ℝ) = x^g * x := by rw [rpow_add hx, rpow_one]
    have e2 : (x+1)^(g+1:ℝ) = (x+1)^g * (x+1) := by rw [rpow_add hx1, rpow_one]
    rw [div_rpow (le_of_lt hx) (le_of_lt hx1), e1, e2, hxg, hxg1]
    field_simp [hAn, hBn, hx1n]
  rw [I_closed g x hg hx, J_closed g x hg hg1 hx, hr1, hr2]
  have hid : g * x * (x / g * (1 - (x+1)^(-g) / x^(-g)))
      - (g+1) * (x^2 * ((1 - (x+1)^(-g) / x^(-g)) / g
        - (1 - (x+1)^(-g) * x / (x^(-g) * (x+1))) / (g+1)))
      + x^2 / (g * x^(-g)) * ((1-g) * x^(-g) - (x+1)^(-g) + g * x * ((x+1)^(-g) / (x+1))) = 0 := by
    field_simp [hg, hg1, hAn, hBn, hx1n]
    ring
  have h2 : x^2 / (g * x^(-g)) * ((1-g) * x^(-g) - (x+1)^(-g) + g * x * ((x+1)^(-g) / (x+1))) = 0 := by
    rw [hpsi]
    ring
  have h3 : g * x * (x / g * (1 - (x+1)^(-g) / x^(-g)))
      - (g+1) * (x^2 * ((1 - (x+1)^(-g) / x^(-g)) / g
        - (1 - (x+1)^(-g) * x / (x^(-g) * (x+1))) / (g+1))) = 0 := by linarith
  linarith

/-- Analytic strengthening from the review of PR #6: for the Pakes `gamma`
sequence of the Luria-Debrueck threshold problem, `(n+1) * gamma n` tends to
`1/2`; equivalently `lim n * gamma_(n-1) = 1/2`. -/
theorem tendsto_succ_mul_gamma (γ : ℕ → ℝ)
    (hγ : ∀ i, γ i ∈ Set.Ioo (0:ℝ) 1)
    (hroot : ∀ i, psi (γ i) ((i:ℝ)+1) = psi (γ i) ((i:ℝ)+2)) :
    Tendsto (fun n : ℕ => ((n:ℝ)+1) * γ n) atTop (𝓝 (1/2)) := by
  -- Step 1: Rolle gives stationary points `x i` in `(i+1, i+2)` where `psi (γ i)` has zero derivative
  have hrolle : ∀ i : ℕ, ∃ c ∈ Set.Ioo ((i:ℝ)+1) ((i:ℝ)+2),
      (1 - γ i) * c^(-(γ i)) - (c+1)^(-(γ i)) + (γ i) * c * (c+1)^(-(γ i)-1) = 0 := by
    intro i
    have hcont : ContinuousOn (psi (γ i)) (Set.Icc ((i:ℝ)+1) ((i:ℝ)+2)) :=
      fun y hy => (hasDerivAt_psi (γ i) y (by linarith [(by positivity : (0:ℝ) ≤ i), hy.1])).continuousAt.continuousWithinAt
    obtain ⟨c, hc, hc'⟩ := exists_hasDerivAt_eq_zero
      (a := (i:ℝ)+1) (b := (i:ℝ)+2) (by linarith) hcont (hroot i)
      (fun y hy => hasDerivAt_psi (γ i) y (by linarith [(by positivity : (0:ℝ) ≤ i), hy.1]))
    exact ⟨c, hc, hc'⟩
  choose x hx hstat using hrolle
  have hxi : ∀ i : ℕ, (0:ℝ) < x i := fun i => by linarith [(hx i).1, (by positivity : (0:ℝ) ≤ i)]
  have hxgt : ∀ i : ℕ, (i:ℝ)+1 < x i := fun i => (hx i).1
  have hxlt : ∀ i : ℕ, x i < (i:ℝ)+2 := fun i => (hx i).2
  -- Step 2: `I (γ i) (x i)` is positive
  have hIpos : ∀ i : ℕ, (0:ℝ) < I (γ i) (x i) := by
    intro i
    have hg0 : (0:ℝ) < γ i := (hγ i).1
    rw [I_closed (γ i) (x i) (ne_of_gt hg0) (hxi i)]
    have hr : (0:ℝ) < x i / (x i + 1) := div_pos (hxi i) (by linarith [hxi i])
    have hr1 : x i / (x i + 1) < 1 := by
      rw [div_lt_one (by linarith [hxi i] : (0:ℝ) < x i + 1)]
      linarith
    have hrg : (x i / (x i + 1)) ^ (γ i) < 1 :=
      Real.rpow_lt_one (le_of_lt hr) hr1 hg0
    exact mul_pos (div_pos (hxi i) hg0) (by linarith)
  -- Step 3: Bridge identity at the stationary points
  have hbridge : ∀ i : ℕ, γ i * (x i * I (γ i) (x i)) = (γ i + 1) * J (γ i) (x i) := by
    intro i
    have h1 : γ i * (x i) * I (γ i) (x i) = (γ i + 1) * J (γ i) (x i) :=
      bridge (γ i) (x i) (ne_of_gt (hγ i).1) (by linarith [(hγ i).1]) (hxi i) (hstat i)
    rw [← mul_assoc]
    exact h1
  -- Step 4: Pointwise identity `(i+1) * γ i = (γ i + 1) * (J / I) * ((i+1) / x i)`
  have hpid : ∀ i : ℕ, ((i:ℝ)+1) * γ i
      = (γ i + 1) * (J (γ i) (x i) / I (γ i) (x i)) * (((i:ℝ)+1) / x i) := by
    intro i
    have hII : I (γ i) (x i) ≠ 0 := ne_of_gt (hIpos i)
    have hxin : x i ≠ 0 := ne_of_gt (hxi i)
    have h1 : γ i * (x i * I (γ i) (x i)) = (γ i + 1) * J (γ i) (x i) := hbridge i
    have e1 : (γ i + 1) * (J (γ i) (x i) / I (γ i) (x i)) * (((i:ℝ)+1) / x i) * (x i * I (γ i) (x i))
        = (γ i + 1) * J (γ i) (x i) * ((i:ℝ)+1) := by
      field_simp [hII, hxin]
    have e2 : ((i:ℝ)+1) * γ i * (x i * I (γ i) (x i))
        = ((i:ℝ)+1) * ((γ i + 1) * J (γ i) (x i)) := by
      calc ((i:ℝ)+1) * γ i * (x i * I (γ i) (x i))
          = ((i:ℝ)+1) * (γ i * (x i * I (γ i) (x i))) := by ring
        _ = ((i:ℝ)+1) * ((γ i + 1) * J (γ i) (x i)) := by rw [h1]
    have h2 : ((i:ℝ)+1) * γ i * (x i * I (γ i) (x i))
        = (γ i + 1) * (J (γ i) (x i) / I (γ i) (x i)) * (((i:ℝ)+1) / x i) * (x i * I (γ i) (x i)) := by
      rw [e2, e1]
      ring
    exact mul_right_cancel₀ (mul_ne_zero hxin hII) h2
  -- Step 5: Bound `J <= 1/2`
  have hJle : ∀ i : ℕ, J (γ i) (x i) ≤ 1/2 := by
    intro i
    have hmono : (∫ u in (0:ℝ)..1, u * (1 + u / x i) ^ (-(γ i + 2))) ≤ ∫ u in (0:ℝ)..1, (u:ℝ) :=
      intervalIntegral.integral_mono_on (by linarith)
        (integrable_J (γ i) (x i) (hxi i))
        (continuous_id.intervalIntegrable (0:ℝ) 1)
        (fun u hu => by
          have hu0 : (0:ℝ) ≤ u := hu.1
          calc u * (1 + u / x i) ^ (-(γ i + 2)) ≤ u * 1 :=
              mul_le_mul_of_nonneg_left
                (Real.rpow_le_one_of_one_le_of_nonpos
                  (by
                    have hux : (0:ℝ) ≤ u / x i := div_nonneg hu0 (le_of_lt (hxi i))
                    linarith)
                  (by linarith [(hγ i).1]))
                hu0
            _ = u := by ring)
    have hid : (∫ u in (0:ℝ)..1, (u:ℝ)) = 1/2 := by
      rw [integral_id]
      norm_num
    rw [← hid]
    exact hmono
  -- Step 6: Bound `I >= 1/4`
  have hIge : ∀ i : ℕ, (1/4:ℝ) ≤ I (γ i) (x i) := by
    intro i
    have hxi1 : (1:ℝ) ≤ x i := by linarith [(by positivity : (0:ℝ) ≤ i), hxgt i]
    have hmono : (∫ u in (0:ℝ)..1, (2:ℝ)^(-(γ i + 1)))
        ≤ ∫ u in (0:ℝ)..1, (1 + u / x i) ^ (-(γ i + 1)) :=
      intervalIntegral.integral_mono_on (by linarith)
        (continuous_const.intervalIntegrable (0:ℝ) 1)
        (integrable_I (γ i) (x i) (hxi i))
        (fun u hu =>
          Real.rpow_le_rpow_of_nonpos
            (by linarith [div_nonneg hu.1 (le_of_lt (hxi i))])
            (by
              have hux : u / x i ≤ 1 :=
                (div_le_one (by linarith [hxi i] : (0:ℝ) < x i)).mpr (by linarith [hu.2, hxi1])
              linarith)
            (by linarith [(hγ i).1]))
    have hconst : (∫ u in (0:ℝ)..1, (2:ℝ)^(-(γ i + 1))) = (2:ℝ)^(-(γ i + 1)) := by
      rw [intervalIntegral.integral_const, show (1:ℝ) - 0 = 1 by norm_num, one_smul]
    have h22 : (2:ℝ)^(-(2:ℝ)) = 1/4 := by
      rw [rpow_neg (by norm_num : (0:ℝ) ≤ 2), rpow_two]
      norm_num
    have hexp : (2:ℝ)^(-(2:ℝ)) ≤ (2:ℝ)^(-(γ i + 1)) :=
      Real.rpow_le_rpow_of_exponent_le (by norm_num) (by linarith [(hγ i).2])
    calc (1/4:ℝ) = (2:ℝ)^(-(2:ℝ)) := h22.symm
      _ ≤ (2:ℝ)^(-(γ i + 1)) := hexp
      _ = ∫ u in (0:ℝ)..1, (2:ℝ)^(-(γ i + 1)) := hconst.symm
      _ ≤ ∫ u in (0:ℝ)..1, (1 + u / x i) ^ (-(γ i + 1)) := hmono
      _ = I (γ i) (x i) := rfl
  -- Step 7: Basic limits
  have hnat1 : Tendsto (fun i : ℕ => (i:ℝ) + 1) atTop atTop := by
    have hcomp : Tendsto ((fun i : ℕ => (i:ℝ)) ∘ (fun i : ℕ => i + 1)) atTop atTop :=
      tendsto_natCast_atTop_atTop.comp (tendsto_add_atTop_nat 1)
    have hfeq : (fun i : ℕ => (i:ℝ)) ∘ (fun i : ℕ => i + 1) = (fun i : ℕ => (i:ℝ) + 1) := by
      ext i
      exact_mod_cast rfl
    rw [← hfeq]
    exact hcomp
  have hcon : ∀ (a : ℝ), a⁻¹ = 1 / a := fun a => by rw [div_eq_mul_inv, one_mul]
  have hinv1 : Tendsto (fun i : ℕ => 1 / ((i:ℝ)+1)) atTop (𝓝 0) :=
    Filter.Tendsto.congr (fun i => hcon ((i:ℝ)+1)) hnat1.inv_tendsto_atTop
  have hinv1x : Tendsto (fun i : ℕ => 1 / x i) atTop (𝓝 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hinv1 ?_ ?_
    · exact Filter.Eventually.of_forall (fun i => by
        show (0:ℝ) ≤ 1 / x i
        exact div_nonneg zero_le_one (le_of_lt (hxi i)))
    · exact Filter.Eventually.of_forall (fun i => by
        show 1 / x i ≤ 1 / ((i:ℝ)+1)
        exact one_div_le_one_div_of_le (by positivity) (le_of_lt (hxgt i)))
  -- Step 8: `γ i -> 0`
  have hγ0 : Tendsto γ atTop (𝓝 0) := by
    have hup : Tendsto (fun i : ℕ => 4 / ((i:ℝ)+1)) atTop (𝓝 0) := by
      have h1 : Tendsto (fun i : ℕ => (4:ℝ) * ((i:ℝ)+1)⁻¹) atTop (𝓝 ((4:ℝ) * 0)) :=
        Filter.Tendsto.const_mul (4:ℝ) hnat1.inv_tendsto_atTop
      rw [mul_zero] at h1
      exact Filter.Tendsto.congr (fun i => by
        show (4:ℝ) * ((i:ℝ)+1)⁻¹ = 4 / ((i:ℝ)+1)
        rw [div_eq_mul_inv]) h1
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
    · exact Filter.Eventually.of_forall (fun i => by
        show (0:ℝ) ≤ γ i
        exact le_of_lt (hγ i).1)
    · exact Filter.Eventually.of_forall (fun i => by
        show γ i ≤ 4 / ((i:ℝ)+1)
        have key : γ i * ((i:ℝ)+1) ≤ 4 := by
          calc γ i * ((i:ℝ)+1) ≤ γ i * (x i) :=
              mul_le_mul_of_nonneg_left (le_of_lt (hxgt i)) (le_of_lt (hγ i).1)
            _ ≤ (γ i * (x i)) * (4 * I (γ i) (x i)) :=
              le_mul_of_one_le_right (mul_nonneg (le_of_lt (hγ i).1) (le_of_lt (hxi i)))
                (by linarith [hIge i])
            _ = 4 * (γ i * (x i * I (γ i) (x i))) := by ring
            _ = 4 * ((γ i + 1) * J (γ i) (x i)) := by rw [hbridge i]
            _ ≤ 4 * ((γ i + 1) * (1/2:ℝ)) :=
              mul_le_mul_of_nonneg_left
                (mul_le_mul_of_nonneg_left (hJle i) (by linarith [(hγ i).1]))
                (by norm_num)
            _ = 2 * (γ i + 1) := by ring
            _ ≤ 2 * 2 := mul_le_mul_of_nonneg_left (by linarith [(hγ i).2]) (by norm_num)
            _ = 4 := by norm_num
        have hpos : (0:ℝ) < (i:ℝ)+1 := by positivity
        exact (le_div_iff₀ hpos).mpr key)
  -- Step 9: `I (γ i) (x i) -> 1`
  have hI1 : Tendsto (fun i : ℕ => I (γ i) (x i)) atTop (𝓝 1) := by
    have hbase : Tendsto (fun i : ℕ => 1 + 1 / x i) atTop (𝓝 (1 + 0)) :=
      tendsto_const_nhds.add hinv1x
    rw [add_zero] at hbase
    have hexp : Tendsto (fun i : ℕ => -(γ i + 1)) atTop (𝓝 (-(0 + 1))) :=
      (hγ0.add tendsto_const_nhds).neg
    have hlow : Tendsto (fun i : ℕ => (1 + 1 / x i) ^ (-(γ i + 1))) atTop (𝓝 1) := by
      have h := Filter.Tendsto.rpow hbase hexp (Or.inl one_ne_zero)
      rw [one_rpow] at h
      exact h
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlow tendsto_const_nhds ?_ ?_
    · exact Filter.Eventually.of_forall (fun i => by
        show (1 + 1 / x i) ^ (-(γ i + 1)) ≤ I (γ i) (x i)
        have hmono : (∫ u in (0:ℝ)..1, (1 + 1 / x i) ^ (-(γ i + 1)))
            ≤ ∫ u in (0:ℝ)..1, (1 + u / x i) ^ (-(γ i + 1)) :=
          intervalIntegral.integral_mono_on (by linarith)
            (continuous_const.intervalIntegrable (0:ℝ) 1)
            (integrable_I (γ i) (x i) (hxi i))
            (fun u hu =>
              Real.rpow_le_rpow_of_nonpos
                (by linarith [div_nonneg hu.1 (le_of_lt (hxi i))])
                (by
                  have hux : u / x i ≤ 1 / x i :=
                    calc u / x i = u * (x i)⁻¹ := by rw [div_eq_mul_inv]
                      _ ≤ 1 * (x i)⁻¹ :=
                        mul_le_mul_of_nonneg_right hu.2 (inv_nonneg.mpr (le_of_lt (hxi i)))
                      _ = 1 / x i := by rw [div_eq_mul_inv]
                  linarith)
                (by linarith [(hγ i).1]))
        have hconst : (∫ u in (0:ℝ)..1, (1 + 1 / x i) ^ (-(γ i + 1)))
            = (1 + 1 / x i) ^ (-(γ i + 1)) := by
          rw [intervalIntegral.integral_const, show (1:ℝ) - 0 = 1 by norm_num, one_smul]
        rw [hconst] at hmono
        exact hmono)
    · exact Filter.Eventually.of_forall (fun i => by
        show I (γ i) (x i) ≤ 1
        have hmono : (∫ u in (0:ℝ)..1, (1 + u / x i) ^ (-(γ i + 1))) ≤ ∫ u in (0:ℝ)..1, (1:ℝ) :=
          intervalIntegral.integral_mono_on (by linarith)
            (integrable_I (γ i) (x i) (hxi i))
            (continuous_const.intervalIntegrable (0:ℝ) 1)
            (fun u hu =>
              Real.rpow_le_one_of_one_le_of_nonpos
                (by linarith [div_nonneg hu.1 (le_of_lt (hxi i))])
                (by linarith [(hγ i).1]))
        have hconst : (∫ u in (0:ℝ)..1, (1:ℝ)) = 1 := by
          rw [intervalIntegral.integral_const, show (1:ℝ) - 0 = 1 by norm_num, one_smul]
        rw [← hconst]
        exact hmono)
  -- Step 10: `J (γ i) (x i) -> 1/2`
  have hJ12 : Tendsto (fun i : ℕ => J (γ i) (x i)) atTop (𝓝 (1/2)) := by
    have hbase : Tendsto (fun i : ℕ => 1 + 1 / x i) atTop (𝓝 (1 + 0)) :=
      tendsto_const_nhds.add hinv1x
    rw [add_zero] at hbase
    have hexp : Tendsto (fun i : ℕ => -(γ i + 2)) atTop (𝓝 (-(0 + 2))) :=
      (hγ0.add tendsto_const_nhds).neg
    have hlow : Tendsto (fun i : ℕ => (1/2:ℝ) * (1 + 1 / x i) ^ (-(γ i + 2))) atTop (𝓝 (1/2)) := by
      have h := Filter.Tendsto.rpow hbase hexp (Or.inl one_ne_zero)
      rw [one_rpow] at h
      have h2 : Tendsto (fun i : ℕ => (1/2:ℝ) * (1 + 1 / x i) ^ (-(γ i + 2))) atTop (𝓝 ((1/2:ℝ) * 1)) :=
        Filter.Tendsto.const_mul (1/2:ℝ) h
      rw [mul_one] at h2
      exact h2
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlow tendsto_const_nhds ?_ ?_
    · exact Filter.Eventually.of_forall (fun i => by
        show (1/2:ℝ) * (1 + 1 / x i) ^ (-(γ i + 2)) ≤ J (γ i) (x i)
        have hmono : (∫ u in (0:ℝ)..1, u * (1 + 1 / x i) ^ (-(γ i + 2)))
            ≤ ∫ u in (0:ℝ)..1, u * (1 + u / x i) ^ (-(γ i + 2)) :=
          intervalIntegral.integral_mono_on (by linarith)
            ((continuous_id.mul continuous_const).intervalIntegrable (0:ℝ) 1)
            (integrable_J (γ i) (x i) (hxi i))
            (fun u hu =>
              mul_le_mul_of_nonneg_left
                (Real.rpow_le_rpow_of_nonpos
                  (by linarith [div_nonneg hu.1 (le_of_lt (hxi i))])
                  (by
                    have hux : u / x i ≤ 1 / x i :=
                      calc u / x i = u * (x i)⁻¹ := by rw [div_eq_mul_inv]
                        _ ≤ 1 * (x i)⁻¹ :=
                          mul_le_mul_of_nonneg_right hu.2 (inv_nonneg.mpr (le_of_lt (hxi i)))
                        _ = 1 / x i := by rw [div_eq_mul_inv]
                    linarith)
                  (by linarith [(hγ i).1]))
                hu.1)
        have hval : (∫ u in (0:ℝ)..1, u * (1 + 1 / x i) ^ (-(γ i + 2)))
            = (1/2:ℝ) * (1 + 1 / x i) ^ (-(γ i + 2)) := by
          have e : (∫ u in (0:ℝ)..1, u * (1 + 1 / x i) ^ (-(γ i + 2)))
              = (∫ u in (0:ℝ)..1, (u:ℝ)) * (1 + 1 / x i) ^ (-(γ i + 2)) :=
            intervalIntegral.integral_mul_const _ (fun u => (u:ℝ))
          rw [e, integral_id, show (1:ℝ) ^ 2 - (0:ℝ) ^ 2 = 1 by norm_num]
        rw [hval] at hmono
        exact hmono)
    · exact Filter.Eventually.of_forall (fun i => hJle i)
  -- Step 11: `J / I -> 1/2` and `(i+1) / x i -> 1`
  have hB : Tendsto (fun i : ℕ => J (γ i) (x i) / I (γ i) (x i)) atTop (𝓝 (1/2)) := by
    have h1 : Tendsto (fun i : ℕ => J (γ i) (x i) / I (γ i) (x i)) atTop (𝓝 ((1/2) / 1)) :=
      hJ12.div hI1 one_ne_zero
    rw [div_one] at h1
    exact h1
  have hinv2 : Tendsto (fun i : ℕ => 1 / ((i:ℝ)+2)) atTop (𝓝 0) := by
    have hnat2 : Tendsto (fun i : ℕ => (i:ℝ) + 2) atTop atTop := by
      have hcomp : Tendsto ((fun i : ℕ => (i:ℝ)) ∘ (fun i : ℕ => i + 2)) atTop atTop :=
        tendsto_natCast_atTop_atTop.comp (tendsto_add_atTop_nat 2)
      have hfeq : (fun i : ℕ => (i:ℝ)) ∘ (fun i : ℕ => i + 2) = (fun i : ℕ => (i:ℝ) + 2) := by
        ext i
        exact_mod_cast rfl
      rw [← hfeq]
      exact hcomp
    exact Filter.Tendsto.congr (fun i => hcon ((i:ℝ)+2)) hnat2.inv_tendsto_atTop
  have hC : Tendsto (fun i : ℕ => ((i:ℝ)+1) / x i) atTop (𝓝 1) := by
    have hlow : Tendsto (fun i : ℕ => 1 - 1 / ((i:ℝ)+2)) atTop (𝓝 (1 - 0)) :=
      tendsto_const_nhds.sub hinv2
    rw [sub_zero] at hlow
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlow tendsto_const_nhds ?_ ?_
    · exact Filter.Eventually.of_forall (fun i => by
        show (1:ℝ) - 1 / ((i:ℝ)+2) ≤ ((i:ℝ)+1) / x i
        have h1 : (1:ℝ) - 1 / ((i:ℝ)+2) = ((i:ℝ)+1) / ((i:ℝ)+2) := by
          have hpos : (0:ℝ) < (i:ℝ)+2 := by positivity
          field_simp [ne_of_gt hpos]
          ring
        rw [h1, div_le_div_iff₀ (by positivity : (0:ℝ) < (i:ℝ)+2) (by linarith [hxi i] : (0:ℝ) < x i)]
        exact mul_le_mul_of_nonneg_left (le_of_lt (hxlt i)) (by positivity))
    · exact Filter.Eventually.of_forall (fun i => by
        show ((i:ℝ)+1) / x i ≤ 1
        exact le_of_lt ((div_lt_one (hxi i)).mpr (hxgt i)))
  -- Step 12: Assembly
  have hA : Tendsto (fun i : ℕ => γ i + 1) atTop (𝓝 1) := by
    have h1 : Tendsto (fun i : ℕ => γ i + 1) atTop (𝓝 (0 + 1)) := hγ0.add tendsto_const_nhds
    rw [zero_add] at h1
    exact h1
  have hprod : Tendsto (fun i : ℕ => (γ i + 1) * (J (γ i) (x i) / I (γ i) (x i)) * (((i:ℝ)+1) / x i))
      atTop (𝓝 ((1:ℝ) * (1/2) * 1)) :=
    (hA.mul hB).mul hC
  rw [one_mul, mul_one] at hprod
  exact Filter.Tendsto.congr (fun i => (hpid i).symm) hprod

#print axioms tendsto_succ_mul_gamma

end LuriaLimit
```
