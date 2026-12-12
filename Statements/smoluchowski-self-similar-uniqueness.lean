import Mathlib

/-!
# Smoluchowski coagulation: uniqueness of the self-similar profile

For a homogeneous coagulation kernel `K`, a self-similar solution of
Smoluchowski's equation has the scaling form `f (t, x) = σ(t)⁻² φ (x / σ(t))`
with `σ (t) = (1 + w (1 - λ) t) ^ (1 / (1 - λ))`, where `λ` is the homogeneity
of `K` and `w > 0`; the profile `φ` then solves, for `x > 0` (Laurençot,
"Uniqueness of mass-conserving self-similar solutions to Smoluchowski's
coagulation equation with inverse power law kernels", eq. (7)),

`w * (x * φ' x + 2 * φ x) + (1/2) * ∫ y in (0, x), K (y, x - y) * φ y * φ (x - y)
  - φ x * ∫ y in (0, ∞), K (x, y) * φ y = 0`,

with `φ ≥ 0`, `φ` of class `C¹` on `(0, ∞)`, `φ` in every weighted space
`L¹ (x^m dx)` (all real `m`), and prescribed mass `M₁(φ) = ∫ x * φ x dx = ρ`.

The statement is uniqueness (with existence) of the mass-conserving
self-similar profile for the homogeneity-zero kernel
`K (x, y) = x ^ (1/2) * y ^ (-1/2) + x ^ (-1/2) * y ^ (1/2)` — the first target
named in the problem (a non-perturbative case; the case `K = (x * y) ^ α` with
`α < 0` is Laurençot 2018). Powers are real powers.
-/

namespace Bio
namespace smoluchowski_self_similar_uniqueness

/-- The kernel `K (x, y) = x ^ (1/2) * y ^ (-1/2) + x ^ (-1/2) * y ^ (1/2)`. -/
noncomputable def Kfun (x y : ℝ) : ℝ :=
  x ^ ((1 : ℝ) / 2) * y ^ (-(1 : ℝ) / 2) + x ^ (-(1 : ℝ) / 2) * y ^ ((1 : ℝ) / 2)

/-- A scaling profile for the kernel `Kfun` with parameter `w`: nonnegative,
`C¹` on `(0, ∞)`, in every weighted `L¹` space, satisfying the profile equation
(eq. (7) of Laurençot's note). -/
noncomputable def Profile (w : ℝ) (φ : ℝ → ℝ) : Prop :=
  (∀ x, 0 < x → 0 ≤ φ x) ∧ DifferentiableOn ℝ φ (Set.Ioi 0) ∧
  (∀ m : ℝ, MeasureTheory.IntegrableOn (fun x => x ^ m * φ x) (Set.Ioi 0)
    MeasureTheory.volume) ∧
  (∀ x, 0 < x → w * (x * deriv φ x + 2 * φ x) +
    (1 / 2) * (∫ y in Set.Icc 0 x, Kfun y (x - y) * φ y * φ (x - y)) -
      φ x * (∫ y in Set.Ioi (0 : ℝ), Kfun x y * φ y) = 0)

theorem statement :
    ∀ w ρ : ℝ, 0 < w → 0 < ρ →
      ∃! φ : ℝ → ℝ, Profile w φ ∧
        (∫ x in Set.Ioi (0 : ℝ), x * φ x) = ρ := by
  sorry

end smoluchowski_self_similar_uniqueness
end Bio
