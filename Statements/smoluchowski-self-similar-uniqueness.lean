import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
# Uniqueness for the product kernels K(y,z) = (yz)^a, 0 < a ≤ 1/4

This extends the quarter-power statement in lefttosolve-bio/left-to-solve-biology
PR 428 (evnsnclr). We use the conservative flux convention in McLeod,
Niethammer and Velázquez, arXiv:1103.2894, equations (2.1)–(2.3).
The kernel has homogeneity 2a, so the flux coefficient is 1/(1-2a).
At a = 1/4 the coefficient is 2, as in PR 428.

Only positive sizes enter the statement. For each positive lower cutoff
the weighted tail must be integrable. We do not assume a finite integral
of the weighted density at zero. The two integrability conditions for
the flux ensure that both nested integrals exist.
-/

namespace Bio.smoluchowski_self_similar_uniqueness

open MeasureTheory Set

/-- Density weighted by one factor of the kernel. -/
noncomputable def weighted (a : ℝ) (f : ℝ → ℝ) (x : ℝ) : ℝ := x ^ a * f x

/-- Contribution of size y to the mass flux across size x. -/
noncomputable def crossing (a : ℝ) (f : ℝ → ℝ) (x y : ℝ) : ℝ :=
  y * weighted a f y * (∫ z in Ioi (x - y), weighted a f z)

/-- A mass-conserving self-similar density satisfying the flux law. -/
def IsProfile (a M : ℝ) (f : ℝ → ℝ) : Prop :=
  (∀ᵐ x ∂volume.restrict (Ioi 0), 0 ≤ f x) ∧
  IntegrableOn (fun x => x * f x) (Ioi 0) ∧
  (∫ x in Ioi 0, x * f x) = M ∧
  (∀ r : ℝ, 0 < r → IntegrableOn (weighted a f) (Ioi r)) ∧
  (∀ᵐ x ∂volume.restrict (Ioi 0),
    IntegrableOn (crossing a f x) (Ioo 0 x) ∧
    (1 - 2*a)⁻¹ * x^2 * f x = ∫ y in Ioo 0 x, crossing a f x y)

/-- At most one profile of each prescribed positive mass, up to null sets
on positive sizes, for every exponent in the stated interval. -/
theorem statement :
    ∀ a : ℝ, 0 < a → a ≤ 1/4 → ∀ M : ℝ, 0 < M →
      ∀ f g : ℝ → ℝ, IsProfile a M f → IsProfile a M g →
        f =ᵐ[volume.restrict (Ioi 0)] g := by
  sorry

end Bio.smoluchowski_self_similar_uniqueness
