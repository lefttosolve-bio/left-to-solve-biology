import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
# Smoluchowski self-similar uniqueness for the quarter-power product kernel

The specific target K(y,z) = (y*z)^(1/4) in the problem brief. We use the
conservative, zero-boundary-flux formulation of McLeod, Niethammer and
Velázquez, arXiv:1103.2894, equations (1.2) and (2.1)-(2.3). Their exponent
is 1/4, so the kernel has degree 1/2. The number density is t^(-4) f(x/t^2)
and the coefficient of x^2 f(x) in (2.3) is 1/(1-2*(1/4)) = 2.

The integrand for the mass crossing x is y*K(y,z)*f(y)*f(z) on
0 < y < x and z > x-y. Factoring the kernel keeps each tail away from
zero. Separate gain and loss terms may diverge at zero. No finite
quarter moment over the whole half-line is imposed.
-/

namespace Bio.smoluchowski_self_similar_uniqueness

open MeasureTheory Set

/-- Density weighted by one factor of the product kernel. -/
noncomputable def weighted (f : ℝ → ℝ) (x : ℝ) : ℝ := x ^ ((1 : ℝ) / 4) * f x

/-- Contribution of size y to the flux of mass across x. -/
noncomputable def crossing (f : ℝ → ℝ) (x y : ℝ) : ℝ :=
  y * weighted f y * (∫ z in Ioi (x - y), weighted f z)

/-- A mass-conserving self-similar density in the normalization of (2.2).
Both levels of the flux integral are required to exist. -/
def IsProfile (M : ℝ) (f : ℝ → ℝ) : Prop :=
  (∀ᵐ x ∂volume.restrict (Ioi 0), 0 ≤ f x) ∧
  IntegrableOn (fun x => x * f x) (Ioi 0) ∧
  (∫ x in Ioi 0, x * f x) = M ∧
  (∀ r : ℝ, 0 < r → IntegrableOn (weighted f) (Ioi r)) ∧
  (∀ᵐ x ∂volume.restrict (Ioi 0),
    IntegrableOn (crossing f x) (Ioo 0 x) ∧
    2 * x ^ 2 * f x = ∫ y in Ioo 0 x, crossing f x y)

/-- At most one profile of any prescribed positive mass, modulo null sets
on positive sizes. Existence is a separate question. -/
theorem statement :
    ∀ M : ℝ, 0 < M → ∀ f g : ℝ → ℝ, IsProfile M f → IsProfile M g →
      f =ᵐ[volume.restrict (Ioi 0)] g := by
  sorry

end Bio.smoluchowski_self_similar_uniqueness
