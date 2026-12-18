import Mathlib

/-!
Formal statement of the biology problem smoluchowski-self-similar-uniqueness:
Uniqueness of self-similar profiles for Smoluchowski coagulation with non-solvable kernels.
https://lefttosolve.com/biology/p/smoluchowski-self-similar-uniqueness

The kernel is K(x,y) = x^α y^β + x^β y^α for x,y > 0, with
−1 < β ≤ α < 1 and homogeneity λ = α + β < 1. We fix the similarity-scale
convention f(t,x) = s(t)⁻² F(x/s(t)), s'(t) = s(t)^λ. This preserves the mass
∫₀∞ x F(x) dx and makes the profile equation −(2F + xF') = Q_K(F).
The mass-flux form of that equation is
  x² F(x) = ∫₀ˣ ∫_{x−y}^∞ y K(y,z) F(y) F(z) dz dy.
The factor 1/2 in the coagulation gain term cancels in this flux formula by
symmetry. The flux form allows measurable densities, with equality almost
everywhere on the positive half-line. No perturbative restriction is imposed.

The case (α, β) = (1/2, −1/2) gives the first concrete target. Taking
α = β ∈ (0, 1/2), in particular 1/4, gives 2(xy)^α. Uniqueness for the
kernel (xy)^α follows as well: doubling a profile for (xy)^α gives a profile
for (xy)^α / 2, and, in the direction needed here, halving a profile for
(xy)^α gives one for 2(xy)^α with half the prescribed mass.
-/

open MeasureTheory

namespace Bio.smoluchowski_self_similar_uniqueness

/-- The symmetric homogeneous kernel, used only at positive sizes. -/
noncomputable def kernel (α β x y : ℝ) : ℝ :=
  x ^ α * y ^ β + x ^ β * y ^ α

/-- The integration region for mass crossing the size threshold `x`.
The boundary can be omitted since it is Lebesgue null. -/
def fluxRegion (x : ℝ) : Set (ℝ × ℝ) :=
  {yz | 0 < yz.1 ∧ yz.1 < x ∧ x - yz.1 < yz.2}

/-- The integrand in the mass flux through the threshold. -/
noncomputable def fluxDensity (K : ℝ → ℝ → ℝ) (F : ℝ → ℝ) (yz : ℝ × ℝ) : ℝ :=
  yz.1 * K yz.1 yz.2 * F yz.1 * F yz.2

/-- A nonnegative self-similar density of prescribed mass `M`, satisfying the
finite-flux profile equation at almost every positive size. The integrability
conditions ensure that the Lebesgue integrals denote finite integrals. -/
def IsProfile (K : ℝ → ℝ → ℝ) (M : ℝ) (F : ℝ → ℝ) : Prop :=
  Measurable F ∧
  (∀ᵐ x ∂(volume.restrict (Set.Ioi (0 : ℝ))), 0 ≤ F x) ∧
  IntegrableOn (fun x : ℝ => x * F x) (Set.Ioi 0) ∧
  (∫ x in Set.Ioi (0 : ℝ), x * F x) = M ∧
  (∀ᵐ x ∂(volume.restrict (Set.Ioi (0 : ℝ))),
    IntegrableOn (fluxDensity K F) (fluxRegion x) ∧
    x ^ (2 : ℕ) * F x = ∫ yz in fluxRegion x, fluxDensity K F yz)

/-- For each admissible kernel and each prescribed positive mass, any two
mass-conserving self-similar profiles agree almost everywhere at positive sizes. -/
theorem statement :
    ∀ α β M : ℝ, -1 < β → β ≤ α → α < 1 → α + β < 1 → 0 < M →
      ∀ F G : ℝ → ℝ, IsProfile (kernel α β) M F → IsProfile (kernel α β) M G →
        F =ᵐ[volume.restrict (Set.Ioi (0 : ℝ))] G := by
  sorry

end Bio.smoluchowski_self_similar_uniqueness
