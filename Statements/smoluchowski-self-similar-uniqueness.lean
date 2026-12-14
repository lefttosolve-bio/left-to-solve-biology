import Mathlib

/-!
# Statement: uniqueness of the self-similar profile for Smoluchowski coagulation

Smoluchowski's coagulation equation for the density `f` of particles of size `x` is

`∂_t f t x = (1/2) * ∫ y in (0, x), K y (x - y) * f t y * f t (x - y) - f t x * ∫ y in (0, ∞), K x y * f t y`.

For a kernel that is homogeneous of degree `lam`, a self-similar solution of mass `M` has the form
`f t x = t ^ (-(2 / (1 - lam))) * φ (x / t ^ (1 / (1 - lam)))` (the exponents are forced by the
degree `lam` of `K` and by the conservation of the mass `∫ x, x * f t x`), and `φ` solves the
profile equation

`2 * φ x + x * deriv φ x = -(1 - lam) * Q φ x`,   `∫ x in (0, ∞), x * φ x = M`,

where `Q φ x` is the right-hand side of the coagulation equation above.  The claim is that a
nonnegative profile of mass `M` is unique (up to equality almost everywhere) for
`K x y = x ^ α * y ^ β + x ^ β * y ^ α`, `-1 < β ≤ α < 1`, `α + β < 1`, which is open outside the
perturbative regimes and the solvable kernels.  The concrete first target of the problem, the
kernel `K x y = x ^ (1/2) * y ^ (-1/2) + x ^ (-1/2) * y ^ (1/2)` of homogeneity `0`, is the case
`α = 1/2`, `β = -1/2`.

`x ^ α` is the real power `Real.rpow`, which agrees with the usual power on positive arguments;
every integral in `coag` runs over positive arguments only, so no value at a nonpositive argument
enters.  This file only states the claim: the body of `statement` is `sorry`, and a proof is the
`proofs/smoluchowski-self-similar-uniqueness.lean` file of this repository.
-/

namespace Bio.smoluchowski_self_similar_uniqueness

open MeasureTheory Set

/-- The homogeneous kernel `K x y = x ^ α * y ^ β + x ^ β * y ^ α`. -/
noncomputable def kernel (α β : ℝ) (x y : ℝ) : ℝ := x ^ α * y ^ β + x ^ β * y ^ α

/-- The coagulation operator `Q`, gain minus loss:
`Q φ x = (1/2) * ∫ y in (0, x), K y (x - y) * φ y * φ (x - y) - φ x * ∫ y in (0, ∞), K x y * φ y`. -/
noncomputable def coag (K : ℝ → ℝ → ℝ) (φ : ℝ → ℝ) (x : ℝ) : ℝ :=
  (1 / 2 : ℝ) * ∫ y in Ioo 0 x, K y (x - y) * φ y * φ (x - y) - φ x * ∫ y in Ioi 0, K x y * φ y

/-- `IsProfile K lam M φ` says that `φ` is a nonnegative profile of mass `M` solving the self-similar
profile equation of the Smoluchowski equation with kernel `K` and homogeneity degree `lam`; the two
integrability conditions are what makes the two integrals in `coag` the intended ones. -/
def IsProfile (K : ℝ → ℝ → ℝ) (lam M : ℝ) (φ : ℝ → ℝ) : Prop :=
  (∀ᵐ x ∂(volume.restrict (Ioi 0)), 0 ≤ φ x) ∧
  IntegrableOn (fun x => x * φ x) (Ioi 0) ∧
  (∫ x in Ioi 0, x * φ x) = M ∧
  (∀ᵐ x ∂(volume.restrict (Ioi 0)),
      IntegrableOn (fun y => K y (x - y) * φ y * φ (x - y)) (Ioo 0 x) ∧
      IntegrableOn (fun y => K x y * φ y) (Ioi 0) ∧
      2 * φ x + x * deriv φ x = -(1 - lam) * coag K φ x)

/-- **Uniqueness of the self-similar profile.** For `-1 < β ≤ α < 1` with `α + β < 1` and any mass
`M > 0`, two nonnegative profiles of mass `M` that solve the self-similar profile equation for the
kernel `K x y = x ^ α * y ^ β + x ^ β * y ^ α` agree almost everywhere on `(0, ∞)`. -/
theorem statement :
    ∀ (α β M : ℝ), -1 < β → β ≤ α → α < 1 → α + β < 1 → 0 < M →
      ∀ φ ψ : ℝ → ℝ,
        IsProfile (kernel α β) (α + β) M φ → IsProfile (kernel α β) (α + β) M ψ →
          φ =ᵐ[volume.restrict (Ioi 0)] ψ := by
  sorry

end Bio.smoluchowski_self_similar_uniqueness
