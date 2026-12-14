import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Topology.Order.Basic

/-!
Formal statement of the biology problem oncolytic-virotherapy-abernathy-conjecture
(explicitly accepted partial target: part (a) at one explicit rational N ∈ (N₀, δ_V)):
Global dynamics conjecture for the Abernathy-Abernathy-Stevens oncolytic virotherapy model
https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture

The nondimensional 4D ODE on ℝ⁴_{≥ 0} (Abernathy–Abernathy–Stevens 2020, Kim et al. parameters) is:
  U' = U * (1 - I - U) - U * V - U * E,
  I' = U * V - γ * I * E - δ_I * I,
  E' = c * I - δ_E * E,
  V' = N + α * δ_I * I - δ_V * V,
with γ = 1, δ_I = 3.22581, c = 13579.6, δ_E = 1.12903, α = 30.1451, δ_V = 7.41935.

The problem specification explicitly states:
"Conjecture (AAS 2020): (a) if N₀ < N < δ_V, every solution with U(0) > 0 converges to P*;
(b) if 0 < N < N₀, there is a periodic orbit attracting every solution with U(0) > 0 that is not
on the stable manifold of P*. Prove or disprove (a) or (b). A partial target is (a) or (b) at
one explicit rational N."

We state part (a) at the explicit rational viral infusion rate N_target = 7419349 / 1000000
(satisfying N₀ ≈ 8.19 × 10⁻⁴ < N_target = 7.419349 < 7.41935 = δ_V): there exists a unique
strictly positive equilibrium P* = (U*, I*, E*, V*), and every forward solution on ℝ⁴_{≥ 0}
with U(0) > 0 converges to P* as t → +∞.
-/

open Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

/-- Kim et al. / Abernathy–Abernathy–Stevens (2020) parameter values. -/
def γVal : ℝ := 1
noncomputable def δIVal : ℝ := 322581 / 100000
noncomputable def cVal : ℝ := 135796 / 10
noncomputable def δEVal : ℝ := 112903 / 100000
noncomputable def αVal : ℝ := 301451 / 10000
noncomputable def δVVal : ℝ := 741935 / 100000

/-- Explicit rational infusion rate N = 7.419349 ∈ (N₀, δ_V). -/
noncomputable def N_target : ℝ := 7419349 / 1000000

/-- A strictly positive equilibrium P* = (U*, I*, E*, V*) of the AAS virotherapy model at rate N. -/
def IsPositiveEquilibrium (N : ℝ) (P : ℝ × ℝ × ℝ × ℝ) : Prop :=
  let U := P.1
  let I := P.2.1
  let E := P.2.2.1
  let V := P.2.2.2
  0 < U ∧ 0 < I ∧ 0 < E ∧ 0 < V ∧
  U * (1 - I - U) - U * V - U * E = 0 ∧
  U * V - γVal * I * E - δIVal * I = 0 ∧
  cVal * I - δEVal * E = 0 ∧
  N + αVal * δIVal * I - δVVal * V = 0

/-- A forward solution of the 4D AAS model on ℝ⁴_{≥ 0} starting with U(0) > 0. -/
def IsForwardSolution (N : ℝ) (U I E V : ℝ → ℝ) : Prop :=
  0 < U 0 ∧
  (∀ t : ℝ, 0 ≤ t → 0 ≤ U t ∧ 0 ≤ I t ∧ 0 ≤ E t ∧ 0 ≤ V t) ∧
  ∀ t : ℝ, 0 ≤ t →
    HasDerivWithinAt U (U t * (1 - I t - U t) - U t * V t - U t * E t) (Set.Ici 0) t ∧
    HasDerivWithinAt I (U t * V t - γVal * I t * E t - δIVal * I t) (Set.Ici 0) t ∧
    HasDerivWithinAt E (cVal * I t - δEVal * E t) (Set.Ici 0) t ∧
    HasDerivWithinAt V (N + αVal * δIVal * I t - δVVal * V t) (Set.Ici 0) t

/-- Part (a) of the Abernathy–Abernathy–Stevens conjecture at the explicit rational infusion rate
N_target = 7419349 / 1000000 ∈ (N₀, δ_V): there is a unique positive equilibrium P*, and every
forward solution on ℝ⁴_{≥ 0} with U(0) > 0 converges to P* as t → +∞. -/
theorem statement :
    0 < N_target ∧ N_target < δVVal ∧
    ∃ P : ℝ × ℝ × ℝ × ℝ, IsPositiveEquilibrium N_target P ∧
      (∀ P' : ℝ × ℝ × ℝ × ℝ, IsPositiveEquilibrium N_target P' → P' = P) ∧
      ∀ U I E V : ℝ → ℝ, IsForwardSolution N_target U I E V →
        Tendsto U atTop (𝓝 P.1) ∧
        Tendsto I atTop (𝓝 P.2.1) ∧
        Tendsto E atTop (𝓝 P.2.2.1) ∧
        Tendsto V atTop (𝓝 P.2.2.2) := by
  sorry

end Bio.oncolytic_virotherapy_abernathy_conjecture
