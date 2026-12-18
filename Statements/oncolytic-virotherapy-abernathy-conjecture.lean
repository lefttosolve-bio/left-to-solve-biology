import Mathlib

/-!
Formal statement of the biology problem oncolytic-virotherapy-abernathy-conjecture:
Global dynamics conjecture for the Abernathy–Abernathy–Stevens oncolytic virotherapy model.
https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture

The state coordinates are (U, I, E, V). All fixed parameter values are exact decimals.
The positive equilibrium P* is known to be unique for 0 < N < δV. The threshold N₀ is
specified by the least root in this interval of the characteristic-coefficient equality,
not by its numerical approximation 8.19 × 10⁻⁴. The theorem takes the full Lean target
specified in the verification note: part (a) for every N with N₀ < N < δV. Part (b) is
also recorded below, with attraction to the periodic orbit as a set.
-/

open Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

abbrev State := ℝ × ℝ × ℝ × ℝ

noncomputable def γ : ℝ := 1
noncomputable def δI : ℝ := 3.22581
noncomputable def c : ℝ := 13579.6
noncomputable def δE : ℝ := 1.12903
noncomputable def α : ℝ := 30.1451
noncomputable def δV : ℝ := 7.41935

/-- The vector field in coordinate order (U, I, E, V). -/
noncomputable def field (N : ℝ) (p : State) : State :=
  let U := p.1
  let I := p.2.1
  let E := p.2.2.1
  let V := p.2.2.2
  (U * (1 - I - U) - U * V - U * E,
    U * V - γ * I * E - δI * I,
    c * I - δE * E,
    N + α * δI * I - δV * V)

/-- The closed nonnegative orthant. -/
def orthant : Set State :=
  {p | 0 ≤ p.1 ∧ 0 ≤ p.2.1 ∧ 0 ≤ p.2.2.1 ∧ 0 ≤ p.2.2.2}

/-- A solution for all t ≥ 0, with the derivative taken from the right at t = 0. -/
def IsForwardSolution (N : ℝ) (x : ℝ → State) : Prop :=
  ∀ t : ℝ, 0 ≤ t → x t ∈ orthant ∧
    HasDerivWithinAt x (field N (x t)) (Set.Ici 0) t

/-- Strict positivity in all four coordinates distinguishes P* from boundary equilibria. -/
def IsPositiveEquilibrium (N : ℝ) (p : State) : Prop :=
  0 < p.1 ∧ 0 < p.2.1 ∧ 0 < p.2.2.1 ∧ 0 < p.2.2.2 ∧ field N p = 0

/-- The Jacobian of `field N` at p; the additive term N does not enter the derivative. -/
noncomputable def jacobian (p : State) : Matrix (Fin 4) (Fin 4) ℝ :=
  let U := p.1
  let I := p.2.1
  let E := p.2.2.1
  let V := p.2.2.2
  !![1 - I - 2 * U - V - E, -U, -U, -U;
     V, -γ * E - δI, -γ * I, U;
     0, c, -δE, 0;
     0, α * δI, 0, -δV]

/-- The characteristic polynomial λ⁴ + a₃ λ³ + a₂ λ² + a₁ λ + a₀ at p. -/
noncomputable def characteristic (p : State) : Polynomial ℝ := (jacobian p).charpoly

/-- The equation defining candidate thresholds, evaluated at the positive equilibrium. -/
def IsRHRoot (N : ℝ) : Prop :=
  ∃ p : State, IsPositiveEquilibrium N p ∧
    let χ := characteristic p
    let a₃ := χ.coeff 3
    let a₂ := χ.coeff 2
    let a₁ := χ.coeff 1
    let a₀ := χ.coeff 0
    a₃ * a₂ * a₁ = a₁ ^ 2 + a₃ ^ 2 * a₀

/-- N₀ is the smallest positive root in the domain where P* is defined. -/
def IsThreshold (N₀ : ℝ) : Prop :=
  IsLeast {N : ℝ | 0 < N ∧ N < δV ∧ IsRHRoot N} N₀

/-- Part (a): convergence to P* for every forward solution with U(0) > 0. -/
def EquilibriumRegime (N₀ : ℝ) : Prop :=
  ∀ N : ℝ, N₀ < N → N < δV → ∀ p : State, IsPositiveEquilibrium N p →
    ∀ x : ℝ → State, IsForwardSolution N x → 0 < (x 0).1 → Tendsto x atTop (𝓝 p)

/-- The global stable set of p: initial states whose forward trajectory tends to p. -/
def stableSet (N : ℝ) (p : State) : Set State :=
  {q | ∃ x : ℝ → State, IsForwardSolution N x ∧ x 0 = q ∧ Tendsto x atTop (𝓝 p)}

/-- Part (b): one nonconstant periodic orbit attracts all forward solutions with U(0) > 0
whose initial states are outside the global stable manifold of P*. -/
def PeriodicRegime (N₀ : ℝ) : Prop :=
  ∀ N : ℝ, 0 < N → N < N₀ → ∀ p : State, IsPositiveEquilibrium N p →
    ∃ y : ℝ → State, ∃ T : ℝ, 0 < T ∧ IsForwardSolution N y ∧ Function.Periodic y T ∧
      (∃ t : ℝ, 0 < t ∧ y t ≠ y 0) ∧
      ∀ x : ℝ → State, IsForwardSolution N x → 0 < (x 0).1 → x 0 ∉ stableSet N p →
        Tendsto (fun t => Metric.infDist (x t) (Set.range y)) atTop (𝓝 0)

/-- The full Lean target from the verification note, namely part (a). -/
theorem statement : ∀ N₀ : ℝ, IsThreshold N₀ → EquilibriumRegime N₀ := by
  sorry

end Bio.oncolytic_virotherapy_abernathy_conjecture
