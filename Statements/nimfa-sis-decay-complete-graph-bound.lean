import Mathlib

/-!
Formal statement of nimfa-sis-decay-complete-graph-bound: decay of network SIS epidemics at threshold.
https://lefttosolve.com/biology/p/nimfa-sis-decay-complete-graph-bound

For a finite simple undirected graph with adjacency matrix A, the curing rate is 1 and
`vᵢ' = -vᵢ + τ (1 - vᵢ) ∑ⱼ Aᵢⱼ vⱼ`. The prevalence is the mean of the coordinates.
The conjectured bound is `1 / (1 + t)`, the complete-graph trajectory at threshold for
`N ≥ 2`. The initial state is all infected and each graph is evaluated at its own
threshold. Comparison with lower rates and other initial states is not part of the claim.
Alternatively, a counterexample uses a rational rate at or below threshold and a rational
time with a validated rational enclosure strictly above the bound.
-/

open scoped BigOperators

namespace Bio.nimfa_sis_decay_complete_graph_bound

/-- The same zero-one adjacency matrix can be taken over ℝ for the ODE or ℚ for exact arithmetic. -/
noncomputable def adjacency {N : ℕ} (G : SimpleGraph (Fin N)) (R : Type) [Zero R] [One R] :
    Matrix (Fin N) (Fin N) R := by
  classical
  exact G.adjMatrix R

/-- For the symmetric adjacency matrix of a nonempty graph, the real spectrum has a maximum. -/
noncomputable def largestEigenvalue {N : ℕ} (A : Matrix (Fin N) (Fin N) ℝ) : ℝ :=
  sSup (spectrum ℝ A)

/-- The reciprocal of the largest eigenvalue. For an edgeless graph this uses Lean's
`1 / 0 = 0`: the infection term vanishes at every finite rate on that graph. -/
noncomputable def threshold {N : ℕ} (A : Matrix (Fin N) (Fin N) ℝ) : ℝ :=
  1 / largestEigenvalue A

/-- The NIMFA vector field with unit curing rate. -/
noncomputable def field {N : ℕ} (A : Matrix (Fin N) (Fin N) ℝ) (τ : ℝ)
    (v : Fin N → ℝ) : Fin N → ℝ :=
  fun i => -v i + τ * (1 - v i) * (∑ j, A i j * v j)

/-- A forward integral curve from the all-infected state, with a right derivative at zero. -/
def IsAllInfectedSolution {N : ℕ} (A : Matrix (Fin N) (Fin N) ℝ) (τ : ℝ)
    (v : ℝ → Fin N → ℝ) : Prop :=
  v 0 = (fun _ => 1) ∧ IsIntegralCurveOn v (fun _ => field A τ) (Set.Ici 0)

/-- The mean prevalence for a graph with `N > 0` vertices. -/
noncomputable def prevalence {N : ℕ} (v : Fin N → ℝ) : ℝ :=
  (∑ i, v i) / (N : ℝ)

/-- The conjectured comparison, at each graph's own threshold, from the all-infected state. -/
def ThresholdBound : Prop :=
  ∀ (N : ℕ), 0 < N → ∀ (G : SimpleGraph (Fin N)) (v : ℝ → Fin N → ℝ),
    IsAllInfectedSolution (adjacency G ℝ) (threshold (adjacency G ℝ)) v →
    ∀ t : ℝ, 0 ≤ t → prevalence (v t) ≤ 1 / (1 + t)

/-- An exact-arithmetic threshold certificate: all principal minors of `I - τ A` are
nonnegative, certifying positive semidefiniteness and hence `τ λ₁(A) ≤ 1` for `τ ≥ 0`.
For a graph with an edge, this is equivalent to `τ ≤ 1 / λ₁(A)`. -/
def BelowThresholdCertificate {N : ℕ} (G : SimpleGraph (Fin N)) (τ : ℚ) : Prop :=
  0 ≤ τ ∧
    let B : Matrix (Fin N) (Fin N) ℚ := 1 - τ • adjacency G ℚ
    ∀ s : Finset (Fin N),
      0 ≤ (B.submatrix (fun i : s => (i : Fin N)) (fun i : s => (i : Fin N))).det

/-- A finite graph, a certified rational rate, and a rational time with a validated prevalence
interval. The lower endpoint has to exceed the complete-graph bound in exact arithmetic. -/
def CertifiedCounterexample : Prop :=
  ∃ (N : ℕ) (G : SimpleGraph (Fin N)) (τ t₀ lo hi : ℚ),
    0 < N ∧ 0 < t₀ ∧ BelowThresholdCertificate G τ ∧ 1 / (1 + t₀) < lo ∧
    (∃ v : ℝ → Fin N → ℝ, IsAllInfectedSolution (adjacency G ℝ) (τ : ℝ) v) ∧
    (∀ v : ℝ → Fin N → ℝ, IsAllInfectedSolution (adjacency G ℝ) (τ : ℝ) v →
      prevalence (v (t₀ : ℝ)) ∈ Set.Icc (lo : ℝ) (hi : ℝ))

/-- Prove the threshold bound for all graphs, or give a certified counterexample. -/
theorem statement : ThresholdBound ∨ CertifiedCounterexample := by
  sorry

end Bio.nimfa_sis_decay_complete_graph_bound
