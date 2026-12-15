import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Matrix.Basic

/-!
Formal statement of the biology problem nimfa-sis-decay-complete-graph-bound (accepted partial progress:
complete bipartite graphs K_{a, b}, including all stars K_{1, m}):
Network SIS epidemics (NIMFA): is the complete graph at threshold the slowest possible decay, y(t) ≤ 1/(1+t)?
https://lefttosolve.com/biology/p/nimfa-sis-decay-complete-graph-bound

In the N-Intertwined Mean-Field Approximation (NIMFA) of SIS epidemics on a graph G with adjacency
matrix A (curing rate 1, effective infection rate τ):
  v_i'(t) = -v_i(t) + τ * (1 - v_i(t)) * ∑ j, A i j * v_j(t),
  y(t) = (1 / N) * ∑ i, v_i(t),
with epidemic threshold τ_c^(1)(G) = 1 / λ_1(A) and all-infected initial state v_i(0) = 1.

Persoons–Sensi–Prasse–Van Mieghem (Phys. Rev. E 109, 034308, 2024; Conjecture 1) conjecture
y(t; G, 1/λ_1(A), u) ≤ 1/(1+t) for all graphs G and all t ≥ 0.
The problem specification explicitly accepts a Lean proof for a named non-regular class
("e.g. stars, paths, complete bipartite graphs").

We state the theorem for all complete bipartite graphs K_{a, b} (a ≥ 1, b ≥ 1), including all
stars K_{1, m}: the largest eigenvalue (spectral radius) of the adjacency matrix A of K_{a, b}
is λ_1(A) = √(a * b), and every forward solution of the full (a + b)-dimensional NIMFA ODE at
threshold τ = 1 / λ_1(A) from the all-infected state satisfies y(t) ≤ 1 / (1 + t) for all t ≥ 0.
-/

open BigOperators

namespace Bio.nimfa_sis_decay_complete_graph_bound

/-- Adjacency matrix of the complete bipartite graph K_{a, b} on Fin (a + b):
vertices i with i.val < a form part A, and vertices with a ≤ i.val form part B. -/
def completeBipartiteAdj (a b : ℕ) : Matrix (Fin (a + b)) (Fin (a + b)) ℝ :=
  fun i j =>
    if (i.val < a ∧ a ≤ j.val) ∨ (a ≤ i.val ∧ j.val < a) then 1 else 0

/-- Characterization of the largest eigenvalue λ₁ of a nonnegative symmetric adjacency matrix A:
λ₁ > 0, there is a strictly positive eigenvector x with A x = λ₁ x, and the Rayleigh quotient
satisfies xᵀ A x ≤ λ₁ xᵀ x for every vector x. -/
def IsLargestEigenvalue {N : ℕ} (A : Matrix (Fin N) (Fin N) ℝ) (lam1 : ℝ) : Prop :=
  0 < lam1 ∧
  (∃ x : Fin N → ℝ, (∀ i, 0 < x i) ∧ ∀ i, ∑ j, A i j * x j = lam1 * x i) ∧
  (∀ x : Fin N → ℝ, ∑ i, x i * (∑ j, A i j * x j) ≤ lam1 * ∑ i, (x i) ^ 2)

/-- A forward solution of the N-dimensional NIMFA SIS ODE at infection rate τ starting from
the all-infected state v_i(0) = 1. -/
def IsNimfaSolution {N : ℕ} (A : Matrix (Fin N) (Fin N) ℝ) (τ : ℝ)
    (v : ℝ → Fin N → ℝ) : Prop :=
  (∀ i, v 0 i = 1) ∧
  ∀ t : ℝ, 0 ≤ t → ∀ i : Fin N,
    HasDerivWithinAt (fun s => v s i)
      (-v t i + τ * (1 - v t i) * ∑ j, A i j * v t j) (Set.Ici 0) t

/-- Average infection prevalence y(t) = (1 / N) ∑_i v_i(t). -/
noncomputable def prevalence {N : ℕ} (v : Fin N → ℝ) : ℝ :=
  (∑ i : Fin N, v i) / (N : ℝ)

/-- For every complete bipartite graph K_{a, b} (a ≥ 1, b ≥ 1, including all stars K_{1, m}),
its largest adjacency eigenvalue is λ₁ = √(a * b), and every forward solution of the NIMFA ODE
at threshold τ = 1 / λ₁ from the all-infected state satisfies y(t) ≤ 1 / (1 + t) for all t ≥ 0. -/
theorem statement :
    ∀ (a b : ℕ), 0 < a → 0 < b →
      let A := completeBipartiteAdj a b
      let lam1 := Real.sqrt ((a : ℝ) * (b : ℝ))
      IsLargestEigenvalue A lam1 ∧
      ∀ (v : ℝ → Fin (a + b) → ℝ), IsNimfaSolution A (1 / lam1) v →
        ∀ t : ℝ, 0 ≤ t → prevalence (v t) ≤ 1 / (1 + t) := by
  sorry

end Bio.nimfa_sis_decay_complete_graph_bound
