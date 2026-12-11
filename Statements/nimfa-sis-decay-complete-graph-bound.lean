import Mathlib

/-!
Formal statement of the biology problem `nimfa-sis-decay-complete-graph-bound`.

The NIMFA SIS system on a graph `G` with adjacency matrix `A` and effective
infection rate `τ` is `v_i' = -v_i + τ (1 - v_i) ∑_j a_ij v_j`.  The average
prevalence is `y(t) = (1/N) ∑_i v_i(t)`.  The statement below is the core
content of Persoons–Sensi–Prasse–Van Mieghem Conjecture 1: at the threshold
`τ = 1/λ_1(A)`, from the all-infected state, `y(t) ≤ 1/(1+t)` for every graph.
-/

open scoped BigOperators

namespace Bio

variable {N : ℕ}

/-- The adjacency matrix of a simple graph on `Fin N`, over `ℝ`. -/
noncomputable def adjMat (G : SimpleGraph (Fin N)) [DecidableRel G.Adj] :
    Matrix (Fin N) (Fin N) ℝ :=
  G.adjMatrix ℝ

/-- The adjacency matrix of a simple graph is symmetric. -/
lemma adjMat_isSymm (G : SimpleGraph (Fin N)) [DecidableRel G.Adj] :
    (adjMat G).IsSymm := by
  ext i j
  simp [adjMat, SimpleGraph.adjMatrix_apply, G.adj_comm]

/-- The largest eigenvalue of a real symmetric matrix. -/
noncomputable def lambda1 (A : Matrix (Fin N) (Fin N) ℝ) (hA : A.IsSymm) : ℝ :=
  sSup (Set.range fun i => (Matrix.isHermitian_iff_isSymm.mpr hA).eigenvalues i)

/-- `v` is the solution of the NIMFA SIS system on `G` with effective infection
rate `τ`, started from the all-infected state `v(0) = 1`. -/
def IsNimfaSolution (G : SimpleGraph (Fin N)) [DecidableRel G.Adj] (τ : ℝ)
    (v : ℝ → Fin N → ℝ) : Prop :=
  (∀ i, v 0 i = 1) ∧
    ∀ t i, HasDerivAt (fun s => v s i)
      (-(v t i) + τ * (1 - v t i) * ∑ j, (adjMat G) i j * v t j) t

/-- The average prevalence `y(t) = (1/N) ∑_i v_i(t)`. -/
noncomputable def y (v : ℝ → Fin N → ℝ) (t : ℝ) : ℝ :=
  (1 / (N : ℝ)) * ∑ i, v t i

/-- Persoons–Sensi–Prasse–Van Mieghem Conjecture 1, core inequality: at the
threshold `τ = 1/λ_1(A)`, the average prevalence from the all-infected state is
at most `1/(1+t)` on the square lattice of graphs (every finite graph). -/
theorem nimfa_sis_decay_complete_graph_bound.statement :
    ∀ (N : ℕ) (_hN : 0 < N) (G : SimpleGraph (Fin N)) [DecidableRel G.Adj]
      (_hlam : 0 < lambda1 (adjMat G) (adjMat_isSymm G))
      (v : ℝ → Fin N → ℝ),
      IsNimfaSolution G (1 / lambda1 (adjMat G) (adjMat_isSymm G)) v →
      ∀ t : ℝ, 0 ≤ t → y v t ≤ 1 / (1 + t) := by
  sorry

end Bio
