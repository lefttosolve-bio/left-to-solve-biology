import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Finset.Sort
import Mathlib.Analysis.Calculus.LocalExtr.Rolle

namespace Bio.feliu_helmer_one_reversible_reaction_three_steady_states

theorem statement {n : ℕ} (a b : Fin n → ℕ) (κ c : Fin n → ℝ)
    (hneq : ∀ i, a i≠b i) (hκ : ∀ i, 0<κ i) (hc : ∀ i, 0<c i)
    (l r : ℝ) (hl : 0<l) (hr : 0<r) (T : Finset (Fin n → ℝ))
    (hT : ∀ X∈T, (∀ i, 0<X i) ∧ ∀ i, ((b i:ℝ)-(a i:ℝ)) *
      (l*(∏ j, X j^(a j))-r*(∏ j, X j^(b j))) - c i*X i+κ i=0) :
    T.card≤3 := by
  sorry

end Bio.feliu_helmer_one_reversible_reaction_three_steady_states
