import Mathlib

/-!
# Statement: `n`-site sequential distributive phosphorylation attains `2n - 1` steady states
# (`n` hyperbolic sinks and `n - 1` hyperbolic saddles of Morse index `1`)

The sequential distributive `n`-site phosphorylation/dephosphorylation network with kinase `E`
and phosphatase `F` has `3n + 3` species ordered as
`(E, F, S₀, ES₀, FS₁, S₁, ES₁, FS₂, S₂, …, ES_{n-1}, FS_n, S_n)`
and `6n` elementary mass-action reactions:

* `S_j + E ⇌ ES_j → S_{j+1} + E`      (rates `k1 j`, `k2 j`, `k3 j`),
* `S_{j+1} + F ⇌ FS_{j+1} → S_j + F`  (rates `l1 j`, `l2 j`, `l3 j`),

for `j = 0, …, n - 1`, with three conserved totals `(E_tot, F_tot, S_tot)`.
-/

open Finset Matrix

namespace Bio.n_site_phosphorylation_2n_1_steady_states

/-! ## Species indices -/

/-- Index of the free kinase `E`. -/
def idxE {n : ℕ} : Fin (3 * n + 3) := ⟨0, by omega⟩
/-- Index of the free phosphatase `F`. -/
def idxF {n : ℕ} : Fin (3 * n + 3) := ⟨1, by omega⟩
/-- Index of the substrate phosphoform `S_i`, `0 ≤ i ≤ n`. -/
def idxS {n : ℕ} (i : Fin (n + 1)) : Fin (3 * n + 3) := ⟨3 * i + 2, by omega⟩
/-- Index of the unphosphorylated substrate `S₀`. -/
def idxS0 {n : ℕ} : Fin (3 * n + 3) := idxS 0
/-- Index of the complex `ES_j`, `0 ≤ j ≤ n - 1`. -/
def idxC {n : ℕ} (j : Fin n) : Fin (3 * n + 3) := ⟨3 * j + 3, by omega⟩
/-- Index of the complex `FS_{j+1}`, `0 ≤ j ≤ n - 1`. -/
def idxD {n : ℕ} (j : Fin n) : Fin (3 * n + 3) := ⟨3 * j + 4, by omega⟩

/-! ## Rate constants, stoichiometric matrix, and mass-action vector field -/

/-- The `6n` strictly positive rational rate constants of the network. -/
structure RateConstants (n : ℕ) where
  /-- `S_j + E → ES_j` -/
  k1 : Fin n → ℚ
  /-- `ES_j → S_j + E` -/
  k2 : Fin n → ℚ
  /-- `ES_j → S_{j+1} + E` -/
  k3 : Fin n → ℚ
  /-- `S_{j+1} + F → FS_{j+1}` -/
  l1 : Fin n → ℚ
  /-- `FS_{j+1} → S_{j+1} + F` -/
  l2 : Fin n → ℚ
  /-- `FS_{j+1} → S_j + F` -/
  l3 : Fin n → ℚ
  k1_pos : ∀ j, 0 < k1 j
  k2_pos : ∀ j, 0 < k2 j
  k3_pos : ∀ j, 0 < k3 j
  l1_pos : ∀ j, 0 < l1 j
  l2_pos : ∀ j, 0 < l2 j
  l3_pos : ∀ j, 0 < l3 j

/-- The six types of elementary reactions attached to each site. -/
inductive ReactionKind
  | bindE
  | unbindE
  | catE
  | bindF
  | unbindF
  | catF
  deriving DecidableEq

instance : Fintype ReactionKind where
  elems := {.bindE, .unbindE, .catE, .bindF, .unbindF, .catF}
  complete x := by cases x <;> decide

/-- The `6n` reactions of the `n`-site network. -/
abbrev Reaction (n : ℕ) := Fin n × ReactionKind

/-- Stoichiometric coefficients of the reactant complex of a reaction. -/
def reactant {n : ℕ} : Reaction n → Fin (3 * n + 3) → ℕ
  | (j, .bindE) => Pi.single (idxS j.castSucc) 1 + Pi.single idxE 1
  | (j, .unbindE) => Pi.single (idxC j) 1
  | (j, .catE) => Pi.single (idxC j) 1
  | (j, .bindF) => Pi.single (idxS j.succ) 1 + Pi.single idxF 1
  | (j, .unbindF) => Pi.single (idxD j) 1
  | (j, .catF) => Pi.single (idxD j) 1

/-- Stoichiometric coefficients of the product complex of a reaction. -/
def product {n : ℕ} : Reaction n → Fin (3 * n + 3) → ℕ
  | (j, .bindE) => Pi.single (idxC j) 1
  | (j, .unbindE) => Pi.single (idxS j.castSucc) 1 + Pi.single idxE 1
  | (j, .catE) => Pi.single (idxS j.succ) 1 + Pi.single idxE 1
  | (j, .bindF) => Pi.single (idxD j) 1
  | (j, .unbindF) => Pi.single (idxS j.succ) 1 + Pi.single idxF 1
  | (j, .catF) => Pi.single (idxS j.castSucc) 1 + Pi.single idxF 1

/-- The rate constant of each reaction. -/
def RateConstants.rate {n : ℕ} (κ : RateConstants n) : Reaction n → ℚ
  | (j, .bindE) => κ.k1 j
  | (j, .unbindE) => κ.k2 j
  | (j, .catE) => κ.k3 j
  | (j, .bindF) => κ.l1 j
  | (j, .unbindF) => κ.l2 j
  | (j, .catF) => κ.l3 j

/-- The stoichiometric matrix: column `r` is `product r - reactant r`. -/
def stoich (n : ℕ) : Matrix (Fin (3 * n + 3)) (Reaction n) ℝ :=
  fun i r => (product r i : ℝ) - (reactant r i : ℝ)

/-- Mass-action reaction rates `κ_r ∏ᵢ xᵢ ^ (reactant r i)`. -/
def reactionRate {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (r : Reaction n) : ℝ :=
  (κ.rate r : ℝ) * ∏ i, x i ^ reactant r i

/-- The mass-action vector field `ẋ = S · r(κ, x)` of the network. -/
def odeRHS {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) : Fin (3 * n + 3) → ℝ :=
  stoich n *ᵥ reactionRate κ x

/-! ## Conservation laws, reduced ODE, and reduced Jacobian spectrum -/

/-- The conservation map: total kinase, total phosphatase, total substrate. -/
def Z (n : ℕ) : (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin 3 → ℝ) where
  toFun x :=
    ![x idxE + ∑ j, x (idxC j),
      x idxF + ∑ j, x (idxD j),
      ∑ i, x (idxS i) + ∑ j, x (idxC j) + ∑ j, x (idxD j)]
  map_add' x y := by
    ext i; fin_cases i <;> simp [sum_add_distrib] <;> ring
  map_smul' c x := by
    ext i; fin_cases i <;> simp [mul_sum, mul_add]

/-- The projection onto the last `3n` coordinates `z = (c₀, d₁, s₁, …, c_{n-1}, d_n, s_n)`. -/
def P (n : ℕ) : (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ) where
  toFun x k := x ⟨k + 3, by omega⟩
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- Reduced index of `c_j = [ES_j]`. -/
def zC {n : ℕ} (j : Fin n) : Fin (3 * n) := ⟨3 * j, by omega⟩
/-- Reduced index of `d_{j+1} = [FS_{j+1}]`. -/
def zD {n : ℕ} (j : Fin n) : Fin (3 * n) := ⟨3 * j + 1, by omega⟩
/-- Reduced index of `s_{j+1} = [S_{j+1}]`. -/
def zS {n : ℕ} (j : Fin n) : Fin (3 * n) := ⟨3 * j + 2, by omega⟩

/-- Recover the full state from the reduced coordinates `z` and the conserved totals `ω`. -/
def lift {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) : Fin (3 * n + 3) → ℝ := fun i =>
  if h0 : i.val = 0 then ω 0 - ∑ j, z (zC j)
  else if h1 : i.val = 1 then ω 1 - ∑ j, z (zD j)
  else if h2 : i.val = 2 then ω 2 - ∑ j, (z (zC j) + z (zD j) + z (zS j))
  else z ⟨i.val - 3, by omega⟩

/-- The reduced mass-action ODE on the stoichiometric compatibility class with totals `ω`. -/
def reducedODE {n : ℕ} (κ : RateConstants n) (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    Fin (3 * n) → ℝ :=
  P n (odeRHS κ (lift ω z))

/-- The complexified characteristic polynomial of the `3n`-dimensional reduced Jacobian at `P n x`. -/
noncomputable def reducedCharpoly {n : ℕ} (κ : RateConstants n)
    (ω : Fin 3 → ℝ) (x : Fin (3 * n + 3) → ℝ) : Polynomial ℂ :=
  (LinearMap.charpoly
    (fderiv ℝ (reducedODE κ ω) (P n x) :
      (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ))).map (algebraMap ℝ ℂ)

/-! ## Formal statement -/

/-- For every integer `n ≥ 1`, there exist strictly positive rational rate constants `κ` such that
in the stoichiometric compatibility class `(E_tot, F_tot, S_tot) = (1, 1, 2)`, the `n`-site
sequential distributive phosphorylation network has exactly `2n - 1` positive steady states, all
nondegenerate (in both reduced and coordinate-free stoichiometric-subspace senses): `n` hyperbolic
sinks (all `3n` eigenvalues in `{Re z < 0}`) and `n - 1` hyperbolic saddles of Morse index `1`
(`3n - 1` eigenvalues in `{Re z < 0}` and a unique simple positive real eigenvalue). -/
theorem statement :
    ∀ n : ℕ, 1 ≤ n →
      ∃ (κ : RateConstants n) (S_sink S_saddle : Finset (Fin (3 * n + 3) → ℝ)),
        Disjoint S_sink S_saddle ∧
        (S_sink.card = n ∧ S_saddle.card = n - 1) ∧
        (∀ x, x ∈ S_sink ∪ S_saddle ↔
          (∀ i, 0 < x i) ∧ odeRHS κ x = 0 ∧ Z n x = ![1, 1, 2]) ∧
        (∀ x ∈ S_sink ∪ S_saddle,
          IsUnit (fderiv ℝ (reducedODE κ ![1, 1, 2]) (P n x)) ∧
          LinearMap.ker (fderiv ℝ (odeRHS κ) x :
              (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ)) ⊓
            LinearMap.range (stoich n).mulVecLin = ⊥) ∧
        (∀ x ∈ S_sink,
          (reducedCharpoly κ ![1, 1, 2] x).roots.card = 3 * n ∧
          ∀ z ∈ (reducedCharpoly κ ![1, 1, 2] x).roots, z.re < 0) ∧
        (∀ x ∈ S_saddle,
          (reducedCharpoly κ ![1, 1, 2] x).roots.card = 3 * n ∧
          ((reducedCharpoly κ ![1, 1, 2] x).roots.filter fun z => z.re < 0).card = 3 * n - 1 ∧
          ∃ lam : ℝ, 0 < lam ∧
            (reducedCharpoly κ ![1, 1, 2] x).roots.filter (fun z => 0 ≤ z.re) = {(lam : ℂ)}) := by
  sorry

end Bio.n_site_phosphorylation_2n_1_steady_states
