import Mathlib
import Statements.«n-site-phosphorylation-2n-1-steady-states»

/-!
# Proof of `n`-site sequential distributive phosphorylation multistability (`2n - 1` steady states:
# `n` hyperbolic sinks and `n - 1` hyperbolic saddles of Morse index `1`)

Self-contained single-file proof of `Bio.n_site_phosphorylation_2n_1_steady_states.statement`
for `lefttosolve-bio/left-to-solve-biology`, using only standard axioms
`[propext, Classical.choice, Quot.sound]`.
-/

namespace Bio.n_site_phosphorylation_2n_1_steady_states

section Mod_Network
open Finset Matrix
/-! ## Index lemmas -/

theorem species_cases {n : ℕ} (i : Fin (3 * n + 3)) :
    i = idxE ∨ i = idxF ∨ i = idxS0 ∨ ∃ j : Fin n, i = idxC j ∨ i = idxD j ∨ i = idxS j.succ := by
  obtain ⟨i, hi⟩ := i
  simp only [idxE, idxF, idxS0, idxS, idxC, idxD, Fin.mk.injEq, Fin.val_succ, Fin.val_zero]
  by_cases h : i < 3
  · omega
  · refine Or.inr (Or.inr (Or.inr ⟨⟨(i - 3) / 3, by omega⟩, ?_⟩))
    simp only
    omega

theorem z_cases {n : ℕ} (k : Fin (3 * n)) : ∃ j : Fin n, k = zC j ∨ k = zD j ∨ k = zS j := by
  obtain ⟨k, hk⟩ := k
  refine ⟨⟨k / 3, by omega⟩, ?_⟩
  simp only [zC, zD, zS, Fin.mk.injEq]
  omega

@[simp] theorem P_zC {n : ℕ} (x : Fin (3 * n + 3) → ℝ) (j : Fin n) : P n x (zC j) = x (idxC j) := rfl
@[simp] theorem P_zD {n : ℕ} (x : Fin (3 * n + 3) → ℝ) (j : Fin n) : P n x (zD j) = x (idxD j) := rfl
@[simp] theorem P_zS {n : ℕ} (x : Fin (3 * n + 3) → ℝ) (j : Fin n) : P n x (zS j) = x (idxS j.succ) := rfl

@[simp] theorem lift_E {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    lift ω z idxE = ω 0 - ∑ j, z (zC j) := rfl
@[simp] theorem lift_F {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    lift ω z idxF = ω 1 - ∑ j, z (zD j) := rfl
@[simp] theorem lift_S0 {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    lift ω z idxS0 = ω 2 - ∑ j, (z (zC j) + z (zD j) + z (zS j)) := rfl
@[simp] theorem lift_S_zero {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    lift ω z (idxS 0) = ω 2 - ∑ j, (z (zC j) + z (zD j) + z (zS j)) := rfl
@[simp] theorem lift_C {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) (j : Fin n) :
    lift ω z (idxC j) = z (zC j) := by
  simp [lift, idxC, zC]
@[simp] theorem lift_D {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) (j : Fin n) :
    lift ω z (idxD j) = z (zD j) := by
  simp [lift, idxD, zD]
@[simp] theorem lift_S_succ {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) (j : Fin n) :
    lift ω z (idxS j.succ) = z (zS j) := by
  have h1 : 3 * ((j : ℕ) + 1) + 2 - 3 = 3 * j + 2 := by omega
  simp [lift, idxS, zS, h1]

/-- `lift ω z` has reduced coordinates `z`. -/
theorem P_lift {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) : P n (lift ω z) = z := by
  ext k
  obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k <;> simp

/-- `lift ω z` has conserved totals `ω`. -/
theorem Z_lift {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) : Z n (lift ω z) = ω := by
  ext i
  fin_cases i <;> simp [Z, Fin.sum_univ_succ (n := n), sum_add_distrib]
  ring

/-- Every state is recovered from its reduced coordinates and its conserved totals. -/
theorem lift_Z_P {n : ℕ} (x : Fin (3 * n + 3) → ℝ) : lift (Z n x) (P n x) = x := by
  ext i
  obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i
  · simp [Z]
  · simp [Z]
  · simp [Z, Fin.sum_univ_succ (n := n), sum_add_distrib, idxS0]
    ring
  all_goals simp

/-! ## Explicit form of the mass-action vector field -/

theorem sum_reactionKind (f : ReactionKind → ℝ) :
    ∑ k, f k = f .bindE + f .unbindE + f .catE + f .bindF + f .unbindF + f .catF := by
  have : (univ : Finset ReactionKind) =
    {.bindE, .unbindE, .catE, .bindF, .unbindF, .catF} := rfl
  rw [this]
  simp [add_assoc]

theorem prod_pow_single {ι : Type*} [Fintype ι] [DecidableEq ι] (x : ι → ℝ) (a : ι) :
    ∏ i, x i ^ (Pi.single a 1 : ι → ℕ) i = x a := by
  rw [prod_eq_single a]
  · simp
  · intro b _ hb
    simp [Pi.single_eq_of_ne hb]
  · simp

theorem prod_pow_single_add {ι : Type*} [Fintype ι] [DecidableEq ι] (x : ι → ℝ) (a b : ι) :
    ∏ i, x i ^ (Pi.single a 1 + Pi.single b 1 : ι → ℕ) i = x a * x b := by
  simp only [Pi.add_apply, pow_add, prod_mul_distrib, prod_pow_single]

/-- The indicator (real valued) of a species. -/
def ind {n : ℕ} (a i : Fin (3 * n + 3)) : ℝ := if i = a then 1 else 0

theorem cast_single {n : ℕ} (a i : Fin (3 * n + 3)) :
    (((Pi.single a 1 : Fin (3 * n + 3) → ℕ) i : ℕ) : ℝ) = ind a i := by
  by_cases h : i = a
  · subst h; simp [ind]
  · simp [ind, h]

/-- The product `S · c`, one site at a time. -/
theorem stoich_mulVec_apply {n : ℕ} (c : Reaction n → ℝ) (i : Fin (3 * n + 3)) :
    (stoich n *ᵥ c) i = ∑ j : Fin n,
      ((c (j, .bindE) - c (j, .unbindE)) *
          (ind (idxC j) i - ind (idxS j.castSucc) i - ind idxE i) +
        c (j, .catE) * (ind (idxS j.succ) i + ind idxE i - ind (idxC j) i) +
        (c (j, .bindF) - c (j, .unbindF)) *
          (ind (idxD j) i - ind (idxS j.succ) i - ind idxF i) +
        c (j, .catF) * (ind (idxS j.castSucc) i + ind idxF i - ind (idxD j) i)) := by
  simp only [mulVec, dotProduct, Fintype.sum_prod_type]
  refine sum_congr rfl fun j _ => ?_
  rw [sum_reactionKind]
  simp only [stoich, reactant, product, Pi.add_apply, Nat.cast_add, cast_single]
  ring

/-- The mass-action vector field, one site at a time. -/
theorem odeRHS_apply {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (i : Fin (3 * n + 3)) :
    odeRHS κ x i = ∑ j : Fin n,
      ((κ.k1 j * (x (idxS j.castSucc) * x idxE) - κ.k2 j * x (idxC j)) *
          (ind (idxC j) i - ind (idxS j.castSucc) i - ind idxE i) +
        κ.k3 j * x (idxC j) * (ind (idxS j.succ) i + ind idxE i - ind (idxC j) i) +
        (κ.l1 j * (x (idxS j.succ) * x idxF) - κ.l2 j * x (idxD j)) *
          (ind (idxD j) i - ind (idxS j.succ) i - ind idxF i) +
        κ.l3 j * x (idxD j) * (ind (idxS j.castSucc) i + ind idxF i - ind (idxD j) i)) := by
  rw [odeRHS, stoich_mulVec_apply]
  simp only [reactionRate, reactant, RateConstants.rate, prod_pow_single_add, prod_pow_single]

theorem idxC_inj {n : ℕ} {j j' : Fin n} : idxC j = idxC j' ↔ j = j' := by
  simp [idxC, Fin.ext_iff]
theorem idxD_inj {n : ℕ} {j j' : Fin n} : idxD j = idxD j' ↔ j = j' := by
  simp [idxD, Fin.ext_iff]
theorem idxS_inj {n : ℕ} {i i' : Fin (n + 1)} : idxS i = idxS i' ↔ i = i' := by
  simp [idxS, Fin.ext_iff]

theorem C_ne_S {n : ℕ} (j : Fin n) (i : Fin (n + 1)) : idxC j ≠ idxS i := by
  simp only [idxC, idxS, ne_eq, Fin.mk.injEq]; omega
theorem D_ne_S {n : ℕ} (j : Fin n) (i : Fin (n + 1)) : idxD j ≠ idxS i := by
  simp only [idxD, idxS, ne_eq, Fin.mk.injEq]; omega
theorem C_ne_D {n : ℕ} (j j' : Fin n) : idxC j ≠ idxD j' := by
  simp only [idxC, idxD, ne_eq, Fin.mk.injEq]; omega
theorem C_ne_E {n : ℕ} (j : Fin n) : idxC j ≠ idxE := by
  simp only [idxC, idxE, ne_eq, Fin.mk.injEq]; omega
theorem C_ne_F {n : ℕ} (j : Fin n) : idxC j ≠ idxF := by
  simp only [idxC, idxF, ne_eq, Fin.mk.injEq]; omega
theorem D_ne_E {n : ℕ} (j : Fin n) : idxD j ≠ idxE := by
  simp only [idxD, idxE, ne_eq, Fin.mk.injEq]; omega
theorem D_ne_F {n : ℕ} (j : Fin n) : idxD j ≠ idxF := by
  simp only [idxD, idxF, ne_eq, Fin.mk.injEq]; omega
theorem S_ne_E {n : ℕ} (i : Fin (n + 1)) : idxS i ≠ idxE := by
  simp only [idxS, idxE, ne_eq, Fin.mk.injEq]; omega
theorem S_ne_F {n : ℕ} (i : Fin (n + 1)) : idxS i ≠ idxF := by
  simp only [idxS, idxF, ne_eq, Fin.mk.injEq]; omega
theorem E_ne_F {n : ℕ} : (idxE : Fin (3 * n + 3)) ≠ idxF := by
  simp [idxE, idxF]

/-! ## The functions `g^{(c)}, g^{(r)}, g^{(d)}` and the factorization `P F_ode = T G` -/

/-- `g^{(c)}_j = k_{1,j} e s_j - (k_{2,j} + k_{3,j}) c_j`. -/
def gC {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (j : Fin n) : ℝ :=
  κ.k1 j * (x idxE * x (idxS j.castSucc)) - (κ.k2 j + κ.k3 j) * x (idxC j)
/-- `g^{(r)}_j = k_{3,j} c_j - ℓ_{3,j} d_{j+1}`. -/
def gR {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (j : Fin n) : ℝ :=
  κ.k3 j * x (idxC j) - κ.l3 j * x (idxD j)
/-- `g^{(d)}_j = ℓ_{1,j} f s_{j+1} - (ℓ_{2,j} + ℓ_{3,j}) d_{j+1}`. -/
def gD {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (j : Fin n) : ℝ :=
  κ.l1 j * (x idxF * x (idxS j.succ)) - (κ.l2 j + κ.l3 j) * x (idxD j)

/-- Site (block) number of a reduced index. -/
def blk {n : ℕ} (k : Fin (3 * n)) : Fin n := ⟨k / 3, by omega⟩

@[simp] theorem blk_zC {n : ℕ} (j : Fin n) : blk (zC j) = j := by simp [blk, zC]
@[simp] theorem blk_zD {n : ℕ} (j : Fin n) : blk (zD j) = j := by ext; simp [blk, zD]; omega
@[simp] theorem blk_zS {n : ℕ} (j : Fin n) : blk (zS j) = j := by ext; simp [blk, zS]; omega

/-- Assemble a vector of `ℝ^{3n}` from its three families of components. -/
def assemble {n : ℕ} (a b c : Fin n → ℝ) (k : Fin (3 * n)) : ℝ :=
  if k.val % 3 = 0 then a (blk k) else if k.val % 3 = 1 then b (blk k) else c (blk k)

@[simp] theorem assemble_zC {n : ℕ} (a b c : Fin n → ℝ) (j : Fin n) : assemble a b c (zC j) = a j := by
  have : (zC j).val % 3 = 0 := by simp [zC]
  simp [assemble, this]
@[simp] theorem assemble_zD {n : ℕ} (a b c : Fin n → ℝ) (j : Fin n) : assemble a b c (zD j) = b j := by
  have : (zD j).val % 3 = 1 := by simp only [zD]; omega
  simp [assemble, this]
@[simp] theorem assemble_zS {n : ℕ} (a b c : Fin n → ℝ) (j : Fin n) : assemble a b c (zS j) = c j := by
  have : (zS j).val % 3 = 2 := by simp only [zS]; omega
  simp [assemble, this]

/-- The stacked vector `G = (g^{(c)}_0, g^{(r)}_0, g^{(d)}_0, …)`. -/
def G {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) : Fin (3 * n) → ℝ :=
  assemble (gC κ x) (gR κ x) (gD κ x)

/-- Diagonal `3 × 3` block of `T`. -/
def Tdiag : Matrix (Fin 3) (Fin 3) ℝ := !![1, 0, 0; 0, 0, 1; 0, 1, -1]
/-- Superdiagonal `3 × 3` block of `T`. -/
def Tsup : Matrix (Fin 3) (Fin 3) ℝ := !![0, 0, 0; 0, 0, 0; -1, -1, 0]

/-- The constant block upper-triangular matrix `T`. -/
def T (n : ℕ) : Matrix (Fin (3 * n)) (Fin (3 * n)) ℝ := fun a b =>
  if a.val / 3 = b.val / 3 then
    Tdiag ⟨a.val % 3, Nat.mod_lt _ (by norm_num)⟩ ⟨b.val % 3, Nat.mod_lt _ (by norm_num)⟩
  else if a.val / 3 + 1 = b.val / 3 then
    Tsup ⟨a.val % 3, Nat.mod_lt _ (by norm_num)⟩ ⟨b.val % 3, Nat.mod_lt _ (by norm_num)⟩
  else 0

/-- `Fin n × Fin 3 ≃ Fin (3n)`, `(j, r) ↦ 3j + r`. -/
def zEquiv (n : ℕ) : Fin n × Fin 3 ≃ Fin (3 * n) where
  toFun p := ⟨3 * p.1 + p.2, by omega⟩
  invFun k := (blk k, ⟨k.val % 3, Nat.mod_lt _ (by norm_num)⟩)
  left_inv p := by
    obtain ⟨j, r⟩ := p
    ext
    · simp [blk]; omega
    · simp
  right_inv k := by
    ext; simp [blk]; omega

@[simp] theorem zEquiv_zero {n : ℕ} (j : Fin n) : zEquiv n (j, 0) = zC j := rfl
@[simp] theorem zEquiv_one {n : ℕ} (j : Fin n) : zEquiv n (j, 1) = zD j := rfl
@[simp] theorem zEquiv_two {n : ℕ} (j : Fin n) : zEquiv n (j, 2) = zS j := rfl

theorem sum_z {n : ℕ} (f : Fin (3 * n) → ℝ) : ∑ k, f k = ∑ j, (f (zC j) + f (zD j) + f (zS j)) := by
  rw [← (zEquiv n).sum_comp, Fintype.sum_prod_type]
  simp [Fin.sum_univ_three]

section Tentries

theorem T_CC {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zC j) (zC j') = if j = j' then 1 else 0 := by
  simp [T, zC, Tdiag, Tsup, Fin.ext_iff]
theorem T_CD {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zC j) (zD j') = 0 := by
  have h2 : (3 * (j' : ℕ) + 1) / 3 = j' := by omega
  have h3 : (3 * (j' : ℕ) + 1) % 3 = 1 := by omega
  simp [T, zC, zD, Tdiag, Tsup, h2, h3]
theorem T_CS {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zC j) (zS j') = 0 := by
  have h2 : (3 * (j' : ℕ) + 2) / 3 = j' := by omega
  have h3 : (3 * (j' : ℕ) + 2) % 3 = 2 := by omega
  simp [T, zC, zS, Tdiag, Tsup, h2, h3]
theorem T_DC {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zD j) (zC j') = 0 := by
  have h2 : (3 * (j : ℕ) + 1) / 3 = j := by omega
  have h3 : (3 * (j : ℕ) + 1) % 3 = 1 := by omega
  simp [T, zC, zD, Tdiag, Tsup, h2, h3]
theorem T_DD {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zD j) (zD j') = 0 := by
  have h2 : ∀ j : Fin n, (3 * (j : ℕ) + 1) / 3 = j := by intro j; omega
  have h3 : ∀ j : Fin n, (3 * (j : ℕ) + 1) % 3 = 1 := by intro j; omega
  simp [T, zD, Tdiag, Tsup, h2, h3]
theorem T_DS {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zD j) (zS j') = if j = j' then 1 else 0 := by
  have h2 : (3 * (j : ℕ) + 1) / 3 = j := by omega
  have h3 : (3 * (j : ℕ) + 1) % 3 = 1 := by omega
  have h4 : (3 * (j' : ℕ) + 2) / 3 = j' := by omega
  have h5 : (3 * (j' : ℕ) + 2) % 3 = 2 := by omega
  simp [T, zD, zS, Tdiag, Tsup, h2, h3, h4, h5, Fin.ext_iff]
theorem T_SC {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zS j) (zC j') = if j.val + 1 = j'.val then -1 else 0 := by
  have h2 : (3 * (j : ℕ) + 2) / 3 = j := by omega
  have h3 : (3 * (j : ℕ) + 2) % 3 = 2 := by omega
  by_cases h : (j : ℕ) = j'
  · obtain rfl : j = j' := Fin.ext h
    simp [T, zS, zC, Tdiag, h2, h3]
  · simp [T, zS, zC, Tsup, h2, h3, h]
theorem T_SD {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zS j) (zD j') =
    (if j = j' then 1 else 0) + if j.val + 1 = j'.val then -1 else 0 := by
  have h2 : (3 * (j : ℕ) + 2) / 3 = j := by omega
  have h3 : (3 * (j : ℕ) + 2) % 3 = 2 := by omega
  have h4 : (3 * (j' : ℕ) + 1) / 3 = j' := by omega
  have h5 : (3 * (j' : ℕ) + 1) % 3 = 1 := by omega
  by_cases h : (j : ℕ) = j'
  · obtain rfl : j = j' := Fin.ext h
    simp [T, zS, zD, Tdiag, h2, h3, h4, h5]
  · simp [T, zS, zD, Tsup, h2, h3, h4, h5, h, Fin.ext_iff]
theorem T_SS {n : ℕ} (j : Fin n) (j' : Fin n) : T n (zS j) (zS j') = if j = j' then -1 else 0 := by
  have h2 : ∀ j : Fin n, (3 * (j : ℕ) + 2) / 3 = j := by intro j; omega
  have h3 : ∀ j : Fin n, (3 * (j : ℕ) + 2) % 3 = 2 := by intro j; omega
  simp [T, zS, Tdiag, Tsup, h2, h3, Fin.ext_iff]

end Tentries

theorem T_mulVec_zC {n : ℕ} (g : Fin (3 * n) → ℝ) (j : Fin n) : (T n *ᵥ g) (zC j) = g (zC j) := by
  simp [mulVec, dotProduct, sum_z, T_CC, T_CD, T_CS]

theorem T_mulVec_zD {n : ℕ} (g : Fin (3 * n) → ℝ) (j : Fin n) : (T n *ᵥ g) (zD j) = g (zS j) := by
  simp [mulVec, dotProduct, sum_z, T_DC, T_DD, T_DS]

theorem T_mulVec_zS {n : ℕ} (g : Fin (3 * n) → ℝ) (j : Fin n) :
    (T n *ᵥ g) (zS j) = g (zD j) - g (zS j) -
      ∑ j' : Fin n, if j.val + 1 = j'.val then g (zC j') + g (zD j') else 0 := by
  simp only [mulVec, dotProduct, sum_z, T_SC, T_SD, T_SS]
  have : ∀ j' : Fin n, ((if j.val + 1 = j'.val then (-1 : ℝ) else 0) * g (zC j') +
      ((if j = j' then 1 else 0) + if j.val + 1 = j'.val then -1 else 0) * g (zD j') +
      (if j = j' then -1 else 0) * g (zS j')) =
      (if j = j' then g (zD j') - g (zS j') else 0) -
        (if j.val + 1 = j'.val then g (zC j') + g (zD j') else 0) := by
    intro j'
    split_ifs <;> ring
  simp only [this, sum_sub_distrib]
  simp

theorem castSucc_eq_zero_iff_val {n : ℕ} (j : Fin n) : (0 : Fin (n + 1)) = j.castSucc ↔ j.val = 0 := by
  simp [Fin.ext_iff, eq_comm]

/-- `ċ_j = g^{(c)}_j`. -/
theorem odeRHS_C {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (j : Fin n) :
    odeRHS κ x (idxC j) = gC κ x j := by
  rw [odeRHS_apply, sum_eq_single j]
  · simp [ind, C_ne_S, C_ne_E, C_ne_F, C_ne_D, gC]; ring
  · intro j' _ hj
    simp [ind, C_ne_S, C_ne_E, C_ne_F, C_ne_D, idxC_inj, hj.symm]
  · simp

/-- `ḋ_{j+1} = g^{(d)}_j`. -/
theorem odeRHS_D {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (j : Fin n) :
    odeRHS κ x (idxD j) = gD κ x j := by
  rw [odeRHS_apply, sum_eq_single j]
  · simp [ind, D_ne_S, D_ne_E, D_ne_F, (C_ne_D _ _).symm, gD]; ring
  · intro j' _ hj
    simp [ind, D_ne_S, D_ne_E, D_ne_F, (C_ne_D _ _).symm, idxD_inj, hj.symm]
  · simp

/-- `ṡ_{j+1} = g^{(r)}_j - g^{(d)}_j - g^{(c)}_{j+1} - g^{(r)}_{j+1}` (last two absent for `j=n-1`). -/
theorem odeRHS_S_succ {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (j : Fin n) :
    odeRHS κ x (idxS j.succ) = gR κ x j - gD κ x j -
      ∑ j' : Fin n, if j.val + 1 = j'.val then gC κ x j' + gR κ x j' else 0 := by
  have : gR κ x j - gD κ x j = ∑ j' : Fin n, if j = j' then gR κ x j' - gD κ x j' else 0 := by simp
  rw [odeRHS_apply, this, ← sum_sub_distrib]
  refine sum_congr rfl fun j' _ => ?_
  have h1 : (j.succ = j'.castSucc) ↔ j.val + 1 = j'.val := by simp [Fin.ext_iff]
  simp only [ind, (C_ne_S _ _).symm, (D_ne_S _ _).symm, S_ne_E, S_ne_F, idxS_inj, Fin.succ_inj, h1]
  split_ifs <;> simp [gC, gR, gD] <;> ring

/-- `ṡ_0 = -g^{(c)}_0 - g^{(r)}_0`. -/
theorem odeRHS_S_zero {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    odeRHS κ x idxS0 = - ∑ j : Fin n, if j.val = 0 then gC κ x j + gR κ x j else 0 := by
  rw [odeRHS_apply, ← sum_neg_distrib]
  refine sum_congr rfl fun j' _ => ?_
  simp only [ind, idxS0, (C_ne_S _ _).symm, (D_ne_S _ _).symm, S_ne_E, S_ne_F, idxS_inj,
    castSucc_eq_zero_iff_val, (Fin.succ_ne_zero _).symm, if_false]
  split_ifs
  · simp [gC, gR]; ring
  · simp

/-- `ė = - ∑ ċ_j`. -/
theorem odeRHS_E {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    odeRHS κ x idxE = - ∑ j : Fin n, gC κ x j := by
  rw [odeRHS_apply, ← sum_neg_distrib]
  refine sum_congr rfl fun j' _ => ?_
  simp [ind, (C_ne_E _).symm, (D_ne_E _).symm, (S_ne_E _).symm, E_ne_F, gC]
  ring

/-- `ḟ = - ∑ ḋ_{j+1}`. -/
theorem odeRHS_F {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    odeRHS κ x idxF = - ∑ j : Fin n, gD κ x j := by
  rw [odeRHS_apply, ← sum_neg_distrib]
  refine sum_congr rfl fun j' _ => ?_
  simp [ind, (C_ne_F _).symm, (D_ne_F _).symm, (S_ne_F _).symm, E_ne_F.symm, gD]
  ring

/-- **Factorization** `P F_ode(x) = T G(x)`. -/
theorem P_odeRHS {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    P n (odeRHS κ x) = T n *ᵥ G κ x := by
  ext k
  obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
  · rw [P_zC, odeRHS_C, T_mulVec_zC, G, assemble_zC]
  · rw [P_zD, odeRHS_D, T_mulVec_zD, G, assemble_zS]
  · rw [P_zS, odeRHS_S_succ, T_mulVec_zS]
    simp [G]

/-! ## The stoichiometric subspace is `ker Z` -/

/-- Every reaction vector is annihilated by the conservation laws. -/
theorem Z_stoich_col {n : ℕ} (r : Reaction n) : Z n ((stoich n).col r) = 0 := by
  obtain ⟨j, r⟩ := r
  ext i
  cases r <;> fin_cases i <;>
    simp [Z, Matrix.col, stoich, reactant, product, cast_single, ind, C_ne_S, C_ne_E, C_ne_F, C_ne_D,
      D_ne_S, D_ne_E, D_ne_F, S_ne_E, S_ne_F, E_ne_F, (C_ne_S _ _).symm, (C_ne_E _).symm,
      (C_ne_F _).symm, (C_ne_D _ _).symm, (D_ne_S _ _).symm, (D_ne_E _).symm, (D_ne_F _).symm,
      (S_ne_E _).symm, (S_ne_F _).symm, E_ne_F.symm, idxC_inj, idxD_inj, idxS_inj]

theorem Z_stoich_mulVec {n : ℕ} (c : Reaction n → ℝ) : Z n (stoich n *ᵥ c) = 0 := by
  have : stoich n *ᵥ c = ∑ r, c r • (stoich n).col r := by
    ext i; simp [mulVec, dotProduct, Matrix.col, mul_comm]
  rw [this, map_sum]
  simp [Z_stoich_col]

/-- **Conservation laws**: `Z F_ode(x) = 0`. -/
theorem Z_odeRHS {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) : Z n (odeRHS κ x) = 0 :=
  Z_stoich_mulVec _

/-- Every vector of `ker Z` is a combination of reaction vectors. -/
theorem exists_stoich_of_Z_eq_zero {n : ℕ} (w : Fin (3 * n + 3) → ℝ) (hw : Z n w = 0) :
    ∃ c : Reaction n → ℝ, stoich n *ᵥ c = w := by
  let F : ℕ → ℝ := fun k =>
    if h : k < n then w (idxS (Fin.succ ⟨k, h⟩)) + w (idxC ⟨k, h⟩) + w (idxD ⟨k, h⟩) else 0
  let A : ℕ → ℝ := fun k => - w idxS0 - ∑ i ∈ range k, F i
  have hF : ∀ j : Fin n, F j = w (idxS j.succ) + w (idxC j) + w (idxD j) := by
    intro j
    have : (⟨(j : ℕ), j.isLt⟩ : Fin n) = j := rfl
    simp only [F, j.isLt, dif_pos, this]
  have hA : ∀ j : Fin n, A (j + 1) = A j - (w (idxS j.succ) + w (idxC j) + w (idxD j)) := by
    intro j
    simp only [A, sum_range_succ, hF]
    ring
  have hAn : A n = 0 := by
    have h2 := congrFun hw 2
    simp only [Z, LinearMap.coe_mk, AddHom.coe_mk, Pi.zero_apply, Fin.sum_univ_succ (n := n)] at h2
    have h2' : w idxS0 + ∑ i : Fin n, w (idxS i.succ) + ∑ j, w (idxC j) + ∑ j, w (idxD j) = 0 := h2
    simp only [A, sum_range, hF, sum_add_distrib]
    linarith
  let c : Reaction n → ℝ := fun r => match r with
    | (j, .bindE) => A j
    | (_, .unbindE) => 0
    | (j, .catE) => A j - w (idxC j)
    | (j, .bindF) => w (idxD j)
    | (_, .unbindF) => 0
    | (_, .catF) => 0
  refine ⟨c, ?_⟩
  rw [← lift_Z_P (stoich n *ᵥ c), ← lift_Z_P w, Z_stoich_mulVec, hw]
  congr 1
  ext k
  obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
  · rw [P_zC, P_zC, stoich_mulVec_apply, sum_eq_single j]
    · simp [ind, C_ne_S, C_ne_E, C_ne_F, C_ne_D, c]
    · intro j' _ hj
      simp [ind, C_ne_S, C_ne_E, C_ne_F, C_ne_D, idxC_inj, hj.symm]
    · simp
  · rw [P_zD, P_zD, stoich_mulVec_apply, sum_eq_single j]
    · simp [ind, D_ne_S, D_ne_E, D_ne_F, (C_ne_D _ _).symm, c]
    · intro j' _ hj
      simp [ind, D_ne_S, D_ne_E, D_ne_F, (C_ne_D _ _).symm, idxD_inj, hj.symm]
    · simp
  · rw [P_zS, P_zS, stoich_mulVec_apply]
    have h1 : ∀ j' : Fin n, (j.succ = j'.castSucc) ↔ j.val + 1 = j'.val := by
      intro j'; simp [Fin.ext_iff]
    have h2 : ∀ j' : Fin n, ((c (j', .bindE) - c (j', .unbindE)) *
          (ind (idxC j') (idxS j.succ) - ind (idxS j'.castSucc) (idxS j.succ)
            - ind idxE (idxS j.succ)) +
        c (j', .catE) * (ind (idxS j'.succ) (idxS j.succ) + ind idxE (idxS j.succ)
            - ind (idxC j') (idxS j.succ)) +
        (c (j', .bindF) - c (j', .unbindF)) *
          (ind (idxD j') (idxS j.succ) - ind (idxS j'.succ) (idxS j.succ)
            - ind idxF (idxS j.succ)) +
        c (j', .catF) * (ind (idxS j'.castSucc) (idxS j.succ) + ind idxF (idxS j.succ)
            - ind (idxD j') (idxS j.succ))) =
        (if j = j' then A j' - w (idxC j') - w (idxD j') else 0) -
          (if j.val + 1 = j'.val then A (j.val + 1) else 0) := by
      intro j'
      simp only [ind, (C_ne_S _ _).symm, (D_ne_S _ _).symm, S_ne_E, S_ne_F, idxS_inj,
        Fin.succ_inj, h1, c]
      split_ifs with h3 h4 <;> simp_all [sub_eq_add_neg]
    simp only [h2, sum_sub_distrib]
    have h3 : (∑ j' : Fin n, if j.val + 1 = j'.val then A (j.val + 1) else 0) = A (j.val + 1) := by
      by_cases hj : j.val + 1 < n
      · rw [sum_eq_single ⟨j.val + 1, hj⟩]
        · simp
        · intro b _ hb
          rw [if_neg]
          intro h
          exact hb (Fin.ext h.symm)
        · simp
      · have : j.val + 1 = n := by omega
        rw [this, hAn]
        simp
    rw [h3, hA]
    simp
    ring

/-- **The stoichiometric subspace `im S` equals `ker Z`.** Hence the reduced coordinates `z = P x`
together with the totals `Z x` genuinely parametrize the stoichiometric compatibility classes. -/
theorem range_stoich_eq_ker_Z (n : ℕ) :
    LinearMap.range (stoich n).mulVecLin = LinearMap.ker (Z n) := by
  ext w
  simp only [LinearMap.mem_range, mulVecLin_apply, LinearMap.mem_ker]
  constructor
  · rintro ⟨c, rfl⟩
    exact Z_stoich_mulVec c
  · exact exists_stoich_of_Z_eq_zero w

/-- `ker Z` is linearly isomorphic to `ℝ^{3n}` through the reduced coordinates. -/
def kerZEquiv (n : ℕ) : LinearMap.ker (Z n) ≃ₗ[ℝ] (Fin (3 * n) → ℝ) where
  toFun w := P n w
  invFun z := ⟨lift 0 z, by rw [LinearMap.mem_ker, Z_lift]⟩
  map_add' _ _ := by simp
  map_smul' _ _ := by simp
  left_inv w := by
    ext1
    have h := lift_Z_P w.1
    rw [LinearMap.mem_ker.mp w.2] at h
    exact h
  right_inv z := P_lift 0 z

/-- The stoichiometric matrix has rank `3n`. -/
theorem rank_stoich (n : ℕ) : (stoich n).rank = 3 * n := by
  rw [Matrix.rank, range_stoich_eq_ker_Z, (kerZEquiv n).finrank_eq]
  simp

/-! ## The determinant of `T` -/

/-- The row permutation exchanging, inside every block, the second and the third row. -/
def swapPerm (n : ℕ) : Equiv.Perm (Fin (3 * n)) :=
  (zEquiv n).permCongr (Equiv.prodCongrRight fun _ => Equiv.swap (1 : Fin 3) 2)

theorem sign_swapPerm (n : ℕ) : Equiv.Perm.sign (swapPerm n) = (-1) ^ n := by
  rw [swapPerm, Equiv.Perm.sign_permCongr, Equiv.Perm.sign_prodCongrRight]
  simp [Equiv.Perm.sign_swap (show (1 : Fin 3) ≠ 2 by decide)]

theorem swapPerm_zC {n : ℕ} (j : Fin n) : swapPerm n (zC j) = zC j := by
  rw [← zEquiv_zero, swapPerm, Equiv.permCongr_apply, Equiv.symm_apply_apply]
  rfl
theorem swapPerm_zD {n : ℕ} (j : Fin n) : swapPerm n (zD j) = zS j := by
  rw [← zEquiv_one, swapPerm, Equiv.permCongr_apply, Equiv.symm_apply_apply]
  rfl
theorem swapPerm_zS {n : ℕ} (j : Fin n) : swapPerm n (zS j) = zD j := by
  rw [← zEquiv_two, swapPerm, Equiv.permCongr_apply, Equiv.symm_apply_apply]
  rfl

/-- `det T = (-1)^n`. -/
theorem det_T (n : ℕ) : (T n).det = (-1) ^ n := by
  have h1 := Matrix.det_permute (swapPerm n) (T n)
  have h2 : ((T n).submatrix (swapPerm n) id).det = 1 := by
    rw [Matrix.det_of_isUpperTriangular]
    · refine prod_eq_one fun k _ => ?_
      obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
      · simp [swapPerm_zC, T_CC]
      · simp [swapPerm_zD, T_SD]
      · simp [swapPerm_zS, T_DS]
    · intro a b hab
      change b < a at hab
      obtain ⟨j, rfl | rfl | rfl⟩ := z_cases a <;> obtain ⟨j', rfl | rfl | rfl⟩ := z_cases b <;>
        simp only [zC, zD, zS, Fin.mk_lt_mk] at hab <;>
        simp only [submatrix_apply, id, swapPerm_zC, swapPerm_zD, swapPerm_zS, T_CC, T_CD, T_CS,
          T_DC, T_DD, T_DS, T_SC, T_SD, T_SS, Fin.ext_iff]
      all_goals
        first
        | rfl
        | (rw [if_neg (by omega), if_neg (by omega)]; simp)
        | rw [if_neg (by omega)]
  rw [h2, sign_swapPerm] at h1
  have h3 : ((-1 : ℝ) ^ n) * (-1) ^ n = 1 := by
    rw [← mul_pow]; simp
  push_cast at h1
  calc (T n).det = ((-1 : ℝ) ^ n * (-1) ^ n) * (T n).det := by rw [h3, one_mul]
    _ = (-1) ^ n := by rw [mul_assoc, ← h1, mul_one]

/-! ## The explicit dyadic rational parameters -/

/-- `α_i = t^{4n - 4ni + 2i²}` with `t = 1/16`. -/
def alphaQ (n i : ℕ) : ℚ := (1 / 16 : ℚ) ^ (4 * n - 4 * n * i + 2 * i ^ 2 : ℤ)
/-- `β_j = t^{-4nj + 2j²}` with `t = 1/16`. -/
def betaQ (n j : ℕ) : ℚ := (1 / 16 : ℚ) ^ (-(4 * n * j) + 2 * j ^ 2 : ℤ)
/-- `γ_j = β_j (1 - t^{2j}/4)` with `t = 1/16`. -/
def gammaQ (n j : ℕ) : ℚ := betaQ n j * (1 - 1 / 4 * (1 / 16 : ℚ) ^ (2 * j))

theorem alphaQ_pos (n i : ℕ) : 0 < alphaQ n i := by unfold alphaQ; positivity
theorem betaQ_pos (n j : ℕ) : 0 < betaQ n j := by unfold betaQ; positivity
theorem quarter_pow_le (j : ℕ) : 1 / 4 * (1 / 16 : ℚ) ^ (2 * j) ≤ 1 / 4 := by
  have : (1 / 16 : ℚ) ^ (2 * j) ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  linarith
theorem gammaQ_pos (n j : ℕ) : 0 < gammaQ n j :=
  mul_pos (betaQ_pos n j) (by linarith [quarter_pow_le j])
theorem gammaQ_lt_betaQ (n j : ℕ) : gammaQ n j < betaQ n j := by
  have h : 0 < (1 / 16 : ℚ) ^ (2 * j) := by positivity
  have h2 := betaQ_pos n j
  unfold gammaQ
  nlinarith [mul_pos h2 h]

/-- The explicit strictly positive dyadic rational rate constants of Theorem 1. -/
def dyadicParams (n : ℕ) : RateConstants n where
  k1 j := 2 * betaQ n j * gammaQ n j / alphaQ n j
  k2 j := gammaQ n j
  k3 j := gammaQ n j
  l1 j := 2 * betaQ n j * gammaQ n j / alphaQ n (j + 1)
  l2 j := betaQ n j
  l3 j := betaQ n j
  k1_pos _ := div_pos (mul_pos (mul_pos two_pos (betaQ_pos _ _)) (gammaQ_pos _ _)) (alphaQ_pos _ _)
  k2_pos _ := gammaQ_pos _ _
  k3_pos _ := gammaQ_pos _ _
  l1_pos _ := div_pos (mul_pos (mul_pos two_pos (betaQ_pos _ _)) (gammaQ_pos _ _)) (alphaQ_pos _ _)
  l2_pos _ := betaQ_pos _ _
  l3_pos _ := betaQ_pos _ _
end Mod_Network

section Mod_Reduction

/-!
# Lemma 1: exact univariate reduction

The positive steady states in the compatibility class `(1, 1, 2)` are in bijection with the roots
of an explicit polynomial `Q` of degree `2n+1` in the open interval `(0, 1)`.
-/

open Finset Matrix



/-! ## Polynomials -/

/-- `∑_{i<m} a_i X^i`. -/
noncomputable def psum (a : ℕ → ℝ) (m : ℕ) : Polynomial ℝ :=
  ∑ i ∈ range m, Polynomial.C (a i) * Polynomial.X ^ i

/-- `A(u) = ∑_{i=0}^{n} α_i u^i`. -/
noncomputable def polyA (α : ℕ → ℝ) (n : ℕ) : Polynomial ℝ := psum α (n + 1)
/-- `B(u) = ∑_{j=0}^{n-1} β_j u^j`. -/
noncomputable def polyB (β : ℕ → ℝ) (n : ℕ) : Polynomial ℝ := psum β n
/-- `C(u) = ∑_{j=0}^{n-1} γ_j u^j`. -/
noncomputable def polyC (γ : ℕ → ℝ) (n : ℕ) : Polynomial ℝ := psum γ n

/-- The steady-state polynomial
`Q = 2u (C-B)(uC-B) - (u-1) [A (uC-B) + u (C-B)(B+C)]`. -/
noncomputable def polyQ (α β γ : ℕ → ℝ) (n : ℕ) : Polynomial ℝ :=
  2 * Polynomial.X * (polyC γ n - polyB β n) * (Polynomial.X * polyC γ n - polyB β n) -
    (Polynomial.X - 1) *
      (polyA α n * (Polynomial.X * polyC γ n - polyB β n) +
        Polynomial.X * (polyC γ n - polyB β n) * (polyB β n + polyC γ n))

theorem eval_psum (a : ℕ → ℝ) (m : ℕ) (u : ℝ) :
    (psum a m).eval u = ∑ i ∈ range m, a i * u ^ i := by
  simp [psum, Polynomial.eval_finsetSum]

theorem eval_polyQ (α β γ : ℕ → ℝ) (n : ℕ) (u : ℝ) :
    (polyQ α β γ n).eval u =
      2 * u * ((polyC γ n).eval u - (polyB β n).eval u) *
          (u * (polyC γ n).eval u - (polyB β n).eval u) -
        (u - 1) *
          ((polyA α n).eval u * (u * (polyC γ n).eval u - (polyB β n).eval u) +
            u * ((polyC γ n).eval u - (polyB β n).eval u) *
              ((polyB β n).eval u + (polyC γ n).eval u)) := by
  simp [polyQ]

theorem psum_eval_pos {a : ℕ → ℝ} (ha : ∀ i, 0 < a i) {m : ℕ} (hm : 0 < m) {u : ℝ} (hu : 0 < u) :
    0 < (psum a m).eval u := by
  rw [eval_psum]
  exact sum_pos (fun i _ => mul_pos (ha i) (pow_pos hu i)) ⟨0, mem_range.mpr hm⟩

theorem psum_eval_lt {a b : ℕ → ℝ} (hab : ∀ i, a i < b i) {m : ℕ} (hm : 0 < m) {u : ℝ}
    (hu : 0 < u) : (psum a m).eval u < (psum b m).eval u := by
  rw [eval_psum, eval_psum]
  exact sum_lt_sum_of_nonempty ⟨0, mem_range.mpr hm⟩
    fun i _ => mul_lt_mul_of_pos_right (hab i) (pow_pos hu i)

/-! ## Toric parameters -/

/-- The toric parameters `α, β, γ` attached to a rate vector `κ`:
`β_j = α_j / K_j`, `γ_j = (k_{3,j}/ℓ_{3,j}) β_j`, `α_{j+1} = L_j γ_j`, with `K_j, L_j` the Michaelis
constants (all relations are written without denominators), together with `γ_j < β_j`. -/
structure ToricParams {n : ℕ} (κ : RateConstants n) (α β γ : ℕ → ℝ) : Prop where
  α_pos : ∀ i, 0 < α i
  β_pos : ∀ j, 0 < β j
  γ_pos : ∀ j, 0 < γ j
  γ_lt_β : ∀ j, γ j < β j
  hK : ∀ j : Fin n, (κ.k1 j : ℝ) * α j = (κ.k2 j + κ.k3 j) * β j
  hR : ∀ j : Fin n, (κ.k3 j : ℝ) * β j = κ.l3 j * γ j
  hL : ∀ j : Fin n, (κ.l1 j : ℝ) * α (j + 1) = (κ.l2 j + κ.l3 j) * γ j

/-- The explicit dyadic parameters, as real sequences. -/
noncomputable def alphaR (n i : ℕ) : ℝ := (alphaQ n i : ℝ)
/-- The explicit dyadic parameters, as real sequences. -/
noncomputable def betaR (n i : ℕ) : ℝ := (betaQ n i : ℝ)
/-- The explicit dyadic parameters, as real sequences. -/
noncomputable def gammaR (n i : ℕ) : ℝ := (gammaQ n i : ℝ)

theorem dyadic_toric (n : ℕ) :
    ToricParams (dyadicParams n) (alphaR n) (betaR n) (gammaR n) where
  α_pos i := by unfold alphaR; exact_mod_cast alphaQ_pos n i
  β_pos i := by unfold betaR; exact_mod_cast betaQ_pos n i
  γ_pos i := by unfold gammaR; exact_mod_cast gammaQ_pos n i
  γ_lt_β i := by unfold gammaR betaR; exact_mod_cast gammaQ_lt_betaQ n i
  hK j := by
    have h : (dyadicParams n).k1 j * alphaQ n j =
        ((dyadicParams n).k2 j + (dyadicParams n).k3 j) * betaQ n j := by
      have := (alphaQ_pos n j).ne'
      simp only [dyadicParams]
      field_simp
      ring
    unfold alphaR betaR
    exact_mod_cast h
  hR j := by
    have h : (dyadicParams n).k3 j * betaQ n j = (dyadicParams n).l3 j * gammaQ n j := by
      simp only [dyadicParams]
      ring
    unfold gammaR betaR
    exact_mod_cast h
  hL j := by
    have h : (dyadicParams n).l1 j * alphaQ n (j + 1) =
        ((dyadicParams n).l2 j + (dyadicParams n).l3 j) * gammaQ n j := by
      have := (alphaQ_pos n (j + 1)).ne'
      simp only [dyadicParams]
      field_simp
      ring
    unfold alphaR gammaR
    exact_mod_cast h

/-! ## The toric map `ψ` -/

/-- The toric parametrization
`ψ(u,e,y) = (e, e/u, α₀ y/e, β₀ y, γ₀ y, α₁ u y/e, …)` of the positive steady states. -/
noncomputable def psi {n : ℕ} (α β γ : ℕ → ℝ) (u e y : ℝ) : Fin (3 * n + 3) → ℝ := fun i =>
  if i.val = 0 then e
  else if i.val = 1 then e / u
  else if i.val % 3 = 2 then α (i.val / 3) * u ^ (i.val / 3) * y / e
  else if i.val % 3 = 0 then β (i.val / 3 - 1) * u ^ (i.val / 3 - 1) * y
  else γ (i.val / 3 - 1) * u ^ (i.val / 3 - 1) * y

section psi

@[simp] theorem psi_E {n : ℕ} (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (u : ℝ) (e : ℝ) (y : ℝ) : psi (n := n) α β γ u e y idxE = e := rfl
@[simp] theorem psi_F {n : ℕ} (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (u : ℝ) (e : ℝ) (y : ℝ) : psi (n := n) α β γ u e y idxF = e / u := rfl
@[simp] theorem psi_S {n : ℕ} (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (u : ℝ) (e : ℝ) (y : ℝ) (i : Fin (n + 1)) :
    psi α β γ u e y (idxS i) = α i * u ^ (i : ℕ) * y / e := by
  have h1 : (3 * (i : ℕ) + 2) % 3 = 2 := by omega
  have h2 : (3 * (i : ℕ) + 2) / 3 = i := by omega
  simp [psi, idxS, h1, h2]
@[simp] theorem psi_C {n : ℕ} (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (u : ℝ) (e : ℝ) (y : ℝ) (j : Fin n) : psi α β γ u e y (idxC j) = β j * u ^ (j : ℕ) * y := by
  simp [psi, idxC]
@[simp] theorem psi_D {n : ℕ} (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (u : ℝ) (e : ℝ) (y : ℝ) (j : Fin n) : psi α β γ u e y (idxD j) = γ j * u ^ (j : ℕ) * y := by
  have h1 : (3 * (j : ℕ) + 4) % 3 = 1 := by omega
  have h2 : (3 * (j : ℕ) + 4) / 3 - 1 = j := by omega
  simp [psi, idxD, h1, h2]

end psi

/-- The conservation laws along `ψ`, equation (4). -/
theorem Z_psi {n : ℕ} (α β γ : ℕ → ℝ) (u e y : ℝ) :
    Z n (psi α β γ u e y) =
      ![e + (polyB β n).eval u * y,
        e / u + (polyC γ n).eval u * y,
        (polyA α n).eval u * y / e + ((polyB β n).eval u + (polyC γ n).eval u) * y] := by
  have hB : ∑ j : Fin n, β j * u ^ (j : ℕ) * y = (polyB β n).eval u * y := by
    rw [polyB, eval_psum, sum_mul, Finset.sum_range]
  have hC : ∑ j : Fin n, γ j * u ^ (j : ℕ) * y = (polyC γ n).eval u * y := by
    rw [polyC, eval_psum, sum_mul, Finset.sum_range]
  have hA : ∑ i : Fin (n + 1), α i * u ^ (i : ℕ) * y / e = (polyA α n).eval u * y / e := by
    rw [polyA, eval_psum, sum_mul, sum_div, Finset.sum_range]
  simp only [Z, LinearMap.coe_mk, AddHom.coe_mk, psi_E, psi_F, psi_S, psi_C, psi_D, hA, hB, hC]
  congr 3
  ring

/-! ## Steady states are the zeros of `G`, i.e. the image of `ψ` -/

theorem det_T_ne_zero (n : ℕ) : (T n).det ≠ 0 := by
  rw [det_T]; exact pow_ne_zero _ (by norm_num)

theorem odeRHS_eq_zero_iff {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    odeRHS κ x = 0 ↔ G κ x = 0 := by
  constructor
  · intro h
    have h1 := P_odeRHS κ x
    rw [h, map_zero] at h1
    exact Matrix.eq_zero_of_mulVec_eq_zero (det_T_ne_zero n) h1.symm
  · intro h
    rw [← lift_Z_P (odeRHS κ x), Z_odeRHS, P_odeRHS, h, mulVec_zero,
      ← lift_Z_P (0 : Fin (3 * n + 3) → ℝ), map_zero, map_zero]

theorem G_eq_zero_iff {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    G κ x = 0 ↔ ∀ j, gC κ x j = 0 ∧ gR κ x j = 0 ∧ gD κ x j = 0 := by
  constructor
  · intro h j
    refine ⟨?_, ?_, ?_⟩
    · simpa [G] using congrFun h (zC j)
    · simpa [G] using congrFun h (zD j)
    · simpa [G] using congrFun h (zS j)
  · intro h
    ext k
    obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
    · simpa [G] using (h j).1
    · simpa [G] using (h j).2.1
    · simpa [G] using (h j).2.2


/-- `G ∘ ψ = 0`. -/
theorem G_psi {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) {u e y : ℝ} (hu : u ≠ 0) (he : e ≠ 0) :
    G κ (psi α β γ u e y) = 0 := by
  rw [G_eq_zero_iff]
  intro j
  refine ⟨?_, ?_, ?_⟩
  · simp only [gC, psi_E, psi_S, psi_C, Fin.val_castSucc]
    have h := hp.hK j
    field_simp
    linear_combination (u ^ (j : ℕ) * y) * h
  · simp only [gR, psi_C, psi_D]
    linear_combination (u ^ (j : ℕ) * y) * hp.hR j
  · simp only [gD, psi_F, psi_S, psi_D, Fin.val_succ]
    have h := hp.hL j
    rw [pow_succ]
    field_simp
    linear_combination (u ^ (j : ℕ) * y) * h

/-- Lemma 1 (1): every positive steady state is in the image of `ψ`. -/
theorem eq_psi_of_steady {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) {x : Fin (3 * n + 3) → ℝ}
    (hx : ∀ i, 0 < x i) (hG : G κ x = 0) :
    x = psi α β γ (x idxE / x idxF) (x idxE) (x idxE * x idxS0 / α 0) := by
  rw [G_eq_zero_iff] at hG
  set u := x idxE / x idxF with hu
  set e := x idxE with he
  set y := x idxE * x idxS0 / α 0 with hy
  have he0 : 0 < e := hx _
  have hf0 : 0 < x idxF := hx _
  have hα0 := hp.α_pos 0
  have huf : u * x idxF = e := by rw [hu]; field_simp
  -- propagation along one site
  have step : ∀ j : Fin n, x (idxS j.castSucc) = α j * u ^ (j : ℕ) * y / e →
      x (idxC j) = β j * u ^ (j : ℕ) * y ∧ x (idxD j) = γ j * u ^ (j : ℕ) * y ∧
        x (idxS j.succ) = α (j + 1) * u ^ ((j : ℕ) + 1) * y / e := by
    intro j hs
    obtain ⟨h1, h2, h3⟩ := hG j
    simp only [gC, gR, gD] at h1 h2 h3
    have k2 : (0 : ℝ) < κ.k2 j := by exact_mod_cast κ.k2_pos j
    have k3 : (0 : ℝ) < κ.k3 j := by exact_mod_cast κ.k3_pos j
    have l1 : (0 : ℝ) < κ.l1 j := by exact_mod_cast κ.l1_pos j
    have l3 : (0 : ℝ) < κ.l3 j := by exact_mod_cast κ.l3_pos j
    have hes : e * x (idxS j.castSucc) = α j * u ^ (j : ℕ) * y := by
      rw [hs]; field_simp
    have hc : x (idxC j) = β j * u ^ (j : ℕ) * y := by
      have : ((κ.k2 j : ℝ) + κ.k3 j) ≠ 0 := by positivity
      apply mul_left_cancel₀ this
      rw [← he, hes] at h1
      linear_combination (u ^ (j : ℕ) * y) * hp.hK j - h1
    have hd : x (idxD j) = γ j * u ^ (j : ℕ) * y := by
      apply mul_left_cancel₀ l3.ne'
      rw [hc] at h2
      linear_combination (u ^ (j : ℕ) * y) * hp.hR j - h2
    refine ⟨hc, hd, ?_⟩
    have hfs : x idxF * x (idxS j.succ) = α (j + 1) * u ^ (j : ℕ) * y := by
      apply mul_left_cancel₀ l1.ne'
      rw [hd] at h3
      linear_combination h3 - (u ^ (j : ℕ) * y) * hp.hL j
    rw [eq_div_iff he0.ne', ← huf, pow_succ]
    linear_combination u * hfs
  have hS : ∀ k : ℕ, ∀ hk : k < n + 1, x (idxS ⟨k, hk⟩) = α k * u ^ k * y / e := by
    intro k
    induction k with
    | zero =>
      intro hk
      have : x (idxS ⟨0, hk⟩) = x idxS0 := rfl
      rw [this, hy, ← he]
      field_simp
    | succ k ih =>
      intro hk
      have := (step ⟨k, by omega⟩ (ih (by omega))).2.2
      simpa using this
  ext i
  obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i
  · simp [he]
  · rw [psi_F, hu]; field_simp
  · rw [idxS0, psi_S]; exact hS 0 (by omega)
  · rw [psi_C]; exact (step j (hS j (by omega))).1
  · rw [psi_D]; exact (step j (hS j (by omega))).2.1
  · rw [psi_S]; exact hS (j + 1) (by omega)

/-! ## The bijection with the roots of `Q` in `(0,1)` -/

/-- `e(u) = u (C-B) / (uC-B)`. -/
noncomputable def eOf (β γ : ℕ → ℝ) (n : ℕ) (u : ℝ) : ℝ :=
  u * ((polyC γ n).eval u - (polyB β n).eval u) / (u * (polyC γ n).eval u - (polyB β n).eval u)
/-- `y(u) = (u-1) / (uC-B)`. -/
noncomputable def yOf (β γ : ℕ → ℝ) (n : ℕ) (u : ℝ) : ℝ :=
  (u - 1) / (u * (polyC γ n).eval u - (polyB β n).eval u)
/-- `x(u) = ψ(u, e(u), y(u))`. -/
noncomputable def xOf (α β γ : ℕ → ℝ) (n : ℕ) (u : ℝ) : Fin (3 * n + 3) → ℝ :=
  psi α β γ u (eOf β γ n u) (yOf β γ n u)

section signs

theorem CB_neg {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : 0 < u) : (polyC γ n).eval u - (polyB β n).eval u < 0 :=
  sub_neg.mpr (psum_eval_lt hp.γ_lt_β hn hu)

theorem uCB_neg {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : u ∈ Set.Ioo (0 : ℝ) 1) :
    u * (polyC γ n).eval u - (polyB β n).eval u < 0 := by
  have h1 := CB_neg hp hn hu.1
  have h2 : 0 < (polyC γ n).eval u := psum_eval_pos hp.γ_pos hn hu.1
  nlinarith [hu.2]

theorem eOf_pos {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : u ∈ Set.Ioo (0 : ℝ) 1) : 0 < eOf β γ n u :=
  div_pos_of_neg_of_neg (mul_neg_of_pos_of_neg hu.1 (CB_neg hp hn hu.1)) (uCB_neg hp hn hu)

theorem yOf_pos {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : u ∈ Set.Ioo (0 : ℝ) 1) : 0 < yOf β γ n u :=
  div_pos_of_neg_of_neg (by linarith [hu.2]) (uCB_neg hp hn hu)

end signs

theorem psi_pos {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) {u e y : ℝ} (hu : 0 < u) (he : 0 < e) (hy : 0 < y)
    (i : Fin (3 * n + 3)) : 0 < psi α β γ u e y i := by
  have hα := hp.α_pos
  have hβ := hp.β_pos
  have hγ := hp.γ_pos
  obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i
  · simpa using he
  · rw [psi_F]; positivity
  · rw [idxS0, psi_S]; have := hα (0 : Fin (n + 1)); positivity
  · rw [psi_C]; have := hβ j; positivity
  · rw [psi_D]; have := hγ j; positivity
  · rw [psi_S]; have := hα j.succ; positivity

/-- The set of positive steady states in the stoichiometric compatibility class of totals `ω`. -/
def positiveSteadyStates {n : ℕ} (κ : RateConstants n) (ω : Fin 3 → ℝ) : Set (Fin (3 * n + 3) → ℝ) :=
  {x | (∀ i, 0 < x i) ∧ odeRHS κ x = 0 ∧ Z n x = ω}

/-- The roots of `Q` in `(0,1)`. -/
def rootSet (α β γ : ℕ → ℝ) (n : ℕ) : Set ℝ :=
  {u | u ∈ Set.Ioo (0 : ℝ) 1 ∧ (polyQ α β γ n).eval u = 0}

theorem Z_xOf {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : u ∈ rootSet α β γ n) :
    Z n (xOf α β γ n u) = ![1, 1, 2] := by
  obtain ⟨hu, hQ⟩ := hu
  have h1 := (CB_neg hp hn hu.1).ne
  have h2 := (uCB_neg hp hn hu).ne
  have hu0 := hu.1.ne'
  rw [xOf, Z_psi]
  rw [eval_polyQ] at hQ
  simp only [eOf, yOf]
  set a := (polyA α n).eval u
  set b := (polyB β n).eval u
  set c := (polyC γ n).eval u
  have e1 : u * (c - b) / (u * c - b) + b * ((u - 1) / (u * c - b)) = 1 := by
    field_simp; ring
  have e2 : u * (c - b) / (u * c - b) / u + c * ((u - 1) / (u * c - b)) = 1 := by
    field_simp; ring
  have e3 : a * ((u - 1) / (u * c - b)) / (u * (c - b) / (u * c - b)) +
      (b + c) * ((u - 1) / (u * c - b)) = 2 := by
    field_simp
    linear_combination - hQ
  rw [e1, e2, e3]

/-- Lemma 1 (2), direction `roots → steady states`. -/
theorem xOf_mem {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : u ∈ rootSet α β γ n) :
    xOf α β γ n u ∈ positiveSteadyStates κ ![1, 1, 2] :=
  ⟨psi_pos hp hu.1.1 (eOf_pos hp hn hu.1) (yOf_pos hp hn hu.1),
    (odeRHS_eq_zero_iff _ _).mpr (G_psi hp hu.1.1.ne' (eOf_pos hp hn hu.1).ne'), Z_xOf hp hn hu⟩

/-- Lemma 1 (2), direction `steady states → roots`. -/
theorem mem_rootSet_of_steady {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n)
    {x : Fin (3 * n + 3) → ℝ} (hx : x ∈ positiveSteadyStates κ ![1, 1, 2]) :
    x idxE / x idxF ∈ rootSet α β γ n ∧ x = xOf α β γ n (x idxE / x idxF) := by
  obtain ⟨hpos, hode, hZ⟩ := hx
  have hx := eq_psi_of_steady hp hpos ((odeRHS_eq_zero_iff _ _).mp hode)
  have he : 0 < x idxE := hpos _
  have hu : 0 < x idxE / x idxF := div_pos he (hpos _)
  have hy : 0 < x idxE * x idxS0 / α 0 := div_pos (mul_pos he (hpos _)) (hp.α_pos 0)
  generalize x idxE / x idxF = u at *
  generalize x idxE * x idxS0 / α 0 = y at *
  generalize x idxE = e at *
  subst hx
  rw [Z_psi] at hZ
  have hcb := CB_neg hp hn hu
  have h0 : e + (polyB β n).eval u * y = 1 := by simpa using congrFun hZ 0
  have h1 : e / u + (polyC γ n).eval u * y = 1 := by simpa using congrFun hZ 1
  have h2 : (polyA α n).eval u * y / e + ((polyB β n).eval u + (polyC γ n).eval u) * y = 2 := by
    simpa using congrFun hZ 2
  have hQ := eval_polyQ α β γ n u
  simp only [rootSet, Set.mem_ofPred_eq, Set.mem_Ioo, xOf, eOf, yOf]
  rw [hQ]
  clear hQ hZ hode hpos
  set a := (polyA α n).eval u
  set b := (polyB β n).eval u
  set c := (polyC γ n).eval u
  have h1' : e + u * c * y = u := by
    field_simp at h1
    linear_combination h1
  have hy' : (u * c - b) * y = u - 1 := by linear_combination h1' - h0
  have he' : (u * c - b) * e = u * (c - b) := by
    linear_combination u * c * h0 - b * h1'
  have hΔ : u * c - b < 0 := by
    by_contra h
    push Not at h
    have h3 : 0 ≤ (u * c - b) * e := mul_nonneg h he.le
    have h4 : u * (c - b) < 0 := mul_neg_of_pos_of_neg hu hcb
    linarith
  have hu1 : u < 1 := by
    have := mul_neg_of_neg_of_pos hΔ hy
    linarith
  have ee : e = u * (c - b) / (u * c - b) := by
    rw [eq_div_iff hΔ.ne]; linear_combination he'
  have ey : y = (u - 1) / (u * c - b) := by
    rw [eq_div_iff hΔ.ne]; linear_combination hy'
  refine ⟨⟨⟨hu, hu1⟩, ?_⟩, ?_⟩
  · have h2' : a * y + (b + c) * y * e = 2 * e := by
      field_simp at h2
      linear_combination h2
    have e1 : 2 * u * (c - b) * (u * c - b) - (u - 1) * (a * (u * c - b) + u * (c - b) * (b + c)) =
        (u * c - b) ^ 2 * (2 * e - (a * y + (b + c) * y * e)) := by
      rw [← hy']
      linear_combination (-(2 * (u * c - b)) + (u * c - b) * y * (b + c)) * he'
    rw [e1, h2']
    ring
  · rw [← ee, ← ey]

theorem xOf_ratio {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ}
    (hu : u ∈ Set.Ioo (0 : ℝ) 1) : xOf α β γ n u idxE / xOf α β γ n u idxF = u := by
  have h1 := (eOf_pos hp hn hu).ne'
  rw [xOf, psi_E, psi_F]
  field_simp

/-- **Lemma 1.** `u ↦ x(u)` is a bijection from the roots of `Q` in `(0,1)` onto the positive steady
states in the compatibility class `(1,1,2)`. -/
theorem bijOn_xOf {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) :
    Set.BijOn (xOf α β γ n) (rootSet α β γ n) (positiveSteadyStates κ ![1, 1, 2]) := by
  refine ⟨fun u hu => xOf_mem hp hn hu, ?_, ?_⟩
  · intro u hu v hv h
    rw [← xOf_ratio hp hn hu.1, ← xOf_ratio hp hn hv.1]
    rw [h]
  · intro x hx
    obtain ⟨h1, h2⟩ := mem_rootSet_of_steady hp hn hx
    exact ⟨_, h1, h2.symm⟩
end Mod_Reduction

section Mod_SignDegree
open Finset

theorem natDegree_psum_le (a : ℕ → ℝ) (m : ℕ) : (psum a (m + 1)).natDegree ≤ m := by
  unfold psum
  refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun i hi => ?_
  exact (Polynomial.natDegree_C_mul_X_pow_le _ _).trans (by have := mem_range.mp hi; omega)

theorem coeff_psum (a : ℕ → ℝ) (m : ℕ) : (psum a (m + 1)).coeff m = a m := by
  simp [psum, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow]

section degree
open Polynomial


/-- `Q + u² A C` has degree at most `2n`. -/
theorem natDegree_lower (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (k : ℕ) :
    (polyQ α β γ (k + 1) + X ^ 2 * (polyA α (k + 1) * polyC γ (k + 1))).natDegree ≤
      2 * k + 2 := by
  have hA : (polyA α (k + 1)).natDegree ≤ k + 1 := natDegree_psum_le α (k + 1)
  have hB : (polyB β (k + 1)).natDegree ≤ k := natDegree_psum_le β k
  have hC : (polyC γ (k + 1)).natDegree ≤ k := natDegree_psum_le γ k
  unfold polyQ
  generalize polyA α (k + 1) = A at *
  generalize polyB β (k + 1) = B at *
  generalize polyC γ (k + 1) = G at *
  have hX : (X : ℝ[X]).natDegree ≤ 1 := natDegree_X_le
  have h1 : (G - B).natDegree ≤ k := natDegree_sub_le_of_le hC hB |>.trans (by simp)
  have h2 : (B + G).natDegree ≤ k := natDegree_add_le_of_degree_le hB hC
  have h3 : (X * G - B).natDegree ≤ k + 1 := by
    refine (natDegree_sub_le_of_le (natDegree_mul_le_of_le hX hC) hB).trans ?_
    simp; omega
  have h4 : (X - 1 : ℝ[X]).natDegree ≤ 1 := by
    refine (natDegree_sub_le_of_le hX (natDegree_one (R := ℝ)).le).trans ?_
    simp
  have e : 2 * X * (G - B) * (X * G - B) - (X - 1) * (A * (X * G - B) + X * (G - B) * (B + G)) +
      X ^ 2 * (A * G) =
      C 2 * (X * ((G - B) * (X * G - B))) + A * (X * G - B) + X * (A * B) -
        (X - 1) * (X * ((G - B) * (B + G))) := by
    rw [show (C 2 : ℝ[X]) = 2 from rfl]
    ring
  rw [e]
  have t1 : (C 2 * (X * ((G - B) * (X * G - B)))).natDegree ≤ 2 * k + 2 := by
    refine (natDegree_C_mul_le _ _).trans ?_
    exact (natDegree_mul_le_of_le hX (natDegree_mul_le_of_le h1 h3)).trans (by omega)
  have t2 : (A * (X * G - B)).natDegree ≤ 2 * k + 2 :=
    (natDegree_mul_le_of_le hA h3).trans (by omega)
  have t3 : (X * (A * B)).natDegree ≤ 2 * k + 2 :=
    (natDegree_mul_le_of_le hX (natDegree_mul_le_of_le hA hB)).trans (by omega)
  have t4 : ((X - 1) * (X * ((G - B) * (B + G)))).natDegree ≤ 2 * k + 2 :=
    (natDegree_mul_le_of_le h4 (natDegree_mul_le_of_le hX (natDegree_mul_le_of_le h1 h2))).trans
      (by omega)
  refine (natDegree_sub_le_of_le (natDegree_add_le_of_degree_le
    (natDegree_add_le_of_degree_le t1 t2) t3) t4).trans ?_
  simp

theorem coeff_top (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (k : ℕ) : (polyQ α β γ (k + 1)).coeff (2 * k + 3) = - (α (k + 1) * γ k) := by
  have hA : (polyA α (k + 1)).natDegree ≤ k + 1 := natDegree_psum_le α (k + 1)
  have hC : (polyC γ (k + 1)).natDegree ≤ k := natDegree_psum_le γ k
  have h0 : (polyQ α β γ (k + 1) + X ^ 2 * (polyA α (k + 1) * polyC γ (k + 1))).coeff
      (2 * k + 3) = 0 :=
    coeff_eq_zero_of_natDegree_lt ((natDegree_lower α β γ k).trans_lt (by omega))
  have h1 : (X ^ 2 * (polyA α (k + 1) * polyC γ (k + 1))).coeff (2 * k + 3) =
      α (k + 1) * γ k := by
    have e : 2 * k + 3 = (k + 1 + k) + 2 := by ring
    rw [e, coeff_X_pow_mul, coeff_mul_add_eq_of_natDegree_le hA hC]
    rw [polyA, polyC, coeff_psum, coeff_psum]
  rw [coeff_add, h1] at h0
  linarith

theorem natDegree_polyQ_le (α : ℕ → ℝ) (β : ℕ → ℝ) (γ : ℕ → ℝ) (k : ℕ) : (polyQ α β γ (k + 1)).natDegree ≤ 2 * k + 3 := by
  have hA : (polyA α (k + 1)).natDegree ≤ k + 1 := natDegree_psum_le α (k + 1)
  have hC : (polyC γ (k + 1)).natDegree ≤ k := natDegree_psum_le γ k
  have e : polyQ α β γ (k + 1) =
      (polyQ α β γ (k + 1) + X ^ 2 * (polyA α (k + 1) * polyC γ (k + 1))) -
        X ^ 2 * (polyA α (k + 1) * polyC γ (k + 1)) := by ring
  rw [e]
  have h1 : (X ^ 2 * (polyA α (k + 1) * polyC γ (k + 1))).natDegree ≤ 2 * k + 3 :=
    (natDegree_mul_le_of_le (natDegree_X_pow_le 2) (natDegree_mul_le_of_le hA hC)).trans
      (by omega)
  refine (natDegree_sub_le_of_le (natDegree_lower α β γ k) h1).trans ?_
  simp


/-- `deg Q = 2n + 1`. -/
theorem natDegree_polyQ {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (k : ℕ) (hα : α (k + 1) ≠ 0) (hγ : γ k ≠ 0) :
    (polyQ α β γ (k + 1)).natDegree = 2 * k + 3 := by
  refine le_antisymm (natDegree_polyQ_le α β γ k) (le_natDegree_of_ne_zero ?_)
  rw [coeff_top]
  exact neg_ne_zero.mpr (mul_ne_zero hα hγ)

theorem leadingCoeff_polyQ {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (k : ℕ) (hα : α (k + 1) ≠ 0) (hγ : γ k ≠ 0) :
    (polyQ α β γ (k + 1)).leadingCoeff = - (α (k + 1) * γ k) := by
  rw [leadingCoeff, natDegree_polyQ k hα hγ, coeff_top]

end degree

/-! ## Exact root count and simplicity -/

/-- A polynomial of degree at most `K + 2` with `K` distinct roots in `(0,1)`, a root in
`(-∞,0)` and a root in `(1,∞)` has no other root in `(0,1)`, and these roots are simple. -/
theorem simple_roots_of_count {Q : Polynomial ℝ} {K : ℕ} (hQ : Q ≠ 0) (hdeg : Q.natDegree ≤ K + 2)
    (r : Fin K → ℝ) (hr : Function.Injective r) (hr1 : ∀ k, r k ∈ Set.Ioo (0 : ℝ) 1)
    (hr0 : ∀ k, Q.eval (r k) = 0) {a b : ℝ} (ha : a < 0) (ha0 : Q.eval a = 0) (hb : 1 < b)
    (hb0 : Q.eval b = 0) :
    (∀ x ∈ Set.Ioo (0 : ℝ) 1, Q.eval x = 0 → ∃ k, r k = x) ∧
      ∀ k, Q.derivative.eval (r k) ≠ 0 := by
  classical
  let R : Finset ℝ := insert a (insert b (univ.image r))
  have hcard : R.card = K + 2 := by
    rw [card_insert_of_notMem, card_insert_of_notMem, card_image_of_injective _ hr]
    · simp
    · simp only [mem_image, mem_univ, true_and, not_exists]
      intro k h
      have := (hr1 k).2
      linarith
    · simp only [mem_insert, mem_image, mem_univ, true_and, not_or, not_exists]
      refine ⟨by linarith, fun k h => ?_⟩
      have := (hr1 k).1
      linarith
  have hsub : R ⊆ Q.roots.toFinset := by
    intro x hx
    rw [Multiset.mem_toFinset, Polynomial.mem_roots hQ, Polynomial.IsRoot.def]
    simp only [R, mem_insert, mem_image, mem_univ, true_and] at hx
    obtain rfl | rfl | ⟨k, rfl⟩ := hx
    · exact ha0
    · exact hb0
    · exact hr0 k
  have h1 : Q.roots.toFinset.card ≤ Q.roots.card := Multiset.toFinset_card_le _
  have h2 : Q.roots.card ≤ K + 2 := (Polynomial.card_roots' Q).trans hdeg
  have hR : R = Q.roots.toFinset := eq_of_subset_of_card_le hsub (by omega)
  have hnodup : Q.roots.Nodup := by
    rw [← Multiset.toFinset_card_eq_card_iff_nodup, ← hR]
    have := card_le_card hsub
    omega
  constructor
  · intro x hx h0
    have : x ∈ R := by
      rw [hR, Multiset.mem_toFinset, Polynomial.mem_roots hQ]
      exact h0
    simp only [R, mem_insert, mem_image, mem_univ, true_and] at this
    obtain rfl | rfl | ⟨k, hk⟩ := this
    · linarith [hx.1]
    · linarith [hx.2]
    · exact ⟨k, hk⟩
  · intro k hd
    have h3 : 1 < Q.rootMultiplicity (r k) :=
      (Polynomial.one_lt_rootMultiplicity_iff_isRoot hQ).mpr ⟨hr0 k, hd⟩
    have h4 := Multiset.nodup_iff_count_le_one.mp hnodup (r k)
    rw [Polynomial.count_roots] at h4
    omega
end Mod_SignDegree

section Mod_Nondegeneracy

/-!
# Lemma 4: the determinant of the reduced Jacobian

The Fréchet derivative of the reduced mass-action ODE at a positive steady state `x(u)` is computed
and its determinant is expressed through `Q'(u)`.

We also prove that invertibility of the reduced Jacobian is equivalent to the coordinate-free
statement that the Jacobian of the full `(3n+3)`-dimensional ODE is injective on the stoichiometric
subspace `im S`.
-/

open Finset Matrix



/-! ## The Fréchet derivative of the reduced ODE -/

/-- The differential of `G` at `x`, as an explicit linear map. -/
def dG {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ) where
  toFun w := assemble
    (fun j => κ.k1 j * (w idxE * x (idxS j.castSucc) + x idxE * w (idxS j.castSucc)) -
      (κ.k2 j + κ.k3 j) * w (idxC j))
    (fun j => κ.k3 j * w (idxC j) - κ.l3 j * w (idxD j))
    (fun j => κ.l1 j * (w idxF * x (idxS j.succ) + x idxF * w (idxS j.succ)) -
      (κ.l2 j + κ.l3 j) * w (idxD j))
  map_add' v w := by
    ext k
    obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k <;> simp <;> ring
  map_smul' c w := by
    ext k
    obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k <;> simp <;> ring

section dG

theorem dG_zC {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (w : Fin (3 * n + 3) → ℝ) (j : Fin n) : dG κ x w (zC j) =
    κ.k1 j * (w idxE * x (idxS j.castSucc) + x idxE * w (idxS j.castSucc)) -
      (κ.k2 j + κ.k3 j) * w (idxC j) := by
  simp only [dG, LinearMap.coe_mk, AddHom.coe_mk, assemble_zC]
theorem dG_zD {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (w : Fin (3 * n + 3) → ℝ) (j : Fin n) : dG κ x w (zD j) = κ.k3 j * w (idxC j) - κ.l3 j * w (idxD j) := by
  simp only [dG, LinearMap.coe_mk, AddHom.coe_mk, assemble_zD]
theorem dG_zS {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (w : Fin (3 * n + 3) → ℝ) (j : Fin n) : dG κ x w (zS j) =
    κ.l1 j * (w idxF * x (idxS j.succ) + x idxF * w (idxS j.succ)) -
      (κ.l2 j + κ.l3 j) * w (idxD j) := by
  simp only [dG, LinearMap.coe_mk, AddHom.coe_mk, assemble_zS]

end dG

theorem hasFDerivAt_G {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    HasFDerivAt (G κ) (LinearMap.toContinuousLinearMap (dG κ x)) x := by
  have hp : ∀ a : Fin (3 * n + 3), HasFDerivAt (fun x : Fin (3 * n + 3) → ℝ => x a)
      (ContinuousLinearMap.proj a : (Fin (3 * n + 3) → ℝ) →L[ℝ] ℝ) x := fun a =>
    hasFDerivAt_apply a x
  rw [hasFDerivAt_pi']
  intro k
  obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
  · have h := (((hp idxE).mul (hp (idxS j.castSucc))).const_mul (κ.k1 j : ℝ)).sub
      ((hp (idxC j)).const_mul ((κ.k2 j : ℝ) + κ.k3 j))
    have e : (fun x => G κ x (zC j)) = fun x : Fin (3 * n + 3) → ℝ => κ.k1 j * (x idxE * x (idxS j.castSucc)) -
        ((κ.k2 j : ℝ) + κ.k3 j) * x (idxC j) := by
      ext x; simp [G, gC]
    rw [e]
    refine h.congr_fderiv ?_
    ext w
    simp [dG_zC]
    ring
  · have h := ((hp (idxC j)).const_mul (κ.k3 j : ℝ)).sub ((hp (idxD j)).const_mul (κ.l3 j : ℝ))
    have e : (fun x => G κ x (zD j)) = fun x : Fin (3 * n + 3) → ℝ => κ.k3 j * x (idxC j) - κ.l3 j * x (idxD j) := by
      ext x; simp [G, gR]
    rw [e]
    refine h.congr_fderiv ?_
    ext w
    simp [dG_zD]
  · have h := (((hp idxF).mul (hp (idxS j.succ))).const_mul (κ.l1 j : ℝ)).sub
      ((hp (idxD j)).const_mul ((κ.l2 j : ℝ) + κ.l3 j))
    have e : (fun x => G κ x (zS j)) = fun x : Fin (3 * n + 3) → ℝ => κ.l1 j * (x idxF * x (idxS j.succ)) -
        ((κ.l2 j : ℝ) + κ.l3 j) * x (idxD j) := by
      ext x; simp [G, gD]
    rw [e]
    refine h.congr_fderiv ?_
    ext w
    simp [dG_zS]
    ring

/-- The linear part `B` of the affine parametrization `lift ω`. -/
def liftL (n : ℕ) : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ) where
  toFun := lift 0
  map_add' v w := by
    ext i
    obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i <;>
      simp [sum_add_distrib] <;> ring
  map_smul' c v := by
    ext i
    obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i <;>
      simp [mul_sum, mul_add]

theorem lift_eq_add {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) : lift ω z = lift ω 0 + liftL n z := by
  ext i
  obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i <;> simp [liftL] <;> ring

theorem hasFDerivAt_lift {n : ℕ} (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    HasFDerivAt (lift ω) (LinearMap.toContinuousLinearMap (liftL n)) z := by
  have h := (LinearMap.toContinuousLinearMap (liftL n)).hasFDerivAt (x := z)
  have h2 := h.const_add (lift ω 0)
  have e : lift (n := n) ω = fun z => lift ω 0 + (LinearMap.toContinuousLinearMap (liftL n)) z := by
    ext1 z
    exact lift_eq_add ω z
  rw [e]
  exact h2

/-- **Reduced Jacobian**: the Fréchet derivative of the reduced ODE is `T · DG(x) · B`. -/
theorem hasFDerivAt_reducedODE {n : ℕ} (κ : RateConstants n) (ω : Fin 3 → ℝ) (z : Fin (3 * n) → ℝ) :
    HasFDerivAt (reducedODE κ ω)
      (LinearMap.toContinuousLinearMap (toLin' (T n) ∘ₗ dG κ (lift ω z) ∘ₗ liftL n)) z := by
  have h1 := (hasFDerivAt_G κ (lift ω z)).comp z (hasFDerivAt_lift ω z)
  have h2 := (LinearMap.toContinuousLinearMap (toLin' (T n))).hasFDerivAt
    (x := G κ (lift ω z))
  have h3 := HasFDerivAt.comp (f := fun z => G κ (lift ω z)) z h2 h1
  have e : reducedODE κ ω = fun z => (LinearMap.toContinuousLinearMap (toLin' (T n)))
      (G κ (lift ω z)) := by
    ext1 z
    rw [reducedODE, P_odeRHS]
    rfl
  rw [e]
  exact h3.congr_fderiv (by ext; rfl)

theorem fderiv_reducedODE {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    ((fderiv ℝ (reducedODE κ (Z n x)) (P n x) : (Fin (3 * n) → ℝ) →L[ℝ] (Fin (3 * n) → ℝ)) :
      (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) =
      toLin' (T n) ∘ₗ dG κ x ∘ₗ liftL n := by
  rw [(hasFDerivAt_reducedODE κ (Z n x) (P n x)).fderiv, lift_Z_P]
  rfl

/-! ## Coordinate-free nondegeneracy -/

/-- `F_ode(x) = B T G(x)`, equation (1). -/
theorem odeRHS_eq_liftL {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    odeRHS κ x = liftL n (toLin' (T n) (G κ x)) := by
  have h := lift_Z_P (odeRHS κ x)
  rw [Z_odeRHS, P_odeRHS] at h
  exact h.symm

/-- The Fréchet derivative of the full mass-action vector field is `B · T · DG(x)`. -/
theorem hasFDerivAt_odeRHS {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    HasFDerivAt (odeRHS κ)
      (LinearMap.toContinuousLinearMap (liftL n ∘ₗ toLin' (T n) ∘ₗ dG κ x)) x := by
  have h := HasFDerivAt.comp x
    (LinearMap.toContinuousLinearMap (liftL n ∘ₗ toLin' (T n))).hasFDerivAt (hasFDerivAt_G κ x)
  rw [funext (odeRHS_eq_liftL κ)]
  exact h.congr_fderiv (by ext; rfl)

/-- The full Jacobian takes its values in `ker Z`. -/
theorem Z_fderiv_odeRHS {n : ℕ} (κ : RateConstants n) (x w : Fin (3 * n + 3) → ℝ) :
    Z n (fderiv ℝ (odeRHS κ) x w) = 0 := by
  rw [(hasFDerivAt_odeRHS κ x).fderiv]
  exact Z_lift 0 _

/-- **Chain rule** for `reducedODE κ ω = P ∘ odeRHS κ ∘ lift ω`: the reduced Jacobian is the full
Jacobian composed with the projection `P` and the linear part `B` of `lift ω`. -/
theorem fderiv_reducedODE_apply {n : ℕ} (κ : RateConstants n) {ω : Fin 3 → ℝ}
    {x : Fin (3 * n + 3) → ℝ} (hx : Z n x = ω) (v : Fin (3 * n) → ℝ) :
    fderiv ℝ (reducedODE κ ω) (P n x) v = P n (fderiv ℝ (odeRHS κ) x (liftL n v)) := by
  have hl : lift ω (P n x) = x := by rw [← hx, lift_Z_P]
  have h1 : HasFDerivAt (odeRHS κ) (fderiv ℝ (odeRHS κ) x) (lift ω (P n x)) := by
    rw [hl]
    exact (hasFDerivAt_odeRHS κ x).differentiableAt.hasFDerivAt
  have h2 := (LinearMap.toContinuousLinearMap (P n)).hasFDerivAt.comp (P n x)
    (h1.comp (P n x) (hasFDerivAt_lift ω (P n x)))
  have h3 : HasFDerivAt (reducedODE κ ω) _ (P n x) := h2
  rw [h3.fderiv]
  rfl

/-- **Coordinate-free nondegeneracy.** At a point `x` with conserved totals `Z x = ω`, the Jacobian
of the reduced ODE is invertible if and only if the Jacobian of the full `(3n+3)`-dimensional
mass-action ODE is injective on the stoichiometric subspace `im S = ker Z`. -/
theorem isUnit_fderiv_reducedODE_iff {n : ℕ} (κ : RateConstants n) {ω : Fin 3 → ℝ}
    {x : Fin (3 * n + 3) → ℝ} (hx : Z n x = ω) :
    IsUnit (fderiv ℝ (reducedODE κ ω) (P n x)) ↔
      LinearMap.ker (fderiv ℝ (odeRHS κ) x :
          (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ)) ⊓
        LinearMap.range (stoich n).mulVecLin = ⊥ := by
  have hB : ∀ w : Fin (3 * n + 3) → ℝ, Z n w = 0 → liftL n (P n w) = w := by
    intro w hw
    have h := lift_Z_P w
    rw [hw] at h
    exact h
  rw [range_stoich_eq_ker_Z, Submodule.eq_bot_iff, ContinuousLinearMap.isUnit_iff_bijective]
  constructor
  · rintro hbij w ⟨hw1, hw2⟩
    have hw1' : fderiv ℝ (odeRHS κ) x w = 0 := hw1
    have hw2' : liftL n (P n w) = w := hB w hw2
    have hP : P n w = 0 := by
      apply hbij.injective
      rw [fderiv_reducedODE_apply κ hx, hw2', hw1', map_zero, map_zero]
    rw [← hw2', hP, map_zero]
  · intro h
    have hinj : Function.Injective
        (fderiv ℝ (reducedODE κ ω) (P n x) : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) := by
      rw [injective_iff_map_eq_zero]
      intro v hv
      have hv' : P n (fderiv ℝ (odeRHS κ) x (liftL n v)) = 0 := by
        rw [← fderiv_reducedODE_apply κ hx]
        exact hv
      have hker : fderiv ℝ (odeRHS κ) x (liftL n v) = 0 := by
        rw [← hB _ (Z_fderiv_odeRHS κ x _), hv', map_zero]
      have h0 : liftL n v = 0 := h _ ⟨hker, Z_lift 0 v⟩
      have hPv : P n (liftL n v) = v := P_lift 0 v
      rw [← hPv, h0, map_zero]
    exact ⟨hinj, LinearMap.injective_iff_surjective.mp hinj⟩

/-! ## Block decomposition -/

/-- Embedding of the first three coordinates. -/
def emb1 (n : ℕ) : (Fin 3 → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ) where
  toFun a i := if h : i.val < 3 then a ⟨i, h⟩ else 0
  map_add' a b := by ext i; by_cases h : i.val < 3 <;> simp [h]
  map_smul' c a := by ext i; by_cases h : i.val < 3 <;> simp [h]

/-- Embedding `E₂` of the last `3n` coordinates. -/
def emb2 (n : ℕ) : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ) where
  toFun v i := if h : i.val < 3 then 0 else v ⟨i.val - 3, by omega⟩
  map_add' a b := by ext i; by_cases h : i.val < 3 <;> simp [h]
  map_smul' c a := by ext i; by_cases h : i.val < 3 <;> simp [h]

section emb

@[simp] theorem emb1_E {n : ℕ} (a : Fin 3 → ℝ) : emb1 n a idxE = a 0 := rfl
@[simp] theorem emb1_F {n : ℕ} (a : Fin 3 → ℝ) : emb1 n a idxF = a 1 := rfl
@[simp] theorem emb1_S0 {n : ℕ} (a : Fin 3 → ℝ) : emb1 n a (idxS 0) = a 2 := rfl
@[simp] theorem emb1_S0' {n : ℕ} (a : Fin 3 → ℝ) : emb1 n a idxS0 = a 2 := rfl
@[simp] theorem emb1_C {n : ℕ} (a : Fin 3 → ℝ) (j : Fin n) : emb1 n a (idxC j) = 0 := by simp [emb1, idxC]
@[simp] theorem emb1_D {n : ℕ} (a : Fin 3 → ℝ) (j : Fin n) : emb1 n a (idxD j) = 0 := by
  have : ¬ (3 * (j : ℕ) + 4 < 3) := by omega
  simp [emb1, idxD, this]
@[simp] theorem emb1_S {n : ℕ} (a : Fin 3 → ℝ) (j : Fin n) : emb1 n a (idxS j.succ) = 0 := by
  have : ¬ (3 * ((j : ℕ) + 1) + 2 < 3) := by omega
  simp [emb1, idxS, this]
@[simp] theorem emb2_E {n : ℕ} (v : Fin (3 * n) → ℝ) : emb2 n v idxE = 0 := rfl
@[simp] theorem emb2_F {n : ℕ} (v : Fin (3 * n) → ℝ) : emb2 n v idxF = 0 := rfl
@[simp] theorem emb2_S0 {n : ℕ} (v : Fin (3 * n) → ℝ) : emb2 n v (idxS 0) = 0 := rfl
@[simp] theorem emb2_S0' {n : ℕ} (v : Fin (3 * n) → ℝ) : emb2 n v idxS0 = 0 := rfl
@[simp] theorem emb2_C {n : ℕ} (v : Fin (3 * n) → ℝ) (j : Fin n) : emb2 n v (idxC j) = v (zC j) := by simp [emb2, idxC, zC]
@[simp] theorem emb2_D {n : ℕ} (v : Fin (3 * n) → ℝ) (j : Fin n) : emb2 n v (idxD j) = v (zD j) := by
  have : ¬ (3 * (j : ℕ) + 4 < 3) := by omega
  simp [emb2, idxD, zD, this]
@[simp] theorem emb2_S {n : ℕ} (v : Fin (3 * n) → ℝ) (j : Fin n) : emb2 n v (idxS j.succ) = v (zS j) := by
  have h : ¬ (3 * ((j : ℕ) + 1) + 2 < 3) := by omega
  have h1 : 3 * ((j : ℕ) + 1) + 2 - 3 = 3 * j + 2 := by omega
  simp [emb2, idxS, zS, h, h1]

theorem emb2_single {n : ℕ} (l : Fin (3 * n)) (i : Fin (3 * n + 3)) :
    emb2 n (Pi.single l 1) i = if l.val + 3 = i.val then 1 else 0 := by
  simp only [emb2, LinearMap.coe_mk, AddHom.coe_mk, Pi.single_apply, Fin.ext_iff]
  split_ifs <;> first | rfl | omega

end emb

/-- The last `3n` columns `Z₂` of the conservation matrix. -/
def Z2 (n : ℕ) : Matrix (Fin 3) (Fin (3 * n)) ℝ :=
  Matrix.of ![assemble 1 0 0, assemble 0 1 0, fun _ => 1]

theorem liftL_eq (n : ℕ) : liftL n = emb2 n - emb1 n ∘ₗ toLin' (Z2 n) := by
  refine LinearMap.ext fun v => ?_
  ext i
  obtain rfl | rfl | rfl | ⟨j, rfl | rfl | rfl⟩ := species_cases i <;>
    simp [liftL, Z2, dotProduct, sum_z]

/-- The first three columns of `DG(x)`. -/
noncomputable def DG1 {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    Matrix (Fin (3 * n)) (Fin 3) ℝ := LinearMap.toMatrix' (dG κ x ∘ₗ emb1 n)
/-- The last `3n` columns of `DG(x)`. -/
noncomputable def DG2 {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    Matrix (Fin (3 * n)) (Fin (3 * n)) ℝ := LinearMap.toMatrix' (dG κ x ∘ₗ emb2 n)

theorem toMatrix_dG_liftL {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    LinearMap.toMatrix' (dG κ x ∘ₗ liftL n) = DG2 κ x - DG1 κ x * Z2 n := by
  rw [liftL_eq, LinearMap.comp_sub, map_sub, ← LinearMap.comp_assoc,
    LinearMap.toMatrix'_comp (dG κ x ∘ₗ emb1 n), LinearMap.toMatrix'_toLin']
  rfl

/-! ## `DG₂` is lower triangular -/

theorem prod_z {n : ℕ} (f : Fin (3 * n) → ℝ) : ∏ k, f k = ∏ j, (f (zC j) * f (zD j) * f (zS j)) := by
  rw [← (zEquiv n).prod_comp, Fintype.prod_prod_type]
  simp [Fin.prod_univ_three]

theorem DG2_apply {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (k l : Fin (3 * n)) :
    DG2 κ x k l = dG κ x (emb2 n (Pi.single l 1)) k := by
  rw [DG2, LinearMap.toMatrix'_apply]
  rfl

/-- Equation (2): `det DG₂(x) = ∏_j (k_{2,j}+k_{3,j}) ℓ_{3,j} ℓ_{1,j} f`. -/
theorem det_DG2 {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    (DG2 κ x).det = ∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j * (κ.l1 j * x idxF)) := by
  rw [Matrix.det_of_isLowerTriangular, prod_z]
  · refine prod_congr rfl fun j _ => ?_
    have e1 : DG2 κ x (zC j) (zC j) = -((κ.k2 j : ℝ) + κ.k3 j) := by
      have h : emb2 n (Pi.single (zC j) 1) (idxS j.castSucc) = 0 := by
        rw [emb2_single, if_neg]
        simp only [zC, idxS, Fin.val_castSucc]
        omega
      rw [DG2_apply, dG_zC, emb2_E, emb2_C, Pi.single_eq_same, h]
      ring
    have e2 : DG2 κ x (zD j) (zD j) = -(κ.l3 j : ℝ) := by
      rw [DG2_apply, dG_zD, emb2_C, emb2_D, Pi.single_eq_same,
        Pi.single_eq_of_ne (by simp [zD, zC])]
      ring
    have e3 : DG2 κ x (zS j) (zS j) = κ.l1 j * x idxF := by
      rw [DG2_apply, dG_zS, emb2_F, emb2_S, emb2_D, Pi.single_eq_same,
        Pi.single_eq_of_ne (by simp [zD, zS])]
      ring
    rw [e1, e2, e3]
    ring
  · intro k l hkl
    change k < l at hkl
    rw [DG2_apply]
    obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
    · rw [dG_zC]
      simp only [zC, Fin.lt_def] at hkl
      simp only [emb2_single, idxE, idxS, idxC, Fin.val_castSucc]
      rw [if_neg (by omega), if_neg (by omega), if_neg (by omega)]
      ring
    · rw [dG_zD]
      simp only [zD, Fin.lt_def] at hkl
      simp only [emb2_single, idxC, idxD]
      rw [if_neg (by omega), if_neg (by omega)]
      ring
    · rw [dG_zS]
      simp only [zS, Fin.lt_def] at hkl
      simp only [emb2_single, idxF, idxS, idxD, Fin.val_succ]
      rw [if_neg (by omega), if_neg (by omega), if_neg (by omega)]
      ring

/-! ## The matrices `Mtop` and `Ψ₂`

These are explicit algebraic matrices. Their entries are the formal partial derivatives of the
components of `ψ`, but this is only a motivation: no statement about the Fréchet derivative of `ψ`
is made or needed. What is used is the pair of algebraic identities `DG_Dpsi` and `Mtop_add`. -/

/-- The explicit `3 × 3` matrix `M` of the Schur-complement factorization `det_schur`, with entries
read off from the first three components `(e, e/u, α₀ y/e)` of `ψ`. It is characterized by its role
in the algebraic identities `DG_Dpsi` and `Mtop_add`; it is not claimed to be a Fréchet
derivative. -/
noncomputable def Mtop (α : ℕ → ℝ) (u e y : ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![0, 1, 0; -e / u ^ 2, 1 / u, 0; 0, -(α 0 * y) / e ^ 2, α 0 / e]

/-- The explicit `3n × 3` matrix `Ψ₂` of the Schur-complement factorization `det_schur`, with
entries read off from the last `3n` components of `ψ`. As for `Mtop`, only the algebraic identities
`DG_Dpsi` and `Mtop_add` are proved and used; it is not claimed to be a Fréchet derivative. -/
noncomputable def Psi2 (n : ℕ) (α β γ : ℕ → ℝ) (u e y : ℝ) : Matrix (Fin (3 * n)) (Fin 3) ℝ := fun k l =>
  assemble
    (fun j => ![β j * (j * u ^ (j - 1 : ℕ)) * y, 0, β j * u ^ (j : ℕ)] l)
    (fun j => ![γ j * (j * u ^ (j - 1 : ℕ)) * y, 0, γ j * u ^ (j : ℕ)] l)
    (fun j => ![α (j + 1) * ((j + 1) * u ^ (j : ℕ)) * y / e,
      -(α (j + 1) * u ^ (j + 1 : ℕ) * y) / e ^ 2, α (j + 1) * u ^ (j + 1 : ℕ) / e] l) k

theorem det_Mtop {α : ℕ → ℝ} {u e : ℝ} (y : ℝ) (hu : u ≠ 0) (he : e ≠ 0) :
    (Mtop α u e y).det = α 0 / u ^ 2 := by
  rw [Mtop, det_fin_three]
  simp
  field_simp


theorem nat_mul_pow_pred {u : ℝ} (hu : u ≠ 0) (j : ℕ) :
    (j : ℝ) * u ^ (j - 1) = j * u ^ j / u := by
  cases j with
  | zero => simp
  | succ j => rw [Nat.add_sub_cancel, pow_succ]; field_simp

/-- The algebraic identity `DG₁ Mtop + DG₂ Ψ₂ = 0` at the point `ψ(u,e,y)`, verified entry by entry
from the toric relations (it is the formal counterpart of differentiating `G ∘ ψ = 0`). -/
theorem DG_Dpsi {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) {u e y : ℝ} (hu : u ≠ 0) (he : e ≠ 0) :
    DG1 κ (psi α β γ u e y) * Mtop α u e y + DG2 κ (psi α β γ u e y) * Psi2 n α β γ u e y = 0 := by
  have h : DG1 κ (psi α β γ u e y) * Mtop α u e y + DG2 κ (psi α β γ u e y) * Psi2 n α β γ u e y =
      LinearMap.toMatrix' (dG κ (psi α β γ u e y) ∘ₗ
        (emb1 n ∘ₗ toLin' (Mtop α u e y) + emb2 n ∘ₗ toLin' (Psi2 n α β γ u e y))) := by
    rw [LinearMap.comp_add, map_add, ← LinearMap.comp_assoc, ← LinearMap.comp_assoc,
      LinearMap.toMatrix'_comp (dG κ (psi α β γ u e y) ∘ₗ emb1 n),
      LinearMap.toMatrix'_comp (dG κ (psi α β γ u e y) ∘ₗ emb2 n), LinearMap.toMatrix'_toLin',
      LinearMap.toMatrix'_toLin']
    rfl
  rw [h]
  suffices h0 : dG κ (psi α β γ u e y) ∘ₗ
      (emb1 n ∘ₗ toLin' (Mtop α u e y) + emb2 n ∘ₗ toLin' (Psi2 n α β γ u e y)) = 0 by
    rw [h0, map_zero]
  clear h
  refine LinearMap.ext fun a => ?_
  rw [LinearMap.comp_apply]
  set w := (emb1 n ∘ₗ toLin' (Mtop α u e y) + emb2 n ∘ₗ toLin' (Psi2 n α β γ u e y)) a with hw
  have wE : w idxE = a 1 := by
    simp [hw, Mtop, dotProduct, Fin.sum_univ_three]
  have wF : w idxF = -e / u ^ 2 * a 0 + 1 / u * a 1 := by
    simp [hw, Mtop, dotProduct, Fin.sum_univ_three]
  have wC : ∀ j : Fin n, w (idxC j) = β j * (j * u ^ (j : ℕ) / u) * y * a 0 +
      β j * u ^ (j : ℕ) * a 2 := by
    intro j
    rw [← nat_mul_pow_pred hu]
    simp [hw, Psi2, mulVec, dotProduct, Fin.sum_univ_three]
  have wD : ∀ j : Fin n, w (idxD j) = γ j * (j * u ^ (j : ℕ) / u) * y * a 0 +
      γ j * u ^ (j : ℕ) * a 2 := by
    intro j
    rw [← nat_mul_pow_pred hu]
    simp [hw, Psi2, mulVec, dotProduct, Fin.sum_univ_three]
  have wS : ∀ i : Fin (n + 1), w (idxS i) = α i * (i * u ^ (i : ℕ) / u) * y / e * a 0 -
      α i * u ^ (i : ℕ) * y / e ^ 2 * a 1 + α i * u ^ (i : ℕ) / e * a 2 := by
    intro i
    refine Fin.cases ?_ (fun j => ?_) i
    · simp [hw, Mtop, dotProduct, Fin.sum_univ_three]
      ring
    · simp [hw, Psi2, mulVec, dotProduct, Fin.sum_univ_three]
      rw [pow_succ]
      field_simp
      ring
  ext k
  obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
  · rw [dG_zC, wE, wC, wS, psi_E, psi_S]
    simp only [Fin.val_castSucc, LinearMap.zero_apply, Pi.zero_apply]
    have h := hp.hK j
    field_simp
    linear_combination (e * u ^ (j : ℕ) * (j * y * a 0 + u * a 2)) * h
  · rw [dG_zD, wC, wD]
    simp only [LinearMap.zero_apply, Pi.zero_apply]
    linear_combination ((j * u ^ (j : ℕ) / u) * y * a 0 + u ^ (j : ℕ) * a 2) * hp.hR j
  · rw [dG_zS, wF, wD, wS, psi_F, psi_S]
    simp only [Fin.val_succ, LinearMap.zero_apply, Pi.zero_apply]
    have h := hp.hL j
    rw [pow_succ]
    push_cast
    field_simp
    linear_combination (u * e * u ^ (j : ℕ) * (j * y * a 0 + u * a 2)) * h

/-! ## The `3 × 3` matrix `Mtop + Z₂ Ψ₂` -/

theorem eval_derivative_psum (a : ℕ → ℝ) (m : ℕ) (u : ℝ) :
    (psum a m).derivative.eval u = ∑ i ∈ range m, a i * (i * u ^ (i - 1)) := by
  simp [psum, Polynomial.eval_finsetSum, Polynomial.derivative_X_pow]

/-- The explicit `3 × 3` matrix to which the Schur-complement factorization reduces the
determinant. It is equal to `Mtop + Z₂ Ψ₂` by `Mtop_add`, and its entries are the formal partial
derivatives of the three conserved totals in `Z_psi`; it is not claimed to be a Fréchet
derivative. -/
noncomputable def DZpsi (α β γ : ℕ → ℝ) (n : ℕ) (u e y : ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![(polyB β n).derivative.eval u * y, 1, (polyB β n).eval u;
     -e / u ^ 2 + (polyC γ n).derivative.eval u * y, 1 / u, (polyC γ n).eval u;
     (polyA α n).derivative.eval u * y / e +
        ((polyB β n).derivative.eval u + (polyC γ n).derivative.eval u) * y,
      -((polyA α n).eval u * y) / e ^ 2,
      (polyA α n).eval u / e + (polyB β n).eval u + (polyC γ n).eval u]

/-- The algebraic identity `Mtop + Z₂ Ψ₂ = DZpsi`. -/
theorem Mtop_add {n : ℕ} (α β γ : ℕ → ℝ) (u e y : ℝ) :
    Mtop α u e y + Z2 n * Psi2 n α β γ u e y = DZpsi α β γ n u e y := by
  have hB : (polyB β n).eval u = ∑ j : Fin n, β j * u ^ (j : ℕ) := by
    rw [polyB, eval_psum, Finset.sum_range]
  have hC : (polyC γ n).eval u = ∑ j : Fin n, γ j * u ^ (j : ℕ) := by
    rw [polyC, eval_psum, Finset.sum_range]
  have hA : (polyA α n).eval u = α 0 + ∑ j : Fin n, α (j + 1) * u ^ ((j : ℕ) + 1) := by
    rw [polyA, eval_psum, Finset.sum_range_succ', Finset.sum_range]
    simp [add_comm]
  have hB' : (polyB β n).derivative.eval u = ∑ j : Fin n, β j * (j * u ^ ((j : ℕ) - 1)) := by
    rw [polyB, eval_derivative_psum, Finset.sum_range]
  have hC' : (polyC γ n).derivative.eval u = ∑ j : Fin n, γ j * (j * u ^ ((j : ℕ) - 1)) := by
    rw [polyC, eval_derivative_psum, Finset.sum_range]
  have hA' : (polyA α n).derivative.eval u =
      ∑ j : Fin n, α (j + 1) * ((j + 1) * u ^ (j : ℕ)) := by
    rw [polyA, eval_derivative_psum, Finset.sum_range_succ', Finset.sum_range]
    simp
  ext i l
  simp only [DZpsi, hA, hB, hC, hA', hB', hC']
  fin_cases i <;> fin_cases l <;>
    simp [Mtop, Z2, Psi2, vecMul, dotProduct, sum_z, sum_add_distrib, sum_mul, sum_div, add_mul,
      add_div, neg_div, sum_neg_distrib] <;> ring

/-! ## The determinant formula -/

/-- Schur complement identity used for the reduction to a `3 × 3` determinant. -/
theorem det_schur {N : Type*} [Fintype N] [DecidableEq N] (L2 : Matrix N N ℝ)
    (L1 : Matrix N (Fin 3) ℝ) (W : Matrix (Fin 3) N ℝ) (M : Matrix (Fin 3) (Fin 3) ℝ)
    (Ψ : Matrix N (Fin 3) ℝ) (h : L1 * M + L2 * Ψ = 0) (hM : M.det ≠ 0) :
    (L2 - L1 * W).det * M.det = L2.det * (M + W * Ψ).det := by
  have hM' : IsUnit M.det := isUnit_iff_ne_zero.mpr hM
  have h1 : L1 = -(L2 * Ψ * M⁻¹) := by
    have h2 : L1 * M = -(L2 * Ψ) := eq_neg_of_add_eq_zero_left h
    calc L1 = L1 * M * M⁻¹ := by rw [Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hM', Matrix.mul_one]
      _ = _ := by rw [h2, Matrix.neg_mul]
  have h3 : L2 - L1 * W = L2 * (1 + Ψ * (M⁻¹ * W)) := by
    rw [h1, Matrix.mul_add, Matrix.mul_one, Matrix.neg_mul, sub_neg_eq_add]
    simp only [Matrix.mul_assoc]
  have h4 : M + W * Ψ = M * (1 + M⁻¹ * W * Ψ) := by
    rw [Matrix.mul_add, Matrix.mul_one, Matrix.mul_assoc, ← Matrix.mul_assoc M,
      Matrix.mul_nonsing_inv _ hM', Matrix.one_mul]
  rw [h3, h4, det_mul, det_mul, Matrix.det_one_add_mul_comm]
  ring

/-- Elimination of `(e, y)`: `u² (C-B) det DZpsi = - Q'(u)` at a root of `Q`. -/
theorem det_DZpsi {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ} (hu : u ∈ rootSet α β γ n) :
    u ^ 2 * ((polyC γ n).eval u - (polyB β n).eval u) *
      (DZpsi α β γ n u (eOf β γ n u) (yOf β γ n u)).det =
        - (polyQ α β γ n).derivative.eval u := by
  obtain ⟨hu, hQ⟩ := hu
  have h1 := (CB_neg hp hn hu.1).ne
  have h2 := (uCB_neg hp hn hu).ne
  have hu0 := hu.1.ne'
  have hu1 : u - 1 ≠ 0 := (sub_neg.mpr hu.2).ne
  have hQ' : (polyQ α β γ n).derivative.eval u =
      2 * ((polyC γ n).eval u - (polyB β n).eval u) *
          (u * (polyC γ n).eval u - (polyB β n).eval u) +
        2 * u * ((polyC γ n).derivative.eval u - (polyB β n).derivative.eval u) *
          (u * (polyC γ n).eval u - (polyB β n).eval u) +
        2 * u * ((polyC γ n).eval u - (polyB β n).eval u) *
          ((polyC γ n).eval u + u * (polyC γ n).derivative.eval u -
            (polyB β n).derivative.eval u) -
        ((polyA α n).eval u * (u * (polyC γ n).eval u - (polyB β n).eval u) +
            u * ((polyC γ n).eval u - (polyB β n).eval u) *
              ((polyB β n).eval u + (polyC γ n).eval u)) -
        (u - 1) *
          ((polyA α n).derivative.eval u * (u * (polyC γ n).eval u - (polyB β n).eval u) +
            (polyA α n).eval u * ((polyC γ n).eval u + u * (polyC γ n).derivative.eval u -
              (polyB β n).derivative.eval u) +
            ((polyC γ n).eval u - (polyB β n).eval u) *
              ((polyB β n).eval u + (polyC γ n).eval u) +
            u * ((polyC γ n).derivative.eval u - (polyB β n).derivative.eval u) *
              ((polyB β n).eval u + (polyC γ n).eval u) +
            u * ((polyC γ n).eval u - (polyB β n).eval u) *
              ((polyB β n).derivative.eval u + (polyC γ n).derivative.eval u)) := by
    simp [polyQ]
    ring
  rw [hQ']
  rw [eval_polyQ] at hQ
  have hdet : ∀ a b c d e f g h i : ℝ, (!![a, b, c; d, e, f; g, h, i] : Matrix (Fin 3) (Fin 3) ℝ).det =
      a * e * i - a * f * h - b * d * i + b * f * g + c * d * h - c * e * g := by
    intro a b c d e f g h i
    simp [det_fin_three]
  rw [DZpsi, hdet, eOf, yOf]
  generalize (polyA α n).derivative.eval u = a' at *
  generalize (polyB β n).derivative.eval u = b' at *
  generalize (polyC γ n).derivative.eval u = c' at *
  generalize (polyA α n).eval u = a at *
  generalize (polyB β n).eval u = b at *
  generalize (polyC γ n).eval u = c at *
  have ha : a = (2 * u * (c - b) * (u * c - b) - (u - 1) * (u * (c - b) * (b + c))) /
      ((u - 1) * (u * c - b)) := by
    rw [eq_div_iff (mul_ne_zero hu1 h2)]
    linear_combination -hQ
  clear hQ hQ'
  subst ha
  generalize hΔ : u * c - b = Δ at *
  generalize hN : c - b = N at *
  have hb : b = c - N := by linarith
  subst hb
  have hc : c = (Δ - N) / (u - 1) := by
    rw [eq_div_iff hu1]; linear_combination hΔ
  subst hc
  clear hΔ hN
  field_simp
  ring

/-- **Lemma 4**, determinant formula (13) for the totals `(1,1,2)`: at the steady state `x(u)`,
`det J_red = (-1)^{n+1} ∏_j (k_{2,j}+k_{3,j}) ℓ_{3,j} ℓ_{1,j} f · Q'(u) / (α₀ (C(u)-B(u)))`. -/
theorem det_fderiv_reducedODE {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ}
    (hu : u ∈ rootSet α β γ n) :
    LinearMap.det ((fderiv ℝ (reducedODE κ ![1, 1, 2]) (P n (xOf α β γ n u)) :
        (Fin (3 * n) → ℝ) →L[ℝ] (Fin (3 * n) → ℝ)) : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) =
      (-1) ^ (n + 1) *
        (∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j * (κ.l1 j * xOf α β γ n u idxF))) /
        (α 0 * ((polyC γ n).eval u - (polyB β n).eval u)) *
        (polyQ α β γ n).derivative.eval u := by
  have hu0 := hu.1.1.ne'
  have he := (eOf_pos hp hn hu.1).ne'
  have hα := (hp.α_pos 0).ne'
  have hcb := (CB_neg hp hn hu.1.1).ne
  rw [← Z_xOf hp hn hu, fderiv_reducedODE, LinearMap.det_comp, LinearMap.det_toLin', det_T,
    ← LinearMap.det_toMatrix', toMatrix_dG_liftL]
  have h1 := det_schur _ _ (Z2 n) _ _ (DG_Dpsi hp hu0 he (y := yOf β γ n u))
    (by rw [det_Mtop _ hu0 he]; exact div_ne_zero hα (pow_ne_zero _ hu0))
  rw [det_Mtop _ hu0 he, Mtop_add, det_DG2] at h1
  have h2 := det_DZpsi hp hn hu
  rw [← xOf] at h1
  generalize (DG2 κ (xOf α β γ n u) - DG1 κ (xOf α β γ n u) * Z2 n).det = J at *
  generalize (DZpsi α β γ n u (eOf β γ n u) (yOf β γ n u)).det = D at *
  generalize (∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j * (κ.l1 j * xOf α β γ n u idxF))) =
    p at *
  have h3 : (polyQ α β γ n).derivative.eval u =
      -(u ^ 2 * ((polyC γ n).eval u - (polyB β n).eval u) * D) := by rw [h2, neg_neg]
  rw [h3, pow_succ]
  field_simp at h1 ⊢
  linear_combination h1

/-- **Lemma 4**, consequence: the steady state `x(u)` is nondegenerate iff `Q'(u) ≠ 0`. -/
theorem nondegenerate_iff {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) {u : ℝ}
    (hu : u ∈ rootSet α β γ n) :
    LinearMap.det ((fderiv ℝ (reducedODE κ ![1, 1, 2]) (P n (xOf α β γ n u)) :
        (Fin (3 * n) → ℝ) →L[ℝ] (Fin (3 * n) → ℝ)) : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) ≠ 0 ↔
      (polyQ α β γ n).derivative.eval u ≠ 0 := by
  rw [det_fderiv_reducedODE hp hn hu]
  have hα := (hp.α_pos 0).ne'
  have hcb := (CB_neg hp hn hu.1.1).ne
  have hf : 0 < xOf α β γ n u idxF :=
    psi_pos hp hu.1.1 (eOf_pos hp hn hu.1) (yOf_pos hp hn hu.1) idxF
  have hprod : 0 < ∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j *
      (κ.l1 j * xOf α β γ n u idxF)) := by
    refine prod_pos fun j _ => ?_
    have k2 : (0 : ℝ) < κ.k2 j := by exact_mod_cast κ.k2_pos j
    have k3 : (0 : ℝ) < κ.k3 j := by exact_mod_cast κ.k3_pos j
    have l1 : (0 : ℝ) < κ.l1 j := by exact_mod_cast κ.l1_pos j
    have l3 : (0 : ℝ) < κ.l3 j := by exact_mod_cast κ.l3_pos j
    positivity
  have hc : (-1 : ℝ) ^ (n + 1) *
        (∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j * (κ.l1 j * xOf α β γ n u idxF))) /
        (α 0 * ((polyC γ n).eval u - (polyB β n).eval u)) ≠ 0 :=
    div_ne_zero (mul_ne_zero (pow_ne_zero _ (by norm_num)) hprod.ne') (mul_ne_zero hα hcb)
  rw [mul_ne_zero_iff]
  exact ⟨fun h => h.2, fun h => ⟨hc, h⟩⟩
end Mod_Nondegeneracy

section Mod_PolyRoots

/-!
# Continuity of polynomial roots and counting of unstable roots

No complex analysis is used. Root continuity is obtained from compactness of closed balls of `ℂ`
along ultrafilters, and from unique factorization in `ℂ[X]`.

* `exists_finite_roots`: if suitably rescaled monic polynomials of degree `N` converge pointwise to
  a nonzero multiple of a monic polynomial `χ`, then some of their roots converge to the roots of
  `χ` (with multiplicity), and all other roots go to infinity;
* `eventually_unstable_le_one`: the number of roots in `{Re z ≥ 0}` stays at most one;
* `fast_slow_unstable_le_one`: the same for a fast–slow family of polynomials;
* `sink_or_saddle`: a real monic polynomial `p` with at most one root in `{Re z ≥ 0}` has no such
  root if `p(0) > 0`, and exactly one, which is a positive real number, if `p(0) < 0`.
-/

open Filter Topology Polynomial


/-- The multiset of roots of `p` in the closed right half plane. -/
noncomputable def unstable (p : ℂ[X]) : Multiset ℂ := p.roots.filter fun z => 0 ≤ z.re

/-! ## Enumeration of the roots -/

/-- The roots of a monic complex polynomial of degree `d`, enumerated by `Fin d`. -/
theorem exists_roots_enum {d : ℕ} {p : ℂ[X]} (hp : p.Monic) (hd : p.natDegree = d) :
    ∃ β : Fin d → ℂ, p = ∏ i, (X - C (β i)) := by
  have hs := (IsAlgClosed.splits p).eq_prod_roots_of_monic hp
  have hc : p.roots.card = d := by rw [← hd]; exact IsAlgClosed.card_roots_eq_natDegree
  obtain ⟨l, hl⟩ := Quot.exists_rep p.roots
  have hl' : (l : Multiset ℂ) = p.roots := hl
  have hlen : l.length = d := by rw [← hc, ← hl']; rfl
  subst hlen
  refine ⟨l.get, ?_⟩
  conv_lhs => rw [hs, ← hl']
  rw [Multiset.map_coe, Multiset.prod_coe, ← List.prod_ofFn]
  congr 1
  apply List.ext_get <;> simp

theorem roots_prod_X_sub {d : ℕ} (s : Finset (Fin d)) (β : Fin d → ℂ) :
    (∏ i ∈ s, (X - C (β i))).roots = s.val.map β := by
  rw [roots_prod _ _ (Finset.prod_ne_zero_iff.mpr fun i _ => X_sub_C_ne_zero _)]
  simp

theorem card_unstable_prod {d : ℕ} (s : Finset (Fin d)) (β : Fin d → ℂ) :
    (unstable (∏ i ∈ s, (X - C (β i)))).card = (s.filter fun i => 0 ≤ (β i).re).card := by
  rw [unstable, roots_prod_X_sub, Multiset.filter_map, Multiset.card_map]
  rfl

theorem eval_prod_X_sub {d : ℕ} (s : Finset (Fin d)) (β : Fin d → ℂ) (x : ℂ) :
    (∏ i ∈ s, (X - C (β i))).eval x = ∏ i ∈ s, (x - β i) := by
  rw [eval_prod]; simp

/-- Two complex polynomials which agree at all nonnegative real numbers are equal. -/
theorem poly_eq_of_nonneg {p q : ℂ[X]} (h : ∀ x : ℝ, 0 ≤ x → p.eval (x : ℂ) = q.eval (x : ℂ)) :
    p = q := by
  refine Polynomial.eq_of_infinite_eval_eq p q ?_
  have h1 : ((fun x : ℝ => (x : ℂ)) '' Set.Ici 0).Infinite :=
    (Set.Ici_infinite 0).image Complex.ofReal_injective.injOn
  refine h1.mono ?_
  rintro _ ⟨x, hx, rfl⟩
  exact h x hx

/-! ## Root continuity along an ultrafilter -/

/-- Along an ultrafilter, a complex function converges or goes to infinity. -/
theorem tendsto_or_infinite {ι : Type*} (U : Ultrafilter ι) (f : ι → ℂ) :
    (∃ γ, Tendsto f U (𝓝 γ)) ∨ Tendsto (fun i => ‖f i‖) U atTop := by
  by_contra h
  push Not at h
  obtain ⟨h1, h2⟩ := h
  rw [tendsto_atTop] at h2
  push Not at h2
  obtain ⟨R, hR⟩ := h2
  have h3 : ∀ᶠ i in (U : Filter ι), f i ∈ Metric.closedBall (0 : ℂ) R := by
    filter_upwards [hR] with i hi
    rw [mem_closedBall_zero_iff]
    exact hi.le
  obtain ⟨γ, -, hγ⟩ := (isCompact_closedBall (0 : ℂ) R).ultrafilter_le_nhds (U.map f)
    (le_principal_iff.mpr h3)
  exact h1 γ hγ

/-- **Root continuity.** If `a i * p i x → c * χ x` for every real `x ≥ 0`, where
`p i = ∏ (X - β i j)`, `χ` is monic and `c ≠ 0`, then the roots `β · j` with `j` in some finite set
`I` converge to the roots of `χ`, counted with multiplicity, and all others go to infinity. -/
theorem exists_finite_roots {ι : Type*} (U : Ultrafilter ι) {N : ℕ} (β : ι → Fin N → ℂ)
    (a : ι → ℂ) {c : ℂ} (hc : c ≠ 0) {χ : ℂ[X]} (hχ : χ.Monic)
    (h : ∀ x : ℝ, 0 ≤ x →
      Tendsto (fun i => a i * ∏ j, ((x : ℂ) - β i j)) U (𝓝 (c * χ.eval (x : ℂ)))) :
    ∃ (I : Finset (Fin N)) (γ : Fin N → ℂ),
      (∀ j ∈ I, Tendsto (fun i => β i j) U (𝓝 (γ j))) ∧
      (∀ j ∉ I, Tendsto (fun i => ‖β i j‖) U atTop) ∧
      χ = ∏ j ∈ I, (X - C (γ j)) := by
  classical
  let I : Finset (Fin N) := Finset.univ.filter fun j => ∃ γ, Tendsto (fun i => β i j) U (𝓝 γ)
  have hI : ∀ j, ∃ γ, j ∈ I → Tendsto (fun i => β i j) U (𝓝 γ) := by
    intro j
    by_cases hj : j ∈ I
    · obtain ⟨γ, hγ⟩ := (Finset.mem_filter.mp hj).2
      exact ⟨γ, fun _ => hγ⟩
    · exact ⟨0, fun h => absurd h hj⟩
  choose γ hγ using hI
  have hJ : ∀ j ∉ I, Tendsto (fun i => ‖β i j‖) U atTop := by
    intro j hj
    refine (tendsto_or_infinite U fun i => β i j).resolve_left fun h' => hj ?_
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, h'⟩
  refine ⟨I, γ, hγ, hJ, ?_⟩
  -- a base point which is neither a root of `χ` nor a limit of roots
  obtain ⟨x₀, hx₀, hx1, hx2⟩ : ∃ x₀ : ℝ, 0 ≤ x₀ ∧ χ.eval (x₀ : ℂ) ≠ 0 ∧
      ∀ j ∈ I, (x₀ : ℂ) - γ j ≠ 0 := by
    by_contra hcon
    push Not at hcon
    have h0 : χ * ∏ j ∈ I, (X - C (γ j)) = 0 := by
      refine poly_eq_of_nonneg fun x hx => ?_
      rw [eval_mul, eval_prod_X_sub, eval_zero]
      by_cases hx' : χ.eval (x : ℂ) = 0
      · rw [hx', zero_mul]
      · obtain ⟨j, hj, hj0⟩ := hcon x hx hx'
        rw [Finset.prod_eq_zero hj hj0, mul_zero]
    exact (mul_ne_zero hχ.ne_zero
      (Finset.prod_ne_zero_iff.mpr fun i _ => X_sub_C_ne_zero _)) h0
  have hβ : ∀ j, ∀ᶠ i in (U : Filter ι), (x₀ : ℂ) - β i j ≠ 0 := by
    intro j
    by_cases hj : j ∈ I
    · exact ((tendsto_const_nhds.sub (hγ j hj)).eventually_ne (hx2 j hj))
    · filter_upwards [(hJ j hj).eventually_gt_atTop ‖(x₀ : ℂ)‖] with i hi h0
      rw [sub_eq_zero] at h0
      rw [h0] at hi
      exact lt_irrefl _ hi
  have hprod : ∀ x : ℝ, 0 ≤ x →
      (∏ j ∈ I, ((x : ℂ) - γ j)) * χ.eval (x₀ : ℂ) =
        χ.eval (x : ℂ) * ∏ j ∈ I, ((x₀ : ℂ) - γ j) := by
    intro x hx
    have t1 : ∀ j, Tendsto (fun i => ((x : ℂ) - β i j) / ((x₀ : ℂ) - β i j)) U
        (𝓝 (if j ∈ I then ((x : ℂ) - γ j) / ((x₀ : ℂ) - γ j) else 1)) := by
      intro j
      by_cases hj : j ∈ I
      · rw [if_pos hj]
        exact (tendsto_const_nhds.sub (hγ j hj)).div (tendsto_const_nhds.sub (hγ j hj)) (hx2 j hj)
      · rw [if_neg hj]
        have t2 : Tendsto (fun i => ((x : ℂ) - x₀) / ((x₀ : ℂ) - β i j)) U (𝓝 0) := by
          rw [tendsto_zero_iff_norm_tendsto_zero]
          simp only [norm_div]
          refine Tendsto.div_atTop tendsto_const_nhds ?_
          refine tendsto_atTop_mono (f := fun i => ‖β i j‖ + -‖(x₀ : ℂ)‖) (fun i => ?_)
            (tendsto_atTop_add_const_right _ _ (hJ j hj))
          rw [norm_sub_rev]
          exact norm_sub_norm_le _ _
        have t3 := t2.const_add 1
        rw [add_zero] at t3
        refine t3.congr' ?_
        filter_upwards [hβ j] with i hi
        field_simp
        ring
    have t4 := tendsto_finsetProd Finset.univ fun j _ => t1 j
    have t5 : Tendsto (fun i => (a i * ∏ j, ((x : ℂ) - β i j)) /
        (a i * ∏ j, ((x₀ : ℂ) - β i j))) U
        (𝓝 ((c * χ.eval (x : ℂ)) / (c * χ.eval (x₀ : ℂ)))) :=
      (h x hx).div (h x₀ hx₀) (mul_ne_zero hc hx1)
    have t6 := tendsto_nhds_unique (t5.congr' ?_) t4
    · rw [mul_div_mul_left _ _ hc, Finset.prod_ite_mem, Finset.univ_inter,
        Finset.prod_div_distrib, div_eq_div_iff hx1 (Finset.prod_ne_zero_iff.mpr hx2)] at t6
      exact t6.symm
    · filter_upwards [(h x₀ hx₀).eventually_ne (mul_ne_zero hc hx1)] with i hi
      rw [Finset.prod_div_distrib, mul_div_mul_left _ _ (left_ne_zero_of_mul hi)]
  have hpoly : (∏ j ∈ I, (X - C (γ j))) * C (χ.eval (x₀ : ℂ)) =
      χ * C (∏ j ∈ I, ((x₀ : ℂ) - γ j)) := by
    refine poly_eq_of_nonneg fun x hx => ?_
    rw [eval_mul, eval_mul, eval_C, eval_C, eval_prod_X_sub]
    exact hprod x hx
  have hm : (∏ j ∈ I, (X - C (γ j))).Monic := monic_prod_of_monic _ _ fun i _ => monic_X_sub_C _
  have hlead := congrArg leadingCoeff hpoly
  rw [leadingCoeff_mul, leadingCoeff_mul, hm.leadingCoeff, hχ.leadingCoeff, one_mul, one_mul,
    leadingCoeff_C, leadingCoeff_C] at hlead
  rw [← hlead] at hpoly
  exact (mul_right_cancel₀ (C_ne_zero.mpr hx1) hpoly).symm

/-! ## Counting unstable roots -/

/-- The number of unstable roots is upper semicontinuous, provided the roots going to infinity are
stable. -/
theorem eventually_card_unstable_le {ι : Type*} (U : Ultrafilter ι) {N : ℕ} {β : ι → Fin N → ℂ}
    {I : Finset (Fin N)} {γ : Fin N → ℂ} (hI : ∀ j ∈ I, Tendsto (fun i => β i j) U (𝓝 (γ j)))
    (hJ : ∀ j ∉ I, ∀ᶠ i in (U : Filter ι), (β i j).re < 0)
    (h1 : (unstable (∏ j ∈ I, (X - C (γ j)))).card ≤ 1) :
    ∀ᶠ i in (U : Filter ι), (unstable (∏ j, (X - C (β i j)))).card ≤ 1 := by
  rw [card_unstable_prod] at h1
  have h2 : ∀ j, ∀ᶠ i in (U : Filter ι),
      j ∉ I.filter (fun j => 0 ≤ (γ j).re) → (β i j).re < 0 := by
    intro j
    by_cases hj : j ∈ I
    · by_cases hj' : 0 ≤ (γ j).re
      · exact Eventually.of_forall fun i h => absurd (Finset.mem_filter.mpr ⟨hj, hj'⟩) h
      · have := (Complex.continuous_re.tendsto _).comp (hI j hj)
        filter_upwards [this.eventually_lt_const (not_le.mp hj')] with i hi _
        exact hi
    · filter_upwards [hJ j hj] with i hi _
      exact hi
  filter_upwards [eventually_all.mpr h2] with i hi
  rw [card_unstable_prod]
  refine (Finset.card_le_card fun j hj => ?_).trans h1
  by_contra hj'
  exact absurd (Finset.mem_filter.mp hj).2 (not_le.mpr (hi j hj'))

theorem natDegree_prod_X_sub {d : ℕ} (s : Finset (Fin d)) (β : Fin d → ℂ) :
    (∏ i ∈ s, (X - C (β i))).natDegree = s.card := by
  rw [natDegree_prod_of_monic _ _ fun i _ => monic_X_sub_C _]
  simp

/-- If monic polynomials of degree `N` converge pointwise on `[0, ∞)` to a monic polynomial of
degree `N` with at most one unstable root, then they eventually have at most one unstable root. -/
theorem eventually_unstable_le_one {ι : Type*} (U : Ultrafilter ι) {N : ℕ} {p : ι → ℂ[X]}
    (hp : ∀ i, (p i).Monic) (hd : ∀ i, (p i).natDegree = N) {χ : ℂ[X]} (hχ : χ.Monic)
    (hχd : χ.natDegree = N) (h1 : (unstable χ).card ≤ 1)
    (h : ∀ x : ℝ, 0 ≤ x → Tendsto (fun i => (p i).eval (x : ℂ)) U (𝓝 (χ.eval (x : ℂ)))) :
    ∀ᶠ i in (U : Filter ι), (unstable (p i)).card ≤ 1 := by
  choose β hβ using fun i => exists_roots_enum (hp i) (hd i)
  obtain ⟨I, γ, hI, -, hIχ⟩ := exists_finite_roots U β (fun _ => 1) one_ne_zero hχ (by
    intro x hx
    refine (h x hx).congr (fun i => ?_) |>.trans_eq (by rw [one_mul])
    conv_lhs => rw [hβ i]
    rw [eval_prod_X_sub, one_mul])
  have hIu : I = Finset.univ := by
    rw [← Finset.card_eq_iff_eq_univ, Fintype.card_fin, ← natDegree_prod_X_sub I γ, ← hIχ, hχd]
  rw [hIχ] at h1
  filter_upwards [eventually_card_unstable_le U hI (fun j hj => by simp [hIu] at hj) h1] with i hi
  rw [hβ i]
  exact hi

/-- **Fast–slow splitting.** Let `p i` be monic of degree `n + m` and `μ i → ∞`. Suppose that
`p i x / μ^m → c χ(x)` with `χ` monic of degree `n` and `c ≠ 0`, and that
`p i (μ x) / μ^(n+m) → x^n ψ(x)` where all roots of `ψ` have negative real part. If `χ` has at
most one unstable root, then eventually `p i` has at most one unstable root. -/
theorem fast_slow_unstable_le_one {ι : Type*} (U : Ultrafilter ι) {n m : ℕ} {p : ι → ℂ[X]}
    (hp : ∀ i, (p i).Monic) (hd : ∀ i, (p i).natDegree = n + m) {μ : ι → ℝ}
    (hμ : Tendsto μ U atTop) {χ ψ : ℂ[X]} (hχ : χ.Monic) (hχd : χ.natDegree = n)
    (hψ : ψ.Monic) (hψd : ψ.natDegree = m) (hψr : ∀ z ∈ ψ.roots, z.re < 0)
    (h1 : (unstable χ).card ≤ 1) {c : ℂ} (hc : c ≠ 0)
    (hslow : ∀ x : ℝ, 0 ≤ x → Tendsto (fun i => ((μ i : ℂ) ^ m)⁻¹ * (p i).eval (x : ℂ)) U
      (𝓝 (c * χ.eval (x : ℂ))))
    (hfast : ∀ x : ℝ, 0 ≤ x → Tendsto (fun i => ((μ i : ℂ) ^ (n + m))⁻¹ *
      (p i).eval ((μ i : ℂ) * x)) U (𝓝 ((x : ℂ) ^ n * ψ.eval (x : ℂ)))) :
    ∀ᶠ i in (U : Filter ι), (unstable (p i)).card ≤ 1 := by
  classical
  choose β hβ using fun i => exists_roots_enum (hp i) (hd i)
  have hμ0 : ∀ᶠ i in (U : Filter ι), 0 < μ i := hμ.eventually_gt_atTop 0
  obtain ⟨I, γ, hI, -, hIχ⟩ := exists_finite_roots U β (fun i => ((μ i : ℂ) ^ m)⁻¹) hc hχ (by
    intro x hx
    refine (hslow x hx).congr (fun i => ?_)
    conv_lhs => rw [hβ i]
    rw [eval_prod_X_sub])
  have hψ0 : ψ.eval 0 ≠ 0 := by
    intro h0
    have := hψr 0 ((mem_roots hψ.ne_zero).mpr h0)
    simp at this
  have hm : (X ^ n * ψ).Monic := (monic_X_pow n).mul hψ
  obtain ⟨I', δ, hI', -, hIψ⟩ := exists_finite_roots U (fun i j => β i j / (μ i : ℂ))
    (fun _ => 1) one_ne_zero hm (by
      intro x hx
      rw [one_mul, eval_mul, eval_pow, eval_X]
      refine (hfast x hx).congr' ?_
      filter_upwards [hμ0] with i hi
      have hi' : (μ i : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hi.ne'
      conv_lhs => rw [hβ i]
      rw [eval_prod_X_sub, one_mul]
      have e : (μ i : ℂ) ^ (n + m) = ∏ _j : Fin (n + m), (μ i : ℂ) := by simp
      rw [e, ← Finset.prod_inv_distrib, ← Finset.prod_mul_distrib]
      refine Finset.prod_congr rfl fun j _ => ?_
      field_simp)
  have hIu : I' = Finset.univ := by
    rw [← Finset.card_eq_iff_eq_univ, Fintype.card_fin, ← natDegree_prod_X_sub I' δ, ← hIψ,
      natDegree_mul (pow_ne_zero _ X_ne_zero) hψ.ne_zero, natDegree_X_pow, hψd]
  subst hIu
  -- the roots which stay bounded are exactly those with `δ j = 0`
  have hsub : I ⊆ Finset.univ.filter fun j => δ j = 0 := by
    intro j hj
    refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
    have t1 : Tendsto (fun i => β i j / (μ i : ℂ)) U (𝓝 0) := by
      have t2 : Tendsto (fun i => ((μ i)⁻¹ : ℝ)) U (𝓝 0) := tendsto_inv_atTop_zero.comp hμ
      have t3 := (hI j hj).mul ((Complex.continuous_ofReal.tendsto _).comp t2)
      simpa [div_eq_mul_inv] using t3
    exact tendsto_nhds_unique (hI' j (Finset.mem_univ _)) t1
  have hcard : (Finset.univ.filter fun j => δ j = 0).card = n := by
    have e1 : (X ^ n * ψ).roots.count 0 = n := by
      rw [roots_mul hm.ne_zero, Multiset.count_add, roots_X_pow, Multiset.count_nsmul,
        Multiset.count_singleton_self, mul_one, Multiset.count_eq_zero_of_notMem, add_zero]
      intro h0
      exact hψ0 ((mem_roots hψ.ne_zero).mp h0)
    rw [hIψ, roots_prod_X_sub, Multiset.count_map] at e1
    refine Eq.trans ?_ e1
    rw [Finset.card_def, Finset.filter_val]
    simp only [eq_comm]
  have hIeq : I = Finset.univ.filter fun j => δ j = 0 := by
    refine Finset.eq_of_subset_of_card_le hsub ?_
    rw [hcard, ← natDegree_prod_X_sub I γ, ← hIχ, hχd]
  rw [hIχ] at h1
  have hJ : ∀ j ∉ I, ∀ᶠ i in (U : Filter ι), (β i j).re < 0 := by
    intro j hj
    have hδ : δ j ≠ 0 := fun h0 => hj (by
      rw [hIeq]; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, h0⟩)
    have hroot : (X ^ n * ψ).eval (δ j) = 0 := by
      rw [hIψ, eval_prod_X_sub]
      exact Finset.prod_eq_zero (Finset.mem_univ j) (sub_self _)
    rw [eval_mul, eval_pow, eval_X] at hroot
    have hψj : ψ.eval (δ j) = 0 := (mul_eq_zero.mp hroot).resolve_left (pow_ne_zero _ hδ)
    have hre := hψr _ ((mem_roots hψ.ne_zero).mpr hψj)
    have t := (Complex.continuous_re.tendsto _).comp (hI' j (Finset.mem_univ _))
    filter_upwards [t.eventually_lt_const hre, hμ0] with i hi hi0
    simp only [Function.comp_apply, Complex.div_ofReal_re] at hi
    by_contra hcon
    exact absurd hi (not_lt.mpr (div_nonneg (not_lt.mp hcon) hi0.le))
  filter_upwards [eventually_card_unstable_le U hI hJ h1] with i hi
  rw [hβ i]
  exact hi

/-! ## The sign of `p(0)` decides between sink and saddle -/

/-- A real monic polynomial with `p(0) < 0` has a positive real root. -/
theorem exists_pos_root {p : ℝ[X]} (hp : p.Monic) (h0 : p.eval 0 < 0) :
    ∃ a, 0 < a ∧ p.eval a = 0 := by
  have hdeg : 0 < p.degree := by
    rw [← natDegree_pos_iff_degree_pos]
    by_contra h
    rw [hp.natDegree_eq_zero.mp (by omega), eval_one] at h0
    linarith
  have ht := p.tendsto_atTop_of_leadingCoeff_nonneg hdeg (by rw [hp.leadingCoeff]; norm_num)
  obtain ⟨b, hb1, hb⟩ := ((eventually_ge_atTop (0 : ℝ)).and (ht.eventually_gt_atTop 0)).exists
  obtain ⟨a, ha, ha0⟩ := intermediate_value_Icc hb1 p.continuousOn ⟨h0.le, hb.le⟩
  refine ⟨a, ha.1.lt_of_ne ?_, ha0⟩
  rintro rfl
  exact h0.ne ha0

theorem mem_unstable {p : ℂ[X]} (hp : p ≠ 0) {z : ℂ} :
    z ∈ unstable p ↔ p.eval z = 0 ∧ 0 ≤ z.re := by
  rw [unstable, Multiset.mem_filter, mem_roots hp, IsRoot.def]

theorem eval_map_ofReal (p : ℝ[X]) (a : ℝ) :
    (p.map (algebraMap ℝ ℂ)).eval (a : ℂ) = ((p.eval a : ℝ) : ℂ) := by
  have := eval_map_apply (algebraMap ℝ ℂ) a (p := p)
  simpa using this

/-- A real monic polynomial `p` with at most one root in `{Re z ≥ 0}`: if `p(0) > 0` all its roots
have negative real part; if `p(0) < 0` the only root in `{Re z ≥ 0}` is a positive real number. -/
theorem sink_or_saddle {p : ℝ[X]} (hp : p.Monic)
    (h1 : (unstable (p.map (algebraMap ℝ ℂ))).card ≤ 1) :
    (0 < p.eval 0 → ∀ z ∈ (p.map (algebraMap ℝ ℂ)).roots, z.re < 0) ∧
      (p.eval 0 < 0 → ∃ lam : ℝ, 0 < lam ∧ unstable (p.map (algebraMap ℝ ℂ)) = {(lam : ℂ)}) := by
  have hpm : (p.map (algebraMap ℝ ℂ)) ≠ 0 := (hp.map _).ne_zero
  have huniq : ∀ z ∈ unstable (p.map (algebraMap ℝ ℂ)),
      unstable (p.map (algebraMap ℝ ℂ)) = {z} := by
    intro z hz
    have hcard : (unstable (p.map (algebraMap ℝ ℂ))).card = 1 :=
      le_antisymm h1 (Multiset.card_pos_iff_exists_mem.mpr ⟨z, hz⟩)
    obtain ⟨w, hw⟩ := Multiset.card_eq_one.mp hcard
    rw [hw] at hz ⊢
    rw [Multiset.mem_singleton.mp hz]
  constructor
  · intro h0 z hz
    by_contra hre
    have hz' : z ∈ unstable (p.map (algebraMap ℝ ℂ)) :=
      Multiset.mem_filter.mpr ⟨hz, not_lt.mp hre⟩
    have hz0 := ((mem_unstable hpm).mp hz').1
    have hconj : (starRingEnd ℂ) z ∈ unstable (p.map (algebraMap ℝ ℂ)) := by
      rw [mem_unstable hpm]
      refine ⟨?_, by simpa using not_lt.mp hre⟩
      have h2 : (p.map (algebraMap ℝ ℂ)).map (starRingEnd ℂ) = p.map (algebraMap ℝ ℂ) := by
        rw [Polynomial.map_map]
        congr 1
        ext x
        simp
      rw [← h2, eval_map_apply, hz0, map_zero]
    have hreal : (starRingEnd ℂ) z = z := by
      rw [huniq z hz'] at hconj
      exact Multiset.mem_singleton.mp hconj
    obtain ⟨a, rfl⟩ := Complex.conj_eq_iff_real.mp hreal
    have ha0 : p.eval a = 0 := by
      rw [eval_map_ofReal] at hz0
      exact_mod_cast hz0
    have ha : 0 < a := by
      have : 0 ≤ a := by simpa using not_lt.mp hre
      refine this.lt_of_ne ?_
      rintro rfl
      exact h0.ne' ha0
    obtain ⟨q, hq⟩ := dvd_iff_isRoot.mpr (IsRoot.def.mpr ha0)
    have hqm : q.Monic := (monic_X_sub_C a).of_mul_monic_left (hq ▸ hp)
    have hq0 : q.eval 0 < 0 := by
      rw [hq, eval_mul, eval_sub, eval_X, eval_C] at h0
      nlinarith
    obtain ⟨b, hb, hb0⟩ := exists_pos_root hqm hq0
    have hroots : (p.map (algebraMap ℝ ℂ)).roots =
        (a : ℂ) ::ₘ (q.map (algebraMap ℝ ℂ)).roots := by
      have e : p.map (algebraMap ℝ ℂ) = (X - C (a : ℂ)) * q.map (algebraMap ℝ ℂ) := by
        conv_lhs => rw [hq]
        simp [Polynomial.map_mul]
      rw [e, roots_mul (by rw [← e]; exact hpm), roots_X_sub_C, Multiset.singleton_add]
    have hb' : (b : ℂ) ∈ unstable (q.map (algebraMap ℝ ℂ)) := by
      rw [mem_unstable (hqm.map _).ne_zero, eval_map_ofReal, hb0]
      exact ⟨by simp, by simpa using hb.le⟩
    have h2 : unstable (p.map (algebraMap ℝ ℂ)) =
        (a : ℂ) ::ₘ unstable (q.map (algebraMap ℝ ℂ)) := by
      rw [unstable, hroots, Multiset.filter_cons_of_pos _ (by simpa using ha.le)]
      rfl
    rw [h2, Multiset.card_cons] at h1
    have : 0 < (unstable (q.map (algebraMap ℝ ℂ))).card :=
      Multiset.card_pos_iff_exists_mem.mpr ⟨_, hb'⟩
    omega
  · intro h0
    obtain ⟨a, ha, ha0⟩ := exists_pos_root hp h0
    refine ⟨a, ha, huniq _ ?_⟩
    rw [mem_unstable hpm, eval_map_ofReal, ha0]
    exact ⟨by simp, by simpa using ha.le⟩
end Mod_PolyRoots

section Mod_FastSlow

/-!
# Lemma B: fast–slow splitting of the eigenvalues of a block matrix

* `roots_re_neg_of_weighted`: a real matrix which is negative definite for a weighted scalar
  product only has eigenvalues with negative real part;
* `fastSlow C A₂₁ A₂₂ μ` is the block matrix `(0, C; μ A₂₁, μ A₂₂)` and
  `slowK C A₂₁ A₂₂ = -C A₂₂⁻¹ A₂₁` is its slow matrix;
* `fast_slow_eventually`: for `μ` large, the full matrix has at most one unstable eigenvalue as soon
  as `K_slow` has at most one unstable eigenvalue. The proof only uses the continuity of the
  determinant and the root-continuity lemma of `Phospho2n1.PolyRoots`.
-/

open Finset Matrix Filter Topology


/-! ## Eigenvalues of negative definite matrices -/

theorem roots_re_neg_of_weighted {ι : Type*} [Fintype ι] [DecidableEq ι] (B : Matrix ι ι ℝ)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i)
    (h : ∀ x : ι → ℝ, x ≠ 0 → ∑ i, w i * (x i * (B *ᵥ x) i) < 0) :
    ∀ z ∈ (B.charpoly.map (algebraMap ℝ ℂ)).roots, z.re < 0 := by
  intro z hz
  rw [Polynomial.mem_roots ((B.charpoly_monic.map _).ne_zero), Polynomial.IsRoot.def,
    ← Matrix.charpoly_map, Matrix.eval_charpoly] at hz
  obtain ⟨v, hv, hv0⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hz
  have h1 : ∀ i, ((B.map (algebraMap ℝ ℂ)) *ᵥ v) i = z * v i := by
    intro i
    have := congrFun hv0 i
    simp only [Matrix.sub_mulVec, Matrix.scalar_apply, Matrix.mulVec_diagonal, Pi.sub_apply,
      Pi.zero_apply] at this
    exact (sub_eq_zero.mp this).symm
  have hre : ∀ i, (B *ᵥ fun i => (v i).re) i = (z * v i).re := by
    intro i
    rw [← h1]
    simp [mulVec, dotProduct]
  have him : ∀ i, (B *ᵥ fun i => (v i).im) i = (z * v i).im := by
    intro i
    rw [← h1]
    simp [mulVec, dotProduct]
  have hle : ∀ x : ι → ℝ, ∑ i, w i * (x i * (B *ᵥ x) i) ≤ 0 := by
    intro x
    by_cases hx : x = 0
    · subst hx; simp
    · exact (h x hx).le
  have hsum : ∑ i, w i * ((v i).re * (B *ᵥ fun i => (v i).re) i) +
      ∑ i, w i * ((v i).im * (B *ᵥ fun i => (v i).im) i) < 0 := by
    by_cases hx : (fun i => (v i).re) = 0
    · have hy : (fun i => (v i).im) ≠ 0 := by
        intro hy
        apply hv
        ext i
        exact Complex.ext (congrFun hx i) (congrFun hy i)
      linarith [hle fun i => (v i).re, h _ hy]
    · linarith [hle fun i => (v i).im, h _ hx]
  have e : ∑ i, w i * ((v i).re * (B *ᵥ fun i => (v i).re) i) +
      ∑ i, w i * ((v i).im * (B *ᵥ fun i => (v i).im) i) =
      z.re * ∑ i, w i * ((v i).re ^ 2 + (v i).im ^ 2) := by
    rw [← sum_add_distrib, mul_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [hre, him, Complex.mul_re, Complex.mul_im]
    ring
  rw [e] at hsum
  by_contra hcon
  have : 0 ≤ ∑ i, w i * ((v i).re ^ 2 + (v i).im ^ 2) :=
    sum_nonneg fun i _ => mul_nonneg (hw i).le (by positivity)
  exact absurd hsum (not_lt.mpr (mul_nonneg (not_lt.mp hcon) this))

theorem det_neg_ne_zero_of_weighted {ι : Type*} [Fintype ι] [DecidableEq ι] (B : Matrix ι ι ℝ)
    (w : ι → ℝ) (h : ∀ x : ι → ℝ, x ≠ 0 → ∑ i, w i * (x i * (B *ᵥ x) i) < 0) :
    B.det ≠ 0 := by
  intro h0
  obtain ⟨v, hv, hv0⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr h0
  have := h v hv
  rw [hv0] at this
  simp at this

/-! ## Lemma B: fast–slow splitting for block matrices -/

section fastslow


/-- The slow matrix `K_slow = -C A₂₂⁻¹ A₂₁`. -/
noncomputable def slowK {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) :
    Matrix (Fin n) (Fin n) ℝ := -(C * A22⁻¹ * A21)

/-- The fast–slow matrix `(0, C; μ A₂₁, μ A₂₂)`. -/
def fastSlow {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) (μ : ℝ) :
    Matrix (Fin n ⊕ F) (Fin n ⊕ F) ℝ := fromBlocks 0 C (μ • A21) (μ • A22)


theorem det_scale_bottom {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (μ : ℝ) (A : Matrix (Fin n) (Fin n) ℝ) (B : Matrix (Fin n) F ℝ)
    (C' : Matrix F (Fin n) ℝ) (D : Matrix F F ℝ) :
    (fromBlocks A B (μ • C') (μ • D)).det = μ ^ Fintype.card F * (fromBlocks A B C' D).det := by
  have h : fromBlocks A B (μ • C') (μ • D) =
      fromBlocks 1 0 0 (μ • (1 : Matrix F F ℝ)) * fromBlocks A B C' D := by
    rw [fromBlocks_multiply]
    simp
  rw [h, det_mul, det_fromBlocks_zero₂₁, det_one, one_mul, det_smul, det_one, mul_one]

theorem eval_fastSlow_charpoly {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) (μ x : ℝ) :
    (fastSlow C A21 A22 μ).charpoly.eval x =
      (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (-(μ • A21))
        (x • (1 : Matrix F F ℝ) - μ • A22)).det := by
  rw [Matrix.eval_charpoly, fastSlow]
  congr 1
  ext i j
  rcases i with i | i <;> rcases j with j | j <;>
    simp [Matrix.diagonal_apply, Matrix.one_apply]

theorem eval_slow_scale {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) {μ : ℝ} (hμ : μ ≠ 0) (x : ℝ) :
    (μ ^ Fintype.card F)⁻¹ * (fastSlow C A21 A22 μ).charpoly.eval x =
      (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (-A21)
        ((μ⁻¹ * x) • (1 : Matrix F F ℝ) - A22)).det := by
  have h : fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (-(μ • A21))
      (x • (1 : Matrix F F ℝ) - μ • A22) =
      fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (μ • (-A21))
        (μ • ((μ⁻¹ * x) • (1 : Matrix F F ℝ) - A22)) := by
    congr 1
    · rw [smul_neg]
    · rw [smul_sub, smul_smul, mul_inv_cancel_left₀ hμ]
  rw [eval_fastSlow_charpoly, h, det_scale_bottom, inv_mul_cancel_left₀ (pow_ne_zero _ hμ)]

theorem eval_fast_scale {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) {μ : ℝ} (hμ : μ ≠ 0) (x : ℝ) :
    (μ ^ (n + Fintype.card F))⁻¹ * (fastSlow C A21 A22 μ).charpoly.eval (μ * x) =
      (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-(μ⁻¹ • C)) (-A21)
        (x • (1 : Matrix F F ℝ) - A22)).det := by
  have h : fromBlocks ((μ * x) • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (-(μ • A21))
      ((μ * x) • (1 : Matrix F F ℝ) - μ • A22) =
      μ • fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-(μ⁻¹ • C)) (-A21)
        (x • (1 : Matrix F F ℝ) - A22) := by
    rw [fromBlocks_smul]
    congr 1
    · rw [smul_smul]
    · rw [smul_neg, smul_smul, mul_inv_cancel₀ hμ, one_smul]
    · rw [smul_neg]
    · rw [smul_sub, smul_smul]
  rw [eval_fastSlow_charpoly, h, det_smul, Fintype.card_sum, Fintype.card_fin,
    inv_mul_cancel_left₀ (pow_ne_zero _ hμ)]

theorem det_slow_limit {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) (hA : A22.det ≠ 0) (x : ℝ) :
    (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (-A21) (-A22)).det =
      (-A22).det * (slowK C A21 A22).charpoly.eval x := by
  have hA' : IsUnit A22.det := isUnit_iff_ne_zero.mpr hA
  let _ : Invertible A22 := invertibleOfIsUnitDet _ hA'
  let _ : Invertible (-A22) := invertibleNeg A22
  rw [det_fromBlocks₂₂, Matrix.eval_charpoly, slowK]
  congr 2
  rw [Matrix.invOf_eq_nonsing_inv, show (-A22)⁻¹ = -A22⁻¹ from by
    rw [← Matrix.invOf_eq_nonsing_inv, ← Matrix.invOf_eq_nonsing_inv, invOf_neg]]
  simp only [Matrix.neg_mul, Matrix.mul_neg, neg_neg, sub_neg_eq_add]
  congr 1
  ext i j
  simp [Matrix.diagonal_apply, Matrix.one_apply]

/-- **Lemma B.** If the fast block is negative definite for a weighted scalar product and the slow
matrix has at most one unstable eigenvalue, then for `μ` large the whole matrix has at most one
unstable eigenvalue. -/
theorem fast_slow_eventually {n : ℕ} {F : Type*} [Fintype F] [DecidableEq F] (C : Matrix (Fin n) F ℝ) (A21 : Matrix F (Fin n) ℝ) (A22 : Matrix F F ℝ) {ι : Type*} {L : Filter ι} {μ : ι → ℝ} (hμ : Tendsto μ L atTop)
    (w : F → ℝ) (hw : ∀ i, 0 < w i)
    (hneg : ∀ x : F → ℝ, x ≠ 0 → ∑ i, w i * (x i * (A22 *ᵥ x) i) < 0)
    (h1 : (unstable ((slowK C A21 A22).charpoly.map (algebraMap ℝ ℂ))).card ≤ 1) :
    ∀ᶠ i in L, (unstable ((fastSlow C A21 A22 (μ i)).charpoly.map (algebraMap ℝ ℂ))).card ≤ 1 := by
  have hA : A22.det ≠ 0 := det_neg_ne_zero_of_weighted A22 w hneg
  have hA2 : (-A22).det ≠ 0 := by
    rw [det_neg]
    exact mul_ne_zero (pow_ne_zero _ (by norm_num)) hA
  rw [Filter.Eventually, mem_iff_ultrafilter]
  intro U hU
  have hμU : Tendsto μ U atTop := hμ.mono_left hU
  have hμ0 : ∀ᶠ i in (U : Filter ι), μ i ≠ 0 :=
    (hμU.eventually_gt_atTop 0).mono fun i hi => hi.ne'
  have hinv : Tendsto (fun i => (μ i)⁻¹) U (𝓝 0) := tendsto_inv_atTop_zero.comp hμU
  refine fast_slow_unstable_le_one U (n := n) (m := Fintype.card F)
    (χ := (slowK C A21 A22).charpoly.map (algebraMap ℝ ℂ))
    (ψ := A22.charpoly.map (algebraMap ℝ ℂ)) (c := (((-A22).det : ℝ) : ℂ)) (μ := μ)
    (fun i => (Matrix.charpoly_monic _).map _) (fun i => ?_) hμU ((Matrix.charpoly_monic _).map _)
    ?_ ((Matrix.charpoly_monic _).map _) ?_ (roots_re_neg_of_weighted A22 w hw hneg) h1
    (Complex.ofReal_ne_zero.mpr hA2) (fun x _ => ?_) (fun x _ => ?_)
  · rw [(Matrix.charpoly_monic _).natDegree_map, Matrix.charpoly_natDegree_eq_dim,
      Fintype.card_sum, Fintype.card_fin]
  · rw [(Matrix.charpoly_monic _).natDegree_map, Matrix.charpoly_natDegree_eq_dim,
      Fintype.card_fin]
  · rw [(Matrix.charpoly_monic _).natDegree_map, Matrix.charpoly_natDegree_eq_dim]
  · have hc : Continuous fun s : ℝ => (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-C) (-A21)
        ((s * x) • (1 : Matrix F F ℝ) - A22)).det := by fun_prop
    have t := (hc.tendsto 0).comp hinv
    simp only [zero_mul, zero_smul, zero_sub] at t
    rw [det_slow_limit C A21 A22 hA] at t
    have t2 := (Complex.continuous_ofReal.tendsto _).comp t
    rw [eval_map_ofReal, ← Complex.ofReal_mul]
    refine t2.congr' ?_
    filter_upwards [hμ0] with i hi
    simp only [Function.comp_apply]
    rw [← eval_slow_scale C A21 A22 hi, eval_map_ofReal]
    push_cast
    rfl
  · have hc : Continuous fun s : ℝ => (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-(s • C))
        (-A21) (x • (1 : Matrix F F ℝ) - A22)).det := by fun_prop
    have t := (hc.tendsto 0).comp hinv
    have e : (fromBlocks (x • (1 : Matrix (Fin n) (Fin n) ℝ)) (-((0 : ℝ) • C))
        (-A21) (x • (1 : Matrix F F ℝ) - A22)).det = x ^ n * A22.charpoly.eval x := by
      rw [zero_smul, neg_zero, det_fromBlocks_zero₁₂, det_smul, det_one, mul_one, Fintype.card_fin,
        Matrix.eval_charpoly]
      congr 3
      ext i j
      simp [Matrix.diagonal_apply, Matrix.one_apply]
    rw [e] at t
    have t2 := (Complex.continuous_ofReal.tendsto _).comp t
    rw [eval_map_ofReal, ← Complex.ofReal_pow, ← Complex.ofReal_mul]
    refine t2.congr' ?_
    filter_upwards [hμ0] with i hi
    simp only [Function.comp_apply]
    rw [← eval_fast_scale C A21 A22 hi, ← Complex.ofReal_mul, eval_map_ofReal]
    push_cast
    rfl

end fastslow
end Mod_FastSlow

section Mod_SlowData

/-!
# Lemma A: the exact fast–slow block form of the reduced Jacobian

The reduced Jacobian is `T · (DG · B)`, so it has the same characteristic polynomial as
`(DG · B) · T`. In the coordinates `(Y, c, d)` (extents of the catalytic steps, kinase complexes,
phosphatase complexes) the latter matrix is *exactly* of the fast–slow form
`(0, C; μ A₂₁, μ A₂₂)`; here `Y_j = ∑_{i > j} Λ_i` with `Λ_i = s_i + c_i + d_i`.

A steady state enters only through the data `w, k, e, f, σ` of `SlowData`:
`c_j = w_j`, `d_{j+1} = k_j w_j` for `j < n` and `s_i = σ w_i` for `i ≤ n`.

* `SlowData.A22_neg`: the fast block `A₂₂` is negative definite for a weighted scalar product;
* `SlowData.det_rowB`: the characteristic polynomial of `K_slow` is the quotient of two explicit
  `(n+1) × (n+1)` determinants. This is proved by finite-sum matrix algebra only;
* `charpoly_reduced_eq`: the link with the mass-action network.
-/

open Finset Matrix


/-- The data of a steady state which enter the slow dynamics. -/
structure SlowData where
  /-- `w_j = c_j` for `j < n`, and `s_i = σ w_i` for `i ≤ n` -/
  w : ℕ → ℝ
  /-- the kinase catalytic rates -/
  k : ℕ → ℝ
  /-- free kinase -/
  e : ℝ
  /-- free phosphatase -/
  f : ℝ
  /-- the ratio `s_i / w_i` -/
  σ : ℝ

/-- Positivity and the conservation laws for the enzymes. -/
structure SlowData.Valid (D : SlowData) (n : ℕ) : Prop where
  w_pos : ∀ i, 0 < D.w i
  k_pos : ∀ i, 0 < D.k i
  e_pos : 0 < D.e
  f_pos : 0 < D.f
  σ_pos : 0 < D.σ
  sumE : D.e + ∑ i ∈ range n, D.w i = 1
  sumF : D.f + ∑ i ∈ range n, D.k i * D.w i = 1

namespace SlowData


/-- `c_i`, `0 ≤ i ≤ n`, with `c_n = 0`. -/
noncomputable def c (D : SlowData) (n : ℕ) (i : ℕ) : ℝ := if i < n then D.w i else 0
/-- `d_i`, `0 ≤ i ≤ n`, with `d_0 = 0`. -/
def d (D : SlowData) : ℕ → ℝ
  | 0 => 0
  | i + 1 => D.k i * D.w i
/-- `s_i`, `0 ≤ i ≤ n`. -/
def s (D : SlowData) (i : ℕ) : ℝ := D.σ * D.w i
/-- The steady-state flux `φ_j` at the site `j`. -/
def φ (D : SlowData) (j : ℕ) : ℝ := D.k j * D.w j
/-- The row of the total amount of substrate: `s_m + e c_m + f d_m`. -/
noncomputable def S (D : SlowData) (n : ℕ) (m : ℕ) : ℝ := D.s m + D.e * D.c n m + D.f * D.d m
/-- The row of `Y_j = ∑_{i > j} Λ_i`. -/
noncomputable def Y (D : SlowData) (n : ℕ) (j m : ℕ) : ℝ :=
  if m ≤ j then
    -(D.c n m * ∑ i ∈ Ico (j + 1) (n + 1), D.c n i + D.d m * ∑ i ∈ Ico (j + 1) (n + 1), D.d i)
  else D.S n m + D.c n m * ∑ i ∈ range (j + 1), D.c n i + D.d m * ∑ i ∈ range (j + 1), D.d i
/-- The row of the net flux `J_j = k_j c_j - d_{j+1}` along the fast-equilibrium manifold. -/
noncomputable def J (D : SlowData) (n : ℕ) (j m : ℕ) : ℝ :=
  D.φ j * ((if j = m then 1 else 0) - (if j + 1 = m then 1 else 0) + D.d m - D.c n m)

@[simp] theorem d_zero (D : SlowData) : D.d 0 = 0 := rfl
@[simp] theorem d_succ (D : SlowData) (i : ℕ) : D.d (i + 1) = D.φ i := rfl
theorem c_of_lt (D : SlowData) (n : ℕ) {i : ℕ} (h : i < n) : D.c n i = D.w i := if_pos h
@[simp] theorem c_self (D : SlowData) (n : ℕ) : D.c n n = 0 := if_neg (lt_irrefl n)


theorem Valid.φ_pos {D : SlowData} {n : ℕ} (h : D.Valid n) (j : ℕ) : 0 < D.φ j := mul_pos (h.k_pos j) (h.w_pos j)
theorem Valid.s_pos {D : SlowData} {n : ℕ} (h : D.Valid n) (j : ℕ) : 0 < D.s j := mul_pos h.σ_pos (h.w_pos j)

theorem Valid.sum_c {D : SlowData} {n : ℕ} (h : D.Valid n) : ∑ i ∈ range (n + 1), D.c n i = 1 - D.e := by
  have h1 : ∑ i ∈ range n, D.c n i = ∑ i ∈ range n, D.w i :=
    sum_congr rfl fun i hi => D.c_of_lt n (mem_range.mp hi)
  rw [sum_range_succ, c_self, h1]
  linarith [h.sumE]

theorem Valid.sum_d {D : SlowData} {n : ℕ} (h : D.Valid n) : ∑ i ∈ range (n + 1), D.d i = 1 - D.f := by
  have h1 := h.sumF
  rw [sum_range_succ', d_zero]
  simp only [d_succ, φ]
  linarith

theorem Valid.sum_c_split {D : SlowData} {n : ℕ} (h : D.Valid n) {j : ℕ} (hj : j ≤ n) :
    ∑ i ∈ range (j + 1), D.c n i + ∑ i ∈ Ico (j + 1) (n + 1), D.c n i = 1 - D.e := by
  rw [sum_range_add_sum_Ico _ (by omega), h.sum_c]

theorem Valid.sum_d_split {D : SlowData} {n : ℕ} (h : D.Valid n) {j : ℕ} (hj : j ≤ n) :
    ∑ i ∈ range (j + 1), D.d i + ∑ i ∈ Ico (j + 1) (n + 1), D.d i = 1 - D.f := by
  rw [sum_range_add_sum_Ico _ (by omega), h.sum_d]

/-- The first difference `S - Y_0 = Λ_0`. -/
theorem Valid.S_sub_Y_zero {D : SlowData} {n : ℕ} (h : D.Valid n) (m : ℕ) :
    D.S n m - D.Y n 0 m = (if 0 = m then D.s m + D.c n m + D.d m else 0) -
      D.c n 0 * D.c n m - D.d 0 * D.d m := by
  by_cases hm : m = 0
  · subst hm
    have h1 := h.sum_c_split (Nat.zero_le n)
    simp only [zero_add, sum_range_one] at h1
    simp only [Y, S, le_refl, if_true, d_zero, zero_add]
    linear_combination D.c n 0 * h1
  · simp [Y, hm, Ne.symm hm]
    ring

/-- The differences `Y_j - Y_{j+1} = Λ_{j+1}`. -/
theorem Valid.Y_sub_Y_succ {D : SlowData} {n : ℕ} (h : D.Valid n) {j : ℕ} (hj : j + 1 ≤ n) (m : ℕ) :
    D.Y n j m - D.Y n (j + 1) m = (if j + 1 = m then D.s m + D.c n m + D.d m else 0) -
      D.c n (j + 1) * D.c n m - D.d (j + 1) * D.d m := by
  have h1 := h.sum_c_split hj
  have h2 := h.sum_d_split hj
  have h3 := sum_range_succ (fun i => D.c n i) (j + 1)
  have h4 := sum_range_succ (fun i => D.d i) (j + 1)
  have h5 := h.sum_c_split (j := j) (by omega)
  have h6 := h.sum_d_split (j := j) (by omega)
  obtain hm | hm | hm := lt_trichotomy m (j + 1)
  · rw [if_neg (by omega), Y, Y, if_pos (by omega), if_pos (by omega)]
    linear_combination D.c n m * (h1 - h5 - h3) + D.d m * (h2 - h6 - h4)
  · subst hm
    rw [if_pos rfl, Y, Y, if_neg (by omega), if_pos le_rfl, S]
    linear_combination D.c n (j + 1) * (h1 - h3) + D.d (j + 1) * (h2 - h4)
  · rw [if_neg (by omega), Y, Y, if_neg (by omega), if_neg (by omega)]
    linear_combination -D.c n m * h3 - D.d m * h4

theorem Y_last {D : SlowData} {n : ℕ} {m : ℕ} (hm : m ≤ n) : D.Y n n m = 0 := by
  simp [Y, hm]

/-! ## The block matrices -/


/-- The slow rows `J_j = k_j c_j - d_{j+1}`. -/
def matC (D : SlowData) (n : ℕ) : Matrix (Fin n) (Fin n ⊕ Fin n) ℝ := fun j =>
  Sum.elim (fun i => if i = j then D.k j else 0) (fun i => if i = j then -1 else 0)

/-- The index `m` of the substrate `S_m` bound by a complex. -/
def sidx (n : ℕ) : Fin n ⊕ Fin n → ℕ := Sum.elim (fun j => (j : ℕ)) (fun j => (j : ℕ) + 1)
/-- The site of a complex. -/
def site (n : ℕ) : Fin n ⊕ Fin n → ℕ := Sum.elim (fun j => (j : ℕ)) (fun j => (j : ℕ))

/-- The block `A₂₁`. -/
noncomputable def A21 (D : SlowData) (n : ℕ) : Matrix (Fin n ⊕ Fin n) (Fin n) ℝ := fun r i =>
  D.φ (site n r) / D.s (sidx n r) *
    ((if (i : ℕ) + 1 = sidx n r then 1 else 0) - (if (i : ℕ) = sidx n r then 1 else 0))

/-- The coupling of two complexes through their common free enzyme. -/
noncomputable def enz (D : SlowData) (n : ℕ) : Fin n ⊕ Fin n → Fin n ⊕ Fin n → ℝ :=
  Sum.elim (fun _ => Sum.elim (fun _ => 1 / D.e) fun _ => 0)
    (fun _ => Sum.elim (fun _ => 0) fun _ => 1 / D.f)

/-- The total outflow rate of a complex, divided by `μ`. -/
def out (D : SlowData) (n : ℕ) : Fin n ⊕ Fin n → ℝ := Sum.elim (fun j => D.k j) (fun _ => 1)

/-- The block `A₂₂`. -/
noncomputable def A22 (D : SlowData) (n : ℕ) : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℝ := fun r r' =>
  -(D.φ (site n r) * (D.enz n r r' + if sidx n r' = sidx n r then 1 / D.s (sidx n r) else 0)) -
    if r' = r then D.out n r else 0


theorem sum_fin_ite {n : ℕ} (g : ℕ → ℝ) (a : ℕ) :
    ∑ i : Fin n, (if (i : ℕ) = a then g i else 0) = if a < n then g a else 0 := by
  rw [Fin.sum_univ_eq_sum_range (fun i => if i = a then g i else 0) n, sum_ite_eq']
  simp

/-- The total amount of `S_m` bound in complexes, in a perturbation `x`. -/
def bound {n : ℕ} (x : Fin n ⊕ Fin n → ℝ) (m : ℕ) : ℝ := ∑ r, if sidx n r = m then x r else 0

theorem A22_mulVec {D : SlowData} {n : ℕ} (x : Fin n ⊕ Fin n → ℝ) (r : Fin n ⊕ Fin n) :
    (D.A22 n *ᵥ x) r = -(D.φ (site n r) * (∑ r', D.enz n r r' * x r' +
      bound x (sidx n r) / D.s (sidx n r))) - D.out n r * x r := by
  have h : ∀ r', D.A22 n r r' * x r' = -(D.φ (site n r) * (D.enz n r r' * x r')) -
      D.φ (site n r) * ((if sidx n r' = sidx n r then x r' else 0) / D.s (sidx n r)) -
        if r' = r then D.out n r * x r' else 0 := by
    intro r'
    rw [A22]
    split_ifs <;> ring
  simp only [mulVec, dotProduct, h, sum_sub_distrib, sum_neg_distrib, ← mul_sum, ← sum_div]
  rw [bound, sum_ite_eq' univ r]
  simp
  ring

/-- **Lemma A (1).** The fast block is negative definite for the scalar product with weights
`1 / φ`. -/
theorem Valid.A22_neg {D : SlowData} {n : ℕ} (h : D.Valid n) (x : Fin n ⊕ Fin n → ℝ) (hx : x ≠ 0) :
    ∑ r, 1 / D.φ (site n r) * (x r * (D.A22 n *ᵥ x) r) < 0 := by
  have e1 : ∀ r, 1 / D.φ (site n r) * (x r * (D.A22 n *ᵥ x) r) =
      -(x r * ∑ r', D.enz n r r' * x r') - x r * (bound x (sidx n r) / D.s (sidx n r)) -
        D.out n r / D.φ (site n r) * x r ^ 2 := by
    intro r
    have := (h.φ_pos (site n r)).ne'
    rw [A22_mulVec]
    field_simp
    ring
  have e2 : ∑ r, x r * ∑ r', D.enz n r r' * x r' =
      1 / D.e * (∑ j, x (Sum.inl j)) ^ 2 + 1 / D.f * (∑ j, x (Sum.inr j)) ^ 2 := by
    simp only [Fintype.sum_sum_type, enz, Sum.elim_inl, Sum.elim_inr, zero_mul, sum_const_zero,
      add_zero, zero_add, ← mul_sum, ← sum_mul]
    ring
  have e3 : ∑ r, x r * (bound x (sidx n r) / D.s (sidx n r)) =
      ∑ m ∈ range (n + 1), bound x m ^ 2 / D.s m := by
    have : ∀ m, bound x m ^ 2 / D.s m =
        ∑ r, if sidx n r = m then x r * (bound x m / D.s m) else 0 := by
      intro m
      rw [sq, mul_div_assoc]
      nth_rewrite 1 [bound]
      rw [sum_mul]
      refine sum_congr rfl fun r _ => ?_
      split_ifs <;> simp
    simp only [this]
    rw [sum_comm]
    refine sum_congr rfl fun r _ => ?_
    rw [sum_ite_eq, if_pos]
    rw [mem_range]
    rcases r with j | j <;> simp only [sidx, Sum.elim_inl, Sum.elim_inr] <;> omega
  have hout : ∀ r, 0 < D.out n r / D.φ (site n r) := by
    intro r
    refine div_pos ?_ (h.φ_pos _)
    rcases r with j | j
    · exact h.k_pos j
    · exact one_pos
  simp only [e1, sum_sub_distrib, sum_neg_distrib, e2, e3]
  have p1 : 0 ≤ 1 / D.e * (∑ j, x (Sum.inl j)) ^ 2 :=
    mul_nonneg (one_div_pos.mpr h.e_pos).le (sq_nonneg _)
  have p2 : 0 ≤ 1 / D.f * (∑ j, x (Sum.inr j)) ^ 2 :=
    mul_nonneg (one_div_pos.mpr h.f_pos).le (sq_nonneg _)
  have p3 : 0 ≤ ∑ m ∈ range (n + 1), bound x m ^ 2 / D.s m :=
    sum_nonneg fun m _ => div_nonneg (sq_nonneg _) (h.s_pos m).le
  have p4 : 0 < ∑ r, D.out n r / D.φ (site n r) * x r ^ 2 := by
    obtain ⟨r, hr⟩ := Function.ne_iff.mp hx
    refine sum_pos' (fun r _ => mul_nonneg (hout r).le (sq_nonneg _)) ⟨r, mem_univ _, ?_⟩
    exact mul_pos (hout r) (by have : x r ≠ 0 := hr; positivity)
  linarith

/-! ## The fast-equilibrium manifold -/


/-- The matrix of the rows `Y_j`. -/
noncomputable def matY (D : SlowData) (n : ℕ) : Matrix (Fin n) (Fin (n + 1)) ℝ := fun j m => D.Y n j m

/-- The logarithmic derivatives of the complexes on the fast-equilibrium manifold:
`c_j (δ_{j,m} - c_m)` and `d_{j+1} (δ_{j+1,m} - d_m)`. -/
noncomputable def matX (D : SlowData) (n : ℕ) : Matrix (Fin n ⊕ Fin n) (Fin (n + 1)) ℝ :=
  Sum.elim (fun j m => D.w j * ((if (j : ℕ) = m then 1 else 0) - D.c n m))
    (fun j m => D.φ j * ((if (j : ℕ) + 1 = m then 1 else 0) - D.d m))

/-- The influence of the total amount of substrate on the fast equations. -/
noncomputable def vecS (D : SlowData) (n : ℕ) : Fin n ⊕ Fin n → ℝ := fun r =>
  if sidx n r = 0 then D.φ (site n r) / D.s 0 else 0


/-- `C X = J`. -/
theorem matC_mul_matX {D : SlowData} {n : ℕ} (j : Fin n) (m : Fin (n + 1)) : (D.matC n * D.matX n) j m = D.J n j m := by
  rw [Matrix.mul_apply, Fintype.sum_sum_type]
  simp only [matC, matX, Sum.elim_inl, Sum.elim_inr, ite_mul, zero_mul, sum_ite_eq', mem_univ,
    if_true, J, φ]
  ring

theorem Valid.sum_matX_inl {D : SlowData} {n : ℕ} (h : D.Valid n) (m : Fin (n + 1)) :
    ∑ i : Fin n, D.matX n (Sum.inl i) m = D.e * D.c n m := by
  have e1 : ∀ i : Fin n, D.matX n (Sum.inl i) m =
      (if (i : ℕ) = m then D.w i else 0) - D.w i * D.c n m := by
    intro i
    simp only [matX, Sum.elim_inl]
    split_ifs <;> ring
  simp only [e1, sum_sub_distrib, ← sum_mul]
  rw [sum_fin_ite, Fin.sum_univ_eq_sum_range D.w n, ← c]
  linear_combination -D.c n m * h.sumE

theorem Valid.sum_matX_inr {D : SlowData} {n : ℕ} (h : D.Valid n) (m : Fin (n + 1)) :
    ∑ i : Fin n, D.matX n (Sum.inr i) m = D.f * D.d m := by
  have e1 : ∀ i : Fin n, D.matX n (Sum.inr i) m =
      (if (i : ℕ) + 1 = m then D.φ i else 0) - D.φ i * D.d m := by
    intro i
    simp only [matX, Sum.elim_inr]
    split_ifs <;> ring
  have e2 : ∑ i : Fin n, (if (i : ℕ) + 1 = m then D.φ i else 0) = D.d m := by
    obtain ⟨m, hm⟩ := m
    cases m with
    | zero => simp
    | succ m =>
      simp only [Nat.add_right_cancel_iff, d_succ]
      rw [sum_fin_ite, if_pos (by omega)]
  have e3 := h.sumF
  simp only [e1, sum_sub_distrib, ← sum_mul]
  rw [e2, Fin.sum_univ_eq_sum_range D.φ n]
  change D.f + ∑ i ∈ range n, D.φ i = 1 at e3
  linear_combination -D.d m * e3

/-- The amount of `S_m'` bound in complexes on the fast-equilibrium manifold. -/
theorem bound_matX {D : SlowData} {n : ℕ} {a : ℕ} (ha : a ≤ n) (m : Fin (n + 1)) :
    bound (fun r => D.matX n r m) a =
      (if a = m then D.c n m + D.d m else 0) - D.c n a * D.c n m - D.d a * D.d m := by
  have e0 : bound (fun r => D.matX n r m) a =
      ∑ i : Fin n, (if (i : ℕ) = a then D.w i * ((if (i : ℕ) = m then 1 else 0) - D.c n m) else 0) +
        ∑ i : Fin n, (if (i : ℕ) + 1 = a then
          D.φ i * ((if (i : ℕ) + 1 = m then 1 else 0) - D.d m) else 0) := by
    rw [bound, Fintype.sum_sum_type]
    rfl
  rw [e0, sum_fin_ite (fun i => D.w i * ((if i = (m : ℕ) then 1 else 0) - D.c n m)) a]
  have e1 : (if a < n then D.w a * ((if a = (m : ℕ) then 1 else 0) - D.c n m) else 0) =
      (if a = m then D.c n m else 0) - D.c n a * D.c n m := by
    simp only [c]
    split_ifs <;> first | omega | (subst_vars; ring)
  have e2 : ∑ i : Fin n, (if (i : ℕ) + 1 = a then
      D.φ i * ((if (i : ℕ) + 1 = m then 1 else 0) - D.d m) else 0) =
      (if a = m then D.d m else 0) - D.d a * D.d m := by
    cases a with
    | zero =>
      by_cases hm : 0 = (m : ℕ)
      · simp [← hm]
      · simp [hm]
    | succ a =>
      simp only [Nat.add_right_cancel_iff]
      rw [sum_fin_ite (fun i => D.φ i * ((if i + 1 = (m : ℕ) then 1 else 0) - D.d m)) a,
        if_pos (by omega), d_succ]
      split_ifs with h1
      · rw [← h1, d_succ]; ring
      · ring
  rw [e1, e2]
  split_ifs <;> ring

/-- The slow coordinates enter the fast equations through the differences `Y_{a-1} - Y_a`. -/
theorem sum_diff_Y {D : SlowData} {n : ℕ} {a : ℕ} (ha : a ≤ n) (m : Fin (n + 1)) :
    ∑ i : Fin n, ((if (i : ℕ) + 1 = a then (1 : ℝ) else 0) - (if (i : ℕ) = a then 1 else 0)) *
      D.matY n i m = (if a = 0 then 0 else D.Y n (a - 1) m) - D.Y n a m := by
  simp only [sub_mul, ite_mul, one_mul, zero_mul, sum_sub_distrib, matY]
  rw [sum_fin_ite (fun i => D.Y n i m) a]
  congr 1
  · cases a with
    | zero => simp
    | succ a =>
      simp only [Nat.add_right_cancel_iff]
      rw [sum_fin_ite (fun i => D.Y n i m) a, if_pos (by omega), if_neg (by omega)]
      simp
  · split_ifs with h1
    · rfl
    · have : a = n := by omega
      subst this
      exact (Y_last (by omega)).symm

/-- **Lemma A (3)**, the algebraic form of the fast equations: `A₂₁ Y + a_S S + A₂₂ X = 0`. -/
theorem Valid.fast_eq {D : SlowData} {n : ℕ} (h : D.Valid n) (r : Fin n ⊕ Fin n) (m : Fin (n + 1)) :
    (D.A21 n * D.matY n) r m + D.vecS n r * D.S n m + (D.A22 n * D.matX n) r m = 0 := by
  have ha : sidx n r ≤ n := by
    rcases r with j | j <;> simp only [sidx, Sum.elim_inl, Sum.elim_inr] <;> omega
  have e1 : (D.A21 n * D.matY n) r m = D.φ (site n r) / D.s (sidx n r) *
      ((if sidx n r = 0 then 0 else D.Y n (sidx n r - 1) m) - D.Y n (sidx n r) m) := by
    rw [← sum_diff_Y ha, Matrix.mul_apply, mul_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [A21]
    ring
  have e2 : (D.A22 n * D.matX n) r m = (D.A22 n *ᵥ fun r => D.matX n r m) r := rfl
  have e3 : D.vecS n r * D.S n m = D.φ (site n r) / D.s (sidx n r) *
      (if sidx n r = 0 then D.S n m else 0) := by
    rw [vecS]
    split_ifs with h0
    · rw [h0]
    · simp
  have e4 : (if sidx n r = 0 then 0 else D.Y n (sidx n r - 1) m) - D.Y n (sidx n r) m +
      (if sidx n r = 0 then D.S n m else 0) =
      (if sidx n r = m then D.s m + D.c n m + D.d m else 0) - D.c n (sidx n r) * D.c n m -
        D.d (sidx n r) * D.d m := by
    cases hr : sidx n r with
    | zero =>
      rw [if_pos rfl, if_pos rfl, ← h.S_sub_Y_zero]
      ring
    | succ a =>
      rw [if_neg (by omega), if_neg (by omega), ← h.Y_sub_Y_succ (by omega), Nat.add_sub_cancel]
      ring
  have e5 : ∑ r', D.enz n r r' * D.matX n r' m + D.out n r / D.φ (site n r) * D.matX n r m =
      if sidx n r = m then 1 else 0 := by
    rw [Fintype.sum_sum_type]
    rcases r with j | j
    · have t1 : ∑ i : Fin n, D.enz n (Sum.inl j) (Sum.inl i) * D.matX n (Sum.inl i) m =
          1 / D.e * (D.e * D.c n m) := by
        rw [← h.sum_matX_inl, mul_sum]
        rfl
      have t2 : ∑ i : Fin n, D.enz n (Sum.inl j) (Sum.inr i) * D.matX n (Sum.inr i) m = 0 :=
        sum_eq_zero fun i _ => zero_mul _
      rw [t1, t2]
      change 1 / D.e * (D.e * D.c n m) + 0 + D.k j / (D.k j * D.w j) *
        (D.w j * ((if (j : ℕ) = m then 1 else 0) - D.c n m)) = if (j : ℕ) = m then 1 else 0
      have h1 := h.e_pos.ne'
      have h2 := (h.k_pos j).ne'
      have h3 := (h.w_pos j).ne'
      field_simp
      ring
    · have t1 : ∑ i : Fin n, D.enz n (Sum.inr j) (Sum.inr i) * D.matX n (Sum.inr i) m =
          1 / D.f * (D.f * D.d m) := by
        rw [← h.sum_matX_inr, mul_sum]
        rfl
      have t2 : ∑ i : Fin n, D.enz n (Sum.inr j) (Sum.inl i) * D.matX n (Sum.inl i) m = 0 :=
        sum_eq_zero fun i _ => zero_mul _
      rw [t1, t2]
      change 0 + 1 / D.f * (D.f * D.d m) + 1 / D.φ j *
        (D.φ j * ((if (j : ℕ) + 1 = m then 1 else 0) - D.d m)) = if (j : ℕ) + 1 = m then 1 else 0
      have h1 := h.f_pos.ne'
      have h2 := (h.φ_pos j).ne'
      field_simp
      ring
  have h1 := (h.s_pos (sidx n r)).ne'
  have h2 := (h.φ_pos (site n r)).ne'
  rw [e1, e3, e2, A22_mulVec, bound_matX ha]
  have e6 : (if sidx n r = m then D.s m + D.c n m + D.d m else 0) =
      D.s (sidx n r) * (if sidx n r = m then 1 else 0) +
        (if sidx n r = m then D.c n m + D.d m else 0) := by
    split_ifs with h0
    · rw [h0]; ring
    · ring
  rw [e6] at e4
  have e7 : D.out n r * D.matX n r m =
      D.φ (site n r) * (D.out n r / D.φ (site n r) * D.matX n r m) := by
    field_simp
  rw [e7]
  have e8 : D.φ (site n r) / D.s (sidx n r) * D.s (sidx n r) = D.φ (site n r) := by
    field_simp
  linear_combination D.φ (site n r) / D.s (sidx n r) * e4 - D.φ (site n r) * e5 +
    (if sidx n r = m then 1 else 0) * e8

/-! ## The characteristic polynomial of `K_slow` -/


/-- The slow matrix of the data. -/
noncomputable def K (D : SlowData) (n : ℕ) : Matrix (Fin n) (Fin n) ℝ := slowK (D.matC n) (D.A21 n) (D.A22 n)

/-- The rows `S` and `Y_j - 1_{j < p} S`. -/
noncomputable def rowM (D : SlowData) (n : ℕ) (p : ℕ) : ℕ → ℕ → ℝ
  | 0, m => D.S n m
  | j + 1, m => D.Y n j m - if j < p then D.S n m else 0

/-- The rows `S` and `x (Y_j - 1_{j < p} S) - J_j`. -/
noncomputable def rowB (D : SlowData) (n : ℕ) (p : ℕ) (x : ℝ) : ℕ → ℕ → ℝ
  | 0, m => D.S n m
  | j + 1, m => x * (D.Y n j m - if j < p then D.S n m else 0) - D.J n j m


/-- `K_slow Y + v S = J`, where `v = -C A₂₂⁻¹ a_S`. -/
theorem Valid.K_mul_matY {D : SlowData} {n : ℕ} (h : D.Valid n) (j : Fin n) (m : Fin (n + 1)) :
    (D.K n * D.matY n) j m = D.J n j m +
      (D.matC n * (D.A22 n)⁻¹ * Matrix.replicateCol (Fin 1) (D.vecS n)) j 0 * D.S n m := by
  have hA : IsUnit (D.A22 n).det := isUnit_iff_ne_zero.mpr
    (det_neg_ne_zero_of_weighted _ (fun r => 1 / D.φ (site n r)) h.A22_neg)
  have h1 : D.A21 n * D.matY n = -(D.A22 n * D.matX n) -
      Matrix.replicateCol (Fin 1) (D.vecS n) * Matrix.replicateRow (Fin 1) fun m : Fin (n + 1) =>
        D.S n m := by
    ext r m
    have := h.fast_eq r m
    simp only [Matrix.sub_apply, Matrix.neg_apply, Matrix.mul_apply, Matrix.replicateCol_apply,
      Matrix.replicateRow_apply, univ_unique, sum_const, card_singleton, one_smul] at this ⊢
    linarith
  have h2 : D.K n * D.matY n = D.matC n * D.matX n +
      D.matC n * (D.A22 n)⁻¹ * Matrix.replicateCol (Fin 1) (D.vecS n) *
        Matrix.replicateRow (Fin 1) fun m : Fin (n + 1) => D.S n m := by
    rw [K, slowK, Matrix.neg_mul, Matrix.mul_assoc, h1, Matrix.mul_sub, Matrix.mul_neg,
      Matrix.mul_assoc (D.matC n), ← Matrix.mul_assoc (D.A22 n)⁻¹, Matrix.nonsing_inv_mul _ hA,
      Matrix.one_mul]
    simp only [Matrix.mul_assoc]
    abel
  rw [h2, Matrix.add_apply, matC_mul_matX]
  congr 1
  rw [Matrix.mul_apply]
  simp

/-- A bordered determinant. -/
theorem border_det {n : ℕ} (X : Matrix (Fin n) (Fin n) ℝ) (v : Fin n → ℝ)
    (M B : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ) (h0 : ∀ m, B 0 m = M 0 m)
    (h1 : ∀ i m, B (Fin.succ i) m = v i * M 0 m + ∑ j, X i j * M (Fin.succ j) m) :
    B.det = X.det * M.det := by
  let N : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
    Matrix.of (Fin.cons (Fin.cons 1 0) fun i => Fin.cons (v i) (X i))
  have hN : N.det = X.det := by
    rw [Matrix.det_succ_row_zero, Fin.sum_univ_succ]
    have : N.submatrix Fin.succ (Fin.succAbove 0) = X := by
      ext i j
      simp [N]
    rw [this]
    simp [N]
  have hB : B = N * M := by
    ext i m
    rw [Matrix.mul_apply, Fin.sum_univ_succ]
    refine Fin.cases ?_ (fun i => ?_) i
    · simp [N, h0]
    · simp [N, h1]
  rw [hB, Matrix.det_mul, hN]

/-- **The slow characteristic polynomial** as a quotient of explicit determinants. -/
theorem Valid.det_rowB {D : SlowData} {n : ℕ} (h : D.Valid n) (p : ℕ) (x : ℝ) :
    (Matrix.of fun i m : Fin (n + 1) => D.rowB n p x i m).det =
      (D.K n).charpoly.eval x * (Matrix.of fun i m : Fin (n + 1) => D.rowM n p i m).det := by
  rw [Matrix.eval_charpoly]
  refine border_det _ (fun j => (D.matC n * (D.A22 n)⁻¹ *
    Matrix.replicateCol (Fin 1) (D.vecS n)) j 0 - x * (if (j : ℕ) < p then 1 else 0) +
      ∑ i, (Matrix.scalar (Fin n) x - D.K n) j i * (if (i : ℕ) < p then 1 else 0)) _ _ (fun m => rfl)
    fun j m => ?_
  have h1 := h.K_mul_matY j m
  simp only [Matrix.of_apply, Fin.val_zero, Fin.val_succ, rowB, rowM]
  have h2 : ∀ i : Fin n, (Matrix.scalar (Fin n) x - D.K n) j i *
      (D.Y n i m - if (i : ℕ) < p then D.S n m else 0) =
      x * (if j = i then D.matY n i m else 0) - D.K n j i * D.matY n i m -
        (Matrix.scalar (Fin n) x - D.K n) j i * (if (i : ℕ) < p then 1 else 0) * D.S n m := by
    intro i
    simp only [Matrix.sub_apply, Matrix.scalar_apply, Matrix.diagonal_apply, matY]
    split_ifs <;> ring
  simp only [h2, sum_sub_distrib, ← sum_mul, ← mul_sum, sum_ite_eq, mem_univ, if_true]
  rw [← Matrix.mul_apply, h1, matY]
  split_ifs <;> ring

end SlowData

/-! ## The link with the mass-action network -/

section link


/-- The coordinates `(Y, c, d)`: the catalytic extents, the kinase complexes, the phosphatase
complexes. -/
noncomputable def extEquiv (n : ℕ) : Fin n ⊕ (Fin n ⊕ Fin n) ≃ Fin (3 * n) :=
  Equiv.ofBijective (Sum.elim zD (Sum.elim zC zS)) (by
    constructor
    · rintro (i | i | i) (j | j | j) h <;>
        simp only [Sum.elim_inl, Sum.elim_inr, zC, zD, zS, Fin.mk.injEq] at h <;>
        first | (exfalso; omega) | (congr; ext; omega)
    · intro k
      obtain ⟨j, rfl | rfl | rfl⟩ := z_cases k
      · exact ⟨Sum.inr (Sum.inl j), rfl⟩
      · exact ⟨Sum.inl j, rfl⟩
      · exact ⟨Sum.inr (Sum.inr j), rfl⟩)

section species

theorem liftL_T_E {n : ℕ} (ξ : Fin (3 * n) → ℝ) : liftL n (T n *ᵥ ξ) idxE = -∑ j, ξ (zC j) := by
  change 0 - ∑ j, (T n *ᵥ ξ) (zC j) = _
  simp [T_mulVec_zC]
theorem liftL_T_F {n : ℕ} (ξ : Fin (3 * n) → ℝ) : liftL n (T n *ᵥ ξ) idxF = -∑ j, ξ (zS j) := by
  change 0 - ∑ j, (T n *ᵥ ξ) (zD j) = _
  simp [T_mulVec_zD]
theorem liftL_T_C {n : ℕ} (ξ : Fin (3 * n) → ℝ) (j : Fin n) : liftL n (T n *ᵥ ξ) (idxC j) = ξ (zC j) := by
  change lift 0 (T n *ᵥ ξ) (idxC j) = _
  rw [lift_C, T_mulVec_zC]
theorem liftL_T_D {n : ℕ} (ξ : Fin (3 * n) → ℝ) (j : Fin n) : liftL n (T n *ᵥ ξ) (idxD j) = ξ (zS j) := by
  change lift 0 (T n *ᵥ ξ) (idxD j) = _
  rw [lift_D, T_mulVec_zD]

/-- Along a perturbation `ξ` of the extents, `S_i` is produced by the catalytic steps and consumed
by the complexes. -/
theorem liftL_T_S {n : ℕ} (ξ : Fin (3 * n) → ℝ) (i : Fin (n + 1)) : liftL n (T n *ᵥ ξ) (idxS i) =
    ∑ j : Fin n, ((if (j : ℕ) + 1 = i then (1 : ℝ) else 0) - (if (j : ℕ) = i then 1 else 0)) *
        ξ (zD j) -
      (∑ j : Fin n, (if (j : ℕ) = i then ξ (zC j) else 0) +
        ∑ j : Fin n, (if (j : ℕ) + 1 = i then ξ (zS j) else 0)) := by
  refine Fin.cases ?_ (fun i => ?_) i
  · change 0 - ∑ j, ((T n *ᵥ ξ) (zC j) + (T n *ᵥ ξ) (zD j) + (T n *ᵥ ξ) (zS j)) = _
    simp only [T_mulVec_zC, T_mulVec_zD, T_mulVec_zS, sum_add_distrib, sum_sub_distrib,
      Fin.val_zero, Nat.add_eq_zero_iff, one_ne_zero, and_false, if_false, zero_sub, sum_const_zero,
      add_zero]
    have h : ∑ j : Fin n, ∑ j' : Fin n, (if (j : ℕ) + 1 = j' then ξ (zC j') + ξ (zD j') else 0) =
        ∑ j' : Fin n, (ξ (zC j') + ξ (zD j')) -
          ∑ j' : Fin n, (if (j' : ℕ) = 0 then ξ (zC j') + ξ (zD j') else 0) := by
      rw [sum_comm, ← sum_sub_distrib]
      refine sum_congr rfl fun j' _ => ?_
      by_cases h0 : (j' : ℕ) = 0
      · rw [if_pos h0, sub_self]
        exact sum_eq_zero fun j _ => if_neg (by omega)
      · rw [if_neg h0, sub_zero, sum_eq_single (⟨j' - 1, by omega⟩ : Fin n)]
        · rw [if_pos]
          simp only
          omega
        · intro b _ hb
          rw [if_neg]
          intro h1
          exact hb (Fin.ext (by simp only; omega))
        · simp
    have h2 : ∑ j : Fin n, (if (j : ℕ) = 0 then ξ (zC j) + ξ (zD j) else 0) =
        ∑ j : Fin n, (if (j : ℕ) = 0 then ξ (zC j) else 0) -
          ∑ j : Fin n, -(if (j : ℕ) = 0 then (1 : ℝ) else 0) * ξ (zD j) := by
      rw [← sum_sub_distrib]
      refine sum_congr rfl fun j _ => ?_
      split_ifs <;> ring
    rw [h, h2, sum_add_distrib]
    change _ = ∑ j : Fin n, -(if (j : ℕ) = 0 then (1 : ℝ) else 0) * ξ (zD j) -
      ∑ j : Fin n, (if (j : ℕ) = 0 then ξ (zC j) else 0)
    ring
  · change lift 0 (T n *ᵥ ξ) (idxS i.succ) = _
    rw [lift_S_succ, T_mulVec_zS]
    simp only [Fin.val_succ, Nat.add_right_cancel_iff]
    have h1 : ξ (zD i) = ∑ j : Fin n, (if (j : ℕ) = i then (1 : ℝ) else 0) * ξ (zD j) := by
      rw [sum_eq_single i]
      · simp
      · intro b _ hb
        rw [if_neg (fun h => hb (Fin.ext h)), zero_mul]
      · simp
    have h2 : ξ (zS i) = ∑ j : Fin n, (if (j : ℕ) = i then ξ (zS j) else 0) := by
      rw [sum_eq_single i]
      · simp
      · intro b _ hb
        rw [if_neg (fun h => hb (Fin.ext h))]
      · simp
    rw [h1, h2, ← sum_sub_distrib, ← sum_sub_distrib, ← sum_add_distrib, ← sum_sub_distrib]
    refine sum_congr rfl fun j _ => ?_
    simp only [eq_comm (a := (i : ℕ) + 1)]
    split_ifs <;> ring

end species

/-- The relations between the rate constants, the steady state `x` and the data `D` which put the
reduced Jacobian in fast–slow form. -/
structure FastSlowAt {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) (D : SlowData) (μ : ℝ) :
    Prop where
  hE : x idxE = D.e
  hF : x idxF = D.f
  hS : ∀ i : Fin (n + 1), x (idxS i) = D.s i
  hk3 : ∀ j : Fin n, (κ.k3 j : ℝ) = D.k j
  hl3 : ∀ j : Fin n, (κ.l3 j : ℝ) = 1
  hK : ∀ j : Fin n, (κ.k2 j : ℝ) + κ.k3 j = μ * D.k j
  hL : ∀ j : Fin n, (κ.l2 j : ℝ) + κ.l3 j = μ
  h1 : ∀ j : Fin n, (κ.k1 j : ℝ) * (D.e * D.s j) = μ * D.φ j
  h2 : ∀ j : Fin n, (κ.l1 j : ℝ) * (D.f * D.s (j + 1)) = μ * D.φ j

open SlowData in
/-- `DG(x) · B · T` is the fast–slow block matrix, in the coordinates `(Y, c, d)`. -/
theorem dG_liftL_T {n : ℕ} {κ : RateConstants n} {x : Fin (3 * n + 3) → ℝ} {D : SlowData} {μ : ℝ}
    (hD : D.Valid n) (h : FastSlowAt κ x D μ) :
    dG κ x ∘ₗ liftL n ∘ₗ toLin' (T n) =
      toLin' (Matrix.reindex (extEquiv n) (extEquiv n)
        (fastSlow (D.matC n) (D.A21 n) (D.A22 n) μ)) := by
  refine LinearMap.ext fun ξ => ?_
  have hR : toLin' (Matrix.reindex (extEquiv n) (extEquiv n)
      (fastSlow (D.matC n) (D.A21 n) (D.A22 n) μ)) ξ =
      (fastSlow (D.matC n) (D.A21 n) (D.A22 n) μ *ᵥ (ξ ∘ extEquiv n)) ∘ (extEquiv n).symm := by
    rw [toLin'_apply, Matrix.reindex_apply, Matrix.submatrix_mulVec_equiv, Equiv.symm_symm]
  have hv : ξ ∘ extEquiv n = Sum.elim (fun j => ξ (zD j))
      (Sum.elim (fun j => ξ (zC j)) fun j => ξ (zS j)) := by
    ext r
    rcases r with j | j | j <;> rfl
  rw [hR, hv, fastSlow, fromBlocks_mulVec]
  simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, zero_mulVec, zero_add]
  ext k
  obtain ⟨r, rfl⟩ := (extEquiv n).surjective k
  rw [Function.comp_apply, Equiv.symm_apply_apply]
  change dG κ x (liftL n (T n *ᵥ ξ)) _ = _
  have hbd : ∀ a : ℕ, bound (Sum.elim (fun j => ξ (zC j)) fun j => ξ (zS j)) a =
      ∑ j : Fin n, (if (j : ℕ) = a then ξ (zC j) else 0) +
        ∑ j : Fin n, (if (j : ℕ) + 1 = a then ξ (zS j) else 0) := by
    intro a
    rw [bound, Fintype.sum_sum_type]
    rfl
  have hA21 : ∀ r, (D.A21 n *ᵥ fun j => ξ (zD j)) r = D.φ (site n r) / D.s (sidx n r) *
      ∑ j : Fin n, ((if (j : ℕ) + 1 = sidx n r then (1 : ℝ) else 0) -
        (if (j : ℕ) = sidx n r then 1 else 0)) * ξ (zD j) := by
    intro r
    simp only [mulVec, dotProduct, A21, mul_sum]
    exact sum_congr rfl fun j _ => by ring
  have hs := fun i => (hD.s_pos i).ne'
  have he := hD.e_pos.ne'
  have hf := hD.f_pos.ne'
  rcases r with j | j | j
  · change dG κ x (liftL n (T n *ᵥ ξ)) (zD j) = _
    rw [dG_zD, liftL_T_C, liftL_T_D, h.hk3, h.hl3]
    simp [matC, mulVec, dotProduct]
    ring
  · change dG κ x (liftL n (T n *ᵥ ξ)) (zC j) = _
    rw [dG_zC, liftL_T_C, liftL_T_E, liftL_T_S, h.hE, h.hS, h.hK]
    rw [Sum.elim_inr, smul_mulVec, smul_mulVec, Pi.add_apply, Pi.smul_apply, Pi.smul_apply,
      A22_mulVec, hA21, hbd]
    have e1 : ∑ r', D.enz n (Sum.inl j) r' * (Sum.elim (fun j => ξ (zC j)) fun j => ξ (zS j)) r' =
        1 / D.e * ∑ j, ξ (zC j) := by
      rw [Fintype.sum_sum_type, mul_sum]
      simp [enz]
    rw [e1]
    change _ = μ • (D.φ j / D.s j * ∑ i : Fin n, ((if (i : ℕ) + 1 = j then (1 : ℝ) else 0) -
      (if (i : ℕ) = j then 1 else 0)) * ξ (zD i)) + μ • (-(D.φ j * (1 / D.e * ∑ j, ξ (zC j) +
        (∑ i : Fin n, (if (i : ℕ) = j then ξ (zC i) else 0) +
          ∑ i : Fin n, (if (i : ℕ) + 1 = j then ξ (zS i) else 0)) / D.s j)) - D.k j * ξ (zC j))
    have h1 := h.h1 j
    have h2 : (κ.k1 j : ℝ) = μ * D.φ j / (D.e * D.s j) := by
      rw [eq_div_iff (mul_ne_zero he (hs j)), h1]
    rw [h2, Fin.val_castSucc]
    simp only [smul_eq_mul]
    have := hs j
    field_simp
    ring
  · change dG κ x (liftL n (T n *ᵥ ξ)) (zS j) = _
    rw [dG_zS, liftL_T_D, liftL_T_F, liftL_T_S, h.hF, h.hS, h.hL]
    rw [Sum.elim_inr, smul_mulVec, smul_mulVec, Pi.add_apply, Pi.smul_apply, Pi.smul_apply,
      A22_mulVec, hA21, hbd]
    have e1 : ∑ r', D.enz n (Sum.inr j) r' * (Sum.elim (fun j => ξ (zC j)) fun j => ξ (zS j)) r' =
        1 / D.f * ∑ j, ξ (zS j) := by
      rw [Fintype.sum_sum_type, mul_sum]
      simp [enz]
    rw [e1]
    change _ = μ • (D.φ j / D.s (j + 1) * ∑ i : Fin n,
      ((if (i : ℕ) + 1 = j + 1 then (1 : ℝ) else 0) - (if (i : ℕ) = j + 1 then 1 else 0)) *
        ξ (zD i)) + μ • (-(D.φ j * (1 / D.f * ∑ j, ξ (zS j) +
        (∑ i : Fin n, (if (i : ℕ) = j + 1 then ξ (zC i) else 0) +
          ∑ i : Fin n, (if (i : ℕ) + 1 = j + 1 then ξ (zS i) else 0)) / D.s (j + 1))) -
            1 * ξ (zS j))
    have h1 := h.h2 j
    have h2 : (κ.l1 j : ℝ) = μ * D.φ j / (D.f * D.s (j + 1)) := by
      rw [eq_div_iff (mul_ne_zero hf (hs _)), h1]
    rw [h2, Fin.val_succ]
    simp only [smul_eq_mul]
    have := hs (j + 1)
    field_simp
    ring

/-- **Lemma A**, exact fast–slow form: the reduced Jacobian has the characteristic polynomial of the
fast–slow block matrix of the data. -/
theorem charpoly_reduced_eq {n : ℕ} {κ : RateConstants n} {ω : Fin 3 → ℝ} {x : Fin (3 * n + 3) → ℝ}
    (hx : Z n x = ω) {D : SlowData} {μ : ℝ} (hD : D.Valid n) (h : FastSlowAt κ x D μ) :
    LinearMap.charpoly ((fderiv ℝ (reducedODE κ ω) (P n x) :
        (Fin (3 * n) → ℝ) →L[ℝ] (Fin (3 * n) → ℝ)) : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) =
      (fastSlow (D.matC n) (D.A21 n) (D.A22 n) μ).charpoly := by
  have h1 : ∀ f g : (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ),
      LinearMap.charpoly (f ∘ₗ g) = LinearMap.charpoly (g ∘ₗ f) := by
    intro f g
    rw [← Matrix.toLin'_toMatrix' (f ∘ₗ g), ← Matrix.toLin'_toMatrix' (g ∘ₗ f),
      Matrix.charpoly_toLin', Matrix.charpoly_toLin', LinearMap.toMatrix'_comp,
      LinearMap.toMatrix'_comp, Matrix.charpoly_mul_comm]
  rw [← hx, fderiv_reducedODE, h1, LinearMap.comp_assoc, dG_liftL_T hD h, Matrix.charpoly_toLin',
    Matrix.charpoly_reindex]

end link
end Mod_SlowData

section Mod_LimitMatrix

/-!
# Lemma D: the limit of the slow characteristic polynomial as `τ → 0⁺`

By `SlowData.Valid.det_rowB` the characteristic polynomial of `K_slow` is a quotient of two explicit
`(n+1) × (n+1)` determinants. After rescaling the rows (by `f`, by the fluxes `φ_j` for `j ≠ p`, and
by `ε = f + c_{p+1} + c_{p-1}` for the dominant site `p`), all entries converge. The limit only
depends on the limits `F, R, L ≥ 0` of `f/ε, c_{p+1}/ε, c_{p-1}/ε`, which satisfy `F + R + L = 1`,
so that all the cases of the paper proof are treated simultaneously: the limit of the characteristic
polynomial is `(X + 1)^n (1 - θ / (X + 1)²)` with `θ = (R + L) / (F/2 + R + L) ≥ 0`. It has at most
one root with nonnegative real part.
-/

open Finset Matrix Filter Topology


/-! ## Linear algebra of the limit matrices -/

/-- The Kronecker symbol on `ℕ`, with real values. -/
def dl (a b : ℕ) : ℝ := if a = b then 1 else 0

@[simp] theorem dl_self (a : ℕ) : dl a a = 1 := if_pos rfl
theorem dl_ne {a b : ℕ} (h : a ≠ b) : dl a b = 0 := if_neg h
@[simp] theorem dl_succ (a b : ℕ) : dl (a + 1) (b + 1) = dl a b := by
  simp [dl]

theorem sum_dl {N a : ℕ} (ha : a < N) (g : ℕ → ℝ) : ∑ l : Fin N, dl l a * g l = g a := by
  rw [sum_eq_single (⟨a, ha⟩ : Fin N)]
  · simp
  · intro b _ hb
    rw [dl_ne fun h => hb (Fin.ext h), zero_mul]
  · simp

theorem sum_dl_ge {N a : ℕ} (ha : N ≤ a) (g : ℕ → ℝ) : ∑ l : Fin N, dl l a * g l = 0 :=
  sum_eq_zero fun l _ => by rw [dl_ne (by omega), zero_mul]

/-- The determinant of a matrix which is lower triangular for the order defined by an injective
rank function. -/
theorem det_of_rank {ι : Type*} [Fintype ι] [DecidableEq ι] (M : Matrix ι ι ℝ) (b : ι → ℕ)
    (hb : Function.Injective b) (h : ∀ i j, b i < b j → M i j = 0) : M.det = ∏ i, M i i := by
  let _ : LinearOrder ι := LinearOrder.lift' b hb
  exact Matrix.det_of_isLowerTriangular M fun i j hij => h i j hij

section limit


/-- The change of variables `z ↦ (z_p + z_{p+1}; z_j - z_p (j < p); z_{p+1} - z_p;
z_{j+1} - z_{p+1} (j > p))`. -/
def limU (p : ℕ) : ℕ → ℕ → ℝ
  | 0, m => dl m p + dl m (p + 1)
  | j + 1, m => if j < p then dl m j - dl m p else if j = p then dl m (p + 1) - dl m p
      else dl m (j + 1) - dl m (p + 1)

/-- The limit of the rescaled rows `rowM`. -/
def limM (p : ℕ) (F : ℝ) (R : ℝ) (L : ℝ) : ℕ → ℕ → ℝ
  | 0, m => dl m p + dl m (p + 1)
  | j + 1, m => if j < p then dl m p - dl m j
      else if j = p then F * dl m (p + 1) + (R + L) * (dl m (p + 1) - dl m p)
      else dl m (j + 1) - dl m (p + 1)

/-- The limit of the rescaled rows `J`. -/
def limJ (p : ℕ) (F : ℝ) (R : ℝ) (L : ℝ) (j m : ℕ) : ℝ :=
  if j = p then (R + 2 * L) * dl m p - (F + L + 2 * R) * dl m (p + 1) + R * dl m (p + 2) -
    L * dl (m + 1) p
  else dl m j - dl m (j + 1) + dl m (p + 1) - dl m p

/-- The limit of the rescaled rows `rowB`. -/
def limB (p : ℕ) (F : ℝ) (R : ℝ) (L : ℝ) (x : ℝ) : ℕ → ℕ → ℝ
  | 0, m => limM p F R L 0 m
  | j + 1, m => x * limM p F R L (j + 1) m - limJ p F R L j m

/-- The triangular factor of `limM`. -/
noncomputable def triM (p : ℕ) (F : ℝ) (R : ℝ) (L : ℝ) : ℕ → ℕ → ℝ
  | 0, l => dl l 0
  | j + 1, l => if j < p then -dl l (j + 1)
      else if j = p then F / 2 * dl l 0 + (F / 2 + R + L) * dl l (p + 1) else dl l (j + 1)

/-- The triangular factor of `limB`, after a row operation on the row `p + 1`. -/
noncomputable def triB (p : ℕ) (F : ℝ) (R : ℝ) (L : ℝ) (x : ℝ) : ℕ → ℕ → ℝ
  | 0, l => dl l 0
  | j + 1, l => if j < p then
        -(x + 1) * dl l (j + 1) + (if j + 1 < p then dl l (j + 2) else 0) - dl l (p + 1)
      else if j = p then (x + 1) * (F / 2) * dl l 0 +
        ((x + 1) * (F / 2 + R + L) - (R + L) / (x + 1)) * dl l (p + 1)
      else (x + 1) * dl l (j + 1) - (if p + 1 < j then dl l j else 0) - dl l (p + 1)

/-- The square matrix of size `n + 1` with given entries. -/
def mat (n : ℕ) (A : ℕ → ℕ → ℝ) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
  Matrix.of fun i m => A i m


theorem det_limU_ne_zero {p : ℕ} {n : ℕ} (hp : p < n) : (mat n (limU p)).det ≠ 0 := by
  intro h0
  obtain ⟨v, hv, hv0⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr h0
  let z : ℕ → ℝ := fun m => if h : m < n + 1 then v ⟨m, h⟩ else 0
  have hz : ∀ m : Fin (n + 1), v m = z m := by
    intro m
    simp only [z, m.isLt, dif_pos]
  have hrow : ∀ i : ℕ, i < n + 1 → ∑ m : Fin (n + 1), limU p i m * z m = 0 := by
    intro i hi
    have := congrFun hv0 ⟨i, hi⟩
    simpa only [mat, mulVec, dotProduct, Matrix.of_apply, hz, Pi.zero_apply] using this
  have h1 : z p + z (p + 1) = 0 := by
    have := hrow 0 (by omega)
    simpa only [limU, add_mul, sum_add_distrib, sum_dl (show p < n + 1 by omega),
      sum_dl (show p + 1 < n + 1 by omega)] using this
  have h2 : z (p + 1) - z p = 0 := by
    have := hrow (p + 1) (by omega)
    simpa only [limU, lt_irrefl, if_false, if_true, sub_mul, sum_sub_distrib,
      sum_dl (show p < n + 1 by omega), sum_dl (show p + 1 < n + 1 by omega)] using this
  have hp0 : z p = 0 := by linarith
  have hp1 : z (p + 1) = 0 := by linarith
  apply hv
  ext m
  rw [hz, Pi.zero_apply]
  obtain hm | hm | hm | hm : (m : ℕ) < p ∨ (m : ℕ) = p ∨ (m : ℕ) = p + 1 ∨ p + 1 < m := by omega
  · have := hrow (m + 1) (by omega)
    simp only [limU, if_pos hm, sub_mul, sum_sub_distrib, sum_dl (show p < n + 1 by omega),
      sum_dl m.isLt, hp0] at this
    linarith
  · rw [hm, hp0]
  · rw [hm, hp1]
  · obtain ⟨j, hj⟩ : ∃ j, (m : ℕ) = j + 1 := ⟨m - 1, by omega⟩
    have := hrow (j + 1) (by omega)
    simp only [limU, if_neg (show ¬ j < p by omega), if_neg (show ¬ j = p by omega), sub_mul,
      sum_sub_distrib, sum_dl (show p + 1 < n + 1 by omega), sum_dl (show j + 1 < n + 1 by omega),
      hp1] at this
    rw [hj]
    linarith

theorem limM_eq {p : ℕ} {F : ℝ} {R : ℝ} {L : ℝ} {n : ℕ} (hp : p < n) : mat n (limM p F R L) = mat n (triM p F R L) * mat n (limU p) := by
  ext i m
  rw [Matrix.mul_apply]
  simp only [mat, Matrix.of_apply]
  obtain ⟨i, hi⟩ := i
  cases i with
  | zero =>
    simp only [triM, limM]
    rw [sum_dl (by omega) fun l => limU p l m]
    rfl
  | succ j =>
    simp only [triM, limM]
    obtain hj | rfl | hj := lt_trichotomy j p
    · simp only [if_pos hj, neg_mul, sum_neg_distrib]
      rw [sum_dl hi fun l => limU p l m, limU, if_pos hj]
      ring
    · simp only [lt_irrefl, if_false, if_true, add_mul, sum_add_distrib, mul_assoc, ← mul_sum]
      rw [sum_dl (by omega) fun l => limU j l m, sum_dl (by omega) fun l => limU j l m]
      simp only [limU, lt_irrefl, if_false, if_true]
      ring
    · simp only [if_neg (show ¬ j < p by omega), if_neg (show ¬ j = p by omega)]
      rw [sum_dl hi fun l => limU p l m, limU, if_neg (by omega), if_neg (by omega)]

/-- The rank function for the triangular factors: the rows are ordered by their distance to the row
`p + 1`. -/
def rk (p i : ℕ) : ℕ := if i = 0 then 0 else if p + 1 ≤ i then 2 * (i - (p + 1)) + 1 else
  2 * (p + 1 - i)

theorem rk_injective {n : ℕ} (p : ℕ) : Function.Injective fun i : Fin (n + 1) => rk p i := by
  intro i j h
  simp only [rk] at h
  ext
  split_ifs at h <;> omega

theorem det_triM {p : ℕ} {F : ℝ} {R : ℝ} {L : ℝ} {n : ℕ} : (mat n (triM p F R L)).det = ∏ i : Fin (n + 1), triM p F R L i i := by
  refine det_of_rank _ _ (rk_injective p) fun i m him => ?_
  obtain ⟨i, hi⟩ := i
  obtain ⟨m, hm⟩ := m
  simp only [mat, Matrix.of_apply]
  simp only [rk] at him
  cases i with
  | zero =>
    rw [triM, dl_ne]
    rintro rfl
    simp at him
  | succ j =>
    rw [triM]
    have h1 : m ≠ j + 1 := by rintro rfl; omega
    obtain hj | hj | hj := lt_trichotomy j p
    · rw [if_pos hj, dl_ne h1, neg_zero]
    · subst hj
      rw [if_neg (by omega), if_pos rfl, dl_ne (by rintro rfl; simp at him), dl_ne h1]
      ring
    · rw [if_neg (by omega), if_neg (by omega), dl_ne h1]

theorem det_triB {p : ℕ} {F : ℝ} {R : ℝ} {L : ℝ} {n : ℕ} (x : ℝ) :
    (mat n (triB p F R L x)).det = ∏ i : Fin (n + 1), triB p F R L x i i := by
  refine det_of_rank _ _ (rk_injective p) fun i m him => ?_
  obtain ⟨i, hi⟩ := i
  obtain ⟨m, hm⟩ := m
  simp only [mat, Matrix.of_apply]
  simp only [rk] at him
  cases i with
  | zero =>
    rw [triB, dl_ne]
    rintro rfl
    simp at him
  | succ j =>
    rw [triB]
    obtain hj | hj | hj := lt_trichotomy j p
    · rw [if_pos hj]
      have h1 : m ≠ j + 1 := by rintro rfl; omega
      have h2 : m ≠ p + 1 := by rintro rfl; split_ifs at him <;> omega
      rw [dl_ne h1, dl_ne h2]
      split_ifs with h3
      · rw [dl_ne (by rintro rfl; split_ifs at him <;> omega)]; ring
      · ring
    · rw [if_neg (by omega), if_pos hj]
      rw [dl_ne (by rintro rfl; simp at him), dl_ne (by rintro rfl; split_ifs at him <;> omega)]
      ring
    · rw [if_neg (by omega), if_neg (by omega)]
      have h1 : m ≠ j + 1 := by rintro rfl; omega
      have h2 : m ≠ p + 1 := by rintro rfl; split_ifs at him <;> omega
      rw [dl_ne h1, dl_ne h2]
      split_ifs with h3
      · rw [dl_ne (by rintro rfl; split_ifs at him <;> omega)]; ring
      · ring

/-- The row operation which makes `limB` triangular. -/
theorem limB_row {p : ℕ} {F : ℝ} {R : ℝ} {L : ℝ} {n : ℕ} {x : ℝ} (hx : x + 1 ≠ 0) (hp : p < n) (hL : p = 0 → L = 0)
    (hR : p + 1 = n → R = 0) :
    (mat n (limB p F R L x)).det = (mat n (triB p F R L x) * mat n (limU p)).det := by
  have hp1 : p + 1 < n + 1 := by omega
  let q : Fin (n + 1) := ⟨p + 1, hp1⟩
  let a : Fin (n + 1) → ℝ := fun k =>
    dl k (p + 1) + L / (x + 1) * dl k p + R / (x + 1) * dl k (p + 2)
  have ha : a q = 1 := by
    simp only [a, q, dl_self, dl_ne (show p + 1 ≠ p by omega), dl_ne (show p + 1 ≠ p + 2 by omega)]
    ring
  have h1 := Matrix.det_updateRow_sum (mat n (limB p F R L x)) q a
  rw [ha, one_smul] at h1
  rw [← h1]
  congr 1
  ext i m
  have hUp : ∀ l : ℕ, l < n + 1 → ∑ k : Fin (n + 1), dl k l * limU p k m = limU p l m :=
    fun l hl => sum_dl hl fun l => limU p l m
  by_cases hi : i = q
  · subst hi
    rw [Matrix.updateRow_self, Matrix.mul_apply]
    simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, mat, Matrix.of_apply]
    have hq : ((q : Fin (n + 1)) : ℕ) = p + 1 := rfl
    rw [hq]
    simp only [triB, lt_irrefl, if_false, if_true, add_mul _ _ (limU p _ _), sum_add_distrib,
      mul_assoc _ (dl _ _), ← mul_sum]
    rw [hUp 0 (by omega), hUp (p + 1) hp1]
    have e1 : ∑ k : Fin (n + 1), a k * limB p F R L x k m = limB p F R L x (p + 1) m +
        L / (x + 1) * limB p F R L x p m +
          R / (x + 1) * ∑ k : Fin (n + 1), dl k (p + 2) * limB p F R L x k m := by
      simp only [a, add_mul, sum_add_distrib, mul_assoc, ← mul_sum]
      rw [sum_dl hp1 fun l => limB p F R L x l m,
        sum_dl (show p < n + 1 by omega) fun l => limB p F R L x l m]
    have e2 : R / (x + 1) * ∑ k : Fin (n + 1), dl k (p + 2) * limB p F R L x k m =
        R / (x + 1) * ((x + 1) * (dl m (p + 2) - dl m (p + 1)) - (dl m (p + 1) - dl m p)) := by
      by_cases hn : p + 1 = n
      · rw [hR hn]; ring
      · rw [sum_dl (show p + 2 < n + 1 by omega) fun l => limB p F R L x l m]
        simp only [limB, limM, limJ, if_neg (show ¬ p + 1 < p by omega),
          if_neg (show ¬ p + 1 = p by omega)]
        ring
    have e3 : L / (x + 1) * limB p F R L x p m =
        L / (x + 1) * ((x + 1) * (dl m p - dl (m + 1) p) - (dl m (p + 1) - dl m p)) := by
      cases p with
      | zero => rw [hL rfl]; ring
      | succ r =>
        simp only [limB, limM, limJ, if_pos (show r < r + 1 by omega),
          if_neg (show ¬ r = r + 1 by omega), dl_succ]
        ring
    rw [e1, e2, e3]
    simp only [limB, limM, limJ, limU, lt_irrefl, if_false, if_true]
    field_simp
    ring
  · rw [Matrix.updateRow_ne hi, Matrix.mul_apply]
    have hi' : (i : ℕ) ≠ p + 1 := fun h => hi (Fin.ext h)
    obtain ⟨i, hin⟩ := i
    simp only [mat, Matrix.of_apply] at hi' ⊢
    cases i with
    | zero =>
      simp only [triB, limB, limM]
      rw [hUp 0 (by omega)]
      rfl
    | succ j =>
      obtain hj | hj | hj := lt_trichotomy j p
      · simp only [triB, if_pos hj, sub_mul, add_mul _ _ (limU p _ _), sum_sub_distrib,
          sum_add_distrib, mul_assoc _ (dl _ _), ← mul_sum]
        rw [hUp _ hin, hUp _ hp1]
        have e1 : ∑ k : Fin (n + 1), (if j + 1 < p then dl k (j + 2) else 0) * limU p k m =
            dl m (j + 1) - dl m p := by
          by_cases h : j + 1 < p
          · simp only [if_pos h]
            rw [hUp _ (by omega), limU, if_pos h]
          · simp only [if_neg h, zero_mul, sum_const_zero]
            rw [show j + 1 = p by omega, sub_self]
        rw [e1]
        simp only [limB, limM, limJ, limU, if_pos hj, if_neg (show ¬ j = p by omega), lt_irrefl,
          if_false, if_true]
        ring
      · omega
      · simp only [triB, if_neg (show ¬ j < p by omega), if_neg (show ¬ j = p by omega), sub_mul,
          sum_sub_distrib, mul_assoc _ (dl _ _), ← mul_sum]
        rw [hUp _ hin, hUp _ hp1]
        have e1 : ∑ k : Fin (n + 1), (if p + 1 < j then dl k j else 0) * limU p k m =
            dl m j - dl m (p + 1) := by
          by_cases h : p + 1 < j
          · simp only [if_pos h]
            rw [hUp _ (by omega)]
            obtain ⟨r, rfl⟩ : ∃ r, j = r + 1 := ⟨j - 1, by omega⟩
            rw [limU, if_neg (by omega), if_neg (by omega)]
          · simp only [if_neg h, zero_mul, sum_const_zero]
            rw [show j = p + 1 by omega, sub_self]
        rw [e1]
        simp only [limB, limM, limJ, limU, if_neg (show ¬ j < p by omega),
          if_neg (show ¬ j = p by omega), lt_irrefl, if_false, if_true]
        ring

/-- The determinant of the limit of `rowB`, compared with the one of `rowM`. -/
theorem det_limB {p : ℕ} {F : ℝ} {R : ℝ} {L : ℝ} {n : ℕ} {x : ℝ} (hx : x + 1 ≠ 0) (hp : p < n) (hL : p = 0 → L = 0)
    (hR : p + 1 = n → R = 0) (hg : F / 2 + R + L ≠ 0) :
    (mat n (limB p F R L x)).det = (x + 1) ^ n *
      (1 - (R + L) / (F / 2 + R + L) / (x + 1) ^ 2) * (mat n (limM p F R L)).det := by
  rw [limB_row hx hp hL hR, limM_eq hp, det_mul, det_mul, det_triB, det_triM, Fin.prod_univ_succ,
    Fin.prod_univ_succ (fun i : Fin (n + 1) => triM p F R L i i)]
  have h : ∀ j : Fin n, triB p F R L x (Fin.succ j) (Fin.succ j) =
      (x + 1) * (if j = (⟨p, hp⟩ : Fin n) then
        1 - (R + L) / (F / 2 + R + L) / (x + 1) ^ 2 else 1) *
          triM p F R L (Fin.succ j) (Fin.succ j) := by
    intro j
    simp only [Fin.val_succ, triB, triM, dl_self, Fin.ext_iff]
    obtain hj | hj | hj := lt_trichotomy (j : ℕ) p
    · simp only [if_pos hj, if_neg (show ¬ (j : ℕ) = p by omega),
        dl_ne (show (j : ℕ) + 1 ≠ j + 2 by omega), dl_ne (show (j : ℕ) + 1 ≠ p + 1 by omega),
        ite_self]
      ring
    · simp only [hj, lt_irrefl, if_false, if_true, dl_self, dl_ne (show p + 1 ≠ 0 by omega)]
      generalize F / 2 + R + L = g at hg ⊢
      field_simp
      ring
    · simp only [if_neg (show ¬ (j : ℕ) < p by omega), if_neg (show ¬ (j : ℕ) = p by omega),
        dl_ne (show (j : ℕ) + 1 ≠ j by omega), dl_ne (show (j : ℕ) + 1 ≠ p + 1 by omega), ite_self]
      ring
  simp only [h, prod_mul_distrib, prod_const, card_univ, Fintype.card_fin, prod_ite_eq', mem_univ,
    if_true]
  simp only [Fin.val_zero, triB, triM]
  ring

theorem det_limM_ne_zero {p : ℕ} {F : ℝ} {R : ℝ} {L : ℝ} {n : ℕ} (hp : p < n) (hg : F / 2 + R + L ≠ 0) :
    (mat n (limM p F R L)).det ≠ 0 := by
  rw [limM_eq hp, det_mul, det_triM]
  refine mul_ne_zero (prod_ne_zero_iff.mpr fun i _ => ?_) (det_limU_ne_zero hp)
  obtain ⟨i, hi⟩ := i
  cases i with
  | zero => simp [triM]
  | succ j =>
    simp only [triM, dl_self]
    split_ifs with h1 h2
    · norm_num
    · rw [h2, dl_ne (show p + 1 ≠ 0 by omega), dl_self]
      simpa using hg
    · norm_num

end limit

/-! ## Asymptotics of the slow rows -/

/-- A family of steady-state data with dominant site `p`: the ratios of the concentrations of the
complexes tend to zero away from `p`. The hypothesis `sumS` is the conservation of the substrate. -/
structure SlowLimit {ι : Type*} (U : Filter ι) (D : ι → SlowData) (n p : ℕ) : Prop where
  hp : p < n
  valid : ∀ᶠ i in U, (D i).Valid n
  sumS : ∀ᶠ i in U, (D i).σ * ∑ m ∈ range (n + 1), (D i).w m = (D i).e + (D i).f
  k_lim : ∀ j, Tendsto (fun i => (D i).k j) U (𝓝 1)
  u_lim : Tendsto (fun i => (D i).e / (D i).f) U (𝓝 0)
  ratio : ∀ a b, (p ≤ b ∧ b < a) ∨ (a < b ∧ b ≤ p) →
    Tendsto (fun i => (D i).w a / (D i).w b) U (𝓝 0)

/-- The concentration of the complex before the dominant site. -/
noncomputable def SlowData.prev (D : SlowData) (p : ℕ) : ℝ := if p = 0 then 0 else D.w (p - 1)
/-- The scale `ε = f + c_{p+1} + c_{p-1}` of the row of the dominant site. -/
noncomputable def SlowData.eps (D : SlowData) (n p : ℕ) : ℝ := D.f + D.c n (p + 1) + D.prev p

theorem dl_eq_ite (a b : ℕ) : (if a = b then (1 : ℝ) else 0) = dl b a := by
  simp only [dl, eq_comm]

theorem sum_dl_finset (s : Finset ℕ) (b : ℕ) : ∑ a ∈ s, dl a b = if b ∈ s then 1 else 0 := by
  simp only [dl, sum_ite_eq']

theorem tendsto_sum_dl {ι : Type*} {U : Filter ι} {s : Finset ℕ} {g : ι → ℕ → ℝ} {b : ℕ}
    (hg : ∀ a ∈ s, Tendsto (fun i => g i a) U (𝓝 (dl a b))) :
    Tendsto (fun i => ∑ a ∈ s, g i a) U (𝓝 (if b ∈ s then 1 else 0)) := by
  have := tendsto_finsetSum s hg
  rwa [sum_dl_finset] at this

namespace SlowLimit


theorem mono {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} {V : Filter ι} (h : SlowLimit U D n p) (hV : V ≤ U) : SlowLimit V D n p where
  hp := h.hp
  valid := hV h.valid
  sumS := hV h.sumS
  k_lim j := (h.k_lim j).mono_left hV
  u_lim := h.u_lim.mono_left hV
  ratio a b hab := (h.ratio a b hab).mono_left hV


theorem ratio_dl {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {a b : ℕ} (hab : (p ≤ b ∧ b ≤ a) ∨ (a ≤ b ∧ b ≤ p)) :
    Tendsto (fun i => (D i).w a / (D i).w b) U (𝓝 (dl a b)) := by
  by_cases hab' : a = b
  · subst hab'
    rw [dl_self]
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [h.valid] with i hi
    exact (div_self (hi.w_pos a).ne').symm
  · rw [dl_ne hab']
    exact h.ratio a b (by omega)

theorem e_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) : Tendsto (fun i => (D i).e) U (𝓝 0) := by
  refine squeeze_zero' (h.valid.mono fun i hi => hi.e_pos.le) (h.valid.mono fun i hi => ?_) h.u_lim
  rw [le_div_iff₀ hi.f_pos]
  have h1 : 0 ≤ ∑ j ∈ range n, (D i).k j * (D i).w j :=
    sum_nonneg fun j _ => (mul_pos (hi.k_pos j) (hi.w_pos j)).le
  have h2 := hi.sumF
  nlinarith [hi.e_pos]

theorem wp_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) : Tendsto (fun i => (D i).w p) U (𝓝 1) := by
  have t1 : Tendsto (fun i => ∑ a ∈ range n, (D i).w a / (D i).w p) U (𝓝 1) := by
    have := tendsto_sum_dl (U := U) (s := range n) (b := p)
      (g := fun i a => (D i).w a / (D i).w p) fun a _ => h.ratio_dl (by omega)
    rwa [if_pos (mem_range.mpr h.hp)] at this
  have t2 := (h.e_lim.const_sub 1).div t1 one_ne_zero
  rw [sub_zero, div_one] at t2
  refine t2.congr' ?_
  filter_upwards [h.valid] with i hi
  have h1 : 0 < ∑ a ∈ range n, (D i).w a :=
    sum_pos (fun j _ => hi.w_pos j) ⟨p, mem_range.mpr h.hp⟩
  have h2 := (hi.w_pos p).ne'
  have h3 : 1 - (D i).e = ∑ a ∈ range n, (D i).w a := by linarith [hi.sumE]
  change (1 - (D i).e) / (∑ a ∈ range n, (D i).w a / (D i).w p) = (D i).w p
  rw [h3, ← sum_div]
  field_simp

theorem w_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (a : ℕ) : Tendsto (fun i => (D i).w a) U (𝓝 (dl a p)) := by
  have t := (h.ratio_dl (a := a) (b := p) (by omega)).mul h.wp_lim
  rw [mul_one] at t
  refine t.congr' ?_
  filter_upwards [h.valid] with i hi
  exact div_mul_cancel₀ _ (hi.w_pos p).ne'

theorem c_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (a : ℕ) : Tendsto (fun i => (D i).c n a) U (𝓝 (dl a p)) := by
  by_cases ha : a < n
  · simp only [SlowData.c, if_pos ha]
    exact h.w_lim a
  · simp only [SlowData.c, if_neg ha]
    rw [dl_ne (by have := h.hp; omega)]
    exact tendsto_const_nhds

theorem φ_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (a : ℕ) : Tendsto (fun i => (D i).φ a) U (𝓝 (dl a p)) := by
  have := (h.k_lim a).mul (h.w_lim a)
  rwa [one_mul] at this

theorem d_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (a : ℕ) : Tendsto (fun i => (D i).d a) U (𝓝 (dl a (p + 1))) := by
  cases a with
  | zero =>
    rw [dl_ne (by omega)]
    exact tendsto_const_nhds
  | succ a =>
    rw [dl_succ]
    exact h.φ_lim a

theorem f_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) : Tendsto (fun i => (D i).f) U (𝓝 0) := by
  have t := (tendsto_sum_dl (U := U) (s := range n) (b := p) (g := fun i a => (D i).φ a)
    fun a _ => h.φ_lim a).const_sub 1
  rw [if_pos (mem_range.mpr h.hp), sub_self] at t
  refine t.congr' ?_
  filter_upwards [h.valid] with i hi
  have : (D i).f + ∑ a ∈ range n, (D i).φ a = 1 := hi.sumF
  linarith

/-- The conservation of the substrate gives `σ / f → 1`. -/
theorem σf_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) : Tendsto (fun i => (D i).σ / (D i).f) U (𝓝 1) := by
  have t1 := tendsto_sum_dl (U := U) (s := range (n + 1)) (b := p) (g := fun i a => (D i).w a)
    fun a _ => h.w_lim a
  rw [if_pos (mem_range.mpr (by have := h.hp; omega))] at t1
  have t2 := (h.u_lim.add_const 1).div t1 one_ne_zero
  rw [zero_add, div_one] at t2
  refine t2.congr' ?_
  filter_upwards [h.valid, h.sumS] with i hi hi2
  have h1 : 0 < ∑ a ∈ range (n + 1), (D i).w a :=
    sum_pos (fun j _ => hi.w_pos j) ⟨0, mem_range.mpr (by omega)⟩
  have h2 := hi.f_pos.ne'
  change ((D i).e / (D i).f + 1) / (∑ a ∈ range (n + 1), (D i).w a) = _
  rw [div_eq_div_iff h1.ne' h2]
  field_simp
  linarith

theorem σ_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) : Tendsto (fun i => (D i).σ) U (𝓝 0) := by
  have t := h.σf_lim.mul h.f_lim
  rw [mul_zero] at t
  refine t.congr' ?_
  filter_upwards [h.valid] with i hi
  exact div_mul_cancel₀ _ hi.f_pos.ne'

theorem S_lim {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (m : ℕ) :
    Tendsto (fun i => (D i).S n m / (D i).f) U (𝓝 (dl m p + dl m (p + 1))) := by
  have t := ((h.σf_lim.mul (h.w_lim m)).add (h.u_lim.mul (h.c_lim m))).add (h.d_lim m)
  rw [one_mul, zero_mul, add_zero] at t
  refine t.congr' ?_
  filter_upwards [h.valid] with i hi
  have := hi.f_pos.ne'
  simp only [SlowData.S, SlowData.s]
  field_simp

/-! ### The rows of the sites `j ≠ p`, rescaled by the fluxes -/

theorem w_div_φ {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {a j : ℕ} (haj : (p ≤ j ∧ j ≤ a) ∨ (a ≤ j ∧ j ≤ p)) :
    Tendsto (fun i => (D i).w a / (D i).φ j) U (𝓝 (dl a j)) := by
  have t := (h.ratio_dl haj).div (h.k_lim j) one_ne_zero
  rw [div_one] at t
  refine t.congr fun i => ?_
  simp only [Pi.div_apply, SlowData.φ]
  rw [div_div, mul_comm]

theorem c_div_φ {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {a j : ℕ} (hj : j < n) (haj : (p ≤ j ∧ j ≤ a) ∨ (a ≤ j ∧ j ≤ p)) :
    Tendsto (fun i => (D i).c n a / (D i).φ j) U (𝓝 (dl a j)) := by
  by_cases ha : a < n
  · simp only [SlowData.c, if_pos ha]
    exact h.w_div_φ haj
  · simp only [SlowData.c, if_neg ha, zero_div]
    rw [dl_ne (by omega)]
    exact tendsto_const_nhds

theorem d_div_φ {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {a j : ℕ} (haj : (p ≤ j ∧ j + 1 ≤ a) ∨ (a ≤ j + 1 ∧ j ≤ p)) :
    Tendsto (fun i => (D i).d a / (D i).φ j) U (𝓝 (dl a (j + 1))) := by
  cases a with
  | zero =>
    simp only [SlowData.d_zero, zero_div]
    rw [dl_ne (by omega)]
    exact tendsto_const_nhds
  | succ a =>
    have t := (h.k_lim a).mul (h.w_div_φ (a := a) (j := j) (by omega))
    rw [one_mul] at t
    rw [dl_succ]
    refine t.congr fun i => ?_
    rw [SlowData.d_succ, ← mul_div_assoc]
    rfl

theorem S_div_φ {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {m j : ℕ} (hj : j < n) (hmj : (p < j ∧ j < m) ∨ (m ≤ j ∧ j < p)) :
    Tendsto (fun i => (D i).S n m / (D i).φ j) U (𝓝 0) := by
  have t := ((h.σ_lim.mul (h.w_div_φ (a := m) (j := j) (by omega))).add
    (h.e_lim.mul (h.c_div_φ (a := m) hj (by omega)))).add
      (h.f_lim.mul (h.d_div_φ (a := m) (j := j) (by omega)))
  simp only [zero_mul, add_zero] at t
  refine t.congr fun i => ?_
  simp only [SlowData.S, SlowData.s]
  ring

theorem rowM_lim_ne {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (F R L : ℝ) {j m : ℕ} (hj : j < n) (hjp : j ≠ p) :
    Tendsto (fun i => (D i).rowM n p (j + 1) m / (D i).φ j) U
      (𝓝 (limM p F R L (j + 1) m)) := by
  have hp := h.hp
  obtain hjp | hjp := lt_or_gt_of_ne hjp
  · rw [limM, if_pos hjp]
    simp only [SlowData.rowM, if_pos hjp]
    by_cases hm : m ≤ j
    · have t1 := tendsto_sum_dl (U := U) (s := Ico (j + 1) (n + 1)) (b := p)
        (g := fun i a => (D i).c n a) fun a _ => h.c_lim a
      have t2 := tendsto_sum_dl (U := U) (s := Ico (j + 1) (n + 1)) (b := p + 1)
        (g := fun i a => (D i).d a) fun a _ => h.d_lim a
      have t := ((((h.c_div_φ (a := m) hj (by omega)).mul t1).add
        ((h.d_div_φ (a := m) (j := j) (by omega)).mul t2)).add
          (h.S_div_φ (m := m) hj (by omega))).neg
      rw [if_pos (mem_Ico.mpr (by omega)), dl_ne (show m ≠ j + 1 by omega)] at t
      rw [dl_ne (show m ≠ p by omega)]
      refine (t.congr fun i => ?_).trans_eq (by ring_nf)
      rw [SlowData.Y, if_pos hm]
      ring
    · have t1 := tendsto_sum_dl (U := U) (s := range (j + 1)) (b := j)
        (g := fun i a => (D i).c n a / (D i).φ j) fun a ha => h.c_div_φ hj
          (by have := mem_range.mp ha; omega)
      have t2 := tendsto_sum_dl (U := U) (s := range (j + 1)) (b := j + 1)
        (g := fun i a => (D i).d a / (D i).φ j) fun a ha => h.d_div_φ
          (by have := mem_range.mp ha; omega)
      have t := ((h.c_lim m).mul t1).add ((h.d_lim m).mul t2)
      rw [if_pos (mem_range.mpr (by omega)), if_neg (by simp)] at t
      rw [dl_ne (show m ≠ j by omega)]
      refine (t.congr fun i => ?_).trans_eq (by ring_nf)
      rw [SlowData.Y, if_neg hm, ← sum_div, ← sum_div]
      ring
  · rw [limM, if_neg (by omega), if_neg (by omega)]
    simp only [SlowData.rowM, if_neg (show ¬ j < p by omega), sub_zero]
    by_cases hm : m ≤ j
    · have t1 := tendsto_sum_dl (U := U) (s := Ico (j + 1) (n + 1)) (b := j)
        (g := fun i a => (D i).c n a / (D i).φ j) fun a ha => h.c_div_φ hj
          (by have := mem_Ico.mp ha; omega)
      have t2 := tendsto_sum_dl (U := U) (s := Ico (j + 1) (n + 1)) (b := j + 1)
        (g := fun i a => (D i).d a / (D i).φ j) fun a ha => h.d_div_φ
          (by have := mem_Ico.mp ha; omega)
      have t := (((h.c_lim m).mul t1).add ((h.d_lim m).mul t2)).neg
      rw [if_neg (by simp), if_pos (mem_Ico.mpr (by omega))] at t
      rw [dl_ne (show m ≠ j + 1 by omega)]
      refine (t.congr fun i => ?_).trans_eq (by ring_nf)
      rw [SlowData.Y, if_pos hm, ← sum_div, ← sum_div]
      ring
    · have t1 := tendsto_sum_dl (U := U) (s := range (j + 1)) (b := p)
        (g := fun i a => (D i).c n a) fun a _ => h.c_lim a
      have t2 := tendsto_sum_dl (U := U) (s := range (j + 1)) (b := p + 1)
        (g := fun i a => (D i).d a) fun a _ => h.d_lim a
      have t := ((h.S_div_φ (m := m) hj (by omega)).add
        ((h.c_div_φ (a := m) hj (by omega)).mul t1)).add
          ((h.d_div_φ (a := m) (j := j) (by omega)).mul t2)
      rw [if_pos (mem_range.mpr (by omega)), if_pos (mem_range.mpr (by omega)),
        dl_ne (show m ≠ j by omega)] at t
      rw [dl_ne (show m ≠ p + 1 by omega)]
      refine (t.congr fun i => ?_).trans_eq (by ring_nf)
      rw [SlowData.Y, if_neg hm]
      ring

theorem J_lim_ne {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) (F R L : ℝ) {j m : ℕ} (hjp : j ≠ p) :
    Tendsto (fun i => (D i).J n j m / (D i).φ j) U (𝓝 (limJ p F R L j m)) := by
  rw [limJ, if_neg hjp]
  have t := ((h.d_lim m).const_add (dl m j - dl m (j + 1))).sub (h.c_lim m)
  refine t.congr' ?_
  filter_upwards [h.valid] with i hi
  have := (hi.φ_pos j).ne'
  rw [SlowData.J, dl_eq_ite, dl_eq_ite]
  field_simp

/-! ### The row of the dominant site, rescaled by `ε` -/

section dominant


theorem c_div_eps {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {R : ℝ} {L : ℝ} (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hR0 : p + 1 = n → R = 0) {a : ℕ} (ha : a ≠ p) : Tendsto (fun i => (D i).c n a / (D i).eps n p) U
    (𝓝 (R * dl a (p + 1) + L * dl (a + 1) p)) := by
  have hp := h.hp
  by_cases han : a < n
  · obtain h1 | h1 | h1 | h1 : a = p + 1 ∨ a + 1 = p ∨ p + 1 < a ∨ a + 1 < p := by omega
    · subst h1
      rw [dl_self, dl_ne (by omega), mul_one, mul_zero, add_zero]
      exact hR
    · subst h1
      rw [dl_self, dl_ne (by omega), mul_one, mul_zero, zero_add]
      refine hL.congr fun i => ?_
      rw [SlowData.prev, if_neg (by omega), SlowData.c, if_pos han, Nat.add_sub_cancel]
    · rw [dl_ne (by omega), dl_ne (by omega), mul_zero, mul_zero, add_zero]
      have t := (h.ratio a (p + 1) (by omega)).mul hR
      rw [zero_mul] at t
      refine t.congr' ?_
      filter_upwards [h.valid] with i hi
      have := (hi.w_pos (p + 1)).ne'
      rw [SlowData.c, if_pos (by omega), SlowData.c, if_pos han]
      field_simp
    · rw [dl_ne (by omega), dl_ne (by omega), mul_zero, mul_zero, add_zero]
      have t := (h.ratio a (p - 1) (by omega)).mul hL
      rw [zero_mul] at t
      refine t.congr' ?_
      filter_upwards [h.valid] with i hi
      have := (hi.w_pos (p - 1)).ne'
      rw [SlowData.prev, if_neg (by omega), SlowData.c, if_pos han]
      field_simp
  · simp only [SlowData.c, if_neg han, zero_div]
    have e : R * dl a (p + 1) + L * dl (a + 1) p = 0 := by
      rw [dl_ne (show a + 1 ≠ p by omega)]
      by_cases h1 : a = p + 1
      · rw [hR0 (by omega)]; ring
      · rw [dl_ne h1]; ring
    rw [e]
    exact tendsto_const_nhds

theorem d_div_eps {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {R : ℝ} {L : ℝ} (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hL0 : p = 0 → L = 0) (hR0 : p + 1 = n → R = 0) {a : ℕ} (ha : a ≠ p + 1) (han : a ≤ n) :
    Tendsto (fun i => (D i).d a / (D i).eps n p) U (𝓝 (R * dl a (p + 2) + L * dl a p)) := by
  cases a with
  | zero =>
    simp only [SlowData.d_zero, zero_div]
    have e : R * dl 0 (p + 2) + L * dl 0 p = 0 := by
      rw [dl_ne (by omega)]
      by_cases h1 : p = 0
      · rw [hL0 h1]; ring
      · rw [dl_ne (by omega)]; ring
    rw [e]
    exact tendsto_const_nhds
  | succ a =>
    have t := (h.k_lim a).mul (h.c_div_eps hR hL hR0 (a := a) (by omega))
    rw [one_mul] at t
    rw [dl_succ]
    refine t.congr fun i => ?_
    rw [SlowData.d_succ, SlowData.c, if_pos (by omega), ← mul_div_assoc]
    rfl

theorem sum_c_gt {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {R : ℝ} {L : ℝ} (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hR0 : p + 1 = n → R = 0) : Tendsto (fun i => (∑ a ∈ Ico (p + 1) (n + 1), (D i).c n a) / (D i).eps n p) U
    (𝓝 R) := by
  have hp := h.hp
  have t := tendsto_finsetSum (Ico (p + 1) (n + 1)) fun a ha =>
    h.c_div_eps hR hL hR0 (a := a) (by have := mem_Ico.mp ha; omega)
  refine (t.congr fun i => by rw [sum_div]).trans_eq ?_
  rw [sum_add_distrib, ← mul_sum, sum_dl_finset, if_pos (mem_Ico.mpr (by omega)), mul_one,
    sum_eq_zero, add_zero]
  intro a ha
  rw [dl_ne (by have := mem_Ico.mp ha; omega), mul_zero]

theorem sum_c_lt {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {R : ℝ} {L : ℝ} (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hL0 : p = 0 → L = 0) (hR0 : p + 1 = n → R = 0) : Tendsto (fun i => (∑ a ∈ range p, (D i).c n a) / (D i).eps n p) U (𝓝 L) := by
  have t := tendsto_finsetSum (range p) fun a ha =>
    h.c_div_eps hR hL hR0 (a := a) (by have := mem_range.mp ha; omega)
  refine (t.congr fun i => by rw [sum_div]).trans_eq ?_
  rw [sum_add_distrib, ← mul_sum, sum_dl_finset, if_neg (by simp), mul_zero, zero_add]
  cases p with
  | zero => rw [hL0 rfl]; simp
  | succ r => simp [dl_succ, ← mul_sum, sum_dl_finset]

theorem sum_d_le {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {R : ℝ} {L : ℝ} (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hL0 : p = 0 → L = 0) (hR0 : p + 1 = n → R = 0) : Tendsto (fun i => (∑ a ∈ range (p + 1), (D i).d a) / (D i).eps n p) U
    (𝓝 L) := by
  have hp := h.hp
  have t := tendsto_finsetSum (range (p + 1)) fun a ha =>
    h.d_div_eps hR hL hL0 hR0 (a := a) (by have := mem_range.mp ha; omega)
      (by have := mem_range.mp ha; omega)
  refine (t.congr fun i => by rw [sum_div]).trans_eq ?_
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, sum_dl_finset, sum_dl_finset, if_neg (by simp),
    if_pos (by simp)]
  ring_nf

theorem sum_d_gt {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {R : ℝ} {L : ℝ} (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hL0 : p = 0 → L = 0) (hR0 : p + 1 = n → R = 0) : Tendsto (fun i => (∑ a ∈ Ico (p + 2) (n + 1), (D i).d a) / (D i).eps n p) U
    (𝓝 R) := by
  have hp := h.hp
  have t := tendsto_finsetSum (Ico (p + 2) (n + 1)) fun a ha =>
    h.d_div_eps hR hL hL0 hR0 (a := a) (by have := mem_Ico.mp ha; omega)
      (by have := mem_Ico.mp ha; omega)
  refine (t.congr fun i => by rw [sum_div]).trans_eq ?_
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, sum_dl_finset, sum_dl_finset,
    if_neg (show p ∉ Ico (p + 2) (n + 1) by simp)]
  by_cases h1 : p + 1 = n
  · rw [hR0 h1]; ring_nf
  · rw [if_pos (mem_Ico.mpr (by omega))]; ring_nf

theorem e_div_eps {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {F : ℝ} (hF : Tendsto (fun i => (D i).f / (D i).eps n p) U (𝓝 F)) : Tendsto (fun i => (D i).e / (D i).eps n p) U (𝓝 0) := by
  have t := h.u_lim.mul hF
  rw [zero_mul] at t
  refine t.congr' ?_
  filter_upwards [h.valid] with i hi
  have := hi.f_pos.ne'
  field_simp

theorem rowM_lim_p {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {F : ℝ} {R : ℝ} {L : ℝ} (hF : Tendsto (fun i => (D i).f / (D i).eps n p) U (𝓝 F)) (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hL0 : p = 0 → L = 0) (hR0 : p + 1 = n → R = 0) {m : ℕ} (hm : m ≤ n) :
    Tendsto (fun i => (D i).rowM n p (p + 1) m / (D i).eps n p) U
      (𝓝 (limM p F R L (p + 1) m)) := by
  have hp := h.hp
  rw [limM, if_neg (lt_irrefl p), if_pos rfl]
  simp only [SlowData.rowM, lt_irrefl, if_false, sub_zero]
  by_cases hmp : m ≤ p
  · have t2 := tendsto_sum_dl (U := U) (s := Ico (p + 1) (n + 1)) (b := p + 1)
      (g := fun i a => (D i).d a) fun a _ => h.d_lim a
    have t := (((h.c_lim m).mul (h.sum_c_gt hR hL hR0)).add
      ((h.d_div_eps hR hL hL0 hR0 (a := m) (by omega) hm).mul t2)).neg
    rw [if_pos (mem_Ico.mpr (by omega)), dl_ne (show m ≠ p + 2 by omega)] at t
    rw [dl_ne (show m ≠ p + 1 by omega)]
    refine (t.congr fun i => ?_).trans_eq (by ring_nf)
    rw [SlowData.Y, if_pos hmp]
    ring
  · have t1 := tendsto_sum_dl (U := U) (s := range (p + 1)) (b := p)
      (g := fun i a => (D i).c n a) fun a _ => h.c_lim a
    have t := (((h.S_lim m).mul hF).add ((h.c_div_eps hR hL hR0 (a := m) (by omega)).mul t1)).add
      ((h.d_lim m).mul (h.sum_d_le hR hL hL0 hR0))
    rw [if_pos (mem_range.mpr (by omega)), dl_ne (show m ≠ p by omega),
      dl_ne (show m + 1 ≠ p by omega)] at t
    rw [dl_ne (show m ≠ p by omega)]
    refine (t.congr' ?_).trans_eq (by ring_nf)
    filter_upwards [h.valid] with i hi
    have := hi.f_pos.ne'
    rw [SlowData.Y, if_neg hmp]
    field_simp

theorem J_lim_p {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n : ℕ} {p : ℕ} (h : SlowLimit U D n p) {F : ℝ} {R : ℝ} {L : ℝ} (hF : Tendsto (fun i => (D i).f / (D i).eps n p) U (𝓝 F)) (hR : Tendsto (fun i => (D i).c n (p + 1) / (D i).eps n p) U (𝓝 R)) (hL : Tendsto (fun i => (D i).prev p / (D i).eps n p) U (𝓝 L)) (hL0 : p = 0 → L = 0) (hR0 : p + 1 = n → R = 0) {m : ℕ} (hm : m ≤ n) :
    Tendsto (fun i => (D i).J n p m / (D i).eps n p) U (𝓝 (limJ p F R L p m)) := by
  have hp := h.hp
  have tφ := h.φ_lim p
  rw [dl_self] at tφ
  rw [limJ, if_pos rfl]
  by_cases h1 : m = p
  · subst h1
    have t := tφ.mul ((((h.e_div_eps hF).add (h.sum_c_lt hR hL hL0 hR0)).add
      (h.sum_c_gt hR hL hR0)).add (h.d_div_eps hR hL hL0 hR0 (a := m) (by omega) hm))
    rw [dl_self, dl_ne (show m ≠ m + 2 by omega)] at t
    rw [dl_self, dl_ne (show m ≠ m + 1 by omega), dl_ne (show m ≠ m + 2 by omega),
      dl_ne (show m + 1 ≠ m by omega)]
    refine (t.congr' ?_).trans_eq (by ring_nf)
    filter_upwards [h.valid] with i hi
    have e1 := hi.sum_c_split hm
    rw [sum_range_succ] at e1
    have e2 : 1 - (D i).c n m = (D i).e + ∑ a ∈ range m, (D i).c n a +
        ∑ a ∈ Ico (m + 1) (n + 1), (D i).c n a := by linarith
    rw [SlowData.J, if_pos rfl, if_neg (by omega),
      show (1 : ℝ) - 0 + (D i).d m - (D i).c n m = (1 - (D i).c n m) + (D i).d m by ring, e2]
    ring
  · by_cases h2 : m = p + 1
    · subst h2
      have t := tφ.mul (((hF.add (h.sum_d_le hR hL hL0 hR0)).add
        (h.sum_d_gt hR hL hL0 hR0)).neg.sub hR)
      rw [dl_self, dl_ne (show p + 1 ≠ p by omega), dl_ne (show p + 1 ≠ p + 2 by omega),
        dl_ne (show p + 1 + 1 ≠ p by omega)]
      refine (t.congr' ?_).trans_eq (by ring_nf)
      filter_upwards [h.valid] with i hi
      have e1 := hi.sum_d_split hm
      rw [sum_range_succ] at e1
      have e2 : 1 - (D i).d (p + 1) = (D i).f + ∑ a ∈ range (p + 1), (D i).d a +
          ∑ a ∈ Ico (p + 2) (n + 1), (D i).d a := by linarith
      rw [SlowData.J, if_neg (by omega), if_pos rfl,
        show (0 : ℝ) - 1 + (D i).d (p + 1) - (D i).c n (p + 1) =
          -(1 - (D i).d (p + 1)) - (D i).c n (p + 1) by ring, e2]
      ring
    · have t := tφ.mul ((h.d_div_eps hR hL hL0 hR0 (a := m) h2 hm).sub
        (h.c_div_eps hR hL hR0 (a := m) h1))
      rw [dl_ne h1, dl_ne h2] at t
      rw [dl_ne h1, dl_ne h2]
      refine (t.congr fun i => ?_).trans_eq (by ring_nf)
      rw [SlowData.J, if_neg (Ne.symm h1), if_neg (Ne.symm h2)]
      ring

end dominant

/-! ### The limit of the slow characteristic polynomial -/

/-- Along an ultrafilter, a function with values in `[0, 1]` converges. -/
theorem exists_lim_unit {ι : Type*} (V : Ultrafilter ι) {g : ι → ℝ} (hg : ∀ᶠ i in (V : Filter ι),
    g i ∈ Set.Icc (0 : ℝ) 1) : ∃ x ∈ Set.Icc (0 : ℝ) 1, Tendsto g V (𝓝 x) := by
  obtain ⟨x, hx, hx2⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).ultrafilter_le_nhds (V.map g)
    (le_principal_iff.mpr hg)
  exact ⟨x, hx, hx2⟩

/-- Along an ultrafilter, the characteristic polynomial of `K_slow` converges pointwise on `[0, ∞)`
to `(X + 1)^n (1 - θ / (X + 1)²)` with `θ ≥ 0`, and `θ = 0` if `n = 1`. -/
theorem exists_charpoly_limit {ι : Type*} {D : ι → SlowData} {n : ℕ} {p : ℕ} {V : Ultrafilter ι} (h : SlowLimit (V : Filter ι) D n p) :
    ∃ θ : ℝ, 0 ≤ θ ∧ (n = 1 → θ = 0) ∧ ∀ x : ℝ, 0 ≤ x →
      Tendsto (fun i => ((D i).K n).charpoly.eval x) V
        (𝓝 ((x + 1) ^ n * (1 - θ / (x + 1) ^ 2))) := by
  have hp := h.hp
  have hprev : ∀ᶠ i in (V : Filter ι), 0 ≤ (D i).prev p := by
    filter_upwards [h.valid] with i hi
    rw [SlowData.prev]
    split_ifs
    · exact le_rfl
    · exact (hi.w_pos _).le
  have hc : ∀ᶠ i in (V : Filter ι), 0 ≤ (D i).c n (p + 1) := by
    filter_upwards [h.valid] with i hi
    rw [SlowData.c]
    split_ifs
    · exact (hi.w_pos _).le
    · exact le_rfl
  have heps : ∀ᶠ i in (V : Filter ι), 0 < (D i).eps n p := by
    filter_upwards [h.valid, hprev, hc] with i hi h1 h2
    rw [SlowData.eps]
    linarith [hi.f_pos]
  obtain ⟨F, hF0, hF⟩ := exists_lim_unit V (g := fun i => (D i).f / (D i).eps n p) (by
    filter_upwards [h.valid, hprev, hc, heps] with i hi h1 h2 h3
    refine ⟨div_nonneg hi.f_pos.le h3.le, (div_le_one h3).mpr ?_⟩
    rw [SlowData.eps]; linarith)
  obtain ⟨R, hR0, hR⟩ := exists_lim_unit V (g := fun i => (D i).c n (p + 1) / (D i).eps n p) (by
    filter_upwards [h.valid, hprev, hc, heps] with i hi h1 h2 h3
    refine ⟨div_nonneg h2 h3.le, (div_le_one h3).mpr ?_⟩
    rw [SlowData.eps]; linarith [hi.f_pos])
  obtain ⟨L, hL0, hL⟩ := exists_lim_unit V (g := fun i => (D i).prev p / (D i).eps n p) (by
    filter_upwards [h.valid, hprev, hc, heps] with i hi h1 h2 h3
    refine ⟨div_nonneg h1 h3.le, (div_le_one h3).mpr ?_⟩
    rw [SlowData.eps]; linarith [hi.f_pos])
  have hsum : F + R + L = 1 := by
    refine tendsto_nhds_unique ((hF.add hR).add hL) (tendsto_const_nhds.congr' ?_)
    filter_upwards [heps] with i h3
    rw [← add_div, ← add_div]
    exact (div_self h3.ne').symm
  have hpL : p = 0 → L = 0 := by
    intro hp0
    refine tendsto_nhds_unique hL (tendsto_const_nhds.congr fun i => ?_)
    rw [SlowData.prev, if_pos hp0, zero_div]
  have hpR : p + 1 = n → R = 0 := by
    intro hp0
    refine tendsto_nhds_unique hR (tendsto_const_nhds.congr fun i => ?_)
    rw [SlowData.c, if_neg (by omega), zero_div]
  have hg : 0 < F / 2 + R + L := by linarith [hF0.1, hR0.1, hL0.1]
  refine ⟨(R + L) / (F / 2 + R + L), div_nonneg (by linarith [hR0.1, hL0.1]) hg.le, ?_, ?_⟩
  · intro hn
    rw [hpL (by omega), hpR (by omega)]
    simp
  intro x hx
  -- the scales of the rows
  let ρ : ι → ℕ → ℝ := fun i a => match a with
    | 0 => (D i).f
    | j + 1 => if j = p then (D i).eps n p else (D i).φ j
  have hρ : ∀ᶠ i in (V : Filter ι), ∀ a, 0 < ρ i a := by
    filter_upwards [h.valid, heps] with i hi h3 a
    cases a with
    | zero => exact hi.f_pos
    | succ j =>
      change 0 < if j = p then (D i).eps n p else (D i).φ j
      split_ifs
      · exact h3
      · exact hi.φ_pos j
  have tM : ∀ a m : Fin (n + 1), Tendsto (fun i => (ρ i a)⁻¹ * (D i).rowM n p a m) V
      (𝓝 (limM p F R L a m)) := by
    rintro ⟨a, ha⟩ ⟨m, hm⟩
    simp only
    cases a with
    | zero => exact (h.S_lim m).congr fun i => by rw [div_eq_inv_mul]; rfl
    | succ j =>
      by_cases hj : j = p
      · subst hj
        refine (h.rowM_lim_p hF hR hL hpL hpR (show m ≤ n by omega)).congr fun i => ?_
        rw [div_eq_inv_mul]
        simp only [ρ, if_true]
      · refine (h.rowM_lim_ne F R L (m := m) (show j < n by omega) hj).congr fun i => ?_
        rw [div_eq_inv_mul]
        simp only [ρ, if_neg hj]
  have tB : ∀ a m : Fin (n + 1), Tendsto (fun i => (ρ i a)⁻¹ * (D i).rowB n p x a m) V
      (𝓝 (limB p F R L x a m)) := by
    rintro ⟨a, ha⟩ ⟨m, hm⟩
    have t := tM ⟨a, ha⟩ ⟨m, hm⟩
    simp only at t ⊢
    cases a with
    | zero => exact t
    | succ j =>
      have t2 : Tendsto (fun i => (ρ i (j + 1))⁻¹ * (D i).J n j m) V (𝓝 (limJ p F R L j m)) := by
        by_cases hj : j = p
        · subst hj
          refine (h.J_lim_p hF hR hL hpL hpR (show m ≤ n by omega)).congr fun i => ?_
          rw [div_eq_inv_mul]
          simp only [ρ, if_true]
        · refine (h.J_lim_ne F R L (m := m) hj).congr fun i => ?_
          rw [div_eq_inv_mul]
          simp only [ρ, if_neg hj]
      refine ((t.const_mul x).sub t2).congr fun i => ?_
      simp only [SlowData.rowM, SlowData.rowB]
      ring
  have tdet : ∀ (A : ι → ℕ → ℕ → ℝ) (B : ℕ → ℕ → ℝ),
      (∀ a m : Fin (n + 1), Tendsto (fun i => (ρ i a)⁻¹ * A i a m) V (𝓝 (B a m))) →
      Tendsto (fun i => (∏ a : Fin (n + 1), (ρ i a)⁻¹) *
        (Matrix.of fun a m : Fin (n + 1) => A i a m).det) V (𝓝 (mat n B).det) := by
    intro A B hAB
    have t1 : Tendsto (fun i => (Matrix.of fun a m : Fin (n + 1) => (ρ i a)⁻¹ * A i a m)) V
        (𝓝 (mat n B)) :=
      tendsto_pi_nhds.mpr fun a => tendsto_pi_nhds.mpr fun m => hAB a m
    have t2 := ((Continuous.matrix_det continuous_id).tendsto (mat n B)).comp t1
    refine t2.congr fun i => ?_
    exact Matrix.det_mul_column (fun a : Fin (n + 1) => (ρ i a)⁻¹)
      (Matrix.of fun a m : Fin (n + 1) => A i a m)
  have t1 := tdet (fun i => (D i).rowM n p) _ tM
  have t2 := tdet (fun i => (D i).rowB n p x) _ tB
  have hM0 := det_limM_ne_zero (F := F) (R := R) (L := L) hp hg.ne'
  have t3 := t2.div t1 hM0
  rw [det_limB (by linarith) hp hpL hpR hg.ne', mul_div_cancel_right₀ _ hM0] at t3
  refine t3.congr' ?_
  filter_upwards [h.valid, t1.eventually_ne hM0] with i hi h1
  simp only [Pi.div_apply]
  rw [hi.det_rowB p x, div_eq_iff h1]
  ring

end SlowLimit

/-! ## Counting the unstable roots of the limit -/

theorem unstable_mul {p q : Polynomial ℂ} (h : p * q ≠ 0) :
    unstable (p * q) = unstable p + unstable q := by
  rw [unstable, Polynomial.roots_mul h, Multiset.filter_add]
  rfl

theorem card_unstable_X_add (a : ℝ) :
    (unstable (Polynomial.X + Polynomial.C (a : ℂ))).card ≤ 1 := by
  refine (Multiset.card_le_card (Multiset.filter_le _ _)).trans ?_
  rw [Polynomial.roots_X_add_C, Multiset.card_singleton]

theorem unstable_X_add {a : ℝ} (ha : 0 < a) :
    unstable (Polynomial.X + Polynomial.C (a : ℂ)) = 0 := by
  have h : ¬ 0 ≤ (-(a : ℂ)).re := by
    rw [Complex.neg_re, Complex.ofReal_re]
    linarith
  rw [unstable, Polynomial.roots_X_add_C, Multiset.filter_singleton, if_neg h]
  rfl

theorem unstable_X_add_pow {a : ℝ} (ha : 0 < a) (k : ℕ) :
    unstable ((Polynomial.X + Polynomial.C (a : ℂ)) ^ k) = 0 := by
  induction k with
  | zero => simp [unstable]
  | succ k ih =>
    rw [pow_succ, unstable_mul, ih, unstable_X_add ha, add_zero]
    exact mul_ne_zero (pow_ne_zero _ (Polynomial.X_add_C_ne_zero _)) (Polynomial.X_add_C_ne_zero _)

/-- A monic polynomial with at most one unstable root which represents the limit. -/
theorem exists_limit_poly {n : ℕ} {θ : ℝ} (h0 : 0 ≤ θ) (hn : 1 ≤ n) (h1 : n = 1 → θ = 0) :
    ∃ χ : Polynomial ℂ, χ.Monic ∧ χ.natDegree = n ∧ (unstable χ).card ≤ 1 ∧
      ∀ x : ℝ, 0 ≤ x → χ.eval (x : ℂ) = (((x + 1) ^ n * (1 - θ / (x + 1) ^ 2) : ℝ) : ℂ) := by
  by_cases hθ : θ = 0
  · refine ⟨(Polynomial.X + Polynomial.C ((1 : ℝ) : ℂ)) ^ n, (Polynomial.monic_X_add_C _).pow n,
      ?_, ?_, ?_⟩
    · rw [(Polynomial.monic_X_add_C _).natDegree_pow, Polynomial.natDegree_X_add_C, mul_one]
    · rw [unstable_X_add_pow one_pos]
      simp
    · intro x _
      simp [hθ]
  · obtain ⟨k, rfl⟩ : ∃ k, n = k + 2 := ⟨n - 2, by
      have : n ≠ 1 := fun h => hθ (h1 h)
      omega⟩
    have m1 := Polynomial.monic_X_add_C ((1 : ℝ) : ℂ)
    have m2 := Polynomial.monic_X_add_C ((1 - √θ : ℝ) : ℂ)
    have m3 := Polynomial.monic_X_add_C ((1 + √θ : ℝ) : ℂ)
    refine ⟨(Polynomial.X + Polynomial.C ((1 : ℝ) : ℂ)) ^ k *
      ((Polynomial.X + Polynomial.C ((1 - √θ : ℝ) : ℂ)) *
        (Polynomial.X + Polynomial.C ((1 + √θ : ℝ) : ℂ))), (m1.pow k).mul (m2.mul m3), ?_, ?_, ?_⟩
    · rw [(m1.pow k).natDegree_mul (m2.mul m3), m2.natDegree_mul m3, m1.natDegree_pow]
      simp only [Polynomial.natDegree_X_add_C]
      ring
    · rw [unstable_mul ((m1.pow k).mul (m2.mul m3)).ne_zero, unstable_mul (m2.mul m3).ne_zero,
        unstable_X_add_pow one_pos, unstable_X_add (show 0 < 1 + √θ by positivity), add_zero,
        zero_add]
      exact card_unstable_X_add _
    · intro x hx
      have hs : (√θ) ^ 2 = θ := Real.sq_sqrt h0
      have hx1 : x + 1 ≠ 0 := by linarith
      have e : (x + 1) ^ (k + 2) * (1 - θ / (x + 1) ^ 2) =
          (x + 1) ^ k * ((x + (1 - √θ)) * (x + (1 + √θ))) := by
        rw [pow_add]
        field_simp
        linear_combination hs
      rw [e]
      simp

/-- **Lemma D.** For `τ` small, `K_slow` has at most one eigenvalue with nonnegative real part. -/
theorem SlowLimit.eventually_K {ι : Type*} {U : Filter ι} {D : ι → SlowData} {n p : ℕ}
    (h : SlowLimit U D n p) :
    ∀ᶠ i in U, (unstable (((D i).K n).charpoly.map (algebraMap ℝ ℂ))).card ≤ 1 := by
  rw [Filter.Eventually, mem_iff_ultrafilter]
  intro V hV
  obtain ⟨θ, h0, h1, ht⟩ := (h.mono hV).exists_charpoly_limit
  obtain ⟨χ, hχ, hχd, hχ1, hχe⟩ := exists_limit_poly h0 (by have := h.hp; omega) h1
  refine eventually_unstable_le_one V (N := n) (fun i => (Matrix.charpoly_monic _).map _)
    (fun i => ?_) hχ hχd hχ1 fun x hx => ?_
  · rw [(Matrix.charpoly_monic _).natDegree_map, Matrix.charpoly_natDegree_eq_dim,
      Fintype.card_fin]
  · rw [hχe x hx]
    refine ((Complex.continuous_ofReal.tendsto _).comp (ht x hx)).congr fun i => ?_
    rw [eval_map_ofReal]
    rfl
end Mod_LimitMatrix

section Mod_FamilySign

/-!
# The two-parameter family `(τ, M)` and Lemma C

The rate constants of Theorem 2 are `multistabParams n r M`, with `τ = 2^(-r)` and `t = τ²`. Their
toric parameters, hence the steady-state polynomial `Q`, do not depend on `M`.

* `family_toric`: the toric parameters of the family;
* `eventually_sign`: for `τ` small, `(-1)^k Q` is positive at `t^(4n+1-2k) / 2` and negative at
  `2 t^(4n+1-2k)`, for `1 ≤ k ≤ 2n-1`.

The consequences for the roots of `Q` are in `Phospho2n1.FamilyRoots`.
-/

open Finset Filter Topology


/-! ## The rate constants -/

/-- `τ = 2^(-r)`. The definition is only used for `r ≥ 2`; smaller values of `r` are replaced
by `2`. -/
def tauQ (r : ℕ) : ℚ := (1 / 2) ^ max r 2

/-- The kinase catalytic rate `k_{3,j} = 1 - τ t^{2j}` with `t = τ²`. -/
def kapQ (r j : ℕ) : ℚ := 1 - tauQ r * (tauQ r ^ 2) ^ (2 * j)

theorem tauQ_pos (r : ℕ) : 0 < tauQ r := by unfold tauQ; positivity

theorem tauQ_le (r : ℕ) : tauQ r ≤ 1 / 4 := by
  calc tauQ r ≤ (1 / 2) ^ 2 :=
        pow_le_pow_of_le_one (by norm_num) (by norm_num) (le_max_right r 2)
    _ = 1 / 4 := by norm_num

theorem kapQ_pos (r j : ℕ) : 0 < kapQ r j := by
  have h1 := tauQ_pos r
  have h2 := tauQ_le r
  have h3 : (tauQ r ^ 2) ^ (2 * j) ≤ 1 := pow_le_one₀ (by positivity) (by nlinarith)
  have h4 : 0 < (tauQ r ^ 2) ^ (2 * j) := by positivity
  unfold kapQ
  nlinarith

/-- The explicit strictly positive dyadic rational rate constants of Theorem 2, equation (1), with
`τ = 2^(-r)`, `t = τ²` and `μ = M + 1`:
`k_{3,j} = 1 - τ t^{2j}`, `k_{2,j} = M k_{3,j}`, `k_{1,j} = μ k_{3,j} t^{-4n}`,
`ℓ_{3,j} = 1`, `ℓ_{2,j} = M`, `ℓ_{1,j} = μ k_{3,j} t^{-(4j+2)}`.
These formulas hold for `r ≥ 2` and `M ≥ 1`, see `multistabParams_formulas`; in order to have a
total function, smaller values of `r` and `M` are replaced by `2` and `1`. -/
def multistabParams (n r M : ℕ) : RateConstants n where
  k1 j := ((max M 1 : ℕ) + 1) * kapQ r j / (tauQ r ^ 2) ^ (4 * n)
  k2 j := (max M 1 : ℕ) * kapQ r j
  k3 j := kapQ r j
  l1 j := ((max M 1 : ℕ) + 1) * kapQ r j / (tauQ r ^ 2) ^ (4 * (j : ℕ) + 2)
  l2 _ := (max M 1 : ℕ)
  l3 _ := 1
  k1_pos j := by
    have := kapQ_pos r j
    have := tauQ_pos r
    positivity
  k2_pos j := mul_pos (by exact_mod_cast le_max_right M 1) (kapQ_pos r j)
  k3_pos j := kapQ_pos r j
  l1_pos j := by
    have := kapQ_pos r j
    have := tauQ_pos r
    positivity
  l2_pos _ := by exact_mod_cast le_max_right M 1
  l3_pos _ := one_pos

/-- The rate constants are those of equation (1) of the paper proof. -/
theorem multistabParams_formulas {n r M : ℕ} (hr : 2 ≤ r) (hM : 1 ≤ M) (j : Fin n) :
    let τ : ℚ := 1 / 2 ^ r
    let t : ℚ := τ ^ 2
    let κ := multistabParams n r M
    κ.k3 j = 1 - τ * t ^ (2 * (j : ℕ)) ∧ κ.k2 j = M * κ.k3 j ∧
      κ.k1 j = (M + 1) * κ.k3 j / t ^ (4 * n) ∧
      κ.l3 j = 1 ∧ κ.l2 j = M ∧ κ.l1 j = (M + 1) * κ.k3 j / t ^ (4 * (j : ℕ) + 2) := by
  have h1 : max r 2 = r := max_eq_left hr
  have h2 : max M 1 = M := max_eq_left hM
  have h3 : tauQ r = 1 / 2 ^ r := by rw [tauQ, h1, one_div_pow]
  simp only [multistabParams, kapQ, h2, h3, and_self]

/-- A rational number is dyadic if it is of the form `a / 2^b`. -/
def IsDyadic (q : ℚ) : Prop := ∃ (a : ℤ) (b : ℕ), q = a / 2 ^ b

theorem IsDyadic.mul {p q : ℚ} (hp : IsDyadic p) (hq : IsDyadic q) : IsDyadic (p * q) := by
  obtain ⟨a, b, rfl⟩ := hp
  obtain ⟨c, d, rfl⟩ := hq
  exact ⟨a * c, b + d, by push_cast; rw [pow_add, div_mul_div_comm]⟩

theorem isDyadic_int (a : ℤ) : IsDyadic a := ⟨a, 0, by simp⟩

/-- All rate constants of the family are dyadic rationals. -/
theorem multistabParams_dyadic (n r M : ℕ) (j : Fin n) :
    IsDyadic ((multistabParams n r M).k1 j) ∧ IsDyadic ((multistabParams n r M).k2 j) ∧
    IsDyadic ((multistabParams n r M).k3 j) ∧ IsDyadic ((multistabParams n r M).l1 j) ∧
    IsDyadic ((multistabParams n r M).l2 j) ∧ IsDyadic ((multistabParams n r M).l3 j) := by
  have hk : IsDyadic (kapQ r j) := by
    refine ⟨2 ^ (max r 2 * (1 + 4 * (j : ℕ))) - 1, max r 2 * (1 + 4 * (j : ℕ)), ?_⟩
    have h : kapQ r j = 1 - 1 / 2 ^ (max r 2 * (1 + 4 * (j : ℕ))) := by
      rw [kapQ, tauQ, ← pow_mul, ← pow_mul, ← pow_add, one_div_pow]
      congr 3
      ring
    rw [h]
    push_cast
    field_simp
  have hinv : ∀ m : ℕ, ((tauQ r ^ 2) ^ m)⁻¹ = ((2 ^ (max r 2 * (2 * m)) : ℤ) : ℚ) := by
    intro m
    rw [tauQ, ← pow_mul, ← pow_mul, one_div_pow, one_div, inv_inv]
    push_cast
    rfl
  have hM : IsDyadic ((max M 1 : ℕ) : ℚ) := by
    have := isDyadic_int ((max M 1 : ℕ) : ℤ)
    rwa [Int.cast_natCast] at this
  have hM1 : IsDyadic (((max M 1 : ℕ) : ℚ) + 1) := by
    have := isDyadic_int (((max M 1 : ℕ) : ℤ) + 1)
    rwa [Int.cast_add, Int.cast_natCast, Int.cast_one] at this
  refine ⟨?_, hM.mul hk, hk, ?_, hM, ⟨1, 0, by simp [multistabParams]⟩⟩
  · simp only [multistabParams]
    rw [div_eq_mul_inv, hinv]
    exact (hM1.mul hk).mul (isDyadic_int _)
  · simp only [multistabParams]
    rw [div_eq_mul_inv, hinv]
    exact (hM1.mul hk).mul (isDyadic_int _)

/-! ## The toric parameters, for a real parameter `τ` -/

/-- `β_j = t^{-4nj + 2j²}`. -/
noncomputable def betaT (n : ℕ) (t : ℝ) (j : ℕ) : ℝ := t ^ (-(4 * n * j) + 2 * j ^ 2 : ℤ)
/-- `α_i = t^{4n - 4ni + 2i²}`. -/
noncomputable def alphaT (n : ℕ) (t : ℝ) (i : ℕ) : ℝ := t ^ (4 * n - 4 * n * i + 2 * i ^ 2 : ℤ)
/-- `k_{3,j} = 1 - τ t^{2j}`. -/
noncomputable def kapT (τ : ℝ) (j : ℕ) : ℝ := 1 - τ * (τ ^ 2) ^ (2 * j)
/-- `γ_j = β_j (1 - τ t^{2j})`. -/
noncomputable def gammaT (n : ℕ) (τ : ℝ) (j : ℕ) : ℝ := betaT n (τ ^ 2) j * kapT τ j

/-- The steady-state polynomial of the family; it does not depend on `M`. -/
noncomputable def polyT (n : ℕ) (τ : ℝ) : Polynomial ℝ :=
  polyQ (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ) n

/-- `a_m = t^{2m²} v^m`. -/
noncomputable def aa (t v : ℝ) (m : ℕ) : ℝ := t ^ (2 * m ^ 2) * v ^ m

section algebra


theorem alphaT_eq {n : ℕ} {t : ℝ} (ht : 0 < t) (i : ℕ) : alphaT n t i = t ^ (4 * n) * betaT n t i := by
  rw [alphaT, betaT, ← zpow_natCast, ← zpow_add₀ ht.ne']
  congr 1
  push_cast
  ring

theorem alphaT_succ {n : ℕ} {t : ℝ} (ht : 0 < t) (j : ℕ) : alphaT n t (j + 1) = t ^ (4 * j + 2) * betaT n t j := by
  rw [alphaT, betaT, ← zpow_natCast, ← zpow_add₀ ht.ne']
  congr 1
  push_cast
  ring

theorem betaT_scale {n : ℕ} {t : ℝ} (ht : 0 < t) (j : ℕ) (v : ℝ) :
    betaT n t j * (t ^ (4 * n) * v) ^ j = aa t v j := by
  have h : betaT n t j * (t ^ (4 * n)) ^ j = t ^ (2 * j ^ 2) := by
    rw [betaT, ← pow_mul, ← zpow_natCast, ← zpow_natCast, ← zpow_add₀ ht.ne']
    congr 1
    push_cast
    ring
  rw [mul_pow, aa]
  linear_combination v ^ j * h

theorem aa_pos {t : ℝ} (ht : 0 < t) {v : ℝ} (hv : 0 < v) (m : ℕ) : 0 < aa t v m := by
  unfold aa; positivity

theorem aa_succ (t v : ℝ) (j : ℕ) : aa t v (j + 1) = t ^ (4 * j + 2) * v * aa t v j := by
  simp only [aa]
  ring

theorem kapT_mem {τ : ℝ} (h0 : 0 < τ) (h1 : τ ≤ 1 / 4) (j : ℕ) : 0 < kapT τ j ∧ kapT τ j < 1 := by
  have h3 : (τ ^ 2) ^ (2 * j) ≤ 1 := pow_le_one₀ (by positivity) (by nlinarith)
  have h4 : 0 < (τ ^ 2) ^ (2 * j) := by positivity
  unfold kapT
  constructor <;> nlinarith [mul_pos h0 h4]

/-- The toric parameters of the family. -/
theorem family_toric (n r M : ℕ) :
    ToricParams (multistabParams n r M) (alphaT n ((tauQ r : ℝ) ^ 2)) (betaT n ((tauQ r : ℝ) ^ 2))
      (gammaT n (tauQ r)) := by
  have h0 : (0 : ℝ) < tauQ r := by exact_mod_cast tauQ_pos r
  have h1 : (tauQ r : ℝ) ≤ 1 / 4 := by
    have := (Rat.cast_le (K := ℝ)).mpr (tauQ_le r)
    push_cast at this
    exact this
  have ht : (0 : ℝ) < (tauQ r : ℝ) ^ 2 := by positivity
  have hb : ∀ j, 0 < betaT n ((tauQ r : ℝ) ^ 2) j := fun j => zpow_pos ht _
  have hk : ∀ j, (kapQ r j : ℝ) = kapT (tauQ r) j := by
    intro j; simp only [kapQ, kapT]; push_cast; rfl
  exact {
    α_pos := fun i => zpow_pos ht _
    β_pos := hb
    γ_pos := fun j => mul_pos (hb j) (kapT_mem h0 h1 j).1
    γ_lt_β := fun j => by
      have := (kapT_mem h0 h1 j).2
      unfold gammaT
      nlinarith [hb j]
    hK := fun j => by
      rw [alphaT_eq ht]
      simp only [multistabParams]
      push_cast
      field_simp
    hR := fun j => by
      simp only [multistabParams, gammaT]
      rw [hk]
      push_cast
      ring
    hL := fun j => by
      rw [alphaT_succ ht]
      simp only [multistabParams, gammaT]
      rw [← hk]
      push_cast
      field_simp }

/-- `D̂(v) = ∑ τ t^{2j} a_j`. -/
noncomputable def DD (n : ℕ) (τ v : ℝ) : ℝ := ∑ j ∈ range n, τ * (τ ^ 2) ^ (2 * j) * aa (τ ^ 2) v j

/-- The rescaled polynomial: `Q(ρ v) = ρ Q̂(v)` with `ρ = t^{4n}` and `u = ρ v`. -/
noncomputable def Qhat (n : ℕ) (τ v : ℝ) : ℝ :=
  v * DD n τ v ^ 2 * (1 + (τ ^ 2) ^ (4 * n) * v) -
    (1 - (τ ^ 2) ^ (4 * n) * v) * (∑ i ∈ range (n + 1), aa (τ ^ 2) v i) *
      ((∑ j ∈ range n, aa (τ ^ 2) v j) * (1 - (τ ^ 2) ^ (4 * n) * v) +
        (τ ^ 2) ^ (4 * n) * v * DD n τ v)

theorem polyT_scale {τ : ℝ} (h0 : 0 < τ) (n : ℕ) (v : ℝ) :
    (polyT n τ).eval ((τ ^ 2) ^ (4 * n) * v) = (τ ^ 2) ^ (4 * n) * Qhat n τ v := by
  have ht : 0 < τ ^ 2 := by positivity
  have hA : (polyA (alphaT n (τ ^ 2)) n).eval ((τ ^ 2) ^ (4 * n) * v) =
      (τ ^ 2) ^ (4 * n) * ∑ i ∈ range (n + 1), aa (τ ^ 2) v i := by
    rw [polyA, eval_psum, mul_sum]
    exact sum_congr rfl fun i _ => by rw [alphaT_eq ht, mul_assoc, betaT_scale ht]
  have hB : (polyB (betaT n (τ ^ 2)) n).eval ((τ ^ 2) ^ (4 * n) * v) =
      ∑ j ∈ range n, aa (τ ^ 2) v j := by
    rw [polyB, eval_psum]
    exact sum_congr rfl fun i _ => betaT_scale ht i v
  have hC : (polyC (gammaT n τ) n).eval ((τ ^ 2) ^ (4 * n) * v) =
      ∑ j ∈ range n, aa (τ ^ 2) v j - DD n τ v := by
    rw [polyC, eval_psum, DD, ← sum_sub_distrib]
    refine sum_congr rfl fun i _ => ?_
    rw [gammaT, kapT, ← betaT_scale ht i v]
    ring
  rw [polyT, eval_polyQ, hA, hB, hC, Qhat]
  ring

end algebra

/-! ## Asymptotics as `τ → 0⁺` -/

section asymptotics


/-- `t^E ξ^m → 0` for `E ≥ 1` and `ξ` in a compact subset of `(0, ∞)`. -/
theorem pow_small {ι : Type*} {U : Filter ι} {τ : ι → ℝ} {ξ : ι → ℝ} (hτ : Tendsto τ U (𝓝 0)) (h0 : ∀ i, 0 < τ i ∧ τ i ≤ 1 / 4)
    (hξ : ∀ᶠ i in U, 1 / 2 ≤ ξ i ∧ ξ i ≤ 2) {E : ℤ} (hE : 1 ≤ E) (m : ℤ) :
    Tendsto (fun i => (τ i ^ 2) ^ E * ξ i ^ m) U (𝓝 0) := by
  have t1 : Tendsto (fun i => τ i ^ 2 * 2 ^ m.natAbs) U (𝓝 0) := by
    have := (hτ.pow 2).mul_const ((2 : ℝ) ^ m.natAbs)
    simpa using this
  refine squeeze_zero' ?_ ?_ t1
  · filter_upwards [hξ] with i hi
    have h1 : 0 < ξ i := by linarith
    have h2 := (h0 i).1
    positivity
  · filter_upwards [hξ] with i hi
    have h1 : 0 < ξ i := by linarith [hi.1]
    have h2 := h0 i
    have h3 : 0 < τ i ^ 2 := by have := h2.1; positivity
    have e1 : (τ i ^ 2) ^ E ≤ τ i ^ 2 := by
      calc (τ i ^ 2) ^ E ≤ (τ i ^ 2) ^ (1 : ℤ) :=
            zpow_le_zpow_right_of_le_one₀ h3 (by nlinarith) hE
        _ = τ i ^ 2 := zpow_one _
    have e2 : ξ i ^ m ≤ 2 ^ m.natAbs := by
      obtain ⟨k, rfl | rfl⟩ := m.eq_nat_or_neg
      · rw [zpow_natCast, Int.natAbs_natCast]
        exact pow_le_pow_left₀ h1.le hi.2 k
      · rw [zpow_neg, zpow_natCast, ← inv_pow, Int.natAbs_neg, Int.natAbs_natCast]
        refine pow_le_pow_left₀ (inv_nonneg.mpr h1.le) ?_ k
        rw [inv_le_comm₀ h1 two_pos]
        linarith [hi.1]
    exact mul_le_mul e1 e2 (by positivity) h3.le

theorem aa_zpow {t : ℝ} (ht : 0 < t) (k : ℕ) (x : ℝ) (m : ℕ) :
    aa t (x * t ^ (1 - 2 * k : ℤ)) m = t ^ (2 * m ^ 2 + (1 - 2 * k) * m : ℤ) * x ^ m := by
  rw [aa, mul_pow, ← zpow_natCast, ← zpow_natCast (t ^ (1 - 2 * k : ℤ)), ← zpow_mul,
    zpow_add₀ ht.ne']
  push_cast
  ring

theorem aa_div {t x : ℝ} (ht : 0 < t) (hx : 0 < x) (k a b : ℕ) :
    aa t (x * t ^ (1 - 2 * k : ℤ)) a / aa t (x * t ^ (1 - 2 * k : ℤ)) b =
      t ^ (((a : ℤ) - b) * (2 * (a + b) + 1 - 2 * k)) * x ^ ((a : ℤ) - b) := by
  rw [aa_zpow ht, aa_zpow ht, mul_div_mul_comm, ← zpow_sub₀ ht.ne', ← zpow_natCast x a,
    ← zpow_natCast x b, ← zpow_sub₀ hx.ne']
  congr 2
  ring

/-- The ratios of the monomials `a_m` away from the dominant index. -/
theorem aa_ratio {ι : Type*} {U : Filter ι} {τ : ι → ℝ} {ξ : ι → ℝ} (hτ : Tendsto τ U (𝓝 0)) (h0 : ∀ i, 0 < τ i ∧ τ i ≤ 1 / 4)
    (hξ : ∀ᶠ i in U, 1 / 2 ≤ ξ i ∧ ξ i ≤ 2) (k a b : ℕ)
    (hab : 0 < ((a : ℤ) - b) * (2 * (a + b) + 1 - 2 * k)) :
    Tendsto (fun i => aa (τ i ^ 2) (ξ i * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) a /
      aa (τ i ^ 2) (ξ i * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) b) U (𝓝 0) := by
  refine (pow_small hτ h0 hξ (E := ((a : ℤ) - b) * (2 * (a + b) + 1 - 2 * k)) (by omega)
    ((a : ℤ) - b)).congr' ?_
  filter_upwards [hξ] with i hi
  have h2 := (h0 i).1
  rw [aa_div (by positivity) (by linarith [hi.1])]

/-- Positivity of the exponents away from the dominant index `p = ⌊k/2⌋`. -/
theorem exponent_pos {k p a b : ℕ} (hk : k = 2 * p ∨ k = 2 * p + 1)
    (hab : (p ≤ b ∧ b < a) ∨ (a < b ∧ b ≤ p)) :
    0 < ((a : ℤ) - b) * (2 * (a + b) + 1 - 2 * k) := by
  obtain ⟨h1, h2⟩ | ⟨h1, h2⟩ := hab
  · exact mul_pos (by omega) (by omega)
  · exact mul_pos_of_neg_of_neg (by omega) (by omega)

/-- **Lemma C**, limit of the rescaled polynomial at `v = x t^{-(2k-1)}`. -/
theorem Qhat_lim {ι : Type*} {U : Filter ι} {τ : ι → ℝ} (hτ : Tendsto τ U (𝓝 0)) (h0 : ∀ i, 0 < τ i ∧ τ i ≤ 1 / 4) {n k p q : ℕ}
    (hk : (k = 2 * p ∧ p = q + 1) ∨ (k = 2 * p + 1 ∧ q = p)) (hkn : k ≤ 2 * n - 1) {x ℓ : ℝ}
    (hx : 1 / 2 ≤ x ∧ x ≤ 2) (hℓ : ℓ = if k = 2 * p then x⁻¹ else x) :
    Tendsto (fun i => Qhat n (τ i) (x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) /
      aa (τ i ^ 2) (x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) p ^ 2) U (𝓝 (ℓ - 1)) := by
  have hx0 : 0 < x := by linarith [hx.1]
  have hp : p < n := by omega
  have hq : q < n := by omega
  have hξ : ∀ᶠ _i in U, 1 / 2 ≤ x ∧ x ≤ 2 := Eventually.of_forall fun _ => hx
  have hk' : k = 2 * p ∨ k = 2 * p + 1 := by omega
  let v : ι → ℝ := fun i => x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)
  have ht : ∀ i, 0 < τ i ^ 2 := fun i => by have := (h0 i).1; positivity
  have hv : ∀ i, 0 < v i := fun i => mul_pos hx0 (zpow_pos (ht i) _)
  have ha : ∀ i m, aa (τ i ^ 2) (v i) m ≠ 0 := fun i m => (aa_pos (ht i) (hv i) m).ne'
  have rat : ∀ a, Tendsto (fun i => aa (τ i ^ 2) (v i) a / aa (τ i ^ 2) (v i) p) U
      (𝓝 (dl a p)) := by
    intro a
    by_cases hap : a = p
    · subst hap
      rw [dl_self]
      exact tendsto_const_nhds.congr fun i => (div_self (ha i a)).symm
    · rw [dl_ne hap]
      exact aa_ratio hτ h0 hξ k a p (exponent_pos hk' (by omega))
  have tA : Tendsto (fun i => (∑ a ∈ range (n + 1), aa (τ i ^ 2) (v i) a) /
      aa (τ i ^ 2) (v i) p) U (𝓝 1) := by
    have t := tendsto_sum_dl (U := U) (s := range (n + 1)) fun a _ => rat a
    rw [if_pos (mem_range.mpr (by omega))] at t
    exact t.congr fun i => by rw [sum_div]
  have tB : Tendsto (fun i => (∑ a ∈ range n, aa (τ i ^ 2) (v i) a) /
      aa (τ i ^ 2) (v i) p) U (𝓝 1) := by
    have t := tendsto_sum_dl (U := U) (s := range n) fun a _ => rat a
    rw [if_pos (mem_range.mpr hp)] at t
    exact t.congr fun i => by rw [sum_div]
  have tD : Tendsto (fun i => DD n (τ i) (v i) / aa (τ i ^ 2) (v i) p) U (𝓝 0) := by
    have t := tendsto_finsetSum (range n) fun a _ =>
      (hτ.mul ((hτ.pow 2).pow (2 * a))).mul (rat a)
    simp only [zero_mul, sum_const_zero] at t
    refine t.congr fun i => ?_
    rw [DD, sum_div]
    exact sum_congr rfl fun a _ => by rw [mul_div_assoc]
  have tu : Tendsto (fun i => (τ i ^ 2) ^ (4 * n) * v i) U (𝓝 0) := by
    refine (pow_small hτ h0 hξ (E := 4 * n + 1 - 2 * k) (by omega) 1).congr fun i => ?_
    simp only [v, zpow_one]
    rw [← zpow_natCast (τ i ^ 2) (4 * n), mul_left_comm, ← zpow_add₀ (ht i).ne', mul_comm]
    congr 2
    push_cast
    ring
  -- the dominant term of `D̂`
  have tD1 : Tendsto (fun i => DD n (τ i) (v i) /
      (τ i * (τ i ^ 2) ^ (2 * q) * aa (τ i ^ 2) (v i) q)) U (𝓝 1) := by
    have t := tendsto_sum_dl (U := U) (s := range n) (b := q)
      (g := fun i a => (τ i * (τ i ^ 2) ^ (2 * a) * aa (τ i ^ 2) (v i) a) /
        (τ i * (τ i ^ 2) ^ (2 * q) * aa (τ i ^ 2) (v i) q)) (fun a _ => by
      have e : ∀ i, (τ i * (τ i ^ 2) ^ (2 * a) * aa (τ i ^ 2) (v i) a) /
          (τ i * (τ i ^ 2) ^ (2 * q) * aa (τ i ^ 2) (v i) q) =
          (τ i ^ 2) ^ (((a : ℤ) - q) * (2 * (a + q) + 3 - 2 * k)) * x ^ ((a : ℤ) - q) := by
        intro i
        have h1 := (h0 i).1.ne'
        rw [mul_div_mul_comm, mul_div_mul_comm, div_self h1, one_mul, aa_div (ht i) hx0,
          ← zpow_natCast (τ i ^ 2) (2 * a), ← zpow_natCast (τ i ^ 2) (2 * q),
          ← zpow_sub₀ (ht i).ne', ← mul_assoc,
          ← zpow_add₀ (ht i).ne']
        congr 2
        push_cast
        ring
      simp only [e]
      by_cases haq : a = q
      · subst haq
        simp only [dl_self, sub_self, zero_mul, zpow_zero, mul_one]
        exact tendsto_const_nhds
      · rw [dl_ne haq]
        refine pow_small hτ h0 hξ ?_ _
        have : 0 < ((a : ℤ) - q) * (2 * (a + q) + 3 - 2 * k) := by
          obtain h1 | h1 := lt_or_gt_of_ne haq
          · exact mul_pos_of_neg_of_neg (by omega) (by omega)
          · exact mul_pos (by omega) (by omega)
        omega)
    rw [if_pos (mem_range.mpr hq)] at t
    exact t.congr fun i => by rw [DD, sum_div]
  have hexact : ∀ i, v i * (τ i * (τ i ^ 2) ^ (2 * q) * aa (τ i ^ 2) (v i) q) ^ 2 /
      aa (τ i ^ 2) (v i) p ^ 2 = ℓ := by
    intro i
    have hti := ht i
    have h2 : v i * (τ i ^ 2) ^ (2 * k - 1 : ℤ) = x := by
      simp only [v]
      rw [mul_assoc, ← zpow_add₀ hti.ne', show (1 - 2 * k + (2 * k - 1) : ℤ) = 0 by ring,
        zpow_zero, mul_one]
    have hvi := (hv i).ne'
    have haq := ha i q
    have hap := ha i p
    obtain ⟨hk1, rfl⟩ | ⟨hk1, rfl⟩ := hk
    · rw [hℓ, if_pos hk1, aa_succ]
      rw [hk1, show ((2 * ((2 * (q + 1) : ℕ) : ℤ)) - 1 : ℤ) = ((4 * q + 3 : ℕ) : ℤ) by
        push_cast; ring, zpow_natCast] at h2
      rw [← h2]
      field_simp
      ring
    · rw [hℓ, if_neg (by omega)]
      rw [hk1, show ((2 * ((2 * q + 1 : ℕ) : ℤ)) - 1 : ℤ) = ((4 * q + 1 : ℕ) : ℤ) by
        push_cast; ring, zpow_natCast] at h2
      rw [← h2]
      field_simp
      ring
  have tvD : Tendsto (fun i => v i * DD n (τ i) (v i) ^ 2 / aa (τ i ^ 2) (v i) p ^ 2) U
      (𝓝 ℓ) := by
    have t := (tD1.pow 2).const_mul ℓ
    rw [one_pow, mul_one] at t
    refine t.congr fun i => ?_
    rw [← hexact i]
    have h1 := (h0 i).1.ne'
    have haq := ha i q
    have hap := ha i p
    field_simp
  have t := (tvD.mul (tu.const_add 1)).sub
    (((tu.const_sub 1).mul tA).mul ((tB.mul (tu.const_sub 1)).add (tu.mul tD)))
  refine (t.congr fun i => ?_).trans_eq (by ring_nf)
  change _ = Qhat n (τ i) (v i) / aa (τ i ^ 2) (v i) p ^ 2
  rw [Qhat]
  have hap := ha i p
  field_simp

/-- The base points `t^{4n+1-2k}` of the brackets. -/
noncomputable def pt (n : ℕ) (τ : ℝ) (k : ℕ) : ℝ := (τ ^ 2) ^ (4 * n + 1 - 2 * k : ℤ)

theorem pt_eq {n k : ℕ} {τ : ℝ} (h0 : 0 < τ) (x : ℝ) :
    x * pt n τ k = (τ ^ 2) ^ (4 * n) * (x * (τ ^ 2) ^ (1 - 2 * k : ℤ)) := by
  have ht : 0 < τ ^ 2 := by positivity
  rw [pt, mul_left_comm, ← zpow_natCast (τ ^ 2) (4 * n), ← zpow_add₀ ht.ne']
  congr 2
  push_cast
  ring

/-- The sign conditions which isolate the roots. -/
def SignCond (n : ℕ) (τ : ℝ) : Prop := ∀ k, 1 ≤ k → k ≤ 2 * n - 1 →
  0 < (-1) ^ k * (polyT n τ).eval (1 / 2 * pt n τ k) ∧
    (-1) ^ k * (polyT n τ).eval (2 * pt n τ k) < 0

/-- **Lemma C**, consequence: for `τ` small the sign conditions hold. -/
theorem eventually_sign {ι : Type*} {U : Filter ι} {τ : ι → ℝ} (hτ : Tendsto τ U (𝓝 0)) (h0 : ∀ i, 0 < τ i ∧ τ i ≤ 1 / 4) (n : ℕ) :
    ∀ᶠ i in U, SignCond n (τ i) := by
  have key : ∀ k, 1 ≤ k → k ≤ 2 * n - 1 → ∀ᶠ i in U,
      0 < (-1) ^ k * (polyT n (τ i)).eval (1 / 2 * pt n (τ i) k) ∧
        (-1) ^ k * (polyT n (τ i)).eval (2 * pt n (τ i) k) < 0 := by
    intro k hk1 hk2
    obtain ⟨p, q, hpq⟩ : ∃ p q, (k = 2 * p ∧ p = q + 1) ∨ (k = 2 * p + 1 ∧ q = p) := by
      obtain ⟨p, hp⟩ | ⟨p, hp⟩ := Nat.even_or_odd k
      · exact ⟨p, p - 1, Or.inl (by omega)⟩
      · exact ⟨p, p, Or.inr (by omega)⟩
    have t1 := (Qhat_lim hτ h0 hpq hk2 (x := 1 / 2) (by norm_num) rfl).const_mul ((-1 : ℝ) ^ k)
    have t2 := (Qhat_lim hτ h0 hpq hk2 (x := 2) (by norm_num) rfl).const_mul ((-1 : ℝ) ^ k)
    have s1 : 0 < (-1 : ℝ) ^ k * ((if k = 2 * p then (1 / 2 : ℝ)⁻¹ else 1 / 2) - 1) := by
      obtain ⟨h1, -⟩ | ⟨h1, -⟩ := hpq
      · rw [if_pos h1, h1, pow_mul]; norm_num
      · rw [if_neg (by omega), h1, pow_succ, pow_mul]; norm_num
    have s2 : (-1 : ℝ) ^ k * ((if k = 2 * p then (2 : ℝ)⁻¹ else 2) - 1) < 0 := by
      obtain ⟨h1, -⟩ | ⟨h1, -⟩ := hpq
      · rw [if_pos h1, h1, pow_mul]; norm_num
      · rw [if_neg (by omega), h1, pow_succ, pow_mul]; norm_num
    filter_upwards [t1.eventually_const_lt s1, t2.eventually_lt_const s2] with i h1 h2
    have hi := (h0 i).1
    have hpos : ∀ x : ℝ, 0 < x →
        0 < (τ i ^ 2) ^ (4 * n) * aa (τ i ^ 2) (x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) p ^ 2 := by
      intro x hx
      have := aa_pos (t := τ i ^ 2) (by positivity)
        (v := x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) (by positivity) p
      positivity
    have e : ∀ x : ℝ, 0 < x → (-1 : ℝ) ^ k * (polyT n (τ i)).eval (x * pt n (τ i) k) =
        (τ i ^ 2) ^ (4 * n) * aa (τ i ^ 2) (x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) p ^ 2 *
          ((-1) ^ k * (Qhat n (τ i) (x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) /
            aa (τ i ^ 2) (x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) p ^ 2)) := by
      intro x hx
      have := (aa_pos (t := τ i ^ 2) (by positivity)
        (v := x * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) (by positivity) p).ne'
      rw [pt_eq hi, polyT_scale hi]
      field_simp
    rw [e _ (by norm_num), e _ (by norm_num)]
    exact ⟨mul_pos (hpos _ (by norm_num)) h1, mul_neg_of_pos_of_neg (hpos _ (by norm_num)) h2⟩
  have h2 := (eventually_all_finset (Icc 1 (2 * n - 1)) (l := U)
    (p := fun k i => 0 < (-1) ^ k * (polyT n (τ i)).eval (1 / 2 * pt n (τ i) k) ∧
        (-1) ^ k * (polyT n (τ i)).eval (2 * pt n (τ i) k) < 0)).mpr fun k hk =>
      key k (mem_Icc.mp hk).1 (mem_Icc.mp hk).2
  filter_upwards [h2] with i hi k h1 h3
  exact hi k (mem_Icc.mpr ⟨h1, h3⟩)

end asymptotics
end Mod_FamilySign

section Mod_FamilyRoots

/-!
# The roots of the family and the steady-state data

* `family_roots`: if the sign conditions of Lemma C hold, then `Q` has exactly `2n-1` roots in
  `(0,1)`; the `k`-th one is `ξ t^(4n+1-2k)` with `1/2 < ξ < 2`, and `(-1)^(k-1) Q' > 0` there;
* `rootData`: the data `w, k, e, f, σ` of the steady state attached to a root;
* `rootData_valid`, `rootData_sumS`: the three conservation laws;
* `rootData_fastSlowAt`: the rate constants `multistabParams n r M` have the fast–slow form at this
  steady state, with `μ = M + 1`;
* `rootData_slowLimit`: the hypotheses of Lemma D hold, with the dominant site `⌊k/2⌋`.
-/

open Finset Filter Topology


/-! ## General facts on `Q` for toric parameters -/

section toric


theorem polyQ_zero_neg {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) : (polyQ α β γ n).eval 0 < 0 := by
  have hA : (polyA α n).eval 0 = α 0 := by
    rw [polyA, eval_psum, sum_eq_single 0] <;> simp +contextual
  have hB : (polyB β n).eval 0 = β 0 := by
    rw [polyB, eval_psum, sum_eq_single 0] <;> simp +contextual
    omega
  rw [eval_polyQ, hA, hB]
  nlinarith [mul_pos (hp.α_pos 0) (hp.β_pos 0)]

theorem polyQ_one_pos {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) : 0 < (polyQ α β γ n).eval 1 := by
  have h := CB_neg hp hn one_pos
  rw [eval_polyQ]
  nlinarith [mul_pos_of_neg_of_neg h h]

theorem polyQ_props {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) :
    (polyQ α β γ n).natDegree = 2 * n + 1 ∧ (polyQ α β γ n).leadingCoeff < 0 := by
  obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  have h1 := hp.α_pos (k + 1)
  have h2 := hp.γ_pos k
  refine ⟨?_, ?_⟩
  · rw [natDegree_polyQ k h1.ne' h2.ne']; ring
  · rw [leadingCoeff_polyQ k h1.ne' h2.ne']
    linarith [mul_pos h1 h2]

theorem polyQ_root_gt {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) :
    ∃ b, 1 < b ∧ (polyQ α β γ n).eval b = 0 := by
  obtain ⟨hd, hl⟩ := polyQ_props hp hn
  have h1 := polyQ_one_pos hp hn
  have ht := (polyQ α β γ n).tendsto_atBot_of_leadingCoeff_nonpos
    (Polynomial.natDegree_pos_iff_degree_pos.mp (by omega)) hl.le
  obtain ⟨M, hM1, hM⟩ := ((eventually_ge_atTop (1 : ℝ)).and (ht.eventually_lt_atBot 0)).exists
  obtain ⟨b, hb, hb0⟩ := intermediate_value_Icc' hM1 (polyQ α β γ n).continuousOn ⟨hM.le, h1.le⟩
  refine ⟨b, hb.1.lt_of_ne ?_, hb0⟩
  rintro rfl
  exact h1.ne' hb0

theorem polyQ_root_lt {n : ℕ} {κ : RateConstants n} {α : ℕ → ℝ} {β : ℕ → ℝ} {γ : ℕ → ℝ} (hp : ToricParams κ α β γ) (hn : 0 < n) :
    ∃ a, a < 0 ∧ (polyQ α β γ n).eval a = 0 := by
  obtain ⟨hd, hl⟩ := polyQ_props hp hn
  have h0 := polyQ_zero_neg hp hn
  have hX : (-Polynomial.X : Polynomial ℝ).natDegree = 1 := by simp
  have hd' : ((polyQ α β γ n).comp (-Polynomial.X)).natDegree = 2 * n + 1 := by
    rw [Polynomial.natDegree_comp, hX, hd, mul_one]
  have hl' : 0 ≤ ((polyQ α β γ n).comp (-Polynomial.X)).leadingCoeff := by
    rw [Polynomial.leadingCoeff_comp (by rw [hX]; norm_num), hd, Polynomial.leadingCoeff_neg,
      Polynomial.leadingCoeff_X, Odd.neg_one_pow ⟨n, rfl⟩]
    linarith
  have ht := ((polyQ α β γ n).comp (-Polynomial.X)).tendsto_atTop_of_leadingCoeff_nonneg
    (Polynomial.natDegree_pos_iff_degree_pos.mp (by omega)) hl'
  obtain ⟨M, hM1, hM⟩ := ((eventually_ge_atTop (0 : ℝ)).and (ht.eventually_gt_atTop 0)).exists
  simp only [Polynomial.eval_comp, Polynomial.eval_neg, Polynomial.eval_X] at hM
  obtain ⟨a, ha, ha0⟩ := intermediate_value_Icc' (neg_nonpos.mpr hM1)
    (polyQ α β γ n).continuousOn ⟨h0.le, hM.le⟩
  refine ⟨a, ha.2.lt_of_ne ?_, ha0⟩
  rintro rfl
  exact h0.ne ha0

/-- The sign of the derivative at a simple root `r`, from the sign of `Q` at a point `b > r` such
that `Q` has no root in `(r, b)`. -/
theorem deriv_pos_of_root {Q : Polynomial ℝ} {r b : ℝ} (hrb : r < b) (h0 : Q.eval r = 0)
    (hd : Q.derivative.eval r ≠ 0) (hno : ∀ x ∈ Set.Ioo r b, Q.eval x ≠ 0) (hb : 0 < Q.eval b) :
    0 < Q.derivative.eval r := by
  obtain ⟨q, rfl⟩ := Polynomial.dvd_iff_isRoot.mpr h0
  have e1 : ((Polynomial.X - Polynomial.C r) * q).derivative.eval r = q.eval r := by simp
  have e2 : ∀ x, ((Polynomial.X - Polynomial.C r) * q).eval x = (x - r) * q.eval x := by simp
  rw [e1] at hd ⊢
  rw [e2] at hb
  have hqb : 0 < q.eval b := (mul_pos_iff_of_pos_left (sub_pos.mpr hrb)).mp hb
  by_contra hneg
  have hqr : q.eval r < 0 := lt_of_le_of_ne (not_lt.mp hneg) hd
  obtain ⟨x, hx, hx0⟩ := intermediate_value_Ioo hrb.le q.continuousOn ⟨hqr, hqb⟩
  exact hno x hx (by rw [e2]; simp [hx0])

end toric

/-! ## The roots of the family -/

section roots


theorem pt_pos {τ : ℝ} (h0 : 0 < τ) (n k : ℕ) : 0 < pt n τ k := zpow_pos (by positivity) _

theorem pt_sep {n : ℕ} {τ : ℝ} (h0 : 0 < τ) (h1 : τ ≤ 1 / 4) {i j : ℕ} (hij : i < j) :
    2 * pt n τ i < 1 / 2 * pt n τ j := by
  have ht : 0 < τ ^ 2 := by positivity
  have ht1 : τ ^ 2 ≤ 1 / 16 := by nlinarith
  have h2 : pt n τ i ≤ pt n τ j * τ ^ 2 := by
    rw [pt, pt, ← zpow_add_one₀ ht.ne']
    exact zpow_le_zpow_right_of_le_one₀ ht (by linarith) (by omega)
  nlinarith [pt_pos h0 n j]

theorem pt_le {n : ℕ} {τ : ℝ} (h0 : 0 < τ) (h1 : τ ≤ 1 / 4) {k : ℕ} (hn : 0 < n) (hk : k ≤ 2 * n - 1) :
    pt n τ k ≤ τ ^ 2 := by
  have ht : 0 < τ ^ 2 := by positivity
  calc pt n τ k ≤ (τ ^ 2) ^ (1 : ℤ) :=
        zpow_le_zpow_right_of_le_one₀ ht (by nlinarith) (by omega)
    _ = τ ^ 2 := zpow_one _

/-- `Q` has exactly `2n-1` roots in `(0,1)`, one in each bracket, and the sign of `Q'` alternates,
starting with a positive sign at the smallest root. -/
theorem family_roots {n : ℕ} {τ : ℝ} {κ : RateConstants n} (hn : 0 < n)
    (hp : ToricParams κ (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ)) (h0 : 0 < τ)
    (h1 : τ ≤ 1 / 4) (hs : SignCond n τ) :
    ∃ r : Fin (2 * n - 1) → ℝ, StrictMono r ∧
      (∀ j : Fin (2 * n - 1),
        r j ∈ Set.Ioo (1 / 2 * pt n τ (j + 1)) (2 * pt n τ (j + 1))) ∧
      rootSet (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ) n = Set.range r ∧
      ∀ j : Fin (2 * n - 1), 0 < (-1) ^ (j : ℕ) * (polyT n τ).derivative.eval (r j) := by
  have hbr : ∀ j : Fin (2 * n - 1), 1 / 2 * pt n τ (j + 1) < 2 * pt n τ (j + 1) := by
    intro j
    linarith [pt_pos h0 n (j + 1)]
  have h : ∀ j : Fin (2 * n - 1),
      ∃ r ∈ Set.Ioo (1 / 2 * pt n τ (j + 1)) (2 * pt n τ (j + 1)), (polyT n τ).eval r = 0 := by
    intro j
    obtain ⟨s1, s2⟩ := hs (j + 1) (by omega) (by omega)
    obtain h | h := neg_one_pow_eq_or ℝ ((j : ℕ) + 1)
    · rw [h] at s1 s2
      exact intermediate_value_Ioo' (hbr j).le (polyT n τ).continuousOn ⟨by linarith, by linarith⟩
    · rw [h] at s1 s2
      exact intermediate_value_Ioo (hbr j).le (polyT n τ).continuousOn ⟨by linarith, by linarith⟩
  choose r hr hr0 using h
  have hmono : StrictMono r := fun i j hij =>
    (hr i).2.trans ((pt_sep h0 h1 (by omega)).trans (hr j).1)
  have hr1 : ∀ k, r k ∈ Set.Ioo (0 : ℝ) 1 := by
    intro k
    have h2 := pt_pos h0 n (k + 1)
    have h3 := pt_le h0 h1 (k := k + 1) hn (by omega)
    exact ⟨by linarith [(hr k).1], by nlinarith [(hr k).2]⟩
  obtain ⟨hd, hl⟩ := polyQ_props hp hn
  obtain ⟨a, ha, ha0⟩ := polyQ_root_lt hp hn
  obtain ⟨b, hb, hb0⟩ := polyQ_root_gt hp hn
  have hQ : polyT n τ ≠ 0 := by
    intro h
    rw [polyT] at h
    rw [h] at hl
    simp at hl
  obtain ⟨t1, t2⟩ := simple_roots_of_count hQ (by rw [polyT]; omega) r hmono.injective hr1 hr0
    ha ha0 hb hb0
  refine ⟨r, hmono, hr, ?_, fun j => ?_⟩
  · ext x
    constructor
    · rintro ⟨hx, hx0⟩
      exact t1 x hx hx0
    · rintro ⟨k, rfl⟩
      exact ⟨hr1 k, hr0 k⟩
  · have hne : (-1 : ℝ) ^ (j : ℕ) ≠ 0 := pow_ne_zero _ (by norm_num)
    have e : (Polynomial.C ((-1 : ℝ) ^ (j : ℕ)) * polyT n τ).derivative.eval (r j) =
        (-1) ^ (j : ℕ) * (polyT n τ).derivative.eval (r j) := by
      rw [Polynomial.derivative_C_mul, Polynomial.eval_C_mul]
    rw [← e]
    refine deriv_pos_of_root (hr j).2 (by rw [Polynomial.eval_C_mul, hr0, mul_zero])
      (by rw [e]; exact mul_ne_zero hne (t2 j)) (fun x hx hx0 => ?_) ?_
    · rw [Polynomial.eval_C_mul] at hx0
      have h3 := pt_le h0 h1 (k := j + 1) hn (by omega)
      obtain ⟨i, hi⟩ := t1 x ⟨(hr1 j).1.trans hx.1, by nlinarith [hx.2]⟩
        ((mul_eq_zero.mp hx0).resolve_left hne)
      obtain hij | hij | hij := lt_trichotomy i j
      · exact lt_asymm (hmono hij) (hi ▸ hx.1)
      · rw [hij] at hi
        exact hx.1.ne hi
      · have h4 := pt_sep (n := n) h0 h1 (i := j + 1) (j := i + 1) (by omega)
        linarith [(hr i).1, hx.2]
    · have s2 := (hs (j + 1) (by omega) (by omega)).2
      rw [pow_succ] at s2
      rw [Polynomial.eval_C_mul]
      linarith

end roots

/-! ## The steady-state data of a root -/

/-- The data of the steady state `x(u)` of the family. -/
noncomputable def rootData (n : ℕ) (τ u : ℝ) : SlowData where
  w m := betaT n (τ ^ 2) m * u ^ m * yOf (betaT n (τ ^ 2)) (gammaT n τ) n u
  k := kapT τ
  e := eOf (betaT n (τ ^ 2)) (gammaT n τ) n u
  f := eOf (betaT n (τ ^ 2)) (gammaT n τ) n u / u
  σ := (τ ^ 2) ^ (4 * n) / eOf (betaT n (τ ^ 2)) (gammaT n τ) n u

section data


theorem rootData_valid {n : ℕ} {τ : ℝ} {u : ℝ} {κ : RateConstants n} (hn : 0 < n)
    (hp : ToricParams κ (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ)) (h0 : 0 < τ)
    (h1 : τ ≤ 1 / 4) (hu : u ∈ rootSet (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ) n) :
    (rootData n τ u).Valid n := by
  have he := eOf_pos hp hn hu.1
  have hy := yOf_pos hp hn hu.1
  have hu0 := hu.1.1
  have hZ := Z_xOf hp hn hu
  rw [xOf, Z_psi] at hZ
  have z0 := congrFun hZ 0
  have z1 := congrFun hZ 1
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one] at z0 z1
  refine ⟨fun m => mul_pos (mul_pos (hp.β_pos m) (pow_pos hu0 m)) hy, fun m => (kapT_mem h0 h1 m).1,
    he, div_pos he hu0, div_pos (by positivity) he, ?_, ?_⟩
  · rw [polyB, eval_psum, sum_mul] at z0
    exact z0
  · rw [polyC, eval_psum, sum_mul] at z1
    rw [← z1]
    simp only [rootData]
    congr 1
    refine sum_congr rfl fun m _ => ?_
    rw [gammaT]
    ring

theorem rootData_sumS {n : ℕ} {τ : ℝ} {u : ℝ} {κ : RateConstants n} (hn : 0 < n)
    (hp : ToricParams κ (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ)) (h0 : 0 < τ)
    (hu : u ∈ rootSet (alphaT n (τ ^ 2)) (betaT n (τ ^ 2)) (gammaT n τ) n) :
    (rootData n τ u).σ * ∑ m ∈ range (n + 1), (rootData n τ u).w m =
      (rootData n τ u).e + (rootData n τ u).f := by
  have hZ := Z_xOf hp hn hu
  rw [xOf, Z_psi] at hZ
  have z0 := congrFun hZ 0
  have z1 := congrFun hZ 1
  have z2 := congrFun hZ 2
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val] at z0 z1 z2
  have hA : (polyA (alphaT n (τ ^ 2)) n).eval u =
      (τ ^ 2) ^ (4 * n) * ∑ m ∈ range (n + 1), betaT n (τ ^ 2) m * u ^ m := by
    rw [polyA, eval_psum, mul_sum]
    exact sum_congr rfl fun m _ => by rw [alphaT_eq (by positivity), mul_assoc]
  rw [hA] at z2
  simp only [rootData, ← sum_mul]
  linear_combination z2 - z0 - z1

/-- The rate constants have the fast–slow form at the steady state `x(u)`, with `μ = M + 1`. -/
theorem rootData_fastSlowAt {n : ℕ} (hn : 0 < n) (r M : ℕ) {u : ℝ}
    (hu : u ∈ rootSet (alphaT n ((tauQ r : ℝ) ^ 2)) (betaT n ((tauQ r : ℝ) ^ 2))
      (gammaT n (tauQ r)) n) :
    FastSlowAt (multistabParams n r M)
      (xOf (alphaT n ((tauQ r : ℝ) ^ 2)) (betaT n ((tauQ r : ℝ) ^ 2)) (gammaT n (tauQ r)) n u)
      (rootData n (tauQ r) u) (((max M 1 : ℕ) : ℝ) + 1) := by
  have hp := family_toric n r M
  have he := (eOf_pos hp hn hu.1).ne'
  have hu0 := hu.1.1.ne'
  have h0 : (0 : ℝ) < tauQ r := by exact_mod_cast tauQ_pos r
  have ht : (0 : ℝ) < (tauQ r : ℝ) ^ 2 := by positivity
  have hk : ∀ j, (kapQ r j : ℝ) = kapT (tauQ r) j := by
    intro j; simp only [kapQ, kapT]; push_cast; rfl
  refine ⟨rfl, rfl, fun i => ?_, fun j => hk j, fun j => ?_, fun j => ?_, fun j => ?_, fun j => ?_,
    fun j => ?_⟩
  · rw [xOf, psi_S, alphaT_eq ht]
    simp only [rootData, SlowData.s]
    ring
  · simp only [multistabParams]
    push_cast
    rfl
  · simp only [multistabParams, rootData, ← hk]
    push_cast
    ring
  · simp only [multistabParams]
    push_cast
    ring
  · simp only [multistabParams, rootData, SlowData.s, SlowData.φ, ← hk]
    push_cast
    field_simp
  · have h3 : (tauQ r : ℝ) ^ 2 ≠ 0 := ht.ne'
    have h2 := alphaT_succ (n := n) ht j
    rw [alphaT_eq ht] at h2
    have e1 : (rootData n (tauQ r) u).f * (rootData n (tauQ r) u).s (j + 1) =
        ((tauQ r : ℝ) ^ 2) ^ (4 * (j : ℕ) + 2) * (rootData n (tauQ r) u).w j := by
      simp only [rootData, SlowData.s]
      generalize eOf _ _ _ _ = e at *
      generalize yOf _ _ _ _ = y at *
      field_simp
      linear_combination u ^ (j : ℕ) * u * y * h2
    rw [e1]
    simp only [multistabParams, SlowData.φ, rootData, ← hk]
    push_cast
    field_simp

end data

/-! ## The data satisfy the hypotheses of Lemma D -/

theorem rootData_slowLimit {ι : Type*} {U : Filter ι} {τ u : ι → ℝ} {n k : ℕ}
    (hτ : Tendsto τ U (𝓝 0)) (h0 : ∀ i, 0 < τ i ∧ τ i ≤ 1 / 4) (hk1 : 1 ≤ k)
    (hk2 : k ≤ 2 * n - 1)
    (hu : ∀ᶠ i in U, u i ∈ Set.Ioo (1 / 2 * pt n (τ i) k) (2 * pt n (τ i) k))
    (hv : ∀ᶠ i in U, (rootData n (τ i) (u i)).Valid n)
    (hS : ∀ᶠ i in U, (rootData n (τ i) (u i)).σ *
      ∑ m ∈ range (n + 1), (rootData n (τ i) (u i)).w m =
        (rootData n (τ i) (u i)).e + (rootData n (τ i) (u i)).f) :
    SlowLimit U (fun i => rootData n (τ i) (u i)) n (k / 2) where
  hp := by omega
  valid := hv
  sumS := hS
  k_lim j := by
    have t := (hτ.mul ((hτ.pow 2).pow (2 * j))).const_sub 1
    simpa [rootData, kapT] using t
  u_lim := by
    have t : Tendsto (fun i => 2 * τ i ^ 2) U (𝓝 0) := by
      simpa using (hτ.pow 2).const_mul 2
    refine squeeze_zero' ?_ ?_ t
    · filter_upwards [hv] with i hi
      exact (div_pos hi.e_pos hi.f_pos).le
    · filter_upwards [hv, hu] with i hi hi'
      have h1 := pt_le (n := n) (h0 i).1 (h0 i).2 (k := k) (by omega) hk2
      have h2 := hi.e_pos.ne'
      have h3 : (rootData n (τ i) (u i)).e / (rootData n (τ i) (u i)).f = u i := by
        change eOf _ _ _ _ ≠ 0 at h2
        simp only [rootData]
        rw [div_div_cancel₀ h2]
      rw [h3]
      linarith [hi'.2]
  ratio a b hab := by
    have hξ : ∀ᶠ i in U, 1 / 2 ≤ u i / pt n (τ i) k ∧ u i / pt n (τ i) k ≤ 2 := by
      filter_upwards [hu] with i hi
      have h1 := pt_pos (h0 i).1 n k
      exact ⟨(le_div_iff₀ h1).mpr hi.1.le, (div_le_iff₀ h1).mpr hi.2.le⟩
    refine (aa_ratio hτ h0 hξ k a b (exponent_pos (by omega) hab)).congr' ?_
    filter_upwards [hv] with i hi
    have ht : 0 < τ i ^ 2 := by have := (h0 i).1; positivity
    have h1 := pt_pos (h0 i).1 n k
    have e1 : u i = (τ i ^ 2) ^ (4 * n) * (u i / pt n (τ i) k * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) := by
      rw [← pt_eq (h0 i).1, div_mul_cancel₀ _ h1.ne']
    have e2 : ∀ m, (rootData n (τ i) (u i)).w m =
        aa (τ i ^ 2) (u i / pt n (τ i) k * (τ i ^ 2) ^ (1 - 2 * k : ℤ)) m *
          yOf (betaT n (τ i ^ 2)) (gammaT n (τ i)) n (u i) := by
      intro m
      rw [← betaT_scale ht (n := n), ← e1]
      rfl
    have h2 := (hi.w_pos b).ne'
    rw [e2] at h2
    rw [e2, e2, mul_div_mul_right _ _ (right_ne_zero_of_mul h2)]
end Mod_FamilyRoots

section Mod_Multistability

/-!
# Choice of the two parameters

* `charpoly_restrict`: the characteristic polynomial of the reduced Jacobian is that of the full
  Jacobian on the stoichiometric subspace;
* `charpoly_eval_zero`: the constant coefficient of the characteristic polynomial of the reduced
  Jacobian at the steady state `x(u)` is a positive multiple of `Q'(u)`;
* `exists_good_params`: first `τ = 2^(-r)` is chosen small (Lemmas C and D, for the `2n-1` roots at
  the same time), then `μ = M + 1` is chosen large (Lemmas A and B). For this choice, the reduced
  Jacobian at each of the `2n-1` steady states has at most one eigenvalue in `{Re z ≥ 0}`.
-/

open Finset Filter Topology



/-! ## The full Jacobian on the stoichiometric subspace -/

/-- The stoichiometric subspace is invariant under the Jacobian of the mass-action system. -/
theorem fderiv_odeRHS_mem_range {n : ℕ} (κ : RateConstants n) (x : Fin (3 * n + 3) → ℝ) :
    ∀ w ∈ LinearMap.range (stoich n).mulVecLin,
      (fderiv ℝ (odeRHS κ) x : (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ)) w ∈
        LinearMap.range (stoich n).mulVecLin := by
  intro w _
  rw [range_stoich_eq_ker_Z, LinearMap.mem_ker]
  exact Z_fderiv_odeRHS κ x w

theorem charpoly_restrict {n : ℕ} (κ : RateConstants n) {ω : Fin 3 → ℝ} {x : Fin (3 * n + 3) → ℝ}
    (hx : Z n x = ω) :
    LinearMap.charpoly (fderiv ℝ (reducedODE κ ω) (P n x) :
        (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) =
      LinearMap.charpoly
        ((fderiv ℝ (odeRHS κ) x : (Fin (3 * n + 3) → ℝ) →ₗ[ℝ] (Fin (3 * n + 3) → ℝ)).restrict
          (fderiv_odeRHS_mem_range κ x)) := by
  rw [← LinearEquiv.charpoly_conj
    ((LinearEquiv.ofEq _ _ (range_stoich_eq_ker_Z n)).trans (kerZEquiv n))]
  exact congrArg LinearMap.charpoly (LinearMap.ext fun v => fderiv_reducedODE_apply κ hx v)

/-! ## The constant coefficient -/

theorem charpoly_eval_zero {n : ℕ} {κ : RateConstants n} {α β γ : ℕ → ℝ} (hp : ToricParams κ α β γ)
    (hn : 0 < n) {u : ℝ} (hu : u ∈ rootSet α β γ n) :
    ∃ c : ℝ, 0 < c ∧
      (LinearMap.charpoly (fderiv ℝ (reducedODE κ ![1, 1, 2]) (P n (xOf α β γ n u)) :
        (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ))).eval 0 =
        c * (polyQ α β γ n).derivative.eval u := by
  have hα := hp.α_pos 0
  have hcb := CB_neg hp hn hu.1.1
  have hf : 0 < xOf α β γ n u idxF :=
    psi_pos hp hu.1.1 (eOf_pos hp hn hu.1) (yOf_pos hp hn hu.1) idxF
  have hprod : 0 < ∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j *
      (κ.l1 j * xOf α β γ n u idxF)) := by
    refine prod_pos fun j _ => ?_
    have h1 : (0 : ℝ) < κ.k2 j := by exact_mod_cast κ.k2_pos j
    have h2 : (0 : ℝ) < κ.k3 j := by exact_mod_cast κ.k3_pos j
    have h3 : (0 : ℝ) < κ.l3 j := by exact_mod_cast κ.l3_pos j
    have h4 : (0 : ℝ) < κ.l1 j := by exact_mod_cast κ.l1_pos j
    positivity
  have hdet := det_fderiv_reducedODE hp hn hu
  rw [LinearMap.det_eq_sign_charpoly_coeff, Module.finrank_fin_fun] at hdet
  refine ⟨(∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j * (κ.l1 j * xOf α β γ n u idxF))) /
    (α 0 * ((polyB β n).eval u - (polyC γ n).eval u)),
    div_pos hprod (mul_pos hα (by linarith)), ?_⟩
  rw [← Polynomial.coeff_zero_eq_eval_zero]
  have e1 : (-1 : ℝ) ^ (3 * n) * (-1) ^ (3 * n) = 1 := by
    rw [← pow_add, Even.neg_one_pow ⟨3 * n, rfl⟩]
  have e2 : (-1 : ℝ) ^ (3 * n) * (-1) ^ (n + 1) = -1 := by
    rw [← pow_add, Odd.neg_one_pow ⟨2 * n, by ring⟩]
  have e3 : α 0 * ((polyB β n).eval u - (polyC γ n).eval u) =
      -(α 0 * ((polyC γ n).eval u - (polyB β n).eval u)) := by ring
  rw [e3, div_neg]
  generalize LinearMap.charpoly (fderiv ℝ (reducedODE κ ![1, 1, 2]) (P n (xOf α β γ n u)) :
    (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) = p at hdet ⊢
  linear_combination (-1 : ℝ) ^ (3 * n) * hdet - p.coeff 0 * e1 +
    (∏ j : Fin n, (((κ.k2 j : ℝ) + κ.k3 j) * κ.l3 j * (κ.l1 j * xOf α β γ n u idxF))) /
      (α 0 * ((polyC γ n).eval u - (polyB β n).eval u)) *
        (polyQ α β γ n).derivative.eval u * e2

/-! ## The choice of `r` and `M` -/

theorem tauQ_mem (r : ℕ) : (0 : ℝ) < tauQ r ∧ (tauQ r : ℝ) ≤ 1 / 4 := by
  refine ⟨by exact_mod_cast tauQ_pos r, ?_⟩
  have := (Rat.cast_le (K := ℝ)).mpr (tauQ_le r)
  push_cast at this
  exact this

theorem tendsto_tauQ : Tendsto (fun r => (tauQ r : ℝ)) atTop (𝓝 0) := by
  refine (tendsto_pow_atTop_nhds_zero_of_lt_one (r := (1 / 2 : ℝ)) (by norm_num)
    (by norm_num)).congr' ?_
  filter_upwards [eventually_ge_atTop 2] with r hr
  rw [tauQ, max_eq_left hr]
  push_cast
  rfl

theorem tendsto_mu : Tendsto (fun M : ℕ => ((max M 1 : ℕ) : ℝ) + 1) atTop atTop := by
  refine tendsto_atTop_mono (fun M => ?_) (tendsto_natCast_atTop_atTop (R := ℝ))
  have : (M : ℝ) ≤ ((max M 1 : ℕ) : ℝ) := by exact_mod_cast le_max_left M 1
  linarith

/-- For a suitable choice of `r` and `M`, the positive steady states in the class `(1, 1, 2)` are
`x_0, …, x_{2n-2}`; the reduced Jacobian at `x_j` has at most one eigenvalue in `{Re z ≥ 0}`, and
the constant coefficient of its characteristic polynomial has the sign `(-1)^j`. -/
theorem exists_good_params {n : ℕ} (hn : 0 < n) :
    ∃ r M : ℕ, 2 ≤ r ∧ 1 ≤ M ∧ ∃ x : Fin (2 * n - 1) → Fin (3 * n + 3) → ℝ,
      Function.Injective x ∧
      positiveSteadyStates (multistabParams n r M) ![1, 1, 2] = Set.range x ∧
      ∀ j : Fin (2 * n - 1),
        (unstable ((LinearMap.charpoly
          (fderiv ℝ (reducedODE (multistabParams n r M) ![1, 1, 2]) (P n (x j)) :
            (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ))).map (algebraMap ℝ ℂ))).card ≤ 1 ∧
        0 < (-1) ^ (j : ℕ) * (LinearMap.charpoly
          (fderiv ℝ (reducedODE (multistabParams n r M) ![1, 1, 2]) (P n (x j)) :
            (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ))).eval 0 := by
  have hp := family_toric n
  have hsign := eventually_sign tendsto_tauQ tauQ_mem n
  have hroots : ∀ r, ∃ u : Fin (2 * n - 1) → ℝ, SignCond n (tauQ r) → StrictMono u ∧
      (∀ j : Fin (2 * n - 1),
        u j ∈ Set.Ioo (1 / 2 * pt n (tauQ r) (j + 1)) (2 * pt n (tauQ r) (j + 1))) ∧
      rootSet (alphaT n ((tauQ r : ℝ) ^ 2)) (betaT n ((tauQ r : ℝ) ^ 2)) (gammaT n (tauQ r)) n =
        Set.range u ∧
      ∀ j : Fin (2 * n - 1), 0 < (-1) ^ (j : ℕ) * (polyT n (tauQ r)).derivative.eval (u j) := by
    intro r
    by_cases h : SignCond n (tauQ r)
    · obtain ⟨u, hu⟩ := family_roots hn (hp r 1) (tauQ_mem r).1 (tauQ_mem r).2 h
      exact ⟨u, fun _ => hu⟩
    · exact ⟨0, fun h' => absurd h' h⟩
  choose u hu using hroots
  have hmem : ∀ r, SignCond n (tauQ r) → ∀ j, u r j ∈ rootSet (alphaT n ((tauQ r : ℝ) ^ 2))
      (betaT n ((tauQ r : ℝ) ^ 2)) (gammaT n (tauQ r)) n := by
    intro r h j
    rw [(hu r h).2.2.1]
    exact ⟨j, rfl⟩
  have hvalid : ∀ r, SignCond n (tauQ r) → ∀ j, (rootData n (tauQ r) (u r j)).Valid n :=
    fun r h j => rootData_valid hn (hp r 1) (tauQ_mem r).1 (tauQ_mem r).2 (hmem r h j)
  -- first choice: `τ = 2^(-r)` small
  have hK : ∀ᶠ r in atTop, ∀ j : Fin (2 * n - 1),
      (unstable (((rootData n (tauQ r) (u r j)).K n).charpoly.map (algebraMap ℝ ℂ))).card ≤ 1 := by
    rw [eventually_all]
    intro j
    refine SlowLimit.eventually_K (rootData_slowLimit (k := j + 1) tendsto_tauQ tauQ_mem
      (by omega) (by omega) ?_ ?_ ?_)
    · filter_upwards [hsign] with r h using (hu r h).2.1 j
    · filter_upwards [hsign] with r h using hvalid r h j
    · filter_upwards [hsign] with r h using
        rootData_sumS hn (hp r 1) (tauQ_mem r).1 (hmem r h j)
  obtain ⟨r, hr2, hs, hKr⟩ := ((eventually_ge_atTop 2).and (hsign.and hK)).exists
  -- second choice: `μ = M + 1` large
  have hJ : ∀ᶠ M : ℕ in atTop, ∀ j : Fin (2 * n - 1),
      (unstable ((fastSlow ((rootData n (tauQ r) (u r j)).matC n)
        ((rootData n (tauQ r) (u r j)).A21 n) ((rootData n (tauQ r) (u r j)).A22 n)
          (((max M 1 : ℕ) : ℝ) + 1)).charpoly.map (algebraMap ℝ ℂ))).card ≤ 1 := by
    rw [eventually_all]
    intro j
    have hv := hvalid r hs j
    exact fast_slow_eventually _ _ _ tendsto_mu _
      (fun i => one_div_pos.mpr (hv.φ_pos (SlowData.site n i))) hv.A22_neg (hKr j)
  obtain ⟨M, hM1, hJM⟩ := ((eventually_ge_atTop 1).and hJ).exists
  have hbij := bijOn_xOf (hp r M) hn
  refine ⟨r, M, hr2, hM1, fun j => xOf (alphaT n ((tauQ r : ℝ) ^ 2)) (betaT n ((tauQ r : ℝ) ^ 2))
    (gammaT n (tauQ r)) n (u r j), ?_, ?_, fun j => ⟨?_, ?_⟩⟩
  · intro i j h
    exact (hu r hs).1.injective (hbij.injOn (hmem r hs i) (hmem r hs j) h)
  · rw [← hbij.image_eq, (hu r hs).2.2.1, ← Set.range_comp]
    rfl
  · rw [charpoly_reduced_eq (Z_xOf (hp r M) hn (hmem r hs j)) (hvalid r hs j)
      (rootData_fastSlowAt hn r M (hmem r hs j))]
    exact hJM j
  · obtain ⟨c, hc, e⟩ := charpoly_eval_zero (hp r M) hn (hmem r hs j)
    rw [e, mul_left_comm]
    exact mul_pos hc ((hu r hs).2.2.2 j)
end Mod_Multistability


section FinalProof
open Finset

theorem card_roots_reducedCharpoly {n : ℕ} (κ : RateConstants n) (ω : Fin 3 → ℝ)
    (x : Fin (3 * n + 3) → ℝ) : (reducedCharpoly κ ω x).roots.card = 3 * n := by
  rw [IsAlgClosed.card_roots_eq_natDegree, reducedCharpoly, Polynomial.natDegree_map,
    LinearMap.charpoly_natDegree, Module.finrank_fin_fun]

theorem proof : type_of% @_root_.Bio.n_site_phosphorylation_2n_1_steady_states.statement := by
  classical
  intro n hn
  obtain ⟨r, M, hr, hM, x, hinj, hset, hx⟩ := exists_good_params (n := n) hn
  refine ⟨multistabParams n r M,
    univ.image fun i : Fin n => x ⟨2 * i, by omega⟩,
    univ.image fun i : Fin (n - 1) => x ⟨2 * i + 1, by omega⟩,
    ?_, ⟨?_, ?_⟩, ?_, ?_, ?_, ?_⟩
  · rw [disjoint_left]
    intro y h1 h2
    obtain ⟨i, -, rfl⟩ := mem_image.mp h1
    obtain ⟨j, -, h⟩ := mem_image.mp h2
    have := congrArg Fin.val (hinj h)
    simp only at this
    omega
  · rw [card_image_of_injective, card_univ, Fintype.card_fin]
    intro i j h
    have := congrArg Fin.val (hinj h)
    simp only at this
    exact Fin.ext (by omega)
  · rw [card_image_of_injective, card_univ, Fintype.card_fin]
    intro i j h
    have := congrArg Fin.val (hinj h)
    simp only at this
    exact Fin.ext (by omega)
  · intro y
    change _ ↔ y ∈ positiveSteadyStates (multistabParams n r M) ![1, 1, 2]
    rw [hset, mem_union, mem_image, mem_image]
    constructor
    · rintro (⟨i, -, rfl⟩ | ⟨i, -, rfl⟩) <;> exact ⟨_, rfl⟩
    · rintro ⟨j, rfl⟩
      obtain ⟨k, hk⟩ | ⟨k, hk⟩ := Nat.even_or_odd (j : ℕ)
      · exact Or.inl ⟨⟨k, by omega⟩, mem_univ _, congrArg x (Fin.ext (by simp only; omega))⟩
      · exact Or.inr ⟨⟨k, by omega⟩, mem_univ _, congrArg x (Fin.ext (by simp only; omega))⟩
  · intro y hy
    have hmem_ss : y ∈ positiveSteadyStates (multistabParams n r M) ![1, 1, 2] := by
      rw [hset]
      rw [mem_union, mem_image, mem_image] at hy
      rcases hy with ⟨i, -, rfl⟩ | ⟨i, -, rfl⟩ <;> exact ⟨_, rfl⟩
    have hZ : Z n y = ![1, 1, 2] := hmem_ss.2.2
    rw [mem_union, mem_image, mem_image] at hy
    have hdet0 : (LinearMap.charpoly (fderiv ℝ (reducedODE (multistabParams n r M) ![1, 1, 2]) (P n y) :
        (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ))).eval 0 ≠ 0 := by
      rcases hy with ⟨i, -, rfl⟩ | ⟨i, -, rfl⟩
      · have h2 := (hx ⟨2 * i, by omega⟩).2
        rw [Even.neg_one_pow ⟨(i : ℕ), by simp only; ring⟩, one_mul] at h2
        exact ne_of_gt h2
      · have h2 := (hx ⟨2 * i + 1, by omega⟩).2
        rw [Odd.neg_one_pow ⟨(i : ℕ), rfl⟩, neg_one_mul, neg_pos] at h2
        exact ne_of_lt h2
    have hdet : LinearMap.det (fderiv ℝ (reducedODE (multistabParams n r M) ![1, 1, 2]) (P n y) :
        (Fin (3 * n) → ℝ) →ₗ[ℝ] (Fin (3 * n) → ℝ)) ≠ 0 := by
      rw [LinearMap.det_eq_sign_charpoly_coeff, Polynomial.coeff_zero_eq_eval_zero]
      exact mul_ne_zero (pow_ne_zero _ (by norm_num)) hdet0
    have hunit : IsUnit (fderiv ℝ (reducedODE (multistabParams n r M) ![1, 1, 2]) (P n y)) := by
      rw [ContinuousLinearMap.isUnit_iff_bijective]
      exact (Module.End.isUnit_iff _).mp
        ((LinearMap.isUnit_iff_isUnit_det _).mpr (isUnit_iff_ne_zero.mpr hdet))
    exact ⟨hunit, (isUnit_fderiv_reducedODE_iff _ hZ).mp hunit⟩
  · intro y hy
    obtain ⟨i, -, rfl⟩ := mem_image.mp hy
    obtain ⟨h1, h2⟩ := hx ⟨2 * i, by omega⟩
    rw [Even.neg_one_pow ⟨(i : ℕ), by simp only; ring⟩, one_mul] at h2
    exact ⟨card_roots_reducedCharpoly _ _ _, (sink_or_saddle (LinearMap.charpoly_monic _) h1).1 h2⟩
  · intro y hy
    obtain ⟨i, -, rfl⟩ := mem_image.mp hy
    obtain ⟨h1, h2⟩ := hx ⟨2 * i + 1, by omega⟩
    rw [Odd.neg_one_pow ⟨(i : ℕ), rfl⟩, neg_one_mul, neg_pos] at h2
    obtain ⟨lam, hlam, h3⟩ := (sink_or_saddle (LinearMap.charpoly_monic _) h1).2 h2
    have hcard := card_roots_reducedCharpoly (multistabParams n r M) ![1, 1, 2]
      (x ⟨2 * i + 1, by omega⟩)
    refine ⟨hcard, ?_, lam, hlam, h3⟩
    have h4 := congrArg Multiset.card (Multiset.filter_add_not (fun z : ℂ => 0 ≤ z.re)
      (reducedCharpoly (multistabParams n r M) ![1, 1, 2] (x ⟨2 * i + 1, by omega⟩)).roots)
    have h5 : ((reducedCharpoly (multistabParams n r M) ![1, 1, 2]
        (x ⟨2 * i + 1, by omega⟩)).roots.filter fun z : ℂ => 0 ≤ z.re).card = 1 := by
      change (unstable _).card = 1
      exact (congrArg Multiset.card h3).trans (Multiset.card_singleton _)
    rw [Multiset.card_add, h5, hcard] at h4
    simp only [not_le] at h4
    omega

end FinalProof

end Bio.n_site_phosphorylation_2n_1_steady_states
