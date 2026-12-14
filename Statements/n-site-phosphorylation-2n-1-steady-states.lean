import Mathlib

/-!
Formal statement of the biology problem `n-site-phosphorylation-2n-1-steady-states`:
Can the sequential distributive $n$-site phosphorylation network attain $2n - 1$ nondegenerate
positive steady states in a single stoichiometric compatibility class?
https://lefttosolve.com/biology/p/n-site-phosphorylation-2n-1-steady-states

For any $n \ge 1$, the sequential distributive $n$-site phosphorylation/dephosphorylation network
with kinase $E$ and phosphatase $F$ has $3n + 3$ species:
* free kinase $E$, free phosphatase $F$,
* substrate phosphoforms $S_0, \dots, S_n$,
* kinase–substrate complexes $X_0 = ES_0, \dots, X_{n-1} = ES_{n-1}$,
* phosphatase–substrate complexes $Y_0 = FS_1, \dots, Y_{n-1} = FS_n$,

and $6n$ mass-action reactions (for $i = 0, \dots, n - 1$):
* $E + S_i \xrightarrow{a_i} X_i$, $X_i \xrightarrow{b_i} E + S_i$, $X_i \xrightarrow{c_i} E + S_{i+1}$,
* $F + S_{i+1} \xrightarrow{d_i} Y_i$, $Y_i \xrightarrow{e_i} F + S_{i+1}$, $Y_i \xrightarrow{f_i} F + S_i$.

The theorem states that for every $n \ge 1$, there exist positive real rate constants and
$2n - 1$ pairwise distinct positive steady states lying in the same stoichiometric compatibility
class, each nondegenerate (the Fréchet derivative of the mass-action vector field has trivial
kernel on the stoichiometric subspace).

Written by @akutuva21. Body stays `sorry` for statement review; full machine-checked proof
(zero `sorry`, standard axioms only) is verified in `akutuva21/crnt-lean`
(`CRNT/Multistationarity/NSitePhosphorylation.lean`).
-/

namespace Bio.n_site_phosphorylation_2n_1_steady_states

/-- The $3n + 3$ species of the sequential distributive $n$-site phosphorylation network. -/
inductive Species (n : ℕ) where
  | E : Species n
  | F : Species n
  | S : Fin (n + 1) → Species n
  | X : Fin n → Species n
  | Y : Fin n → Species n
  deriving DecidableEq

/-- Explicit equivalence exhibiting `Species n` as a finite type of size $3n + 3$. -/
def speciesEquiv (n : ℕ) :
    Species n ≃ Unit ⊕ Unit ⊕ Fin (n + 1) ⊕ Fin n ⊕ Fin n where
  toFun
    | .E => Sum.inl ()
    | .F => Sum.inr (Sum.inl ())
    | .S k => Sum.inr (Sum.inr (Sum.inl k))
    | .X i => Sum.inr (Sum.inr (Sum.inr (Sum.inl i)))
    | .Y i => Sum.inr (Sum.inr (Sum.inr (Sum.inr i)))
  invFun
    | Sum.inl () => .E
    | Sum.inr (Sum.inl ()) => .F
    | Sum.inr (Sum.inr (Sum.inl k)) => .S k
    | Sum.inr (Sum.inr (Sum.inr (Sum.inl i))) => .X i
    | Sum.inr (Sum.inr (Sum.inr (Sum.inr i))) => .Y i
  left_inv := by rintro (_ | _ | k | i | i) <;> rfl
  right_inv := by rintro (⟨⟩ | ⟨⟩ | k | i | i) <;> rfl

instance (n : ℕ) : Fintype (Species n) :=
  Fintype.ofEquiv _ (speciesEquiv n).symm

/-- Positive mass-action rate constants $(a_i, b_i, c_i, d_i, e_i, f_i)$ for $i = 0, \dots, n - 1$. -/
structure Rates (n : ℕ) where
  a : Fin n → ℝ
  b : Fin n → ℝ
  c : Fin n → ℝ
  d : Fin n → ℝ
  e : Fin n → ℝ
  f : Fin n → ℝ
  ha : ∀ i, 0 < a i
  hb : ∀ i, 0 < b i
  hc : ∀ i, 0 < c i
  hd : ∀ i, 0 < d i
  he : ∀ i, 0 < e i
  hf : ∀ i, 0 < f i

/-- State space $\mathbb{R}^{3n+3}$ indexed by `Species n`. -/
abbrev State (n : ℕ) := Species n → ℝ

/-- A state is strictly positive if every species concentration is strictly positive. -/
def IsPositive {n : ℕ} (x : State n) : Prop :=
  ∀ s : Species n, 0 < x s

/-- Basis vector $e_s$ in `State n`. -/
def basisVec {n : ℕ} (s : Species n) : State n :=
  fun s' => if s' = s then 1 else 0

/-- Reaction vector of the $r$-th reaction ($r \in \mathrm{Fin}\ 6$) at step $i \in \mathrm{Fin}\ n$:
`0`: `E + S_i → X_i`, `1`: `X_i → E + S_i`, `2`: `X_i → E + S_{i+1}`,
`3`: `F + S_{i+1} → Y_i`, `4`: `Y_i → F + S_{i+1}`, `5`: `Y_i → F + S_i`. -/
def reactionVec {n : ℕ} (r : Fin n × Fin 6) : State n :=
  let i := r.1
  let sLo : Species n := .S ⟨i.1, Nat.lt_succ_of_lt i.2⟩
  let sHi : Species n := .S ⟨i.1 + 1, Nat.succ_lt_succ i.2⟩
  match r.2 with
  | 0 => basisVec (.X i) - basisVec .E - basisVec sLo
  | 1 => basisVec .E + basisVec sLo - basisVec (.X i)
  | 2 => basisVec .E + basisVec sHi - basisVec (.X i)
  | 3 => basisVec (.Y i) - basisVec .F - basisVec sHi
  | 4 => basisVec .F + basisVec sHi - basisVec (.Y i)
  | 5 => basisVec .F + basisVec sLo - basisVec (.Y i)

/-- The stoichiometric subspace: the real linear span of all $6n$ reaction vectors. -/
def stoichSubspace (n : ℕ) : Submodule ℝ (State n) :=
  Submodule.span ℝ (Set.range (@reactionVec n))

/-- Mass-action reaction rate of reaction `r` at state `x`. -/
def reactionRate {n : ℕ} (κ : Rates n) (r : Fin n × Fin 6) (x : State n) : ℝ :=
  let i := r.1
  let sLo : Species n := .S ⟨i.1, Nat.lt_succ_of_lt i.2⟩
  let sHi : Species n := .S ⟨i.1 + 1, Nat.succ_lt_succ i.2⟩
  match r.2 with
  | 0 => κ.a i * x .E * x sLo
  | 1 => κ.b i * x (.X i)
  | 2 => κ.c i * x (.X i)
  | 3 => κ.d i * x .F * x sHi
  | 4 => κ.e i * x (.Y i)
  | 5 => κ.f i * x (.Y i)

/-- Mass-action ODE vector field $\dot x = \sum_{r} v_r(x)\, \gamma_r$. -/
def vectorField {n : ℕ} (κ : Rates n) (x : State n) : State n :=
  fun s => ∑ r : Fin n × Fin 6, reactionRate κ r x * reactionVec r s

/-- A state `x` is a steady state if `vectorField κ x = 0`. -/
def IsSteadyState {n : ℕ} (κ : Rates n) (x : State n) : Prop :=
  vectorField κ x = 0

/-- A steady state `x` is nondegenerate on its stoichiometric compatibility class if the
Fréchet derivative `J` of `vectorField κ` at `x` has trivial kernel on `stoichSubspace n`. -/
def IsNondegenerate {n : ℕ} (κ : Rates n) (x : State n) : Prop :=
  ∃ J : State n →L[ℝ] State n,
    HasFDerivAt (vectorField κ) J x ∧
    ∀ v ∈ stoichSubspace n, J v = 0 → v = 0

/-- **General-$n$ $n$-site phosphorylation theorem:** for every $n \ge 1$, there exist positive
mass-action rates and $2n - 1$ pairwise distinct nondegenerate positive steady states in a
single stoichiometric compatibility class. -/
theorem statement :
    ∀ n : ℕ, 1 ≤ n →
      ∃ (κ : Rates n) (X : Fin (2 * n - 1) → State n),
        Function.Injective X ∧
        (∀ m, IsPositive (X m)) ∧
        (∀ m, IsSteadyState κ (X m)) ∧
        (∀ m, IsNondegenerate κ (X m)) ∧
        (∀ m₁ m₂, X m₁ - X m₂ ∈ stoichSubspace n) := by
  sorry

end Bio.n_site_phosphorylation_2n_1_steady_states
