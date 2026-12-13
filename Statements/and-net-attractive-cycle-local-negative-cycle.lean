import Mathlib.Data.Fin.Basic
import Mathlib.Data.Fintype.Basic

/-! Signed conjunction networks. A true sign bit means negative. -/
namespace AndCycle

abbrev State (n : ℕ) := Fin n → Bool

/-- Positive and negated inputs to a single conjunction. -/
structure Row (n : ℕ) where
  pos : List (Fin n)
  neg : List (Fin n)

abbrev Net (n : ℕ) := Fin n → Row n

def IsAnd {n : ℕ} (g : Net n) : Prop :=
  ∀ i j, j ∈ (g i).pos → j ∉ (g i).neg

def Row.value {n : ℕ} (r : Row n) (s : State n) : Bool :=
  r.pos.all s && r.neg.all (fun j => !s j)

def update {n : ℕ} (g : Net n) (s : State n) : State n :=
  fun i => (g i).value s

def flip {n : ℕ} (s : State n) (u : Fin n) : State n :=
  fun j => if j = u then !s j else s j

/-- Flipping u changes the output at v. The change is negative exactly
when the old input and old output differ, since both bits flip. -/
def Arc {n : ℕ} (g : Net n) (s : State n) (u v : Fin n) (p : Bool) : Prop :=
  update g (flip s u) v ≠ update g s v ∧ p = (s u ^^ update g s v)

/-- Walk at one fixed state. Its sign bit is the parity of its negative edges. -/
inductive Walk {n : ℕ} (g : Net n) (s : State n) : Fin n → Fin n → Bool → Prop
  | nil (u : Fin n) : Walk g s u u false
  | step {u v w : Fin n} {p q : Bool} :
      Walk g s u v p → Arc g s v w q → Walk g s u w (p ^^ q)

/-- No negative closed walk at a fixed state, including walks with repetitions. -/
def NoLocalNegative {n : ℕ} (g : Net n) : Prop :=
  ∀ (s : State n) (i : Fin n), ¬ Walk g s i i true

/-- A cyclic list of distinct states. At each state the full update is
the next state and flips exactly one bit, so this is the unique enabled
asynchronous transition. Addition of one in Fin 24 wraps at the end. -/
def Attractive24 {n : ℕ} (g : Net n) (orbit : Fin 24 → State n) : Prop :=
  Function.Injective orbit ∧ ∀ t, ∃ u,
    update g (orbit t) = orbit (t + 1) ∧ orbit (t + 1) = flip (orbit t) u

/-- Existence of a counterexample to the proposed implication. -/
def Counterexample : Prop :=
  ∃ (g : Net 12) (orbit : Fin 24 → State 12),
    IsAnd g ∧ Attractive24 g orbit ∧ NoLocalNegative g

end AndCycle

/-- A 12-coordinate counterexample with a 24-state attractive cycle. -/
theorem Bio.and_net_attractive_cycle_local_negative_cycle.statement : AndCycle.Counterexample := by sorry
