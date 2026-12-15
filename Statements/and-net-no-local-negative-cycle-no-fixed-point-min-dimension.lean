/-! The local graph is defined by toggling exactly one input at a time.
    A Boolean variable is a proposition. A signed edge is negative precisely
    when the input and output move in opposite directions. -/
namespace Bio.AndNet

def update {V : Type} (P N : V → V → Prop) (x : V → Prop) (j : V) : Prop :=
  (∀ i, P i j → x i) ∧ (∀ i, N i j → ¬ x i)

def toggle {V : Type} (x : V → Prop) (i j : V) : Prop :=
  (j = i ∧ ¬ x j) ∨ (j ≠ i ∧ x j)

def arrow {V : Type} (f : (V → Prop) → V → Prop) (x : V → Prop)
    (i j : V) (negative : Bool) : Prop :=
  (¬ (f x j ↔ f (toggle x i) j)) ∧
  (if negative then ¬ (x i ↔ f x j) else (x i ↔ f x j))

/-- Sources are recorded once per edge, so a loop has a one-element trace.
The final index records the parity of the number of negative edges. -/
inductive Walk {V : Type} (f : (V → Prop) → V → Prop) (x : V → Prop) :
    V → V → List V → Bool → Prop where
  | nil (i : V) : Walk f x i i [] false
  | step {i j k : V} {s t : Bool} {l : List V} :
      arrow f x i j s → Walk f x j k l t → Walk f x i k (i :: l) (s != t)

/-- One choice of signs for every coordinate, with disjoint literal sets,
no fixed point and no simple negative cycle at any single state. -/
def ExampleIn (n : Nat) : Prop :=
  ∃ P N : Fin n → Fin n → Prop,
    (∀ i j, P i j → ¬ N i j) ∧
    (∀ x, ¬ ∀ j, x j ↔ update P N x j) ∧
    ∀ x i l, l.Nodup → ¬ Walk (update P N) x i i l true

def Minimum (d : Nat) : Prop := ExampleIn d ∧ ∀ n, ExampleIn n → d ≤ n

end Bio.AndNet

/-- Ruet's construction realizes the least possible dimension. -/
theorem Bio.and_net_no_local_negative_cycle_no_fixed_point_min_dimension.statement :
    Bio.AndNet.Minimum 12 := by sorry
