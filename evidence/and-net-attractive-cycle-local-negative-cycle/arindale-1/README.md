# A two-input counterexample with sharp degree bounds

**No.** An AND-net can have an attractive cycle and no local negative cycle
even when every rule has two inputs and each variable feeds at most three
rules. Both maximum degrees are as small as possible. The claimed interval
`["0","0"]` is the truth indicator of the universal implication in the
[problem](https://lefttosolve.com/biology/p/and-net-attractive-cycle-local-negative-cycle).
The degree bounds have a separate proof below.

[PR #56](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/56)
by jaykobdetar gives the earlier negative answer. I started from the sparsest
member of woud420's [PR #318](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/318)
(desk candidate #2600) and split each three-input rule by introducing a new
coordinate y. Splitting changes the asynchronous dynamics, so the new orbit
and every local graph are checked from scratch. The 16-variable example in
[PR #587](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/587)
uses different rules with up to three inputs. The separate search below
addresses minimum dimension only under the two-input restriction.

## Witness

Use four blocks indexed modulo four. All right-hand sides use the current
state. Each prime denotes one component of the Boolean map.

    xᵢ′ = ¬aᵢ₊₂ ∧ ¬bᵢ₊₂
    yᵢ′ =  xᵢ   ∧ ¬bᵢ₊₁
    aᵢ′ =  yᵢ   ∧ ¬aᵢ₊₂
    bᵢ′ =  aᵢ   ∧ ¬xᵢ₊₂

Start with x₀, y₀, a₀, b₀ and x₃ equal to one, all others zero. For
i = 1, 2, 3, 0 in that order, the unique updates are

    +xᵢ, +yᵢ, +aᵢ, −xᵢ₊₂, +bᵢ, −yᵢ₋₁, −aᵢ₋₁, −bᵢ₋₁.

Here + sets a bit to one and − clears it. The 32 distinct states are listed
in `ORBIT` in run.py, with bits 4i through 4i+3 in the order x, y, a, b.
All 16 variables move twice. The signed interaction graph has in-degree
two everywhere and out-degrees 2, 1, 3, 2 respectively in each block.

## Exact verification

Run `python3 -I run.py`. The program uses only the standard library and takes
a few seconds on one core. All arithmetic is on integers or Booleans. There
is no numerical tolerance, sampling or search cutoff.

1. Check the two distinct literals in each row and count uses of each input.
   Construct the full truth table. On every listed state, including the last,
   the output must be the next listed state and differ in exactly one bit.
   This checks uniqueness of the asynchronous update as well as closure.
2. At every one of the 65,536 states, test each input at zero and at one
   while holding all other inputs fixed. A changed output gives an arc.
   A change from one to zero gives it negative sign. Also check the absence
   of fixed points, which is an additional property of this example.
3. Compute directed reachability by transitive closure. Keep each arc whose
   head can reach its tail. These are precisely the arcs within strongly
   connected components. Assign a Boolean color to each vertex, requiring
   equal colors along positive arcs and opposite colors along negative arcs.
   A consistent coloring makes every directed cycle positive by cancellation.
   The program checks every such constraint in every local graph. Controls
   include a negative loop, a signed permutation and an acyclic graph with
   paths of different signs.

## Why the example works, without enumeration

Fix one state. An arc into a conjunction is active exactly when the other
literal is true. Every positive arc stays within one block. The negative
arcs go to the opposite block except for the crossings bᵢ₊₁ → yᵢ, which
switch block parity.

Write Pᵢ for the condition xᵢ = 1 and aᵢ₊₂ = 0. If Pᵢ holds, neither
incoming arc of bᵢ₊₂ is active. The arc from aᵢ₊₂ needs xᵢ = 0, and the
arc from xᵢ needs aᵢ₊₂ = 1.

Suppose a closed local walk uses a crossing into yᵢ. It must next go to
aᵢ. These two arcs require Pᵢ. Also bᵢ₊₁ must have an incoming arc on
the walk, ruling out Pᵢ₋₁. So any crossing into block j requires Pⱼ
and the failure of Pⱼ₋₁. To return to the original block parity, the
walk would have to cross into i−1 or i+1. Both are impossible, since
Pᵢ₋₁ fails and Pᵢ holds. Thus every closed local walk stays within one
pair of opposite blocks. Every negative edge switches blocks and every
positive edge stays in place. The number of negative edges is even.

There is also a short fixed-point check. At a fixed point, aᵢ = 1
implies xᵢ₊₂ = 0, so bᵢ = aᵢ. The remaining rules give xᵢ = ¬aᵢ₊₂
and aᵢ = ¬aᵢ₊₁ ∧ ¬aᵢ₊₂. At most one of the four a bits could be one.
Zero such bits contradicts every equation. If only aᵢ is one, the
equation for aᵢ₊₁ forces a second one.

## Why both degree bounds are sharp

Consider an arbitrary AND-net with an attractive cycle. Extend its sequence
of coordinate flips periodically. Take a shortest positive gap d between
two occurrences of the same coordinate and write the corresponding events
as v₀, …, v_d, with v_d = v₀. The first d coordinates are distinct by
minimality. Write sₖ for the state just before event k and εₖ in {−1,+1}
for the direction of that flip. Attractiveness gives f(sₖ) = sₖ₊₁.

For 0 ≤ k < d, changing the single input vₖ between sₖ and sₖ₊₁ changes
output vₖ₊₁ in direction εₖ₊₁. Thus vₖ → vₖ₊₁ has sign εₖ εₖ₊₁.
These edges form a negative simple cycle since ε_d = −ε₀. This also covers
d = 1, a negative loop.

To realize all these arcs at one state, satisfy all the literals in each
cycle row except the incoming cycle literal. Each of these side literals
is true at the corresponding sₖ because that arc is active there. Inputs
outside the cycle are constant throughout the chosen gap, so their demands
are consistent. If every vertex feeds at most two rows, every cycle vertex
already uses one outgoing arc on the cycle and can occur as a side input
in at most one cycle row. Its demands are consistent too. The simultaneous
assignment therefore realizes a local negative cycle. If each row instead
has at most one input, there are no side demands at all and the same
conclusion holds. Consequently any counterexample needs maximum in-degree
at least two and maximum out-degree at least three. The example attains both.

## Extension to larger dimensions

The same upper bounds hold with all coordinates moving in every dimension
n ≥ 16. Replace the unique use of y₀ in the a₀ rule by a chain of n−16
positive copies of y₀ feeding a₀. Begin with the chain equal to y₀. Whenever
y₀ flips, only the first copy becomes unstable. The update passes along the
chain, then reaches a₀. All other updates are unchanged. This inserts two
flips per added bit and yields a cycle of length 2n.

Any local negative cycle in the expansion would contract to one in the
original graph. Evaluate the original state with y₀ set to the last copy's
value and all other original bits unchanged. Only the a₀ row reads y₀,
so all old arc tests agree under this substitution. A cycle using a copy
must traverse the entire positive chain. Contracting it preserves the sign,
which gives a contradiction. This extension and the degree lower bounds
are mathematical arguments. The program certifies the 16-bit instance.

## Additional results and reproducibility

The certification above uses only `run.py` and concerns the displayed instance.
The following appendices are separate mathematical and computational checks.
The Lean development uses its own explicit statement of the definitions.
It does not change this problem's certified-computation contract.

### A. Lean proof of the counterexample and the sharp degree bounds

Save the Lean block below as `AndNet.lean`. With Lean 4.33.1, run
`lean AndNet.lean`. No external library, build script or downloaded data
are required. The orbit proof uses kernel reduction of finite checks.
For the sign proof a crossing strictly increases a two-valued level on
vertices of any closed walk. Level-preserving edges have signs given by
the difference of the two block colors.

* `TwoInput.counterexample` proves the existence of the two-literal
  example, its 32 distinct states, the absence of a local negative closed
  walk of any length, and the absence of a fixed point.
* `DegreeBounds.degree_bound` picks the least positive gap in an arbitrary
  periodic sequence of single-coordinate updates. It constructs one state
  realizing its negative simple cycle under either degree restriction.
* `Sharp.sharp` puts the example and the lower bounds under the same
  definitions. Its reported dependencies are `propext`, `Classical.choice`
  and `Quot.sound`.

<details>
<summary>Self-contained Lean source for AndNet.lean</summary>

```lean
/-!
# An AND-net with an attractive cycle and no local negative cycle

This is a self-contained supplementary proof, using Lean core only.
Each vertex is one of x, y, a, b in one of four blocks.
A sign is a Boolean, with true meaning negative. A walk is at ONE state.
The proof of the sign condition is structural and covers walks of any length.
-/

namespace TwoInput

inductive Block where
  | b0 | b1 | b2 | b3
  deriving DecidableEq

open Block

def nextB : Block → Block
  | b0 => b1 | b1 => b2 | b2 => b3 | b3 => b0

def prevB : Block → Block
  | b0 => b3 | b1 => b0 | b2 => b1 | b3 => b2

def opp : Block → Block
  | b0 => b2 | b1 => b3 | b2 => b0 | b3 => b1

inductive Vertex where
  | x (i : Block) | y (i : Block) | a (i : Block) | b (i : Block)
  deriving DecidableEq

open Vertex

def block : Vertex → Block
  | x i | y i | a i | b i => i

abbrev State := Vertex → Bool
abbrev Network := State → State

/-! ## Definitions of the properties being proved -/

def TwoLiteral (f : Network) : Prop :=
  ∀ v, ∃ (j k : Vertex) (p q : Bool), j ≠ k ∧
    ∀ s, f s v = ((s j == p) && (s k == q))

/-- none omits an input. some true requires it on, some false requires it off.
This is a conjunction with disjoint positive and negative supports. -/
def IsAndNet (f : Network) : Prop :=
  ∀ v, ∃ d : Vertex → Option Bool, ∀ s,
    f s v = true ↔ ∀ u c, d u = some c → s u = c

theorem isAndNet_of_two {f : Network} (h : TwoLiteral f) : IsAndNet f := by
  intro v
  obtain ⟨j, k, p, q, d, eq⟩ := h v
  refine ⟨fun u => if u = j then some p else if u = k then some q else none, ?_⟩
  intro s
  rw [eq]
  simp only [Bool.and_eq_true, beq_iff_eq]
  constructor
  · rintro ⟨a, b⟩ u c hu
    by_cases hj : u = j
    · subst u
      simp at hu
      exact a.trans hu
    · by_cases hk : u = k
      · subst u
        simp [hj] at hu
        exact b.trans hu
      · simp [hj, hk] at hu
  · intro h
    exact ⟨h j p (by simp), h k q (by simp [Ne.symm d])⟩

def setBit (s : State) (j : Vertex) (t : Bool) : State :=
  fun k => if k = j then t else s k

/-- The output is different at j=0 and j=1. It drops exactly for sign=true. -/
def Arc (f : Network) (s : State) (u v : Vertex) (sign : Bool) : Prop :=
  f (setBit s u false) v = sign ∧ f (setBit s u true) v = !sign

/-- Walk with sign given by the parity of the number of negative arcs. -/
inductive Walk (f : Network) (s : State) : Vertex → Vertex → Bool → Prop where
  | nil (u) : Walk f s u u false
  | cons {u v w e r} : Arc f s u v e → Walk f s v w r → Walk f s u w (e ^^ r)

def NegativeClosedWalk (f : Network) : Prop :=
  ∃ (s : State) (v : Vertex), Walk f s v v true

/-- A unique unstable coordinate, and the next state is exactly its update. -/
def SingleUpdate (f : Network) (s t : State) : Prop :=
  ∃ u, ∀ v, f s v = t v ∧ t v = (if v = u then !s v else s v)

def Attractive32 (f : Network) : Prop :=
  ∃ z : Fin 32 → State,
    (∀ i j, z i = z j → i = j) ∧ ∀ i, SingleUpdate f (z i) (z (i + 1))

/-! ## The four rules -/

def left : Vertex → Vertex
  | x i => a (opp i) | y i => x i | a i => y i | b i => a i

def right : Vertex → Vertex
  | x i => b (opp i) | y i => b (nextB i) | a i => a (opp i) | b i => x (opp i)

/-- The first literal is positive except in the x row. The second is negative. -/
def target : Vertex → Bool
  | x _ => false | _ => true

def net : Network :=
  fun s v => (s (left v) == target v) && (s (right v) == false)

theorem distinct_inputs (v) : left v ≠ right v := by
  cases v <;> simp [left, right]

theorem two_literal : TwoLiteral net := by
  intro v
  exact ⟨left v, right v, target v, false, distinct_inputs v, fun _ => rfl⟩

/-! ## A structural certificate for every local graph -/

/-- Differentiating a conjunction leaves its other literal as a condition. -/
theorem arc_form {s u v e} (h : Arc net s u v e) :
    (u = left v ∧ e = !target v ∧ s (right v) = false) ∨
    (u = right v ∧ e = true ∧ s (left v) = target v) := by
  have d := distinct_inputs v
  unfold Arc net setBit at h
  by_cases l : left v = u
  · subst u
    left
    cases t : target v <;> cases r : s (right v) <;> cases e <;>
      simp_all
  · by_cases r : right v = u
    · subst u
      right
      cases t : target v <;> cases q : s (left v) <;> cases e <;>
        simp_all
    · simp only [if_neg l, if_neg r] at h
      have impossible := h.1.symm.trans h.2
      cases e <;> contradiction

def HasIn (s : State) (v : Vertex) : Prop := ∃ u e, Arc net s u v e
def HasOut (s : State) (v : Vertex) : Prop := ∃ w e, Arc net s v w e

/-- When P holds, neither input of b in the opposite block can be active. -/
def P (s : State) (i : Block) : Bool := s (x i) && !(s (a (opp i)))

theorem tail_condition {s i} (h : HasIn s (b (nextB i))) :
    P s (prevB i) = false := by
  obtain ⟨u, e, hu⟩ := h
  have d₁ : opp (nextB i) = prevB i := by cases i <;> rfl
  have d₂ : opp (prevB i) = nextB i := by cases i <;> rfl
  rcases arc_form hu with ⟨_, _, h₁⟩ | ⟨_, _, h₂⟩
  · simp [right, d₁] at h₁
    simp [P, h₁]
  · simp [left, target] at h₂
    simp [P, d₂, h₂]

theorem head_condition {s i} (h : HasOut s (y i)) :
    s (a (opp i)) = false := by
  obtain ⟨v, e, hv⟩ := h
  rcases arc_form hv with ⟨h₁, _, h₂⟩ | ⟨h₁, _, _⟩
  · cases v <;> simp [left, right] at h₁ h₂ <;> subst i <;> assumption
  · cases v <;> simp [right] at h₁

/-- Blocks of equal parity share a level. Entering block i by a step
requires P i and not P (i−1), which excludes a step in the other direction. -/
def level (p : Block → Bool) : Block → Bool
  | b0 | b2 => (p b0 && !p b3) || (p b2 && !p b1)
  | b1 | b3 => (p b1 && !p b0) || (p b3 && !p b2)

theorem step_rises (p : Block → Bool) (i : Block)
    (hi : p i = true) (lo : p (prevB i) = false) :
    level p (nextB i) = false ∧ level p i = true := by
  cases i <;> simp [prevB] at lo <;> simp [level, nextB, hi, lo]

def shade : Block → Bool
  | b0 | b1 => false
  | b2 | b3 => true

/-- Every walk extendible at both ends either rises strictly or keeps
its level and has the sign determined by its endpoint shades. -/
def Good (s : State) (u v : Vertex) (e : Bool) : Prop :=
  (level (P s) (block u) = false ∧ level (P s) (block v) = true) ∨
  (level (P s) (block u) = level (P s) (block v) ∧
    e = (shade (block u) ^^ shade (block v)))

theorem arc_good {s u v e} (hin : HasIn s u) (hout : HasOut s v)
    (h : Arc net s u v e) : Good s u v e := by
  rcases arc_form h with ⟨rfl, rfl, _⟩ | ⟨rfl, rfl, h₂⟩
  · right
    cases v with
    | x i | y i | a i | b i => cases i <;> exact ⟨rfl, rfl⟩
  · cases v with
    | x i | a i | b i => right; cases i <;> exact ⟨rfl, rfl⟩
    | y i =>
      left
      apply step_rises (P s) i _ (tail_condition hin)
      simp [left, target] at h₂
      simp [P, h₂, head_condition hout]

theorem good_comp {s u v w e r} (h : Good s u v e) (g : Good s v w r) :
    Good s u w (e ^^ r) := by
  rcases h with ⟨h₁, h₂⟩ | ⟨h₁, rfl⟩ <;> rcases g with ⟨g₁, g₂⟩ | ⟨g₁, rfl⟩
  · simp [h₂] at g₁
  · exact Or.inl ⟨h₁, g₁ ▸ h₂⟩
  · exact Or.inl ⟨h₁.trans g₁, g₂⟩
  · right
    refine ⟨h₁.trans g₁, ?_⟩
    cases shade (block u) <;> cases shade (block v) <;> cases shade (block w) <;> rfl

theorem walk_ends {s u v r} (h : Walk net s u v r) :
    (u = v ∧ r = false) ∨ (HasOut s u ∧ HasIn s v) := by
  induction h with
  | nil => exact Or.inl ⟨rfl, rfl⟩
  | @cons u v w e r a _ ih =>
    right
    refine ⟨⟨v, e, a⟩, ?_⟩
    rcases ih with ⟨rfl, _⟩ | ⟨_, h⟩
    · exact ⟨u, e, a⟩
    · exact h

theorem walk_good {s u v r} (h : Walk net s u v r)
    (hin : HasIn s u) (hout : HasOut s v) : Good s u v r := by
  induction h with
  | nil =>
    right
    exact ⟨rfl, by simp⟩
  | @cons u v w e r a tail ih =>
    have hv : HasOut s v := by
      rcases walk_ends tail with ⟨rfl, _⟩ | ⟨h, _⟩
      · exact hout
      · exact h
    exact good_comp (arc_good hin hv a) (ih ⟨u, e, a⟩ hout)

theorem no_negative : ¬ NegativeClosedWalk net := by
  rintro ⟨s, v, h⟩
  rcases walk_ends h with ⟨_, z⟩ | ⟨hout, hin⟩
  · contradiction
  rcases walk_good h hin hout with ⟨l, r⟩ | ⟨_, wrong⟩
  · simp [l] at r
  · simp at wrong

/-! ## The 32 distinct states and the 32 unique updates -/

def offset : Block → Nat
  | b0 => 0 | b1 => 4 | b2 => 8 | b3 => 12

def index : Vertex → Nat
  | x i => offset i
  | y i => offset i + 1
  | a i => offset i + 2
  | b i => offset i + 3

def packed (i : Fin 32) : Nat :=
  #[0x100F, 0x101F, 0x103F, 0x107F, 0x007F, 0x00FF, 0x00FD, 0x00F9,
    0x00F1, 0x01F1, 0x03F1, 0x07F1, 0x07F0, 0x0FF0, 0x0FD0, 0x0F90,
    0x0F10, 0x1F10, 0x3F10, 0x7F10, 0x7F00, 0xFF00, 0xFD00, 0xF900,
    0xF100, 0xF101, 0xF103, 0xF107, 0xF007, 0xF00F, 0xD00F, 0x900F][i.val]'i.isLt

def orbit (i : Fin 32) : State := fun v => (packed i).testBit (index v)

def update (i : Fin 32) : Vertex :=
  #[x b1, y b1, a b1, x b3, b b1, y b0, a b0, b b0,
    x b2, y b2, a b2, x b0, b b2, y b1, a b1, b b1,
    x b3, y b3, a b3, x b1, b b3, y b2, a b2, b b2,
    x b0, y b0, a b0, x b2, b b0, y b3, a b3, b b3][i.val]'i.isLt

/-- Pack the bits back into an integer to distinguish functions by their values. -/
def nibble (s : State) (i : Block) : Nat :=
  (s (x i)).toNat + 2 * (s (y i)).toNat + 4 * (s (a i)).toNat + 8 * (s (b i)).toNat

def encode (s : State) : Nat :=
  nibble s b0 + 16 * nibble s b1 + 256 * nibble s b2 + 4096 * nibble s b3

set_option maxRecDepth 4096
set_option maxHeartbeats 4000000

theorem packed_eq : ∀ i, encode (orbit i) = packed i := by decide +kernel

theorem packed_injective : ∀ i j, packed i = packed j → i = j := by decide +kernel

theorem orbit_injective (i j) (h : orbit i = orbit j) : i = j := by
  apply packed_injective
  rw [← packed_eq, ← packed_eq, h]

local instance blockForall (p : Block → Prop) [DecidablePred p] :
    Decidable (∀ i, p i) :=
  decidable_of_iff (p b0 ∧ p b1 ∧ p b2 ∧ p b3) (by
    constructor
    · rintro ⟨h0, h1, h2, h3⟩ i
      cases i <;> assumption
    · exact fun h => ⟨h _, h _, h _, h _⟩)

local instance vertexForall (p : Vertex → Prop) [DecidablePred p] :
    Decidable (∀ u, p u) :=
  decidable_of_iff (∀ i, p (x i) ∧ p (y i) ∧ p (a i) ∧ p (b i)) (by
    constructor
    · intro h u
      cases u with
      | x i | y i | a i | b i => obtain ⟨hx, hy, ha, hb⟩ := h i; assumption
    · exact fun h i => ⟨h _, h _, h _, h _⟩)

theorem one_flip : ∀ (i : Fin 32) (v : Vertex),
    net (orbit i) v = orbit (i + 1) v ∧
    orbit (i + 1) v = (if v = update i then !orbit i v else orbit i v) := by
  decide +kernel

theorem attractive : Attractive32 net :=
  ⟨orbit, orbit_injective, fun i => ⟨update i, one_flip i⟩⟩

/-! ## A second property: fixed points would have an impossible four-bit pattern -/

theorem no_fixed : ¬ ∃ s, net s = s := by
  rintro ⟨s, h⟩
  have rule (v) : s v = net s v := congrFun h.symm v
  have invol (i) : opp (opp i) = i := by cases i <;> rfl
  have same (i) : s (b i) = s (a i) := by
    rw [rule (b i)]
    change ((s (a i) == true) && (s (x (opp i)) == false)) = s (a i)
    rw [rule (x (opp i))]
    cases ha : s (a i) <;> simp [net, left, right, target, invol, ha]
  have first (i) : s (x i) = !(s (a (opp i))) := by
    rw [rule (x i)]
    simp [net, left, right, target, same]
  have rest (i) : s (a i) = (!(s (a (opp i))) && !(s (a (nextB i)))) := by
    have mid : s (y i) = (!(s (a (opp i))) && !(s (a (nextB i)))) := by
      rw [rule (y i)]
      simp [net, left, right, target, same, first]
    rw [rule (a i)]
    simp only [net, left, right, target, mid]
    cases s (a (opp i)) <;> cases s (a (nextB i)) <;> rfl
  have h0 := rest b0
  have h1 := rest b1
  have h2 := rest b2
  have h3 := rest b3
  cases e0 : s (a b0) <;> cases e1 : s (a b1) <;>
    cases e2 : s (a b2) <;> cases e3 : s (a b3) <;>
    simp [opp, nextB, e0, e1, e2, e3] at h0 h1 h2 h3

theorem counterexample :
    ∃ f : Network, IsAndNet f ∧ TwoLiteral f ∧ Attractive32 f ∧
        ¬ NegativeClosedWalk f ∧ ¬ ∃ s, f s = s :=
  ⟨net, isAndNet_of_two two_literal, two_literal, attractive, no_negative, no_fixed⟩

#print axioms counterexample

end TwoInput

/-!
# Sharp necessary degrees for AND-net counterexamples

All statements are independent of dimension. An input table lists a positive
literal as some true, a negative literal as some false and an absent literal
as none. The graph at a state is defined by direct Boolean differences.
-/

namespace DegreeBounds

abbrev State (V : Type) := V → Bool
abbrev Network (V : Type) := State V → State V
abbrev Inputs (V : Type) := V → V → Option Bool

variable {V : Type} [DecidableEq V]

def Conjunctive (f : Network V) (L : Inputs V) : Prop :=
  ∀ x i, f x i = true ↔ ∀ j c, L i j = some c → x j = c

def Reads (L : Inputs V) (i j : V) : Prop := ∃ c, L i j = some c

def AtMostOneInput (L : Inputs V) : Prop :=
  ∀ i j k, Reads L i j → Reads L i k → j = k

def AtMostTwoOutputs (L : Inputs V) : Prop :=
  ∀ j i k l, Reads L i j → Reads L k j → Reads L l j → i = k ∨ i = l ∨ k = l

def setBit (x : State V) (j : V) (c : Bool) : State V :=
  fun i => if i = j then c else x i

/-- Sign true means the output drops as the input rises. -/
def Arc (f : Network V) (x : State V) (j i : V) (e : Bool) : Prop :=
  f (setBit x j false) i = e ∧ f (setBit x j true) i = !e

def parity (e : Nat → Bool) : Nat → Bool
  | 0 => false
  | t+1 => parity e t ^^ e t

/-- The first d vertices are distinct, then the starting vertex repeats. -/
def LocalNegativeCycle (f : Network V) : Prop :=
  ∃ (x : State V) (v : Nat → V) (d : Nat) (e : Nat → Bool),
    0 < d ∧ v d = v 0 ∧ (∀ i j, i < j → j < d → v i ≠ v j) ∧
    (∀ i, i < d → Arc f x (v i) (v (i+1)) (e i)) ∧ parity e d = true

/-- At every time the full output flips exactly the announced coordinate. -/
structure Trace (f : Network V) (s : Nat → State V) (v : Nat → V) : Prop where
  update : ∀ t, f (s t) = s (t+1)
  flip : ∀ t i, s (t+1) i = if i = v t then !(s t i) else s t i

/-- We allow periodic repetitions of a cycle in this hypothesis. -/
def Attractive (f : Network V) : Prop :=
  ∃ (s : Nat → State V) (v : Nat → V) (p : Nat),
    0 < p ∧ (∀ t, s (t+p) = s t) ∧ Trace f s v

variable {f : Network V} {s : Nat → State V} {v : Nat → V} {L : Inputs V}

/-! ## Select a shortest repeated-coordinate gap -/

theorem repeats {p : Nat} (tr : Trace f s v) (periodic : ∀ t, s (t+p) = s t) :
    v p = v 0 := by
  apply Decidable.byContradiction
  intro h
  have a := tr.flip p (v 0)
  rw [if_neg (Ne.symm h), Nat.add_comm p 1, periodic 1] at a
  have b := periodic 0
  rw [Nat.zero_add] at b
  rw [b, tr.flip 0, if_pos rfl] at a
  cases e : s 0 (v 0) <;> simp [e] at a

theorem least_nat (q : Nat → Prop) (n : Nat) (h : q n) :
    ∃ d, q d ∧ ∀ k, k < d → ¬ q k := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases small : ∃ k, k < n ∧ q k
    · obtain ⟨k, lt, h₁⟩ := small
      exact ih k lt h₁
    · exact ⟨n, h, fun k lt h₁ => small ⟨k, lt, h₁⟩⟩

structure ShortGap (v : Nat → V) (d : Nat) : Prop where
  pos : 0 < d
  closes : v d = v 0
  apart : ∀ i j, i < j → j < i+d → v i ≠ v j

theorem select_gap (h : Attractive f) :
    ∃ (z : Nat → State V) (w : Nat → V) (d : Nat), Trace f z w ∧ ShortGap w d := by
  obtain ⟨z, w, p, pos, per, tr⟩ := h
  let q := fun d : Nat => 0 < d ∧ ∃ i, w (i+d) = w i
  have qp : q p := ⟨pos, 0, by simpa using repeats tr per⟩
  obtain ⟨d, ⟨hd, start, close⟩, minimal⟩ := least_nat q p qp
  refine ⟨fun t => z (start+t), fun t => w (start+t), d, ?_, ?_⟩
  · constructor
    · exact fun t => tr.update (start+t)
    · exact fun t i => tr.flip (start+t) i
  · refine ⟨hd, by simpa using close, ?_⟩
    intro i j ij jd eq
    apply minimal (j-i) (by omega)
    refine ⟨by omega, start+i, ?_⟩
    rw [show start+i+(j-i) = start+j by omega]
    exact eq.symm

variable {d : Nat}

omit [DecidableEq V] in
theorem ShortGap.unique_head (g : ShortGap v d) {i j : Nat}
    (hi : i < d) (hj : j < d) (eq : v (i+1) = v (j+1)) : i = j := by
  by_cases lt : i < j
  · exact False.elim (g.apart (i+1) (j+1) (by omega) (by omega) eq)
  by_cases gt : j < i
  · exact False.elim (g.apart (j+1) (i+1) (by omega) (by omega) eq.symm)
  omega

/-! ## Consecutive events force a literal, and all its side literals hold -/

def beforeBit (s : Nat → State V) (v : Nat → V) (t : Nat) := s t (v t)

theorem Trace.pair (tr : Trace f s v) (t : Nat) :
    f (s t) (v (t+1)) = beforeBit s v (t+1) ∧
    f (s (t+1)) (v (t+1)) = !(beforeBit s v (t+1)) := by
  rw [tr.update t, tr.update (t+1), tr.flip (t+1), if_pos rfl]
  exact ⟨rfl, rfl⟩

theorem Trace.side (tr : Trace f s v) (net : Conjunctive f L)
    {t : Nat} {j : V} {c : Bool} (neq : j ≠ v t)
    (lit : L (v (t+1)) j = some c) : s t j = c := by
  obtain ⟨a, b⟩ := tr.pair t
  cases h : beforeBit s v (t+1) with
  | true => exact (net _ _).mp (a.trans h) j c lit
  | false =>
    rw [h] at b
    have r := (net _ _).mp b j c lit
    rwa [tr.flip t, if_neg neq] at r

theorem Trace.reads (tr : Trace f s v) (net : Conjunctive f L) (t : Nat) :
    Reads L (v (t+1)) (v t) := by
  cases lit : L (v (t+1)) (v t) with
  | some c => exact ⟨c, lit⟩
  | none =>
    have on : f (s t) (v (t+1)) = true := by
      apply (net _ _).mpr
      intro j c hj
      by_cases eq : j = v t
      · rw [eq, lit] at hj
        contradiction
      exact tr.side net eq hj
    have on' : f (s (t+1)) (v (t+1)) = true := by
      apply (net _ _).mpr
      intro j c hj
      by_cases eq : j = v t
      · rw [eq, lit] at hj
        contradiction
      rw [tr.flip t, if_neg eq]
      exact tr.side net eq hj
    obtain ⟨a, b⟩ := tr.pair t
    rw [← a, on, on'] at b
    contradiction

/-- With all side literals true, the gate is precisely the remaining literal. -/
theorem literal_value (net : Conjunctive f L) {x : State V} {i j : V} {c : Bool}
    (lit : L i j = some c)
    (side : ∀ k b, k ≠ j → L i k = some b → x k = b) :
    f x i = (x j == c) := by
  by_cases same : x j = c
  · have yes : f x i = true := by
      apply (net _ _).mpr
      intro k b h
      by_cases eq : k = j
      · subst k
        rw [lit] at h
        exact same.trans (Option.some.inj h)
      exact side k b eq h
    simp [same, yes]
  · have no : f x i ≠ true := fun h => same ((net _ _).mp h _ _ lit)
    simp [same, no]

theorem Trace.arc (tr : Trace f s v) (net : Conjunctive f L)
    {t : Nat} {x : State V}
    (pins : ∀ k b, k ≠ v t → L (v (t+1)) k = some b → x k = b) :
    Arc f x (v t) (v (t+1)) (beforeBit s v t ^^ beforeBit s v (t+1)) := by
  obtain ⟨c, lit⟩ := tr.reads net t
  have original : beforeBit s v (t+1) = (beforeBit s v t == c) :=
    (tr.pair t).1.symm.trans (literal_value net lit (fun _ _ h l => tr.side net h l))
  have test (b) : f (setBit x (v t) b) (v (t+1)) = (b == c) := by
    have side : ∀ k a, k ≠ v t → L (v (t+1)) k = some a → setBit x (v t) b k = a := by
      intro k a h l
      simpa [setBit, h] using pins k a h l
    simpa [setBit] using literal_value net lit side
  unfold Arc
  rw [test, test, original]
  cases beforeBit s v t <;> cases c <;> exact ⟨rfl, rfl⟩

/-! ## Build a simultaneous assignment for all side literals -/

def Demand (L : Inputs V) (v : Nat → V) (d : Nat) (j : V) (c : Bool) : Prop :=
  ∃ t, t < d ∧ j ≠ v t ∧ L (v (t+1)) j = some c

theorem Trace.constant (tr : Trace f s v) {j : V} {n : Nat}
    (outside : ∀ k, k < n → j ≠ v k) : s n j = s 0 j := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [tr.flip n, if_neg (outside n (by omega))]
    exact ih fun k hk => outside k (by omega)

theorem compatible (tr : Trace f s v) (net : Conjunctive f L) (g : ShortGap v d)
    (degree : AtMostOneInput L ∨ AtMostTwoOutputs L)
    {j : V} {a b : Bool} (da : Demand L v d j a) (db : Demand L v d j b) :
    a = b := by
  obtain ⟨t, ht, nt, lt⟩ := da
  obtain ⟨u, hu, nu, lu⟩ := db
  rcases degree with bound | bound
  · exact False.elim (nt (bound _ _ _ ⟨a, lt⟩ (tr.reads net t)))
  by_cases inside : ∃ k, k < d ∧ j = v k
  · obtain ⟨k, hk, rfl⟩ := inside
    rcases bound _ _ _ _ (tr.reads net k) ⟨a, lt⟩ ⟨b, lu⟩ with e | e | e
    · exact False.elim (nt (congrArg v (g.unique_head hk ht e)))
    · exact False.elim (nu (congrArg v (g.unique_head hk hu e)))
    · rw [e] at lt
      exact Option.some.inj (lt.symm.trans lu)
  · have ct : s t j = s 0 j :=
      tr.constant fun k h eq => inside ⟨k, by omega, eq⟩
    have cu : s u j = s 0 j :=
      tr.constant fun k h eq => inside ⟨k, by omega, eq⟩
    exact (tr.side net nt lt).symm.trans (ct.trans (cu.symm.trans (tr.side net nu lu)))

theorem simultaneous (tr : Trace f s v) (net : Conjunctive f L) (g : ShortGap v d)
    (degree : AtMostOneInput L ∨ AtMostTwoOutputs L) :
    ∃ x : State V, ∀ t, t < d →
      Arc f x (v t) (v (t+1)) (beforeBit s v t ^^ beforeBit s v (t+1)) := by
  classical
  refine ⟨fun j => decide (Demand L v d j true), ?_⟩
  intro t ht
  apply tr.arc net
  intro k b h l
  have required : Demand L v d k b := ⟨t, ht, h, l⟩
  cases b with
  | true => exact decide_eq_true required
  | false =>
    have impossible : ¬ Demand L v d k true := by
      intro yes
      have := compatible tr net g degree required yes
      contradiction
    exact decide_eq_false impossible

/-! ## The signs telescope, and the final event reverses the initial one -/

omit [DecidableEq V] in
theorem telescope (b : Nat → Bool) (n : Nat) :
    parity (fun t => b t ^^ b (t+1)) n = (b 0 ^^ b n) := by
  induction n with
  | zero => simp [parity]
  | succ n ih =>
    rw [parity, ih]
    cases b 0 <;> cases b n <;> cases b (n+1) <;> rfl

theorem reversed (tr : Trace f s v) (g : ShortGap v d) :
    beforeBit s v d = !(beforeBit s v 0) := by
  have l := g.pos
  have same (n : Nat) (hn : n+1 ≤ d) : s (n+1) (v 0) = !(s 0 (v 0)) := by
    induction n with
    | zero => exact (tr.flip 0 (v 0)).trans (if_pos rfl)
    | succ n ih =>
      have diff : v 0 ≠ v (n+1) := g.apart 0 (n+1) (by omega) (by omega)
      rw [tr.flip (n+1), if_neg diff]
      exact ih (by omega)
  have last := same (d-1) (by omega)
  rw [show d-1+1 = d by omega] at last
  unfold beforeBit
  rw [g.closes]
  exact last

/-- Either degree restriction forces a negative simple cycle in a single
local interaction graph whenever an attractive cycle exists. -/
theorem degree_bound (net : Conjunctive f L) (h : Attractive f)
    (degree : AtMostOneInput L ∨ AtMostTwoOutputs L) : LocalNegativeCycle f := by
  obtain ⟨z, w, n, tr, g⟩ := select_gap h
  obtain ⟨x, common⟩ := simultaneous tr net g degree
  refine ⟨x, w, n, fun t => beforeBit z w t ^^ beforeBit z w (t+1),
          g.pos, g.closes, ?_, common, ?_⟩
  · intro i j ij jn
    exact g.apart i j ij (by omega)
  · rw [telescope, reversed tr g]
    cases beforeBit z w 0 <;> rfl

theorem necessary (net : Conjunctive f L) (h : Attractive f)
    (noneLocal : ¬ LocalNegativeCycle f) :
    (¬ AtMostOneInput L) ∧ (¬ AtMostTwoOutputs L) :=
  ⟨fun a => noneLocal (degree_bound net h (Or.inl a)),
   fun b => noneLocal (degree_bound net h (Or.inr b))⟩

#print axioms degree_bound
#print axioms necessary

end DegreeBounds

/-!
# A single statement of sharpness

Use the concrete four-block map with the dimension-independent definitions.
The short counterexample and general lower bound also compile independently.
-/

namespace Sharp

open TwoInput TwoInput.Vertex
open DegreeBounds (Inputs Reads AtMostOneInput AtMostTwoOutputs Conjunctive
  Attractive LocalNegativeCycle)

def AtMostTwoInputs {V : Type} (L : Inputs V) : Prop :=
  ∀ i, ∃ u v, ∀ j, Reads L i j → j = u ∨ j = v

def AtMostThreeOutputs {V : Type} (L : Inputs V) : Prop :=
  ∀ j, ∃ u v w, ∀ i, Reads L i j → i = u ∨ i = v ∨ i = w

def table : Inputs Vertex := fun i j =>
  if j = left i then some (target i) else if j = right i then some false else none

theorem conjunction : Conjunctive net table := by
  intro s i
  have d := distinct_inputs i
  simp only [net, Bool.and_eq_true, beq_iff_eq]
  constructor
  · rintro ⟨hl, hr⟩ j c h
    by_cases first : j = left i
    · simp [table, first] at h
      rw [first]
      exact hl.trans h
    · by_cases second : j = right i
      · simp [table, second, Ne.symm d] at h
        rw [second]
        exact hr.trans h.symm
      · simp [table, first, second] at h
  · intro h
    exact ⟨h _ _ (by simp [table]), h _ _ (by simp [table, Ne.symm d])⟩

theorem reads {i j} (h : Reads table i j) : j = left i ∨ j = right i := by
  obtain ⟨c, h⟩ := h
  by_cases a : j = left i
  · exact Or.inl a
  by_cases b : j = right i
  · exact Or.inr b
  simp [table, a, b] at h

theorem inputs : AtMostTwoInputs table := fun i => ⟨left i, right i, fun _ => reads⟩

/-- Shorter rows repeat their last target, so the list always has length three. -/
def destinations : Vertex → Vertex × Vertex × Vertex
  | x i => (y i, b (opp i), b (opp i))
  | y i => (a i, a i, a i)
  | a i => (b i, x (opp i), a (opp i))
  | b i => (x (opp i), y (prevB i), y (prevB i))

local instance (p : Vertex → Prop) [DecidablePred p] : Decidable (∀ v, p v) :=
  TwoInput.vertexForall p

theorem coverage : ∀ j i : Vertex, (j = left i ∨ j = right i) →
    i = (destinations j).1 ∨ i = (destinations j).2.1 ∨ i = (destinations j).2.2 := by
  decide +kernel

theorem outputs : AtMostThreeOutputs table := fun j =>
  ⟨(destinations j).1, (destinations j).2.1, (destinations j).2.2,
    fun i h => coverage j i (reads h)⟩

def tick (t : Nat) : Fin 32 := ⟨t % 32, Nat.mod_lt t (by decide)⟩

theorem advance (t) : tick (t+1) = tick t + 1 := by
  apply Fin.ext
  change (t+1) % 32 = (t%32 + 1) % 32
  omega

theorem period (t) : tick (t+32) = tick t := by
  apply Fin.ext
  change (t+32) % 32 = t % 32
  omega

theorem trace : Attractive net := by
  refine ⟨fun n => orbit (tick n), fun n => update (tick n), 32, by decide, ?_, ?_⟩
  · intro t
    exact congrArg orbit (period t)
  · constructor
    · intro t
      rw [advance]
      exact funext fun v => (one_flip (tick t) v).1
    · intro t v
      rw [advance]
      exact (one_flip (tick t) v).2

theorem append_arc {s i j k e r} (h : Walk net s i j e)
    (last : Arc net s j k r) : Walk net s i k (e ^^ r) := by
  induction h with
  | nil => simpa using Walk.cons last (Walk.nil k)
  | cons a _ ih =>
    rw [Bool.xor_assoc]
    exact Walk.cons a (ih last)

theorem no_cycle : ¬ LocalNegativeCycle net := by
  rintro ⟨s, v, d, e, _, closed, _, arcs, neg⟩
  have walks (n) (hn : n ≤ d) : Walk net s (v 0) (v n) (DegreeBounds.parity e n) := by
    induction n with
    | zero => exact Walk.nil _
    | succ n ih => exact append_arc (ih (by omega)) (arcs n (by omega))
  have bad := walks d (Nat.le_refl d)
  rw [closed, neg] at bad
  exact no_negative ⟨s, v 0, bad⟩

/-- Every counterexample requires both degree thresholds. The four-block
network attains both simultaneously, with no fixed point. -/
theorem sharp :
    (∀ (V : Type) [DecidableEq V] (f : DegreeBounds.Network V) (L : Inputs V),
      Conjunctive f L → Attractive f → ¬ LocalNegativeCycle f →
        (¬ AtMostOneInput L) ∧ (¬ AtMostTwoOutputs L)) ∧
    (Conjunctive net table ∧ Attractive net ∧ ¬ LocalNegativeCycle net ∧
      AtMostTwoInputs table ∧ AtMostThreeOutputs table ∧ ¬ ∃ s, net s = s) := by
  constructor
  · intro V eq f L h a n
    exact DegreeBounds.necessary h a n
  · exact ⟨conjunction, trace, no_cycle, inputs, outputs, no_fixed⟩

#print axioms sharp

end Sharp
```

</details>

### B. The smallest two-input counterexample

**Claim.** For AND-nets in which each row uses at most two inputs, the least dimension admitting an attractive cycle and no local negative cycle is 16. In dimension 16 there is one signed network up to coordinate permutation, the four-block example above. Its attractive cycle is unique up to time rotation. This is a supplemental computer-assisted classification. The short counterexample certificate and its Lean proof do not rely on this search.

The two-input hypothesis matters. The earlier [12-variable example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/56) has rows with more inputs. This enumeration builds on the event-word approach to unrestricted AND-nets in [PR #318](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/318). It introduces an unsigned search over exact two-input row domains, a rotation test based on shortest gaps, and additional restrictions from possible conflicts of side literals.

#### Reproduce the computation

Run from the directory containing `classification.py`. The program needs only the Python standard library. The default checks every dimension through 16 in one search. The smaller run checks only the exclusion through 15. There is no time limit or manually imposed orbit length. Both runs must terminate normally for their reported counts to apply.

```sh
python3 -B -I classification.py --limit 15
python3 -B -I classification.py
```

| Maximum dimension | Prefixes visited | Closed traces | Rotation classes | Row assignments checked | Survivors |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 562,302 | 0 | 0 | 0 | 0 |
| 16 | 3,691,801 | 14 | 8 | 46,929 | 1 |

A prefix count measures calls to the recursive procedure, including the empty prefix for each gap. A closure records a sequence of flipped variables, before fitting the entire rule table again. A surviving assignment is a full table of signed rules with no local negative cycle. The count of assignments tested includes distinct encodings that can have the same relative truth table.

#### 1. Why it suffices to search moving coordinates

Use a simple attractive cycle and continue its coordinate updates periodically in both directions. On this cycle the full Boolean output at a state equals its successor. Freeze all coordinates that never move at their values on the cycle. Every remaining row must take both values. Substituting constants therefore leaves a conjunction of one or two literals. The local graphs on the remaining variables are induced subgraphs at the corresponding original states, so they still have no negative cycles. The projected cycle has distinct states, as the frozen coordinates were constant.

A positive self-literal would prevent a rise. A negative self-literal gives a local negative loop by satisfying all other literals in that row. Thus self-inputs are excluded. This already rules out a single moving variable.

#### 2. A start for every possible event word

Write vₜ for the coordinate flipped at time t. Let d be the shortest positive gap between flips of one coordinate. Every d consecutive labels are distinct, so d is at most the number of moving variables. Also d ≥ 2 because an immediate repeated flip would need a self-input.

Whenever j is followed by i, flipping j changes output i. Indeed the full output changes from the state before the i flip to the state after it. This gives a compulsory j → i arc whose sign is the product of the two flip directions, writing each direction as +1 or −1.

Define a periodic binary sequence Mₜ that is 1 exactly when vₜ = vₜ₊d. At least one marker is 1. They cannot all be 1. Otherwise the labels repeat every d events, and the d consecutive compulsory arcs form a negative simple cycle. Their signs multiply to −1 because the first coordinate reverses direction on its next flip. Each arc must be active again d events later, but every other moving input has changed value exactly once between its two activations. An extra literal could not hold both times. All those rows would be unary, so the negative cycle would be local everywhere.

Choose a lexicographically greatest rotation of the marker sequence. It begins at a longest run of ones and is preceded by zero. Renaming variables in order of appearance gives

    v₀, v₁, …, v_d = 0, 1, …, d−1, 0.

The immediately preceding event p lies outside the first d labels. A match with any of 0 through d−2 would give a shorter gap. A match with d−1 would give a 1 just before the chosen marker. Thus d < number of moving variables, and the program need only try d from 2 through n−1 for a dimension limit n.

The additional rotation test in `enumerate_traces` stores a positive lag called `period`. The current marker prefix agrees with its shift by this lag wherever they overlap. When the shifted suffix would become larger, reject that word because its chosen start could not be maximal. Equality retains the lag. If the suffix becomes smaller, reset the lag to the new length, which gives an empty overlap. This tests only a necessary condition. It is harmless for additional rotations to survive.

#### 3. Exact row domains and the first row

Take the state immediately before event zero as origin o. Write z = state XOR o. Each row of the conjugated map has the form

    gᵢ(z) = [ (z AND mask) = value ] XOR c,     c = oᵢ.

Here AND is bitwise. The mask contains one or two inputs distinct from i and value specifies their required bits. The brackets evaluate to a Boolean. A coordinate complement reverses the signs of incident arcs. Every vertex of a cycle contributes twice, so cycle signs are preserved. The program later recovers the actual signed rules. Coordinate complementation is never used as the final equivalence relation.

The first row has two distinct compulsory inputs, p and h = d−1. Its value at z = 0 is 1. Its value just before event −1, at the vector with only p set, is 0 because the first coordinate is stable then. Its value before event d, where h is set and p is clear, is also 0 because the first coordinate flips back. If c = 1, the last two inputs would both have to satisfy the same conjunction even though their p and h bits differ. Thus c = 0 and the row is NOR of p and h. The mask called `first` allows every still-unseen choice of p.

The functions `predicates` and `tables` enumerate the row possibilities and their truth values. A domain is an integer bit set. Predicate k is possible precisely when the kth bit is set. The separate masks inside a predicate index state variables.

* Initially z is zero. At each event try one permitted variable i, replacing z by z XOR 2ⁱ. The first d labels and their first repetition are prescribed. Later labels may be any previously used variable outside the last d−1 labels or the first unseen variable.
* Retain a row predicate exactly when its output at the old state equals its required bit in the new state. If two rows are forced to move, the state is impossible. A single forced move leaves only that choice.
* All unseen outputs have remained zero. Their shared data constraint is `unused`, intersected with the predicates giving zero at every earlier state. Exclude a row's own input when it is first used.
* A previously visited nonzero state cannot belong to a simple orbit prefix. A return to zero closes the word. Distinct states give a finite bound of 2ⁿ even without a length cutoff.

#### 4. Sound pruning by local cycles

For a fixed conjunction, an input arc is active precisely when the other literals hold. Call these requirements the *side literals* of that arc. A directed cycle is local at some state exactly when its side literals can hold simultaneously. They are conjunctions of single-bit requirements, so this is equivalent to having no variable required both ways. Complementing the output of a row changes the sign, leaving the activation test unchanged.

`make_filter` extracts only signed arcs present with the same sign in every predicate of a nonempty domain. For each such arc it takes unions of the possible requirements for 1 and for 0 across the domain, omitting the differentiated input. Search backwards for simple cycles of compulsory arcs starting at their least index. For a negative cycle the possible conflicting variables are in the intersection of the two unions along that path.

1. An empty intersection means that every completion realizes this negative cycle at some state. Reject.
2. With one possible conflicting variable j, some row must require j = 1 and some row must require j = 0. For either polarity, if only one head could make the requirement, restrict its domain to predicates containing that literal. An empty resulting domain rejects the prefix.
3. With multiple possible conflicts the filter may leave the prefix alone. Likewise, a path already blocked by literal requirements of fixed rows can be skipped.

The arc data are computed before these restrictions. Shrinking a domain cannot invalidate an earlier compulsory arc or add a new possibility to an earlier union. Using the old data is conservative. Unseen rows and omitted paths only weaken this preliminary test.

#### 5. A fresh exact check of the survivors

`rotation_key` takes the least time rotation after renaming by first occurrence. This removes only shifts of the same event word and permutations of variable names. Any valid solution for one representative has a corresponding solution for the chosen one, with a possibly different origin.

For each remaining word `all_fits` starts over with just its moving coordinates. It enumerates **all** one- and two-literal predicates with both output polarities that match every exact transition, including closure. It takes the full Cartesian product of these per-row lists. This stage uses none of the preliminary domain restrictions.

`local_negative` traverses simple directed cycles in every resulting graph and carries the *actual* side requirements. Conflicting paths are discarded. A negative cycle whose requirements are consistent rejects the assignment. Any negative closed walk would contain a negative simple cycle, by splitting at repeated vertices.

Finally `match_reference` recovers the physical origin from the output polarities. For each row its physical requirement mask is value XOR (mask AND origin). The program finds a single permutation that sends the complete orbit and every signed row to the reference, permitting a shift of the start time. It raises an error on any unmatched survivor. The one matching assignment has 16 moving variables and a 32-event orbit.

The reference itself is checked above. For an independent check of orbit uniqueness, count all states with Hamming distance one to their image using the truth table from `run.py`. There are exactly 32, all on the listed orbit.

<details>
<summary>Self-contained Python source for classification.py</summary>

```python
"""Classify AND-net counterexamples with at most two inputs through n=16.

See README.md for the completeness argument. No external files or solvers.
The default is the full classification. --limit 15 checks minimality alone.
"""

import argparse
import json
from functools import lru_cache
from itertools import combinations, product
from time import monotonic


def check(ok, message):
    if not ok:
        raise ValueError(message)


def bit_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def predicates(n):
    """All relative-coordinate forms g(z) = [z & mask == value] XOR c."""
    for size in (1, 2):
        for inputs in combinations(range(n), size):
            mask = sum(1 << j for j in inputs)
            for values in product((0, 1), repeat=size):
                value = sum(b << j for b, j in zip(values, inputs))
                for c in (0, 1):
                    yield mask, value, c


def tables(n, forms):
    # A domain is an integer whose bit k admits predicate forms[k].
    # Each coordinate mask inside a predicate uses a separate n-bit alphabet.
    pins = [[0, 0] for _ in range(n)]
    signed = [[0, 0] for _ in range(n)]
    inverted = 0
    for k, (mask, value, c) in enumerate(forms):
        inverted |= c << k
        for j in bit_indices(mask):
            required = (value >> j) & 1
            pins[j][required] |= 1 << k
            # At a pivotal pair the output at input=required equals 1-c.
            signed[j][required == c] |= 1 << k

    full = (1 << len(forms)) - 1
    truth = []
    for z in range(1 << n):
        satisfied = full
        for j in range(n):
            satisfied &= ~pins[j][1 - ((z >> j) & 1)]
        truth.append(satisfied ^ inverted)
    return full, pins, signed, truth


def rotation_key(word):
    """Least time rotation with variables renamed by first occurrence."""
    def renumber(w):
        names = {}
        return tuple(names.setdefault(i, len(names)) for i in w)

    return min(renumber(word[k:] + word[:k]) for k in range(len(word)))


def make_filter(n, forms, pins, signed):
    @lru_cache(maxsize=200_000)
    def incoming(domain):
        """Compulsory signed arcs, each with a union of possible side pins."""
        mask, value, c = forms[(domain & -domain).bit_length() - 1]
        parents = []
        # Every common arc has to occur in this one representative.
        for j in bit_indices(mask):
            negative = ((value >> j) & 1) == c
            if signed[j][negative] & domain == domain:
                parents.append((j, negative))
        if not parents:
            return ()

        fixed = domain.bit_count() == 1
        if fixed:
            high, low = value, mask ^ value
        else:
            high = low = 0
            for j, (at_zero, at_one) in enumerate(pins):
                if domain & at_zero:
                    low |= 1 << j
                if domain & at_one:
                    high |= 1 << j
        # The differentiated input itself is free.
        return tuple((j, neg, high & ~(1 << j), low & ~(1 << j), fixed)
                     for j, neg in parents)

    def rejected(domains):
        """Remove impossible choices in place. True means no completion."""
        parents = [incoming(d) for d in domains]
        parents.extend([()] * (n - len(parents)))
        path = []

        def force(bit):
            # The only variable that can receive opposing demands is 'bit'.
            # If just one head can demand a given value, make that pin mandatory.
            one = zero = -1
            for head, high, low in path:
                if high & bit:
                    one = head if one == -1 else -2
                if low & bit:
                    zero = head if zero == -1 else -2
            j = bit.bit_length() - 1
            if one >= 0:
                domains[one] &= pins[j][1]
                if not domains[one]:
                    return True
            if zero >= 0:
                domains[zero] &= pins[j][0]
                if not domains[zero]:
                    return True
            return False

        def walk(v, used, odd, high, low, fixed_high, fixed_low):
            # Traverse simple cycles backwards from their least vertex.
            # Two possible conflicts already suffice to skip this test.
            # This only leaves extra prefixes for later examination.
            if (high & low).bit_count() > 1:
                return False
            for j, neg, on, off, fixed in parents[v]:
                if j < root or used >> j & 1:
                    continue
                if fixed and (fixed_low & on or fixed_high & off):
                    continue
                if j == root:
                    if odd != neg:
                        conflict = (high | on) & (low | off)
                        if not conflict:
                            return True
                        if not (conflict & (conflict - 1)):
                            path.append((v, on, off))
                            if force(conflict):
                                return True
                            path.pop()
                else:
                    path.append((v, on, off))
                    if walk(j, used | (1 << j), odd ^ neg, high | on, low | off,
                            fixed_high | on if fixed else fixed_high,
                            fixed_low | off if fixed else fixed_low):
                        return True
                    path.pop()
            return False

        # The snapshot is a relaxation even after 'force' shrinks a domain.
        # It is safe to defer the consequences until the next event.
        for root, row in enumerate(parents):
            for j, neg, on, off, fixed in row:
                if j > root:
                    path.append((root, on, off))
                    if walk(j, 1 << j, neg, on, off,
                            on if fixed else 0, off if fixed else 0):
                        return True
                    path.pop()
        return False

    return rejected


def enumerate_traces(n, gap, forms, full, excluded, truth, rejected):
    """Start at a shortest repeat gap, chosen by the cyclic marker rule."""
    # The first output drops on either of two distinct one-bit neighbours
    # (on its two input coordinates). Thus it is NOR in relative coordinates.
    first = sum(1 << k for k, (m, v, c) in enumerate(forms)
                if c == v == 0 and m.bit_count() == 2
                and m & ((1 << gap) - 1) == 1 << (gap - 1))
    seen = {0}
    word, markers, closed = [], [], []
    visited = 0

    def visit(domains, z, unused, period):
        nonlocal visited
        visited += 1
        t, m = len(word), len(domains)
        on = truth[z]
        off = full ^ on
        stay = []
        forced = -1
        for i, d in enumerate(domains):
            unchanged = d & (on if z >> i & 1 else off)
            if not unchanged:
                if forced >= 0:
                    return
                forced = i
            stay.append(unchanged)

        if t < gap:
            if forced >= 0:
                return
            choices = (m,)
        elif t == gap:
            if forced > 0:
                return
            choices = (0,)
        else:
            recent = word[1-gap:]
            if forced >= 0:
                if forced in recent:
                    return
                choices = (forced,)
            else:
                choices = [i for i in range(m)
                           if domains[i] != stay[i] and i not in recent]
                if m < n:
                    choices.append(m)

        for i in choices:
            new_period = period
            if t > gap:
                # The marker prefix agrees with its shift by 'period'
                # wherever both are defined. A larger suffix is forbidden.
                match = word[t-gap] == i
                leading = markers[t-gap-period]
                if match and not leading:
                    continue
                if leading and not match:
                    new_period = t - gap + 1

            following = z ^ (1 << i)
            if following and following in seen:
                continue
            if i == m:
                # Previously unseen outputs have had to stay zero throughout.
                active = unused & on & ~excluded[i]
                if not i:
                    active &= first
                if not active:
                    continue
                nxt = stay + [active]
            else:
                active = domains[i] ^ stay[i]
                if not active:
                    continue
                nxt = stay.copy()
                nxt[i] = active

            if t >= gap and rejected(nxt):
                continue
            word.append(i)
            if not following:
                closed.append(tuple(word))
            else:
                seen.add(following)
                if t >= gap:
                    markers.append(word[t-gap] == i)
                visit(nxt, following, unused & off, new_period)
                if t >= gap:
                    markers.pop()
                seen.remove(following)
            word.pop()

    visit([], 0, full, 1)
    return visited, closed


def all_fits(word):
    """Start over from the orbit, without using any prefix restrictions."""
    n = 1 + max(word)
    states = []
    z = 0
    for i in word:
        states.append(z)
        z ^= 1 << i
    check(z == 0 and len(set(states)) == len(word), "bad closure")
    pairs = list(zip(states, states[1:] + states[:1]))
    rows = []
    for i in range(n):
        fits = []
        for mask, value, c in predicates(n):
            if mask >> i & 1:
                continue
            if all(((x & mask == value) ^ c) == ((y >> i) & 1) for x, y in pairs):
                fits.append((mask, value, c))
        rows.append(fits)
    return product(*rows)


def local_negative(rows):
    """Exact static test for the occurrence of a local negative cycle."""
    edges = [[] for _ in rows]
    for i, (mask, value, c) in enumerate(rows):
        for j in bit_indices(mask):
            rest = mask ^ (1 << j)
            neg = ((value >> j) & 1) == c
            edges[j].append((i, neg, value & rest, rest & ~value))

    def visit(j, used, odd, high, low):
        for i, neg, on, off in edges[j]:
            if i < root or on & low or off & high:
                continue
            if i == root:
                if odd != neg:
                    return True
            elif not (used >> i & 1):
                if visit(i, used | (1 << i), odd ^ neg, high | on, low | off):
                    return True
        return False

    for root in range(len(rows)):
        if visit(root, 1 << root, False, 0, 0):
            return True
    return False


def match_reference(word, rows):
    """Compare the orbit AND all signed rows against the four-block example."""
    if len(rows) != 16 or len(word) != 32:
        return False
    origin = sum(c << j for j, (_, _, c) in enumerate(rows))
    states = []
    x = origin
    for i in word:
        states.append(x)
        x ^= 1 << i
    physical = [(m, v ^ (m & origin)) for m, v, _ in rows]

    reference = []
    for i in range(4):
        x, y, a = 1 << (4*i), 2 << (4*i), 4 << (4*i)
        opposite = 4*((i+2) % 4)
        reference.extend([(12 << opposite, 0),
                          (x | (8 << (4*((i+1) % 4))), x),
                          (y | (4 << opposite), y),
                          (a | (1 << opposite), a)])
    trajectory = []
    x = 0x100F
    for _ in range(32):
        y = sum(1 << j for j, (m, v) in enumerate(reference) if x & m == v)
        check((x ^ y).bit_count() == 1, "reference is not attractive")
        trajectory.append((x, (x ^ y).bit_length() - 1))
        x = y
    check(x == 0x100F and len(set(trajectory)) == 32, "bad reference period")

    for k in range(len(word)):
        shifted = trajectory[k:] + trajectory[:k]
        mapping = dict(zip(word, (i for _, i in shifted)))
        if len(set(mapping.values())) != 16:
            continue

        def rename(mask):
            return sum(1 << mapping[j] for j in bit_indices(mask))

        if (all(rename(s) == t for s, (t, _) in zip(states, shifted))
                and all((rename(m), rename(v)) == reference[mapping[i]]
                        for i, (m, v) in enumerate(physical))):
            return True
    return False


def classify(n):
    start = monotonic()
    forms = list(predicates(n))
    full, pins, signed, truth = tables(n, forms)
    excluded = [a | b for a, b in pins]
    rejected = make_filter(n, forms, pins, signed)
    patterns = set()
    total = 0
    for d in range(2, n):
        count, closed = enumerate_traces(n, d, forms, full, excluded, truth, rejected)
        total += count
        patterns.update(rotation_key(w) for w in closed)
        print(f"gap {d:2d}   prefixes {count:8d}   closed {len(closed):4d}   "
              f"patterns so far {len(patterns):4d}", flush=True)

    fits = winners = 0
    for w in sorted(patterns):
        for rows in all_fits(w):
            fits += 1
            if not local_negative(rows):
                check(match_reference(w, rows), f"unexpected counterexample {w} {rows}")
                winners += 1
    check(winners == int(n == 16), "unexpected number of surviving assignments")
    print(f"Elapsed {monotonic()-start:.1f} s")
    print(json.dumps({"dimension_limit": n, "prefixes": total, "patterns": len(patterns),
                      "assignments": fits, "survivors": winners}, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, choices=range(2, 17), default=16)
    classify(parser.parse_args().limit)
```

</details>

### C. How many two-input rules are necessary?

Assume that every row has at most two inputs, and that the network has an attractive cycle and no local negative cycle. Freeze the coordinates that do not move on this cycle. Let **m** denote the number of remaining variables. A *binary row* below uses two distinct inputs after freezing. A *unary row* copies or inverts one input.

**Result.** At least 16 rows are binary. Thus the moving network has at least **m + 16** directed edges. For every m ≥ 16, equality is possible. Up to renaming, every equality case comes from the four-block network in the witness above by placing a chain of zero or more copies or inverters after each of its 16 coordinates. All uses of a coordinate go through the end of its chain, and the signs of those uses compensate for the inversions.

This statement concerns the moving network. Extra frozen variables and their rules are outside the classification. The argument uses the finite classification through 16 in Appendix B and the elementary steps below.

#### 1. Removing a copy or inverter

The output of each moving row changes on the cycle, so no such row becomes constant. There are no self-inputs, by the argument in the finite classification. We can make a particular unary row w a positive copy of v by complementing coordinate w throughout the state space if necessary. Its own unary rule remains a literal, and each use of w changes sign. This change of coordinates preserves the asynchronous graph and all local cycle signs.

Just before v flips, w must agree with v. Just after v flips, w is unstable, so **w must be the next flip**. These are the only times w can move. This also shows that a moving v can have at most one unary successor.

No row can use v and w together. Such a binary row would belong to a third vertex u, and there are two cases.

* Opposite requirements on v and w make the row false whenever v and w agree. At every other state the next flip is w. Thus u can never rise.
* Equal requirements on v and w make the row true immediately before v leaves the required value. Then u is one, since v is the only unstable coordinate. After that flip both u and w would be unstable.

Both cases are impossible. Delete w and replace each use of w by v. This preserves the arity of every remaining row.

To see that the cycle survives, retain precisely the states where v and w agree and project away w. Projection is injective there. A pair of successive updates of v and w becomes one update of v. All other updates remain single. At every retained state the new output on the remaining variables is the old output restricted to those variables. Thus the projected cycle is attractive, with all remaining variables moving.

For any state in the smaller cube, extend it by w = v. The condition for an arc into a conjunction is that all other literals in that row hold. Hence a local cycle in the smaller graph lifts to one of the same sign. An edge out of v that formerly came from w is replaced by the two-edge path v → w → u. All other edges lift directly. No row used both inputs, and a simple cycle leaves v at most once. This excludes a newly created local negative cycle, including a negative loop.

Repeat until there is no unary row. The process cannot delete the final coordinate, since a one-coordinate moving example would have a negative self-loop. The remaining network consists of the original binary rows. By the finite classification, it has at least 16 vertices. With k binary rows the edge count is 2k + (m − k) = m + k.

#### 2. Necessity when there are exactly 16 binary rows

Each unary vertex has a unique parent, and every vertex has at most one unary child. A directed loop of unary vertices would survive successive contractions until it produced a self-input. Consequently the removed vertices form chains rooted at the binary rows. Normalize all unary rows to copies, complementing their coordinates along each chain. This is only an intermediate change for the proof. The signs are restored for the counts.

The reduced network and orbit are those of the four-block example. Every reduced flip expands to the root flip followed immediately by the flips of all copies along its chain. If u and v are consecutive in the reduced flip sequence, the rule of v must read the **last** copy of u, or u itself for an empty chain. Indeed, the last flip of that chain makes v unstable. A change of a single input can do this only if it is read by v.

The 32 listed transitions, taken cyclically, contain 28 different ordered pairs of consecutive flips. These account for every arc except

    aᵢ → aᵢ₊₂      for i = 0, 1, 2, 3.

Suppose one exceptional arc uses a signal before the end of its chain. Rotate the blocks so that it is a₀ → a₂. Contract every unary vertex except the last copy c after a₀. The other two uses of a₀ must go through c by the preceding argument. Thus c copies a₀, x₂ and b₀ read c where they formerly read a₀, and a₂ still reads a₀.

Set y₀, x₂, x₃ and c to one and every other bit to zero. At this single state the following directed cycle is local.

    a₀ → c → x₂ → b₀ → y₃ → a₃ → b₃ → y₂ → a₂ → a₀
       +   −    −    −    +    +    −    +    −

There are five negative edges. The contracted graph cannot have this cycle by Section 1. Hence every use of a₀ must read the final copy. The same holds for all four blocks.

#### 3. Sufficiency and counts

Start with the four-block example. For each vertex, insert any chain of copies and redirect every outgoing edge to originate at its end. At a synchronized state, a root flip is followed by all copies of that root in order. Other rules still read the old value until the last copy switches. This expands each original event into a forced sequence. All bits move twice, so the resulting attractive cycle has length 2m. An earlier return would repeat a synchronized state or a partially updated chain at the same position, contrary to the distinct reduced states and their unique successors.

At an arbitrary expanded state form the reduced state from the terminal values. A local cycle running into a chain must traverse it from root to end. Contract all such positive paths. The old row conditions agree with the terminal values, giving a local closed walk of the same sign in the reduced graph. This proves sufficiency. It also shows how to allow inverters by undoing the intermediate coordinate complements. Each inverter reverses its own polarity and the corresponding signs downstream.

The only automorphisms of the signed core are its four block rotations. Exactly the x rows have two negative inputs. Following their positive edges identifies y, a and b in order. The negative bᵢ₊₁ → yᵢ edges fix the cyclic order. Conversely all four rotations are symmetries.

Write r = m − 16 and let A(k, t) = 2ᵗ · binomial(t + k − 1, k − 1). This counts k ordered chains with a total of t unary rules, including their input signs. Count the following two ways.

* On m labelled vertices there are m! · A(16, r) / 4 networks. Choosing labels for all chain positions and core vertices counts each network once per identification of its core with the four-block template.
* Up to variable permutation, the number is (A(16, r) + A(8, r/2) + 2 A(4, r/4)) / 4, interpreting A as zero for a noninteger second argument. These are the fixed configurations under the identity, the half turn and the two quarter turns.

| Moving vertices | Classes with exactly 16 binary rows |
| ---: | ---: |
| 16 | 1 |
| 17 | 8 |
| 18 | 140 |
| 19 | 1,632 |
| 20 | 15,544 |
