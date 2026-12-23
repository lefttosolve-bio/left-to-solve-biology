# A forced split, a long run and a guard bound on the honeycomb

Partial result for [Left to Solve](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) by jamesl34j with Codex (GPT-6). The unrestricted question remains open. This proof takes the game definitions from [gabriellignelli's PR #81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81) at `84b8086a763450e026c39ad3bac1a33f237fd7db`. That statement is still under review.

## What the proof establishes

A turn is one protection followed by spread. Count all distinct sites outside the final burn touching it, including sites in holes. Write K for this number. At containment each such site must already be protected, so any lower bound on K is also a lower bound on the number of turns.

A split is a turn on which exactly three of the six directional maxima increase and two of the three directions are opposite. In the Lean indexing, `splitAt s t` concerns turn **t+1**. Let H be the sum of the six maxima defined below. The following results hold for arbitrary strategies, including placements far ahead of the burn.

* Every containment requires a split. If there is never a split then the number of burnt sites is unbounded (`no_split_unbounded`).
* Let the first split be on turn t+1. Put **q = floor((H(t) − 2t + 3)/2)**. Then **K ≥ 4q + t + 3** (`split_bound`).
* There are dates u ≤ n ≤ l before or at containment, with u ≥ t+3. One direction advances on every turn from u+1 through l. It is the only advancing direction on turn n+1. Both n−u and l−n are at least 2q−1 (`split_run`). Other directions can be active elsewhere in the interval.
* With no external estimates, **K ≥ 22**. More generally, avoiding a split for the first k turns forces **K ≥ 4 floor((k+6)/2) + k + 3** (`prefix_cost`).

| Inputs in addition to containment | Bound on K | Lean theorem |
| --- | ---: | --- |
| None | 22 | `unconditional22` |
| No split on turns 1 through 260 | 795 | `conditional795` |
| The same plus H(64) ≥ 243 | 891 | `conditional891` |

The last row also forces **at least 626 consecutive advances in a single direction** (`conditional626`). The two extra inputs come from @mettavector's desk reports #18427 and #18174 with their chains of finite exclusions. They remain explicit assumptions requiring independent verification. The Lean file proves the implications. The separate calendar replay below neither establishes nor uses those two inputs.

## Proof guide

For a game vertex (i,j,b) put (x,y,z) = (−i,−j,i+j+b). A positive direction uses a coordinate x, y or z and height 2 times that coordinate minus b. Negate both quantities for a negative direction. The Lean ordering is +x,+y,+z,−x,−y,−z. The cyclic order is 0,5,1,3,2,4. This permutation matters when comparing schedules. Write m_d and H_d for the maxima of the signed coordinate and signed height over the burn. Write W for the sum of the six m_d and H for the sum of the H_d. In particular H ≤ 2W+3. The initial levels contribute zero to W.

**Counting without overlap.** For any fixed subset S of directions, take the union F_S(r) of the sites beyond an old height maximum in S when going from date r to r+1. Count as seen all guards placed through r+1 adjacent to a burn through r. Then

    |F_S(r)| + |seen(r)| − sum_{d in S} m_d(r)

is nondecreasing. Award a forward site to the incident burnt predecessor of least rank 2i+j. Each old front site wins at least one outward step. For each direction whose coordinate maximum increases, its least-ranked new layer site wins both outward steps. Two bonuses at the same site cover all three neighbors, and three bonuses there are impossible. The award lies two height levels beyond the earlier maximum in a witnessing direction, so any guard counted this way is newly seen. See `award_sum`, `advance` and `credit_mono`.

**Why a split is needed.** Before the first turn with fewer than three advances, every opposite pair has at least two advances outside it on every preceding turn unless a split occurred. At least five directions advance on the opening turn. Thus the sum of the four outside heights is strictly above twice the date. This gives m_d + m_opp(d) + 2 ≤ R for each d, where R = W+2−date. The full front contains at least R sites by the previous count. A singleton violates this reserve. For an opposite pair use the credit of the other four directions. For adjacent directions project the union injectively to the transverse coordinate. For the remaining pair use the last turn on which one failed to move and bound the other's layer by the coordinate drift over the ensuing run. These cases are `opposite_capacity`, `adjacent_blocked`, `separated` and `pair_blocked`. This proves `before_split` by induction.

**The two extra turns.** For an axis d put A_d = H + H_d + H_opp(d). A silent axis costs at least three plus the two coordinate maxima in seen guards. This rules out silent axes on the first three turns. At date 2 there are at least three advancing sites in the six-site second shell. Any three cover at least four directions of height two, checked by kernel reduction in `shell_four`. Thus H(2) ≥ 9 and A_d(2) ≥ 11. Up to the first split, A_d gains at least four per turn. On a three-advance turn without a split, every axis has an advance. Hence A_d(t) ≥ 4t+3. At t+1 the split contributes three more to H. At least two directions must then advance on turn t+2 by `two_or_more`. Consequently A_d(t+2) ≥ 4(t+2) for every axis.

**Cost of the singleton.** Take the first turn n+1 with fewer than two advances after date t+2. Containment guarantees such a turn. The height lower bound gives R(n) ≥ q and forces a nonempty front, so just one direction d advances. Let B be the sum at n of the three m's outside d and its two adjacent directions. Write δ = 1 for positive d and 0 otherwise. Projecting the new layer to one adjacent coordinate bounds its size by the sum of the two adjacent maxima minus m_d(n) plus δ. In particular H_d(n)+B+1 ≤ n.

For any r ≤ n, the coordinate identities give

    A_d(r) ≤ 4 H_d(r) + 4 B + 2.

For instance the left height at a point is its d-height minus twice the right signed coordinate. Apply the same identity on the right, then use the three opposite coordinate maxima at n. Taking r=t+2 gives H_d(r)+B ≥ r. Hence d must miss at least one step between r and n. From that missed step use credit on the five other directions to get m_d(n) ≥ R(n)+m_d(r). Starting at n use credit for d alone up to its next miss. It forces K ≥ W(n)+R(n)+2. The layer bound now gives

    K ≥ 2 R(n) + 2 m_d(n) + B + 2 − δ
      ≥ 4 R(n) + r + 1.

The last missed step before the singleton and the first miss after it also delimit a continuous run. In the first part m_d must gain at least R(n), taking at least 2R(n)−1 advances. In the second part elapsed time minus the gain in m_d must be at least R(n), again taking at least 2R(n)−1 advances. This gives the interval theorem.

Under both external hypotheses, H(t) ≥ 3t+51 follows by adding at least three per turn from 64. With t ≥ 260 this gives q ≥ 157, K ≥ 891 and 2q−1 ≥ 313 on each side.

## Prior work and review

Builds on [TheBeems PR #346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346), the [moving-front method of Feldheim and Hod](https://arxiv.org/abs/1005.1694), our [earlier split argument](https://github.com/jamesl34j/left-to-solve-biology/tree/6f52488e5b43c2b2b0914abad7138bb7713389d1/research/hexagonal-grid-firefighter-one-per-turn/geometry/Complete.md) and desk notes #16863, #16874, #16875 and #19073. Please check the game translation and date convention independently. A particularly useful next step would be to certify the finite inputs, or to show that the forced long interval cannot occur with the stated guard budget.

## Independent checks

The [supporting archive](https://github.com/jamesl34j/left-to-solve-biology/tree/e856f6a018489e6b5777426bc5d9f725b8754cc7/research/hexagonal-grid-firefighter-one-per-turn/round2) includes the standalone Lean source, axiom output and verification instructions. It also contains a **separate** calendar search excluding K ≤ 425 subject to the search reductions and implementation. The search is unverified in Lean. Its partitioned run recorded 3,503,013,441 weighted visits, and two lower budgets reproduced the respective unpartitioned tables. The archive explains how to review those assumptions. The results in the proof below are independent of this search.

## Standalone proof

In the biology project's Lean 4.33.1 and Mathlib 4.33.1 environment, save the entire block as SplitProof.lean and run `lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true SplitProof.lean`. The final axiom reports cover the main conclusions. For a focused check, search for `split_bound`, `prefix_cost`, `split_run`, `unconditional22` and `conditional891`.

```lean
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Union
import Mathlib.Data.Finset.Max
import Mathlib.Data.Finset.Prod
import Mathlib.Data.Finset.SDiff
import Mathlib.Data.Finset.Interval
import Mathlib.Data.Int.Interval
import Mathlib.Tactic.Push
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FinCases
import Mathlib.Algebra.Order.BigOperators.Group.Finset

import Mathlib.Data.Finset.Powerset
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
Honeycomb firefighter. Necessary split and a conditional boundary bound.
Game definitions from PR 81 (gabriellignelli). No conjecture imported.
This file is standalone. The two finite hypotheses are explicit parameters.
-/

namespace Bio
namespace hexagonal_grid_firefighter_one_per_turn

/-- Vertices of the hexagonal grid: `(i, j, ε)`, `ε = 0` for sublattice `A`,
`ε = 1` for sublattice `B`. -/
abbrev V := ℤ × ℤ × Fin 2

/-- The three neighbours of a vertex in the honeycomb graph. -/
def nbrs (x : V) : Finset V :=
  if x.2.2 = 0 then
    {(x.1, x.2.1, 1), (x.1 - 1, x.2.1, 1), (x.1, x.2.1 - 1, 1)}
  else
    {(x.1, x.2.1, 0), (x.1 + 1, x.2.1, 0), (x.1, x.2.1 + 1, 0)}

/-- One turn of the game: the defender protects the vertex chosen by the strategy
(no effect if the strategy illegally chooses an infected vertex), then the
infection spreads to all unprotected neighbours of infected vertices. -/
def step (strat : ℕ → Finset V → Finset V → V) (t : ℕ)
    (st : Finset V × Finset V) : Finset V × Finset V :=
  let v := strat t st.1 st.2
  let prot' := if v ∈ st.1 then st.2 else insert v st.2
  (st.1 ∪ ((st.1.biUnion nbrs) \ prot'), prot')

/-- The play of a strategy: at time `0` the origin `(0, 0, 0)` is infected and
nothing is protected; each step is one turn (protect, then spread). -/
def play (strat : ℕ → Finset V → Finset V → V) : ℕ → Finset V × Finset V
  | 0 => ({(0, 0, 0)}, ∅)
  | t + 1 => step strat t (play strat t)

/-- A state is contained when every neighbour of every infected vertex is
protected or already infected: the spread has stopped. -/
def Contained (st : Finset V × Finset V) : Prop :=
  ∀ u ∈ st.1, ∀ w ∈ nbrs u, w ∈ st.1 ∨ w ∈ st.2

end hexagonal_grid_firefighter_one_per_turn
end Bio
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
abbrev Strategy := ℕ → Finset V → Finset V → V
def origin : V := (0,0,0)
abbrev burn (s : Strategy) (t : ℕ) := (play s t).1
abbrev walls (s : Strategy) (t : ℕ) := (play s t).2

def rim (A : Finset V) := A.biUnion nbrs \ A

variable {s : Strategy} {n t : ℕ} {u v w : V} {A : Finset V}

theorem mem_rim : v ∈ rim A ↔ v ∉ A ∧ ∃ u ∈ A, v ∈ nbrs u := by
  simp only [rim, mem_sdiff, mem_biUnion, and_comm]

theorem wall_step (s : Strategy) (t : ℕ) :
    walls s (t+1) = if s t (burn s t) (walls s t) ∈ burn s t then walls s t
      else insert (s t (burn s t) (walls s t)) (walls s t) := by
  rfl

theorem burn_step (s : Strategy) (t : ℕ) :
    burn s (t+1) = burn s t ∪ ((burn s t).biUnion nbrs \ walls s (t+1)) := by
  rfl

theorem burn_mono (s : Strategy) : Monotone (burn s) := by
  apply monotone_nat_of_le_succ
  intro k
  rw [burn_step]
  exact subset_union_left

theorem walls_mono (s : Strategy) : Monotone (walls s) := by
  apply monotone_nat_of_le_succ
  intro k
  rw [wall_step]
  split
  · exact le_rfl
  · exact subset_insert _ _

theorem origin_burn (s : Strategy) (n : ℕ) : origin ∈ burn s n :=
  burn_mono s (Nat.zero_le n) (mem_singleton.mpr rfl)

theorem walls_card (s : Strategy) (t : ℕ) : (walls s t).card ≤ t := by
  induction t with
  | zero => exact le_of_eq (card_empty)
  | succ t ih =>
    rw [wall_step]
    split
    · omega
    · exact (card_insert_le _ _).trans (by omega)

theorem spread (hu : u ∈ burn s n) (hv : v ∈ nbrs u) :
    v ∈ burn s (n+1) ∨ v ∈ walls s (n+1) := by
  by_cases hw : v ∈ walls s (n+1)
  · exact Or.inr hw
  left
  rw [burn_step]
  exact mem_union_right _ (mem_sdiff.mpr ⟨mem_biUnion.mpr ⟨_,hu,hv⟩,hw⟩)

theorem strict_growth (h : ¬ Contained (play s (n+1))) :
    (burn s n).card < (burn s (n+1)).card := by
  by_contra! e
  have eq := eq_of_subset_of_card_le (burn_mono s (Nat.le_succ n)) e
  apply h
  intro x hx y hy
  exact spread (eq.symm ▸ (show x ∈ burn s (n+1) from hx) : x ∈ burn s n) hy

theorem burn_free (s : Strategy) (n : ℕ) : Disjoint (burn s n) (walls s n) := by
  induction n with
  | zero => exact disjoint_empty_right _
  | succ n ih =>
    rw [burn_step, disjoint_union_left]
    constructor
    · rw [wall_step]
      split
      · exact ih
      · exact disjoint_insert_right.mpr ⟨by assumption, ih⟩
    · exact sdiff_disjoint

theorem rim_walls (h : Contained (play s n)) : rim (burn s n) ⊆ walls s n := by
  intro x hx
  obtain ⟨a,y,b,c⟩ := mem_rim.mp hx
  exact (h y b x c).resolve_left a

def X (p : V) := p.1
def Y (p : V) := p.2.1
def bit (p : V) : ℤ := p.2.2.val
def Z (p : V) := X p + Y p + bit p

theorem reverse_nbr (hu : u ∈ nbrs v) : v ∈ nbrs u := by
  rcases v with ⟨i,j,b⟩
  fin_cases b <;> simp [nbrs] at hu <;> rcases hu with rfl|rfl|rfl <;> simp [nbrs]

theorem three (p : V) : (nbrs p).card = 3 := by
  rcases p with ⟨i,j,c⟩
  have ne : i ≠ i-1 := by omega
  have neg : j ≠ j-1 := by omega
  have ne' : i-1 ≠ i := by omega
  fin_cases c <;> simp [nbrs,card_insert_of_notMem,ne,neg,ne']

end Bio.hexagonal_grid_firefighter_one_per_turn

/- Signed directions and local choice of a predecessor -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
abbrev D := Fin 6

def value (d : D) (v : V) : ℤ :=
  if d.val = 0 then -X v else if d.val = 1 then -Y v else if d.val = 2 then Z v
  else if d.val = 3 then X v else if d.val = 4 then Y v else -Z v
def sgn (d : D) : ℤ := if d.val < 3 then 1 else -1
def height (d : D) (v : V) : ℤ := 2 * value d v - sgn d * bit v
def rank (p : V) : ℤ := 2*X p + Y p
def forward (p : V) (d : D) : Finset V :=
  (nbrs p).filter fun y => height d p < height d y

variable {p q y : V} {d : D}

theorem side (d : D) (p : V) :
    (sgn d = 1 ∨ sgn d = -1) ∧ (bit p = 0 ∨ bit p = 1) := by
  simp only [sgn,bit]
  constructor
  · split <;> simp
  · omega

theorem bitdiff (d : D) (p : V) : -1 ≤ sgn d * bit p ∧ sgn d * bit p ≤ 1 := by
  obtain ⟨a,b⟩ := side d p
  rcases a with a|a <;> rcases b with b|b <;> rw [a,b] <;> decide

theorem local_step (d : D) (e : y ∈ nbrs p) :
    height d y ≤ height d p + 1 ∧ value d y ≤ value d p + 1 := by
  rcases p with ⟨i,j,b⟩
  fin_cases d <;> fin_cases b <;> simp [nbrs] at e <;>
    rcases e with rfl|rfl|rfl <;> simp [height,sgn,value,X,Y,Z,bit] <;> omega

theorem tie (e : p ∈ nbrs y) (f : q ∈ nbrs y) (h : rank p = rank q) : p=q := by
  rcases y with ⟨i,j,b⟩
  fin_cases b <;> simp [nbrs] at e f <;> rcases e with rfl|rfl|rfl <;>
    rcases f with rfl|rfl|rfl <;> simp [rank,X,Y] at h ⊢ <;> omega

theorem forward_one (d : D) (p : V) :
    ∃ y ∈ forward p d, ∀ q ∈ nbrs y, height d q = height d p → rank p ≤ rank q := by
  rcases p with ⟨i,j,b⟩
  fin_cases d <;> fin_cases b
  · refine ⟨(i-1,j,1),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
    omega
  · refine ⟨(i,j+1,0),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
  · refine ⟨(i,j-1,1),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
    omega
  · refine ⟨(i+1,j,0),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
  · refine ⟨(i,j,1),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,Z,bit]
    omega
  · refine ⟨(i+1,j,0),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,Z,bit]
    omega
  · refine ⟨(i,j,1),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
  · refine ⟨(i+1,j,0),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
    omega
  · refine ⟨(i,j,1),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
  · refine ⟨(i,j+1,0),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,bit]
    omega
  · refine ⟨(i,j-1,1),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,Z,bit] <;> omega
  · refine ⟨(i,j,0),?_,?_⟩ <;> simp [forward,nbrs,rank,height,value,sgn,X,Y,Z,bit]
    omega

variable {s : Strategy} {n : ℕ}
def past (A : Finset V) (d : D) (p : V) := ∀ z ∈ A, height d z < height d p
instance decPast (A : Finset V) (d : D) (p : V) : Decidable (past A d p) := by
  unfold past
  infer_instance
def gained (A : Finset V) (d : D) (p : V) := ∀ z ∈ A, value d z < value d p
instance decGained (A : Finset V) (d : D) (p : V) : Decidable (gained A d p) := by
  unfold gained
  infer_instance
theorem gain_facts (s : Strategy) (n : ℕ) (hp : p ∈ burn s (n+1))
    (g : gained (burn s n) d p) :
    past (burn s n) d p ∧ (sgn d = 1 ∧ bit p = 1 ∨ sgn d = -1 ∧ bit p = 0) := by
  rw [burn_step] at hp
  rcases mem_union.mp hp with old|fresh
  · exact False.elim (lt_irrefl _ (g p old))
  obtain ⟨a,m,e⟩ := mem_biUnion.mp (mem_sdiff.mp fresh).1
  have h := (local_step d e).1
  have a1 := g a m
  obtain ⟨si,bi⟩ := side d p
  have ba := (side d a).2
  have opp : sgn d = 1 ∧ bit p = 1 ∨ sgn d = -1 ∧ bit p = 0 := by
    unfold height at h
    rcases si with k|k <;> rw [k] at h <;> omega
  refine ⟨?_,opp⟩
  intro z hz
  have c := g z hz
  have bz := (side d z).2
  unfold height
  rcases si with k|k <;> rw [k] <;> omega

theorem past_max (s : Strategy) (n : ℕ) (_hp : p ∈ burn s (n+1))
    (h : past (burn s n) d p) (q : V) (hq : q ∈ burn s (n+1)) :
    height d q ≤ height d p := by
  rw [burn_step] at hq
  rcases mem_union.mp hq with a|b
  · exact (h q a).le
  obtain ⟨v,m,e⟩ := mem_biUnion.mp (mem_sdiff.mp b).1
  have x := (local_step d e).1
  have y := h v m
  omega

def award (S : Finset D) (A B : Finset V) (p : V) :=
  (nbrs p).filter fun y => (∀ v ∈ B, y ∈ nbrs v → rank p ≤ rank v) ∧
    ∃ d ∈ S, past A d p ∧ past B d y

def branches (p : V) (d : D) :=
  sgn d = 1 ∧ bit p = 1 ∨ sgn d = -1 ∧ bit p = 0

theorem origin_val (d : D) : value d origin = 0 ∧ height d origin = 0 := by
  fin_cases d <;> decide

theorem pair_gives_two (h : branches p d) : 2 ≤ (forward p d).card := by
  rcases p with ⟨i,j,b⟩
  fin_cases d <;> fin_cases b <;> simp [branches,sgn,bit] at h
  all_goals
    apply Finset.one_lt_card.mpr
  · refine ⟨(i,j,0),?_,(i,j+1,0),?_,?_⟩ <;> simp [forward,nbrs,height,sgn,value,X,bit]
  · refine ⟨(i,j,0),?_,(i+1,j,0),?_,?_⟩ <;> simp [forward,nbrs,height,sgn,value,Y,bit]
  · refine ⟨(i+1,j,0),?_,(i,j+1,0),?_,?_⟩ <;> simp [forward,nbrs,height,sgn,value,X,Y,Z,bit]
  · refine ⟨(i,j,1),?_,(i,j-1,1),?_,?_⟩ <;> simp [forward,nbrs,height,sgn,value,X,bit]
    omega
  · refine ⟨(i,j,1),?_,(i-1,j,1),?_,?_⟩ <;> simp [forward,nbrs,height,sgn,value,Y,bit]
    omega
  · refine ⟨(i-1,j,1),?_,(i,j-1,1),?_,?_⟩ <;> simp [forward,nbrs,height,sgn,value,X,Y,Z,bit] <;> omega

theorem two_cover {e : D} (h : branches p d) (k : branches p e) (ne : d ≠ e) :
    nbrs p ⊆ forward p d ∪ forward p e := by
  rcases p with ⟨i,j,b⟩
  intro z m
  simp only [forward,mem_union,mem_filter,m,true_and]
  fin_cases d <;> fin_cases e <;> fin_cases b <;>
    simp [branches,sgn,bit] at h k ne
  all_goals
    simp [nbrs] at m
    rcases m with rfl|rfl|rfl <;> simp [height,sgn,value,X,Y,Z,bit] <;> omega

theorem at_most_two (A : Finset D)
    (good : ∀ d ∈ A, branches p d ∧ 0 < value d p) : A.card ≤ 2 := by
  have c (i j k : D) (sub : A ⊆ {i,j,k}) (sum : value i p + value j p + value k p ≤ 1) :
      A.card ≤ 2 := by
    by_contra! big
    have eq : A = {i,j,k} := eq_of_subset_of_card_le sub (by
      have c₁ := card_insert_le i ({j,k} : Finset D)
      have c₂ := card_insert_le j ({k} : Finset D)
      have := card_singleton k
      omega)
    have x := (good i (by simp [eq])).2
    have y := (good j (by simp [eq])).2
    have z := (good k (by simp [eq])).2
    omega
  rcases (side 0 p).2 with b|b
  · apply c 3 4 5
    · intro d m
      have := (good d m).1
      fin_cases d <;> simp [branches,sgn,b] at this ⊢
    · simp [value,Z,b]
  · apply c 0 1 2
    · intro d m
      have := (good d m).1
      fin_cases d <;> simp [branches,sgn,b] at this ⊢
    · simp [value,Z,b]
      omega

variable {S : Finset D}
def front (s : Strategy) (n : ℕ) (S : Finset D) :=
  (burn s (n+1)).filter fun p => ∃ d ∈ S, past (burn s n) d p

def plus (s : Strategy) (n : ℕ) (S : Finset D) :=
  S.filter fun d => ((burn s (n+1)).filter fun p => gained (burn s n) d p).Nonempty

theorem past_forward (hp : p ∈ burn s (n+1)) (h : past (burn s n) d p)
    (e : y ∈ forward p d) :
    past (burn s (n+1)) d y ∧
    ∀ q ∈ burn s (n+1), y ∈ nbrs q → height d q = height d p := by
  have step := (mem_filter.mp e).2
  have ub := past_max s n hp h
  constructor
  · exact fun q m => lt_of_le_of_lt (ub q m) step
  intro q m f
  have := (local_step d f).1
  exact le_antisymm (ub q m) (by omega)

theorem nonempty_award (hp : p ∈ front s n S) :
    (award S (burn s n) (burn s (n+1)) p).Nonempty := by
  obtain ⟨m,d,hd,h⟩ := mem_filter.mp hp
  obtain ⟨y,e,g⟩ := forward_one d p
  obtain ⟨a,b⟩ := past_forward m h e
  exact ⟨y,mem_filter.mpr ⟨(mem_filter.mp e).1,fun q mq f =>
    g q (reverse_nbr f) (b q mq f),d,hd,h,a⟩⟩

theorem winning {d : D} (hd : d ∈ plus s n S) :
    ∃ p ∈ front s n S, branches p d ∧ 0 < value d p ∧
      forward p d ⊆ award S (burn s n) (burn s (n+1)) p := by
  obtain ⟨ds,v,hm⟩ := mem_filter.mp hd
  obtain ⟨mv,gv⟩ := mem_filter.mp hm
  obtain ⟨pv,_⟩ := gain_facts s n mv gv
  obtain ⟨p,hp,minimal⟩ := exists_min_image
    ((burn s (n+1)).filter fun q => past (burn s n) d q) rank
    ⟨v,mem_filter.mpr ⟨mv,pv⟩⟩
  obtain ⟨mp,pp⟩ := mem_filter.mp hp
  have gp : gained (burn s n) d p := by
    have a := past_max s n mp pp v mv
    have eq : bit p = bit v := by
      have b := past_max s n mv pv p mp
      obtain ⟨si,bi⟩ := side d p
      have bv := (side d v).2
      unfold height at a b
      rcases si with k|k <;> rw [k] at a b <;> omega
    unfold height at a
    rw [eq] at a
    intro z hz
    have := gv z hz
    omega
  have pos := gp origin (origin_burn s n)
  rw [(origin_val d).1] at pos
  refine ⟨p,mem_filter.mpr ⟨mp,d,ds,pp⟩,(gain_facts s n mp gp).2,pos,?_⟩
  intro y hy
  obtain ⟨a,b⟩ := past_forward mp pp hy
  refine mem_filter.mpr ⟨(mem_filter.mp hy).1,?_,d,ds,pp,a⟩
  intro q mq f
  refine minimal q (mem_filter.mpr ⟨mq,?_⟩)
  intro z mz
  rw [b q mq f]
  exact pp z mz

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- Counting distinct outward sites -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

theorem count_at (hp : p ∈ front s n S) (A : Finset D)
    (good : ∀ d ∈ A, branches p d ∧ 0 < value d p ∧
      forward p d ⊆ award S (burn s n) (burn s (n+1)) p) :
    1 + A.card ≤ (award S (burn s n) (burn s (n+1)) p).card := by
  have a := card_pos.mpr (nonempty_award hp)
  have b := at_most_two (p:=p) A fun i m => ⟨(good i m).1,(good i m).2.1⟩
  by_cases two : 1 < A.card
  · obtain ⟨i,mi,j,mj,ne⟩ := one_lt_card.mp two
    have sub := (two_cover (good i mi).1 (good j mj).1 ne).trans
      (union_subset (good i mi).2.2 (good j mj).2.2)
    have h := card_le_card sub
    rw [three] at h
    omega
  by_cases one : 0 < A.card
  · obtain ⟨i,m⟩ := card_pos.mp one
    have := (pair_gives_two (good i m).1).trans (card_le_card (good i m).2.2)
    omega
  omega

theorem award_sum (s : Strategy) (n : ℕ) (S : Finset D) :
    (front s n S).card + (plus s n S).card ≤
      ((front s n S).biUnion (award S (burn s n) (burn s (n+1)))).card := by
  classical
  have pick (d : D) : ∃ p, d ∈ plus s n S →
      p ∈ front s n S ∧ branches p d ∧ 0 < value d p ∧
      forward p d ⊆ award S (burn s n) (burn s (n+1)) p := by
    by_cases hd : d ∈ plus s n S
    · obtain ⟨v,h⟩ := winning hd
      exact ⟨v,fun _ => h⟩
    · exact ⟨origin,fun m => False.elim (hd m)⟩
  let win := fun d => Classical.choose (pick d)
  have hw (d : D) := Classical.choose_spec (pick d)
  have count := sum_card_fiberwise_eq_card_filter (plus s n S) (front s n S) win
  rw [filter_true_of_mem (fun i m => (hw i m).1)] at count
  have dis : (↑(front s n S) : Set V).PairwiseDisjoint (award S (burn s n) (burn s (n+1))) := by
    intro p hp q hq ne
    refine disjoint_left.mpr fun y m k => ne ?_
    obtain ⟨a,b,_⟩ := mem_filter.mp m
    obtain ⟨c,g,_⟩ := mem_filter.mp k
    exact tie (reverse_nbr a) (reverse_nbr c)
      (le_antisymm (b q (mem_filter.mp hq).1 c) (g p (mem_filter.mp hp).1 a))
  rw [card_biUnion dis,← count,card_eq_sum_ones (front s n S),← sum_add_distrib]
  apply sum_le_sum
  intro p hp
  apply count_at hp
  intro i hi
  obtain ⟨m,e⟩ := mem_filter.mp hi
  rw [← e]
  exact (hw i m).2

def seen (s : Strategy) (n : ℕ) :=
  ((burn s n).biUnion nbrs) ∩ walls s (n+1)

theorem seen_le (s : Strategy) (n : ℕ) : (seen s n).card ≤ n+1 :=
  (card_le_card inter_subset_right).trans (walls_card s (n+1))

theorem seen_mono (s : Strategy) : Monotone (seen s) := by
  intro a b h p hp
  obtain ⟨m,k⟩ := mem_inter.mp hp
  obtain ⟨v,mv,e⟩ := mem_biUnion.mp m
  exact mem_inter.mpr ⟨mem_biUnion.mpr ⟨v,burn_mono s h mv,e⟩,
    walls_mono s (Nat.succ_le_succ h) k⟩

theorem advance (s : Strategy) (n : ℕ) (S : Finset D) :
    (front s n S).card + (seen s n).card + (plus s n S).card ≤
      (front s (n+1) S).card + (seen s (n+1)).card := by
  have sub : (front s n S).biUnion (award S (burn s n) (burn s (n+1))) ⊆
      front s (n+1) S ∪ (seen s (n+1) \ seen s n) := by
    intro y hy
    obtain ⟨p,mp,won⟩ := mem_biUnion.mp hy
    obtain ⟨e,_,d,md,live,top⟩ := mem_filter.mp won
    have mb := (mem_filter.mp mp).1
    rcases spread mb e with hit|guard
    · exact mem_union_left _ (mem_filter.mpr ⟨hit,d,md,top⟩)
    refine mem_union_right _ (mem_sdiff.mpr
      ⟨mem_inter.mpr ⟨mem_biUnion.mpr ⟨p,mb,e⟩,guard⟩,?_⟩)
    intro old
    obtain ⟨v,mv,f⟩ := mem_biUnion.mp (mem_inter.mp old).1
    have a := live v mv
    have b := (local_step d f).1
    have c := top p mb
    omega
  have a := ((award_sum s n S).trans (card_le_card sub)).trans (card_union_le _ _)
  have b := card_sdiff_add_card_eq_card (show seen s n ⊆ seen s (n+1) from seen_mono s (Nat.le_succ n))
  omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- Monotone credit and charged guards -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

noncomputable def peak (f : V → ℤ) (s : Strategy) (n : ℕ) :=
  ((burn s n).image f).max' ⟨f origin,mem_image_of_mem _ (origin_burn s n)⟩

noncomputable abbrev M (s : Strategy) (n : ℕ) (d : D) := peak (value d) s n
noncomputable abbrev H (s : Strategy) (n : ℕ) (d : D) := peak (height d) s n

theorem peak_lb (f : V → ℤ) (hp : p ∈ burn s n) : f p ≤ peak f s n :=
  le_max' _ _ (mem_image_of_mem f hp)

theorem peak_witness (f : V → ℤ) (s : Strategy) (n : ℕ) :
    ∃ p ∈ burn s n, f p = peak f s n :=
  mem_image.mp (max'_mem _ _)

theorem peak_le {f : V → ℤ} {a : ℤ}
    (h : ∀ p ∈ burn s n, f p ≤ a) : peak f s n ≤ a := by
  obtain ⟨p,m,e⟩ := peak_witness f s n
  rw [←e]
  exact h p m

theorem peak_zero (f : V → ℤ) (s : Strategy) : peak f s 0 = f origin := by
  obtain ⟨p,m,e⟩ := peak_witness f s 0
  rw [←e,(show p=origin from mem_singleton.mp m)]

theorem peak_mono (f : V → ℤ) (s : Strategy) : Monotone (peak f s) := by
  intro i j h
  exact peak_le fun _ m => peak_lb f (burn_mono s h m)

theorem peak_bound {f : V → ℤ} (s : Strategy) (n : ℕ)
    (step : ∀ p q, q ∈ nbrs p → f q ≤ f p + 1) :
    peak f s (n+1) ≤ peak f s n + 1 := by
  apply peak_le
  intro p m
  rw [burn_step] at m
  rcases mem_union.mp m with old|newp
  · exact (peak_lb f old).trans (by omega)
  obtain ⟨q,mq,e⟩ := mem_biUnion.mp (mem_sdiff.mp newp).1
  have a := step q p e
  have b := peak_lb f mq
  omega

theorem extent_change (s : Strategy) (n : ℕ) (d : D) :
    M s (n+1) d ≤ M s n d + 1 :=
  peak_bound s n (fun _ _ e => (local_step d e).2)

theorem height_change (s : Strategy) (n : ℕ) (d : D) :
    H s (n+1) d ≤ H s n d + 1 :=
  peak_bound s n (fun _ _ e => (local_step d e).1)

theorem gain_iff {s : Strategy} {n : ℕ} {d : D} :
    ((burn s (n+1)).filter fun p => gained (burn s n) d p).Nonempty ↔
      M s n d < M s (n+1) d := by
  constructor
  · rintro ⟨p,mp⟩
    obtain ⟨m,g⟩ := mem_filter.mp mp
    obtain ⟨x,mx,e⟩ := peak_witness (value d) s n
    have l := g x mx
    rw [e] at l
    exact lt_of_lt_of_le l (peak_lb _ m)
  · intro inc
    obtain ⟨p,mp,e⟩ := peak_witness (value d) s (n+1)
    refine ⟨p,mem_filter.mpr ⟨mp,?_⟩⟩
    intro z mz
    rw [e]
    exact lt_of_le_of_lt (peak_lb _ mz) inc

noncomputable def mass (s : Strategy) (n : ℕ) (S : Finset D) := ∑ d ∈ S, M s n d

theorem plus_mass (s : Strategy) (n : ℕ) (S : Finset D) :
    mass s (n+1) S = mass s n S + (plus s n S).card := by
  unfold mass plus
  rw [card_eq_sum_ones,sum_filter]
  rw [Nat.cast_sum]
  rw [←sum_add_distrib]
  apply sum_congr rfl
  intro i _
  have a := extent_change s n i
  have b : M s n i ≤ M s (n+1) i := peak_mono _ _ (Nat.le_succ n)
  split
  · rename_i c
    have := gain_iff.mp c
    omega
  · rename_i c
    have := mt gain_iff.mpr c
    omega

noncomputable def credit (s : Strategy) (n : ℕ) (S : Finset D) : ℤ :=
  ((front s n S).card : ℤ) + (seen s n).card - mass s n S

theorem credit_mono (s : Strategy) (S : Finset D) :
    Monotone fun n => credit s n S := by
  apply monotone_nat_of_le_succ
  intro n
  change credit s n S ≤ credit s (n+1) S
  unfold credit
  rw [plus_mass]
  have := advance s n S
  omega

theorem first_credit (s : Strategy) : 3 ≤ credit s 0 univ := by
  have start : nbrs origin ⊆ front s 0 univ ∪ seen s 0 := by
    intro p e
    rcases spread (origin_burn s 0) e with hit|guard
    · apply mem_union_left
      refine mem_filter.mpr ⟨hit,?_⟩
      have extra : ∃ i : D, 0 < height i p := by
        simp [origin,nbrs] at e
        rcases e with rfl|rfl|rfl
        · exact ⟨2,by decide⟩
        · exact ⟨0,by decide⟩
        · exact ⟨1,by decide⟩
      obtain ⟨i,up⟩ := extra
      refine ⟨i,mem_univ _,?_⟩
      intro z mz
      rw [show z=origin from mem_singleton.mp mz,(origin_val i).2]
      exact up
    · exact mem_union_right _ (mem_inter.mpr
        ⟨mem_biUnion.mpr ⟨origin,origin_burn s 0,e⟩,guard⟩)
  have m : mass s 0 univ = 0 := by
    apply sum_eq_zero
    intro i _
    exact (peak_zero _ s).trans (origin_val i).1
  have cnt := (card_le_card start).trans (card_union_le _ _)
  rw [three] at cnt
  unfold credit
  rw [m]
  omega

theorem global_bound (s : Strategy) (n : ℕ) :
    3 + mass s n univ ≤ ((front s n univ).card : ℤ) + (seen s n).card := by
  have c : 3 ≤ credit s n univ := (first_credit s).trans (credit_mono s _ (Nat.zero_le n))
  unfold credit at c
  omega

def active (s : Strategy) (n : ℕ) (d : D) := H s n d < H s (n+1) d

theorem active_iff : active s n d ↔ ∃ p ∈ burn s (n+1), past (burn s n) d p := by
  constructor
  · intro h
    obtain ⟨p,m,e⟩ := peak_witness (height d) s (n+1)
    refine ⟨p,m,?_⟩
    intro z hz
    rw [e]
    exact lt_of_le_of_lt (peak_lb _ hz) h
  · rintro ⟨p,hp,g⟩
    obtain ⟨x,mx,e⟩ := peak_witness (height d) s n
    have l := g x mx
    rw [e] at l
    exact lt_of_lt_of_le l (peak_lb _ hp)

theorem stationary (a : ¬active s n d) : M s (n+1) d = M s n d := by
  have no : ¬ M s n d < M s (n+1) d := by
    intro x
    obtain ⟨p,e⟩ := gain_iff.mpr x
    obtain ⟨m,g⟩ := mem_filter.mp e
    exact a (active_iff.mpr ⟨p,m,(gain_facts s n m g).1⟩)
  exact le_antisymm (le_of_not_gt no) (peak_mono _ _ (Nat.le_succ n))

theorem heights (s : Strategy) (n : ℕ) (d : D) :
    2*M s n d - 1 ≤ H s n d ∧ H s n d ≤ 2*M s n d + 1 := by
  obtain ⟨p,m,e⟩ := peak_witness (value d) s n
  have x : height d p ≤ H s n d := peak_lb _ m
  have a := bitdiff d p
  change value d p = M s n d at e
  constructor
  · unfold height at x
    omega
  apply peak_le
  intro v hv
  have y : value d v ≤ M s n d := peak_lb _ hv
  have b := bitdiff d v
  unfold height
  omega

theorem height_rate (s : Strategy) (n : ℕ) (d : D) : H s n d ≤ n := by
  induction n with
  | zero =>
    rw [show H s 0 d = 0 from (peak_zero _ s).trans (origin_val d).2]
    omega
  | succ n ih =>
    have := height_change s n d
    change H s (n+1) d ≤ ((n+1:ℕ):ℤ)
    omega

theorem height_run {l : ℕ} (nl : n ≤ l) (run : ∀ k, n ≤ k → k < l → active s k d) :
    H s l d + n = H s n d + l := by
  induction l,nl using Nat.le_induction with
  | base => rfl
  | succ k hk ih =>
    have a := ih (fun i l h => run i l (by omega))
    have b : H s k d < H s (k+1) d := run k hk (by omega)
    have c := height_change s k d
    change H s (k+1) d + n = H s n d + ((k+1:ℕ):ℤ)
    omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- The first single direction and subsequent cost -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

noncomputable instance decActive (s : Strategy) (n : ℕ) (d : D) : Decidable (active s n d) := by
  unfold active
  infer_instance

noncomputable def moves (s : Strategy) (n : ℕ) := univ.filter (active s n)
noncomputable def high (s : Strategy) (n : ℕ) := ∑ d : D, H s n d

theorem high_step (s : Strategy) (n : ℕ) :
    high s (n+1) = high s n + (moves s n).card := by
  unfold high moves
  rw [card_eq_sum_ones,sum_filter,Nat.cast_sum,←sum_add_distrib]
  apply sum_congr rfl
  intro i _
  have a := height_change s n i
  have b : H s n i ≤ H s (n+1) i := peak_mono _ _ (Nat.le_succ n)
  split <;> rename_i h <;> unfold active at h <;> omega

theorem over_span {t : ℕ} (tn : t ≤ n) (k : ℕ)
    (h : ∀ r, t ≤ r → r < n → k ≤ (moves s r).card) :
    high s t + (k:ℤ)*n ≤ high s n + (k:ℤ)*t := by
  induction n,tn using Nat.le_induction with
  | base => exact le_rfl
  | succ r tr ih =>
    have a := ih (fun i x y => h i x (by omega))
    have b := h r tr (by omega)
    change high s t + (k:ℤ)*((r+1:ℕ):ℤ) ≤ high s (r+1) + (k:ℤ)*t
    rw [high_step,Nat.cast_add,Nat.cast_one,mul_add,mul_one]
    omega

theorem upper (s : Strategy) (n : ℕ) (d : D) :
    H s n d ≤ 2 * M s n d + (if d.val < 3 then 0 else 1) := by
  apply peak_le
  intro p m
  have a : value d p ≤ M s n d := peak_lb _ m
  have b := (side d p).2
  unfold height sgn
  split <;> omega

theorem total_bound (s : Strategy) (n : ℕ) :
    high s n ≤ 2 * mass s n univ + 3 := by
  have h := sum_le_sum (s := (univ : Finset D)) (fun i _ => upper s n i)
  rw [sum_add_distrib,← mul_sum] at h
  have cnt : ∑ i : D, (if i.val < 3 then (0:ℤ) else 1) = 3 := by decide
  rw [cnt] at h
  exact h

theorem restricted {T : Finset D} (small : S ⊆ T)
    (same : ∀ i ∈ T, active s n i → i ∈ S) :
    front s n S = front s n T := by
  ext p
  simp only [front,mem_filter]
  constructor
  · rintro ⟨m,d,h,g⟩
    exact ⟨m,d,small h,g⟩
  · rintro ⟨m,d,h,g⟩
    exact ⟨m,d,same d h (active_iff.mpr ⟨p,m,g⟩),g⟩

theorem nonzero (p : V) (hp : p ∈ front s n S) : ∃ d ∈ S, active s n d := by
  obtain ⟨m,d,h,g⟩ := mem_filter.mp hp
  exact ⟨d,h,active_iff.mpr ⟨p,m,g⟩⟩

theorem past_active (p : V) (hp : p ∈ front s n {d}) :
    p ∈ burn s (n+1) ∧ past (burn s n) d p := by
  obtain ⟨m,i,h,g⟩ := mem_filter.mp hp
  rw [mem_singleton.mp h] at g
  exact ⟨m,g⟩

def sole (s : Strategy) (n : ℕ) (d : D) :=
  active s n d ∧ ∀ i, active s n i → i=d

theorem sole_eq (one : sole s n d) : front s n {d} = front s n univ :=
  restricted (subset_univ _) (fun i _ a => mem_singleton.mpr (one.2 i a))

noncomputable def need (s : Strategy) (n : ℕ) : ℤ := mass s n univ + 2 - n

theorem need_bound (s : Strategy) (n : ℕ) :
    need s n ≤ (front s n univ).card := by
  have a := global_bound s n
  have b := seen_le s n
  unfold need
  omega

theorem inactive_eq (off : ¬active s n d) :
    front s n (univ.erase d) = front s n univ := by
  apply restricted (subset_univ _)
  intro i mi a
  exact mem_erase.mpr ⟨fun e => off (e ▸ a),mi⟩

theorem missing_charge {r : ℕ} (rn : r ≤ n) (off : ¬active s r d) (one : sole s n d) :
    need s n + M s r d ≤ M s n d := by
  have a := credit_mono s (univ.erase d) rn
  change credit s r (univ.erase d) ≤ credit s n (univ.erase d) at a
  have none : front s n (univ.erase d) = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro p m
    obtain ⟨i,h,b⟩ := nonzero p m
    exact (mem_erase.mp h).1 (one.2 i b)
  have massless (t : ℕ) : mass s t (univ.erase d) = mass s t univ - M s t d :=
    sum_erase_eq_sub (mem_univ d)
  unfold credit at a
  rw [inactive_eq off,none,card_empty,massless,massless] at a
  have b := seen_le s n
  have c := global_bound s r
  unfold need
  omega

theorem freeze {m : ℕ} (stop : Contained (play s m)) (mn : m ≤ n) :
    burn s n = burn s m := by
  induction n,mn using Nat.le_induction with
  | base => rfl
  | succ k mk ih =>
    apply Subset.antisymm
    · intro v hv
      rw [burn_step,ih] at hv
      rcases mem_union.mp hv with a|b
      · exact a
      obtain ⟨w,hw,adj⟩ := mem_biUnion.mp (mem_sdiff.mp b).1
      rcases stop w hw v adj with a|p
      · exact a
      · exact False.elim ((mem_sdiff.mp b).2 (walls_mono s (by omega) p))
    · exact burn_mono s (by omega)

theorem quiet {m : ℕ} (stop : Contained (play s m)) (mn : m ≤ n) (i : D) :
    ¬active s n i := by
  intro h
  obtain ⟨p,hp,a⟩ := active_iff.mp h
  rw [freeze stop (show m ≤ n+1 by omega)] at hp
  exact (lt_irrefl _) (a p (burn_mono s mn hp))

theorem final_guards {m : ℕ} (stop : Contained (play s m)) (n : ℕ) :
    (seen s n).card ≤ (rim (burn s m)).card := by
  apply card_le_card
  intro v h
  obtain ⟨a,b⟩ := mem_inter.mp h
  obtain ⟨p,mp,e⟩ := mem_biUnion.mp a
  have keep : burn s (m+n+1) = burn s m := freeze stop (by omega)
  refine mem_rim.mpr ⟨?_,p,?_,e⟩
  · intro hit
    exact disjoint_left.mp (burn_free s (m+n+1)) (burn_mono s (by omega) hit)
      (walls_mono s (by omega) b)
  · rw [←keep]
    exact burn_mono s (by omega) mp

theorem nonneg (s : Strategy) (n : ℕ) (d : D) : 0 ≤ M s n d := by
  have lb := peak_lb (value d) (origin_burn s n)
  rw [(origin_val d).1] at lb
  exact lb

theorem short_step (s : Strategy) (n : ℕ) (d : D) :
    2*M s n d - (if d.val < 3 then 1 else 0) ≤ H s n d := by
  obtain ⟨v,m,e⟩ := peak_witness (value d) s n
  have a : height d v ≤ H s n d := peak_lb _ m
  change value d v = M s n d at e
  have b := (side d v).2
  unfold height sgn at a
  split at a <;> split <;> omega

theorem run_growth {l : ℕ} (nl : n ≤ l) (run : ∀ k, n ≤ k → k < l → active s k d) :
    (l:ℤ) + 2*M s n d ≤ (n:ℤ) + 2*M s l d + 1 := by
  have e := height_run nl run
  have a := short_step s n d
  have b := upper s l d
  split at a <;> split at b <;> omega

theorem final_cost {m : ℕ} (stop : Contained (play s m)) (one : sole s n d) :
    mass s n univ + need s n + 2 ≤ (rim (burn s m)).card := by
  classical
  have ex : ∃ k, n ≤ k ∧ ¬active s k d :=
    ⟨m+n,by omega,quiet stop (by omega) d⟩
  let l := Nat.find ex
  obtain ⟨nl,off⟩ : n ≤ l ∧ ¬active s l d := Nat.find_spec ex
  have run (k : ℕ) (h : n ≤ k) (g : k < l) : active s k d := by
    by_contra a
    exact Nat.find_min ex g ⟨h,a⟩
  have cost := run_growth nl run
  have none : front s l {d} = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro p hp
    obtain ⟨mb,g⟩ := past_active p hp
    exact off (active_iff.mpr ⟨p,mb,g⟩)
  have a : credit s n {d} ≤ credit s l {d} := credit_mono s _ nl
  unfold credit at a
  rw [sole_eq one,none,card_empty,show mass s n {d} = M s n d by simp [mass],
    show mass s l {d} = M s l d by simp [mass]] at a
  have b := global_bound s n
  have c := seen_le s l
  have h := final_guards stop l
  unfold need
  omega

theorem find_one {m t : ℕ} (stop : Contained (play s m))
    (h : 2*(t:ℤ) ≤ high s t) :
    ∃ n, t ≤ n ∧ high s t + 2*(n:ℤ) ≤ high s n + 2*(t:ℤ) ∧ ∃ d, sole s n d := by
  classical
  have ex : ∃ n, t ≤ n ∧ (moves s n).card < 2 := by
    have e : moves s (m+t) = ∅ := by
      apply eq_empty_iff_forall_notMem.mpr
      intro i mi
      exact quiet stop (by omega) i (mem_filter.mp mi).2
    exact ⟨m+t,by omega,by rw [e]; decide⟩
  let n := Nat.find ex
  obtain ⟨tn,small⟩ : t ≤ n ∧ (moves s n).card < 2 := Nat.find_spec ex
  have g := over_span (s:=s) tn 2 (fun i hi h' =>
    le_of_not_gt fun e => Nat.find_min ex h' ⟨hi,e⟩)
  have bound := total_bound s n
  have a := need_bound s n
  unfold need at a
  have pos : 0 < (front s n univ).card := by omega
  obtain ⟨p,hp⟩ := card_pos.mp pos
  obtain ⟨d,_,hd⟩ := nonzero p hp
  refine ⟨n,tn,by omega,d,hd,?_⟩
  intro i act
  by_contra ne
  have two : 1 < (moves s n).card := one_lt_card.mpr
    ⟨i,mem_filter.mpr ⟨mem_univ _,act⟩,d,mem_filter.mpr ⟨mem_univ _,hd⟩,ne⟩
  omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- Layer capacity -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

def left (i : D) : D := if i.val < 3 then
  (if i.val = 0 then 4 else if i.val = 1 then 5 else 3)
  else if i.val = 3 then 1 else if i.val = 4 then 2 else 0
def right (i : D) : D := if i.val < 3 then
  (if i.val = 0 then 5 else if i.val = 1 then 3 else 4)
  else if i.val = 3 then 2 else if i.val = 4 then 0 else 1

def bonus (i : D) : ℤ := if i.val < 3 then 1 else 0
theorem different (i : D) : left i ≠ i ∧ right i ≠ i ∧ left i ≠ right i := by
  fin_cases i <;> decide
theorem relation (i : D) (p : V) :
    value (left i) p + value (right i) p = value i p - sgn i * bit p := by
  fin_cases i <;> simp [value,left,right,Z,sgn] <;> omega

theorem by_point (d : D) {p q : V} (a : height d p = height d q)
    (b : value (left d) p = value (left d) q) : p = q := by
  rcases p with ⟨i,j,c⟩
  rcases q with ⟨u,v,b'⟩
  fin_cases d <;> simp [height,sgn,left,value,X,Y,Z,bit] at a b ⊢ <;> omega

theorem lower_sum (m : p ∈ front s n {d}) :
    M s n d + 1 - bonus d ≤ value (left d) p + value (right d) p := by
  obtain ⟨_,g⟩ := past_active p m
  rw [relation]
  obtain ⟨q,mq,eq⟩ := peak_witness (value d) s n
  have a := g q mq
  have x := (side d p).2
  have y := (side d q).2
  unfold height sgn at a
  change value d q = M s n d at eq
  unfold bonus sgn
  split at a <;> split <;> omega

theorem layer_bound (one : sole s n d) :
    need s n + M s n d ≤ M s n (left d) + M s n (right d) + bonus d := by
  let u := M s n d + 1 - bonus d - M s n (right d)
  let v := M s n (left d)
  have sub (p : V) (mp : p ∈ front s n {d}) : value (left d) p ∈ Icc u v := by
    have hit := (past_active p mp).1
    have h := lower_sum mp
    have l : value (left d) p ≤ M s (n+1) (left d) := peak_lb _ hit
    have r : value (right d) p ≤ M s (n+1) (right d) := peak_lb _ hit
    have e := different d
    rw [stationary (fun a => e.1 (one.2 _ a))] at l
    rw [stationary (fun a => e.2.1 (one.2 _ a))] at r
    apply mem_Icc.mpr
    unfold u v
    omega
  have card : (front s n {d}).card ≤ (Icc u v).card := by
    refine card_le_card_of_injOn (value (left d)) sub ?_
    intro p mp q mq e
    obtain ⟨a,b⟩ := past_active p mp
    obtain ⟨c,g⟩ := past_active q mq
    exact by_point d (le_antisymm (past_max _ _ c g _ a) (past_max _ _ a b _ c)) e
  obtain ⟨p,hp,k⟩ := active_iff.mp one.1
  have b := mem_Icc.mp (sub p (mem_filter.mpr ⟨hp,d,mem_singleton.mpr rfl,k⟩))
  rw [Int.card_Icc] at card
  have cnt := need_bound s n
  rw [←sole_eq one] at cnt
  unfold u v at *
  omega

noncomputable def back (s : Strategy) (n : ℕ) (d : D) :=
  mass s n univ - M s n d - M s n (left d) - M s n (right d)

theorem six (f : D → ℤ) :
    ∑ i : D, f i = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 := by
  have e : (univ : Finset D) = {0,1,2,3,4,5} := by decide
  rw [e]
  simp [add_assoc]

theorem bonus_upper (s : Strategy) (n : ℕ) (d : D) :
    H s n d ≤ 2*M s n d + 1 - bonus d := by
  have h := upper s n d
  unfold bonus
  split at h <;> split <;> omega

theorem outside_control {t : ℕ} (tn : t ≤ n) (s : Strategy) (d : D) :
    0 ≤ back s n d ∧
    high s t ≤ H s t d + 2*(t:ℤ) + 2*back s n d + 2 - bonus d := by
  have bound (i : D) : H s t i ≤ 2*M s n i + 1 - bonus i := by
    have a := bonus_upper s t i
    have m : M s t i ≤ M s n i := peak_mono _ _ tn
    omega
  have b0 := bound 0
  have b1 := bound 1
  have b2 := bound 2
  have b3 := bound 3
  have b4 := bound 4
  have b5 := bound 5
  have n0 := nonneg s n 0
  have n1 := nonneg s n 1
  have n2 := nonneg s n 2
  have n3 := nonneg s n 3
  have n4 := nonneg s n 4
  have n5 := nonneg s n 5
  have lr := height_rate s t (left d)
  have rr := height_rate s t (right d)
  unfold back mass high
  rw [six,six]
  fin_cases d <;> simp [left,right,bonus] at * <;> omega

theorem lag (one : sole s n d) : H s n d + back s n d + 1 ≤ (n:ℤ) := by
  have b := layer_bound one
  have a := bonus_upper s n d
  unfold need at b
  unfold back
  omega

theorem only_mass (one : sole s n d) : need s n ≤ M s n d := by
  have e := lag one
  have g := (outside_control (t:=n) le_rfl s d).1
  by_cases hit : ∃ r, 0 ≤ r ∧ r < n ∧ ¬active s r d
  · obtain ⟨r,_,rn,h⟩ := hit
    have := missing_charge rn.le h one
    have := nonneg s r d
    omega
  · have run : ∀ i, 0 ≤ i → i < n → active s i d := by
      intro i a b
      exact of_not_not fun h => hit ⟨i,a,b,h⟩
    have h := height_run (Nat.zero_le n) run
    have z : H s 0 d = 0 := (peak_zero _ s).trans (origin_val d).2
    omega

theorem shape_cost {m : ℕ} (stop : Contained (play s m)) (one : sole s n d) :
    2 * need s n + 2 * M s n d + back s n d + 2 - bonus d ≤ (rim (burn s m)).card := by
  have a := final_cost stop one
  have b := layer_bound one
  unfold back
  omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- Early growth and a low pair -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

def opp (i : D) : D := ⟨(i.val+3)%6,by omega⟩
theorem opp_facts (i : D) : opp i ≠ i ∧ opp (opp i) = i := by
  fin_cases i <;> decide
theorem flip (i : D) (v : V) : value (opp i) v = -value i v := by
  fin_cases i <;> simp [opp,value]

def directions (v : V) := univ.filter fun i => 0 < height i v

theorem first_three (e : p ∈ nbrs origin) : (directions p).card = 3 := by
  simp [origin,nbrs] at e
  rcases e with rfl|rfl|rfl <;> decide

theorem first_five (e : p ∈ nbrs origin) (f : q ∈ nbrs origin) (ne : p ≠ q) :
    (directions p ∪ directions q).card = 5 := by
  simp [origin,nbrs] at e f
  rcases e with rfl|rfl|rfl <;> rcases f with rfl|rfl|rfl <;> first | contradiction | decide

theorem initial (s : Strategy) : 5 ≤ (moves s 0).card := by
  let A := nbrs origin \ walls s 1
  have many : 1 < A.card := by
    have x := card_le_card (show nbrs origin ⊆ A ∪ walls s 1 by
      intro p m
      by_cases h : p ∈ walls s 1
      · exact mem_union_right _ h
      · exact mem_union_left _ (mem_sdiff.mpr ⟨m,h⟩))
    have b := card_union_le A (walls s 1)
    rw [three] at x
    have := walls_card s 1
    omega
  have sub (v : V) (mv : v ∈ A) : directions v ⊆ moves s 0 := by
    obtain ⟨a,b⟩ := mem_sdiff.mp mv
    have h := (spread (origin_burn s 0) a).resolve_right b
    intro i g
    refine mem_filter.mpr ⟨mem_univ _,active_iff.mpr ⟨v,h,?_⟩⟩
    intro z mz
    rw [show z = origin from mem_singleton.mp mz,(origin_val i).2]
    exact (mem_filter.mp g).2
  obtain ⟨v,a,w,b,ne⟩ := one_lt_card.mp many
  have x := card_le_card (union_subset (sub v a) (sub w b))
  rw [first_five (mem_sdiff.mp a).1 (mem_sdiff.mp b).1 ne] at x
  exact x

theorem initial_credit (s : Strategy) (few : (univ \ S).card ≤ 2) :
    3 ≤ credit s 0 S := by
  have start : nbrs origin ⊆ front s 0 S ∪ seen s 0 := by
    intro p e
    rcases spread (origin_burn s 0) e with hit|guard
    · apply mem_union_left
      refine mem_filter.mpr ⟨hit,?_⟩
      by_contra no
      have sub : directions p ⊆ univ \ S := by
        intro i h
        refine mem_sdiff.mpr ⟨mem_univ _,fun m => no ⟨i,m,?_⟩⟩
        intro z mz
        rw [show z = origin from mem_singleton.mp mz,(origin_val i).2]
        exact (mem_filter.mp h).2
      have := card_le_card sub
      rw [first_three e] at this
      omega
    · exact mem_union_right _ (mem_inter.mpr
        ⟨mem_biUnion.mpr ⟨origin,origin_burn s 0,e⟩,guard⟩)
  have m : mass s 0 S = 0 := by
    apply sum_eq_zero
    intro i _
    exact (peak_zero _ s).trans (origin_val i).1
  have cnt := (card_le_card start).trans (card_union_le _ _)
  rw [three] at cnt
  unfold credit
  rw [m]
  omega

theorem opposite_capacity (d : D)
    (pair : ∀ i, active s n i → i = d ∨ i = opp d) :
    need s n ≤ M s n d + M s n (opp d) := by
  let S := (univ.erase d).erase (opp d)
  have few : (univ \ S).card ≤ 2 := by
    have sub : univ \ S ⊆ {d,opp d} := by
      intro i m
      simp [S] at m ⊢
      by_cases eq : i = opp d
      · exact Or.inr eq
      · exact Or.inl (m eq)
    have b := card_insert_le d ({opp d} : Finset D)
    have a := card_le_card sub
    rw [card_singleton] at b
    omega
  have c : 3 ≤ credit s n S := (initial_credit s few).trans (credit_mono s S (Nat.zero_le n))
  have none : front s n S = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro p mp
    obtain ⟨i,h,g⟩ := nonzero p mp
    obtain ⟨a,b⟩ := mem_erase.mp h
    exact (pair i g).elim (mem_erase.mp b).1 a
  have md : opp d ∈ (univ.erase d) := mem_erase.mpr ⟨(opp_facts d).1,mem_univ _⟩
  have eq : mass s n S = mass s n univ - M s n d - M s n (opp d) := by
    unfold S mass
    rw [sum_erase_eq_sub md,sum_erase_eq_sub (mem_univ d)]
  unfold credit at c
  rw [eq,none,card_empty] at c
  have := seen_le s n
  unfold need
  omega

def splitAt (s : Strategy) (n : ℕ) : Prop :=
  (moves s n).card = 3 ∧ ∃ d, active s n d ∧ active s n (opp d)

def reserve (s : Strategy) (n : ℕ) : Prop :=
  ∀ d, M s n d + M s n (opp d) + 2 ≤ need s n

theorem reserved (s : Strategy) (n : ℕ)
    (surplus : ∀ d, 2*(n:ℤ)+1 ≤ high s n - H s n d - H s n (opp d)) :
    reserve s n := by
  intro i
  have b0 := upper s n 0
  have b1 := upper s n 1
  have b2 := upper s n 2
  have b3 := upper s n 3
  have b4 := upper s n 4
  have b5 := upper s n 5
  have b := surplus i
  clear surplus
  unfold high at b
  unfold need mass
  rw [six] at b ⊢
  fin_cases i <;> simp [opp] at * <;> omega

theorem track_step (s : Strategy) (n : ℕ) (d : D)
    (many : 3 ≤ (moves s n).card) (h : ¬splitAt s n) :
    high s n - H s n d - H s n (opp d) + 2 ≤
      high s (n+1) - H s (n+1) d - H s (n+1) (opp d) := by
  rw [high_step]
  have a := height_change s n d
  have b := height_change s n (opp d)
  by_contra! wrong
  apply h
  refine ⟨by omega,d,?_,?_⟩ <;> unfold active <;> omega

theorem for_initial (s : Strategy) (n : ℕ) (many : ∀ i < n, 3 ≤ (moves s i).card)
    (none : ∀ i < n, ¬splitAt s i) : reserve s n := by
  by_cases zero : n = 0
  · subst n
    have mz (d : D) : M s 0 d = 0 := (peak_zero _ _).trans (origin_val d).1
    intro d
    unfold need mass
    rw [sum_eq_zero fun i _ => mz i,mz,mz]
    omega
  apply reserved
  intro d
  have aux (k : ℕ) (pos : 0 < k) (le : k ≤ n) :
      2*(k:ℤ)+1 ≤ high s k - H s k d - H s k (opp d) := by
    induction k,pos using Nat.le_induction with
    | base =>
      have z : high s 0 = 0 := sum_eq_zero fun i _ => (peak_zero _ s).trans (origin_val i).2
      have x := high_step s 0
      have a := height_rate s 1 d
      have b := height_rate s 1 (opp d)
      have c := initial s
      change 2*((1:ℕ):ℤ)+1 ≤ high s (0+1) - H s 1 d - H s 1 (opp d)
      omega
    | succ k _ ih =>
      have p := ih (by omega)
      have q := track_step s k d (many k le) (none k le)
      change 2*((k+1:ℕ):ℤ)+1 ≤ high s (k+1) - H s (k+1) d - H s (k+1) (opp d)
      omega
  exact aux n (by omega) le_rfl

theorem adjacent_rel (d : D) (v : V) :
    height (left d) v = height d v - 2*value (right d) v ∧
    height (right d) v = height d v - 2*value (left d) v := by
  have h := relation d v
  have e : sgn (left d) = -sgn d ∧ sgn (right d) = -sgn d := by
    fin_cases d <;> decide
  unfold height
  rw [e.1,e.2,neg_mul]
  omega

theorem adjacent_unique (d : D) (a : p ∈ front s n {d,left d})
    (b : q ∈ front s n {d,left d}) (e : value (right d) p = value (right d) q) : p=q := by
  have m (v : V) (h : v ∈ front s n {d,left d}) (w : V) (mw : w ∈ burn s (n+1)) :
      value (right d) v = value (right d) w → height (left d) w ≤ height (left d) v := by
    intro g
    obtain ⟨mv,i,hi,f⟩ := mem_filter.mp h
    have x := past_max s n mv f w mw
    simp only [mem_insert,mem_singleton] at hi
    rcases hi with rfl|rfl
    · rw [(adjacent_rel _ w).1,(adjacent_rel _ v).1,g]
      omega
    · exact x
  refine by_point (left d)
    (le_antisymm (m q b p (mem_filter.mp a).1 e.symm) (m p a q (mem_filter.mp b).1 e)) ?_
  have x : left (left d) = opp (right d) := by fin_cases d <;> decide
  rw [x,flip,flip,e]

theorem adjacent_blocked (d : D) (pair : ∀ i, active s n i → i=d ∨ i=left d)
    (safe : reserve s n) : False := by
  have eq : front s n {d,left d} = front s n univ := by
    apply restricted (subset_univ _)
    intro i _ a
    simpa using pair i a
  let k := right d
  have off : ¬ active s n k := by
    have a := different d
    exact fun h => (pair k h).elim a.2.1 a.2.2.symm
  have other : ¬active s n (opp k) := by
    have x : opp (right d) ≠ d ∧ opp (right d) ≠ left d := by fin_cases d <;> decide
    exact fun h => (pair _ h).elim x.1 x.2
  have card : (front s n {d,left d}).card ≤ (Icc (-M s n (opp k)) (M s n k)).card := by
    refine card_le_card_of_injOn (value k) ?_ (fun _ a _ b e => adjacent_unique d a b e)
    intro p mp
    have m := (mem_filter.mp mp).1
    have a : value k p ≤ M s (n+1) k := peak_lb _ m
    have b : value (opp k) p ≤ M s (n+1) (opp k) := peak_lb _ m
    rw [stationary off] at a
    rw [flip,stationary other] at b
    exact mem_Icc.mpr ⟨by omega,a⟩
  rw [eq,Int.card_Icc] at card
  have x := need_bound s n
  have y := safe k
  have z := nonneg s n k
  have w := nonneg s n (opp k)
  omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- Opposite pairs and the necessary split -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

variable {r : ℕ} {i j k : D}

theorem single_capacity (act : active s n d) (l0 : ¬active s n (left d))
    (r0 : ¬active s n (right d)) :
    ((front s n {d}).card : ℤ) + M s n d ≤ M s n (left d) + M s n (right d) + bonus d := by
  let u := M s n d + 1 - bonus d - M s n (right d)
  let v := M s n (left d)
  have sub (p : V) (mp : p ∈ front s n {d}) : value (left d) p ∈ Icc u v := by
    have hit := (past_active p mp).1
    have h := lower_sum mp
    have l : value (left d) p ≤ M s (n+1) (left d) := peak_lb _ hit
    have r : value (right d) p ≤ M s (n+1) (right d) := peak_lb _ hit
    rw [stationary l0] at l
    rw [stationary r0] at r
    apply mem_Icc.mpr
    unfold u v
    omega
  have card : (front s n {d}).card ≤ (Icc u v).card := by
    refine card_le_card_of_injOn (value (left d)) sub ?_
    intro p mp q mq e
    obtain ⟨a,b⟩ := past_active p mp
    obtain ⟨c,g⟩ := past_active q mq
    exact by_point d (le_antisymm (past_max _ _ c g _ a) (past_max _ _ a b _ c)) e
  obtain ⟨p,hp,k⟩ := active_iff.mp act
  have b := mem_Icc.mp (sub p (mem_filter.mpr ⟨hp,d,mem_singleton.mpr rfl,k⟩))
  rw [Int.card_Icc] at card
  unfold u v at *
  omega

theorem deletion (rn : r ≤ n) (kick : r=0 ∨ ∃ u, r=u+1 ∧ ¬active s u j) :
    3 + M s r j ≤ credit s n (univ.erase j) := by
  rcases kick with eq|⟨u,eq,h⟩
  · subst r
    rw [show M s 0 j = 0 from (peak_zero _ s).trans (origin_val j).1,add_zero]
    refine (initial_credit s ?_).trans (credit_mono s _ (Nat.zero_le n))
    have incl : (univ \ (univ.erase j)) ⊆ {j} := by
      intro i mi
      simpa using mi
    have := card_le_card incl
    rw [card_singleton] at this
    omega
  · refine le_trans ?_ (show credit s u (univ.erase j) ≤ credit s n (univ.erase j)
        from credit_mono s _ (by omega))
    unfold credit
    rw [inactive_eq h,eq,stationary h,show mass s u (univ.erase j) =
      mass s u univ - M s u j from sum_erase_eq_sub (mem_univ j)]
    have := global_bound s u
    omega

theorem last_charge (ne : i ≠ j) (pair : ∀ x, active s n x → x=i ∨ x=j)
    (rn : r ≤ n) (kick : r=0 ∨ ∃ u, r=u+1 ∧ ¬active s u j) :
    need s n + M s r j ≤ ((front s n {i}).card : ℤ) + M s n j := by
  have eq : front s n {i} = front s n (univ.erase j) := by
    apply restricted
    · exact singleton_subset_iff.mpr (mem_erase.mpr ⟨ne,mem_univ _⟩)
    intro v mv a
    exact mem_singleton.mpr ((pair v a).resolve_right (mem_erase.mp mv).1)
  have c := deletion rn kick
  unfold credit at c
  rw [←eq,show mass s n (univ.erase j) = mass s n univ - M s n j
    from sum_erase_eq_sub (mem_univ j)] at c
  have := seen_le s n
  unfold need
  omega

theorem drift (rn : r ≤ n) (run : ∀ k, r ≤ k → k < n → active s k i)
    (edge : ∀ v, height k v = height i v + 2*value j v) :
    H s n k ≤ H s n i + 2*M s r j := by
  have diff : H s r k ≤ H s r i + 2*M s r j := by
    apply peak_le
    intro v m
    have a : height i v ≤ H s r i := peak_lb _ m
    have b : value j v ≤ M s r j := peak_lb _ m
    rw [edge]
    omega
  have d : H s n k + r ≤ H s r k + n := by
    induction n,rn using Nat.le_induction with
    | base => exact le_rfl
    | succ n rn ih =>
      have a := height_change s n k
      have b := ih (fun u x y => run u x (by omega))
      change H s (n+1) k + r ≤ H s r k + ((n+1:ℕ):ℤ)
      omega
  have c := height_run rn run
  omega

theorem transverse (rn : r ≤ n) (run : ∀ a, r ≤ a → a < n → active s a i)
    (e : k = left i ∨ k = right i)
    (edge : ∀ v, height k v = height i v + 2*value j v) :
    M s n k + bonus i ≤ M s n i + M s r j + 1 := by
  have a := drift rn run edge
  have b := bonus_upper s n i
  have c := short_step s n k
  have sum : bonus i + bonus k = 1 := by
    rcases e with rfl|rfl <;> fin_cases i <;> decide
  change 2*M s n k - bonus k ≤ H s n k at c
  omega

theorem separated (ne : i ≠ j) (act : active s n i) (pair : ∀ x, active s n x → x=i ∨ x=j)
    (rn : r ≤ n) (kick : r=0 ∨ ∃ u, r=u+1 ∧ ¬active s u j)
    (run : ∀ k, r ≤ k → k < n → active s k i)
    (far : j = opp (left i) ∨ j = opp (right i)) (safe : reserve s n) : False := by
  have close : left i ≠ j ∧ right i ≠ j := by
    rcases far with rfl|rfl <;> fin_cases i <;> decide
  have x := different i
  have h := single_capacity act (fun a => (pair _ a).elim x.1 close.1)
      (fun a => (pair _ a).elim x.2.1 close.2)
  have g := last_charge ne pair rn kick
  rcases far with a|a
  · have b := transverse (k:=right i) (j:=j) rn run (Or.inr rfl) (by
      intro v
      rw [a,flip,(adjacent_rel i v).2]
      omega)
    have c := safe (left i)
    rw [←a] at c
    omega
  · have b := transverse (k:=left i) (j:=j) rn run (Or.inl rfl) (by
      intro v
      rw [a,flip,(adjacent_rel i v).1]
      omega)
    have c := safe (right i)
    rw [←a] at c
    omega

theorem positions (i j : D) (ne : i ≠ j) :
    j = opp i ∨ j = left i ∨ i = left j ∨
    (j = opp (left i) ∨ j = opp (right i)) ∧ (i = opp (left j) ∨ i = opp (right j)) := by
  fin_cases i <;> fin_cases j <;> first | contradiction | decide

theorem pair_blocked (ne : i ≠ j) (a : active s n i) (b : active s n j)
    (pair : ∀ x, active s n x → x=i ∨ x=j) (safe : reserve s n) : False := by
  classical
  have rev := fun x h => (pair x h).symm
  rcases positions i j ne with oppo|ccw|cw|⟨far,far'⟩
  · subst j
    have c := opposite_capacity i pair
    have z := safe i
    omega
  · subst j
    exact adjacent_blocked i pair safe
  · subst i
    exact adjacent_blocked j rev safe
  let P := fun r => r ≤ n ∧ ∀ k, r ≤ k → k < n → active s k i ∧ active s k j
  have ex : ∃ r, P r := ⟨n,le_rfl,fun _ x y => False.elim ((not_lt_of_ge x) y)⟩
  obtain ⟨r,hr,first⟩ : ∃ r, P r ∧ ∀ z < r, ¬P z :=
    ⟨Nat.find ex,Nat.find_spec ex,fun _ h => Nat.find_min ex h⟩
  have h₁ := separated ne a pair hr.1 (s:=s)
  have h₂ := separated ne.symm b rev hr.1 (s:=s)
  have ri := fun k u v => (hr.2 k u v).1
  have rj := fun k u v => (hr.2 k u v).2
  cases r with
  | zero => exact h₁ (Or.inl rfl) ri far safe
  | succ u =>
    by_cases x : active s u i
    · by_cases y : active s u j
      · refine first u (by omega) ⟨le_trans (Nat.le_succ u) hr.1,?_⟩
        intro k uk kn
        rcases uk.eq_or_lt with e|e
        · subst k
          exact ⟨x,y⟩
        · exact hr.2 k e kn
      · exact h₁ (Or.inr ⟨u,rfl,y⟩) ri far safe
    · exact h₂ (Or.inr ⟨u,rfl,x⟩) rj far' safe

theorem many_active (safe : reserve s n) : 3 ≤ (moves s n).card := by
  by_contra! small
  have two : 1 < (moves s n).card := by
    have a := safe 0
    have b := nonneg s n 0
    have c := nonneg s n (opp 0)
    have e := need_bound s n
    obtain ⟨p,m⟩ := card_pos.mp (show 0 < (front s n univ).card by omega)
    obtain ⟨d,_,h⟩ := nonzero p m
    by_contra off
    have one : sole s n d := by
      refine ⟨h,?_⟩
      intro i act
      by_contra ne
      exact off (one_lt_card.mpr ⟨i,mem_filter.mpr ⟨mem_univ _,act⟩,
        d,mem_filter.mpr ⟨mem_univ _,h⟩,ne⟩)
    have f := only_mass one
    have g := safe d
    have l := nonneg s n (opp d)
    omega
  have card : (moves s n).card = 2 := by omega
  obtain ⟨i,j,ne,eq⟩ := card_eq_two.mp card
  have iff (x : D) : active s n x ↔ x = i ∨ x = j := by
    have h : x ∈ moves s n ↔ active s n x := by simp [moves]
    rw [←h,eq]
    simp
  exact pair_blocked ne ((iff i).mpr (Or.inl rfl)) ((iff j).mpr (Or.inr rfl))
    (fun x h => (iff x).mp h) safe

theorem before_split (s : Strategy) (n : ℕ)
    (h : ∀ i < n, ¬splitAt s i) : 3 ≤ (moves s n).card := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    exact many_active (for_initial s n (fun i hi =>
      ih i hi (fun k hk => h k (lt_trans hk hi))) h)

theorem split_necessary {m : ℕ} (stop : Contained (play s m)) :
    ∃ n < m, splitAt s n := by
  by_contra! h
  have a := before_split s m h
  have none : moves s m = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro i hi
    exact quiet stop le_rfl i (mem_filter.mp hi).2
  rw [none,card_empty] at a
  omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- Opposite credit and finding an omitted axis -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

variable {a b q' : D} {t : ℕ}

theorem away_credit (s : Strategy) (d : D) (x : d ∈ S) (y : opp d ∈ S) :
    3 ≤ credit s 0 S := by
  have start : nbrs origin ⊆ front s 0 S ∪ seen s 0 := by
    intro p e
    rcases spread (origin_burn s 0) e with hit|guard
    · apply mem_union_left
      refine mem_filter.mpr ⟨hit,?_⟩
      have c : 0 < height d p ∨ 0 < height (opp d) p := by
        simp [origin,nbrs] at e
        rcases e with rfl|rfl|rfl <;> fin_cases d <;> decide
      rcases c with h|h
      · refine ⟨d,x,?_⟩
        intro z mz
        rw [show z=origin from mem_singleton.mp mz,(origin_val d).2]
        exact h
      · refine ⟨opp d,y,?_⟩
        intro z mz
        rw [show z=origin from mem_singleton.mp mz,(origin_val _).2]
        exact h
    · exact mem_union_right _ (mem_inter.mpr
        ⟨mem_biUnion.mpr ⟨origin,origin_burn s 0,e⟩,guard⟩)
  have m : mass s 0 S = 0 := by
    apply sum_eq_zero
    intro i _
    exact (peak_zero _ s).trans (origin_val i).1
  have cnt := (card_le_card start).trans (card_union_le _ _)
  rw [three] at cnt
  unfold credit
  rw [m]
  omega

def sides (a b c : D) :=
  (b = left a ∧ c = right a) ∨ (b = right a ∧ c = left a)

set_option maxRecDepth 4000 in
set_option maxHeartbeats 2000000 in
theorem silent_axis (split : splitAt s t) (act : active s t a) :
    ∃ b c, sides a b c ∧ ¬active s t c ∧ ¬active s t (opp c) := by
  classical
  obtain ⟨card,i,ai,oi⟩ := split
  have sub : {i,opp i} ⊆ moves s t := by
    intro v h
    simp only [mem_insert,mem_singleton] at h
    rcases h with rfl|rfl <;> simp [moves] <;> assumption
  have size := card_sdiff_add_card_eq_card sub
  have pair : ({i,opp i} : Finset D).card = 2 := by
    simp [(opp_facts i).1.symm]
  obtain ⟨w,ew⟩ := card_eq_one.mp (show (moves s t \ {i,opp i}).card = 1 by omega)
  have eq : moves s t = {w,i,opp i} := by
    have e := sdiff_union_of_subset sub
    rw [ew] at e
    rw [←e]
    ext z
    simp only [mem_union,mem_singleton,mem_insert]
  have covered (v : D) (h : active s t v) : v ∈ ({w,i,opp i} : Finset D) := by
    rw [←eq]
    exact mem_filter.mpr ⟨mem_univ _,h⟩
  have avail : ∀ a i w : D, a ∈ ({w,i,opp i} : Finset D) →
      (left a ∉ ({w,i,opp i} : Finset D) ∧ opp (left a) ∉ ({w,i,opp i} : Finset D)) ∨
      (right a ∉ ({w,i,opp i} : Finset D) ∧ opp (right a) ∉ ({w,i,opp i} : Finset D)) := by
    decide
  rcases avail a i w (covered a act) with ⟨x,y⟩|⟨x,y⟩
  · exact ⟨right a,left a,Or.inr ⟨rfl,rfl⟩,mt (covered _) x,mt (covered _) y⟩
  · exact ⟨left a,right a,Or.inl ⟨rfl,rfl⟩,mt (covered _) x,mt (covered _) y⟩

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- The axis estimate and a forced miss -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

variable {t m : ℕ}

/-- Prior to a split, every axis has at least one advance on a three-move turn. -/
theorem axis_present (threeMoves : (moves s n).card = 3) (clean : ¬splitAt s n)
    (d : D) : active s n d ∨ active s n (opp d) := by
  have small (i : D) : H s (n+1) i + H s (n+1) (opp i) ≤ H s n i + H s n (opp i) + 1 := by
    have a := height_change s n i
    have b := height_change s n (opp i)
    by_contra! bad
    exact clean ⟨threeMoves,i,by unfold active; omega,by unfold active; omega⟩
  have a := small 0
  have b := small 1
  have c := small 2
  have tot := high_step s n
  rw [threeMoves] at tot
  unfold high at tot
  rw [six,six] at tot
  unfold active
  fin_cases d <;> simp [opp] at * <;> omega

theorem axis_upper (s : Strategy) (d : D) (tn : t ≤ n) :
    high s t + H s t d + H s t (opp d) ≤ 4*H s t d + 4*back s n d + 2 := by
  have l : H s t (left d) ≤ H s t d + 2*M s n (opp (right d)) := by
    apply peak_le
    intro v hv
    have x : height d v ≤ H s t d := peak_lb _ hv
    have y : value (opp (right d)) v ≤ M s n (opp (right d)) :=
      peak_lb _ (burn_mono s tn hv)
    rw [flip] at y
    rw [(adjacent_rel d v).1]
    omega
  have r : H s t (right d) ≤ H s t d + 2*M s n (opp (left d)) := by
    apply peak_le
    intro v hv
    have x : height d v ≤ H s t d := peak_lb _ hv
    have y : value (opp (left d)) v ≤ M s n (opp (left d)) :=
      peak_lb _ (burn_mono s tn hv)
    rw [flip] at y
    rw [(adjacent_rel d v).2]
    omega
  have bound (i : D) : H s t i ≤ 2*M s n i + 1 - bonus i := by
    have a := bonus_upper s t i
    have b : M s t i ≤ M s n i := peak_mono _ _ tn
    omega
  have a := bound (opp d)
  have b := bound (opp (left d))
  have c := bound (opp (right d))
  unfold high back mass
  rw [six,six]
  fin_cases d <;> simp [left,right,opp,bonus] at * <;> omega

theorem force_miss (tn : t ≤ n) (one : sole s n d)
    (ok : 4*(t:ℤ) ≤ high s t + H s t d + H s t (opp d)) :
    ∃ r, t ≤ r ∧ r < n ∧ ¬active s r d := by
  by_contra! all
  have h := height_run tn all
  have l := lag one
  have u := axis_upper s d tn
  omega

theorem axis_cost (stop : Contained (play s m)) (tn : t ≤ n) (one : sole s n d)
    (ok : 4*(t:ℤ) ≤ high s t + H s t d + H s t (opp d)) :
    4 * need s n + t + 1 ≤ (rim (burn s m)).card := by
  obtain ⟨r,tr,rn,miss⟩ := force_miss tn one ok
  have c := missing_charge rn.le miss one
  have u := axis_upper s d tn
  have a := bonus_upper s t d
  have b : M s t d ≤ M s r d := peak_mono _ _ tr
  have k := shape_cost stop one
  omega

theorem first_split_exists (stop : Contained (play s m)) :
    ∃ t, splitAt s t ∧ ∀ k < t, ¬splitAt s k := by
  classical
  have ex : ∃ t, splitAt s t := by
    obtain ⟨t,_,h⟩ := split_necessary stop
    exact ⟨t,h⟩
  exact ⟨Nat.find ex,Nat.find_spec ex,fun _ hk => Nat.find_min ex hk⟩

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- The first two turns and the cost of the first split -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

def shell := (nbrs origin).biUnion nbrs \ {origin}

theorem shell_front (s : Strategy) : front s 1 univ ⊆ shell := by
  intro v mv
  obtain ⟨hv,i,_,a⟩ := mem_filter.mp mv
  have h : v ∉ burn s 1 := fun h => (lt_irrefl _) (a v h)
  refine mem_sdiff.mpr ⟨?_,fun m => h (burn_mono s (Nat.zero_le 1) m)⟩
  rw [burn_step s 1] at hv
  obtain ⟨x,m,e⟩ := mem_biUnion.mp (mem_sdiff.mp ((mem_union.mp hv).resolve_left h)).1
  rw [burn_step s 0] at m
  rcases mem_union.mp m with old|new
  · exact False.elim (h ((spread old e).resolve_right (fun w =>
      disjoint_left.mp (burn_free s 2) (mem_filter.mp mv).1 (walls_mono s (by decide : 1 ≤ 2) w))))
  · obtain ⟨z,mz,hz⟩ := mem_biUnion.mp (mem_sdiff.mp new).1
    rw [show z=origin from mem_singleton.mp mz] at hz
    exact mem_biUnion.mpr ⟨x,hz,e⟩

def outer (p : V) := univ.filter (fun d : D => 2 ≤ height d p)

set_option maxHeartbeats 3000000 in
set_option maxRecDepth 8000 in
theorem shell_four : ∀ f ∈ shell.powersetCard 3, 4 ≤ (f.biUnion outer).card := by
  decide

theorem first_high (s : Strategy) : 5 ≤ high s 1 := by
  have a : high s 0 = 0 := sum_eq_zero fun i _ => (peak_zero _ s).trans (origin_val i).2
  have b := high_step s 0
  have c := initial s
  change high s 1 = _ at b
  omega

theorem second_high (s : Strategy) : 9 ≤ high s 2 := by
  have hi := first_high s
  have first : 2 ≤ mass s 1 univ := by
    have pos (i : D) (h : bonus i = 1) : H s 1 i ≤ M s 1 i := by
      have u := bonus_upper s 1 i
      have v := height_rate s 1 i
      have w := nonneg s 1 i
      omega
    have a0 := pos 0 (by decide)
    have a1 := pos 1 (by decide)
    have a2 := pos 2 (by decide)
    have h0 := height_rate s 1 3
    have h1 := height_rate s 1 4
    have h2 := height_rate s 1 5
    have n0 := nonneg s 1 3
    have n1 := nonneg s 1 4
    have n2 := nonneg s 1 5
    unfold mass
    unfold high at hi
    rw [six] at hi ⊢
    omega
  have lower := need_bound s 1
  unfold need at lower
  obtain ⟨f,mf,card⟩ := exists_subset_card_eq (show 3 ≤ (front s 1 univ).card by omega)
  have sub : f.biUnion outer ⊆ moves s 1 := by
    intro i h
    obtain ⟨v,m,a⟩ := mem_biUnion.mp h
    have b := (mem_filter.mp a).2
    have u := height_rate s 1 i
    have c : height i v ≤ H s (1+1) i := peak_lb _ (mem_filter.mp (mf m)).1
    exact mem_filter.mpr ⟨mem_univ _,by unfold active; omega⟩
  have four := (shell_four f (mem_powersetCard.mpr ⟨mf.trans (shell_front s),card⟩)).trans
    (card_le_card sub)
  have h := high_step s 1
  change high s 2 = _ at h
  omega

theorem two_block (a : ¬active s n d) (b : ¬active s n (opp d)) :
    H s n d + H s n (opp d) + 3 ≤ 2*(n:ℤ) := by
  have empty : front s n {d,opp d} = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro p m
    obtain ⟨i,e,h⟩ := nonzero p m
    simp only [mem_insert,mem_singleton] at e
    rcases e with rfl|rfl <;> contradiction
  have x := (away_credit s d (S:={d,opp d}) (by simp) (by simp)).trans
      (credit_mono s _ (Nat.zero_le n))
  have y := seen_le s n
  have z := bonus_upper s n d
  have w := bonus_upper s n (opp d)
  have sum : bonus d + bonus (opp d) = 1 := by fin_cases d <;> decide
  change 3 ≤ credit s n {d,opp d} at x
  unfold credit mass at x
  simp [empty,(opp_facts d).1.symm] at x
  omega

theorem opening_width (s : Strategy) (d : D) (n : ℕ) (small : n < 3) :
    (n:ℤ)+1 ≤ H s (n+1) d + H s (n+1) (opp d) := by
  suffices aux : ∀ k : ℕ, k ≤ 3 → (k:ℤ) ≤ H s k d + H s k (opp d) by
    simpa using aux (n+1) (by omega)
  intro k hk
  induction k with
  | zero =>
    have z (i : D) : H s 0 i = 0 := (peak_zero _ s).trans (origin_val i).2
    rw [z,z]
    decide
  | succ k ih =>
    have h := ih (by omega)
    have l : H s k d ≤ H s (k+1) d := peak_mono _ _ (Nat.le_succ k)
    have r : H s k (opp d) ≤ H s (k+1) (opp d) := peak_mono _ _ (Nat.le_succ k)
    by_contra! bad
    have v := two_block (s:=s) (n:=k) (d:=d) (by unfold active; omega) (by unfold active; omega)
    omega

theorem split_late (sp : splitAt s n) : 3 ≤ n := by
  obtain ⟨a,b,c⟩ := sp.2
  obtain ⟨_,j,_,x,y⟩ := silent_axis sp b
  have z := two_block x y
  by_contra! e
  cases n with
  | zero =>
    have := initial s
    have := sp.1
    omega
  | succ n =>
    have := opening_width s j n (by omega)
    omega

theorem strong_reserve (s : Strategy) (d : D) (t : ℕ) (start : 2 ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) :
    4*(t:ℤ)+3 ≤ high s t + H s t d + H s t (opp d) := by
  induction t,start using Nat.le_induction with
  | base =>
    have a := second_high s
    have b := opening_width s d 1 (by decide)
    change ((1:ℕ):ℤ)+1 ≤ H s 2 d + H s 2 (opp d) at b
    omega
  | succ k hk ih =>
    have a := ih (fun i h => prior i (by omega))
    have b := before_split s k (fun i h => prior i (by omega))
    have x : H s k d ≤ H s (k+1) d := peak_mono _ _ (Nat.le_succ k)
    have y : H s k (opp d) ≤ H s (k+1) (opp d) := peak_mono _ _ (Nat.le_succ k)
    rw [high_step]
    by_cases eq : (moves s k).card = 3
    · have c := axis_present eq (prior k (by omega)) d
      unfold active at c
      omega
    · omega

variable {m t : ℕ}

theorem two_or_more (large : 2*(n:ℤ) ≤ high s n)
    (ok : ∀ i, 4*(n:ℤ) ≤ high s n + H s n i + H s n (opp i)) : 2 ≤ (moves s n).card := by
  have total := total_bound s n
  have b := need_bound s n
  unfold need at b
  obtain ⟨p,mp⟩ := card_pos.mp (show 0 < (front s n univ).card by omega)
  obtain ⟨i,_,a⟩ := nonzero p mp
  by_contra! bad
  have single : sole s n i := by
    refine ⟨a,?_⟩
    intro j act
    by_contra ne
    have more : 1 < (moves s n).card := one_lt_card.mpr
      ⟨j,mem_filter.mpr ⟨mem_univ _,act⟩,i,mem_filter.mpr ⟨mem_univ _,a⟩,ne⟩
    omega
  obtain ⟨r,lo,hi,_⟩ := force_miss le_rfl single (ok i)
  omega

theorem after_split (stop : Contained (play s m)) (sp : splitAt s t)
    (prior : ∀ k < t, ¬splitAt s k) :
    ∃ n d, t+2 ≤ n ∧ sole s n d ∧
      4*((t+2:ℕ):ℤ) ≤ high s (t+2) + H s (t+2) d + H s (t+2) (opp d) ∧
      (high s t - 2*(t:ℤ) + 3)/2 ≤ need s n := by
  have t3 := split_late sp
  have run := over_span (s:=s) (t:=2) (n:=t) (by omega) 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  have hi := second_high s
  have hh := high_step s t
  rw [sp.1] at hh
  have keep (i : D) (k : ℕ) (le : t ≤ k) :
      4*(t:ℤ)+3 ≤ high s t + H s k i + H s k (opp i) := by
    have a := strong_reserve s i t (by omega) prior
    have x : H s t i ≤ H s k i := peak_mono _ _ le
    have y : H s t (opp i) ≤ H s k (opp i) := peak_mono _ _ le
    omega
  have two := two_or_more (s:=s) (n:=t+1) (by omega) (by
    intro i
    have := keep i (t+1) (by omega)
    omega)
  have step2 : high s (t+2) = high s (t+1) + (moves s (t+1)).card := high_step s (t+1)
  obtain ⟨n,tn,g,d,one⟩ := find_one (s:=s) (t:=t+2) stop (by omega)
  have a := keep d (t+2) (by omega)
  have total := total_bound s n
  refine ⟨n,d,tn,one,by omega,?_⟩
  unfold need
  omega

theorem split_bound (stop : Contained (play s m)) (sp : splitAt s t)
    (prior : ∀ k < t, ¬splitAt s k) :
    4*((high s t - 2*(t:ℤ) + 3)/2) + t + 3 ≤ (rim (burn s m)).card := by
  obtain ⟨n,d,tn,one,ok,lower⟩ := after_split stop sp prior
  have bound := axis_cost stop tn one ok
  omega

theorem unconditional22 (stop : Contained (play s m)) : 22 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have t3 := split_late sp
  have run := over_span (s:=s) (t:=2) (n:=t) (by omega) 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  have hi := second_high s
  have floor := split_bound stop sp prior
  omega

theorem conditional891 (stop : Contained (play s m))
    (noSplit : ∀ i < 260, ¬splitAt s i)
    (early : 243 ≤ high s 64) : 891 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have lower : 260 ≤ t := le_of_not_gt (fun a => noSplit t a sp)
  have run := over_span (s:=s) (t:=64) (n:=t) (by omega) 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  have floor := split_bound stop sp prior
  omega

theorem time891 (stop : Contained (play s m))
    (noSplit : ∀ i < 260, ¬splitAt s i) (early : 243 ≤ high s 64) :
    891 ≤ m :=
  (conditional891 stop noSplit early).trans ((card_le_card (rim_walls stop)).trans (walls_card s m))

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

/- A long consecutive run bracketing the singleton -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

variable {m t : ℕ}

/-- The same direction keeps moving for a long interval on both sides
of a singleton. Other directions may move as well during the interval. -/
theorem long_interval (stop : Contained (play s m)) (one : sole s n d)
    (tn : t ≤ n) (ok : 4*(t:ℤ) ≤ high s t + H s t d + H s t (opp d)) :
    ∃ u l : ℕ, t < u ∧ u ≤ n ∧ n ≤ l ∧ l ≤ m ∧
      2*need s n - 1 ≤ (n:ℤ) - u ∧ 2*need s n - 1 ≤ (l:ℤ) - n ∧
      ∀ i, u ≤ i → i < l → active s i d := by
  classical
  have ex : ∃ k, n ≤ k ∧ ¬active s k d :=
    ⟨m+n,by omega,quiet stop (by omega) d⟩
  let l := Nat.find ex
  obtain ⟨nl,off⟩ : n ≤ l ∧ ¬active s l d := Nat.find_spec ex
  have run (k : ℕ) (h : n ≤ k) (g : k < l) : active s k d := by
    by_contra a
    exact Nat.find_min ex g ⟨h,a⟩
  have cost := run_growth nl run
  have none : front s l {d} = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro p hp
    obtain ⟨mb,g⟩ := past_active p hp
    exact off (active_iff.mpr ⟨p,mb,g⟩)
  have a : credit s n {d} ≤ credit s l {d} := credit_mono s _ nl
  unfold credit at a
  rw [sole_eq one,none,card_empty,show mass s n {d} = M s n d by simp [mass],
    show mass s l {d} = M s l d by simp [mass]] at a
  have b := global_bound s n
  have c := seen_le s l
  have nm : n ≤ m := le_of_not_gt fun e => quiet stop e.le d one.1
  have lm : l ≤ m := Nat.find_min' ex ⟨nm,quiet stop le_rfl d⟩
  have rightSide : 2*need s n - 1 ≤ (l:ℤ) - n := by unfold need; omega
  let P (u : ℕ) := t ≤ u ∧ u ≤ n ∧ ∀ k, u ≤ k → k < n → active s k d
  have ex2 : ∃ u, P u :=
    ⟨n,tn,le_rfl,fun _ e f => False.elim (not_lt_of_ge e f)⟩
  let u := Nat.find ex2
  obtain ⟨tu,un,run2⟩ : P u := Nat.find_spec ex2
  obtain ⟨j,tj,jn,offj⟩ := force_miss tn one ok
  have lt : t < u := by
    by_contra! le
    exact offj (run2 j (le.trans tj) jn)
  have prior : ¬active s (u-1) d := by
    intro onStep
    apply Nat.find_min ex2 (show u-1 < u by omega)
    refine ⟨by omega,by omega,?_⟩
    intro i h g
    rcases h.eq_or_lt with rfl|h'
    · exact onStep
    · exact run2 i (by omega) g
  have miss := missing_charge (show u-1 ≤ n by omega) prior one
  have eq := stationary prior
  rw [Nat.sub_add_cancel (by omega : 1 ≤ u)] at eq
  have h := height_run un run2
  have up := bonus_upper s u d
  have low := short_step s n d
  change 2*M s n d - bonus d ≤ H s n d at low
  refine ⟨u,l,lt,un,nl,lm,by omega,rightSide,?_⟩
  intro i ui il
  rcases lt_or_ge i n with h'|h'
  · exact run2 i ui h'
  · exact run i h' il

theorem split_run (stop : Contained (play s m)) (sp : splitAt s t)
    (prior : ∀ k < t, ¬splitAt s k) :
    ∃ d n u l, t+2 < u ∧ u ≤ n ∧ n ≤ l ∧ l ≤ m ∧ sole s n d ∧
      2*((high s t - 2*(t:ℤ) + 3)/2) - 1 ≤ (n:ℤ) - u ∧ 2*((high s t - 2*(t:ℤ) + 3)/2) - 1 ≤ (l:ℤ) - n ∧
      ∀ i, u ≤ i → i < l → active s i d := by
  obtain ⟨n,d,tn,one,ok,lower⟩ := after_split stop sp prior
  obtain ⟨u,l,tu,un,nl,lm,leftSide,rightSide,all⟩ :=
    long_interval stop one tn ok
  exact ⟨d,n,u,l,tu,un,nl,lm,one,by omega,by omega,all⟩

theorem conditional626 (stop : Contained (play s m))
    (noSplit : ∀ i < 260, ¬splitAt s i)
    (early : 243 ≤ high s 64) :
    ∃ d n u l, 263 ≤ u ∧ u+313 ≤ n ∧ n+313 ≤ l ∧ l ≤ m ∧ sole s n d ∧
      ∀ i, u ≤ i → i < l → active s i d := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have lower : 260 ≤ t := le_of_not_gt (fun a => noSplit t a sp)
  have run := over_span (s:=s) (t:=64) (n:=t) (by omega) 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  obtain ⟨d,n,u,l,tu,un,nl,lm,one,leftSide,rightSide,all⟩ := split_run stop sp prior
  exact ⟨d,n,u,l,by omega,by omega,by omega,lm,one,all⟩

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n : ℕ} {p q y : V} {d : D} {S : Finset D}

theorem no_split_unbounded (s : Strategy) (h : ∀ i, ¬splitAt s i) (n : ℕ) :
    ∃ t, n < (play s t).1.card := by
  have cnt (k : ℕ) : k < (burn s k).card := by
    induction k with
    | zero => exact card_pos.mpr ⟨_,origin_burn s 0⟩
    | succ k ih =>
      have never : ¬ Contained (play s (k+1)) := by
        intro e
        obtain ⟨i,_,a⟩ := split_necessary e
        exact h i a
      exact lt_of_le_of_lt (show k+1 ≤ (burn s k).card from ih) (strict_growth never)
  exact ⟨n,cnt n⟩

theorem time22 {m : ℕ} (stop : Contained (play s m)) : 22 ≤ m :=
  (unconditional22 stop).trans ((card_le_card (rim_walls stop)).trans (walls_card s m))

/-- A finite prefix free of splits already forces a lower bound on the cost
of any later containment. No hypothesis on the heights is required. -/
theorem prefix_cost {m k : ℕ} (stop : Contained (play s m))
    (clean : ∀ i < k, ¬splitAt s i) :
    4*(((k:ℤ)+6)/2) + k + 3 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have lower : k ≤ t := le_of_not_gt (fun a => clean t a sp)
  have t3 := split_late sp
  have run := over_span (s:=s) (t:=2) (n:=t) (by omega) 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  have hi := second_high s
  have floor := split_bound stop sp prior
  omega

theorem conditional795 {m : ℕ} (stop : Contained (play s m))
    (clean : ∀ i < 260, ¬splitAt s i) : 795 ≤ (rim (burn s m)).card := by
  have bound := prefix_cost stop clean
  omega

end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.award_sum
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.advance
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.credit_mono
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.global_bound
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.missing_charge
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.final_cost
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.find_one
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.layer_bound
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.before_split
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_necessary
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.no_split_unbounded
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.axis_upper
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.force_miss
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.axis_cost
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.shell_four
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.second_high
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_late
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.strong_reserve
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_bound
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.unconditional22
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.conditional891
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.time891
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.time22
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.prefix_cost
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.conditional795
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.long_interval
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_run
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.conditional626
```
