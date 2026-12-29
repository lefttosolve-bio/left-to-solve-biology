# Closing a fire front against its own earlier path

Partial Lean result for [one firefighter per turn on the honeycomb](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) by jamesl34j with Codex (GPT-6).

**A finite observation suffices to turn certain narrow waves into actual containment.** We give an explicit one-protection strategy and verify it in Lean. No hypothesis on speed of travel, shape of the existing protections or future behavior is needed. We have not shown that a legal prefix with this observation exists. The unrestricted problem remains open.

## A two-sided test

Write A(x,y) and B(x,y) for integer coordinates at colors ε=0,1. The neighbors of A(x,y) are B(x,y), B(x,y+1), B(x+1,y+1). Using [PR #346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346) coordinates, x is the first coordinate and y is the sum of the first two. In the [PR #81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81) game with arbitrary offsets u,v these sites are (u−x,v+x−y,ε). For a site let D=x+y−ε.

Fix a positive turn T. Sites first burning on T are called fresh. Sites burning through T−1 are called old. Choose integers h≥d≥0.

* A(0,h) is fresh.
* All old sites have x≤0 and x−y≤−d.
* The entire fresh wave consists of A sites on two segments, x=0 with 0≤y≤h, or x−y=−d with x≤0 and y≥0. Either segment may have gaps.
* Some old site has D≤−8(h+2)−3d.

**Then the fire can be contained.** This is `cap_adjacent`, with w=h+2 and t=T−1. It covers a wave on two adjacent advancing facets. If only the sites setting new height records are known to satisfy the test, it does not follow that the other sites are harmless. The condition concerns every fresh site.

With d=0 and the fresh wave on x=0, a still simpler test is available below. In that case we can entirely drop the inequality on x−y for the old sites.

## More general waves

The theorem `cap_rows` allows any integer R≥0 and h≥0. Keep A(0,h) fresh and require x≤0 on all old sites. Ask for an old site with D≤−8(h+2)−3R. Instead of the two segments, require the following.

* Every fresh site is A(x,y) with −R≤x≤0 and 0≤y≤h.
* Only the tip A(0,h) may be fresh at y=h.
* For each fresh A(x,y), every old A(z,y) at the same level has z≤x.

The conclusion is again containment. For the previous test use R=d. The old inequalities immediately give the third condition on each of the two segments. The condition on D measures depth of the old cluster behind the wave. For example, if the entire old cluster is in 0≤y≤h, it suffices to find a single old vertex with x≤−9h−16−3R.

These are finite tests on a play. In a negative instance they can never occur, even once. In particular any sufficiently deep escape along a strip must evade these tests without exception.

## Strategy

The four legs follow the spiral construction of [Dean et al., Section 2.4](https://arxiv.org/abs/2010.05060) and [our earlier strip work](https://github.com/jamesl34j/left-to-solve-biology/tree/6f52488e5b43c2b2b0914abad7138bb7713389d1/research/hexagonal-grid-firefighter-one-per-turn). The new ingredient is to close the spiral against **earlier burned sites**. A path of first arrivals after T cannot pass through any of those sites. Its successive burn times must increase from T onward. This eliminates any need for previously prepared straight walls.

Put w=h+2. On the first two turns after T request B(0,h+1) and A(1,h+1). Starting there run the following legs. For each row let (a,b) be the preceding endpoint. Take i in order from 1 through the listed length and request the two protections in order. A redundant or illegal request has no effect in this game.

| First site | Second site | Length |
| --- | --- | --- |
| B(a+i,b+1−i) | A(a+i,b−i) | w−1 |
| B(a+1−i,b+2−2i) | A(a−i,b−2i) | w |
| B(a+1−2i,b+1−i) | A(a−2i,b−i) | 2w+R |
| B(a+1−i,b+i) | A(a−i,b+i) | continue indefinitely |

The first three legs end at (w,0), (0,−2w), (−4w−2R,−4w−R). The indefinitely extended fourth leg forces a finite stopping time.

Four functions change by at most one across any edge. They are 2x−ε, 2(x−y)+ε, −2y+ε and −2x+ε−2R. Each starts nonpositive on every fresh site. On each leg the corresponding function at the requested guard equals the number of turns since T. The first guard can be placed immediately and the second is in time by the first function. This proves no new arrival can beat a required guard. Four local linear inequalities exclude exits across the spiral.

## A discrete crossing argument

How can an arbitrary, winding old path replace a straight protected wall? In the brick coordinates (x,z) with z=2y−ε, every step going up one level in z changes x by zero or one.

Take a walk from B(0,h+1) through A(0,h) and its old predecessor, continuing through old sites to the deep site. For a vertex q count signed passages of this walk between levels z(q) and z(q)+1, to the right of q. Count upward crossings positively and downward ones negatively, using the x of the lower endpoint to decide which crossings count. Denote this number by C(q).

For a step p to q going up one level, disjoint from the walk, C(q)−C(p) equals the number of starting endpoints at q's level strictly to its right minus the number of ending endpoints there strictly to its right. This is the telescoping identity in `Screen`. An upward walk edge changes x by at most one, so it cannot switch sides relative to the step without sharing a vertex. Reversal treats downward edges.

No deep endpoint can contribute inside the lower bound on D. The starting endpoint contributes exactly the change of the indicator of being above it, counting a vertex at the same level as above only when x<0. The first guard and the right side of the spiral enforce this convention. The signed count and the indicator both vanish at the fresh sites. They remain equal at every subsequent first arrival. The step leaving A(0,h) is checked directly because that site itself is on the walk.

Above the entire finite walk C is zero while the indicator is one. New arrivals consequently have bounded height. Combined with the four inequalities this puts the whole subsequent fire in a finite set. Strict growth until containment proves the claim. All of the separation argument is discrete.

## Verification

The single standalone Lean block below reuses the game definitions of PR #81 and elementary preliminary lemmas from [PR #1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281). Compile in the project's pinned Lean and Mathlib 4.33.1 environment with autoImplicit and relaxedAutoImplicit disabled and warnings treated as errors. The two axiom reports use only propext, Classical.choice and Quot.sound.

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
Honeycomb firefighter. Spiral conversion from a fresh wave.
Game definitions from PR 81 (gabriellignelli). No conjecture imported.
Standalone proof of a sufficient condition, no claim about its attainability.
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

end Bio.hexagonal_grid_firefighter_one_per_turn

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Curl
open Finset
abbrev O := ℤ × ℤ
def A (o : O) (x y : ℤ) : V := (o.1 - x, o.2 + x - y, 0)
def B (o : O) (x y : ℤ) : V := (o.1 - x, o.2 + x - y, 1)
def ex (o : O) (v : V) := o.1 - v.1
def sy (o : O) (v : V) := o.2 + ex o v - v.2.1
variable {o : O} {x y : ℤ} {u v : V}
@[simp] lemma exA (o : O) (x y : ℤ) : ex o (A o x y) = x := by simp [ex,A]
@[simp] lemma exB (o : O) (x y : ℤ) : ex o (B o x y) = x := by simp [ex,B]
@[simp] lemma syA (o : O) (x y : ℤ) : sy o (A o x y) = y := by simp [sy,A,ex]
@[simp] lemma syB (o : O) (x y : ℤ) : sy o (B o x y) = y := by simp [sy,B,ex]
@[simp] lemma bitA (o : O) (x y : ℤ) : bit (A o x y) = 0 := rfl
@[simp] lemma bitB (o : O) (x y : ℤ) : bit (B o x y) = 1 := rfl
lemma types (o : O) (v : V) : v = A o (ex o v) (sy o v) ∨ v = B o (ex o v) (sy o v) := by
  rcases v with ⟨a,b,c⟩
  fin_cases c <;> simp [ex,sy,A,B]
lemma atA (h : u ∈ nbrs (A o x y)) :
    u = B o x y ∨ u = B o x (y+1) ∨ u = B o (x+1) (y+1) := by
  simp [A,B,nbrs] at *
  rcases h with rfl|rfl|rfl <;> simp <;> omega
lemma atB (h : u ∈ nbrs (B o x y)) :
    u = A o x y ∨ u = A o x (y-1) ∨ u = A o (x-1) (y-1) := by
  simp [A,B,nbrs] at *
  rcases h with rfl|rfl|rfl <;> simp <;> omega

def clock (o : O) (R t : ℤ) (v : V) : Prop :=
  2 * ex o v - bit v ≤ t ∧
  2 * (ex o v - sy o v) + bit v ≤ t ∧
  -2 * sy o v + bit v ≤ t ∧
  -2 * ex o v + bit v - 2*R ≤ t

def bounds (o : O) (w R : ℤ) (v : V) : Prop :=
  ex o v + sy o v - bit v < w ∧
  0 < sy o v - 2 * ex o v + 2*w ∧
  0 < 2 * sy o v - ex o v - bit v + 4*w ∧
  0 < ex o v + sy o v - bit v + 8*w + 3*R

def weak (o : O) (w R : ℤ) (v : V) : Prop :=
  ex o v + sy o v - bit v ≤ w ∧
  0 ≤ sy o v - 2 * ex o v + 2*w ∧
  0 ≤ 2 * sy o v - ex o v - bit v + 4*w ∧
  0 ≤ ex o v + sy o v - bit v + 8*w + 3*R

variable {w R j : ℤ}

lemma slope (a : clock o R j u) (b : bounds o w R u) (e : v ∈ nbrs u) :
    clock o R (j+1) v ∧ weak o w R v := by
  rcases types o u with h|h <;> rw [h] at a b e
  · rcases atA e with rfl|rfl|rfl <;>
      simp only [clock,bounds,weak,exA,syA,bitA,exB,syB,bitB] at a b ⊢ <;> omega
  · rcases atB e with rfl|rfl|rfl <;>
      simp only [clock,bounds,weak,exA,syA,bitA,exB,syB,bitB] at a b ⊢ <;> omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Curl


namespace Bio.hexagonal_grid_firefighter_one_per_turn.Curl
open Finset
variable {o : O} {x y w R j : ℤ} {u v : V}
def site (o : O) (w R r : ℤ) : V :=
  let k := r / 2
  if r = 1 then B o 0 (w-1) else
  if r % 2 = 0 then
    if r ≤ 2*w then A o k (w-k) else
    if r ≤ 4*w then A o (2*w-k) (2*w-2*k) else
    if r ≤ 8*w+2*R then A o (4*w-2*k) (-k) else
    A o (-k-R) (k-8*w-2*R)
  else
    if r ≤ 2*w then B o (k+1) (w-k) else
    if r ≤ 4*w then B o (2*w-k) (2*w-2*k) else
    if r ≤ 8*w+2*R then B o (4*w-2*k-1) (-k) else
    B o (-k-R) (k-8*w-2*R+1)

def avoid (o : O) (w R j : ℤ) (v : V) : Prop :=
  ∀ r : ℤ, 1 ≤ r → r ≤ j → v ≠ site o w R r

set_option maxHeartbeats 2000000 in
lemma strictA (hw : 2 ≤ w) (_hr : 0 ≤ R)
    (a : clock o R j (A o x y)) (b : weak o w R (A o x y))
    (h : 1 ≤ x ∨ x+y < w)
    (d : avoid o w R j (A o x y)) : bounds o w R (A o x y) := by
  simp only [clock,weak,bounds,exA,syA,bitA] at a b ⊢
  refine ⟨?_,?_,?_,?_⟩ <;> by_contra bad
  · apply d (2*x) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega
  · apply d (2*(x-y)) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega
  · apply d (-2*y) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega
  · apply d (-2*x-2*R) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega

set_option maxHeartbeats 2000000 in
lemma strictB (hw : 2 ≤ w) (_hr : 0 ≤ R)
    (a : clock o R j (B o x y)) (b : weak o w R (B o x y))
    (h : 2 ≤ x ∨ x+y-1 < w)
    (d : avoid o w R j (B o x y)) : bounds o w R (B o x y) := by
  simp only [clock,weak,bounds,exB,syB,bitB] at a b ⊢
  refine ⟨?_,?_,?_,?_⟩ <;> by_contra bad
  · apply d (2*x-1) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega
  · apply d (2*(x-y)+1) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega
  · apply d (-2*y+1) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega
  · apply d (-2*x+1-2*R) (by omega) (by omega)
    unfold site
    split_ifs <;> first | omega | congr 1 <;> omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Curl


namespace Bio.hexagonal_grid_firefighter_one_per_turn.Curl
open Finset
variable {o : O} {x y w R j : ℤ} {u v : V}
variable {s : Strategy} {n t : ℕ}

def fresh (s : Strategy) (t : ℕ) (v : V) :=
  v ∈ burn s (t+1) ∧ v ∉ burn s t

def turn (s : Strategy) (t : ℕ) (o : O) (w R : ℤ) : Strategy :=
  fun k a b => if k ≤ t then s k a b else site o w R (k - (t:ℤ))

lemma copy (s : Strategy) (o : O) (w R : ℤ) (tn : n ≤ t+1) :
    play (turn s t o w R) n = play s n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [play,play,ih (by omega)]
    simp only [step,turn,if_pos (show n ≤ t by omega)]

lemma prior (a : fresh s (t+1) v) :
    ∃ u, fresh s t u ∧ v ∈ nbrs u := by
  obtain ⟨h,nv⟩ := a
  rw [burn_step] at h
  obtain ⟨m,nw⟩ := mem_sdiff.mp ((mem_union.mp h).resolve_left nv)
  obtain ⟨u,mm,e⟩ := mem_biUnion.mp m
  refine ⟨u,⟨mm,?_⟩,e⟩
  intro oldu
  exact nw (walls_mono s (Nat.le_succ _) ((spread oldu e).resolve_left nv))

lemma prior_miss (a : fresh s n v) (hn : t ≤ n) :
    v ≠ s t (burn s t) (walls s t) := by
  intro e
  have nv : v ∉ burn s t := fun h => a.2 (burn_mono s hn h)
  have hw : v ∈ walls s (t+1) := by
    rw [wall_step,e]
    rw [if_neg (by rw [← e]; exact nv)]
    exact mem_insert_self ..
  exact disjoint_left.mp (burn_free s (n+1)) a.1
    (walls_mono s (Nat.succ_le_succ hn) hw)

lemma prior_avoid (a : fresh (turn s t o w R) (t+n) v) : avoid o w R n v := by
  intro r hr lr
  have h := prior_miss a (show t + r.toNat ≤ t+n by omega)
  simp only [turn, if_neg (show ¬ t + r.toNat ≤ t by omega)] at h
  rw [show ((t + r.toNat : ℕ) : ℤ) - (t:ℤ) = r by omega] at h
  exact h

def corner (s : Strategy) (t : ℕ) (o : O) (w R : ℤ) : Prop :=
  ∀ v, fresh s t v →
    ∃ x y : ℤ, v = A o x y ∧ -R ≤ x ∧ x ≤ 0 ∧ 0 ≤ y ∧ y ≤ x + (w-2)

end Bio.hexagonal_grid_firefighter_one_per_turn.Curl


namespace Bio.hexagonal_grid_firefighter_one_per_turn.Curl
open Finset
variable {o : O} {x y w R j : ℤ} {u v : V}
def level (o : O) (v : V) := 2*sy o v - bit v

def climb (o : O) (u v : V) : Prop :=
  level o v = level o u + 1 ∧ ex o u ≤ ex o v ∧ ex o v ≤ ex o u + 1

lemma uphill (o : O) (e : v ∈ nbrs u) : climb o u v ∨ climb o v u := by
  rcases types o u with a|a <;> rw [a] at e ⊢
  · rcases atA e with rfl|rfl|rfl <;> simp [climb,level] <;> omega
  · rcases atB e with rfl|rfl|rfl <;> simp [climb,level] <;> omega

lemma same (lo : level o u = level o v) (x : ex o u = ex o v) : u = v := by
  rcases u with ⟨i,j,k⟩
  rcases v with ⟨i',j',k'⟩
  simp [level,ex,sy,bit] at lo x ⊢
  omega

def mark (o : O) (q a : V) : ℤ :=
  if level o q = level o a ∧ ex o q < ex o a then 1 else 0

variable {p q a b c : V} {pool : Finset V}

lemma parallel (pq : climb o p q) (ab : climb o a b) (pa : p ≠ a) (qb : q ≠ b) :
    mark o p a = mark o q b := by
  have e : level o p = level o a → ex o p ≠ ex o a := fun h t => pa (same h t)
  have f : level o q = level o b → ex o q ≠ ex o b := fun h t => qb (same h t)
  unfold climb at pq ab
  unfold mark
  split_ifs <;> omega

def Screen (o : O) (pool : Finset V) (a b : V) : Prop :=
  ∃ C : V → ℤ,
    (∀ q, (∀ v ∈ pool, level o q = level o v → ex o v ≤ ex o q) → C q = 0) ∧
    (∀ p q, climb o p q → p ∉ pool → q ∉ pool →
      C q - C p = mark o q a - mark o q b)

lemma Screen.zero (o : O) (pool : Finset V) (a : V) : Screen o pool a a :=
  ⟨fun _ => 0, fun _ _ => rfl, fun _ _ _ _ _ => by simp⟩

lemma Screen.flip (h : Screen o pool a b) : Screen o pool b a := by
  obtain ⟨C,Z,D⟩ := h
  exact ⟨fun v => -C v, fun v nv => by simp [Z v nv],
    fun p q e f g => by dsimp only; have m := D p q e f g; omega⟩

lemma Screen.add (h : Screen o pool a b) (g : Screen o pool b c) : Screen o pool a c := by
  obtain ⟨C,Z,D⟩ := h
  obtain ⟨C',Z',D'⟩ := g
  exact ⟨fun v => C v + C' v, fun v nv => by simp [Z v nv,Z' v nv],
    fun p q e f g => by dsimp only; have m := D p q e f g; have l := D' p q e f g; omega⟩

lemma Screen.edge (o : O) (ha : a ∈ pool) (hb : b ∈ pool) (e : b ∈ nbrs a) :
    Screen o pool a b := by
  have up : ∀ i k, i ∈ pool → k ∈ pool → climb o i k → Screen o pool i k := by
    intro i k hi hk ik
    refine ⟨fun q => mark o q i,?_,?_⟩
    · intro q h
      dsimp only [mark]
      split
      · next he => exact False.elim ((h i hi he.1).not_gt he.2)
      rfl
    · intro p q pq np nq
      have pp : p ≠ i := fun h => np (h.symm ▸ hi)
      have qq : q ≠ k := fun h => nq (h.symm ▸ hk)
      dsimp only
      rw [parallel pq ik pp qq]
  rcases uphill o e with u|u
  · exact up a b ha hb u
  · exact (up b a hb ha u).flip

lemma Screen.root (o : O) (s : Strategy) (t : ℕ) (sub : burn s t ⊆ pool)
    (ha : a ∈ burn s t) : Screen o pool a origin := by
  induction t generalizing a with
  | zero =>
    have eq : a = origin := mem_singleton.mp ha
    subst a
    exact Screen.zero .. 
  | succ t ih =>
    have sub' := (burn_mono s (Nat.le_succ t)).trans sub
    rw [burn_step] at ha
    rcases mem_union.mp ha with old|new
    · exact ih sub' old
    obtain ⟨v,hv,e⟩ := mem_biUnion.mp (mem_sdiff.mp new).1
    have inc : a ∈ burn s (t+1) := by rw [burn_step]; exact mem_union_right _ new
    exact (edge o (sub inc) (sub' hv) (reverse_nbr e)).add (ih sub' hv)

end Bio.hexagonal_grid_firefighter_one_per_turn.Curl



namespace Bio.hexagonal_grid_firefighter_one_per_turn.Curl
open Finset
variable {o : O} {x y w R j : ℤ} {u v : V}
def lo (o : O) (w R : ℤ) (v : V) :=
  0 < sy o v - 2 * ex o v + 2*w ∧
  0 < 2 * sy o v - ex o v - bit v + 4*w ∧
  0 < ex o v + sy o v - bit v + 8*w + 3*R

def soft (o : O) (w R : ℤ) (v : V) :=
  0 ≤ sy o v - 2 * ex o v + 2*w ∧
  0 ≤ 2 * sy o v - ex o v - bit v + 4*w ∧
  0 ≤ ex o v + sy o v - bit v + 8*w + 3*R

def cage (o : O) (w R : ℤ) (v : V) :=
  lo o w R v ∧ (0 ≤ ex o v → ex o v + sy o v - bit v < w ∧ sy o v ≤ w-2 + bit v)

def room (o : O) (w R : ℤ) (v : V) :=
  lo o w R v ∧ (0 < ex o v → ex o v + sy o v - bit v < w)

lemma hops (u v : V) (o : O) (w R j : ℤ) (e : v ∈ nbrs u)
    (a : cage o w R u) (b : clock o R j u) :
    soft o w R v ∧ clock o R (j+1) v ∧
    (0 < ex o v →
      ex o v + sy o v - bit v ≤ w ∧
      (bit v = 1 → ex o v = 1 → ex o v + sy o v - bit v < w)) := by
  rcases types o u with h|h <;> rw [h] at a b e
  · rcases atA e with rfl|rfl|rfl <;>
      simp [lo,cage,clock,soft] at a b ⊢ <;> omega
  · rcases atB e with rfl|rfl|rfl <;>
      simp [lo,cage,clock,soft] at a b ⊢ <;> omega

lemma brace (hw : 2 ≤ w) (hr : 0 ≤ R) (a : cage o w R u) (b : clock o R j u)
    (e : v ∈ nbrs u) (d : avoid o w R (j+1) v) :
    room o w R v ∧ clock o R (j+1) v := by
  obtain ⟨sv,cv,near⟩ := hops u v o w R j e a b
  refine ⟨?_,cv⟩
  by_cases edge : ex o v + sy o v - bit v < w ∨ 0 < ex o v
  · have d1 : ex o v + sy o v - bit v ≤ w := by
      by_cases g : 0 < ex o v
      · exact (near g).1
      omega
    have weakv : weak o w R v := ⟨d1,sv⟩
    have bd : bounds o w R v := by
      rcases types o v with eq|eq <;> rw [eq] at cv d weakv ⊢
      · have h : bit v = 0 := by simpa only [bitA] using congrArg bit eq
        exact strictA hw hr cv weakv (by omega) d
      · have h : bit v = 1 := by simpa only [bitB] using congrArg bit eq
        exact strictB hw hr cv weakv (by
          by_cases g : 0 < ex o v
          · have y := (near g).2 h
            omega
          omega) d
    exact ⟨bd.2,fun _ => bd.1⟩
  · have e : bit v = 0 ∨ bit v = 1 := by unfold bit; omega
    unfold room lo
    omega
def top (o : O) (w : ℤ) := B o 0 (w-1)
def peakA (o : O) (w : ℤ) := A o 0 (w-2)

def above (o : O) (w : ℤ) (q : V) : ℤ :=
  if 2*w-3 < level o q ∨ (2*w-3 = level o q ∧ ex o q < 0) then 1 else 0

lemma above_jump {p q : V} (e : climb o p q) (good : room o w R q)
    (avoid_top : p ≠ top o w) :
    above o w q - above o w p = mark o q (top o w) := by
  have bp : bit p = 0 ∨ bit p = 1 := by unfold bit; omega
  have bq : bit q = 0 ∨ bit q = 1 := by unfold bit; omega
  have avoid : level o p = 2*w-3 → ex o p ≠ 0 := by
    intro lv eq
    apply avoid_top
    apply same (o:=o)
    · simp only [level,top,syB,bitB]
      unfold level at lv
      omega
    · simp [eq,top]
  have g := good.2
  unfold climb at e
  unfold above mark
  simp only [level,top,syB,exB,bitB] at e avoid ⊢
  by_cases r : 0 < ex o q
  · have h := g r
    split_ifs <;> omega
  · split_ifs <;> omega

lemma finish_mark {p q : V} (deep : ex o p + sy o p - bit p ≤ -8*w-3*R)
    (good : room o w R q) : mark o q p = 0 := by
  have g := good.1.2.2
  have bp : bit p = 0 ∨ bit p = 1 := by unfold bit; omega
  have bq : bit q = 0 ∨ bit q = 1 := by unfold bit; omega
  unfold mark
  rw [if_neg (by unfold level; omega)]

variable {C : V → ℤ} {pool : Finset V} {c : V}

structure Wind (o : O) (w R : ℤ) (pool : Finset V) (c : V) (C : V → ℤ) : Prop where
  far : ex o c + sy o c - bit c ≤ -8*w-3*R
  west : ∀ v ∈ pool, ex o v ≤ 0
  first : top o w ∈ pool
  edge : ∀ p q, climb o p q → p ∉ pool → q ∉ pool →
    C q - C p = mark o q (top o w) - mark o q c
  clear : ∀ q, (∀ v ∈ pool, level o q = level o v → ex o v ≤ ex o q) → C q = 0

lemma Wind.east (h : Wind o w R pool c C) (a : 0 ≤ ex o v) : C v = 0 :=
  h.clear _ fun z m _ => (h.west z m).trans a

lemma Wind.win (h : Wind o w R pool c C) (g : room o w R v) (cv : C v = above o w v) :
    cage o w R v := by
  refine ⟨g.1,?_⟩
  intro a
  rw [h.east a] at cv
  have bv : bit v = 0 ∨ bit v = 1 := by unfold bit; omega
  by_cases z : 0 < ex o v
  · have f := g.2 z
    omega
  unfold above level at cv
  split at cv <;> omega

lemma Wind.advance (h : Wind o w R pool c C) (gu : room o w R u) (gv : room o w R v)
    (e : v ∈ nbrs u) (nu : u ∉ pool) (nv : v ∉ pool) (cu : C u = above o w u) :
    C v = above o w v := by
  rcases uphill o e with k|k
  · have z := h.edge u v k nu nv
    have b := above_jump k gv (fun he => nu (he.symm ▸ h.first))
    have l := finish_mark h.far gv
    omega
  · have z := h.edge v u k nv nu
    have b := above_jump k gu (fun he => nv (he.symm ▸ h.first))
    have l := finish_mark h.far gu
    omega
variable {s : Strategy} {t n : ℕ}

def stakes (o : O) (w : ℤ) (s : Strategy) (t : ℕ) :=
  insert (top o w) (insert (peakA o w) (burn s t))

lemma connected (tip : fresh s t (peakA o w)) (far : c ∈ burn s t) :
    Screen o (stakes o w s t) (top o w) c := by
  have sub : burn s t ⊆ stakes o w s t := fun _ h => mem_insert_of_mem (mem_insert_of_mem h)
  have ai : top o w ∈ stakes o w s t := mem_insert_self ..
  have bi : peakA o w ∈ stakes o w s t := mem_insert_of_mem (mem_insert_self ..)
  have ab : peakA o w ∈ nbrs (top o w) := by
    simp [nbrs,peakA,top,A,B]
    omega
  have e1 := Screen.edge o ai bi ab
  obtain ⟨h,n⟩ := tip
  rw [burn_step] at h
  obtain ⟨p,hp,e⟩ := mem_biUnion.mp (mem_sdiff.mp ((mem_union.mp h).resolve_left n)).1
  have e2 := Screen.edge o bi (sub hp) (reverse_nbr e)
  exact ((e1.add e2).add (Screen.root o s t sub hp)).add (Screen.root o s t sub far).flip

def rowWave (s : Strategy) (t : ℕ) (o : O) (w R : ℤ) :=
  ∀ v, fresh s t v →
    ∃ x y, v = A o x y ∧ -R ≤ x ∧ x ≤ 0 ∧ 0 ≤ y ∧ y ≤ w-2 ∧
    (y = w-2 → x = 0) ∧
    ∀ z, A o z y ∈ burn s t → z ≤ x

lemma WaveStart (_hw : 2 ≤ w) (hr : 0 ≤ R) (h : Wind o w R (stakes o w s t) c C)
    (f : rowWave s t o w R) (hv : fresh s t v) :
    cage o w R v ∧ clock o R 0 v ∧ C v = above o w v := by
  obtain ⟨i,k,e,d,g,a,b,r,m⟩ := f _ hv
  subst v
  refine ⟨by simp [cage,lo]; omega, by simp [clock]; omega,?_⟩
  have eq : C (A o i k) = 0 := by
    apply h.clear
    intro p hp he
    simp only [stakes,mem_insert] at hp
    rcases hp with rfl|rfl|hp
    · simp [level,top] at he
      omega
    · simp [level,peakA] at he
      simp [peakA]
      omega
    · rcases types o p with jp|jp
      · have e : p = A o (ex o p) k := by
          apply same (o:=o)
          · simpa [level] using he.symm
          · simp
        have rr := m (ex o p) (by rw [←e]; exact hp)
        simpa using rr
      · rw [jp] at he
        simp [level] at he
        omega
  rw [eq]
  simp only [above,level,exA,syA,bitA]
  split <;> omega

lemma Wind.tip_jump (h : Wind o w R pool c C) (e : v ∈ nbrs (peakA o w)) :
    C v = above o w v := by
  unfold peakA at e
  rcases atA e with rfl|rfl|rfl <;>
    rw [h.east (by simp)] <;> simp only [above,level,exB,syB,bitB] <;>
    split <;> omega
lemma frame {n : ℕ} (rows : rowWave s t o w R) (h : fresh (turn s t o w R) (t+n) v)
    (tip : fresh s t (peakA o w)) (live : n ≠ 0 ∨ v ≠ peakA o w) :
    v ∉ stakes o w s t := by
  have first : v ≠ top o w := by
    by_cases z : n=0
    · subst n
      by_contra e
      subst v
      have eq : top o w ∈ burn s (t+1) := by
        have h' := h.1
        simpa only [Nat.add_zero,burn,copy s o w R (show t+1 ≤ t+1 by omega)] using h'
      have nt : top o w ∉ burn s t := by
        simpa only [Nat.add_zero,burn,copy s o w R (show t ≤ t+1 by omega)] using h.2
      obtain ⟨i,k,e,_⟩ := rows _ ⟨eq,nt⟩
      have z := congrArg bit e
      simp [top] at z
    · have ne := prior_avoid h 1 le_rfl (by omega)
      simpa [site,top] using ne
  intro hv
  simp only [stakes,mem_insert] at hv
  rcases hv with e|e|e
  · exact first e
  · subst v
    have ne := live.resolve_right (not_not_intro rfl)
    have sub : peakA o w ∈ burn (turn s t o w R) (t+1) := by
      unfold burn
      rw [copy s o w R (show t+1 ≤ t+1 by omega)]
      exact tip.1
    exact h.2 (burn_mono _ (show t+1 ≤ t+n by omega) sub)
  · have sub : v ∈ burn (turn s t o w R) t := by
      unfold burn
      rw [copy s o w R (show t ≤ t+1 by omega)]
      exact e
    exact h.2 (burn_mono _ (show t ≤ t+n by omega) sub)
lemma wave_held (hw : 2 ≤ w) (hr : 0 ≤ R) (h : Wind o w R (stakes o w s t) c C)
    (tip : fresh s t (peakA o w)) (f : rowWave s t o w R)
    (hv : fresh (turn s t o w R) (t+n) v) :
    cage o w R v ∧ clock o R n v ∧ C v = above o w v := by
  induction n generalizing v with
  | zero =>
    have c0 := copy s o w R (show t ≤ t+1 by omega)
    have c1 := copy s o w R (show t+1 ≤ t+1 by omega)
    simp only [Nat.add_zero,fresh,burn,c0,c1] at hv
    exact WaveStart hw hr h f hv
  | succ n ih =>
    obtain ⟨p,live,e⟩ := prior hv
    obtain ⟨u,k,i⟩ := ih live
    have av := prior_avoid hv
    simp only [Nat.cast_succ] at av ⊢
    obtain ⟨roomv,cv⟩ := brace hw hr u k e av
    have eq : C v = above o w v := by
      by_cases special : p = peakA o w
      · subst p
        exact h.tip_jump e
      exact h.advance ⟨u.1, fun c => (u.2 c.le).1⟩ roomv e
        (frame f live tip (Or.inr special)) (frame f hv tip (Or.inl (by omega))) i
    exact ⟨h.win roomv eq,cv,eq⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Curl


namespace Bio.hexagonal_grid_firefighter_one_per_turn.Curl
open Finset
variable {o : O} {x y w R j : ℤ} {u v : V}
def depth (w R : ℤ) := 8*w + 3*R + (w-2)

def region (o : O) (w R : ℤ) : Finset V :=
  let k := 3*depth w R+3*w+10
  let b : Finset ℤ := Icc (-k) k
  ((b ×ˢ b).image fun q => A o q.1 q.2) ∪ ((b ×ˢ b).image fun q => B o q.1 q.2)

lemma stop_by_bound (s : Strategy) (b : Finset V) (t : ℕ)
    (all : ∀ n, burn s (t+n) ⊆ b) : ∃ n, Contained (play s n) := by
  by_contra! h
  have grow : ∀ n : ℕ, n ≤ (burn s (t+n)).card := by
    intro n
    induction n with
    | zero => omega
    | succ n ih =>
      have e := strict_growth (h (t+n+1))
      rw [Nat.add_succ t n]
      exact (Nat.succ_le_succ ih).trans e
  have g := card_le_card (all (b.card+1))
  have gg := grow (b.card+1)
  omega

variable {s : Strategy} {t n : ℕ} {pool : Finset V} {c : V} {C : V → ℤ}

lemma labelBound (o : O) (pool : Finset V) (w : ℤ) :
    ∃ K : ℤ, w ≤ K ∧ ∀ v ∈ pool, sy o v ≤ K := by
  induction pool using Finset.induction_on with
  | empty => exact ⟨w,le_rfl,by simp⟩
  | @insert a s _ ih =>
    obtain ⟨k,hw,h⟩ := ih
    refine ⟨max k (sy o a),by omega,?_⟩
    intro v hv
    rcases mem_insert.mp hv with rfl|h'
    · omega
    have m := h v h'
    omega

lemma areaBound (hw : 2 ≤ w) (hr : 0 ≤ R) (h : Wind o w R pool c C)
    (K : ℤ) (large : w ≤ K) (high : ∀ v ∈ pool, sy o v ≤ K)
    (a : cage o w R v) (b : C v = above o w v) :
    v ∈ region o K R := by
  have e : bit v = 0 ∨ bit v = 1 := by unfold bit; omega
  have syy : sy o v ≤ K := by
    by_contra! gr
    have z : C v = 0 := by
      apply h.clear
      intro p m l
      have m' := high _ m
      have eb : bit p = 0 ∨ bit p = 1 := by unfold bit; omega
      unfold level at l
      omega
    rw [z] at b
    unfold above level at b
    split at b <;> omega
  have g := a.1
  unfold lo at g
  let k := 3*depth K R + 3*K + 10
  have p : (ex o v,sy o v) ∈ Icc (-k) k ×ˢ Icc (-k) k := by
    simp only [mem_product,mem_Icc,k,depth]
    omega
  rcases types o v with q|q
  · exact mem_union_left _ (mem_image.mpr ⟨_,p,q.symm⟩)
  · exact mem_union_right _ (mem_image.mpr ⟨_,p,q.symm⟩)

theorem cap_rows (hw : 2 ≤ w) (hr : 0 ≤ R) (rows : rowWave s t o w R)
    (tip : fresh s t (peakA o w)) (back : ∀ v ∈ burn s t, ex o v ≤ 0)
    (anchor : c ∈ burn s t) (deep : ex o c + sy o c - bit c ≤ -8*w-3*R) :
    ∃ n, Contained (play (turn s t o w R) n) := by
  obtain ⟨C,zero,edge⟩ := connected tip anchor
  have h : Wind o w R (stakes o w s t) c C := by
    refine ⟨deep,?_,mem_insert_self ..,edge,zero⟩
    intro p m
    simp only [stakes,mem_insert] at m
    rcases m with rfl|rfl|a
    · simp [top]
    · simp [peakA]
    exact back _ a
  obtain ⟨K,b0,b1⟩ := labelBound o (stakes o w s t) w
  apply stop_by_bound _ (burn s t ∪ region o K R) t
  intro n
  induction n with
  | zero =>
    simp only [Nat.add_zero,burn,copy s o w R (show t ≤ t+1 by omega)]
    exact subset_union_left
  | succ k ih =>
    intro v hv
    by_cases g : v ∈ burn (turn s t o w R) (t+k)
    · exact ih g
    have f : fresh (turn s t o w R) (t+k) v := ⟨hv,g⟩
    obtain ⟨a,_,e⟩ := wave_held hw hr h tip rows f
    exact mem_union_right _ (areaBound hw hr h K b0 b1 a e)

#print axioms cap_rows
theorem cap_adjacent {d : ℤ} (hw : 2 ≤ w) (hd : 0 ≤ d) (hwid : d ≤ w-2)
    (tip : fresh s t (peakA o w))
    (back : ∀ v ∈ burn s t, ex o v ≤ 0 ∧ ex o v - sy o v ≤ -d)
    (sides : ∀ v, fresh s t v →
      ∃ x y, v = A o x y ∧ 0 ≤ y ∧ ((x = 0 ∧ y ≤ w-2) ∨ (x ≤ 0 ∧ x-y = -d)))
    (anchor : c ∈ burn s t) (deep : ex o c + sy o c - bit c ≤ -8*w-3*d) :
    ∃ n, Contained (play (turn s t o w d) n) := by
  apply cap_rows hw hd _ tip (fun v m => (back v m).1) anchor deep
  intro v hv
  obtain ⟨i,k,eq,nn,shape⟩ := sides v hv
  refine ⟨i,k,eq,by omega,by omega,by omega,by omega,by omega,?_⟩
  intro x hx
  have b := back _ hx
  simp only [exA,syA] at b
  omega

#print axioms cap_adjacent

end Bio.hexagonal_grid_firefighter_one_per_turn.Curl
```
