# Growth on the honeycomb with one protection per turn

Partial Lean result for [Left to Solve](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) by jamesl34j with Codex (GPT-6). The unrestricted problem remains open.

**Every strategy has reached at least 420 distinct sites by turn 56.** This includes the origin and allows advance placement. In particular, the requested existential conclusion holds for every target below 420, with the same witness time 56. A successful containment would require at least 56 distinct protected sites on the boundary, counting holes, and hence at least 56 turns.

This extends the [earlier split proof in PR #1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281), desk candidate #19088, independently checked in #19244 by @mettavector. That check covers the earlier submission only. We use the game definitions of [@gabriellignelli's PR #81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81) and the coordinates of [@TheBeems in PR #346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346). The separate work on fractional boundary tests in [PR #1241](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1241) and desk entries #20109 and #20172 is complementary. None of its numerical results are inputs here.

## Reading the statements

At date t the defender has made t choices. The origin alone burns at date zero. Write H for the sum of the six directional height maxima and W_i for the sum of the two heights on axis i. Both use the doubled heights from #1281. The actual names are `high` and `span`. The six indices in Lean are +x, +y, +z, −x, −y, −z. One cyclic order is 0,5,1,3,2,4.

A direction moves when its maximum rises. A split means exactly three directions move and two are opposite. The predicate `splitAt s t` describes **turn t+1**. It does not count connected components of the fire.

| Result | Lean declaration |
| --- | --- |
| No split in turns 1–11 | `clean11` |
| Before the first split, every axis satisfies H ≤ 5 W_i | `fan_width` |
| At least three directions move on the turn after the first split, and on the next one too if H(t) is even | `post_split` |
| First split at t+1 forces at least 4 floor((H(t)−2t+4)/2) + t + 5 boundary guards at containment | `split_cost` |
| At least 56 boundary guards, hence at least 56 turns for containment | `unconditional56`, `time56` |
| Containment forces a direction to advance for at least 38 consecutive turns, including a turn on which it is the only moving direction | `run38` |
| At least 420 sites by turn 56 | `reached420`, `bounded_goal` |

## Growth from a single date

The reusable result is `quadratic`. For a positive integer q, suppose at date t

    H(t) ≥ 2t + 2q − 1
    H(t) + W_i(t) + 1 ≥ 4t    on every axis i.

Then **at least 3q² + 2q additional sites burn by date t + 4q + 1**. No containment or split assumption is needed for this implication.

* A single moving direction must have missed a step on or after t. Its credit after the last miss, together with the upper bounds on all the other heights, delays such a turn until date t+2q+1 or later (`restart_delay`). Here a turn indexed by n is turn n+1.
* Until that date there are at least two moves per turn. The height surplus is maintained and at least q new sites are reached on each of 2q+1 turns (`plateau`).
* The next 2q turns contribute at least q, q, q−1, q−1, …, 1, 1 sites (`taper`). The counts come from sets of newly reached sites, so a common corner is counted once.
* At date 15 we have reached at least 100 sites. The hypotheses hold with q=10. The next 41 turns add at least 320.

## Why the opening check works

For each omitted direction, take the date of its last missed step before the observation, or zero if it has never stopped. The lemma `history` removes directions in order of their last misses, applying the fixed-subset credit inequality from #1281. It charges their extents at those dates simultaneously. Keeping an opposite pair ensures that the original credit of three survives. The growth between a last miss and the observation is exact. This gives a bound on how far each active direction could have reached at date four.

The finite checks use ordinary Lean reduction. The third shell gives H(3) ≥ 13. At date four the check counts the union of possible new sites under each permitted height cap, giving H(4) ≥ 17 if there was no earlier split. The date-four estimates and the five inequalities of `split_accounts` eliminate first splits with 4 ≤ t ≤ 10. Extents there are at most five. For a bound on heights at date four the missed-step charges can be capped at two. The bridge `split_eleven` proves that every actual early split would pass the necessary tests. No sufficiency or realization of a surviving row is assumed.

For the width bound, when both ends of an axis are stationary the other directions fall into two adjacent pairs. Each pair projects injectively across the stationary axis. The new sites have the same color, giving an additional bound by the number of allowed heights of that parity. The equality case of the resulting credit argument also rules out a two-direction turn at zero surplus (`weak_many`).

## Two conditional extensions

Only `conditional908` and `conditional99430` use the following **extra hypotheses** for the strategy in question.

1. No split in turns 1 through 260, proposed in @mettavector's desk report #18427.
2. H(64) ≥ 243, proposed in #18174.

Under both assumptions, containment needs at least **908** boundary guards, and by date **908** the strategy has reached at least **99,430** sites. In the latter implication, date 279 gives at least 25,169 sites and q=157 adds 74,261. These finite search inputs require separate verification. Neither input occurs in `reached420`, `bounded_goal`, or `unconditional56`.

## Reproduction

Use the Lean and Mathlib 4.33.1 environment from #1281. Place [the pinned SplitProof.lean dependency](https://github.com/jamesl34j/left-to-solve-biology/blob/e856f6a018489e6b5777426bc5d9f725b8754cc7/research/hexagonal-grid-firefighter-one-per-turn/round2/SplitProof.lean) and the Lean block below, saved as `GrowthProof.lean`, in the project root. The dependency has SHA-256 `1e3c97172a8c0849541201d247a5e5e5c325561cabfad2306e00fe50106338ec`. In a shell with the project root on the Lean search path, run

```sh
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true -o SplitProof.olean SplitProof.lean
LEAN_PATH=. lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true GrowthProof.lean
```

Check the 21 axiom reports at the end. The expected dependencies are `propext`, `Classical.choice`, and `Quot.sound`. This is a partial note. It does not include a proof of `play_unbounded`.

```lean
import SplitProof

/-!
One protection per turn on the honeycomb, a partial result.
This extends the pinned SplitProof file of note jamesl34j-2, PR 1281.
The core theorems are unconditional. Theorems conditional908 and
conditional99430 take two additional, explicit finite hypotheses.
-/

namespace Bio.hexagonal_grid_firefighter_one_per_turn
open Finset
namespace Front
variable {s : Strategy} {n t m : ℕ} {p q y : V} {d i j : D} {S : Finset D}
variable {a b c k : D} {r u : ℕ}

/- Color of newly reached sites. -/
theorem change_color (e : q ∈ nbrs p) : bit p + bit q = 1 := by
  rcases p with ⟨x,y,z⟩
  fin_cases z <;> simp [nbrs] at e <;>
    rcases e with rfl|rfl|rfl <;> rfl

theorem fresh_bit (a : p ∈ burn s (n+1)) (b : p ∉ burn s n) :
    bit p = ((n:ℤ)+1) % 2 := by
  induction n generalizing p with
  | zero =>
    rw [burn_step] at a
    obtain ⟨v,hv,h⟩ := mem_biUnion.mp (mem_sdiff.mp ((mem_union.mp a).resolve_left b)).1
    rw [show v = origin from mem_singleton.mp hv] at h
    have := change_color h
    rw [show bit origin = 0 from rfl] at this
    omega
  | succ n ih =>
    rw [burn_step] at a
    obtain ⟨x,y⟩ := mem_sdiff.mp ((mem_union.mp a).resolve_left b)
    obtain ⟨v,hv,h⟩ := mem_biUnion.mp x
    have old : v ∉ burn s n := fun m => (spread m h).elim b
      (fun w => y (walls_mono s (Nat.le_succ _) w))
    have := ih hv old
    have := change_color h
    omega

theorem move_parity (act : active s n d) : (n:ℤ) % 2 = H s n d % 2 := by
  obtain ⟨v,m,e⟩ := peak_witness (height d) s (n+1)
  change height d v = H s (n+1) d at e
  unfold active at act
  have z : v ∉ burn s n := by
    intro h
    have a : height d v ≤ H s n d := peak_lb _ h
    omega
  have g := fresh_bit m z
  have y := height_change s n d
  unfold height at e
  rcases (side d v).1 with u|u <;> rw [u] at e <;> omega

theorem h_lo (s : Strategy) (n : ℕ) (i : D) : 0 ≤ H s n i := by
  have x : height i origin ≤ H s n i := peak_lb _ (origin_burn s n)
  rwa [(origin_val i).2] at x

theorem active_mass (act : active s t d) :
    2*M s t d = H s t d + (2*bonus d - 1)*((t:ℤ)%2) := by
  have p := move_parity act
  have a := bonus_upper s t d
  have b := short_step s t d
  change 2*M s t d - bonus d ≤ H s t d at b
  have z : bonus d = 0 ∨ bonus d = 1 := by unfold bonus; split <;> simp
  rcases z with e|e <;> rw [e] at a b ⊢ <;> omega

/- A split consists of an adjacent pair a,b and the isolated direction opposite a.
   Direction c is the other neighbour of a. -/
def pattern (s : Strategy) (t : ℕ) (a b c : D) :=
  sides a b c ∧ active s t a ∧ active s t b ∧ active s t (opp a) ∧
  ∀ i, active s t i → i=a ∨ i=b ∨ i=opp a

set_option maxRecDepth 4000 in
set_option maxHeartbeats 2000000 in
theorem orient (sp : splitAt s t) : ∃ a b c, pattern s t a b c := by
  obtain ⟨card,i,ai,oi⟩ := sp
  have sub : {i,opp i} ⊆ moves s t := by
    intro v h
    simp only [mem_insert,mem_singleton] at h
    rcases h with rfl|rfl <;> simp [moves] <;> assumption
  have size := card_sdiff_add_card_eq_card sub
  have pair : ({i,opp i} : Finset D).card = 2 := by
    simp [(opp_facts i).1.symm]
  obtain ⟨w,ew⟩ := card_eq_one.mp (show (moves s t \ {i,opp i}).card = 1 by omega)
  have mw := mem_sdiff.mp (show w ∈ moves s t \ {i,opp i} by simp [ew])
  have eq : moves s t = {w,i,opp i} := by
    have e := sdiff_union_of_subset sub
    rw [ew] at e
    rw [←e]
    ext z
    simp only [mem_union,mem_singleton,mem_insert]
  have covered (v : D) (h : active s t v) : v=w ∨ v=i ∨ v=opp i := by
    have m : v ∈ moves s t := mem_filter.mpr ⟨mem_univ _,h⟩
    simpa [eq] using m
  have side' : ∀ i w : D, w ∉ ({i,opp i} : Finset D) →
      (∃ c, sides i w c) ∨ (∃ c, sides (opp i) w c) := by unfold sides; decide
  have aw := (mem_filter.mp mw.1).2
  rcases side' i w mw.2 with ⟨c,h⟩|⟨c,h⟩
  · refine ⟨i,w,c,h,ai,aw,oi,fun j e => ?_⟩
    rcases covered j e with x|x|x <;> simp [x]
  · refine ⟨opp i,w,c,h,oi,aw,?_,fun j e => ?_⟩
    · rwa [(opp_facts i).2]
    · rw [(opp_facts i).2]
      rcases covered j e with x|x|x <;> simp [x]

theorem pat_quiet (h : pattern s t a b c) :
    ¬active s t c ∧ ¬active s t (opp c) ∧ ¬active s t (opp b) := by
  have u : (c ≠ a ∧ c ≠ b ∧ c ≠ opp a) ∧
      (opp c ≠ a ∧ opp c ≠ b ∧ opp c ≠ opp a) ∧
      (opp b ≠ a ∧ opp b ≠ b ∧ opp b ≠ opp a) := by
    rcases h.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  have z (i : D) (w : i ≠ a ∧ i ≠ b ∧ i ≠ opp a) : ¬active s t i := by
    intro e
    exact (h.2.2.2.2 i e).elim w.1 (fun f => f.elim w.2.1 w.2.2)
  exact ⟨z _ u.1,z _ u.2.1,z _ u.2.2⟩

theorem side_mass (s : Strategy) (t : ℕ) (h : sides a b c) :
    mass s t univ = M s t a + M s t (opp a) + M s t b + M s t (opp b) +
      M s t c + M s t (opp c) := by
  unfold mass
  rw [six]
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;>
    simp [left,right,opp] <;> ring

theorem proj_unique (h : sides a b c) (x : p ∈ front s n {a,b})
    (y : q ∈ front s n {a,b}) (e : value c p = value c q) : p = q := by
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩
  · exact adjacent_unique _ x y e
  · have v : left (right a) = a ∧ right (right a) = opp (left a) := by
      fin_cases a <;> decide
    rw [show ({a,right a} : Finset D) = {right a,left (right a)} by
      rw [v.1,pair_comm]] at x y
    exact adjacent_unique _ x y (by rw [v.2,flip,flip,e])

theorem proj_card (s : Strategy) (n : ℕ) (h : sides a b c) :
    ((front s n {a,b}).card : ℤ) ≤ M s (n+1) c + M s (n+1) (opp c) + 1 := by
  have card : (front s n {a,b}).card ≤
      (Icc (-M s (n+1) (opp c)) (M s (n+1) c)).card := by
    refine card_le_card_of_injOn (value c) ?_ (fun _ x _ y e => proj_unique h x y e)
    intro p mp
    have m := (mem_filter.mp mp).1
    have y : value (opp c) p ≤ M s (n+1) (opp c) := peak_lb _ m
    rw [flip] at y
    exact mem_Icc.mpr ⟨by omega,peak_lb _ m⟩
  rw [Int.card_Icc] at card
  have := nonneg s (n+1) c
  have := nonneg s (n+1) (opp c)
  omega

theorem side_high (s : Strategy) (t : ℕ) (h : sides a b c) :
    high s t = H s t a + H s t (opp a) + H s t b + H s t (opp b) +
      H s t c + H s t (opp c) := by
  unfold high
  rw [six]
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;>
    simp [left,right,opp] <;> ring

/- Early turns. Count actual sites only once, even when they attain multiple heights. -/
def thirdShell := shell.biUnion nbrs \ nbrs origin

def farThree (v : V) := univ.filter fun d : D => 3 ≤ height d v

set_option maxHeartbeats 10000000 in
set_option maxRecDepth 16000 in
theorem four_sites : ∀ f ∈ thirdShell.powersetCard 4,
    4 ≤ (f.biUnion farThree).card ∨
      3 ≤ (f.biUnion farThree).card ∧
      ∀ i ∈ ({0,1,2} : Finset D), ∃ p ∈ f, 1 ≤ height i p := by
  decide

theorem third_fresh {v : V} (hv : v ∈ burn s 3) (h : v ∉ burn s 2) : v ∈ thirdShell := by
  have notWall : v ∉ walls s 3 := disjoint_left.mp (burn_free s 3) hv
  have out : v ∉ nbrs origin := fun m => (spread (origin_burn s 1) m).elim h
    (fun w => notWall (walls_mono s (by decide : 2 ≤ 3) w))
  refine mem_sdiff.mpr ⟨?_,out⟩
  rw [burn_step s 2] at hv
  obtain ⟨x,m,e⟩ := mem_biUnion.mp (mem_sdiff.mp ((mem_union.mp hv).resolve_left h)).1
  have fresh : x ∉ burn s 1 := fun g => (spread g e).elim h
    (fun w => notWall (walls_mono s (by decide : 2 ≤ 3) w))
  refine mem_biUnion.mpr ⟨x,mem_sdiff.mpr ⟨?_,fun w => fresh
    (burn_mono s (Nat.zero_le 1) w)⟩,e⟩
  rw [burn_step s 1] at m
  obtain ⟨y,my,r⟩ := mem_biUnion.mp (mem_sdiff.mp ((mem_union.mp m).resolve_left fresh)).1
  rw [burn_step s 0] at my
  rcases mem_union.mp my with old|new
  · rw [show y = origin from mem_singleton.mp old] at r
    exact False.elim (fresh ((spread (origin_burn s 0) r).resolve_right (fun w =>
      disjoint_left.mp (burn_free s 2) (by rw [burn_step s 1]; exact m)
        (walls_mono s (by decide : 1 ≤ 2) w))))
  · obtain ⟨z,mz,hz⟩ := mem_biUnion.mp (mem_sdiff.mp new).1
    rw [show z=origin from mem_singleton.mp mz] at hz
    exact mem_biUnion.mpr ⟨y,hz,r⟩

theorem third_front (s : Strategy) : front s 2 univ ⊆ thirdShell := by
  intro v m
  obtain ⟨h,_,_,e⟩ := mem_filter.mp m
  exact third_fresh h (fun x => (lt_irrefl _) (e v x))

theorem second_sites (s : Strategy) :
    ∃ f ⊆ front s 1 univ, f.card = 3 := by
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
  exact ⟨f,mf,card⟩

theorem second_moves (s : Strategy) : 4 ≤ (moves s 1).card := by
  obtain ⟨f,mf,card⟩ := second_sites s
  have sub : f.biUnion outer ⊆ moves s 1 := by
    intro i h
    obtain ⟨v,m,a⟩ := mem_biUnion.mp h
    have b := (mem_filter.mp a).2
    have u := height_rate s 1 i
    have c : height i v ≤ H s (1+1) i := peak_lb _ (mem_filter.mp (mf m)).1
    exact mem_filter.mpr ⟨mem_univ _,by unfold active; omega⟩
  exact (shell_four f (mem_powersetCard.mpr ⟨mf.trans (shell_front s),card⟩)).trans
    (card_le_card sub)

theorem mass_two (s : Strategy) : 4 ≤ mass s 2 univ := by
  have inc (d : D) (h : d ∈ moves s 1) : (1:ℤ) ≤ M s 2 d := by
    have w := (mem_filter.mp h).2
    have x := move_parity w
    have y := h_lo s 1 d
    have b := bonus_upper s 2 d
    have : 0 ≤ bonus d := by unfold bonus; split <;> decide
    change H s 1 d < H s 2 d at w
    omega
  have a := sum_le_sum (s:=moves s 1) inc
  have b : ∑ i ∈ moves s 1, M s 2 i ≤ mass s 2 univ :=
    sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun i _ _ => nonneg s 2 i)
  simp at a
  have := second_moves s
  omega

theorem minus_one (s : Strategy) (d : D) (neg : d ∉ ({0,1,2} : Finset D)) :
    1 ≤ H s 1 d := by
  have points : ∀ d : D, d ∉ ({0,1,2} : Finset D) →
      2 ≤ ((nbrs origin).filter (fun p => 1 ≤ height d p)).card := by decide
  by_contra! bad
  have sub : (nbrs origin).filter (fun p => 1 ≤ height d p) ⊆ walls s 1 := by
    intro p m
    obtain ⟨v,h⟩ := mem_filter.mp m
    rcases spread (origin_burn s 0) v with hit|w
    · have a : height d p ≤ H s 1 d := peak_lb _ hit
      omega
    · exact w
  have x := (points d neg).trans (card_le_card sub)
  have := walls_card s 1
  omega

theorem some_zero (s : Strategy) (tight : high s 2 ≤ 9) :
    ∃ i ∈ ({0,1,2} : Finset D), H s 2 i = 0 := by
  by_contra! h
  have pos (d : D) : 1 ≤ H s 1 d := by
    by_cases e : d ∈ ({0,1,2} : Finset D)
    · have c := h d e
      have b := h_lo s 1 d
      by_contra! g
      have u : H s 1 d ≤ H s 2 d := peak_mono _ _ (by decide : 1 ≤ 2)
      have p := move_parity (s:=s) (n:=1) (d:=d) (by change H s 1 d < H s 2 d; omega)
      omega
    · exact minus_one s d e
  have hi : 6 ≤ high s 1 := by
    unfold high
    rw [six]
    have := pos 0
    have := pos 1
    have := pos 2
    have := pos 3
    have := pos 4
    have := pos 5
    omega
  have a := high_step s 1
  change high s 2 = _ at a
  have := second_moves s
  omega

theorem third_high (s : Strategy) : 13 ≤ high s 3 := by
  have lower := need_bound s 2
  unfold need at lower
  have := mass_two s
  obtain ⟨f,mf,card⟩ := exists_subset_card_eq (show 4 ≤ (front s 2 univ).card by omega)
  have large (i : D) (h : i ∈ f.biUnion farThree) : 3 ≤ H s 3 i := by
    obtain ⟨v,m,a⟩ := mem_biUnion.mp h
    exact le_trans (mem_filter.mp a).2 (peak_lb _ (mem_filter.mp (mf m)).1)
  have sub : f.biUnion farThree ⊆ moves s 2 := by
    intro i h
    have u := height_rate s 2 i
    have c := large i h
    exact mem_filter.mpr ⟨mem_univ _,by change H s 2 i < H s 3 i; omega⟩
  have hi := second_high s
  have step := high_step s 2
  change high s 3 = _ at step
  have size := card_le_card sub
  rcases four_sites f (mem_powersetCard.mpr ⟨mf.trans (third_front s),card⟩) with e|⟨x,y⟩
  · omega
  by_contra! bad
  obtain ⟨i,m,z⟩ := some_zero s (by omega)
  obtain ⟨v,vf,hv⟩ := y i m
  have u : height i v ≤ H s 3 i := peak_lb _ (mem_filter.mp (mf vf)).1
  have mv : i ∈ moves s 2 := mem_filter.mpr ⟨mem_univ _,by change H s 2 i < H s 3 i; omega⟩
  have eq := eq_of_subset_of_card_le sub (by omega)
  have w := large i (eq.symm ▸ mv)
  have b := height_change s 2 i
  change H s 3 i ≤ _ at b
  omega

theorem prefix_high (s : Strategy) (r : ℕ) (rt : 3 ≤ r)
    (prior : ∀ k < r, ¬splitAt s k) : 3*(r:ℤ)+4 ≤ high s r := by
  have run := over_span (s:=s) (t:=3) (n:=r) rt 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  have hi := third_high s
  omega

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 12000 in
theorem shell_separated : ∀ f ∈ shell.powersetCard 3, ∀ i j : D, i ≠ j →
    (bonus i = bonus j ∨ i = opp j) → i ∈ f.biUnion outer ∨ j ∈ f.biUnion outer := by
  decide

def fourthShell := thirdShell.biUnion nbrs

def fourthPossible (h : D → ℤ) (S : Finset D) :=
  fourthShell.filter fun p =>
    (∀ i : D, height i p ≤ h i + if i ∈ S then 1 else 0) ∧
    (∃ i : D, h i < height i p)

def fourthMass (h : D → ℤ) := ∑ i : D, (h i + bonus i)/2

def fourthCaps (x y z u v w : ℤ) (i : D) : ℤ :=
  match i.val with
  | 0 => x
  | 1 => y
  | 2 => z
  | 3 => u
  | 4 => v
  | _ => w

def fourthTest (h : D → ℤ) : Prop :=
  3 ≤ (univ.filter (fun i => 3 ≤ h i)).card →
  ∀ S ∈ (univ : Finset D).powersetCard 3,
    (∀ i ∈ S, h i % 2 = 1 ∧ opp i ∉ S) →
    ((fourthPossible h S).card : ℤ) + 1 < fourthMass h

instance fourthDec (h : D → ℤ) : Decidable (fourthTest h) := by
  unfold fourthTest
  infer_instance

def sideCheck (x y z : ℤ) : Prop :=
  (2 ≤ x ∨ 2 ≤ y) ∧ (2 ≤ x ∨ 2 ≤ z) ∧ (2 ≤ y ∨ 2 ≤ z)
instance sideDec (x y z : ℤ) : Decidable (sideCheck x y z) := by
  unfold sideCheck
  infer_instance

set_option maxHeartbeats 15000000 in
set_option maxRecDepth 16000 in
theorem fourth_table : ∀ x y z : Fin 4, sideCheck x.val y.val z.val →
    ∀ u v w : Fin 4, x.val + y.val + z.val + u.val + v.val + w.val = 13 →
      1 ≤ u.val → 1 ≤ v.val → 1 ≤ w.val →
      3 ≤ x.val + u.val → 3 ≤ y.val + v.val → 3 ≤ z.val + w.val →
      sideCheck u.val v.val w.val →
      fourthTest (fourthCaps x.val y.val z.val u.val v.val w.val) := by
  decide

theorem fourth_front (s : Strategy) :
    front s 3 univ ⊆ fourthPossible (H s 3) (moves s 3) := by
  intro p mp
  obtain ⟨m,i,_,e⟩ := mem_filter.mp mp
  have fresh : p ∉ burn s 3 := fun g => (lt_irrefl _) (e p g)
  have out : p ∉ walls s 4 := disjoint_left.mp (burn_free s 4) m
  have inner : p ∈ fourthShell := by
    have mb := m
    rw [burn_step s 3] at mb
    obtain ⟨q,hq,h⟩ := mem_biUnion.mp (mem_sdiff.mp ((mem_union.mp mb).resolve_left fresh)).1
    have f : q ∉ burn s 2 := fun w => (spread w h).elim fresh
      (fun w' => out (walls_mono s (by decide : 3 ≤ 4) w'))
    exact mem_biUnion.mpr ⟨q,third_fresh hq f,h⟩
  apply mem_filter.mpr
  refine ⟨inner,?_,i,?_⟩
  · intro j
    have w : height j p ≤ H s (3+1) j := peak_lb _ m
    have g := height_change s 3 j
    simp only [moves,mem_filter,mem_univ,true_and,active]
    split <;> omega
  · obtain ⟨v,mv,g⟩ := peak_witness (height i) s 3
    exact lt_of_eq_of_lt g.symm (e v mv)

theorem three_threes (s : Strategy) : 3 ≤ (univ.filter fun i => 3 ≤ H s 3 i).card := by
  have lower := need_bound s 2
  unfold need at lower
  have := mass_two s
  obtain ⟨f,mf,card⟩ := exists_subset_card_eq (show 4 ≤ (front s 2 univ).card by omega)
  have sub : f.biUnion farThree ⊆ (univ.filter fun i => 3 ≤ H s 3 i) := by
    intro i h
    obtain ⟨v,m,a⟩ := mem_biUnion.mp h
    exact mem_filter.mpr ⟨mem_univ _,le_trans (mem_filter.mp a).2
      (peak_lb _ (mem_filter.mp (mf m)).1)⟩
  have x := card_le_card sub
  rcases four_sites f (mem_powersetCard.mpr ⟨mf.trans (third_front s),card⟩) with h|h <;> omega

theorem enough_twos (s : Strategy) (ne : i ≠ j) (pos : bonus i = bonus j) :
    2 ≤ H s 3 i ∨ 2 ≤ H s 3 j := by
  obtain ⟨f,mf,card⟩ := second_sites s
  have res (k : D) (h : k ∈ f.biUnion outer) : 2 ≤ H s 3 k := by
    obtain ⟨v,m,a⟩ := mem_biUnion.mp h
    exact le_trans (mem_filter.mp a).2 (peak_lb _ (burn_mono s (by decide : 2 ≤ 3)
      (mem_filter.mp (mf m)).1))
  exact (shell_separated f (mem_powersetCard.mpr ⟨mf.trans (shell_front s),card⟩)
    i j ne (Or.inl pos)).imp (res i) (res j)

theorem row_four (s : Strategy) (low : high s 3 = 13) : fourthTest (H s 3) := by
  let g (i : D) : Fin 4 := ⟨(H s 3 i).toNat,by have := height_rate s 3 i; omega⟩
  have eq (i : D) : ((g i).val : ℤ) = H s 3 i := by
    unfold g
    exact Int.toNat_of_nonneg (h_lo _ _ _)
  have form : H s 3 = fourthCaps (g 0).val (g 1).val (g 2).val
      (g 3).val (g 4).val (g 5).val := by
    simp only [eq]
    funext i
    fin_cases i <;> rfl
  rw [form]
  have neg (i : D) (h : i ∉ ({0,1,2} : Finset D)) : 1 ≤ H s 3 i :=
    le_trans (minus_one s i h) (peak_mono _ _ (by decide : 1 ≤ 3))
  have a := neg 3 (by decide)
  have b := neg 4 (by decide)
  have c := neg 5 (by decide)
  have x : (3:ℤ) ≤ H s 3 0 + H s 3 3 := opening_width s 0 2 (by decide)
  have y : (3:ℤ) ≤ H s 3 1 + H s 3 4 := opening_width s 1 2 (by decide)
  have z : (3:ℤ) ≤ H s 3 2 + H s 3 5 := opening_width s 2 2 (by decide)
  unfold high at low
  rw [six] at low
  have := eq 0
  have := eq 1
  have := eq 2
  have := eq 3
  have := eq 4
  have := eq 5
  apply fourth_table
  · simp only [eq]
    exact ⟨enough_twos s (by decide) (by decide),enough_twos s (by decide) (by decide),
      enough_twos s (by decide) (by decide)⟩
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · simp only [eq]
    exact ⟨enough_twos s (by decide) (by decide),enough_twos s (by decide) (by decide),
      enough_twos s (by decide) (by decide)⟩

theorem fourth_high (s : Strategy) (prior : ∀ k < 4, ¬splitAt s k) :
    17 ≤ high s 4 := by
  have a := third_high s
  have b := high_step s 3
  change high s 4 = _ at b
  have m := before_split s 3 (fun i e => prior i (by omega))
  by_contra! bad
  have card : (moves s 3).card = 3 := by omega
  have crit := row_four s (by omega) (three_threes s) (moves s 3)
    (mem_powersetCard.mpr ⟨subset_univ _,card⟩) (by
      intro i e
      have x := (mem_filter.mp e).2
      have p := move_parity x
      exact ⟨by omega,fun f =>
        prior 3 (by decide) ⟨card,i,x,(mem_filter.mp f).2⟩⟩)
  have eq : fourthMass (H s 3) = mass s 3 univ := by
    apply sum_congr rfl
    intro i _
    have x := bonus_upper s 3 i
    have y := short_step s 3 i
    change 2*M s 3 i - bonus i ≤ _ at y
    omega
  rw [eq] at crit
  have lower := need_bound s 3
  have size := card_le_card (fourth_front s)
  unfold need at lower
  omega

/- Bounds for opposite strips and for growth before a split. -/
noncomputable def span (s : Strategy) (t : ℕ) (i : D) := H s t i + H s t (opp i)

theorem span_mono (s : Strategy) (d : D) (rt : r ≤ t) : span s r d ≤ span s t d :=
  add_le_add (peak_mono _ _ rt) (peak_mono _ _ rt)

theorem along (s : Strategy) (d : D) (t : ℕ) :
    high s (t+1) + span s t d ≤ high s t + span s (t+1) d + 4 := by
  have a0 := height_change s t 0
  have a1 := height_change s t 1
  have a2 := height_change s t 2
  have a3 := height_change s t 3
  have a4 := height_change s t 4
  have a5 := height_change s t 5
  unfold high span
  rw [six,six]
  fin_cases d <;> simp [opp] at * <;> omega

theorem tight_strip (h : sides a b c) (off : ¬active s t c)
    (idle : ¬active s t (opp c)) :
    2*((front s t {a,b}).card : ℤ) ≤ span s t c + 2 := by
  let B := sgn c * (((t:ℤ)+1)%2)
  let l := (B - H s t (opp c) + 1)/2
  let r' := (B + H s t c)/2
  have card : (front s t {a,b}).card ≤ (Icc l r').card := by
    refine card_le_card_of_injOn (value c) ?_ (fun _ x _ y e => proj_unique h x y e)
    intro p mp
    obtain ⟨m,i,_,past'⟩ := mem_filter.mp mp
    have fresh := fresh_bit m (fun e => (lt_irrefl _) (past' p e))
    have x : height c p ≤ H s (t+1) c := peak_lb _ m
    have y : height (opp c) p ≤ H s (t+1) (opp c) := peak_lb _ m
    have rev : height (opp c) p = -height c p := by
      have g : sgn (opp c) = -sgn c := by fin_cases c <;> decide
      unfold height
      rw [flip,g,neg_mul]
      omega
    rw [rev] at y
    unfold height at x y
    rw [fresh] at x y
    unfold active at off idle
    apply mem_Icc.mpr
    unfold l r' B
    omega
  rw [Int.card_Icc] at card
  have := h_lo s t c
  have := h_lo s t (opp c)
  unfold l r' at card
  unfold span
  omega

theorem double_strip (off : ¬active s t d) (idle : ¬active s t (opp d)) :
    mass s t univ ≤ (t:ℤ) + 2*(M s t d + M s t (opp d)) ∧
    mass s t univ ≤ (t:ℤ) + span s t d := by
  let a := left d
  let b := left (left d)
  have x : sides a b d ∧ sides (opp a) (opp b) (opp d) ∧
      ∀ i : D, i=d ∨ i=opp d ∨ i=a ∨ i=b ∨ i=opp a ∨ i=opp b := by
    unfold a b sides
    fin_cases d <;> decide
  have cover : front s t univ ⊆ front s t {a,b} ∪ front s t {opp a,opp b} := by
    intro p mp
    obtain ⟨m,i,_,e⟩ := mem_filter.mp mp
    have h := active_iff.mpr ⟨p,m,e⟩
    rcases x.2.2 i with e'|e'|e'|e'|e'|e' <;> subst i
    · contradiction
    · contradiction
    · exact mem_union_left _ (mem_filter.mpr ⟨m,_,by simp,e⟩)
    · exact mem_union_left _ (mem_filter.mpr ⟨m,_,by simp,e⟩)
    · exact mem_union_right _ (mem_filter.mpr ⟨m,_,by simp,e⟩)
    · exact mem_union_right _ (mem_filter.mpr ⟨m,_,by simp,e⟩)
  have size := (card_le_card cover).trans (card_union_le _ _)
  have f := proj_card s t x.1
  have g := proj_card s t x.2.1
  rw [(opp_facts d).2] at g
  rw [stationary off,stationary idle] at f g
  have v := tight_strip x.1 off idle
  have w := tight_strip x.2.1 idle (by rwa [(opp_facts d).2])
  unfold span at w v ⊢
  rw [(opp_facts d).2] at w
  have h := need_bound s t
  unfold need at h
  omega

theorem reserve_step (s : Strategy) (d : D) (t : ℕ)
    (prior : ∀ k < t+1, ¬splitAt s k) :
    high s t + span s t d + 4 ≤ high s (t+1) + span s (t+1) d := by
  have many := before_split s t (fun k e => prior k (by omega))
  have st := high_step s t
  have mono : span s t d ≤ span s (t+1) d := span_mono s d (Nat.le_succ t)
  by_cases eq : (moves s t).card=3
  · have p := axis_present eq (prior _ (Nat.lt_succ_self _)) d
    have x : H s t d ≤ H s (t+1) d := peak_mono _ _ (Nat.le_succ t)
    have y : H s t (opp d) ≤ H s (t+1) (opp d) := peak_mono _ _ (Nat.le_succ t)
    unfold active at p
    unfold span
    omega
  · omega

theorem reserve_span (s : Strategy) (d : D) (rt : r ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) :
    high s r + span s r d + 4*(t:ℤ) ≤ high s t + span s t d + 4*(r:ℤ) := by
  induction t,rt using Nat.le_induction with
  | base => exact le_rfl
  | succ k hk ih =>
    have := ih (fun i hi => prior i (by omega))
    have := reserve_step s d k prior
    omega

theorem reserve_four (s : Strategy) (d : D) (late : 3 ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) :
    4*(t:ℤ)+4 ≤ high s t + span s t d := by
  have w := opening_width s d 2 (by decide)
  change ((2:ℕ):ℤ)+1 ≤ span s 3 d at w
  have a := reserve_span s d late prior
  have z := third_high s
  omega

theorem both_endpoints (h : sides a b c) (x : active s t a) (y : active s t b) :
    2*(M s t a + M s t b) = H s t a + H s t b := by
  have p := active_mass x
  have q := active_mass y
  have z : bonus a = 1 - bonus b := by
    rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  rw [z] at p
  linarith

theorem strip_four (off : ¬active s t d) (idle : ¬active s t (opp d))
    (prior : ∀ k < t+1, ¬splitAt s k) : high s t ≤ 2*(t:ℤ) + 2*span s t d := by
  let a := left d
  let b := left (left d)
  have x : sides a b d ∧ sides (opp a) (opp b) (opp d) ∧
      a ∉ ({d,opp d} : Finset D) ∧ b ∉ ({d,opp d} : Finset D) ∧
      opp a ∉ ({d,opp d} : Finset D) ∧ opp b ∉ ({d,opp d} : Finset D) := by
    unfold a b sides
    fin_cases d <;> decide
  have sub : moves s t ⊆ univ \ {d,opp d} := by
    intro i m
    have w := (mem_filter.mp m).2
    refine mem_sdiff.mpr ⟨mem_univ _,?_⟩
    simp only [mem_insert,mem_singleton]
    rintro (rfl|rfl) <;> contradiction
  have cnt := before_split s t (fun i e => prior i (by omega))
  have big : 4 ≤ (moves s t).card := by
    by_contra! e
    exact (axis_present (s:=s) (n:=t) (by omega) (prior _ (by omega)) d).elim off idle
  have eq := eq_of_subset_of_card_le sub (by
    have size : (univ \ {d,opp d}).card = 4 := by fin_cases d <;> decide
    omega)
  have act (i : D) (m : i ∉ ({d,opp d} : Finset D)) : active s t i := by
    have e : i ∈ moves s t := by rw [eq]; exact mem_sdiff.mpr ⟨mem_univ _,m⟩
    exact (mem_filter.mp e).2
  have u := both_endpoints x.1 (act a x.2.2.1) (act b x.2.2.2.1)
  have v := both_endpoints x.2.1 (act _ x.2.2.2.2.1) (act _ x.2.2.2.2.2)
  have w := double_strip off idle
  rw [side_mass s t x.1] at w
  rw [side_high s t x.1]
  unfold span at w ⊢
  omega

theorem fan_width (s : Strategy) (d : D) (t : ℕ) (prior : ∀ k < t, ¬splitAt s k) :
    high s t ≤ 5*span s t d ∧ 2*(t:ℤ)+2 ≤ 3*span s t d + 1 ∨ t=0 := by
  induction t with
  | zero => exact Or.inr rfl
  | succ t ih =>
    left
    have pre := fun k (hk : k < t) => prior k (by omega)
    have v := along s d t
    have m : span s t d ≤ span s (t+1) d := span_mono s d (Nat.le_succ t)
    by_cases inc : span s t d < span s (t+1) d
    · rcases ih pre with h|rfl
      · omega
      · have zero : high s 0 = 0 := sum_eq_zero fun i _ => (peak_zero _ s).trans (origin_val i).2
        have w : span s 0 d = 0 := by
          unfold span
          rw [show H s 0 d = 0 from (peak_zero _ s).trans (origin_val d).2,
            show H s 0 (opp d) = 0 from (peak_zero _ s).trans (origin_val _).2]
          decide
        omega
    · have h : H s t d ≤ H s (t+1) d := peak_mono _ _ (Nat.le_succ _)
      have g : H s t (opp d) ≤ H s (t+1) (opp d) := peak_mono _ _ (Nat.le_succ _)
      have off : ¬active s t d := by unfold active; unfold span at inc; omega
      have idle : ¬active s t (opp d) := by unfold active; unfold span at inc; omega
      have late : 3 ≤ t := by
        by_contra! bad
        have bound := opening_width s d t bad
        change (t:ℤ)+1 ≤ span s (t+1) d at bound
        have two := two_block off idle
        change span s t d + 3 ≤ _ at two
        omega
      have a := reserve_four s d late pre
      have b := strip_four off idle prior
      omega

/- Simultaneous charges at the most recent missed steps. -/
noncomputable def pause (s : Strategy) (t : ℕ) (i : D) : ℕ :=
  (insert 0 ((range t).filter fun k => ¬active s k i)).max' (insert_nonempty _ _)

noncomputable def paid (s : Strategy) (t : ℕ) (i : D) :=
  M s (pause s t i) i

theorem pause_cases (s : Strategy) (t : ℕ) (i : D) :
    pause s t i = 0 ∨ pause s t i < t ∧ ¬active s (pause s t i) i := by
  have e : pause s t i ∈ insert 0 ((range t).filter fun k => ¬active s k i) :=
    max'_mem _ _
  simpa only [mem_insert,mem_filter,mem_range] using e

theorem paid_cap (s : Strategy) (i : D) (rt : r ≤ t) :
    H s r i + t = H s t i + r ∨ H s r i ≤ 2*paid s t i + 1 - bonus i := by
  by_cases ge : r ≤ pause s t i
  · right
    exact le_trans (peak_mono _ _ ge) (bonus_upper s (pause s t i) i)
  left
  symm
  apply height_run rt
  intro k kr kt
  by_contra h
  have le : k ≤ pause s t i := le_max' _ k (mem_insert_of_mem
    (mem_filter.mpr ⟨mem_range.mpr kt,h⟩))
  omega

theorem history (s : Strategy) (t : ℕ) (A S : Finset D)
    (apart : ∀ i ∈ A, i ∉ S) (x : c ∈ S) (y : opp c ∈ S)
    (le : ∀ i ∈ A, pause s t i ≤ n) :
    3 + ∑ i ∈ A, paid s t i ≤ credit s n S := by
  classical
  induction A using Finset.strongInductionOn generalizing S n with
  | _ A ih =>
    rcases eq_empty_or_nonempty A with e|h
    · rw [e,sum_empty,add_zero]
      exact (away_credit s c x y).trans (credit_mono s S (Nat.zero_le n))
    obtain ⟨i,mi,big⟩ := exists_max_image A (pause s t) h
    have small (j : D) (e : j ∈ A.erase i) := big j (mem_erase.mp e).2
    have out := apart i mi
    have pre := ih (A.erase i) (erase_ssubset mi) (n:=pause s t i)
    rw [←add_sum_erase A _ mi]
    have ineq : credit s (pause s t i) S ≤ credit s n S := credit_mono s S (le i mi)
    rcases pause_cases s t i with z|⟨_,off⟩
    · have cost : paid s t i = 0 := by
        unfold paid
        rw [z]
        exact (peak_zero _ s).trans (origin_val _).1
      have w := pre S (fun j e => apart j (mem_erase.mp e).2) x y small
      omega
    have w := pre (S:=insert i S) (by
      intro j e m
      exact (mem_insert.mp m).elim (mem_erase.mp e).1 (apart j (mem_erase.mp e).2))
      (mem_insert_of_mem x) (mem_insert_of_mem y) small
    have eq : front s (pause s t i) S = front s (pause s t i) (insert i S) := by
      apply restricted (subset_insert _ _)
      intro j m a
      exact (mem_insert.mp m).resolve_left (fun g => off (g ▸ a))
    apply le_trans _ ineq
    unfold credit mass at w ⊢
    rw [←eq,sum_insert out] at w
    unfold paid at w ⊢
    omega

theorem history_at (s : Strategy) (t : ℕ) (A S : Finset D)
    (apart : ∀ i ∈ A, i ∉ S) (x : c ∈ S) (y : opp c ∈ S) :
    3 + ∑ i ∈ A, paid s t i ≤ credit s t S := by
  apply history s t A S apart x y
  intro i _
  have := pause_cases s t i
  omega

theorem paid_need (s : Strategy) (t : ℕ) (A S : Finset D)
    (out : c ∉ A) (out' : opp c ∉ A) (apart : ∀ i ∈ S, i ∉ A)
    (all : ∀ i, active s t i → i ∈ A ∨ i ∈ S) :
    need s t + ∑ i ∈ A, paid s t i ≤ ((front s t S).card : ℤ) + mass s t A := by
  have hist := history_at (c:=c) s t A (univ \ A)
    (fun i e g => (mem_sdiff.mp g).2 e)
    (mem_sdiff.mpr ⟨mem_univ _,out⟩) (mem_sdiff.mpr ⟨mem_univ _,out'⟩)
  have eq : front s t S = front s t (univ \ A) := by
    apply restricted (by intro i e; exact mem_sdiff.mpr ⟨mem_univ _,apart i e⟩)
    exact fun i m h => (all i h).resolve_left (mem_sdiff.mp m).2
  have add : mass s t (univ \ A) + mass s t A = mass s t univ :=
    sum_sdiff (subset_univ _)
  unfold credit at hist
  rw [←eq] at hist
  have := seen_le s t
  unfold need
  omega

theorem fresh_capacity (act : active s n d) :
    ((front s n {d}).card : ℤ) + M s n d ≤ M s (n+1) (left d) + M s (n+1) (right d) + bonus d := by
  let u := M s n d + 1 - bonus d - M s (n+1) (right d)
  let v := M s (n+1) (left d)
  have sub (p : V) (mp : p ∈ front s n {d}) : value (left d) p ∈ Icc u v := by
    have hit := (past_active p mp).1
    have h := lower_sum mp
    have l : value (left d) p ≤ M s (n+1) (left d) := peak_lb _ hit
    have r : value (right d) p ≤ M s (n+1) (right d) := peak_lb _ hit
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

theorem next_mass (act : active s n d) :
    M s n d + M s (n+1) d = H s n d + bonus d := by
  have u := bonus_upper s n d
  have v := bonus_upper s (n+1) d
  have x := short_step s n d
  have y := short_step s (n+1) d
  change 2*M s n d - bonus d ≤ H s n d at x
  change 2*M s (n+1) d - bonus d ≤ H s (n+1) d at y
  have w := height_change s n d
  unfold active at act
  omega

theorem open_side (h : sides i j k) (u : active s t i) (v : active s t j)
    (off : ¬active s t k) :
    ((front s t {i}).card : ℤ) + H s t i ≤ M s t j + M s t k + 1 + M s t i := by
  have lin : ((front s t {i}).card : ℤ) + M s t i ≤
      M s (t+1) j + M s (t+1) k + bonus i := by
    rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩
    · exact fresh_capacity u
    · have := fresh_capacity u
      omega
  rw [stationary off] at lin
  have eq := next_mass v
  have w := both_endpoints h u v
  have z : bonus i + bonus j = 1 := by
    rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases i <;> decide
  omega

theorem split_accounts (h : pattern s t a b c) :
    M s t a + M s t b + M s t (opp b) + paid s t (opp a) + 1 ≤ t ∧
    2*M s t (opp a) + M s t c + paid s t a + paid s t b + 2 ≤ (t:ℤ)+bonus (opp a) ∧
    M s t c + M s t (opp c) + M s t (opp b) + paid s t (opp a) +
      paid s t a + paid s t b + 2 ≤ t ∧
    H s t a - M s t b + M s t (opp b) + M s t (opp c) +
      paid s t (opp a) + paid s t b + 1 ≤ t ∧
    H s t b - M s t a + M s t c + M s t (opp b) +
      paid s t (opp a) + paid s t a + 1 ≤ t := by
  obtain ⟨q,r,f⟩ := pat_quiet h
  have ne : a ≠ b ∧ a ≠ opp a ∧ b ≠ opp a ∧ c ≠ a ∧ c ≠ b ∧ c ≠ opp a ∧
      opp c ≠ a ∧ opp c ≠ b ∧ opp c ≠ opp a := by
    rcases h.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  obtain ⟨ab,ak,bk,ca,cb,ck,xa,xb,xk⟩ := ne
  have both := paid_need (c:=c) s t {opp a} {a,b} (by simp [ck]) (by simp [xk])
    (by simp [ak,bk]) (by
      intro i e
      rcases h.2.2.2.2 i e with w|w|w <;> simp [w])
  have proj := proj_card s t h.1
  rw [stationary q,stationary r] at proj
  unfold need at both
  rw [side_mass s t h.1] at both
  simp [mass] at both
  constructor
  · omega
  have iso := paid_need (c:=c) s t {a,b} {opp a} (by simp [ca,cb]) (by simp [xa,xb])
    (by simp [ak.symm,bk.symm]) (by
      intro i e
      rcases h.2.2.2.2 i e with w|w|w <;> simp [w])
  have cost : ((front s t {opp a}).card : ℤ) + M s t (opp a) ≤
      M s t (opp b) + M s t (opp c) + bonus (opp a) := by
    have rel : sides (opp a) (opp b) (opp c) := by
      rcases h.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
    rcases rel with ⟨u,v⟩|⟨u,v⟩
    · rw [u] at f ⊢
      rw [v] at r ⊢
      exact single_capacity h.2.2.2.1 f r
    · rw [u] at f ⊢
      rw [v] at r ⊢
      have := single_capacity h.2.2.2.1 r f
      omega
  unfold need at iso
  rw [side_mass s t h.1] at iso
  simp [mass,ab] at iso
  constructor
  · omega
  have none := paid_need (c:=c) s t {a,b,opp a} ∅ (by simp [ca,cb,ck])
    (by simp [xa,xb,xk]) (by simp) (by
      intro i e
      rcases h.2.2.2.2 i e with w|w|w <;> simp [w])
  have z : front s t ∅ = ∅ := by simp [front]
  unfold need at none
  rw [side_mass s t h.1] at none
  simp [mass,z,ab,ak,bk] at none
  constructor
  · omega
  constructor
  · have m := paid_need (c:=c) s t {b,opp a} {a} (by simp [cb,ck]) (by simp [xb,xk])
      (by simp [ab,ak]) (by
        intro i e
        rcases h.2.2.2.2 i e with w|w|w <;> simp [w])
    have l := open_side h.1 h.2.1 h.2.2.1 q
    unfold need at m
    rw [side_mass s t h.1] at m
    simp [mass,bk] at m
    omega
  · have m := paid_need (c:=c) s t {a,opp a} {b} (by simp [ca,ck]) (by simp [xa,xk])
      (by simp [ab.symm,bk]) (by
        intro i e
        rcases h.2.2.2.2 i e with w|w|w <;> simp [w])
    have rev : sides b a (opp c) := by
      rcases h.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
    have l := open_side rev h.2.2.1 h.2.1 r
    unfold need at m
    rw [side_mass s t h.1] at m
    simp [mass,ak] at m
    omega

/- A finite necessary test for a first split at t+1. The variables in smallRow
   are extents A B K Y C X for a b (opp a) (opp b) c (opp c). Bills for (opp a)
   a b need only be retained up to two for the check at date four. -/
def earlyCap (h t bill b : ℤ) := min 4 (max (h+4-t) (2*bill+1-b))

def smallRow (t d q : ℤ) : Prop :=
  ∀ aa bb : Fin 6, let A : ℤ := aa.val; let B : ℤ := bb.val
  2*A+q ≤ t → 2*B-q ≤ t →
  ∀ yy : Fin 6, let Y : ℤ := yy.val
  A+B+Y+1 ≤ t →
  ∀ cc : Fin 6, let C : ℤ := cc.val
  2*B-A+Y+C+1-q ≤ t →
  ∀ xx : Fin 6, let X : ℤ := xx.val
  C+X+Y+2 ≤ t → 2*A-B+Y+X+1+q ≤ t →
  ∀ kk : Fin 6, let K : ℤ := kk.val
  2*K+C+2 ≤ t+d →
  3*t+5 ≤ 2*(A+B+K)-q + min t (2*X+d) + min t (2*Y+d) + min t (2*C+1-d) →
  ∀ dd ee ff : Fin 3,
  let D' : ℤ := dd.val; let E : ℤ := ee.val; let F : ℤ := ff.val
  A+B+Y+D'+1 ≤ t →
  2*K+C+E+F+2 ≤ t+d →
  C+X+Y+D'+E+F+2 ≤ t →
  2*A-B+Y+X+D'+F+1+q ≤ t →
  2*B-A+C+Y+D'+E+1-q ≤ t →
  earlyCap (2*A+q) t E (1-d) + earlyCap (2*B-q) t F d + earlyCap (2*K-q) t D' d +
    min 4 (2*X+d) + min 4 (2*Y+d) + min 4 (2*C+1-d) < 17

set_option maxRecDepth 8000 in
set_option synthInstance.maxSize 4096 in
instance smallCheck (t d q : ℤ) : Decidable (smallRow t d q) := by
  dsimp only [smallRow]
  infer_instance

set_option maxRecDepth 16000 in
set_option maxHeartbeats 10000000 in
theorem check_rows : ∀ k : Fin 11, 4 ≤ k.val → ∀ j : Fin 2,
    smallRow k.val j.val ((2*(j.val:ℤ)-1)*((k.val:ℤ)%2)) := by decide

theorem bill_nonneg (s : Strategy) (t : ℕ) (i : D) : 0 ≤ paid s t i :=
  nonneg s _ _

theorem early_cap (s : Strategy) (d : D) (ht : 4 ≤ t) :
    H s 4 d ≤ earlyCap (H s t d) t (min 2 (paid s t d)) (bonus d) := by
  have u := height_rate s 4 d
  have b : bonus d = 0 ∨ bonus d = 1 := by unfold bonus; split <;> simp
  have x := paid_cap s d ht
  unfold earlyCap
  omega

theorem small_nat {z : ℤ} {m : ℕ} (lo : 0 ≤ z) (hi : z < m) :
    ∃ a : Fin m, (a.val:ℤ) = z := by
  exact ⟨⟨z.toNat,by omega⟩,Int.toNat_of_nonneg lo⟩

theorem mass_digit (s : Strategy) (i : D) (small : t ≤ 10) :
    ∃ a : Fin 6, (a.val:ℤ) = M s t i := by
  apply small_nat (nonneg s t i)
  have := height_rate s t i
  have := short_step s t i
  split at this <;> omega

theorem paid_digit (s : Strategy) (i : D) (t : ℕ) :
    ∃ a : Fin 3, (a.val:ℤ) = min 2 (paid s t i) :=
  small_nat (by have := bill_nonneg s t i; omega) (by omega)

theorem prefix_five (s : Strategy) (t : ℕ) (start : 4 ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) :
    3*(t:ℤ)+5 ≤ high s t := by
  have run := over_span (s:=s) (t:=4) (n:=t) start 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  have := fourth_high s (fun k e => prior k (by omega))
  omega

theorem split_four (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k) : 4 ≤ t := by
  obtain ⟨a,b,c,h⟩ := orient sp
  obtain ⟨p,i,z,_⟩ := split_accounts h
  have y := nonneg s t (opp b)
  have l := bill_nonneg s t (opp a)
  have m := bill_nonneg s t a
  have n := bill_nonneg s t b
  have d : bonus (opp a) ≤ 1 := by unfold bonus; split <;> decide
  have w := nonneg s t c
  have tot := total_bound s t
  rw [side_mass s t h.1] at tot
  have early := prefix_high s t (split_late sp) prior
  omega

set_option maxHeartbeats 320000 in
theorem split_eleven (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k) : 11 ≤ t := by
  by_contra! bad
  have st := split_four sp prior
  obtain ⟨a,b,c,h⟩ := orient sp
  have signs : bonus a = 1 - bonus (opp a) ∧ bonus b = bonus (opp a) ∧
      bonus c = bonus (opp a) ∧ bonus (opp c) = 1 - bonus (opp a) ∧
      bonus (opp b) = 1 - bonus (opp a) := by
    rcases h.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  obtain ⟨sa,sb,sc,sx,sy⟩ := signs
  let q := (2*bonus (opp a)-1)*((t:ℤ)%2)
  have ha : H s t a = 2*M s t a + q := by
    have w := active_mass h.2.1
    rw [sa] at w
    unfold q
    linarith
  have hb : H s t b = 2*M s t b - q := by
    have w := active_mass h.2.2.1
    rw [sb] at w
    unfold q
    omega
  have hk : H s t (opp a) = 2*M s t (opp a) - q := by
    have w := active_mass h.2.2.2.1
    unfold q
    omega
  obtain ⟨j,ej⟩ := small_nat (z:=bonus (opp a)) (m:=2)
    (by unfold bonus; split <;> decide) (by unfold bonus; split <;> decide)
  have row : smallRow t (bonus (opp a)) q := by
    have row' := check_rows ⟨t,bad⟩ st j
    rw [ej] at row'
    exact row'
  obtain ⟨v0,w0⟩ := mass_digit s a (show t ≤ 10 by omega)
  obtain ⟨v1,w1⟩ := mass_digit s b (show t ≤ 10 by omega)
  obtain ⟨v2,w2⟩ := mass_digit s (opp b) (show t ≤ 10 by omega)
  obtain ⟨v3,w3⟩ := mass_digit s c (show t ≤ 10 by omega)
  obtain ⟨v4,w4⟩ := mass_digit s (opp c) (show t ≤ 10 by omega)
  obtain ⟨v5,w5⟩ := mass_digit s (opp a) (show t ≤ 10 by omega)
  obtain ⟨v6,w6⟩ := paid_digit s (opp a) t
  obtain ⟨v7,w7⟩ := paid_digit s a t
  obtain ⟨v8,w8⟩ := paid_digit s b t
  obtain ⟨p,i,z,f,g⟩ := split_accounts h
  rw [ha] at f
  rw [hb] at g
  have pk := bill_nonneg s t (opp a)
  have pa := bill_nonneg s t a
  have pb := bill_nonneg s t b
  have size (j : D) : H s t j ≤ min (t:ℤ) (2*M s t j + 1 - bonus j) :=
    le_min (height_rate _ _ _) (bonus_upper _ _ _)
  have x := size (opp c)
  have y := size (opp b)
  have u := size c
  rw [sx,show 2*M s t (opp c)+1-(1-bonus (opp a)) =
    2*M s t (opp c)+bonus (opp a) by omega] at x
  rw [sy,show 2*M s t (opp b)+1-(1-bonus (opp a)) =
    2*M s t (opp b)+bonus (opp a) by omega] at y
  rw [sc] at u
  have lt := prefix_five s t st prior
  rw [side_high s t h.1,ha,hb,hk] at lt
  have hi : 3*(t:ℤ)+5 ≤ 2*(M s t a + M s t b + M s t (opp a))-q +
      min (t:ℤ) (2*M s t (opp c)+bonus (opp a)) +
      min (t:ℤ) (2*M s t (opp b)+bonus (opp a)) +
      min (t:ℤ) (2*M s t c+1-bonus (opp a)) := by linarith only [lt,x,y,u]
  have pk2 : min 2 (paid s t (opp a)) ≤ paid s t (opp a) := min_le_right _ _
  have pa2 : min 2 (paid s t a) ≤ paid s t a := min_le_right _ _
  have pb2 : min 2 (paid s t b) ≤ paid s t b := min_le_right _ _
  have low := row v0 v1 (by rw [w0,←ha]; exact height_rate _ _ _)
    (by rw [w1,←hb]; exact height_rate _ _ _) v2 (by rw [w0,w1,w2]; linarith only [p,pk])
    v3 (by rw [w1,w0,w2,w3]; linarith only [g,pk,pa])
    v4 (by rw [w3,w4,w2]; linarith only [z,pk,pa,pb]) (by rw [w0,w1,w2,w4]; linarith only [f,pk,pb])
    v5 (by rw [w5,w3]; linarith only [i,pa,pb]) (by rw [w0,w1,w5,w4,w2,w3]; exact hi)
    v6 v7 v8 (by rw [w0,w1,w2,w6]; linarith only [p,pk2])
    (by rw [w5,w3,w7,w8]; linarith only [i,pa2,pb2]) (by rw [w3,w4,w2,w6,w7,w8]; linarith only [z,pk2,pa2,pb2])
    (by rw [w0,w1,w2,w4,w6,w8]; linarith only [f,pk2,pb2]) (by rw [w1,w0,w3,w2,w6,w7]; linarith only [g,pk2,pa2])
  try dsimp only at low
  rw [w0,w1,w2,w3,w4,w5,w6,w7,w8,←ha,←hb,←hk,←sa] at low
  have cap (j : D) : H s 4 j ≤ min 4 (2*M s t j + 1 - bonus j) := by
    refine le_min (height_rate s 4 j) ?_
    exact le_trans (peak_mono _ _ st) (bonus_upper _ _ _)
  have cx := cap (opp c)
  have cy := cap (opp b)
  have cc := cap c
  rw [sx,show 2*M s t (opp c)+1-(1-bonus (opp a)) =
    2*M s t (opp c)+bonus (opp a) by omega] at cx
  rw [sy,show 2*M s t (opp b)+1-(1-bonus (opp a)) =
    2*M s t (opp b)+bonus (opp a) by omega] at cy
  rw [sc] at cc
  have d := early_cap s b st
  rw [sb] at d
  have last := fourth_high s (fun i e => prior i (by omega))
  rw [side_high s 4 h.1] at last
  linarith only [last,low,early_cap s a st,d,early_cap s (opp a) st,cx,cy,cc]

/- A pair of active directions requires a strict loss on some axis. -/
def balanced (s : Strategy) (n : ℕ) :=
  ∀ d, 2*(n:ℤ) ≤ high s n - span s n d

theorem weak_need (ok : balanced s n) (d : D) :
    M s n d + M s n (opp d) + 1 ≤ need s n := by
  let a := left d
  let b := left (left d)
  have h : sides a b d := by unfold a b sides; fin_cases d <;> decide
  have f (i : D) : H s n i + H s n (opp i) ≤ 2*(M s n i + M s n (opp i))+1 := by
    have x := bonus_upper s n i
    have y := bonus_upper s n (opp i)
    have t : bonus i + bonus (opp i) = 1 := by fin_cases i <;> decide
    omega
  have l := f a
  have r := f b
  have k := ok d
  unfold span at k
  rw [side_high s n h] at k
  unfold need
  rw [side_mass s n h]
  omega

theorem equality_case (ok : balanced s n) (h : sides a b c)
    (lim : need s n ≤ M s n c + M s n (opp c) + 1) :
    H s n a = 2*M s n a + 1 - bonus a ∧ H s n b = 2*M s n b + 1 - bonus b := by
  have bx := bonus_upper s n a
  have by' := bonus_upper s n b
  have bu := bonus_upper s n (opp a)
  have bv := bonus_upper s n (opp b)
  have u : bonus a + bonus (opp a) = 1 := by fin_cases a <;> decide
  have v : bonus b + bonus (opp b) = 1 := by fin_cases b <;> decide
  have z := ok c
  unfold span at z
  rw [side_high s n h] at z
  unfold need at lim
  rw [side_mass s n h] at lim
  omega

theorem no_close (x : active s n i) (y : active s n (left i))
    (pair : ∀ j, active s n j → j=i ∨ j=left i) (ok : balanced s n) : False := by
  have eq : front s n {i,left i} = front s n univ := by
    apply restricted (subset_univ _)
    intro j _ h
    simpa using pair j h
  have ne : right i ≠ i ∧ right i ≠ left i ∧
      opp (right i) ≠ i ∧ opp (right i) ≠ left i := by fin_cases i <;> decide
  have off : ¬active s n (right i) := fun g => (pair _ g).elim ne.1 ne.2.1
  have idle : ¬active s n (opp (right i)) :=
    fun g => (pair _ g).elim ne.2.2.1 ne.2.2.2
  have h : sides i (left i) (right i) := Or.inl ⟨rfl,rfl⟩
  have f := proj_card s n h
  rw [eq,stationary off,stationary idle] at f
  have u := equality_case ok h ((need_bound s n).trans f)
  have v := both_endpoints h x y
  have sign : bonus i + bonus (left i) = 1 := by fin_cases i <;> decide
  omega

theorem no_far (ne : i ≠ j) (act : active s n i) (pair : ∀ x, active s n x → x=i ∨ x=j)
    (rn : r ≤ n) (kick : r=0 ∨ ∃ u, r=u+1 ∧ ¬active s u j)
    (run : ∀ k, r ≤ k → k < n → active s k i)
    (far : j = opp (left i) ∨ j = opp (right i)) (safe : balanced s n) : False := by
  have close : left i ≠ j ∧ right i ≠ j := by
    rcases far with rfl|rfl <;> fin_cases i <;> decide
  have x := different i
  have h := single_capacity act (fun a => (pair _ a).elim x.1 close.1)
      (fun a => (pair _ a).elim x.2.1 close.2)
  have g := last_charge ne pair rn kick

  have impossible (b c : D) (hb : j = opp c) (rel : sides i b c)
      (edge : ∀ v, height b v = height i v + 2*value j v) : False := by
    have limit : ((front s n {i}).card : ℤ) + M s n i ≤
        M s n b + M s n c + bonus i := by
      rcases rel with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> omega
    have bound := transverse (k:=b) (j:=j) rn run
      (by rcases rel with l|l; exact Or.inl l.1; exact Or.inr l.1) edge
    have line := drift rn run edge
    rw [hb] at g bound line
    have equal := (equality_case safe rel (by omega)).2
    have z := bonus_upper s n i
    have t : bonus i + bonus b = 1 := by
      rcases rel with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases i <;> decide
    have enough := weak_need safe c
    omega
  rcases far with u|u
  · exact impossible (right i) (left i) u (Or.inr ⟨rfl,rfl⟩) (by
      intro v
      rw [u,flip,(adjacent_rel i v).2]
      omega)
  · exact impossible (left i) (right i) u (Or.inl ⟨rfl,rfl⟩) (by
      intro v
      rw [u,flip,(adjacent_rel i v).1]
      omega)

theorem weak_pair (ne : i ≠ j) (a : active s n i) (b : active s n j)
    (pair : ∀ x, active s n x → x=i ∨ x=j) (safe : balanced s n) : False := by
  classical
  have rev := fun x h => (pair x h).symm
  rcases positions i j ne with oppo|ccw|cw|⟨far,far'⟩
  · subst j
    have c := opposite_capacity i pair
    have z := weak_need safe i
    omega
  · subst j
    exact no_close a b pair safe
  · subst i
    exact no_close b a rev safe
  let P := fun r => r ≤ n ∧ ∀ k, r ≤ k → k < n → active s k i ∧ active s k j
  have ex : ∃ r, P r := ⟨n,le_rfl,fun _ x y => False.elim ((not_lt_of_ge x) y)⟩
  obtain ⟨r,hr,first⟩ : ∃ r, P r ∧ ∀ z < r, ¬P z :=
    ⟨Nat.find ex,Nat.find_spec ex,fun _ h => Nat.find_min ex h⟩
  have h₁ := no_far ne a pair hr.1 (s:=s)
  have h₂ := no_far ne.symm b rev hr.1 (s:=s)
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

theorem weak_many (safe : balanced s n) : 3 ≤ (moves s n).card := by
  by_contra! small
  have two : 1 < (moves s n).card := by
    have a := weak_need safe 0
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
    have g := weak_need safe d
    have l := nonneg s n (opp d)
    omega
  have card : (moves s n).card = 2 := by omega
  obtain ⟨i,j,ne,eq⟩ := card_eq_two.mp card
  have iff (x : D) : active s n x ↔ x = i ∨ x = j := by
    have h : x ∈ moves s n ↔ active s n x := by simp [moves]
    rw [←h,eq]
    simp
  exact weak_pair ne ((iff i).mpr (Or.inl rfl)) ((iff j).mpr (Or.inr rfl))
    (fun x h => (iff x).mp h) safe

theorem prior_surplus (s : Strategy) (t : ℕ) (pos : 0 < t)
    (prior : ∀ k < t, ¬splitAt s k) (d : D) :
    2*(t:ℤ)+1 ≤ high s t - span s t d := by
  induction t,pos using Nat.le_induction with
  | base =>
    have a := height_rate s 1 d
    have b := height_rate s 1 (opp d)
    have c := first_high s
    change 2*((1:ℕ):ℤ)+1 ≤ high s 1 - span s 1 d
    unfold span
    omega
  | succ k _ ih =>
    have p := fun i (h : i < k) => prior i (by omega)
    have u := ih p
    have v := track_step s k d (before_split s k p) (prior k (by omega))
    unfold span at *
    omega

theorem surplus_next (s : Strategy) (t : ℕ) (moves' : 3 ≤ (moves s t).card)
    (high' : ∀ i, 2*(t:ℤ)+1 ≤ high s t - span s t i) :
    balanced s (t+1) ∧ (high s t % 2 = 0 →
      ∀ i, 2*((t+1:ℕ):ℤ)+1 ≤ high s (t+1) - span s (t+1) i) := by
  have step := high_step s t
  constructor
  · intro i
    have := high' i
    have := height_change s t i
    have := height_change s t (opp i)
    unfold span at *
    omega
  · intro even i
    have := high' i
    have := height_change s t i
    have := height_change s t (opp i)
    unfold span at *
    by_contra! bad
    have := move_parity (s:=s) (n:=t) (d:=i) (by unfold active; omega)
    have := move_parity (s:=s) (n:=t) (d:=opp i) (by unfold active; omega)
    omega

theorem post_split (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k) :
    3 ≤ (moves s (t+1)).card ∧ (high s t % 2 = 0 → 3 ≤ (moves s (t+2)).card) := by
  have e := split_late sp
  have q := surplus_next s t sp.1.ge (prior_surplus s t (by omega) prior)
  have a := weak_many q.1
  exact ⟨a,fun h => weak_many (surplus_next s (t+1) a (q.2 h)).1⟩

/- From the first split to the first turn with a single advancing direction. -/
theorem relaxed_cost (stop : Contained (play s m)) (tn : t ≤ n) (one : sole s n d)
    (ok : 4*(t:ℤ) ≤ high s t + span s t d + 1) :
    4*need s n + t + 1 ≤ (rim (burn s m)).card := by
  have ax := axis_upper s d tn
  unfold span at ok
  have ex : ∃ r, t ≤ r ∧ r < n ∧ ¬active s r d := by
    by_contra! all
    have h := height_run tn all
    have l := lag one
    omega
  obtain ⟨r,tr,rn,miss⟩ := ex
  have c := missing_charge rn.le miss one
  have a := bonus_upper s t d
  have b : M s t d ≤ M s r d := peak_mono _ _ tr
  have k := shape_cost stop one
  omega

theorem gain_after (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k)
    (tu : t+2 ≤ u) (fund : ∀ d, 2*(u:ℤ)+2*t ≤ high s t + span s t d + 3) :
    high s t + 2*(u:ℤ) + 2 ≤ high s u + 2*(t:ℤ) := by
  have hi := prefix_five s t (by have := split_eleven sp prior; omega) prior
  induction u,tu using Nat.le_induction with
  | base =>
    have ht := high_step s t
    rw [sp.1] at ht
    have hv : high s (t+2) = high s (t+1) + (moves s (t+1)).card := high_step s (t+1)
    have := (post_split sp prior).1
    omega
  | succ k tk ih =>
    have l := ih (by intro i; have := fund i; omega)
    have two := two_or_more (s:=s) (n:=k) (by omega) (by
      intro i
      have := span_mono s i (show t ≤ k by omega)
      have := fund i
      unfold span at *
      omega)
    have e := high_step s k
    omega

theorem later_single (stop : Contained (play s m)) (sp : splitAt s t)
    (prior : ∀ k < t, ¬splitAt s k) (tu : t+2 ≤ u)
    (fund : ∀ d, 2*(u:ℤ)+2*t ≤ high s t + span s t d + 3) :
    ∃ n d, u ≤ n ∧ sole s n d ∧
      (high s t - 2*(t:ℤ)+4)/2 ≤ need s n ∧
      4*need s n + u + 1 ≤ (rim (burn s m)).card := by
  have pre := prefix_five s t (by have := split_eleven sp prior; omega) prior
  have l := gain_after sp prior tu fund
  obtain ⟨n,un,h,d,one⟩ := find_one (s:=s) (t:=u) stop (by omega)
  have w := span_mono s d (show t ≤ u by omega)
  have y := fund d
  have a := relaxed_cost stop un one (by omega)
  have b := total_bound s n
  refine ⟨n,d,un,one,?_,a⟩
  unfold need
  omega

theorem reserve_five (s : Strategy) (d : D) (late : 4 ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) :
    4*(t:ℤ)+5 ≤ high s t + span s t d := by
  have p := fun i (e : i < 4) => prior i (by omega)
  have w := fan_width s d 4 p
  have a := reserve_span s d late prior
  have z := fourth_high s p
  omega

theorem split_cost (stop : Contained (play s m)) (sp : splitAt s t)
    (prior : ∀ k < t, ¬splitAt s k) :
    4*((high s t - 2*(t:ℤ)+4)/2) + t + 5 ≤ (rim (burn s m)).card := by
  have late := split_eleven sp prior
  obtain ⟨n,d,_,_,h,x⟩ := later_single (u:=t+4) stop sp prior (by omega) (by
    intro i
    have := reserve_five s i (by omega) prior
    omega)
  omega

theorem unconditional56 (stop : Contained (play s m)) : 56 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have late := split_eleven sp prior
  have hi := prefix_five s t (by omega) prior
  have cost := split_cost stop sp prior
  omega

theorem time56 (stop : Contained (play s m)) : 56 ≤ m :=
  (unconditional56 stop).trans ((card_le_card (rim_walls stop)).trans (walls_card s m))

theorem run38 (stop : Contained (play s m)) :
    ∃ d n u l, 13 < u ∧ u ≤ n ∧ n ≤ l ∧ l ≤ m ∧ sole s n d ∧
      19 ≤ n-u ∧ 19 ≤ l-n ∧ ∀ i, u ≤ i → i < l → active s i d := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have late := split_eleven sp prior
  have hi := prefix_five s t (by omega) prior
  obtain ⟨n,d,tn,one,h,_⟩ := later_single (u:=t+4) stop sp prior (by omega) (by
    intro i
    have := reserve_five s i (by omega) prior
    omega)
  have q := reserve_five s d (t:=t) (by omega) prior
  have x := gain_after (u:=t+2) sp prior le_rfl (by
    intro i
    have := reserve_five s i (by omega) prior
    omega)
  have p := span_mono s d (show t ≤ t+2 by omega)
  have ok : 4*((t+2:ℕ):ℤ) ≤ high s (t+2) + H s (t+2) d + H s (t+2) (opp d) := by
    unfold span at *
    omega
  obtain ⟨u,l,tu,un,nl,lm,leftSide,rightSide,all⟩ :=
    long_interval stop one (show t+2 ≤ n by omega) ok
  exact ⟨d,n,u,l,by omega,un,nl,lm,one,by omega,by omega,all⟩
theorem conditional908 (stop : Contained (play s m))
    (noSplit : ∀ i < 260, ¬splitAt s i)
    (early : 243 ≤ high s 64) : 908 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have lower : 260 ≤ t := le_of_not_gt (fun a => noSplit t a sp)
  have run := over_span (s:=s) (t:=64) (n:=t) (by omega) 3
    (fun i _ hi => before_split s i (fun k hk => prior k (lt_trans hk hi)))
  obtain ⟨n,d,_,_,cost,k⟩ := later_single (u:=t+19) stop sp prior (by omega) (by
    intro i
    have wd := fan_width s i 64 (fun k e => prior k (by omega))
    have spn := reserve_span s i (show 64 ≤ t by omega) prior
    omega)
  omega

/- A quadratic lower bound for additional sites reached from one date. -/
theorem count_new (s : Strategy) (j : ℕ) :
    ((burn s j).card : ℤ) + need s j ≤ (burn s (j+1)).card := by
  have dis : Disjoint (burn s j) (front s j univ) := by
    refine disjoint_left.mpr ?_
    intro p m h
    obtain ⟨_,i,_,k⟩ := mem_filter.mp h
    exact (lt_irrefl _) (k p m)
  have sub : burn s j ∪ front s j univ ⊆ burn s (j+1) :=
    union_subset (burn_mono s (Nat.le_succ j)) (filter_subset _ _)
  have x := card_le_card sub
  rw [card_union_of_disjoint dis] at x
  have := need_bound s j
  omega

theorem restart_delay {q : ℕ} (one : sole s n d) (start : t ≤ n)
    (bound : 2*(n:ℤ)+2*(q:ℤ)-1 ≤ high s n)
    (ok : 4*(t:ℤ) ≤ high s t + span s t d + 1) : t+2*q+1 ≤ n := by
  have ex : ∃ r, t ≤ r ∧ r < n ∧ ¬active s r d := by
    by_contra! all
    have h := height_run start all
    have l := lag one
    have w := axis_upper s d start
    unfold span at ok
    omega
  obtain ⟨r,lo,rn,off⟩ := ex
  have hit := missing_charge rn.le off one
  have speed : H s n d + ((r+1:ℕ):ℤ) ≤ H s (r+1) d + n := by
    suffices gen : ∀ j, r+1 ≤ j → H s j d + ((r+1:ℕ):ℤ) ≤ H s (r+1) d + j from gen n rn
    intro j h
    induction j,h using Nat.le_induction with
    | base => exact le_refl _
    | succ k _ ih =>
      have := height_change s k d
      omega
  have low := bonus_upper s (r+1) d
  rw [stationary off] at low
  have outside : high s n ≤ H s n d + 2*(mass s n univ - M s n d) + 2 + bonus d := by
    have h0 := bonus_upper s n 0
    have h1 := bonus_upper s n 1
    have h2 := bonus_upper s n 2
    have h3 := bonus_upper s n 3
    have h4 := bonus_upper s n 4
    have h5 := bonus_upper s n 5
    unfold high mass
    rw [six,six]
    fin_cases d <;> simp [bonus] at h0 h1 h2 h3 h4 h5 ⊢ <;> omega
  unfold need at hit
  omega

theorem advance_quota {q : ℕ} (hi : 2*(n:ℤ)+2*(q:ℤ)-2 ≤ high s n) (pos : 1 ≤ q) :
    (burn s n).card + q ≤ (burn s (n+1)).card ∧ high s n + 1 ≤ high s (n+1) := by
  have f := need_bound s n
  have h := total_bound s n
  have z := count_new s n
  unfold need at f z
  obtain ⟨p,g⟩ := card_pos.mp (show 0 < (front s n univ).card by omega)
  obtain ⟨i,_,act⟩ := nonzero p g
  have w : 0 < (moves s n).card := card_pos.mpr
    ⟨i,mem_filter.mpr ⟨mem_univ _,act⟩⟩
  have := high_step s n
  omega

theorem taper (q : ℕ) (hi : 2*(n:ℤ)+2*(q:ℤ)-1 ≤ high s n) :
    (burn s n).card + q*(q+1) ≤ (burn s (n+2*q)).card := by
  induction q generalizing n with
  | zero => simp
  | succ q ih =>
    have first := advance_quota (s:=s) (q:=q+1) (n:=n) (by omega) (by omega)
    have second := advance_quota (s:=s) (q:=q+1) (n:=n+1) (by omega) (by omega)
    change (burn s (n+1)).card + (q+1) ≤ (burn s (n+2)).card ∧
        high s (n+1) + 1 ≤ high s (n+2) at second
    have later := ih (n:=n+2) (by omega)
    rw [show n+2*(q+1)=n+2+2*q by omega,show (q+1)*(q+1+1) = q*(q+1)+2*(q+1) by ring]
    omega

theorem plateau {q : ℕ} (pos : 0 < q)
    (start : 2*(t:ℤ)+2*(q:ℤ)-1 ≤ high s t)
    (fund : ∀ i, 4*(t:ℤ) ≤ high s t + span s t i + 1)
    (j : ℕ) (a : t ≤ j) (b : j ≤ t+2*q+1) :
    2*(j:ℤ)+2*(q:ℤ)-1 ≤ high s j ∧
      (burn s t).card + (j-t)*q ≤ (burn s j).card := by
  induction j,a using Nat.le_induction with
  | base => exact ⟨start,by simp⟩
  | succ k hk ih =>
    obtain ⟨lo,sz⟩ := ih (by omega)
    have two : 2 ≤ (moves s k).card := by
      have total := total_bound s k
      have f := need_bound s k
      unfold need at f
      obtain ⟨p,g⟩ := card_pos.mp (show 0 < (front s k univ).card by omega)
      obtain ⟨i,_,act⟩ := nonzero p g
      by_contra! tiny
      have one : sole s k i := by
        refine ⟨act,?_⟩
        intro j m
        by_contra ne
        have more : 1 < (moves s k).card := one_lt_card.mpr
          ⟨j,mem_filter.mpr ⟨mem_univ _,m⟩,i,mem_filter.mpr ⟨mem_univ _,act⟩,ne⟩
        omega
      have := restart_delay (q:=q) one hk lo (fund i)
      omega

    have z := (advance_quota (s:=s) (n:=k) (q:=q) (by omega) pos).1
    have := high_step s k
    rw [show k+1-t=k-t+1 by omega,add_mul,one_mul]
    exact ⟨by omega,by omega⟩

theorem quadratic {q : ℕ} (pos : 0 < q)
    (start : 2*(t:ℤ)+2*(q:ℤ)-1 ≤ high s t)
    (fund : ∀ i, 4*(t:ℤ) ≤ high s t + span s t i + 1) :
    (burn s t).card + 3*q^2 + 2*q ≤ (burn s (t+4*q+1)).card := by
  obtain ⟨a,b⟩ := plateau pos start fund (t+2*q+1) (by omega) le_rfl
  have h := taper q a
  rw [show t+2*q+1-t=2*q+1 by omega] at b
  rw [show t+4*q+1=t+2*q+1+2*q by omega,
    show (burn s t).card + 3*q^2 + 2*q =
      (burn s t).card + (2*q+1)*q + q*(q+1) by ring]
  omega

/- Entry conditions for the site counts. Only the last theorem in this section
   takes the two finite search hypotheses. -/
theorem clean11 (s : Strategy) : ∀ k < 11, ¬splitAt s k := by
  intro k hk
  induction k using Nat.strong_induction_on with
  | h k ih =>
    intro sp
    have := split_eleven sp (fun i e => ih i e (by omega))
    omega

theorem opening13 (s : Strategy) (j : ℕ) (hj : j < 13) : 3 ≤ (moves s j).card := by
  by_cases sp : splitAt s 11
  · by_cases e : j=12
    · subst j
      exact (post_split sp (clean11 s)).1
    exact before_split s j (fun i l => clean11 s i (by omega))
  · exact before_split s j (by
      intro i e
      by_cases u : i=11
      · rwa [u]
      · exact clean11 s i (by omega))

theorem start14 (s : Strategy) :
    47 ≤ high s 14 ∧ ∀ i, 57 ≤ high s 14 + span s 14 i := by
  have pre := clean11 s
  have lo := prefix_five s 11 (by decide) pre
  have a := high_step s 11
  have b := high_step s 12
  have c := high_step s 13
  change high s 12 = _ at a
  change high s 13 = _ at b
  change high s 14 = _ at c
  have u := opening13 s 11 (by decide)
  have v := opening13 s 12 (by decide)
  have ax (i : D) : 55 ≤ high s 13 + span s 13 i := by
    have := reserve_five s i (by decide) pre
    have := span_mono s i (by decide : 11 ≤ 13)
    omega
  have w := two_or_more (s:=s) (n:=13) (by omega) (by
    intro i
    have := ax i
    unfold span at this
    omega)
  refine ⟨?_,fun i => ?_⟩
  · by_cases h : splitAt s 11
    · by_cases z : high s 11 = 38
      · have t := (post_split h pre).2 (by omega)
        change 3 ≤ (moves s 13).card at t
        omega
      · omega
    · have p : ∀ i < 12, ¬splitAt s i := by
        intro i e
        by_cases f : i = 11
        · rwa [f]
        · exact pre i (by omega)
      by_cases h' : splitAt s 12
      · have t := (post_split h' p).1
        change 3 ≤ (moves s 13).card at t
        omega
      · have t := before_split s 13 (by
          intro i e
          by_cases z : i = 12
          · rwa [z]
          · exact p i (by omega))
        omega
  · have := ax i
    have := span_mono s i (by decide : 13 ≤ 14)
    omega

theorem mass_one (s : Strategy) : 2 ≤ mass s 1 univ := by
  have hi := first_high s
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

theorem mass_three (s : Strategy) : 6 ≤ mass s 3 univ := by
  have a := third_high s
  have b := fourth_high s (fun i e => clean11 s i (by omega))
  have x := total_bound s 3
  by_contra! small
  have large : 4 ≤ (moves s 3).card := by
    have := high_step s 3
    change high s 4 = _ at this
    omega
  have exacts (i : D) : H s 3 i = 2*M s 3 i + 1 - bonus i := by
    have h0 := bonus_upper s 3 0
    have h1 := bonus_upper s 3 1
    have h2 := bonus_upper s 3 2
    have h3 := bonus_upper s 3 3
    have h4 := bonus_upper s 3 4
    have h5 := bonus_upper s 3 5
    unfold high at a
    unfold mass at small
    rw [six] at a small
    fin_cases i <;> simp [bonus] at h0 h1 h2 h3 h4 h5 ⊢ <;> omega
  have sub : moves s 3 ⊆ {3,4,5} := by
    intro i m
    have e := move_parity (mem_filter.mp m).2
    have u := exacts i
    have z : bonus i = 0 := by
      have : bonus i = 0 ∨ bonus i = 1 := by unfold bonus; split <;> decide
      omega
    fin_cases i <;> first | decide | contradiction
  have := card_le_card sub
  have : ({3,4,5} : Finset D).card = 3 := by decide
  omega

def baseline (j : ℕ) : ℕ :=
  if j=0 then 2 else if j=1 then 3 else if j=2 then 4 else if j=3 then 5 else
  if j≤63 then (j+7)/2 else if j≤260 then (j+53)/2 else 157

theorem start_quota (s : Strategy) (j : ℕ) (small : j < 64)
    (lo : 4 ≤ j → 3*(j:ℤ)+5 ≤ high s j) : (baseline j:ℤ) ≤ need s j := by
  unfold need baseline
  split
  next e =>
    subst j
    have z : mass s 0 univ = 0 := sum_eq_zero fun i _ => (peak_zero _ s).trans (origin_val i).1
    omega
  split
  next e => subst j; have := mass_one s; omega
  split
  next e => subst j; have := mass_two s; omega
  split
  next e => subst j; have := mass_three s; omega
  have high' := total_bound s j
  rw [if_pos (by omega : j ≤ 63)]
  omega

theorem add_up (s : Strategy) (n : ℕ)
    (lo : ∀ j < n, (baseline j:ℤ) ≤ need s j) :
    1 + ∑ j ∈ range n, baseline j ≤ (burn s n).card := by
  induction n with
  | zero =>
    have := card_pos.mpr (show (burn s 0).Nonempty from ⟨_,origin_burn s 0⟩)
    rw [range_zero,sum_empty]
    omega
  | succ i ih =>
    have h := ih (fun j e => lo j (by omega))
    have f := lo i (by omega)
    have z := count_new s i
    rw [sum_range_succ]
    omega

theorem reached420 (s : Strategy) : 420 ≤ (burn s 56).card := by
  obtain ⟨lo,w⟩ := start14 s
  have pre : 100 ≤ (burn s 15).card := by
    refine le_trans (by decide : 100 ≤ 1 + ∑ j ∈ range 15, baseline j) (add_up s 15 ?_)
    intro j small
    apply start_quota s j (by omega)
    intro low
    by_cases late : j = 14
    · subst j
      omega
    have run := over_span (s:=s) (t:=4) (n:=j) low 3
      (fun i _ e => opening13 s i (by omega))
    have := fourth_high s (fun i e => clean11 s i (by omega))
    omega
  have two := two_or_more (s:=s) (n:=14) (by omega) (by
    intro i
    have := w i
    unfold span at this
    omega)
  have next := high_step s 14
  change high s 15 = _ at next
  have more := quadratic (s:=s) (t:=15) (q:=10) (by decide) (by omega) (by
    intro i
    have := w i
    have := span_mono s i (by decide : 14 ≤ 15)
    omega)
  change (burn s 15).card + 3*10^2 + 2*10 ≤ (burn s 56).card at more
  omega

theorem bounded_goal (s : Strategy) (n : ℕ) (small : n < 420) :
    ∃ t : ℕ, n < (play s t).1.card :=
  ⟨56,lt_of_lt_of_le small (reached420 s)⟩

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem conditional99430 (noSplit : ∀ i < 260, ¬splitAt s i)
    (early : 243 ≤ high s 64) : 99430 ≤ (burn s 908).card := by
  have hi (j : ℕ) (a : 64 ≤ j) (b : j ≤ 260) : 3*(j:ℤ)+51 ≤ high s j := by
    have x := over_span (s:=s) a 3 (fun i _ e =>
      before_split s i (fun k g => noSplit k (by omega)))
    omega
  have w (i : D) : 1076 ≤ high s 260 + span s 260 i := by
    have wd := fan_width s i 64 (fun k e => noSplit k (by omega))
    have spn := reserve_span s i (by decide : 64 ≤ 260) noSplit
    omega
  have many : 3 ≤ (moves s 261).card := by
    by_cases h : splitAt s 260
    · exact (post_split h noSplit).1
    · apply before_split
      intro i e
      by_cases u : i=260
      · rwa [u]
      · exact noSplit i (by omega)
  have step := before_split s 260 noSplit
  have ht := high_step s 260
  have ht' := high_step s 261
  change high s 261 = _ at ht
  change high s 262 = _ at ht'
  have full := hi 260 (by decide) le_rfl
  have run (j : ℕ) (a : 262 ≤ j) (b : j ≤ 279) :
      high s 260 + 2*(j:ℤ) + 2 ≤ high s j + 520 := by
    induction j,a using Nat.le_induction with
    | base => omega
    | succ j ge ih =>
      have r := ih (by omega)
      have y := two_or_more (s:=s) (n:=j) (by omega) (by
        intro i
        have := span_mono s i (show 260 ≤ j by omega)
        have := w i
        unfold span at *
        omega)
      have := high_step s j
      omega
  have pre : 25169 ≤ (burn s 279).card := by
    refine le_trans (by decide : 25169 ≤ 1 + ∑ j ∈ range 279, baseline j) (add_up s 279 ?_)
    intro j e
    by_cases small : j < 64
    · exact start_quota s j small (fun a => prefix_five s j a (fun k g => noSplit k (by omega)))
    have bound := total_bound s j
    unfold need baseline
    by_cases le : j ≤ 260
    · have := hi j (by omega) le
      split_ifs <;> omega
    · have l : 2*(j:ℤ)+312 ≤ high s j := by
        by_cases eq : j = 261
        · subst j
          omega
        · have := run j (by omega) (by omega)
          omega
      split_ifs <;> omega
  have end' := run 279 (by decide) le_rfl
  have more := quadratic (s:=s) (t:=279) (q:=157) (by decide) (by omega) (by
    intro i
    have := w i
    have := span_mono s i (by decide : 260 ≤ 279)
    omega)
  change (burn s 279).card + 3*157^2 + 2*157 ≤ (burn s 908).card at more
  omega
end Front
end Bio.hexagonal_grid_firefighter_one_per_turn

#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.move_parity
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.third_high
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.fourth_high
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.fan_width
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.history
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.paid_need
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_accounts
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.check_rows
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_eleven
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.clean11
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.weak_many
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.post_split
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.split_cost
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.unconditional56
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.time56
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.run38
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.conditional908
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.restart_delay
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.quadratic
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.reached420
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.bounded_goal
#print axioms Bio.hexagonal_grid_firefighter_one_per_turn.Front.conditional99430
```
