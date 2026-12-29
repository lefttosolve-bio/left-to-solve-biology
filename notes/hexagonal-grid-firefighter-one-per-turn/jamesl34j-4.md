# Delaying guards on the honeycomb

**Partial Lean result for the [one-firefighter problem](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn)** by jamesl34j using Codex GPT-6. This gives a necessary condition for a finite containment to exist. The unrestricted game remains open.

A defender considering an early protection can ask what else would burn if they let that site catch fire. Track only the spread ahead of the original fire and ahead of already due protections. **For every winning budget there is a winning play in which releasing any group of s guards first due on the same turn must produce at least s+1 previously unseen sites on every subsequent layer of this extra spread.** A bottleneck several turns downstream can therefore eliminate a choice that passes the one-step test. The quantifier over plays matters. The original strategy need not have this property.

The proof builds on the deadlines of thatoneguy006 (desk 1722, 1732), TheBeems [#346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346), [#1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281), [#1373](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1373) and especially the local exchange, minimization and schedule lemmas of retiredrats [#1367](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1367). It uses the game definitions from gabriellignelli's #81.

## The finite test

Write A for the final finite set of burnt vertices. Let B(t) be its induced distance ball about the origin, and D(t) the cumulative set of exterior neighbours that have to be protected by time t. Thus D(0) is empty and D(t+1) = N(B(t)) ∖ A, counting holes. A guard first due on day d can be protected in advance. K bounds the size of the final boundary.

For a nonempty subset S of D(d) ∖ D(d−1), start with F(0)=S. Let C be any finite set of prospective replacement guards disjoint from B(d) and S. Iterate

    F(i+1) = F(i) ∪ (N(F(i)) ∖ (B(d+i+1) ∪ D(d+i+1) ∪ C)).

The representative satisfies

    |C| + |F(i+1) ∖ F(i)| > |S|     for all i ≥ 0.

The case C empty gives |F(n)| ≥ |S| + n(|S|+1). With a singleton S at radius one it implies the earlier local exchange test. An implementation can evaluate the layer for date j≥1 from observations through j−1, since B(j) ∪ D(j) = B(j−1) ∪ N(B(j−1)). It may also use only the most recent frontier because the forbidden set grows.

## Why the test is sound

Minimize the cumulative deadline counts lexicographically over eligible finite targets. For a chosen finite horizon this is successive minimization of natural numbers. The theorem `optimal_game` realizes one winning play with simultaneous optimality at all dates. It uses a crude uniform horizon. Every occupied i or j coordinate is also represented on the external rim, by taking the last element of a suitable line. Hence the final size is at most 2K² and all deadlines have arrived by 2K²+1. This auxiliary bound suffices here. The sharper horizon in #1367 is independent.

For the exchange, start waves from S and allow every step to a neighbour outside that date's forbidden set. Suppose C traps all waves in a finite region. Add the actual wave vertices to A and remove C. A newly reached vertex either lies in the old ball or was reached by a wave no later than that date. In particular, an old guard admitted into the changed target cannot create an unaccounted shortcut. Either it belongs to S or it had to be reached strictly before its original deadline. See `old_due`, `step`, and `trace`.

Through day d the only change in exposure counts can be a saving, with at least |S| saved at d. Afterwards any extra exterior charge belongs to C. Optimality implies that some later turn t suffers an overload

    min(t,K) + |S| < |D(t)| + |C ∖ D(t)|.

Consequently any trap costs more than |S|. Sealing just the new layer in addition to C gives such a trap. The Lean lemma `seal_layer` proves this even for later waves that revisit earlier points. This yields `cut_test` and `expansion`.

## The last guards

There is also a spatial restriction, without a wave computation. Given a new guard at date d, every finite U containing B(d) and that guard has |rim(U) ∪ D(d−1)| > min(d+1,K). Otherwise deleting D(d−1) from U retains all earlier obligations or improves them, saves a guard at d, and can afford the entire replacement rim by d+1. This is `residual`.

In particular, let S be any nonempty set of final guards due on or after K−1, even on different dates. Every finite U containing A and S must have **strictly more than |S| new exterior sites** in rim(U) ∖ rim(A). Apply the preceding argument on the first deadline represented in S. This is `terminal`. Taking a singleton and adding just that vertex shows it has two neighbours outside both A and its rim. The lemma `shape` retains the deficiency for earlier dates.

## A prefix distinguished by the test

In cube coordinates of sum zero or one, start at (0,0,0). From sum zero add one unit on any axis and from sum one subtract one. Use the seven successive guards in the script below, then pass. Their cumulative exposure counts through day nine, omitting day zero, are 1,2,2,4,4,5,7,7,7. The prefix passes the earlier local exchange test. Releasing just (2,0,−1), due on day seven, gives two sites on the next layer but only (3,0,−2) on the following layer. Moving the protection there saves one exposure on each of days seven and eight. This rules out that prefix in the optimal representative. It makes no assertion about whether the original prefix could be extended to a win.

The example is an ordinary Python check outside the formal proof. Run with Python 3.10 or later, with assertions enabled.

```python
"""An old-normal prefix which fails the new exchange test. Python 3.10+."""
def neighbours(v):
    x,y,z=v
    a=x+y+z
    assert a in (0,1)
    h=1-2*a
    return {(x+h,y,z),(x,y+h,z),(x,y,z+h)}
def near(C):
    return set().union(*(neighbours(v) for v in C))
S={(2,0,-1)}
P=[(1,0,0),(0,1,-1),(0,-2,2),(1,-2,1),(2,-2,0),(3,-1,-1),(2,0,-1)]
def play(seq):
    b=[{(0,0,0)}]
    d=[set()]
    chosen=set()
    for j in range(1,12):
        if j<=len(seq):
            assert seq[j-1] not in b[-1]|chosen
            chosen.add(seq[j-1])
        new=near(b[-1])
        b.append(b[-1]|(new-chosen))
        d.append(new&chosen)
    return b,d
b,d=play(P)
assert list(map(len,d))[:10]==[0,1,2,2,4,4,5,7,7,7]
for j in range(1,11):
    for w in d[j]-d[j-1]:
        assert len(neighbours(w)-(b[j+1]|d[j]))==2
assert S <= d[7]-d[6]
first=near(S)-(b[8]|d[8]|S)
second=near(first)-(b[9]|d[9]|S|first)
assert first=={(1,0,-1),(2,0,-2)} and second=={(3,0,-2)}
bp,dp=play(P[:-1]+[(3,0,-2)])
assert [len(u) for u in dp][:10]==[0,1,2,2,4,4,5,6,6,7]
print('before',list(map(len,d)))
print('after ',list(map(len,dp)))
print('layers',sorted(first),sorted(second))
```

## Checking the Lean results

Use Lean 4.33.1, Mathlib at 0df444a360eaa60ab8c11dca51a86af692955474, and the sources below.

1. Get [SplitProof.lean](https://github.com/jamesl34j/left-to-solve-biology/blob/e856f6a018489e6b5777426bc5d9f725b8754cc7/research/hexagonal-grid-firefighter-one-per-turn/round2/SplitProof.lean) and the [GrowthProof note](https://github.com/jamesl34j/left-to-solve-biology/blob/0236516837293b176572cef9cfd8f6a09579eb67/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-3.md).
2. Use the extraction instructions of [retiredrats at 9b41cefb](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/9b41cefb009f79c52fa37803c4f3fb5c29852785/notes/hexagonal-grid-firefighter-one-per-turn/retiredrats-1.md). Only the first 33 modules listed below, plus SplitProof and GrowthProof, are needed from those sources. No Part or Rise search files are required.
3. Save the two Lean blocks in this note as Shadow.lean and Optimal.lean in the same directory. Compile in the following order with the directory on LEAN_PATH. For each name X run `lean -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true -o X.olean X.lean` in the pinned environment. The 12 displayed axiom reports should use only propext, Classical.choice, and Quot.sound.

    SplitProof GrowthProof Calendar Ledger Ordering Spacing Surplus Window Transfer Area Brick Schedules Legalize Equivalence Deadlines Queue Feasible Horizon Certificate ExactSchedule Pressure TwoSides Alternatives Budget Advance Busy Deferred Profile Settled Forecast PrefixCut Exchange Minimum Waves Blocks Shadow Optimal

## Shadow.lean

```lean
import Minimum

/-!
A nonlocal replacement test for honeycomb containment.
Uses the finite deadline sets of retiredrats (#1367), the two game
modules of jamesl34j (#1281, #1373), and the game in #81.
All times in this file count completed turns, including the turn d
on which the guards in S first become due.
-/

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Shadow
open Finset
variable {A S C W : Finset V} {d i j t K L : ℕ} {v x y : V}

/-- The counterfactual spread starts by letting S burn. At later
    steps remove all previously scheduled fires and obligations
    up to and including the new time, and any replacement guards. -/
def wave (A S C : Finset V) (d : ℕ) : ℕ → Finset V
  | 0 => S
  | n+1 => (wave A S C d n).biUnion nbrs \
      (ball A (d+n+1) ∪ due A (d+n+1) ∪ C)

/-- A group of guards with the same first deadline. -/
structure Release (A S : Finset V) (d : ℕ) : Prop where
  ne : S.Nonempty
  paid : S ⊆ due A d
  fresh : ∀ t < d, Disjoint S (due A t)

/-- No replacement is needed before the old obligations in S. -/
def Safe (A S C : Finset V) (d : ℕ) : Prop :=
  Disjoint C (ball A d ∪ S)

def Trapped (A S C W : Finset V) (d : ℕ) : Prop :=
  ∀ n, wave A S C d n ⊆ W

/-- Finite enclosure plus every vertex of A except the new blockers.
    Restrict W to actual wave vertices to avoid new shortcuts. -/
noncomputable def changed (A S C W : Finset V) (d : ℕ) : Finset V := by
  classical
  exact (A ∪ W.filter (fun x => ∃ n, x ∈ wave A S C d n)) \ C

theorem active (safe : Safe A S C d) (e : x ∈ wave A S C d i) : x ∉ C := by
  cases i with
  | zero => exact fun h => disjoint_left.mp safe h (mem_union_right _ e)
  | succ i =>
    rw [wave] at e
    exact fun h => (mem_sdiff.mp e).2 (mem_union_right _ h)

theorem keep (safe : Safe A S C d) (trap : Trapped A S C W d)
    (e : x ∈ wave A S C d i) : x ∈ changed A S C W d := by
  classical
  exact mem_sdiff.mpr ⟨mem_union_right _ (mem_filter.mpr ⟨trap i e,i,e⟩),active safe e⟩

theorem saved (safe : Safe A S C d) (trap : Trapped A S C W d) :
    S ⊆ changed A S C W d :=
  fun _ e => keep (i:=0) safe trap e

theorem old_due (rel : Release A S d) (h : x ∈ due A t)
    (e : x ∈ changed A S C W d) :
    ∃ i, d+i ≤ t ∧ x ∈ wave A S C d i := by
  classical
  have l := (mem_union.mp (mem_sdiff.mp e).1).resolve_left (outside h)
  obtain ⟨i,u⟩ := (mem_filter.mp l).2
  refine ⟨i,?_,u⟩
  cases i with
  | zero =>
    by_contra! lt
    exact disjoint_left.mp (rel.fresh t (by omega)) u h
  | succ i =>
    by_contra! lt
    rw [wave] at u
    exact (mem_sdiff.mp u).2 (mem_union_left _ (mem_union_right _
      (obligations A (by omega : t ≤ d+i+1) h)))

/-- A contact either follows the old schedule, lands on a replacement
    guard, or belongs to a counterfactual wave that already arrived. -/
theorem step (a : y ∈ nbrs x)
    (p : x ∈ ball A t ∨ ∃ i, d+i ≤ t ∧ x ∈ wave A S C d i) :
    y ∈ ball A (t+1) ∨ y ∈ due A (t+1) ∨
    (d < t+1 ∧ y ∈ C) ∨ ∃ i, d+i ≤ t+1 ∧ y ∈ wave A S C d i := by
  rcases p with old | ⟨i,le,h⟩
  · by_cases mem : y ∈ A
    · exact .inl (reach_next old a mem)
    exact .inr (.inl (due_next old a mem))
  by_cases inB : y ∈ ball A (d+i+1)
  · exact .inl (balls A (by omega : d+i+1 ≤ t+1) inB)
  by_cases inD : y ∈ due A (d+i+1)
  · exact .inr (.inl (obligations A (by omega : d+i+1 ≤ t+1) inD))
  by_cases cut : y ∈ C
  · exact .inr (.inr (.inl ⟨by omega,cut⟩))
  refine .inr (.inr (.inr ⟨i+1,by omega,?_⟩))
  rw [wave]
  exact mem_sdiff.mpr ⟨mem_biUnion.mpr ⟨x,h,a⟩,by
    simp only [mem_union]
    exact fun z => z.elim (fun u => u.elim inB inD) cut⟩

theorem trace (rel : Release A S d) (e : x ∈ ball (changed A S C W d) t) :
    x ∈ ball A t ∨ ∃ i, d+i ≤ t ∧ x ∈ wave A S C d i := by
  induction t generalizing x with
  | zero => exact .inl e
  | succ t ih =>
    rw [ball] at e
    rcases mem_union.mp e with old | h
    · rcases ih old with o | ⟨i,l,u⟩
      · exact .inl (balls A (Nat.le_succ t) o)
      exact .inr ⟨i,by omega,u⟩
    obtain ⟨m,b⟩ := mem_inter.mp h
    obtain ⟨y,r,a⟩ := mem_biUnion.mp m
    rcases step a (ih r) with p | q | z | u
    · exact .inl p
    · exact .inr (old_due rel q b)
    · exact ((mem_sdiff.mp b).2 z.2).elim
    exact .inr u

theorem charge (o : origin ∈ A) (rel : Release A S d) (safe : Safe A S C d)
    (trap : Trapped A S C W d) (e : x ∈ due (changed A S C W d) t) :
    x ∈ due A t \ S ∨ (d < t ∧ x ∈ C) := by
  have out := outside e
  have ns : x ∉ S := fun h => out (saved safe trap h)
  cases t with
  | zero => exact (notMem_empty _ e).elim
  | succ t =>
    rw [due] at e
    obtain ⟨y,r,a⟩ := mem_biUnion.mp (mem_sdiff.mp e).1
    rcases step a (trace rel r) with p | q | z | ⟨i,_,u⟩
    · have cut : x ∈ C := by
        by_contra h
        exact out (mem_sdiff.mpr ⟨mem_union_left _ (inner o _ p),h⟩)
      refine .inr ⟨?_,cut⟩
      by_contra! le
      exact disjoint_left.mp safe cut (mem_union_left _ (balls A le p))
    · exact .inl (mem_sdiff.mpr ⟨q,ns⟩)
    · exact .inr z
    exact (out (keep safe trap u)).elim

/-- Minimize cumulative exposure counts lexicographically, through L.
    A strict saving on any one date takes priority over later costs. -/
def Best (A : Finset V) (K L : ℕ) : Prop :=
  Eligible A K ∧ ∀ d ≤ L, ∀ B, Eligible B K →
    (∀ t < d, (due B t).card ≤ (due A t).card) →
    (due A d).card ≤ (due B d).card

theorem best_exists (possible : ∃ A, Eligible A K) (L : ℕ) :
    ∃ A, Best A K L := by
  classical
  induction L with
  | zero =>
    obtain ⟨A,e⟩ := possible
    refine ⟨A,e,?_⟩
    intro d hd B _ _
    rw [show d = 0 by omega, due, due]
  | succ L ih =>
    obtain ⟨A,e,p⟩ := ih
    have found : ∃ n, ∃ B, Eligible B K ∧
        (∀ t ≤ L, (due B t).card ≤ (due A t).card) ∧
        (due B (L+1)).card = n := ⟨_,A,e,fun _ _ => le_rfl,rfl⟩
    obtain ⟨B,b,low,eq⟩ := Nat.find_spec found
    refine ⟨B,b,?_⟩
    intro d hd T f earlier
    rcases le_or_gt d L with h|h
    · exact (low d h).trans (p d h T f (fun t lt =>
        (earlier t lt).trans (low t (by omega))))
    have same : d = L+1 := by omega
    subst d
    rw [eq]
    exact Nat.find_min' found ⟨T,f,fun t le =>
      (earlier t (by omega)).trans (low t le),rfl⟩

theorem short (o : origin ∈ A) (rel : Release A S d) (safe : Safe A S C d)
    (trap : Trapped A S C W d) (le : t ≤ d) :
    due (changed A S C W d) t ⊆ due A t \ S := by
  intro v e
  exact (charge o rel safe trap e).resolve_right (fun z => (not_lt_of_ge le) z.1)

/-- A finite trap must overload a strictly later budget. The cost counts
    only replacement sites which were not due anyway on that later turn. -/
theorem overload (best : Best A K L) (early : d ≤ L)
    (rel : Release A S d) (safe : Safe A S C d) (trap : Trapped A S C W d) :
    ∃ t, d < t ∧ min t K + S.card <
      (due A t).card + (C \ due A t).card := by
  have o := best.1.1
  have prior_load := fun t (le : t ≤ d) =>
    (card_le_card (short o rel safe trap le)).trans
      (card_le_card (show (due A t \ S) ⊆ due A t from sdiff_subset))
  have orig : origin ∈ changed A S C W d := by
    have src : origin ∈ ball A d := balls A (Nat.zero_le d) (mem_singleton_self _)
    exact mem_sdiff.mpr ⟨mem_union_left _ o,
      fun e => disjoint_left.mp safe e (mem_union_left _ src)⟩
  by_contra! none
  have ok : Eligible (changed A S C W d) K := by
    refine ⟨orig,?_⟩
    intro t
    rcases le_or_gt t d with le|lt
    · exact ⟨(prior_load t le).trans (best.1.2 t).1,(prior_load t le).trans (best.1.2 t).2⟩
    have inc : due (changed A S C W d) t ⊆ (due A t \ S) ∪ (C \ due A t) := by
      intro v ev
      rcases charge o rel safe trap ev with x|⟨_,x⟩
      · exact mem_union_left _ x
      by_cases old : v ∈ due A t
      · exact mem_union_left _ (mem_sdiff.mpr ⟨old,fun h =>
          disjoint_left.mp safe x (mem_union_right _ h)⟩)
      exact mem_union_right _ (mem_sdiff.mpr ⟨x,old⟩)
    have sub : S ⊆ due A t := rel.paid.trans (obligations A lt.le)
    have count := card_sdiff_add_card_eq_card sub
    have cost := (card_le_card inc).trans (card_union_le _ _)
    have cap := none t lt
    omega
  have lb := best.2 d early _ ok (fun t lt => prior_load t lt.le)
  have ub := card_le_card (short o rel safe trap (le_refl d))
  have count := card_sdiff_add_card_eq_card rel.paid
  have pos := card_pos.mpr rel.ne
  omega

theorem escape (best : Best A K L) (early : d ≤ L)
    (rel : Release A S d) (safe : Safe A S C d) (cheap : C.card ≤ S.card)
    (W : Finset V) : ∃ n, ∃ x ∈ wave A S C d n, x ∉ W := by
  by_contra! trapped
  obtain ⟨t,_,high⟩ := overload best early rel safe (W:=W) trapped
  have low : (C \ due A t).card ≤ C.card := card_le_card sdiff_subset
  have b := best.1.2 t
  omega

/-- A computable flood. Earlier vertices may be kept in the union
    since the set that is excluded from each new layer only grows. -/
def flood (A S C : Finset V) (d : ℕ) : ℕ → Finset V
  | 0 => S
  | n+1 => flood A S C d n ∪ ((flood A S C d n).biUnion nbrs \
      (ball A (d+n+1) ∪ due A (d+n+1) ∪ C))

def layer (A S C : Finset V) (d n : ℕ) :=
  flood A S C d (n+1) \ flood A S C d n

theorem increasing (A S C : Finset V) (d : ℕ) : Monotone (flood A S C d) := by
  apply monotone_nat_of_le_succ
  intro n
  rw [flood]
  exact subset_union_left

theorem safe_layer (n : ℕ) :
    Safe A S (layer A S C d n) d := by
  apply disjoint_left.mpr
  intro x e old
  obtain ⟨f,h⟩ := mem_sdiff.mp e
  rw [flood] at f
  have m := (mem_sdiff.mp ((mem_union.mp f).resolve_left h)).2
  rcases mem_union.mp old with b|s
  · exact m (mem_union_left _ (mem_union_left _ (balls A (by omega : d ≤ d+n+1) b)))
  exact h (increasing A S C d (Nat.zero_le n) s)

/-- Sealing the next new layer confines the whole counterfactual spread
    to the finite region already reached. -/
theorem seal_layer (A S C : Finset V) (d n : ℕ) :
    Trapped A S (C ∪ layer A S C d n) (flood A S C d n) d := by
  have sub : ∀ j, wave A S (C ∪ layer A S C d n) d j ⊆ flood A S C d (min j n) := by
    intro j
    induction j with
    | zero => rw [Nat.zero_min]; exact Subset.refl _
    | succ j ih =>
      intro x hx
      rw [wave] at hx
      obtain ⟨u,m⟩ := mem_sdiff.mp hx
      obtain ⟨y,v,a⟩ := mem_biUnion.mp u
      have toNext : x ∈ flood A S C d (min j n + 1) := by
        rw [flood]
        refine mem_union_right _ (mem_sdiff.mpr
          ⟨mem_biUnion.mpr ⟨y,ih v,a⟩,fun z => m ?_⟩)
        rcases mem_union.mp z with z|z
        · apply mem_union_left
          rcases mem_union.mp z with z|z
          · exact mem_union_left _ (balls A (by omega : d+min j n+1 ≤ d+j+1) z)
          exact mem_union_right _ (obligations A (by omega : d+min j n+1 ≤ d+j+1) z)
        exact mem_union_right _ (mem_union_left _ z)
      rcases lt_or_ge j n with before|after
      · rwa [show min (j+1) n = min j n + 1 by omega]
      rw [min_eq_right after] at toNext
      rw [min_eq_right (by omega : n ≤ j+1)]
      by_contra miss
      exact m (mem_union_right _ (mem_union_right _ (mem_sdiff.mpr ⟨toNext,miss⟩)))
  intro j
  exact (sub j).trans (increasing A S C d (min_le_right _ _))

theorem cut_test (best : Best A K L) (early : d ≤ L)
    (rel : Release A S d) (safe : Safe A S C d) (n : ℕ) :
    S.card < C.card + (layer A S C d n).card := by
  by_contra! cheap
  have ok : Safe A S (C ∪ layer A S C d n) d :=
    disjoint_union_left.mpr ⟨safe,safe_layer n⟩
  obtain ⟨i,x,h,y⟩ := escape best early rel ok
    ((card_union_le _ _).trans cheap) (flood A S C d n)
  exact y (seal_layer A S C d n i h)

theorem expansion (best : Best A K L) (early : d ≤ L)
    (rel : Release A S d) (n : ℕ) :
    S.card < (layer A S ∅ d n).card := by
  simpa only [card_empty,zero_add] using
    cut_test best early rel (C:=∅) (by simp [Safe]) n

theorem volume (best : Best A K L) (early : d ≤ L)
    (rel : Release A S d) (n : ℕ) :
    S.card + n*(S.card+1) ≤ (flood A S ∅ d n).card := by
  induction n with
  | zero => simp [flood]
  | succ n ih =>
    have q := expansion best early rel n
    unfold layer at q
    have a := card_sdiff_add_card_eq_card (show flood A S ∅ d n ⊆ flood A S ∅ d (n+1) from
      increasing A S ∅ d (Nat.le_succ n))
    rw [Nat.succ_mul]
    omega

/-- Releasing a single guard at radius one recovers the local exchange condition. -/
theorem first_test (best : Best A K L) : Normal A L := by
  intro k h w fresh
  have rel : Release A {w} (k+1) := by
    refine ⟨singleton_nonempty _,singleton_subset_iff.mpr fresh.1,?_⟩
    intro t lt
    exact disjoint_left.mpr (fun x e z => by
      rw [mem_singleton.mp e] at z
      exact fresh.2 (obligations A (by omega : t ≤ k) z))
  have size := expansion best h rel 0
  rw [card_singleton] at size
  have inc : layer A {w} ∅ (k+1) 0 ⊆ spare A k w := by
    intro x e
    obtain ⟨u,v⟩ := mem_sdiff.mp e
    rw [flood] at u
    obtain ⟨m,f⟩ := mem_sdiff.mp ((mem_union.mp u).resolve_left v)
    obtain ⟨y,a,b⟩ := mem_biUnion.mp m
    rw [show y = w from mem_singleton.mp a] at b
    refine mem_sdiff.mpr ⟨b,fun z => f (mem_union_left _ ?_)⟩
    rcases mem_union.mp z with z|z
    · exact mem_union_left _ z
    exact mem_union_right _ (obligations A (Nat.le_succ (k+1)) z)
  exact size.trans_le (card_le_card inc)

#print axioms best_exists
#print axioms overload
#print axioms escape
#print axioms cut_test
#print axioms expansion
#print axioms volume
#print axioms first_test

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Shadow

```

## Optimal.lean

```lean
import Shadow
import Blocks

/-!
A representative optimal on every date and a shape test on all finite enlargements.
The elementary box estimate here avoids needing the sharper radius computations.
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Shadow
open Finset Front
variable {s : Strategy} {A B S U : Finset V} {d i t m K L : ℕ} {x v : V}

/-- Walking along either line, some exterior neighbour has the same label. -/
theorem rim_image (a b : V → ℤ)
    (nextStep : ∀ x, ∃ y ∈ nbrs x, a y = a x ∧ b x < b y) (A : Finset V) :
    (A.image a).card ≤ (rim A).card := by
  refine le_trans (card_le_card ?_) (card_image_le (f:=a) (s:=rim A))
  intro z h
  obtain ⟨x,hx,rfl⟩ := mem_image.mp h
  obtain ⟨w,hw,large⟩ := exists_max_image (A.filter (fun v => a v = a x)) b
    ⟨x,mem_filter.mpr ⟨hx,rfl⟩⟩
  obtain ⟨u,f,e,l⟩ := nextStep w
  obtain ⟨wA,wx⟩ := mem_filter.mp hw
  refine mem_image.mpr ⟨u,mem_rim.mpr ⟨?_,w,wA,f⟩,e.trans wx⟩
  intro uA
  exact l.not_ge (large u (mem_filter.mpr ⟨uA,e.trans wx⟩))

theorem rectangle (size : (rim A).card ≤ K) : A.card ≤ K*(K*2) := by
  let X := A.image (fun p => p.1)
  let Y := A.image (fun p => p.2.1)
  have x : X.card ≤ K := by
    refine (rim_image (fun p => p.1) (fun p => 2*p.2.1+p.2.2.val) ?_ A).trans size
    rintro ⟨i,j,e⟩
    fin_cases e
    · exact ⟨(i,j,1),by simp [nbrs],rfl,by simp⟩
    · exact ⟨(i,j+1,0),by simp [nbrs],rfl,by simp; omega⟩
  have y : Y.card ≤ K := by
    refine (rim_image (fun p => p.2.1) (fun p => 2*p.1+p.2.2.val) ?_ A).trans size
    rintro ⟨i,j,e⟩
    fin_cases e
    · exact ⟨(i,j,1),by simp [nbrs],rfl,by simp⟩
    · exact ⟨(i+1,j,0),by simp [nbrs],rfl,by simp; omega⟩
  have sub : A ⊆ X ×ˢ (Y ×ˢ (univ : Finset (Fin 2))) := by
    intro p hp
    exact mem_product.mpr ⟨mem_image_of_mem _ hp,mem_product.mpr
      ⟨mem_image_of_mem _ hp,mem_univ _⟩⟩
  have bound := card_le_card sub
  rw [card_product,card_product,card_univ,Fintype.card_fin] at bound
  exact bound.trans (Nat.mul_le_mul x (Nat.mul_le_mul_right _ y))

theorem paid_all (stop : Contained (play s m)) (size : (rim (burn s m)).card ≤ K)
    (late : K*(K*2)+1 ≤ t) : due (burn s m) t = rim (burn s m) := by
  have eq := (early stop).2
  have b := rectangle size
  have fixball : ball (burn s m) (K*(K*2)) = burn s m := by
    have h := inside_game s (show K*(K*2) ≤ max m (K*(K*2)) by omega)
    rw [freeze stop (le_max_left _ _)] at h
    apply h.trans
    apply Subset.antisymm (upper stop _)
    exact eq ▸ (show burn s ((burn s m).card-488) ⊆ burn s (K*(K*2))
      from burn_mono s (by omega))
  have base : due (burn s m) (K*(K*2)+1) = rim (burn s m) := by
    rw [due,fixball,rim]
  exact eq_of_subset_of_card_le
    (show rim (burn s m) ⊆ due (burn s m) t from
      base ▸ (show due (burn s m) (K*(K*2)+1) ⊆ due (burn s m) t from
        obligations _ late)) (rim_cap (origin_burn s m) t) |>.symm

/-- A single representative, playing the original game, works for all dates. -/
theorem optimal_game (stop : Contained (play s m)) (size : (rim (burn s m)).card ≤ K) :
    ∃ p n, Contained (play p n) ∧ (rim (burn p n)).card ≤ K ∧
      ∀ L, Best (burn p n) K L := by
  let h := K*(K*2)+1
  obtain ⟨A,good⟩ := best_exists ⟨_,eligible_of stop size⟩ h
  obtain ⟨p,n,done,cap,_,see⟩ := realize_normal good.1 h
  have eq : ∀ j ≤ h, due (burn p n) j = due A j := by
    intro j hj
    cases j with
    | zero => rfl
    | succ j => exact (seen_as_due done j).symm.trans (see j hj)
  refine ⟨p,n,done,cap,fun L => ⟨eligible_of done cap,?_⟩⟩
  intro j _ T ok earlier
  by_cases le : j ≤ h
  · rw [eq j le]
    refine good.2 j le T ok (fun i lt => ?_)
    rw [← eq i (by omega)]
    exact earlier i lt
  rw [paid_all done cap (by exact (not_le.mp le).le),← paid_all done cap (le_refl h)]
  rw [eq h le_rfl]
  refine le_trans (good.2 h le_rfl T ok ?_) (card_le_card (obligations T (not_le.mp le).le))
  intro i lt
  rw [← eq i lt.le]
  exact earlier i (lt.trans (not_le.mp le))

/-- Two boards agreeing on the ball and on earlier guards have the same
    reachable prefix. Only a subset conclusion is needed for the exchange. -/
theorem prior_ball (shield : Disjoint B (due A d))
    (le : t ≤ d) : ball B t ⊆ ball A t := by
  induction t with
  | zero => exact Subset.rfl
  | succ t ih =>
    rw [ball]
    apply union_subset ((ih (by omega)).trans (balls A (Nat.le_succ t)))
    intro u hu
    obtain ⟨a,b⟩ := mem_inter.mp hu
    obtain ⟨x,h,e⟩ := mem_biUnion.mp a
    have old := ih (by omega) h
    apply reach_next old e
    by_contra miss
    exact disjoint_left.mp shield b (obligations A le (due_next old e miss))

theorem inside_due (sub : ball A (d+1) ⊆ B)
    (shield : Disjoint B (due A d)) (le : t ≤ d+1) :
    due B t ⊆ due A t \ B := by
  cases t with
  | zero => exact empty_subset _
  | succ t =>
    intro x hx
    obtain ⟨a,b⟩ := mem_sdiff.mp hx
    obtain ⟨y,u,v⟩ := mem_biUnion.mp a
    have first := prior_ball shield (show t ≤ d by omega) u
    exact mem_sdiff.mpr ⟨due_next first v (fun e =>
      b (sub (balls A le (reach_next first v e)))),b⟩

/-- A finite enlargement can use arbitrary extra territory. If it
    absorbs a new guard, its rim together with the old guards is expensive. -/
theorem residual (best : Best A K L) (le : d+1 ≤ L) (sub : ball A (d+1) ⊆ U)
    (first : First A x d) (take : x ∈ U) :
    min (d+2) K < (rim U ∪ due A d).card := by
  let B := U \ due A d
  have keep : ball A (d+1) ⊆ B :=
    fun _ e => mem_sdiff.mpr ⟨sub e,fun z => outside z (inner best.1.1 _ e)⟩
  have shield : Disjoint B (due A d) :=
    disjoint_left.mpr (fun _ h => (mem_sdiff.mp h).2)
  have o : origin ∈ B := keep (balls A (Nat.zero_le _) (mem_singleton_self _))
  have old : ∀ t ≤ d+1, (due B t).card ≤ (due A t).card :=
    fun _ h => (card_le_card (inside_due keep shield h)).trans (card_le_card sdiff_subset)
  have edge : rim B ⊆ rim U ∪ due A d := by
    intro y m
    obtain ⟨off,z,b,n⟩ := mem_rim.mp m
    by_cases yes : y ∈ due A d
    · exact mem_union_right _ yes
    exact mem_union_left _ (mem_rim.mpr ⟨fun e => off (mem_sdiff.mpr ⟨e,yes⟩),
      z,(mem_sdiff.mp b).1,n⟩)
  by_contra! small
  have ok : Eligible B K := by
    refine ⟨o,fun t => ?_⟩
    rcases le_or_gt t (d+1) with h|h
    · exact ⟨(old t h).trans (best.1.2 t).1,(old t h).trans (best.1.2 t).2⟩
    have p := (rim_cap o t).trans ((card_le_card edge).trans small)
    omega
  have cheap := best.2 (d+1) le B ok (fun t h => old t h.le)
  have strict : due B (d+1) ⊆ (due A (d+1)).erase x := by
    intro z m
    obtain ⟨a,b⟩ := mem_sdiff.mp (inside_due keep shield (le_refl (d+1)) m)
    have xB : x ∈ B := mem_sdiff.mpr ⟨take,first.2⟩
    exact mem_erase.mpr ⟨fun e => b (e.symm ▸ xB),a⟩
  have p := card_le_card strict
  have q := card_erase_add_one first.1
  omega

/-- A collection S of guards released no earlier than turn h+1
    forces an exterior expansion on every finite superset containing S.
    The deficiency term vanishes once h+2 reaches the total budget. -/
theorem shape (stop : Contained (play s m)) (cap : (rim (burn s m)).card ≤ K)
    (best : ∀ L, Best (burn s m) K L)
    (inside : burn s m ⊆ U) (sub : S ⊆ U) (ne : S.Nonempty)
    (paid : S ⊆ rim (burn s m)) (fresh : Disjoint S (due (burn s m) t)) :
    min (t+2) K + S.card < (rim (burn s m)).card +
      (rim U \ rim (burn s m)).card := by
  classical
  have ex : ∃ n, ∃ x ∈ S, x ∈ due (burn s m) n := by
    obtain ⟨v,e⟩ := ne
    refine ⟨K*(K*2)+1,v,e,?_⟩
    rw [paid_all stop cap le_rfl]
    exact paid e
  have get := Nat.find_spec ex
  have low : ∀ n < Nat.find ex, ∀ x ∈ S, x ∉ due (burn s m) n :=
    fun n lt x u v => Nat.find_min ex lt ⟨x,u,v⟩
  generalize Nat.find ex = k at get low
  obtain ⟨x,p,q⟩ := get
  cases k with
  | zero => exact (notMem_empty _ q).elim
  | succ d =>
    have delay : t ≤ d := by
      by_contra! lt
      exact disjoint_left.mp fresh p (obligations _ lt q)
    have before := low d (Nat.lt_succ_self d)
    have bound := residual (best (d+1)) le_rfl
      ((inner (origin_burn s m) (d+1)).trans inside) ⟨q,before x p⟩ (sub p)
    have inc : rim U ∪ due (burn s m) d ⊆
        (rim (burn s m) \ S) ∪ (rim U \ rim (burn s m)) := by
      intro y e
      rcases mem_union.mp e with z|z
      · by_cases old : y ∈ rim (burn s m)
        · exact mem_union_left _ (mem_sdiff.mpr ⟨old,
            fun sy => (mem_rim.mp z).1 (sub sy)⟩)
        exact mem_union_right _ (mem_sdiff.mpr ⟨z,old⟩)
      have r : y ∈ rim (burn s m) := by
        have e' := obligations (burn s m) (le_max_left d (K*(K*2)+1)) z
        rw [paid_all stop cap (le_max_right _ _)] at e'
        exact e'
      exact mem_union_left _ (mem_sdiff.mpr ⟨r,fun sy => before y sy z⟩)
    have a := (card_le_card inc).trans (card_union_le _ _)
    have b := card_sdiff_add_card_eq_card paid
    omega

/-- The last part of the guard set spends strictly more than it saves
    if it is pushed across any finite enclosure, holes included. -/
theorem terminal (stop : Contained (play s m)) (cap : (rim (burn s m)).card ≤ K)
    (best : ∀ L, Best (burn s m) K L)
    (inside : burn s m ⊆ U) (sub : S ⊆ U) (ne : S.Nonempty)
    (paid : S ⊆ rim (burn s m)) (fresh : Disjoint S (due (burn s m) (K-2))) :
    S.card < (rim U \ rim (burn s m)).card := by
  have a := shape stop cap best inside sub ne paid fresh
  omega

/-- Every guard due on turn K-1 or later has two genuinely exterior
    neighbours, even when the final fire has holes. -/
theorem two_exits (stop : Contained (play s m)) (cap : (rim (burn s m)).card ≤ K)
    (best : ∀ L, Best (burn s m) K L)
    (guard : x ∈ rim (burn s m)) (late : x ∉ due (burn s m) (K-2)) :
    2 ≤ (nbrs x \ (burn s m ∪ rim (burn s m))).card := by
  have cost := terminal (U:=insert x (burn s m)) (S:={x}) stop cap best
    (subset_insert _ _) (singleton_subset_iff.mpr (mem_insert_self _ _))
    (singleton_nonempty x) (singleton_subset_iff.mpr guard)
    (disjoint_left.mpr (fun y hy => by rw [mem_singleton.mp hy]; exact late))
  have sub : rim (insert x (burn s m)) \ rim (burn s m) ⊆
      nbrs x \ (burn s m ∪ rim (burn s m)) := by
    intro y h
    obtain ⟨a,b⟩ := mem_sdiff.mp h
    obtain ⟨out,z,fromZ,edge⟩ := mem_rim.mp a
    have notBurn : y ∉ burn s m := fun h => out (mem_insert_of_mem h)
    refine mem_sdiff.mpr ⟨?_,fun u => (mem_union.mp u).elim notBurn b⟩
    rcases mem_insert.mp fromZ with e|old
    · rwa [e] at edge
    exact (b (mem_rim.mpr ⟨notBurn,z,old,edge⟩)).elim
  rw [card_singleton] at cost
  exact cost.trans_le (card_le_card sub)

#print axioms optimal_game
#print axioms residual
#print axioms shape
#print axioms terminal
#print axioms two_exits
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Shadow

```
