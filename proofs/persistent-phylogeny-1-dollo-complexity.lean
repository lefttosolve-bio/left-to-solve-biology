import Mathlib
import Statements.«persistent-phylogeny-1-dollo-complexity»
/-!
# Unrestricted 1-Dollo recognition in P
The proof builds a polynomial-time Mathlib stack machine for parallel deletion.
The statement and encoding are from mt211211 (#69). Recognition adapts zebramaster
(#481), zxcipo753 (#340), darbybailey (desk 4911) and earlier contributors.
The machine combinators below adapt Google DeepMind's formal-papers, commit
6fbdced1be1cb1154052f19f5ca64052e32dc819, PaperLib/Computability/Complexity,
under Apache 2.0. Changes include inlining, explicit binders, Lean 4.33.1
compatibility, and the traceCore generalization to reachable states.
The Boolean-list refinement, closure size argument and machine construction
follow the recognition proof.
-/
section

namespace Polynomial

/-- Every polynomial `p : Polynomial ℕ` with natural-number coefficients defines a monotone
evaluation function `n ↦ p.eval n` on `ℕ`. -/
theorem monotone_eval_nat (p : Polynomial ℕ) : Monotone (fun n : ℕ ↦ p.eval n) := by
  induction p using Polynomial.induction_on' with
  | add r s hr hs =>
    intro a b hab; simp only [Polynomial.eval_add]; exact Nat.add_le_add (hr hab) (hs hab)
  | monomial k c =>
    intro a b hab; simp only [Polynomial.eval_monomial]
    exact Nat.mul_le_mul_left c (Nat.pow_le_pow_left hab k)

/-- Superposition bound for polynomials over `ℕ`: if `g n ≤ q.eval n` for all `n : ℕ`, then
`p.eval (g n) ≤ (p.comp q).eval n` for all `n : ℕ`. -/
theorem eval_le_eval_comp_of_le (p q : Polynomial ℕ) {g : ℕ → ℕ}
    (hg : ∀ n, g n ≤ q.eval n) (n : ℕ) : p.eval (g n) ≤ (p.comp q).eval n := by
  rw [Polynomial.eval_comp]; exact p.monotone_eval_nat (hg n)

end Polynomial

namespace Turing

open Computability StateTransition

private lemma cfg_ext {K : Type*} {Γ : K → Type*} {Λ σ : Type*}
    {c₁ c₂ : TM2.Cfg Γ Λ σ} (hl : c₁.l = c₂.l) (hv : c₁.var = c₂.var)
    (hs : ∀ k, c₁.stk k = c₂.stk k) : c₁ = c₂ := by
  cases c₁; cases c₂; simp only [TM2.Cfg.mk.injEq] at *; exact ⟨hl, hv, funext hs⟩

private lemma iterate_bind_none {σ : Type*} (f : σ → Option σ) (n : ℕ) :
    (flip bind f)^[n] none = none := by
  induction n with
  | zero => rfl
  | succ n ih => rw [Function.iterate_succ_apply]; exact ih

private lemma iterate_bind_some_step {σ : Type*} (f : σ → Option σ) (n : ℕ) {c c' : σ}
    (h : f c = some c') : (flip bind f)^[n + 1] (some c) = (flip bind f)^[n] (some c') := by
  rw [Function.iterate_succ_apply]; change (flip bind f)^[n] (f c) = _; rw [h]

private lemma exists_iterate_step {σ : Type*} {f : σ → Option σ} {c c' : σ} {d : Option σ}
    {m : ℕ} (hstep : f c = some c') (h : ∃ s ≤ m, (flip bind f)^[s] (some c') = d) :
    ∃ s ≤ m + 1, (flip bind f)^[s] (some c) = d := by
  rcases h with ⟨s, hs, hev⟩
  exact ⟨s + 1, Nat.add_le_add_right hs 1, by rw [iterate_bind_some_step f s hstep, hev]⟩

private lemma exists_iterate_trans {σ : Type*} {f : σ → Option σ} {a b : σ} {c : Option σ}
    {m₁ m₂ : ℕ} (h₁ : ∃ s ≤ m₁, (flip bind f)^[s] (some a) = some b)
    (h₂ : ∃ s ≤ m₂, (flip bind f)^[s] (some b) = c) :
    ∃ s ≤ m₁ + m₂, (flip bind f)^[s] (some a) = c := by
  rcases h₁ with ⟨s₁, hs₁, hev₁⟩; rcases h₂ with ⟨s₂, hs₂, hev₂⟩
  exact ⟨s₂ + s₁, by omega, by rw [Function.iterate_add_apply, hev₁, hev₂]⟩

private noncomputable def outputsInTimeOfExists {K : Type} [DecidableEq K] [Fintype K]
    (k₀ k₁ : K) (Γ : K → Type) [Fintype (Γ k₀)] (Λ : Type) [Fintype Λ] (main : Λ)
    (σ : Type) [Fintype σ] (v₀ : σ) (m : Λ → TM2.Stmt Γ Λ σ)
    (L : List (Γ k₀)) (L' : List (Γ k₁)) (t : ℕ) (c₀ c₁ : TM2.Cfg Γ Λ σ)
    (hc₀ : c₀.l = some main ∧ c₀.var = v₀ ∧ c₀.stk k₀ = L ∧ ∀ k, k ≠ k₀ → c₀.stk k = [])
    (hc₁ : c₁.l = none ∧ c₁.var = v₀ ∧ c₁.stk k₁ = L' ∧ ∀ k, k ≠ k₁ → c₁.stk k = [])
    (h : ∃ s ≤ t, (flip bind (TM2.step m))^[s] (some c₀) = some c₁) :
    TM2OutputsInTime
      { K := K, k₀ := k₀, k₁ := k₁, Γ := Γ, Λ := Λ, main := main,
        σ := σ, initialState := v₀, m := m } L (some L') t := by
  let tm : FinTM2 :=
    { K := K, k₀ := k₀, k₁ := k₁, Γ := Γ, Λ := Λ, main := main,
      σ := σ, initialState := v₀, m := m }
  have hinit : initList tm L = c₀ := cfg_ext hc₀.1.symm hc₀.2.1.symm fun k ↦ by
    change dite (k = k₀) _ _ = c₀.stk k
    split_ifs with hk <;> [ (cases hk; exact hc₀.2.2.1.symm); exact (hc₀.2.2.2 k hk).symm ]
  have hhalt : haltList tm L' = c₁ := cfg_ext hc₁.1.symm hc₁.2.1.symm fun k ↦ by
    change dite (k = k₁) _ _ = c₁.stk k
    split_ifs with hk <;> [ (cases hk; exact hc₁.2.2.1.symm); exact (hc₁.2.2.2 k hk).symm ]
  refine ⟨⟨Classical.choose h, ?_⟩, (Classical.choose_spec h).1⟩
  change (flip bind (TM2.step m))^[Classical.choose h] (some (initList tm L)) =
    some (haltList tm L')
  rw [hinit, hhalt]; exact (Classical.choose_spec h).2

namespace TM2.Stmt

/-- Syntactic upper bound on the number of `push` operations along any execution branch of a
`TM2.Stmt`. -/
def pushBound {K : Type*} {Γ : K → Type*} {Λ σ : Type*} : Stmt Γ Λ σ → ℕ
  | .push _ _ q => q.pushBound + 1
  | .peek _ _ q | .pop _ _ q | .load _ q => q.pushBound
  | .branch _ q₁ q₂ => max q₁.pushBound q₂.pushBound
  | .goto _ | .halt => 0

/-- Definitional unfolding of `Turing.TM2.Stmt.pushBound`. -/
lemma pushBound_def {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (s : Stmt Γ Λ σ) :
    s.pushBound =
      match s with
      | .push _ _ q => q.pushBound + 1
      | .peek _ _ q | .pop _ _ q | .load _ q => q.pushBound
      | .branch _ q₁ q₂ => max q₁.pushBound q₂.pushBound
      | .goto _ | .halt => 0 := by cases s <;> rfl

/-- `pushBound` increments by `1` on a `Stmt.push` instruction. -/
@[simp]
lemma pushBound_push {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (k : K) (f : σ → Γ k)
    (q : Stmt Γ Λ σ) : (Stmt.push k f q).pushBound = q.pushBound + 1 := by rfl

/-- `pushBound` is unchanged by a `Stmt.peek` instruction. -/
@[simp]
lemma pushBound_peek {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (k : K)
    (f : σ → Option (Γ k) → σ) (q : Stmt Γ Λ σ) :
    (Stmt.peek k f q).pushBound = q.pushBound := by rfl

/-- `pushBound` is unchanged by a `Stmt.pop` instruction. -/
@[simp]
lemma pushBound_pop {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (k : K)
    (f : σ → Option (Γ k) → σ) (q : Stmt Γ Λ σ) :
    (Stmt.pop k f q).pushBound = q.pushBound := by rfl

/-- `pushBound` is unchanged by a `Stmt.load` instruction. -/
@[simp]
lemma pushBound_load {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (a : σ → σ) (q : Stmt Γ Λ σ) :
    (Stmt.load a q).pushBound = q.pushBound := by rfl

/-- `pushBound` takes the maximum across the two arms of a `Stmt.branch` instruction. -/
@[simp]
lemma pushBound_branch {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (c : σ → Bool)
    (q₁ q₂ : Stmt Γ Λ σ) :
    (Stmt.branch c q₁ q₂).pushBound = max q₁.pushBound q₂.pushBound := by rfl

/-- `pushBound` is `0` on a `Stmt.goto` instruction. -/
@[simp]
lemma pushBound_goto {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (l : σ → Λ) :
    (Stmt.goto (Γ := Γ) l).pushBound = 0 := by rfl

/-- `pushBound` is `0` on `Stmt.halt`. -/
@[simp]
lemma pushBound_halt {K : Type*} {Γ : K → Type*} {Λ σ : Type*} :
    (Stmt.halt : Stmt Γ Λ σ).pushBound = 0 := by rfl

/-- Executing `TM2.stepAux s v S` increases the length of each stack `k` by at most
`s.pushBound`. -/
theorem length_stepAux_stk_le {K : Type*} [DecidableEq K] {Γ : K → Type*} {Λ σ : Type*}
    (s : Stmt Γ Λ σ) (v : σ) (S : ∀ k, List (Γ k)) (k : K) :
    ((TM2.stepAux s v S).stk k).length ≤ (S k).length + s.pushBound := by
  induction s generalizing v S with
  | push k' f q ih =>
    simp only [TM2.stepAux, pushBound_push]
    have h := ih v (Function.update S k' (f v :: S k'))
    by_cases hk : k = k'
    · subst hk; simp only [Function.update_self, List.length_cons] at h; omega
    · simp only [Function.update_of_ne hk] at h; omega
  | peek k' f q ih => simpa only [TM2.stepAux, pushBound_peek] using ih (f v (S k').head?) S
  | pop k' f q ih =>
    simp only [TM2.stepAux, pushBound_pop]
    have h := ih (f v (S k').head?) (Function.update S k' (S k').tail)
    by_cases hk : k = k'
    · subst hk; simp only [Function.update_self, List.length_tail] at h; omega
    · simpa only [Function.update_of_ne hk] using h
  | load a q ih => simpa only [TM2.stepAux, pushBound_load] using ih (a v) S
  | branch c q₁ q₂ ih₁ ih₂ =>
    simp only [TM2.stepAux, pushBound_branch]; cases c v
    · exact (ih₂ v S).trans (Nat.add_le_add_left (le_max_right _ _) _)
    · exact (ih₁ v S).trans (Nat.add_le_add_left (le_max_left _ _) _)
  | goto _ | halt => simp [TM2.stepAux]

end TM2.Stmt

namespace FinTM2

/-- Maximum syntactic `pushBound` across all labeled statements of a `FinTM2` machine. -/
def stepPushBound (tm : FinTM2) : ℕ :=
  let _ := tm.ΛFin; Finset.univ.sup fun l ↦ (tm.m l).pushBound

/-- Definitional unfolding of `Turing.FinTM2.stepPushBound`. -/
lemma stepPushBound_def (tm : FinTM2) :
    tm.stepPushBound = (let _ := tm.ΛFin; Finset.univ.sup fun l ↦ (tm.m l).pushBound) := by rfl

/-- Every labeled statement `tm.m l` has `pushBound` at most `tm.stepPushBound`. -/
theorem pushBound_le_stepPushBound (tm : FinTM2) (l : tm.Λ) :
    (tm.m l).pushBound ≤ tm.stepPushBound := by
  let _ := tm.ΛFin; exact Finset.le_sup (f := fun l' ↦ (tm.m l').pushBound) (Finset.mem_univ l)

/-- A single step of `tm : FinTM2` increases the length of each stack `k` by at most
`tm.stepPushBound`. -/
theorem length_step_stk_le (tm : FinTM2) {c c' : tm.Cfg} (h : tm.step c = some c') (k : tm.K) :
    ((c' : TM2.Cfg tm.Γ tm.Λ tm.σ).stk k).length ≤
      ((c : TM2.Cfg tm.Γ tm.Λ tm.σ).stk k).length + tm.stepPushBound := by
  rcases c with ⟨_ | l, v, S⟩
  · simp [FinTM2.step, TM2.step] at h
  · rw [← Option.some.inj h]
    exact (TM2.Stmt.length_stepAux_stk_le (tm.m l) v S k).trans
      (Nat.add_le_add_left (tm.pushBound_le_stepPushBound l) _)

/-- Iterating `tm.step` for `t` steps increases the length of each stack `k` by at most
`t * tm.stepPushBound`. -/
theorem length_iterate_step_stk_le (tm : FinTM2) (t : ℕ) {c c' : tm.Cfg}
    (h : (flip bind tm.step)^[t] (some c) = some c') (k : tm.K) :
    ((c' : TM2.Cfg tm.Γ tm.Λ tm.σ).stk k).length ≤
      ((c : TM2.Cfg tm.Γ tm.Λ tm.σ).stk k).length + t * tm.stepPushBound := by
  induction t generalizing c with
  | zero => obtain rfl : c = c' := Option.some.inj h; simp
  | succ t ih =>
    rcases hstep : tm.step c with _ | c₁
    · rw [Function.iterate_succ_apply] at h
      change (flip bind tm.step)^[t] (tm.step c) = some c' at h
      rw [hstep, iterate_bind_none] at h; cases h
    · rw [iterate_bind_some_step tm.step t hstep] at h
      have h₁ := tm.length_step_stk_le hstep k
      have h₂ := ih h
      rw [Nat.succ_mul]; omega

end FinTM2

private lemma length_initList_stk_le (tm : FinTM2) (L : List (tm.Γ tm.k₀)) (k : tm.K) :
    ((initList tm L).stk k).length ≤ L.length := by
  simp only [initList]; split_ifs with h <;> [ (subst h; exact le_rfl); simp ]

/-- Syntactic stack-growth bound: if `tm` outputs `L'` from input `L` in at most `m` steps, then
`L'.length ≤ L.length + m * tm.stepPushBound`. -/
theorem TM2OutputsInTime.length_le {tm : FinTM2} {L : List (tm.Γ tm.k₀)}
    {L' : List (tm.Γ tm.k₁)} {m : ℕ} (h : TM2OutputsInTime tm L (some L') m) :
    L'.length ≤ L.length + m * tm.stepPushBound := by
  have hiter := tm.length_iterate_step_stk_le h.steps h.evals_in_steps tm.k₁
  have hk₁ : ((haltList tm L' : TM2.Cfg tm.Γ tm.Λ tm.σ).stk tm.k₁) = L' := by simp [haltList]
  rw [hk₁] at hiter
  exact hiter.trans (Nat.add_le_add (length_initList_stk_le tm L tm.k₁)
    (Nat.mul_le_mul_right _ h.steps_le_m))

/-- Monotone weakening of step budgets for `TM2OutputsInTime`. -/
def TM2OutputsInTime.mono {tm : FinTM2} {L : List (tm.Γ tm.k₀)}
    {L' : Option (List (tm.Γ tm.k₁))} {m₁ m₂ : ℕ}
    (h : TM2OutputsInTime tm L L' m₁) (hm : m₁ ≤ m₂) : TM2OutputsInTime tm L L' m₂ where
  toEvalsTo := h.toEvalsTo
  steps_le_m := h.steps_le_m.trans hm

/-- Monotone weakening of time functions for `TM2ComputableInTime`, replacing the bundled time
bound with any pointwise larger `T : ℕ → ℕ`. -/
def TM2ComputableInTime.mono {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {f : α → β} (h : TM2ComputableInTime ea eb f) {T : ℕ → ℕ}
    (hT : ∀ n, h.time n ≤ T n) : TM2ComputableInTime ea eb f where
  toTM2ComputableAux := h.toTM2ComputableAux
  time := T
  outputsFun a := (h.outputsFun a).mono (hT (ea a).length)

/-- Explicit polynomial `X + C h.tm.stepPushBound * h.time` bounding the output encoding length of
any polynomial-time multi-stack computation `h`. -/
noncomputable def TM2ComputableInPolyTime.outputBoundPoly {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {f : α → β}
    (h : TM2ComputableInPolyTime ea eb f) : Polynomial ℕ :=
  Polynomial.X + Polynomial.C h.tm.stepPushBound * h.time

/-- Definitional unfolding of `Turing.TM2ComputableInPolyTime.outputBoundPoly`. -/
lemma TM2ComputableInPolyTime.outputBoundPoly_def {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {f : α → β}
    (h : TM2ComputableInPolyTime ea eb f) :
    h.outputBoundPoly = Polynomial.X + Polynomial.C h.tm.stepPushBound * h.time := by rfl

/-- Evaluation formula for `Turing.TM2ComputableInPolyTime.outputBoundPoly` at input length `n`. -/
@[simp]
lemma TM2ComputableInPolyTime.eval_outputBoundPoly {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {f : α → β}
    (h : TM2ComputableInPolyTime ea eb f) (n : ℕ) :
    h.outputBoundPoly.eval n = n + h.tm.stepPushBound * h.time.eval n := by simp [outputBoundPoly]

/-- Every `h : TM2ComputableInPolyTime ea eb f` satisfies `(eb (f a)).length ≤
h.outputBoundPoly.eval (ea a).length` for all `a : α`. -/
theorem TM2ComputableInPolyTime.length_output_le {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {f : α → β}
    (h : TM2ComputableInPolyTime ea eb f) (a : α) :
    (eb (f a)).length ≤ h.outputBoundPoly.eval (ea a).length := by
  have hout := (h.outputsFun a).length_le
  simp only [List.length_map] at hout
  rw [eval_outputBoundPoly, mul_comm]; exact hout

end Turing

namespace Computability

open Turing

/-- Canonical disjoint-sum list encoding of Cartesian pairs `(a, b) : α × β`, mapping symbols of
`ea a` via `Sum.inl` followed by symbols of `eb b` via `Sum.inr` (matching `encodingProd`). -/
def encodeProdList {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ) (p : α × β) :
    List (αΓ ⊕ βΓ) :=
  (ea p.1).map Sum.inl ++ (eb p.2).map Sum.inr

/-- Definitional unfolding of `Computability.encodeProdList`. -/
lemma encodeProdList_def {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ) (p : α × β) :
    encodeProdList ea eb p = (ea p.1).map Sum.inl ++ (eb p.2).map Sum.inr := by rfl

/-- Evaluation of `Computability.encodeProdList` on a pair `(a, b)`. -/
@[simp]
lemma encodeProdList_apply {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (a : α) (b : β) :
    encodeProdList ea eb (a, b) = (ea a).map Sum.inl ++ (eb b).map Sum.inr := by rfl

/-- The length of `encodeProdList ea eb p` equals the sum of the component encoding lengths. -/
@[simp]
lemma length_encodeProdList {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (p : α × β) : (encodeProdList ea eb p).length = (ea p.1).length + (eb p.2).length := by
  simp [encodeProdList]

/-- `encodingProd ea eb` has `Computability.encodeProdList ea.encode eb.encode` as its encoding
map. -/
@[simp]
lemma encodingProd_encode_eq_encodeProdList {α β αΓ βΓ : Type}
    (ea : Encoding α αΓ) (eb : Encoding β βΓ) :
    (encodingProd ea eb).encode = encodeProdList ea.encode eb.encode := by rfl

/-- Deterministic time-$T$ computability ($\mathrm{FDTIME}_{e_\alpha, e_\beta}(T)$): a map
`f : α → β` is computable in time `T : ℕ → ℕ` relative to `(ea, eb)` if there exists a multi-stack
machine computing `f` whose step bound is pointwise at most `T`. -/
def ComputableInTime {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (T : ℕ → ℕ) (f : α → β) : Prop :=
  ∃ h : TM2ComputableInTime ea eb f, ∀ n, h.time n ≤ T n

/-- Definitional unfolding of `Computability.ComputableInTime`. -/
lemma computableInTime_def {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (T : ℕ → ℕ) (f : α → β) :
    ComputableInTime ea eb T f = (∃ h : TM2ComputableInTime ea eb f, ∀ n, h.time n ≤ T n) := by rfl

/-- Equivalence characterization of `Computability.ComputableInTime`. -/
@[simp]
lemma computableInTime_iff {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {T : ℕ → ℕ} {f : α → β} :
    ComputableInTime ea eb T f ↔ ∃ h : TM2ComputableInTime ea eb f, ∀ n, h.time n ≤ T n := Iff.rfl

/-- Exact-bound characterization of `ComputableInTime`: `f` is computable in time `T` if and only
if there exists a `TM2ComputableInTime` witness whose bundled time function equals `T`. -/
theorem computableInTime_iff_exists_time_eq {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {T : ℕ → ℕ} {f : α → β} :
    ComputableInTime ea eb T f ↔ ∃ h : TM2ComputableInTime ea eb f, h.time = T :=
  ⟨fun ⟨h, hT⟩ ↦ ⟨h.mono hT, rfl⟩, fun ⟨h, hEq⟩ ↦ ⟨h, fun n ↦ by rw [hEq]⟩⟩

/-- Monotone weakening of time bounds for `ComputableInTime`. -/
theorem ComputableInTime.mono {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {T₁ T₂ : ℕ → ℕ} {f : α → β} (h : ComputableInTime ea eb T₁ f) (hT : ∀ n, T₁ n ≤ T₂ n) :
    ComputableInTime ea eb T₂ f :=
  let ⟨M, hM⟩ := h; ⟨M, fun n ↦ (hM n).trans (hT n)⟩

/-- Deterministic polynomial-time computability ($\mathrm{FP}_{e_\alpha, e_\beta}$): `f : α → β`
is computable in polynomial time relative to `(ea, eb)` if `TM2ComputableInPolyTime ea eb f` is
nonempty. -/
def ComputableInPolyTime {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (f : α → β) : Prop :=
  Nonempty (TM2ComputableInPolyTime ea eb f)

/-- Definitional unfolding of `Computability.ComputableInPolyTime`. -/
lemma computableInPolyTime_def {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (f : α → β) :
    ComputableInPolyTime ea eb f = Nonempty (TM2ComputableInPolyTime ea eb f) := by rfl

/-- Equivalence characterization of `Computability.ComputableInPolyTime`. -/
@[simp]
lemma computableInPolyTime_iff {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {f : α → β} :
    ComputableInPolyTime ea eb f ↔ Nonempty (TM2ComputableInPolyTime ea eb f) := Iff.rfl

/-- Characterization of `ComputableInPolyTime` via `ComputableInTime` under a polynomial step
bound `p : Polynomial ℕ`. -/
theorem computableInPolyTime_iff_exists_poly {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {f : α → β} :
    ComputableInPolyTime ea eb f ↔
      ∃ p : Polynomial ℕ, ComputableInTime ea eb (fun n ↦ p.eval n) f :=
  ⟨fun ⟨h⟩ ↦ ⟨h.time, h.toTM2ComputableInTime, fun _ ↦ le_rfl⟩,
   fun ⟨p, h, hp⟩ ↦ ⟨⟨h.toTM2ComputableAux, p, fun a ↦ (h.outputsFun a).mono (hp _)⟩⟩⟩

/-- Every polynomial-time computable function admits a polynomial bound on its output encoding
length in terms of its input encoding length. -/
theorem ComputableInPolyTime.exists_output_length_poly {α β αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {f : α → β} (hf : ComputableInPolyTime ea eb f) :
    ∃ B : Polynomial ℕ, ∀ a, (eb (f a)).length ≤ B.eval (ea a).length :=
  let ⟨h⟩ := hf; ⟨h.outputBoundPoly, h.length_output_le⟩

end Computability

end

section

namespace Turing

open Computability StateTransition

private noncomputable def sampleOpt (α : Type) : Option α := by
  classical exact if h : Nonempty α then some (Classical.choice h) else none

private lemma sampleOpt_isSome {α : Type} (x : α) : (sampleOpt α).isSome := by
  classical simp [sampleOpt, show Nonempty α from ⟨x⟩]

private def pushRevListStmt {K : Type*} {Γ : K → Type*} {Λ σ : Type*} (k : K) :
    List (Γ k) → TM2.Stmt Γ Λ σ → TM2.Stmt Γ Λ σ
  | [], q => q
  | x :: xs, q => .push k (fun _ ↦ x) (pushRevListStmt k xs q)

private lemma stepAux_pushRevListStmt {K : Type*} [DecidableEq K] {Γ : K → Type*} {Λ σ : Type*}
    (k : K) (L : List (Γ k)) (q : TM2.Stmt Γ Λ σ) (v : σ) (S : ∀ j, List (Γ j)) :
    TM2.stepAux (pushRevListStmt k L q) v S =
      TM2.stepAux q v (Function.update S k (L.reverse ++ S k)) := by
  induction L generalizing S with
  | nil => simp [pushRevListStmt]
  | cons x xs ih =>
    simp only [pushRevListStmt, TM2.stepAux, ih, Function.update_idem, Function.update_self,
      List.reverse_cons, List.append_assoc, List.singleton_append]

private abbrev constΓ (αΓ βΓ : Type) : Bool → Type | false => αΓ | true => βΓ

private def constProg (αΓ βΓ : Type) (w₀ : List βΓ) :
    Bool → TM2.Stmt (constΓ αΓ βΓ) Bool Bool
  | false =>
    .pop false (fun _ o ↦ o.isSome)
      (.branch id (.load (fun _ ↦ false) (.goto fun _ ↦ false))
        (.load (fun _ ↦ false) (.goto fun _ ↦ true)))
  | true => pushRevListStmt true (w₀.reverse : List (constΓ αΓ βΓ true)) .halt

private def constCfg (αΓ βΓ : Type) (l : Option Bool) (u : List αΓ) (v : List βΓ) :
    TM2.Cfg (constΓ αΓ βΓ) Bool Bool :=
  ⟨l, false, fun | false => u | true => v⟩

/-- Every constant function `fun _ : α ↦ b₀` is computable in polynomial (linear) time on a
two-stack `FinTM2` machine over any finite input alphabet `αΓ`. -/
noncomputable def constComputableInPolyTime {α β αΓ βΓ : Type} [Fintype αΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) (b₀ : β) :
    TM2ComputableInPolyTime ea eb (fun _ ↦ b₀) where
  tm :=
    { K := Bool, k₀ := false, k₁ := true, Γ := constΓ αΓ βΓ, Λ := Bool, main := false,
      σ := Bool, initialState := false, m := constProg αΓ βΓ (eb b₀) }
  inputAlphabet := Equiv.refl αΓ
  outputAlphabet := Equiv.refl βΓ
  time := Polynomial.X + Polynomial.C 2
  outputsFun a := by
    let w₀ := eb b₀
    let L := (ea a).map (Equiv.refl αΓ).invFun
    have hclear : ∀ u : List αΓ, ∃ s ≤ u.length + 1,
        (flip bind (TM2.step (constProg αΓ βΓ w₀)))^[s]
          (some (constCfg αΓ βΓ (some false) u [])) =
          some (constCfg αΓ βΓ (some true) [] []) := fun u ↦ by
      induction u with
      | nil =>
        refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun b ↦ by cases b <;> rfl)
      | cons _ _ ih =>
        rw [List.length_cons, Nat.add_right_comm]
        refine exists_iterate_step ?_ ih
        exact congrArg some (cfg_ext rfl rfl fun b ↦ by cases b <;> rfl)
    have hwrite : ∃ s ≤ 1,
        (flip bind (TM2.step (constProg αΓ βΓ w₀)))^[s]
          (some (constCfg αΓ βΓ (some true) [] [])) =
          some (constCfg αΓ βΓ none [] (w₀.map (Equiv.refl βΓ).invFun)) := by
      refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
      dsimp only [TM2.step, constProg, constCfg]
      rw [stepAux_pushRevListStmt, List.reverse_reverse]
      exact congrArg some (cfg_ext rfl rfl fun b ↦ by cases b <;> simp [Equiv.refl])
    refine TM2OutputsInTime.mono
      (outputsInTimeOfExists false true (constΓ αΓ βΓ) Bool false Bool false
        (constProg αΓ βΓ w₀) L (w₀.map (Equiv.refl βΓ).invFun) ((L.length + 1) + 1)
        (constCfg αΓ βΓ (some false) L [])
        (constCfg αΓ βΓ none [] (w₀.map (Equiv.refl βΓ).invFun))
        ⟨rfl, rfl, rfl, fun k hk ↦ by cases k <;> [exact (hk rfl).elim; rfl]⟩
        ⟨rfl, rfl, rfl, fun k hk ↦ by cases k <;> [rfl; exact (hk rfl).elim]⟩
        (exists_iterate_trans (hclear L) hwrite)) ?_
    simp only [L, List.length_map, Polynomial.eval_add, Polynomial.eval_X, Polynomial.eval_C]
    omega

/-- Explicit linear time polynomial `X + 2` of `Turing.constComputableInPolyTime`. -/
@[simp]
lemma constComputableInPolyTime_time {α β αΓ βΓ : Type} [Fintype αΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) (b₀ : β) :
    (constComputableInPolyTime ea eb b₀).time = Polynomial.X + Polynomial.C 2 := by rfl

private def liftStmt {K K' : Type} {Γ' : K' → Type} {Λ Λ' σ σ' : Type}
    (injK : K → K') (injΛ : Λ → Λ') (onHalt : Option Λ')
    (getσ : σ' → σ) (setσ : σ' → σ → σ') :
    TM2.Stmt (fun k ↦ Γ' (injK k)) Λ σ → TM2.Stmt Γ' Λ' σ'
  | .push k f q => .push (injK k) (fun s ↦ f (getσ s)) (liftStmt injK injΛ onHalt getσ setσ q)
  | .peek k f q =>
    .peek (injK k) (fun s o ↦ setσ s (f (getσ s) o)) (liftStmt injK injΛ onHalt getσ setσ q)
  | .pop k f q =>
    .pop (injK k) (fun s o ↦ setσ s (f (getσ s) o)) (liftStmt injK injΛ onHalt getσ setσ q)
  | .load a q => .load (fun s ↦ setσ s (a (getσ s))) (liftStmt injK injΛ onHalt getσ setσ q)
  | .branch c q₁ q₂ =>
    .branch (fun s ↦ c (getσ s))
      (liftStmt injK injΛ onHalt getσ setσ q₁) (liftStmt injK injΛ onHalt getσ setσ q₂)
  | .goto l => .goto (fun s ↦ injΛ (l (getσ s)))
  | .halt => match onHalt with | some l => .goto (fun _ ↦ l) | none => .halt

private def liftCfg {K K' : Type} {Γ' : K' → Type} {Λ Λ' σ σ' : Type}
    (injK : K → K') (injΛ : Λ → Λ') (onHalt : Option Λ')
    (mkσ : σ → σ') (mkStk : (∀ k, List (Γ' (injK k))) → ∀ k', List (Γ' k'))
    (c : TM2.Cfg (fun k ↦ Γ' (injK k)) Λ σ) : TM2.Cfg Γ' Λ' σ' :=
  ⟨match c.l with | some l => some (injΛ l) | none => onHalt, mkσ c.var, mkStk c.stk⟩

private lemma stepAux_liftStmt {K K' : Type} [DecidableEq K] [DecidableEq K']
    {Γ' : K' → Type} {Λ Λ' σ σ' : Type}
    (injK : K → K') (injΛ : Λ → Λ') (onHalt : Option Λ')
    (getσ : σ' → σ) (setσ : σ' → σ → σ') (mkσ : σ → σ')
    (hget : ∀ v, getσ (mkσ v) = v) (hset : ∀ v w, setσ (mkσ v) w = mkσ w)
    (mkStk : (∀ k, List (Γ' (injK k))) → ∀ k', List (Γ' k'))
    (hgetStk : ∀ S k, mkStk S (injK k) = S k)
    (hupdStk : ∀ S k u, Function.update (mkStk S) (injK k) u = mkStk (Function.update S k u))
    (s : TM2.Stmt (fun k ↦ Γ' (injK k)) Λ σ) (v : σ) (S : ∀ k, List (Γ' (injK k))) :
    TM2.stepAux (liftStmt injK injΛ onHalt getσ setσ s) (mkσ v) (mkStk S) =
      liftCfg injK injΛ onHalt mkσ mkStk (TM2.stepAux s v S) := by
  induction s generalizing v S with
  | push k f q ih => simp only [liftStmt, TM2.stepAux, hget, hgetStk, hupdStk]; exact ih v _
  | peek k f q ih => simp only [liftStmt, TM2.stepAux, hget, hgetStk, hset]; exact ih _ S
  | pop k f q ih => simp only [liftStmt, TM2.stepAux, hget, hgetStk, hset, hupdStk]; exact ih _ _
  | load a q ih => simp only [liftStmt, TM2.stepAux, hget, hset]; exact ih _ S
  | branch c q₁ q₂ ih₁ ih₂ =>
    simp only [liftStmt, TM2.stepAux, hget]; cases c v <;> [exact ih₂ v S; exact ih₁ v S]
  | goto l => simp [liftStmt, TM2.stepAux, liftCfg, hget]
  | halt => cases onHalt <;> rfl

private lemma iterate_liftStmt {K K' : Type} [DecidableEq K] [DecidableEq K']
    {Γ' : K' → Type} {Λ Λ' σ σ' : Type}
    (injK : K → K') (injΛ : Λ → Λ') (onHalt : Option Λ')
    (getσ : σ' → σ) (setσ : σ' → σ → σ') (mkσ : σ → σ')
    (hget : ∀ v, getσ (mkσ v) = v) (hset : ∀ v w, setσ (mkσ v) w = mkσ w)
    (mkStk : (∀ k, List (Γ' (injK k))) → ∀ k', List (Γ' k'))
    (hgetStk : ∀ S k, mkStk S (injK k) = S k)
    (hupdStk : ∀ S k u, Function.update (mkStk S) (injK k) u = mkStk (Function.update S k u))
    (M₀ : Λ → TM2.Stmt (fun k ↦ Γ' (injK k)) Λ σ) (M' : Λ' → TM2.Stmt Γ' Λ' σ')
    (hM : ∀ l, M' (injΛ l) = liftStmt injK injΛ onHalt getσ setσ (M₀ l))
    (t : ℕ) {c c' : TM2.Cfg (fun k ↦ Γ' (injK k)) Λ σ}
    (ht : (flip bind (TM2.step M₀))^[t] (some c) = some c') :
    (flip bind (TM2.step M'))^[t] (some (liftCfg injK injΛ onHalt mkσ mkStk c)) =
      some (liftCfg injK injΛ onHalt mkσ mkStk c') := by
  induction t generalizing c with
  | zero => obtain rfl : c = c' := Option.some.inj ht; rfl
  | succ t ih =>
    rcases c with ⟨_ | l, v, S⟩
    · rw [Function.iterate_succ_apply] at ht
      change (flip bind (TM2.step M₀))^[t] none = some c' at ht
      rw [iterate_bind_none] at ht; cases ht
    · have hstep₀ : TM2.step M₀ ⟨some l, v, S⟩ = some (TM2.stepAux (M₀ l) v S) := rfl
      rw [iterate_bind_some_step _ t hstep₀] at ht
      have hstep : TM2.step M' (liftCfg injK injΛ onHalt mkσ mkStk ⟨some l, v, S⟩) =
          some (liftCfg injK injΛ onHalt mkσ mkStk (TM2.stepAux (M₀ l) v S)) := by
        change some (TM2.stepAux (M' (injΛ l)) (mkσ v) (mkStk S)) = _
        rw [hM l, stepAux_liftStmt injK injΛ onHalt getσ setσ mkσ hget hset mkStk hgetStk hupdStk]
      rw [iterate_bind_some_step _ t hstep]; exact ih ht

private def transferStmt {K' : Type} {Γ' : K' → Type} {Λ' σ' : Type}
    (kSrc kDst : K') (tr : Γ' kSrc → Γ' kDst)
    (getOpt : σ' → Option (Γ' kDst)) (setOpt : Option (Γ' kDst) → σ') (v₀ : σ')
    (lLoop : Λ') (onEmpty : Option Λ') (dOpt : Option (Γ' kDst)) : TM2.Stmt Γ' Λ' σ' :=
  match dOpt with
  | none => match onEmpty with | some l => .goto (fun _ ↦ l) | none => .halt
  | some d =>
    .pop kSrc (fun _ o ↦ setOpt (o.map tr))
      (.branch (fun s ↦ (getOpt s).isSome)
        (.push kDst (fun s ↦ (getOpt s).getD d) (.load (fun _ ↦ v₀) (.goto fun _ ↦ lLoop)))
        (.load (fun _ ↦ v₀) (match onEmpty with | some l => .goto (fun _ ↦ l) | none => .halt)))

private lemma exists_iterate_transferStmt {K' : Type} [DecidableEq K'] {Γ' : K' → Type}
    {Λ' σ' : Type} (M : Λ' → TM2.Stmt Γ' Λ' σ')
    (kSrc kDst : K') (hne : kSrc ≠ kDst) (tr : Γ' kSrc → Γ' kDst)
    (getOpt : σ' → Option (Γ' kDst)) (setOpt : Option (Γ' kDst) → σ') (v₀ : σ')
    (hget_some : ∀ x, getOpt (setOpt (some x)) = some x) (hget_none : getOpt (setOpt none) = none)
    (lLoop : Λ') (onEmpty : Option Λ') (dOpt : Option (Γ' kDst))
    (hdOpt : ∀ _ : Γ' kDst, dOpt.isSome)
    (hM : M lLoop = transferStmt kSrc kDst tr getOpt setOpt v₀ lLoop onEmpty dOpt)
    (S₀ : ∀ k, List (Γ' k)) (u : List (Γ' kSrc)) (acc : List (Γ' kDst)) :
    ∃ s ≤ u.length + 1,
      (flip bind (TM2.step M))^[s]
        (some ⟨some lLoop, v₀, Function.update (Function.update S₀ kSrc u) kDst acc⟩) =
        some ⟨onEmpty, v₀,
          Function.update (Function.update S₀ kSrc []) kDst ((u.reverse.map tr) ++ acc)⟩ := by
  have hstk_eq : ∀ (a : List (Γ' kSrc)) (b : List (Γ' kDst)) (k : K'),
      Function.update (Function.update (Function.update S₀ kSrc a) kDst b) kSrc a.tail k =
        Function.update (Function.update S₀ kSrc a.tail) kDst b k := fun a b k ↦ by
    by_cases hk1 : k = kSrc
    · subst hk1; simp [hne]
    · by_cases hk2 : k = kDst <;> [ (subst hk2; simp [hk1]); simp [hk1, hk2] ]
  rcases hd : dOpt with _ | d
  · cases u with
    | nil =>
      cases acc with
      | nil =>
        refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        change some (TM2.stepAux (M lLoop) v₀ _) = _; rw [hM, hd]; cases onEmpty <;> rfl
      | cons y _ => have h := hdOpt y; rw [hd] at h; cases h
    | cons x _ => have h := hdOpt (tr x); rw [hd] at h; cases h
  · induction u generalizing acc with
    | nil =>
      refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
      change some (TM2.stepAux (M lLoop) v₀ _) = _
      rw [hM, hd]; dsimp only [transferStmt, TM2.stepAux]
      rw [Function.update_of_ne hne, Function.update_self]
      simp only [List.head?_nil, Option.map_none, hget_none, Option.isSome_none, Bool.cond_false,
        List.reverse_nil, List.map_nil, List.nil_append]
      cases onEmpty <;> exact congrArg some (cfg_ext rfl rfl (hstk_eq [] acc))
    | cons x xs ih =>
      rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.map_append,
        List.append_assoc, List.map_cons, List.map_nil, List.singleton_append]
      refine exists_iterate_step ?_ (ih (tr x :: acc))
      change some (TM2.stepAux (M lLoop) v₀ _) = _
      rw [hM, hd]; dsimp only [transferStmt, TM2.stepAux]
      rw [Function.update_of_ne hne, Function.update_self]
      simp only [List.head?_cons, Option.map_some, hget_some, Option.isSome_some, Bool.cond_true,
        Option.getD_some]
      refine congrArg some (cfg_ext rfl rfl fun k ↦ ?_)
      dsimp only
      by_cases hk : k = kDst
      · subst hk
        rw [Function.update_self, Function.update_self, hstk_eq (x :: xs) acc k,
          Function.update_self]
      · rw [Function.update_of_ne hk, Function.update_of_ne hk, hstk_eq (x :: xs) acc k,
          Function.update_of_ne hk]; rfl

private abbrev filterMapΓ (αΓ βΓ : Type) : Fin 3 → Type | 0 => αΓ | 1 | 2 => βΓ

private def filterMapProg (αΓ βΓ : Type) (bOpt : Option βΓ) (p : αΓ → Option βΓ) :
    Bool → TM2.Stmt (filterMapΓ αΓ βΓ) Bool (Option (Option βΓ))
  | false =>
    match bOpt with
    | none =>
      .pop 0 (fun _ o ↦ o.map fun _ ↦ none)
        (.branch Option.isSome (.load (fun _ ↦ none) (.goto fun _ ↦ false))
          (.load (fun _ ↦ none) .halt))
    | some b₀ =>
      .pop 0 (fun _ o ↦ o.map p)
        (.branch Option.isSome
          (.branch (fun v ↦ (v.getD none).isSome)
            (.push 1 (fun v ↦ (v.getD none).getD b₀) (.load (fun _ ↦ none) (.goto fun _ ↦ false)))
            (.load (fun _ ↦ none) (.goto fun _ ↦ false)))
          (.load (fun _ ↦ none) (.goto fun _ ↦ true)))
  | true => transferStmt 1 2 id (fun v ↦ v.getD none) (fun o ↦ o.map some) none true none bOpt

private def filterMapCfg (αΓ βΓ : Type) (l : Option Bool) (u₀ : List αΓ) (u₁ u₂ : List βΓ) :
    TM2.Cfg (filterMapΓ αΓ βΓ) Bool (Option (Option βΓ)) :=
  ⟨l, none, fun | 0 => u₀ | 1 => u₁ | 2 => u₂⟩

/-- Every symbolwise `List.filterMap p` operation between finite alphabets `αΓ` and `βΓ` is
computable in linear ($2n + 2$) time on a three-stack `FinTM2` machine. -/
noncomputable def filterMapListComputableInPolyTime (αΓ βΓ : Type)
    [Fintype αΓ] [Fintype βΓ] (p : αΓ → Option βΓ) :
    TM2ComputableInPolyTime (id : List αΓ → List αΓ) (id : List βΓ → List βΓ)
      (List.filterMap p) where
  tm :=
    { K := Fin 3, k₀ := 0, k₁ := 2, Γ := filterMapΓ αΓ βΓ, Λ := Bool, main := false,
      σ := Option (Option βΓ), initialState := none,
      Γk₀Fin := inferInstanceAs (Fintype αΓ), m := filterMapProg αΓ βΓ (sampleOpt βΓ) p }
  inputAlphabet := Equiv.refl αΓ
  outputAlphabet := Equiv.refl βΓ
  time := Polynomial.C 2 * Polynomial.X + Polynomial.C 2
  outputsFun L := by
    let bOpt := sampleOpt βΓ
    let prog := filterMapProg αΓ βΓ bOpt p
    have hev : ∃ s ≤ 2 * L.length + 2,
        (flip bind (TM2.step prog))^[s] (some (filterMapCfg αΓ βΓ (some false) L [] [])) =
          some (filterMapCfg αΓ βΓ none [] [] (L.filterMap p)) := by
      rcases hb : bOpt with _ | b₀
      · have hp_none : ∀ a, p a = none := fun a ↦ by
          rcases hpa : p a with _ | b; · rfl
          have h := sampleOpt_isSome b; change bOpt.isSome = true at h; rw [hb] at h; cases h
        have hflt : L.filterMap p = [] := by
          induction L with | nil => rfl | cons a _ ih => simp [hp_none a, ih]
        rw [hflt]
        have hclr : ∀ u : List αΓ, ∃ s ≤ u.length + 1,
            (flip bind (TM2.step prog))^[s] (some (filterMapCfg αΓ βΓ (some false) u [] [])) =
              some (filterMapCfg αΓ βΓ none [] [] []) := fun u ↦ by
          induction u with
          | nil =>
            refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
            change some (TM2.stepAux (prog false) none _) = _
            simp only [prog, filterMapProg, hb, TM2.stepAux, filterMapCfg]
            exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
          | cons _ _ ih =>
            rw [List.length_cons, Nat.add_right_comm]
            refine exists_iterate_step ?_ ih
            change some (TM2.stepAux (prog false) none _) = _
            simp only [prog, filterMapProg, hb, TM2.stepAux, filterMapCfg]
            exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
        rcases hclr L with ⟨s, hs, h⟩; exact ⟨s, hs.trans (by omega), h⟩
      · have h1 : ∀ (u : List αΓ) (acc : List βΓ), ∃ s ≤ u.length + 1,
            (flip bind (TM2.step prog))^[s] (some (filterMapCfg αΓ βΓ (some false) u acc [])) =
              some (filterMapCfg αΓ βΓ (some true) [] ((u.filterMap p).reverse ++ acc) []) := by
          intro u; induction u with
          | nil =>
            intro acc; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
            change some (TM2.stepAux (prog false) none _) = _
            simp only [prog, filterMapProg, hb, TM2.stepAux, filterMapCfg, List.filterMap_nil,
              List.reverse_nil, List.nil_append]
            exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
          | cons a as ih =>
            intro acc; rw [List.length_cons, Nat.add_right_comm]
            rcases hpa : p a with _ | b
            · simp only [List.filterMap_cons_none hpa]
              refine exists_iterate_step ?_ (ih acc)
              change some (TM2.stepAux (prog false) none _) = _
              dsimp only [prog, filterMapProg]
              rw [hb]
              dsimp only [TM2.stepAux, filterMapCfg, List.head?_cons, Option.map_some]
              rw [hpa]
              exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
            · simp only [List.filterMap_cons_some hpa, List.reverse_cons, List.append_assoc,
                List.singleton_append]
              refine exists_iterate_step ?_ (ih (b :: acc))
              change some (TM2.stepAux (prog false) none _) = _
              dsimp only [prog, filterMapProg]
              rw [hb]
              dsimp only [TM2.stepAux, filterMapCfg, List.head?_cons, Option.map_some]
              rw [hpa]
              exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
        have h1L := h1 L []; rw [List.append_nil] at h1L
        let emptyStk : ∀ k : Fin 3, List (filterMapΓ αΓ βΓ k) := fun _ ↦ []
        have hcfg_mid : filterMapCfg αΓ βΓ (some true) [] (L.filterMap p).reverse [] =
            ⟨some true, none,
              Function.update (Function.update emptyStk 1 (L.filterMap p).reverse) 2 []⟩ :=
          cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl
        rw [hcfg_mid] at h1L
        have h2 := exists_iterate_transferStmt prog 1 2 (by decide) id
          (fun v ↦ v.getD none) (fun o ↦ o.map some) none (fun _ ↦ rfl) rfl
          true none bOpt sampleOpt_isSome rfl emptyStk (L.filterMap p).reverse []
        rw [List.reverse_reverse, List.map_id, List.append_nil, List.length_reverse] at h2
        have hcfg_end :
            (⟨none, none, Function.update (Function.update emptyStk 1 []) 2 (L.filterMap p)⟩ :
              TM2.Cfg (filterMapΓ αΓ βΓ) Bool (Option (Option βΓ))) =
            filterMapCfg αΓ βΓ none [] [] (L.filterMap p) :=
          cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl
        rw [hcfg_end] at h2
        rcases exists_iterate_trans h1L h2 with ⟨s, hs, htot⟩
        exact ⟨s, hs.trans (by have := List.length_filterMap_le p L; omega), htot⟩
    let instΓ0 : Fintype (filterMapΓ αΓ βΓ 0) := inferInstanceAs (Fintype αΓ)
    have hmapL : List.map (Equiv.refl αΓ).invFun L = L := List.map_id L
    have hmapOut : List.map (Equiv.refl βΓ).invFun (L.filterMap p) = L.filterMap p :=
      List.map_id (L.filterMap p)
    dsimp only [id_eq]
    rw [hmapL, hmapOut]
    refine TM2OutputsInTime.mono
      (@outputsInTimeOfExists (Fin 3) _ _ 0 2 (filterMapΓ αΓ βΓ) instΓ0 Bool _ false
        (Option (Option βΓ)) _ none prog (L : List (filterMapΓ αΓ βΓ 0))
        (L.filterMap p : List (filterMapΓ αΓ βΓ 2)) (2 * L.length + 2)
        (filterMapCfg αΓ βΓ (some false) L [] [])
        (filterMapCfg αΓ βΓ none [] [] (L.filterMap p))
        ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [exact (hi rfl).elim; rfl; rfl]⟩
        ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [rfl; rfl; exact (hi rfl).elim]⟩ hev) ?_
    simp

/-- Explicit linear time polynomial `2 * X + 2` of
`Turing.filterMapListComputableInPolyTime`. -/
@[simp]
lemma filterMapListComputableInPolyTime_time (αΓ βΓ : Type)
    [Fintype αΓ] [Fintype βΓ] (p : αΓ → Option βΓ) :
    (filterMapListComputableInPolyTime αΓ βΓ p).time =
      Polynomial.C 2 * Polynomial.X + Polynomial.C 2 := by rfl

/-- First Cartesian projection `Prod.fst : α × β → α` is computable in polynomial (linear) time
under `encodeProdList ea eb` over finite alphabets `αΓ` and `βΓ`. -/
noncomputable def fstComputableInPolyTime {α β αΓ βΓ : Type} [Fintype αΓ] [Fintype βΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) :
    TM2ComputableInPolyTime (encodeProdList ea eb) ea Prod.fst :=
  let M := filterMapListComputableInPolyTime (αΓ ⊕ βΓ) αΓ Sum.getLeft?
  { tm := M.tm, inputAlphabet := M.inputAlphabet, outputAlphabet := M.outputAlphabet, time := M.time
    outputsFun := fun p ↦ by
      have hflt : (encodeProdList ea eb p).filterMap Sum.getLeft? = ea p.1 := by
        simp [encodeProdList_def, Function.comp_def]
      simpa only [id_eq, hflt] using M.outputsFun (encodeProdList ea eb p) }

/-- Explicit linear time polynomial `2 * X + 2` of `Turing.fstComputableInPolyTime`. -/
@[simp]
lemma fstComputableInPolyTime_time {α β αΓ βΓ : Type} [Fintype αΓ] [Fintype βΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) :
    (fstComputableInPolyTime ea eb).time =
      Polynomial.C 2 * Polynomial.X + Polynomial.C 2 := by rfl

/-- Second Cartesian projection `Prod.snd : α × β → β` is computable in polynomial (linear) time
under `encodeProdList ea eb` over finite alphabets `αΓ` and `βΓ`. -/
noncomputable def sndComputableInPolyTime {α β αΓ βΓ : Type} [Fintype αΓ] [Fintype βΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) :
    TM2ComputableInPolyTime (encodeProdList ea eb) eb Prod.snd :=
  let M := filterMapListComputableInPolyTime (αΓ ⊕ βΓ) βΓ Sum.getRight?
  { tm := M.tm, inputAlphabet := M.inputAlphabet, outputAlphabet := M.outputAlphabet, time := M.time
    outputsFun := fun p ↦ by
      have hflt : (encodeProdList ea eb p).filterMap Sum.getRight? = eb p.2 := by
        simp [encodeProdList_def, Function.comp_def]
      simpa only [id_eq, hflt] using M.outputsFun (encodeProdList ea eb p) }

/-- Explicit linear time polynomial `2 * X + 2` of `Turing.sndComputableInPolyTime`. -/
@[simp]
lemma sndComputableInPolyTime_time {α β αΓ βΓ : Type} [Fintype αΓ] [Fintype βΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) :
    (sndComputableInPolyTime ea eb).time =
      Polynomial.C 2 * Polynomial.X + Polynomial.C 2 := by rfl

end Turing

namespace Computability

open Turing

/-- The identity map is computable in polynomial time over any finite alphabet. -/
theorem computableInPolyTime_id {α αΓ : Type} [Finite αΓ] (ea : α → List αΓ) :
    ComputableInPolyTime ea ea id := by
  let _ := Fintype.ofFinite αΓ
  exact ⟨idComputableInPolyTime ea⟩

/-- Every constant map `fun _ : α ↦ b₀` is computable in polynomial time over any finite input
alphabet. -/
theorem computableInPolyTime_const {α β αΓ βΓ : Type} [Finite αΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) (b₀ : β) :
    ComputableInPolyTime ea eb (fun _ ↦ b₀) := by
  let _ := Fintype.ofFinite αΓ
  exact ⟨constComputableInPolyTime ea eb b₀⟩

/-- First Cartesian projection `Prod.fst` is computable in polynomial time under
`encodeProdList ea eb`. -/
theorem computableInPolyTime_fst {α β αΓ βΓ : Type} [Finite αΓ] [Finite βΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) :
    ComputableInPolyTime (encodeProdList ea eb) ea Prod.fst := by
  let _ := Fintype.ofFinite αΓ
  let _ := Fintype.ofFinite βΓ
  exact ⟨fstComputableInPolyTime ea eb⟩

/-- Second Cartesian projection `Prod.snd` is computable in polynomial time under
`encodeProdList ea eb`. -/
theorem computableInPolyTime_snd {α β αΓ βΓ : Type} [Finite αΓ] [Finite βΓ]
    (ea : α → List αΓ) (eb : β → List βΓ) :
    ComputableInPolyTime (encodeProdList ea eb) eb Prod.snd := by
  let _ := Fintype.ofFinite αΓ
  let _ := Fintype.ofFinite βΓ
  exact ⟨sndComputableInPolyTime ea eb⟩

end Computability

end

section

namespace Turing

open Computability StateTransition

private abbrev CompK (K₁ K₂ : Type) := (K₁ ⊕ K₂) ⊕ Unit

private abbrev CompΛ (Λ₁ Λ₂ : Type) := (Λ₁ ⊕ Λ₂) ⊕ Bool

private abbrev compΓ {K₁ K₂ : Type} (Γ₁ : K₁ → Type) (Γ₂ : K₂ → Type) (βΓ : Type) :
    CompK K₁ K₂ → Type
  | .inl (.inl k) => Γ₁ k | .inl (.inr k) => Γ₂ k | .inr () => βΓ

/-- Sequential composition of polynomial-time multi-stack machines: if `h₁` computes `f : α → β`
in polynomial time and `h₂` computes `g : β → γ` in polynomial time, then `h₁.comp h₂` computes
`g ∘ f : α → γ` in polynomial time. -/
noncomputable def TM2ComputableInPolyTime.comp {α β γ αΓ βΓ γΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List γΓ} {f : α → β} {g : β → γ}
    (h₁ : TM2ComputableInPolyTime ea eb f) (h₂ : TM2ComputableInPolyTime eb ec g) :
    TM2ComputableInPolyTime ea ec (g ∘ f) := by
  let _ := h₁.tm.kDecidableEq; let _ := h₂.tm.kDecidableEq
  let _ := h₁.tm.kFin; let _ := h₂.tm.kFin
  let _ := h₁.tm.ΛFin; let _ := h₂.tm.ΛFin
  let _ := h₁.tm.σFin; let _ := h₂.tm.σFin
  let _ := h₁.tm.Γk₀Fin; let _ := h₂.tm.Γk₀Fin
  let _ : Fintype βΓ := Fintype.ofEquiv _ h₂.inputAlphabet
  let K' := CompK h₁.tm.K h₂.tm.K
  let Γ' := compΓ h₁.tm.Γ h₂.tm.Γ βΓ
  let Λ' := CompΛ h₁.tm.Λ h₂.tm.Λ
  let σ' := h₁.tm.σ × h₂.tm.σ × Option βΓ × Option (h₂.tm.Γ h₂.tm.k₀)
  let v₀ : σ' := (h₁.tm.initialState, h₂.tm.initialState, none, none)
  let injK₁ : h₁.tm.K → K' := Sum.inl ∘ Sum.inl
  let injK₂ : h₂.tm.K → K' := Sum.inl ∘ Sum.inr
  let injΛ₁ : h₁.tm.Λ → Λ' := Sum.inl ∘ Sum.inl
  let injΛ₂ : h₂.tm.Λ → Λ' := Sum.inl ∘ Sum.inr
  let prog : Λ' → TM2.Stmt Γ' Λ' σ' := fun
    | .inl (.inl l) =>
      liftStmt injK₁ injΛ₁ (some (.inr false)) (fun s ↦ s.1) (fun s v ↦ (v, s.2)) (h₁.tm.m l)
    | .inr false =>
      transferStmt (injK₁ h₁.tm.k₁) (.inr ()) h₁.outputAlphabet
        (fun s ↦ s.2.2.1) (fun o ↦ (h₁.tm.initialState, h₂.tm.initialState, o, none)) v₀
        (.inr false) (some (.inr true)) (sampleOpt βΓ)
    | .inr true =>
      transferStmt (.inr ()) (injK₂ h₂.tm.k₀) h₂.inputAlphabet.symm
        (fun s ↦ s.2.2.2) (fun o ↦ (h₁.tm.initialState, h₂.tm.initialState, none, o)) v₀
        (.inr true) (some (injΛ₂ h₂.tm.main)) (sampleOpt (h₂.tm.Γ h₂.tm.k₀))
    | .inl (.inr l) =>
      liftStmt injK₂ injΛ₂ none (fun s ↦ s.2.1) (fun s v ↦ (s.1, v, s.2.2)) (h₂.tm.m l)
  let B₁ := h₁.outputBoundPoly
  let pTime : Polynomial ℕ := h₁.time + Polynomial.C 2 * B₁ + Polynomial.C 2 + h₂.time.comp B₁
  let instΓk₀ : Fintype (Γ' (injK₁ h₁.tm.k₀)) := h₁.tm.Γk₀Fin
  refine
    { tm := { K := K', k₀ := injK₁ h₁.tm.k₀, k₁ := injK₂ h₂.tm.k₁, Γ := Γ',
              Λ := Λ', main := injΛ₁ h₁.tm.main, σ := σ', initialState := v₀,
              Γk₀Fin := instΓk₀, m := prog }
      inputAlphabet := h₁.inputAlphabet, outputAlphabet := h₂.outputAlphabet, time := pTime
      outputsFun := fun a ↦ ?_ }
  let in₁ := (ea a).map h₁.inputAlphabet.invFun
  let mid := eb (f a)
  let out₁ := mid.map h₁.outputAlphabet.invFun
  let in₂ := mid.map h₂.inputAlphabet.invFun
  let out₂ := (ec (g (f a))).map h₂.outputAlphabet.invFun
  let mkStk₁ : (∀ k, List (h₁.tm.Γ k)) → ∀ k', List (Γ' k') :=
    fun S ↦ fun | .inl (.inl k) => S k | .inl (.inr _) | .inr () => []
  let mkStk₂ : (∀ k, List (h₂.tm.Γ k)) → ∀ k', List (Γ' k') :=
    fun S ↦ fun | .inl (.inr k) => S k | .inl (.inl _) | .inr () => []
  let emptyStk : ∀ k', List (Γ' k') := fun _ ↦ []
  let init₁ : TM2.Cfg h₁.tm.Γ h₁.tm.Λ h₁.tm.σ := initList h₁.tm in₁
  let halt₁ : TM2.Cfg h₁.tm.Γ h₁.tm.Λ h₁.tm.σ := haltList h₁.tm out₁
  let init₂ : TM2.Cfg h₂.tm.Γ h₂.tm.Λ h₂.tm.σ := initList h₂.tm in₂
  let halt₂ : TM2.Cfg h₂.tm.Γ h₂.tm.Λ h₂.tm.σ := haltList h₂.tm out₂
  have hout₁ := h₁.outputsFun a
  have hp₁ : ∃ s ≤ h₁.time.eval (ea a).length,
      (flip bind (TM2.step prog))^[s]
        (some (liftCfg injK₁ injΛ₁ (some (.inr false))
          (fun v ↦ (v, h₂.tm.initialState, none, none)) mkStk₁ init₁)) =
        some (liftCfg injK₁ injΛ₁ (some (.inr false))
          (fun v ↦ (v, h₂.tm.initialState, none, none)) mkStk₁ halt₁) :=
    ⟨hout₁.steps, hout₁.steps_le_m, iterate_liftStmt injK₁ injΛ₁ (some (.inr false))
      (fun s ↦ s.1) (fun s v ↦ (v, s.2)) (fun v ↦ (v, h₂.tm.initialState, none, none))
      (fun _ ↦ rfl) (fun _ _ ↦ rfl) mkStk₁ (fun _ _ ↦ rfl)
      (fun S k u ↦ by
        funext j; rcases j with ((k' | _) | ⟨⟩)
        · by_cases hk : k' = k
          · subst hk; simp [mkStk₁, injK₁]
          · rw [Function.update_of_ne (a := Sum.inl (Sum.inl k')) (a' := injK₁ k)
              (fun h ↦ hk (Sum.inl.inj (Sum.inl.inj h)))]
            simp [mkStk₁, hk]
        · rfl
        · rfl)
      (h₁.tm.m : h₁.tm.Λ → TM2.Stmt (fun k ↦ Γ' (injK₁ k)) h₁.tm.Λ h₁.tm.σ) prog (fun _ ↦ rfl)
      hout₁.steps
      (by exact hout₁.evals_in_steps)⟩
  have hcfg₁_end : liftCfg injK₁ injΛ₁ (some (.inr false))
      (fun v ↦ (v, h₂.tm.initialState, none, none)) mkStk₁ halt₁ =
      ⟨some (.inr false), v₀,
        Function.update (Function.update emptyStk (injK₁ h₁.tm.k₁) out₁) (.inr ()) []⟩ :=
    cfg_ext rfl rfl fun
      | .inl (.inl k) => by
        dsimp only [liftCfg, mkStk₁, halt₁, haltList, emptyStk]
        rw [Function.update_of_ne (fun h : Sum.inl (Sum.inl k) = Sum.inr () ↦ nomatch h)]
        by_cases hk : k = h₁.tm.k₁
        · subst hk; simp [injK₁]
        · rw [Function.update_of_ne (fun h : Sum.inl (Sum.inl k) = injK₁ h₁.tm.k₁ ↦
            hk (Sum.inl.inj (Sum.inl.inj h)))]; simp [hk]
      | .inl (.inr _) | .inr () => rfl
  rw [hcfg₁_end] at hp₁
  have hp_rev₁ := exists_iterate_transferStmt prog (injK₁ h₁.tm.k₁) (.inr ()) (fun h ↦ nomatch h)
    h₁.outputAlphabet (fun s ↦ s.2.2.1) (fun o ↦ (h₁.tm.initialState, h₂.tm.initialState, o, none))
    v₀ (fun _ ↦ rfl) rfl (.inr false) (some (.inr true)) (sampleOpt βΓ) sampleOpt_isSome rfl
    emptyStk (out₁ : List (Γ' (injK₁ h₁.tm.k₁))) ([] : List (Γ' (.inr ())))
  have hout₁_map : out₁.reverse.map h₁.outputAlphabet ++ [] = mid.reverse := by
    simp [out₁, ← List.map_reverse]
  rw [hout₁_map] at hp_rev₁
  have hstk_mid :
      Function.update (Function.update emptyStk (injK₁ h₁.tm.k₁) []) (.inr ()) mid.reverse =
      Function.update (Function.update emptyStk (.inr ()) mid.reverse) (injK₂ h₂.tm.k₀) [] := by
    funext j; rcases j with ((k | k) | u)
    · rw [Function.update_of_ne (fun h : Sum.inl (Sum.inl k) = Sum.inr () ↦ nomatch h),
        Function.update_of_ne (fun h : Sum.inl (Sum.inl k) = injK₂ h₂.tm.k₀ ↦ nomatch h),
        Function.update_of_ne (fun h : Sum.inl (Sum.inl k) = Sum.inr () ↦ nomatch h)]
      by_cases hk : k = h₁.tm.k₁
      · subst hk; simp [emptyStk, injK₁]
      · rw [Function.update_of_ne (fun h : Sum.inl (Sum.inl k) = injK₁ h₁.tm.k₁ ↦
          hk (Sum.inl.inj (Sum.inl.inj h)))]
    · rw [Function.update_of_ne (fun h : Sum.inl (Sum.inr k) = Sum.inr () ↦ nomatch h),
        Function.update_of_ne (fun h : Sum.inl (Sum.inr k) = injK₁ h₁.tm.k₁ ↦ nomatch h)]
      by_cases hk : k = h₂.tm.k₀
      · subst hk; simp [emptyStk, injK₂]
      · rw [Function.update_of_ne (fun h : Sum.inl (Sum.inr k) = injK₂ h₂.tm.k₀ ↦
          hk (Sum.inr.inj (Sum.inl.inj h)))]; rfl
    · cases u
      rw [Function.update_self,
        Function.update_of_ne (a := (Sum.inr () : K')) (a' := injK₂ h₂.tm.k₀)
          (fun h ↦ nomatch h),
        Function.update_self]
  rw [hstk_mid] at hp_rev₁
  have hp_rev₂ := exists_iterate_transferStmt prog (.inr ()) (injK₂ h₂.tm.k₀) (fun h ↦ nomatch h)
    h₂.inputAlphabet.symm (fun s ↦ s.2.2.2)
    (fun o ↦ (h₁.tm.initialState, h₂.tm.initialState, none, o))
    v₀ (fun _ ↦ rfl) rfl (.inr true) (some (injΛ₂ h₂.tm.main)) (sampleOpt (h₂.tm.Γ h₂.tm.k₀))
    sampleOpt_isSome rfl emptyStk (mid.reverse : List (Γ' (.inr ())))
    ([] : List (Γ' (injK₂ h₂.tm.k₀)))
  have hmid_map : mid.reverse.reverse.map h₂.inputAlphabet.symm ++ [] = in₂ := by simp [in₂]
  rw [hmid_map] at hp_rev₂
  have hcfg₂_start :
      (⟨some (injΛ₂ h₂.tm.main), v₀,
        Function.update (Function.update emptyStk (.inr ()) []) (injK₂ h₂.tm.k₀) in₂⟩ :
        TM2.Cfg Γ' Λ' σ') =
      liftCfg injK₂ injΛ₂ none (fun v ↦ (h₁.tm.initialState, v, none, none)) mkStk₂ init₂ :=
    cfg_ext rfl rfl fun
      | .inl (.inl _) | .inr () => rfl
      | .inl (.inr k) => by
        dsimp only [liftCfg, mkStk₂, init₂, initList, emptyStk]
        by_cases hk : k = h₂.tm.k₀
        · subst hk; simp [injK₂]
        · rw [Function.update_of_ne (fun h : Sum.inl (Sum.inr k) = injK₂ h₂.tm.k₀ ↦
            hk (Sum.inr.inj (Sum.inl.inj h))),
            Function.update_of_ne (fun h : Sum.inl (Sum.inr k) = Sum.inr () ↦ nomatch h)]
          simp [hk]
  rw [hcfg₂_start] at hp_rev₂
  have hout₂ := h₂.outputsFun (f a)
  have hp₂ : ∃ s ≤ h₂.time.eval mid.length,
      (flip bind (TM2.step prog))^[s]
        (some (liftCfg injK₂ injΛ₂ none
          (fun v ↦ (h₁.tm.initialState, v, none, none)) mkStk₂ init₂)) =
        some (liftCfg injK₂ injΛ₂ none
          (fun v ↦ (h₁.tm.initialState, v, none, none)) mkStk₂ halt₂) :=
    ⟨hout₂.steps, hout₂.steps_le_m, iterate_liftStmt injK₂ injΛ₂ none
      (fun s ↦ s.2.1) (fun s v ↦ (s.1, v, s.2.2)) (fun v ↦ (h₁.tm.initialState, v, none, none))
      (fun _ ↦ rfl) (fun _ _ ↦ rfl) mkStk₂ (fun _ _ ↦ rfl)
      (fun S k u ↦ by
        funext j; rcases j with ((_ | k') | ⟨⟩)
        · rfl
        · by_cases hk : k' = k
          · subst hk; simp [mkStk₂, injK₂]
          · rw [Function.update_of_ne (a := Sum.inl (Sum.inr k')) (a' := injK₂ k)
              (fun h ↦ hk (Sum.inr.inj (Sum.inl.inj h)))]
            simp [mkStk₂, hk]
        · rfl)
      (h₂.tm.m : h₂.tm.Λ → TM2.Stmt (fun k ↦ Γ' (injK₂ k)) h₂.tm.Λ h₂.tm.σ) prog (fun _ ↦ rfl)
      hout₂.steps
      (by exact hout₂.evals_in_steps)⟩
  have hev_final : ∃ s ≤ pTime.eval (ea a).length,
      (flip bind (TM2.step prog))^[s]
        (some (liftCfg injK₁ injΛ₁ (some (.inr false))
          (fun v ↦ (v, h₂.tm.initialState, none, none)) mkStk₁ init₁)) =
        some (liftCfg injK₂ injΛ₂ none
          (fun v ↦ (h₁.tm.initialState, v, none, none)) mkStk₂ halt₂) := by
    rcases exists_iterate_trans (exists_iterate_trans (exists_iterate_trans hp₁ hp_rev₁) hp_rev₂)
      hp₂ with ⟨s, hs, hev⟩
    have hmid_le : mid.length ≤ B₁.eval (ea a).length := h₁.length_output_le a
    have ht2_le : h₂.time.eval mid.length ≤ (h₂.time.comp B₁).eval (ea a).length := by
      rw [Polynomial.eval_comp]; exact h₂.time.monotone_eval_nat hmid_le
    have hout₁_len : out₁.length = mid.length := by simp [out₁]
    have hmrev_len : mid.reverse.length = mid.length := List.length_reverse
    refine ⟨s, hs.trans ?_, hev⟩
    simp only [pTime, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C]; omega
  refine @outputsInTimeOfExists K' _ _ (injK₁ h₁.tm.k₀) (injK₂ h₂.tm.k₁) Γ' instΓk₀ Λ' _
    (injΛ₁ h₁.tm.main) σ' _ v₀ prog (in₁ : List (Γ' (injK₁ h₁.tm.k₀)))
    (out₂ : List (Γ' (injK₂ h₂.tm.k₁))) (pTime.eval (ea a).length)
    (liftCfg injK₁ injΛ₁ (some (.inr false))
      (fun v ↦ (v, h₂.tm.initialState, none, none)) mkStk₁ init₁)
    (liftCfg injK₂ injΛ₂ none
      (fun v ↦ (h₁.tm.initialState, v, none, none)) mkStk₂ halt₂)
    ⟨rfl, rfl, by simp [liftCfg, mkStk₁, init₁, initList, injK₁], fun j hj ↦ ?_⟩
    ⟨rfl, rfl, by simp [liftCfg, mkStk₂, halt₂, haltList, injK₂], fun j hj ↦ ?_⟩ hev_final
  · rcases j with ((k | _) | ⟨⟩)
    · simp [liftCfg, mkStk₁, init₁, initList, show k ≠ h₁.tm.k₀ from fun h ↦ hj (h ▸ rfl)]
    · rfl
    · rfl
  · rcases j with ((_ | k) | ⟨⟩)
    · rfl
    · simp [liftCfg, mkStk₂, halt₂, haltList, show k ≠ h₂.tm.k₁ from fun h ↦ hj (h ▸ rfl)]
    · rfl

private abbrev ProdK (K₁ K₂ : Type) := (K₁ ⊕ K₂) ⊕ Fin 6

private abbrev ProdΛ (Λ₁ Λ₂ : Type) := (Λ₁ ⊕ Λ₂) ⊕ Fin 7

private abbrev prodΓ {K₁ K₂ : Type} (Γ₁ : K₁ → Type) (Γ₂ : K₂ → Type)
    (αΓ βΓ γΓ : Type) : ProdK K₁ K₂ → Type
  | .inl (.inl k) => Γ₁ k
  | .inl (.inr k) => Γ₂ k
  | .inr 0 | .inr 1 | .inr 2 => αΓ
  | .inr 3 => βΓ
  | .inr 4 => γΓ
  | .inr 5 => βΓ ⊕ γΓ

private abbrev ProdScratch (αΓ Γ₁₀ Γ₂₀ βΓ γΓ : Type) :=
  Option (αΓ ⊕ Γ₁₀ ⊕ Γ₂₀ ⊕ βΓ ⊕ γΓ ⊕ (βΓ ⊕ γΓ))

/-- Cartesian pairing of polynomial-time multi-stack machines: if `h₁` computes `f₁ : α → β` and
`h₂` computes `f₂ : α → γ` in polynomial time over finite target alphabets `βΓ` and `γΓ`, then
`h₁.prodMk h₂` computes `fun a ↦ (f₁ a, f₂ a)` in polynomial time under `encodeProdList eb ec`. -/
noncomputable def TM2ComputableInPolyTime.prodMk {α β γ αΓ βΓ γΓ : Type}
    [Fintype βΓ] [Fintype γΓ] {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List γΓ}
    {f₁ : α → β} {f₂ : α → γ}
    (h₁ : TM2ComputableInPolyTime ea eb f₁) (h₂ : TM2ComputableInPolyTime ea ec f₂) :
    TM2ComputableInPolyTime ea (encodeProdList eb ec) (fun a ↦ (f₁ a, f₂ a)) := by
  let _ := h₁.tm.kDecidableEq; let _ := h₂.tm.kDecidableEq
  let _ := h₁.tm.kFin; let _ := h₂.tm.kFin
  let _ := h₁.tm.ΛFin; let _ := h₂.tm.ΛFin
  let _ := h₁.tm.σFin; let _ := h₂.tm.σFin
  let _ := h₁.tm.Γk₀Fin; let _ := h₂.tm.Γk₀Fin
  let _ : Fintype αΓ := Fintype.ofEquiv _ h₁.inputAlphabet
  let K' := ProdK h₁.tm.K h₂.tm.K
  let Γ' := prodΓ h₁.tm.Γ h₂.tm.Γ αΓ βΓ γΓ
  let Λ' := ProdΛ h₁.tm.Λ h₂.tm.Λ
  let Scratch := ProdScratch αΓ (h₁.tm.Γ h₁.tm.k₀) (h₂.tm.Γ h₂.tm.k₀) βΓ γΓ
  let σ' := h₁.tm.σ × h₂.tm.σ × Scratch
  let v₀ : σ' := (h₁.tm.initialState, h₂.tm.initialState, none)
  let mkScr : Scratch → σ' := fun x ↦ (h₁.tm.initialState, h₂.tm.initialState, x)
  let injK₁ : h₁.tm.K → K' := Sum.inl ∘ Sum.inl
  let injK₂ : h₂.tm.K → K' := Sum.inl ∘ Sum.inr
  let injΛ₁ : h₁.tm.Λ → Λ' := Sum.inl ∘ Sum.inl
  let injΛ₂ : h₂.tm.Λ → Λ' := Sum.inl ∘ Sum.inr
  let prog : Λ' → TM2.Stmt Γ' Λ' σ' := fun
    | .inr 0 =>
      match sampleOpt αΓ with
      | none => .goto (fun _ ↦ .inr 1)
      | some d =>
        .pop (.inr 0) (fun _ o ↦ mkScr (o.map Sum.inl))
          (.branch (fun s ↦ match s.2.2 with | some (.inl _) => true | _ => false)
            (.push (.inr 1) (fun s ↦ match s.2.2 with | some (.inl a) => a | _ => d)
              (.push (.inr 2) (fun s ↦ match s.2.2 with | some (.inl a) => a | _ => d)
                (.load (fun _ ↦ v₀) (.goto fun _ ↦ .inr 0))))
            (.load (fun _ ↦ v₀) (.goto fun _ ↦ .inr 1)))
    | .inr 1 =>
      transferStmt (.inr 1) (injK₁ h₁.tm.k₀) h₁.inputAlphabet.symm
        (fun s ↦ match s.2.2 with | some (.inr (.inl x)) => some x | _ => none)
        (fun o ↦ mkScr (o.map (Sum.inr ∘ Sum.inl))) v₀
        (.inr 1) (some (injΛ₁ h₁.tm.main)) (sampleOpt (h₁.tm.Γ h₁.tm.k₀))
    | .inl (.inl l) =>
      liftStmt injK₁ injΛ₁ (some (.inr 2)) (fun s ↦ s.1) (fun s v ↦ (v, s.2)) (h₁.tm.m l)
    | .inr 2 =>
      transferStmt (injK₁ h₁.tm.k₁) (.inr 3) h₁.outputAlphabet
        (fun s ↦ match s.2.2 with | some (.inr (.inr (.inr (.inl b)))) => some b | _ => none)
        (fun o ↦ mkScr (o.map fun b ↦ .inr (.inr (.inr (.inl b))))) v₀
        (.inr 2) (some (.inr 3)) (sampleOpt βΓ)
    | .inr 3 =>
      transferStmt (.inr 2) (injK₂ h₂.tm.k₀) h₂.inputAlphabet.symm
        (fun s ↦ match s.2.2 with | some (.inr (.inr (.inl x))) => some x | _ => none)
        (fun o ↦ mkScr (o.map fun x ↦ .inr (.inr (.inl x)))) v₀
        (.inr 3) (some (injΛ₂ h₂.tm.main)) (sampleOpt (h₂.tm.Γ h₂.tm.k₀))
    | .inl (.inr l) =>
      liftStmt injK₂ injΛ₂ (some (.inr 4))
        (fun s ↦ s.2.1) (fun s v ↦ (s.1, v, s.2.2)) (h₂.tm.m l)
    | .inr 4 =>
      transferStmt (injK₂ h₂.tm.k₁) (.inr 4) h₂.outputAlphabet
        (fun s ↦ match s.2.2 with
          | some (.inr (.inr (.inr (.inr (.inl c))))) => some c | _ => none)
        (fun o ↦ mkScr (o.map fun c ↦ .inr (.inr (.inr (.inr (.inl c)))))) v₀
        (.inr 4) (some (.inr 5)) (sampleOpt γΓ)
    | .inr 5 =>
      transferStmt (.inr 4) (.inr 5) Sum.inr
        (fun s ↦ match s.2.2 with
          | some (.inr (.inr (.inr (.inr (.inr u))))) => some u | _ => none)
        (fun o ↦ mkScr (o.map fun u ↦ .inr (.inr (.inr (.inr (.inr u)))))) v₀
        (.inr 5) (some (.inr 6)) (sampleOpt (βΓ ⊕ γΓ))
    | .inr 6 =>
      transferStmt (.inr 3) (.inr 5) Sum.inl
        (fun s ↦ match s.2.2 with
          | some (.inr (.inr (.inr (.inr (.inr u))))) => some u | _ => none)
        (fun o ↦ mkScr (o.map fun u ↦ .inr (.inr (.inr (.inr (.inr u)))))) v₀
        (.inr 6) none (sampleOpt (βΓ ⊕ γΓ))
  let B₁ := h₁.outputBoundPoly
  let B₂ := h₂.outputBoundPoly
  let pTime : Polynomial ℕ :=
    Polynomial.C 3 * Polynomial.X + Polynomial.C 7 + h₁.time + h₂.time +
      Polynomial.C 2 * B₁ + Polynomial.C 2 * B₂
  refine
    { tm := { K := K', k₀ := .inr 0, k₁ := .inr 5, Γ := Γ', Λ := Λ', main := .inr 0,
              σ := σ', initialState := v₀, Γk₀Fin := inferInstanceAs (Fintype αΓ), m := prog }
      inputAlphabet := Equiv.refl αΓ, outputAlphabet := Equiv.refl (βΓ ⊕ γΓ), time := pTime
      outputsFun := fun a ↦ ?_ }
  let L := ea a
  let y₁ := eb (f₁ a)
  let y₂ := ec (f₂ a)
  let in₁ := L.map h₁.inputAlphabet.invFun
  let out₁ := y₁.map h₁.outputAlphabet.invFun
  let in₂ := L.map h₂.inputAlphabet.invFun
  let out₂ := y₂.map h₂.outputAlphabet.invFun
  let emptyStk : ∀ k', List (Γ' k') := fun _ ↦ []
  let init₁ : TM2.Cfg h₁.tm.Γ h₁.tm.Λ h₁.tm.σ := initList h₁.tm in₁
  let halt₁ : TM2.Cfg h₁.tm.Γ h₁.tm.Λ h₁.tm.σ := haltList h₁.tm out₁
  let init₂ : TM2.Cfg h₂.tm.Γ h₂.tm.Λ h₂.tm.σ := initList h₂.tm in₂
  let halt₂ : TM2.Cfg h₂.tm.Γ h₂.tm.Λ h₂.tm.σ := haltList h₂.tm out₂
  let instΓ0 : Fintype (Γ' (.inr 0)) := inferInstanceAs (Fintype αΓ)
  have hmap_in : List.map (Equiv.refl αΓ).invFun (ea a) = L := List.map_id L
  have hmap_out : List.map (Equiv.refl (βΓ ⊕ γΓ)).invFun (encodeProdList eb ec (f₁ a, f₂ a)) =
      y₁.map Sum.inl ++ y₂.map Sum.inr := by
    rw [encodeProdList_apply]; exact List.map_id _
  rw [hmap_in, hmap_out]
  have hp0 : ∃ s ≤ L.length + 1,
      (flip bind (TM2.step prog))^[s]
        (some ⟨some (.inr 0), v₀, Function.update emptyStk (.inr 0) (L : List (Γ' (.inr 0)))⟩) =
        some ⟨some (.inr 1), v₀,
          Function.update (Function.update emptyStk (.inr 2) (L.reverse : List (Γ' (.inr 2))))
            (.inr 1) (L.reverse : List (Γ' (.inr 1)))⟩ := by
    rcases ha : sampleOpt αΓ with _ | d
    · cases hL : L with
      | nil =>
        refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        change some (TM2.stepAux (prog (.inr 0)) v₀ _) = _
        simp only [prog, ha, TM2.stepAux]
        exact congrArg some (cfg_ext rfl rfl fun j ↦ by
          rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> rfl)])
      | cons x _ => have h := sampleOpt_isSome x; rw [ha] at h; cases h
    · have hdup : ∀ (u r₁ r₂ : List αΓ), ∃ s ≤ u.length + 1,
          (flip bind (TM2.step prog))^[s]
            (some ⟨some (.inr 0), v₀,
              Function.update (Function.update (Function.update emptyStk (.inr 0) u) (.inr 2) r₂)
                (.inr 1) r₁⟩) =
            some ⟨some (.inr 1), v₀,
              Function.update (Function.update emptyStk (.inr 2) (u.reverse ++ r₂))
                (.inr 1) (u.reverse ++ r₁)⟩ := by
        intro u; induction u with
        | nil =>
          intro r₁ r₂; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
          change some (TM2.stepAux (prog (.inr 0)) v₀ _) = _
          simp only [prog, ha, TM2.stepAux, mkScr, v₀]
          exact congrArg some (cfg_ext rfl rfl fun j ↦ by
            rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> rfl)])
        | cons x xs ih =>
          intro r₁ r₂
          rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.append_assoc,
            List.singleton_append, List.append_assoc, List.singleton_append]
          refine exists_iterate_step ?_ (ih (x :: r₁) (x :: r₂))
          change some (TM2.stepAux (prog (.inr 0)) v₀ _) = _
          simp only [prog, ha, TM2.stepAux, mkScr, v₀]
          exact congrArg some (cfg_ext rfl rfl fun j ↦ by
            rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> rfl)])
      have h0eq : Function.update emptyStk (.inr 0) (L : List (Γ' (.inr 0))) =
          Function.update (Function.update (Function.update emptyStk (.inr 0) L) (.inr 2) [])
            (.inr 1) [] :=
        funext fun j ↦ by rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> rfl)]
      rw [h0eq]; simpa only [List.append_nil] using hdup L [] []
  let base₂ := Function.update emptyStk (.inr 2) (L.reverse : List (Γ' (.inr 2)))
  have hp0_eq : Function.update base₂ (.inr 1) (L.reverse : List (Γ' (.inr 1))) =
      Function.update (Function.update base₂ (.inr 1) (L.reverse : List (Γ' (.inr 1))))
        (injK₁ h₁.tm.k₀) [] := by
    funext j; rcases j with ((k | _) | j)
    · by_cases hk : k = h₁.tm.k₀ <;> [subst hk; skip] <;> simp [base₂, emptyStk, injK₁, *]
    · rfl
    · fin_cases j <;> rfl
  rw [hp0_eq] at hp0
  have hp1 := exists_iterate_transferStmt prog (.inr 1) (injK₁ h₁.tm.k₀) (fun h ↦ nomatch h)
    h₁.inputAlphabet.symm
    (fun s ↦ match s.2.2 with | some (.inr (.inl x)) => some x | _ => none)
    (fun o ↦ mkScr (o.map (Sum.inr ∘ Sum.inl))) v₀ (fun _ ↦ rfl) rfl
    (.inr 1) (some (injΛ₁ h₁.tm.main)) (sampleOpt (h₁.tm.Γ h₁.tm.k₀)) sampleOpt_isSome rfl
    base₂ (L.reverse : List (Γ' (.inr 1))) ([] : List (Γ' (injK₁ h₁.tm.k₀)))
  have hin₁_eq : L.reverse.reverse.map h₁.inputAlphabet.symm ++ [] = in₁ := by simp [in₁]
  rw [hin₁_eq, List.length_reverse] at hp1
  let mkStk₁ : (∀ k, List (h₁.tm.Γ k)) → ∀ k', List (Γ' k') := fun S ↦ fun
    | .inl (.inl k) => S k
    | .inr 2 => L.reverse
    | .inl (.inr _) | .inr 0 | .inr 1 | .inr 3 | .inr 4 | .inr 5 => []
  have hcfg₁_in :
      (⟨some (injΛ₁ h₁.tm.main), v₀,
        Function.update (Function.update base₂ (.inr 1) []) (injK₁ h₁.tm.k₀) in₁⟩ :
        TM2.Cfg Γ' Λ' σ') =
      liftCfg injK₁ injΛ₁ (some (.inr 2)) (fun v ↦ (v, h₂.tm.initialState, none)) mkStk₁ init₁ := by
    refine cfg_ext rfl rfl fun j ↦ ?_
    rcases j with ((k | _) | j)
    · dsimp only [liftCfg, mkStk₁, init₁, initList, base₂, emptyStk, injK₁, Function.comp_apply]
      by_cases hk : k = h₁.tm.k₀ <;> [subst hk; skip] <;> simp [*]
    · rfl
    · fin_cases j <;> rfl
  rw [hcfg₁_in] at hp1
  have hout₁ := h₁.outputsFun a
  have hp2 : ∃ s ≤ h₁.time.eval L.length,
      (flip bind (TM2.step prog))^[s]
        (some (liftCfg injK₁ injΛ₁ (some (.inr 2))
          (fun v ↦ (v, h₂.tm.initialState, none)) mkStk₁ init₁)) =
        some (liftCfg injK₁ injΛ₁ (some (.inr 2))
          (fun v ↦ (v, h₂.tm.initialState, none)) mkStk₁ halt₁) :=
    ⟨hout₁.steps, hout₁.steps_le_m, iterate_liftStmt injK₁ injΛ₁ (some (.inr 2))
      (fun s ↦ s.1) (fun s v ↦ (v, s.2)) (fun v ↦ (v, h₂.tm.initialState, none))
      (fun _ ↦ rfl) (fun _ _ ↦ rfl) mkStk₁ (fun _ _ ↦ rfl)
      (fun S k u ↦ by
        funext j; rcases j with ((k' | _) | j)
        · by_cases hk : k' = k
          · subst hk; simp [mkStk₁, injK₁]
          · rw [Function.update_of_ne (a := Sum.inl (Sum.inl k')) (a' := injK₁ k)
              (fun h ↦ hk (Sum.inl.inj (Sum.inl.inj h)))]; simp [mkStk₁, hk]
        · rfl
        · fin_cases j <;> rfl)
      (h₁.tm.m : h₁.tm.Λ → TM2.Stmt (fun k ↦ Γ' (injK₁ k)) h₁.tm.Λ h₁.tm.σ) prog (fun _ ↦ rfl)
      hout₁.steps
      (by exact hout₁.evals_in_steps)⟩
  have hcfg₁_out : liftCfg injK₁ injΛ₁ (some (.inr 2))
      (fun v ↦ (v, h₂.tm.initialState, none)) mkStk₁ halt₁ =
      ⟨some (.inr 2), v₀,
        Function.update (Function.update base₂ (injK₁ h₁.tm.k₁) out₁) (.inr 3) []⟩ := by
    refine cfg_ext rfl rfl fun j ↦ ?_
    rcases j with ((k | _) | j)
    · change (liftCfg injK₁ injΛ₁ (some (.inr 2))
          (fun v ↦ (v, h₂.tm.initialState, none)) mkStk₁ halt₁).stk (Sum.inl (Sum.inl k)) =
        Function.update (Function.update base₂ (injK₁ h₁.tm.k₁) out₁) (.inr 3) []
          (Sum.inl (Sum.inl k))
      dsimp only [liftCfg, mkStk₁, halt₁, haltList, base₂, emptyStk]
      rw [Function.update_of_ne (a := (Sum.inl (Sum.inl k) : K')) (a' := (Sum.inr 3 : K'))
        (fun h ↦ nomatch h)]
      by_cases hk : k = h₁.tm.k₁
      · subst hk; simp [injK₁]
      · rw [Function.update_of_ne (a := (Sum.inl (Sum.inl k) : K')) (a' := injK₁ h₁.tm.k₁)
          (fun h ↦ hk (Sum.inl.inj (Sum.inl.inj h))),
          Function.update_of_ne (a := (Sum.inl (Sum.inl k) : K')) (a' := (Sum.inr 2 : K'))
          (fun h ↦ nomatch h)]
        simp [hk]
    · rfl
    · fin_cases j <;> rfl
  rw [hcfg₁_out] at hp2
  have hp3 := exists_iterate_transferStmt prog (injK₁ h₁.tm.k₁) (.inr 3) (fun h ↦ nomatch h)
    h₁.outputAlphabet
    (fun s ↦ match s.2.2 with | some (.inr (.inr (.inr (.inl b)))) => some b | _ => none)
    (fun o ↦ mkScr (o.map fun b ↦ .inr (.inr (.inr (.inl b))))) v₀ (fun _ ↦ rfl) rfl
    (.inr 2) (some (.inr 3)) (sampleOpt βΓ) sampleOpt_isSome rfl
    base₂ (out₁ : List (Γ' (injK₁ h₁.tm.k₁))) ([] : List (Γ' (.inr 3)))
  have hy₁_eq : out₁.reverse.map h₁.outputAlphabet ++ [] = y₁.reverse := by
    simp [out₁, ← List.map_reverse]
  rw [hy₁_eq] at hp3
  let baseOut₁ := Function.update emptyStk (.inr 3) (y₁.reverse : List (Γ' (.inr 3)))
  have hstk_34 :
      Function.update (Function.update base₂ (injK₁ h₁.tm.k₁) []) (.inr 3) y₁.reverse =
      Function.update (Function.update baseOut₁ (.inr 2) (L.reverse : List (Γ' (.inr 2))))
        (injK₂ h₂.tm.k₀) [] := by
    funext j; rcases j with ((k | k) | j)
    · by_cases hk : k = h₁.tm.k₁ <;> [subst hk; skip] <;>
        simp [base₂, baseOut₁, emptyStk, injK₁, injK₂, *]
    · by_cases hk : k = h₂.tm.k₀ <;> [subst hk; skip] <;>
        simp [base₂, baseOut₁, emptyStk, injK₁, injK₂, *]
    · fin_cases j <;> rfl
  rw [hstk_34] at hp3
  have hp4 := exists_iterate_transferStmt prog (.inr 2) (injK₂ h₂.tm.k₀) (fun h ↦ nomatch h)
    h₂.inputAlphabet.symm
    (fun s ↦ match s.2.2 with | some (.inr (.inr (.inl x))) => some x | _ => none)
    (fun o ↦ mkScr (o.map fun x ↦ .inr (.inr (.inl x)))) v₀ (fun _ ↦ rfl) rfl
    (.inr 3) (some (injΛ₂ h₂.tm.main)) (sampleOpt (h₂.tm.Γ h₂.tm.k₀)) sampleOpt_isSome rfl
    baseOut₁ (L.reverse : List (Γ' (.inr 2))) ([] : List (Γ' (injK₂ h₂.tm.k₀)))
  have hin₂_eq : L.reverse.reverse.map h₂.inputAlphabet.symm ++ [] = in₂ := by simp [in₂]
  rw [hin₂_eq, List.length_reverse] at hp4
  let mkStk₂ : (∀ k, List (h₂.tm.Γ k)) → ∀ k', List (Γ' k') := fun S ↦ fun
    | .inl (.inr k) => S k
    | .inr 3 => y₁.reverse
    | .inl (.inl _) | .inr 0 | .inr 1 | .inr 2 | .inr 4 | .inr 5 => []
  have hcfg₂_in :
      (⟨some (injΛ₂ h₂.tm.main), v₀,
        Function.update (Function.update baseOut₁ (.inr 2) []) (injK₂ h₂.tm.k₀) in₂⟩ :
        TM2.Cfg Γ' Λ' σ') =
      liftCfg injK₂ injΛ₂ (some (.inr 4)) (fun v ↦ (h₁.tm.initialState, v, none)) mkStk₂ init₂ := by
    refine cfg_ext rfl rfl fun j ↦ ?_
    rcases j with ((_ | k) | j)
    · rfl
    · dsimp only [liftCfg, mkStk₂, init₂, initList, baseOut₁, emptyStk, injK₂, Function.comp_apply]
      by_cases hk : k = h₂.tm.k₀ <;> [subst hk; skip] <;> simp [*]
    · fin_cases j <;> rfl
  rw [hcfg₂_in] at hp4
  have hout₂ := h₂.outputsFun a
  have hp5 : ∃ s ≤ h₂.time.eval L.length,
      (flip bind (TM2.step prog))^[s]
        (some (liftCfg injK₂ injΛ₂ (some (.inr 4))
          (fun v ↦ (h₁.tm.initialState, v, none)) mkStk₂ init₂)) =
        some (liftCfg injK₂ injΛ₂ (some (.inr 4))
          (fun v ↦ (h₁.tm.initialState, v, none)) mkStk₂ halt₂) :=
    ⟨hout₂.steps, hout₂.steps_le_m, iterate_liftStmt injK₂ injΛ₂ (some (.inr 4))
      (fun s ↦ s.2.1) (fun s v ↦ (s.1, v, s.2.2)) (fun v ↦ (h₁.tm.initialState, v, none))
      (fun _ ↦ rfl) (fun _ _ ↦ rfl) mkStk₂ (fun _ _ ↦ rfl)
      (fun S k u ↦ by
        funext j; rcases j with ((_ | k') | j)
        · rfl
        · by_cases hk : k' = k
          · subst hk; simp [mkStk₂, injK₂]
          · rw [Function.update_of_ne (a := Sum.inl (Sum.inr k')) (a' := injK₂ k)
              (fun h ↦ hk (Sum.inr.inj (Sum.inl.inj h)))]; simp [mkStk₂, hk]
        · fin_cases j <;> rfl)
      (h₂.tm.m : h₂.tm.Λ → TM2.Stmt (fun k ↦ Γ' (injK₂ k)) h₂.tm.Λ h₂.tm.σ) prog (fun _ ↦ rfl)
      hout₂.steps
      (by exact hout₂.evals_in_steps)⟩
  have hcfg₂_out : liftCfg injK₂ injΛ₂ (some (.inr 4))
      (fun v ↦ (h₁.tm.initialState, v, none)) mkStk₂ halt₂ =
      ⟨some (.inr 4), v₀,
        Function.update (Function.update baseOut₁ (injK₂ h₂.tm.k₁) out₂) (.inr 4) []⟩ := by
    refine cfg_ext rfl rfl fun j ↦ ?_
    rcases j with ((_ | k) | j)
    · rfl
    · change (liftCfg injK₂ injΛ₂ (some (.inr 4))
          (fun v ↦ (h₁.tm.initialState, v, none)) mkStk₂ halt₂).stk (Sum.inl (Sum.inr k)) =
        Function.update (Function.update baseOut₁ (injK₂ h₂.tm.k₁) out₂) (.inr 4) []
          (Sum.inl (Sum.inr k))
      dsimp only [liftCfg, mkStk₂, halt₂, haltList, baseOut₁, emptyStk]
      rw [Function.update_of_ne (a := (Sum.inl (Sum.inr k) : K')) (a' := (Sum.inr 4 : K'))
        (fun h ↦ nomatch h)]
      by_cases hk : k = h₂.tm.k₁
      · subst hk; simp [injK₂]
      · rw [Function.update_of_ne (a := (Sum.inl (Sum.inr k) : K')) (a' := injK₂ h₂.tm.k₁)
          (fun h ↦ hk (Sum.inr.inj (Sum.inl.inj h))),
          Function.update_of_ne (a := (Sum.inl (Sum.inr k) : K')) (a' := (Sum.inr 3 : K'))
          (fun h ↦ nomatch h)]
        simp [hk]
    · fin_cases j <;> rfl
  rw [hcfg₂_out] at hp5
  have hp6 := exists_iterate_transferStmt prog (injK₂ h₂.tm.k₁) (.inr 4) (fun h ↦ nomatch h)
    h₂.outputAlphabet
    (fun s ↦ match s.2.2 with | some (.inr (.inr (.inr (.inr (.inl c))))) => some c | _ => none)
    (fun o ↦ mkScr (o.map fun c ↦ .inr (.inr (.inr (.inr (.inl c)))))) v₀ (fun _ ↦ rfl) rfl
    (.inr 4) (some (.inr 5)) (sampleOpt γΓ) sampleOpt_isSome rfl
    baseOut₁ (out₂ : List (Γ' (injK₂ h₂.tm.k₁))) ([] : List (Γ' (.inr 4)))
  have hy₂_eq : out₂.reverse.map h₂.outputAlphabet ++ [] = y₂.reverse := by
    simp [out₂, ← List.map_reverse]
  rw [hy₂_eq] at hp6
  have hstk_67 :
      Function.update (Function.update baseOut₁ (injK₂ h₂.tm.k₁) []) (.inr 4) y₂.reverse =
      Function.update (Function.update baseOut₁ (.inr 4) (y₂.reverse : List (Γ' (.inr 4))))
        (.inr 5) [] := by
    funext j; rcases j with ((_ | k) | j)
    · rfl
    · by_cases hk : k = h₂.tm.k₁ <;> [subst hk; skip] <;> simp [baseOut₁, emptyStk, injK₂, *]
    · fin_cases j <;> rfl
  rw [hstk_67] at hp6
  have hp7 := exists_iterate_transferStmt prog (.inr 4) (.inr 5) (fun h ↦ by cases h) Sum.inr
    (fun s ↦ match s.2.2 with | some (.inr (.inr (.inr (.inr (.inr u))))) => some u | _ => none)
    (fun o ↦ mkScr (o.map fun u ↦ .inr (.inr (.inr (.inr (.inr u)))))) v₀ (fun _ ↦ rfl) rfl
    (.inr 5) (some (.inr 6)) (sampleOpt (βΓ ⊕ γΓ)) sampleOpt_isSome rfl
    baseOut₁ (y₂.reverse : List (Γ' (.inr 4))) ([] : List (Γ' (.inr 5)))
  rw [List.reverse_reverse, List.append_nil, List.length_reverse] at hp7
  have hstk_78 : Function.update (Function.update baseOut₁ (.inr 4) []) (.inr 5) (y₂.map Sum.inr) =
      Function.update (Function.update emptyStk (.inr 3) (y₁.reverse : List (Γ' (.inr 3))))
        (.inr 5) (y₂.map Sum.inr) :=
    funext fun j ↦ by rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> rfl)]
  rw [hstk_78] at hp7
  have hp8 := exists_iterate_transferStmt prog (.inr 3) (.inr 5) (fun h ↦ by cases h) Sum.inl
    (fun s ↦ match s.2.2 with | some (.inr (.inr (.inr (.inr (.inr u))))) => some u | _ => none)
    (fun o ↦ mkScr (o.map fun u ↦ .inr (.inr (.inr (.inr (.inr u)))))) v₀ (fun _ ↦ rfl) rfl
    (.inr 6) none (sampleOpt (βΓ ⊕ γΓ)) sampleOpt_isSome rfl
    emptyStk (y₁.reverse : List (Γ' (.inr 3))) (y₂.map Sum.inr : List (Γ' (.inr 5)))
  rw [List.reverse_reverse, List.length_reverse] at hp8
  have hstk_end : Function.update (Function.update emptyStk (.inr 3) []) (.inr 5)
      (y₁.map Sum.inl ++ y₂.map Sum.inr) =
      Function.update emptyStk (.inr 5) (y₁.map Sum.inl ++ y₂.map Sum.inr) :=
    funext fun j ↦ by rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> rfl)]
  rw [hstk_end] at hp8
  have hev_final : ∃ s ≤ pTime.eval L.length,
      (flip bind (TM2.step prog))^[s]
        (some ⟨some (.inr 0), v₀, Function.update emptyStk (.inr 0) L⟩) =
        some ⟨none, v₀, Function.update emptyStk (.inr 5) (y₁.map Sum.inl ++ y₂.map Sum.inr)⟩ := by
    rcases exists_iterate_trans
      (exists_iterate_trans
        (exists_iterate_trans
          (exists_iterate_trans
            (exists_iterate_trans
              (exists_iterate_trans
                (exists_iterate_trans (exists_iterate_trans hp0 hp1) hp2) hp3) hp4) hp5) hp6) hp7)
      hp8 with ⟨s, hs, hev⟩
    have hy₁_le : y₁.length ≤ B₁.eval L.length := h₁.length_output_le a
    have hy₂_le : y₂.length ≤ B₂.eval L.length := h₂.length_output_le a
    have hout₁_len : out₁.length = y₁.length := by simp [out₁]
    have hout₂_len : out₂.length = y₂.length := by simp [out₂]
    refine ⟨s, hs.trans ?_, hev⟩
    simp only [pTime, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_X,
      Polynomial.eval_C]; omega
  refine @outputsInTimeOfExists K' _ _ (.inr 0) (.inr 5) Γ' instΓ0 Λ' _ (.inr 0) σ' _ v₀ prog
    (L : List (Γ' (.inr 0))) (y₁.map Sum.inl ++ y₂.map Sum.inr : List (Γ' (.inr 5)))
    (pTime.eval L.length)
    ⟨some (.inr 0), v₀, Function.update emptyStk (.inr 0) L⟩
    ⟨none, v₀, Function.update emptyStk (.inr 5) (y₁.map Sum.inl ++ y₂.map Sum.inr)⟩
    ⟨rfl, rfl, rfl, fun j hj ↦ ?_⟩ ⟨rfl, rfl, rfl, fun j hj ↦ ?_⟩ hev_final
  · rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> first | exact (hj rfl).elim | rfl)]
  · rcases j with ((_ | _) | j) <;> [rfl; rfl; (fin_cases j <;> first | exact (hj rfl).elim | rfl)]

end Turing

namespace Computability

open Turing

/-- Closure of `ComputableInPolyTime` under sequential function composition. -/
theorem ComputableInPolyTime.comp {α β γ αΓ βΓ γΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List γΓ} {f : α → β} {g : β → γ}
    (hf : ComputableInPolyTime ea eb f) (hg : ComputableInPolyTime eb ec g) :
    ComputableInPolyTime ea ec (g ∘ f) :=
  let ⟨Mf⟩ := hf; let ⟨Mg⟩ := hg; ⟨Mf.comp Mg⟩

/-- Closure of `ComputableInPolyTime` under Cartesian pairing into `encodeProdList`. -/
theorem ComputableInPolyTime.prodMk {α β γ αΓ βΓ γΓ : Type} [Finite βΓ] [Finite γΓ]
    {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List γΓ} {f₁ : α → β} {f₂ : α → γ}
    (hf₁ : ComputableInPolyTime ea eb f₁) (hf₂ : ComputableInPolyTime ea ec f₂) :
    ComputableInPolyTime ea (encodeProdList eb ec) (fun a ↦ (f₁ a, f₂ a)) := by
  let _ := Fintype.ofFinite βΓ
  let _ := Fintype.ofFinite γΓ
  let ⟨M₁⟩ := hf₁; let ⟨M₂⟩ := hf₂; exact ⟨M₁.prodMk M₂⟩

end Computability

end

section

namespace Computability

open Turing

/-- Deterministic time-$T$ decision class ($\mathrm{DTIME}_{e_\alpha}(T)$): a set `L : Set α` is
decided in time `T` if it admits a Boolean indicator computable in time `T`. -/
def InDTIME {α αΓ : Type} (ea : α → List αΓ) (T : ℕ → ℕ) (L : Set α) : Prop :=
  ∃ d : α → Bool, (∀ x, x ∈ L ↔ d x = true) ∧ ComputableInTime ea encodeBool T d

/-- Definitional unfolding of `Computability.InDTIME`. -/
lemma inDTIME_def {α αΓ : Type} (ea : α → List αΓ) (T : ℕ → ℕ) (L : Set α) :
    InDTIME ea T L =
      (∃ d : α → Bool, (∀ x, x ∈ L ↔ d x = true) ∧ ComputableInTime ea encodeBool T d) := by rfl

/-- Equivalence characterization of `Computability.InDTIME`. -/
@[simp]
lemma inDTIME_iff {α αΓ : Type} {ea : α → List αΓ} {T : ℕ → ℕ} {L : Set α} :
    InDTIME ea T L ↔
      ∃ d : α → Bool, (∀ x, x ∈ L ↔ d x = true) ∧ ComputableInTime ea encodeBool T d := Iff.rfl

/-- Monotone weakening of time bounds for `InDTIME`. -/
theorem InDTIME.mono {α αΓ : Type} {ea : α → List αΓ} {T₁ T₂ : ℕ → ℕ} {L : Set α}
    (h : InDTIME ea T₁ L) (hT : ∀ n, T₁ n ≤ T₂ n) : InDTIME ea T₂ L :=
  let ⟨d, hdL, hdT⟩ := h; ⟨d, hdL, hdT.mono hT⟩

/-- Deterministic polynomial-time decision class ($\mathrm{P}_{e_\alpha}$): `L : Set α` belongs to
$\mathrm{P}$ relative to `ea` if it admits a polynomial-time computable Boolean indicator. -/
def InP {α αΓ : Type} (ea : α → List αΓ) (L : Set α) : Prop :=
  ∃ d : α → Bool, (∀ x, x ∈ L ↔ d x = true) ∧ ComputableInPolyTime ea encodeBool d

/-- Definitional unfolding of `Computability.InP`. -/
lemma inP_def {α αΓ : Type} (ea : α → List αΓ) (L : Set α) :
    InP ea L =
      (∃ d : α → Bool, (∀ x, x ∈ L ↔ d x = true) ∧ ComputableInPolyTime ea encodeBool d) := by rfl

/-- Equivalence characterization of `Computability.InP`. -/
@[simp]
lemma inP_iff {α αΓ : Type} {ea : α → List αΓ} {L : Set α} :
    InP ea L ↔
      ∃ d : α → Bool, (∀ x, x ∈ L ↔ d x = true) ∧ ComputableInPolyTime ea encodeBool d := Iff.rfl

/-- `InP ea L` holds if and only if `L` belongs to `InDTIME ea (fun n ↦ p.eval n)` for some
polynomial `p : Polynomial ℕ`. -/
theorem inP_iff_exists_poly_inDTIME {α αΓ : Type} {ea : α → List αΓ} {L : Set α} :
    InP ea L ↔ ∃ p : Polynomial ℕ, InDTIME ea (fun n ↦ p.eval n) L :=
  ⟨fun ⟨d, hdL, hdP⟩ ↦ let ⟨p, hp⟩ := computableInPolyTime_iff_exists_poly.mp hdP; ⟨p, d, hdL, hp⟩,
   fun ⟨p, d, hdL, hdT⟩ ↦ ⟨d, hdL, computableInPolyTime_iff_exists_poly.mpr ⟨p, hdT⟩⟩⟩

/-- Nondeterministic polynomial-time decision class ($\mathrm{NP}_{e_\alpha}$): `L : Set α`
belongs to $\mathrm{NP}$ relative to `ea` if there exist a certificate-length polynomial
`q : Polynomial ℕ` and a polynomial-time verifier `V : α × List Bool → Bool` such that `x ∈ L`
holds if and only if `V (x, w) = true` for some binary witness `w` with
`w.length ≤ q.eval (ea x).length`. -/
def InNP {α αΓ : Type} (ea : α → List αΓ) (L : Set α) : Prop :=
  ∃ (q : Polynomial ℕ) (V : α × List Bool → Bool),
    ComputableInPolyTime (encodeProdList ea id) encodeBool V ∧
      ∀ x, x ∈ L ↔ ∃ w : List Bool, w.length ≤ q.eval (ea x).length ∧ V (x, w) = true

/-- Definitional unfolding of `Computability.InNP`. -/
lemma inNP_def {α αΓ : Type} (ea : α → List αΓ) (L : Set α) :
    InNP ea L =
      (∃ (q : Polynomial ℕ) (V : α × List Bool → Bool),
        ComputableInPolyTime (encodeProdList ea id) encodeBool V ∧
          ∀ x, x ∈ L ↔ ∃ w : List Bool, w.length ≤ q.eval (ea x).length ∧ V (x, w) = true) := by
  rfl

/-- Equivalence characterization of `Computability.InNP`. -/
@[simp]
lemma inNP_iff {α αΓ : Type} {ea : α → List αΓ} {L : Set α} :
    InNP ea L ↔
      ∃ (q : Polynomial ℕ) (V : α × List Bool → Bool),
        ComputableInPolyTime (encodeProdList ea id) encodeBool V ∧
          ∀ x, x ∈ L ↔ ∃ w : List Bool, w.length ≤ q.eval (ea x).length ∧ V (x, w) = true :=
  Iff.rfl

/-- Polynomial-time many-one (Karp) reducibility ($L_1 \le^p_m L_2$). -/
def PolyTimeManyOneReducible {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (L₁ : Set α) (L₂ : Set β) : Prop :=
  ∃ f : α → β, ComputableInPolyTime ea eb f ∧ ∀ x, x ∈ L₁ ↔ f x ∈ L₂

/-- Definitional unfolding of `Computability.PolyTimeManyOneReducible`. -/
lemma polyTimeManyOneReducible_def {α β αΓ βΓ : Type} (ea : α → List αΓ) (eb : β → List βΓ)
    (L₁ : Set α) (L₂ : Set β) :
    PolyTimeManyOneReducible ea eb L₁ L₂ =
      (∃ f : α → β, ComputableInPolyTime ea eb f ∧ ∀ x, x ∈ L₁ ↔ f x ∈ L₂) := by rfl

/-- Equivalence characterization of `Computability.PolyTimeManyOneReducible`. -/
@[simp]
lemma polyTimeManyOneReducible_iff {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {L₁ : Set α} {L₂ : Set β} :
    PolyTimeManyOneReducible ea eb L₁ L₂ ↔
      ∃ f : α → β, ComputableInPolyTime ea eb f ∧ ∀ x, x ∈ L₁ ↔ f x ∈ L₂ := Iff.rfl

/-- $\mathrm{NP}$-hardness on an encoding `ea : α → List αΓ`: every `L' : Set α` in `InNP ea`
polynomial-time many-one reduces to `L`. -/
def IsNPHard {α αΓ : Type} (ea : α → List αΓ) (L : Set α) : Prop :=
  ∀ L' : Set α, InNP ea L' → PolyTimeManyOneReducible ea ea L' L

/-- Definitional unfolding of `Computability.IsNPHard`. -/
lemma isNPHard_def {α αΓ : Type} (ea : α → List αΓ) (L : Set α) :
    IsNPHard ea L = (∀ L' : Set α, InNP ea L' → PolyTimeManyOneReducible ea ea L' L) := by rfl

/-- Equivalence characterization of `Computability.IsNPHard`. -/
@[simp]
lemma isNPHard_iff {α αΓ : Type} {ea : α → List αΓ} {L : Set α} :
    IsNPHard ea L ↔ ∀ L' : Set α, InNP ea L' → PolyTimeManyOneReducible ea ea L' L := Iff.rfl

/-- $\mathrm{NP}$-completeness on an encoding `ea : α → List αΓ`: membership in `InNP ea`
together with `IsNPHard ea`. -/
def IsNPComplete {α αΓ : Type} (ea : α → List αΓ) (L : Set α) : Prop :=
  InNP ea L ∧ IsNPHard ea L

/-- Definitional unfolding of `Computability.IsNPComplete`. -/
lemma isNPComplete_def {α αΓ : Type} (ea : α → List αΓ) (L : Set α) :
    IsNPComplete ea L = (InNP ea L ∧ IsNPHard ea L) := by rfl

/-- Equivalence characterization of `Computability.IsNPComplete`. -/
@[simp]
lemma isNPComplete_iff {α αΓ : Type} {ea : α → List αΓ} {L : Set α} :
    IsNPComplete ea L ↔ InNP ea L ∧ IsNPHard ea L := Iff.rfl

end Computability

namespace Turing

open Computability StateTransition

/-- Every unary Boolean operation `op : Bool → Bool` is computable in $1$ step on `FinTM2` under
`encodeBool`. -/
noncomputable def unaryBoolComputableInPolyTime (op : Bool → Bool) :
    TM2ComputableInPolyTime encodeBool encodeBool op where
  tm :=
    { K := Bool, k₀ := false, k₁ := true, Γ := fun _ ↦ Bool, Λ := Unit, main := (),
      σ := Option Bool, initialState := none,
      m := fun () ↦ .pop false (fun _ o ↦ o)
        (.push true (fun s ↦ op (s.getD false)) (.load (fun _ ↦ none) .halt)) }
  inputAlphabet := Equiv.refl Bool
  outputAlphabet := Equiv.refl Bool
  time := 1
  outputsFun b :=
    { steps := 1
      evals_in_steps := congrArg some (cfg_ext rfl rfl fun k ↦ by cases k <;> cases b <;> rfl)
      steps_le_m := by simp }

/-- Boolean negation `Bool.not` is computable in polynomial ($O(1)$) time on `FinTM2`. -/
noncomputable def notComputableInPolyTime :
    TM2ComputableInPolyTime encodeBool encodeBool Bool.not :=
  unaryBoolComputableInPolyTime Bool.not

private abbrev binBoolΓ : Bool → Type | false => Bool ⊕ Bool | true => Bool

/-- Every binary Boolean operation `op : Bool → Bool → Bool` is computable in $1$ step on `FinTM2`
under `encodeProdList encodeBool encodeBool`. -/
noncomputable def binaryBoolComputableInPolyTime (op : Bool → Bool → Bool) :
    TM2ComputableInPolyTime (encodeProdList encodeBool encodeBool) encodeBool
      (fun p ↦ op p.1 p.2) where
  tm :=
    { K := Bool, k₀ := false, k₁ := true, Γ := binBoolΓ, Λ := Unit, main := (),
      σ := Option (Bool ⊕ Bool) × Option (Bool ⊕ Bool), initialState := (none, none),
      m := fun () ↦ .pop false (fun _ o₁ ↦ (o₁, none))
        (.pop false (fun s o₂ ↦ (s.1, o₂))
          (.push true (fun s ↦
              op (match s.1 with | some (.inl b) => b | _ => false)
                 (match s.2 with | some (.inr b) => b | _ => false))
            (.load (fun _ ↦ (none, none)) .halt))) }
  inputAlphabet := Equiv.refl (Bool ⊕ Bool)
  outputAlphabet := Equiv.refl Bool
  time := 1
  outputsFun := fun ⟨b₁, b₂⟩ ↦
    { steps := 1
      evals_in_steps := congrArg some
        (cfg_ext rfl rfl fun k ↦ by
          simp only [encodeProdList_apply, encodeBool]
          cases k <;> cases b₁ <;> cases b₂ <;> rfl)
      steps_le_m := by simp }

/-- Boolean conjunction `Bool.and` is computable in polynomial ($O(1)$) time on `FinTM2`. -/
noncomputable def andComputableInPolyTime :
    TM2ComputableInPolyTime (encodeProdList encodeBool encodeBool) encodeBool
      (fun p ↦ p.1 && p.2) :=
  binaryBoolComputableInPolyTime Bool.and

/-- Boolean disjunction `Bool.or` is computable in polynomial ($O(1)$) time on `FinTM2`. -/
noncomputable def orComputableInPolyTime :
    TM2ComputableInPolyTime (encodeProdList encodeBool encodeBool) encodeBool
      (fun p ↦ p.1 || p.2) :=
  binaryBoolComputableInPolyTime Bool.or

private def unaryUnit (n : ℕ) : List Unit := List.replicate n ()

private noncomputable def lengthUnaryComputableInPolyTime {α αΓ : Type} [Fintype αΓ]
    (ea : α → List αΓ) :
    TM2ComputableInPolyTime ea unaryUnit (fun a ↦ (ea a).length) := by
  let M := filterMapListComputableInPolyTime αΓ Unit (fun _ ↦ some ())
  refine
    { tm := M.tm, inputAlphabet := M.inputAlphabet, outputAlphabet := M.outputAlphabet,
      time := M.time, outputsFun := fun a ↦ ?_ }
  have hflt : (ea a).filterMap (fun _ ↦ some ()) = unaryUnit (ea a).length := by
    dsimp only [unaryUnit]
    induction ea a with | nil => rfl | cons _ _ ih => simp [List.replicate_succ, ih]
  simpa only [id_eq, hflt] using M.outputsFun (ea a)

private noncomputable def addUnaryComputableInPolyTime :
    TM2ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) unaryUnit
      (fun p ↦ p.1 + p.2) :=
  let M := lengthUnaryComputableInPolyTime (encodeProdList unaryUnit unaryUnit)
  { tm := M.tm, inputAlphabet := M.inputAlphabet, outputAlphabet := M.outputAlphabet,
    time := M.time, outputsFun := fun ⟨m, n⟩ ↦ by simpa [unaryUnit] using M.outputsFun (m, n) }

private abbrev mulΓ : Fin 5 → Type | 0 => Unit ⊕ Unit | 1 | 2 | 3 | 4 => Unit

private def mulProg : Fin 5 → TM2.Stmt mulΓ (Fin 5) (Option (Unit ⊕ Unit))
  | 0 =>
    .pop 0 (fun _ o ↦ o) (.branch Option.isSome
      (.branch (fun v ↦ match v with | some (.inl _) => true | _ => false)
        (.push 1 (fun _ ↦ ()) (.load (fun _ ↦ none) (.goto fun _ ↦ 0)))
        (.push 2 (fun _ ↦ ()) (.load (fun _ ↦ none) (.goto fun _ ↦ 0))))
      (.load (fun _ ↦ none) (.goto fun _ ↦ 1)))
  | 1 =>
    .pop 1 (fun _ o ↦ o.map Sum.inl) (.branch Option.isSome
      (.load (fun _ ↦ none) (.goto fun _ ↦ 2)) (.load (fun _ ↦ none) (.goto fun _ ↦ 4)))
  | 2 =>
    .pop 2 (fun _ o ↦ o.map Sum.inl) (.branch Option.isSome
      (.push 3 (fun _ ↦ ()) (.push 4 (fun _ ↦ ()) (.load (fun _ ↦ none) (.goto fun _ ↦ 2))))
      (.load (fun _ ↦ none) (.goto fun _ ↦ 3)))
  | 3 =>
    .pop 3 (fun _ o ↦ o.map Sum.inl) (.branch Option.isSome
      (.push 2 (fun _ ↦ ()) (.load (fun _ ↦ none) (.goto fun _ ↦ 3)))
      (.load (fun _ ↦ none) (.goto fun _ ↦ 1)))
  | 4 =>
    .pop 2 (fun _ o ↦ o.map Sum.inl) (.branch Option.isSome
      (.load (fun _ ↦ none) (.goto fun _ ↦ 4)) (.load (fun _ ↦ none) .halt))

private def mulCfg (l : Option (Fin 5)) (u₀ : List (Unit ⊕ Unit)) (n₁ n₂ n₃ n₄ : ℕ) :
    TM2.Cfg mulΓ (Fin 5) (Option (Unit ⊕ Unit)) :=
  ⟨l, none, fun
    | 0 => u₀ | 1 => List.replicate n₁ () | 2 => List.replicate n₂ ()
    | 3 => List.replicate n₃ () | 4 => List.replicate n₄ ()⟩

private noncomputable def mulUnaryComputableInPolyTime :
    TM2ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) unaryUnit
      (fun p ↦ p.1 * p.2) where
  tm :=
    { K := Fin 5, k₀ := 0, k₁ := 4, Γ := mulΓ, Λ := Fin 5, main := 0,
      σ := Option (Unit ⊕ Unit), initialState := none,
      Γk₀Fin := inferInstanceAs (Fintype (Unit ⊕ Unit)), m := mulProg }
  inputAlphabet := Equiv.refl (Unit ⊕ Unit)
  outputAlphabet := Equiv.refl Unit
  time := (Polynomial.X + Polynomial.C 2) * (Polynomial.C 2 * Polynomial.X + Polynomial.C 4)
  outputsFun := fun ⟨m, n⟩ ↦ by
    let L := encodeProdList unaryUnit unaryUnit (m, n)
    let instΓ0 : Fintype (mulΓ 0) := inferInstanceAs (Fintype (Unit ⊕ Unit))
    have hmap_in : List.map (Equiv.refl (Unit ⊕ Unit)).invFun
        (encodeProdList unaryUnit unaryUnit (m, n)) = L := List.map_id L
    have hmap_out : List.map (Equiv.refl Unit).invFun (unaryUnit (m * n)) =
        unaryUnit (m * n) := List.map_id _
    dsimp only; rw [hmap_in, hmap_out]
    have hsplit : ∀ (u : List (Unit ⊕ Unit)) (a b : ℕ), ∃ s ≤ u.length + 1,
        (flip bind (TM2.step mulProg))^[s] (some (mulCfg (some 0) u a b 0 0)) =
          some (mulCfg (some 1) []
            (a + (u.filter Sum.isLeft).length) (b + (u.filter Sum.isRight).length) 0 0) := by
      intro u; induction u with
      | nil =>
        intro a b; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | cons x xs ih =>
        intro a b; rw [List.length_cons, Nat.add_right_comm]
        rcases x with ⟨⟩ | ⟨⟩
        · simp only [List.filter_cons, Sum.isLeft_inl, ↓reduceIte, List.length_cons,
            Sum.isRight_inl, Bool.false_eq_true]
          rw [show a + ((xs.filter Sum.isLeft).length + 1) =
            (a + 1) + (xs.filter Sum.isLeft).length by omega]
          refine exists_iterate_step ?_ (ih (a + 1) b)
          exact congrArg some (cfg_ext rfl rfl fun i ↦ by
            fin_cases i <;> simp [mulProg, TM2.stepAux, mulCfg, List.replicate_succ])
        · simp only [List.filter_cons, Sum.isLeft_inr, Bool.false_eq_true, ↓reduceIte,
            Sum.isRight_inr, List.length_cons]
          rw [show b + ((xs.filter Sum.isRight).length + 1) =
            (b + 1) + (xs.filter Sum.isRight).length by omega]
          refine exists_iterate_step ?_ (ih a (b + 1))
          exact congrArg some (cfg_ext rfl rfl fun i ↦ by
            fin_cases i <;> simp [mulProg, TM2.stepAux, mulCfg, List.replicate_succ])
    have hinner : ∀ (b c out a : ℕ), ∃ s ≤ b + 1,
        (flip bind (TM2.step mulProg))^[s] (some (mulCfg (some 2) [] a b c out)) =
          some (mulCfg (some 3) [] a 0 (c + b) (out + b)) := fun b ↦ by
      induction b with
      | zero =>
        intro c out a; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ b ih =>
        intro c out a; rw [Nat.add_right_comm]
        have heq := ih (c + 1) (out + 1) a
        rw [show c + 1 + b = c + (b + 1) by omega, show out + 1 + b = out + (b + 1) by omega] at heq
        refine exists_iterate_step ?_ heq
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by
          fin_cases i <;> simp [mulProg, TM2.stepAux, mulCfg, List.replicate_succ])
    have hrestore : ∀ (c b out a : ℕ), ∃ s ≤ c + 1,
        (flip bind (TM2.step mulProg))^[s] (some (mulCfg (some 3) [] a b c out)) =
          some (mulCfg (some 1) [] a (b + c) 0 out) := fun c ↦ by
      induction c with
      | zero =>
        intro b out a; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ c ih =>
        intro b out a; rw [Nat.add_right_comm]
        have heq := ih (b + 1) out a
        rw [show b + 1 + c = b + (c + 1) by omega] at heq
        refine exists_iterate_step ?_ heq
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by
          fin_cases i <;> simp [mulProg, TM2.stepAux, mulCfg, List.replicate_succ])
    have houter : ∀ (a b out : ℕ), ∃ s ≤ a * (2 * b + 3) + 1,
        (flip bind (TM2.step mulProg))^[s] (some (mulCfg (some 1) [] a b 0 out)) =
          some (mulCfg (some 4) [] 0 b 0 (out + a * b)) := fun a ↦ by
      induction a with
      | zero =>
        intro b out; simp only [Nat.zero_mul, Nat.add_zero]
        refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ a ih =>
        intro b out
        have hstep0 : TM2.step mulProg (mulCfg (some 1) [] (a + 1) b 0 out) =
            some (mulCfg (some 2) [] a b 0 out) :=
          congrArg some (cfg_ext rfl rfl fun i ↦ by
            fin_cases i <;> simp [mulProg, TM2.stepAux, mulCfg, List.replicate_succ])
        have h1 := hinner b 0 out a; rw [Nat.zero_add] at h1
        have h2 := hrestore b 0 (out + b) a; rw [Nat.zero_add] at h2
        have h3 := ih b (out + b)
        rw [show out + b + a * b = out + (a + 1) * b by rw [Nat.succ_mul]; omega] at h3
        rcases exists_iterate_step hstep0 (exists_iterate_trans (exists_iterate_trans h1 h2) h3)
          with ⟨s, hs, hev⟩
        exact ⟨s, hs.trans (by
          have : (a + 1) * (2 * b + 3) = a * (2 * b + 3) + (2 * b + 3) :=
            Nat.add_one_mul a (2 * b + 3)
          omega), hev⟩
    have hclear : ∀ (b out : ℕ), ∃ s ≤ b + 1,
        (flip bind (TM2.step mulProg))^[s] (some (mulCfg (some 4) [] 0 b 0 out)) =
          some (mulCfg none [] 0 0 0 out) := fun b ↦ by
      induction b with
      | zero =>
        intro out; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ b ih =>
        intro out; rw [Nat.add_right_comm]
        refine exists_iterate_step ?_ (ih out)
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by
          fin_cases i <;> simp [mulProg, TM2.stepAux, mulCfg, List.replicate_succ])
    have hs0 := hsplit L 0 0
    have hfl : (L.filter Sum.isLeft).length = m := by
      simp [L, unaryUnit, List.filter_append, List.filter_replicate]
    have hfr : (L.filter Sum.isRight).length = n := by
      simp [L, unaryUnit, List.filter_append, List.filter_replicate]
    rw [Nat.zero_add, Nat.zero_add, hfl, hfr] at hs0
    have ho0 := houter m n 0; rw [Nat.zero_add] at ho0
    have hev_final : ∃ s ≤ (L.length + 2) * (2 * L.length + 4),
        (flip bind (TM2.step mulProg))^[s] (some (mulCfg (some 0) L 0 0 0 0)) =
          some (mulCfg none [] 0 0 0 (m * n)) := by
      rcases exists_iterate_trans (exists_iterate_trans hs0 ho0) (hclear n (m * n))
        with ⟨s, hs, hev⟩
      have hlen : L.length = m + n := by simp [L, unaryUnit]
      refine ⟨s, hs.trans ?_, hev⟩
      rw [hlen]
      have hmono : m * (2 * n + 3) ≤ (m + n) * (2 * (m + n) + 3) :=
        Nat.mul_le_mul (Nat.le_add_right m n) (by omega)
      have hexp1 : (m + n + 2) * (2 * (m + n) + 4) =
          (m + n + 2) * (2 * (m + n)) + (m + n + 2) * 4 := Nat.mul_add _ _ _
      have hexp2 : (m + n + 2) * (2 * (m + n)) =
          (m + n) * (2 * (m + n)) + 2 * (2 * (m + n)) := Nat.add_mul _ _ _
      have hexp3 : (m + n) * (2 * (m + n) + 3) =
          (m + n) * (2 * (m + n)) + (m + n) * 3 := Nat.mul_add _ _ _
      omega
    refine TM2OutputsInTime.mono
      (@outputsInTimeOfExists (Fin 5) _ _ 0 4 mulΓ instΓ0 (Fin 5) _ 0
        (Option (Unit ⊕ Unit)) _ none mulProg (L : List (mulΓ 0))
        (List.replicate (m * n) () : List (mulΓ 4))
        ((L.length + 2) * (2 * L.length + 4))
        (mulCfg (some 0) L 0 0 0 0) (mulCfg none [] 0 0 0 (m * n))
        ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [exact (hi rfl).elim; rfl; rfl; rfl; rfl]⟩
        ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [rfl; rfl; rfl; rfl; exact (hi rfl).elim]⟩
        hev_final) ?_
    simp [L]

private noncomputable def evalMonomialUnary {α αΓ : Type} [Fintype αΓ]
    (ea : α → List αΓ) (c : ℕ) : ∀ n : ℕ,
      TM2ComputableInPolyTime ea unaryUnit (fun a ↦ c * (ea a).length ^ n)
  | 0 =>
    let h := constComputableInPolyTime ea unaryUnit c
    { tm := h.tm, inputAlphabet := h.inputAlphabet, outputAlphabet := h.outputAlphabet,
      time := h.time, outputsFun := fun a ↦ by simpa using h.outputsFun a }
  | n + 1 =>
    let h := evalMonomialUnary ea c n
    let hmul := (h.prodMk (lengthUnaryComputableInPolyTime ea)).comp mulUnaryComputableInPolyTime
    { tm := hmul.tm, inputAlphabet := hmul.inputAlphabet, outputAlphabet := hmul.outputAlphabet,
      time := hmul.time,
      outputsFun := fun a ↦ by
        simpa [Function.comp_apply, pow_succ, ← mul_assoc] using hmul.outputsFun a }

private noncomputable def evalPartialPolyUnary {α αΓ : Type} [Fintype αΓ]
    (ea : α → List αΓ) (q : Polynomial ℕ) : ∀ d : ℕ,
      TM2ComputableInPolyTime ea unaryUnit
        (fun a ↦ ∑ i ∈ Finset.range d, q.coeff i * (ea a).length ^ i)
  | 0 =>
    let h := constComputableInPolyTime ea unaryUnit 0
    { tm := h.tm, inputAlphabet := h.inputAlphabet, outputAlphabet := h.outputAlphabet,
      time := h.time, outputsFun := fun a ↦ by simpa using h.outputsFun a }
  | d + 1 =>
    let h₁ := evalPartialPolyUnary ea q d
    let h₂ := evalMonomialUnary ea (q.coeff d) d
    let hsum := (h₁.prodMk h₂).comp addUnaryComputableInPolyTime
    { tm := hsum.tm, inputAlphabet := hsum.inputAlphabet, outputAlphabet := hsum.outputAlphabet,
      time := hsum.time,
      outputsFun := fun a ↦ by
        simpa [Function.comp_apply, Finset.sum_range_succ] using hsum.outputsFun a }

private noncomputable def evalPolyUnary {α αΓ : Type} [Fintype αΓ]
    (ea : α → List αΓ) (q : Polynomial ℕ) :
    TM2ComputableInPolyTime ea unaryUnit (fun a ↦ q.eval (ea a).length) :=
  let h := evalPartialPolyUnary ea q (q.natDegree + 1)
  { tm := h.tm, inputAlphabet := h.inputAlphabet, outputAlphabet := h.outputAlphabet,
    time := h.time,
    outputsFun := fun a ↦ by
      simpa [Polynomial.eval_eq_sum_range] using h.outputsFun a }

private abbrev cmpΓ : Fin 4 → Type | 0 => Bool ⊕ Unit | 1 | 2 => Unit | 3 => Bool

private def cmpProg : Fin 4 → TM2.Stmt cmpΓ (Fin 4) (Option (Bool ⊕ Unit))
  | 0 =>
    .pop 0 (fun _ o ↦ o) (.branch Option.isSome
      (.branch (fun v ↦ match v with | some (.inl _) => true | _ => false)
        (.push 1 (fun _ ↦ ()) (.load (fun _ ↦ none) (.goto fun _ ↦ 0)))
        (.push 2 (fun _ ↦ ()) (.load (fun _ ↦ none) (.goto fun _ ↦ 0))))
      (.load (fun _ ↦ none) (.goto fun _ ↦ 1)))
  | 1 =>
    .pop 1 (fun _ o ↦ o.map Sum.inr) (.branch Option.isSome
      (.pop 2 (fun _ o ↦ o.map Sum.inr) (.branch Option.isSome
        (.load (fun _ ↦ none) (.goto fun _ ↦ 1)) (.load (fun _ ↦ none) (.goto fun _ ↦ 3))))
      (.load (fun _ ↦ none) (.goto fun _ ↦ 2)))
  | 2 =>
    .pop 2 (fun _ o ↦ o.map Sum.inr) (.branch Option.isSome
      (.load (fun _ ↦ none) (.goto fun _ ↦ 2))
      (.push 3 (fun _ ↦ true) (.load (fun _ ↦ none) .halt)))
  | 3 =>
    .pop 1 (fun _ o ↦ o.map Sum.inr) (.branch Option.isSome
      (.load (fun _ ↦ none) (.goto fun _ ↦ 3))
      (.push 3 (fun _ ↦ false) (.load (fun _ ↦ none) .halt)))

private def cmpCfg (l : Option (Fin 4)) (u₀ : List (Bool ⊕ Unit)) (n₁ n₂ : ℕ) (out : List Bool) :
    TM2.Cfg cmpΓ (Fin 4) (Option (Bool ⊕ Unit)) :=
  ⟨l, none, fun | 0 => u₀ | 1 => List.replicate n₁ () | 2 => List.replicate n₂ () | 3 => out⟩

private noncomputable def unaryLeCompareComputableInPolyTime :
    TM2ComputableInPolyTime (encodeProdList (id : List Bool → List Bool) unaryUnit) encodeBool
      (fun p ↦ decide (p.1.length ≤ p.2)) where
  tm :=
    { K := Fin 4, k₀ := 0, k₁ := 3, Γ := cmpΓ, Λ := Fin 4, main := 0,
      σ := Option (Bool ⊕ Unit), initialState := none,
      Γk₀Fin := inferInstanceAs (Fintype (Bool ⊕ Unit)), m := cmpProg }
  inputAlphabet := Equiv.refl (Bool ⊕ Unit)
  outputAlphabet := Equiv.refl Bool
  time := Polynomial.C 2 * Polynomial.X + Polynomial.C 3
  outputsFun := fun ⟨w, B⟩ ↦ by
    let L := encodeProdList (id : List Bool → List Bool) unaryUnit (w, B)
    let instΓ0 : Fintype (cmpΓ 0) := inferInstanceAs (Fintype (Bool ⊕ Unit))
    have hmap_in : List.map (Equiv.refl (Bool ⊕ Unit)).invFun
        (encodeProdList (id : List Bool → List Bool) unaryUnit (w, B)) = L := List.map_id L
    have hmap_out : List.map (Equiv.refl Bool).invFun (encodeBool (decide (w.length ≤ B))) =
        [decide (w.length ≤ B)] := List.map_id _
    dsimp only; rw [hmap_in, hmap_out]
    have hsplit : ∀ (u : List (Bool ⊕ Unit)) (a b : ℕ), ∃ s ≤ u.length + 1,
        (flip bind (TM2.step cmpProg))^[s] (some (cmpCfg (some 0) u a b [])) =
          some (cmpCfg (some 1) []
            (a + (u.filter Sum.isLeft).length) (b + (u.filter Sum.isRight).length) []) := by
      intro u; induction u with
      | nil =>
        intro a b; refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | cons x xs ih =>
        intro a b; rw [List.length_cons, Nat.add_right_comm]
        rcases x with bit | ⟨⟩
        · simp only [List.filter_cons, Sum.isLeft_inl, ↓reduceIte, List.length_cons,
            Sum.isRight_inl, Bool.false_eq_true]
          rw [show a + ((xs.filter Sum.isLeft).length + 1) =
            (a + 1) + (xs.filter Sum.isLeft).length by omega]
          refine exists_iterate_step ?_ (ih (a + 1) b)
          exact congrArg some (cfg_ext rfl rfl fun i ↦ by
            fin_cases i <;> simp [cmpProg, TM2.stepAux, cmpCfg, List.replicate_succ])
        · simp only [List.filter_cons, Sum.isLeft_inr, Bool.false_eq_true, ↓reduceIte,
            Sum.isRight_inr, List.length_cons]
          rw [show b + ((xs.filter Sum.isRight).length + 1) =
            (b + 1) + (xs.filter Sum.isRight).length by omega]
          refine exists_iterate_step ?_ (ih a (b + 1))
          exact congrArg some (cfg_ext rfl rfl fun i ↦ by
            fin_cases i <;> simp [cmpProg, TM2.stepAux, cmpCfg, List.replicate_succ])
    have hclearT : ∀ b : ℕ, ∃ s ≤ b + 1,
        (flip bind (TM2.step cmpProg))^[s] (some (cmpCfg (some 2) [] 0 b [])) =
          some (cmpCfg none [] 0 0 [true]) := fun b ↦ by
      induction b with
      | zero =>
        refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ b ih =>
        rw [Nat.add_right_comm]
        refine exists_iterate_step ?_ ih
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by
          fin_cases i <;> simp [cmpProg, TM2.stepAux, cmpCfg, List.replicate_succ])
    have hclearF : ∀ a : ℕ, ∃ s ≤ a + 1,
        (flip bind (TM2.step cmpProg))^[s] (some (cmpCfg (some 3) [] a 0 [])) =
          some (cmpCfg none [] 0 0 [false]) := fun a ↦ by
      induction a with
      | zero =>
        refine exists_iterate_step ?_ ⟨0, Nat.zero_le _, rfl⟩
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ a ih =>
        rw [Nat.add_right_comm]
        refine exists_iterate_step ?_ ih
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by
          fin_cases i <;> simp [cmpProg, TM2.stepAux, cmpCfg, List.replicate_succ])
    have hcmp : ∀ (a b : ℕ), ∃ s ≤ a + b + 2,
        (flip bind (TM2.step cmpProg))^[s] (some (cmpCfg (some 1) [] a b [])) =
          some (cmpCfg none [] 0 0 [decide (a ≤ b)]) := fun a ↦ by
      induction a with
      | zero =>
        intro b; simp only [Nat.zero_le, decide_true, Nat.zero_add]
        refine exists_iterate_step ?_ (hclearT b)
        exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
      | succ a ih =>
        intro b; cases b with
        | zero =>
          rw [show decide (a + 1 ≤ 0) = false by simp, Nat.add_zero]
          have hst : TM2.step cmpProg (cmpCfg (some 1) [] (a + 1) 0 []) =
              some (cmpCfg (some 3) [] a 0 []) :=
            congrArg some (cfg_ext rfl rfl fun i ↦ by
              fin_cases i <;> simp [cmpProg, TM2.stepAux, cmpCfg, List.replicate_succ])
          rcases exists_iterate_step hst (hclearF a) with ⟨s, hs, hev⟩
          exact ⟨s, hs.trans (by omega), hev⟩
        | succ b =>
          simp only [Nat.succ_le_succ_iff]
          have hst : TM2.step cmpProg (cmpCfg (some 1) [] (a + 1) (b + 1) []) =
              some (cmpCfg (some 1) [] a b []) :=
            congrArg some (cfg_ext rfl rfl fun i ↦ by
              fin_cases i <;> simp [cmpProg, TM2.stepAux, cmpCfg, List.replicate_succ])
          rcases exists_iterate_step hst (ih b) with ⟨s, hs, hev⟩
          exact ⟨s, hs.trans (by omega), hev⟩
    have hs0 := hsplit L 0 0
    have hfl : (L.filter Sum.isLeft).length = w.length := by
      have h1 : (w.map (Sum.inl (β := Unit))).filter Sum.isLeft = w.map Sum.inl := by
        induction w with | nil => rfl | cons _ _ _ => simp_all
      simp [L, unaryUnit, List.filter_append, h1]
    have hfr : (L.filter Sum.isRight).length = B := by
      have h1 : (w.map (Sum.inl (β := Unit))).filter Sum.isRight = [] := by
        induction w with | nil => rfl | cons _ _ _ => simp_all
      simp [L, unaryUnit, List.filter_append, h1, List.filter_replicate]
    rw [Nat.zero_add, Nat.zero_add, hfl, hfr] at hs0
    have hev_final : ∃ s ≤ 2 * L.length + 3,
        (flip bind (TM2.step cmpProg))^[s] (some (cmpCfg (some 0) L 0 0 [])) =
          some (cmpCfg none [] 0 0 [decide (w.length ≤ B)]) := by
      rcases exists_iterate_trans hs0 (hcmp w.length B) with ⟨s, hs, hev⟩
      have hlen : L.length = w.length + B := by simp [L, unaryUnit]
      exact ⟨s, hs.trans (by omega), hev⟩
    refine TM2OutputsInTime.mono
      (@outputsInTimeOfExists (Fin 4) _ _ 0 3 cmpΓ instΓ0 (Fin 4) _ 0
        (Option (Bool ⊕ Unit)) _ none cmpProg (L : List (cmpΓ 0))
        ([decide (w.length ≤ B)] : List (cmpΓ 3))
        (2 * L.length + 3)
        (cmpCfg (some 0) L 0 0 []) (cmpCfg none [] 0 0 [decide (w.length ≤ B)])
        ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [exact (hi rfl).elim; rfl; rfl; rfl]⟩
        ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [rfl; rfl; rfl; exact (hi rfl).elim]⟩
        hev_final) ?_
    simp [L]

/-- Checking `w.length ≤ q.eval (eb y).length` on `(y, w) : β × List Bool` is computable in
polynomial time under `encodeProdList eb id`. -/
noncomputable def witnessBoundComputableInPolyTime {β βΓ : Type} [Fintype βΓ]
    (eb : β → List βΓ) (q : Polynomial ℕ) :
    TM2ComputableInPolyTime (encodeProdList eb (id : List Bool → List Bool)) encodeBool
      (fun p ↦ decide (p.2.length ≤ q.eval (eb p.1).length)) :=
  let hfst := fstComputableInPolyTime eb (id : List Bool → List Bool)
  let hsnd := sndComputableInPolyTime eb (id : List Bool → List Bool)
  let hq := hfst.comp (evalPolyUnary eb q)
  (hsnd.prodMk hq).comp unaryLeCompareComputableInPolyTime

end Turing

namespace Computability

open Turing

/-- Reflexivity of polynomial-time many-one (Karp) reducibility over a finite alphabet. -/
theorem PolyTimeManyOneReducible.refl {α αΓ : Type} [Finite αΓ] (ea : α → List αΓ) (L : Set α) :
    PolyTimeManyOneReducible ea ea L L :=
  ⟨id, computableInPolyTime_id ea, fun _ ↦ Iff.rfl⟩

/-- Transitivity of polynomial-time many-one (Karp) reducibility. -/
theorem PolyTimeManyOneReducible.trans {α β γ αΓ βΓ γΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List γΓ}
    {L₁ : Set α} {L₂ : Set β} {L₃ : Set γ}
    (h₁₂ : PolyTimeManyOneReducible ea eb L₁ L₂) (h₂₃ : PolyTimeManyOneReducible eb ec L₂ L₃) :
    PolyTimeManyOneReducible ea ec L₁ L₃ := by
  rcases h₁₂ with ⟨f, hf, hfL⟩; rcases h₂₃ with ⟨g, hg, hgL⟩
  exact ⟨g ∘ f, hf.comp hg, fun x ↦ (hfL x).trans (hgL (f x))⟩

/-- The empty set belongs to `InP ea` over any finite alphabet `αΓ`. -/
theorem InP.empty {α αΓ : Type} [Finite αΓ] (ea : α → List αΓ) : InP ea (∅ : Set α) :=
  ⟨fun _ ↦ false, fun _ ↦ by simp, computableInPolyTime_const ea encodeBool false⟩

/-- The universal set belongs to `InP ea` over any finite alphabet `αΓ`. -/
theorem InP.univ {α αΓ : Type} [Finite αΓ] (ea : α → List αΓ) : InP ea (Set.univ : Set α) :=
  ⟨fun _ ↦ true, fun _ ↦ by simp, computableInPolyTime_const ea encodeBool true⟩

/-- Closure of `InP` under set complement. -/
theorem InP.compl {α αΓ : Type} {ea : α → List αΓ} {L : Set α} (hL : InP ea L) : InP ea Lᶜ := by
  rcases hL with ⟨d, hdL, hdP⟩
  rcases computableInPolyTime_iff.mp hdP with ⟨Md⟩
  refine ⟨Bool.not ∘ d, fun x ↦ ?_, computableInPolyTime_iff.mpr ⟨Md.comp notComputableInPolyTime⟩⟩
  simp [Set.mem_compl_iff, hdL x]

/-- Closure of `InP` under binary union. -/
theorem InP.union {α αΓ : Type} {ea : α → List αΓ} {L₁ L₂ : Set α}
    (h₁ : InP ea L₁) (h₂ : InP ea L₂) : InP ea (L₁ ∪ L₂) := by
  rcases h₁ with ⟨d₁, hd₁, hp₁⟩; rcases h₂ with ⟨d₂, hd₂, hp₂⟩
  rcases computableInPolyTime_iff.mp hp₁ with ⟨M₁⟩
  rcases computableInPolyTime_iff.mp hp₂ with ⟨M₂⟩
  refine ⟨fun x ↦ d₁ x || d₂ x, fun x ↦ ?_,
    computableInPolyTime_iff.mpr ⟨(M₁.prodMk M₂).comp orComputableInPolyTime⟩⟩
  simp [Set.mem_union, hd₁ x, hd₂ x]

/-- Closure of `InP` under binary intersection. -/
theorem InP.inter {α αΓ : Type} {ea : α → List αΓ} {L₁ L₂ : Set α}
    (h₁ : InP ea L₁) (h₂ : InP ea L₂) : InP ea (L₁ ∩ L₂) := by
  rcases h₁ with ⟨d₁, hd₁, hp₁⟩; rcases h₂ with ⟨d₂, hd₂, hp₂⟩
  rcases computableInPolyTime_iff.mp hp₁ with ⟨M₁⟩
  rcases computableInPolyTime_iff.mp hp₂ with ⟨M₂⟩
  refine ⟨fun x ↦ d₁ x && d₂ x, fun x ↦ ?_,
    computableInPolyTime_iff.mpr ⟨(M₁.prodMk M₂).comp andComputableInPolyTime⟩⟩
  simp [Set.mem_inter_iff, hd₁ x, hd₂ x]

/-- Downward closure of `InP` under polynomial-time many-one (Karp) reductions. -/
theorem InP.of_manyOneReducible {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {L₁ : Set α} {L₂ : Set β}
    (hred : PolyTimeManyOneReducible ea eb L₁ L₂) (h₂ : InP eb L₂) : InP ea L₁ := by
  rcases hred with ⟨f, hf, hfL⟩; rcases h₂ with ⟨d, hdL, hdP⟩
  exact ⟨d ∘ f, fun x ↦ (hfL x).trans (hdL (f x)), hf.comp hdP⟩

/-- Every deterministic polynomial-time decision problem belongs to `InNP` ($\mathrm{P} \subseteq
\mathrm{NP}$). -/
theorem InP.inNP {α αΓ : Type} {ea : α → List αΓ} {L : Set α} (hL : InP ea L) : InNP ea L := by
  rcases hL with ⟨d, hdL, hdP⟩
  rcases computableInPolyTime_iff.mp hdP with ⟨Md⟩
  let _ := Md.tm.Γk₀Fin
  let _ : Fintype αΓ := Fintype.ofEquiv _ Md.inputAlphabet
  refine ⟨0, d ∘ Prod.fst,
    computableInPolyTime_iff.mpr
      ⟨(fstComputableInPolyTime ea (id : List Bool → List Bool)).comp Md⟩,
    fun x ↦ ?_⟩
  rw [hdL x]
  exact ⟨fun hx ↦ ⟨[], by simp, hx⟩, fun ⟨_, _, hx⟩ ↦ hx⟩

/-- Downward closure of `InNP` under polynomial-time many-one (Karp) reductions. -/
theorem InNP.of_manyOneReducible {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {L₁ : Set α} {L₂ : Set β}
    (hred : PolyTimeManyOneReducible ea eb L₁ L₂) (h₂ : InNP eb L₂) : InNP ea L₁ := by
  rcases hred with ⟨f, hfP, hfL⟩
  rcases computableInPolyTime_iff.mp hfP with ⟨Mf⟩
  rcases h₂ with ⟨q, V, hVP, hVL⟩
  rcases computableInPolyTime_iff.mp hVP with ⟨MV⟩
  let _ := Mf.tm.Γk₀Fin
  let _ : Fintype αΓ := Fintype.ofEquiv _ Mf.inputAlphabet
  let _ := MV.tm.Γk₀Fin
  let _ : Fintype (βΓ ⊕ Bool) := Fintype.ofEquiv _ MV.inputAlphabet
  let _ : Fintype βΓ := Fintype.ofInjective (Sum.inl : βΓ → βΓ ⊕ Bool) Sum.inl_injective
  let mapFst : TM2ComputableInPolyTime
      (encodeProdList ea (id : List Bool → List Bool))
      (encodeProdList eb (id : List Bool → List Bool))
      (fun p ↦ (f p.1, p.2)) :=
    ((fstComputableInPolyTime ea (id : List Bool → List Bool)).comp Mf).prodMk
      (sndComputableInPolyTime ea (id : List Bool → List Bool))
  let Mchk := (witnessBoundComputableInPolyTime eb q).prodMk MV
  let MV₁ := mapFst.comp (Mchk.comp andComputableInPolyTime)
  refine ⟨q.comp Mf.outputBoundPoly,
    fun p ↦ decide (p.2.length ≤ q.eval (eb (f p.1)).length) && V (f p.1, p.2),
    computableInPolyTime_iff.mpr
      ⟨{ MV₁ with outputsFun := fun p ↦ by simpa [Function.comp_apply] using MV₁.outputsFun p }⟩,
    fun x ↦ ?_⟩
  rw [hfL x, hVL (f x)]
  refine ⟨fun ⟨w, hw, hV⟩ ↦ ⟨w, ?_, ?_⟩, fun ⟨w, _, hV₁⟩ ↦ ?_⟩
  · exact hw.trans ((q.monotone_eval_nat (Mf.length_output_le x)).trans
      (by rw [Polynomial.eval_comp]))
  · simp [hw, hV]
  · simp only [Bool.and_eq_true, decide_eq_true_eq] at hV₁
    exact ⟨w, hV₁.1, hV₁.2⟩

/-- Cook–Karp collapse criterion: an `IsNPComplete` set `L` belongs to `InP ea` if and only if
`InP ea` and `InNP ea` coincide on all subsets of `α`. -/
theorem IsNPComplete.inP_iff_eq {α αΓ : Type} {ea : α → List αΓ} {L : Set α}
    (hL : IsNPComplete ea L) :
    InP ea L ↔ {S : Set α | InP ea S} = {S : Set α | InNP ea S} := by
  refine ⟨fun hLP ↦ Set.ext fun S ↦ ⟨fun hS ↦ hS.inNP, fun hS ↦ ?_⟩, fun hEq ↦ ?_⟩
  · exact InP.of_manyOneReducible (hL.2 S hS) hLP
  · have hmem : L ∈ {S : Set α | InNP ea S} := hL.1
    rwa [← hEq] at hmem

/-- Upward transfer of `IsNPComplete` along polynomial-time many-one reductions inside `InNP`. -/
theorem IsNPComplete.of_manyOneReducible {α αΓ : Type} {ea : α → List αΓ} {L₁ L₂ : Set α}
    (h₁ : IsNPComplete ea L₁) (h₂ : InNP ea L₂) (hred : PolyTimeManyOneReducible ea ea L₁ L₂) :
    IsNPComplete ea L₂ :=
  ⟨h₂, fun L' hL' ↦ (h₁.2 L' hL').trans hred⟩

end Computability

end

section

namespace Computability

/-! ### Unary encoding and bounded forward iteration definitions -/

/-- Canonical unary encoding of natural numbers as lists of `Unit` tokens of length `n`. -/
def unaryUnit (n : ℕ) : List Unit := List.replicate n ()

lemma unaryUnit_def (n : ℕ) : unaryUnit n = List.replicate n () := by rfl

@[simp] lemma length_unaryUnit (n : ℕ) : (unaryUnit n).length = n := by simp [unaryUnit]

@[simp] lemma unaryUnit_zero : unaryUnit 0 = [] := by rfl

@[simp] lemma unaryUnit_succ (n : ℕ) : unaryUnit (n + 1) = () :: unaryUnit n := by rfl

/-- Bounded forward unary iteration: starting from `init x`, repeatedly applies
`step ((x, k), s)` for `k = 0, 1, ..., n - 1`. -/
def iterUnary {α : Type} (step : (α × ℕ) × List Bool → List Bool) (init : α → List Bool)
    (x : α) : ℕ → List Bool
  | 0 => init x
  | k + 1 => step ((x, k), iterUnary step init x k)

lemma iterUnary_def {α : Type} (step : (α × ℕ) × List Bool → List Bool) (init : α → List Bool)
    (x : α) (n : ℕ) :
    iterUnary step init x n =
      match n with | 0 => init x | k + 1 => step ((x, k), iterUnary step init x k) := by
  cases n <;> rfl

@[simp] lemma iterUnary_zero {α : Type} (step : (α × ℕ) × List Bool → List Bool)
    (init : α → List Bool) (x : α) : iterUnary step init x 0 = init x := by rfl

@[simp] lemma iterUnary_succ {α : Type} (step : (α × ℕ) × List Bool → List Bool)
    (init : α → List Bool) (x : α) (k : ℕ) :
    iterUnary step init x (k + 1) = step ((x, k), iterUnary step init x k) := by rfl

end Computability

namespace Turing

open Computability StateTransition

private lemma stepOne {K Λ σ : Type} [DecidableEq K] {Γ : K → Type} {p : Λ → TM2.Stmt Γ Λ σ}
    {a b : TM2.Cfg Γ Λ σ} (h : TM2.step p a = some b) :
    ∃ s ≤ 1, (flip bind (TM2.step p))^[s] (some a) = some b :=
  exists_iterate_step h ⟨0, Nat.zero_le _, rfl⟩

private lemma stepTrans {K Λ σ : Type} [DecidableEq K] {Γ : K → Type} {p : Λ → TM2.Stmt Γ Λ σ}
    {a b c : TM2.Cfg Γ Λ σ} {n : ℕ}
    (ht : ∃ s ≤ n, (flip bind (TM2.step p))^[s] (some b) = some c)
    (h : TM2.step p a = some b) :
    ∃ s ≤ n + 1, (flip bind (TM2.step p))^[s] (some a) = some c :=
  exists_iterate_step h ht

/-! ### Finite-alphabet `FinTM2` primitives: `select`, `headD`, `reverse`, `tail` -/

private abbrev selectΓ (βΓ : Type) : Fin 3 → Type | 0 => Bool ⊕ (βΓ ⊕ βΓ) | 1 | 2 => βΓ

private def pickBranch {βΓ : Type} (b : Bool) : Bool ⊕ (βΓ ⊕ βΓ) → Option βΓ
  | .inr (.inl x) => if b then some x else none
  | .inr (.inr x) => if b then none else some x
  | .inl _ => none

private def selectProg (βΓ : Type) (bOpt : Option βΓ) :
    Fin 3 → TM2.Stmt (selectΓ βΓ) (Fin 3) (Bool × Option (Bool ⊕ (βΓ ⊕ βΓ)))
  | 0 => .pop 0 (fun _ o ↦ (match o with | some (.inl b) => b | _ => false, none)) (.goto fun _ ↦ 1)
  | 1 => match bOpt with
    | none => .pop 0 (fun _ o ↦ (false, o)) (.branch (fun s ↦ s.2.isSome)
        (.load (fun _ ↦ (false, none)) (.goto fun _ ↦ 1)) (.load (fun _ ↦ (false, none)) .halt))
    | some d => .pop 0 (fun s o ↦ (s.1, o)) (.branch (fun s ↦ s.2.isSome)
        (.branch (fun s ↦ (s.2.bind (pickBranch s.1)).isSome)
          (.push 1 (fun s ↦ (s.2.bind (pickBranch s.1)).getD d)
            (.load (fun s ↦ (s.1, none)) (.goto fun _ ↦ 1)))
          (.load (fun s ↦ (s.1, none)) (.goto fun _ ↦ 1)))
        (.load (fun _ ↦ (false, none)) (.goto fun _ ↦ 2)))
  | 2 => transferStmt 1 2 id
      (fun s ↦ match s.2 with | some (.inr (.inl x)) => some x | _ => none)
      (fun o ↦ (false, o.map (Sum.inr ∘ Sum.inl))) (false, none) 2 none bOpt

private def selectCfg (βΓ : Type) (l : Option (Fin 3)) (flag : Bool)
    (u₀ : List (Bool ⊕ (βΓ ⊕ βΓ))) (u₁ u₂ : List βΓ) :
    TM2.Cfg (selectΓ βΓ) (Fin 3) (Bool × Option (Bool ⊕ (βΓ ⊕ βΓ))) :=
  ⟨l, (flag, none), fun | 0 => u₀ | 1 => u₁ | 2 => u₂⟩

private noncomputable def selectListComputableInPolyTime (βΓ : Type) [Fintype βΓ] :
    TM2ComputableInPolyTime
      (encodeProdList encodeBool (encodeProdList (id : List βΓ → List βΓ) (id : List βΓ → List βΓ)))
      (id : List βΓ → List βΓ) (fun p ↦ if p.1 then p.2.1 else p.2.2) where
  tm :=
    { K := Fin 3, k₀ := 0, k₁ := 2, Γ := selectΓ βΓ, Λ := Fin 3, main := 0,
      σ := Bool × Option (Bool ⊕ (βΓ ⊕ βΓ)), initialState := (false, none),
      Γk₀Fin := inferInstanceAs (Fintype (Bool ⊕ (βΓ ⊕ βΓ))), m := selectProg βΓ (sampleOpt βΓ) }
  inputAlphabet := Equiv.refl _
  outputAlphabet := Equiv.refl _
  time := Polynomial.C 2 * Polynomial.X + Polynomial.C 3
  outputsFun := fun ⟨b, y₁, y₂⟩ ↦ by
    let bOpt := sampleOpt βΓ; let prog := selectProg βΓ bOpt
    let rest : List (Bool ⊕ (βΓ ⊕ βΓ)) := (y₁.map Sum.inl ++ y₂.map Sum.inr).map Sum.inr
    let L : List (Bool ⊕ (βΓ ⊕ βΓ)) := Sum.inl b :: rest
    have hL : encodeProdList encodeBool (encodeProdList id id) (b, (y₁, y₂)) = L := by
      simp [encodeProdList_apply, encodeBool, L, rest]
    have hstep0 : TM2.step prog (selectCfg βΓ (some 0) false L [] []) =
        some (selectCfg βΓ (some 1) b rest [] []) :=
      congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
    have hpick : rest.filterMap (pickBranch b) = if b then y₁ else y₂ := by
      cases b <;> simp [rest, List.map_append, List.filterMap_append, List.filterMap_map,
        pickBranch, Function.comp_def]
    have hev : ∃ s ≤ 2 * L.length + 3,
        (flip bind (TM2.step prog))^[s] (some (selectCfg βΓ (some 0) false L [] [])) =
          some (selectCfg βΓ none false [] [] (if b then y₁ else y₂)) := by
      rcases hb : bOpt with _ | d
      · have hnil : (if b then y₁ else y₂) = [] := by
          cases h : (if b then y₁ else y₂) with
          | nil => rfl
          | cons x _ =>
            have hs := sampleOpt_isSome x
            rw [show sampleOpt βΓ = none from hb] at hs; cases hs
        rw [hnil]
        have hclr : ∀ (u : List (Bool ⊕ (βΓ ⊕ βΓ))) (fl : Bool), ∃ s ≤ u.length + 1,
            (flip bind (TM2.step prog))^[s] (some (selectCfg βΓ (some 1) fl u [] [])) =
              some (selectCfg βΓ none false [] [] []) := fun u ↦ by
          induction u with
          | nil =>
            intro fl; refine stepOne ?_; change some (TM2.stepAux (prog 1) (fl, none) _) = _
            simp only [prog, selectProg, hb, TM2.stepAux, selectCfg]
            exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
          | cons _ _ ih =>
            intro fl; rw [List.length_cons, Nat.add_right_comm]
            refine stepTrans (ih false) ?_; change some (TM2.stepAux (prog 1) (fl, none) _) = _
            simp only [prog, selectProg, hb, TM2.stepAux, selectCfg]
            exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
        rcases exists_iterate_step hstep0 (hclr rest b) with ⟨s, hs, h⟩
        exact ⟨s, hs.trans (by simp [L]; omega), h⟩
      · have hflt : ∀ (u : List (Bool ⊕ (βΓ ⊕ βΓ))) (acc : List βΓ), ∃ s ≤ u.length + 1,
            (flip bind (TM2.step prog))^[s] (some (selectCfg βΓ (some 1) b u acc [])) =
              some (selectCfg βΓ (some 2) false []
                ((u.filterMap (pickBranch b)).reverse ++ acc) []) := fun u ↦ by
          induction u with
          | nil =>
            intro acc; refine stepOne ?_; change some (TM2.stepAux (prog 1) (b, none) _) = _
            simp only [prog, selectProg, hb, TM2.stepAux, selectCfg, List.filterMap_nil,
              List.reverse_nil, List.nil_append]
            exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
          | cons x _ ih =>
            intro acc; rw [List.length_cons, Nat.add_right_comm]
            rcases hpx : pickBranch b x with _ | y
            · simp only [List.filterMap_cons_none hpx]; refine stepTrans (ih acc) ?_
              change some (TM2.stepAux (prog 1) (b, none) _) = _
              dsimp only [prog, selectProg]; rw [hb]
              dsimp only [TM2.stepAux, selectCfg, List.head?_cons, Option.bind_some]; rw [hpx]
              exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
            · simp only [List.filterMap_cons_some hpx, List.reverse_cons, List.append_assoc,
                List.singleton_append]; refine stepTrans (ih (y :: acc)) ?_
              change some (TM2.stepAux (prog 1) (b, none) _) = _
              dsimp only [prog, selectProg]; rw [hb]
              dsimp only [TM2.stepAux, selectCfg, List.head?_cons, Option.bind_some]; rw [hpx]
              exact congrArg some (cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl)
        have h1 := hflt rest []; rw [List.append_nil, hpick] at h1
        let emptyStk : ∀ k : Fin 3, List (selectΓ βΓ k) := fun _ ↦ []
        rw [show selectCfg βΓ (some 2) false [] (if b then y₁ else y₂).reverse [] =
            ⟨some 2, (false, none),
              Function.update (Function.update emptyStk 1 (if b then y₁ else y₂).reverse) 2 []⟩
            from cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl] at h1
        have h2 := exists_iterate_transferStmt prog 1 2 (by decide) id
          (fun s ↦ match s.2 with | some (.inr (.inl x)) => some x | _ => none)
          (fun o ↦ (false, o.map (Sum.inr ∘ Sum.inl))) (false, none) (fun _ ↦ rfl) rfl
          2 none bOpt sampleOpt_isSome rfl emptyStk (if b then y₁ else y₂).reverse []
        rw [List.reverse_reverse, List.map_id, List.append_nil, List.length_reverse] at h2
        rw [show (⟨none, (false, none), Function.update (Function.update emptyStk 1 []) 2
              (if b then y₁ else y₂)⟩ :
              TM2.Cfg (selectΓ βΓ) (Fin 3) (Bool × Option (Bool ⊕ (βΓ ⊕ βΓ)))) =
            selectCfg βΓ none false [] [] (if b then y₁ else y₂)
            from cfg_ext rfl rfl fun i ↦ by fin_cases i <;> rfl] at h2
        rcases exists_iterate_step hstep0 (exists_iterate_trans h1 h2) with ⟨s, hs, htot⟩
        have hlen : (if b then y₁ else y₂).length ≤ rest.length := by
          rw [← hpick]; exact List.length_filterMap_le (pickBranch b) rest
        exact ⟨s, hs.trans (by simp [L]; omega), htot⟩
    let instΓ0 : Fintype (selectΓ βΓ 0) := inferInstanceAs (Fintype (Bool ⊕ (βΓ ⊕ βΓ)))
    have hmi : List.map (Equiv.refl (Bool ⊕ (βΓ ⊕ βΓ))).invFun L = L := List.map_id L
    have hmo : List.map (Equiv.refl βΓ).invFun (if b then y₁ else y₂) =
        if b then y₁ else y₂ := List.map_id _
    dsimp only [id_eq]; rw [hL, hmi, hmo]
    exact TM2OutputsInTime.mono (@outputsInTimeOfExists (Fin 3) _ _ 0 2 (selectΓ βΓ) instΓ0
      (Fin 3) _ 0 (Bool × Option (Bool ⊕ (βΓ ⊕ βΓ))) _ (false, none) prog L (if b then y₁ else y₂)
      (2 * L.length + 3) (selectCfg βΓ (some 0) false L [] [])
      (selectCfg βΓ none false [] [] (if b then y₁ else y₂))
      ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [exact (hi rfl).elim; rfl; rfl]⟩
      ⟨rfl, rfl, rfl, fun i hi ↦ by fin_cases i <;> [rfl; rfl; exact (hi rfl).elim]⟩ hev)
      (by simp [L, rest])

private noncomputable def mkBoolTM2 {β : Type} {eb : β → List Bool} {f : List Bool → β}
    {Λ : Type} [Fintype Λ] (main : Λ) (prog : Λ → TM2.Stmt (fun _ : Bool ↦ Bool) Λ (Option Bool))
    (c : ℕ)
    (h : ∀ L, ∃ s ≤ L.length + c,
      (flip bind (TM2.step prog))^[s] (some ⟨some main, none, fun | false => L | true => []⟩) =
        some ⟨none, none, fun | false => [] | true => eb (f L)⟩) :
    TM2ComputableInPolyTime (id : List Bool → List Bool) eb f where
  tm := { K := Bool, k₀ := false, k₁ := true, Γ := fun _ ↦ Bool, Λ := Λ, main := main,
          σ := Option Bool, initialState := none, m := prog }
  inputAlphabet := Equiv.refl Bool
  outputAlphabet := Equiv.refl Bool
  time := Polynomial.X + Polynomial.C c
  outputsFun L := by
    have hmi : List.map (Equiv.refl Bool).invFun L = L := List.map_id L
    have hmo : List.map (Equiv.refl Bool).invFun (eb (f L)) = eb (f L) := List.map_id _
    dsimp only [id_eq]; rw [hmi, hmo]
    exact TM2OutputsInTime.mono
      (outputsInTimeOfExists false true (fun _ ↦ Bool) Λ main (Option Bool) none prog L (eb (f L))
        (L.length + c) ⟨some main, none, fun | false => L | true => []⟩
        ⟨none, none, fun | false => [] | true => eb (f L)⟩
        ⟨rfl, rfl, rfl, fun k hk ↦ by cases k <;> [exact (hk rfl).elim; rfl]⟩
        ⟨rfl, rfl, rfl, fun k hk ↦ by cases k <;> [rfl; exact (hk rfl).elim]⟩ (h L)) (by simp)

private def headDBoolProg : Bool → TM2.Stmt (fun _ : Bool ↦ Bool) Bool (Option Bool)
  | false => .pop false (fun _ o ↦ o)
      (.push true (fun o ↦ o.getD false) (.load (fun _ ↦ none) (.goto fun _ ↦ true)))
  | true => .pop false (fun _ o ↦ o) (.branch Option.isSome
      (.load (fun _ ↦ none) (.goto fun _ ↦ true)) (.load (fun _ ↦ none) .halt))

private noncomputable def headDBoolComputableInPolyTime :
    TM2ComputableInPolyTime (id : List Bool → List Bool) encodeBool (fun L ↦ L.headD false) :=
  mkBoolTM2 false headDBoolProg 2 fun L ↦ by
    let cfg (l : Option Bool) (u v : List Bool) :
        TM2.Cfg (fun _ : Bool ↦ Bool) Bool (Option Bool) := ⟨l, none, fun | false => u | true => v⟩
    have hdrain : ∀ u : List Bool, ∃ s ≤ u.length + 1,
        (flip bind (TM2.step headDBoolProg))^[s] (some (cfg (some true) u [L.headD false])) =
          some (cfg none [] [L.headD false]) := fun u ↦ by
      induction u with
      | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun k ↦ by cases k <;> rfl))
      | cons _ _ ih =>
        rw [List.length_cons, Nat.add_right_comm]
        exact stepTrans ih (congrArg some (cfg_ext rfl rfl fun k ↦ by cases k <;> rfl))
    have h0 : TM2.step headDBoolProg (cfg (some false) L []) =
        some (cfg (some true) L.tail [L.headD false]) :=
      congrArg some (cfg_ext rfl rfl fun k ↦ by cases L <;> cases k <;> rfl)
    rcases exists_iterate_step h0 (hdrain L.tail) with ⟨s, hs, hev⟩
    exact ⟨s, hs.trans (by have := List.length_tail (l := L); omega), hev⟩

private def revBoolProg : Unit → TM2.Stmt (fun _ : Bool ↦ Bool) Unit (Option Bool)
  | () => transferStmt false true id id id none () none (some false)

private noncomputable def reverseBoolComputableInPolyTime :
    TM2ComputableInPolyTime (id : List Bool → List Bool) (id : List Bool → List Bool)
      List.reverse :=
  mkBoolTM2 () revBoolProg 1 fun L ↦ by
    let e : ∀ _ : Bool, List Bool := fun _ ↦ []
    have htr := exists_iterate_transferStmt revBoolProg false true (by decide) id id id none
      (fun _ ↦ rfl) rfl () none (some false) (fun _ ↦ rfl) rfl e L []
    rw [List.map_id, List.append_nil] at htr
    rw [show (Function.update (Function.update e false L) true []) = (fun | false => L | true => [])
      from funext fun | false => rfl | true => rfl,
      show (Function.update (Function.update e false []) true L.reverse) =
        (fun | false => [] | true => L.reverse) from funext fun | false => rfl | true => rfl] at htr
    exact htr

private def revTailBoolProg : Bool → TM2.Stmt (fun _ : Bool ↦ Bool) Bool (Option Bool)
  | false => .pop false (fun _ _ ↦ none) (.goto fun _ ↦ true)
  | true => transferStmt false true id id id none true none (some false)

private noncomputable def revTailBoolComputableInPolyTime :
    TM2ComputableInPolyTime (id : List Bool → List Bool) (id : List Bool → List Bool)
      (fun L ↦ L.tail.reverse) :=
  mkBoolTM2 false revTailBoolProg 2 fun L ↦ by
    let e : ∀ _ : Bool, List Bool := fun _ ↦ []
    have h0 : TM2.step revTailBoolProg ⟨some false, none, fun | false => L | true => []⟩ =
        some ⟨some true, none, Function.update (Function.update e false L.tail) true []⟩ :=
      congrArg some (cfg_ext rfl rfl fun k ↦ by cases k <;> rfl)
    have h1 := exists_iterate_transferStmt revTailBoolProg false true (by decide) id id id none
      (fun _ ↦ rfl) rfl true none (some false) (fun _ ↦ rfl) rfl e L.tail []
    rw [List.map_id, List.append_nil,
      show (Function.update (Function.update e false []) true L.tail.reverse) =
        (fun | false => [] | true => L.tail.reverse)
        from funext fun | false => rfl | true => rfl] at h1
    rcases exists_iterate_step h0 h1 with ⟨s, hs, hev⟩
    exact ⟨s, hs.trans (by have := List.length_tail (l := L); omega), hev⟩

/-! ### Bounded unary iteration core machine (`FinTM2`, strictly finite alphabets) -/

private abbrev IterK (K : Type) := K ⊕ Fin 8

private abbrev IterΛ (Λ : Type) := Λ ⊕ Fin 11

private abbrev iterΓ {K : Type} (Γ : K → Type) (αΓ : Type) : IterK K → Type
  | .inl k => Γ k | .inr 0 => (αΓ ⊕ Unit) ⊕ Bool | .inr 1 | .inr 2 => αΓ
  | .inr 3 | .inr 4 | .inr 5 => Unit | .inr 6 | .inr 7 => Bool

private abbrev IterScratch (αΓ Γ₀ : Type) := Option (((αΓ ⊕ Unit) ⊕ Bool) ⊕ Γ₀)

private def iterStk {K : Type} {Γ : K → Type} {αΓ : Type}
    (ms : ∀ k : K, List (Γ k)) (u₀ : List ((αΓ ⊕ Unit) ⊕ Bool)) (xRev xFwd : List αΓ)
    (nRem nIdx nTmp : ℕ) (stRev out : List Bool) : ∀ k' : IterK K, List (iterΓ Γ αΓ k')
  | .inl k => ms k | .inr 0 => u₀ | .inr 1 => xRev | .inr 2 => xFwd
  | .inr 3 => List.replicate nRem () | .inr 4 => List.replicate nIdx ()
  | .inr 5 => List.replicate nTmp () | .inr 6 => stRev | .inr 7 => out

private def iterCfg {K : Type} {Γ : K → Type} {Λ σ αΓ : Type} (k₀ : K) (v₀ : σ)
    (l : Option (IterΛ Λ)) (ms : ∀ k : K, List (Γ k)) (u₀ : List ((αΓ ⊕ Unit) ⊕ Bool))
    (xRev xFwd : List αΓ) (nRem nIdx nTmp : ℕ) (stRev out : List Bool) :
    TM2.Cfg (iterΓ Γ αΓ) (IterΛ Λ) (σ × IterScratch αΓ (Γ k₀)) :=
  ⟨l, (v₀, none), iterStk ms u₀ xRev xFwd nRem nIdx nTmp stRev out⟩

private def iterProg {K : Type} {Γ : K → Type} {Λ σ : Type} (k₀ k₁ : K) (main : Λ) (v₀ : σ)
    (m : Λ → TM2.Stmt Γ Λ σ) (αΓ : Type)
    (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) :
    IterΛ Λ → TM2.Stmt (iterΓ Γ αΓ) (IterΛ Λ) (σ × IterScratch αΓ (Γ k₀))
  | .inl l => liftStmt Sum.inl Sum.inl (some (.inr 7)) Prod.fst (fun s v ↦ (v, s.2)) (m l)
  | .inr l =>
    let go (i : Fin 11) := TM2.Stmt.load (fun _ ↦ (v₀, none)) (.goto fun _ ↦ .inr i)
    match l with
    | 0 => match aOpt with
      | none => .pop (.inr 0) (fun _ o ↦ (v₀, o.map Sum.inl)) (.branch (fun s ↦ s.2.isSome)
          (.branch (fun s ↦ match s.2 with | some (.inl (.inl (.inr _))) => true | _ => false)
            (.push (.inr 3) (fun _ ↦ ()) (go 0))
            (.push (.inr 6) (fun s ↦ match s.2 with | some (.inl (.inr b)) => b | _ => false)
              (go 0))) (go 1))
      | some d => .pop (.inr 0) (fun _ o ↦ (v₀, o.map Sum.inl)) (.branch (fun s ↦ s.2.isSome)
          (.branch (fun s ↦ match s.2 with | some (.inl (.inl (.inl _))) => true | _ => false)
            (.push (.inr 1) (fun s ↦ match s.2 with | some (.inl (.inl (.inl a))) => a | _ => d)
              (go 0))
            (.branch (fun s ↦ match s.2 with | some (.inl (.inl (.inr _))) => true | _ => false)
              (.push (.inr 3) (fun _ ↦ ()) (go 0))
              (.push (.inr 6) (fun s ↦ match s.2 with | some (.inl (.inr b)) => b | _ => false)
                (go 0)))) (go 1))
    | 1 => .pop (.inr 3) (fun _ o ↦ (v₀, o.map fun u ↦ .inl (.inl (.inr u))))
        (.branch (fun s ↦ s.2.isSome) (go 2) (go 8))
    | 2 => .pop (.inr 6) (fun _ o ↦ (v₀, o.map fun b ↦ .inr (inA.symm (.inr b))))
        (.branch (fun s ↦ match s.2 with | some (.inr _) => true | _ => false)
          (.push (.inl k₀)
            (fun s ↦ match s.2 with | some (.inr z) => z | _ => inA.symm (.inr false)) (go 2))
          (go 3))
    | 3 => .pop (.inr 4) (fun _ o ↦ (v₀, o.map fun u ↦ .inl (.inl (.inr u))))
        (.branch (fun s ↦ s.2.isSome)
          (.push (.inr 5) (fun _ ↦ ()) (.push (.inl k₀) (fun _ ↦ inA.symm (.inl (.inr ()))) (go 3)))
          (.push (.inr 5) (fun _ ↦ ()) (go 4)))
    | 4 => .pop (.inr 5) (fun _ o ↦ (v₀, o.map fun u ↦ .inl (.inl (.inr u))))
        (.branch (fun s ↦ s.2.isSome) (.push (.inr 4) (fun _ ↦ ()) (go 4)) (go 5))
    | 5 => match aOpt with
      | none => .goto fun _ ↦ .inr 6
      | some d => .pop (.inr 1) (fun _ o ↦ (v₀, o.map fun a ↦ .inl (.inl (.inl a))))
          (.branch (fun s ↦ s.2.isSome)
            (.push (.inr 2) (fun s ↦ match s.2 with | some (.inl (.inl (.inl a))) => a | _ => d)
              (.push (.inl k₀) (fun s ↦ inA.symm (.inl (.inl
                  (match s.2 with | some (.inl (.inl (.inl a))) => a | _ => d)))) (go 5)))
            (go 6))
    | 6 => match aOpt with
      | none => .goto fun _ ↦ .inl main
      | some d => .pop (.inr 2) (fun _ o ↦ (v₀, o.map fun a ↦ .inl (.inl (.inl a))))
          (.branch (fun s ↦ s.2.isSome)
            (.push (.inr 1) (fun s ↦ match s.2 with | some (.inl (.inl (.inl a))) => a | _ => d)
              (go 6))
            (.load (fun _ ↦ (v₀, none)) (.goto fun _ ↦ .inl main)))
    | 7 => .pop (.inl k₁) (fun _ o ↦ (v₀, o.map fun z ↦ .inl (.inr (outA z))))
        (.branch (fun s ↦ s.2.isSome)
          (.push (.inr 6) (fun s ↦ match s.2 with | some (.inl (.inr b)) => b | _ => false) (go 7))
          (go 1))
    | 8 => .pop (.inr 1) (fun _ o ↦ (v₀, o.map fun a ↦ .inl (.inl (.inl a))))
        (.branch (fun s ↦ s.2.isSome) (go 8) (go 9))
    | 9 => .pop (.inr 4) (fun _ o ↦ (v₀, o.map fun u ↦ .inl (.inl (.inr u))))
        (.branch (fun s ↦ s.2.isSome) (go 9) (go 10))
    | 10 => .pop (.inr 6) (fun _ o ↦ (v₀, o.map fun b ↦ .inl (.inr b)))
        (.branch (fun s ↦ s.2.isSome)
          (.push (.inr 7) (fun s ↦ match s.2 with | some (.inl (.inr b)) => b | _ => false) (go 10))
          (.load (fun _ ↦ (v₀, none)) .halt))

section IterHelpers


private lemma iterProg_split {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (u₀ : List ((αΓ ⊕ Unit) ⊕ Bool)) (xr : List αΓ) (nr : ℕ)
    (sr : List Bool) (haOpt : ∀ _ : αΓ, aOpt.isSome) :
    ∃ s ≤ u₀.length + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 0)) (fun _ ↦ []) u₀ xr [] nr 0 0 sr [])) =
        some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ []) []
          ((u₀.filterMap fun | .inl (.inl a) => some a | _ => none).reverse ++ xr) []
          (nr + (u₀.filter fun | .inl (.inr _) => true | _ => false).length) 0 0
          ((u₀.filterMap fun | .inr b => some b | _ => none).reverse ++ sr) []) := by
  let c (l : Option (IterΛ Λ)) (u : List ((αΓ ⊕ Unit) ⊕ Bool)) (x : List αΓ) (n : ℕ)
      (s : List Bool) : TM2.Cfg (iterΓ Γ αΓ) (IterΛ Λ) (σ × IterScratch αΓ (Γ k₀)) :=
    iterCfg k₀ v₀ l (fun _ ↦ []) u x [] n 0 0 s []
  have hnil : ∀ x n s, TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)
      (c (some (.inr 0)) [] x n s) = some (c (some (.inr 1)) [] x n s) := fun _ _ _ ↦ by
    cases aOpt <;> exact congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl | .inr j => by fin_cases j <;> rfl)
  have hun : ∀ cs x n s, TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)
      (c (some (.inr 0)) (.inl (.inr ()) :: cs) x n s) =
      some (c (some (.inr 0)) cs x (n + 1) s) := fun _ _ _ _ ↦ by
    cases aOpt <;> exact congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl
      | .inr j => by fin_cases j <;> simp [c, iterProg, iterCfg, iterStk, TM2.stepAux,
          List.replicate_succ])
  have hbo : ∀ b cs x n s, TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)
      (c (some (.inr 0)) (.inr b :: cs) x n s) =
      some (c (some (.inr 0)) cs x n (b :: s)) := fun _ _ _ _ _ ↦ by
    cases aOpt <;> exact congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl | .inr j => by fin_cases j <;> rfl)
  have hal : ∀ a cs x n s, TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)
      (c (some (.inr 0)) (.inl (.inl a) :: cs) x n s) =
      some (c (some (.inr 0)) cs (a :: x) n s) := fun a _ _ _ _ ↦ by
    rcases ha : aOpt with _ | d
    · have := haOpt a; rw [ha] at this; cases this
    · exact congrArg some (cfg_ext rfl rfl fun | .inl _ => rfl | .inr j => by fin_cases j <;> rfl)
  induction u₀ generalizing xr nr sr with
  | nil => exact stepOne (hnil xr nr sr)
  | cons ch cs ih =>
    rw [List.length_cons, Nat.add_right_comm]
    rcases ch with (a | ⟨⟩) | b
    · simp only [List.filterMap_cons, List.reverse_cons, List.append_assoc, List.singleton_append,
        List.filter_cons, Bool.false_eq_true, ↓reduceIte]
      exact exists_iterate_step (hal a cs xr nr sr) (ih (a :: xr) nr sr)
    · simp only [List.filterMap_cons, List.filter_cons, ↓reduceIte, List.length_cons]
      rw [show nr + ((cs.filter fun | .inl (.inr _) => true | _ => false).length + 1) =
        (nr + 1) + (cs.filter fun | .inl (.inr _) => true | _ => false).length by omega]
      exact exists_iterate_step (hun cs xr nr sr) (ih xr (nr + 1) sr)
    · simp only [List.filterMap_cons, List.reverse_cons, List.append_assoc, List.singleton_append,
        List.filter_cons, Bool.false_eq_true, ↓reduceIte]
      exact exists_iterate_step (hbo b cs xr nr sr) (ih xr nr (b :: sr))

private lemma iterProg_push_state {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (xr : List αΓ) (m k : ℕ) (st : List Bool) (acc : List (Γ k₀)) :
    ∃ s ≤ st.length + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 2)) (Function.update (fun _ ↦ []) k₀ acc)
          [] xr [] m k 0 st [])) =
        some (iterCfg k₀ v₀ (some (.inr 3))
          (Function.update (fun _ ↦ []) k₀ (st.reverse.map (inA.symm ∘ Sum.inr) ++ acc))
          [] xr [] m k 0 [] []) := by
  induction st generalizing acc with
  | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
  | cons b _ ih =>
    rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.map_append,
      List.append_assoc, List.map_cons, List.map_nil, List.singleton_append]
    exact stepTrans (ih (inA.symm (.inr b) :: acc)) (congrArg some (cfg_ext rfl rfl fun
      | .inl j => by by_cases hj : j = k₀ <;> [subst hj; skip] <;>
          simp [iterProg, iterCfg, iterStk, TM2.stepAux, *]
      | .inr j => by fin_cases j <;> rfl))

private lemma iterProg_dup_idx {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (xr : List αΓ) (m k t : ℕ) (acc : List (Γ k₀)) :
    ∃ s ≤ k + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 3)) (Function.update (fun _ ↦ []) k₀ acc)
          [] xr [] m k t [] [])) =
        some (iterCfg k₀ v₀ (some (.inr 4))
          (Function.update (fun _ ↦ []) k₀
            (List.replicate k (inA.symm (.inl (.inr ()))) ++ acc))
          [] xr [] m 0 (t + k + 1) [] []) := by
  induction k generalizing t acc with
  | zero => exact stepOne (congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl
      | .inr j => by fin_cases j <;> simp [iterProg, iterCfg, iterStk, TM2.stepAux,
          List.replicate_succ]))
  | succ k ih =>
    rw [Nat.add_right_comm, show t + (k + 1) + 1 = (t + 1) + k + 1 by omega]
    have hrec := ih (t + 1) (inA.symm (.inl (.inr ())) :: acc)
    rw [show List.replicate k (inA.symm (.inl (.inr ()))) ++ inA.symm (.inl (.inr ())) :: acc =
        List.replicate (k + 1) (inA.symm (.inl (.inr ()))) ++ acc by
      rw [← List.singleton_append, ← List.append_assoc, ← List.replicate_succ',
        List.replicate_succ]] at hrec
    exact stepTrans hrec (congrArg some (cfg_ext rfl rfl fun
      | .inl j => by by_cases hj : j = k₀ <;> [subst hj; skip] <;>
          simp [iterProg, iterCfg, iterStk, TM2.stepAux, List.replicate_succ, *]
      | .inr j => by fin_cases j <;> simp [iterProg, iterCfg, iterStk, TM2.stepAux,
          List.replicate_succ]))

private lemma iterProg_rest_idx {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (ms : ∀ k : K, List (Γ k)) (xr : List αΓ) (m t i : ℕ) :
    ∃ s ≤ t + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 4)) ms [] xr [] m i t [] [])) =
        some (iterCfg k₀ v₀ (some (.inr 5)) ms [] xr [] m (i + t) 0 [] []) := by
  induction t generalizing i with
  | zero => exact stepOne (congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
  | succ t ih =>
    rw [Nat.add_right_comm, show i + (t + 1) = (i + 1) + t by omega]
    exact stepTrans (ih (i + 1)) (congrArg some (cfg_ext rfl rfl fun
      | .inl _ => rfl
      | .inr j => by fin_cases j <;> simp [iterProg, iterCfg, iterStk, TM2.stepAux,
          List.replicate_succ]))

private lemma iterProg_dup_x {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (haOpt : ∀ _ : αΓ, aOpt.isSome)
    (xr xf : List αΓ) (m k : ℕ) (acc : List (Γ k₀)) :
    ∃ s ≤ xr.length + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 5)) (Function.update (fun _ ↦ []) k₀ acc)
          [] xr xf m k 0 [] [])) =
        some (iterCfg k₀ v₀ (some (.inr 6))
          (Function.update (fun _ ↦ []) k₀
            (xr.reverse.map (inA.symm ∘ Sum.inl ∘ Sum.inl) ++ acc))
          [] [] (xr.reverse ++ xf) m k 0 [] []) := by
  rcases ha : aOpt with _ | d
  · cases xr with
    | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | cons a _ => have := haOpt a; rw [ha] at this; cases this
  · induction xr generalizing xf acc with
    | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | cons a _ ih =>
      rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.append_assoc,
        List.singleton_append, List.map_append, List.append_assoc, List.map_cons, List.map_nil,
        List.singleton_append]
      exact stepTrans (ih (a :: xf) (inA.symm (.inl (.inl a)) :: acc))
        (congrArg some (cfg_ext rfl rfl fun
          | .inl j => by by_cases hj : j = k₀ <;> [subst hj; skip] <;>
              simp [iterProg, iterCfg, iterStk, TM2.stepAux, *]
          | .inr j => by fin_cases j <;> rfl))

private lemma iterProg_rest_x {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (haOpt : ∀ _ : αΓ, aOpt.isSome)
    (ms : ∀ k : K, List (Γ k)) (xr xf : List αΓ) (m k : ℕ) :
    ∃ s ≤ xf.length + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 6)) ms [] xr xf m k 0 [] [])) =
        some (iterCfg k₀ v₀ (some (.inl main)) ms [] (xf.reverse ++ xr) [] m k 0 [] []) := by
  rcases ha : aOpt with _ | d
  · cases xf with
    | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | cons a _ => have := haOpt a; rw [ha] at this; cases this
  · induction xf generalizing xr with
    | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | cons a _ ih =>
      rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.append_assoc,
        List.singleton_append]
      exact stepTrans (ih (a :: xr)) (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))

private lemma iterProg_collect_out {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (xr : List αΓ) (m k : ℕ) (u : List (Γ k₁)) (acc : List Bool) :
    ∃ s ≤ u.length + 1,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 7)) (Function.update (fun _ ↦ []) k₁ u)
          [] xr [] m k 0 acc [])) =
        some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
          [] xr [] m k 0 (u.reverse.map outA ++ acc) []) := by
  induction u generalizing acc with
  | nil =>
    refine stepOne ?_
    change some (TM2.stepAux (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt (.inr 7)) _ _) = _
    dsimp only [iterProg, iterCfg, iterStk, TM2.stepAux]; rw [Function.update_self]
    exact congrArg some (cfg_ext rfl rfl fun
      | .inl j => by by_cases hj : j = k₁ <;> [subst hj; skip] <;> simp [iterStk, *]
      | .inr j => by fin_cases j <;> rfl)
  | cons z _ ih =>
    rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.map_append,
      List.append_assoc, List.map_cons, List.map_nil, List.singleton_append]
    refine stepTrans (ih (outA z :: acc)) ?_
    change some (TM2.stepAux (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt (.inr 7)) _ _) = _
    dsimp only [iterProg, iterCfg, iterStk, TM2.stepAux]; rw [Function.update_self]
    exact congrArg some (cfg_ext rfl rfl fun
      | .inl j => by by_cases hj : j = k₁ <;> [subst hj; skip] <;> simp [iterStk, *]
      | .inr j => by fin_cases j <;> rfl)

private lemma iterProg_cleanup {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (xr : List αΓ) (k : ℕ) (st : List Bool) :
    ∃ s ≤ xr.length + k + st.length + 3,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 8)) (fun _ ↦ []) [] xr [] 0 k 0 st [])) =
        some (iterCfg k₀ v₀ none (fun _ ↦ []) [] [] [] 0 0 0 [] st.reverse) := by
  let p := iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt
  let c (l : Option (IterΛ Λ)) (x : List αΓ) (n : ℕ) (u o : List Bool) :
      TM2.Cfg (iterΓ Γ αΓ) (IterΛ Λ) (σ × IterScratch αΓ (Γ k₀)) :=
    iterCfg k₀ v₀ l (fun _ ↦ []) [] x [] 0 n 0 u o
  have h8 : ∀ u : List αΓ, ∃ s ≤ u.length + 1,
      (flip bind (TM2.step p))^[s] (some (c (some (.inr 8)) u k st [])) =
        some (c (some (.inr 9)) [] k st []) := fun u ↦ by
    induction u with
    | nil => exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | cons _ _ ih =>
      rw [List.length_cons, Nat.add_right_comm]
      exact stepTrans ih (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
  have h9 : ∀ n : ℕ, ∃ s ≤ n + 1,
      (flip bind (TM2.step p))^[s] (some (c (some (.inr 9)) [] n st [])) =
        some (c (some (.inr 10)) [] 0 st []) := fun n ↦ by
    induction n with
    | zero => exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | succ _ ih =>
      rw [Nat.add_right_comm]
      exact stepTrans ih (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl
        | .inr j => by fin_cases j <;> simp [p, c, iterProg, iterCfg, iterStk, TM2.stepAux,
            List.replicate_succ]))
  have h10 : ∀ u acc : List Bool, ∃ s ≤ u.length + 1,
      (flip bind (TM2.step p))^[s] (some (c (some (.inr 10)) [] 0 u acc)) =
        some (c none [] 0 [] (u.reverse ++ acc)) := fun u ↦ by
    induction u with
    | nil => intro _; exact stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | cons b _ ih =>
      intro acc; rw [List.length_cons, Nat.add_right_comm, List.reverse_cons, List.append_assoc,
        List.singleton_append]
      exact stepTrans (ih (b :: acc)) (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
  have h10s := h10 st []; rw [List.append_nil] at h10s
  rcases exists_iterate_trans (exists_iterate_trans (h8 xr) (h9 k)) h10s with ⟨s, hs, h⟩
  exact ⟨s, hs.trans (by omega), h⟩

private lemma iterProg_prep_step {K : Type} [DecidableEq K] {Γ : K → Type} {Λ σ αΓ : Type}
  (k₀ k₁ : K) (main : Λ) (v₀ : σ) (progM : Λ → TM2.Stmt Γ Λ σ)
  (inA : Γ k₀ ≃ (αΓ ⊕ Unit) ⊕ Bool) (outA : Γ k₁ ≃ Bool) (aOpt : Option αΓ) (haOpt : ∀ _ : αΓ, aOpt.isSome)
    (L : List αΓ) (m k : ℕ) (sk : List Bool) :
    let inStep :=
      (L.map (Sum.inl ∘ Sum.inl) ++ (List.replicate k ()).map (Sum.inl ∘ Sum.inr) ++
        sk.map Sum.inr).map inA.symm
    ∃ s ≤ 2 * L.length + 2 * k + sk.length + 7,
      (flip bind (TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ []) [] L.reverse [] (m + 1) k 0
          sk.reverse [])) =
        some (iterCfg k₀ v₀ (some (.inl main)) (Function.update (fun _ ↦ []) k₀ inStep)
          [] L.reverse [] m (k + 1) 0 [] []) := by
  intro inStep
  have hs1 : TM2.step (iterProg k₀ k₁ main v₀ progM αΓ inA outA aOpt)
      (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ []) [] L.reverse [] (m + 1) k 0 sk.reverse []) =
      some (iterCfg k₀ v₀ (some (.inr 2)) (Function.update (fun _ ↦ []) k₀ [])
        [] L.reverse [] m k 0 sk.reverse []) :=
    congrArg some (cfg_ext rfl rfl fun
      | .inl j => by by_cases hj : j = k₀ <;> [subst hj; skip] <;>
          simp [iterProg, iterCfg, iterStk, TM2.stepAux, List.replicate_succ, *]
      | .inr j => by fin_cases j <;> simp [iterProg, iterCfg, iterStk, TM2.stepAux,
          List.replicate_succ])
  have hp2 := iterProg_push_state k₀ k₁ main v₀ progM inA outA aOpt L.reverse m k sk.reverse []
  rw [List.reverse_reverse, List.append_nil, List.length_reverse] at hp2
  have hp3 := iterProg_dup_idx k₀ k₁ main v₀ progM inA outA aOpt L.reverse m k 0
    (sk.map (inA.symm ∘ Sum.inr))
  rw [Nat.zero_add] at hp3
  let acc3 := List.replicate k (inA.symm (.inl (.inr ()))) ++ sk.map (inA.symm ∘ Sum.inr)
  have hp4 := iterProg_rest_idx k₀ k₁ main v₀ progM inA outA aOpt
    (Function.update (fun _ ↦ []) k₀ acc3) L.reverse m (k + 1) 0
  rw [Nat.zero_add] at hp4
  have hp5 := iterProg_dup_x k₀ k₁ main v₀ progM inA outA aOpt haOpt L.reverse [] m (k + 1) acc3
  have hin : L.reverse.reverse.map (inA.symm ∘ Sum.inl ∘ Sum.inl) ++ acc3 = inStep := by
    simp [inStep, acc3, List.map_append, List.map_map, List.append_assoc, Function.comp_def]
  rw [hin, List.reverse_reverse, List.append_nil, List.length_reverse] at hp5
  have hp6 := iterProg_rest_x k₀ k₁ main v₀ progM inA outA aOpt haOpt
    (Function.update (fun _ ↦ []) k₀ inStep) [] L m (k + 1)
  rw [List.append_nil] at hp6
  rcases exists_iterate_step hs1 (exists_iterate_trans (exists_iterate_trans (exists_iterate_trans
    (exists_iterate_trans hp2 hp3) hp4) hp5) hp6) with ⟨s, hs, h⟩
  exact ⟨s, hs.trans (by omega), h⟩

end IterHelpers

private noncomputable def iterCoreComputableInPolyTime {α αΓ : Type} [Fintype αΓ]
    {ea : α → List αΓ} (bound : α → ℕ) (init : α → List Bool)
    {step : (α × ℕ) × List Bool → List Bool}
    (Mstep : TM2ComputableInPolyTime
      (encodeProdList (encodeProdList ea Computability.unaryUnit) (id : List Bool → List Bool))
      (id : List Bool → List Bool) step)
    (S : Polynomial ℕ)
    (hS : ∀ x j, j ≤ bound x → (iterUnary step init x j).length ≤ S.eval (ea x).length) :
    TM2ComputableInPolyTime
      (fun x ↦ encodeProdList (encodeProdList ea Computability.unaryUnit)
        (id : List Bool → List Bool) ((x, bound x), init x))
      (id : List Bool → List Bool) (fun x ↦ iterUnary step init x (bound x)) := by
  let _ := Mstep.tm.kDecidableEq; let _ := Mstep.tm.kFin
  let _ := Mstep.tm.ΛFin; let _ := Mstep.tm.σFin; let _ := Mstep.tm.Γk₀Fin
  let k₀ := Mstep.tm.k₀; let k₁ := Mstep.tm.k₁; let main := Mstep.tm.main
  let v₀ := Mstep.tm.initialState; let pm := Mstep.tm.m
  let inA := Mstep.inputAlphabet; let outA := Mstep.outputAlphabet
  let prog := iterProg k₀ k₁ main v₀ pm αΓ inA outA (sampleOpt αΓ)
  let pIter : Polynomial ℕ := Polynomial.C 4 * Polynomial.X + Polynomial.C 2 * S + Polynomial.C 9 +
    Mstep.time.comp (Polynomial.C 2 * Polynomial.X + S)
  let pTime : Polynomial ℕ := (Polynomial.X + Polynomial.C 1) + Polynomial.X * pIter +
    (Polynomial.C 2 * Polynomial.X + S + Polynomial.C 4)
  refine
    { tm := { K := IterK Mstep.tm.K, k₀ := .inr 0, k₁ := .inr 7, Γ := iterΓ Mstep.tm.Γ αΓ,
              Λ := IterΛ Mstep.tm.Λ, main := .inr 0,
              σ := Mstep.tm.σ × IterScratch αΓ (Mstep.tm.Γ k₀), initialState := (v₀, none),
              Γk₀Fin := inferInstanceAs (Fintype ((αΓ ⊕ Unit) ⊕ Bool)), m := prog }
      inputAlphabet := Equiv.refl ((αΓ ⊕ Unit) ⊕ Bool), outputAlphabet := Equiv.refl Bool
      time := pTime, outputsFun := fun x ↦ ?_ }
  let L := ea x; let B := bound x; let s₀ := init x
  let W := encodeProdList (encodeProdList ea Computability.unaryUnit)
    (id : List Bool → List Bool) ((x, B), s₀)
  have hN : W.length = L.length + B + s₀.length := by
    simp [W, L, B, s₀, Computability.length_unaryUnit]; omega
  have hS_mono : ∀ j ≤ B, (iterUnary step init x j).length ≤ S.eval W.length := fun j hj ↦
    (hS x j hj).trans (S.monotone_eval_nat (by change L.length ≤ W.length; omega))
  have hp0 := iterProg_split k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ) W [] 0 [] sampleOpt_isSome
  have hW_x : (W.filterMap fun | .inl (.inl a) => some a | _ => none) = L := by
    simp [W, L, encodeProdList_apply, Computability.unaryUnit, List.map_append, List.map_map,
      List.filterMap_append, List.filterMap_map, Function.comp_def]
  have hW_b : (W.filter fun | .inl (.inr _) => true | _ => false).length = B := by
    simp [W, encodeProdList_apply, Computability.unaryUnit, List.map_append, List.map_map,
      List.filter_append, List.filter_map, Function.comp_def]
  have hW_s : (W.filterMap fun | .inr b => some b | _ => none) = s₀ := by
    simp [W, encodeProdList_apply, Computability.unaryUnit, List.map_append, List.map_map,
      List.filterMap_append, List.filterMap_map, Function.comp_def]
  rw [List.append_nil, List.append_nil, Nat.zero_add, hW_x, hW_b, hW_s] at hp0
  have hOneIter : ∀ (k m : ℕ), k + (m + 1) = B →
      ∃ s ≤ pIter.eval W.length,
        (flip bind (TM2.step prog))^[s]
          (some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
            [] L.reverse [] (m + 1) k 0 (iterUnary step init x k).reverse [])) =
          some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
            [] L.reverse [] m (k + 1) 0 (iterUnary step init x (k + 1)).reverse []) := by
    intro k m hkm
    let sk := iterUnary step init x k; let sk1 := iterUnary step init x (k + 1)
    let inStep : List (Mstep.tm.Γ k₀) :=
      (encodeProdList (encodeProdList ea Computability.unaryUnit) (id : List Bool → List Bool)
        ((x, k), sk)).map inA.invFun
    let outStep : List (Mstep.tm.Γ k₁) := sk1.map outA.invFun
    have hprep := iterProg_prep_step k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ)
      sampleOpt_isSome L m k sk
    have hin_eq :
        (L.map (Sum.inl ∘ Sum.inl) ++ (List.replicate k ()).map (Sum.inl ∘ Sum.inr) ++
          sk.map Sum.inr).map inA.symm = inStep := by
      simp [inStep, L, encodeProdList_apply, Computability.unaryUnit, List.map_append,
        List.map_map, Function.comp_def]
    dsimp only at hprep; rw [hin_eq] at hprep
    let mkStk : (∀ j, List (Mstep.tm.Γ j)) → ∀ k', List (iterΓ Mstep.tm.Γ αΓ k') :=
      fun S ↦ iterStk S [] L.reverse [] m (k + 1) 0 [] []
    let initM : TM2.Cfg Mstep.tm.Γ Mstep.tm.Λ Mstep.tm.σ := initList Mstep.tm inStep
    let haltM : TM2.Cfg Mstep.tm.Γ Mstep.tm.Λ Mstep.tm.σ := haltList Mstep.tm outStep
    rw [show iterCfg k₀ v₀ (some (.inl main))
          (Function.update (fun _ ↦ []) k₀ inStep) [] L.reverse [] m (k + 1) 0 [] [] =
        liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk initM from
      cfg_ext rfl rfl fun
        | .inl j => by by_cases hj : j = k₀ <;> [subst hj; skip] <;>
            simp [liftCfg, mkStk, initM, initList, iterCfg, iterStk, k₀, *]
        | .inr j => by fin_cases j <;> rfl] at hprep
    have hout := Mstep.outputsFun ((x, k), sk)
    have hrun : ∃ s ≤ Mstep.time.eval
        (encodeProdList (encodeProdList ea Computability.unaryUnit) (id : List Bool → List Bool)
          ((x, k), sk)).length,
        (flip bind (TM2.step prog))^[s]
          (some (liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk initM)) =
          some (liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk haltM) :=
      ⟨hout.steps, hout.steps_le_m, iterate_liftStmt Sum.inl Sum.inl (some (.inr 7))
        Prod.fst (fun s v ↦ (v, s.2)) (fun v ↦ (v, none)) (fun _ ↦ rfl) (fun _ _ ↦ rfl)
        mkStk (fun _ _ ↦ rfl)
        (fun S j u ↦ funext fun
          | .inl j' => by
            by_cases hj : j' = j
            · subst hj; simp [mkStk, iterStk]
            · rw [Function.update_of_ne (a := (Sum.inl j' : IterK Mstep.tm.K))
                (a' := Sum.inl j) (fun h ↦ hj (Sum.inl.inj h))]; simp [mkStk, iterStk, hj]
          | .inr j' => by fin_cases j' <;> rfl)
        (pm : Mstep.tm.Λ → TM2.Stmt (fun j ↦ iterΓ Mstep.tm.Γ αΓ (.inl j)) Mstep.tm.Λ Mstep.tm.σ)
        prog (fun _ ↦ rfl) hout.steps (by exact hout.evals_in_steps)⟩
    rw [show liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk haltM =
        iterCfg k₀ v₀ (some (.inr 7))
          (Function.update (fun _ ↦ []) k₁ outStep) [] L.reverse [] m (k + 1) 0 [] [] from
      cfg_ext rfl rfl fun
        | .inl j => by by_cases hj : j = k₁ <;> [subst hj; skip] <;>
            simp [liftCfg, mkStk, haltM, haltList, iterCfg, iterStk, k₁, *]
        | .inr j => by fin_cases j <;> rfl] at hrun
    have hp7 := iterProg_collect_out k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ)
      L.reverse m (k + 1) outStep []
    rw [show outStep.reverse.map outA ++ [] = sk1.reverse by
      simp [outStep, ← List.map_reverse]] at hp7
    rcases exists_iterate_trans (exists_iterate_trans hprep hrun) hp7 with ⟨s, hs, h⟩
    have hsk_le : sk.length ≤ S.eval W.length := hS_mono k (by omega)
    have hsk1_le : sk1.length ≤ S.eval W.length := hS_mono (k + 1) (by omega)
    have hout_len : outStep.length = sk1.length := by simp [outStep]
    have hMstep_time : Mstep.time.eval (encodeProdList (encodeProdList ea Computability.unaryUnit)
          (id : List Bool → List Bool) ((x, k), sk)).length ≤
        (Mstep.time.comp (Polynomial.C 2 * Polynomial.X + S)).eval W.length := by
      rw [Polynomial.eval_comp]; refine Mstep.time.monotone_eval_nat ?_
      simp only [length_encodeProdList, Computability.length_unaryUnit, id_eq, Polynomial.eval_add,
        Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
      change L.length + k + sk.length ≤ 2 * W.length + S.eval W.length; omega
    refine ⟨s, hs.trans ?_, h⟩
    simp only [pIter, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C,
      Polynomial.eval_X]; omega
  have hLoop : ∀ (m k : ℕ), k + m = B →
      ∃ s ≤ m * pIter.eval W.length + 1,
        (flip bind (TM2.step prog))^[s]
          (some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
            [] L.reverse [] m k 0 (iterUnary step init x k).reverse [])) =
          some (iterCfg k₀ v₀ (some (.inr 8)) (fun _ ↦ [])
            [] L.reverse [] 0 B 0 (iterUnary step init x B).reverse []) := by
    intro m; induction m with
    | zero =>
      intro k hkm; obtain rfl : k = B := by omega
      rw [Nat.zero_mul, Nat.zero_add]
      refine stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | succ m ih =>
      intro k hkm
      rcases exists_iterate_trans (hOneIter k m hkm) (ih (k + 1) (by omega)) with ⟨s, hs, h⟩
      exact ⟨s, hs.trans (by rw [Nat.add_one_mul]; omega), h⟩
  have hpClean := iterProg_cleanup k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ)
    L.reverse B (iterUnary step init x B).reverse
  rw [List.reverse_reverse, List.length_reverse, List.length_reverse] at hpClean
  have hev : ∃ s ≤ pTime.eval W.length,
      (flip bind (TM2.step prog))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 0)) (fun _ ↦ []) W [] [] 0 0 0 [] [])) =
        some (iterCfg k₀ v₀ none (fun _ ↦ []) [] [] [] 0 0 0 [] (iterUnary step init x B)) := by
    rcases exists_iterate_trans (exists_iterate_trans hp0 (hLoop B 0 (by omega))) hpClean
      with ⟨s, hs, h⟩
    have hmul : B * pIter.eval W.length ≤ W.length * pIter.eval W.length :=
      Nat.mul_le_mul_right _ (by omega)
    have hfin : (iterUnary step init x B).length ≤ S.eval W.length := hS_mono B le_rfl
    refine ⟨s, hs.trans ?_, h⟩
    simp only [pTime, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C,
      Polynomial.eval_X]; omega
  let instΓ0 : Fintype (iterΓ Mstep.tm.Γ αΓ (.inr 0)) :=
    inferInstanceAs (Fintype ((αΓ ⊕ Unit) ⊕ Bool))
  have hmi : List.map (Equiv.refl ((αΓ ⊕ Unit) ⊕ Bool)).invFun W = W := List.map_id W
  have hmo : List.map (Equiv.refl Bool).invFun (iterUnary step init x B) =
      iterUnary step init x B := List.map_id _
  dsimp only [id_eq]; change TM2OutputsInTime _ (List.map _ W) _ _; rw [hmi, hmo]
  exact @outputsInTimeOfExists (IterK Mstep.tm.K) _ _ (.inr 0) (.inr 7)
    (iterΓ Mstep.tm.Γ αΓ) instΓ0 (IterΛ Mstep.tm.Λ) _ (.inr 0)
    (Mstep.tm.σ × IterScratch αΓ (Mstep.tm.Γ k₀)) _ (v₀, none) prog
    W (iterUnary step init x B) (pTime.eval W.length)
    (iterCfg k₀ v₀ (some (.inr 0)) (fun _ ↦ []) W [] [] 0 0 0 [] [])
    (iterCfg k₀ v₀ none (fun _ ↦ []) [] [] [] 0 0 0 [] (iterUnary step init x B))
    ⟨rfl, rfl, rfl, fun
      | .inl _, _ => rfl | .inr j, hj => by fin_cases j <;> first | exact (hj rfl).elim | rfl⟩
    ⟨rfl, rfl, rfl, fun
      | .inl _, _ => rfl | .inr j, hj => by fin_cases j <;> first | exact (hj rfl).elim | rfl⟩ hev

-- Adapted for the Dollo project. The step machine is required only on the encoded trace.
noncomputable def traceCore {α αΓ : Type} [Fintype αΓ]
    {ea : α → List αΓ} (bound : α → ℕ) (tr : α → ℕ → List Bool)
    (Mstep : TM2ComputableInPolyTime
      (fun p : α × ℕ => encodeProdList (encodeProdList ea Computability.unaryUnit) (id : List Bool → List Bool) (p, tr p.1 p.2))
      (id : List Bool → List Bool) (fun p => tr p.1 (p.2+1)))
    (S : Polynomial ℕ)
    (hS : ∀ x j, j ≤ bound x → (tr x j).length ≤ S.eval (ea x).length) :
    TM2ComputableInPolyTime
      (fun x ↦ encodeProdList (encodeProdList ea Computability.unaryUnit)
        (id : List Bool → List Bool) ((x, bound x), tr x 0))
      (id : List Bool → List Bool) (fun x ↦ tr x (bound x)) := by
  let _ := Mstep.tm.kDecidableEq; let _ := Mstep.tm.kFin
  let _ := Mstep.tm.ΛFin; let _ := Mstep.tm.σFin; let _ := Mstep.tm.Γk₀Fin
  let k₀ := Mstep.tm.k₀; let k₁ := Mstep.tm.k₁; let main := Mstep.tm.main
  let v₀ := Mstep.tm.initialState; let pm := Mstep.tm.m
  let inA := Mstep.inputAlphabet; let outA := Mstep.outputAlphabet
  let prog := iterProg k₀ k₁ main v₀ pm αΓ inA outA (sampleOpt αΓ)
  let pIter : Polynomial ℕ := Polynomial.C 4 * Polynomial.X + Polynomial.C 2 * S + Polynomial.C 9 +
    Mstep.time.comp (Polynomial.C 2 * Polynomial.X + S)
  let pTime : Polynomial ℕ := (Polynomial.X + Polynomial.C 1) + Polynomial.X * pIter +
    (Polynomial.C 2 * Polynomial.X + S + Polynomial.C 4)
  refine
    { tm := { K := IterK Mstep.tm.K, k₀ := .inr 0, k₁ := .inr 7, Γ := iterΓ Mstep.tm.Γ αΓ,
              Λ := IterΛ Mstep.tm.Λ, main := .inr 0,
              σ := Mstep.tm.σ × IterScratch αΓ (Mstep.tm.Γ k₀), initialState := (v₀, none),
              Γk₀Fin := inferInstanceAs (Fintype ((αΓ ⊕ Unit) ⊕ Bool)), m := prog }
      inputAlphabet := Equiv.refl ((αΓ ⊕ Unit) ⊕ Bool), outputAlphabet := Equiv.refl Bool
      time := pTime, outputsFun := fun x ↦ ?_ }
  let L := ea x; let B := bound x; let s₀ := tr x 0
  let W := encodeProdList (encodeProdList ea Computability.unaryUnit)
    (id : List Bool → List Bool) ((x, B), s₀)
  have hN : W.length = L.length + B + s₀.length := by
    simp [W, L, B, s₀, Computability.length_unaryUnit]; omega
  have hS_mono : ∀ j ≤ B, (tr x j).length ≤ S.eval W.length := fun j hj ↦
    (hS x j hj).trans (S.monotone_eval_nat (by change L.length ≤ W.length; omega))
  have hp0 := iterProg_split k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ) W [] 0 [] sampleOpt_isSome
  have hW_x : (W.filterMap fun | .inl (.inl a) => some a | _ => none) = L := by
    simp [W, L, encodeProdList_apply, Computability.unaryUnit, List.map_append, List.map_map,
      List.filterMap_append, List.filterMap_map, Function.comp_def]
  have hW_b : (W.filter fun | .inl (.inr _) => true | _ => false).length = B := by
    simp [W, encodeProdList_apply, Computability.unaryUnit, List.map_append, List.map_map,
      List.filter_append, List.filter_map, Function.comp_def]
  have hW_s : (W.filterMap fun | .inr b => some b | _ => none) = s₀ := by
    simp [W, encodeProdList_apply, Computability.unaryUnit, List.map_append, List.map_map,
      List.filterMap_append, List.filterMap_map, Function.comp_def]
  rw [List.append_nil, List.append_nil, Nat.zero_add, hW_x, hW_b, hW_s] at hp0
  have hOneIter : ∀ (k m : ℕ), k + (m + 1) = B →
      ∃ s ≤ pIter.eval W.length,
        (flip bind (TM2.step prog))^[s]
          (some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
            [] L.reverse [] (m + 1) k 0 (tr x k).reverse [])) =
          some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
            [] L.reverse [] m (k + 1) 0 (tr x (k + 1)).reverse []) := by
    intro k m hkm
    let sk := tr x k; let sk1 := tr x (k + 1)
    let inStep : List (Mstep.tm.Γ k₀) :=
      (encodeProdList (encodeProdList ea Computability.unaryUnit) (id : List Bool → List Bool)
        ((x, k), sk)).map inA.invFun
    let outStep : List (Mstep.tm.Γ k₁) := sk1.map outA.invFun
    have hprep := iterProg_prep_step k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ)
      sampleOpt_isSome L m k sk
    have hin_eq :
        (L.map (Sum.inl ∘ Sum.inl) ++ (List.replicate k ()).map (Sum.inl ∘ Sum.inr) ++
          sk.map Sum.inr).map inA.symm = inStep := by
      simp [inStep, L, encodeProdList_apply, Computability.unaryUnit, List.map_append,
        List.map_map, Function.comp_def]
    dsimp only at hprep; rw [hin_eq] at hprep
    let mkStk : (∀ j, List (Mstep.tm.Γ j)) → ∀ k', List (iterΓ Mstep.tm.Γ αΓ k') :=
      fun S ↦ iterStk S [] L.reverse [] m (k + 1) 0 [] []
    let initM : TM2.Cfg Mstep.tm.Γ Mstep.tm.Λ Mstep.tm.σ := initList Mstep.tm inStep
    let haltM : TM2.Cfg Mstep.tm.Γ Mstep.tm.Λ Mstep.tm.σ := haltList Mstep.tm outStep
    rw [show iterCfg k₀ v₀ (some (.inl main))
          (Function.update (fun _ ↦ []) k₀ inStep) [] L.reverse [] m (k + 1) 0 [] [] =
        liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk initM from
      cfg_ext rfl rfl fun
        | .inl j => by by_cases hj : j = k₀ <;> [subst hj; skip] <;>
            simp [liftCfg, mkStk, initM, initList, iterCfg, iterStk, k₀, *]
        | .inr j => by fin_cases j <;> rfl] at hprep
    have hout := Mstep.outputsFun (x,k)
    have hrun : ∃ s ≤ Mstep.time.eval
        (encodeProdList (encodeProdList ea Computability.unaryUnit) (id : List Bool → List Bool)
          ((x, k), sk)).length,
        (flip bind (TM2.step prog))^[s]
          (some (liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk initM)) =
          some (liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk haltM) :=
      ⟨hout.steps, hout.steps_le_m, iterate_liftStmt Sum.inl Sum.inl (some (.inr 7))
        Prod.fst (fun s v ↦ (v, s.2)) (fun v ↦ (v, none)) (fun _ ↦ rfl) (fun _ _ ↦ rfl)
        mkStk (fun _ _ ↦ rfl)
        (fun S j u ↦ funext fun
          | .inl j' => by
            by_cases hj : j' = j
            · subst hj; simp [mkStk, iterStk]
            · rw [Function.update_of_ne (a := (Sum.inl j' : IterK Mstep.tm.K))
                (a' := Sum.inl j) (fun h ↦ hj (Sum.inl.inj h))]; simp [mkStk, iterStk, hj]
          | .inr j' => by fin_cases j' <;> rfl)
        (pm : Mstep.tm.Λ → TM2.Stmt (fun j ↦ iterΓ Mstep.tm.Γ αΓ (.inl j)) Mstep.tm.Λ Mstep.tm.σ)
        prog (fun _ ↦ rfl) hout.steps (by exact hout.evals_in_steps)⟩
    rw [show liftCfg Sum.inl Sum.inl (some (.inr 7)) (fun v ↦ (v, none)) mkStk haltM =
        iterCfg k₀ v₀ (some (.inr 7))
          (Function.update (fun _ ↦ []) k₁ outStep) [] L.reverse [] m (k + 1) 0 [] [] from
      cfg_ext rfl rfl fun
        | .inl j => by by_cases hj : j = k₁ <;> [subst hj; skip] <;>
            simp [liftCfg, mkStk, haltM, haltList, iterCfg, iterStk, k₁, *]
        | .inr j => by fin_cases j <;> rfl] at hrun
    have hp7 := iterProg_collect_out k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ)
      L.reverse m (k + 1) outStep []
    rw [show outStep.reverse.map outA ++ [] = sk1.reverse by
      simp [outStep, ← List.map_reverse]] at hp7
    rcases exists_iterate_trans (exists_iterate_trans hprep hrun) hp7 with ⟨s, hs, h⟩
    have hsk_le : sk.length ≤ S.eval W.length := hS_mono k (by omega)
    have hsk1_le : sk1.length ≤ S.eval W.length := hS_mono (k + 1) (by omega)
    have hout_len : outStep.length = sk1.length := by simp [outStep]
    have hMstep_time : Mstep.time.eval (encodeProdList (encodeProdList ea Computability.unaryUnit)
          (id : List Bool → List Bool) ((x, k), sk)).length ≤
        (Mstep.time.comp (Polynomial.C 2 * Polynomial.X + S)).eval W.length := by
      rw [Polynomial.eval_comp]; refine Mstep.time.monotone_eval_nat ?_
      simp only [length_encodeProdList, Computability.length_unaryUnit, id_eq, Polynomial.eval_add,
        Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
      change L.length + k + sk.length ≤ 2 * W.length + S.eval W.length; omega
    refine ⟨s, hs.trans ?_, h⟩
    simp only [pIter, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C,
      Polynomial.eval_X]; omega
  have hLoop : ∀ (m k : ℕ), k + m = B →
      ∃ s ≤ m * pIter.eval W.length + 1,
        (flip bind (TM2.step prog))^[s]
          (some (iterCfg k₀ v₀ (some (.inr 1)) (fun _ ↦ [])
            [] L.reverse [] m k 0 (tr x k).reverse [])) =
          some (iterCfg k₀ v₀ (some (.inr 8)) (fun _ ↦ [])
            [] L.reverse [] 0 B 0 (tr x B).reverse []) := by
    intro m; induction m with
    | zero =>
      intro k hkm; obtain rfl : k = B := by omega
      rw [Nat.zero_mul, Nat.zero_add]
      refine stepOne (congrArg some (cfg_ext rfl rfl fun
        | .inl _ => rfl | .inr j => by fin_cases j <;> rfl))
    | succ m ih =>
      intro k hkm
      rcases exists_iterate_trans (hOneIter k m hkm) (ih (k + 1) (by omega)) with ⟨s, hs, h⟩
      exact ⟨s, hs.trans (by rw [Nat.add_one_mul]; omega), h⟩
  have hpClean := iterProg_cleanup k₀ k₁ main v₀ pm inA outA (sampleOpt αΓ)
    L.reverse B (tr x B).reverse
  rw [List.reverse_reverse, List.length_reverse, List.length_reverse] at hpClean
  have hev : ∃ s ≤ pTime.eval W.length,
      (flip bind (TM2.step prog))^[s]
        (some (iterCfg k₀ v₀ (some (.inr 0)) (fun _ ↦ []) W [] [] 0 0 0 [] [])) =
        some (iterCfg k₀ v₀ none (fun _ ↦ []) [] [] [] 0 0 0 [] (tr x B)) := by
    rcases exists_iterate_trans (exists_iterate_trans hp0 (hLoop B 0 (by omega))) hpClean
      with ⟨s, hs, h⟩
    have hmul : B * pIter.eval W.length ≤ W.length * pIter.eval W.length :=
      Nat.mul_le_mul_right _ (by omega)
    have hfin : (tr x B).length ≤ S.eval W.length := hS_mono B le_rfl
    refine ⟨s, hs.trans ?_, h⟩
    simp only [pTime, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C,
      Polynomial.eval_X]; omega
  let instΓ0 : Fintype (iterΓ Mstep.tm.Γ αΓ (.inr 0)) :=
    inferInstanceAs (Fintype ((αΓ ⊕ Unit) ⊕ Bool))
  have hmi : List.map (Equiv.refl ((αΓ ⊕ Unit) ⊕ Bool)).invFun W = W := List.map_id W
  have hmo : List.map (Equiv.refl Bool).invFun (tr x B) =
      tr x B := List.map_id _
  dsimp only [id_eq]; change TM2OutputsInTime _ (List.map _ W) _ _; rw [hmi, hmo]
  exact @outputsInTimeOfExists (IterK Mstep.tm.K) _ _ (.inr 0) (.inr 7)
    (iterΓ Mstep.tm.Γ αΓ) instΓ0 (IterΛ Mstep.tm.Λ) _ (.inr 0)
    (Mstep.tm.σ × IterScratch αΓ (Mstep.tm.Γ k₀)) _ (v₀, none) prog
    W (tr x B) (pTime.eval W.length)
    (iterCfg k₀ v₀ (some (.inr 0)) (fun _ ↦ []) W [] [] 0 0 0 [] [])
    (iterCfg k₀ v₀ none (fun _ ↦ []) [] [] [] 0 0 0 [] (tr x B))
    ⟨rfl, rfl, rfl, fun
      | .inl _, _ => rfl | .inr j, hj => by fin_cases j <;> first | exact (hj rfl).elim | rfl⟩
    ⟨rfl, rfl, rfl, fun
      | .inl _, _ => rfl | .inr j, hj => by fin_cases j <;> first | exact (hj rfl).elim | rfl⟩ hev

end Turing

namespace Computability

private lemma pfst {α β αΓ βΓ : Type} [Finite αΓ] [Finite βΓ]
    {ea : α → List αΓ} {eb : β → List βΓ} :
    ComputableInPolyTime (encodeProdList ea eb) ea Prod.fst := computableInPolyTime_fst ea eb

private lemma psnd {α β αΓ βΓ : Type} [Finite αΓ] [Finite βΓ]
    {ea : α → List αΓ} {eb : β → List βΓ} :
    ComputableInPolyTime (encodeProdList ea eb) eb Prod.snd := computableInPolyTime_snd ea eb

private lemma pconst {α β αΓ βΓ : Type} [Finite αΓ] {ea : α → List αΓ} {eb : β → List βΓ} (b : β) :
    ComputableInPolyTime ea eb (fun _ ↦ b) := computableInPolyTime_const ea eb b

/-! ### Extensionality, re-encoding, Boolean, and conditional combinators -/

/-- Extensionality for `ComputableInPolyTime`. -/
theorem ComputableInPolyTime.of_eq {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {f g : α → β} (hf : ComputableInPolyTime ea eb f) (h : ∀ x, f x = g x) :
    ComputableInPolyTime ea eb g := by have hfg : f = g := funext h; rwa [← hfg]

/-- Re-encoding transfer: if `g : List αΓ → List βΓ` is computable in polynomial time under `id`
and satisfies `eb (f x) = g (ea x)`, then `f` is computable in polynomial time under `(ea, eb)`. -/
theorem ComputableInPolyTime.reencode {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ}
    {f : α → β} {g : List αΓ → List βΓ}
    (hg : ComputableInPolyTime (id : List αΓ → List αΓ) (id : List βΓ → List βΓ) g)
    (heq : ∀ x, eb (f x) = g (ea x)) : ComputableInPolyTime ea eb f := by
  rcases computableInPolyTime_iff.mp hg with ⟨M⟩
  exact computableInPolyTime_iff.mpr
    ⟨{ M with outputsFun := fun a ↦ by simpa [heq a] using M.outputsFun (ea a) }⟩

/-- Every symbolwise `List.filterMap p` between finite alphabets is computable in poly time. -/
theorem computableInPolyTime_filterMap {αΓ βΓ : Type} [Finite αΓ] [Finite βΓ]
    (p : αΓ → Option βΓ) :
    ComputableInPolyTime (id : List αΓ → List αΓ) (id : List βΓ → List βΓ) (List.filterMap p) := by
  let _ := Fintype.ofFinite αΓ; let _ := Fintype.ofFinite βΓ
  exact ⟨Turing.filterMapListComputableInPolyTime αΓ βΓ p⟩

/-- Every symbolwise `List.map g` between finite alphabets is computable in polynomial time. -/
theorem computableInPolyTime_map {αΓ βΓ : Type} [Finite αΓ] [Finite βΓ] (g : αΓ → βΓ) :
    ComputableInPolyTime (id : List αΓ → List αΓ) (id : List βΓ → List βΓ) (List.map g) :=
  (computableInPolyTime_filterMap (some ∘ g)).of_eq fun L ↦ by
    induction L with | nil => rfl | cons _ _ _ => simp

/-- Closure of `ComputableInPolyTime` under Boolean negation. -/
theorem ComputableInPolyTime.not {α αΓ : Type} {ea : α → List αΓ} {f : α → Bool}
    (hf : ComputableInPolyTime ea encodeBool f) :
    ComputableInPolyTime ea encodeBool (fun x ↦ !(f x)) := hf.comp ⟨Turing.notComputableInPolyTime⟩

/-- Closure of `ComputableInPolyTime` under Boolean conjunction. -/
theorem ComputableInPolyTime.and {α αΓ : Type} {ea : α → List αΓ} {f g : α → Bool}
    (hf : ComputableInPolyTime ea encodeBool f) (hg : ComputableInPolyTime ea encodeBool g) :
    ComputableInPolyTime ea encodeBool (fun x ↦ f x && g x) :=
  (hf.prodMk hg).comp ⟨Turing.andComputableInPolyTime⟩

/-- Closure of `ComputableInPolyTime` under Boolean disjunction. -/
theorem ComputableInPolyTime.or {α αΓ : Type} {ea : α → List αΓ} {f g : α → Bool}
    (hf : ComputableInPolyTime ea encodeBool f) (hg : ComputableInPolyTime ea encodeBool g) :
    ComputableInPolyTime ea encodeBool (fun x ↦ f x || g x) :=
  (hf.prodMk hg).comp ⟨Turing.orComputableInPolyTime⟩

/-- Closure of `ComputableInPolyTime` under Boolean equality (`==`). -/
theorem ComputableInPolyTime.beq_bool {α αΓ : Type} {ea : α → List αΓ} {f g : α → Bool}
    (hf : ComputableInPolyTime ea encodeBool f) (hg : ComputableInPolyTime ea encodeBool g) :
    ComputableInPolyTime ea encodeBool (fun x ↦ f x == g x) :=
  (hf.prodMk hg).comp ⟨Turing.binaryBoolComputableInPolyTime (fun a b ↦ a == b)⟩

/-- Closure of `ComputableInPolyTime` under Boolean-guarded conditionals
(`if c x then f x else g x`) into any finite target alphabet `βΓ`. -/
theorem ComputableInPolyTime.ite {α β αΓ βΓ : Type} [Finite βΓ]
    {ea : α → List αΓ} {eb : β → List βΓ} {c : α → Bool} {f g : α → β}
    (hc : ComputableInPolyTime ea encodeBool c) (hf : ComputableInPolyTime ea eb f)
    (hg : ComputableInPolyTime ea eb g) :
    ComputableInPolyTime ea eb (fun x ↦ if c x then f x else g x) := by
  let _ := Fintype.ofFinite βΓ
  rcases computableInPolyTime_iff.mp (hc.prodMk (hf.prodMk hg)) with ⟨Mp⟩
  let Ms := Turing.selectListComputableInPolyTime βΓ
  let Msel : Turing.TM2ComputableInPolyTime (encodeProdList encodeBool (encodeProdList eb eb)) eb
      (fun p : Bool × (β × β) ↦ if p.1 then p.2.1 else p.2.2) :=
    { tm := Ms.tm, inputAlphabet := Ms.inputAlphabet, outputAlphabet := Ms.outputAlphabet,
      time := Ms.time,
      outputsFun := fun ⟨b, y₁, y₂⟩ ↦ by
        have hout := Ms.outputsFun (b, (eb y₁, eb y₂))
        have heq : (if b then eb y₁ else eb y₂) = eb (if b then y₁ else y₂) := by cases b <;> rfl
        rw [heq] at hout; exact hout }
  exact computableInPolyTime_iff.mpr ⟨Mp.comp Msel⟩

/-! ### Cross-encoding `IsNPHard` transfer and `InP`/`InNP` helpers -/

/-- Same-encoding upward transfer of `IsNPHard` along a polynomial-time many-one reduction. -/
theorem IsNPHard.of_manyOneReducible {α αΓ : Type} {ea : α → List αΓ} {L₁ L₂ : Set α}
    (hHard : IsNPHard ea L₁) (hRed : PolyTimeManyOneReducible ea ea L₁ L₂) : IsNPHard ea L₂ :=
  fun L' hL' ↦ (hHard L' hL').trans hRed

/-- Cross-encoding `IsNPHard` transfer along a polynomial-time retract pair `(embed, retract)` and
a polynomial-time many-one reduction `L₁ ≤_m^p L₂`. -/
theorem IsNPHard.of_retract_manyOneReducible
    {α β αΓ βΓ : Type} {ea : α → List αΓ} {eb : β → List βΓ} {L₁ : Set α} {L₂ : Set β}
    (hHard : IsNPHard ea L₁) (hRed : PolyTimeManyOneReducible ea eb L₁ L₂)
    (embed : β → α) (retract : α → β)
    (hembed : ComputableInPolyTime eb ea embed) (hretract : ComputableInPolyTime ea eb retract)
    (hinv : ∀ y, retract (embed y) = y) : IsNPHard eb L₂ := by
  intro L' hL'
  have hNP : InNP ea (retract ⁻¹' L') :=
    InNP.of_manyOneReducible ⟨retract, hretract, fun _ ↦ Iff.rfl⟩ hL'
  have hEmb : PolyTimeManyOneReducible eb ea L' (retract ⁻¹' L') :=
    ⟨embed, hembed, fun y ↦ by simp [hinv y]⟩
  exact hEmb.trans ((hHard (retract ⁻¹' L') hNP).trans hRed)

/-- Subtype-restricted `IsNPHard` transfer along a polynomial-time retraction `retract : α → S`. -/
theorem IsNPHard.of_subset_manyOneReducible
    {α αΓ : Type} [Finite αΓ] {ea : α → List αΓ} {S : Set α} {L₁ : Set α} {L₂ : Set S}
    (hHard : IsNPHard ea L₁) (hRed : PolyTimeManyOneReducible ea (ea ∘ Subtype.val) L₁ L₂)
    (retract : α → S) (hretract : ComputableInPolyTime ea (ea ∘ Subtype.val) retract)
    (hinv : ∀ y : S, retract y.1 = y) : IsNPHard (ea ∘ Subtype.val) L₂ :=
  hHard.of_retract_manyOneReducible hRed Subtype.val retract
    ((computableInPolyTime_id (id : List αΓ → List αΓ)).reencode fun _ ↦ rfl) hretract hinv

/-- Every polynomial-time computable Boolean predicate decides its truth set in `InP`. -/
theorem InP.of_bool_computableInPolyTime {α αΓ : Type} {ea : α → List αΓ}
    (d : α → Bool) (hd : ComputableInPolyTime ea encodeBool d) : InP ea {x : α | d x = true} :=
  ⟨d, fun _ ↦ Iff.rfl, hd⟩

/-- Intersecting a language in `InNP` with a language in `InP` remains in `InNP`. -/
theorem InNP.inter_inP {α αΓ : Type} {ea : α → List αΓ} {L₁ L₂ : Set α}
    (h₁ : InNP ea L₁) (h₂ : InP ea L₂) : InNP ea (L₁ ∩ L₂) := by
  rcases h₁ with ⟨q, V, hVP, hVL⟩; rcases h₂ with ⟨d, hdL, hdP⟩
  rcases computableInPolyTime_iff.mp hdP with ⟨Md⟩
  let _ := Md.tm.Γk₀Fin; let _ : Fintype αΓ := Fintype.ofEquiv _ Md.inputAlphabet
  refine ⟨q, fun p ↦ V p && d p.1, hVP.and (pfst.comp hdP), fun x ↦ ?_⟩
  simp only [Set.mem_inter_iff, hVL x, hdL x, Bool.and_eq_true]
  exact ⟨fun ⟨⟨w, hw, hV⟩, hd⟩ ↦ ⟨w, hw, hV, hd⟩, fun ⟨w, hw, hV, hd⟩ ↦ ⟨⟨w, hw, hV⟩, hd⟩⟩

/-! ### Basic unary arithmetic, comparisons, and `List Bool` primitives -/

/-- Computing encoding length `x ↦ (ea x).length` in unary is polynomial-time computable. -/
theorem computableInPolyTime_length {α αΓ : Type} [Finite αΓ] (ea : α → List αΓ) :
    ComputableInPolyTime ea unaryUnit (fun x ↦ (ea x).length) := by
  let _ := Fintype.ofFinite αΓ; exact ⟨Turing.lengthUnaryComputableInPolyTime ea⟩

/-- Unary addition `(a, b) ↦ a + b` is computable in polynomial time. -/
theorem computableInPolyTime_add_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) unaryUnit (fun p ↦ p.1 + p.2) :=
  ⟨Turing.addUnaryComputableInPolyTime⟩

/-- Unary multiplication `(a, b) ↦ a * b` is computable in polynomial time. -/
theorem computableInPolyTime_mul_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) unaryUnit (fun p ↦ p.1 * p.2) :=
  ⟨Turing.mulUnaryComputableInPolyTime⟩

/-- Unary successor `n ↦ n + 1` is computable in polynomial time. -/
theorem computableInPolyTime_succ_unary : ComputableInPolyTime unaryUnit unaryUnit Nat.succ :=
  (((computableInPolyTime_id unaryUnit).prodMk (pconst 1)).comp
    computableInPolyTime_add_unary).of_eq fun _ ↦ rfl

/-- Evaluating any fixed polynomial `q` at the input length in unary is computable in poly time. -/
theorem computableInPolyTime_evalPoly_unary {α αΓ : Type} [Finite αΓ] (ea : α → List αΓ)
    (q : Polynomial ℕ) : ComputableInPolyTime ea unaryUnit (fun x ↦ q.eval (ea x).length) := by
  let _ := Fintype.ofFinite αΓ; exact ⟨Turing.evalPolyUnary ea q⟩

private lemma replicate_const (b : Bool) :
    ComputableInPolyTime unaryUnit (id : List Bool → List Bool) (fun n ↦ List.replicate n b) :=
  (computableInPolyTime_map (fun _ : Unit ↦ b)).reencode fun n ↦ by simp [unaryUnit]

/-- Unary less-or-equal comparison `(a, b) ↦ decide (a ≤ b)` is computable in polynomial time. -/
theorem computableInPolyTime_le_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) encodeBool
      (fun p ↦ decide (p.1 ≤ p.2)) :=
  (((pfst.comp (replicate_const true)).prodMk psnd).comp
    ⟨Turing.unaryLeCompareComputableInPolyTime⟩).of_eq fun ⟨_, _⟩ ↦ by simp

/-- Unary strict less-than comparison `(a, b) ↦ decide (a < b)` is computable in polynomial time. -/
theorem computableInPolyTime_lt_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) encodeBool
      (fun p ↦ decide (p.1 < p.2)) :=
  (((pfst.comp computableInPolyTime_succ_unary).prodMk psnd).comp
    computableInPolyTime_le_unary).of_eq fun ⟨_, _⟩ ↦ rfl

/-- Unary equality test `(a, b) ↦ decide (a = b)` is computable in polynomial time. -/
theorem computableInPolyTime_eq_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) encodeBool
      (fun p ↦ decide (p.1 = p.2)) := by
  refine (computableInPolyTime_le_unary.and
    ((psnd.prodMk pfst).comp computableInPolyTime_le_unary)).of_eq fun ⟨a, b⟩ ↦ ?_
  by_cases h : a = b
  · simp [h]
  · simp only [Function.comp_apply, decide_eq_false h, Bool.and_eq_false_iff,
      decide_eq_false_iff_not]; omega

/-- Singleton embedding `b ↦ [b]` from `encodeBool` to `id : List Bool → List Bool`. -/
theorem computableInPolyTime_list_encodeBool_to_list :
    ComputableInPolyTime encodeBool (id : List Bool → List Bool) (fun b ↦ [b]) :=
  (computableInPolyTime_id (id : List Bool → List Bool)).reencode fun _ ↦ rfl

/-- List append `(L₁, L₂) ↦ L₁ ++ L₂` on `List Bool` is computable in polynomial time. -/
theorem computableInPolyTime_list_append :
    ComputableInPolyTime (encodeProdList (id : List Bool → List Bool) (id : List Bool → List Bool))
      (id : List Bool → List Bool) (fun p ↦ p.1 ++ p.2) :=
  (computableInPolyTime_map (Sum.elim id id : Bool ⊕ Bool → Bool)).reencode fun ⟨_, _⟩ ↦ by
    simp [encodeProdList_apply, Function.comp_def]

/-- List cons `(b, L) ↦ b :: L` on `Bool × List Bool` is computable in polynomial time. -/
theorem computableInPolyTime_list_cons :
    ComputableInPolyTime (encodeProdList encodeBool (id : List Bool → List Bool))
      (id : List Bool → List Bool) (fun p ↦ p.1 :: p.2) :=
  (computableInPolyTime_map (Sum.elim id id : Bool ⊕ Bool → Bool)).reencode fun ⟨_, _⟩ ↦ by
    simp [encodeProdList_apply, encodeBool, Function.comp_def]

/-- Head-with-default `L ↦ L.headD false` on `List Bool` is computable in polynomial time. -/
theorem computableInPolyTime_list_headD :
    ComputableInPolyTime (id : List Bool → List Bool) encodeBool (fun L ↦ L.headD false) :=
  ⟨Turing.headDBoolComputableInPolyTime⟩

/-- List reversal `List.reverse` on `List Bool` is computable in polynomial time. -/
theorem computableInPolyTime_list_reverse :
    ComputableInPolyTime (id : List Bool → List Bool) (id : List Bool → List Bool) List.reverse :=
  ⟨Turing.reverseBoolComputableInPolyTime⟩

/-- List tail `List.tail` on `List Bool` is computable in polynomial time. -/
theorem computableInPolyTime_list_tail :
    ComputableInPolyTime (id : List Bool → List Bool) (id : List Bool → List Bool) List.tail := by
  have hrt : ComputableInPolyTime (id : List Bool → List Bool) (id : List Bool → List Bool)
      (fun L ↦ L.tail.reverse) := ⟨Turing.revTailBoolComputableInPolyTime⟩
  exact (hrt.comp computableInPolyTime_list_reverse).of_eq fun L ↦ by simp

/-- Replication `(n, b) ↦ List.replicate n b` is computable in polynomial time. -/
theorem computableInPolyTime_list_replicate :
    ComputableInPolyTime (encodeProdList unaryUnit encodeBool) (id : List Bool → List Bool)
      (fun p ↦ List.replicate p.1 p.2) :=
  (ComputableInPolyTime.ite psnd (pfst.comp (replicate_const true))
    (pfst.comp (replicate_const false))).of_eq fun ⟨_, b⟩ ↦ by cases b <;> rfl

/-! ### Bounded unary iteration theorem and high-level corollaries -/

/-- Bounded unary iteration combinator: if `bound`, `init`, and `step` are computable in polynomial
time and every intermediate state `iterUnary step init x j` (`j ≤ bound x`) has length bounded by
`S.eval (ea x).length` for `S : Polynomial ℕ`, then `iterUnary step init x (bound x)` is in FP. -/
theorem ComputableInPolyTime.iterate_unary {α αΓ : Type} {ea : α → List αΓ}
    {bound : α → ℕ} {init : α → List Bool} {step : (α × ℕ) × List Bool → List Bool}
    (hbound : ComputableInPolyTime ea unaryUnit bound)
    (hinit : ComputableInPolyTime ea (id : List Bool → List Bool) init)
    (hstep : ComputableInPolyTime
      (encodeProdList (encodeProdList ea unaryUnit) (id : List Bool → List Bool))
      (id : List Bool → List Bool) step)
    (S : Polynomial ℕ)
    (hS : ∀ x j, j ≤ bound x → (iterUnary step init x j).length ≤ S.eval (ea x).length) :
    ComputableInPolyTime ea (id : List Bool → List Bool)
      (fun x ↦ iterUnary step init x (bound x)) := by
  rcases computableInPolyTime_iff.mp hbound with ⟨Mb⟩
  rcases computableInPolyTime_iff.mp hstep with ⟨Mstep⟩
  let _ := Mb.tm.Γk₀Fin; let _ : Fintype αΓ := Fintype.ofEquiv _ Mb.inputAlphabet
  let ea' : α → List ((αΓ ⊕ Unit) ⊕ Bool) := fun x ↦
    encodeProdList (encodeProdList ea unaryUnit) (id : List Bool → List Bool) ((x, bound x), init x)
  have hprep : ComputableInPolyTime ea ea' id := by
    rcases computableInPolyTime_iff.mp
      (((computableInPolyTime_id ea).prodMk hbound).prodMk hinit) with ⟨Mp⟩
    exact computableInPolyTime_iff.mpr ⟨{ Mp with outputsFun := fun a ↦ Mp.outputsFun a }⟩
  exact hprep.comp ⟨Turing.iterCoreComputableInPolyTime bound init Mstep S hS⟩

/-- Bounded existential quantification over `0, ..., bound x - 1` is computable in poly time. -/
theorem ComputableInPolyTime.exists_lt {α αΓ : Type} {ea : α → List αΓ}
    {bound : α → ℕ} {P : α × ℕ → Bool}
    (hbound : ComputableInPolyTime ea unaryUnit bound)
    (hP : ComputableInPolyTime (encodeProdList ea unaryUnit) encodeBool P) :
    ComputableInPolyTime ea encodeBool (fun x ↦ (List.range (bound x)).any (fun i ↦ P (x, i))) := by
  rcases computableInPolyTime_iff.mp hbound with ⟨Mb⟩
  let _ := Mb.tm.Γk₀Fin; let _ : Fintype αΓ := Fintype.ofEquiv _ Mb.inputAlphabet
  let step : (α × ℕ) × List Bool → List Bool := fun p ↦ [p.2.headD false || P p.1]
  have hinv : ∀ x k, iterUnary step (fun _ ↦ [false]) x k =
      [(List.range k).any (fun i ↦ P (x, i))] := fun x k ↦ by
    induction k with
    | zero => rfl
    | succ k ih => rw [iterUnary_succ, ih]; simp [step, List.range_succ]
  have hiter := hbound.iterate_unary (pconst [false]) (step := step)
    (((psnd.comp computableInPolyTime_list_headD).or (pfst.comp hP)).comp
      computableInPolyTime_list_encodeBool_to_list)
    (Polynomial.C 1) fun x j _ ↦ by rw [hinv x j]; simp
  exact (hiter.comp computableInPolyTime_list_headD).of_eq fun x ↦ by
    dsimp only [Function.comp_apply]; rw [hinv x (bound x)]; rfl

/-- Bounded universal quantification over `0, ..., bound x - 1` is computable in polynomial time. -/
theorem ComputableInPolyTime.forall_lt {α αΓ : Type} {ea : α → List αΓ}
    {bound : α → ℕ} {P : α × ℕ → Bool}
    (hbound : ComputableInPolyTime ea unaryUnit bound)
    (hP : ComputableInPolyTime (encodeProdList ea unaryUnit) encodeBool P) :
    ComputableInPolyTime ea encodeBool (fun x ↦ (List.range (bound x)).all (fun i ↦ P (x, i))) :=
  (hbound.exists_lt hP.not).not.of_eq fun x ↦ by
    induction bound x with | zero => rfl | succ k ih => simp [List.range_succ, ih]

/-- Bounded counting `((List.range (bound x)).filter (fun i ↦ P (x, i))).length` in unary. -/
theorem ComputableInPolyTime.count_lt {α αΓ : Type} {ea : α → List αΓ}
    {bound : α → ℕ} {P : α × ℕ → Bool}
    (hbound : ComputableInPolyTime ea unaryUnit bound)
    (hP : ComputableInPolyTime (encodeProdList ea unaryUnit) encodeBool P) :
    ComputableInPolyTime ea unaryUnit
      (fun x ↦ ((List.range (bound x)).filter (fun i ↦ P (x, i))).length) := by
  rcases computableInPolyTime_iff.mp hbound with ⟨Mb⟩
  let _ := Mb.tm.Γk₀Fin; let _ : Fintype αΓ := Fintype.ofEquiv _ Mb.inputAlphabet
  let step : (α × ℕ) × List Bool → List Bool := fun p ↦ if P p.1 then true :: p.2 else p.2
  have hinv : ∀ x k, (iterUnary step (fun _ ↦ []) x k).length =
      ((List.range k).filter (fun i ↦ P (x, i))).length := fun x k ↦ by
    induction k with
    | zero => rfl
    | succ k ih =>
      rw [iterUnary_succ]; cases h : P (x, k) <;> simp [step, h, ih, List.range_succ]
  rcases hbound.exists_output_length_poly with ⟨B, hB⟩
  have hiter := hbound.iterate_unary (pconst []) (step := step)
    (ComputableInPolyTime.ite (pfst.comp hP)
      (((pconst true).prodMk psnd).comp computableInPolyTime_list_cons) psnd) B fun x j hj ↦ by
    rw [hinv x j]; exact (List.length_filter_le _ _).trans (by
      simp only [List.length_range]; exact hj.trans (by simpa [length_unaryUnit] using hB x))
  exact (hiter.comp (computableInPolyTime_length (id : List Bool → List Bool))).of_eq
    fun x ↦ hinv x (bound x)

/-- Building a Boolean list `(List.range (bound x)).map (fun i ↦ f (x, i))` in poly time. -/
theorem ComputableInPolyTime.build_bool_list {α αΓ : Type} {ea : α → List αΓ}
    {bound : α → ℕ} {f : α × ℕ → Bool}
    (hbound : ComputableInPolyTime ea unaryUnit bound)
    (hf : ComputableInPolyTime (encodeProdList ea unaryUnit) encodeBool f) :
    ComputableInPolyTime ea (id : List Bool → List Bool)
      (fun x ↦ (List.range (bound x)).map (fun i ↦ f (x, i))) := by
  rcases computableInPolyTime_iff.mp hbound with ⟨Mb⟩
  let _ := Mb.tm.Γk₀Fin; let _ : Fintype αΓ := Fintype.ofEquiv _ Mb.inputAlphabet
  let step : (α × ℕ) × List Bool → List Bool := fun p ↦ f p.1 :: p.2
  have hinv : ∀ x k, iterUnary step (fun _ ↦ []) x k =
      ((List.range k).map (fun i ↦ f (x, i))).reverse := fun x k ↦ by
    induction k with
    | zero => rfl
    | succ k ih => rw [iterUnary_succ, ih]; simp [step, List.range_succ]
  rcases hbound.exists_output_length_poly with ⟨B, hB⟩
  have hiter := hbound.iterate_unary (pconst []) (step := step)
    (((pfst.comp hf).prodMk psnd).comp computableInPolyTime_list_cons) B fun x j hj ↦ by
    rw [hinv x j]; simp only [List.length_reverse, List.length_map, List.length_range]
    exact hj.trans (by simpa [length_unaryUnit] using hB x)
  exact (hiter.comp computableInPolyTime_list_reverse).of_eq fun x ↦ by
    dsimp only [Function.comp_apply]; rw [hinv x (bound x), List.reverse_reverse]

/-- Building `(List.range (bound x)).flatMap (fun i ↦ f (x, i))` in polynomial time (chunk lengths
are automatically polynomially bounded by `hf.exists_output_length_poly`). -/
theorem ComputableInPolyTime.build_flatMap_bool {α αΓ : Type} {ea : α → List αΓ}
    {bound : α → ℕ} {f : α × ℕ → List Bool}
    (hbound : ComputableInPolyTime ea unaryUnit bound)
    (hf : ComputableInPolyTime (encodeProdList ea unaryUnit) (id : List Bool → List Bool) f) :
    ComputableInPolyTime ea (id : List Bool → List Bool)
      (fun x ↦ (List.range (bound x)).flatMap (fun i ↦ f (x, i))) := by
  rcases computableInPolyTime_iff.mp hbound with ⟨Mb⟩
  let _ := Mb.tm.Γk₀Fin; let _ : Fintype αΓ := Fintype.ofEquiv _ Mb.inputAlphabet
  let step : (α × ℕ) × List Bool → List Bool := fun p ↦ p.2 ++ f p.1
  have hinv : ∀ x k, iterUnary step (fun _ ↦ []) x k =
      (List.range k).flatMap (fun i ↦ f (x, i)) := fun x k ↦ by
    induction k with
    | zero => rfl
    | succ k ih => rw [iterUnary_succ, ih]; simp [step, List.range_succ]
  rcases hbound.exists_output_length_poly with ⟨Bb, hBb⟩
  rcases hf.exists_output_length_poly with ⟨Bf, hBf⟩
  let C : Polynomial ℕ := Bf.comp (Polynomial.X + Bb)
  have hlen : ∀ x j, j ≤ bound x →
      ((List.range j).flatMap (fun i ↦ f (x, i))).length ≤ j * C.eval (ea x).length := fun x j ↦ by
    induction j with
    | zero => intro _; simp
    | succ j ih =>
      intro hj; simp only [List.range_succ, List.flatMap_append, List.flatMap_cons,
        List.flatMap_nil, List.append_nil, List.length_append]
      have h1 := ih (by omega)
      have hbf := hBf (x, j); simp only [id_eq, length_encodeProdList, length_unaryUnit] at hbf
      have hbi : j ≤ Bb.eval (ea x).length :=
        (by omega : j ≤ bound x).trans (by simpa [length_unaryUnit] using hBb x)
      have h2 : (f (x, j)).length ≤ C.eval (ea x).length := hbf.trans (by
        simp only [C, Polynomial.eval_comp, Polynomial.eval_add, Polynomial.eval_X]
        exact Bf.monotone_eval_nat (by omega))
      rw [Nat.add_one_mul]; omega
  exact (hbound.iterate_unary (pconst []) (step := step)
    ((psnd.prodMk (pfst.comp hf)).comp computableInPolyTime_list_append) (Bb * C) fun x j hj ↦ by
      rw [hinv x j, Polynomial.eval_mul]
      exact (hlen x j hj).trans (Nat.mul_le_mul_right _
        (hj.trans (by simpa [length_unaryUnit] using hBb x)))).of_eq fun x ↦ hinv x (bound x)

/-! ### Derived `List Bool` (`getD`, `set`) and unary arithmetic (`sub`, `div`, `mod`, `isqrt`) -/

/-- Unary truncated subtraction `(a, b) ↦ a - b` is computable in polynomial time. -/
theorem computableInPolyTime_sub_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) unaryUnit (fun p ↦ p.1 - p.2) := by
  let enc := encodeProdList unaryUnit unaryUnit
  let init : ℕ × ℕ → List Bool := fun p ↦ List.replicate p.1 true
  let step : ((ℕ × ℕ) × ℕ) × List Bool → List Bool := fun p ↦ p.2.tail
  have hinv : ∀ p k, iterUnary step init p k = List.replicate (p.1 - k) true := fun ⟨a, _⟩ k ↦ by
    induction k with
    | zero => simp [init]
    | succ k ih =>
      rw [iterUnary_succ, ih]; dsimp only [step]
      cases h : a - k with
      | zero => simp [show a - (k + 1) = 0 by omega]
      | succ m => simp [show a - (k + 1) = m by omega, List.replicate_succ]
  have hiter := psnd.iterate_unary (ea := enc) (init := init) (step := step)
    (pfst.comp (replicate_const true)) (psnd.comp computableInPolyTime_list_tail) Polynomial.X
    fun ⟨a, b⟩ j _ ↦ by
      rw [hinv (a, b) j]; simp only [enc, List.length_replicate, Polynomial.eval_X,
        length_encodeProdList, length_unaryUnit]; omega
  exact (hiter.comp (computableInPolyTime_length (id : List Bool → List Bool))).of_eq
    fun ⟨a, b⟩ ↦ by dsimp only [Function.comp_apply]; rw [hinv (a, b) b]; simp

/-- Indexed read `(L, i) ↦ L.getD i false` on `List Bool × ℕ` is computable in polynomial time. -/
theorem computableInPolyTime_list_getD :
    ComputableInPolyTime (encodeProdList (id : List Bool → List Bool) unaryUnit) encodeBool
      (fun p ↦ p.1.getD p.2 false) := by
  let enc := encodeProdList (id : List Bool → List Bool) unaryUnit
  let step : ((List Bool × ℕ) × ℕ) × List Bool → List Bool := fun p ↦ p.2.tail
  have htail_drop : ∀ (k : ℕ) (L : List Bool), (L.drop k).tail = L.drop (k + 1) := fun k ↦ by
    induction k with
    | zero => intro L; cases L <;> rfl
    | succ _ ih => intro L; cases L with | nil => rfl | cons _ xs => exact ih xs
  have hinv : ∀ p k, iterUnary step Prod.fst p k = p.1.drop k := fun ⟨L, _⟩ k ↦ by
    induction k with | zero => rfl | succ k ih => rw [iterUnary_succ, ih]; exact htail_drop k L
  have hdrop_head : ∀ (k : ℕ) (L : List Bool), (L.drop k).headD false = L.getD k false := fun k ↦ by
    induction k with
    | zero => intro L; cases L <;> rfl
    | succ _ ih => intro L; cases L with | nil => rfl | cons _ xs => exact ih xs
  have hiter := psnd.iterate_unary (ea := enc) (step := step) pfst
    (psnd.comp computableInPolyTime_list_tail) Polynomial.X fun ⟨L, i⟩ j _ ↦ by
      rw [hinv (L, i) j]; simp only [enc, List.length_drop, Polynomial.eval_X,
        length_encodeProdList, id_eq, length_unaryUnit]; omega
  exact (hiter.comp computableInPolyTime_list_headD).of_eq fun ⟨L, i⟩ ↦ by
    dsimp only [Function.comp_apply]; rw [hinv (L, i) i]; exact hdrop_head i L

/-- Indexed write `((L, i), b) ↦ L.set i b` on `(List Bool × ℕ) × Bool` is computable in poly
time. -/
theorem computableInPolyTime_list_set :
    ComputableInPolyTime
      (encodeProdList (encodeProdList (id : List Bool → List Bool) unaryUnit) encodeBool)
      (id : List Bool → List Bool) (fun p ↦ p.1.1.set p.1.2 p.2) := by
  let enc0 := encodeProdList (encodeProdList (id : List Bool → List Bool) unaryUnit) encodeBool
  have hbound : ComputableInPolyTime enc0 unaryUnit
      (fun p : (List Bool × ℕ) × Bool ↦ p.1.1.length) :=
    (pfst.comp pfst).comp (computableInPolyTime_length (id : List Bool → List Bool))
  have hf : ComputableInPolyTime (encodeProdList enc0 unaryUnit) encodeBool
      (fun q : ((List Bool × ℕ) × Bool) × ℕ ↦
        if decide (q.2 = q.1.1.2) then q.1.2 else q.1.1.1.getD q.2 false) :=
    ComputableInPolyTime.ite
      ((psnd.prodMk ((pfst.comp pfst).comp psnd)).comp computableInPolyTime_eq_unary)
      (pfst.comp psnd)
      ((((pfst.comp pfst).comp pfst).prodMk psnd).comp computableInPolyTime_list_getD)
  refine (hbound.build_bool_list hf).of_eq fun ⟨⟨L, i⟩, b⟩ ↦ ?_
  refine List.ext_getElem (by simp) fun j h _ ↦ ?_
  simp only [List.length_map, List.length_range] at h
  simp only [List.getElem_map, List.getElem_range, List.getElem_set]
  by_cases hji : j = i
  · subst hji; simp
  · simp [hji, show i ≠ j from Ne.symm hji, List.getElem?_eq_getElem h]

private lemma count_range_lt_eq (n k : ℕ) (hkn : k ≤ n) :
    ((List.range n).filter (fun i ↦ decide (i < k))).length = k := by
  induction n with
  | zero => simp [show k = 0 by omega]
  | succ n ih =>
    by_cases h : k ≤ n
    · simp only [List.range_succ, List.filter_append, List.length_append, List.filter_cons,
        List.filter_nil, show decide (n < k) = false by simp; omega]; simpa using ih h
    · obtain rfl : k = n + 1 := by omega
      rw [List.filter_eq_self.mpr fun i hi ↦ by simp only [List.mem_range] at hi; simp [hi],
        List.length_range]

/-- Unary integer division `(a, b) ↦ a / b` (with Lean's totalized `a / 0 = 0`) in poly time. -/
theorem computableInPolyTime_div_unary :
    ComputableInPolyTime (encodeProdList unaryUnit unaryUnit) unaryUnit (fun p ↦ p.1 / p.2) := by
  let enc := encodeProdList (encodeProdList unaryUnit unaryUnit) unaryUnit
  have ha : ComputableInPolyTime enc unaryUnit (fun q : (ℕ × ℕ) × ℕ ↦ q.1.1) := pfst.comp pfst
  have hb : ComputableInPolyTime enc unaryUnit (fun q : (ℕ × ℕ) × ℕ ↦ q.1.2) := pfst.comp psnd
  have hpos : ComputableInPolyTime enc encodeBool (fun q : (ℕ × ℕ) × ℕ ↦ decide (0 < q.1.2)) :=
    ((pconst 0).prodMk hb).comp computableInPolyTime_lt_unary
  have hle : ComputableInPolyTime enc encodeBool
      (fun q : (ℕ × ℕ) × ℕ ↦ decide ((q.2 + 1) * q.1.2 ≤ q.1.1)) :=
    ((((psnd.comp computableInPolyTime_succ_unary).prodMk hb).comp
      computableInPolyTime_mul_unary).prodMk ha).comp computableInPolyTime_le_unary
  refine (pfst.count_lt (hpos.and hle)).of_eq fun ⟨a, b⟩ ↦ ?_
  by_cases hb0 : b = 0
  · subst hb0; simp
  · have hbp : 0 < b := Nat.pos_of_ne_zero hb0
    have hpred : (fun i ↦ decide (0 < b) && decide ((i + 1) * b ≤ a)) =
        (fun i ↦ decide (i < a / b)) := funext fun i ↦ by
      simp only [hbp, decide_true, Bool.true_and, decide_eq_decide]
      exact ⟨fun h ↦ by have := (Nat.le_div_iff_mul_le hbp).mpr h; omega,
        fun h ↦ (Nat.le_div_iff_mul_le hbp).mp (by omega)⟩
    rw [hpred]; exact count_range_lt_eq a (a / b) (Nat.div_le_self a b)


end Computability

end

section









/-! # Bounded recognition by laminar differences

For the Left to Solve 1-Dollo problem. Based on the extension principle in
biology PR 340 (zxcipo753) and parallel elimination in desk note 4911
(darbybailey). Main results are Dollo.extension_iff, Dollo.core_restriction
and Dollo.recognition. This file uses finite families of supports throughout.
The second part connects this criterion to the parent-pointer model in PR 69.
The final theorem is Dollo.matrix_recognition. No TM2 bound is asserted. -/

namespace Dollo

abbrev Family (α : Type*) := Set (Set α)

def Cross {α : Type*} (D S : Set α) : Prop :=
  (D ∩ S).Nonempty ∧ (D \ S).Nonempty ∧ (S \ D).Nonempty

def Lam {α : Type*} (C : Family α) : Prop :=
  ∀ ⦃A⦄, A ∈ C → ∀ ⦃B⦄, B ∈ C → ¬ Cross A B

def Shows {α : Type*} (C : Family α) (S : Set α) : Prop :=
  ∃ A ∈ C, ∃ B ∈ C, B ⊆ A ∧ A \ B = S

def Displays {α : Type*} (C F : Family α) : Prop :=
  ∀ ⦃S⦄, S ∈ F → Shows C S

def Feasible {α : Type*} (F H : Family α) : Prop :=
  ∃ C, Lam C ∧ H ⊆ C ∧ Displays C F

def Closed {α : Type*} (F H : Family α) : Prop :=
  ∀ ⦃D⦄, D ∈ H → ∀ ⦃S⦄, S ∈ F → Cross D S → D ∪ S ∈ H ∧ D \ S ∈ H

def closure {α : Type*} (F H : Family α) : Family α :=
  {D | ∀ C, H ⊆ C → Closed F C → D ∈ C}

def Separates {α : Type*} (F : Family α) (W : Set α) : Prop :=
  ∀ ⦃T⦄, T ∈ F → (T ∩ W).Nonempty → T ⊆ W

def component {α : Type*} (F : Family α) (S : Set α) : Set α :=
  {x | ∀ W, S ⊆ W → Separates F W → x ∈ W}

end Dollo

namespace Dollo

/-- A crossing clade fixes *both* event sets of a displayed support. -/
theorem forced_pair {α : Type*} {C : Family α} {A : Set α} {B : Set α} {D : Set α} {S : Set α} (hLam : Lam C) (hD : D ∈ C) (hA : A ∈ C) (hB : B ∈ C)
    (hS : A \ B = S) (hCross : Cross D S) :
    A = D ∪ S ∧ B = D \ S := by
  subst S
  obtain ⟨⟨x, hxD, hxA, hxB⟩, ⟨y, hyD, hy⟩, ⟨z, ⟨hzA, _⟩, hzD⟩⟩ := hCross
  have hDA : D ⊆ A := by
    intro w hw
    by_contra hn
    exact hLam hD hA ⟨⟨x, hxD, hxA⟩, ⟨w, hw, hn⟩, ⟨z, hzA, hzD⟩⟩
  have hyB : y ∈ B := by
    by_contra hn
    exact hy ⟨hDA hyD, hn⟩
  have hBD : B ⊆ D := by
    intro w hw
    by_contra hn
    exact hLam hD hB ⟨⟨y, hyD, hyB⟩, ⟨x, hxD, hxB⟩, ⟨w, hw, hn⟩⟩
  constructor
  · apply Set.Subset.antisymm
    · intro w hw
      by_cases hb : w ∈ B
      · exact Or.inl (hBD hb)
      · exact Or.inr ⟨hw, hb⟩
    · intro w hw
      exact hw.elim (fun hd => hDA hd) (fun hs => hs.1)
  · apply Set.Subset.antisymm
    · intro w hw
      exact ⟨hBD hw, fun hs => hs.2 hw⟩
    · intro w hw
      by_contra hn
      exact hw.2 ⟨hDA hw.1, hn⟩

theorem displays_closed {α : Type*} {F : Family α} {C : Family α} (hLam : Lam C) (hDis : Displays C F) : Closed F C := by
  intro D hD S hS hCross
  obtain ⟨A, hA, B, hB, _, hEq⟩ := hDis hS
  obtain ⟨eA, eB⟩ := forced_pair hLam hD hA hB hEq hCross
  exact ⟨eA ▸ hA, eB ▸ hB⟩

theorem sub_closure {α : Type*} (F H : Family α) : H ⊆ closure F H := by
  intro D hD C hH _
  exact hH hD

theorem closed_closure {α : Type*} (F H : Family α) : Closed F (closure F H) := by
  intro D hD S hS hCross
  constructor
  · intro C hH hC
    exact (hC (hD C hH hC) hS hCross).1
  · intro C hH hC
    exact (hC (hD C hH hC) hS hCross).2

theorem closure_le {α : Type*} {F : Family α} {H : Family α} {C : Family α} (hH : H ⊆ C) (hC : Closed F C) : closure F H ⊆ C :=
  fun _ hD => hD C hH hC

theorem closure_mono {α : Type*} {F G H K : Family α} (hf : F ⊆ G) (hh : H ⊆ K) :
    closure F H ⊆ closure G K := by
  apply closure_le (hh.trans (sub_closure G K))
  intro D hD S hS
  exact closed_closure G K hD (hf hS)

theorem lam_closure {α : Type*} {F : Family α} {H : Family α} (h : Feasible F H) : Lam (closure F H) := by
  obtain ⟨C, hLam, hH, hDis⟩ := h
  have hsub := closure_le hH (displays_closed hLam hDis)
  intro A hA B hB
  exact hLam (hsub hA) (hsub hB)

end Dollo

namespace Dollo

/- Collapse D to one representative r to build the exterior hierarchy.
   Use the original hierarchy restricted to D for the interior. -/
open Classical in
noncomputable def collapse {α : Type*} (D : Set α) (r : α) (x : α) : α := if x ∈ D then r else x

def graft {α : Type*} (C : Family α) (D : Set α) (r : α) : Family α :=
  {X | X = D ∨ (∃ A ∈ C, X = A ∩ D) ∨ (∃ A ∈ C, X = collapse D r ⁻¹' A)}

private theorem cross_flip {α : Type*} {D : Set α} {S : Set α} (h : Cross D S) : Cross S D :=
  ⟨by rw [Set.inter_comm]; exact h.1, h.2.2, h.2.1⟩

private theorem no_cross_of_sub {α : Type*} {D : Set α} {S : Set α} (h : D ⊆ S) : ¬ Cross D S :=
  fun ⟨_, ⟨_, hx, hnx⟩, _⟩ => hnx (h hx)

private theorem mixed {α : Type*} {D : Set α} {r : α} {A B : Set α} (hA : A ⊆ D) :
    ¬ Cross A (collapse D r ⁻¹' B) := by
  rintro ⟨⟨x, hx, hb⟩, ⟨y, hy, hc⟩, _⟩
  simp only [Set.mem_preimage, collapse, if_pos (hA hx), if_pos (hA hy)] at hb hc
  exact hc hb

theorem lam_graft {α : Type*} {C : Family α} (h : Lam C) (D : Set α) (r : α) : Lam (graft C D r) := by
  rintro X (rfl | ⟨A, ha, rfl⟩ | ⟨A, ha, rfl⟩) Y
    (rfl | ⟨B, hb, rfl⟩ | ⟨B, hb, rfl⟩) hc
  · exact no_cross_of_sub (Set.Subset.rfl) hc
  · exact no_cross_of_sub Set.inter_subset_right (cross_flip hc)
  · exact mixed Set.Subset.rfl hc
  · exact no_cross_of_sub Set.inter_subset_right hc
  · apply h ha hb
    rcases hc with ⟨⟨x, ⟨xa, _⟩, xb, _⟩, ⟨y, ⟨ya, yd⟩, yb⟩, ⟨z, ⟨zb, zd⟩, za⟩⟩
    exact ⟨⟨x, xa, xb⟩, ⟨y, ya, fun b => yb ⟨b, yd⟩⟩, ⟨z, zb, fun a => za ⟨a, zd⟩⟩⟩
  · exact mixed Set.inter_subset_right hc
  · exact mixed Set.Subset.rfl (cross_flip hc)
  · exact mixed Set.inter_subset_right (cross_flip hc)
  · apply h ha hb
    rcases hc with ⟨⟨x, hx⟩, ⟨y, hy⟩, ⟨z, hz⟩⟩
    exact ⟨⟨collapse D r x, hx⟩, ⟨collapse D r y, hy⟩, ⟨collapse D r z, hz⟩⟩

private theorem compatible_cases {α : Type*} {D : Set α} {S : Set α} {r : α} (hr : r ∈ D) (h : ¬ Cross D S) :
    S ⊆ D ∨ collapse D r ⁻¹' S = S := by
  classical
  by_cases hs : S ⊆ D
  · exact Or.inl hs
  right
  obtain ⟨z, hzs, hzd⟩ := Set.not_subset.mp hs
  ext x
  by_cases hx : x ∈ D
  · simp only [Set.mem_preimage, collapse, if_pos hx]
    exact ⟨fun a => Classical.byContradiction fun b => h ⟨⟨r, hr, a⟩, ⟨x, hx, b⟩, ⟨z, hzs, hzd⟩⟩,
           fun a => Classical.byContradiction fun b => h ⟨⟨x, hx, a⟩, ⟨r, hr, b⟩, ⟨z, hzs, hzd⟩⟩⟩
  · simp [collapse, hx]

theorem mem_graft {α : Type*} {C : Family α} {D : Set α} {S : Set α} {r : α} (hr : r ∈ D) (hs : S ∈ C) (h : ¬ Cross D S) :
    S ∈ graft C D r := by
  rcases compatible_cases hr h with a | a
  · exact Or.inr (Or.inl ⟨S, hs, (Set.inter_eq_self_of_subset_left a).symm⟩)
  · exact Or.inr (Or.inr ⟨S, hs, a.symm⟩)

theorem shows_graft {α : Type*} {C : Family α} {D : Set α} {S : Set α} {r : α} (hr : r ∈ D) (hs : Shows C S) (h : ¬ Cross D S) :
    Shows (graft C D r) S := by
  obtain ⟨A, ha, B, hb, hba, he⟩ := hs
  rcases compatible_cases hr h with a | a
  · refine ⟨A ∩ D, Or.inr (Or.inl ⟨A, ha, rfl⟩),
      B ∩ D, Or.inr (Or.inl ⟨B, hb, rfl⟩), fun _ hx => ⟨hba hx.1, hx.2⟩, ?_⟩
    rw [← he] at a ⊢
    ext x
    exact ⟨fun ⟨⟨xa, xd⟩, xn⟩ => ⟨xa, fun xb => xn ⟨xb, xd⟩⟩,
           fun hx => ⟨⟨hx.1, a hx⟩, fun b => hx.2 b.1⟩⟩
  · refine ⟨_, Or.inr (Or.inr ⟨A, ha, rfl⟩), _, Or.inr (Or.inr ⟨B, hb, rfl⟩),
      Set.preimage_mono hba, ?_⟩
    rw [← he] at a ⊢
    exact a

/-- While adding D, only require supports compatible with every new clade.
    This lets us postpone all crossing supports until the very end. -/
theorem impose {α : Type*} {F : Family α} {H : Family α} (hl : Lam H) (fin : H.Finite)
    (ok : ∀ ⦃D⦄, D ∈ H → ∀ ⦃S⦄, S ∈ F → ¬ Cross D S)
    (hf : Feasible F ∅) : Feasible F H := by
  induction H, fin using Set.Finite.induction_on with
  | empty => exact hf
  | @insert D H _ _ ih =>
    obtain ⟨C, hc, hh, hd⟩ := ih (fun _ ha _ hb => hl (Or.inr ha) (Or.inr hb))
      (fun _ ha => ok (Or.inr ha))
    by_cases he : D.Nonempty
    · obtain ⟨r, hr⟩ := he
      refine ⟨graft C D r, lam_graft hc D r, ?_, fun _ hs =>
        shows_graft hr (hd hs) (ok (Set.mem_insert D H) hs)⟩
      rintro A (rfl | ha)
      · exact Or.inl rfl
      · exact mem_graft hr (hh ha) (hl (Set.mem_insert D H) (Or.inr ha))
    · have no : ∀ S, ¬ Cross D S := fun _ h => he (h.1.mono Set.inter_subset_left)
      refine ⟨insert D C, ?_, Set.insert_subset_insert hh, ?_⟩
      · rintro A (rfl | ha) B (rfl | hb) h
        · exact no _ h
        · exact no _ h
        · exact no _ (cross_flip h)
        · exact hc ha hb h
      · intro S hs
        obtain ⟨A, ha, B, hb, sub, eq⟩ := hd hs
        exact ⟨A, Or.inr ha, B, Or.inr hb, sub, eq⟩

theorem extend_closed {α : Type*} {F : Family α} {H : Family α} (hl : Lam H) (fin : H.Finite) (cl : Closed F H)
    (hf : Feasible F ∅) : Feasible F H := by
  let G := {S ∈ F | ∀ D ∈ H, ¬ Cross D S}
  have hg : Feasible G ∅ := by
    obtain ⟨C, hc, he, hd⟩ := hf
    exact ⟨C, hc, he, fun _ hs => hd hs.1⟩
  obtain ⟨C, hc, he, hd⟩ := impose hl fin (fun _ h _ hs => hs.2 _ h) hg
  refine ⟨C, hc, he, ?_⟩
  intro S hs
  by_cases h : ∃ D ∈ H, Cross D S
  · obtain ⟨D, hD, cr⟩ := h
    obtain ⟨ha, hb⟩ := cl hD hs cr
    refine ⟨_, he ha, _, he hb, fun _ hx => Or.inl hx.1, ?_⟩
    ext x
    simp only [Set.mem_sdiff, Set.mem_union]
    tauto
  · exact hd (show S ∈ G from ⟨hs, fun D hD c => h ⟨D, hD, c⟩⟩)

/-- The forced-clade extension criterion, for finite row types. -/
theorem extension_iff {α : Type*} [Finite α] (F H : Family α) :
    Feasible F H ↔ Feasible F ∅ ∧ Lam (closure F H) := by
  constructor
  · intro h
    refine ⟨?_, lam_closure h⟩
    obtain ⟨C, hc, _, hd⟩ := h
    exact ⟨C, hc, Set.empty_subset _, hd⟩
  · rintro ⟨h, hl⟩
    obtain ⟨C, hc, hh, hd⟩ :=
      extend_closed hl (Set.toFinite _) (closed_closure _ _) h
    exact ⟨C, hc, (sub_closure _ _).trans hh, hd⟩

end Dollo

namespace Dollo

/-- Apply every crossing rule once, using only clades already present in Q. -/
def step {α : Type*} (F Q : Family α) : Family α :=
  Q ∪ {T | ∃ D ∈ Q, ∃ S ∈ F, Cross D S ∧ (T = D ∪ S ∨ T = D \ S)}

/-- Parallel rounds of the crossing rules, starting at the required clades H. -/
def rounds {α : Type*} (F H : Family α) : ℕ → Family α
  | 0 => H
  | t + 1 => step F (rounds F H t)

theorem sub_step {α : Type*} (F Q : Family α) : Q ⊆ step F Q :=
  fun _ h => Or.inl h

theorem sub_rounds {α : Type*} (F H : Family α) (t : ℕ) : H ⊆ rounds F H t := by
  induction t with
  | zero => exact Set.Subset.rfl
  | succ t ih => exact ih.trans (sub_step _ _)

theorem rounds_le_closure {α : Type*} (F H : Family α) (t : ℕ) : rounds F H t ⊆ closure F H := by
  induction t with
  | zero => exact fun _ h _ hH _ => hH h
  | succ t ih =>
    intro T hT C hH hC
    rcases hT with h | ⟨D, hD, S, hS, hX, heq⟩
    · exact ih h C hH hC
    have hp := hC (ih hD C hH hC) hS hX
    rcases heq with rfl | rfl
    · exact hp.1
    · exact hp.2

theorem closed_of_step_sub {α : Type*} {F Q : Family α} (h : step F Q ⊆ Q) : Closed F Q := by
  intro D hD S hS hX
  exact ⟨h (Or.inr ⟨D, hD, S, hS, hX, Or.inl rfl⟩),
         h (Or.inr ⟨D, hD, S, hS, hX, Or.inr rfl⟩)⟩

section

/-- Two intersecting clades in a laminar family coincide if their sizes agree. -/
theorem lam_eq_of_card_eq {α : Type*} [Finite α] {Q : Family α} (h : Lam Q) {A B : Set α}
    (ha : A ∈ Q) (hb : B ∈ Q) (hi : (A ∩ B).Nonempty)
    (he : Nat.card A = Nat.card B) : A = B := by
  by_cases hs : A ⊆ B
  · exact B.toFinite.eq_of_subset_of_card_le hs he.ge
  have ht : B ⊆ A := by
    by_contra hn
    exact h ha hb ⟨hi, Set.not_subset.mp hs, Set.not_subset.mp hn⟩
  exact (A.toFinite.eq_of_subset_of_card_le ht he.le).symm

/-- Encode a nonempty clade by a chosen element and its size minus one.
The empty clade gets a separate code, even when the ground set is empty. -/
theorem lam_card_le {α : Type*} [Finite α] {Q : Family α} (h : Lam Q) :
    Nat.card Q ≤ Nat.card α ^ 2 + 1 := by
  classical
  have pos (A : Set α) (ha : A.Nonempty) : 0 < Nat.card A :=
    Finite.card_pos_iff.mpr ⟨⟨ha.choose, ha.choose_spec⟩⟩
  have bound (A : Set α) (ha : A.Nonempty) : Nat.card A - 1 < Nat.card α := by
    have h₁ := pos A ha
    have h₂ : Nat.card A ≤ Nat.card α := Finite.card_subtype_le (fun x => x ∈ A)
    omega
  let code : Q → Option (α × Fin (Nat.card α)) := fun A =>
    if ha : A.val.Nonempty then some (ha.choose, ⟨Nat.card A.val - 1, bound A.val ha⟩)
    else none
  have hinj : Function.Injective code := by
    intro A B heq
    apply Subtype.ext
    dsimp only [code] at heq
    by_cases ha : A.val.Nonempty
    · rw [dif_pos ha] at heq
      by_cases hb : B.val.Nonempty
      · rw [dif_pos hb] at heq
        have hx : ha.choose = hb.choose := congrArg Prod.fst (Option.some.inj heq)
        have hr : Nat.card A.val - 1 = Nat.card B.val - 1 :=
          congrArg (fun p : α × Fin (Nat.card α) => p.2.val) (Option.some.inj heq)
        apply lam_eq_of_card_eq h A.property B.property
        · exact ⟨ha.choose, ha.choose_spec, hx.symm ▸ hb.choose_spec⟩
        · have h₁ := pos _ ha
          have h₂ := pos _ hb
          omega
      · rw [dif_neg hb] at heq
        contradiction
    · rw [dif_neg ha] at heq
      by_cases hb : B.val.Nonempty
      · rw [dif_pos hb] at heq
        contradiction
      · rw [Set.not_nonempty_iff_eq_empty.mp ha, Set.not_nonempty_iff_eq_empty.mp hb]
  simpa only [Finite.card_option, Nat.card_prod, Nat.card_fin, pow_two]
    using Nat.card_le_card_of_injective code hinj

/-- Every non-stationary round adds at least one new clade. -/
theorem rounds_card_or_eq {α : Type*} [Finite α] (F H : Family α) (t : ℕ) :
    Nat.card H + t ≤ Nat.card (rounds F H t) ∨ rounds F H t = closure F H := by
  induction t with
  | zero => exact Or.inl (le_refl _)
  | succ t ih =>
    have hinc : rounds F H t ⊆ rounds F H (t + 1) := sub_step _ _
    have hupper := rounds_le_closure F H (t + 1)
    rcases ih with hsize | heq
    · by_cases hback : rounds F H (t + 1) ⊆ rounds F H t
      · right
        apply Set.Subset.antisymm hupper
        intro A hA
        exact hinc (hA _ (sub_rounds F H t) (closed_of_step_sub hback))
      · left
        have hlt : Nat.card (rounds F H t) < Nat.card (rounds F H (t + 1)) :=
          (rounds F H (t + 1)).toFinite.card_lt_card ⟨hinc, hback⟩
        omega
    · right
      exact Set.Subset.antisymm hupper (heq ▸ hinc)

/-- If the family still passes the laminarity test at the cap, it is the full closure. -/
theorem rounds_eq_closure {α : Type*} [Finite α] {F H : Family α} (h : Lam (rounds F H (Nat.card α ^ 2 + 2))) :
    rounds F H (Nat.card α ^ 2 + 2) = closure F H := by
  rcases rounds_card_or_eq F H (Nat.card α ^ 2 + 2) with hsize | heq
  · have hbound := lam_card_le h
    omega
  · exact heq

/-- The parallel test is exact, including for an empty input or ground set. -/
theorem lam_rounds_iff {α : Type*} [Finite α] (F H : Family α) :
    Lam (rounds F H (Nat.card α ^ 2 + 2)) ↔ Lam (closure F H) := by
  constructor
  · intro h
    rw [← rounds_eq_closure h]
    exact h
  · intro h A hA B hB
    exact h (rounds_le_closure _ _ _ hA) (rounds_le_closure _ _ _ hB)

end
end Dollo

namespace Dollo

/-- Restriction to a row subset, retaining the empty set when it occurs. -/
def trace {α : Type*} (Y : Set α) (F : Family α) : Family α := (fun S => S ∩ Y) '' F

theorem trace_mono {α : Type*} {F G : Family α} (Y : Set α) (hf : F ⊆ G) :
    trace Y F ⊆ trace Y G := by
  rintro _ ⟨S, hs, rfl⟩
  exact ⟨S, hf hs, rfl⟩

private theorem cross_of_trace {α : Type*} {A B Y : Set α} :
    Cross (A ∩ Y) (B ∩ Y) → Cross A B := by
  rintro ⟨⟨x, xa, xb⟩, ⟨y, ya, yn⟩, ⟨z, zb, zn⟩⟩
  exact ⟨⟨x, xa.1, xb.1⟩, ⟨y, ya.1, fun yb => yn ⟨yb, ya.2⟩⟩,
    ⟨z, zb.1, fun za => zn ⟨za, zb.2⟩⟩⟩

private theorem trace_diff {α : Type*} (A B Y : Set α) :
    (A \ B) ∩ Y = (A ∩ Y) \ (B ∩ Y) := by
  ext
  simp only [Set.mem_inter_iff, Set.mem_sdiff]
  tauto

theorem lam_trace {α : Type*} {C : Family α} (Y : Set α) (hc : Lam C) : Lam (trace Y C) := by
  rintro _ ⟨A, ha, rfl⟩ _ ⟨B, hb, rfl⟩ h
  exact hc ha hb (cross_of_trace h)

theorem closed_trace {α : Type*} {F C : Family α} (Y : Set α) (hc : Closed F C) :
    Closed (trace Y F) (trace Y C) := by
  rintro _ ⟨A, ha, rfl⟩ _ ⟨B, hb, rfl⟩ h
  obtain ⟨hu, hd⟩ := hc ha hb (cross_of_trace h)
  refine ⟨⟨A ∪ B, hu, ?_⟩, ⟨A \ B, hd, trace_diff A B Y⟩⟩
  ext
  simp only [Set.mem_inter_iff, Set.mem_union]
  tauto

theorem shows_trace {α : Type*} {C : Family α} {S : Set α} (Y : Set α) (hs : Shows C S) :
    Shows (trace Y C) (S ∩ Y) := by
  obtain ⟨A, ha, B, hb, hba, rfl⟩ := hs
  exact ⟨A ∩ Y, ⟨A, ha, rfl⟩, B ∩ Y, ⟨B, hb, rfl⟩,
    fun _ hx => ⟨hba hx.1, hx.2⟩, (trace_diff A B Y).symm⟩

end Dollo

namespace Dollo

theorem sub_component {α : Type*} (F : Family α) (S : Set α) : S ⊆ component F S :=
  fun _ hx _ hs _ => hs hx

theorem sep_component {α : Type*} (F : Family α) (S : Set α) : Separates F (component F S) := by
  rintro T ht ⟨x, hxt, hxc⟩ y hyt W hs hw
  exact hw ht ⟨x, hxt, hxc W hs hw⟩ hyt

/-- Split every clade along the cut, without introducing any crossing. -/
private def sliced {α : Type*} (C : Family α) (W : Set α) : Family α :=
  {X | ∃ A ∈ C, X = A ∩ W ∨ X = A \ W}

private theorem sliced_lam {α : Type*} {C : Family α} (hc : Lam C) (W : Set α) :
    Lam (sliced C W) := by
  rintro _ ⟨A, ha, rfl | rfl⟩ _ ⟨B, hb, rfl | rfl⟩
    ⟨⟨x, ⟨xa, xw⟩, xb, xw'⟩, ⟨y, ⟨ya, yw⟩, yn⟩, ⟨z, ⟨zb, zw⟩, zn⟩⟩
  · exact hc ha hb ⟨⟨x, xa, xb⟩, ⟨y, ya, fun yb => yn ⟨yb, yw⟩⟩,
      ⟨z, zb, fun za => zn ⟨za, zw⟩⟩⟩
  · exact xw' xw
  · exact xw xw'
  · exact hc ha hb ⟨⟨x, xa, xb⟩, ⟨y, ya, fun yb => yn ⟨yb, yw⟩⟩,
      ⟨z, zb, fun za => zn ⟨za, zw⟩⟩⟩

private theorem sliced_displays {α : Type*} {C F : Family α} {W : Set α}
    (hd : Displays C F) (hw : Separates F W) : Displays (sliced C W) F := by
  intro T ht
  obtain ⟨A, ha, B, hb, hba, rfl⟩ := hd ht
  by_cases hm : ((A \ B) ∩ W).Nonempty
  · refine ⟨A ∩ W, ⟨A, ha, Or.inl rfl⟩, B ∩ W, ⟨B, hb, Or.inl rfl⟩,
      fun _ hx => ⟨hba hx.1, hx.2⟩, ?_⟩
    exact Set.Subset.antisymm
      (fun _ hx => ⟨hx.1.1, fun xb => hx.2 ⟨xb, hx.1.2⟩⟩)
      (fun _ hx => ⟨⟨hx.1, hw ht hm hx⟩, fun xb => hx.2 xb.1⟩)
  · refine ⟨A \ W, ⟨A, ha, Or.inr rfl⟩, B \ W, ⟨B, hb, Or.inr rfl⟩,
      fun _ hx => ⟨hba hx.1, hx.2⟩, ?_⟩
    exact Set.Subset.antisymm
      (fun _ hx => ⟨hx.1.1, fun xb => hx.2 ⟨xb, hx.1.2⟩⟩)
      (fun x hx => ⟨⟨hx.1, fun xw => hm ⟨x, hx, xw⟩⟩, fun xb => hx.2 xb.1⟩)

/-- A maximal gain among columns inside a separated region covers its entire
    support component. Slicing the witness realizes the two prescribed clades. -/
theorem exists_first_in {α : Type*} [Finite α] {F : Family α} {V : Set α} (hv : Separates F V)
    (hne : ∃ S ∈ F, S ⊆ V) (h : Feasible F ∅) :
    ∃ S ∈ F, S ⊆ V ∧ Feasible F {component F S, component F S \ S} := by
  obtain ⟨C, hc, _, hd⟩ := h
  let gains : Family α := {A | A ∈ C ∧ ∃ B ∈ C, B ⊆ A ∧ A \ B ∈ F ∧ A \ B ⊆ V}
  have has : gains.Nonempty := by
    obtain ⟨S, hs, hsv⟩ := hne
    obtain ⟨A, ha, B, hb, hba, rfl⟩ := hd hs
    exact ⟨A, ha, B, hb, hba, hs, hsv⟩
  obtain ⟨A, ⟨ha, B, hb, hba, hs, hsv⟩, hmax⟩ := gains.toFinite.exists_maximal has
  have sep : Separates F (A ∩ V) := by
    rintro T ht ⟨x, xt, xa, xv⟩
    have htv := hv ht ⟨x, xt, xv⟩
    obtain ⟨U, hu, L, hl, hlu, rfl⟩ := hd ht
    have hsub : U ⊆ A := by
      by_contra hn
      obtain ⟨y, yu, yna⟩ := Set.not_subset.mp hn
      have hau : A ⊆ U := by
        intro z za
        by_contra znu
        exact hc ha hu ⟨⟨x, xa, xt.1⟩, ⟨z, za, znu⟩, ⟨y, yu, yna⟩⟩
      exact hn (hmax (show U ∈ gains from ⟨hu, L, hl, hlu, ht, htv⟩) hau)
    exact fun _ hy => ⟨hsub hy.1, htv hy⟩
  let W := component F (A \ B)
  have hwa : W ⊆ A := fun _ hx =>
    (hx (A ∩ V) (fun _ hy => ⟨hy.1, hsv hy⟩) sep).1
  have hw : W = A ∩ W := Set.Subset.antisymm (fun _ hx => ⟨hwa hx, hx⟩) (fun _ hx => hx.2)
  have hloss : W \ (A \ B) = B ∩ W := by
    apply Set.Subset.antisymm
    · intro x hx
      exact ⟨Classical.byContradiction (fun xb => hx.2 ⟨hwa hx.1, xb⟩), hx.1⟩
    · exact fun _ hx => ⟨hx.2, fun hy => hy.2 hx.1⟩
  refine ⟨A \ B, hs, hsv, sliced C W, sliced_lam hc W, ?_,
    sliced_displays hd (sep_component F _)⟩
  rintro X (rfl | h)
  · exact ⟨A, ha, Or.inl hw⟩
  · obtain rfl := Set.mem_singleton_iff.mp h
    exact ⟨B, hb, Or.inl hloss⟩

theorem exists_first {α : Type*} [Finite α] {F : Family α} (hne : F.Nonempty) (h : Feasible F ∅) :
    ∃ S ∈ F, Feasible F {component F S, component F S \ S} := by
  obtain ⟨T, ht⟩ := hne
  obtain ⟨S, hs, _, hf⟩ := exists_first_in (V := Set.univ) (fun _ _ _ => Set.subset_univ _)
    ⟨T, ht, Set.subset_univ T⟩ h
  exact ⟨S, hs, hf⟩

end Dollo

namespace Dollo

/-- Add all rows on supports touching the current region. -/
def grow {α : Type*} (F : Family α) (S : Set α) : Set α :=
  S ∪ {x | ∃ T ∈ F, (T ∩ S).Nonempty ∧ x ∈ T}

def reach {α : Type*} (F : Family α) (S : Set α) : ℕ → Set α
  | 0 => S
  | t + 1 => grow F (reach F S t)

private theorem reach_bounds {α : Type*} (F : Family α) (S : Set α) (t : ℕ) :
    S ⊆ reach F S t ∧ reach F S t ⊆ component F S := by
  induction t with
  | zero => exact ⟨Set.Subset.rfl, fun _ hx _ hs _ => hs hx⟩
  | succ t ih =>
    refine ⟨fun _ hx => Or.inl (ih.1 hx), ?_⟩
    intro x hx W hs hw
    rcases hx with h | ⟨T, ht, ⟨y, yt, yr⟩, xt⟩
    · exact ih.2 h W hs hw
    · exact hw ht ⟨y, yt, ih.2 yr W hs hw⟩ xt

/-- Until the component is reached each round adds at least one row. -/
private theorem reach_lower {α : Type*} [Finite α] (F : Family α) (S : Set α) (t : ℕ)
    (hn : ¬ component F S ⊆ reach F S t) : Nat.card S + t ≤ Nat.card (reach F S t) := by
  induction t with
  | zero => exact le_refl _
  | succ t ih =>
    have hinc : reach F S t ⊆ reach F S (t + 1) := fun _ hx => Or.inl hx
    have hprev := ih (fun h => hn (h.trans hinc))
    have hback : ¬ reach F S (t + 1) ⊆ reach F S t := by
      intro hb
      have hsep : Separates F (reach F S t) :=
        fun T ht hm x hx => hb (Or.inr ⟨T, ht, hm, hx⟩)
      exact hn (fun _ hx => hinc (hx _ (reach_bounds F S t).1 hsep))
    have hlt := (reach F S (t + 1)).toFinite.card_lt_card ⟨hinc, hback⟩
    omega

theorem reach_eq {α : Type*} [Finite α] (F : Family α) (S : Set α) :
    reach F S (Nat.card α) = component F S := by
  have hu := (reach_bounds F S (Nat.card α)).2
  apply Set.Subset.antisymm hu
  by_contra hn
  have hlo := reach_lower F S (Nat.card α) hn
  have hlt := (component F S).toFinite.card_lt_card ⟨hu, hn⟩
  have hb : Nat.card (component F S) ≤ Nat.card α :=
    Finite.card_subtype_le (fun x => x ∈ component F S)
  omega

end Dollo

namespace Dollo

/-- Repeat one simultaneous round of deletions exactly k times. -/
def peel {α : Type*} (p : Family α → Family α) (F : Family α) : ℕ → Family α
  | 0 => F
  | k + 1 => p (peel p F k)


theorem peel_sub {α : Type*} {p : Family α → Family α} (shrink : ∀ F, p F ⊆ F) (F : Family α) (k : ℕ) :
    peel p F k ⊆ F := by
  induction k with
  | zero => exact Set.Subset.rfl
  | succ k ih => exact (shrink _).trans ih

/-- A round either reaches a fixed point or strictly decreases the family size. -/
theorem peel_stable {α : Type*} {p : Family α → Family α} [Finite α] (shrink : ∀ F, p F ⊆ F) (F : Family α) :
    p (peel p F (Nat.card F)) = peel p F (Nat.card F) := by
  have drop (G : Family α) (h : p G ≠ G) : Nat.card (p G) < Nat.card G :=
    G.toFinite.card_lt_card ⟨shrink G, fun hs => h (Set.Subset.antisymm (shrink G) hs)⟩
  have bound (k : ℕ) (hne : p (peel p F k) ≠ peel p F k) :
      k + Nat.card (p (peel p F k)) < Nat.card F := by
    induction k with
    | zero => simpa only [peel, Nat.zero_add] using drop _ hne
    | succ k ih =>
      have hprev : p (peel p F k) ≠ peel p F k := fun heq => hne (congrArg p heq)
      have h₁ := ih hprev
      have h₂ : Nat.card (p (peel p F (k + 1))) < Nat.card (p (peel p F k)) :=
        drop _ hne
      omega
  by_contra hn
  have := bound _ hn
  omega

/-- Monotonicity keeps every fixed subfamily throughout the iteration. -/
theorem peel_greatest {α : Type*} {p : Family α → Family α} {F G : Family α} (mono : Monotone p) (hg : G ⊆ F)
    (fix : p G = G) (k : ℕ) : G ⊆ peel p F k := by
  induction k with
  | zero => exact hg
  | succ k ih =>
    have h : p G ⊆ p (peel p F k) := mono ih
    rw [fix] at h
    exact h

end Dollo

namespace Dollo

/-- A separate, bounded crossing test for each support. -/
def Pass {α : Type*} (F : Family α) (S : Set α) : Prop :=
  Lam (rounds F {component F S, component F S \ S} (Nat.card α ^ 2 + 2))

/-- Retain precisely the supports whose individual test failed. -/
def keep {α : Type*} (F : Family α) : Family α := {S ∈ F | ¬ Pass F S}

theorem keep_sub {α : Type*} (F : Family α) : keep F ⊆ F := fun _ h => h.1

theorem closed_sub {α : Type*} {F : Family α} {G : Family α} {C : Family α} (h : Closed F C) (sub : G ⊆ F) : Closed G C :=
  fun _ hd _ hs => h hd (sub hs)


theorem pass_iff {α : Type*} {F : Family α} {S : Set α} [Finite α] :
    Pass F S ↔ ∃ C, Lam C ∧ Closed F C ∧ component F S ∈ C ∧ component F S \ S ∈ C := by
  unfold Pass
  rw [lam_rounds_iff]
  constructor
  · intro h
    exact ⟨_, h, closed_closure _ _, sub_closure _ _ (Or.inl rfl),
      sub_closure _ _ (Or.inr rfl)⟩
  · rintro ⟨C, hc, cl, hw, hl⟩
    have sub : ({component F S, component F S \ S} : Family α) ⊆ C :=
      Set.insert_subset hw (Set.singleton_subset_iff.mpr hl)
    have t := closure_le sub cl
    exact fun _ ha _ hb => hc (t ha) (t hb)

theorem pass_shows {α : Type*} {F : Family α} {S : Set α} [Finite α] (h : Pass F S) : ∃ C, Lam C ∧ Closed F C ∧ Shows C S := by
  obtain ⟨C, hc, cl, hw, hl⟩ := pass_iff.mp h
  refine ⟨C, hc, cl, _, hw, _, hl, fun _ hx => hx.1, ?_⟩
  ext x
  have hsub : x ∈ S → x ∈ component F S := fun a => sub_component _ _ a
  simp only [Set.mem_sdiff]
  tauto

theorem pass_of_sub {α : Type*} {F : Family α} {G : Family α} {S : Set α} [Finite α] (h : Pass F S) (sub : G ⊆ F) : Pass G S := by
  obtain ⟨C, hc, cl, hw, hl⟩ := pass_iff.mp h
  let V := component G S
  have vw : V ⊆ component F S :=
    fun _ hx => hx _ (sub_component F S) (fun _ ht => sep_component F S (sub ht))
  have cut : Closed G (trace V C) := by
    intro D hd T ht cr
    by_cases hv : (T ∩ V).Nonempty
    · have e := Set.inter_eq_self_of_subset_left (sep_component G S ht hv)
      exact closed_trace V (closed_sub cl sub) hd ⟨T, ht, e⟩ cr
    · obtain ⟨x, xd, xt⟩ := cr.1
      obtain ⟨A, _, rfl⟩ := hd
      exact (hv ⟨x, xt, xd.2⟩).elim
  apply pass_iff.mpr
  refine ⟨_, lam_trace V hc, cut, ⟨_, hw, Set.inter_eq_self_of_subset_right vw⟩,
    ⟨_, hl, ?_⟩⟩
  ext x
  exact ⟨fun h => ⟨h.2, h.1.2⟩, fun h => ⟨⟨vw h.1, h.2⟩, h.1⟩⟩

theorem keep_mono {α : Type*} [Finite α] : Monotone (@keep α) := by
  intro G F sub S hs
  exact ⟨sub hs.1, fun ok => hs.2 (pass_of_sub ok sub)⟩

theorem feasible_sub {α : Type*} {F : Family α} {G : Family α} (h : Feasible F ∅) (sub : G ⊆ F) : Feasible G ∅ := by
  obtain ⟨C, hc, he, hd⟩ := h
  exact ⟨C, hc, he, fun _ hs => hd (sub hs)⟩

/-- Restore a single support, enforcing only its own hierarchy. -/
theorem restore {α : Type*} {G : Family α} {C : Family α} {S : Set α} [Finite α] (h : Feasible G ∅) (hc : Lam C) (cl : Closed G C)
    (hs : Shows C S) : Feasible (insert S G) ∅ := by
  obtain ⟨A, ha, B, hb, hba, e⟩ := hs
  obtain ⟨T, ht, sub, hd⟩ := extend_closed hc C.toFinite cl h
  refine ⟨T, ht, Set.empty_subset _, ?_⟩
  rintro X (rfl | hx)
  · exact ⟨A, sub ha, B, sub hb, hba, e⟩
  · exact hd hx

/-- Restore one entire batch, including after arbitrary row and support restrictions. -/
theorem restore_batch {α : Type*} {F : Family α} {J : Family α} {K : Family α} [Finite α] (Y : Set α) (sub : J ⊆ F) (sub' : K ⊆ F)
    (ok : ∀ S ∈ K, Pass F S) (h : Feasible (trace Y J) ∅) :
    Feasible (trace Y (K ∪ J)) ∅ := by
  induction K, K.toFinite using Set.Finite.induction_on with
  | empty => simpa using h
  | @insert S K _ _ ih =>
    have ks := (Set.insert_subset_iff.mp sub').2
    have g := ih ks (fun T ht => ok T (Or.inr ht))
    obtain ⟨C, hc, cl, hs⟩ := pass_shows (ok S (Or.inl rfl))
    have cg := closed_trace Y (closed_sub cl (Set.union_subset ks sub))
    rw [Set.insert_union, trace, Set.image_insert_eq]
    exact restore g (lam_trace Y hc) cg (shows_trace Y hs)

theorem batch_iff {α : Type*} [Finite α] (F : Family α) (Y : Set α) (J : Family α) :
    Feasible (trace Y (J ∩ F)) ∅ ↔ Feasible (trace Y (J ∩ keep F)) ∅ := by
  constructor
  · intro h
    exact feasible_sub h (trace_mono Y (fun _ hs => ⟨hs.1, hs.2.1⟩))
  intro h
  let K := {S ∈ J ∩ F | Pass F S}
  have e : J ∩ F = K ∪ (J ∩ keep F) := by
    ext x
    simp only [Set.mem_inter_iff, K, Set.mem_ofPred_eq, Set.mem_union, keep]
    tauto
  rw [e]
  exact restore_batch Y (fun _ hs => hs.2.1) (fun _ hs => hs.1.2) (fun _ hs => hs.2) h

/-- The residual family after a bounded number of parallel sweeps. -/
def core {α : Type*} (F : Family α) : Family α := peel keep F (Nat.card F)

theorem core_sub {α : Type*} (F : Family α) : core F ⊆ F := peel_sub keep_sub F _
theorem core_stable {α : Type*} [Finite α] (F : Family α) : keep (core F) = core F := peel_stable keep_sub F

theorem core_greatest {α : Type*} {F : Family α} {G : Family α} [Finite α] (sub : G ⊆ F) (fix : keep G = G) : G ⊆ core F :=
  peel_greatest keep_mono sub fix _

theorem core_restriction {α : Type*} [Finite α] (F : Family α) (Y : Set α) (J : Family α) :
    Feasible (trace Y (J ∩ F)) ∅ ↔ Feasible (trace Y (J ∩ core F)) ∅ := by
  unfold core
  generalize Nat.card F = k
  induction k with
  | zero => rfl
  | succ k ih => exact ih.trans (batch_iff _ Y J)

theorem core_iff {α : Type*} [Finite α] (F : Family α) : Feasible F ∅ ↔ Feasible (core F) ∅ := by
  simpa [trace] using core_restriction F Set.univ Set.univ

theorem recognition {α : Type*} [Finite α] (F : Family α) : Feasible F ∅ ↔ core F = ∅ := by
  rw [core_iff]
  constructor
  · intro h
    by_contra hn
    obtain ⟨S, hs, good⟩ := exists_first (Set.nonempty_iff_ne_empty.mpr hn) h
    have hk : S ∈ keep (core F) := (core_stable F).symm ▸ hs
    exact hk.2 ((lam_rounds_iff _ _).mpr (lam_closure good))
  · intro e
    rw [e]
    exact ⟨∅, fun _ h => h.elim, Set.Subset.rfl, fun _ h => h.elim⟩

/-- Early rejection is exact. Each positive prefix is small even if continued
    expansion after a rejection would generate a large nonlaminar family. -/
theorem pass_prefixes {α : Type*} [Finite α] (F : Family α) (S : Set α) :
    Pass F S ↔ ∀ i ≤ Nat.card α ^ 2 + 2,
      let Q := rounds F {component F S, component F S \ S} i
      Lam Q ∧ Nat.card Q ≤ Nat.card α ^ 2 + 1 := by
  constructor
  · intro h i _
    have hl : Lam (rounds F {component F S, component F S \ S} i) := by
      have cl := (lam_rounds_iff _ _).mp h
      exact fun _ ha _ hb => cl (rounds_le_closure _ _ i ha) (rounds_le_closure _ _ i hb)
    exact ⟨hl, lam_card_le hl⟩
  · intro h
    exact (h _ le_rfl).1

/-- Delete any sub-batch of the passing columns. The final core is unchanged. -/
theorem core_same {α : Type*} {F : Family α} {G : Family α} [Finite α] (low : keep F ⊆ G) (high : G ⊆ F) : core G = core F := by
  apply Set.Subset.antisymm
  · exact core_greatest ((core_sub G).trans high) (core_stable G)
  · have h : core F ⊆ keep F := by
      have t : keep (core F) ⊆ keep F := keep_mono (core_sub F)
      rwa [core_stable] at t
    exact core_greatest (h.trans low) (core_stable F)

end Dollo

/- Definitions from mt211211's PR 69, lefttosolve-bio/left-to-solve-biology. -/


namespace Dollo

def columns {α : Type} {n : ℕ} (M : α → Fin n → Bool) : Family α :=
  Set.range (fun c => {x | M x c = true})

def Gain {V : Type} {n : ℕ} (p : V → V) (r : V) (l : V → Fin n → Bool) (c : Fin n) (v : V) : Prop :=
  v ≠ r ∧ l (p v) c = false ∧ l v c = true

def Loss {V : Type} {n : ℕ} (p : V → V) (r : V) (l : V → Fin n → Bool) (c : Fin n) (v : V) : Prop :=
  v ≠ r ∧ l (p v) c = true ∧ l v c = false

def Leaf {V : Type} (p : V → V) (r v : V) : Prop := ∀ w, w ≠ r → p w ≠ v

structure TreeOK {V : Type} {n : ℕ} (rows : List (List Bool)) (p : V → V) (r : V)
    (l : V → Fin n → Bool) (rank : V → ℕ) : Prop where
  less : ∀ v, v ≠ r → rank (p v) < rank v
  zero : ∀ c, l r c = false
  gain : ∀ c, ∃! v, Gain p r l c v
  loss : ∀ c v w, Loss p r l c v → Loss p r l c w → v = w
  realize : ∀ a ∈ rows, ∃ v, Leaf p r v ∧ List.ofFn (l v) = a
  cover : ∀ v, Leaf p r v → List.ofFn (l v) ∈ rows

structure Hierarchy (α : Type) where
  H : Family α
  whole : Set.univ ∈ H
  sing : ∀ x, ({x} : Set α) ∈ H
  nonempty : ∀ X : H, X.val.Nonempty
  up : H → H
  top : up ⟨Set.univ, whole⟩ = ⟨Set.univ, whole⟩
  strict : ∀ X : H, X.val ≠ Set.univ → X.val ⊂ (up X).val
  least : ∀ X Y : H, X.val ⊂ Y.val → (up X).val ⊆ Y.val
  terminal : ∀ X : H, (∀ Y : H, Y.val ≠ Set.univ → up Y ≠ X) ↔ ∃ x, X.val = {x}

end Dollo

namespace Dollo
namespace FromTree

/-- Reflexive descent along non-root edges. The root has no incoming edge. -/
inductive Anc {N : ℕ} (p : Fin (N+1) → Fin (N+1)) (a : Fin (N+1)) : Fin (N+1) → Prop where
  | here : Anc p a a
  | down {x} : x ≠ 0 → Anc p a (p x) → Anc p a x

theorem anc_trans {N : ℕ} {p : Fin (N+1) → Fin (N+1)} {a b x} (hab : Anc p a b) (hbx : Anc p b x) : Anc p a x := by
  induction hbx with
  | here => exact hab
  | down hx _ ih => exact .down hx ih

theorem comparable {N : ℕ} {p : Fin (N+1) → Fin (N+1)} {a b x} (ha : Anc p a x) (hb : Anc p b x) :
    Anc p a b ∨ Anc p b a := by
  induction ha with
  | here => exact Or.inr hb
  | down hx hp ih =>
    cases hb with
    | here => exact Or.inl (.down hx hp)
    | down _ hb => exact ih hb

theorem anc_le {N : ℕ} {p : Fin (N+1) → Fin (N+1)} (hp : ∀ x, x ≠ 0 → p x < x) {a b} (hab : Anc p a b) : a ≤ b := by
  induction hab with
  | here => exact le_rfl
  | down hx _ ih => exact ih.trans (hp _ hx).le


def clade {α : Type} {N : ℕ} (p : Fin (N+1) → Fin (N+1)) (v : α → Fin (N+1)) (a : Fin (N+1)) : Set α := {x | Anc p a (v x)}

def family {α : Type} {N : ℕ} (p : Fin (N+1) → Fin (N+1)) (v : α → Fin (N+1)) : Family α := insert ∅ (Set.range (clade p v))

theorem lam_family {α : Type} {N : ℕ} (p : Fin (N+1) → Fin (N+1)) (v : α → Fin (N+1)) : Lam (family p v) := by
  rintro A hA B hB ⟨⟨x, xa, xb⟩, ⟨y, ya, yb⟩, ⟨z, zb, za⟩⟩
  rcases hA with rfl | ⟨a, rfl⟩
  · exact xa.elim
  rcases hB with rfl | ⟨b, rfl⟩
  · exact xb.elim
  rcases comparable xa xb with hab | hba
  · exact za (anc_trans hab zb)
  · exact yb (anc_trans hba ya)



/-- Every true state lies below the unique gain. -/
theorem below_gain {N : ℕ} {p : Fin (N+1) → Fin (N+1)} {n : ℕ} {l : Fin (N+1) → Fin n → Bool} {c : Fin n} {g : Fin (N+1)} (hp : ∀ x, x ≠ 0 → p x < x) (hzero : l 0 c = false)
    (hg : ∀ x, Gain p 0 l c x → x = g) (x : Fin (N+1)) (hx : l x c = true) :
    Anc p g x := by
  induction x using WellFoundedLT.induction with
  | ind x ih =>
    have hn : x ≠ 0 := by
      rintro rfl
      exact Bool.false_ne_true (hzero.symm.trans hx)
    by_cases h : l (p x) c = true
    · exact .down hn (ih _ (hp x hn) h)
    · rw [hg x ⟨hn, Bool.eq_false_of_not_eq_true h, hx⟩]
      exact .here

/-- A false state below the gain must already have passed through a loss. -/
theorem has_loss {N : ℕ} {p : Fin (N+1) → Fin (N+1)} {n : ℕ} {l : Fin (N+1) → Fin n → Bool} {c : Fin n} {g : Fin (N+1)} (hg : Gain p 0 l c g) {x} (h : Anc p g x) (hx : l x c = false) :
    ∃ b, Loss p 0 l c b ∧ Anc p b x := by
  induction h with
  | here => exact (Bool.false_ne_true (hx.symm.trans hg.2.2)).elim
  | @down x hn _ ih =>
    by_cases h : l (p x) c = true
    · exact ⟨x, ⟨hn, h, hx⟩, .here⟩
    · obtain ⟨b, hb, ha⟩ := ih (Bool.eq_false_of_not_eq_true h)
      exact ⟨b, hb, .down hn ha⟩

/-- There is no second gain after a loss. -/
theorem below_loss {N : ℕ} {p : Fin (N+1) → Fin (N+1)} {n : ℕ} {l : Fin (N+1) → Fin n → Bool} {c : Fin n} {g : Fin (N+1)} (hp : ∀ x, x ≠ 0 → p x < x) (hzero : l 0 c = false)
    (hg : ∀ x, Gain p 0 l c x → x = g) {b x} (hb : Loss p 0 l c b) (ha : Anc p b x) :
    Anc p g x ∧ l x c = false := by
  have hgb := below_gain hp hzero hg (p b) hb.2.1
  have hlt : g < b := lt_of_le_of_lt (anc_le hp hgb) (hp b hb.1)
  refine ⟨anc_trans (.down hb.1 hgb) ha, ?_⟩
  induction ha with
  | here => exact hb.2.2
  | @down x hn hprev ih =>
    apply Bool.eq_false_of_not_eq_true
    intro hx
    have hxg := hg x ⟨hn, ih, hx⟩
    have hxgt : g < x := lt_of_lt_of_le hlt (anc_le hp (.down hn hprev))
    exact hxgt.ne hxg.symm

/-- The union of the clades of loss events is either a single clade or empty. -/
theorem loss_clade {α : Type} {N : ℕ} {p : Fin (N+1) → Fin (N+1)} {n : ℕ} {l : Fin (N+1) → Fin n → Bool} {c : Fin n} (v : α → Fin (N+1)) (hl : ∀ a b, Loss p 0 l c a → Loss p 0 l c b → a = b) :
    {x | ∃ b, Loss p 0 l c b ∧ Anc p b (v x)} ∈ family p v := by
  by_cases h : ∃ b, Loss p 0 l c b
  · obtain ⟨b, hb⟩ := h
    refine Or.inr ⟨b, ?_⟩
    ext x
    constructor
    · exact fun h => ⟨b, hb, h⟩
    · rintro ⟨a, ha, hx⟩
      exact hl a b ha hb ▸ hx
  · left
    apply Set.eq_empty_of_forall_notMem
    rintro x ⟨b, hb, _⟩
    exact h ⟨b, hb⟩

end FromTree
open FromTree

/-- Any sample of vertices of a valid parent-pointer phylogeny admits one
laminar display, even when the sampling map repeats vertices or omits leaves. -/
theorem from_tree {α : Type} {n N : ℕ} {rows : List (List Bool)}
    {p : Fin (N+1) → Fin (N+1)} {l : Fin (N+1) → Fin n → Bool}
    (ht : Bio.Dollo1.IsPhylogeny n rows p l) (v : α → Fin (N+1)) :
    Feasible (columns (fun x => l (v x))) ∅ := by
  obtain ⟨hp, hzero, hg, hl, _, _⟩ := ht
  refine ⟨family p v, lam_family p v, Set.empty_subset _, ?_⟩
  rintro S ⟨c, rfl⟩
  obtain ⟨g, hgain, hu⟩ := (show ∃! x, Gain p 0 l c x from hg c)
  have hLoss : ∀ a b, Loss p 0 l c a → Loss p 0 l c b → a = b := by
    rintro a b ⟨ha, ha₁, ha₂⟩ ⟨hb, hb₁, hb₂⟩
    exact hl c a b ha hb ha₁ ha₂ hb₁ hb₂
  refine ⟨clade p v g, Or.inr ⟨g, rfl⟩, _, loss_clade v hLoss, ?_, ?_⟩
  · rintro x ⟨b, hb, h⟩
    exact (below_loss hp (hzero c) hu hb h).1
  · ext x
    constructor
    · rintro ⟨ha, hn⟩
      exact Bool.eq_true_of_not_eq_false (fun hx => hn (has_loss hgain ha hx))
    · intro hx
      refine ⟨below_gain hp (hzero c) hu (v x) hx, ?_⟩
      rintro ⟨b, hb, h⟩
      exact Bool.false_ne_true ((below_loss hp (hzero c) hu hb h).2.symm.trans hx)

end Dollo

namespace Dollo

private theorem excludes_trivial {α : Type} {A B : Set α} (h : Cross A B) :
    A ≠ Set.univ ∧ ¬ ∃ x, A = {x} := by
  obtain ⟨⟨x, xa, xb⟩, ⟨y, ya, ynb⟩, ⟨z, _, zna⟩⟩ := h
  constructor
  · rintro rfl
    exact zna (Set.mem_univ _)
  · rintro ⟨a, rfl⟩
    exact ynb ((Set.mem_singleton_iff.mp xa).trans (Set.mem_singleton_iff.mp ya).symm ▸ xb)

private theorem least_parent {α : Type} {H : Family α} [Finite α] (hl : Lam H) (hr : Set.univ ∈ H)
    (A : Set α) (ha : A.Nonempty) (hn : A ≠ Set.univ) :
    ∃ P ∈ H, A ⊂ P ∧ ∀ Q ∈ H, A ⊂ Q → P ⊆ Q := by
  let candidates := {P ∈ H | A ⊂ P}
  have he : candidates.Nonempty := ⟨Set.univ, hr, Set.subset_univ _,
    fun h => hn (Set.Subset.antisymm (Set.subset_univ _) h)⟩
  obtain ⟨P, ⟨hp, hap⟩, hmin⟩ := candidates.toFinite.exists_minimal he
  refine ⟨P, hp, hap, ?_⟩
  intro Q hq haq
  by_contra h
  have nh : ¬ Q ⊆ P := fun hq' =>
    h (hmin (show Q ∈ candidates from ⟨hq, haq⟩) hq')
  obtain ⟨x, hx⟩ := ha
  exact hl hp hq ⟨⟨x, hap.1 hx, haq.1 hx⟩, Set.not_subset.mp h, Set.not_subset.mp nh⟩

private theorem maximal_child {α : Type} {H : Family α} [Finite α] (hs : ∀ x : α, {x} ∈ H)
    (A : Set α) (ha : A.Nonempty) (hn : ¬ ∃ x, A = {x}) :
    ∃ P ∈ H, P ⊂ A ∧ ∀ Q ∈ H, Q ⊂ A → P ⊆ Q → Q ⊆ P := by
  obtain ⟨x, hx⟩ := ha
  have sub : {x} ⊆ A := Set.singleton_subset_iff.mpr hx
  let candidates := {P ∈ H | P ⊂ A}
  have he : candidates.Nonempty :=
    ⟨{x}, hs x, sub, fun h => hn ⟨x, Set.Subset.antisymm h sub⟩⟩
  obtain ⟨P, ⟨hp, hpa⟩, hmax⟩ := candidates.toFinite.exists_maximal he
  exact ⟨P, hp, hpa, fun Q hq hqa => hmax (show Q ∈ candidates from ⟨hq, hqa⟩)⟩

/-- The inclusion-minimal strict supersets are parent pointers. -/
private theorem hierarchy_up {α : Type} {H : Family α} [Finite α] (hl : Lam H) (hr : Set.univ ∈ H)
    (hne : ∀ X : H, X.val.Nonempty) :
    ∃ up : H → H, up ⟨Set.univ, hr⟩ = ⟨Set.univ, hr⟩ ∧
      (∀ X : H, X.val ≠ Set.univ → X.val ⊂ (up X).val) ∧
      ∀ X Y : H, X.val ⊂ Y.val → (up X).val ⊆ Y.val := by
  have pick (X : H) : ∃ P : H, (X.val = Set.univ → P = X) ∧
      (X.val ≠ Set.univ → X.val ⊂ P.val) ∧
      ∀ Y : H, X.val ⊂ Y.val → P.val ⊆ Y.val := by
    by_cases hx : X.val = Set.univ
    · exact ⟨X, fun _ => rfl, fun hn => (hn hx).elim, fun _ h => h.1⟩
    obtain ⟨P, hp, hs, hmin⟩ := least_parent hl hr X.val (hne X) hx
    exact ⟨⟨P, hp⟩, fun e => (hx e).elim, fun _ => hs, fun Y => hmin Y.val Y.property⟩
  let up (X : H) := (pick X).choose
  exact ⟨up, (pick ⟨Set.univ, hr⟩).choose_spec.1 rfl, fun X => (pick X).choose_spec.2.1,
    fun X => (pick X).choose_spec.2.2⟩

private theorem hierarchy_leaves {α : Type} {H : Family α} [Finite α] (hs : ∀ x : α, {x} ∈ H)
    (hne : ∀ X : H, X.val.Nonempty) (up : H → H)
    (hst : ∀ X : H, X.val ≠ Set.univ → X.val ⊂ (up X).val)
    (hle : ∀ X Y : H, X.val ⊂ Y.val → (up X).val ⊆ Y.val) (X : H) :
    (∀ Y : H, Y.val ≠ Set.univ → up Y ≠ X) ↔ ∃ x, X.val = {x} := by
  constructor
  · intro h
    by_contra hn
    obtain ⟨P, hp, hpx, hmax⟩ := maximal_child hs X.val (hne X) hn
    let Y : H := ⟨P, hp⟩
    have hy : Y.val ≠ Set.univ := fun e =>
      hpx.2 (show X.val ⊆ Y.val by rw [e]; exact Set.subset_univ _)
    have hut := hle Y X hpx
    have hlt : (up Y).val ⊂ X.val :=
      ⟨hut, fun hxu => h Y hy (Subtype.ext (Set.Subset.antisymm hut hxu))⟩
    exact (hst Y hy).2 (hmax _ (up Y).property hlt (hst Y hy).1)
  · rintro ⟨x, hx⟩ Y hy rfl
    obtain ⟨y, hmem⟩ := hne Y
    have hsub := hst Y hy
    rw [hx] at hsub
    have he := Set.mem_singleton_iff.mp (hsub.1 hmem)
    exact hsub.2 (Set.singleton_subset_iff.mpr (he ▸ hmem))

/-- Adjoin the root and all row leaves, then remove the empty clade. -/
theorem exists_hierarchy {α : Type} {C : Family α} [Finite α] [Nonempty α] (hc : Lam C) :
    ∃ t : Hierarchy α, ∀ A ∈ C, A.Nonempty → A ∈ t.H := by
  let H : Family α := {A | A.Nonempty ∧ (A ∈ C ∨ A = Set.univ ∨ ∃ x, A = {x})}
  have hr : Set.univ ∈ H := ⟨Set.univ_nonempty, Or.inr (Or.inl rfl)⟩
  have hs (x : α) : {x} ∈ H := ⟨⟨x, rfl⟩, Or.inr (Or.inr ⟨x, rfl⟩)⟩
  have hne (X : H) : X.val.Nonempty := X.property.1
  have hl : Lam H := by
    have orig {A B : Set α} (ha : A ∈ H) (h : Cross A B) : A ∈ C := by
      rcases ha.2 with ha | he | he
      · exact ha
      · exact ((excludes_trivial h).1 he).elim
      · exact ((excludes_trivial h).2 he).elim
    intro A ha B hb h
    have h' : Cross B A := ⟨by rw [Set.inter_comm]; exact h.1, h.2.2, h.2.1⟩
    exact hc (orig ha h) (orig hb h') h
  obtain ⟨up, ht, hst, hle⟩ := hierarchy_up hl hr hne
  exact ⟨⟨H, hr, hs, hne, up, ht, hst, hle, hierarchy_leaves hs hne up hst hle⟩,
    fun _ ha hn => ⟨hn, Or.inl ha⟩⟩

end Dollo

namespace Dollo

/-- Sort by rank, breaking ties by any enumeration. The first vertex must be the
root, since every other vertex has a parent strictly earlier in the order. -/
theorem sorted_indices {V : Type*} [Finite V] (r : V) (parent : V → V) (rank : V → ℕ)
    (hrank : ∀ v, v ≠ r → rank (parent v) < rank v) :
    ∃ N : ℕ, ∃ e : V ≃ Fin (N + 1), e r = 0 ∧ ∀ v, v ≠ r → e (parent v) < e v := by
  let _ : Nonempty V := ⟨r⟩
  let _ := Fintype.ofFinite V
  obtain ⟨N, hn⟩ := Nat.exists_eq_succ_of_ne_zero (Fintype.card_pos (α := V)).ne'
  let key := fun v : V => toLex (rank v, Fintype.equivFin V v)
  have inj : Function.Injective key := by
    intro v w h
    exact (Fintype.equivFin V).injective (congrArg (fun t => (ofLex t).2) h)
  let _ := LinearOrder.lift' key inj
  let ord : V ≃o Fin (N + 1) := (monoEquivOfFin V hn).symm
  let e : V ≃ Fin (N + 1) := ord.toEquiv
  have hlt (v : V) (hv : v ≠ r) : e (parent v) < e v := by
    apply ord.strictMono
    change key (parent v) < key v
    exact Prod.Lex.toLex_lt_toLex.mpr (Or.inl (hrank v hv))
  refine ⟨N, e, ?_, hlt⟩
  have first : e.symm 0 = r := by
    by_contra hnz
    have h := hlt (e.symm 0) hnz
    rw [e.apply_symm_apply] at h
    exact Fin.not_lt_zero _ h
  rw [← first, e.apply_symm_apply]

/-- Transport the ranked witness to the numbered parent pointers of PR 69. -/
theorem encode_tree {V : Type} [Finite V] {n : ℕ} {rows : List (List Bool)}
    {p : V → V} {r : V} {l : V → Fin n → Bool} {rank : V → ℕ}
    (h : TreeOK rows p r l rank) :
    ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1)) (label : Fin (N + 1) → Fin n → Bool),
      Bio.Dollo1.IsPhylogeny n rows parent label := by
  obtain ⟨N, e, er, earlier⟩ := sorted_indices r p rank h.less
  let parent := fun i => e (p (e.symm i))
  let label := fun i => l (e.symm i)
  have nz (v : V) : e v ≠ 0 ↔ v ≠ r := by
    rw [← er, Ne, Ne, e.apply_eq_iff_eq]
  have par (v : V) : parent (e v) = e (p v) := by simp only [parent, e.symm_apply_apply]
  have lab (v : V) : label (e v) = l v := by simp only [label, e.symm_apply_apply]
  have leaf (v : V) : Bio.Dollo1.IsLeaf parent (e v) ↔ Leaf p r v := by
    constructor
    · intro hl w hw heq
      exact hl (e w) ((nz w).mpr hw) ((par w).trans (congrArg e heq))
    · intro hl i
      obtain ⟨w, rfl⟩ := e.surjective i
      rw [nz, par]
      exact fun hw heq => hl w hw (e.injective heq)
  refine ⟨N, parent, label, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro i
    obtain ⟨v, rfl⟩ := e.surjective i
    rw [nz, par]
    exact earlier v
  · intro c
    rw [← er, lab]
    exact h.zero c
  · intro c
    obtain ⟨v, hv, uniq⟩ := h.gain c
    refine ⟨e v, ?_, ?_⟩
    · simp only [nz, par, lab]
      exact hv
    · intro i
      obtain ⟨w, rfl⟩ := e.surjective i
      simp only [nz, par, lab]
      exact fun hw => congrArg e (uniq w hw)
  · intro c i j
    obtain ⟨v, rfl⟩ := e.surjective i
    obtain ⟨w, rfl⟩ := e.surjective j
    simp only [nz, par, lab]
    intro hv hw h₁ h₂ h₃ h₄
    exact congrArg e (h.loss c v w ⟨hv, h₁, h₂⟩ ⟨hw, h₃, h₄⟩)
  · intro a ha
    obtain ⟨v, hv, hrow⟩ := h.realize a ha
    exact ⟨e v, (leaf v).mpr hv, by rw [lab, hrow]⟩
  · intro i
    obtain ⟨v, rfl⟩ := e.surjective i
    rw [leaf, lab]
    exact h.cover v

end Dollo

namespace Dollo.Hierarchy

/- Use one extra stem node for gain and immediate loss of all zero columns. -/
abbrev Node {α : Type} (t : Hierarchy α) := Option (Option t.H)
abbrev node {α : Type} (t : Hierarchy α) (X : t.H) : t.Node := some (some X)
abbrev apex {α : Type} (t : Hierarchy α) : t.H := ⟨Set.univ, t.whole⟩
abbrev tip {α : Type} (t : Hierarchy α) (x : α) : t.H := ⟨{x}, t.sing x⟩

open Classical in
noncomputable def parent {α : Type} (t : Hierarchy α) : t.Node → t.Node
  | none => none
  | some none => none
  | some (some X) => if X.val = Set.univ then some none else t.node (t.up X)

noncomputable def depth {α : Type} (t : Hierarchy α) : t.Node → ℕ
  | none => 0
  | some none => 1
  | some (some X) => 2 + (Nat.card α - Nat.card X.val)

theorem decreases {α : Type} (t : Hierarchy α) [Finite α] : ∀ v, v ≠ none → t.depth (t.parent v) < t.depth v := by
  rintro (_ | _ | X) h
  · contradiction
  · exact Nat.zero_lt_one
  · by_cases e : X.val = Set.univ
    · simp only [parent, if_pos e, depth]
      omega
    · have lt := (t.up X).val.toFinite.card_lt_card (t.strict X e)
      have le : Nat.card (t.up X).val ≤ Nat.card α := Finite.card_subtype_le _
      simp only [parent, if_neg e, node, depth]
      omega

theorem terminal_iff {α : Type} (t : Hierarchy α) (v : t.Node) :
    Leaf t.parent none v ↔ ∃ x, v = t.node (t.tip x) := by
  constructor
  · intro h
    rcases v with _ | _ | X
    · exact (h (some none) (by simp) rfl).elim
    · exact (h (t.node t.apex) (by simp [node]) (by simp [parent])).elim
    have hx : ∀ Y : t.H, Y.val ≠ Set.univ → t.up Y ≠ X := by
      intro Y hy eq
      exact h (t.node Y) (by simp [node]) (by simp [parent, node, hy, eq])
    obtain ⟨x, e⟩ := (t.terminal X).mp hx
    exact ⟨x, congrArg t.node (Subtype.ext e)⟩
  · rintro ⟨x, rfl⟩ (_ | _ | X) hv he
    · contradiction
    · contradiction
    · by_cases u : X.val = Set.univ
      · simp [node, parent, u] at he
      · exact (t.terminal (t.tip x)).mpr ⟨x, rfl⟩ X u (by simpa [parent, u, node] using he)

def Active {α : Type} (t : Hierarchy α) (A B : Set α) : t.Node → Prop
  | none => False
  | some none => False
  | some (some X) => X.val ⊆ A ∧ ¬ X.val ⊆ B

/-- One transition into A, and at most one transition into B. -/
def Fits {α : Type} (t : Hierarchy α) (S : Set α) (P : t.Node → Prop) : Prop :=
  ¬ P none ∧
  (∃! v, v ≠ none ∧ ¬ P (t.parent v) ∧ P v) ∧
  (∀ v w, (v ≠ none ∧ P (t.parent v) ∧ ¬ P v) →
          (w ≠ none ∧ P (t.parent w) ∧ ¬ P w) → v = w) ∧
  ∀ x, P (t.node (t.tip x)) ↔ x ∈ S

theorem fits_empty {α : Type} (t : Hierarchy α) : t.Fits ∅ (fun v => v = some none) := by
  have loss (v : t.Node) (h : t.parent v = some none) : v = t.node t.apex := by
    rcases v with _ | _ | X
    · contradiction
    · contradiction
    · by_cases u : X.val = Set.univ
      · exact congrArg t.node (Subtype.ext u)
      · simp [parent, node, u] at h
  exact ⟨by simp, ⟨some none, ⟨by simp, by simp [parent], rfl⟩, fun _ h => h.2.2⟩,
    fun v w hv hw => (loss v hv.2.1).trans (loss w hw.2.1).symm, by simp [node]⟩

theorem fits_pair {α : Type} (t : Hierarchy α) (A : t.H) (B : Set α) (hb : B.Nonempty → B ∈ t.H)
    (real : ¬ A.val ⊆ B) : t.Fits (A.val \ B) (t.Active A.val B) := by
  have loss (v : t.Node) (h : v ≠ none ∧ t.Active A.val B (t.parent v) ∧
      ¬ t.Active A.val B v) : ∃ X : t.H, v = t.node X ∧ X.val = B := by
    rcases v with _ | _ | X
    · exact (h.1 rfl).elim
    · exact h.2.1.elim
    · have hp := h.2.1
      by_cases e : X.val = Set.univ
      · simp [parent, e, Active] at hp
      simp only [parent, if_neg e, node, Active] at hp
      have xb : X.val ⊆ B := by
        by_contra hn
        exact h.2.2 ⟨(t.strict X e).1.trans hp.1, hn⟩
      refine ⟨X, rfl, Set.Subset.antisymm xb ?_⟩
      by_contra hn
      exact hp.2 (t.least X ⟨B, hb ((t.nonempty X).mono xb)⟩ ⟨xb, hn⟩)
  refine ⟨id, ⟨t.node A, ⟨by simp [node], ?_, Set.Subset.rfl, real⟩, ?_⟩, ?_, ?_⟩
  · by_cases e : A.val = Set.univ
    · simp [parent, e, Active]
    · simp only [node, parent, if_neg e, Active]
      exact fun h => (t.strict A e).2 h.1
  · rintro (_ | _ | X) h
    · exact (h.1 rfl).elim
    · exact h.2.2.elim
    · have xa : X.val ⊆ A.val := h.2.2.1
      by_cases ax : A.val ⊆ X.val
      · exact congrArg t.node (Subtype.ext (Set.Subset.antisymm xa ax))
      have e : X.val ≠ Set.univ := fun he => ax (he ▸ Set.subset_univ _)
      apply False.elim
      apply h.2.1
      simp only [parent, if_neg e, node, Active]
      exact ⟨t.least X A ⟨xa, ax⟩, fun h' => h.2.2.2 ((t.strict X e).1.trans h')⟩
  · intro v w hv hw
    obtain ⟨X, rfl, hx⟩ := loss v hv
    obtain ⟨Y, rfl, hy⟩ := loss w hw
    exact congrArg t.node (Subtype.ext (hx.trans hy.symm))
  · intro x
    simp [Active]

theorem fits_display {α : Type} (t : Hierarchy α) {C : Family α} (incl : ∀ A ∈ C, A.Nonempty → A ∈ t.H)
    {S : Set α} (hs : Shows C S) : ∃ P, t.Fits S P := by
  by_cases h : S.Nonempty
  · obtain ⟨A, ha, B, hb, _, rfl⟩ := hs
    obtain ⟨x, xa, xb⟩ := h
    exact ⟨_, t.fits_pair ⟨A, incl _ ha ⟨x, xa⟩⟩ B (incl _ hb) (fun sub => xb (sub xa))⟩
  · rw [Set.not_nonempty_iff_eq_empty.mp h]
    exact ⟨_, t.fits_empty⟩

theorem label_tree {α : Type} (t : Hierarchy α) [Finite α] {n : ℕ} {rows : List (List Bool)} (M : α → Fin n → Bool)
    (rep : ∀ a, a ∈ rows ↔ ∃ x, List.ofFn (M x) = a)
    (fit : ∀ c, ∃ P, t.Fits {x | M x c = true} P) :
    ∃ l : t.Node → Fin n → Bool, TreeOK rows t.parent none l t.depth := by
  classical
  let P (c : Fin n) := (fit c).choose
  have ok (c : Fin n) : t.Fits {x | M x c = true} (P c) := (fit c).choose_spec
  let l (v : t.Node) (c : Fin n) := decide (P c v)
  have label_tip (x : α) : l (t.node (t.tip x)) = M x := by
    funext c
    apply Bool.eq_iff_iff.mpr
    simp only [l, decide_eq_true_eq]
    exact (ok c).2.2.2 x
  refine ⟨l, t.decreases, ?_, ?_, ?_, ?_, ?_⟩
  · intro c
    simp [l, (ok c).1]
  · intro c
    simp only [Gain, l, decide_eq_true_eq, decide_eq_false_iff_not]
    exact (ok c).2.1
  · intro c v w
    simp only [Loss, l, decide_eq_true_eq, decide_eq_false_iff_not]
    exact (ok c).2.2.1 v w
  · intro a ha
    obtain ⟨x, rfl⟩ := (rep a).mp ha
    exact ⟨_, (t.terminal_iff _).mpr ⟨x, rfl⟩, congrArg List.ofFn (label_tip x)⟩
  · intro v hv
    obtain ⟨x, rfl⟩ := (t.terminal_iff v).mp hv
    exact (rep _).mpr ⟨x, congrArg List.ofFn (label_tip x).symm⟩

end Dollo.Hierarchy

namespace Dollo
theorem to_tree {α : Type} [Finite α] [Nonempty α] {n : ℕ} {rows : List (List Bool)}
    (M : α → Fin n → Bool) (rep : ∀ a, a ∈ rows ↔ ∃ x, List.ofFn (M x) = a)
    (hf : Feasible (columns M) ∅) :
    ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1)) (label : Fin (N + 1) → Fin n → Bool),
      Bio.Dollo1.IsPhylogeny n rows parent label := by
  obtain ⟨C, hl, _, hd⟩ := hf
  obtain ⟨t, incl⟩ := exists_hierarchy hl
  obtain ⟨l, h⟩ := t.label_tree M rep (fun c => t.fits_display incl (hd ⟨c, rfl⟩))
  exact encode_tree h

end Dollo

namespace Dollo

/-- Convert the list representation into indexed rows. Each occurrence of a
    repeated row may choose the same leaf. The last vertex forces a nonempty
    input even when there are no characters. -/
theorem matrix_bridge
    (from_tree : ∀ {α : Type} {n N : ℕ} {rows : List (List Bool)}
      {p : Fin (N + 1) → Fin (N + 1)} {l : Fin (N + 1) → Fin n → Bool},
      Bio.Dollo1.IsPhylogeny n rows p l → ∀ v : α → Fin (N + 1),
        Feasible (columns (fun x => l (v x))) ∅)
    (to_tree : ∀ {α : Type} [Finite α] [Nonempty α] {n : ℕ} {rows : List (List Bool)}
      (M : α → Fin n → Bool), (∀ a, a ∈ rows ↔ ∃ x, List.ofFn (M x) = a) →
      Feasible (columns M) ∅ →
        ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1))
          (label : Fin (N + 1) → Fin n → Bool), Bio.Dollo1.IsPhylogeny n rows parent label)
    (rows : List (List Bool)) :
    Bio.Dollo1.OneDollo rows ↔ rows ≠ [] ∧
      ∃ (n : ℕ) (M : Fin rows.length → Fin n → Bool),
        (∀ i, List.ofFn (M i) = rows.get i) ∧ core (columns M) = ∅ := by
  constructor
  · rintro ⟨n, _, N, p, l, h⟩
    have last : Bio.Dollo1.IsLeaf p (Fin.last N) := by
      intro w hw he
      exact (ne_of_lt (lt_of_lt_of_le (h.1 w hw) (Fin.le_last w))) he
    have hit (i : Fin rows.length) := h.2.2.2.2.1 _ (rows.get_mem i)
    let v (i : Fin rows.length) := (hit i).choose
    exact ⟨List.ne_nil_of_mem (h.2.2.2.2.2 _ last), n, fun i => l (v i),
      fun i => (hit i).choose_spec.2, (recognition _).mp (from_tree h v)⟩
  · rintro ⟨hne, n, M, hm, hc⟩
    let : Nonempty (Fin rows.length) := ⟨⟨0, List.length_pos_of_ne_nil hne⟩⟩
    have cover (a : List Bool) : a ∈ rows ↔ ∃ i, List.ofFn (M i) = a := by
      rw [List.mem_iff_get]
      exact ⟨fun ⟨i, h⟩ => ⟨i, (hm i).trans h⟩, fun ⟨i, h⟩ => ⟨i, (hm i).symm.trans h⟩⟩
    refine ⟨n, ?_, to_tree M cover ((recognition _).mpr hc)⟩
    intro a ha
    obtain ⟨i, rfl⟩ := (cover a).mp ha
    exact List.length_ofFn

end Dollo

namespace Dollo

theorem oneDollo_iff (rows : List (List Bool)) :
    Bio.Dollo1.OneDollo rows ↔ rows ≠ [] ∧
      ∃ (n : ℕ) (M : Fin rows.length → Fin n → Bool),
        (∀ i, List.ofFn (M i) = rows.get i) ∧ core (columns M) = ∅ :=
  matrix_bridge (@from_tree) (@to_tree) rows

def width (rows : List (List Bool)) : ℕ := (rows.headD []).length

def entries (rows : List (List Bool)) (i : Fin rows.length) (j : Fin (width rows)) : Bool :=
  ((rows.get i)[j.val]?).getD false

theorem entries_get (rows : List (List Bool)) (i : Fin rows.length)
    (h : (rows.get i).length = width rows) :
    List.ofFn (entries rows i) = rows.get i := by
  apply List.ext_getElem
  · rw [List.length_ofFn, h]
  intro j h₁ h₂
  rw [List.getElem_ofFn]
  change ((rows.get i)[j]?).getD false = _
  rw [List.getElem?_eq_getElem h₂]
  rfl

/-- Recognition against the parent-pointer predicate of PR 69, with no
    guessed tree, width or row labeling on the right hand side. -/
theorem matrix_recognition (rows : List (List Bool)) :
    Bio.Dollo1.OneDollo rows ↔ rows ≠ [] ∧ (∀ a ∈ rows, a.length = width rows) ∧
      core (columns (entries rows)) = ∅ := by
  rw [oneDollo_iff]
  constructor
  · rintro ⟨hne, n, M, rep, he⟩
    have len (a : List Bool) (ha : a ∈ rows) : a.length = n := by
      obtain ⟨i, rfl⟩ := List.mem_iff_get.mp ha
      rw [← rep i, List.length_ofFn]
    have e : width rows = n := by
      cases rows with
      | nil => contradiction
      | cons a as => exact len a (by simp)
    subst n
    have eq : entries rows = M := by
      funext i
      apply List.ofFn_injective
      rw [rep, entries_get rows i (len _ (rows.get_mem i))]
    exact ⟨hne, len, eq.symm ▸ he⟩
  · rintro ⟨hne, len, he⟩
    exact ⟨hne, _, entries rows, fun i => entries_get rows i (len _ (rows.get_mem i)), he⟩

end Dollo
end

section


namespace DolloLean

open Bio.Dollo1

/-- The right-hand side of the upstream matrix recognition theorem. -/
def AcceptSpec (rows : List (List Bool)) : Prop :=
  rows ≠ [] ∧ (∀ row ∈ rows, row.length = Dollo.width rows) ∧
    Dollo.core (Dollo.columns (Dollo.entries rows)) = ∅

theorem inP_of_implementation (accept : List (List Bool) → Bool)
    (correct : ∀ rows, AcceptSpec rows ↔ accept rows = true)
    (machine : Nonempty (Turing.TM2ComputableInPolyTime matrixEncoding.encode
      Computability.encodeBool accept)) :
    InP matrixEncoding OneDollo :=
  ⟨accept, machine, fun rows => (Dollo.matrix_recognition rows).trans (correct rows)⟩

end DolloLean
end

section



/- Executable parallel deletion.
   See Refinement for correctness. -/
namespace DolloLean.Decision

abbrev Mask := List Bool
abbrev Family := List Mask

def overlaps (a b : Mask) : Bool :=
  (a.zip b).any (fun (x, y) => x && y)

def difference (a b : Mask) : Mask :=
  (a.zip b).map (fun (x, y) => x && !y)

def join (a b : Mask) : Mask :=
  (a.zip b).map (fun (x, y) => x || y)

def cross (a b : Mask) : Bool :=
  overlaps a b && (difference a b).any id && (difference b a).any id

def laminar (f : Family) : Bool :=
  f.all (fun a => f.all (fun b => !cross a b))

def iterate {α : Type} (step : α → α) : Nat → α → α
  | 0, start => start
  | fuel + 1, start => iterate step fuel (step start)

def component (k : Nat) (f : Family) (s : Mask) : Mask :=
  iterate (fun reached =>
    f.foldl (fun acc t => if overlaps reached t then join acc t else acc) reached) k s

def candidates (f q : Family) :=
  q ++ q.flatMap (fun d => f.flatMap (fun s =>
    if cross d s then [join d s, difference d s] else []))

def closeRound (f : Family) : Option Family → Option Family
  | none => none
  | some q =>
    let next := (candidates f q).dedup
    if laminar next then some next else none

def passes (k : Nat) (f : Family) (s : Mask) : Bool :=
  let w := component k f s
  (iterate (closeRound f) (k ^ 2 + 2) (some ([w, difference w s].dedup))).isSome

def accept (rows : List (List Bool)) : Bool :=
  match rows with
  | [] => false
  | head :: _ =>
    if rows.all (fun row => row.length == head.length) then
      let f := ((List.range head.length).map (fun j =>
        rows.map (fun row => row[j]?.getD false))).dedup
      (iterate (fun active => active.filter (fun s => !passes rows.length active s))
        f.length f).isEmpty
    else false

end DolloLean.Decision
end

section


namespace DolloLean.Decision
open scoped Classical

noncomputable def mask {k : ℕ} (A : Set (Fin k)) : Mask :=
  List.ofFn fun i => decide (i ∈ A)

theorem inj {k : ℕ} : Function.Injective (@mask k) := by
  intro A B h
  ext i
  simpa using congrFun (List.ofFn_injective h) i

def Rep {k : ℕ} (f : Family) (F : Dollo.Family (Fin k)) :=
  ∀ x, x ∈ f ↔ ∃ A ∈ F, mask A = x

theorem Rep.mem {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} {A : Set (Fin k)} (hf : Rep f F) : mask A ∈ f ↔ A ∈ F := by
  simp [hf _, inj.eq_iff]

theorem zipFn {k : ℕ} (a b : Fin k → Bool) :
    (List.ofFn a).zip (List.ofFn b) = List.ofFn (fun i => (a i,b i)) := by
  apply List.ext_getElem <;> simp

@[simp] theorem union_mask {k : ℕ} {A : Set (Fin k)} {B : Set (Fin k)} : join (mask A) (mask B) = mask (A ∪ B) := by
  simp only [join, mask, zipFn, List.map_ofFn]
  congr 1
  funext i
  simp

@[simp] theorem diff_mask {k : ℕ} {A : Set (Fin k)} {B : Set (Fin k)} : difference (mask A) (mask B) = mask (A \ B) := by
  simp only [difference, mask, zipFn, List.map_ofFn]
  congr 1
  funext i
  simp

@[simp] theorem hit {k : ℕ} {A : Set (Fin k)} {B : Set (Fin k)} : overlaps (mask A) (mask B) = true ↔ (A ∩ B).Nonempty := by
  simp only [overlaps, mask, zipFn, List.any_eq_true, List.mem_ofFn]
  simp [Set.Nonempty]

@[simp] theorem any_mask {k : ℕ} {A : Set (Fin k)} : (mask A).any id = true ↔ A.Nonempty := by
  simp [mask, List.any_eq_true, List.mem_ofFn, Set.Nonempty]

@[simp] theorem crossing {k : ℕ} {A : Set (Fin k)} {B : Set (Fin k)} : cross (mask A) (mask B) = true ↔ Dollo.Cross A B := by
  simp only [cross, Bool.and_eq_true, hit, diff_mask, any_mask, Dollo.Cross, and_assoc]

theorem Rep.lam {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) : laminar f = true ↔ Dollo.Lam F := by
  simp only [laminar, List.all_eq_true, hf _, Bool.not_eq_true', Bool.eq_false_iff]
  simp only [forall_exists_index, and_imp, forall_apply_eq_imp_iff₂, ne_eq, crossing, Dollo.Lam]

theorem iter_succ {α : Type} (g : α → α) (n : ℕ) (x : α) :
    iterate g (n+1) x = g (iterate g n x) := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih => exact ih (g x)

theorem sweep {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) (A B : Set (Fin k)) :
    f.foldl (fun acc t => if overlaps (mask A) t then join acc t else acc) (mask B) =
    mask (B ∪ {x | ∃ T ∈ F, (A ∩ T).Nonempty ∧ x ∈ T}) := by
  induction f generalizing F B with
  | nil =>
    have he : F = ∅ := by ext T; simp [← hf.mem]
    simp [he]
  | cons t ts ih =>
    obtain ⟨T,ht,rfl⟩ := (hf t).mp (by simp)
    let G := {U : Set (Fin k) | mask U ∈ ts}
    have hg : Rep ts G := by
      intro x
      constructor
      · intro hx
        obtain ⟨U,_,rfl⟩ := (hf x).mp (List.mem_cons_of_mem _ hx)
        exact ⟨U,hx,rfl⟩
      · rintro ⟨U,hu,rfl⟩
        exact hu
    have he : F = insert T G := by
      ext U
      rw [← hf.mem, List.mem_cons, inj.eq_iff]
      rfl
    rw [he, List.foldl_cons]
    by_cases h : (A ∩ T).Nonempty
    · rw [if_pos (hit.mpr h), union_mask, ih hg]
      congr 1
      ext x
      simp [h, or_assoc]
    · rw [if_neg (mt hit.mp h), ih hg]
      simp [h]

theorem component_spec {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) (A : Set (Fin k)) :
    component k f (mask A) = mask (Dollo.component F A) := by
  rw [← Dollo.reach_eq, Nat.card_fin]
  unfold component
  suffices h : ∀ n, iterate (fun r => f.foldl (fun acc t => if overlaps r t then join acc t else acc) r) n (mask A) = mask (Dollo.reach F A n) from h k
  intro n
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [iter_succ, ih, sweep hf, Dollo.reach, Dollo.grow]
    simp_rw [Set.inter_comm (Dollo.reach F A n)]


theorem Rep.dedup {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) : Rep f.dedup F := by
  intro x
  rw [List.mem_dedup, hf x]

theorem next_spec {k : ℕ} {F : Dollo.Family (Fin k)} {Q : Dollo.Family (Fin k)} {f : Family} {q : Family} (hf : Rep f F) (hq : Rep q Q) :
    Rep (q ++ q.flatMap (fun d => f.flatMap (fun s =>
      if cross d s then [join d s, difference d s] else []))) (Dollo.step F Q) := by
  intro x
  simp only [List.mem_append, List.mem_flatMap, hq _, hf _]
  constructor
  · rintro (⟨D,hd,rfl⟩ | ⟨_,⟨D,hd,rfl⟩,_,⟨S,hs,rfl⟩,hx⟩)
    · exact ⟨D,Or.inl hd,rfl⟩
    split at hx
    · rename_i h
      simp only [List.mem_cons, List.not_mem_nil, or_false, union_mask, diff_mask] at hx
      rcases hx with rfl | rfl
      · exact ⟨_,Or.inr ⟨D,hd,S,hs,crossing.mp h,Or.inl rfl⟩,rfl⟩
      · exact ⟨_,Or.inr ⟨D,hd,S,hs,crossing.mp h,Or.inr rfl⟩,rfl⟩
    · contradiction
  · rintro ⟨T,hT,rfl⟩
    rcases hT with h | ⟨D,hd,S,hs,hc,h⟩
    · exact Or.inl ⟨T,h,rfl⟩
    refine Or.inr ⟨_,⟨D,hd,rfl⟩,_,⟨S,hs,rfl⟩,?_⟩
    rw [if_pos (crossing.mpr hc)]
    rcases h with rfl | rfl <;> simp

def Good {k : ℕ} (o : Option Family) (Q : Dollo.Family (Fin k)) : Prop :=
  match o with
  | none => ¬ Dollo.Lam Q
  | some q => Rep q Q ∧ Dollo.Lam Q ∧ q.Nodup

theorem round_spec {k : ℕ} {F : Dollo.Family (Fin k)} {Q : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) {o} (ho : Good o Q) :
    Good (closeRound f o) (Dollo.step F Q) := by
  cases o with
  | none =>
    exact fun h => ho (fun _ ha _ hb => h (Or.inl ha) (Or.inl hb))
  | some q =>
    have hn := (next_spec hf ho.1).dedup
    unfold closeRound
    dsimp only
    split
    · exact ⟨hn,hn.lam.mp (by assumption),List.nodup_dedup _⟩
    · exact mt hn.lam.mpr (by assumption)

theorem rounds_spec {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) (W S : Set (Fin k)) (n : ℕ) :
    Good (iterate (closeRound f) n (some [mask W,mask (W \ S)].dedup))
      (Dollo.rounds F {W,W \ S} n) := by
  induction n with
  | zero =>
    refine ⟨Rep.dedup ?_,?_, List.nodup_dedup _⟩
    · intro x
      simp [Dollo.rounds, eq_comm]
    · simp only [Dollo.rounds, Dollo.Lam, Set.mem_insert_iff, Set.mem_singleton_iff]
      rintro _ (rfl|rfl) _ (rfl|rfl) <;> simp [Dollo.Cross,Set.Nonempty]
  | succ n ih =>
    rw [iter_succ, Dollo.rounds]
    exact round_spec hf ih

theorem passes_spec {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) (S : Set (Fin k)) :
    passes k f (mask S) = true ↔ Dollo.Pass F S := by
  simp only [passes, component_spec hf, diff_mask, Dollo.Pass, Nat.card_fin]
  have h := rounds_spec hf (Dollo.component F S) S (k^2+2)
  unfold Good at h
  split at h <;> simp_all


theorem Rep.card {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) (hn : f.Nodup) : Nat.card F = f.length := by
  let g : F → ↥f.toFinset := fun A => ⟨mask A, List.mem_toFinset.mpr (hf.mem.mpr A.property)⟩
  have hg : Function.Bijective g := by
    constructor
    · intro a b h
      exact Subtype.ext (inj (congrArg Subtype.val h))
    · rintro ⟨x,hx⟩
      obtain ⟨A,hA,rfl⟩ := (hf x).mp (List.mem_toFinset.mp hx)
      exact ⟨⟨A,hA⟩,rfl⟩
  rw [Nat.card_congr (Equiv.ofBijective g hg), Nat.card_eq_fintype_card,
    Fintype.card_coe, List.toFinset_card_of_nodup hn]

def thin (k : ℕ) (f : Family) := f.filter (fun s => !passes k f s)

theorem peel_spec {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) (n : ℕ) :
    Rep (iterate (thin k) n f) (Dollo.peel Dollo.keep F n) := by
  induction n with
  | zero => exact hf
  | succ n ih =>
    rw [iter_succ, Dollo.peel]
    intro x
    rw [thin, List.mem_filter, ih x, Bool.not_eq_true', Bool.eq_false_iff]
    constructor
    · rintro ⟨⟨S,hs,rfl⟩,h⟩
      exact ⟨S,⟨hs,mt (passes_spec ih S).mpr h⟩,rfl⟩
    · rintro ⟨S,⟨hs,h⟩,rfl⟩
      exact ⟨⟨S,hs,rfl⟩,mt (passes_spec ih S).mp h⟩

theorem Rep.empty {k : ℕ} {F : Dollo.Family (Fin k)} {f : Family} (hf : Rep f F) : F = ∅ ↔ f.isEmpty = true := by
  rw [List.isEmpty_iff]
  constructor
  · rintro rfl
    exact List.eq_nil_iff_forall_not_mem.mpr (by simp [hf _])
  · rintro rfl
    ext A
    simp [← hf.mem]

def cols (rows : List Mask) :=
  ((List.range (Dollo.width rows)).map (fun j =>
    rows.map (fun row => row[j]?.getD false))).dedup

theorem cols_spec (rows : List Mask) :
    Rep (cols rows) (Dollo.columns (Dollo.entries rows)) := by
  apply Rep.dedup
  have eq (j : Fin (Dollo.width rows)) :
      mask {i | Dollo.entries rows i j = true} =
      rows.map (fun r => r[j.val]?.getD false) := by
    conv => rhs; arg 2; rw [← List.ofFn_get rows]
    rw [List.map_ofFn]
    unfold mask
    congr 1
    funext i
    apply Bool.eq_iff_iff.mpr
    exact @decide_eq_true_iff (i ∈ {i | Dollo.entries rows i j = true}) (Classical.propDecidable _)
  intro x
  simp only [List.mem_map, List.mem_range, Dollo.columns, Set.mem_range]
  constructor
  · rintro ⟨j,hj,rfl⟩
    exact ⟨_,⟨⟨j,hj⟩,rfl⟩,eq ⟨j,hj⟩⟩
  · rintro ⟨_,⟨j,rfl⟩,rfl⟩
    exact ⟨j.val,j.isLt,(eq j).symm⟩

theorem correct (rows : List Mask) : AcceptSpec rows ↔ accept rows = true := by
  have h := cols_spec rows
  have hc := (peel_spec h (cols rows).length).empty
  rw [← h.card (List.nodup_dedup _)] at hc
  change Dollo.core _ = ∅ ↔ _ at hc
  cases rows with
  | nil => simp [accept, AcceptSpec]
  | cons r rs =>
    unfold AcceptSpec
    rw [hc, h.card (List.nodup_dedup _)]
    simp [accept, cols, Dollo.width]
    intro; rfl

theorem recognizes (rows : List Mask) : Bio.Dollo1.OneDollo rows ↔ accept rows = true :=
  (Dollo.matrix_recognition rows).trans (correct rows)

end DolloLean.Decision

end

section




/-! A count of record visits and pair slots in the bounded recognizer.
    A slot may process a whole row mask. These are not TM2 transitions. -/
namespace DolloLean.Decision

theorem live_bound {k : ℕ} {Q : Dollo.Family (Fin k)} {q : Family} (h : Good (some q) Q) : q.length ≤ k^2+1 := by
  rw [← h.1.card h.2.2]
  simpa using Dollo.lam_card_le h.2.1

theorem shrink (k i : ℕ) (f : Family) : (iterate (thin k) i f).length ≤ f.length := by
  induction i with
  | zero => exact le_rfl
  | succ i ih =>
    rw [iter_succ, thin]
    exact (List.length_filter_le _ _).trans ih

end DolloLean.Decision
end

section






open Computability DolloLean.Decision Bio.Dollo1
namespace DolloLean.Machine
set_option linter.unusedSectionVars false
class Code (α : Type) where
  sym : Type
  [fin : Finite sym]
  enc : α → List sym
attribute [instance] Code.fin
instance : Code ℕ := ⟨Unit, unaryUnit⟩
instance : Code Bool := ⟨Bool, encodeBool⟩
instance : Code Mask := ⟨Bool, id⟩
def symbol (x : Option Bool) := [x.isSome, x.getD false]
def pack (f : Family) := (encodeRows f).flatMap symbol
instance : Code Family := ⟨Bool, pack⟩
def wrap (q : Option Family) := q.isSome :: pack (q.getD [])
instance : Code (Option Family) := ⟨Bool, wrap⟩

def P {X : Type} {Γ : Type} {A : Type} [Code A] (e : X → List Γ) (f : X → A) := ComputableInPolyTime e Code.enc f
def idx {X : Type} {Γ : Type} (e : X → List Γ) := encodeProdList e unaryUnit

theorem K {X : Type} {Γ : Type} {A : Type} [Finite Γ] [Code A] (e : X → List Γ) (a : A) : P e (fun _ => a) :=
  computableInPolyTime_const e _ a
theorem I {X : Type} {Γ : Type} [Finite Γ] (e : X → List Γ) : P (idx e) (fun x => x.2) :=
  computableInPolyTime_snd e unaryUnit

namespace P
theorem eq {X : Type} {Γ : Type} {A : Type} {e : X → List Γ} [Finite Γ] [Code A] {f : X → A} {g : X → A} (h : P e f) (he : ∀ x, f x = g x) : P e g :=
  ComputableInPolyTime.of_eq h he
theorem up {X : Type} {Γ : Type} {A : Type} {e : X → List Γ} [Finite Γ] [Code A] {f : X → A} (h : P e f) : P (idx e) (fun x => f x.1) :=
  (computableInPolyTime_fst e unaryUnit).comp h
theorem cond {X : Type} {Γ : Type} {A : Type} {e : X → List Γ} [Finite Γ] [Code A] {p : X → Bool} {f : X → A} {g : X → A} (h : P e p) (ht : P e f) (hf : P e g) :
    P e (fun x => if p x then f x else g x) := ComputableInPolyTime.ite h ht hf
theorem add {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {b : X → ℕ} (h : P e a) (i : P e b) : P e (fun x => a x + b x) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_add_unary
theorem mul {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {b : X → ℕ} (h : P e a) (i : P e b) : P e (fun x => a x * b x) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_mul_unary
theorem lt {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {b : X → ℕ} (h : P e a) (i : P e b) : P e (fun x => decide (a x < b x)) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_lt_unary
theorem same {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {b : X → ℕ} (h : P e a) (i : P e b) : P e (fun x => decide (a x = b x)) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_eq_unary
theorem neg {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {p : X → Bool} (h : P e p) : P e (fun x => !p x) := ComputableInPolyTime.not h
theorem both {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {p : X → Bool} {q : X → Bool} (h : P e p) (i : P e q) : P e (fun x => p x && q x) :=
  ComputableInPolyTime.and h i
theorem either {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {p : X → Bool} {q : X → Bool} (h : P e p) (i : P e q) : P e (fun x => p x || q x) :=
  ComputableInPolyTime.or h i
theorem beq {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {p : X → Bool} {q : X → Bool} (h : P e p) (i : P e q) : P e (fun x => p x == q x) :=
  ComputableInPolyTime.beq_bool h i
theorem cons {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {p : X → Bool} {u : X → Mask} (h : P e p) (i : P e u) : P e (fun x => p x :: u x) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_list_cons
theorem app {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} {v : X → Mask} (h : P e u) (i : P e v) : P e (fun x => u x ++ v x) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_list_append
theorem len {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} (h : P e u) : P e (fun x => (u x).length) :=
  ComputableInPolyTime.comp h (computableInPolyTime_length (id : Mask → Mask))
theorem bit {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {u : X → Mask} (h : P e u) (i : P e a) : P e (fun x => (u x).getD (a x) false) :=
  (ComputableInPolyTime.prodMk h i).comp computableInPolyTime_list_getD
theorem tail {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} (h : P e u) : P e (fun x => (u x).tail) :=
  ComputableInPolyTime.comp h computableInPolyTime_list_tail
theorem build {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (h : P e a) {r : X × ℕ → Bool} (i : P (idx e) r) :
    P e (fun x => (List.range (a x)).map fun j => r (x,j)) :=
  ComputableInPolyTime.build_bool_list h i
theorem flat {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (h : P e a) {r : X × ℕ → Mask} (i : P (idx e) r) :
    P e (fun x => (List.range (a x)).flatMap fun j => r (x,j)) :=
  ComputableInPolyTime.build_flatMap_bool h i
theorem all {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (h : P e a) {r : X × ℕ → Bool} (i : P (idx e) r) :
    P e (fun x => (List.range (a x)).all fun j => r (x,j)) :=
  ComputableInPolyTime.forall_lt h i
theorem any {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (h : P e a) {r : X × ℕ → Bool} (i : P (idx e) r) :
    P e (fun x => (List.range (a x)).any fun j => r (x,j)) :=
  ComputableInPolyTime.exists_lt h i
theorem count {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (h : P e a) {r : X × ℕ → Bool} (i : P (idx e) r) :
    P e (fun x => ((List.range (a x)).filter fun j => r (x,j)).length) :=
  ComputableInPolyTime.count_lt h i
end P
def ctx {X : Type} {Γ : Type} (e : X → List Γ) (t : X → ℕ → Mask) (p : X × ℕ) :=
  encodeProdList (idx e) (id : Mask → Mask) (p,t p.1 p.2)

theorem restrict {X : Type} {Γ : Type} {A : Type} {e : X → List Γ} [Finite Γ] [Code A] {f : X → A} {Y : Type} {r : Y → X} (h : P e f) :
    P (fun y => e (r y)) (fun y => f (r y)) := by
  obtain ⟨m⟩ := h
  exact ⟨{m with outputsFun := fun y => m.outputsFun (r y)}⟩

theorem P.lift {X : Type} {Γ : Type} {A : Type} {e : X → List Γ} [Finite Γ] [Code A] {f : X → A} (h : P e f) (t : X → ℕ → Mask) : P (ctx e t) (fun p => f p.1) :=
  restrict (r := fun p : X × ℕ => (p,t p.1 p.2))
    (f := fun y : (X × ℕ) × Mask => f y.1.1)
    (e := encodeProdList (idx e) (id : Mask → Mask))
    ((computableInPolyTime_fst (idx e) (id : Mask → Mask)).comp h.up)

theorem pos {X : Type} {Γ : Type} [Finite Γ] (e : X → List Γ) (t : X → ℕ → Mask) : P (ctx e t) (fun p => p.2) :=
  restrict (r := fun p : X × ℕ => (p,t p.1 p.2))
    (f := fun y : (X × ℕ) × Mask => y.1.2)
    (e := encodeProdList (idx e) (id : Mask → Mask))
    ((computableInPolyTime_fst (idx e) (id : Mask → Mask)).comp (I e))

theorem state {X : Type} {Γ : Type} [Finite Γ] (e : X → List Γ) (t : X → ℕ → Mask) : P (ctx e t) (fun p => t p.1 p.2) :=
  restrict (r := fun p : X × ℕ => (p,t p.1 p.2))
    (f := fun y : (X × ℕ) × Mask => y.2)
    (e := encodeProdList (idx e) (id : Mask → Mask))
    (computableInPolyTime_snd (idx e) (id : Mask → Mask))

theorem loop {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {b : X → ℕ} (t : X → ℕ → Mask) (ha : P e a) (hb : P e b)
    (h0 : P e (fun x => t x 0))
    (hs : P (ctx e t) (fun p => t p.1 (p.2+1)))
    (hl : ∀ x j, j ≤ a x → (t x j).length ≤ b x) :
    P e (fun x => t x (a x)) := by
  classical
  let _ := Fintype.ofFinite Γ
  obtain ⟨M⟩ := hs
  obtain ⟨B⟩ := hb
  have bound (x : X) (j : ℕ) (hj : j ≤ a x) :
      (t x j).length ≤ B.outputBoundPoly.eval (e x).length := by
    apply (hl x j hj).trans
    have h : (unaryUnit (b x)).length ≤ _ := B.length_output_le x
    simpa [unaryUnit_def] using h
  let d := fun x => encodeProdList (idx e) (id : Mask → Mask) ((x,a x),t x 0)
  have prep : ComputableInPolyTime e d id := by
    obtain ⟨m⟩ := ((computableInPolyTime_id e).prodMk ha).prodMk h0
    exact ⟨{m with outputsFun := fun x => m.outputsFun x}⟩
  exact prep.comp ⟨Turing.traceCore (ea := e) a t M B.outputBoundPoly bound⟩

theorem range_get {α : Type} (l : List α) (d : α) :
    (List.range l.length).map (fun j => l.getD j d) = l := by
  apply List.ext_getElem
  · simp
  · intro i _ hi
    simp [List.getElem?_eq_getElem hi]

end DolloLean.Machine

end

section

open Computability DolloLean.Decision Bio.Dollo1
namespace DolloLean.Machine
set_option linter.unusedSectionVars false

abbrev Word := List (Option Bool)
def tag (w : Word) := w.map Option.isSome
def valBits (w : Word) := w.map (fun b => b.getD false)

theorem encode_length (w : Word) : (w.flatMap symbol).length = 2*w.length := by
  induction w <;> simp_all [symbol, Nat.mul_succ]

theorem unpair (w : Word) (n : ℕ) (d : Bool) :
    (w.flatMap symbol).getD (2*n + d.toNat) false =
    (if d then valBits w else tag w).getD n false := by
  induction w generalizing n with
  | nil => cases d <;> simp [valBits,tag]
  | cons x w ih =>
    cases n with
    | zero => cases d <;> rfl
    | succ n =>
      rw [show 2*(n+1)+d.toNat = (2*n+d.toNat)+2 by omega]
      cases d <;> exact ih n

theorem P.unpack {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e (fun x => pack (f x))) (d : Bool) :
    P e (fun x => if d then valBits (encodeRows (f x)) else tag (encodeRows (f x))) := by
  have n : P e (fun x => (encodeRows (f x)).length) := by
    have l : P e (fun x => (pack (f x)).length / 2) :=
      (ComputableInPolyTime.prodMk h.len (K e 2)).comp computableInPolyTime_div_unary
    exact l.eq fun x => by rw [pack,encode_length]; simp
  refine (n.build (h.up.bit (((K _ 2).mul (I e)).add (K _ d.toNat)))).eq ?_
  intro x
  simp only [pack, unpair]
  convert range_get (if d then valBits (encodeRows (f x)) else tag (encodeRows (f x))) false using 2
  split <;> simp [valBits,tag]

theorem packed {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} : P e f ↔ P e (fun x => pack (f x)) := by
  constructor <;> rintro ⟨m⟩ <;> exact ⟨{m with outputsFun := fun x => m.outputsFun x}⟩

theorem input : P encodeRows (fun f => f) := by
  have t : P encodeRows (fun f => tag (encodeRows f)) :=
    (computableInPolyTime_map (Option.isSome : Option Bool → Bool)).reencode (fun _ => rfl)
  have v : P encodeRows (fun f => valBits (encodeRows f)) :=
    (computableInPolyTime_map (fun b : Option Bool => b.getD false)).reencode (fun _ => rfl)
  apply packed.mpr
  refine (t.len.flat ((t.up.bit (I _)).cons ((v.up.bit (I _)).cons (K _ ([] : Mask))))).eq ?_
  intro f
  unfold pack
  dsimp only
  generalize encodeRows f = w
  simp only [tag, valBits, List.length_map]
  conv => rhs; rw [← range_get w none, List.flatMap_map]
  apply List.flatMap_congr
  intro n hn
  have hi := List.mem_range.mp hn
  simp [List.getElem?_eq_getElem hi, symbol]

def before (w : Word) (j : ℕ) :=
  ((List.range j).filter fun i => !(tag w).getD i false).length

def pick (w : Word) (n : ℕ) :=
  (List.range w.length).flatMap fun i =>
    if (tag w).getD i false && decide (before w i = n) then [(valBits w).getD i false] else []

theorem before_cons (b : Option Bool) (w : Word) (j : ℕ) :
    before (b::w) (j+1) = before w j + (if b.isSome then 0 else 1) := by
  simp only [before, List.range_succ_eq_map, List.filter_cons, tag, List.map_cons,
    List.filter_map, Function.comp_def, List.getD_eq_getElem?_getD, List.getElem?_cons_succ]
  cases b <;> simp

theorem pick_some (b : Bool) (w : Word) (n : ℕ) :
    pick (some b::w) n = (if n = 0 then [b] else []) ++ pick w n := by
  simp only [pick, List.length_cons, List.range_succ_eq_map, List.flatMap_cons,
    List.flatMap_map, before_cons, Option.isSome_some, if_true, Nat.add_zero]
  simp [tag,valBits, show before (some b::w) 0 = 0 by rfl, show (0 = n) = (n = 0) from propext eq_comm]

theorem pick_none (w : Word) (n : ℕ) :
    pick (none::w) n = (match n with | 0 => [] | j+1 => pick w j) := by
  cases n <;> simp [pick, List.range_succ_eq_map, List.flatMap_map,
    before_cons, tag, valBits]

theorem pick_row (r : Mask) (w : Word) (n : ℕ) :
    pick (r.map some ++ none::w) n = (match n with | 0 => r | j+1 => pick w j) := by
  induction r with
  | nil => exact pick_none w n
  | cons b r ih => cases n <;> simp [pick_some,ih]

theorem pick_spec (f : Family) (n : ℕ) : pick (encodeRows f) n = f.getD n [] := by
  induction f generalizing n with
  | nil => simp [pick, encodeRows]
  | cons r f ih =>
    rw [show encodeRows (r::f) = r.map some ++ none::encodeRows f by
      simp [encodeRows], pick_row]
    cases n with
    | zero => rfl
    | succ n => exact ih n

theorem rows_count (f : Family) : before (encodeRows f) (encodeRows f).length = f.length := by
  have aux (r : Mask) (w : Word) :
      before (r.map some ++ none::w) (r.map some ++ none::w).length =
        before w w.length + 1 := by
    induction r with
    | nil => simp [before_cons]
    | cons b r ih => simp only [List.map_cons,List.cons_append,List.length_cons,before_cons,
        Option.isSome_some, if_true, Nat.add_zero, ih]
  induction f with
  | nil => rfl
  | cons r f ih =>
    rw [show encodeRows (r::f) = r.map some ++ none::encodeRows f by simp [encodeRows],aux,ih]
    rfl


namespace P
theorem tags {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => tag (encodeRows (f x))) :=
  (packed.mp h).unpack false
theorem vals {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => valBits (encodeRows (f x))) :=
  (packed.mp h).unpack true
theorem size {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => (encodeRows (f x)).length) :=
  h.tags.len.eq fun x => by simp [tag]
theorem prior {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} (h : P e f) (ha : P e a) :
    P e (fun x => before (encodeRows (f x)) (a x)) :=
  ha.count (h.tags.up.bit (I e)).neg
theorem rows {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => (f x).length) :=
  (h.prior h.size).eq fun x => rows_count (f x)
theorem row {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} (h : P e f) (ha : P e a) : P e (fun x => (f x).getD (a x) []) :=
  (h.size.flat (((h.tags.up.bit (I e)).both ((h.up.prior (I e)).same ha.up)).cond
    ((h.vals.up.bit (I e)).cons (K _ ([] : Mask))) (K _ ([] : Mask)))).eq
      fun x => pick_spec (f x) (a x)

theorem singleton {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} (h : P e u) : P e (fun x => [u x]) := by
  apply packed.mpr
  refine ((h.len.flat ((K _ true).cons ((h.up.bit (I e)).cons (K _ ([] : Mask))))).app
    (K _ [false,false])).eq ?_
  intro x
  simp only [pack, encodeRows, List.flatMap_cons, List.flatMap_nil, List.append_nil,
    List.flatMap_append, List.flatMap_map]
  conv => rhs; lhs; arg 2; rw [← range_get (u x) false]
  rw [List.flatMap_map]
  rfl

theorem cat {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {g : X → Family} (h : P e f) (hg : P e g) : P e (fun x => f x ++ g x) := by
  apply packed.mpr
  exact ((packed.mp h).app (packed.mp hg)).eq fun x => by simp [pack,encodeRows]

theorem families {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (ha : P e a) {r : X × ℕ → Family} (hr : P (idx e) r) :
    P e (fun x => (List.range (a x)).flatMap fun j => r (x,j)) := by
  apply packed.mpr
  exact (ha.flat (packed.mp hr)).eq fun x => by simp [pack,encodeRows,List.flatMap_assoc]

theorem each {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) {r : X → Mask → Family}
    (hr : P (idx e) (fun y => r y.1 ((f y.1).getD y.2 []))) :
    P e (fun x => (f x).flatMap (r x)) := by
  refine (h.rows.families hr).eq fun x => ?_
  conv => rhs; arg 2; rw [← range_get (f x) []]
  rw [List.flatMap_map]

theorem every {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) {r : X → Mask → Bool}
    (hr : P (idx e) (fun y => r y.1 ((f y.1).getD y.2 []))) :
    P e (fun x => (f x).all (r x)) := by
  refine (h.rows.all hr).eq fun x => ?_
  conv => rhs; arg 1; rw [← range_get (f x) []]
  rw [List.all_map]
  rfl

theorem select {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) {r : X → Mask → Bool}
    (hr : P (idx e) (fun y => r y.1 ((f y.1).getD y.2 []))) :
    P e (fun x => (f x).filter (r x)) := by
  refine (h.each (r := fun x s => if r x s then [s] else [])
    (hr.cond (h.up.row (I e)).singleton (K _ ([] : Family)))).eq fun x => ?_
  induction f x with
  | nil => rfl
  | cons b l ih => cases hb : r x b <;> simp [hb,ih]
end P
end DolloLean.Machine

end

section

open Computability DolloLean.Decision Bio.Dollo1
namespace DolloLean.Machine
set_option linter.unusedSectionVars false

theorem zip_idx (r s : Mask) :
    (List.range (min r.length s.length)).map (fun i => (r.getD i false,s.getD i false)) =
    r.zip s := by
  apply List.ext_getElem
  · simp
  intro i _ hi
  simp only [List.length_zip,lt_min_iff] at hi
  simp [List.getElem?_eq_getElem hi.1,List.getElem?_eq_getElem hi.2]

namespace P
theorem minN {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {b : X → ℕ} (ha : P e a) (hb : P e b) : P e (fun x => min (a x) (b x)) :=
  ((ha.lt hb).cond ha hb).eq fun x => by
    simp only [decide_eq_true_eq]; split <;> omega

theorem ov {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} {v : X → Mask} (h : P e u) (i : P e v) : P e (fun x => overlaps (u x) (v x)) := by
  refine ((h.len.minN i.len).any ((h.up.bit (I e)).both (i.up.bit (I e)))).eq fun x => ?_
  rw [overlaps, ← zip_idx, List.any_map]
  rfl

theorem diff {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} {v : X → Mask} (h : P e u) (i : P e v) : P e (fun x => difference (u x) (v x)) := by
  refine ((h.len.minN i.len).build ((h.up.bit (I e)).both (i.up.bit (I e)).neg)).eq fun x => ?_
  rw [difference, ← zip_idx, List.map_map]
  rfl

theorem union {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} {v : X → Mask} (h : P e u) (i : P e v) : P e (fun x => join (u x) (v x)) := by
  refine ((h.len.minN i.len).build ((h.up.bit (I e)).either (i.up.bit (I e)))).eq fun x => ?_
  rw [join, ← zip_idx, List.map_map]
  rfl

theorem nonzero {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} (h : P e u) : P e (fun x => (u x).any id) := by
  refine (h.len.any (h.up.bit (I e))).eq fun x => ?_
  conv => rhs; arg 1; rw [← range_get (u x) false]
  rw [List.any_map]
  rfl

theorem crosses {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} {v : X → Mask} (h : P e u) (i : P e v) : P e (fun x => cross (u x) (v x)) :=
  ((h.ov i).both (h.diff i).nonzero).both (i.diff h).nonzero

theorem lam {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => laminar (f x)) := by
  unfold laminar
  apply h.every
  apply h.up.every
  exact ((h.up.row (I e)).up.crosses (h.up.up.row (I _))).neg

theorem equal {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {u : X → Mask} {v : X → Mask} (h : P e u) (i : P e v) : P e (fun x => decide (u x = v x)) := by
  refine ((h.len.same i.len).both
    (h.len.all ((h.up.bit (I e)).beq (i.up.bit (I e))))).eq fun x => ?_
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.and_eq_true,decide_eq_true_eq,List.all_eq_true,List.mem_range,beq_iff_eq]
  constructor
  · rintro ⟨hl,he⟩
    apply List.ext_getElem hl
    intro j hj hj'
    simpa only [List.getD_eq_getElem _ _ hj, List.getD_eq_getElem _ _ hj'] using he j hj
  · intro he; simp [he]

end P

def lastAt (f : Family) (i : ℕ) :=
  (List.range f.length).all fun j =>
    !(decide (i < j) && decide (f.getD i [] = f.getD j []))

theorem last_zero (r : Mask) (f : Family) :
    lastAt (r::f) 0 = true ↔ r ∉ f := by
  simp [lastAt,List.range_succ_eq_map,List.all_map, Function.comp_def, List.mem_iff_getElem]
  apply forall_congr'; intro x; apply forall_congr'; intro hx
  rw [List.getElem?_eq_getElem hx, Option.getD_some, eq_comm]

theorem last_succ (r : Mask) (f : Family) (i : ℕ) :
    lastAt (r::f) (i+1) = lastAt f i := by
  simp [lastAt,List.range_succ_eq_map,List.all_map,Function.comp_def]

theorem dedup_idx (f : Family) :
    (List.range f.length).flatMap (fun i => if lastAt f i then [f.getD i []] else []) = f.dedup := by
  induction f with
  | nil => rfl
  | cons r f ih =>
    simp only [List.length_cons,List.range_succ_eq_map,List.flatMap_cons,List.flatMap_map,
      last_zero,last_succ,List.dedup_cons]
    change (if r ∉ f then [r] else []) ++ (List.range f.length).flatMap (fun i => if lastAt f i then [f.getD i []] else []) = _
    rw [ih]
    split <;> simp_all

theorem P.dedup {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => (f x).dedup) := by
  have hl : P (idx e) (fun y => lastAt (f y.1) y.2) :=
    h.up.rows.all (((I e).up.lt (I _)).both
      ((h.up.row (I e)).up.equal (h.up.up.row (I _)))).neg
  exact (h.rows.families (hl.cond (h.up.row (I e)).singleton (K _ ([] : Family)))).eq
    fun x => dedup_idx (f x)
end DolloLean.Machine



end

section

open Computability DolloLean.Decision Bio.Dollo1
namespace DolloLean.Machine
set_option linter.unusedSectionVars false


def extendMask (r acc s : Mask) := if overlaps r s then join acc s else acc
def scan (f : Family) (r : Mask) := f.foldl (extendMask r) r

theorem scan_length (f : Family) (r : Mask) : (scan f r).length ≤ r.length := by
  suffices aux : ∀ a : Mask, (f.foldl (extendMask r) a).length ≤ a.length from aux r
  induction f with
  | nil => intro; exact le_rfl
  | cons t f ih =>
    intro a
    rw [List.foldl_cons]
    apply (ih _).trans
    unfold extendMask
    split <;> simp [join]

theorem scan_step (f : Family) (r : Mask) (i : ℕ) :
    scan (f.take (i+1)) r = extendMask r (scan (f.take i) r) (f.getD i []) := by
  by_cases hi : i < f.length
  · rw [List.take_succ_eq_append_getElem hi, List.getD_eq_getElem _ _ hi]
    simp only [scan, List.foldl_append, List.foldl_cons, List.foldl_nil]
  · rw [List.take_of_length_le (by omega : f.length ≤ i+1),
      List.take_of_length_le (by omega : f.length ≤ i), List.getD_eq_getElem?_getD,
      List.getElem?_eq_none (by omega)]
    simp [extendMask,overlaps]

theorem P.scanP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {u : X → Mask} (hf : P e f) (hu : P e u) : P e (fun x => scan (f x) (u x)) := by
  let t := fun x i => scan ((f x).take i) (u x)
  have r := (hf.lift t).row (pos e t)
  have s := state e t
  have step := (((hu.lift t).ov r).cond (s.union r) s)
  refine (loop t hf.rows hu.len (hu.eq ?_) (step.eq ?_) ?_).eq ?_
  · intro x; simp [t,scan]
  · intro x; exact (scan_step _ _ _).symm
  · intro x i _; exact scan_length _ _
  · intro x; simp [t]

theorem P.componentP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} {u : X → Mask} (ha : P e a) (hf : P e f) (hu : P e u) :
    P e (fun x => component (a x) (f x) (u x)) := by
  let t := fun x i => iterate (scan (f x)) i (u x)
  apply loop t ha hu.len hu
  · exact ((hf.lift t).scanP (state e t)).eq fun x => (iter_succ _ _ _).symm
  · intro x j _
    unfold t
    induction j with
    | zero => exact le_rfl
    | succ j ih =>
      rw [iter_succ]
      exact (scan_length _ _).trans (ih (by omega))

theorem P.cands {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {g : X → Family} (hf : P e f) (hg : P e g) :
    P e (fun x => candidates (f x) (g x)) := by
  unfold candidates
  apply hg.cat
  apply hg.each
  apply hf.up.each
  have d := (hg.up.row (I e)).up
  have s := hf.up.up.row (I (idx e))
  exact (d.crosses s).cond ((d.union s).singleton.cat (d.diff s).singleton)
    (K _ ([] : Family))


theorem wrapped {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {o : X → Option Family} : P e o ↔ P e (fun x => wrap (o x)) := by
  constructor <;> rintro ⟨m⟩ <;> exact ⟨{m with outputsFun := fun x => m.outputsFun x}⟩

theorem P.live {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {o : X → Option Family} (h : P e o) : P e (fun x => (o x).isSome) :=
  ((wrapped.mp h).bit (K e 0)).eq fun _ => rfl

theorem P.buffer {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {o : X → Option Family} (h : P e o) : P e (fun x => (o x).getD []) :=
  packed.mpr (wrapped.mp h).tail

theorem P.someP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (h : P e f) : P e (fun x => some (f x)) :=
  wrapped.mpr ((K e true).cons (packed.mp h))

theorem P.roundP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {o : X → Option Family} (hf : P e f) (ho : P e o) :
    P e (fun x => closeRound (f x) (o x)) := by
  have c := (hf.cands ho.buffer).dedup
  refine ((ho.live.both c.lam).cond c.someP (K e (none : Option Family))).eq fun x => ?_
  cases o x <;> simp [closeRound]
end DolloLean.Machine

end

section

open Computability DolloLean.Decision Bio.Dollo1
namespace DolloLean.Machine
set_option linter.unusedSectionVars false


theorem pack_size {k : ℕ} {F : Dollo.Family (Fin k)} {l : Family} (h : Rep l F) :
    (pack l).length = 2 * (l.length * (k+1)) := by
  rw [pack,encode_length,encodeRows,List.length_flatMap]
  have hm : ∀ r ∈ l, (r.map some ++ [none]).length = k+1 := by
    intro r hr
    obtain ⟨A,_,rfl⟩ := (h r).mp hr
    simp [mask]
  rw [List.map_congr_left hm]
  simp [List.map_const']

theorem live_size {k : ℕ} {Q : Dollo.Family (Fin k)} {o : Option Family}
    (h : Good o Q) : (wrap o).length ≤ 2*((k^2+1)*(k+1))+1 := by
  cases o with
  | none => simp [wrap,pack,encodeRows]
  | some l =>
    have hl := live_bound h
    simp only [wrap,Option.getD_some,List.length_cons,pack_size h.1]
    gcongr

def start (k : ℕ) (l : Family) (s : Mask) :=
  let w := component k l s
  some [w,difference w s].dedup

theorem seed_size {k : ℕ} {l : Family} {F : Dollo.Family (Fin k)} (hf : Rep l F)
    (S : Set (Fin k)) (i : ℕ) :
    (wrap (iterate (closeRound l) i (start k l (mask S)))).length ≤
      2*((k^2+1)*(k+1))+1 := by
  simp only [start, component_spec hf, diff_mask]
  exact live_size (rounds_spec hf (Dollo.component F S) S i)

theorem P.square {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} (h : P e a) : P e (fun x => a x ^ 2) :=
  (h.mul h).eq fun _ => (pow_two _).symm

theorem P.pass {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} {u : X → Mask} (ha : P e a) (hf : P e f) (hu : P e u)
    (hr : ∀ x, ∃ F : Dollo.Family (Fin (a x)), Rep (f x) F)
    (hs : ∀ x, ∃ S : Set (Fin (a x)), mask S = u x) :
    P e (fun x => passes (a x) (f x) (u x)) := by
  let z := fun x => start (a x) (f x) (u x)
  let o := fun x i => iterate (closeRound (f x)) i (z x)
  let t := fun x i => wrap (o x i)
  have hw := ha.componentP hf hu
  have h0 : P e z := (hw.singleton.cat (hw.diff hu).singleton).dedup.someP
  have hq : P (ctx e t) (fun p => o p.1 p.2) := wrapped.mpr (state e t)
  have step : P (ctx e t) (fun p => t p.1 (p.2+1)) := by
    apply (wrapped (o := fun p : X × ℕ => o p.1 (p.2+1))).mp
    exact ((hf.lift t).roundP hq).eq fun p => (iter_succ _ _ _).symm
  have cap := ((K e 2).mul ((ha.square.add (K e 1)).mul (ha.add (K e 1)))).add (K e 1)
  have h : P e (fun x => o x (a x ^ 2 + 2)) := by
    apply wrapped.mpr
    apply loop t (ha.square.add (K e 2)) cap (wrapped.mp h0) step
    intro x j _
    obtain ⟨F,hF⟩ := hr x
    obtain ⟨S,hS⟩ := hs x
    unfold t o z
    rw [← hS]
    exact seed_size hF S j
  exact h.live

theorem exists_mask {k : ℕ} (s : Mask) (h : s.length = k) :
    ∃ S : Set (Fin k), mask S = s := by
  subst k
  refine ⟨{i | s.get i = true}, ?_⟩
  unfold mask
  conv => rhs; rw [← List.ofFn_get s]
  congr 1
  funext i
  apply Bool.eq_iff_iff.mpr
  exact @decide_eq_true_iff _ (Classical.propDecidable _)

def resize (k : ℕ) (s : Mask) := if s.length = k then s else List.replicate k false

theorem P.resizeP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {a : X → ℕ} {u : X → Mask} (ha : P e a) (hu : P e u) :
    P e (fun x => resize (a x) (u x)) := by
  have hz : P e (fun x => List.replicate (a x) false) :=
    (ComputableInPolyTime.prodMk ha (K e false)).comp computableInPolyTime_list_replicate
  exact ((hu.len.same ha).cond hu hz).eq fun x => by simp [resize]

theorem P.thinP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} (ha : P e a) (hf : P e f)
    (hr : ∀ x, ∃ F : Dollo.Family (Fin (a x)), Rep (f x) F) :
    P e (fun x => thin (a x) (f x)) := by
  have hs := ha.up.resizeP (hf.up.row (I e))
  have hp := ha.up.pass hf.up hs (fun y => hr y.1) (fun y => exists_mask _ (by
    unfold resize; split <;> simp_all))
  refine (hf.select (r := fun x s => !passes (a x) (f x) (resize (a x) s)) hp.neg).eq ?_
  intro x
  apply List.filter_congr
  intro s hs
  obtain ⟨F,hF⟩ := hr x
  obtain ⟨S,_,rfl⟩ := (hF s).mp hs
  simp [resize,mask]
end DolloLean.Machine

end

section

open Computability DolloLean.Decision Bio.Dollo1
namespace DolloLean.Machine
set_option linter.unusedSectionVars false


theorem P.peel {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} (ha : P e a) (hf : P e f)
    (hr : ∀ x, ∃ F : Dollo.Family (Fin (a x)), Rep (f x) F) :
    P e (fun x => iterate (thin (a x)) (f x).length (f x)) := by
  let l := fun x i => iterate (thin (a x)) i (f x)
  let t := fun x i => pack (l x i)
  have rep (x : X) (i : ℕ) : ∃ F : Dollo.Family (Fin (a x)), Rep (l x i) F := by
    obtain ⟨F,hF⟩ := hr x
    exact ⟨_,peel_spec hF i⟩
  have hs : P (ctx e t) (fun p => l p.1 p.2) := packed.mpr (state e t)
  have step : P (ctx e t) (fun p => t p.1 (p.2+1)) := by
    apply (packed (f := fun p : X × ℕ => l p.1 (p.2+1))).mp
    exact ((ha.lift t).thinP hs (fun p => rep p.1 p.2)).eq fun _ => (iter_succ _ _ _).symm
  apply packed.mpr
  apply loop t hf.rows (packed.mp hf).len (packed.mp hf) step
  intro x i _
  obtain ⟨F,hF⟩ := hr x
  unfold t l
  rw [pack_size hF, pack_size (peel_spec hF i)]
  have h := shrink (a x) i (f x)
  gcongr

theorem P.width {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (hf : P e f) : P e (fun x => Dollo.width (f x)) :=
  (hf.row (K e 0)).len.eq fun x => by cases f x <;> rfl

theorem P.column {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} {a : X → ℕ} (hf : P e f) (ha : P e a) :
    P e (fun x => (f x).map (fun r => r[a x]?.getD false)) := by
  refine (hf.rows.build ((hf.up.row (I e)).bit ha.up)).eq fun x => ?_
  conv => rhs; arg 2; rw [← range_get (f x) []]
  rw [List.map_map]
  rfl

theorem P.columns {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (hf : P e f) : P e (fun x => cols (f x)) := by
  apply P.dedup
  refine (hf.width.families (hf.up.column (I e)).singleton).eq fun x => ?_
  dsimp only
  induction List.range (Dollo.width (f x)) with
  | nil => rfl
  | cons j l ih => simp [ih]

theorem P.empty {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (hf : P e f) : P e (fun x => (f x).isEmpty) :=
  (hf.rows.same (K e 0)).eq fun x => by cases f x <;> simp

theorem P.acceptP {X : Type} {Γ : Type} {e : X → List Γ} [Finite Γ] {f : X → Family} (hf : P e f) : P e (fun x => accept (f x)) := by
  have hd := hf.rows.peel hf.columns (fun x => ⟨_,cols_spec (f x)⟩)
  have rect := hf.every (r := fun x r => decide (r.length = Dollo.width (f x)))
    ((hf.up.row (I e)).len.same hf.width.up)
  refine ((hf.empty.neg.both rect).cond hd.empty (K e false)).eq fun x => ?_
  cases f x with
  | nil => rfl
  | cons r rs =>
    simp [accept,cols,Dollo.width]
    rfl

theorem machine : Nonempty (Turing.TM2ComputableInPolyTime matrixEncoding.encode
    encodeBool accept) := input.acceptP

theorem inP : InP matrixEncoding OneDollo :=
  inP_of_implementation accept correct machine

end DolloLean.Machine

theorem Bio.persistent_phylogeny_1_dollo_complexity.proof :
    Bio.Dollo1.InP Bio.Dollo1.matrixEncoding Bio.Dollo1.OneDollo ∨
      Bio.Dollo1.NPComplete Bio.Dollo1.matrixEncoding Bio.Dollo1.OneDollo :=
  Or.inl DolloLean.Machine.inP



end

/-

                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

-/
