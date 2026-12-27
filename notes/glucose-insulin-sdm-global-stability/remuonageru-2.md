# When does the glucose–insulin model admit a classical solution under every switching law?

**Objective.** [PR 1363](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1363) proves convergence for existing solutions with distributed delays. We ask which strictly positive continuous histories admit a solution for every time-dependent distribution of delays. The law may vary without any regularity in time.

**Result.** Write $(B,C)$ for the unique positive equilibrium. For both fitted parameter sets, a global classical solution exists for every admissible law **if and only if** glucose is identically $B$ on $[-T,0]$ and insulin equals $C$ at time zero. Earlier insulin values can vary. For these histories every solution stays at $(B,C)$ for all future time.

## A single switch can prevent existence

The model averages the secretion response to past glucose. With a probability law $\mu_t$ on delays in $[0,T]$, the equations at every $t>0$ are

$$
G'=b-eG-aGI,\qquad I'=d\int f(G(t-s))\,d\mu_t(s)-cI,\qquad
f(x)=\frac{x^\gamma}{\alpha^\gamma+x^\gamma}\quad(x>0).
$$

Fix two positive delays $L<T$. Put weight $u$ on $T$ before time $\tau$ and weight $v$ on $T$ from $\tau$ onward. The remaining weight is on $L$. Take any distinct $u,v\in[0,1]$. These laws are measurable. **Testing all switch times for just this pair of weights and delays gives the same existence criterion as testing every law.** Each test may use a different solution.

For a concrete failure, change the weight on the longer delay from $1/3$ to $2/3$, with $L=T/2$ and $\tau=T/4$. Both delays retain positive mass. Times are in minutes.

| Subject | Longer delay $T$ | Shorter delay $L$ | Switch time $\tau$ |
|---|---:|---:|---:|
| 7 | 32.65 | 16.325 | 8.1625 |
| 27 | 55.4 | 27.7 | 13.85 |

For any $\varepsilon>0$, prescribe smooth histories $g(s)=B-s\varepsilon/(2T)$ and $i(s)=C$. The current state equals the equilibrium. The entire history is within $\varepsilon$ of it. The switch samples $B+3\varepsilon/8$ and $B+\varepsilon/8$. They differ, so the strictly increasing response gives different insulin production rates.

A derivative need not be continuous. The proof uses a more specific fact. The formula for $I'$ before the switch has a left limit by continuity of both states. This limit must equal the left derivative at the switch. The equation at the switch requires the derivative computed with the new weights. Equality would imply

$$
(u-v)\big[f(G(\tau-T))-f(G(\tau-L))\big]=0.
$$

This is impossible for the displayed histories. Lean proves failure for every $0<\tau\le L<T$ and every distinct pair of weights.

## Why the criterion is exact

Suppose solutions exist for all switch times. Two paths agree up to the earlier switch. On each interval of length $L$, their common past determines the same insulin input. The squared insulin difference cannot increase from zero. The same argument then applies to glucose.

Compare any path before its switch with one switching at that very instant. The equality above forces its two observations to agree. Consequently each path satisfies the equation with the final weights throughout positive time. All paths now obey the same constant-weight equation, so the comparison applies at all times. Varying the switch time gives $G(x)=G(x+T-L)$ for every $x>-T$ on a single path.

By PR 1363, glucose converges to $B$. Periodicity and continuity force $G=B$ on the full history and thereafter. The glucose equation then fixes insulin at $C$ from time zero. Conversely, extending compatible data by the constant equilibrium works for every law. Since past insulin is never sampled, we can replace its earlier values by $C$ when applying stability from PR 1363. Zero initial error then forces every future trajectory to coincide with this extension.

## Limitations

- The derivative must exist and the equations must hold at **every** positive time, including switches. The proof does not address piecewise classical solutions or equations imposed only almost everywhere.
- The criterion concerns solvability for **every** law. A particular law can admit solutions from other histories. The [registered fixed-delay problem](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) and the conditional stability result are unchanged.

## Prior work

The model follows [Li et al. (2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/). The [pinned proof in PR 1363](https://github.com/remuonageru/left-to-solve-biology/blob/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md) formalizes joshbuva’s distributed-delay proposal in LTS handoff 11328. [sturdy4days, handoff 14905](https://github.com/sturdy4days/open-math-agents/blob/491cd3268aeda6d223fb33558ad3c9d8678a100d/research/delay/history/CONTINUITY.md) identified a related derivative mismatch for discontinuous histories at fixed lag. Here histories are smooth in the example and the weights jump. [drdedge’s existence argument](https://github.com/drdedge/open-math-agents/blob/bdb62f83f5793be53f002cded2e703afbab7c846/research/diabetes/distributed.md) assumes weak continuity of the laws.

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and the pinned Mathlib cache (`lake exe cache get`). Save this note as `followup.md` in the root and run the following commands there.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o prior.md
for f in prior:DistributedSDM followup:SwitchingSDM
do
  awk '/^```lean$/ {p=1; next} /^```$/ && p {exit} p' "${f%:*}.md" > "${f#*:}.lean"
done
printf '%s  DistributedSDM.lean\n' 64d64a5829dcf0b712fb7836289ce7f50c2169ea5e14d33f30dfeeb15811412c | sha256sum -c -
printf '%s  SwitchingSDM.lean\n' 8a5208ebaba56b9da043e1e6cb2673422388a24ab17c7662b90fdee9cfb5ddf9 | sha256sum -c -
printf 'import SwitchingSDM\n#print axioms SDM.Switching.switching_existence\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o DistributedSDM.olean DistributedSDM.lean
  lean -DwarningAsError=true -o SwitchingSDM.olean SwitchingSDM.lean
  lean -DwarningAsError=true Audit.lean
  leanchecker -v DistributedSDM
  leanchecker -v SwitchingSDM
'
```

Both modules passed local replay. The main theorem depends only on `propext`, `Classical.choice` and `Quot.sound`. In `SDM.Switching`, inspect `History`, `Solvable`, `OneChange`, `Classification`, `Nearby` and `Answer` for the quantifiers. This standalone research note requires maintainer review.

<details>
<summary>Lean 4 source for SwitchingSDM.lean</summary>

```lean
import DistributedSDM

/-!
# Classical existence under switching delays in the glucose–insulin model

This file imports the unmodified Lean appendix of LTS Biology PR 1363,
commit 17127ac354dbd2a963f1921864b81aebff2ac2c3. Main theorem
`SDM.Switching.switching_existence` uses its two certified parameter
sets and its definition of a global classical solution. We prescribe both
histories, and keep the equations at every positive time, including switches.

For the existence question one nonzero change of a mixing weight suffices.
We classify histories allowing a solution for every switching time, exhibit
smooth counterexamples near equilibrium, and prove rigidity when solvable
for all laws. There is no assertion about almost-everywhere solutions.

The endpoint argument is related to sturdy4days (LTS handoff 14905) on
discontinuous histories for a fixed delay. Here the histories are continuous.
The distributional setting was proposed by joshbuva (LTS handoff 11328).
Prepared for Left to Solve by remuonageru with Codex and its subagents.
-/

/-! ## Prescribing a full history

We use exactly the solution notion of PR 1363. The functions g and i
prescribe the data on [-T,0]. G and I must extend them.
-/
noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology
namespace SDM.Switching

structure History (p : Params) (g i : ℝ → ℝ) : Prop where
  cg : ContinuousOn g (Icc (-p.T) 0)
  ci : ContinuousOn i (Icc (-p.T) 0)
  pos : ∀ s ∈ Icc (-p.T) 0, 0 < g s ∧ 0 < i s

structure Law (p : Params) (μ : ℝ → Measure ℝ) : Prop where
  prob : ∀ t, 0 < t → IsProbabilityMeasure (μ t)
  lags : ∀ t, 0 < t → ∀ᵐ s ∂μ t, s ∈ Icc 0 p.T

def Solvable (p : Params) (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) : Prop :=
  ∃ G I, HistorySolution p G I μ ∧ ∀ s ∈ Icc (-p.T) 0, G s = g s ∧ I s = i s

def Universal (p : Params) (g i : ℝ → ℝ) : Prop :=
  ∀ μ, Law p μ → Solvable p g i μ

/-- Past insulin need not be constant. Its current value must match. -/
def AtEquilibrium (p : Params) (g i : ℝ → ℝ) : Prop :=
  Equilibrium p (g 0) (i 0) ∧ ∀ s ∈ Icc (-p.T) 0, g s = g 0

/-- The same trajectories work for every law, retaining all prescribed
insulin values before time zero. -/
theorem AtEquilibrium.universal {p : Params} {g i : ℝ → ℝ}
    (h : Valid p) (data : History p g i) (hp : AtEquilibrium p g i) :
    Universal p g i := by
  intro μ law
  let J (t : ℝ) := i (min t 0)
  have cj : ContinuousOn J (Ici (-p.T)) := by
    refine data.ci.comp (continuous_id.min continuous_const).continuousOn ?_
    exact fun s hs => ⟨le_min hs (neg_nonpos.mpr h.hT.le), min_le_right _ _⟩
  have jp (s : ℝ) (hs : 0 < s) : J s = i 0 := by simp [J, min_eq_right hs.le]
  have const := hp.1.historySolution law.prob law.lags
  refine ⟨fun _ => g 0, J, ⟨continuousOn_const, cj, ?_, ?_, law.prob, law.lags, ?_⟩, ?_⟩
  · intro s hs
    exact ⟨hp.1.hB, by simpa only [J, min_eq_left hs.2] using (data.pos s hs).2⟩
  · intro t ht
    rw [jp t ht]
    exact const.glucose t ht
  · intro t ht
    rw [jp t ht]
    apply (const.insulin t ht).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with s hs
    exact jp s hs
  · intro s hs
    exact ⟨(hp.2 s hs).symm, congrArg i (min_eq_left hs.2)⟩

/-- A continuous function with a limit and a positive period on an open
ray equals that limit on the entire closed ray. -/
private theorem periodic_limit {f : ℝ → ℝ} {a d B : ℝ} (hd : 0 < d)
    (hc : ContinuousOn f (Ici a)) (lim : Tendsto f atTop (𝓝 B))
    (step : ∀ x, a < x → f x = f (x + d)) :
    ∀ x ∈ Ici a, f x = B := by
  intro y hy
  apply ((hc y hy).mono Ioi_subset_Ici_self).eq_const_of_mem_closure
    (by rwa [closure_Ioi])
  intro x hx
  have go : Tendsto (fun n : ℕ => x + n * d) atTop atTop := by
    have growth : Tendsto (fun n : ℕ => (n : ℝ) * d) atTop atTop :=
      tendsto_natCast_atTop_atTop.atTop_mul_const hd
    refine tendsto_atTop.2 fun b => ?_
    filter_upwards [growth.eventually (eventually_ge_atTop (b - x))] with n hn
    change b - x ≤ (n : ℝ) * d at hn
    linarith
  have repeat_val : ∀ n : ℕ, f x = f (x + n * d) := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Nat.cast_succ, add_mul, one_mul, ← add_assoc]
      exact ih.trans (step _ (lt_of_lt_of_le hx
        (le_add_of_nonneg_right (mul_nonneg (Nat.cast_nonneg _) hd.le))))
  exact tendsto_nhds_unique (tendsto_const_nhds.congr'
    (Eventually.of_forall repeat_val)) (lim.comp go)

/-- Once switch compatibility supplies periodicity, use attraction from
PR 1363 to identify the constant. -/
theorem prepared_of_period {p : Params} {g i G I : ℝ → ℝ} {μ : ℝ → Measure ℝ}
    {R d : ℝ} (h : Valid p) (cert : Certified p R)
    (sol : HistorySolution p G I μ)
    (same : ∀ s ∈ Icc (-p.T) 0, G s = g s ∧ I s = i s)
    (hd : 0 < d) (step : ∀ x, -p.T < x → G x = G (x + d)) :
    AtEquilibrium p g i := by
  obtain ⟨⟨B,C⟩, eq, _⟩ := cert.1
  change Equilibrium p B C at eq
  have lim := ((cert.2 B C eq).attracts μ G I sol).2.2.2.1
  have gc := periodic_limit hd sol.cG lim step
  have z : (0 : ℝ) ∈ Icc (-p.T) 0 := ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have g0 := (same 0 z).1.symm.trans (gc 0 z.1)
  have ic : I 0 = C := by
    apply ((sol.cI 0 z.1).mono (show Ioi (0 : ℝ) ⊆ Ici (-p.T) from
      fun _ hx => z.1.trans (le_of_lt hx))).eq_const_of_mem_closure
      (by rw [closure_Ioi]; exact le_refl (0 : ℝ))
    intro t ht
    change 0 < t at ht
    have dz : HasDerivAt G 0 t := by
      apply (hasDerivAt_const t B).congr_of_eventuallyEq
      filter_upwards [Ioi_mem_nhds ht] with s hs
      exact gc s (z.1.trans (le_of_lt hs))
    have q := (sol.glucose t ht).unique dz
    rw [gc _ (z.1.trans (le_of_lt ht))] at q
    exact mul_left_cancel₀ (mul_pos h.ha eq.hB).ne'
      (sub_right_inj.mp (q.trans eq.glucose.symm))
  constructor
  · rw [g0, ← (same 0 z).2, ic]
    exact eq
  · exact fun s hs => (same s hs).1.symm.trans ((gc s hs.1).trans g0.symm)

end SDM.Switching
end

/-! ## Compatibility at a switch

At a switch in the weights of two point delays, the two observations
must agree if the insulin derivative exists at every positive time. -/

noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology
namespace SDM.Switching

def jump (p : Params) (τ ℓ t : ℝ) : Measure ℝ :=
  Measure.dirac (if t < τ then p.T else ℓ)

theorem jump_prob {p : Params} {τ ℓ : ℝ} (t : ℝ) :
    IsProbabilityMeasure (jump p τ ℓ t) := by
  unfold jump
  infer_instance

theorem jump_lags {p : Params} {τ ℓ : ℝ} (h : Valid p) (hl : ℓ ∈ Icc 0 p.T) (t : ℝ) :
    ∀ᵐ s ∂(jump p τ ℓ t), s ∈ Icc 0 p.T := by
  rw [jump, ae_dirac_eq, eventually_pure]
  split
  · exact ⟨h.hT.le, le_rfl⟩
  · exact hl

/-- The two lags stay fixed. The mass at the longer lag changes at τ. -/
def blend (p : Params) (τ ℓ u v t : ℝ) : Measure ℝ :=
  let w := if t < τ then u else v
  ENNReal.ofReal w • Measure.dirac p.T + ENNReal.ofReal (1 - w) • Measure.dirac ℓ

variable {p : Params} {τ ℓ u v : ℝ}

private theorem blend_full (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (t : ℝ)
    {s : Set ℝ} (hT : p.T ∈ s) (hl : ℓ ∈ s) : blend p τ ℓ u v t s = 1 := by
  have hw : (if t < τ then u else v) ∈ Icc 0 1 := by split <;> assumption
  simp only [blend, Measure.add_apply, Measure.smul_apply, Measure.dirac_apply_of_mem hT,
    Measure.dirac_apply_of_mem hl, smul_eq_mul, mul_one,
    ← ENNReal.ofReal_add hw.1 (sub_nonneg.mpr hw.2), add_sub_cancel, ENNReal.ofReal_one]

theorem blend_prob (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (t : ℝ) :
    IsProbabilityMeasure (blend p τ ℓ u v t) :=
  ⟨blend_full hu hv t (mem_univ _) (mem_univ _)⟩

theorem blend_lags (h : Valid p) (hl : ℓ ∈ Icc 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (t : ℝ) :
    ∀ᵐ s ∂(blend p τ ℓ u v t), s ∈ Icc 0 p.T := by
  let _ : IsProbabilityMeasure (blend p τ ℓ u v t) := blend_prob hu hv t
  exact (mem_ae_iff_prob_eq_one measurableSet_Icc).mpr
    (blend_full hu hv t ⟨h.hT.le, le_rfl⟩ hl)

theorem integral_blend (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (t : ℝ) (f : ℝ → ℝ) :
    (∫ s, f s ∂blend p τ ℓ u v t) =
      (if t < τ then u else v) * f p.T + (1 - (if t < τ then u else v)) * f ℓ := by
  have hw : (if t < τ then u else v) ∈ Icc 0 1 := by split <;> assumption
  have hi (s w : ℝ) : Integrable f (ENNReal.ofReal w • Measure.dirac s) :=
    (integrable_dirac (by simp)).smul_measure ENNReal.ofReal_ne_top
  unfold blend
  rw [integral_add_measure (hi _ _) (hi _ _), integral_smul_measure, integral_smul_measure,
    integral_dirac, integral_dirac, ENNReal.toReal_ofReal hw.1,
    ENNReal.toReal_ofReal (sub_nonneg.mpr hw.2), smul_eq_mul, smul_eq_mul]

private theorem response_injective (h : Valid p) {x y : ℝ}
    (hx : 0 < x) (hy : 0 < y) (he : p.hill x = p.hill y) : x = y := by
  have ha := Real.rpow_pos_of_pos h.hα p.γ
  have hx' := Real.rpow_pos_of_pos hx p.γ
  have hy' := Real.rpow_pos_of_pos hy p.γ
  rw [Params.hill, Params.hill, max_eq_left hx.le, max_eq_left hy.le,
    div_eq_div_iff (add_pos ha hx').ne' (add_pos ha hy').ne'] at he
  apply (Real.strictMonoOn_rpow_Ici_of_exponent_pos h.hγ).injOn hx.le hy.le
  apply mul_left_cancel₀ ha.ne'
  nlinarith only [he]

theorem blend_compatible {G I : ℝ → ℝ}
    (h : Valid p) (ht : 0 < τ) (hl : ℓ ∈ Icc 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (hne : u ≠ v)
    (sol : HistorySolution p G I (blend p τ ℓ u v)) :
    G (τ - p.T) = G (τ - ℓ) := by
  let H (t r : ℝ) := p.hill (G (t - r))
  let F (w t : ℝ) := p.d * (w * H t p.T + (1 - w) * H t ℓ) - p.c * I t
  have atSwitch : HasDerivAt I (F v τ) τ := by
    simpa only [integral_blend hu hv, if_neg (lt_irrefl τ), F, H] using sol.insulin τ ht
  have before (t : ℝ) (ht' : t ∈ Ioo 0 τ) : HasDerivAt I (F u t) t := by
    simpa only [integral_blend hu hv, if_pos ht'.2, F, H] using sol.insulin t ht'.1
  have ch : Continuous p.hill := by
    have cp : Continuous (fun x : ℝ => (max x 0) ^ p.γ) :=
      (continuous_id.max continuous_const).rpow_const (fun _ => Or.inr h.hγ.le)
    exact cp.div (continuous_const.add cp) (fun x =>
      (add_pos_of_pos_of_nonneg (rpow_pos_of_pos h.hα _)
        (rpow_nonneg (le_max_right x 0) _)).ne')
  have cH (r : ℝ) (hr : r ≤ p.T) : ContinuousAt (fun t => H t r) τ := by
    have cg : ContinuousAt G (τ - r) := sol.cG.continuousAt (Ici_mem_nhds (by linarith))
    exact ch.continuousAt.comp (cg.comp (f := fun t : ℝ => t - r) (x := τ)
      (continuousAt_id.sub continuousAt_const))
  have cf : ContinuousAt (F u) τ :=
    (continuousAt_const.mul ((continuousAt_const.mul (cH p.T le_rfl)).add
      (continuousAt_const.mul (cH ℓ hl.2)))).sub
      (continuousAt_const.mul atSwitch.continuousAt)
  have left : HasDerivWithinAt I (F u τ) (Iic τ) τ := by
    refine hasDerivWithinAt_Iic_of_tendsto_deriv
      (fun t ht' => (before t ht').differentiableAt.differentiableWithinAt)
      atSwitch.continuousAt.continuousWithinAt (Ioo_mem_nhdsLT ht) ?_
    apply (cf.tendsto.mono_left nhdsWithin_le_nhds).congr'
    filter_upwards [Ioo_mem_nhdsLT ht] with t ht'
    exact (before t ht').deriv.symm
  have eq := (left.derivWithin (uniqueDiffWithinAt_Iic τ)).symm.trans
    (atSwitch.hasDerivWithinAt.derivWithin (uniqueDiffWithinAt_Iic τ))
  have cancel : (u - v) * (H τ p.T - H τ ℓ) = 0 := by
    dsimp only [F] at eq
    have hh := mul_left_cancel₀ h.hd.ne' (sub_left_inj.mp eq)
    linear_combination hh
  have hg := (sol.distributed h).posG
  apply response_injective h (hg _ (by linarith)) (hg _ (by linarith [hl.2]))
  exact sub_eq_zero.mp ((mul_eq_zero.mp cancel).resolve_left (sub_ne_zero.mpr hne))

theorem blend_endpoints (p : Params) (τ ℓ : ℝ) : blend p τ ℓ 1 0 = jump p τ ℓ := by
  funext t
  by_cases ht : t < τ <;> simp [blend, jump, ht]

theorem jump_compatible {G I : ℝ → ℝ}
    (h : Valid p) (ht : 0 < τ) (hl : ℓ ∈ Icc 0 p.T)
    (sol : HistorySolution p G I (jump p τ ℓ)) :
    G (τ - p.T) = G (τ - ℓ) := by
  rw [← blend_endpoints] at sol
  exact blend_compatible h ht hl ⟨zero_le_one, le_rfl⟩ ⟨le_rfl, zero_le_one⟩ one_ne_zero sol

end SDM.Switching
end

/-! ## Agreement up to the switch by the method of steps -/
noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.Switching

private theorem agree_of_decay {f g k : ℝ → ℝ} {τ : ℝ}
    (hf : ContinuousOn f (Icc 0 τ)) (hg : ContinuousOn g (Icc 0 τ))
    (h0 : f 0 = g 0) (hk : ∀ s ∈ Ioo 0 τ, 0 ≤ k s)
    (hd : ∀ s ∈ Ioo 0 τ, HasDerivAt (fun t => f t - g t) (-k s * (f s - g s)) s) :
    EqOn f g (Icc 0 τ) := by
  have hanti : AntitoneOn (fun t => (f t - g t) ^ 2) (Icc 0 τ) := by
    refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _) ((hf.sub hg).pow 2)
      (f' := fun s => -(2 * k s * (f s - g s) ^ 2)) ?_ ?_
    · rw [interior_Icc]
      intro s hs
      apply HasDerivAt.hasDerivWithinAt
      exact ((hd s hs).pow 2).congr_deriv (by ring)
    · rw [interior_Icc]
      intro s hs
      exact neg_nonpos.mpr (mul_nonneg (mul_nonneg (by norm_num) (hk s hs)) (sq_nonneg _))
  intro s hs
  have hsq : (f s - g s) ^ 2 ≤ (f 0 - g 0) ^ 2 :=
    hanti ⟨le_rfl, hs.1.trans hs.2⟩ hs hs.1
  simpa only [h0, sub_self, zero_pow two_ne_zero, sq_nonpos_iff, sub_eq_zero] using hsq

/-- Method of steps up to an arbitrary switch time. On each step of length ℓ
the earlier shared prefix determines the insulin input. Neither equation
needs a derivative at the endpoint of the step. -/
theorem prefix_agree {p : Params} {G I H J : ℝ → ℝ} {μ ν : ℝ → Measure ℝ} {τ ℓ : ℝ}
    (h : Valid p) (ht : 0 < τ) (hl : 0 < ℓ)
    (a : HistorySolution p G I μ) (b : HistorySolution p H J ν)
    (hg : ∀ s ∈ Icc (-p.T) 0, G s = H s) (hi : I 0 = J 0)
    (hd : ∀ s ∈ Ioo 0 τ, (∀ r ∈ Icc (-p.T) (s - ℓ), G r = H r) →
      HasDerivAt (fun t => I t - J t) (-p.c * (I s - J s)) s) :
    ∀ s ∈ Icc (-p.T) τ, G s = H s := by
  have step (n : ℕ) : ∀ s ∈ Icc (-p.T) (min τ (n * ℓ)), G s = H s := by
    induction n with
    | zero => simpa only [Nat.cast_zero, zero_mul, min_eq_right ht.le] using hg
    | succ n ih =>
      let u := min τ ((n.succ : ℝ) * ℓ)
      have hu : u ≤ τ := min_le_left _ _
      have hstep : u ≤ n * ℓ + ℓ := by
        unfold u
        rw [Nat.cast_succ, add_mul, one_mul]
        exact min_le_right _ _
      have hdom : Icc 0 u ⊆ Ici (-p.T) := fun _ hs => (neg_nonpos.mpr h.hT.le).trans hs.1
      have hI : EqOn I J (Icc 0 u) := by
        apply agree_of_decay (k := fun _ => p.c) (a.cI.mono hdom) (b.cI.mono hdom) hi
          (fun _ _ => h.hc.le)
        intro s hs
        apply hd s ⟨hs.1, hs.2.trans_le hu⟩
        intro r hr
        exact ih r ⟨hr.1, le_min (by linarith only [hr.2, hs.2, hu, hl])
          (by linarith only [hr.2, hs.2, hstep])⟩
      have hG : EqOn G H (Icc 0 u) := by
        apply agree_of_decay (k := fun s => p.e + p.a * I s) (a.cG.mono hdom) (b.cG.mono hdom)
          (hg 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩)
        · intro s hs
          have hpos := (a.distributed h).posI s (hdom ⟨hs.1.le, hs.2.le⟩)
          exact (add_pos h.he (mul_pos h.ha hpos)).le
        · intro s hs
          refine ((a.glucose s hs.1).fun_sub (b.glucose s hs.1)).congr_deriv ?_
          rw [hI (show s ∈ Icc 0 u from ⟨hs.1.le, hs.2.le⟩)]
          ring
      intro s hs
      rcases le_total s 0 with hneg | hpos
      · exact hg s ⟨hs.1, hneg⟩
      exact hG ⟨hpos, hs.2⟩
  obtain ⟨n, hn⟩ := exists_nat_gt (τ / ℓ)
  simpa only [min_eq_left ((div_lt_iff₀ hl).mp hn).le] using step n

end SDM.Switching
end

/-! ## A test using two fixed positive delays

Fix the two delays and two distinct weights. Only the time of the switch
varies. No existence assumption for a trajectory without a switch is needed.
-/
noncomputable section
open Set Filter MeasureTheory
namespace SDM.Switching

def OneChange (p : Params) (g i : ℝ → ℝ) (ℓ u v : ℝ) : Prop :=
  ∀ τ, 0 < τ → Solvable p g i (blend p τ ℓ u v)

variable {p : Params} {g i G I H J : ℝ → ℝ} {σ ρ τ ℓ u v : ℝ}

theorem law_blend (h : Valid p) (hl : ℓ ∈ Icc 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) : Law p (blend p τ ℓ u v) :=
  ⟨fun t _ => blend_prob hu hv t, fun t _ => blend_lags h hl hu hv t⟩

/-- Equal weights before τ and the same initial data give the same
glucose values up to τ, even if the laws differ at τ. -/
private theorem shared_prefix
    (h : Valid p) (ht : 0 < τ) (hl : ℓ ∈ Ioo 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1)
    (ref : HistorySolution p G I (blend p σ ℓ u v))
    (alt : HistorySolution p H J (blend p ρ ℓ u v))
    (same : ∀ s ∈ Icc (-p.T) 0, G s = g s ∧ I s = i s)
    (init : ∀ s ∈ Icc (-p.T) 0, H s = g s ∧ J s = i s)
    (match_w : ∀ s ∈ Ioo 0 τ, s < σ ↔ s < ρ) :
    ∀ s ∈ Icc (-p.T) τ, G s = H s := by
  have z : (0 : ℝ) ∈ Icc (-p.T) 0 := ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have hg := fun s hs => (same s hs).1.trans (init s hs).1.symm
  have hi := (same 0 z).2.trans (init 0 z).2.symm
  refine prefix_agree h ht hl.1 ref alt hg hi ?_
  intro s hs past
  have atT := past (s - p.T) ⟨by linarith [hs.1], by linarith [hl.2]⟩
  have atL := past (s - ℓ) ⟨by linarith [hs.1, hl.2], le_rfl⟩
  have diff := (ref.insulin s hs.1).fun_sub (alt.insulin s hs.1)
  simp only [integral_blend hu hv, match_w s hs, atT, atL] at diff
  exact diff.congr_deriv (by ring)

/-- If a path exists for each possible switch time, every path already
satisfies the post-switch equation before its own switch. Compare it at
time t with a path whose switch occurs exactly at t. -/
theorem OneChange.post_law
    (h : Valid p) (hl : ℓ ∈ Ioo 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (hne : u ≠ v)
    (test : OneChange p g i ℓ u v)
    (ref : HistorySolution p G I (blend p σ ℓ u v))
    (same : ∀ s ∈ Icc (-p.T) 0, G s = g s ∧ I s = i s) :
    HistorySolution p G I (blend p 0 ℓ u v) := by
  have law : Law p (blend p 0 ℓ u v) := law_blend h ⟨hl.1.le, hl.2.le⟩ hu hv
  refine ⟨ref.cG, ref.cI, ref.hist, ref.glucose, law.prob, law.lags, ?_⟩
  intro t ht
  have der := ref.insulin t ht
  rw [integral_blend hu hv, if_neg ht.not_gt]
  rw [integral_blend hu hv] at der
  by_cases early : t < σ
  · obtain ⟨K,L,alt,init⟩ := test t ht
    have agree := shared_prefix h ht hl hu hv ref alt same init
      (fun s hs => iff_of_true (hs.2.trans early) hs.2)
    have eq : G (t - p.T) = G (t - ℓ) := by
      rw [agree (t - p.T) ⟨by linarith, sub_le_self _ h.hT.le⟩,
        agree (t - ℓ) ⟨by linarith [hl.2], sub_le_self _ hl.1.le⟩]
      exact blend_compatible h ht ⟨hl.1.le, hl.2.le⟩ hu hv hne alt
    apply der.congr_deriv
    rw [eq]
    ring
  · rw [if_neg early] at der
    exact der

/-- All paths can now be compared under one common law. Each possible
switch time forces one instance of a period identity on a single path. -/
theorem OneChange.prepared {R : ℝ}
    (h : Valid p) (cert : Certified p R) (hl : ℓ ∈ Ioo 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (hne : u ≠ v)
    (test : OneChange p g i ℓ u v) : AtEquilibrium p g i := by
  obtain ⟨G₀,I₀,ref,same⟩ := test 1 zero_lt_one
  have r := test.post_law h hl hu hv hne ref same
  refine prepared_of_period h cert r same (sub_pos.mpr hl.2) ?_
  intro x hx
  let t := x + p.T
  have ht : 0 < t := by unfold t; linarith
  obtain ⟨K,L,alt,init⟩ := test t ht
  have a := test.post_law h hl hu hv hne alt init
  have agree := shared_prefix h ht hl hu hv r a same init (fun _ _ => Iff.rfl)
  have e := blend_compatible h ht ⟨hl.1.le, hl.2.le⟩ hu hv hne alt
  rw [← agree (t - p.T) ⟨by linarith, sub_le_self _ h.hT.le⟩,
    ← agree (t - ℓ) ⟨by linarith [hl.2], sub_le_self _ hl.1.le⟩] at e
  unfold t at e
  rwa [add_sub_cancel_right, add_sub_assoc] at e

/-- Each of the tests has the same answer as the existence question for
all probability laws. Even very small nonzero weight changes suffice. -/
def Classification (p : Params) : Prop :=
  ∀ g i, History p g i →
    (Universal p g i ↔ AtEquilibrium p g i) ∧
    ∀ ℓ ∈ Ioo 0 p.T, ∀ u ∈ Icc (0 : ℝ) 1, ∀ v ∈ Icc (0 : ℝ) 1, u ≠ v →
      (OneChange p g i ℓ u v ↔ AtEquilibrium p g i)

theorem classify {p : Params} {R : ℝ} (h : Valid p) (cert : Certified p R) :
    Classification p := by
  intro g i data
  have test (ℓ : ℝ) (hl : ℓ ∈ Ioo 0 p.T) (u : ℝ) (hu : u ∈ Icc 0 1)
      (v : ℝ) (hv : v ∈ Icc 0 1) (hne : u ≠ v) :
      OneChange p g i ℓ u v ↔ AtEquilibrium p g i := by
    refine ⟨OneChange.prepared h cert hl hu hv hne, fun hp => ?_⟩
    have all := hp.universal h data
    have hl' : ℓ ∈ Icc 0 p.T := ⟨hl.1.le, hl.2.le⟩
    exact fun τ _ => all _ (law_blend h hl' hu hv)
  refine ⟨⟨?_, AtEquilibrium.universal h data⟩, test⟩
  intro all
  have half : p.T / 2 ∈ Ioo 0 p.T := ⟨half_pos h.hT, half_lt_self h.hT⟩
  have incl : p.T / 2 ∈ Icc 0 p.T := ⟨half.1.le, half.2.le⟩
  have h0 : (0 : ℝ) ∈ Icc 0 1 := ⟨le_rfl, zero_le_one⟩
  have h1 : (1 : ℝ) ∈ Icc 0 1 := ⟨zero_le_one, le_rfl⟩
  exact (test _ half _ h1 _ h0 one_ne_zero).mp
    (fun τ _ => all _ (law_blend h incl h1 h0))

theorem existence_criterion : Classification fit7 ∧ Classification fit27 :=
  ⟨classify valid7 SDM.subject7, classify valid27 SDM.subject27⟩

end SDM.Switching
end

/-! ## Smooth histories arbitrarily close to equilibrium -/
noncomputable section
open Set Filter Real MeasureTheory
open scoped ContDiff
namespace SDM.Switching

/-- At an early switch, both delayed arguments are in the prescribed
history. Injectivity there rules out a classical solution. -/
theorem not_solvable_of_injOn {p : Params} {g i : ℝ → ℝ} {τ ℓ u v : ℝ}
    (h : Valid p) (hinj : InjOn g (Icc (-p.T) 0))
    (ht : 0 < τ) (htl : τ ≤ ℓ) (hl : ℓ < p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1) (hne : u ≠ v) :
    ¬ Solvable p g i (blend p τ ℓ u v) := by
  rintro ⟨G, I, sol, same⟩
  have hT : τ - p.T ∈ Icc (-p.T) 0 := ⟨by linarith, sub_nonpos.mpr (htl.trans hl.le)⟩
  have hL : τ - ℓ ∈ Icc (-p.T) 0 := ⟨by linarith, sub_nonpos.mpr htl⟩
  have hc := blend_compatible h ht ⟨ht.le.trans htl, hl.le⟩ hu hv hne sol
  rw [(same _ hT).1, (same _ hL).1] at hc
  exact hl.ne' (sub_right_inj.mp (hinj hT hL hc))

/-- The same affine perturbation works for all distinct weights and all
switches up to and including the shorter delay. The present state is fixed. -/
def Nearby (p : Params) : Prop :=
  ∀ {B C ε : ℝ}, Equilibrium p B C → 0 < ε →
    let g := fun s : ℝ => B - s * (ε / (2 * p.T))
    let i := fun _ : ℝ => C
    ContDiff ℝ ∞ g ∧ ContDiff ℝ ∞ i ∧ History p g i ∧ g 0 = B ∧ i 0 = C ∧
      (∀ s ∈ Icc (-p.T) 0, |g s - B| + |i s - C| < ε) ∧
      (∀ {τ ℓ u v : ℝ}, 0 < τ → τ ≤ ℓ → ℓ < p.T →
        u ∈ Icc 0 1 → v ∈ Icc 0 1 → u ≠ v → ¬ Solvable p g i (blend p τ ℓ u v))

theorem nearby {p : Params} (h : Valid p) : Nearby p := by
  intro B C ε eq hε g i
  have hk : 0 < ε / (2 * p.T) := div_pos hε (mul_pos (by norm_num) h.hT)
  have hg : ContDiff ℝ ∞ g := contDiff_const.sub (contDiff_id.mul contDiff_const)
  have hlow (s : ℝ) (hs : s ∈ Icc (-p.T) 0) : B ≤ g s :=
    le_sub_iff_add_le.mpr (add_le_of_nonpos_right (mul_nonpos_of_nonpos_of_nonneg hs.2 hk.le))
  refine ⟨hg, contDiff_const, ⟨hg.continuous.continuousOn, continuousOn_const,
    fun s hs => ⟨eq.hB.trans_le (hlow s hs), eq.hC⟩⟩, by simp [g], rfl, ?_, ?_⟩
  · intro s hs
    rw [abs_of_nonneg (sub_nonneg.mpr (hlow s hs))]
    have hbound := mul_le_mul_of_nonneg_right hs.1 hk.le
    have hscale : p.T * (ε / (2 * p.T)) = ε / 2 := by field_simp [h.hT.ne']
    simp only [g, i, sub_self, abs_zero, add_zero]
    linarith only [hbound, hscale, hε]
  · intro τ ℓ u v ht htl hl hu hv hne
    refine not_solvable_of_injOn h ?_ ht htl hl hu hv hne
    intro x _ y _ he
    exact mul_right_cancel₀ hk.ne' (sub_right_inj.mp he)

theorem nearby_fits : Nearby fit7 ∧ Nearby fit27 := ⟨nearby valid7, nearby valid27⟩

end SDM.Switching
end

/-! ## Consequences for both fits

The switching family consists of measurable laws. Use ordinary interior
weights for a direct disproof of universal existence. On the exceptional
histories that do permit all laws, stability also gives uniqueness of
the future state.
-/
noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.Switching

theorem blend_measurable (p : Params) (τ ℓ u v : ℝ) :
    Measurable (blend p τ ℓ u v) := by
  let M (w : ℝ) := ENNReal.ofReal w • Measure.dirac p.T +
    ENNReal.ofReal (1 - w) • Measure.dirac ℓ
  have e : blend p τ ℓ u v = (Iio τ).piecewise (fun _ => M u) (fun _ => M v) := by
    funext t
    by_cases ht : t < τ <;> simp [blend, Set.piecewise, ht, M]
  rw [e]
  exact Measurable.piecewise measurableSet_Iio measurable_const measurable_const

/-- Failure even after requiring time-measurability. -/
def MeasurableExistence (p : Params) : Prop :=
  ∀ g i, History p g i → ∀ μ, Law p μ → Measurable μ → Solvable p g i μ

theorem no_general_existence {p : Params} (h : Valid p) :
    ¬ MeasurableExistence p := by
  intro all
  obtain ⟨⟨B,C⟩,eq,_⟩ := exists_eq h
  change Equilibrium p B C at eq
  obtain ⟨_,_,data,_,_,_,bad⟩ := nearby h eq zero_lt_one
  have a : 0 < p.T / 4 := by linarith [h.hT]
  have b : p.T / 4 ≤ p.T / 2 := by linarith [h.hT]
  have c := half_lt_self h.hT
  have hu : (1/3 : ℝ) ∈ Icc 0 1 := by constructor <;> norm_num
  have hv : (2/3 : ℝ) ∈ Icc 0 1 := by constructor <;> norm_num
  exact bad a b c hu hv (by norm_num) (all _ _ data _
    (law_blend h ⟨a.le.trans b, c.le⟩ hu hv) (blend_measurable _ _ _ _ _))

/-- Past insulin is never sampled. Replace only that past by I(0)
to apply stability with zero initial error. -/
theorem AtEquilibrium.rigid {p : Params} {R : ℝ} {g i G I : ℝ → ℝ} {μ : ℝ → Measure ℝ}
    (h : Valid p) (cert : Certified p R) (hp : AtEquilibrium p g i)
    (sol : HistorySolution p G I μ)
    (same : ∀ s ∈ Icc (-p.T) 0, G s = g s ∧ I s = i s) :
    ∀ t, 0 ≤ t → G t = g 0 ∧ I t = i 0 := by
  let J (t : ℝ) := I (max t 0)
  have cj : ContinuousOn J (Ici (-p.T)) := by
    refine sol.cI.comp (continuous_id.max continuous_const).continuousOn ?_
    exact fun s hs => le_trans hs (le_max_left s 0)
  have j0 : I 0 = i 0 := (same 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩).2
  have gj (s : ℝ) (hs : s ∈ Icc (-p.T) 0) :
      G s = g 0 ∧ J s = i 0 :=
    ⟨(same s hs).1.trans (hp.2 s hs), by simpa only [J, max_eq_right hs.2] using j0⟩
  have alt : HistorySolution p G J μ := by
    refine ⟨sol.cG, cj, ?_, ?_, sol.prob, sol.lags, ?_⟩
    · intro s hs
      rw [(gj s hs).1, (gj s hs).2]
      exact ⟨hp.1.hB, hp.1.hC⟩
    · intro t ht
      simpa only [J, max_eq_left ht.le] using sol.glucose t ht
    · intro t ht
      have e : J t = I t := congrArg I (max_eq_left ht.le)
      rw [e]
      apply (sol.insulin t ht).congr_of_eventuallyEq
      filter_upwards [Ioi_mem_nhds ht] with s hs
      exact congrArg I (max_eq_left (le_of_lt hs))
  intro t ht
  have zero : |G t - g 0| + |J t - i 0| ≤ 0 := by
    by_contra! pos
    obtain ⟨δ,hδ,stable⟩ := (cert.2 _ _ hp.1).stable _ pos
    apply lt_irrefl _ (stable μ G J alt ?_ t ht)
    intro s hs
    simpa only [(gj s hs).1, (gj s hs).2, sub_self, abs_zero, add_zero] using hδ
  rw [show J t = I t from congrArg I (max_eq_left ht)] at zero
  exact ⟨sub_eq_zero.mp (abs_nonpos_iff.mp (by linarith [abs_nonneg (I t - i 0)])),
    sub_eq_zero.mp (abs_nonpos_iff.mp (by linarith [abs_nonneg (G t - g 0)]))⟩

def Answer (p : Params) : Prop :=
  ¬ MeasurableExistence p ∧ Classification p ∧ Nearby p ∧
    ∀ (g i G I : ℝ → ℝ) (μ : ℝ → Measure ℝ),
      AtEquilibrium p g i → HistorySolution p G I μ →
      (∀ s ∈ Icc (-p.T) 0, G s = g s ∧ I s = i s) →
      ∀ t, 0 ≤ t → G t = g 0 ∧ I t = i 0

theorem answer {p : Params} {R : ℝ} (h : Valid p) (cert : Certified p R) : Answer p :=
  ⟨no_general_existence h, classify h cert, nearby h,
    fun _ _ _ _ _ => AtEquilibrium.rigid h cert⟩

/-- Complete classification and explicit obstruction at both enlarged horizons. -/
theorem switching_existence : Answer fit7 ∧ Answer fit27 :=
  ⟨answer valid7 SDM.subject7, answer valid27 SDM.subject27⟩

end SDM.Switching
end
```

</details>
