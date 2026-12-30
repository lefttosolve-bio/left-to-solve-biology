# Global glucose–insulin trajectories under measurable changes in delay

## Question and result

[PR 1363](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1363) proves convergence for existing classical solutions with distributed delays. [PR 1364](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1364) shows that a single change in the delay distribution can prevent such a solution. What happens if the equations need to hold only almost everywhere in time?

**Every strictly positive continuous history has a unique global solution in this sense for every measurable delay law.** The solution stays strictly positive and bounded. Glucose satisfies its equation at every positive time. Insulin can fail to be differentiable at a switch.

Lean verifies the result for both fitted records, with the enlarged memory intervals of LTS handoff 11328. Their lengths are 32.65 minutes for subject 7 and 55.4 minutes for subject 27. The proof of existence and uniqueness uses only positivity of the parameters and a Hill exponent greater than one.

## Model and solution

Prescribe glucose and insulin histories $(g,i)$ on $[-T,0]$. At time $t$ the probability measure $\mu_t$ distributes the secretion delay over $[0,T]$. Put $f(z)=z^\gamma/(\alpha^\gamma+z^\gamma)$ for $z>0$. The equations are

$$
G'=b-eG-aGI,\qquad
I'=d\int_{[0,T]} f(G(t-s))\,d\mu_t(s)-cI.
$$

The pair $(G,I)$ is continuous on $[-T,\infty)$, agrees with both histories and is absolutely continuous on every $[0,R]$. Both equations hold for Lebesgue-almost every $t>0$. Uniqueness compares all such pairs on $[-T,\infty)$ without imposing bounds or positivity on future values. As in PR 1363, the Hill response uses the positive part of its argument before positivity has been proved.

The law may have atoms, including at delay zero. There is no restriction on the number of switches. On positive times, $t\mapsto\mu_t$ must agree almost everywhere with a measurable representative. The mass and support conditions may also fail on a null set. Measurability means that evaluating the representative on each Borel set gives a measurable function of time. Modifications on a time-null set preserve the solutions.

## Proof

Choose $M=\max(\max g,b/e)$ over the history interval and $N=\max(i(0),d/c)$. Temporarily clip glucose to $[0,M]$ and insulin to $[0,N]$ wherever they enter the right-hand side. Integration against a measurable probability kernel gives a measurable secretion term along every continuous path. The clipped field is bounded. Its change at time $t$ is at most a constant $K$ times the largest path difference up to $t$, since the response is Lipschitz on the clipped interval.

Extend the history constantly after zero. Weight the difference from this extension by $\exp(-(2K+1)t)$ for $t\ge0$. In the supremum norm the integral operator on these weighted differences contracts by at most $K/(2K+1)$. This constructs a solution on the entire half-line. The fundamental theorem for absolutely continuous functions relates the integral equation to the almost-everywhere derivatives in both directions.

Because the secretion average lies in $[0,1]$, insulin cannot cross $N$ from below. The glucose equation gives the same barrier at $M$. Until a first zero, $e^{ct}I(t)$ and $e^{(e+aN)t}G(t)$ are nondecreasing, ruling out such a zero. These comparisons apply to both systems. Thus clipping leaves all solutions unchanged.

Fix the law and common bounds $M,N$ for two histories. If they differ by at most $\delta$ in each component throughout $[-T,0]$, then their solutions differ by at most $2\delta e^{At}$ in each component at $t\ge0$, for some $A>0$ independent of the particular histories. This follows by bounding the maximum weighted difference on $[0,t]$.

## The switch from PR 1364

Let $(B,C)$ be the positive equilibrium. For any $\varepsilon>0$, take $g(s)=B-s\varepsilon/(2T)$ and $i(s)=C$. At $\tau=T/4$ increase the weight on delay $T$ from $1/3$ to $2/3$, leaving the remaining mass at $T/2$. The samples are $B+3\varepsilon/8$ and $B+\varepsilon/8$.

The unique trajectory has a continuous insulin component $I$ with no derivative at $\tau$. Integrating on each side recovers the classical equations off the switch and fixes the right derivative there. If the derivative existed, it would have that value and yield the classical solution excluded in PR 1364. Changing the law at the switch, or on any time-null set, cannot remove this failure.

## Limitations and context

The estimate grows with time and gives no convergence rate. The stability proof of PR 1363 assumes classical solutions. Its extension to almost-everywhere solutions remains a separate question. The [registered fixed-delay problem](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) is unchanged.

The model follows [Li et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/). [Difonzo, Przybyłowicz and Wu](https://arxiv.org/abs/2204.02016) treat Carathéodory equations with a fixed lag. [drdedge’s distributed-delay argument](https://github.com/drdedge/open-math-agents/blob/bdb62f83f5793be53f002cded2e703afbab7c846/research/diabetes/distributed.md) uses weakly continuous laws. The delay windows and distributed model come from joshbuva’s LTS handoff 11328.

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and its pinned Mathlib (`0df444a3`). Run `lake exe cache get`. Save this note as `measurable.md` in the repository root and run the following commands there.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o distributed.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/5dff80d4982521e26b60204270bef49804621abb/notes/glucose-insulin-sdm-global-stability/remuonageru-2.md' -o switching.md
for f in distributed:DistributedSDM switching:SwitchingSDM measurable:MeasurableSDM
do
  awk '/^```lean$/ {p=1; next} /^```$/ && p {exit} p' "${f%:*}.md" > "${f#*:}.lean"
done
sha256sum -c <<'HASHES'
64d64a5829dcf0b712fb7836289ce7f50c2169ea5e14d33f30dfeeb15811412c  DistributedSDM.lean
8a5208ebaba56b9da043e1e6cb2673422388a24ab17c7662b90fdee9cfb5ddf9  SwitchingSDM.lean
357c89f6cea68866f8697341ea0b5c8405470fa916ef8105993d4428cb9824b2  MeasurableSDM.lean
HASHES
printf 'import MeasurableSDM\n#print axioms SDM.AEModel.measurable_switching\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in DistributedSDM SwitchingSDM MeasurableSDM
  do
    lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$m.olean" "$m.lean"
  done
  lean -DwarningAsError=true Audit.lean
  for m in DistributedSDM SwitchingSDM MeasurableSDM
  do
    leanchecker -v "$m"
  done
'
```

All three modules passed local replay. The main theorem uses only `propext`, `Classical.choice` and `Quot.sound`. See `AELaw`, `Solution`, `WellPosed`, `HistoryEstimate`, `Separation` and `Result` in `SDM.AEModel` for the precise quantifiers. This standalone note requires human review.

<details>
<summary>Lean proof of measurable switching</summary>

```lean
import SwitchingSDM

/-!
# Global solutions under measurable switching in the glucose–insulin SDM

Main theorem: `SDM.AEModel.measurable_switching`. See `AELaw`, `Solution`,
`WellPosed`, `HistoryEstimate`, `Separation` and `Result` for its assumptions and conclusions.
The core theorem `wellPosed` applies whenever the parameters are valid
and the Hill exponent is greater than one.

This file imports the unchanged Lean appendix of LTS Biology PR 1364
(5dff80d4982521e26b60204270bef49804621abb), which in turn imports PR 1363
(17127ac354dbd2a963f1921864b81aebff2ac2c3). It uses their distributed
model, fitted parameters, prescribed histories and classical counterexample.
The distributed-delay question comes from joshbuva (LTS handoff 11328).
Prepared for Left to Solve by remuonageru with Codex and its subagents.

The solution is continuous on [-T,∞), locally absolutely continuous on
[0,∞), and satisfies both equations for almost every positive time.
We derive positivity, boundedness, uniqueness on [-T,∞), and the glucose
equation for every positive time. For fixed switching we also bound
the effect of changing the initial history over finite intervals.
No stability theorem is assumed for this solution class.
-/

/-! ## 1. Measurable laws and bounded initial data

Only the law at positive times matters. We may change its values on a
time-null set and at nonpositive times to obtain a measurable probability
kernel supported on the delay interval. -/

noncomputable section
open Set Filter Real MeasureTheory SDM.Switching
namespace SDM.AEModel

variable {p : Params} {g i : ℝ → ℝ} {μ ν : ℝ → Measure ℝ}

structure AELaw (p : Params) (μ : ℝ → Measure ℝ) : Prop where
  meas : AEMeasurable μ (volume.restrict (Ioi 0))
  good : ∀ᵐ t : ℝ, 0 < t → IsProbabilityMeasure (μ t) ∧ (∀ᵐ s ∂μ t, s ∈ Icc 0 p.T)

theorem of_law (hm : Measurable μ) (hl : Law p μ) : AELaw p μ :=
  ⟨hm.aemeasurable, Eventually.of_forall fun t ht => ⟨hl.prob t ht, hl.lags t ht⟩⟩

structure Representative (p : Params) (μ ν : ℝ → Measure ℝ) : Prop where
  meas : Measurable ν
  prob : ∀ t, IsProbabilityMeasure (ν t)
  lags : ∀ t, ∀ᵐ s ∂ν t, s ∈ Icc 0 p.T
  agree : ∀ᵐ t : ℝ, 0 < t → μ t = ν t

theorem AELaw.replace (law : AELaw p μ) (h : Valid p) :
    ∃ ν, Representative p μ ν := by
  classical
  let w := law.meas.mk μ
  have he : ∀ᵐ t : ℝ, 0 < t → μ t = w t :=
    (ae_restrict_iff' measurableSet_Ioi).mp law.meas.ae_eq_mk
  obtain ⟨bad, hsub, hmeas, hnull⟩ :=
    exists_measurable_superset_of_null (ae_iff.mp (he.and law.good))
  let ok := Ioi (0 : ℝ) \ bad
  let ν := ok.piecewise w (fun _ => Measure.dirac 0)
  have hgood (t : ℝ) (ht : t ∈ ok) :
      μ t = w t ∧ IsProbabilityMeasure (μ t) ∧ (∀ᵐ s ∂μ t, s ∈ Icc 0 p.T) := by
    have ht' := not_not.mp (mt (@hsub t) ht.2)
    exact ⟨ht'.1 ht.1, ht'.2 ht.1⟩
  have hall (t : ℝ) :
      IsProbabilityMeasure (ν t) ∧ (∀ᵐ s ∂ν t, s ∈ Icc 0 p.T) := by
    by_cases ht : t ∈ ok
    · simp only [ν, piecewise, if_pos ht, ← (hgood t ht).1]
      exact (hgood t ht).2
    · simp only [ν, piecewise, if_neg ht]
      exact ⟨inferInstance, by simp [ae_dirac_eq, h.hT.le]⟩
  refine ⟨ν, Measurable.piecewise (measurableSet_Ioi.diff hmeas)
    law.meas.measurable_mk measurable_const, fun t => (hall t).1, fun t => (hall t).2, ?_⟩
  have hout : ∀ᵐ t : ℝ, t ∉ bad := ae_iff.mpr (by simpa using hnull)
  filter_upwards [hout] with t ht ht'
  have ho : t ∈ ok := ⟨ht', ht⟩
  simpa only [ν, piecewise, if_pos ho] using (hgood t ho).1

/-- Clamp time to the history interval. The constant extension before -T
fixes otherwise unused values when we compare functions on all of ℝ. -/
def seed (p : Params) (g i : ℝ → ℝ) (t : ℝ) : ℝ × ℝ :=
  (g (min (max t (-p.T)) 0), i (min (max t (-p.T)) 0))

theorem seed_on {t : ℝ} (ht : t ∈ Icc (-p.T) 0) : seed p g i t = (g t, i t) := by
  simp only [seed, max_eq_left ht.1, min_eq_left ht.2]

theorem seed_future (p : Params) (g i : ℝ → ℝ) (t : ℝ) (ht : 0 ≤ t) :
    seed p g i t = seed p g i 0 := by
  simp only [seed, min_eq_right (ht.trans (le_max_left t (-p.T))),
    min_eq_right (le_max_left (0 : ℝ) (-p.T))]

theorem seed_cont (h : Valid p) (data : History p g i) : Continuous (seed p g i) := by
  have hc : Continuous (fun t : ℝ => min (max t (-p.T)) 0) :=
    (continuous_id.max continuous_const).min continuous_const
  have hm (t : ℝ) : min (max t (-p.T)) 0 ∈ Icc (-p.T) 0 :=
    ⟨le_min (le_max_right _ _) (neg_nonpos.mpr h.hT.le), min_le_right _ _⟩
  exact (data.cg.comp_continuous hc hm).prodMk (data.ci.comp_continuous hc hm)

structure Caps (p : Params) (g i : ℝ → ℝ) (M N : ℝ) : Prop where
  hM : 0 < M
  hN : 0 < N
  past : ∀ s ∈ Icc (-p.T) 0, g s ≤ M
  i0 : i 0 ≤ N
  gm : p.b ≤ p.e * M
  im : p.d ≤ p.c * N

theorem caps (h : Valid p) (data : History p g i) : ∃ M N, Caps p g i M N := by
  obtain ⟨s, _, hs⟩ := isCompact_Icc.exists_isMaxOn
    ⟨0, neg_nonpos.mpr h.hT.le, le_rfl⟩ data.cg
  refine ⟨max (g s) (p.b / p.e), max (i 0) (p.d / p.c),
    (div_pos h.hb h.he).trans_le (le_max_right _ _),
    (div_pos h.hd h.hc).trans_le (le_max_right _ _),
    fun t ht => (isMaxOn_iff.mp hs t ht).trans (le_max_left _ _), le_max_left _ _,
    (div_le_iff₀' h.he).mp (le_max_right _ _), (div_le_iff₀' h.hc).mp (le_max_right _ _)⟩

end SDM.AEModel
end

/-! ## 2. A weighted fixed point for causal integral equations

The forcing may depend on the entire past of a continuous path. It need
only be measurable in time along each such path. We put the exponentially
weighted deviation from the free path in the space of bounded continuous
functions, so the construction covers the whole half-line at once.
-/

noncomputable section
open MeasureTheory Set Filter Real
open scoped NNReal BoundedContinuousFunction
namespace SDM.AEModel

/-- Integrating an exponential envelope costs at most the reciprocal of
the exponent in the weighted norm. -/
private lemma weighted_bound {f : ℝ → ℝ × ℝ} {A C t : ℝ}
    (hA : 0 < A) (hC : 0 ≤ C) (ht : 0 ≤ t)
    (hf : ∀ s, 0 ≤ s → s ≤ t → ‖f s‖ ≤ C * exp (A * s)) :
    ‖exp (-(A * t)) • (∫ s in (0 : ℝ)..t, f s)‖ ≤ C / A := by
  have hi : IntervalIntegrable (fun s => C * exp (A * s)) volume 0 t :=
    (show Continuous (fun s => C * exp (A * s)) by fun_prop).intervalIntegrable _ _
  have he : (∫ s in (0 : ℝ)..t, C * exp (A * s)) = C / A * exp (A * t) - C / A := by
    have hd (s : ℝ) : HasDerivAt (fun r => C / A * exp (A * r)) (C * exp (A * s)) s := by
      refine (((hasDerivAt_id' s).const_mul A).exp.const_mul (C / A)).congr_deriv ?_
      field_simp
    simpa only [mul_zero, Real.exp_zero, mul_one] using
      intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => hd s) hi
  have hu := intervalIntegral.norm_integral_le_of_norm_le ht
    (Eventually.of_forall fun s hs => hf s hs.1.le hs.2) hi
  rw [he] at hu
  rw [norm_smul, Real.norm_of_nonneg (Real.exp_pos _).le]
  refine (mul_le_mul_of_nonneg_left (hu.trans (sub_le_self _ (div_nonneg hC hA.le)))
    (Real.exp_pos (-(A * t))).le).trans_eq ?_
  rw [mul_left_comm, ← Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one]

/-- Bounded measurable forcing and a uniform Lipschitz bound on prefixes
give a unique global continuous solution, with no growth hypothesis on h. -/
theorem volterra_unique {F : (ℝ → ℝ × ℝ) → ℝ → ℝ × ℝ} {h : ℝ → ℝ × ℝ} {B K : ℝ}
    (hc : Continuous h) (hb : 0 ≤ B) (hk : 0 ≤ K)
    (hm : ∀ x, Continuous x → Measurable (F x))
    (bd : ∀ x, Continuous x → ∀ t : ℝ, 0 ≤ t → ‖F x t‖ ≤ B)
    (lip : ∀ x y, Continuous x → Continuous y → ∀ t : ℝ, 0 ≤ t →
      ∀ D : ℝ, 0 ≤ D → (∀ r : ℝ, r ≤ t → ‖x r - y r‖ ≤ D) → ‖F x t - F y t‖ ≤ K * D) :
    ∃! x, Continuous x ∧ ∀ t : ℝ, x t = h t + ∫ s in (0 : ℝ)..max t 0, F x s := by
  let A := 2 * K + 1
  have hA : 0 < A := by unfold A; positivity
  let X (w : ℝ →ᵇ ℝ × ℝ) (t : ℝ) := h t + exp (A * max t 0) • w t
  have hx (w : ℝ →ᵇ ℝ × ℝ) : Continuous (X w) := by
    unfold X
    exact hc.add ((show Continuous (fun t : ℝ => exp (A * max t 0)) by fun_prop).smul w.continuous)
  -- Clamping the input gives an integrable forcing on every compact
  -- interval without requiring a bound at negative times.
  let Y (x : ℝ → ℝ × ℝ) (s : ℝ) := F x (max s 0)
  have hy (x : ℝ → ℝ × ℝ) (cx : Continuous x) (a b : ℝ) :
      IntervalIntegrable (Y x) volume a b := by
    have hm' : Measurable (Y x) := (hm x cx).comp (measurable_id.max measurable_const)
    exact (intervalIntegrable_const (c := B)).mono_fun' hm'.aestronglyMeasurable
      (Eventually.of_forall fun s => bd x cx _ (le_max_right s 0))
  let P (x : ℝ → ℝ × ℝ) (t : ℝ) :=
    exp (-(A * max t 0)) • (∫ s in (0 : ℝ)..max t 0, Y x s)
  have hp (x : ℝ → ℝ × ℝ) (cx : Continuous x) : Continuous (P x) :=
    (show Continuous (fun t : ℝ => exp (-(A * max t 0))) by fun_prop).smul
      ((intervalIntegral.continuous_primitive (hy x cx) 0).comp (continuous_id.max continuous_const))
  have hu (x : ℝ → ℝ × ℝ) (cx : Continuous x) (t : ℝ) : ‖P x t‖ ≤ B / A := by
    apply weighted_bound hA hb (le_max_right t 0)
    intro s hs _
    exact (bd x cx _ (le_max_right s 0)).trans
      (le_mul_of_one_le_right hb (Real.one_le_exp_iff.mpr (mul_nonneg hA.le hs)))
  let W (x : ℝ → ℝ × ℝ) (cx : Continuous x) : ℝ →ᵇ ℝ × ℝ :=
    BoundedContinuousFunction.mkOfBound ⟨P x, hp x cx⟩ (2 * (B / A))
      (BoundedContinuousFunction.dist_le_two_norm' (hu x cx))
  have recover (x : ℝ → ℝ × ℝ) (cx : Continuous x) (t : ℝ) :
      X (W x cx) t = h t + ∫ s in (0 : ℝ)..max t 0, F x s := by
    change h t + exp (A * max t 0) • P x t = _
    unfold P
    rw [smul_smul, ← Real.exp_add, add_neg_cancel, Real.exp_zero, one_smul]
    congr 1
    apply intervalIntegral.integral_congr
    intro s hs
    rw [uIcc_of_le (le_max_right t 0)] at hs
    simp only [Y, max_eq_left hs.1]
  let Φ (w : ℝ →ᵇ ℝ × ℝ) := W (X w) (hx w)
  let q : ℝ≥0 := ⟨K / A, div_nonneg hk hA.le⟩
  have hΦ : ContractingWith q Φ := by
    refine ⟨?_, LipschitzWith.of_dist_le_mul ?_⟩
    · change K / A < (1 : ℝ)
      exact (div_lt_one hA).mpr (by dsimp [A]; linarith)
    intro w z
    rw [dist_eq_norm, dist_eq_norm]
    apply BoundedContinuousFunction.norm_le_of_nonempty.mpr
    intro t
    change ‖P (X w) t - P (X z) t‖ ≤ K / A * ‖w - z‖
    unfold P
    rw [← smul_sub, ← intervalIntegral.integral_sub (hy _ (hx w) _ _) (hy _ (hx z) _ _),
      div_mul_eq_mul_div]
    apply weighted_bound hA (mul_nonneg hk (norm_nonneg _)) (le_max_right t 0)
    intro s hs _
    simp only [Y, max_eq_left hs]
    rw [mul_assoc]
    apply lip _ _ (hx w) (hx z) s hs _ (mul_nonneg (norm_nonneg _) (Real.exp_pos _).le)
    intro r hr
    unfold X
    rw [add_sub_add_left_eq_sub, ← smul_sub, norm_smul, Real.norm_of_nonneg (Real.exp_pos _).le,
      mul_comm ‖w - z‖]
    exact mul_le_mul (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left (max_le hr hs) hA.le))
      ((w - z).norm_coe_le_norm r) (norm_nonneg _) (Real.exp_pos _).le
  let w := ContractingWith.fixedPoint Φ hΦ
  have hw : Φ w = w := hΦ.fixedPoint_isFixedPt
  refine ⟨X w, ⟨hx w, ?_⟩, ?_⟩
  · intro t
    exact (congrArg (fun z => X z t) hw.symm).trans (recover _ (hx w) t)
  · rintro x ⟨cx, eq⟩
    have recX : X (W x cx) = x := funext fun t => (recover x cx t).trans (eq t).symm
    have fixX : Function.IsFixedPt Φ (W x cx) := by
      apply BoundedContinuousFunction.ext
      intro t
      change P (X (W x cx)) t = P x t
      rw [recX]
    exact recX.symm.trans (congrArg X (hΦ.fixedPoint_unique fixX))

end SDM.AEModel
end

/-! ## 3. Dependence on the prescribed data

On any finite time interval, use the maximum weighted distance between
the two paths together with the original bound on the past.
-/

noncomputable section
open MeasureTheory Set Filter Real
namespace SDM.AEModel

theorem volterra_dependence {F : (ℝ → ℝ × ℝ) → ℝ → ℝ × ℝ}
    {h j x y : ℝ → ℝ × ℝ} {B K δ : ℝ} (hk : 0 ≤ K)
    (hm : ∀ x, Continuous x → Measurable (F x))
    (bd : ∀ x, Continuous x → ∀ t : ℝ, ‖F x t‖ ≤ B)
    (lip : ∀ x y, Continuous x → Continuous y → ∀ t : ℝ, 0 ≤ t →
      ∀ D : ℝ, 0 ≤ D → (∀ r : ℝ, r ≤ t → ‖x r - y r‖ ≤ D) → ‖F x t - F y t‖ ≤ K * D)
    (cx : Continuous x) (cy : Continuous y)
    (ex : ∀ t : ℝ, x t = h t + ∫ s in (0 : ℝ)..max t 0, F x s)
    (ey : ∀ t : ℝ, y t = j t + ∫ s in (0 : ℝ)..max t 0, F y s)
    (hδ : 0 ≤ δ) (diff : ∀ t, ‖h t - j t‖ ≤ δ) (t : ℝ) (ht : 0 ≤ t) :
    ‖x t - y t‖ ≤ 2 * δ * exp ((2 * K + 1) * t) := by
  let A := 2 * K + 1
  have hA : 0 < A := by unfold A; positivity
  let f (s : ℝ) := exp (-(A * s)) * ‖x s - y s‖
  have hc : Continuous f := by unfold f; fun_prop
  obtain ⟨u, hu, hmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr ht) hc.continuousOn
  let D := max δ (f u)
  have hδD : δ ≤ D := le_max_left _ _
  have hD := hδ.trans hδD
  have hnow (s : ℝ) (hs : s ∈ Icc 0 t) : ‖x s - y s‖ ≤ D * exp (A * s) := by
    have he : f s ≤ D := (hmax hs).trans (le_max_right _ _)
    unfold f at he
    rw [Real.exp_neg, mul_comm, ← div_eq_mul_inv] at he
    exact (div_le_iff₀ (Real.exp_pos _)).mp he
  have hprefix (s : ℝ) (hs : 0 ≤ s) (hsu : s ≤ u) (r : ℝ) (hr : r ≤ s) :
      ‖x r - y r‖ ≤ D * exp (A * s) := by
    rcases le_total r 0 with hn | hp
    · simp only [ex r, ey r, max_eq_right hn, intervalIntegral.integral_same, add_zero]
      exact ((diff r).trans hδD).trans
        (le_mul_of_one_le_right hD (Real.one_le_exp_iff.mpr (mul_nonneg hA.le hs)))
    · exact (hnow r ⟨hp, hr.trans (hsu.trans hu.2)⟩).trans
        (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left hr hA.le)) hD)
  have hint (z : ℝ → ℝ × ℝ) (cz : Continuous z) : IntervalIntegrable (F z) volume 0 u :=
    (intervalIntegrable_const (c := B)).mono_fun' (hm z cz).aestronglyMeasurable
      (Eventually.of_forall (bd z cz))
  have hforce := weighted_bound (f := fun s => F x s - F y s)
    hA (mul_nonneg hk hD) hu.1 (fun s hs hsu => by
      rw [mul_assoc]
      exact lip x y cx cy s hs _ (mul_nonneg hD (Real.exp_pos _).le) (hprefix s hs hsu))
  have hfree : ‖exp (-(A * u)) • (h u - j u)‖ ≤ δ := by
    rw [norm_smul, Real.norm_of_nonneg (Real.exp_pos _).le]
    have he := Real.exp_le_one_iff.mpr (neg_nonpos.mpr (mul_nonneg hA.le hu.1))
    exact (mul_le_of_le_one_left (norm_nonneg _) he).trans (diff u)
  have hbound : f u ≤ δ + K * D / A := by
    unfold f
    rw [ex, ey, max_eq_left hu.1, add_sub_add_comm,
      ← intervalIntegral.integral_sub (hint x cx) (hint y cy),
      ← Real.norm_of_nonneg (Real.exp_pos _).le, ← norm_smul, smul_add]
    exact (norm_add_le _ _).trans (add_le_add hfree hforce)
  have hhalf : K * D / A ≤ D / 2 := by
    apply (div_le_iff₀ hA).mpr
    dsimp [A]
    linarith only [hD]
  have hfinal : D ≤ 2 * δ := by
    have he : D ≤ δ + D / 2 := max_le (by linarith only [hD]) (by linarith only [hbound, hhalf])
    linarith
  exact (hnow t ⟨ht, le_rfl⟩).trans (mul_le_mul_of_nonneg_right hfinal (Real.exp_pos _).le)

end SDM.AEModel
end

/-! ## 4. From the integral equation to almost-everywhere dynamics

Only the nonnegative part of each trajectory must be absolutely continuous
on compact intervals. The prescribed past can have less regularity.
-/

noncomputable section
open MeasureTheory Set Filter Real
namespace SDM.AEModel

structure Dynamics (h x F : ℝ → ℝ × ℝ) : Prop where
  past : ∀ t : ℝ, t ≤ 0 → x t = h t
  acG : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval (fun t => (x t).1) 0 R
  acI : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval (fun t => (x t).2) 0 R
  eqG : ∀ᵐ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).1) (F t).1 t
  eqI : ∀ᵐ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).2) (F t).2 t

private theorem coord_integral {f g : ℝ → ℝ}
    (ha : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval f 0 R)
    (hd : ∀ᵐ t : ℝ, 0 < t → HasDerivAt f (g t) t) (t : ℝ) (ht : 0 ≤ t) :
    f t = f 0 + ∫ s in (0 : ℝ)..t, g s := by
  have he : (∫ s in (0 : ℝ)..t, g s) = ∫ s in (0 : ℝ)..t, deriv f s := by
    apply intervalIntegral.integral_congr_ae
    filter_upwards [hd] with s hs hst
    rw [uIoc_of_le ht] at hst
    exact (hs hst.1).deriv.symm
  rw [he, (ha t ht).integral_deriv_eq_sub, add_sub_cancel]

private theorem coord_dynamics {f g : ℝ → ℝ} {c B : ℝ} (hm : Measurable g)
    (hb : ∀ t : ℝ, ‖g t‖ ≤ B)
    (hp : ∀ t : ℝ, 0 ≤ t → f t = c + ∫ s in (0 : ℝ)..t, g s) :
    (∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval f 0 R) ∧
      (∀ᵐ t : ℝ, 0 < t → HasDerivAt f (g t) t) := by
  have hi : LocallyIntegrable g volume := by
    apply locallyIntegrable_iff.mpr
    intro k hk
    have hc : IntegrableOn (fun _ : ℝ => B) k volume := integrableOn_const hk.measure_lt_top.ne
    exact hc.integrable.mono' hm.aestronglyMeasurable (Eventually.of_forall hb)
  constructor
  · intro R hR
    have hint : IntervalIntegrable g volume 0 R :=
      (hi.integrableOn_isCompact isCompact_uIcc).intervalIntegrable
    have ha := hint.absolutelyContinuousOnInterval_intervalIntegral (c := 0) left_mem_uIcc
    rw [absolutelyContinuousOnInterval_iff] at ha ⊢
    intro ε hε
    obtain ⟨δ, hδ, hbound⟩ := ha ε hε
    refine ⟨δ, hδ, ?_⟩
    intro E hE hsum
    refine lt_of_eq_of_lt ?_ (hbound E hE hsum)
    apply Finset.sum_congr rfl
    intro i hi
    obtain ⟨hl, hr⟩ := hE.1 i hi
    rw [uIcc_of_le hR] at hl hr
    rw [hp _ hl.1, hp _ hr.1, dist_add_left]
  · filter_upwards [LocallyIntegrable.ae_hasDerivAt_integral hi] with t ht ht'
    apply ((ht 0).const_add c).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht'] with s hs
    exact hp s (le_of_lt hs)

theorem dynamics_iff {x h F : ℝ → ℝ × ℝ} {B : ℝ}
    (hconst : ∀ t : ℝ, 0 ≤ t → h t = h 0) (hm : Measurable F)
    (hb : ∀ t : ℝ, ‖F t‖ ≤ B) :
    Dynamics h x F ↔ ∀ t : ℝ, x t = h t + ∫ s in (0 : ℝ)..max t 0, F s := by
  have hi (t : ℝ) : IntervalIntegrable F volume 0 t :=
    (intervalIntegrable_const (c := B)).mono_fun' hm.aestronglyMeasurable
      (Eventually.of_forall hb)
  have hfst (t : ℝ) : (∫ s in (0 : ℝ)..t, (F s).1) = (∫ s in (0 : ℝ)..t, F s).1 :=
    (ContinuousLinearMap.fst ℝ ℝ ℝ).intervalIntegral_comp_comm (hi t)
  have hsnd (t : ℝ) : (∫ s in (0 : ℝ)..t, (F s).2) = (∫ s in (0 : ℝ)..t, F s).2 :=
    (ContinuousLinearMap.snd ℝ ℝ ℝ).intervalIntegral_comp_comm (hi t)
  constructor
  · intro d t
    rcases le_total t 0 with ht | ht
    · simpa only [max_eq_right ht, intervalIntegral.integral_same, add_zero] using d.past t ht
    rw [max_eq_left ht, hconst t ht, ← d.past 0 le_rfl]
    apply Prod.ext
    · rw [Prod.fst_add, ← hfst]
      exact coord_integral d.acG d.eqG t ht
    · rw [Prod.snd_add, ← hsnd]
      exact coord_integral d.acI d.eqI t ht
  · intro he
    have hpos (t : ℝ) (ht : 0 ≤ t) : x t = h 0 + ∫ s in (0 : ℝ)..t, F s := by
      rw [he, max_eq_left ht, hconst t ht]
    have hg := coord_dynamics (f := fun t => (x t).1) (c := (h 0).1) hm.fst
      (fun t => (norm_fst_le _).trans (hb t)) (fun t ht => by rw [hpos t ht, Prod.fst_add, hfst])
    have hi' := coord_dynamics (f := fun t => (x t).2) (c := (h 0).2) hm.snd
      (fun t => (norm_snd_le _).trans (hb t)) (fun t ht => by rw [hpos t ht, Prod.snd_add, hsnd])
    refine ⟨?_, hg.1, hi'.1, hg.2, hi'.2⟩
    intro t ht
    simpa only [max_eq_right ht, intervalIntegral.integral_same, add_zero] using he t

theorem Dynamics.classicalG {x h F : ℝ → ℝ × ℝ}
    (d : Dynamics h x F) (hc : Continuous (fun t => (F t).1)) :
    ∀ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).1) (F t).1 t := by
  intro t ht
  have hd := intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable 0 t)
    hc.stronglyMeasurable.stronglyMeasurableAtFilter hc.continuousAt
  apply (hd.const_add (x 0).1).congr_of_eventuallyEq
  filter_upwards [Ioi_mem_nhds ht] with s hs
  exact coord_integral d.acG d.eqG s (le_of_lt hs)

end SDM.AEModel
end

/-! ## 5. A bounded causal response for measurable families of delay laws

Clipping restricts the Hill function to a compact interval on which it is
continuously differentiable. This yields a common Lipschitz constant. -/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.AEModel

def clip (M x : ℝ) := min (max x 0) M

theorem clip_le_diff (M x y : ℝ) : |clip M x - clip M y| ≤ |x - y| := by
  exact (abs_min_sub_min_le_max (max x 0) M (max y 0) M).trans
    (max_le (abs_max_sub_max_le_abs x y 0) (by simp))

def response (p : Params) (M : ℝ) (ν : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ) (t : ℝ) :=
  ∫ s, p.hill (clip M (x (t - s)).1) ∂ν t

private theorem hill_reg {p : Params} (h : Valid p) (hγ : 1 < p.γ) (M : ℝ) :
    ContDiffOn ℝ 1 p.hill (Icc 0 M) := by
  have hn : ContDiffOn ℝ 1 (fun x : ℝ => x ^ p.γ) (Icc 0 M) := by
    simpa using (Real.contDiff_rpow_const_of_le (n := 1) (p := p.γ)
      (by simpa using hγ.le)).contDiffOn (s := Icc 0 M)
  have hd : ContDiffOn ℝ 1 (fun x : ℝ => p.α ^ p.γ + x ^ p.γ) (Icc 0 M) :=
    contDiffOn_const.add hn
  refine (hn.div hd (fun x hx =>
    (add_pos_of_pos_of_nonneg (Real.rpow_pos_of_pos h.hα _) (Real.rpow_nonneg hx.1 _)).ne')).congr ?_
  intro x hx
  simp only [Params.hill, max_eq_left hx.1, Pi.div_apply]

theorem hill_range {p : Params} (h : Valid p) (x : ℝ) : p.hill x ∈ Icc 0 1 := by
  have hn := Real.rpow_nonneg (le_max_right x 0) p.γ
  have ha := Real.rpow_pos_of_pos h.hα p.γ
  have hd := add_pos_of_pos_of_nonneg ha hn
  exact ⟨div_nonneg hn hd.le, (div_le_one hd).mpr (le_add_of_nonneg_left ha.le)⟩

theorem response_spec {p : Params} {M : ℝ} {ν : ℝ → Measure ℝ}
    (h : Valid p) (hγ : 1 < p.γ) (hM : 0 < M)
    (hm : Measurable ν) (hp : ∀ t, IsProbabilityMeasure (ν t))
    (hl : ∀ t, ∀ᵐ s ∂ν t, s ∈ Icc 0 p.T) :
    ∃ L : ℝ, 0 ≤ L ∧
      (∀ x, Continuous x → Measurable (response p M ν x)) ∧
      (∀ x, Continuous x → ∀ t, response p M ν x t ∈ Icc 0 1) ∧
      (∀ x y, Continuous x → Continuous y → ∀ t : ℝ, ∀ D : ℝ, 0 ≤ D →
        (∀ r : ℝ, r ≤ t → ‖x r - y r‖ ≤ D) →
        |response p M ν x t - response p M ν y t| ≤ L * D) := by
  have hreg := hill_reg h hγ M
  obtain ⟨L, hL⟩ := hreg.exists_lipschitzOnWith one_ne_zero (convex_Icc _ _) isCompact_Icc
  have hclip (z : ℝ) : clip M z ∈ Icc 0 M :=
    ⟨le_min (le_max_right _ _) hM.le, min_le_right _ _⟩
  have hc : Continuous (fun z : ℝ => p.hill (clip M z)) :=
    hreg.continuousOn.comp_continuous
      ((continuous_id.max continuous_const).min continuous_const) hclip
  let F (x : ℝ → ℝ × ℝ) (t s : ℝ) := p.hill (clip M (x (t - s)).1)
  have hcF {x : ℝ → ℝ × ℝ} (hx : Continuous x) (t : ℝ) : Continuous (F x t) :=
    hc.comp (hx.comp (continuous_const.sub continuous_id)).fst
  refine ⟨L, L.coe_nonneg, ?_, ?_, ?_⟩
  · intro x hx
    let κ : ProbabilityTheory.Kernel ℝ ℝ := ⟨ν, hm⟩
    let _ : ProbabilityTheory.IsMarkovKernel κ := ⟨hp⟩
    have hj : Continuous (fun z : ℝ × ℝ => F x z.1 z.2) :=
      hc.comp (hx.comp (continuous_fst.sub continuous_snd)).fst
    exact (hj.stronglyMeasurable.integral_kernel_prod_right' (κ := κ)).measurable
  · intro x hx t
    let _ := hp t
    obtain ⟨s, _, hs⟩ := mean_attained (hcF hx t).continuousOn (hl t)
    change (∫ s, F x t s ∂ν t) ∈ Icc 0 1
    rw [← hs]
    exact hill_range h _
  · intro x y hx hy t D _hD hxy
    let _ := hp t
    have hi {z : ℝ → ℝ × ℝ} (hz : Continuous z) : Integrable (F z t) (ν t) := by
      have hi' : IntegrableOn (F z t) (Icc 0 p.T) (ν t) :=
        (hcF hz t).continuousOn.integrableOn_compact isCompact_Icc
      rwa [IntegrableOn, Measure.restrict_eq_self_of_ae_mem (hl t)] at hi'
    have bound : ∀ᵐ s ∂ν t, ‖F x t s - F y t s‖ ≤ (L : ℝ) * D := by
      filter_upwards [hl t] with s hs
      have hz := hL.dist_le_mul _ (hclip (x (t - s)).1) _ (hclip (y (t - s)).1)
      rw [Real.dist_eq, Real.dist_eq] at hz
      rw [Real.norm_eq_abs]
      refine hz.trans (mul_le_mul_of_nonneg_left ((clip_le_diff _ _ _).trans ?_) L.coe_nonneg)
      rw [← Real.norm_eq_abs]
      exact (norm_fst_le (x (t - s) - y (t - s))).trans (hxy _ (sub_le_self _ hs.1))
    change |(∫ s, F x t s ∂ν t) - ∫ s, F y t s ∂ν t| ≤ (L : ℝ) * D
    rw [← integral_sub (hi hx) (hi hy), ← Real.norm_eq_abs]
    simpa only [probReal_univ, mul_one] using norm_integral_le_of_norm_le_const bound

end SDM.AEModel
end

/-! ## 6. Uniform bounds for the truncated equations -/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.AEModel

def truncated (p : Params) (M N : ℝ) (ν : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ) (t : ℝ) : ℝ × ℝ :=
  (p.b - p.e * clip M (x t).1 - p.a * clip M (x t).1 * clip N (x t).2,
   p.d * response p M ν x t - p.c * clip N (x t).2)

private theorem clip_abs_bound {M : ℝ} (hM : 0 < M) (z : ℝ) : |clip M z| ≤ M := by
  have hn : 0 ≤ clip M z := le_min (le_max_right _ _) hM.le
  rw [abs_of_nonneg hn]
  exact min_le_right _ _

private theorem field_glucose_diff {p : Params} {M N D u U v V : ℝ}
    (h : Valid p) (hu : |U| ≤ M) (hv : |v| ≤ N)
    (hgu : |u - U| ≤ D) (hiv : |v - V| ≤ D) :
    |(p.b - p.e * u - p.a * u * v) - (p.b - p.e * U - p.a * U * V)| ≤
      (p.e + p.a * N + p.a * M) * D := by
  have he := h.he
  have ha := h.ha
  have hg : |p.e + p.a * v| ≤ p.e + p.a * N := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_of_pos he, abs_of_pos ha]
    exact add_le_add le_rfl (mul_le_mul_of_nonneg_left hv ha.le)
  have hi : |p.a * U| ≤ p.a * M := by
    rw [abs_mul, abs_of_pos ha]
    exact mul_le_mul_of_nonneg_left hu ha.le
  rw [show (p.b - p.e * u - p.a * u * v) - (p.b - p.e * U - p.a * U * V) =
    -(p.e + p.a * v) * (u - U) - (p.a * U) * (v - V) by ring]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_neg, abs_mul, add_mul]
  exact add_le_add (mul_le_mul hg hgu (abs_nonneg _) ((abs_nonneg _).trans hg))
    (mul_le_mul hi hiv (abs_nonneg _) ((abs_nonneg _).trans hi))

theorem truncated_spec {p : Params} {M N : ℝ} {ν : ℝ → Measure ℝ}
    (h : Valid p) (hγ : 1 < p.γ) (hM : 0 < M) (hN : 0 < N)
    (hm : Measurable ν) (hp : ∀ t, IsProbabilityMeasure (ν t))
    (hl : ∀ t, ∀ᵐ s ∂ν t, s ∈ Icc 0 p.T) :
    ∃ B K : ℝ, 0 ≤ B ∧ 0 ≤ K ∧
      (∀ x, Continuous x → Measurable (truncated p M N ν x)) ∧
      (∀ x, Continuous x → ∀ t : ℝ, ‖truncated p M N ν x t‖ ≤ B) ∧
      (∀ x y, Continuous x → Continuous y → ∀ t : ℝ, 0 ≤ t → ∀ D : ℝ, 0 ≤ D →
        (∀ r : ℝ, r ≤ t → ‖x r - y r‖ ≤ D) →
        ‖truncated p M N ν x t - truncated p M N ν y t‖ ≤ K * D) := by
  obtain ⟨L, hL, hmeas, hresp, hdiff⟩ := response_spec h hγ hM hm hp hl
  have ha := h.ha
  have hb := h.hb
  have hc := h.hc
  have hd := h.hd
  have he := h.he
  refine ⟨max (p.b + p.e * M + p.a * M * N) (p.d + p.c * N),
    max (p.e + p.a * N + p.a * M) (p.d * L + p.c), by positivity, by positivity, ?_, ?_, ?_⟩
  · intro x hx
    have hu : Measurable (fun t => clip M (x t).1) :=
      (hx.fst.measurable.max measurable_const).min measurable_const
    have hv : Measurable (fun t => clip N (x t).2) :=
      (hx.snd.measurable.max measurable_const).min measurable_const
    exact ((measurable_const.sub (measurable_const.mul hu)).sub
      ((measurable_const.mul hu).mul hv)).prodMk
      ((measurable_const.mul (hmeas x hx)).sub (measurable_const.mul hv))
  · intro x hx t
    have hu := clip_abs_bound hM (x t).1
    have hv := clip_abs_bound hN (x t).2
    have hr := hresp x hx t
    rw [norm_prod_le_iff]
    simp only [truncated, Real.norm_eq_abs]
    constructor
    · refine le_trans ((abs_sub _ _).trans ?_) (le_max_left _ _)
      refine add_le_add ((abs_sub _ _).trans ?_) ?_
      · rw [abs_of_pos hb, abs_mul, abs_of_pos he]
        exact add_le_add le_rfl (mul_le_mul_of_nonneg_left hu he.le)
      · rw [abs_mul, abs_mul, abs_of_pos ha]
        exact mul_le_mul (mul_le_mul_of_nonneg_left hu ha.le) hv
          (abs_nonneg _) (mul_nonneg ha.le hM.le)
    · refine le_trans ((abs_sub _ _).trans ?_) (le_max_right _ _)
      rw [abs_mul, abs_mul, abs_of_pos hd, abs_of_pos hc, abs_of_nonneg hr.1]
      exact add_le_add (mul_le_of_le_one_right hd.le hr.2) (mul_le_mul_of_nonneg_left hv hc.le)
  · intro x y hx hy t _ht D hD hxy
    have hdist := norm_prod_le_iff.mp (hxy t le_rfl)
    simp only [Prod.fst_sub, Prod.snd_sub, Real.norm_eq_abs] at hdist
    have hu := (clip_le_diff M _ _).trans hdist.1
    have hv := (clip_le_diff N _ _).trans hdist.2
    have hr := hdiff x y hx hy t D hD hxy
    rw [norm_prod_le_iff]
    simp only [truncated, Prod.fst_sub, Prod.snd_sub, Real.norm_eq_abs]
    constructor
    · exact (field_glucose_diff h (clip_abs_bound hM _) (clip_abs_bound hN _) hu hv).trans
        (mul_le_mul_of_nonneg_right (le_max_left _ _) hD)
    · refine le_trans ?_ (mul_le_mul_of_nonneg_right (le_max_right _ _) hD)
      rw [sub_sub_sub_comm, ← mul_sub, ← mul_sub, add_mul, mul_assoc]
      refine (abs_sub _ _).trans ?_
      rw [abs_mul, abs_mul, abs_of_pos hd, abs_of_pos hc]
      exact add_le_add (mul_le_mul_of_nonneg_left hr hd.le) (mul_le_mul_of_nonneg_left hv hc.le)

end SDM.AEModel
end

/-! ## 7. Scalar comparison

Scalar comparison for absolutely continuous trajectories. The estimates are
needed only almost everywhere, with no derivative condition where f is negative.
-/

open Filter MeasureTheory Real Set

namespace SDM.AEModel

/-- An upper barrier and a linear lower estimate preserve the interval (0, M]. -/
theorem scalar_bounds {f : ℝ → ℝ} {M K : ℝ}
    (hac : ∀ T : ℝ, 0 ≤ T → AbsolutelyContinuousOnInterval f 0 T)
    (h0 : 0 < f 0) (hm : f 0 ≤ M) (hk : 0 ≤ K)
    (hd : ∀ᵐ t : ℝ, 0 < t → ∃ r : ℝ, HasDerivAt f r t ∧
      (M ≤ f t → r ≤ 0) ∧ (0 ≤ f t → -K * f t ≤ r)) :
    ∀ t : ℝ, 0 ≤ t → 0 < f t ∧ f t ≤ M := by
  intro t ht
  have hc : ContinuousOn f (Icc 0 t) := by
    simpa only [uIcc_of_le ht] using (hac t ht).continuousOn
  have compact (a : ℝ) : IsCompact (Icc 0 t ∩ f ⁻¹' Iic a) :=
    isCompact_Icc.of_isClosed_subset
      (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic) inter_subset_left
  constructor
  · -- Up to a first nonpositive value, the integrating factor gives a positive lower bound.
    by_contra! hbad
    obtain ⟨u, hu, hmin⟩ := (compact 0).exists_isMinOn
      ⟨t, right_mem_Icc.mpr ht, hbad⟩ continuousOn_id
    have he : AbsolutelyContinuousOnInterval (fun s => exp (K * s)) 0 u :=
      ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
    have hinc : 0 ≤ exp (K * u) * f u - exp (K * 0) * f 0 := by
      rw [← (he.fun_mul (hac u hu.1.1)).integral_deriv_eq_sub,
        intervalIntegral.integral_of_le hu.1.1, integral_Ioc_eq_integral_Ioo]
      apply integral_nonneg_of_ae
      apply (ae_restrict_iff' measurableSet_Ioo).mpr
      filter_upwards [hd] with s hs hsu
      have hpos : 0 < f s := by
        by_contra! hn
        exact hsu.2.not_ge (hmin ⟨⟨hsu.1.le, hsu.2.le.trans hu.1.2⟩, hn⟩)
      obtain ⟨r, hr, _, hlo⟩ := hs hsu.1
      have hlin : HasDerivAt (fun x => K * x) K s := by
        simpa using (hasDerivAt_id' s).const_mul K
      rw [(hlin.exp.fun_mul hr).deriv]
      change 0 ≤ _
      linarith only [mul_le_mul_of_nonneg_left (hlo hpos.le) (exp_pos (K * s)).le]
    rw [mul_zero, exp_zero, one_mul] at hinc
    have hfac := Real.one_le_exp_iff.mpr (mul_nonneg hk hu.1.1)
    exact (h0.trans_le (sub_nonneg.mp hinc)).not_ge
      (mul_nonpos_of_nonneg_of_nonpos (zero_le_one.trans hfac) hu.2)
  · -- After the last point at or below M, the derivative is nonpositive a.e.
    obtain ⟨u, hu, hmax⟩ := (compact M).exists_isMaxOn
      ⟨0, left_mem_Icc.mpr ht, hm⟩ continuousOn_id
    have hf : AbsolutelyContinuousOnInterval f u t := by
      apply (hac t ht).mono
      rw [uIcc_of_le hu.1.2, uIcc_of_le ht]
      exact Icc_subset_Icc hu.1.1 le_rfl
    apply le_trans (b := f u) _ hu.2
    apply sub_nonpos.mp
    rw [← hf.integral_deriv_eq_sub, intervalIntegral.integral_of_le hu.1.2]
    apply integral_nonpos_of_ae
    apply (ae_restrict_iff' measurableSet_Ioc).mpr
    filter_upwards [hd] with s hs hst
    have hs0 := hu.1.1.trans_lt hst.1
    have habove : M < f s := by
      by_contra! hn
      exact hst.1.not_ge (hmax ⟨⟨hs0.le, hst.2⟩, hn⟩)
    obtain ⟨r, hr, hup, _⟩ := hs hs0
    exact hr.deriv.trans_le (hup habove.le)

end SDM.AEModel

/-! ## 8. Bounds for both systems

Bounds for the original and clipped systems. Only the range of the
secretion input matters. The insulin bound supplies a constant in the
lower differential estimate for glucose.
-/

open Set Filter MeasureTheory

namespace SDM.AEModel

private theorem rectangle_for (q : ℝ → ℝ → ℝ)
    (qrange : ∀ {A x : ℝ}, 0 ≤ A → 0 ≤ x → q A x ∈ Icc 0 x)
    (qhigh : ∀ {A x : ℝ}, A ≤ x → A ≤ q A x)
    {p : Params} {M N : ℝ} {G I y : ℝ → ℝ}
    (h : Valid p) (hG : 0 < G 0) (hI : 0 < I 0)
    (g0 : G 0 ≤ M) (i0 : I 0 ≤ N) (gm : p.b ≤ p.e * M) (im : p.d ≤ p.c * N)
    (gac : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval G 0 R)
    (iac : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval I 0 R)
    (hy : ∀ᵐ t : ℝ, 0 < t → y t ∈ Icc 0 1)
    (gd : ∀ᵐ t : ℝ, 0 < t → HasDerivAt G
      (p.b - p.e * q M (G t) - p.a * q M (G t) * q N (I t)) t)
    (id : ∀ᵐ t : ℝ, 0 < t → HasDerivAt I (p.d * y t - p.c * q N (I t)) t) :
    ∀ t : ℝ, 0 ≤ t → (0 < G t ∧ G t ≤ M) ∧ (0 < I t ∧ I t ≤ N) := by
  have hM := hG.le.trans g0
  have hN := hI.le.trans i0
  have ib : ∀ t : ℝ, 0 ≤ t → 0 < I t ∧ I t ≤ N := by
    apply scalar_bounds iac hI i0 h.hc.le
    filter_upwards [hy, id] with t hyt hit ht
    obtain ⟨hyl, hyu⟩ := hyt ht
    refine ⟨_, hit ht, ?_, ?_⟩
    · intro hi
      exact sub_nonpos.mpr ((mul_le_of_le_one_right h.hd.le hyu).trans
        (im.trans (mul_le_mul_of_nonneg_left (qhigh hi) h.hc.le)))
    · intro hi
      linarith only [mul_nonneg h.hd.le hyl,
        mul_le_mul_of_nonneg_left (qrange hN hi).2 h.hc.le]
  have gb : ∀ t : ℝ, 0 ≤ t → 0 < G t ∧ G t ≤ M := by
    apply scalar_bounds gac hG g0 (add_nonneg h.he.le (mul_nonneg h.ha.le hN))
    filter_upwards [gd] with t hgt ht
    obtain ⟨hil, hiu⟩ := ib t ht.le
    obtain ⟨hql, hqu⟩ := qrange hN hil.le
    refine ⟨_, hgt ht, ?_, ?_⟩
    · intro hg
      have hq := qhigh hg
      exact (sub_le_self _ (mul_nonneg (mul_nonneg h.ha.le (hM.trans hq)) hql)).trans
        (sub_nonpos.mpr (gm.trans (mul_le_mul_of_nonneg_left hq h.he.le)))
    · intro hg
      have hq := (qrange hM hg).2
      have hp := mul_le_mul hq (hqu.trans hiu) hql hg
      linarith only [h.hb, mul_le_mul_of_nonneg_left hq h.he.le,
        mul_le_mul_of_nonneg_left hp h.ha.le]
  exact fun t ht => ⟨gb t ht, ib t ht⟩

/-- Both coordinates of any solution remain in the positive rectangle. -/
theorem rectangle {p : Params} {M N : ℝ} {G I y : ℝ → ℝ}
    (h : Valid p) (hG : 0 < G 0) (hI : 0 < I 0)
    (g0 : G 0 ≤ M) (i0 : I 0 ≤ N) (gm : p.b ≤ p.e * M) (im : p.d ≤ p.c * N)
    (gac : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval G 0 R)
    (iac : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval I 0 R)
    (hy : ∀ᵐ t : ℝ, 0 < t → y t ∈ Icc 0 1)
    (gd : ∀ᵐ t : ℝ, 0 < t → HasDerivAt G (p.b - p.e * G t - p.a * G t * I t) t)
    (id : ∀ᵐ t : ℝ, 0 < t → HasDerivAt I (p.d * y t - p.c * I t) t) :
    ∀ t : ℝ, 0 ≤ t → (0 < G t ∧ G t ≤ M) ∧ (0 < I t ∧ I t ≤ N) :=
  rectangle_for (fun _ x => x) (fun _ hx => ⟨hx, le_rfl⟩) (fun hx => hx)
    h hG hI g0 i0 gm im gac iac hy gd id

/-- The clipped equations preserve the same rectangle, so clipping is inactive. -/
theorem rectangle_clip {p : Params} {M N : ℝ} {G I y : ℝ → ℝ}
    (h : Valid p) (hG : 0 < G 0) (hI : 0 < I 0)
    (g0 : G 0 ≤ M) (i0 : I 0 ≤ N) (gm : p.b ≤ p.e * M) (im : p.d ≤ p.c * N)
    (gac : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval G 0 R)
    (iac : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval I 0 R)
    (hy : ∀ᵐ t : ℝ, 0 < t → y t ∈ Icc 0 1)
    (gd : ∀ᵐ t : ℝ, 0 < t → HasDerivAt G
      (p.b - p.e * clip M (G t) - p.a * clip M (G t) * clip N (I t)) t)
    (id : ∀ᵐ t : ℝ, 0 < t → HasDerivAt I (p.d * y t - p.c * clip N (I t)) t) :
    ∀ t : ℝ, 0 ≤ t → (0 < G t ∧ G t ≤ M) ∧ (0 < I t ∧ I t ≤ N) := by
  refine rectangle_for clip ?_ ?_ h hG hI g0 i0 gm im gac iac hy gd id
  · intro A x hA hx
    rw [clip, max_eq_left hx]
    exact ⟨le_min hx hA, min_le_left _ _⟩
  · intro A x hx
    exact le_min (hx.trans (le_max_left _ _)) le_rfl

end SDM.AEModel

/-! ## 9. Removing the auxiliary bounds

The differential equations below are the equations of PR 1363, with
Lebesgue-almost-everywhere time quantifiers. No sign or boundedness
assumption on the future trajectory enters the uniqueness statement. -/

noncomputable section
open Set Filter Real MeasureTheory SDM.Switching
namespace SDM.AEModel

variable {p : Params} {g i : ℝ → ℝ} {μ ν : ℝ → Measure ℝ}
  {x : ℝ → ℝ × ℝ} {M N : ℝ}

def average (p : Params) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ) (t : ℝ) : ℝ :=
  ∫ s, p.hill (x (t - s)).1 ∂μ t

def rhs (p : Params) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ) (t : ℝ) : ℝ × ℝ :=
  (p.b - p.e * (x t).1 - p.a * (x t).1 * (x t).2,
   p.d * average p μ x t - p.c * (x t).2)

def Inside (M N : ℝ) (x : ℝ → ℝ × ℝ) : Prop :=
  ∀ t : ℝ, 0 ≤ t → (0 < (x t).1 ∧ (x t).1 ≤ M) ∧ (0 < (x t).2 ∧ (x t).2 ≤ N)

theorem hill_cont (h : Valid p) : Continuous p.hill := by
  have hp : Continuous (fun z : ℝ => (max z 0) ^ p.γ) :=
    (continuous_id.max continuous_const).rpow_const fun _ => Or.inr h.hγ.le
  exact hp.div (continuous_const.add hp) (fun z =>
    (add_pos_of_pos_of_nonneg (rpow_pos_of_pos h.hα _)
      (rpow_nonneg (le_max_right z 0) _)).ne')

theorem average_range (h : Valid p) (hc : Continuous x) (law : AELaw p μ) :
    ∀ᵐ t : ℝ, 0 < t → average p μ x t ∈ Icc 0 1 := by
  filter_upwards [law.good] with t ht ht'
  obtain ⟨hprob, hlags⟩ := ht ht'
  have hf : Continuous (fun s => p.hill (x (t - s)).1) :=
    (hill_cont h).comp (hc.comp (continuous_const.sub continuous_id)).fst
  obtain ⟨s, _, he⟩ := mean_attained hf.continuousOn hlags
  unfold average
  rw [← he]
  exact hill_range h _

private theorem initial (h : Valid p) (data : History p g i) (c : Caps p g i M N)
    (past : ∀ t, t ≤ 0 → x t = seed p g i t) :
    (0 < (x 0).1 ∧ 0 < (x 0).2) ∧ (x 0).1 ≤ M ∧ (x 0).2 ≤ N := by
  have hz : (0 : ℝ) ∈ Icc (-p.T) 0 := ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  rw [past 0 le_rfl, seed_on hz]
  exact ⟨data.pos 0 hz, c.past 0 hz, c.i0⟩

theorem original_bounds (h : Valid p) (data : History p g i) (c : Caps p g i M N)
    (law : AELaw p μ) (hc : Continuous x)
    (d : Dynamics (seed p g i) x (rhs p μ x)) : Inside M N x := by
  obtain ⟨⟨hg, hi⟩, g0, i0⟩ := initial h data c d.past
  exact rectangle h hg hi g0 i0 c.gm c.im d.acG d.acI (average_range h hc law) d.eqG d.eqI

theorem truncated_bounds (h : Valid p) (hγ : 1 < p.γ) (data : History p g i)
    (c : Caps p g i M N) (rep : Representative p μ ν) (hc : Continuous x)
    (d : Dynamics (seed p g i) x (truncated p M N ν x)) : Inside M N x := by
  obtain ⟨⟨hg, hi⟩, g0, i0⟩ := initial h data c d.past
  obtain ⟨_, _, _, hrange, _⟩ := response_spec h hγ c.hM rep.meas rep.prob rep.lags
  have hy : ∀ᵐ t : ℝ, 0 < t → response p M ν x t ∈ Icc 0 1 :=
    Eventually.of_forall fun t _ => hrange x hc t
  exact rectangle_clip h hg hi g0 i0 c.gm c.im d.acG d.acI hy d.eqG d.eqI

private theorem clip_of_in {z A : ℝ} (hz : 0 < z ∧ z ≤ A) : clip A z = z := by
  rw [clip, max_eq_left hz.1.le, min_eq_left hz.2]

theorem remove_clips (data : History p g i) (c : Caps p g i M N)
    (rep : Representative p μ ν) (past : ∀ t, t ≤ 0 → x t = seed p g i t)
    (b : Inside M N x) :
    ∀ᵐ t : ℝ, 0 < t → truncated p M N ν x t = rhs p μ x t := by
  have hg (r : ℝ) (hr : -p.T ≤ r) : clip M (x r).1 = (x r).1 := by
    rcases le_total 0 r with hr' | hr'
    · exact clip_of_in (b r hr').1
    · have hs : r ∈ Icc (-p.T) 0 := ⟨hr, hr'⟩
      rw [past r hr', seed_on hs]
      exact clip_of_in ⟨(data.pos r hs).1, c.past r hs⟩
  filter_upwards [rep.agree] with t ht ht'
  have ha : response p M ν x t = average p μ x t := by
    unfold response average
    rw [ht ht']
    apply integral_congr_ae
    filter_upwards [rep.lags t] with s hs
    rw [hg (t - s) (by linarith [hs.2])]
  rw [truncated, rhs, ha, clip_of_in (b t ht'.le).1, clip_of_in (b t ht'.le).2]

theorem Dynamics.change {a F H : ℝ → ℝ × ℝ} (d : Dynamics a x F)
    (he : ∀ᵐ t : ℝ, 0 < t → F t = H t) : Dynamics a x H := by
  refine ⟨d.past, d.acG, d.acI, ?_, ?_⟩
  · filter_upwards [d.eqG, he] with t ht he' hp
    rw [← he' hp]
    exact ht hp
  · filter_upwards [d.eqI, he] with t ht he' hp
    rw [← he' hp]
    exact ht hp

theorem unclipped_iff (h : Valid p) (hγ : 1 < p.γ) (data : History p g i)
    (c : Caps p g i M N) (law : AELaw p μ) (rep : Representative p μ ν)
    (hc : Continuous x) :
    Dynamics (seed p g i) x (rhs p μ x) ↔ Dynamics (seed p g i) x (truncated p M N ν x) := by
  constructor
  · intro d
    have he := remove_clips data c rep d.past (original_bounds h data c law hc d)
    exact d.change (he.mono fun _ ht hp => (ht hp).symm)
  · intro d
    exact d.change (remove_clips data c rep d.past (truncated_bounds h hγ data c rep hc d))

/-- All solution candidates use the same past extension for this step only. -/
theorem canonical_unique (h : Valid p) (hγ : 1 < p.γ) (data : History p g i)
    (law : AELaw p μ) :
    ∃! x, Continuous x ∧ Dynamics (seed p g i) x (rhs p μ x) := by
  obtain ⟨M, N, c⟩ := caps h data
  obtain ⟨ν, rep⟩ := law.replace h
  obtain ⟨B, K, hb, hk, hm, bd, lip⟩ :=
    truncated_spec h hγ c.hM c.hN rep.meas rep.prob rep.lags
  have vf := volterra_unique (seed_cont h data) hb hk hm (fun x hx t _ => bd x hx t) lip
  have he (x : ℝ → ℝ × ℝ) (hc : Continuous x) :=
    (unclipped_iff h hγ data c law rep hc).trans
      (dynamics_iff (seed_future p g i) (hm x hc) (bd x hc))
  obtain ⟨x, ⟨hc, hx⟩, hu⟩ := vf
  exact ⟨x, ⟨hc, (he x hc).mpr hx⟩, fun y hy => hu y ⟨hy.1, (he y hy.1).mp hy.2⟩⟩

end SDM.AEModel
end

/-! ## 10. Statements on the original history domain

We compare solutions only on [-T,∞). The solution predicate makes no
assumptions before -T. Positivity and the forward bounds are conclusions. -/

noncomputable section
open Set Filter Real MeasureTheory SDM.Switching
namespace SDM.AEModel

/-- A pair of continuous trajectories extending the given history,
locally absolutely continuous for nonnegative times. -/
structure Solution (p : Params) (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ)
    (x : ℝ → ℝ × ℝ) : Prop where
  cont : ContinuousOn x (Ici (-p.T))
  history : ∀ t ∈ Icc (-p.T) 0, x t = (g t, i t)
  acG : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval (fun t => (x t).1) 0 R
  acI : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval (fun t => (x t).2) 0 R
  glucose : ∀ᵐ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).1)
    (p.b - p.e * (x t).1 - p.a * (x t).1 * (x t).2) t
  insulin : ∀ᵐ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).2)
    (p.d * (∫ s, p.hill (x (t - s)).1 ∂μ t) - p.c * (x t).2) t

variable {p : Params} {g i : ℝ → ℝ} {μ ν : ℝ → Measure ℝ}
  {x : ℝ → ℝ × ℝ}

/-- A change of the law on a time-null set is invisible to this notion of solution. -/
theorem Solution.congr_law (d : Solution p g i μ x)
    (he : ∀ᵐ t : ℝ, 0 < t → μ t = ν t) : Solution p g i ν x := by
  refine ⟨d.cont, d.history, d.acG, d.acI, d.glucose, ?_⟩
  filter_upwards [d.insulin, he] with t ht he' ht'
  rw [← he' ht']
  exact ht ht'

private theorem ac_transfer {f k : ℝ → ℝ} {R : ℝ} (hr : 0 ≤ R)
    (h : AbsolutelyContinuousOnInterval f 0 R) (e : ∀ t, 0 ≤ t → k t = f t) :
    AbsolutelyContinuousOnInterval k 0 R := by
  rw [absolutelyContinuousOnInterval_iff] at h ⊢
  intro ε hε
  obtain ⟨δ, hd, hi⟩ := h ε hε
  refine ⟨δ, hd, ?_⟩
  intro E hE hs
  refine lt_of_eq_of_lt ?_ (hi E hE hs)
  apply Finset.sum_congr rfl
  intro j hj
  obtain ⟨hl, hr'⟩ := hE.1 j hj
  rw [uIcc_of_le hr] at hl hr'
  rw [e _ hl.1, e _ hr'.1]

theorem Solution.extend (d : Solution p g i μ x) (h : Valid p) (law : AELaw p μ) :
    ∃ y, (Continuous y ∧ Dynamics (seed p g i) y (rhs p μ y)) ∧ EqOn x y (Ici (-p.T)) := by
  let y (t : ℝ) := x (max t (-p.T))
  have ey (t : ℝ) (ht : -p.T ≤ t) : y t = x t := congrArg x (max_eq_left ht)
  have ef (t : ℝ) (ht : 0 ≤ t) : y t = x t := ey t ((neg_nonpos.mpr h.hT.le).trans ht)
  have hc : Continuous y := d.cont.comp_continuous
    (continuous_id.max continuous_const) (fun t => mem_Ici.mpr (le_max_right t (-p.T)))
  refine ⟨y, ⟨hc, ?_, ?_, ?_, ?_, ?_⟩, fun t ht => (ey t ht).symm⟩
  · intro t ht
    have hle := max_le ht (neg_nonpos.mpr h.hT.le)
    simp only [seed, min_eq_left hle]
    exact d.history _ ⟨le_max_right _ _, hle⟩
  · exact fun R hr => ac_transfer hr (d.acG R hr) (fun t ht => congrArg Prod.fst (ef t ht))
  · exact fun R hr => ac_transfer hr (d.acI R hr) (fun t ht => congrArg Prod.snd (ef t ht))
  · filter_upwards [d.glucose] with t hd ht
    simp only [rhs, ef t ht.le]
    apply (hd ht).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with s hs
    exact congrArg Prod.fst (ef s (le_of_lt hs))
  · filter_upwards [d.insulin, law.good] with t hd hg ht
    have ha : average p μ y t = ∫ s, p.hill (x (t - s)).1 ∂μ t := by
      apply integral_congr_ae
      filter_upwards [(hg ht).2] with s hs
      rw [ey (t - s) (by linarith [hs.2])]
    simp only [rhs, ha, ef t ht.le]
    apply (hd ht).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with s hs
    exact congrArg Prod.snd (ef s (le_of_lt hs))

def WellPosed (p : Params) (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) : Prop :=
  ∃ x, Solution p g i μ x ∧
    (∀ y, Solution p g i μ y → EqOn y x (Ici (-p.T))) ∧
    (∀ t ∈ Ici (-p.T), 0 < (x t).1 ∧ 0 < (x t).2) ∧
    (∃ M N, Caps p g i M N ∧ Inside M N x) ∧
    (∀ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).1)
      (p.b - p.e * (x t).1 - p.a * (x t).1 * (x t).2) t)

theorem wellPosed (h : Valid p) (hγ : 1 < p.γ) (data : History p g i)
    (law : AELaw p μ) : WellPosed p g i μ := by
  obtain ⟨x, ⟨hc, d⟩, hu⟩ := canonical_unique h hγ data law
  have past (t : ℝ) (ht : t ∈ Icc (-p.T) 0) : x t = (g t, i t) :=
    (d.past t ht.2).trans (seed_on ht)
  obtain ⟨M, N, c⟩ := caps h data
  have b := original_bounds h data c law hc d
  refine ⟨x, ⟨hc.continuousOn, past, d.acG, d.acI, d.eqG, d.eqI⟩, ?_, ?_, ⟨M, N, c, b⟩, ?_⟩
  · intro y hy
    obtain ⟨z, hz, he⟩ := hy.extend h law
    rwa [hu z hz] at he
  · intro t ht
    rcases le_total 0 t with ht' | ht'
    · exact ⟨(b t ht').1.1, (b t ht').2.1⟩
    · rw [past t ⟨ht, ht'⟩]
      exact data.pos t ⟨ht, ht'⟩
  · exact d.classicalG (by simp only [rhs]; fun_prop)

end SDM.AEModel
end

/-! ## 11. Dependence on the prescribed history at a fixed law

The estimate is uniform over histories with the indicated common caps.
Its growth in time does not establish asymptotic stability. -/

noncomputable section
open Set Filter Real MeasureTheory SDM.Switching
namespace SDM.AEModel

def HistoryEstimate (p : Params) : Prop :=
  ∀ (μ : ℝ → Measure ℝ), AELaw p μ → ∀ M N, 0 < M → 0 < N →
    ∃ A : ℝ, 0 < A ∧ ∀ (g i f j : ℝ → ℝ) (x y : ℝ → ℝ × ℝ) (δ : ℝ),
      History p g i → History p f j → Caps p g i M N → Caps p f j M N →
      Solution p g i μ x → Solution p f j μ y → 0 ≤ δ →
      (∀ s ∈ Icc (-p.T) 0, ‖(g s, i s) - (f s, j s)‖ ≤ δ) →
      ∀ t : ℝ, 0 ≤ t → ‖x t - y t‖ ≤ 2 * δ * exp (A * t)

theorem history_estimate {p : Params} (h : Valid p) (hγ : 1 < p.γ) : HistoryEstimate p := by
  intro μ law M N hm hn
  obtain ⟨ν, rep⟩ := law.replace h
  obtain ⟨B, K, _, hk, hmeas, bd, lip⟩ :=
    truncated_spec h hγ hm hn rep.meas rep.prob rep.lags
  refine ⟨2 * K + 1, by positivity, ?_⟩
  intro g i f j x y δ dg df cg cf sx sy hδ diff t ht
  obtain ⟨X, ⟨cx, dx⟩, ex⟩ := sx.extend h law
  obtain ⟨Y, ⟨cy, dy⟩, ey⟩ := sy.extend h law
  have ix := (dynamics_iff (seed_future p g i) (hmeas X cx) (bd X cx)).mp
    ((unclipped_iff h hγ dg cg law rep cx).mp dx)
  have iy := (dynamics_iff (seed_future p f j) (hmeas Y cy) (bd Y cy)).mp
    ((unclipped_iff h hγ df cf law rep cy).mp dy)
  have hs : ∀ s, ‖seed p g i s - seed p f j s‖ ≤ δ := fun s =>
    diff (min (max s (-p.T)) 0)
      ⟨le_min (le_max_right _ _) (neg_nonpos.mpr h.hT.le), min_le_right _ _⟩
  have hmem : t ∈ Ici (-p.T) := (neg_nonpos.mpr h.hT.le).trans ht
  rw [ex hmem, ey hmem]
  exact volterra_dependence hk hmeas bd lip cx cy ix iy hδ hs t ht

end SDM.AEModel
end

/-! ## 12. Why the time exception matters

At one switch the a.e. equation implies the equations on the open pieces
and the right-hand derivative at the switch. Thus if the ordinary
derivative existed there, we would have a classical solution of PR 1364. -/

noncomputable section
open Set Filter Real MeasureTheory SDM.Switching
open scoped Topology Interval
namespace SDM.AEModel

private theorem recover_switch {f L R : ℝ → ℝ} {τ : ℝ}
    (ht : 0 < τ) (cl : Continuous L) (cr : Continuous R)
    (ha : ∀ b, 0 ≤ b → AbsolutelyContinuousOnInterval f 0 b)
    (he : ∀ᵐ t : ℝ, 0 < t → HasDerivAt f (if t < τ then L t else R t) t)
    (hd : DifferentiableAt ℝ f τ) :
    ∀ t : ℝ, 0 < t → HasDerivAt f (if t < τ then L t else R t) t := by
  have left (b : ℝ) (hb : b ∈ Ioo 0 τ) : f b = f 0 + ∫ s in (0 : ℝ)..b, L s := by
    have e : (∫ s in (0 : ℝ)..b, L s) = ∫ s in (0 : ℝ)..b, deriv f s := by
      apply intervalIntegral.integral_congr_ae
      filter_upwards [he] with s hs hu
      rw [uIoc_of_le hb.1.le] at hu
      simpa only [if_pos (hu.2.trans_lt hb.2)] using (hs hu.1).deriv.symm
    rw [e, (ha b hb.1.le).integral_deriv_eq_sub, add_sub_cancel]
  have right (b : ℝ) (hb : τ ≤ b) : f b = f τ + ∫ s in τ..b, R s := by
    have e : (∫ s in τ..b, R s) = ∫ s in τ..b, deriv f s := by
      apply intervalIntegral.integral_congr_ae
      filter_upwards [he] with s hs hu
      rw [uIoc_of_le hb] at hu
      simpa only [if_neg (not_lt.mpr hu.1.le)] using (hs (ht.trans hu.1)).deriv.symm
    have hac : AbsolutelyContinuousOnInterval f τ b := by
      apply (ha b (ht.le.trans hb)).mono
      rw [uIcc_of_le hb, uIcc_of_le (ht.le.trans hb)]
      exact Icc_subset_Icc ht.le le_rfl
    rw [e, hac.integral_deriv_eq_sub, add_sub_cancel]
  intro t ht'
  split
  · rename_i hlt
    have hder := intervalIntegral.integral_hasDerivAt_right (cl.intervalIntegrable 0 t)
      cl.stronglyMeasurable.stronglyMeasurableAtFilter cl.continuousAt
    apply (hder.const_add (f 0)).congr_of_eventuallyEq
    filter_upwards [Ioo_mem_nhds ht' hlt] with s hs
    exact left s hs
  · rename_i hn
    have hder := (intervalIntegral.integral_hasDerivAt_right (cr.intervalIntegrable τ t)
      cr.stronglyMeasurable.stronglyMeasurableAtFilter cr.continuousAt).const_add (f τ)
    rcases (not_lt.mp hn).eq_or_lt with e | hlt
    · subst t
      have hr : HasDerivWithinAt f (R τ) (Ici τ) τ :=
        hder.hasDerivWithinAt.congr (fun s hs => right s hs) (right τ le_rfl)
      exact hd.hasDerivAt.congr_deriv
        ((uniqueDiffWithinAt_Ici τ).eq_deriv (Ici τ) hd.hasDerivAt.hasDerivWithinAt hr)
    · apply hder.congr_of_eventuallyEq
      filter_upwards [Ioi_mem_nhds hlt] with s hs
      exact right s (le_of_lt hs)

/-- Changing the law on a time-null set cannot repair differentiability
at a switch that rules out a classical solution. -/
theorem corner {p : Params} {τ ℓ u v : ℝ} {g i : ℝ → ℝ}
    {ν : ℝ → Measure ℝ} {x : ℝ → ℝ × ℝ}
    (h : Valid p) (data : History p g i) (ht : 0 < τ) (hl : ℓ ∈ Icc 0 p.T)
    (hu : u ∈ Icc 0 1) (hv : v ∈ Icc 0 1)
    (bad : ¬ Solvable p g i (blend p τ ℓ u v))
    (he : ∀ᵐ t : ℝ, 0 < t → ν t = blend p τ ℓ u v t)
    (sol : Solution p g i ν x) : ¬ DifferentiableAt ℝ (fun t => (x t).2) τ := by
  intro hd
  have law := law_blend (τ := τ) h hl hu hv
  have d := sol.congr_law he
  obtain ⟨y, ⟨hc, hy⟩, hey⟩ := d.extend h (of_law (blend_measurable _ _ _ _ _) law)
  have hy' : DifferentiableAt ℝ (fun t => (y t).2) τ := by
    apply hd.congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with t ht'
    exact congrArg Prod.snd (hey (show t ∈ Ici (-p.T) from
      (neg_nonpos.mpr h.hT.le).trans (le_of_lt ht'))).symm
  have hp (t : ℝ) (hs : t ∈ Icc (-p.T) 0) : y t = (g t, i t) :=
    (hy.past t hs.2).trans (seed_on hs)
  apply bad
  refine ⟨fun t => (y t).1, fun t => (y t).2,
    ⟨hc.fst.continuousOn, hc.snd.continuousOn, ?_, ?_, law.prob, law.lags, ?_⟩, ?_⟩
  · intro t hs
    rw [hp t hs]
    exact data.pos t hs
  · exact hy.classicalG (by simp only [rhs]; fun_prop)
  · let F (w t : ℝ) :=
      p.d * (w * p.hill (y (t - p.T)).1 + (1 - w) * p.hill (y (t - ℓ)).1) - p.c * (y t).2
    have cf (w : ℝ) : Continuous (F w) := by
      have cc (r : ℝ) : Continuous (fun t => p.hill (y (t - r)).1) :=
        (hill_cont h).comp (hc.comp (continuous_id.sub continuous_const)).fst
      exact (continuous_const.mul ((continuous_const.mul (cc p.T)).add
        (continuous_const.mul (cc ℓ)))).sub (continuous_const.mul hc.snd)
    have eq (t : ℝ) : (rhs p (blend p τ ℓ u v) y t).2 =
        (if t < τ then F u t else F v t) := by
      simp only [rhs, average, integral_blend hu hv]
      split <;> rfl
    have ha := hy.eqI.mono fun t ht' hpos => (ht' hpos).congr_deriv (eq t)
    intro t hp'
    exact (recover_switch ht (cf u) (cf v) hy.acI ha hy' t hp').congr_deriv (eq t).symm
  · intro t hs
    exact ⟨congrArg Prod.fst (hp t hs), congrArg Prod.snd (hp t hs)⟩

end SDM.AEModel
end

/-! ## 13. Both fitted records and the classical counterexample of PR 1364 -/

noncomputable section
open Set Filter Real MeasureTheory SDM.Switching
open scoped ContDiff
namespace SDM.AEModel

def MeasurableSolutions (p : Params) : Prop :=
  ∀ g i, History p g i → ∀ μ, Law p μ → Measurable μ → WellPosed p g i μ

/-- At every scale around equilibrium we use exactly the same data and
the same switch for the two notions of solution. -/
def Separation (p : Params) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ B C : ℝ, Equilibrium p B C ∧
    let g := fun s : ℝ => B - s * (ε / (2 * p.T))
    let i := fun _ : ℝ => C
    let μ := blend p (p.T / 4) (p.T / 2) (1/3) (2/3)
    ContDiff ℝ ∞ g ∧ ContDiff ℝ ∞ i ∧ History p g i ∧
    (∀ s ∈ Icc (-p.T) 0, |g s - B| + |i s - C| < ε) ∧
    Measurable μ ∧ Law p μ ∧ ¬ Solvable p g i μ ∧ WellPosed p g i μ ∧
    ∀ ν : ℝ → Measure ℝ, (∀ᵐ t : ℝ, 0 < t → ν t = μ t) →
      ∀ x, Solution p g i ν x → ¬ DifferentiableAt ℝ (fun t => (x t).2) (p.T / 4)

theorem separation {p : Params} (h : Valid p) (hγ : 1 < p.γ) : Separation p := by
  intro ε hε
  obtain ⟨⟨B, C⟩, eq, _⟩ := exists_eq h
  change Equilibrium p B C at eq
  obtain ⟨hg, hi, data, _, _, small, bad⟩ := nearby h eq hε
  have a : 0 < p.T / 4 := by linarith [h.hT]
  have b : p.T / 4 ≤ p.T / 2 := by linarith [h.hT]
  have c := half_lt_self h.hT
  have hu : (1/3 : ℝ) ∈ Icc 0 1 := by constructor <;> norm_num
  have hv : (2/3 : ℝ) ∈ Icc 0 1 := by constructor <;> norm_num
  have hl := law_blend (τ := p.T / 4) h ⟨a.le.trans b, c.le⟩ hu hv
  have hm := blend_measurable p (p.T / 4) (p.T / 2) (1/3) (2/3)
  have no := bad a b c hu hv (by norm_num)
  exact ⟨B, C, eq, hg, hi, data, small, hm, hl, no, wellPosed h hγ data (of_law hm hl),
    fun _ he _ sol => corner h data a ⟨a.le.trans b, c.le⟩ hu hv no he sol⟩

def Result (p : Params) : Prop :=
  (∀ g i, History p g i → ∀ μ, AELaw p μ → WellPosed p g i μ) ∧
  MeasurableSolutions p ∧ ¬ MeasurableExistence p ∧ Separation p ∧ HistoryEstimate p

theorem result {p : Params} (h : Valid p) (hγ : 1 < p.γ) : Result p :=
  ⟨fun _ _ data _ law => wellPosed h hγ data law,
    fun _ _ data _ law hm => wellPosed h hγ data (of_law hm law),
    no_general_existence h, separation h hγ, history_estimate h hγ⟩

/-- The a.e. existence and uniqueness theorem and the separation from
classical existence, at both enlarged horizons in LTS note 11328. -/
theorem measurable_switching : Result fit7 ∧ Result fit27 :=
  ⟨result valid7 (by norm_num [fit7]), result valid27 (by norm_num [fit27])⟩

end SDM.AEModel
end
```

</details>
