# Uniform exponential stability under measurable switching of glucose–insulin delays

## Question and result

[PR 1364](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1364) gives a smooth history and a single switch at which insulin has no classical continuation. [PR 1372](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1372) recovers a unique global trajectory by requiring the differential equations almost everywhere in time. Does this trajectory return to equilibrium, and can the same estimate cover every switching law?

**Yes. For each fit, one exponential bound works for all strictly positive continuous histories and all admissible measurable delay laws.** The bound includes the entire moving history segment. Its prefactor is independent of the size of the initial state, even when initial glucose is arbitrarily close to zero.

| Fitted record | Maximum lag $T$ in minutes | Proved decay exponent $\rho$ per minute |
| --- | ---: | ---: |
| Subject 7 | 32.65 | $1/800000$ |
| Subject 27 | 55.4 | $1/12000000$ |

## What the bound means

In the model of [PR 1363](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1363), the distribution $\mu_t$ of the secretion lag can change with time. The equations are

$$
G'=b-eG-aGI,\qquad I'=d\int_{[0,T]} f(G(t-s))\,d\mu_t(s)-cI,\qquad
f(z)=\frac{z^\gamma}{\alpha^\gamma+z^\gamma}\quad(z>0).
$$

We use exactly the solution class of PR 1372. The law has a measurable representative on positive times and is a probability measure supported on $[0,T]$ almost everywhere. It may put mass at zero. The path is continuous on $[-T,\infty)$ and absolutely continuous on each $[0,R]$. Both equations hold for almost every positive time.

Let $(B,C)$ be the unique positive equilibrium and write $E(s)=|G(s)-B|+|I(s)-C|$. If $E(s)\le\delta$ on $[-T,0]$, then for a common $D\ge1$,

$$
\sup_{t-T\le s\le t} E(s)\le D\,\delta\,e^{-\rho t}\qquad(t\ge0).
$$

This gives Lyapunov stability and convergence of both components. The estimate holds at every time, including the switch in PR 1364 where the insulin derivative fails to exist.

## Proof

**From averages to observations.** At almost every positive time the average secretion equals the response at some point in the previous $T$ minutes. Continuity on a compact interval gives this fact even for atomic laws. No measurable selection of those points is needed. A global bound on the slope of the secant from the equilibrium response gives a linear bound on the error over each fixed initial interval.

**Energy decay.** First bound the two current values at time zero by a common number. An integrating factor gives a positive glucose lower bound after one minute. A second comparison forces glucose below the threshold used in PR 1363 after a common time. In this region the energy in logarithmic glucose, its velocity and the recent velocity history controls the state error. Its absolute continuity is essential. The pointwise derivative computation now holds almost everywhere, and integration shows that the energy multiplied by $e^{2\rho t}$ cannot increase. The initial interval estimate bounds the energy at entry by a constant times $\delta^2$. This proves exponential decay for bounded initial states.

**Removing the initial cap.** When glucose is high after the observation interval has filled, earlier secretion forces enough insulin to suppress glucose growth. When glucose is lower, its production rate already bounds its growth. Combining these inequalities with the insulin equation yields $E(t)\le K(1+\delta e^{-\rho t})$ with a common $K$. Until the decaying term reaches one, it absorbs the constant term. At that time the current state is uniformly bounded and the previous segment has a controlled error. Restart the bounded-state estimate there, or at zero if $\delta\le1$. Time translation preserves local absolute continuity and the almost-everywhere equations. This yields the claimed linear factor for every history.

## Limitations and provenance

These exponents are sufficient bounds. They do not estimate physiological recovery times. The proof neither locates a sharp stability boundary nor addresses all delays below the first Hopf point. The [registered LTS problem](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) concerns fixed delays. The present contribution addresses its distributed extension.

The fits follow [Li et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/). The enlarged windows come from joshbuva’s LTS handoff 11328. The proof adapts the barrier and energy estimates in PR 1363, including the observation-window argument of soda-hyun (desk 13038). It imports the exact history and solution definitions of PRs 1364 and 1372.

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and its pinned Mathlib (`0df444a3`). Run `lake exe cache get`. Save this note as `stable.md` at the repository root and run the commands below.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o distributed.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/5dff80d4982521e26b60204270bef49804621abb/notes/glucose-insulin-sdm-global-stability/remuonageru-2.md' -o switching.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/4b8b85f315fe4dfd7d920f64472fd4cefb7660e1/notes/glucose-insulin-sdm-global-stability/remuonageru-3.md' -o measurable.md
for f in distributed:DistributedSDM switching:SwitchingSDM measurable:MeasurableSDM stable:StableSDM
do
  awk '/^```lean$/ {p=1; next} /^```$/ && p {exit} p' "${f%:*}.md" > "${f#*:}.lean"
done
sha256sum -c <<'HASHES'
64d64a5829dcf0b712fb7836289ce7f50c2169ea5e14d33f30dfeeb15811412c  DistributedSDM.lean
8a5208ebaba56b9da043e1e6cb2673422388a24ab17c7662b90fdee9cfb5ddf9  SwitchingSDM.lean
357c89f6cea68866f8697341ea0b5c8405470fa916ef8105993d4428cb9824b2  MeasurableSDM.lean
a013c1758e631dbadfc1b5ec4916fd0352ec1708656e715b930cf5c4310a727b  StableSDM.lean
HASHES
printf 'import StableSDM\n#print axioms SDM.AEStability.measurable_stability\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM
  do
    lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$m.olean" "$m.lean"
  done
  lean -DwarningAsError=true Audit.lean
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM
  do
    leanchecker -v "$m"
  done
'
```

All four modules passed local replay. The main theorem uses only `propext`, `Classical.choice` and `Quot.sound`. Inspect `StableModel`, `SegmentBound`, `Lyapunov` and `Attraction` in `SDM.AEStability` for the exact quantifiers. This standalone note requires human review.

<details>
<summary>Lean proof of uniform exponential stability</summary>

```lean
import MeasurableSDM

/-!
# Uniform exponential stability for the glucose–insulin SDM under measurable switching

Main theorem: `SDM.AEStability.measurable_stability`.
See `StableModel`, `SegmentBound`, `Lyapunov` and `Attraction` near the end.
The prefactor and exponent work simultaneously for all histories and
all time-dependent delay laws in each fitted model. At any positive
time, equality in the glucose equation is pointwise. The insulin
equation is required only almost everywhere.

This imports the unmodified Lean appendix of LTS Biology PR 1372,
commit 4b8b85f315fe4dfd7d920f64472fd4cefb7660e1. It in turn imports
PR 1364 and PR 1363. The observation model and enlarged horizons come
from joshbuva (LTS #11328). Parts of the barrier, energy, and early-time
arguments adapt PR 1363 and its credited predecessors, including
soda-hyun (#13038), brightburrow (#120), and dreadloop (#40).
The main additions are integrated dissipation, bounds on bounded
initial states, an affine estimate for arbitrary states, and a time
translation that gives a common linear bound for the entire segment.

Prepared for Left to Solve by remuonageru with Codex and its subagents.
-/

/-! ## 1. Absolutely continuous insulin and observation times

The glucose equation holds at every positive time, as proved in PR 1372.
For insulin we need only one observation at almost every positive time.
We make no regularity assumption on the choice of the observation. -/

noncomputable section
open Set Real Filter MeasureTheory
namespace SDM.AEStability

structure ACWindow (p : Params) (G I : ℝ → ℝ) : Prop extends Trajectory p G I where
  acI : ∀ R : ℝ, 0 ≤ R → AbsolutelyContinuousOnInterval I 0 R
  insulin : ∀ᵐ t : ℝ, 0 < t → ∃ r ∈ Icc (t - p.T) t,
    HasDerivAt I (p.d * p.hill (G r) - p.c * I t) t

variable {p : Params} {G I : ℝ → ℝ} {B C : ℝ}

theorem speed_cont (h : Valid p) (sol : ACWindow p G I) :
    ContinuousOn (speed p G I) (Ici 0) := by
  have hi : Ici 0 ⊆ Ici (-p.T) := Ici_subset_Ici.mpr (neg_nonpos.mpr h.hT.le)
  exact ((continuousOn_const.div (sol.cG.mono hi)
    (fun u hu => (sol.posG u (hi hu)).ne')).sub continuousOn_const).sub
    (continuousOn_const.mul (sol.cI.mono hi))

private theorem pos_exp_neg (b : ℝ) (hB : 0 < B) {t : ℝ} (hG : 0 < G t) :
    (b / B) * Real.exp (-pos B G t) = b / G t := by
  rw [pos, Real.exp_neg, Real.exp_log (div_pos hG hB)]
  field_simp

private theorem glucose_speed (h : Valid p) (sol : ACWindow p G I)
    {t : ℝ} (ht : 0 < t) : HasDerivAt G (G t * speed p G I t) t := by
  have hG := (sol.posG t ((neg_nonpos.mpr h.hT.le).trans ht.le)).ne'
  refine (sol.glucose t ht).congr_deriv ?_
  unfold speed
  field_simp

theorem pos_deriv (h : Valid p) (eq : Equilibrium p B C) (sol : ACWindow p G I)
    {t : ℝ} (ht : 0 < t) : HasDerivAt (pos B G) (speed p G I t) t := by
  have hG := sol.posG t ((neg_nonpos.mpr h.hT.le).trans ht.le)
  have hB := eq.hB
  refine (((glucose_speed h sol ht).div_const B).log (div_pos hG hB).ne').congr_deriv ?_
  field_simp

theorem speed_deriv (h : Valid p) (eq : Equilibrium p B C) (sol : ACWindow p G I)
    : ∀ᵐ t : ℝ, 0 < t → ∃ r ∈ Icc (t - p.T) t, HasDerivAt (speed p G I)
      (-(damping p B (pos B G t)) * speed p G I t - spring p B (pos B G t) +
        (feedback p B (pos B G t) - feedback p B (pos B G r))) t := by
  filter_upwards [sol.insulin] with t hi ht
  obtain ⟨r, hr, hir⟩ := hi ht
  have hG := sol.posG t ((neg_nonpos.mpr h.hT.le).trans ht.le)
  have hdelay := sol.posG r (by linarith only [hr.1, ht])
  have hB := eq.hB
  have hraw := (((hasDerivAt_const t p.b).div (glucose_speed h sol ht) hG.ne').sub_const p.e).sub
    (hir.const_mul p.a)
  refine ⟨r, hr, hraw.congr_deriv ?_⟩
  dsimp only [damping, spring, feedback]
  rw [pos_exp hB hG, pos_exp hB hdelay, pos_exp_neg p.b hB hG]
  have hterm : (0 * G t - p.b * (G t * speed p G I t)) / G t ^ 2 =
      -(p.b / G t) * speed p G I t := by field_simp; ring
  rw [hterm]
  have hbalance : p.d * p.hill B = p.c * C := sub_eq_zero.mp eq.insulin
  have hratio : p.b / B = p.e + p.a * C := by
    apply (div_eq_iff hB.ne').mpr
    nlinarith only [eq.glucose]
  have hcancel : p.c * (p.b / B) * (1 - Real.exp (-pos B G t)) =
      p.c * (p.b / B) - p.c * (p.b / G t) := by
    linear_combination -p.c * pos_exp_neg p.b hB hG
  rw [hcancel]
  unfold speed
  linear_combination -p.a * hbalance + p.c * hratio

end SDM.AEStability
end

/-! ## 2. From an a.e. solution to the observation window

At each good time the average is attained, by PR 1363. PR 1372 gives
pointwise positivity and the glucose derivative. Equality of the paths
on the model's domain suffices to transfer the latter. -/

noncomputable section
open Real Set Filter MeasureTheory SDM.Switching SDM.AEModel
open scoped Topology
namespace SDM.AEStability

theorem observation {p : Params} {g i : ℝ → ℝ} {μ : ℝ → Measure ℝ}
    {x : ℝ → ℝ × ℝ} (h : Valid p) (hγ : 1 < p.γ) (hist : History p g i)
    (law : AELaw p μ) (sol : Solution p g i μ x) :
    ACWindow p (fun t => (x t).1) (fun t => (x t).2) := by
  obtain ⟨y, _, uniq, hpos, _, hg⟩ := wellPosed h hγ hist law
  have ex := uniq x sol
  have hp (t : ℝ) (ht : -p.T ≤ t) : 0 < (x t).1 ∧ 0 < (x t).2 := by
    rw [ex (show t ∈ Ici (-p.T) from ht)]
    exact hpos t ht
  refine ⟨⟨sol.cont.fst, sol.cont.snd, fun t ht => (hp t ht).1,
    fun t ht => (hp t ht).2, ?_⟩, sol.acI, ?_⟩
  · intro t ht
    have hu : t ∈ Ici (-p.T) := (neg_nonpos.mpr h.hT.le).trans ht.le
    simp only [ex hu]
    apply (hg t ht).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with s hs
    exact congrArg Prod.fst (ex (show s ∈ Ici (-p.T) from
      (neg_nonpos.mpr h.hT.le).trans (le_of_lt hs)))
  · filter_upwards [law.good, sol.insulin] with t ht hd htp
    obtain ⟨hprob, hlags⟩ := ht htp
    have hf : ContinuousOn (fun s => p.hill (x (t - s)).1) (Icc 0 p.T) := by
      refine (AEModel.hill_cont h).comp_continuousOn
        (sol.cont.fst.comp (continuous_const.sub continuous_id).continuousOn ?_)
      intro s hs
      change -p.T ≤ t - s
      linarith [hs.2]
    obtain ⟨s, hs, he⟩ := mean_attained hf hlags
    refine ⟨t - s, ⟨sub_le_sub_left hs.2 _, sub_le_self _ hs.1⟩, ?_⟩
    simp only [he]
    exact hd htp

end SDM.AEStability
end

/-! ## 3. Entrance into the dissipative region

An entry time uniform over solutions with bounded initial glucose.
The growth and last-contact arguments adapt PR #1363, based on the barrier
of @soda-hyun (desk #13038), @joshbuva's horizons (#11328) and PRs #120
and #40. For insulin we integrate the derivative of an absolutely continuous
product, as in the scalar comparison of PR #1372.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.AEStability

private lemma increment {f : ℝ → ℝ} {a b L : ℝ} (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b))
    (hd : ∀ x ∈ Ioo a b, ∃ y, HasDerivAt f y x ∧ y ≤ L) :
    f b - f a ≤ L * (b - a) := by
  rcases hab.eq_or_lt with rfl | hlt
  · simp
  obtain ⟨x, hx, hs⟩ := exists_deriv_eq_slope f hlt hc fun x hx =>
    (hd x hx).choose_spec.1.differentiableAt.differentiableWithinAt
  obtain ⟨y, hy, hbound⟩ := hd x hx
  rw [hy.deriv] at hs
  exact (div_le_iff₀ (sub_pos.mpr hlt)).mp (hs ▸ hbound)

private lemma growth {p : Params} {G I : ℝ → ℝ} (h : Valid p) (sol : ACWindow p G I)
    {r t : ℝ} (hr : 0 ≤ r) (hrt : r ≤ t) : G t - G r ≤ p.b * (t - r) := by
  have hdom : -p.T ≤ r := (neg_nonpos.mpr h.hT.le).trans hr
  apply increment hrt (sol.cG.mono fun _ hx => hdom.trans hx.1)
  intro x hx
  have hx' := hdom.trans hx.1.le
  have hG := sol.posG x hx'
  refine ⟨_, sol.glucose x (hr.trans_lt hx.1), ?_⟩
  exact (sub_le_self _ (mul_pos (mul_pos h.ha hG) (sol.posI x hx')).le).trans
    (sub_le_self _ (mul_pos h.he hG).le)

private lemma hill_ge_half {p : Params} (h : Valid p) {x : ℝ} (hx : p.α ≤ x) :
    1 / 2 ≤ p.hill x := by
  have hpow := Real.rpow_le_rpow h.hα.le (hx.trans (le_max_left x 0)) h.hγ.le
  have hp := Real.rpow_pos_of_pos h.hα p.γ
  unfold Params.hill
  rw [div_le_div_iff₀ (by norm_num) (by linarith)]
  linarith

/-- High glucose now implies a lower bound on insulin. The secretion
estimate is needed only almost everywhere over the last W units of time. -/
lemma insulin_floor {p : Params} {G I : ℝ → ℝ} (h : Valid p)
    (hb : Barrier p) (sol : ACWindow p G I) {t : ℝ}
    (ht : p.T + p.W ≤ t) (hGt : p.M ≤ G t) :
    p.d / (2 * p.c) * (1 - Real.exp (-p.c * p.W)) ≤ I t := by
  let u := t - p.W
  have hu : 0 < u := by dsimp [u]; linarith [h.hT]
  have hdom : -p.T ≤ u := (neg_nonpos.mpr h.hT.le).trans hu.le
  have hut : u ≤ t := sub_le_self t h.hW.le
  let m := p.d / (2 * p.c)
  have hm : m * p.c = p.d / 2 := by
    dsimp [m]
    field_simp [h.hc.ne']
  let F (s : ℝ) := (I s - m) * Real.exp (p.c * (s - t))
  have ha : AbsolutelyContinuousOnInterval I u t := by
    apply (sol.acI t (hu.le.trans hut)).mono
    rw [uIcc_of_le hut, uIcc_of_le (hu.le.trans hut)]
    exact Icc_subset_Icc hu.le le_rfl
  have hmconst : AbsolutelyContinuousOnInterval (fun _ => m) u t :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have he : AbsolutelyContinuousOnInterval (fun s => Real.exp (p.c * (s - t))) u t :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have hF : 0 ≤ F t - F u := by
    have hfac : AbsolutelyContinuousOnInterval F u t := (ha.fun_sub hmconst).fun_mul he
    rw [← hfac.integral_deriv_eq_sub, intervalIntegral.integral_of_le hut,
      integral_Ioc_eq_integral_Ioo]
    apply integral_nonneg_of_ae
    apply (ae_restrict_iff' measurableSet_Ioo).mpr
    filter_upwards [sol.insulin] with s hi hs
    obtain ⟨r, hr, hd⟩ := hi (hu.trans hs.1)
    have hsu : t - p.W < s := hs.1
    have hr0 : 0 ≤ r := by linarith [hr.1]
    have hdist : t - r ≤ p.T + p.W := by linarith [hr.1]
    have hrα : p.α ≤ G r := by
      have hinc := growth h sol hr0 (hr.2.trans hs.2.le)
      linarith [hb.margin, mul_le_mul_of_nonneg_left hdist h.hb.le]
    have hpos : 0 ≤ p.d * p.hill (G r) - p.c * I s + (I s - m) * p.c := by
      linarith only [hm, mul_le_mul_of_nonneg_left (hill_ge_half h hrα) h.hd.le]
    have hlin : HasDerivAt (fun r => p.c * (r - t)) p.c s := by
      simpa using (((hasDerivAt_id' s).sub_const t).const_mul p.c)
    unfold F
    rw [((hd.sub_const m).fun_mul hlin.exp).deriv]
    change 0 ≤ _
    linarith only [mul_nonneg hpos (Real.exp_pos (p.c * (s - t))).le]
  dsimp [F, u] at hF
  rw [sub_self, mul_zero, Real.exp_zero, mul_one, show t - p.W - t = -p.W by ring,
    mul_neg] at hF
  rw [neg_mul]
  change m * (1 - Real.exp (-(p.c * p.W))) ≤ I t
  linarith [mul_pos (sol.posI (t - p.W) hdom) (Real.exp_pos (-(p.c * p.W)))]

/-- After time s, every excursion above M loses glucose at speed at least δ.
The initial excess determines the latest possible end of such an excursion. -/
private lemma absorption {G : ℝ → ℝ} {s t M δ : ℝ} (hδ : 0 < δ)
    (hst : s ≤ t) (hdrop : G s - M ≤ (t - s) * δ)
    (hc : ContinuousOn G (Ici s))
    (hd : ∀ x, s < x → M ≤ G x → ∃ y, HasDerivAt G y x ∧ y ≤ -δ) :
    G t ≤ M := by
  have dec (u : ℝ) (hu : s ≤ u) (hut : u ≤ t)
      (habove : ∀ x ∈ Ioo u t, M ≤ G x) : G t - G u ≤ -δ * (t - u) := by
    apply increment hut (hc.mono fun _ hx => hu.trans hx.1)
    exact fun x hx => hd x (hu.trans_lt hx.1) (habove x hx)
  let A := Icc s t ∩ G ⁻¹' Iic M
  by_cases hA : A.Nonempty
  · have hcompact : IsCompact A := by
      have hc' : ContinuousOn G (Icc s t) := hc.mono fun _ hx => hx.1
      exact isCompact_Icc.of_isClosed_subset
        (hc'.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic) inter_subset_left
    obtain ⟨u, hu, hmax⟩ := hcompact.exists_isMaxOn hA continuousOn_id
    have habove : ∀ x ∈ Ioo u t, M ≤ G x := by
      intro x hx
      by_contra! hx'
      have hxu : x ≤ u := hmax (show x ∈ A from ⟨⟨hu.1.1.trans hx.1.le, hx.2.le⟩, hx'.le⟩)
      exact hx.1.not_ge hxu
    have hGu : G u ≤ M := hu.2
    have hdec := dec u hu.1.1 hu.1.2 habove
    linarith [mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hδ.le) (sub_nonneg.mpr hu.1.2)]
  · have hdec := dec s le_rfl hst (by
      intro x hx
      by_contra! hx'
      exact hA ⟨x, ⟨hx.1.le, hx.2.le⟩, hx'.le⟩)
    linarith only [hdec, hdrop]

/-- Once T + W has elapsed, divide the maximum remaining glucose excess
by the guaranteed rate of decrease above the barrier. -/
def entryTime (p : Params) (U : ℝ) : ℝ :=
  let s := p.T + p.W
  let δ := p.M * (p.e + p.a * p.d * (1 - exp (-p.c * p.W)) / (2 * p.c)) - p.b
  s + max (U + p.b * s - p.M) 0 / δ

theorem entryTime_spec {p : Params} (h : Valid p) (hb : Barrier p) (U : ℝ) :
    p.T < entryTime p U ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → G 0 ≤ U →
      ∀ t : ℝ, entryTime p U ≤ t → G t ≤ p.M := by
  let s := p.T + p.W
  let δ := p.M * (p.e + p.a * p.d * (1 - exp (-p.c * p.W)) / (2 * p.c)) - p.b
  have hδ : 0 < δ := sub_pos.mpr hb.force
  have hstart : s ≤ entryTime p U :=
    le_add_of_nonneg_right (div_nonneg (le_max_right _ _) hδ.le)
  have hs : 0 < s := add_pos h.hT h.hW
  refine ⟨(lt_add_of_pos_right p.T h.hW).trans_le hstart, ?_⟩
  intro G I sol hU z hz
  have hdom : -p.T ≤ s := (neg_nonpos.mpr h.hT.le).trans hs.le
  have hdrop : G s - p.M ≤ (z - s) * δ := by
    have hinc := growth h sol (le_refl 0) hs.le
    apply le_trans (b := max (U + p.b * s - p.M) 0)
    · exact le_trans (by linarith only [hinc, hU]) (le_max_left _ _)
    exact (div_le_iff₀ hδ).mp (le_sub_iff_add_le'.mpr hz)
  refine absorption hδ (hstart.trans hz) hdrop (sol.cG.mono (Ici_subset_Ici.mpr hdom)) ?_
  intro t ht hGt
  refine ⟨_, sol.glucose t (hs.trans ht), ?_⟩
  have hI := insulin_floor h hb sol ht.le hGt
  have hforce : p.M * (p.e + p.a * p.d * (1 - Real.exp (-p.c * p.W)) / (2 * p.c)) ≤
      G t * (p.e + p.a * I t) := by
    calc
      _ = p.M * (p.e + p.a * (p.d / (2 * p.c) * (1 - Real.exp (-p.c * p.W)))) := by ring
      _ ≤ p.M * (p.e + p.a * I t) := by
        exact mul_le_mul_of_nonneg_left
          (add_le_add_right (mul_le_mul_of_nonneg_left hI h.ha.le) _) h.hM.le
      _ ≤ _ := mul_le_mul_of_nonneg_right hGt
        (add_pos h.he (mul_pos h.ha (sol.posI t (hdom.trans ht.le)))).le
  dsimp only [δ]
  linarith only [hforce]

theorem uniform_entry {p : Params} (h : Valid p) (hb : Barrier p) (U : ℝ) :
    ∃ S : ℝ, p.T < S ∧ ∀ (G I : ℝ → ℝ), ACWindow p G I → G 0 ≤ U →
      ∀ t, S ≤ t → G t ≤ p.M :=
  ⟨entryTime p U, entryTime_spec h hb U⟩

end SDM.AEStability
end

/-! ## 4. Recovery from arbitrarily small positive values

A uniform lower bound for glucose after one unit of time. The insulin cap
uses the scalar comparison from PR #1372. A finite-interval integrating factor
as in PR #1363 then keeps the logarithmic coordinates away from the singularity.
-/

noncomputable section
open Set Real Filter MeasureTheory
namespace SDM.AEStability

theorem insulin_cap {p : Params} {G I : ℝ → ℝ} {U : ℝ} (h : Valid p)
    (sol : ACWindow p G I) (hi : I 0 ≤ U) :
    ∀ t : ℝ, 0 ≤ t → I t ≤ max U (p.d / p.c) := by
  have h0 := sol.posI 0 (neg_nonpos.mpr h.hT.le)
  have hb : I 0 ≤ max U (p.d / p.c) := hi.trans (le_max_left _ _)
  have hd : ∀ᵐ t : ℝ, 0 < t → ∃ r : ℝ, HasDerivAt I r t ∧
      (max U (p.d / p.c) ≤ I t → r ≤ 0) ∧ (0 ≤ I t → -p.c * I t ≤ r) := by
    filter_upwards [sol.insulin] with t ht ht0
    obtain ⟨s, _, hs⟩ := ht ht0
    obtain ⟨hl, hu⟩ := AEModel.hill_range h (G s)
    refine ⟨_, hs, ?_, ?_⟩
    · intro hhigh
      have hdi := (div_le_iff₀ h.hc).mp ((le_max_right _ _).trans hhigh)
      exact sub_nonpos.mpr ((mul_le_of_le_one_right h.hd.le hu).trans
        (hdi.trans_eq (mul_comm _ _)))
    · intro _
      linarith only [mul_nonneg h.hd.le hl]
  exact fun t ht => (AEModel.scalar_bounds sol.acI h0 hb h.hc.le hd t ht).2

/-- The response to constant glucose input over one unit of time at the
maximum removal rate consistent with the insulin cap. -/
def glucoseFloor (p : Params) (U : ℝ) : ℝ :=
  let K := p.e + p.a * max U (p.d / p.c)
  p.b / K * (1 - exp (-K))

theorem glucoseFloor_spec {p : Params} (h : Valid p) (U : ℝ) :
    0 < glucoseFloor p U ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → I 0 ≤ U →
      ∀ t : ℝ, 1 ≤ t → glucoseFloor p U ≤ G t := by
  let N := max U (p.d / p.c)
  let K := p.e + p.a * N
  let m := p.b / K
  have hn : 0 < N := (div_pos h.hd h.hc).trans_le (le_max_right _ _)
  have hk : 0 < K := add_pos h.he (mul_pos h.ha hn)
  have hm : m * K = p.b := div_mul_cancel₀ _ hk.ne'
  refine ⟨mul_pos (div_pos h.hb hk) (sub_pos.mpr (exp_lt_one_iff.mpr
    (neg_lt_zero.mpr hk))), ?_⟩
  intro G I sol hi t ht
  let F (s : ℝ) := (G s - m) * exp (K * (s - t))
  have ht0 : 0 ≤ t - 1 := sub_nonneg.mpr ht
  have hdom : -p.T ≤ t - 1 := (neg_nonpos.mpr h.hT.le).trans ht0
  have hc : ContinuousOn F (Icc (t - 1) t) :=
    ((sol.cG.mono fun _ hs => hdom.trans hs.1).sub continuousOn_const).mul
      (show Continuous (fun s => exp (K * (s - t))) by fun_prop).continuousOn
  have hd (s : ℝ) (hs : s ∈ Ioo (t - 1) t) :
      ∃ r, HasDerivAt F r s ∧ 0 ≤ r := by
    have hs0 := ht0.trans_lt hs.1
    have hlin : HasDerivAt (fun x => K * (x - t)) K s := by
      simpa using (((hasDerivAt_id' s).sub_const t).const_mul K)
    refine ⟨_, ((sol.glucose s hs0).sub_const m).fun_mul hlin.exp, ?_⟩
    have hg := sol.posG s (hdom.trans hs.1.le)
    have hi' : I s ≤ N := insulin_cap h sol hi s hs0.le
    have hp : 0 ≤ p.b - p.e * G s - p.a * G s * I s + (G s - m) * K := by
      have hrem := mul_le_mul_of_nonneg_left hi' (mul_pos h.ha hg).le
      dsimp only [K] at hm ⊢
      linarith only [hm, hrem]
    linarith only [mul_nonneg hp (exp_pos (K * (s - t))).le]
  have hlt : t - 1 < t := sub_lt_self _ one_pos
  obtain ⟨s, hs, hslope⟩ := exists_deriv_eq_slope F hlt hc fun s hs =>
    (hd s hs).choose_spec.1.differentiableAt.differentiableWithinAt
  obtain ⟨r, hr, hr0⟩ := hd s hs
  rw [hr.deriv] at hslope
  have hinc := (le_div_iff₀ (sub_pos.mpr hlt)).mp (hr0.trans_eq hslope)
  dsimp only [F] at hinc
  rw [zero_mul, sub_self, mul_zero, exp_zero, mul_one, show t - 1 - t = -1 by ring,
    mul_neg_one] at hinc
  change m * (1 - exp (-K)) ≤ G t
  linarith only [hinc, mul_pos (sol.posG (t - 1) hdom) (exp_pos (-K))]

theorem uniform_floor {p : Params} (h : Valid p) (U : ℝ) :
    ∃ m : ℝ, 0 < m ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → I 0 ≤ U →
      ∀ t : ℝ, 1 ≤ t → m ≤ G t :=
  ⟨glucoseFloor p U, glucoseFloor_spec h U⟩

end SDM.AEStability
end

/-! ## 5. Uniform finite-time control for arbitrary observation times.

This adapts section 13 of DistributedSDM (PR #1363), following @soda-hyun's
window proof (desk #13038, bec1e44ffc16217e9aab1955871c5cf0e4d18e2e),
@brightburrow (#120), and @dreadloop (#40). A global secant bound gives a
linear dependence on the initial error. The first-contact comparison uses
absolute continuity and a derivative inequality almost everywhere.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.AEStability

lemma ac_glucose {p : Params} {G I : ℝ → ℝ} {L : ℝ} (h : Valid p)
    (sol : ACWindow p G I) (hL : 0 < L) : AbsolutelyContinuousOnInterval G 0 L := by
  let f (s : ℝ) := p.b - p.e * G s - p.a * G s * I s
  have hs : Icc 0 L ⊆ Ici (-p.T) := fun _ ht => (neg_nonpos.mpr h.hT.le).trans ht.1
  have hg := sol.cG.mono hs
  have hf : ContinuousOn f (Icc 0 L) :=
    (continuousOn_const.sub (continuousOn_const.mul hg)).sub
      ((continuousOn_const.mul hg).mul (sol.cI.mono hs))
  obtain ⟨K, hK⟩ := isCompact_Icc.exists_bound_of_continuousOn hf
  have bound (a b : ℝ) (ha : a ∈ Icc 0 L) (hb : b ∈ Icc 0 L) (hlt : a < b) :
      dist (G b) (G a) ≤ K * dist b a := by
    obtain ⟨c, hc, eq⟩ := exists_hasDerivAt_eq_slope G f hlt
      (hg.mono (Icc_subset_Icc ha.1 hb.2)) (fun x hx => sol.glucose x (ha.1.trans_lt hx.1))
    have he := hK c ⟨ha.1.trans hc.1.le, hc.2.le.trans hb.2⟩
    rw [Real.norm_eq_abs, eq, abs_div, div_le_iff₀ (abs_pos.mpr (sub_ne_zero.mpr hlt.ne'))] at he
    simpa only [Real.dist_eq] using he
  apply LipschitzOnWith.absolutelyContinuousOnInterval (K := K.toNNReal)
  rw [uIcc_of_le hL.le]
  apply LipschitzOnWith.of_dist_le'
  intro a ha b hb
  rcases lt_trichotomy a b with hlt | rfl | hgt
  · rw [dist_comm, dist_comm a b]
    exact bound a b ha hb hlt
  · simp
  · exact bound b a hb ha hgt

/-- Before a first contact, every past value is dominated by the current
envelope. Its derivative then dominates the derivative of the deviation. -/
private lemma first_contact {w : ℝ → ℝ} {L K A : ℝ} (hK : 0 < K) (hA : 0 < A)
    (hL : 0 < L) (hac : AbsolutelyContinuousOnInterval w 0 L) (h0 : w 0 < A)
    (hd : ∀ᵐ s : ℝ, s ∈ Ioo 0 L → (∀ r ∈ Icc 0 s, w r ≤ A * Real.exp (K * s)) →
      ∃ z, HasDerivAt w z s ∧ z ≤ K * (A * Real.exp (K * s))) :
    ∀ s ∈ Icc 0 L, w s ≤ A * Real.exp (K * L) := by
  let E (s : ℝ) := A * Real.exp (K * s)
  have hm : Monotone E := fun _ _ h =>
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left h hK.le)) hA.le
  have hE : AbsolutelyContinuousOnInterval E 0 L :=
    ContDiffOn.absolutelyContinuousOnInterval (by unfold E; fun_prop)
  let F (s : ℝ) := w s - E s
  have hF : AbsolutelyContinuousOnInterval F 0 L := hac.fun_sub hE
  have hf : ContinuousOn F (Icc 0 L) := by
    simpa only [uIcc_of_le hL.le] using hF.continuousOn
  have hF0 : F 0 < 0 := by simpa [F, E] using sub_neg.mpr h0
  intro t ht
  suffices h : F t < 0 from (sub_neg.mp h).le.trans (hm ht.2)
  by_contra! hbad
  let S := {s ∈ Icc 0 L | 0 ≤ F s}
  have ne : S.Nonempty := ⟨t, ht, hbad⟩
  have bd : BddBelow S := ⟨0, fun _ h => h.1.1⟩
  have cl : IsClosed S := hf.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici
  let u := sInf S
  have hu : u ∈ S := cl.csInf_mem ne bd
  have hu0 : 0 < u := hu.1.1.lt_of_ne fun he => (not_lt.mpr hu.2) (he ▸ hF0)
  have hFu : AbsolutelyContinuousOnInterval F 0 u := by
    apply hF.mono
    rw [uIcc_of_le hu0.le, uIcc_of_le hL.le]
    exact Icc_subset_Icc le_rfl hu.1.2
  have hn : F u - F 0 ≤ 0 := by
    rw [← hFu.integral_deriv_eq_sub, intervalIntegral.integral_of_le hu0.le,
      integral_Ioc_eq_integral_Ioo]
    apply integral_nonpos_of_ae
    apply (ae_restrict_iff' measurableSet_Ioo).mpr
    filter_upwards [hd] with s hs' hs
    have hsL := hs.2.trans_le hu.1.2
    have prior : ∀ r ∈ Icc 0 s, w r ≤ E s := by
      intro r hr
      have hfr : F r < 0 := by
        by_contra! hn
        exact (not_le.mpr (hr.2.trans_lt hs.2))
          (csInf_le bd (show r ∈ S from ⟨⟨hr.1, hr.2.trans hsL.le⟩, hn⟩))
      exact (sub_neg.mp hfr).le.trans (hm hr.2)
    obtain ⟨z, hz, hle⟩ := hs' ⟨hs.1, hsL⟩ prior
    have he : HasDerivAt E (K * (A * Real.exp (K * s))) s := by
      have lin : HasDerivAt (fun x => K * x) K s :=
        ((hasDerivAt_id s).const_mul K).congr_deriv (by ring)
      exact (lin.exp.const_mul A).congr_deriv (by ring)
    exact (hz.fun_sub he).deriv.trans_le (sub_nonpos.mpr hle)
  linarith only [hn, hF0, hu.2]

private lemma log_bound {B x : ℝ} (hB : 0 < B) (hx : B / 2 ≤ x) :
    |Real.log (x / B)| ≤ (2 / B) * |x - B| := by
  have hx' : 0 < x := by linarith
  apply abs_le.mpr
  constructor
  · rw [neg_le, ← Real.log_inv, inv_div]
    calc
      _ ≤ B / x - 1 := Real.log_le_sub_one_of_pos (div_pos hB hx')
      _ = (B - x) / x := by field_simp
      _ ≤ |x - B| / x := by gcongr; rw [abs_sub_comm]; exact le_abs_self _
      _ ≤ |x - B| / (B / 2) := by gcongr
      _ = _ := by ring
  · calc
      _ ≤ x / B - 1 := Real.log_le_sub_one_of_pos (div_pos hx' hB)
      _ = (x - B) / B := by field_simp
      _ ≤ |x - B| / B := by gcongr; exact le_abs_self _
      _ ≤ |x - B| / (B / 2) := by gcongr; linarith
      _ = _ := by ring

private lemma secretion_bound {p : Params} {B x : ℝ} (h : Valid p)
    (hB : 0 < B) (hx : B / 2 ≤ x) :
    |p.d * (p.hill x - p.hill B)| ≤ p.d * p.γ / (2 * B) * |x - B| := by
  have hx' : 0 < x := by linarith
  have hlog := log_bound hB hx
  have hfb := feedback_lip h hB (Real.log (x / B)) 0
  have h0 : feedback p B 0 = 0 := by simp [feedback]
  have hx0 : feedback p B (Real.log (x / B)) = p.a * (p.d * (p.hill x - p.hill B)) := by
    rw [feedback, Real.exp_log (div_pos hx' hB), mul_div_cancel₀ _ hB.ne', mul_assoc]
  rw [hx0, h0, sub_zero, sub_zero, abs_mul, abs_of_pos h.ha] at hfb
  have ha := h.ha
  have hd := h.hd
  have hγ := h.hγ
  apply le_of_mul_le_mul_left _ ha
  refine hfb.trans ?_
  calc
    _ ≤ p.k * (2 / B * |x - B|) :=
      mul_le_mul_of_nonneg_left hlog (by unfold Params.k; positivity)
    _ = _ := by unfold Params.k; ring

private def gain (p : Params) (B : ℝ) :=
  max (p.d * p.γ / (2 * B)) (2 * p.d / B)

private lemma gain_pos {p : Params} {B : ℝ} (h : Valid p) (hB : 0 < B) :
    0 < gain p B :=
  (div_pos (mul_pos (by norm_num) h.hd) hB).trans_le (le_max_right _ _)

private lemma global_secretion {p : Params} {B : ℝ} (h : Valid p)
    (hB : 0 < B) (x : ℝ) :
    |p.d * (p.hill x - p.hill B)| ≤ gain p B * |x - B| := by
  rcases le_total (B / 2) x with hx | hx
  · exact (secretion_bound h hB hx).trans
      (mul_le_mul_of_nonneg_right (le_max_left _ _) (abs_nonneg _))
  have hr (z : ℝ) : p.hill z ∈ Icc 0 1 := by
    have ht := Real.rpow_nonneg (le_max_right z 0) p.γ
    have ha := Real.rpow_pos_of_pos h.hα p.γ
    have hd := add_pos_of_pos_of_nonneg ha ht
    exact ⟨div_nonneg ht hd.le, (div_le_one hd).mpr (le_add_of_nonneg_left ha.le)⟩
  have hdiff : |p.hill x - p.hill B| ≤ 1 := by
    rw [abs_le]
    constructor <;> linarith only [(hr x).1, (hr x).2, (hr B).1, (hr B).2]
  have hx' : B / 2 ≤ |x - B| := by
    linarith only [hx, neg_le_abs (x - B)]
  rw [abs_mul, abs_of_pos h.hd]
  calc
    _ ≤ p.d := mul_le_of_le_one_right h.hd.le hdiff
    _ = (2 * p.d / B) * (B / 2) := by field_simp
    _ ≤ gain p B * |x - B| := mul_le_mul (le_max_right _ _) hx' (half_pos hB).le (gain_pos h hB).le

/-- The two negative square terms need no upper estimates on G or I. -/
private lemma deviation_estimate {x y z g u v D A E : ℝ}
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hA : 0 ≤ A) (hD : 0 ≤ D)
    (hg : |g| ≤ D * |z|) (hxy : x ^ 2 + y ^ 2 ≤ E) (hz : z ^ 2 ≤ E) :
    2 * x * (-u * x - A * y) + 2 * y * (g - v * y) ≤ (A + 2 * D) * E := by
  have h1 : -2 * x * y ≤ E := by nlinarith only [sq_nonneg (x + y), hxy]
  have h2 : 2 * y * g ≤ D * (2 * E) := by
    have hprod : y * g ≤ |y| * (D * |z|) :=
      (le_abs_self _).trans ((abs_mul y g).le.trans (mul_le_mul_of_nonneg_left hg (abs_nonneg _)))
    have hsq : |y| * |z| ≤ E := by
      nlinarith only [sq_nonneg (|y| - |z|), sq_abs y, sq_abs z, hxy, hz, sq_nonneg x]
    linarith only [hprod, mul_le_mul_of_nonneg_left hsq hD]
  linarith only [mul_le_mul_of_nonneg_left h1 hA, h2, mul_nonneg hu (sq_nonneg x),
    mul_nonneg hv (sq_nonneg y)]

private def dev (G I : ℝ → ℝ) (B C t : ℝ) := (G t - B) ^ 2 + (I t - C) ^ 2

private lemma dev_deriv {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    {G I : ℝ → ℝ} (sol : ACWindow p G I) {s E : ℝ} (hs : 0 < s)
    (hi : ∃ r ∈ Icc (s - p.T) s, HasDerivAt I (p.d * p.hill (G r) - p.c * I s) s)
    (hdev : ∀ r ∈ Icc (s - p.T) s, dev G I B C r ≤ E) :
    ∃ y, HasDerivAt (dev G I B C) y s ∧ y ≤ (p.a * B + 2 * gain p B) * E := by
  obtain ⟨r, hr, hdI⟩ := hi
  have hdG := sol.glucose s hs
  have hG : p.b - p.e * G s - p.a * G s * I s =
      -(p.e + p.a * I s) * (G s - B) - p.a * B * (I s - C) := by
    linarith only [eq.glucose]
  have hI : p.d * p.hill (G r) - p.c * I s =
      p.d * (p.hill (G r) - p.hill B) - p.c * (I s - C) := by
    linarith only [eq.insulin]
  rw [hG] at hdG
  rw [hI] at hdI
  have hsq {f : ℝ → ℝ} {z : ℝ} (c : ℝ) (hf : HasDerivAt f z s) :
      HasDerivAt (fun t => (f t - c) ^ 2) (2 * (f s - c) * z) s :=
    ((hf.sub_const c).pow 2).congr_deriv (by ring)
  refine ⟨_, (hsq B hdG).fun_add (hsq C hdI), ?_⟩
  have hdel : (G r - B) ^ 2 ≤ E :=
    (le_add_of_nonneg_right (sq_nonneg (I r - C))).trans (hdev r hr)
  have hsI := sol.posI s ((neg_nonpos.mpr h.hT.le).trans hs.le)
  exact deviation_estimate (add_pos h.he (mul_pos h.ha hsI)).le h.hc.le (mul_pos h.ha eq.hB).le
    (gain_pos h eq.hB).le (global_secretion h eq.hB (G r))
    (hdev s ⟨sub_le_self _ h.hT.le, le_rfl⟩) hdel

private lemma ac_dev {p : Params} {G I : ℝ → ℝ} {L : ℝ} (h : Valid p)
    (sol : ACWindow p G I) (B C : ℝ) (hL : 0 < L) :
    AbsolutelyContinuousOnInterval (dev G I B C) 0 L := by
  have hc (a : ℝ) : AbsolutelyContinuousOnInterval (fun _ => a) 0 L :=
    ContDiffOn.absolutelyContinuousOnInterval contDiffOn_const
  have hg := (ac_glucose h sol hL).fun_sub (hc B)
  have hi := (sol.acI L hL.le).fun_sub (hc C)
  unfold dev
  simpa only [sq] using (hg.fun_mul hg).fun_add (hi.fun_mul hi)

/-- The amplification factor is independent of the history and delay law. -/
theorem start_scaled {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    {L : ℝ} (hL : 0 < L) :
    ∃ K : ℝ, 0 < K ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 < δ →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| ≤ δ) →
      ∀ t ∈ Icc 0 L, |G t - B| + |I t - C| ≤ K * δ := by
  let k := p.a * B + 2 * gain p B
  have hk : 0 < k := add_pos (mul_pos h.ha eq.hB) (mul_pos (by norm_num) (gain_pos h eq.hB))
  have hsqrt := Real.sqrt_pos.mpr (Real.exp_pos (k * L))
  refine ⟨2 * Real.sqrt (Real.exp (k * L)), mul_pos (by norm_num) hsqrt, ?_⟩
  intro G I sol δ hδ hist
  let A := 2 * δ ^ 2
  have hA : 0 < A := by unfold A; positivity
  have hhist (s : ℝ) (hs : s ∈ Icc (-p.T) 0) : dev G I B C s < A := by
    have hsq := pow_le_pow_left₀ (add_nonneg (abs_nonneg _) (abs_nonneg _)) (hist s hs) 2
    unfold dev A
    nlinarith only [hsq, sq_abs (G s - B), sq_abs (I s - C), sq_pos_of_pos hδ,
      mul_nonneg (abs_nonneg (G s - B)) (abs_nonneg (I s - C))]
  have h0 := hhist 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have hdev : ∀ t ∈ Icc 0 L, dev G I B C t ≤ A * Real.exp (k * L) := by
    apply first_contact hk hA hL (ac_dev h sol B C hL) h0
    filter_upwards [sol.insulin] with s hi hs prior
    apply dev_deriv h eq sol hs.1 (hi hs.1)
    intro r hr
    rcases le_total 0 r with hpos | hneg
    · exact prior r ⟨hpos, hr.2⟩
    · have hh := hhist r ⟨by linarith only [hr.1, hs.1], hneg⟩
      have he := Real.one_le_exp_iff.mpr (mul_pos hk hs.1).le
      exact hh.le.trans (le_mul_of_one_le_right hA.le he)
  intro t ht
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, mul_pow, Real.sq_sqrt (Real.exp_pos _).le]
  have hsmall := hdev t ht
  unfold dev A at hsmall
  nlinarith only [hsmall, sq_abs (G t - B), sq_abs (I t - C),
    sq_nonneg (|G t - B| - |I t - C|)]

end SDM.AEStability
end

/-! ## 6. Comparing the physical and logarithmic coordinates

The forward bound uses only a positive glucose floor. The reverse bound
also uses the ceiling on the absorbing region. No smallness assumption on
the deviations is needed.
-/

noncomputable section
open Set Real Filter MeasureTheory
namespace SDM.AEStability

private theorem coord_log_bounds {x B m M : ℝ} (hm : 0 < m) (hB : 0 < B)
    (hx : m ≤ x) (hb : B ≤ M) :
    |log (x / B)| ≤ 1 / min m B * |x - B| ∧
    (x ≤ M → |x - B| ≤ M * |log (x / B)|) := by
  have hx' := hm.trans_le hx
  have aux (u v : ℝ) (hu : 0 < u) (hv : 0 < v) : v * log (u / v) ≤ u - v := by
    have hh := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hu hv)) hv.le
    rwa [mul_sub, mul_div_cancel₀ _ hv.ne', mul_one] at hh
  have ha := aux x B hx' hB
  have hd := aux B x hB hx'
  rw [← inv_div, Real.log_inv] at hd
  constructor
  · rw [one_div, ← div_eq_inv_mul]
    apply abs_le.mpr
    constructor
    · rw [neg_le]
      refine le_trans ?_ (div_le_div_of_nonneg_left (abs_nonneg _) (lt_min hm hB)
        ((min_le_left m B).trans hx))
      rw [le_div_iff₀ hx']
      linarith only [hd, neg_le_abs (x - B)]
    · refine le_trans ?_ (div_le_div_of_nonneg_left (abs_nonneg _) (lt_min hm hB)
        (min_le_right m B))
      rw [le_div_iff₀ hB]
      linarith only [ha, le_abs_self (x - B)]
  · intro hM
    apply abs_le.mpr
    constructor
    · linarith only [ha, mul_le_mul_of_nonneg_left (neg_le_abs (log (x / B))) hB.le,
        mul_le_mul_of_nonneg_right hb (abs_nonneg (log (x / B)))]
    · linarith only [hd, mul_le_mul_of_nonneg_left (le_abs_self (log (x / B))) hx'.le,
        mul_le_mul_of_nonneg_right hM (abs_nonneg (log (x / B)))]

theorem coord_estimates {p : Params} {B C m : ℝ} (h : Valid p)
    (eq : Equilibrium p B C) (hm : 0 < m) (hb : B ≤ p.M) :
    ∃ K : ℝ, 0 < K ∧ ∀ (G I : ℝ → ℝ) (t : ℝ), m ≤ G t →
      (|pos B G t| + |speed p G I t| + |spring p B (pos B G t)| ≤
        K * (|G t - B| + |I t - C|)) ∧
      (G t ≤ p.M → |G t - B| + |I t - C| ≤ K * (|pos B G t| + |speed p G I t|)) := by
  let L := 1 / min m B
  let D := p.b / (m * B)
  let U := L + (D + p.a) + (p.c * D + p.k * L)
  let V := p.M + (D * p.M + 1) / p.a
  have hB := eq.hB
  have hL : 0 < L := div_pos one_pos (lt_min hm hB)
  have hD : 0 < D := div_pos h.hb (mul_pos hm hB)
  have hU : 0 < U := add_pos (add_pos hL (add_pos hD h.ha))
    (add_pos (mul_pos h.hc hD) (mul_pos h.k_pos hL))
  refine ⟨max U V, hU.trans_le (le_max_left _ _), ?_⟩
  intro G I t hg
  have hG := hm.trans_le hg
  obtain ⟨hlog, hback⟩ := coord_log_bounds hm hB hg hb
  let d := p.b / G t - p.b / B
  have hd : |d| ≤ D * |G t - B| := by
    have he : d = p.b / (G t * B) * (B - G t) := by
      unfold d
      field_simp
    rw [he, abs_mul, abs_of_pos (div_pos h.hb (mul_pos hG hB)), abs_sub_comm B]
    exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_left h.hb.le (mul_pos hm hB)
      (mul_le_mul_of_nonneg_right hg hB.le)) (abs_nonneg _)
  have hs : speed p G I t = d - p.a * (I t - C) := by
    have he : p.b / B = p.e + p.a * C := (div_eq_iff hB.ne').mpr (by linarith only [eq.glucose])
    unfold speed d
    rw [he]
    ring
  constructor
  · let Z := |G t - B| + |I t - C|
    have hz : |G t - B| ≤ Z := le_add_of_nonneg_right (abs_nonneg _)
    have hi : |I t - C| ≤ Z := le_add_of_nonneg_left (abs_nonneg _)
    have hx : |pos B G t| ≤ L * Z := hlog.trans (mul_le_mul_of_nonneg_left hz hL.le)
    have hdz := hd.trans (mul_le_mul_of_nonneg_left hz hD.le)
    have hy : |speed p G I t| ≤ (D + p.a) * Z := by
      rw [hs, add_mul]
      refine (abs_sub _ _).trans (add_le_add hdz ?_)
      rw [abs_mul, abs_of_pos h.ha]
      exact mul_le_mul_of_nonneg_left hi h.ha.le
    have hf : |feedback p B (pos B G t)| ≤ p.k * |pos B G t| := by
      simpa only [show feedback p B 0 = 0 by simp [feedback], sub_zero] using
        feedback_lip h hB (pos B G t) 0
    have hr : |spring p B (pos B G t)| ≤ (p.c * D + p.k * L) * Z := by
      have he : p.c * (p.b / B) * (1 - exp (-pos B G t)) = -(p.c * d) := by
        unfold pos d
        rw [Real.exp_neg, Real.exp_log (div_pos hG hB)]
        field_simp
        ring
      rw [spring, he, add_mul, mul_assoc, mul_assoc p.k]
      refine (abs_add_le _ _).trans (add_le_add ?_ (hf.trans (mul_le_mul_of_nonneg_left hx h.k_pos.le)))
      rw [abs_neg, abs_mul, abs_of_pos h.hc]
      exact mul_le_mul_of_nonneg_left hdz h.hc.le
    apply le_trans (b := U * Z)
    · rw [show U = L + (D + p.a) + (p.c * D + p.k * L) from rfl, add_mul, add_mul]
      exact add_le_add (add_le_add hx hy) hr
    exact mul_le_mul_of_nonneg_right (le_max_left _ _) (add_nonneg (abs_nonneg _) (abs_nonneg _))
  · intro hM
    let W := |pos B G t| + |speed p G I t|
    have hx : |pos B G t| ≤ W := le_add_of_nonneg_right (abs_nonneg _)
    have hy : |speed p G I t| ≤ W := le_add_of_nonneg_left (abs_nonneg _)
    have hg' : |G t - B| ≤ p.M * W := (hback hM).trans (mul_le_mul_of_nonneg_left hx h.hM.le)
    have hi : |I t - C| ≤ (D * p.M + 1) / p.a * W := by
      have he : p.a * |I t - C| ≤ |d| + |speed p G I t| := by
        rw [← abs_of_pos h.ha, ← abs_mul, show p.a * (I t - C) = d - speed p G I t by rw [hs]; ring]
        exact abs_sub _ _
      rw [div_mul_eq_mul_div, le_div_iff₀ h.ha]
      linarith only [he, hy, hd.trans (mul_le_mul_of_nonneg_left hg' hD.le)]
    apply le_trans (b := V * W)
    · unfold V
      rw [add_mul]
      exact add_le_add hg' hi
    exact mul_le_mul_of_nonneg_right (le_max_right _ _) (add_nonneg (abs_nonneg _) (abs_nonneg _))

end SDM.AEStability
end

/-! ## 7. Energy decay almost everywhere

The algebra and normalization follow PR 1363. The derivative of speed
exists at the observation times supplied by the a.e. equation. -/
noncomputable section
open Real Set Filter MeasureTheory
namespace SDM.AEStability
variable {p : Params} {B C R t : ℝ} {G I : ℝ → ℝ}

theorem energy_lower (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : ACWindow p G I) (ht : p.T < t) (hg : G t ≤ p.M) :
    weight p * ((pos B G t) ^ 2 + (speed p G I t) ^ 2) ≤ energy p B R G I t := by
  have hp := sol.posG t (by linarith only [ht, h.hT])
  exact value_lower h eq.hB check hb ((pos_exp eq.hB hp).trans_le hg)
    (memory_bounds h.hT ht (speed_cont h sol)).1

theorem energy_upper (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : ACWindow p G I) (ht : p.T < t) (hg : G t ≤ p.M) :
    energy p B R G I t ≤ speed p G I t ^ 2 +
      2 * (pos B G t * spring p B (pos B G t)) + R * p.T * J p.T (speed p G I) t := by
  have hp := sol.posG t (by linarith only [ht, h.hT])
  exact value_upper h eq.hB check hb ((pos_exp eq.hB hp).trans_le hg)
    (memory_bounds h.hT ht (speed_cont h sol)).2

theorem energy_derivative (h : Valid p) (eq : Equilibrium p B C)
    (sol : ACWindow p G I) (ht : p.T < t) {z : ℝ}
    (hy : HasDerivAt (speed p G I)
      (-(damping p B (pos B G t)) * speed p G I t - spring p B (pos B G t) + z) t) :
    HasDerivAt (energy p B R G I)
      (-(damping p B (pos B G t) - 4 * p.rate) * speed p G I t ^ 2 -
        4 * p.rate * pos B G t * spring p B (pos B G t) +
        (speed p G I t + 4 * p.rate * pos B G t) * z +
        R * (p.T * speed p G I t ^ 2 - J p.T (speed p G I) t)) t := by
  have hx := pos_deriv h eq sol (h.hT.trans ht)
  have d₁ := ((hy.pow 2).div_const 2).add ((hx.const_mul (4 * p.rate)).mul hy)
  have d₂ := d₁.add ((potential_deriv h eq.hB _).comp t hx)
  have d₃ := d₂.add (((correction_deriv p B _).comp t hx).const_mul (4 * p.rate))
  refine (d₃.add ((memory_deriv h.hT ht (speed_cont h sol)).const_mul R)).congr_deriv ?_
  simp only [Nat.cast_ofNat]
  ring

theorem discrepancy (h : Valid p) (eq : Equilibrium p B C)
    (sol : ACWindow p G I) (ht : p.T < t) {r : ℝ} (hr : r ∈ Icc (t - p.T) t) :
    (feedback p B (pos B G t) - feedback p B (pos B G r)) ^ 2 ≤
       p.k ^ 2 * p.T * J p.T (speed p G I) t := by
  have hp : ∀ s ∈ Icc (t - p.T) t, 0 < s := fun _ hs => (sub_pos.mpr ht).trans_le hs.1
  have hdiff := cauchy_window h.hT hr
    ((speed_cont h sol).mono fun s hs => (hp s hs).le)
    (fun s hs => pos_deriv h eq sol (hp s hs))
  have hlip := feedback_lip h eq.hB (pos B G t) (pos B G r)
  have h₂ := pow_le_pow_left₀ (abs_nonneg _) hlip 2
  rw [sq_abs, mul_pow, sq_abs] at h₂
  rw [mul_assoc]
  exact h₂.trans (mul_le_mul_of_nonneg_left hdiff (sq_nonneg _))

theorem dissipates (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : ACWindow p G I) :
    ∀ᵐ t : ℝ, p.T < t → G t ≤ p.M → ∃ d : ℝ, HasDerivAt (energy p B R G I) d t ∧ d + p.rate * energy p B R G I t ≤ 0 := by
  filter_upwards [speed_deriv h eq sol] with t hs ht hg
  obtain ⟨r, hr, hy⟩ := hs (h.hT.trans ht)
  have hx := (pos_exp eq.hB (sol.posG t (by linarith only [ht, h.hT]))).trans_le hg
  have hJ : 0 ≤ J p.T (speed p G I) t :=
    intervalIntegral.integral_nonneg (sub_le_self t h.hT.le) fun _ _ => sq_nonneg _
  exact ⟨_, energy_derivative h eq sol ht hy,
    rate_estimate h check hJ (damping_ge h eq.hB hx) (spring_coercive h eq.hB hb hx)
      (discrepancy h eq sol ht hr) (energy_upper h eq check hb sol ht hg)⟩

end SDM.AEStability
end

/-! ## 8. Absolute continuity of the energy and integrated comparison

The speed need only be absolutely continuous. Its other contribution to
the energy is through a sliding integral with continuous integrand.
-/

noncomputable section
open Set Real Filter MeasureTheory
namespace SDM.AEStability

private theorem ac_of_continuous_derivative {f g : ℝ → ℝ} {a s t : ℝ}
    (hs : a < s) (hst : s ≤ t) (hc : ContinuousOn g (Ioi a))
    (hd : ∀ u ∈ Ioi a, HasDerivAt f (g u) u) : AbsolutelyContinuousOnInterval f s t := by
  have hu : UniqueDiffOn ℝ (Ioi a) := isOpen_Ioi.uniqueDiffOn
  have hf : ContDiffOn ℝ 1 f (Ioi a) :=
    (contDiffOn_one_iff_derivWithin hu).mpr
      ⟨fun u h => (hd u h).differentiableAt.differentiableWithinAt,
        hc.congr fun u h => (hd u h).hasDerivWithinAt.derivWithin (hu u h)⟩
  apply ContDiffOn.absolutelyContinuousOnInterval
  rw [uIcc_of_le hst]
  exact hf.mono fun _ h => hs.trans_le h.1

private theorem ac_memory {y : ℝ → ℝ} {T s t : ℝ} (hT : 0 < T)
    (hy : ContinuousOn y (Ici 0)) (hs : T < s) (hst : s ≤ t) :
    AbsolutelyContinuousOnInterval (memory T y) s t := by
  have cy := hy.mono (show Ioi T ⊆ Ici 0 from fun _ hu => hT.le.trans (le_of_lt hu))
  have cf := Memory.F_cont hy
  have cj : ContinuousOn (J T y) (Ioi T) :=
    (cf.sub (cf.comp (continuous_id.sub continuous_const))).continuousOn.congr
      fun u hu => (Memory.F_diff hT hu hy).symm
  exact ac_of_continuous_derivative hs hst (((cy.pow 2).const_mul T).sub cj)
    fun _ hu => memory_deriv hT hu hy

theorem energy_ac {p : Params} {B C R s t : ℝ} {G I : ℝ → ℝ}
    (h : Valid p) (eq : Equilibrium p B C) (sol : ACWindow p G I)
    (hs : p.T < s) (hst : s ≤ t) :
    AbsolutelyContinuousOnInterval (energy p B R G I) s t := by
  have hs0 := h.hT.trans hs
  have hsT : Ioi (0 : ℝ) ⊆ Ici (-p.T) := fun _ hu =>
    (neg_nonpos.mpr h.hT.le).trans (le_of_lt hu)
  have cg := sol.cG.mono hsT
  have ci := sol.cI.mono hsT
  have cy := (speed_cont h sol).mono Ioi_subset_Ici_self
  have cx : ContinuousOn (pos B G) (Ioi 0) := fun u hu =>
    (pos_deriv h eq sol hu).continuousAt.continuousWithinAt
  have ax := ac_of_continuous_derivative hs0 hst cy (fun _ hu => pos_deriv h eq sol hu)
  have ay : AbsolutelyContinuousOnInterval (speed p G I) s t := by
    have av : AbsolutelyContinuousOnInterval (fun u => p.b / G u - p.e) s t := by
      let g' (u : ℝ) := p.b - p.e * G u - p.a * G u * I u
      have cg' : ContinuousOn g' (Ioi 0) :=
        (continuousOn_const.sub (cg.const_mul p.e)).sub ((cg.const_mul p.a).mul ci)
      have hg (u : ℝ) (hu : u ∈ Ioi 0) := (sol.posG u (hsT hu)).ne'
      have cv : ContinuousOn (fun u => (0 * G u - p.b * g' u) / G u ^ 2) (Ioi 0) :=
        ((cg.const_mul 0).sub (cg'.const_mul p.b)).div (cg.pow 2)
          (fun u hu => pow_ne_zero _ (hg u hu))
      exact ac_of_continuous_derivative hs0 hst cv (fun u hu =>
        ((hasDerivAt_const u p.b).div (sol.glucose u hu) (hg u hu)).sub_const p.e)
    have ai : AbsolutelyContinuousOnInterval I s t := by
      apply (sol.acI t (hs0.le.trans hst)).mono
      rw [uIcc_of_le hst, uIcc_of_le (hs0.le.trans hst)]
      exact Icc_subset_Icc hs0.le le_rfl
    exact av.sub (ai.const_mul p.a)
  have ap : AbsolutelyContinuousOnInterval (fun u => potential p B (pos B G u)) s t :=
    ac_of_continuous_derivative hs0 hst
      (((spring_cont h eq.hB).comp_continuousOn cx).mul cy)
      (fun u hu => (potential_deriv h eq.hB _).comp u (pos_deriv h eq sol hu))
  have cd : Continuous (damping p B) := by unfold damping; fun_prop
  have aq : AbsolutelyContinuousOnInterval (fun u => correction p B (pos B G u)) s t :=
    ac_of_continuous_derivative hs0 hst
      ((cx.mul (cd.comp_continuousOn cx)).mul cy)
      (fun u hu => (correction_deriv p B _).comp u (pos_deriv h eq sol hu))
  have am := ac_memory h.hT (speed_cont h sol) hs hst
  change AbsolutelyContinuousOnInterval (fun u => value p B R (pos B G u) (speed p G I u)
    (memory p.T (speed p G I) u)) s t
  simp only [value, sq, div_eq_inv_mul]
  exact (((((ay.mul ay).const_mul ((2 : ℝ)⁻¹)).add
    ((ax.const_mul (4 * p.rate)).mul ay)).add ap).add (aq.const_mul (4 * p.rate))).add
      (am.const_mul R)

theorem ac_comparison {f : ℝ → ℝ} {r s t : ℝ} (hst : s ≤ t)
    (hf : AbsolutelyContinuousOnInterval f s t)
    (hd : ∀ᵐ u : ℝ, u ∈ Ioo s t → ∃ d : ℝ, HasDerivAt f d u ∧ d + r * f u ≤ 0) :
    f t * exp (r * t) ≤ f s * exp (r * s) := by
  let H (u : ℝ) := f u * exp (r * u)
  have he : ContDiff ℝ 1 (fun u => exp (r * u)) := by fun_prop
  have ha : AbsolutelyContinuousOnInterval H s t :=
    hf.mul he.contDiffOn.absolutelyContinuousOnInterval
  change H t ≤ H s
  apply sub_nonpos.mp
  rw [← ha.integral_deriv_eq_sub, intervalIntegral.integral_of_le hst,
    ← Measure.restrict_congr_set Ioo_ae_eq_Ioc]
  apply integral_nonpos_of_ae
  rw [EventuallyLE, ae_restrict_iff' measurableSet_Ioo]
  filter_upwards [hd] with u hu hut
  obtain ⟨d, hd', hle⟩ := hu hut
  have hdH : HasDerivAt H ((d + r * f u) * exp (r * u)) u := by
    refine (hd'.fun_mul ((hasDerivAt_id' u).const_mul r).exp).congr_deriv ?_
    ring
  rw [hdH.deriv]
  exact mul_nonpos_of_nonpos_of_nonneg hle (Real.exp_pos _).le

end SDM.AEStability
end

/-! ## 9. Integrated energy control
The comparison uses a full interval, with no requirement of finitely
many switches or piecewise differentiability. -/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.AEStability
variable {p : Params} {G I : ℝ → ℝ} {B C R s t : ℝ}

theorem energy_comparison (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : ACWindow p G I) (hs : p.T < s) (hst : s ≤ t)
    (hg : ∀ u ∈ Icc s t, G u ≤ p.M) :
    energy p B R G I t * exp (p.rate * t) ≤ energy p B R G I s * exp (p.rate * s) := by
  apply ac_comparison hst (energy_ac h eq sol hs hst)
  filter_upwards [dissipates h eq check hb sol] with u hd hu
  exact hd (hs.trans hu.1) (hg u ⟨hu.1.le, hu.2.le⟩)

theorem energy_start_bound (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : ACWindow p G I) (hs : p.T < s) (hg : G s ≤ p.M)
    {H : ℝ} (bound : ∀ u ∈ Icc (s - p.T) s,
      |pos B G u| + |speed p G I u| + |spring p B (pos B G u)| ≤ H) :
    energy p B R G I s ≤ (3 + R * p.T ^ 2) * H ^ 2 := by
  have hT := h.hT
  have hle := sub_le_self s hT.le
  have h₁ (u : ℝ) (hu : u ∈ Icc (s - p.T) s) :
      speed p G I u ^ 2 ≤ H ^ 2 := by
    have hy : |speed p G I u| ≤ H := by
      linarith only [bound u hu, abs_nonneg (pos B G u), abs_nonneg (spring p B (pos B G u))]
    simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) hy 2
  have hJ : J p.T (speed p G I) s ≤ p.T * H ^ 2 := by
    have hc := (speed_cont h sol).mono (show Icc (s - p.T) s ⊆ Ici 0 from
      fun u hu => (sub_nonneg.mpr hs.le).trans hu.1)
    have hi : IntervalIntegrable (fun u => speed p G I u ^ 2) volume (s - p.T) s := by
      apply ContinuousOn.intervalIntegrable
      rw [uIcc_of_le hle]
      exact hc.pow 2
    have hj := intervalIntegral.integral_mono_on hle hi
      (g := fun _ => H ^ 2) intervalIntegrable_const h₁
    rwa [intervalIntegral.integral_const, smul_eq_mul, sub_sub_cancel] at hj
  have hr := right_mem_Icc.mpr hle
  have hxy := bound s hr
  have h₂ : pos B G s * spring p B (pos B G s) ≤ H ^ 2 := by
    refine (le_abs_self _).trans ?_
    rw [abs_mul, sq]
    have h₃ := abs_nonneg (speed p G I s)
    have h₄ := abs_nonneg (pos B G s)
    have h₅ := abs_nonneg (spring p B (pos B G s))
    exact mul_le_mul (by linarith) (by linarith) h₅ (by linarith)
  refine (energy_upper h eq check hb sol hs hg).trans ?_
  linarith only [h₁ s hr, h₂, mul_le_mul_of_nonneg_left hJ (mul_pos check.posR hT).le]

/-- One scalar implication for the conversion from energy to state.
The initial energy bound is quadratic in D, so the state bound is
linear in D. -/
private theorem square_to_linear {x y A D w r s t : ℝ} (hA : 0 < A) (hD : 0 ≤ D)
    (hw : 0 < w)
    (he : w * (x ^ 2 + y ^ 2) * exp (r * t) ≤ A * D ^ 2 * exp (r * s)) :
    |x| + |y| ≤ sqrt (2 * A / w) * D * exp (r / 2 * s) * exp (-(r / 2) * t) := by
  apply le_of_sq_le_sq _ (by positivity)
  have hww : (exp (r / 2 * s) * exp (-(r / 2) * t)) ^ 2 =
      exp (r * s) / exp (r * t) := by
    rw [← exp_add, sq, ← exp_add, ← exp_sub]
    ring_nf
  rw [mul_assoc _ (exp _) (exp _), mul_pow, hww, mul_pow, Real.sq_sqrt (by positivity)]
  have ha : (|x| + |y|) ^ 2 ≤ 2 * (x ^ 2 + y ^ 2) := by
    linarith only [sq_nonneg (|x| - |y|), sq_abs x, sq_abs y]
  refine ha.trans ?_
  field_simp
  linarith only [he]

theorem energy_to_state (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : ACWindow p G I) (hs : p.T < s) (hst : s ≤ t)
    (hg : ∀ u, s ≤ u → G u ≤ p.M)
    {H : ℝ} (hH : 0 ≤ H) (bound : ∀ u ∈ Icc (s - p.T) s,
      |pos B G u| + |speed p G I u| + |spring p B (pos B G u)| ≤ H) :
    |pos B G t| + |speed p G I t| ≤
      sqrt (2 * (3 + R * p.T ^ 2) / weight p) * H *
        exp (p.rate / 2 * s) * exp (-(p.rate / 2) * t) := by
  have hr := check.posR
  apply square_to_linear (by positivity) hH (weight_pos h)
  have hlow := energy_lower h eq check hb sol (hs.trans_le hst) (hg _ hst)
  have hdecr := energy_comparison h eq check hb sol hs hst (fun u hu => hg u hu.1)
  have hstart := energy_start_bound h eq check hb sol hs (hg s le_rfl) bound
  exact (mul_le_mul_of_nonneg_right hlow (exp_pos _).le).trans
    (hdecr.trans (mul_le_mul_of_nonneg_right hstart (exp_pos _).le))

end SDM.AEStability
end

/-! ## 10. Exponential attraction on bounded initial states

Only the current values need the common upper cap U. The sizes of
earlier deviations enter the estimate as a separate linear factor.
No common positive lower bound is imposed on the histories. -/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM.AEStability

variable {p : Params} {G I : ℝ → ℝ} {B C R : ℝ}

def Estimate (p : Params) (B C : ℝ) : Prop :=
  ∀ U : ℝ, ∃ D : ℝ, 0 < D ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → G 0 ≤ U → I 0 ≤ U →
    ∀ δ : ℝ, 0 ≤ δ → (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| ≤ δ) →
      ∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| ≤ D * δ * exp (-(p.rate / 2) * t)

/-- Include initial error zero in a linear comparison. -/
private theorem at_zero {d δ v : ℝ} (hd : 0 < d) (hδ : 0 ≤ δ)
    (hp : ∀ ε : ℝ, 0 < ε → δ ≤ ε → v ≤ d * ε) : v ≤ d * δ := by
  rcases hδ.eq_or_lt with he | he
  · subst δ
    rw [mul_zero]
    by_contra! hv
    have he := div_pos hv (show 0 < 2 * d by positivity)
    have h := hp _ he he.le
    field_simp at h
    linarith
  · exact hp δ he le_rfl

theorem estimate (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (bar : Barrier p) : Estimate p B C := by
  intro U
  obtain ⟨s, _, entry⟩ := uniform_entry h bar U
  let S := max s (p.T + 1)
  have hs : s ≤ S := le_max_left _ _
  have hs1 : p.T + 1 ≤ S := le_max_right _ _
  have hsT : p.T < S := by linarith
  have hs0 := h.hT.trans hsT
  have hb := equilibrium_below h bar eq
  obtain ⟨m, hm, floorG⟩ := uniform_floor h U
  obtain ⟨K, hk, coord⟩ := coord_estimates h eq hm hb
  obtain ⟨A, ha, finite⟩ := start_scaled h eq hs0
  let Z := sqrt (2 * (3 + R * p.T ^ 2) / weight p)
  let D := max A (K * Z * K * A) * exp (p.rate / 2 * S)
  have hd : 0 < D := mul_pos (ha.trans_le (le_max_left _ _)) (exp_pos _)
  refine ⟨D, hd, ?_⟩
  intro G I sol g0 i0 δ hδ init t ht
  rw [mul_right_comm D]
  apply at_zero (mul_pos hd (exp_pos _)) hδ
  intro ε he hδε
  rw [mul_right_comm D]
  have near := finite G I sol ε he fun u hu => (init u hu).trans hδε
  rcases le_total t S with ht' | ht'
  · have hfac : 1 ≤ exp (p.rate / 2 * S) * exp (-(p.rate / 2) * t) := by
      rw [← exp_add, one_le_exp_iff]
      linarith only [mul_le_mul_of_nonneg_left ht' h.hr.le]
    refine (near t ⟨ht, ht'⟩).trans ?_
    unfold D
    rw [mul_right_comm _ (exp _) ε, mul_assoc _ (exp _) (exp _)]
    exact (mul_le_mul_of_nonneg_right (le_max_left _ _) he.le).trans
      (le_mul_of_one_le_right (by positivity) hfac)
  · have high := entry G I sol g0
    have hg (u : ℝ) (hu : S ≤ u) := high u (hs.trans hu)
    have hhist (u : ℝ) (hu : u ∈ Icc (S - p.T) S) :
        |pos B G u| + |speed p G I u| + |spring p B (pos B G u)| ≤ K * (A * ε) := by
      have hu1 : 1 ≤ u := by linarith [hu.1]
      exact (coord G I u (floorG G I sol i0 u hu1)).1.trans
        (mul_le_mul_of_nonneg_left (near u ⟨by linarith, hu.2⟩) hk.le)
    have hc := energy_to_state h eq check hb sol hsT ht' hg (by positivity) hhist
    have hfloor := floorG G I sol i0 t (by linarith [h.hT])
    refine ((coord G I t hfloor).2 (hg t ht')).trans
      ((mul_le_mul_of_nonneg_left hc hk.le).trans ?_)
    calc
      _ = K * Z * K * A * exp (p.rate / 2 * S) * ε * exp (-(p.rate / 2) * t) := by
        unfold Z
        ring
      _ ≤ _ := by unfold D; gcongr; exact le_max_right _ _

end SDM.AEStability
end

/-! ## 11. A coarse bound independent of initial size

After T + W the insulin lower bound applies whenever glucose reaches M.
There is then a common linear upper inequality for G + I. -/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM.AEStability
variable {p : Params} {G I : ℝ → ℝ} {B C R : ℝ}

private theorem slow_rate (h : Valid p) (check : RateTest p R) :
    p.rate / 2 ≤ p.c ∧ p.rate / 2 ≤ p.b / p.M := by
  have h₃ := check.small₃
  unfold Params.m at h₃
  have h₄ : 4 * p.rate ≤ p.b / p.M := by
    apply le_of_mul_le_mul_left _ h.hc
    linarith only [h₃, sq_nonneg (4 * p.rate)]
  constructor <;> linarith only [h₄, h.hr, check.small₂]

private theorem glucose_drift (h : Valid p) (check : RateTest p R)
    (bar : Barrier p) (sol : ACWindow p G I) {t : ℝ} (ht : p.T + p.W ≤ t) :
    (p.b - p.e * G t - p.a * G t * I t) + p.rate / 2 * G t ≤
      p.b + p.rate / 2 * p.M := by
  have ht' := (neg_nonpos.mpr h.hT.le).trans ((add_pos h.hT h.hW).le.trans ht)
  have hg := sol.posG t ht'
  have hi := sol.posI t ht'
  have hr := (half_pos h.hr).le
  rcases le_total (G t) p.M with hl | hl
  · linarith only [mul_le_mul_of_nonneg_left hl hr,
      mul_pos h.he hg, mul_pos (mul_pos h.ha hg) hi]
  have hlow := insulin_floor h bar sol ht hl
  have hf : p.b / p.M ≤ p.e + p.a * I t := by
    apply (div_le_iff₀' h.hM).mpr
    refine bar.force.le.trans ?_
    apply mul_le_mul_of_nonneg_left _ h.hM.le
    have ha := mul_le_mul_of_nonneg_left hlow h.ha.le
    convert add_le_add_right ha p.e using 1
    ring
  linarith only [mul_le_mul_of_nonneg_right ((slow_rate h check).2.trans hf) hg.le,
    mul_nonneg hr h.hM.le]

private theorem total_drift (h : Valid p) (check : RateTest p R)
    (bar : Barrier p) (sol : ACWindow p G I) {t L : ℝ}
    (ht : p.T + p.W ≤ t) (hL : p.rate / 2 * L = p.b + p.rate / 2 * p.M + p.d) :
    (G t + I t - L) * exp (p.rate / 2 * t) ≤
      (G (p.T + p.W) + I (p.T + p.W) - L) * exp (p.rate / 2 * (p.T + p.W)) := by
  have hs := add_pos h.hT h.hW
  have ht0 := hs.trans_le ht
  have hac : AbsolutelyContinuousOnInterval (fun u => G u + I u - L) (p.T + p.W) t := by
    have hconst : AbsolutelyContinuousOnInterval (fun _ => L) 0 t :=
      ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
    apply (((ac_glucose h sol ht0).fun_add (sol.acI t ht0.le)).fun_sub hconst).mono
    rw [uIcc_of_le ht0.le, uIcc_of_le ht]
    exact Icc_subset_Icc hs.le le_rfl
  apply ac_comparison ht hac
  filter_upwards [sol.insulin] with u hi hu
  have hu0 := hs.trans hu.1
  obtain ⟨z, _, hd⟩ := hi hu0
  refine ⟨_, ((sol.glucose u hu0).fun_add hd).sub_const L, ?_⟩
  have hI := sol.posI u ((neg_nonpos.mpr h.hT.le).trans hu0.le)
  have hk := mul_le_mul_of_nonneg_right (slow_rate h check).1 hI.le
  have hhill := mul_le_of_le_one_right h.hd.le (AEModel.hill_range h (G z)).2
  linarith only [glucose_drift h check bar sol hu.1.le, hk, hhill, hL]

private theorem error_sum (h : Valid p) (eq : Equilibrium p B C)
    (sol : ACWindow p G I) {t : ℝ} (ht : 0 ≤ t) :
    |G t - B| + |I t - C| ≤ G t + I t + (B + C) := by
  have ht' := (neg_nonpos.mpr h.hT.le).trans ht
  have h₁ := abs_sub (G t) B
  have h₂ := abs_sub (I t) C
  rw [abs_of_pos (sol.posG t ht'), abs_of_pos eq.hB] at h₁
  rw [abs_of_pos (sol.posI t ht'), abs_of_pos eq.hC] at h₂
  linarith only [h₁,h₂]

/-- The first half-line bound has a constant term. The restart
argument below removes it without changing the exponent. -/
theorem rough_estimate (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (bar : Barrier p) :
    ∃ K : ℝ, 0 < K ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| ≤ δ) →
      ∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| ≤ K * (1 + δ * exp (-(p.rate / 2) * t)) := by
  let s := p.T + p.W
  let ρ := p.rate / 2
  let L := (p.b + ρ * p.M + p.d) / ρ
  have hs : 0 < s := add_pos h.hT h.hW
  have hr : 0 < ρ := half_pos h.hr
  have hL : 0 < L := div_pos (add_pos (add_pos h.hb (mul_pos hr h.hM)) h.hd) hr
  have hsum := add_pos eq.hB eq.hC
  obtain ⟨A, hA, start⟩ := start_scaled h eq hs
  let K := max (L + 2 * (B + C) + A) (A * exp (ρ * s))
  have hK : 0 < K := (mul_pos hA (exp_pos _)).trans_le (le_max_right _ _)
  have hK₁ : L + 2 * (B + C) + A ≤ K := le_max_left _ _
  have hK₂ : A * exp (ρ * s) ≤ K := le_max_right _ _
  refine ⟨K, hK, ?_⟩
  intro G I sol δ hδ init t ht
  have near := start G I sol (δ + 1) (by positivity)
    (fun u hu => (init u hu).trans (le_add_of_nonneg_right zero_le_one))
  have hlin := mul_le_mul_of_nonneg_right hK₂ (mul_nonneg hδ (exp_pos (-ρ * t)).le)
  change _ ≤ K * (1 + δ * exp (-ρ * t))
  rcases le_total t s with ht'|ht'
  · have e : 1 ≤ exp (ρ * s) * exp (-ρ * t) := by
      rw [← exp_add, one_le_exp_iff]
      linarith only [mul_le_mul_of_nonneg_left ht' hr.le]
    have hmul := mul_le_mul_of_nonneg_left e (mul_nonneg hA.le hδ)
    linarith only [near t ⟨ht, ht'⟩, hlin, hmul, hK₁, hL, hsum]
  · have h₀ : G s + I s - L ≤ A * (δ + 1) + (B + C) := by
      linarith only [near s ⟨hs.le, le_rfl⟩, le_abs_self (G s - B), le_abs_self (I s - C), hL]
    have hc : (G t + I t - L) * exp (ρ * t) ≤ (G s + I s - L) * exp (ρ * s) :=
      total_drift h check bar sol ht' (mul_div_cancel₀ _ hr.ne')
    have hx : G t + I t - L ≤ (A * (δ + 1) + (B + C)) * exp (ρ * s) * exp (-ρ * t) := by
      rw [neg_mul, exp_neg, ← div_eq_mul_inv, le_div_iff₀ (exp_pos _)]
      exact hc.trans (mul_le_mul_of_nonneg_right h₀ (exp_pos _).le)
    have e : exp (ρ * s) * exp (-ρ * t) ≤ 1 := by
      rw [← exp_add, exp_le_one_iff]
      linarith only [mul_le_mul_of_nonneg_left ht' hr.le]
    have hmul := mul_le_mul_of_nonneg_left e (add_pos hA hsum).le
    linarith only [error_sum h eq sol ht, hx, hlin, hmul, hK₁]

end SDM.AEStability
end

/-! ## 12. Removing the upper bound on the initial state by translating a solution.
The restart time is chosen so that the decaying initial error is at most one.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM.AEStability

private theorem ac_translate {f : ℝ → ℝ} {τ R : ℝ} (hτ : 0 ≤ τ) (hR : 0 ≤ R)
    (hf : AbsolutelyContinuousOnInterval f 0 (R + τ)) :
    AbsolutelyContinuousOnInterval (fun t => f (t + τ)) 0 R := by
  rw [absolutelyContinuousOnInterval_iff] at hf ⊢
  intro ε hε
  obtain ⟨δ, hd, hs⟩ := hf ε hε
  refine ⟨δ, hd, ?_⟩
  intro E hE he
  let F : ℕ × (ℕ → ℝ × ℝ) := (E.1, fun i => ((E.2 i).1 + τ, (E.2 i).2 + τ))
  apply hs F
  · have inside {x : ℝ} (hx : x ∈ uIcc 0 R) : x + τ ∈ uIcc 0 (R + τ) := by
      rw [uIcc_of_le hR] at hx
      rw [uIcc_of_le (add_nonneg hR hτ)]
      exact ⟨add_nonneg hx.1 hτ, add_le_add_left hx.2 _⟩
    have shift {x a b : ℝ} (hx : x ∈ uIoc (a + τ) (b + τ)) : x - τ ∈ uIoc a b := by
      simpa only [mem_uIoc, lt_sub_iff_add_lt, sub_le_iff_le_add] using hx
    constructor
    · intro i hi
      exact ⟨inside (hE.1 i hi).1, inside (hE.1 i hi).2⟩
    · intro i hi j hj hij
      refine Set.disjoint_left.mpr ?_
      intro x hx hy
      exact Set.disjoint_left.mp (hE.2 hi hj hij) (shift hx) (shift hy)
  · simpa only [F, dist_add_right] using he

theorem ACWindow.shift {p : Params} {G I : ℝ → ℝ} (sol : ACWindow p G I) {τ : ℝ}
    (hτ : 0 ≤ τ) : ACWindow p (fun t => G (t + τ)) (fun t => I (t + τ)) := by
  have ht : MapsTo (fun t => t + τ) (Ici (-p.T)) (Ici (-p.T)) :=
    fun _ h => (mem_Ici.mp h).trans (le_add_of_nonneg_right hτ)
  have hc : Continuous (fun t : ℝ => t + τ) := continuous_id.add continuous_const
  refine ⟨⟨sol.cG.comp hc.continuousOn ht, sol.cI.comp hc.continuousOn ht,
    fun _ hu => sol.posG _ (ht hu), fun _ hu => sol.posI _ (ht hu), ?_⟩, ?_, ?_⟩
  · intro t h
    exact (sol.glucose _ (add_pos_of_pos_of_nonneg h hτ)).comp_add_const t τ
  · intro R hR
    exact ac_translate hτ hR (sol.acI _ (add_nonneg hR hτ))
  · filter_upwards [(measurePreserving_add_right volume τ).quasiMeasurePreserving.ae sol.insulin]
      with t hi h
    obtain ⟨s, hs, hd⟩ := hi (add_pos_of_pos_of_nonneg h hτ)
    refine ⟨s - τ, ⟨by linarith [hs.1], by linarith [hs.2]⟩, ?_⟩
    rw [sub_add_cancel]
    exact hd.comp_add_const t τ

def GlobalEstimate (p : Params) (B C : ℝ) : Prop :=
  ∃ D : ℝ, 0 < D ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ →
    (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| ≤ δ) →
    ∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| ≤ D * δ * exp (-(p.rate / 2) * t)

private theorem restart_time {ρ δ : ℝ} (hr : 0 < ρ) :
    ∃ τ : ℝ, 0 ≤ τ ∧ δ * exp (-ρ * τ) ≤ 1 ∧ (τ = 0 ∨ δ * exp (-ρ * τ) = 1) := by
  rcases le_total δ 1 with hδ | hδ
  · exact ⟨0, le_rfl, by simpa using hδ, Or.inl rfl⟩
  have he : δ * exp (-ρ * (log δ / ρ)) = 1 := by
    rw [neg_mul, mul_div_cancel₀ _ hr.ne', exp_neg, exp_log (zero_lt_one.trans_le hδ),
      mul_inv_cancel₀ (zero_lt_one.trans_le hδ).ne']
  exact ⟨log δ / ρ, div_nonneg (log_nonneg hδ) hr.le, he.le, Or.inr he⟩

theorem restart {p : Params} {B C K : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    (base : Estimate p B C) (hk : 0 < K)
    (rough : ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| ≤ δ) →
      ∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| ≤ K * (1 + δ * exp (-(p.rate / 2) * t))) :
    GlobalEstimate p B C := by
  let ρ := p.rate / 2
  have hr : 0 < ρ := half_pos h.hr
  let A := max 1 (2 * K) * exp (ρ * p.T)
  have hA : 0 < A := by unfold A; positivity
  obtain ⟨D, hd, bound⟩ := base (2 * K + B + C)
  refine ⟨max (2 * K) (D * A), by positivity, ?_⟩
  intro G I sol δ hδ hist
  obtain ⟨τ, ht, hm, hs⟩ := restart_time (δ := δ) hr
  let e (t : ℝ) := δ * exp (-ρ * t)
  have he (t : ℝ) : 0 ≤ e t := mul_nonneg hδ (exp_pos _).le
  have anti : Antitone e := fun _ _ hab => mul_le_mul_of_nonneg_left
    (exp_le_exp.mpr (mul_le_mul_of_nonpos_left hab (neg_nonpos.mpr hr.le))) hδ
  have plus (s t : ℝ) : e (s + t) = e s * exp (-ρ * t) := by
    unfold e
    rw [mul_add, exp_add, mul_assoc]
  have hx (s : ℝ) (hs : 0 ≤ s) : |G s - B| + |I s - C| ≤ K * (1 + e s) :=
    rough G I sol δ hδ hist s hs
  have early (s : ℝ) (hs : 0 ≤ s) (h1 : 1 ≤ e s) :
      |G s - B| + |I s - C| ≤ 2 * K * e s := by
    refine (hx s hs).trans ?_
    linarith only [mul_le_mul_of_nonneg_left h1 hk.le]
  have cap : |G τ - B| + |I τ - C| ≤ 2 * K := by
    refine (hx τ ht).trans ?_
    linarith only [mul_le_mul_of_nonneg_left (show e τ ≤ 1 from hm) hk.le]
  have hg : G (0 + τ) ≤ 2 * K + B + C := by
    rw [zero_add]
    linarith only [le_abs_self (G τ - B), abs_nonneg (I τ - C), cap, eq.hC]
  have hi : I (0 + τ) ≤ 2 * K + B + C := by
    rw [zero_add]
    linarith only [le_abs_self (I τ - C), abs_nonneg (G τ - B), cap, eq.hB]
  have segment (r : ℝ) (hr' : r ∈ Icc (-p.T) 0) :
      |G (r + τ) - B| + |I (r + τ) - C| ≤ A * e τ := by
    have aux : max 1 (2 * K) * e (r + τ) ≤ A * e τ := by
      rw [add_comm, plus]
      unfold A
      rw [mul_right_comm _ (exp _) (e τ), mul_assoc (max 1 (2 * K)) (e τ)]
      have hp : -ρ * r ≤ ρ * p.T := by
        linarith only [mul_le_mul_of_nonneg_left hr'.1 hr.le]
      exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (exp_le_exp.mpr hp) (he τ))
        (zero_le_one.trans (le_max_left _ _))
    refine le_trans ?_ aux
    rcases le_or_gt (r + τ) 0 with neg | pos
    · refine (hist (r + τ) ⟨hr'.1.trans (le_add_of_nonneg_right ht), neg⟩).trans ?_
      have hδe : δ ≤ e (r + τ) := by simpa only [e, mul_zero, exp_zero, mul_one] using anti neg
      exact hδe.trans (le_mul_of_one_le_left (he _) (le_max_left _ _))
    · have hm1 : 1 ≤ e τ := (hs.resolve_left (by linarith [hr'.2])).ge
      exact (early _ pos.le (hm1.trans (anti (by linarith [hr'.2])))).trans
        (mul_le_mul_of_nonneg_right (le_max_right _ _) (he _))
  intro t htime
  change _ ≤ max (2 * K) (D * A) * δ * exp (-ρ * t)
  rw [mul_assoc]
  rcases lt_or_ge t τ with hbefore | hafter
  · have hm1 : 1 ≤ e τ := (hs.resolve_left (by linarith)).ge
    exact (early t htime (hm1.trans (anti hbefore.le))).trans
      (mul_le_mul_of_nonneg_right (le_max_left _ _) (he t))
  · have tail := bound _ _ (sol.shift ht) hg hi _ (mul_nonneg hA.le (he τ)) segment
      (t - τ) (sub_nonneg.mpr hafter)
    rw [sub_add_cancel] at tail
    have et : e t = e τ * exp (-ρ * (t - τ)) := by
      simpa only [add_sub_cancel] using plus τ (t - τ)
    refine tail.trans (le_trans ?_ (mul_le_mul_of_nonneg_right (le_max_right _ _) (he t)))
    change _ ≤ D * A * e t
    rw [et]
    unfold ρ
    exact le_of_eq (by ring)

end SDM.AEStability
end

/-! ## 13. One law-independent bound for the full history segment

The constant works simultaneously for all positive continuous histories
and all allowed laws. The estimate controls the whole segment even
while part of that segment is still in the prescribed history. -/

noncomputable section
open Real Set Filter MeasureTheory SDM.Switching SDM.AEModel
open scoped Topology
namespace SDM.AEStability

variable {p : Params} {G I : ℝ → ℝ} {B C R : ℝ}

theorem global_estimate (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (bar : Barrier p) : GlobalEstimate p B C := by
  obtain ⟨K, hk, rough⟩ := rough_estimate h eq check bar
  exact restart h eq (estimate h eq check bar) hk rough

def UniformSegments (p : Params) (B C : ℝ) : Prop :=
  ∃ D : ℝ, 1 ≤ D ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ →
    (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| ≤ δ) →
    ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
      |G s - B| + |I s - C| ≤ D * δ * exp (-(p.rate / 2) * t)

theorem segments (h : Valid p) (he : GlobalEstimate p B C) : UniformSegments p B C := by
  obtain ⟨K, _, hK⟩ := he
  let ρ := p.rate / 2
  have hr : 0 < ρ := half_pos h.hr
  refine ⟨max 1 K * exp (ρ * p.T), one_le_mul_of_one_le_of_one_le (le_max_left _ _)
    (one_le_exp_iff.mpr (mul_pos hr h.hT).le), ?_⟩
  intro G I sol δ hδ init t ht s hs
  change _ ≤ max 1 K * exp (ρ * p.T) * δ * exp (-ρ * t)
  rw [mul_right_comm _ (exp _) δ, mul_assoc _ (exp _) (exp _), ← exp_add]
  have hcomp : -ρ * s ≤ ρ * p.T + -ρ * t := by
    linarith only [mul_le_mul_of_nonneg_left hs.1 hr.le]
  rcases le_total 0 s with hu|hu
  · refine (hK G I sol δ hδ init s hu).trans ?_
    exact mul_le_mul (mul_le_mul_of_nonneg_right (le_max_right _ _) hδ)
      (exp_le_exp.mpr hcomp) (exp_pos _).le (by positivity)
  · have he' : 1 ≤ exp (ρ * p.T + -ρ * t) :=
      one_le_exp_iff.mpr ((mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.mpr hr.le) hu).trans hcomp)
    refine (init s ⟨by linarith only [hs.1, ht], hu⟩).trans ?_
    exact (le_mul_of_one_le_left hδ (le_max_left 1 K)).trans
      (le_mul_of_one_le_right (by positivity) he')

/-- A bound on the initial error in the original coordinates. -/
def Near (p : Params) (B C : ℝ) (g i : ℝ → ℝ) (δ : ℝ) : Prop :=
  ∀ s ∈ Icc (-p.T) 0, |g s - B| + |i s - C| ≤ δ

def SegmentBound (p : Params) (B C D : ℝ) : Prop :=
  ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
    History p g i → AELaw p μ → Solution p g i μ x →
    ∀ δ : ℝ, 0 ≤ δ → Near p B C g i δ →
    ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
      |(x s).1 - B| + |(x s).2 - C| ≤ D * δ * exp (-(p.rate / 2) * t)

def Lyapunov (p : Params) (B C : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧
    ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
      History p g i → AELaw p μ → Solution p g i μ x → Near p B C g i δ →
      ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
        |(x s).1 - B| + |(x s).2 - C| < ε

theorem lyapunov (h : Valid p) {D : ℝ} (hD : 1 ≤ D) (bound : SegmentBound p B C D) :
    Lyapunov p B C := by
  intro ε he
  have hd := zero_lt_one.trans_le hD
  refine ⟨ε / 2 / D, div_pos (half_pos he) hd, ?_⟩
  intro g i μ x hg law sol hδ t ht s hs
  refine (bound g i μ x hg law sol _ (by positivity) hδ t ht s hs).trans_lt ?_
  rw [mul_div_cancel₀ _ hd.ne']
  have hw : exp (-(p.rate / 2) * t) ≤ 1 :=
    exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (half_pos h.hr).le) ht)
  exact (mul_le_of_le_one_right (half_pos he).le hw).trans_lt (half_lt_self he)

def Attraction (p : Params) (B C : ℝ) : Prop :=
  ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ), History p g i →
    AELaw p μ → Solution p g i μ x →
    Tendsto (fun t => (x t).1) atTop (𝓝 B) ∧ Tendsto (fun t => (x t).2) atTop (𝓝 C)

theorem attraction (h : Valid p) {D : ℝ} (hD : 1 ≤ D) (bound : SegmentBound p B C D) :
    Attraction p B C := by
  intro g i μ x hist law sol
  have hd := zero_lt_one.trans_le hD
  have hc : ContinuousOn (fun t => |g t - B| + |i t - C|) (Icc (-p.T) 0) :=
    (hist.cg.sub continuousOn_const).abs.add (hist.ci.sub continuousOn_const).abs
  obtain ⟨d, hu⟩ := isCompact_Icc.exists_bound_of_continuousOn hc
  let δ := |d| + 1
  have hδ : 0 < δ := by unfold δ; positivity
  have init : Near p B C g i δ := by
    intro s hs
    have he := hu s hs
    rw [Real.norm_eq_abs] at he
    exact (le_abs_self _).trans (he.trans ((le_abs_self _).trans
      (le_add_of_nonneg_right zero_le_one)))
  apply state_converges h
  exact ⟨D * δ, mul_pos hd hδ, fun t ht =>
    bound g i μ x hist law sol δ hδ.le init t ht t ⟨sub_le_self _ h.hT.le, le_rfl⟩⟩

/-- The first conjunct prevents a vacuous stability assertion. -/
def StableModel (p : Params) : Prop :=
  (∀ g i, History p g i → ∀ μ, AELaw p μ → WellPosed p g i μ) ∧
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C →
    (∃ D : ℝ, 1 ≤ D ∧ SegmentBound p B C D) ∧ Lyapunov p B C ∧ Attraction p B C

theorem stable_model (h : Valid p) (hγ : 1 < p.γ) (check : RateTest p R)
    (bar : Barrier p) : StableModel p := by
  refine ⟨fun _ _ data _ law => wellPosed h hγ data law, exists_eq h, ?_⟩
  intro B C eq
  obtain ⟨D, hD, uniform⟩ := segments h (global_estimate h eq check bar)
  have hb : SegmentBound p B C D := by
    intro g i μ x hist law sol δ hδ init
    apply uniform _ _ (observation h hγ hist law sol) δ hδ
    intro s hs
    simpa only [sol.history s hs] using init s hs
  exact ⟨⟨D, hD, hb⟩, lyapunov h hD hb, attraction h hD hb⟩

/-- Subject 7 and subject 27, at the enlarged horizons in PR 1363. -/
theorem measurable_stability : StableModel fit7 ∧ StableModel fit27 :=
  ⟨stable_model valid7 (by norm_num [fit7]) rates7 barrier7,
   stable_model valid27 (by norm_num [fit27]) rates27 barrier27⟩

end SDM.AEStability
end
```

</details>
