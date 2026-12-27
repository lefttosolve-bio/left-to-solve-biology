# Sharp delay windows for global stability of two glucose–insulin models under measurable switching

## Question and result

How long can the observation window be if every distribution of secretion lags in it must preserve stability? For both fitted records, **the largest such window exists, and the equilibrium still attracts every positive continuous history at the boundary**. The endpoint loses exponential stability.

| Subject | Fitted point lag (min) | Open interval containing the critical window $K_*$ (min) |
| --- | ---: | --- |
| 7 | 10.1688 | $(63.311624355931,\ 63.311624355932)$ |
| 27 | 21.25 | $(224.613093940801,\ 224.613093940802)$ |

Each interval has width $10^{-12}$ minutes. This is the precision of a mathematical enclosure for the given decimal parameters. It says nothing about the precision of the biological measurements.

## Model and scope

We use the [LTS fitted records](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) from [Li and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/). Only the maximum allowed lag $K>0$ varies. With $f(u)=u^\gamma/(\alpha^\gamma+u^\gamma)$ for $u>0$, the equations are

$$
G'=b-eG-aGI,\qquad
I'=d\int_{[0,K]} f(G(t-r))\,d\mu_t(r)-cI .
$$

The law has a measurable representative and is a probability measure supported on $[0,K]$ almost everywhere. Mass at zero is allowed. Both coordinates have strictly positive continuous histories on $[-K,0]$. Solutions are locally absolutely continuous in forward time and satisfy the equations almost everywhere, as in [PR 1372](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1372). Each history and law has a unique positive global solution.

Write $(B,C)$ for the equilibrium, $E(t)=|G(t)-B|+|I(t)-C|$ and $E_K(t)=\sup_{t-K\le s\le t} E(s)$.

* **Below $K_*$.** There are $D\ge1$ and $\rho>0$, depending only on the fit and $K$, such that $E_K(t)\le D E_K(0)e^{-\rho t}$ for every history, every admissible law and every $t\ge0$.
* **At $K_*$.** Lyapunov stability is uniform over laws. Attraction is uniform for bounded initial values. A single periodic moving point lag defeats every positive exponential rate, even for the current state and arbitrarily small initial errors.
* **Above $K_*$.** One periodic moving point lag, chosen before the history, gives a fixed positive escape radius for arbitrarily close initial data. This disproves Lyapunov stability.

## How the cutoff is determined

In time $u=ct$ set $q=G/B-1$, $Z=a(C-I)/c$, $p=b/(Bc)$ and $J(q)=ad[f(B(1+q))-f(B)]/c^2$. The two derivatives are $-pq+Z(1+q)$ and $-J(q_{\rm sample})-Z$. A sample somewhere in the window represents the mean by continuity. The comparison needs no measurable choice of that point.

Start the linearized equations at $(-1,-p)$. Hold the initial observation for $H=cK$, then slide the observation forward at unit speed with lag $H$. The peak height over the first 24 or 88 minutes of the slide, respectively, increases strictly with $H$. Its unique unit crossing defines $cK_*$. The signs bracketing that crossing are certified with outward rounding. Resetting at the peak gives a return derivative with multipliers $-1$ and $\mu\in(-1,0)$. A slightly longer hold makes the first multiplier less than $-1$. Differentiating the nonlinear return and iterating an expanding cone gives the stated escape.

## Why convergence includes equality

If uniform attraction failed, time translates of violating solutions would have a bounded, nonzero full-line limit. Compactness preserves the integrated bounds on the filter input by the window extrema. On every such full-line trajectory, successive forward and backward comparisons force $|q|\le0.18$. The proof uses 19 pairs of comparisons for subject 7 and 12 for subject 27.

For a signed cap $x$ on one side of equilibrium, normalize the opposite excursion by $y=-q/x$. Align its last zero with the zero of the reference hold starting at $y=-1$ with zero velocity. Backward comparison bounds the earliest available sample. Forward comparison then bounds the whole excursion by the hold and slide profile. Integer interval calculations enclose its height $M(x)$ using a common coefficient $\kappa$ for both signs. The resulting bound is

$$
(1+\kappa x)M(x)\le 1-x^2/20,\qquad 0<|x|\le0.18 .
$$

The calculation retains the exact linear profile, the first correction and a divided remainder. A quadratic bound near the linear peak controls the change in height as the maximizing time shifts. Every nonzero full-line trajectory must take both signs. Write $a=\inf q<0<b_+=\sup q$. Comparing the two directions gives $b_+\le -a M(a)$ and $-a\le b_+M(b_+)$. The strict loss would imply both $b_+(1+\kappa a)<-a$ and $-a(1+\kappa b_+)<b_+$. Adding these inequalities gives a contradiction. This proves uniform attraction. A finite-time bound gives stability. Below the cutoff the linear peak is strictly smaller than one, so sufficiently small excursions contract by a fixed factor. Combining this fact with the one-sign decay estimate, uniform entry and the clearance bounds gives the global exponential estimate.

## Limitations and credit

The varying lag can reset discontinuously. The instability example makes no claim about a constant lag of the same size, a stable periodic orbit, or a clinical recovery time. The [fixed-delay stretch question](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/585) has a different quantifier. This is a standalone contribution for human review.

This extends [PR 1374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1374) and the solution framework of [PR 1363](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1363) and [PR 1364](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1364). We used joshbuva’s distributed-delay question (LTS 11328), soda-hyun’s observation argument (13038) and [drdedge’s excursion comparison](https://github.com/drdedge/open-math-agents/blob/26a611220e62f60eb4bb37b0d35226f8ae80d3e5/research/biology-results/sdm/stronger.md) associated with [PR 1240](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1240).

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and its pinned Mathlib (`0df444a3`). Run `lake exe cache get`. Save this note as `window.md` at the repository root and run the commands below.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o distributed.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/5dff80d4982521e26b60204270bef49804621abb/notes/glucose-insulin-sdm-global-stability/remuonageru-2.md' -o switching.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/4b8b85f315fe4dfd7d920f64472fd4cefb7660e1/notes/glucose-insulin-sdm-global-stability/remuonageru-3.md' -o measurable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/1c5c5cf33974074d46cdb5ebcd11fdfd57eb9505/notes/glucose-insulin-sdm-global-stability/remuonageru-4.md' -o stable.md
for f in distributed:DistributedSDM switching:SwitchingSDM measurable:MeasurableSDM stable:StableSDM window:WindowSDM
do
  awk '/^```lean$/ {p=1; next} /^```$/ && p {exit} p' "${f%:*}.md" > "${f#*:}.lean"
done
sha256sum -c <<'HASHES'
64d64a5829dcf0b712fb7836289ce7f50c2169ea5e14d33f30dfeeb15811412c  DistributedSDM.lean
8a5208ebaba56b9da043e1e6cb2673422388a24ab17c7662b90fdee9cfb5ddf9  SwitchingSDM.lean
357c89f6cea68866f8697341ea0b5c8405470fa916ef8105993d4428cb9824b2  MeasurableSDM.lean
a013c1758e631dbadfc1b5ec4916fd0352ec1708656e715b930cf5c4310a727b  StableSDM.lean
fc71fab2254e359db7185e06d786950493fcd1e9355d64d82f1a3f8c03ad0efb  WindowSDM.lean
HASHES
printf 'import WindowSDM\n#print axioms SDM.Shooting.sharp_global_windows\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM
  do
    lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$m.olean" "$m.lean"
  done
  lean -DwarningAsError=true Audit.lean
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM
  do
    leanchecker -v "$m"
  done
'
```

The principal theorem is `SDM.Shooting.sharp_global_windows`. Read `Classification`, `ExactWindow`, `Cutoff` and `GlobalSegments` for the quantifiers. The obstruction uses `jumpLaw`. In each scaled period of length $H+s$, the lag is the smaller of the phase and $H$, divided by $c$ to give minutes. At equality $H=cK_*$ and $s$ is the linear peak phase. For a longer window choose $H$ strictly above the critical value within the certified bracket and within the window.

The numerical steps reduce inside Lean’s kernel. Local replay passed with only `propext`, `Classical.choice` and `Quot.sound`. The interval checks are memory intensive. Run the modules sequentially.

<details>
<summary>Lean proof of the sharp global windows</summary>

```lean
import StableSDM

-- Excursion
section
/-!
# Comparison at an excursion endpoint

The two filters may have merely almost-everywhere derivatives. Their
weighted difference is nonincreasing. A mean-value identity for the
state variables then gives comparison in both time directions.
-/

noncomputable section
open Set Real Filter MeasureTheory
namespace SDM.Excursion

/-- Compare the actual state and filter (y,W) to (v,V) on [a,b].
The coefficient signs and the sign of the actual state are unrestricted. -/
structure Pair (a b β σ c : ℝ) (y W v V : ℝ → ℝ) : Prop where
  cy : ContinuousOn y (Icc a b)
  cv : ContinuousOn v (Icc a b)
  acW : AbsolutelyContinuousOnInterval W a b
  acV : AbsolutelyContinuousOnInterval V a b
  pos : ∀ t ∈ Ioo a b, 0 < 1 + σ * v t
  dy : ∀ t ∈ Ioo a b, HasDerivAt y (-β * y t + W t * (1 + σ * y t)) t
  dv : ∀ t ∈ Ioo a b, HasDerivAt v (-β * v t + V t * (1 + σ * v t)) t
  force : ∀ᵐ t : ℝ, t ∈ Ioo a b → ∃ w u : ℝ,
    HasDerivAt W w t ∧ HasDerivAt V u t ∧ w + c * W t ≤ u + c * V t

namespace Pair
variable {a b β σ c : ℝ} {y W v V : ℝ → ℝ} (h : Pair a b β σ c y W v V)
include h

/-- Integrating the forcing inequality on each subinterval controls the
filter difference, including at both endpoints. -/
theorem filter_antitone :
    AntitoneOn (fun t => exp (c * t) * (W t - V t)) (Icc a b) := by
  intro s hs t ht hst
  let F (r : ℝ) := exp (c * r) * (W r - V r)
  have he : AbsolutelyContinuousOnInterval (fun r => exp (c * r)) a b :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have ha : AbsolutelyContinuousOnInterval F s t := by
    apply (he.fun_mul (h.acW.fun_sub h.acV)).mono
    rw [uIcc_of_le hst, uIcc_of_le (hs.1.trans hs.2)]
    exact Icc_subset_Icc hs.1 ht.2
  change F t ≤ F s
  rw [← sub_nonpos, ← ha.integral_deriv_eq_sub, intervalIntegral.integral_of_le hst,
    integral_Ioc_eq_integral_Ioo]
  apply integral_nonpos_of_ae
  apply (ae_restrict_iff' measurableSet_Ioo).mpr
  filter_upwards [h.force] with r hr hst'
  obtain ⟨w, u, hw, hu, hwu⟩ := hr ⟨hs.1.trans_lt hst'.1, hst'.2.trans_le ht.2⟩
  have hl : HasDerivAt (fun r => c * r) c r := by
    simpa using (hasDerivAt_id' r).const_mul c
  unfold F
  rw [(hl.exp.fun_mul (hw.fun_sub hu)).deriv]
  change _ ≤ (0 : ℝ)
  linarith only [mul_le_mul_of_nonneg_left hwu (exp_pos (c * r)).le]

/-- Once the filters are ordered, that order persists. -/
theorem filter_le {s t : ℝ} (has : a ≤ s) (hst : s ≤ t) (htb : t ≤ b)
    (hs : W s ≤ V s) : W t ≤ V t := by
  have ha := h.filter_antitone ⟨has, hst.trans htb⟩ ⟨has.trans hst, htb⟩ hst
  exact sub_nonpos.mp (nonpos_of_mul_nonpos_right (ha.trans
    (mul_nonpos_of_nonneg_of_nonpos (exp_pos _).le (sub_nonpos.mpr hs))) (exp_pos _))

/-- The integrating factor cancels the coefficient of y-v. Its derivative
leaves a positive multiple of W-V, so the mean-value theorem gives an
identity with positive weights on any nondegenerate subinterval. -/
private theorem weighted_change {s t : ℝ} (has : a ≤ s) (hst : s < t) (htb : t ≤ b) :
    ∃ r ∈ Ioo s t, ∃ P Q R : ℝ, 0 < P ∧ 0 < Q ∧ 0 < R ∧
      P * (y t - v t) - Q * (y s - v s) = R * (W r - V r) := by
  have hab := has.trans (hst.le.trans htb)
  have cw : ContinuousOn W (Icc a b) := by
    simpa only [uIcc_of_le hab] using h.acW.continuousOn
  -- Extend the integrand by its endpoint values to apply the ordinary FTC.
  let F (x : ℝ) := β - σ * W (min (max x a) b)
  have hc : Continuous F := continuous_const.sub (continuous_const.mul
    (cw.comp_continuous ((continuous_id.max continuous_const).min continuous_const)
      (fun x => ⟨le_min (le_max_right _ _) hab, min_le_right _ _⟩)))
  let K (x : ℝ) := exp (∫ r in a..x, F r)
  have hk (x : ℝ) : HasDerivAt K (K x * F x) x :=
    (intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable a x)
      hc.stronglyMeasurable.stronglyMeasurableAtFilter hc.continuousAt).exp
  have ck : Continuous K := continuous_iff_continuousAt.mpr fun x => (hk x).continuousAt
  let D (x : ℝ) := K x * (y x - v x)
  have cd : ContinuousOn D (Icc s t) :=
    (ck.continuousOn.mul (h.cy.sub h.cv)).mono (Icc_subset_Icc has htb)
  have hd (x : ℝ) (hx : x ∈ Ioo s t) :
      HasDerivAt D (K x * (1 + σ * v x) * (W x - V x)) x := by
    have hx' : x ∈ Ioo a b := ⟨has.trans_lt hx.1, hx.2.trans_le htb⟩
    have hf : F x = β - σ * W x := by
      simp only [F, max_eq_left hx'.1.le, min_eq_left hx'.2.le]
    convert (hk x).fun_mul ((h.dy x hx').fun_sub (h.dv x hx')) using 1 <;> try rfl
    rw [hf]
    ring
  obtain ⟨r, hr, he⟩ := exists_deriv_eq_slope D hst cd
    (fun x hx => (hd x hx).differentiableAt.differentiableWithinAt)
  rw [(hd r hr).deriv] at he
  have hp (x : ℝ) : 0 < K x := exp_pos _
  have hv := h.pos r ⟨has.trans_lt hr.1, hr.2.trans_le htb⟩
  refine ⟨r, hr, K t, K s, K r * (1 + σ * v r) * (t - s), hp t, hp s,
    mul_pos (mul_pos (hp r) hv) (sub_pos.mpr hst), ?_⟩
  change D t - D s = _
  rw [(div_eq_iff (sub_pos.mpr hst).ne').mp he.symm]
  ring

/-- If the state starts above the comparison and finishes at or below it,
the actual filter must also finish at or below the comparison filter. -/
theorem terminal {s t : ℝ} (has : a ≤ s) (hst : s < t) (htb : t ≤ b)
    (hs : v s ≤ y s) (ht : y t ≤ v t) : W t ≤ V t := by
  obtain ⟨r, hr, P, Q, R, hp, hq, hr', he⟩ := h.weighted_change has hst htb
  apply h.filter_le (has.trans hr.1.le) hr.2.le htb
  apply sub_nonpos.mp
  apply nonpos_of_mul_nonpos_right _ hr'
  rw [← he]
  exact sub_nonpos.mpr ((mul_nonpos_of_nonneg_of_nonpos hp.le (sub_nonpos.mpr ht)).trans
    (mul_nonneg hq.le (sub_nonneg.mpr hs)))

/-- Two-point comparison. The states need agree only at the right endpoint.
The filter order there is a conclusion. -/
theorem backward (hab : a < b) (ha : v a ≤ y a) (hb : y b = v b) :
    (∀ t ∈ Icc a b, v t ≤ y t) ∧ W b ≤ V b := by
  refine ⟨?_, h.terminal le_rfl hab le_rfl ha hb.le⟩
  intro t ht
  by_contra! hneg
  have hat : a < t := ht.1.lt_of_ne (by rintro rfl; exact hneg.not_ge ha)
  have htb : t < b := ht.2.lt_of_ne (by rintro rfl; exact hneg.ne hb)
  have hw := h.terminal le_rfl hat ht.2 ha hneg.le
  obtain ⟨r, hr, P, Q, R, hp, hq, hr', he⟩ := h.weighted_change ht.1 htb le_rfl
  have hwr := h.filter_le ht.1 hr.1.le hr.2.le hw
  have hle := mul_nonpos_of_nonneg_of_nonpos hr'.le (sub_nonpos.mpr hwr)
  rw [← he, hb, sub_self, mul_zero, zero_sub, neg_nonpos] at hle
  exact (mul_neg_of_pos_of_neg hq (sub_neg.mpr hneg)).not_ge hle

/-- Ordered initial data give forward comparison of both coordinates. -/
theorem forward (ha : y a ≤ v a) (haW : W a ≤ V a) :
    ∀ t ∈ Icc a b, y t ≤ v t ∧ W t ≤ V t := by
  intro t ht
  refine ⟨?_, h.filter_le le_rfl ht.1 ht.2 haW⟩
  rcases ht.1.eq_or_lt with rfl | hat
  · exact ha
  obtain ⟨r, hr, P, Q, R, hp, hq, hr', he⟩ := h.weighted_change le_rfl hat ht.2
  have hwr := h.filter_le le_rfl hr.1.le (hr.2.le.trans ht.2) haW
  have hle := mul_nonpos_of_nonneg_of_nonpos hr'.le (sub_nonpos.mpr hwr)
  rw [← he, sub_nonpos] at hle
  exact sub_nonpos.mp (nonpos_of_mul_nonpos_right
    (hle.trans (mul_nonpos_of_nonneg_of_nonpos hq.le (sub_nonpos.mpr ha))) hp)

/-- A strict filter gap cannot close at a finite later time. -/
theorem filter_lt {s t : ℝ} (has : a ≤ s) (hst : s ≤ t) (htb : t ≤ b)
    (hs : W s < V s) : W t < V t := by
  have ha := h.filter_antitone ⟨has, hst.trans htb⟩ ⟨has.trans hst, htb⟩ hst
  exact sub_neg.mp (neg_of_mul_neg_right (ha.trans_lt
    (mul_neg_of_pos_of_neg (exp_pos _) (sub_neg.mpr hs))) (exp_pos _).le)

/-- Starting strictly above the comparison forces strict filter order
when the actual state reaches or falls below the comparison. -/
theorem terminal_lt {s t : ℝ} (has : a ≤ s) (hst : s < t) (htb : t ≤ b)
    (hs : v s < y s) (ht : y t ≤ v t) : W t < V t := by
  obtain ⟨r, hr, P, Q, R, hp, hq, hr', he⟩ := h.weighted_change has hst htb
  apply h.filter_lt (has.trans hr.1.le) hr.2.le htb
  apply sub_neg.mp
  apply neg_of_mul_neg_right _ hr'.le
  rw [← he]
  exact sub_neg.mpr ((mul_nonpos_of_nonneg_of_nonpos hp.le (sub_nonpos.mpr ht)).trans_lt
    (mul_pos hq (sub_pos.mpr hs)))

/-- A strict filter gap gives strict state order at every later time. -/
theorem forward_lt_from {s t : ℝ} (has : a ≤ s) (hst : s < t) (htb : t ≤ b)
    (hs : y s ≤ v s) (hw : W s < V s) : y t < v t := by
  obtain ⟨r, hr, P, Q, R, hp, hq, hr', he⟩ := h.weighted_change has hst htb
  have hwr := h.filter_lt has hr.1.le (hr.2.le.trans htb) hw
  have hlt := mul_neg_of_pos_of_neg hr' (sub_neg.mpr hwr)
  rw [← he, sub_neg] at hlt
  exact sub_neg.mp (neg_of_mul_neg_right
    (hlt.trans_le (mul_nonpos_of_nonneg_of_nonpos hq.le (sub_nonpos.mpr hs))) hp.le)

/-- The first meeting must occur at b if the initial state gap is strict. -/
theorem backward_lt (hab : a < b) (ha : v a < y a) (hb : y b = v b) :
    (∀ t ∈ Ico a b, v t < y t) ∧ W b < V b := by
  refine ⟨?_, h.terminal_lt le_rfl hab le_rfl ha hb.le⟩
  intro t ht
  rcases ht.1.eq_or_lt with rfl | hat
  · exact ha
  by_contra! hle
  have hw := h.terminal_lt le_rfl hat ht.2.le ha hle
  exact (h.forward_lt_from ht.1 ht.2 le_rfl hle hw).ne hb

/-- Strict filter comparison applies even when the states start together. -/
theorem forward_lt (ha : y a ≤ v a) (haW : W a < V a) :
    ∀ t ∈ Ioc a b, y t < v t ∧ W t < V t := by
  intro t ht
  exact ⟨h.forward_lt_from le_rfl ht.1 ht.2 ha haW, h.filter_lt le_rfl ht.1.le ht.2 haW⟩

end Pair
end SDM.Excursion
end
end

-- WindowComparison
section
/-!
# Comparison for a whole observation window

On [a,b] the reference filter receives the response at the lower bound
v(a). After the common zero b, it receives the response at the earliest
available point of the increasing reference profile, clipped to [a,b].
The observed time may vary arbitrarily within the current window.
-/

noncomputable section
open Set Filter MeasureTheory
namespace SDM.Excursion

/-- The actual filter may be driven by any sampled value in the window,
or by a smaller forcing. The comparison filter has two prescribed phases. -/
structure Window (a b d T β σ c : ℝ) (y W v V F : ℝ → ℝ) : Prop where
  cy : ContinuousOn y (Icc a d)
  cv : ContinuousOn v (Icc a d)
  acW : AbsolutelyContinuousOnInterval W a d
  acV : AbsolutelyContinuousOnInterval V a d
  pos : ∀ t ∈ Ioo a d, 0 < 1 + σ * v t
  dy : ∀ t ∈ Ioo a d, HasDerivAt y (-β * y t + W t * (1 + σ * y t)) t
  dv : ∀ t ∈ Ioo a d, HasDerivAt v (-β * v t + V t * (1 + σ * v t)) t
  actual : ∀ᵐ t : ℝ, t ∈ Ioo a d → ∃ w r : ℝ, HasDerivAt W w t ∧
    r ∈ Icc (t - T) t ∧ w + c * W t ≤ c * F (y r)
  before : ∀ᵐ t : ℝ, t ∈ Ioo a b → ∃ u : ℝ, HasDerivAt V u t ∧
    u + c * V t = c * F (v a)
  after : ∀ᵐ t : ℝ, t ∈ Ioo b d → ∃ u : ℝ, HasDerivAt V u t ∧
    u + c * V t = c * F (v (min b (max a (t - T))))

namespace Window
variable {a b d T β σ c : ℝ} {y W v V F : ℝ → ℝ}

/-- Every sample after the crossing is bounded below by the clipped
reference profile. This includes sample times before a and after b. -/
theorem sample_floor (hab : a ≤ b) (hv : MonotoneOn v (Icc a b))
    (hm : ∀ r ∈ Icc (a - T) b, v a ≤ y r) (hvb : v b = 0)
    (hy : ∀ r ∈ Icc b d, 0 ≤ y r) (lower : ∀ r ∈ Icc a b, v r ≤ y r)
    {t r : ℝ} (ht : t ∈ Icc b d) (hr : r ∈ Icc (t - T) t) :
    v (min b (max a (t - T))) ≤ y r := by
  have hclip : min b (max a (t - T)) ∈ Icc a b :=
    ⟨le_min hab (le_max_left _ _), min_le_left _ _⟩
  rcases le_total r a with hra | har
  · rw [max_eq_left (hr.1.trans hra), min_eq_right hab]
    exact hm r ⟨(sub_le_sub_right (hab.trans ht.1) T).trans hr.1, hra.trans hab⟩
  rcases le_total r b with hrb | hbr
  · exact (hv hclip ⟨har, hrb⟩ ((min_le_right _ _).trans (max_le har hr.1))).trans
      (lower r ⟨har, hrb⟩)
  · have hle := hv hclip ⟨hab, le_rfl⟩ (min_le_left _ _)
    rw [hvb] at hle
    exact hle.trans (hy r ⟨hbr, hr.2.trans ht.2⟩)

variable (h : Window a b d T β σ c y W v V F)
include h

private theorem restrict {s t : ℝ} (has : a ≤ s) (hst : s ≤ t) (htd : t ≤ d)
    (force : ∀ᵐ r : ℝ, r ∈ Ioo s t → ∃ w u : ℝ, HasDerivAt W w r ∧ HasDerivAt V u r ∧
      w + c * W r ≤ u + c * V r) : Pair s t β σ c y W v V := by
  have hu : uIcc s t ⊆ uIcc a d := by
    rw [uIcc_of_le hst, uIcc_of_le (has.trans (hst.trans htd))]
    exact Icc_subset_Icc has htd
  have hi : Ioo s t ⊆ Ioo a d := Ioo_subset_Ioo has htd
  exact ⟨h.cy.mono (Icc_subset_Icc has htd), h.cv.mono (Icc_subset_Icc has htd),
    h.acW.mono hu, h.acV.mono hu, fun r hr => h.pos r (hi hr),
    fun r hr => h.dy r (hi hr), fun r hr => h.dv r (hi hr), force⟩

/-- The common lower bound suffices for the whole first phase. -/
theorem first_pair (hab : a ≤ b) (hbd : b ≤ d) (hc : 0 ≤ c) (hf : Antitone F)
    (hm : ∀ r ∈ Icc (a - T) b, v a ≤ y r) : Pair a b β σ c y W v V := by
  apply h.restrict le_rfl hab hbd
  filter_upwards [h.actual, h.before] with t hw hu ht
  obtain ⟨w, r, hdw, hr, he⟩ := hw ⟨ht.1, ht.2.trans_le hbd⟩
  obtain ⟨u, hdu, he'⟩ := hu ht
  have hl := hm r ⟨(sub_le_sub_right ht.1.le T).trans hr.1, hr.2.trans ht.2.le⟩
  exact ⟨w, u, hdw, hdu, he.trans ((mul_le_mul_of_nonneg_left (hf hl) hc).trans_eq he'.symm)⟩

/-- Backward comparison supplies the sharper input bound after the crossing. -/
theorem second_pair (hab : a ≤ b) (hbd : b ≤ d) (hc : 0 ≤ c) (hf : Antitone F)
    (hv : MonotoneOn v (Icc a b)) (hm : ∀ r ∈ Icc (a - T) b, v a ≤ y r)
    (hvb : v b = 0) (hy : ∀ r ∈ Icc b d, 0 ≤ y r) (lower : ∀ r ∈ Icc a b, v r ≤ y r) :
    Pair b d β σ c y W v V := by
  apply h.restrict hab hbd le_rfl
  filter_upwards [h.actual, h.after] with t hw hu ht
  obtain ⟨w, r, hdw, hr, he⟩ := hw ⟨hab.trans_lt ht.1, ht.2⟩
  obtain ⟨u, hdu, he'⟩ := hu ht
  have hl := sample_floor hab hv hm hvb hy lower (Ioo_subset_Icc_self ht) hr
  exact ⟨w, u, hdw, hdu, he.trans ((mul_le_mul_of_nonneg_left (hf hl) hc).trans_eq he'.symm)⟩

/-- Two-sided excursion comparison with lower bound v(a). The forward
interval may be a singleton, and the first phase may be longer than T. -/
theorem compare (hab : a < b) (hbd : b ≤ d) (hT : 0 ≤ T) (hc : 0 ≤ c)
    (hf : Antitone F) (hv : MonotoneOn v (Icc a b))
    (hm : ∀ r ∈ Icc (a - T) b, v a ≤ y r) (hyb : y b = 0) (hvb : v b = 0)
    (hy : ∀ r ∈ Icc b d, 0 ≤ y r) :
    (∀ t ∈ Icc a b, v t ≤ y t) ∧ ∀ t ∈ Icc b d, y t ≤ v t ∧ W t ≤ V t := by
  have hb := hyb.trans hvb.symm
  obtain ⟨lower, hw⟩ := (h.first_pair hab.le hbd hc hf hm).backward hab
    (hm a ⟨sub_le_self _ hT, hab.le⟩) hb
  exact ⟨lower, (h.second_pair hab.le hbd hc hf hv hm hvb hy lower).forward hb.le hw⟩

/-- Strict initial separation survives until the zero, forces a strict
filter gap there, and yields strict upper bounds throughout (b,d]. -/
theorem compare_lt (hab : a < b) (hbd : b ≤ d) (hc : 0 ≤ c)
    (hf : Antitone F) (hv : MonotoneOn v (Icc a b))
    (hm : ∀ r ∈ Icc (a - T) b, v a ≤ y r) (ha : v a < y a)
    (hyb : y b = 0) (hvb : v b = 0) (hy : ∀ r ∈ Icc b d, 0 ≤ y r) :
    (∀ t ∈ Ico a b, v t < y t) ∧ W b < V b ∧
      ∀ t ∈ Ioc b d, y t < v t ∧ W t < V t := by
  have hb := hyb.trans hvb.symm
  obtain ⟨strict, hw⟩ := (h.first_pair hab.le hbd hc hf hm).backward_lt hab ha hb
  have lower : ∀ r ∈ Icc a b, v r ≤ y r := by
    intro r hr
    rcases hr.2.eq_or_lt with rfl | hrb
    · exact hb.ge
    · exact (strict r ⟨hr.1, hrb⟩).le
  exact ⟨strict, hw, (h.second_pair hab.le hbd hc hf hv hm hvb hy lower).forward_lt hb.le hw⟩

end Window
end SDM.Excursion
end
end

-- CompleteSign
section
/-!
# Signs and last zeros on bounded complete trajectories

A filter forced with one sign over the entire past has the same sign at
the terminal time. Two applications of this fact yield an earlier point
of opposite sign for each nonzero state. Compactness then gives the last
zero, without assumptions on how often zero is attained.
-/

noncomputable section
open Set Real Filter MeasureTheory
open scoped Topology
namespace SDM.Excursion

/-- A complete trajectory. Only the sign of the filter input is needed
when the entire observation window lies on one side of zero. -/
structure Complete (T β σ c : ℝ) (y W : ℝ → ℝ) : Prop where
  hβ : 0 < β
  hc : 0 < c
  cy : Continuous y
  cW : Continuous W
  acW : ∀ a b : ℝ, a ≤ b → AbsolutelyContinuousOnInterval W a b
  bounded : ∃ M : ℝ, ∀ t : ℝ, |y t| ≤ M ∧ |W t| ≤ M
  pos : ∀ t : ℝ, 0 < 1 + σ * y t
  dy : ∀ t : ℝ, HasDerivAt y (-β * y t + W t * (1 + σ * y t)) t
  force : ∀ᵐ t : ℝ, ∃ w : ℝ, HasDerivAt W w t ∧
    ((∀ r ∈ Icc (t - T) t, 0 ≤ y r) → w + c * W t ≤ 0) ∧
    ((∀ r ∈ Icc (t - T) t, y r ≤ 0) → 0 ≤ w + c * W t)

namespace Complete

/-- The contribution from a bounded initial value vanishes as the
starting time tends to minus infinity. -/
theorem past_filter {f : ℝ → ℝ} {k M t : ℝ} (hk : 0 < k) (hm : ∀ s, f s ≤ M)
    (hac : ∀ s ≤ t, AbsolutelyContinuousOnInterval f s t)
    (hd : ∀ᵐ r : ℝ, r < t → ∃ w : ℝ, HasDerivAt f w r ∧ w + k * f r ≤ 0) :
    f t ≤ 0 := by
  let F (r : ℝ) := exp (k * r) * f r
  have hlim : Tendsto (fun s : ℝ => exp (k * s) * M) atBot (𝓝 0) := by
    simpa using (tendsto_exp_atBot.comp (tendsto_id.const_mul_atBot hk)).mul_const M
  suffices h : F t ≤ 0 from nonpos_of_mul_nonpos_right h (exp_pos _)
  apply ge_of_tendsto hlim
  filter_upwards [eventually_le_atBot t] with s hs
  refine le_trans (b := F s) ?_ (mul_le_mul_of_nonneg_left (hm s) (exp_pos _).le)
  have he : AbsolutelyContinuousOnInterval (fun r => exp (k * r)) s t :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have ha : AbsolutelyContinuousOnInterval F s t := he.fun_mul (hac s hs)
  rw [← sub_nonpos, ← ha.integral_deriv_eq_sub, intervalIntegral.integral_of_le hs,
    integral_Ioc_eq_integral_Ioo]
  apply integral_nonpos_of_ae
  apply (ae_restrict_iff' measurableSet_Ioo).mpr
  filter_upwards [hd] with r hr hrt
  obtain ⟨w, hw, hle⟩ := hr hrt.2
  have hl : HasDerivAt (fun r => k * r) k r := by
    simpa using (hasDerivAt_id' r).const_mul k
  unfold F
  rw [(hl.exp.fun_mul hw).deriv]
  change _ ≤ (0 : ℝ)
  linarith only [mul_nonpos_of_nonneg_of_nonpos (exp_pos (k * r)).le hle]

variable {T β σ c : ℝ} {y W : ℝ → ℝ} (h : Complete T β σ c y W)
include h

/-- Reversing both state signs changes the coefficient σ to its negative. -/
theorem flip : Complete T β (-σ) c (fun t => -y t) (fun t => -W t) := by
  refine ⟨h.hβ, h.hc, h.cy.fun_neg, h.cW.fun_neg, fun a b hab => (h.acW a b hab).fun_neg,
    ?_, ?_, ?_, ?_⟩
  · obtain ⟨M, hm⟩ := h.bounded
    exact ⟨M, fun t => by simpa only [abs_neg] using hm t⟩
  · intro t
    simpa only [neg_mul_neg] using h.pos t
  · intro t
    convert (h.dy t).fun_neg using 1 <;> try rfl
    ring
  · filter_upwards [h.force] with t ht
    obtain ⟨w, hw, hu, hl⟩ := ht
    refine ⟨-w, hw.fun_neg, ?_, ?_⟩
    · intro hp
      simpa only [mul_neg, ← neg_add, neg_nonpos] using
        hl (fun r hr => neg_nonneg.mp (hp r hr))
    · intro hp
      simpa only [mul_neg, ← neg_add, neg_nonneg] using
        hu (fun r hr => neg_nonpos.mp (hp r hr))

/-- Nonnegative states throughout the past force a nonpositive filter. -/
theorem filter_nonpos {t : ℝ} (hp : ∀ s ≤ t, 0 ≤ y s) : W t ≤ 0 := by
  obtain ⟨M, hm⟩ := h.bounded
  apply past_filter h.hc (fun s => (le_abs_self _).trans (hm s).2) (fun s hs => h.acW s t hs)
  filter_upwards [h.force] with r hr hrt
  obtain ⟨w, hw, hu, _⟩ := hr
  exact ⟨w, hw, hu (fun x hx => hp x (hx.2.trans hrt.le))⟩

/-- No positive value can have an entirely nonnegative past. -/
theorem nonpos_of_past {t : ℝ} (hp : ∀ s ≤ t, 0 ≤ y s) : y t ≤ 0 := by
  have hy : ContDiff ℝ 1 y := by
    apply contDiff_one_iff_deriv.mpr
    refine ⟨fun r => (h.dy r).differentiableAt, ?_⟩
    rw [show deriv y = fun r => -β * y r + W r * (1 + σ * y r) from
      funext fun r => (h.dy r).deriv]
    exact (continuous_const.mul h.cy).add (h.cW.mul
      (continuous_const.add (continuous_const.mul h.cy)))
  obtain ⟨M, hm⟩ := h.bounded
  apply past_filter h.hβ (fun s => (le_abs_self _).trans (hm s).1)
    (fun _ _ => hy.contDiffOn.absolutelyContinuousOnInterval)
  apply Eventually.of_forall
  intro r hr
  have hw := h.filter_nonpos (t := r) fun s hs => hp s (hs.trans hr.le)
  refine ⟨_, h.dy r, ?_⟩
  linarith only [mul_nonpos_of_nonpos_of_nonneg hw (h.pos r).le]

theorem nonneg_of_past {t : ℝ} (hp : ∀ s ≤ t, y s ≤ 0) : 0 ≤ y t :=
  neg_nonpos.mp (h.flip.nonpos_of_past (t := t) (fun s hs => neg_nonneg.mpr (hp s hs)))

theorem neg_of_pos {t : ℝ} (ht : 0 < y t) : ∃ s < t, y s < 0 := by
  by_contra! ho
  apply ht.not_ge
  apply h.nonpos_of_past
  intro s hs
  rcases hs.eq_or_lt with rfl | hst
  · exact ht.le
  · exact ho s hst

theorem pos_of_neg {t : ℝ} (ht : y t < 0) : ∃ s < t, 0 < y s := by
  obtain ⟨s, hs, hy⟩ := h.flip.neg_of_pos (t := t) (neg_pos.mpr ht)
  exact ⟨s, hs, neg_neg_iff_pos.mp hy⟩

theorem exists_neg_iff_pos : (∃ t : ℝ, y t < 0) ↔ ∃ t : ℝ, 0 < y t := by
  constructor
  · rintro ⟨t, ht⟩
    obtain ⟨s, _, hs⟩ := h.pos_of_neg ht
    exact ⟨s, hs⟩
  · rintro ⟨t, ht⟩
    obtain ⟨s, _, hs⟩ := h.neg_of_pos ht
    exact ⟨s, hs⟩

/-- A positive point has a finite last zero and strict positivity from
that zero onward up to the point. No isolation of zeros is assumed. -/
theorem last_pos {t : ℝ} (ht : 0 < y t) :
    ∃ b < t, y b = 0 ∧ (∀ r ∈ Icc b t, 0 ≤ y r) ∧ ∀ r ∈ Ioc b t, 0 < y r := by
  obtain ⟨s, hst, hs⟩ := h.neg_of_pos ht
  let A := Icc s t ∩ y ⁻¹' ({0} : Set ℝ)
  have hc : IsCompact A := isCompact_Icc.inter_right (isClosed_singleton.preimage h.cy)
  have hn : A.Nonempty := by
    obtain ⟨r, hr, hz⟩ := intermediate_value_Icc hst.le h.cy.continuousOn
      (show (0 : ℝ) ∈ Icc (y s) (y t) from ⟨hs.le, ht.le⟩)
    exact ⟨r, hr, hz⟩
  obtain ⟨b, hb, hmax⟩ := hc.exists_isMaxOn hn continuousOn_id
  have hz : y b = 0 := hb.2
  have hbt : b < t := hb.1.2.lt_of_ne (by rintro rfl; exact ht.ne' hz)
  have strict : ∀ r ∈ Ioc b t, 0 < y r := by
    intro r hr
    by_contra! hr'
    obtain ⟨x, hx, hx0⟩ := intermediate_value_Icc hr.2 h.cy.continuousOn
      (show (0 : ℝ) ∈ Icc (y r) (y t) from ⟨hr', ht.le⟩)
    have hxb : x ≤ b := hmax (show x ∈ A from
      ⟨⟨hb.1.1.trans (hr.1.le.trans hx.1), hx.2⟩, hx0⟩)
    exact hr.1.not_ge (hx.1.trans hxb)
  refine ⟨b, hbt, hz, ?_, strict⟩
  intro r hr
  rcases hr.1.eq_or_lt with rfl | hbr
  · exact hz.ge
  · exact (strict r ⟨hbr, hr.2⟩).le

/-- The negative excursion statement follows by reversing both signs. -/
theorem last_neg {t : ℝ} (ht : y t < 0) :
    ∃ b < t, y b = 0 ∧ (∀ r ∈ Icc b t, y r ≤ 0) ∧ ∀ r ∈ Ioc b t, y r < 0 := by
  obtain ⟨b, hb, hz, hn, hs⟩ := h.flip.last_pos (t := t) (neg_pos.mpr ht)
  exact ⟨b, hb, neg_eq_zero.mp hz, fun r hr => neg_nonneg.mp (hn r hr),
    fun r hr => neg_pos.mp (hs r hr)⟩

/-- A completely stationary glucose coordinate forces the filter to vanish. -/
theorem filter_zero (hy : ∀ t : ℝ, y t = 0) : ∀ t : ℝ, W t = 0 := by
  intro t
  have hd : HasDerivAt y 0 t := by
    rw [show y = fun _ => 0 from funext hy]
    exact hasDerivAt_const t 0
  simpa only [hy t, mul_zero, add_zero, mul_one, zero_add] using (h.dy t).unique hd

/-- Every nontrivial complete trajectory attains both signs in glucose. -/
theorem both_signs (hne : ∃ t : ℝ, y t ≠ 0 ∨ W t ≠ 0) :
    (∃ t : ℝ, 0 < y t) ∧ ∃ s : ℝ, y s < 0 := by
  have hny : ∃ t : ℝ, y t ≠ 0 := by
    by_contra! hy
    obtain ⟨t, ht | ht⟩ := hne
    · exact ht (hy t)
    · exact ht (h.filter_zero hy t)
  obtain ⟨t, ht⟩ := hny
  rcases ne_iff_lt_or_gt.mp ht with ht | ht
  · exact ⟨h.exists_neg_iff_pos.mp ⟨t, ht⟩, t, ht⟩
  · exact ⟨⟨t, ht⟩, h.exists_neg_iff_pos.mpr ⟨t, ht⟩⟩

end Complete
end SDM.Excursion
end
end

-- PeakCriterion
section
/-! ## A signed peak criterion at unit linear gain

In the scaled clock q is relative glucose, Z is the negative insulin
deviation after rescaling. If x is a bound of opposite sign then
y = -q/x starts from the lower bound -1. The comparison trajectory is
anchored at the same zero as the actual excursion. -/
noncomputable section
open Real Set MeasureTheory Filter
namespace SDM.Excursion

variable {ρ κ x β T : ℝ} {M J q Z : ℝ → ℝ}

def tilted (κ : ℝ) (M : ℝ → ℝ) (x : ℝ) := (1 + κ * x) * M x

/-- The strict curvature is needed only on the open amplitude interval. -/
structure Curved (ρ κ : ℝ) (M : ℝ → ℝ) : Prop where
  radius : 0 < ρ
  positive : ∀ x ∈ Icc (-ρ) ρ, 0 < 1 + κ * x
  unit : M 0 = 1
  first : HasDerivAt M (-κ) 0
  cont : ContinuousOn (tilted κ M) (Icc (-ρ) ρ)
  diff : ∀ x ∈ Ioo (-ρ) ρ, DifferentiableAt ℝ (tilted κ M) x
  cont' : ContinuousOn (deriv (tilted κ M)) (Icc (-ρ) ρ)
  curve : ∀ x ∈ Ioo (-ρ) ρ, deriv (deriv (tilted κ M)) x < 0

theorem Curved.gain (h : Curved ρ κ M) (hx : x ∈ Icc (-ρ) ρ) (hne : x ≠ 0) :
    (1 + κ * x) * M x < 1 := by
  let f := tilted κ M
  have df : deriv f 0 = 0 := by
    have der : HasDerivAt (fun t : ℝ => 1 + κ * t) κ 0 := by
      simpa using ((hasDerivAt_id' (0 : ℝ)).const_mul κ).const_add 1
    have he : HasDerivAt f (κ * M 0 + (1 + κ * 0) * -κ) 0 := der.fun_mul h.first
    simpa [h.unit] using he.deriv
  have hf : f 0 = 1 := by simp [f, tilted, h.unit]
  have ho : (0 : ℝ) ∈ Icc (-ρ) ρ := ⟨neg_nonpos.mpr h.radius.le, h.radius.le⟩
  have anti : StrictAntiOn (deriv f) (Icc (-ρ) ρ) :=
    strictAntiOn_of_deriv_neg (convex_Icc _ _) h.cont' (by rw [interior_Icc]; exact h.curve)
  change f x < 1
  rcases lt_or_gt_of_ne hne with hn | hp
  · obtain ⟨u, hu, hd⟩ := exists_hasDerivAt_eq_slope f (deriv f) hn
      (h.cont.mono (Icc_subset_Icc hx.1 ho.2))
      (fun r hr => (h.diff r ⟨hx.1.trans_lt hr.1, hr.2.trans_le ho.2⟩).hasDerivAt)
    have ht := anti ⟨hx.1.trans hu.1.le, hu.2.le.trans ho.2⟩ ho hu.2
    rw [df, hd, hf] at ht
    exact sub_pos.mp ((div_pos_iff_of_pos_right (sub_pos.mpr hn)).mp ht)
  · obtain ⟨u, hu, hd⟩ := exists_hasDerivAt_eq_slope f (deriv f) hp
      (h.cont.mono (Icc_subset_Icc ho.1 hx.2))
      (fun r hr => (h.diff r ⟨ho.1.trans_lt hr.1, hr.2.trans_le hx.2⟩).hasDerivAt)
    have ht := anti ho ⟨ho.1.trans hu.1.le, hu.2.le.trans hx.2⟩ hu.1
    rw [df, hd, hf] at ht
    rw [div_lt_iff₀ (sub_pos.mpr hp), zero_mul] at ht
    exact sub_neg.mp ht

/-- Hitting both signs would force opposite strict inequalities on
the very same product. Neither extremum needs to be attained. -/
theorem Curved.incompatible (h : Curved ρ κ M) {l u : ℝ}
    (hl : l ∈ Icc (-ρ) ρ) (hu : u ∈ Icc (-ρ) ρ)
    (hn : l < 0) (hp : 0 < u) (up : u ≤ -l * M l) (down : -u * M u ≤ l) :
    False := by
  have a : (1 + κ * l) * u < -l := by
    refine (mul_le_mul_of_nonneg_left up (h.positive l hl).le).trans_lt ?_
    rw [mul_left_comm]
    exact (mul_lt_mul_of_pos_left (h.gain hl hn.ne) (neg_pos.mpr hn)).trans_eq (mul_one _)
  have b : -l * (1 + κ * u) < u := by
    have h' : -l ≤ u * M u := by linarith
    refine (mul_le_mul_of_nonneg_right h' (h.positive u hu).le).trans_lt ?_
    rw [mul_assoc, mul_comm (M u)]
    exact (mul_lt_mul_of_pos_left (h.gain hu hp.ne') hp).trans_eq (mul_one _)
  linarith


/-- The inclusion in units of one insulin clearance time. -/
structure Entire (β T : ℝ) (J q Z : ℝ → ℝ) : Prop where
  hβ : 0 < β
  hT : 0 ≤ T
  mono : Monotone J
  root : J 0 = 0
  cq : Continuous q
  cZ : Continuous Z
  acZ : ∀ a b : ℝ, a ≤ b → AbsolutelyContinuousOnInterval Z a b
  bounded : ∃ K : ℝ, ∀ t : ℝ, |q t| ≤ K ∧ |Z t| ≤ K
  pos : ∀ t, 0 < 1 + q t
  dy : ∀ t, HasDerivAt q (-β * q t + Z t * (1 + q t)) t
  force : ∀ᵐ t : ℝ, ∃ r ∈ Icc (t - T) t, HasDerivAt Z (-J (q r) - Z t) t

def source (J : ℝ → ℝ) (x v : ℝ) := J (-x * v) / x

theorem source_antitone (hj : Monotone J) (hx : x ≠ 0) :
    Antitone (source J x) := by
  intro a b hab
  unfold source
  rcases lt_or_gt_of_ne hx with hn | hp
  · rw [div_eq_mul_inv, div_eq_mul_inv]
    exact mul_le_mul_of_nonpos_right (hj (mul_le_mul_of_nonneg_left hab (neg_nonneg.mpr hn.le)))
      (inv_nonpos.mpr hn.le)
  · exact div_le_div_of_nonneg_right (hj (mul_le_mul_of_nonpos_left hab (neg_nonpos.mpr hp.le))) hp.le

/-- A reference profile, with the origin of time chosen so that its
first upward zero is b. Its own forcing uses no information from the
trajectory to be bounded. -/
structure Profile (β T x b : ℝ) (J M : ℝ → ℝ) (a : ℝ) (v V : ℝ → ℝ) : Prop where
  ab : a < b
  cv : ContinuousOn v (Ici a)
  acV : ∀ d : ℝ, a ≤ d → AbsolutelyContinuousOnInterval V a d
  pos : ∀ t, a < t → 0 < 1 + -x * v t
  dv : ∀ t, a < t → HasDerivAt v (-β * v t + V t * (1 + -x * v t)) t
  before : ∀ t ∈ Ioo a b, HasDerivAt V (source J x (v a) - V t) t
  after : ∀ t, b < t →
    HasDerivAt V (source J x (v (min b (max a (t - T)))) - V t) t
  inc : MonotoneOn v (Icc a b)
  start : v a = -1
  cross : v b = 0
  peak : ∀ t, b ≤ t → v t ≤ M x

def Profiles (ρ β T : ℝ) (J M : ℝ → ℝ) : Prop :=
  ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 → ∀ b : ℝ, ∃ a v V, Profile β T x b J M a v V

theorem Entire.compare (h : Entire β T J q Z) (hx : x ≠ 0)
    {a b d : ℝ} {v V : ℝ → ℝ} (p : Profile β T x b J M a v V)
    (hbd : b ≤ d) (hm : ∀ t, -1 ≤ -q t / x) (hb : q b = 0)
    (hy : ∀ t ∈ Icc b d, 0 ≤ -q t / x) :
    -q d / x ≤ M x := by
  let y (t : ℝ) := -q t / x
  let W (t : ℝ) := -Z t / x
  have had := p.ab.le.trans hbd
  have wh : Window a b d T β (-x) 1 y W v V (source J x) := by
    refine ⟨(h.cq.neg.div_const x).continuousOn, p.cv.mono Icc_subset_Ici_self, ?_,
      p.acV d had, fun t ht => p.pos t ht.1, ?_, fun t ht => p.dv t ht.1, ?_, ?_, ?_⟩
    · have eq : W = fun t => (-x⁻¹) * Z t := by
        funext t
        dsimp [W]
        rw [div_eq_mul_inv]
        ring
      rw [eq]
      exact (h.acZ a d had).const_mul _
    · intro t _
      refine ((h.dy t).neg.div_const x).congr_deriv ?_
      dsimp [W,y]
      field_simp
      ring
    · filter_upwards [h.force] with t ht _
      obtain ⟨r, hr, hv⟩ := ht
      refine ⟨_, r, hv.neg.div_const x, hr, le_of_eq ?_⟩
      dsimp [W,y,source]
      rw [show -x * (-q r / x) = q r by field_simp]
      ring
    · apply Eventually.of_forall
      intro t ht
      exact ⟨_, p.before t ht, by ring⟩
    · apply Eventually.of_forall
      intro t ht
      exact ⟨_, p.after t ht.1, by ring⟩
  have he := wh.compare p.ab hbd h.hT zero_le_one (source_antitone h.mono hx) p.inc
    (fun r _ => p.start.le.trans (hm r)) (by simp [y, hb]) p.cross hy
  exact (he.2 d ⟨hbd,le_rfl⟩).1.trans (p.peak d hbd)


theorem Entire.complete (h : Entire β T J q Z) : Complete T β 1 1 q Z := by
  refine ⟨h.hβ, one_pos, h.cq, h.cZ, h.acZ, h.bounded,
    fun t => by simpa using h.pos t, fun t => by simpa using h.dy t, ?_⟩
  filter_upwards [h.force] with t ht
  obtain ⟨r, hr, hd⟩ := ht
  refine ⟨_, hd, ?_, ?_⟩
  · intro hv
    linarith only [h.root, h.mono (hv r hr)]
  · intro hv
    linarith only [h.root, h.mono (hv r hr)]

theorem Entire.upper (h : Entire β T J q Z) (profiles : Profiles ρ β T J M)
    (hx : x ∈ Icc (-ρ) ρ) (hn : x < 0) (hm : ∀ t, x ≤ q t)
    {t : ℝ} (ht : 0 < q t) : q t ≤ -x * M x := by
  obtain ⟨b, hb, hz, hp, _⟩ := h.complete.last_pos ht
  obtain ⟨a, v, V, p⟩ := profiles x hx hn.ne b
  have h1 : ∀ s, -1 ≤ -q s / x := by
    intro s
    rw [le_div_iff_of_neg hn]
    linarith only [hm s]
  have h2 : ∀ s ∈ Icc b t, 0 ≤ -q s / x :=
    fun s hs => div_nonneg_of_nonpos (neg_nonpos.mpr (hp s hs)) hn.le
  have h3 := (div_le_iff_of_neg hn).mp (h.compare hn.ne p hb.le h1 hz h2)
  linarith only [h3]

theorem Entire.lower (h : Entire β T J q Z) (profiles : Profiles ρ β T J M)
    (hx : x ∈ Icc (-ρ) ρ) (hn : 0 < x) (hm : ∀ t, q t ≤ x)
    {t : ℝ} (ht : q t < 0) : -x * M x ≤ q t := by
  obtain ⟨b, hb, hz, hp, _⟩ := h.complete.last_neg ht
  obtain ⟨a, v, V, p⟩ := profiles x hx hn.ne' b
  have h1 : ∀ s, -1 ≤ -q s / x := by
    intro s
    rw [le_div_iff₀ hn]
    linarith only [hm s]
  have h2 : ∀ s ∈ Icc b t, 0 ≤ -q s / x :=
    fun s hs => div_nonneg (neg_nonneg.mpr (hp s hs)) hn.le
  have h3 := (div_le_iff₀ hn).mp (h.compare hn.ne' p hb.le h1 hz h2)
  linarith only [h3]

/-- The critical gain at amplitude zero is allowed to equal one.
The bound on the whole trajectory and the profile estimates are
hypotheses, independent of any asymptotic conclusion. -/
theorem Entire.rigid (h : Entire β T J q Z) (cap : ∀ t, |q t| ≤ ρ)
    (profiles : Profiles ρ β T J M) (curve : Curved ρ κ M) :
    ∀ t, q t = 0 ∧ Z t = 0 := by
  by_contra hb
  have hnz : ∃ t, q t ≠ 0 ∨ Z t ≠ 0 := by
    by_contra! he
    exact hb he
  obtain ⟨⟨p, hp⟩, ⟨n, hn⟩⟩ := h.complete.both_signs hnz
  let u := sSup (range q)
  let l := sInf (range q)
  have lo : ∀ z ∈ range q, -ρ ≤ z := by
    rintro _ ⟨s,rfl⟩
    exact (abs_le.mp (cap s)).1
  have hi : ∀ z ∈ range q, z ≤ ρ := by
    rintro _ ⟨s,rfl⟩
    exact (abs_le.mp (cap s)).2
  have hL : ∀ s, l ≤ q s := fun s => csInf_le ⟨-ρ,lo⟩ (mem_range_self s)
  have hU : ∀ s, q s ≤ u := fun s => le_csSup ⟨ρ,hi⟩ (mem_range_self s)
  have hneg := (hL n).trans_lt hn
  have hpos := hp.trans_le (hU p)
  have hle := hneg.le.trans hpos.le
  have lu : l ∈ Icc (-ρ) ρ :=
    ⟨le_csInf (range_nonempty q) lo, hle.trans (csSup_le (range_nonempty q) hi)⟩
  have uu : u ∈ Icc (-ρ) ρ := ⟨lu.1.trans hle, csSup_le (range_nonempty q) hi⟩
  apply curve.incompatible lu uu hneg hpos
  · apply csSup_le (range_nonempty q)
    rintro _ ⟨s,rfl⟩
    rcases lt_or_ge 0 (q s) with hs|hs
    · exact h.upper profiles lu hneg hL hs
    · exact hs.trans (hp.le.trans (h.upper profiles lu hneg hL hp))
  · apply le_csInf (range_nonempty q)
    rintro _ ⟨s,rfl⟩
    rcases lt_or_ge (q s) 0 with hs|hs
    · exact h.lower profiles uu hpos hU hs
    · exact (h.lower profiles uu hpos hU hn).trans (hn.le.trans hs)

end SDM.Excursion
end
end

-- Segment
section
/-!
# Equations on a finite interval

Only interior points are needed. The observation in the filter equation
may precede the left endpoint of the interval by up to T.
-/

noncomputable section
open Set MeasureTheory
namespace SDM.Excursion

structure Segment (β T : ℝ) (J q Z : ℝ → ℝ) (a b : ℝ) : Prop where
  acZ : AbsolutelyContinuousOnInterval Z a b
  dy : ∀ t ∈ Ioo a b, HasDerivAt q (-β * q t + Z t * (1 + q t)) t
  force : ∀ᵐ t : ℝ, t ∈ Ioo a b → ∃ r ∈ Icc (t - T) t, HasDerivAt Z (-J (q r) - Z t) t

end SDM.Excursion
end
end

-- ShortProfiles
section
/-! ## Finite lookback for the one-excursion test -/
noncomputable section
open Set
namespace SDM.Excursion

def ShortProfiles (ρ β T : ℝ) (J M : ℝ → ℝ) : Prop :=
  ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 → ∀ b : ℝ,
    ∃ a v V, b - T ≤ a ∧ Profile β T x b J M a v V

theorem ShortProfiles.profiles {ρ β T : ℝ} {J M : ℝ → ℝ}
    (h : ShortProfiles ρ β T J M) : Profiles ρ β T J M := by
  intro x hx hn b
  obtain ⟨a, v, V, _, hp⟩ := h x hx hn b
  exact ⟨a, v, V, hp⟩

/-- Interior equations are available on every forward time interval. -/
structure Path (β T : ℝ) (J q Z : ℝ → ℝ) : Prop where
  cq : ContinuousOn q (Ici 0)
  seg : ∀ a b, 0 ≤ a → a ≤ b → Segment β T J q Z a b

end SDM.Excursion
end
end

-- ShiftCompact
section
/-! ## Compactness of time translations on the real line -/
noncomputable section
open Real Set MeasureTheory Filter
open scoped Topology NNReal
namespace SDM.Excursion

private theorem path_compact (K : ℝ≥0) (l u : ℝ) :
    IsCompact {f : C(ℝ, ℝ) | LipschitzWith K f ∧ ∀ t, f t ∈ Icc l u} := by
  let A := {f : C(ℝ, ℝ) | LipschitzWith K f ∧ ∀ t, f t ∈ Icc l u}
  have eq : ContinuousMap.toFun '' A =
      (univ.pi fun _ : ℝ => Icc l u) ∩ {f : ℝ → ℝ | LipschitzWith K f} := by
    ext f
    constructor
    · rintro ⟨g,hg,rfl⟩
      exact ⟨fun t _ => hg.2 t,hg.1⟩
    · rintro ⟨hg, hl⟩
      change LipschitzWith K f at hl
      exact ⟨⟨f,hl.continuous⟩, ⟨hl,fun t => hg t trivial⟩,rfl⟩
  apply ArzelaAscoli.isCompact_of_equicontinuous
  · rw [eq]
    exact (isCompact_univ_pi fun _ => isCompact_Icc).inter_right
      (isClosed_setOfPred_lipschitzWith K)
  · exact (LipschitzWith.uniformEquicontinuous (fun f : A => (f.1 : ℝ → ℝ)) K
      (fun f => f.2.1)).equicontinuous

theorem extract_paths {K : ℝ≥0} {l u : ℝ} (f : ℕ → ℝ → ℝ)
    (lip : ∀ n, LipschitzWith K (f n)) (bnd : ∀ n t, f n t ∈ Icc l u) :
    ∃ g : ℝ → ℝ, LipschitzWith K g ∧ (∀ t, g t ∈ Icc l u) ∧
      ∃ φ : ℕ → ℕ, StrictMono φ ∧
        ∀ a b : ℝ, TendstoUniformlyOn (fun n => f (φ n)) g atTop (Icc a b) := by
  let F (n : ℕ) : C(ℝ, ℝ) := ⟨f n,(lip n).continuous⟩
  obtain ⟨g,hg,φ,hφ,lim⟩ := (path_compact K l u).tendsto_subseq
    (x := F) (fun n => ⟨lip n, bnd n⟩)
  exact ⟨g,hg.1,hg.2,φ,hφ,fun a b =>
    ContinuousMap.tendsto_iff_forall_isCompact_tendstoUniformlyOn.mp lim _ isCompact_Icc⟩


variable {K : ℝ≥0} {β T l B τ a b : ℝ} {q Z J : ℝ → ℝ}

/-- A trajectory after an initial transient. No differentiability
or bounds are assumed on the discarded history at negative times. -/
structure Forward (β T l B : ℝ) (J : ℝ → ℝ) (K : ℝ≥0) (q Z : ℝ → ℝ) : Prop where
  lipQ : LipschitzOnWith K q (Ici 0)
  lipZ : LipschitzOnWith K Z (Ici 0)
  bq : ∀ t, 0 ≤ t → q t ∈ Icc l B
  bz : ∀ t, 0 ≤ t → Z t ∈ Icc (-B) B
  seg : ∀ a b : ℝ, 0 ≤ a → a ≤ b → Segment β T J q Z a b

def shifted (q : ℝ → ℝ) (τ : ℝ) (s : ℝ) := q (max 0 (s + τ))

theorem lip_shifted (hq : LipschitzOnWith K q (Ici 0)) (τ : ℝ) :
    LipschitzWith K (shifted q τ) := by
  have ha : LipschitzWith 1 (fun s : ℝ => s + τ) := by
    refine LipschitzWith.of_dist_le_mul ?_
    intro x y
    simp [Real.dist_eq]
  intro x y
  apply (hq (show max 0 (x + τ) ∈ Ici 0 from mem_Ici.mpr (le_max_left _ _))
    (show max 0 (y + τ) ∈ Ici 0 from mem_Ici.mpr (le_max_left _ _))).trans
  have hm := (ha.const_max 0) x y
  simp only [ENNReal.coe_one, one_mul] at hm
  exact mul_le_mul_of_nonneg_left hm (by positivity)

theorem shifted_deriv {v t : ℝ} (hd : HasDerivAt q v (t + τ)) (ht : 0 < t + τ) :
    HasDerivAt (shifted q τ) v t := by
  apply (hd.comp_add_const t τ).congr_of_eventuallyEq
  filter_upwards [((continuous_id.add continuous_const).continuousAt
    (isOpen_Ioi.mem_nhds ht))] with s hs
  exact congrArg q (max_eq_right (le_of_lt hs))

theorem Forward.shift_segment (f : Forward β T l B J K q Z) (ht : 0 ≤ T) (hab : a ≤ b)
    (ha : T ≤ a + τ) : Segment β T J (shifted q τ) (shifted Z τ) a b := by
  have hh := f.seg (a + τ) (b + τ) (ht.trans ha) (add_le_add_left hab τ)
  refine ⟨(lip_shifted f.lipZ τ).lipschitzOnWith.absolutelyContinuousOnInterval, ?_, ?_⟩
  · intro t h
    have h0 : 0 < t + τ := by linarith [h.1]
    have hd := hh.dy (t + τ) ⟨by linarith [h.1], by linarith [h.2]⟩
    apply (shifted_deriv hd h0).congr_deriv
    simp only [shifted,max_eq_right h0.le]
  · filter_upwards [(measurePreserving_add_right volume τ).quasiMeasurePreserving.ae hh.force]
      with t hi h
    obtain ⟨r, hr, hd⟩ := hi ⟨by linarith [h.1], by linarith [h.2]⟩
    have h0 : 0 < t + τ := by linarith [h.1]
    have hr0 : 0 ≤ r := by linarith [h.1,hr.1]
    refine ⟨r - τ, ⟨by linarith [hr.1], by linarith [hr.2]⟩,
      (shifted_deriv hd h0).congr_deriv ?_⟩
    simp only [shifted,sub_add_cancel,max_eq_right hr0,max_eq_right h0.le]


/-- A simultaneous subsequence in both components. Only a single
time offset is chosen per path. Every fixed interval eventually lies
past both the original starting point and its clipped history. -/
theorem translated_subsequence {Q W : ℕ → ℝ → ℝ} {u : ℕ → ℝ}
    (ht : 0 ≤ T) (hu : Tendsto u atTop atTop)
    (f : ∀ n, Forward β T l B J K (Q n) (W n)) :
    ∃ q Z : ℝ → ℝ, LipschitzWith K q ∧ LipschitzWith K Z ∧
      (∀ t, q t ∈ Icc l B) ∧ (∀ t, Z t ∈ Icc (-B) B) ∧
      ∃ φ : ℕ → ℕ, StrictMono φ ∧
       (∀ a b, TendstoUniformlyOn (fun n => shifted (Q (φ n)) (u (φ n))) q atTop (Icc a b)) ∧
       (∀ a b, TendstoUniformlyOn (fun n => shifted (W (φ n)) (u (φ n))) Z atTop (Icc a b)) ∧
       ∀ a b, a ≤ b → ∀ᶠ n in atTop, Segment β T J
          (shifted (Q (φ n)) (u (φ n))) (shifted (W (φ n)) (u (φ n))) a b := by
  obtain ⟨q, lq, bq, ψ, hψ, eq⟩ := extract_paths (fun n => shifted (Q n) (u n))
    (fun n => lip_shifted (f n).lipQ _) (fun n _ => (f n).bq _ (le_max_left _ _))
  obtain ⟨Z, lZ, bZ, χ, hχ, eZ⟩ :=
    extract_paths (fun n => shifted (W (ψ n)) (u (ψ n)))
      (fun n => lip_shifted (f _).lipZ _) (fun n _ => (f _).bz _ (le_max_left _ _))
  refine ⟨q, Z, lq, lZ, bq, bZ, ψ ∘ χ, hψ.comp hχ, ?_, eZ, ?_⟩
  · intro a b v hv
    exact hχ.tendsto_atTop.eventually (eq a b v hv)
  · intro a b hab
    filter_upwards [(hu.comp (hψ.comp hχ).tendsto_atTop).eventually (eventually_ge_atTop (T - a))]
      with n hn
    apply (f (ψ (χ n))).shift_segment ht hab
    change T - a ≤ u (ψ (χ n)) at hn
    exact sub_le_iff_le_add'.mp hn

end SDM.Excursion
end
end

-- EntireLimit
section
/-!
# Passing to the limit in the scaled glucose–insulin inclusion

Suppose a sequence converges uniformly on compact intervals and eventually
solves the inclusion on each of them. For glucose use uniform convergence
of the derivatives near each time. For the filter, test every possible
derivative against a bound on the entire moving observation window.
No convergence or measurable selection of observation times is needed.
-/

noncomputable section
open Set Filter MeasureTheory
open scoped Topology
namespace SDM.Excursion

variable {β T : ℝ} {J q Z : ℝ → ℝ} {Q W : ℕ → ℝ → ℝ}

/-- Convergence on compact intervals allows the evaluation time to vary
with the index, provided that time has a finite limit. -/
private theorem eval_limit {ι : Type*} {l : Filter ι} {N : ι → ℕ} {x : ι → ℝ} {t : ℝ}
    (cq : Continuous q) (lq : ∀ a b : ℝ, TendstoUniformlyOn Q q atTop (Icc a b))
    (hn : Tendsto N l atTop) (hx : Tendsto x l (𝓝 t)) :
    Tendsto (fun i => Q (N i) (x i)) l (𝓝 (q t)) := by
  have ht : Icc (t - 1) (t + 1) ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  have hu := tendstoUniformlyOn_iff_tendsto.mp (lq (t - 1) (t + 1))
  exact ((cq.tendsto t).comp hx).congr_uniformity
    (hu.comp (hn.prodMk (hx.mono_right (le_principal_iff.mpr ht))))

/-- The glucose right-hand sides converge uniformly near every fixed time. -/
private theorem glucose_limit (cq : Continuous q) (cZ : Continuous Z)
    (lq : ∀ a b : ℝ, TendstoUniformlyOn Q q atTop (Icc a b))
    (lZ : ∀ a b : ℝ, TendstoUniformlyOn W Z atTop (Icc a b))
    (seg : ∀ a b : ℝ, a ≤ b → ∀ᶠ n : ℕ in atTop, Segment β T J (Q n) (W n) a b)
    (t : ℝ) : HasDerivAt q (-β * q t + Z t * (1 + q t)) t := by
  let f (u v : ℝ) := -β * u + v * (1 + u)
  let L := (atTop : Filter ℕ) ×ˢ 𝓝 t
  have hq : Tendsto (fun p : ℕ × ℝ => Q p.1 p.2) L (𝓝 (q t)) :=
    eval_limit cq lq tendsto_fst tendsto_snd
  have hZ : Tendsto (fun p : ℕ × ℝ => W p.1 p.2) L (𝓝 (Z t)) :=
    eval_limit cZ lZ tendsto_fst tendsto_snd
  have h1 : Tendsto (fun p : ℕ × ℝ => f (Q p.1 p.2) (W p.1 p.2)) L (𝓝 (f (q t) (Z t))) :=
    (tendsto_const_nhds.mul hq).add (hZ.mul (tendsto_const_nhds.add hq))
  have h2 : Tendsto (fun p : ℕ × ℝ => f (q p.2) (Z p.2)) L (𝓝 (f (q t) (Z t))) :=
    (tendsto_const_nhds.mul ((cq.tendsto t).comp tendsto_snd)).add
      (((cZ.tendsto t).comp tendsto_snd).mul
        (tendsto_const_nhds.add ((cq.tendsto t).comp tendsto_snd)))
  apply hasDerivAt_of_tendstoUniformlyOnFilter (f := Q)
    (f' := fun n r => f (Q n r) (W n r)) (g' := fun r => f (q r) (Z r)) (l := atTop)
  · rw [tendstoUniformlyOnFilter_iff_tendsto, tendsto_uniformity_iff_dist_tendsto_zero]
    simpa only [dist_self] using h2.dist h1
  · have hi : Ioo (t - 1) (t + 1) ∈ 𝓝 t := Ioo_mem_nhds (by linarith) (by linarith)
    exact eventually_prod_iff.mpr ⟨_, seg (t - 1) (t + 1) (by linarith),
      fun x => x ∈ Ioo (t - 1) (t + 1), hi, fun {_} hn {x} hx => hn.dy x hx⟩
  · exact Eventually.of_forall fun r => (lq r r).tendsto_at ⟨le_rfl, le_rfl⟩

/-- A strict bound on every candidate for the limiting filter derivative
holds for all large indices, nearby times, and all samples in their moving
windows. Compactness is used only for the lag parameter. -/
private theorem window_bound (cj : Continuous J) (cq : Continuous q) (cZ : Continuous Z)
    (lq : ∀ a b : ℝ, TendstoUniformlyOn Q q atTop (Icc a b))
    (lZ : ∀ a b : ℝ, TendstoUniformlyOn W Z atTop (Icc a b))
    {k t A : ℝ} (bound : ∀ r ∈ Icc (t - T) t, k * (-J (q r) - Z t) < A) :
    ∀ᶠ p : ℕ × ℝ in (atTop : Filter ℕ) ×ˢ 𝓝 t, ∀ r ∈ Icc (p.2 - T) p.2,
      k * (-J (Q p.1 r) - W p.1 p.2) < A := by
  let L := (atTop : Filter ℕ) ×ˢ 𝓝 t
  have tube : ∀ᶠ p : (ℕ × ℝ) × ℝ in L ×ˢ 𝓝ˢ (Icc 0 T),
      k * (-J (Q p.1.1 (p.1.2 - p.2)) - W p.1.1 p.1.2) < A := by
    apply isCompact_Icc.mem_prod_nhdsSet_of_forall
    intro u hu
    have hn : Tendsto (fun p : (ℕ × ℝ) × ℝ => p.1.1) (L ×ˢ 𝓝 u) atTop :=
      tendsto_fst.comp tendsto_fst
    have hs : Tendsto (fun p : (ℕ × ℝ) × ℝ => p.1.2) (L ×ˢ 𝓝 u) (𝓝 t) :=
      tendsto_snd.comp tendsto_fst
    have hq := eval_limit cq lq hn (hs.sub (tendsto_snd (g := 𝓝 u)))
    have hz := eval_limit cZ lZ hn hs
    have hl := (tendsto_const_nhds (x := k)).mul (((cj.tendsto _).comp hq).neg.sub hz)
    exact hl.eventually (gt_mem_nhds (bound (t - u)
      ⟨sub_le_sub_left hu.2 t, sub_le_self t hu.1⟩))
  filter_upwards [tube.curry] with p hp r hr
  have hu : p.2 - r ∈ Icc 0 T := ⟨sub_nonneg.mpr hr.2, by linarith [hr.1]⟩
  simpa only [sub_sub_cancel] using hp.self_of_nhdsSet _ hu

/-- Integrate a common one-sided bound on all possible sampled inputs.
The multiplier k handles either orientation of the inequality. -/
private theorem Segment.filter_increment {a b k A : ℝ} (h : Segment β T J q Z a b)
    (hab : a ≤ b) (bound : ∀ s ∈ Ioo a b, ∀ r ∈ Icc (s - T) s, k * (-J (q r) - Z s) < A) :
    k * Z b - k * Z a ≤ A * (b - a) := by
  let f (x : ℝ) := k * Z x - A * x
  have hc : AbsolutelyContinuousOnInterval (fun x => A * x) a b :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have ha : AbsolutelyContinuousOnInterval f a b := (h.acZ.const_mul k).fun_sub hc
  have hi : f b - f a ≤ 0 := by
    rw [← ha.integral_deriv_eq_sub, intervalIntegral.integral_of_le hab,
      integral_Ioc_eq_integral_Ioo]
    apply integral_nonpos_of_ae
    apply (ae_restrict_iff' measurableSet_Ioo).mpr
    filter_upwards [h.force] with s hs hs'
    obtain ⟨r, hr, hd⟩ := hs hs'
    have hl : HasDerivAt (fun x => A * x) A s := by
      simpa using (hasDerivAt_id' s).const_mul A
    unfold f
    rw [((hd.const_mul k).fun_sub hl).deriv]
    exact sub_nonpos.mpr (bound s hs' r hr).le
  dsimp [f] at hi
  linarith only [hi]

/-- A strictly larger derivative would give a nearby secant slope above
an upper bound that still applies to all the approximating trajectories. -/
private theorem limit_derivative_bound (cj : Continuous J) (cq : Continuous q) (cZ : Continuous Z)
    (lq : ∀ a b : ℝ, TendstoUniformlyOn Q q atTop (Icc a b))
    (lZ : ∀ a b : ℝ, TendstoUniformlyOn W Z atTop (Icc a b))
    (seg : ∀ a b : ℝ, a ≤ b → ∀ᶠ n : ℕ in atTop, Segment β T J (Q n) (W n) a b)
    {t z k m : ℝ} (hd : HasDerivAt Z z t)
    (hm : ∀ r ∈ Icc (t - T) t, k * (-J (q r) - Z t) ≤ m) : k * z ≤ m := by
  by_contra! hgt
  obtain ⟨A, hmA, hAz⟩ := exists_between hgt
  obtain ⟨pn, hn, ps, hs, hb⟩ := eventually_prod_iff.mp
    (window_bound cj cq cZ lq lZ (fun r hr => (hm r hr).trans_lt hmA))
  obtain ⟨l, u, htu, hsub⟩ := mem_nhds_iff_exists_Ioo_subset.mp hs
  have ht := (hd.const_mul k).tendsto_slope.mono_left (nhdsGT_le_nhdsNE t)
  have hi : ∀ᶠ x in 𝓝[>] t, x ∈ Ioo t u := Ioo_mem_nhdsGT htu.2
  obtain ⟨x, hx, hsl⟩ := (hi.and (ht.eventually (lt_mem_nhds hAz))).exists
  rw [slope_def_field, lt_div_iff₀ (sub_pos.mpr hx.1)] at hsl
  have hp (s : ℝ) : Tendsto (fun n => W n s) atTop (𝓝 (Z s)) :=
    (lZ s s).tendsto_at ⟨le_rfl, le_rfl⟩
  apply hsl.not_ge
  apply le_of_tendsto (((hp x).const_mul k).sub ((hp t).const_mul k))
  filter_upwards [hn, seg t x hx.1.le] with n hn' hs'
  apply hs'.filter_increment hx.1.le
  intro s hst r hr
  exact hb hn' (hsub ⟨htu.1.trans hst.1, hst.2.trans hx.2⟩) r hr

/-- At a differentiability point, both endpoint bounds on the limiting
derivative are attained by continuous functions on the same time window. -/
private theorem limit_sample (hT : 0 ≤ T) (cj : Continuous J) (cq : Continuous q)
    (cZ : Continuous Z) (lq : ∀ a b : ℝ, TendstoUniformlyOn Q q atTop (Icc a b))
    (lZ : ∀ a b : ℝ, TendstoUniformlyOn W Z atTop (Icc a b))
    (seg : ∀ a b : ℝ, a ≤ b → ∀ᶠ n : ℕ in atTop, Segment β T J (Q n) (W n) a b)
    {t z : ℝ} (hd : HasDerivAt Z z t) :
    ∃ r ∈ Icc (t - T) t, HasDerivAt Z (-J (q r) - Z t) t := by
  let f (r : ℝ) := -J (q r) - Z t
  have hf : ContinuousOn f (Icc (t - T) t) :=
    ((cj.comp cq).neg.sub continuous_const).continuousOn
  have ne : (Icc (t - T) t).Nonempty := ⟨t, sub_le_self _ hT, le_rfl⟩
  obtain ⟨a, ha, hlo⟩ := isCompact_Icc.exists_isMinOn ne hf
  obtain ⟨b, hb, hhi⟩ := isCompact_Icc.exists_isMaxOn ne hf
  have lo : -1 * z ≤ -1 * f a := by
    apply limit_derivative_bound cj cq cZ lq lZ seg hd
    exact fun r hr => mul_le_mul_of_nonpos_left (hlo hr) (by norm_num)
  have hi : 1 * z ≤ 1 * f b := by
    apply limit_derivative_bound cj cq cZ lq lZ seg hd
    exact fun r hr => mul_le_mul_of_nonneg_left (hhi hr) zero_le_one
  have hz : z ∈ Icc (f a) (f b) := ⟨by linarith only [lo], by linarith only [hi]⟩
  obtain ⟨r, hr, he⟩ := isPreconnected_Icc.intermediate_value ha hb hf hz
  exact ⟨r, hr, hd.congr_deriv he.symm⟩

/-- A locally uniform limit of trajectories on expanding intervals is an
entire trajectory if the limit inherits the indicated regularity and bounds. -/
theorem entire_of_limit (hβ : 0 < β) (hT : 0 ≤ T) (mono : Monotone J) (root : J 0 = 0)
    (cj : Continuous J) (cq : Continuous q) (cZ : Continuous Z)
    (acZ : ∀ a b : ℝ, a ≤ b → AbsolutelyContinuousOnInterval Z a b)
    (bounded : ∃ K : ℝ, ∀ t : ℝ, |q t| ≤ K ∧ |Z t| ≤ K) (pos : ∀ t, 0 < 1 + q t)
    (lq : ∀ a b : ℝ, TendstoUniformlyOn Q q atTop (Icc a b))
    (lZ : ∀ a b : ℝ, TendstoUniformlyOn W Z atTop (Icc a b))
    (seg : ∀ a b : ℝ, a ≤ b → ∀ᶠ n : ℕ in atTop, Segment β T J (Q n) (W n) a b) :
    Entire β T J q Z := by
  refine ⟨hβ, hT, mono, root, cq, cZ, acZ, bounded, pos, glucose_limit cq cZ lq lZ seg, ?_⟩
  have hd : ∀ᵐ t : ℝ, ∀ n : ℕ, t ∈ Icc (-(n : ℝ)) n → DifferentiableAt ℝ Z t := by
    apply ae_all_iff.mpr
    intro n
    have hn : -(n : ℝ) ≤ n := neg_le_self (Nat.cast_nonneg n)
    simpa only [uIcc_of_le hn] using (acZ _ _ hn).ae_differentiableAt
  filter_upwards [hd] with t ht
  obtain ⟨n, hn⟩ := exists_nat_ge |t|
  exact limit_sample hT cj cq cZ lq lZ seg (ht n (abs_le.mp hn)).hasDerivAt

end SDM.Excursion
end
end

-- UniformReturn
section
/-! ## Rigidity implies uniform attraction on bounded families -/
noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology NNReal
namespace SDM.Excursion

def Rigid (β T : ℝ) (J : ℝ → ℝ) : Prop :=
  ∀ q Z : ℝ → ℝ, Entire β T J q Z → ∀ t, q t = 0 ∧ Z t = 0

def Settles (β T : ℝ) (J : ℝ → ℝ) : Prop :=
  ∀ l B : ℝ, 0 < 1 + l → ∀ K : ℝ≥0, ∀ ε : ℝ, 0 < ε → ∃ S : ℝ, 0 ≤ S ∧
  ∀ q Z : ℝ → ℝ, Forward β T l B J K q Z →
  ∀ t, S ≤ t → |q t| + |Z t| < ε

variable {β T ρ κ : ℝ} {J M : ℝ → ℝ}

theorem settles_of_rigid (hβ : 0 < β) (ht : 0 ≤ T) (mono : Monotone J) (root : J 0 = 0)
    (cj : Continuous J) (rigid : Rigid β T J) : Settles β T J := by
  intro l B hl K ε hε
  by_contra! hb
  have bad (n : ℕ) := hb (n : ℝ) (by positivity)
  choose Q W hf u hun hu using bad
  have hlim : Tendsto u atTop atTop :=
    tendsto_atTop_mono (fun n => hun n) tendsto_natCast_atTop_atTop
  obtain ⟨q,Z,hq,hz,bq,bz,φ,hφ,lq,lz,seg⟩ := translated_subsequence ht hlim hf
  have pos (t : ℝ) : 0 < 1 + q t := hl.trans_le (by gcongr; exact (bq t).1)
  have bound (t : ℝ) : |q t| ≤ max (-l) B ∧ |Z t| ≤ max (-l) B := by
    refine ⟨abs_le.mpr ⟨?_,(bq t).2.trans (le_max_right _ _)⟩, ?_⟩
    · exact (neg_le.mp (le_max_left _ _)).trans (bq t).1
    · exact (abs_le.mpr (bz t)).trans (le_max_right _ _)
  have e := entire_of_limit hβ ht mono root cj hq.continuous hz.continuous
    (fun _ _ _ => hz.lipschitzOnWith.absolutelyContinuousOnInterval)
    ⟨_,bound⟩ pos lq lz seg
  have bt := ((lq 0 0).tendsto_at (left_mem_Icc.mpr le_rfl)).abs.add
    ((lz 0 0).tendsto_at (left_mem_Icc.mpr le_rfl)).abs
  have err : ε ≤ |q 0| + |Z 0| := by
    apply ge_of_tendsto bt
    apply Eventually.of_forall
    intro n
    simpa [shifted,max_eq_right ((Nat.cast_nonneg (α := ℝ) (φ n)).trans (hun (φ n)))] using hu (φ n)
  obtain ⟨hq0,hz0⟩ := rigid q Z e 0
  rw [hq0,hz0,abs_zero,zero_add] at err
  exact (not_le.mpr hε) err

theorem settles_of_profiles (hβ : 0 < β) (ht : 0 ≤ T) (mono : Monotone J)
    (root : J 0 = 0) (cj : Continuous J)
    (cap : ∀ q Z : ℝ → ℝ, Entire β T J q Z → ∀ t, |q t| ≤ ρ)
    (profiles : Profiles ρ β T J M) (curve : Curved ρ κ M) :
    Settles β T J :=
  settles_of_rigid hβ ht mono root cj fun q Z h => h.rigid (cap q Z h) profiles curve

end SDM.Excursion
end
end

-- ForwardBounds
section
/-!
# Common Lipschitz bounds for scaled trajectories

The glucose speed is bounded on the compact state rectangle. The filter
speed uses a global bound on the response, since a sample can precede the
time at which the state bounds start to apply.
-/

noncomputable section
open Set Filter MeasureTheory
open scoped NNReal
namespace SDM.Excursion

private theorem lip_of_increment {f : ℝ → ℝ} {K : ℝ}
    (inc : ∀ a b : ℝ, 0 ≤ a → a < b → dist (f b) (f a) ≤ K * dist b a) :
    LipschitzOnWith K.toNNReal f (Ici 0) := by
  apply LipschitzOnWith.of_dist_le'
  intro a ha b hb
  rcases lt_trichotomy a b with hab | rfl | hba
  · rw [dist_comm, dist_comm a b]
    exact inc a b ha hab
  · simp
  · exact inc b a hb hba

/-- One Lipschitz constant works for every trajectory with the same
parameters and state bounds. No bound on the earlier history is needed. -/
theorem forward_bounds (β T l B : ℝ) {J : ℝ → ℝ} {jMax : ℝ}
    (hj : ∀ x : ℝ, |J x| ≤ jMax) :
    ∃ K : ℝ≥0, ∀ q Z : ℝ → ℝ, ContinuousOn q (Ici 0) → ContinuousOn Z (Ici 0) →
      (∀ t, 0 ≤ t → q t ∈ Icc l B) → (∀ t, 0 ≤ t → Z t ∈ Icc (-B) B) →
      (∀ a b : ℝ, 0 ≤ a → a ≤ b → Segment β T J q Z a b) → Forward β T l B J K q Z := by
  let F (x : ℝ × ℝ) := -β * x.1 + x.2 * (1 + x.1)
  have hc : ContinuousOn F (Icc l B ×ˢ Icc (-B) B) := by unfold F; fun_prop
  obtain ⟨C, hC⟩ := (isCompact_Icc.prod isCompact_Icc).exists_bound_of_continuousOn hc
  let K := max C (jMax + B)
  refine ⟨K.toNNReal, ?_⟩
  intro q Z cq _ bq bz seg
  refine ⟨lip_of_increment ?_, lip_of_increment ?_, bq, bz, seg⟩
  · intro a b ha hab
    obtain ⟨s, hs, he⟩ := exists_hasDerivAt_eq_slope q (fun r => F (q r, Z r)) hab
      (cq.mono (fun _ hr => ha.trans hr.1)) (seg a b ha hab.le).dy
    have hs0 := ha.trans hs.1.le
    have hle : ‖F (q s, Z s)‖ ≤ K :=
      (hC _ ⟨bq s hs0, bz s hs0⟩).trans (le_max_left _ _)
    rw [he, Real.norm_eq_abs, abs_div, div_le_iff₀ (abs_pos.mpr (sub_ne_zero.mpr hab.ne'))] at hle
    simpa only [Real.dist_eq] using hle
  · intro a b ha hab
    have hac := (seg a b ha hab.le).acZ
    rw [Real.dist_eq, Real.dist_eq, ← Real.norm_eq_abs, ← hac.integral_deriv_eq_sub]
    apply intervalIntegral.norm_integral_le_of_norm_le_const_ae
    -- Use a larger segment to cover the right endpoint of the half-open interval.
    have hplus : b < b + 1 := lt_add_one _
    filter_upwards [(seg a (b + 1) ha (hab.trans hplus).le).force] with s hs hs'
    rw [uIoc_of_le hab.le] at hs'
    obtain ⟨r, _, hd⟩ := hs ⟨hs'.1, hs'.2.trans_lt hplus⟩
    rw [hd.deriv, Real.norm_eq_abs]
    have hz : |Z s| ≤ B := abs_le.mpr (bz s (ha.trans hs'.1.le))
    exact (abs_sub (-J (q r)) (Z s)).trans
      ((add_le_add (by simpa only [abs_neg] using hj (q r)) hz).trans (le_max_right _ _))

end SDM.Excursion
end
end

-- Scaling
section
/-! ## Exact change of clock and variables for the distributed model -/
noncomputable section
open Real Set Filter MeasureTheory SDM.AEStability SDM.AEModel
namespace SDM.Excursion

def damp (p : Params) (B : ℝ) := p.b / (B * p.c)
def horizon (p : Params) := p.T * p.c
def signal (p : Params) (B x : ℝ) :=
  p.a * p.d / p.c ^ 2 * (p.hill (B * (1 + x)) - p.hill B)
def relG (p : Params) (B : ℝ) (G : ℝ → ℝ) (t : ℝ) := G (t / p.c) / B - 1
def relZ (p : Params) (C : ℝ) (I : ℝ → ℝ) (t : ℝ) := p.a / p.c * (C - I (t / p.c))

variable {p : Params} {G I : ℝ → ℝ} {B C a b t : ℝ}

-- Monotonicity as used in the equilibrium proof of PR 1363.
private theorem hill_mono (hα : 0 < p.α) (hγ : 0 < p.γ) :
    Monotone (p.hill) := by
  intro u v huv
  have hu := Real.rpow_nonneg (le_max_right u 0) p.γ
  have hv := Real.rpow_nonneg (le_max_right v 0) p.γ
  have hαp := Real.rpow_pos_of_pos hα p.γ
  have hpow := Real.rpow_le_rpow (le_max_right u 0) (max_le_max_right 0 huv) hγ.le
  unfold Params.hill
  rw [div_le_div_iff₀ (add_pos_of_pos_of_nonneg hαp hu) (add_pos_of_pos_of_nonneg hαp hv)]
  nlinarith only [mul_le_mul_of_nonneg_left hpow hαp.le]

theorem signal_mono (h : Valid p) (hb : 0 < B) : Monotone (signal p B) := by
  intro u v huv
  refine mul_le_mul_of_nonneg_left (sub_le_sub ?_ le_rfl)
    (div_nonneg (mul_pos h.ha h.hd).le (sq_nonneg _))
  apply hill_mono h.hα h.hγ
  gcongr

theorem signal_cont (h : Valid p) (B : ℝ) : Continuous (signal p B) :=
  continuous_const.mul (((hill_cont h).comp
    (continuous_const.mul (continuous_const.add continuous_id'))).sub continuous_const)

theorem signal_bound (h : Valid p) (B x : ℝ) :
    |signal p B x| ≤ p.a * p.d / p.c ^ 2 := by
  have ha := div_nonneg (mul_pos h.ha h.hd).le (sq_nonneg p.c)
  rw [signal,abs_mul,abs_of_nonneg ha]
  apply mul_le_of_le_one_right ha
  obtain ⟨s,t⟩ := hill_range h (B * (1 + x))
  obtain ⟨u,v⟩ := hill_range h B
  exact abs_le.mpr ⟨by linarith,by linarith⟩

/-- Dilate time in a locally absolutely continuous function. -/
private theorem ac_divide {f : ℝ → ℝ} {c R : ℝ} (hc : 0 < c) (hR : 0 ≤ R)
    (hf : AbsolutelyContinuousOnInterval f 0 (R / c)) :
    AbsolutelyContinuousOnInterval (fun t => f (t / c)) 0 R := by
  rw [absolutelyContinuousOnInterval_iff] at hf ⊢
  intro ε hε
  obtain ⟨δ, hd, hs⟩ := hf ε hε
  refine ⟨δ * c, mul_pos hd hc, ?_⟩
  intro E hE he
  let F : ℕ × (ℕ → ℝ × ℝ) := (E.1, fun i => ((E.2 i).1 / c, (E.2 i).2 / c))
  apply hs F
  · have inside {x : ℝ} (hx : x ∈ uIcc 0 R) : x / c ∈ uIcc 0 (R / c) := by
      rw [uIcc_of_le hR] at hx
      rw [uIcc_of_le (div_nonneg hR hc.le)]
      exact ⟨div_nonneg hx.1 hc.le, div_le_div_of_nonneg_right hx.2 hc.le⟩
    have shrink {x a b : ℝ} (hx : x ∈ uIoc (a / c) (b / c)) : x * c ∈ uIoc a b := by
      simpa only [mem_uIoc, div_lt_iff₀ hc, le_div_iff₀ hc] using hx
    constructor
    · intro i hi
      exact ⟨inside (hE.1 i hi).1, inside (hE.1 i hi).2⟩
    · intro i hi j hj hij
      refine Set.disjoint_left.mpr ?_
      intro x hx hy
      exact Set.disjoint_left.mp (hE.2 hi hj hij) (shrink hx) (shrink hy)
  · simpa only [F,Real.dist_eq,← sub_div,abs_div,abs_of_pos hc,← Finset.sum_div,div_lt_iff₀ hc] using he


theorem rel_segment (h : Valid p) (eq : Equilibrium p B C) (sol : ACWindow p G I)
    (ha : 0 ≤ a) (hab : a ≤ b) :
    Segment (damp p B) (horizon p) (signal p B) (relG p B G) (relZ p C I) a b := by
  have hc := h.hc
  have hb := eq.hB
  have dt (s : ℝ) : HasDerivAt (fun u : ℝ => u / p.c) (1 / p.c) s :=
    (hasDerivAt_id' s).div_const _
  refine ⟨?_,?_,?_⟩
  · have hn := ha.trans hab
    have hi := ac_divide hc hn (sol.acI _ (div_nonneg hn hc.le))
    have co : AbsolutelyContinuousOnInterval (fun _ : ℝ => C) 0 b :=
      ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
    apply ((co.fun_sub hi).const_mul (p.a / p.c)).mono
    rw [uIcc_of_le hab, uIcc_of_le hn]
    exact Icc_subset_Icc ha le_rfl
  · intro s hs
    have hg := sol.glucose _ (div_pos (ha.trans_lt hs.1) hc)
    refine (((hg.comp s (dt s)).div_const B).sub_const 1).congr_deriv ?_
    unfold damp relG relZ
    field_simp
    linear_combination eq.glucose * G (s / p.c)
  · have ht : ∀ᵐ s : ℝ, 0 < s / p.c → ∃ r ∈ Icc (s / p.c - p.T) (s / p.c),
        HasDerivAt I (p.d * p.hill (G r) - p.c * I (s / p.c)) (s / p.c) := by
      simpa only [smul_eq_mul,div_eq_inv_mul] using
        (Measure.quasiMeasurePreserving_smul (volume : Measure ℝ) (inv_ne_zero hc.ne')).ae sol.insulin
    filter_upwards [ht] with s he hs
    obtain ⟨r, hr, hd⟩ := he (div_pos (ha.trans_lt hs.1) hc)
    refine ⟨r * p.c, ⟨?_,(le_div_iff₀ hc).mp hr.2⟩,
      (((hd.comp s (dt s)).const_sub C).const_mul (p.a / p.c)).congr_deriv ?_⟩
    · have hr' := (div_le_iff₀ hc).mp (sub_le_iff_le_add.mp hr.1)
      unfold horizon
      linarith only [hr']
    · have val : B * (1 + relG p B G (r * p.c)) = G r := by
        rw [relG, mul_div_cancel_right₀ _ hc.ne']
        rw [add_sub_cancel, mul_div_cancel₀ _ hb.ne']
      rw [signal, val, relZ]
      field_simp
      linear_combination -p.a * eq.insulin


/-- An initial cap on the current glucose bounds all later values. -/
theorem glucose_cap (h : Valid p) (sol : ACWindow p G I) {U : ℝ}
    (hg : G 0 ≤ U) (hi : I 0 ≤ U) :
    ∀ t, 0 ≤ t → G t ≤ max U (p.b / p.e) := by
  let N := max U (p.d / p.c)
  have hk := add_pos h.he (mul_pos h.ha ((div_pos h.hd h.hc).trans_le (le_max_right U _)))
  have ac : ∀ R, 0 ≤ R → AbsolutelyContinuousOnInterval G 0 R := by
    intro R hR
    have hp := add_pos_of_nonneg_of_pos hR zero_lt_one
    apply (ac_glucose h sol hp).mono
    rw [uIcc_of_le hR,uIcc_of_le hp.le]
    exact Icc_subset_Icc le_rfl (le_add_of_nonneg_right zero_le_one)
  have d : ∀ᵐ t : ℝ, 0 < t → ∃ r, HasDerivAt G r t ∧
      (max U (p.b / p.e) ≤ G t → r ≤ 0) ∧
      (0 ≤ G t → -(p.e + p.a * N) * G t ≤ r) := by
    apply Eventually.of_forall
    intro t ht
    have hm := (neg_nonpos.mpr h.hT.le).trans ht.le
    refine ⟨_, sol.glucose t ht, ?_, ?_⟩
    · intro he
      have ht' := (div_le_iff₀ h.he).mp ((le_max_right _ _).trans he)
      linarith only [ht',mul_pos (mul_pos h.ha (sol.posG t hm)) (sol.posI t hm)]
    · intro hgn
      have hbound : I t ≤ N := insulin_cap h sol hi t ht.le
      linarith only [h.hb,mul_le_mul_of_nonneg_left hbound (mul_nonneg h.ha.le hgn)]
  exact fun t ht => (scalar_bounds ac (sol.posG _ (neg_nonpos.mpr h.hT.le))
    (hg.trans (le_max_left _ _)) hk.le d t ht).2


/-- Uniform bounds, including the Lipschitz constant and a positive
glucose floor, one minute into any solution in the prescribed family. -/
theorem forward_family (h : Valid p) (eq : Equilibrium p B C) (U : ℝ) :
    ∃ l H : ℝ, 0 < 1 + l ∧ ∃ K : NNReal, ∀ G I : ℝ → ℝ, ACWindow p G I →
      G 0 ≤ U → I 0 ≤ U →
      Forward (damp p B) (horizon p) l H (signal p B) K
        (relG p B fun t => G (t + 1)) (relZ p C fun t => I (t + 1)) := by
  obtain ⟨m,hm,gl⟩ := uniform_floor h U
  let l := m / B - 1
  let X := max U (p.b / p.e)
  let Y := max U (p.d / p.c)
  let H := max (X / B) (p.a / p.c * (C + Y))
  have hb := eq.hB
  have hc := h.hc
  have ha := h.ha
  have hl : 0 < 1 + l := by
    dsimp [l]
    linarith only [div_pos hm hb]
  obtain ⟨K, spec⟩ := forward_bounds (damp p B) (horizon p) l H (signal_bound h B)
  refine ⟨l,H,hl,K,?_⟩
  intro G I sol hg hi
  have sm := sol.shift zero_le_one
  have ht : MapsTo (fun t : ℝ => t / p.c) (Ici 0) (Ici (-p.T)) :=
    fun _ h0 => (neg_nonpos.mpr h.hT.le).trans (div_nonneg h0 hc.le)
  have ct : Continuous (fun t : ℝ => t / p.c) := continuous_id'.div_const _
  apply spec
  · exact ((sm.cG.comp ct.continuousOn ht).div_const _).sub continuousOn_const
  · exact continuousOn_const.mul (continuousOn_const.sub (sm.cI.comp ct.continuousOn ht))
  · intro t h0
    have ht1 := add_nonneg (div_nonneg h0 hc.le) zero_le_one
    refine ⟨sub_le_sub (div_le_div_of_nonneg_right
      (gl G I sol hi _ (le_add_of_nonneg_left (div_nonneg h0 hc.le))) hb.le) le_rfl, ?_⟩
    apply le_trans _ (le_max_left _ _)
    exact (sub_le_self _ zero_le_one).trans (div_le_div_of_nonneg_right
      (glucose_cap h sol hg hi _ ht1) hb.le)
  · intro t h0
    have ht1 := add_nonneg (div_nonneg h0 hc.le) zero_le_one
    have hv := sol.posI _ ((neg_nonpos.mpr h.hT.le).trans ht1)
    have hz : I (t / p.c + 1) ≤ Y := insulin_cap h sol hi _ ht1
    apply abs_le.mp
    rw [relZ, abs_mul,abs_of_pos (div_pos ha hc)]
    apply le_trans _ (le_max_right _ _)
    apply mul_le_mul_of_nonneg_left _ (div_pos ha hc).le
    have hC := eq.hC
    exact abs_le.mpr ⟨by linarith,by linarith⟩
  · exact fun _ _ ha hab => rel_segment h eq sm ha hab


def UniformAttraction (p : Params) (B C : ℝ) : Prop :=
  ∀ U ε : ℝ, 0 < ε → ∃ S : ℝ, 0 < S ∧
    ∀ G I : ℝ → ℝ, ACWindow p G I → G 0 ≤ U → I 0 ≤ U →
    ∀ t, S ≤ t → |G t - B| + |I t - C| < ε

theorem physical_error (h : Valid p) (eq : Equilibrium p B C)
    (G I : ℝ → ℝ) (t : ℝ) :
    |G t - B| + |I t - C| ≤
    (B + p.c / p.a) * (|relG p B G (t * p.c)| + |relZ p C I (t * p.c)|) := by
  have ha := h.ha
  have hc := h.hc
  have hb := eq.hB
  have e₁ : |G t - B| = B * |relG p B G (t * p.c)| := by
    rw [relG,mul_div_cancel_right₀ _ hc.ne']
    calc
      _ = |B * (G t / B - 1)| := by rw [mul_sub, mul_div_cancel₀ _ hb.ne',mul_one]
      _ = _ := by rw [abs_mul, abs_of_pos hb]
  have e₂ : |I t - C| = p.c / p.a * |relZ p C I (t * p.c)| := by
    rw [relZ, mul_div_cancel_right₀ _ hc.ne',abs_mul,abs_of_pos (div_pos ha hc),
      ← mul_assoc, div_mul_div_cancel₀ ha.ne',div_self hc.ne', one_mul, abs_sub_comm]
  rw [e₁,e₂,mul_add]
  gcongr
  · exact le_add_of_nonneg_right (div_pos hc ha).le
  · exact le_add_of_nonneg_left hb.le

theorem uniform_attraction (h : Valid p) (eq : Equilibrium p B C)
    (settles : Settles (damp p B) (horizon p) (signal p B)) : UniformAttraction p B C := by
  intro U ε he
  obtain ⟨l, H, hl, K, paths⟩ := forward_family h eq U
  have hr := add_pos eq.hB (div_pos h.hc h.ha)
  obtain ⟨s,hs,arrive⟩ := settles l H hl K _ (div_pos he hr)
  refine ⟨s / p.c + 1, add_pos_of_nonneg_of_pos (div_nonneg hs h.hc.le) one_pos, ?_⟩
  intro G I sol hg hi t ht
  have ge : s ≤ (t - 1) * p.c := (div_le_iff₀ h.hc).mp (by linarith only [ht])
  have ht' := arrive _ _ (paths G I sol hg hi) _ ge
  have hm := physical_error h eq (fun r => G (r+1)) (fun r => I (r+1)) (t - 1)
  rw [sub_add_cancel] at hm
  exact hm.trans_lt ((mul_lt_mul_of_pos_left ht' hr).trans_eq (mul_div_cancel₀ _ hr.ne'))

end SDM.Excursion
end
end

-- CriticalModel
section
/-! ## A critical horizon criterion for the SDM

It is enough to give the cap, the two-phase comparison profiles, and
the curvature test at one horizon. The result then holds at every
positive smaller horizon, allowing zero as a sampled lag.
-/
noncomputable section
open Real Set Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open scoped Topology
namespace SDM.Excursion

variable {p : Params} {G I J q Z : ℝ → ℝ} {B C T H β : ℝ}

theorem Entire.enlarge (h : Entire β T J q Z) (hle : T ≤ H) : Entire β H J q Z := by
  refine ⟨h.hβ,h.hT.trans hle,h.mono,h.root,h.cq,h.cZ,h.acZ,h.bounded,h.pos,h.dy,?_⟩
  filter_upwards [h.force] with t ht
  obtain ⟨r,hr,hd⟩ := ht
  exact ⟨r, ⟨(sub_le_sub_left hle t).trans hr.1,hr.2⟩,hd⟩

/-- The input to the analytic criterion. H is in the scaled clock.
The first condition bounds all full-line trajectories at all times. -/
def PeakTest (β H : ℝ) (J : ℝ → ℝ) : Prop :=
  ∃ ρ κ : ℝ, ∃ M : ℝ → ℝ,
    (∀ q Z, Entire β H J q Z → ∀ t, |q t| ≤ ρ) ∧
    Profiles ρ β H J M ∧ Curved ρ κ M

theorem PeakTest.settles (test : PeakTest β H J) (hβ : 0 < β) (ht : 0 ≤ T) (hle : T ≤ H)
    (mono : Monotone J) (root : J 0 = 0) (cj : Continuous J) : Settles β T J := by
  obtain ⟨ρ,κ,M,cap,prof,curve⟩ := test
  apply settles_of_rigid hβ ht mono root cj
  intro q Z h
  have e := h.enlarge hle
  exact e.rigid (cap q Z e) prof curve

theorem PeakTest.attracts (h : Valid p) (eq : Equilibrium p B C)
    (test : PeakTest (damp p B) H (signal p B)) (hle : horizon p ≤ H) :
    UniformAttraction p B C :=
  uniform_attraction h eq (test.settles (div_pos h.hb (mul_pos eq.hB h.hc))
    (mul_pos h.hT h.hc).le hle (signal_mono h eq.hB) (by simp [signal]) (signal_cont h _))

/-- Stability for a whole history, independent of all observation laws. -/
def UniformStability (p : Params) (B C : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧
    ∀ G I : ℝ → ℝ, ACWindow p G I → Near p B C G I δ →
    ∀ t, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t, |G s - B| + |I s - C| < ε

theorem UniformAttraction.stability (h : Valid p) (eq : Equilibrium p B C)
    (ua : UniformAttraction p B C) : UniformStability p B C := by
  intro ε he
  obtain ⟨S,hs,arrive⟩ := ua (max B C + 1) ε he
  obtain ⟨K,hk,start⟩ := start_scaled h eq hs
  let δ := min 1 (min (ε / 2) (ε / 2 / K))
  have hd : 0 < δ := by dsimp [δ]; positivity
  refine ⟨δ,hd,?_⟩
  intro G I sol near t ht s hst
  have hlo : -p.T ≤ s := by linarith [hst.1]
  rcases le_total s 0 with hn|hp
  · exact (near s ⟨hlo,hn⟩).trans_lt ((min_le_of_right_le (min_le_left _ _)).trans_lt
      (half_lt_self he))
  rcases le_total s S with h0|h1
  · have hδ : δ ≤ ε / 2 / K := min_le_of_right_le (min_le_right _ _)
    exact (start G I sol δ hd near s ⟨hp,h0⟩).trans_lt
      (((le_div_iff₀' hk).mp hδ).trans_lt (half_lt_self he))
  have init := (near 0 ⟨neg_nonpos.mpr h.hT.le,le_rfl⟩).trans (min_le_left 1 _)
  apply arrive G I sol _ _ s h1
  · linarith only [init,le_max_left B C,le_abs_self (G 0 - B),abs_nonneg (I 0 - C)]
  · linarith only [init,le_max_right B C,le_abs_self (I 0 - C),abs_nonneg (G 0 - B)]


theorem UniformAttraction.lyapunov (h : Valid p) (hγ : 1 < p.γ)
    (eq : Equilibrium p B C) (ua : UniformAttraction p B C) :
    Lyapunov p B C := by
  intro ε he
  obtain ⟨δ,hd,apply_bound⟩ := ua.stability h eq ε he
  refine ⟨δ,hd,?_⟩
  intro g i μ x hist law sol near
  apply apply_bound _ _ (observation h hγ hist law sol)
  intro s hs
  simpa only [sol.history s hs] using near s hs

theorem UniformAttraction.attraction (h : Valid p) (hγ : 1 < p.γ)
    (ua : UniformAttraction p B C) : Attraction p B C := by
  intro g i μ x hist law sol
  have ws := observation h hγ hist law sol
  have bound (ε : ℝ) (he : 0 < ε) :
      ∀ᶠ t in atTop, |(x t).1 - B| + |(x t).2 - C| < ε := by
    obtain ⟨S,_,finish⟩ := ua (max (x 0).1 (x 0).2) ε he
    filter_upwards [eventually_ge_atTop S] with t ht
    exact finish _ _ ws (le_max_left _ _) (le_max_right _ _) t ht
  constructor
  · refine Metric.tendsto_nhds.mpr ?_
    intro ε he
    filter_upwards [bound ε he] with t ht
    rw [Real.dist_eq]
    exact (le_add_of_nonneg_right (abs_nonneg _)).trans_lt ht
  · refine Metric.tendsto_nhds.mpr ?_
    intro ε he
    filter_upwards [bound ε he] with t ht
    rw [Real.dist_eq]
    exact (le_add_of_nonneg_left (abs_nonneg _)).trans_lt ht

def RobustGAS (p : Params) : Prop :=
  (∀ g i, History p g i → ∀ μ, AELaw p μ → WellPosed p g i μ) ∧
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C →
    UniformAttraction p B C ∧ UniformStability p B C ∧ Lyapunov p B C ∧ Attraction p B C

/-- Conditional analytic reduction of uniform stability and convergence to the cap,
profile and curvature certificates at a single scaled horizon. -/
theorem robust_gas (h : Valid p) (hγ : 1 < p.γ) (hle : horizon p ≤ H)
    (test : ∀ B C, Equilibrium p B C → PeakTest (damp p B) H (signal p B)) :
    RobustGAS p := by
  refine ⟨fun _ _ data _ law => wellPosed h hγ data law, exists_eq h, ?_⟩
  intro B C eq
  have ua := (test B C eq).attracts h eq hle
  exact ⟨ua,ua.stability h eq,ua.lyapunov h hγ eq,ua.attraction h hγ⟩

end SDM.Excursion
end
end

-- Instability
section
/-!
# Nonlinear instability from the return map

Work in the diagonalizing coordinates, with the sup norm on ℝ × ℝ.
The linear expansion survives a small operator-norm perturbation and
the nonlinear remainder, uniformly in the cone |y| ≤ |x|.

At the limiting eigenvalue −1, differentiation of each finite iterate
excludes a local geometric decay estimate. The same obstruction works
for a family whose derivatives converge to this limiting derivative.
-/

noncomputable section
open Filter
open scoped Topology
namespace SDM.Excursion

/-- A diagonal block derivative in the chosen basis. -/
def returnDiag (p r : ℝ) : (ℝ × ℝ) →L[ℝ] (ℝ × ℝ) :=
  ((-p) • ContinuousLinearMap.fst ℝ ℝ ℝ).prod (r • ContinuousLinearMap.snd ℝ ℝ ℝ)

theorem returnDiag_apply (p r : ℝ) (x : ℝ × ℝ) :
    returnDiag p r x = (-p * x.1, r * x.2) := rfl

section Escape

variable {R : (ℝ × ℝ) → ℝ × ℝ} {M : (ℝ × ℝ) →L[ℝ] (ℝ × ℝ)} {p r : ℝ}

/-- On a small ball the linear perturbation and the nonlinear remainder
each cost at most one quarter of the excess expansion. -/
theorem return_cone_expansion (hp : 1 < p) (hr : |r| ≤ 1)
    (fix : R 0 = 0) (der : HasFDerivAt R M 0)
    (near : ‖M - returnDiag p r‖ ≤ (p - 1) / 4) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x : ℝ × ℝ, ‖x‖ < ε → |x.2| ≤ |x.1| →
      |(R x).2| ≤ |(R x).1| ∧ (p + 1) / 2 * ‖x‖ ≤ ‖R x‖ := by
  have hδ : 0 < (p - 1) / 4 := by linarith
  obtain ⟨ε, hε, rem⟩ := Metric.eventually_nhds_iff.mp (der.isLittleO.def hδ)
  refine ⟨ε, hε, ?_⟩
  intro x small cone
  have h₁ := rem (show dist x 0 < ε by rwa [dist_zero_right])
  simp only [fix, sub_zero] at h₁
  have h₂ := ((M - returnDiag p r).le_opNorm x).trans
    (mul_le_mul_of_nonneg_right near (norm_nonneg _))
  rw [sub_apply] at h₂
  have he : ‖R x - returnDiag p r x‖ ≤ (p - 1) / 2 * ‖x‖ := by
    have hw := norm_add_le (R x - M x) (M x - returnDiag p r x)
    rw [sub_add_sub_cancel] at hw
    linarith only [hw, h₁, h₂]
  rw [returnDiag_apply] at he
  have e₁ : ‖(R x).1 - -p * x.1‖ ≤ (p - 1) / 2 * ‖x‖ :=
    (norm_fst_le _).trans he
  have e₂ : ‖(R x).2 - r * x.2‖ ≤ (p - 1) / 2 * ‖x‖ :=
    (norm_snd_le _).trans he
  have hx : ‖x‖ = ‖x.1‖ := by
    rw [Prod.norm_def, Real.norm_eq_abs, Real.norm_eq_abs, max_eq_left cone]
  have lower : (p + 1) / 2 * ‖x‖ ≤ ‖(R x).1‖ := by
    have h := norm_sub_norm_le (-p * x.1) (R x).1
    rw [norm_sub_rev, norm_mul, norm_neg, Real.norm_eq_abs p,
      abs_of_pos (zero_lt_one.trans hp), ← hx] at h
    linarith only [h, e₁]
  have upper : ‖(R x).2‖ ≤ (p + 1) / 2 * ‖x‖ := by
    have h := (norm_sub_norm_le (R x).2 (r * x.2)).trans e₂
    rw [norm_mul, Real.norm_eq_abs r] at h
    have h' := (mul_le_of_le_one_left (norm_nonneg x.2) hr).trans (norm_snd_le x)
    linarith only [h, h']
  exact ⟨by simpa only [Real.norm_eq_abs] using upper.trans lower, lower.trans (norm_fst_le _)⟩

/-- A single radius works for every nonzero starting point in the cone.
Only the behavior before the first exit is used. -/
theorem return_cone_escape (hp : 1 < p) (hr : |r| ≤ 1)
    (fix : R 0 = 0) (der : HasFDerivAt R M 0)
    (near : ‖M - returnDiag p r‖ ≤ (p - 1) / 4) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x : ℝ × ℝ, x ≠ 0 → |x.2| ≤ |x.1| →
      ∃ n : ℕ, ε ≤ ‖R^[n] x‖ := by
  obtain ⟨ε, hε, step⟩ := return_cone_expansion hp hr fix der near
  refine ⟨ε, hε, ?_⟩
  intro x hx cone
  by_contra! stays
  let a := (p + 1) / 2
  have ha : 1 < a := by unfold a; linarith
  have iter (n : ℕ) : |(R^[n] x).2| ≤ |(R^[n] x).1| ∧ a ^ n * ‖x‖ ≤ ‖R^[n] x‖ := by
    induction n with
    | zero => simpa using cone
    | succ n ih =>
      obtain ⟨inv, growth⟩ := step _ (stays n) ih.1
      rw [Function.iterate_succ_apply', pow_succ', mul_assoc]
      exact ⟨inv, (mul_le_mul_of_nonneg_left ih.2 (zero_le_one.trans ha.le)).trans growth⟩
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt (ε / ‖x‖) ha
  exact ((div_lt_iff₀ (norm_pos_iff.mpr hx)).mp hn).not_ge ((iter n).2.trans (stays n).le)

/-- Arbitrarily small displacements on the first axis leave a common
neighborhood. In fact every nonzero displacement on this axis does. -/
theorem return_axis_instability (hp : 1 < p) (hr : |r| ≤ 1)
    (fix : R 0 = 0) (der : HasFDerivAt R M 0)
    (near : ‖M - returnDiag p r‖ ≤ (p - 1) / 4) :
    ∃ ε : ℝ, 0 < ε ∧
      (∀ u : ℝ, u ≠ 0 → ∃ n : ℕ, ε ≤ ‖R^[n] (u, 0)‖) ∧
      (∀ δ : ℝ, 0 < δ → ∃ x : ℝ × ℝ, x.2 = 0 ∧ 0 < ‖x‖ ∧ ‖x‖ < δ ∧
        ∃ n : ℕ, ε ≤ ‖R^[n] x‖) := by
  obtain ⟨ε, he, escapes⟩ := return_cone_escape hp hr fix der near
  have axis (u : ℝ) (hu : u ≠ 0) : ∃ n : ℕ, ε ≤ ‖R^[n] (u, 0)‖ :=
    escapes (u, 0) (fun h => hu (congrArg Prod.fst h)) (by simp)
  refine ⟨ε, he, axis, ?_⟩
  intro δ hδ
  have h : ‖(δ / 2, (0 : ℝ))‖ = δ / 2 := by
    rw [Prod.norm_mk, norm_zero, Real.norm_eq_abs, abs_of_pos (half_pos hδ),
      max_eq_left (half_pos hδ).le]
  exact ⟨(δ / 2, 0), rfl, by rw [h]; exact half_pos hδ, by rw [h]; exact half_lt_self hδ,
    axis _ (half_pos hδ).ne'⟩


/-- In particular, if the block derivatives converge to the expanding
diagonal map, every sufficiently late member has an escape radius. -/
theorem return_eventually_unstable {F : ℕ → (ℝ × ℝ) → ℝ × ℝ}
    {A : ℕ → (ℝ × ℝ) →L[ℝ] (ℝ × ℝ)}
    (hp : 1 < p) (hr : |r| ≤ 1)
    (fix : ∀ j, F j 0 = 0) (der : ∀ j, HasFDerivAt (F j) (A j) 0)
    (lim : Tendsto A atTop (𝓝 (returnDiag p r))) :
    ∀ᶠ j in atTop, ∃ ε : ℝ, 0 < ε ∧
      ∀ u : ℝ, u ≠ 0 → ∃ n : ℕ, ε ≤ ‖(F j)^[n] (u, 0)‖ := by
  have hδ : 0 < (p - 1) / 4 := by linarith
  filter_upwards [Metric.tendsto_nhds.mp lim _ hδ] with j hj
  rw [dist_eq_norm] at hj
  obtain ⟨ε, he, axis, _⟩ := return_axis_instability hp hr (fix j) (der j) hj.le
  exact ⟨ε, he, axis⟩

end Escape

section Neutral

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- A geometric bound for one fixed return map. -/
def GeometricReturn (R : E → E) (D ρ δ : ℝ) : Prop :=
  ∀ x : E, ‖x‖ < δ → ∀ n : ℕ, ‖R^[n] x‖ ≤ D * ρ ^ n * ‖x‖

/-- Differentiating each finite iterate transfers a local estimate
to every power of the derivative, without any loss of constants. -/
theorem return_derivative_bound {R : E → E} {M : E →L[ℝ] E} {D ρ δ : ℝ}
    (fix : R 0 = 0) (der : HasFDerivAt R M 0)
    (hD : 0 < D) (hρ : 0 < ρ) (hδ : 0 < δ) (bound : GeometricReturn R D ρ δ)
    (n : ℕ) : ‖M ^ n‖ ≤ D * ρ ^ n := by
  apply (der.iterate fix n).le_of_lip' (by positivity)
  have f0 : R^[n] 0 = 0 := Function.IsFixedPt.iterate fix n
  refine Metric.eventually_nhds_iff.mpr ⟨δ, hδ, ?_⟩
  intro x hx
  rw [dist_zero_right] at hx
  rw [f0, sub_zero, sub_zero]
  exact bound x hx n

/-- A vector sent to its negative keeps the same norm at every power. -/
theorem return_power_lower {M : E →L[ℝ] E} {v : E} (hv : v ≠ 0) (flip : M v = -v)
    (n : ℕ) : 1 ≤ ‖M ^ n‖ := by
  have eq : ‖(M ^ n) v‖ = ‖v‖ := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [pow_succ]
      change ‖(M ^ n) (M v)‖ = ‖v‖
      rw [flip, map_neg, norm_neg, ih]
  apply le_of_mul_le_mul_right _ (norm_pos_iff.mpr hv)
  rw [one_mul]
  exact eq.symm.trans_le ((M ^ n).le_opNorm v)

private theorem no_power_decay {M : E →L[ℝ] E} {v : E} {D ρ : ℝ}
    (hv : v ≠ 0) (flip : M v = -v) (hD : 0 < D) (hρ : ρ < 1)
    (bound : ∀ n : ℕ, ‖M ^ n‖ ≤ D * ρ ^ n) : False := by
  obtain ⟨n, hn⟩ := exists_pow_lt_of_lt_one (one_div_pos.mpr hD) hρ
  exact ((lt_div_iff₀' hD).mp hn).not_ge ((return_power_lower hv flip n).trans (bound n))

/-- At the limiting multiplier −1, no local geometric estimate exists. -/
theorem return_no_geometric {R : E → E} {M : E →L[ℝ] E} {v : E}
    (fix : R 0 = 0) (der : HasFDerivAt R M 0) (hv : v ≠ 0) (flip : M v = -v) :
    ¬ ∃ D ρ δ : ℝ, 0 < D ∧ 0 < ρ ∧ ρ < 1 ∧ 0 < δ ∧ GeometricReturn R D ρ δ := by
  rintro ⟨D, ρ, δ, hD, hρ, h₁, hδ, bound⟩
  exact no_power_decay hv flip hD h₁ (return_derivative_bound fix der hD hρ hδ bound)

/-- For a sequence of smooth resets tending to a critical linearization,
there is no common prefactor and decay factor. The neighborhoods may
even depend on the member of the sequence. -/
theorem return_no_uniform_geometric {R : ℕ → E → E} {M : ℕ → E →L[ℝ] E}
    {L : E →L[ℝ] E} {v : E}
    (fix : ∀ j, R j 0 = 0) (der : ∀ j, HasFDerivAt (R j) (M j) 0)
    (lim : Tendsto M atTop (𝓝 L)) (hv : v ≠ 0) (flip : L v = -v) :
    ¬ ∃ D ρ : ℝ, 0 < D ∧ 0 < ρ ∧ ρ < 1 ∧
      ∀ j, ∃ δ : ℝ, 0 < δ ∧ GeometricReturn (R j) D ρ δ := by
  rintro ⟨D, ρ, hD, hρ, h₁, bounds⟩
  apply no_power_decay hv flip hD h₁
  intro n
  apply le_of_tendsto (lim.pow n).norm
  filter_upwards with j
  obtain ⟨δ, hδ, bound⟩ := bounds j
  exact return_derivative_bound (fix j) (der j) hD hρ hδ bound n

end Neutral

end SDM.Excursion
end
end

-- LinearFlow
section
/-!
# Explicit hold and slide for the two-stage linear filter

Time is scaled by c. Write p = β/c and l = L/c. In (x,w) coordinates
the equations are x' = w − p x and w' = −l x_sample − w. Hold the
initial sample −1 until T, then read the initial hold at phase s.
All formulas below use local phase, so the slide starts at s = 0.
-/

noncomputable section
open Real Set
namespace SDM.Shooting

structure Rates (p l : ℝ) : Prop where
  hp : 0 < p
  hl : 0 < l
  gap : l < 1 - p

variable {p l : ℝ}

theorem Rates.hg (r : Rates p l) : 0 < 1 - p := r.hl.trans r.gap

def decay (a t : ℝ) : ℝ := exp (-a * t)
def ker (p t : ℝ) : ℝ := (decay p t - decay 1 t) / (1 - p)
def holdX (p l t : ℝ) : ℝ := -1 + (p + l) / p * (1 - decay 1 t - ker p t)
def holdW (p l t : ℝ) : ℝ := l - (p + l) * decay 1 t

def d₀ (p l : ℝ) : ℝ := l * (p + l) / p
def d₁ (p l : ℝ) : ℝ := -d₀ p l / (1 - p)^2
def d₂ (p l : ℝ) : ℝ := -d₀ p l - d₁ p l
def d₃ (p l : ℝ) : ℝ := d₀ p l * p / (1 - p)

def lossW (p l s : ℝ) : ℝ :=
  d₀ p l + d₁ p l * decay p s + (d₂ p l + d₃ p l * s) * decay 1 s

def lossX (p l s : ℝ) : ℝ :=
  d₀ p l * ((1 - decay p s) / p) + d₁ p l * (s * decay p s) +
  d₂ p l * ker p s + d₃ p l * ((ker p s - s * decay 1 s) / (1 - p))

def slideW (p l T s : ℝ) : ℝ := holdW p l (T+s) - lossW p l s
def slideX (p l T s : ℝ) : ℝ := holdX p l (T+s) - lossX p l s
def velocity (p l T s : ℝ) : ℝ := slideW p l T s - p * slideX p l T s
def filterSlope (p l T s : ℝ) : ℝ := -l * holdX p l s - slideW p l T s

@[simp] theorem decay_zero (a : ℝ) : decay a 0 = 1 := by simp [decay]
@[simp] theorem ker_zero (p : ℝ) : ker p 0 = 0 := by simp [ker]
@[simp] theorem holdX_zero (p l : ℝ) : holdX p l 0 = -1 := by simp [holdX]
@[simp] theorem holdW_zero (p l : ℝ) : holdW p l 0 = -p := by simp [holdW]
@[simp] theorem slideX_zero (p l T : ℝ) : slideX p l T 0 = holdX p l T := by
  simp [slideX, lossX]
@[simp] theorem slideW_zero (p l T : ℝ) : slideW p l T 0 = holdW p l T := by
  simp [slideW, lossW, d₂]

theorem decay_deriv (a t : ℝ) : HasDerivAt (decay a) (-a * decay a t) t := by
  refine ((hasDerivAt_id' t).const_mul (-a)).exp.congr_deriv ?_
  simp only [decay]
  ring

theorem ker_deriv (r : Rates p l) (t : ℝ) :
    HasDerivAt (ker p) (decay 1 t - p * ker p t) t := by
  refine (((decay_deriv p t).fun_sub (decay_deriv 1 t)).div_const (1-p)).congr_deriv ?_
  have hg := r.hg.ne'
  unfold ker
  field_simp
  ring

theorem ker_pos (r : Rates p l) {t : ℝ} (ht : 0 < t) : 0 < ker p t := by
  apply div_pos _ r.hg
  apply sub_pos.mpr
  apply exp_lt_exp.mpr
  exact mul_lt_mul_of_pos_right (by linarith only [r.hg]) ht

theorem ker_lt (r : Rates p l) {t : ℝ} (ht : 0 ≤ t) : ker p t < 1 / (1-p) := by
  apply (div_lt_div_iff_of_pos_right r.hg).mpr
  have he : decay p t ≤ 1 := exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg
    (neg_nonpos.mpr r.hp.le) ht)
  exact (sub_lt_self _ (show 0 < decay 1 t from exp_pos _)).trans_le he

theorem holdX_deriv (r : Rates p l) (t : ℝ) :
    HasDerivAt (holdX p l) ((p+l) * ker p t) t := by
  have hu := ((decay_deriv 1 t).const_sub 1).fun_sub (ker_deriv r t)
  refine ((hu.const_mul ((p+l)/p)).const_add (-1)).congr_deriv ?_
  have hp := r.hp.ne'
  field_simp
  ring

theorem holdW_deriv (p l t : ℝ) :
    HasDerivAt (holdW p l) (l - holdW p l t) t := by
  refine (((decay_deriv 1 t).const_mul (p+l)).const_sub l).congr_deriv ?_
  unfold holdW
  ring

theorem hold_eq (r : Rates p l) (t : ℝ) :
    holdW p l t - p * holdX p l t = (p+l) * ker p t := by
  have hp := r.hp.ne'
  unfold holdX holdW
  field_simp
  ring

theorem hold_strictMono (r : Rates p l) : StrictMonoOn (holdX p l) (Ici 0) := by
  refine strictMonoOn_of_hasDerivWithinAt_pos (convex_Ici _)
    (continuous_iff_continuousAt.mpr (fun t => (holdX_deriv r t).continuousAt)).continuousOn
    (fun t _ => (holdX_deriv r t).hasDerivWithinAt) ?_
  rw [interior_Ici]
  exact fun _ ht => mul_pos (add_pos r.hp r.hl) (ker_pos r ht)

/-- The correction to the filter solves the scalar equation driven by
the difference between the held sample and the earlier trajectory. -/
theorem lossW_deriv (r : Rates p l) (s : ℝ) :
    HasDerivAt (lossW p l) (l * (1 + holdX p l s) - lossW p l s) s := by
  have h₁ := ((decay_deriv p s).const_mul (d₁ p l)).const_add (d₀ p l)
  have h₂ := ((hasDerivAt_id' s).const_mul (d₃ p l)).const_add (d₂ p l)
  refine (h₁.fun_add (h₂.fun_mul (decay_deriv 1 s))).congr_deriv ?_
  have hp := r.hp.ne'
  have hg := r.hg.ne'
  unfold lossW holdX ker d₃ d₁ d₀
  field_simp
  ring

theorem lossX_deriv (r : Rates p l) (s : ℝ) :
    HasDerivAt (lossX p l) (lossW p l s - p * lossX p l s) s := by
  have hp := r.hp.ne'
  have hg := r.hg.ne'
  have h₀ := (((decay_deriv p s).const_sub 1).div_const p).const_mul (d₀ p l)
  have h₁ := ((hasDerivAt_id' s).fun_mul (decay_deriv p s)).const_mul (d₁ p l)
  have h₂ := (ker_deriv r s).const_mul (d₂ p l)
  have h₃ := (((ker_deriv r s).fun_sub ((hasDerivAt_id' s).fun_mul
    (decay_deriv 1 s))).div_const (1-p)).const_mul (d₃ p l)
  refine (((h₀.fun_add h₁).fun_add h₂).fun_add h₃).congr_deriv ?_
  unfold lossW lossX
  field_simp
  ring

theorem slideW_deriv (r : Rates p l) (T s : ℝ) :
    HasDerivAt (slideW p l T) (filterSlope p l T s) s := by
  have h := (holdW_deriv p l (T+s)).comp s ((hasDerivAt_id' s).const_add T)
  refine (h.fun_sub (lossW_deriv r s)).congr_deriv ?_
  unfold filterSlope slideW
  ring

theorem slideX_deriv (r : Rates p l) (T s : ℝ) :
    HasDerivAt (slideX p l T) (velocity p l T s) s := by
  have h := (holdX_deriv r (T+s)).comp s ((hasDerivAt_id' s).const_add T)
  refine (h.fun_sub (lossX_deriv r s)).congr_deriv ?_
  rw [← hold_eq r]
  unfold velocity slideX slideW
  ring

theorem velocity_deriv (r : Rates p l) (T s : ℝ) :
    HasDerivAt (velocity p l T) (filterSlope p l T s - p * velocity p l T s) s :=
  (slideW_deriv r T s).fun_sub ((slideX_deriv r T s).const_mul p)

theorem filterSlope_deriv (r : Rates p l) (T s : ℝ) :
    HasDerivAt (filterSlope p l T) (-l * ((p+l) * ker p s) - filterSlope p l T s) s :=
  ((holdX_deriv r s).const_mul (-l)).fun_sub (slideW_deriv r T s)

theorem velocity_zero (r : Rates p l) (T : ℝ) :
    velocity p l T 0 = (p+l) * ker p T := by
  rw [velocity, slideX_zero, slideW_zero, hold_eq r]

theorem filterSlope_zero (p l T : ℝ) :
    filterSlope p l T 0 = (p+l) * decay 1 T := by
  rw [filterSlope, slideW_zero, holdX_zero, holdW]
  ring

theorem slideX_continuous (p l : ℝ) :
    Continuous (fun z : ℝ × ℝ => slideX p l z.1 z.2) := by
  unfold slideX lossX holdX ker decay
  fun_prop

end SDM.Shooting
end
end

-- LinearPeak
section
/-!
# The unique critical point of the sliding response

The weighted filter derivative is strictly decreasing. Once the state
velocity is nonpositive, the weighted velocity therefore decreases
strictly forever. The argument needs no selector for the time of a peak.
-/

noncomputable section
open Real Set
namespace SDM.Shooting

variable {p l T a b s t : ℝ}

theorem weighted_deriv {y : ℝ → ℝ} {f : ℝ}
    (h : HasDerivAt y (f - a * y t) t) :
    HasDerivAt (fun u => exp (a*u) * y u) (exp (a*t) * f) t := by
  refine (((hasDerivAt_id' t).const_mul a).exp.fun_mul h).congr_deriv ?_
  ring

theorem rise_on {f g : ℝ → ℝ} (diff : ∀ u, HasDerivAt f (g u) u)
    (sign : ∀ u ∈ Ioo a b, 0 < g u) : StrictMonoOn f (Icc a b) := by
  refine strictMonoOn_of_hasDerivWithinAt_pos (convex_Icc _ _)
    (continuous_iff_continuousAt.mpr (fun t => (diff t).continuousAt)).continuousOn
    (fun u _ => (diff u).hasDerivWithinAt) ?_
  rwa [interior_Icc]

theorem fall_on {f g : ℝ → ℝ} (diff : ∀ u, HasDerivAt f (g u) u)
    (sign : ∀ u ∈ Ioo a b, g u < 0) : StrictAntiOn f (Icc a b) := by
  refine strictAntiOn_of_hasDerivWithinAt_neg (convex_Icc _ _)
    (continuous_iff_continuousAt.mpr (fun t => (diff t).continuousAt)).continuousOn
    (fun u _ => (diff u).hasDerivWithinAt) ?_
  rwa [interior_Icc]

theorem weighted_slope_strictAnti (r : Rates p l) (T : ℝ) :
    StrictAntiOn (fun u => exp u * filterSlope p l T u) (Ici 0) := by
  have h (u : ℝ) : HasDerivAt (fun v => exp v * filterSlope p l T v)
      (exp u * (-l * ((p+l) * ker p u))) u := by
    simpa using (weighted_deriv (a := 1) (y := filterSlope p l T)
      (f := -l * ((p+l) * ker p u)) (t := u) (by simpa using filterSlope_deriv r T u))
  refine strictAntiOn_of_hasDerivWithinAt_neg (convex_Ici _)
    (continuous_iff_continuousAt.mpr (fun t => (h t).continuousAt)).continuousOn
    (fun u _ => (h u).hasDerivWithinAt) ?_
  rw [interior_Ici]
  intro u hu
  exact mul_neg_of_pos_of_neg (exp_pos _) (mul_neg_of_neg_of_pos (neg_neg_of_pos r.hl)
    (mul_pos (add_pos r.hp r.hl) (ker_pos r hu)))

theorem slope_after (r : Rates p l) (hs : 0 ≤ s)
    (h : filterSlope p l T s ≤ 0) (hst : s < t) : filterSlope p l T t < 0 := by
  have hh := weighted_slope_strictAnti r T hs (hs.trans hst.le) hst
  have ht : exp t * filterSlope p l T t < 0 :=
    hh.trans_le (mul_nonpos_of_nonneg_of_nonpos (exp_pos _).le h)
  exact neg_of_mul_neg_right ht (exp_pos _).le

theorem velocity_start (r : Rates p l) (hT : 0 < T) : 0 < velocity p l T 0 := by
  rw [velocity_zero r]
  exact mul_pos (add_pos r.hp r.hl) (ker_pos r hT)

theorem slope_at_nonpos (r : Rates p l) (hT : 0 < T) (ht : 0 ≤ t)
    (h : velocity p l T t ≤ 0) : filterSlope p l T t < 0 := by
  by_contra! hbad
  have mono := rise_on (a := 0) (b := t)
    (fun u => weighted_deriv (velocity_deriv r T u)) (by
      intro u hu
      apply mul_pos (exp_pos _)
      by_contra! hu'
      exact (slope_after r hu.1.le hu' hu.2).not_ge hbad)
  have le := mono.monotoneOn (left_mem_Icc.mpr ht) (right_mem_Icc.mpr ht) ht
  exact ((mul_pos (exp_pos _) (velocity_start r hT)).trans_le le).not_ge
    (mul_nonpos_of_nonneg_of_nonpos (exp_pos _).le h)

theorem velocity_after (r : Rates p l) (hT : 0 < T) (hs : 0 ≤ s)
    (h : velocity p l T s ≤ 0) (hst : s < t) : velocity p l T t < 0 := by
  have ha := slope_at_nonpos r hT hs h
  have dec := fall_on (a := s) (b := t) (fun u => weighted_deriv (velocity_deriv r T u))
    (fun _ hu => mul_neg_of_pos_of_neg (exp_pos _) (slope_after r hs ha.le hu.1))
  have lt := dec (left_mem_Icc.mpr hst.le) (right_mem_Icc.mpr hst.le) hst
  exact neg_of_mul_neg_right (lt.trans_le (mul_nonpos_of_nonneg_of_nonpos
    (exp_pos _).le h)) (exp_pos _).le

theorem velocity_before (r : Rates p l) (hT : 0 < T) (hs : 0 ≤ s)
    (h : 0 ≤ velocity p l T t) (hst : s < t) : 0 < velocity p l T s := by
  by_contra! he
  exact (velocity_after r hT hs he hst).not_ge h

theorem unique_peak (r : Rates p l) (hT : 0 < T) (hb : 0 < b)
    (hend : velocity p l T b < 0) :
    ∃! t : ℝ, t ∈ Ioo 0 b ∧ velocity p l T t = 0 := by
  have hc : Continuous (velocity p l T) :=
    continuous_iff_continuousAt.mpr (fun u => (velocity_deriv r T u).continuousAt)
  obtain ⟨t, ht, h⟩ := intermediate_value_Ioo' hb.le hc.continuousOn
    (show (0 : ℝ) ∈ Ioo (velocity p l T b) (velocity p l T 0) from
      ⟨hend, velocity_start r hT⟩)
  refine ⟨t, ⟨ht,h⟩, ?_⟩
  rintro s ⟨hs,hs'⟩
  exact le_antisymm
    (le_of_not_gt fun hts => (velocity_after r hT ht.1.le h.le hts).ne hs')
    (le_of_not_gt fun hst => (velocity_after r hT hs.1.le hs'.le hst).ne h)

theorem peak_rise (r : Rates p l) (hT : 0 < T) (h : velocity p l T t = 0) :
    StrictMonoOn (slideX p l T) (Icc 0 t) :=
  rise_on (slideX_deriv r T) (fun _ hu => velocity_before r hT hu.1.le h.ge hu.2)

theorem peak_fall (r : Rates p l) (hT : 0 < T) (ht : 0 ≤ t)
    (h : velocity p l T t = 0) (b : ℝ) : StrictAntiOn (slideX p l T) (Icc t b) :=
  fall_on (slideX_deriv r T) (fun _ hu => velocity_after r hT ht h.le hu.1)

theorem peak_bound (r : Rates p l) (hT : 0 < T) (ht : 0 ≤ t)
    (h : velocity p l T t = 0) (hs : 0 ≤ s) : slideX p l T s ≤ slideX p l T t := by
  rcases le_total s t with hst | hts
  · exact (peak_rise r hT h).monotoneOn ⟨hs,hst⟩ (right_mem_Icc.mpr ht) hst
  · exact (peak_fall r hT ht h s).antitoneOn
      (left_mem_Icc.mpr hts) (right_mem_Icc.mpr hts) hts

end SDM.Shooting
end
end

-- LinearThreshold
section
/-!
# Shooting test for the critical delay

All times here include the factor c. Only explicit inequalities are
left as input. No enclosure of the maximizing time is required.
-/

noncomputable section
open Set Real
namespace SDM.Shooting

/-- Largest excursion on a fixed closed interval of slide phases. -/
def height (p l b T : ℝ) : ℝ := sSup (slideX p l T '' Icc 0 b)

variable {p l a b s t T T₀ T₁ : ℝ}

theorem height_continuous (p l b : ℝ) : Continuous (height p l b) :=
  isCompact_Icc.continuous_sSup (f := slideX p l) (slideX_continuous p l)

theorem height_attained (r : Rates p l) (hb : 0 ≤ b) (T : ℝ) :
    ∃ s ∈ Icc 0 b, height p l b T = slideX p l T s ∧
      ∀ u ∈ Icc 0 b, slideX p l T u ≤ slideX p l T s :=
  isCompact_Icc.exists_sSup_image_eq_and_ge (nonempty_Icc.mpr hb)
    (continuous_iff_continuousAt.mpr (fun u => (slideX_deriv r T u).continuousAt)).continuousOn

theorem le_height (r : Rates p l) (T : ℝ) (hs : s ∈ Icc 0 b) :
    slideX p l T s ≤ height p l b T := by
  obtain ⟨_, _, eq, largest⟩ := height_attained r (hs.1.trans hs.2) T
  rw [eq]
  exact largest s hs

/-- Increasing the hold time strictly increases each fixed slide value,
because the subtracted term is independent of the hold duration. -/
theorem height_strictMono (r : Rates p l) (hb : 0 ≤ b) :
    StrictMonoOn (height p l b) (Ici 0) := by
  intro T hT U hU h
  obtain ⟨u, hu, heq, _⟩ := height_attained r hb T
  rw [heq]
  apply lt_of_lt_of_le _ (le_height r U hu)
  unfold slideX
  exact (sub_lt_sub_iff_right _).mpr (hold_strictMono r (add_nonneg hT hu.1)
    (add_nonneg hU hu.1) (add_lt_add_left h u))

theorem height_at_peak (r : Rates p l) (hT : 0 < T) (ht : t ∈ Icc 0 b)
    (h : velocity p l T t = 0) : height p l b T = slideX p l T t := by
  obtain ⟨_, hu, heq, _⟩ := height_attained r (ht.1.trans ht.2) T
  exact le_antisymm (heq.trans_le (peak_bound r hT ht.1 h hu.1)) (le_height r T ht)

theorem height_lt_one (r : Rates p l) (hT : 0 < T) (hs : 0 ≤ s)
    (hb : 0 < b) (hend : velocity p l T b < 0)
    (hy : 0 < velocity p l T s) (hw : slideW p l T s < p)
    (hd : filterSlope p l T s < 0) : height p l b T < 1 := by
  obtain ⟨t, ⟨ht,h⟩, _⟩ := unique_peak r hT hb hend
  have hst : s < t := by
    rcases lt_trichotomy s t with hst | he | hts
    · exact hst
    · rw [he,h] at hy
      exact (lt_irrefl _ hy).elim
    · exact ((velocity_after r hT ht.1.le h.le hts).not_ge hy.le).elim
  have dec := fall_on (a := s) (b := t) (slideW_deriv r T)
    (fun _ hu => slope_after r hs hd.le hu.1)
  have hwt := (dec (left_mem_Icc.mpr hst.le) (right_mem_Icc.mpr hst.le) hst).trans hw
  rw [height_at_peak r hT (Ioo_subset_Icc_self ht) h]
  apply lt_of_mul_lt_mul_left _ r.hp.le
  rw [mul_one, ← sub_eq_zero.mp h]
  exact hwt

/-- The sign tests from the shooting certificate. The last sample
is still on the negative portion of the initial hold. -/
structure Signs (p l T₀ T₁ s b : ℝ) : Prop extends Rates p l where
  early : 0 < s
  later : s < b
  short : b < T₀
  ordered : T₀ < T₁
  before : holdX p l b < 0
  after : 0 < holdX p l T₀
  late : ∀ T ∈ Icc T₀ T₁, velocity p l T b < 0
  rising : 0 < velocity p l T₀ s
  low : slideW p l T₀ s < p
  falling : filterSlope p l T₀ s < 0
  high : 1 < slideX p l T₁ s

namespace Signs
variable (h : Signs p l T₀ T₁ s b)
include h

theorem sample_pos : 0 < b := h.early.trans h.later

theorem start_pos : 0 < T₀ := h.sample_pos.trans h.short

theorem start_height : height p l b T₀ < 1 :=
  height_lt_one h.toRates h.start_pos h.early.le h.sample_pos
    (h.late _ (left_mem_Icc.mpr h.ordered.le)) h.rising h.low h.falling

theorem end_height : 1 < height p l b T₁ :=
  h.high.trans_le (le_height h.toRates T₁ ⟨h.early.le,h.later.le⟩)

/-- The first hold crosses zero exactly once between the later
sample and the lower endpoint of the certified bracket. -/
theorem crossing :
    ∃! d, d ∈ Ioo b T₀ ∧ holdX p l d = 0 := by
  have hc : Continuous (holdX p l) :=
    continuous_iff_continuousAt.mpr (fun u => (holdX_deriv h.toRates u).continuousAt)
  obtain ⟨d, hd, hz⟩ := intermediate_value_Ioo h.short.le hc.continuousOn
    (show (0 : ℝ) ∈ Ioo (holdX p l b) (holdX p l T₀) from ⟨h.before,h.after⟩)
  refine ⟨d, ⟨hd,hz⟩, ?_⟩
  rintro u ⟨hu,he⟩
  exact (hold_strictMono h.toRates).injOn (h.sample_pos.trans hu.1).le
    (h.sample_pos.trans hd.1).le (he.trans hz.symm)

/-- Exactly one hold time in the certified bracket has unit height. -/
theorem critical :
    ∃! T, T ∈ Ioo T₀ T₁ ∧ height p l b T = 1 := by
  obtain ⟨t, ht, he⟩ := intermediate_value_Ioo h.ordered.le
    (height_continuous p l b).continuousOn
    (show (1 : ℝ) ∈ Ioo (height p l b T₀) (height p l b T₁) from
      ⟨h.start_height,h.end_height⟩)
  refine ⟨t, ⟨ht,he⟩, ?_⟩
  rintro u ⟨hu,he'⟩
  exact (height_strictMono h.toRates h.sample_pos.le).injOn
    (h.start_pos.trans hu.1).le (h.start_pos.trans ht.1).le (he'.trans he.symm)

theorem peak (hT : T ∈ Icc T₀ T₁) :
    ∃! t, t ∈ Ioo 0 b ∧ velocity p l T t = 0 :=
  unique_peak h.toRates (h.start_pos.trans_le hT.1) h.sample_pos (h.late T hT)

theorem critical_pair :
    ∃ T ∈ Ioo T₀ T₁, ∃ t ∈ Ioo 0 b, slideX p l T t = 1 ∧
      slideW p l T t = p ∧ filterSlope p l T t < 0 := by
  obtain ⟨T, ⟨hT,he⟩, _⟩ := h.critical
  obtain ⟨t, ⟨ht,hy⟩, _⟩ := h.peak (Ioo_subset_Icc_self hT)
  have hpos := h.start_pos.trans hT.1
  have hx := (height_at_peak h.toRates hpos (Ioo_subset_Icc_self ht) hy).symm.trans he
  refine ⟨T, hT, t, ht, hx, ?_, slope_at_nonpos h.toRates hpos ht.1.le hy.le⟩
  simpa [hx] using sub_eq_zero.mp hy

end Signs
end SDM.Shooting
end
end

-- LinearReturn
section
/-!
# The hold-slide return map

The coordinates (u,v) refer to the basis (−1,−p), (0,1). Each leg is
required continuous at its two endpoints and differentiable only in
its open interior. At a peak of the first column, both off-diagonal
entries vanish. The remaining filter multiplier is strictly between
−1 and zero.
-/

noncomputable section
open Real Set
namespace SDM.Shooting

variable {p l T t b u v : ℝ}

/-- One leg of a linear sampling rule. -/
structure Leg (p l b : ℝ) (sample X W : ℝ → ℝ) : Prop where
  cx : ContinuousOn X (Icc 0 b)
  cw : ContinuousOn W (Icc 0 b)
  dx : ∀ s ∈ Ioo 0 b, HasDerivAt X (W s - p * X s) s
  dw : ∀ s ∈ Ioo 0 b, HasDerivAt W (-l * sample s - W s) s

/-- Initial condition (−u,−pu+v). The hold observes its initial sample.
The slide reads the hold at local phase, from zero to t. -/
structure Block (p l T t u v : ℝ) (A V X W : ℝ → ℝ) : Prop where
  x₀ : A 0 = -u
  w₀ : V 0 = -p * u + v
  hold : Leg p l T (fun _ => -u) A V
  xT : X 0 = A T
  wT : W 0 = V T
  slide : Leg p l t A X W

private theorem scalar_unique {x y : ℝ → ℝ} {k : ℝ}
    (cx : ContinuousOn x (Icc 0 b)) (cy : ContinuousOn y (Icc 0 b))
    (h : ∀ s ∈ Ioo 0 b, HasDerivAt (fun w => x w - y w) (0 - k * (x s - y s)) s)
    (init : x 0 = y 0) : EqOn x y (Icc 0 b) := by
  intro t ht
  rcases ht.1.eq_or_lt with he | hp
  · rwa [← he]
  let D (s : ℝ) := exp (k*s) * (x s - y s)
  have cd : ContinuousOn D (Icc 0 t) :=
    ((show Continuous (fun s => exp (k*s)) by fun_prop).continuousOn.mul
      (cx.sub cy)).mono (Icc_subset_Icc le_rfl ht.2)
  have hd (s : ℝ) (hs : s ∈ Ioo 0 t) : HasDerivAt D 0 s := by
    simpa only [D,mul_zero] using weighted_deriv (h s ⟨hs.1,hs.2.trans_le ht.2⟩)
  obtain ⟨s,hs,eq⟩ := exists_deriv_eq_slope D hp cd
    (fun s hs => (hd s hs).differentiableAt.differentiableWithinAt)
  rw [(hd s hs).deriv] at eq
  have hz : D 0 = 0 := by simp [D,init]
  rw [hz,sub_zero,sub_zero] at eq
  have h0 : D t = 0 := (div_eq_zero_iff.mp eq.symm).resolve_right hp.ne'
  exact sub_eq_zero.mp ((mul_eq_zero.mp h0).resolve_left (exp_pos _).ne')

theorem Leg.unique {f g X W Y Z : ℝ → ℝ}
    (h : Leg p l b f X W) (k : Leg p l b g Y Z) (hf : EqOn f g (Icc 0 b))
    (hx : X 0 = Y 0) (hw : W 0 = Z 0) :
    EqOn X Y (Icc 0 b) ∧ EqOn W Z (Icc 0 b) := by
  have he : EqOn W Z (Icc 0 b) := by
    refine scalar_unique (k := 1) h.cw k.cw ?_ hw
    intro s hs
    refine ((h.dw s hs).fun_sub (k.dw s hs)).congr_deriv ?_
    rw [hf (Ioo_subset_Icc_self hs)]
    ring
  refine ⟨scalar_unique (k := p) h.cx k.cx ?_ hx, he⟩
  intro s hs
  refine ((h.dx s hs).fun_sub (k.dx s hs)).congr_deriv ?_
  rw [he (Ioo_subset_Icc_self hs)]
  ring

theorem Block.unique {A V X W A' V' X' W' : ℝ → ℝ}
    (h : Block p l T t u v A V X W) (k : Block p l T t u v A' V' X' W')
    (ht : 0 ≤ t) (hT : t ≤ T) : X t = X' t ∧ W t = W' t := by
  obtain ⟨cx,cw⟩ := h.hold.unique k.hold (fun _ _ => rfl)
    (h.x₀.trans k.x₀.symm) (h.w₀.trans k.w₀.symm)
  have hT' := right_mem_Icc.mpr (ht.trans hT)
  obtain ⟨dx,dw⟩ := h.slide.unique k.slide (cx.mono (Icc_subset_Icc le_rfl hT))
    (h.xT.trans ((cx hT').trans k.xT.symm)) (h.wT.trans ((cw hT').trans k.wT.symm))
  exact ⟨dx (right_mem_Icc.mpr ht), dw (right_mem_Icc.mpr ht)⟩

/-- The second column of the slide is the derivative of its first
column divided by p+l. This representation also gives existence. -/
theorem explicit_block (r : Rates p l) (T t u v : ℝ) :
    Block p l T t u v
      (fun s => u * holdX p l s + v * ker p s)
      (fun s => u * holdW p l s + v * decay 1 s)
      (fun s => u * slideX p l T s + v / (p+l) * velocity p l T s)
      (fun s => u * slideW p l T s + v / (p+l) * filterSlope p l T s) := by
  have hpl := (add_pos r.hp r.hl).ne'
  constructor
  · simp
  · simp [mul_comm]
  · constructor
    · exact (continuous_iff_continuousAt.mpr fun s =>
        (((holdX_deriv r s).const_mul u).fun_add
          ((ker_deriv r s).const_mul v)).continuousAt).continuousOn
    · exact (continuous_iff_continuousAt.mpr fun s =>
        (((holdW_deriv p l s).const_mul u).fun_add
          ((decay_deriv 1 s).const_mul v)).continuousAt).continuousOn
    · intro s _
      refine (((holdX_deriv r s).const_mul u).fun_add
        ((ker_deriv r s).const_mul v)).congr_deriv ?_
      rw [← hold_eq r]
      ring
    · intro s _
      refine (((holdW_deriv p l s).const_mul u).fun_add
        ((decay_deriv 1 s).const_mul v)).congr_deriv ?_
      ring
  · rw [slideX_zero, velocity_zero r]
    field_simp
  · rw [slideW_zero, filterSlope_zero]
    field_simp
  · constructor
    · exact (continuous_iff_continuousAt.mpr fun s =>
        (((slideX_deriv r T s).const_mul u).fun_add
          ((velocity_deriv r T s).const_mul (v / (p+l)))).continuousAt).continuousOn
    · exact (continuous_iff_continuousAt.mpr fun s =>
        (((slideW_deriv r T s).const_mul u).fun_add
          ((filterSlope_deriv r T s).const_mul (v / (p+l)))).continuousAt).continuousOn
    · intro s _
      refine (((slideX_deriv r T s).const_mul u).fun_add
        ((velocity_deriv r T s).const_mul (v / (p+l)))).congr_deriv ?_
      unfold velocity
      ring
    · intro s _
      refine (((slideW_deriv r T s).const_mul u).fun_add
        ((filterSlope_deriv r T s).const_mul (v / (p+l)))).congr_deriv ?_
      unfold filterSlope
      field_simp
      ring

def multiplier (p l T t : ℝ) : ℝ := filterSlope p l T t / (p+l)

/-- Lower bound from integrating against the second column of the hold. -/
theorem multiplier_lower (r : Rates p l) (T : ℝ) (ht : 0 ≤ t) :
    -(l / (1-p)) < multiplier p l T t := by
  let c := (p+l) * (l / (1-p))
  let f (s : ℝ) := filterSlope p l T s + c
  have hp := add_pos r.hp r.hl
  have hd (s : ℝ) :
      HasDerivAt f ((p+l) * l * (1 / (1-p) - ker p s) - 1 * f s) s := by
    refine ((filterSlope_deriv r T s).add_const c).congr_deriv ?_
    dsimp only [f,c]
    ring
  have mono := rise_on (a := 0) (b := t) (fun s => weighted_deriv (hd s))
    (fun _ h => mul_pos (exp_pos _) (mul_pos (mul_pos hp r.hl) (sub_pos.mpr (ker_lt r h.1.le))))
  have h₀ : 0 < f 0 := by
    unfold f c
    rw [filterSlope_zero]
    exact add_pos (mul_pos hp (exp_pos _)) (mul_pos hp (div_pos r.hl r.hg))
  have hl := (mul_pos (exp_pos _) h₀).trans_le
    (mono.monotoneOn (left_mem_Icc.mpr ht) (right_mem_Icc.mpr ht) ht)
  have ht' : 0 < f t := pos_of_mul_pos_right hl (exp_pos _).le
  rw [multiplier,lt_div_iff₀ hp]
  unfold f c at ht'
  linarith only [ht']

theorem multiplier_bounds (r : Rates p l) (hT : 0 < T) (ht : 0 ≤ t)
    (hz : velocity p l T t = 0) : multiplier p l T t ∈ Ioo (-1) 0 := by
  have low : l / (1-p) < 1 := (div_lt_iff₀ r.hg).mpr (by rw [one_mul]; exact r.gap)
  exact ⟨(neg_lt_neg low).trans (multiplier_lower r T ht),
    div_neg_of_neg_of_pos (slope_at_nonpos r hT ht hz.le) (add_pos r.hp r.hl)⟩

/-- Return in the basis (−1,−p), (0,1). -/
def blockMap (p l T t : ℝ) : (ℝ × ℝ) →L[ℝ] (ℝ × ℝ) :=
  let u := ContinuousLinearMap.fst ℝ ℝ ℝ
  let v := ContinuousLinearMap.snd ℝ ℝ ℝ
  let x := slideX p l T t • u + (velocity p l T t / (p+l)) • v
  let w := slideW p l T t • u + multiplier p l T t • v
  (-x).prod (w - p • x)

theorem blockMap_apply (p l T t u v : ℝ) :
    blockMap p l T t (u,v) =
      (-(slideX p l T t * u + velocity p l T t / (p+l) * v),
       slideW p l T t * u + multiplier p l T t * v -
         p * (slideX p l T t * u + velocity p l T t / (p+l) * v)) := rfl

theorem Block.endpoint {A V X W : ℝ → ℝ}
    (h : Block p l T t u v A V X W) (r : Rates p l) (ht : 0 ≤ t) (hT : t ≤ T) :
    blockMap p l T t (u,v) = (-X t, W t - p * X t) := by
  obtain ⟨hx,hw⟩ := h.unique (explicit_block r T t u v) ht hT
  rw [blockMap_apply,hx,hw,multiplier]
  congr 1 <;> ring

theorem blockMap_diagonal (r : Rates p l) (hT : 0 < T) (ht : t ∈ Icc 0 b)
    (hz : velocity p l T t = 0) (z : ℝ × ℝ) :
    blockMap p l T t z = (-height p l b T * z.1, multiplier p l T t * z.2) := by
  rcases z with ⟨u,v⟩
  rw [blockMap_apply,hz,height_at_peak r hT ht hz,sub_eq_zero.mp hz]
  dsimp only
  congr 1 <;> ring

/-- The linear response has the stated diagonal form at the peak,
for any solution satisfying the hold and slide equations. -/
theorem Block.diagonal {A V X W : ℝ → ℝ} (h : Block p l T t u v A V X W)
    (r : Rates p l) (ht : t ∈ Ioo 0 b) (hT : b < T) (hz : velocity p l T t = 0) :
    (-X t, W t - p * X t) = (-height p l b T * u, multiplier p l T t * v) := by
  rw [← h.endpoint r ht.1.le (ht.2.trans hT).le]
  exact blockMap_diagonal r ((ht.1.trans ht.2).trans hT) (Ioo_subset_Icc_self ht) hz (u,v)

namespace Signs
variable {T₀ T₁ s : ℝ} (h : Signs p l T₀ T₁ s b)
include h

theorem bracket_block (hT : T ∈ Icc T₀ T₁) :
    ∃ t ∈ Ioo 0 b, velocity p l T t = 0 ∧ multiplier p l T t ∈ Ioo (-1) 0 ∧
      ∀ z : ℝ × ℝ, blockMap p l T t z = (-height p l b T * z.1, multiplier p l T t * z.2) := by
  obtain ⟨t,⟨ht,hz⟩,_⟩ := h.peak hT
  have hp := h.start_pos.trans_le hT.1
  exact ⟨t,ht,hz,multiplier_bounds h.toRates hp ht.1.le hz,
    blockMap_diagonal h.toRates hp (Ioo_subset_Icc_self ht) hz⟩

/-- The critical block has multiplier −1. Every longer time in the
bracket has a strictly expanding first coordinate. -/
theorem critical_block :
    ∃ T ∈ Ioo T₀ T₁, height p l b T = 1 ∧
      (∃ t ∈ Ioo 0 b, multiplier p l T t ∈ Ioo (-1) 0 ∧
        ∀ z : ℝ × ℝ, blockMap p l T t z = (-z.1, multiplier p l T t * z.2)) ∧
      (∀ U ∈ Ico T₀ T, height p l b U < 1) ∧
      ∀ U ∈ Ioc T T₁, 1 < height p l b U := by
  obtain ⟨T,⟨hT,he⟩,_⟩ := h.critical
  obtain ⟨t,ht,_,hm,hd⟩ := h.bracket_block (Ioo_subset_Icc_self hT)
  have mono := height_strictMono h.toRates h.sample_pos.le
  have hp := h.start_pos.trans hT.1
  refine ⟨T,hT,he,⟨t,ht,hm,?_⟩,?_,?_⟩
  · intro z
    simpa [he] using hd z
  · intro U hU
    exact (mono (h.start_pos.trans_le hU.1).le hp.le hU.2).trans_eq he
  · intro U hU
    exact he.symm.trans_lt (mono hp.le (hp.trans hU.1).le hU.1)

end Signs
end SDM.Shooting
end
end

-- BlockDef
section
/-! ## Return under a periodic moving point delay

Work in the clock scaled by the insulin clearance rate. A leg is
classical away from its endpoints. The input may jump at block boundaries.
-/
noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology
namespace SDM.Shooting

structure NLeg (p b : ℝ) (J sample X W : ℝ → ℝ) : Prop where
  cx : ContinuousOn X (Icc 0 b)
  cw : ContinuousOn W (Icc 0 b)
  dx : ∀ s ∈ Ioo 0 b, HasDerivAt X (W s * (1 + X s) - p * X s) s
  dw : ∀ s ∈ Ioo 0 b, HasDerivAt W (-J (sample s) - W s) s

structure NBlock (p T t u v : ℝ) (J A V X W : ℝ → ℝ) : Prop where
  x₀ : A 0 = -u
  w₀ : V 0 = -p * u + v
  hold : NLeg p T J (fun _ => -u) A V
  xT : X 0 = A T
  wT : W 0 = V T
  slide : NLeg p t J A X W

def NEnd (p T t : ℝ) (J : ℝ → ℝ) (z y : ℝ × ℝ) : Prop :=
  ∃ A V X W, NBlock p T t z.1 z.2 J A V X W ∧ y = (-X t, W t - p * X t)

def LocalReturn (p T t : ℝ) (J : ℝ → ℝ) (R : ℝ × ℝ → ℝ × ℝ) : Prop :=
  ∀ᶠ z in 𝓝 (0 : ℝ × ℝ), NEnd p T t J z (R z)

end SDM.Shooting
end
end

-- PhysicalEscape
section
/-!
# From return samples to physical instability

The input histories and the sampled outputs require opposite norm
comparisons. Both constants are independent of the number of periods.
An expanding return therefore forces physical escape for a single law.
Even a multiplier of −1 rules out an exponential estimate for that law,
on every neighborhood of the equilibrium.
-/

noncomputable section
open Real Set Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability SDM.Excursion
open scoped Topology
namespace SDM.Shooting

/-- A uniform estimate for the current concentrations, with arbitrary decay rate. -/
def CurrentBound (p : Params) (B C D ρ : ℝ) : Prop :=
  ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
    History p g i → AELaw p μ → Solution p g i μ x →
    ∀ δ : ℝ, 0 ≤ δ → Near p B C g i δ →
    ∀ t : ℝ, 0 ≤ t → |(x t).1 - B| + |(x t).2 - C| ≤ D * δ * exp (-ρ * t)

/-- The corresponding local estimate for a single law. -/
def LocalCurrentBound (p : Params) (B C : ℝ) (μ : ℝ → Measure ℝ) (D ρ δ₀ : ℝ) : Prop :=
  ∀ (g i : ℝ → ℝ) (x : ℝ → ℝ × ℝ), History p g i → Solution p g i μ x →
    ∀ δ ∈ Ioo 0 δ₀, Near p B C g i δ →
    ∀ t : ℝ, 0 ≤ t → |(x t).1 - B| + |(x t).2 - C| ≤ D * δ * exp (-ρ * t)

/-- The samples are spaced by P in physical time. The map R acts on
normalized coordinates, whereas the data and observations are physical. -/
def SampledReturn (p : Params) (B C P : ℝ) (μ : ℝ → Measure ℝ) (R : ℝ × ℝ → ℝ × ℝ) : Prop :=
  ∃ A K : ℝ, 0 < A ∧ 0 < K ∧ ∀ᶠ z in 𝓝 (0 : ℝ × ℝ),
    ∃ g i x, History p g i ∧ Solution p g i μ x ∧ Near p B C g i (A * ‖z‖) ∧
      ∀ n : ℕ, ‖R^[n] z‖ ≤ K * (|(x (n * P)).1 - B| + |(x (n * P)).2 - C|)

variable {p : Params} {B C P : ℝ} {μ : ℝ → Measure ℝ}
  {R : ℝ × ℝ → ℝ × ℝ} {M : (ℝ × ℝ) →L[ℝ] (ℝ × ℝ)}

/-- Size of the prescribed constant histories in terms of the starting vector. -/
theorem return_history_bound (p : Params) (hB : 0 < B) (C : ℝ) :
    ∃ A : ℝ, 0 < A ∧ ∀ z : ℝ × ℝ, Near p B C
      (fun _ => B * (1 - z.1)) (fun _ => C - p.c / p.a * (z.2 - damp p B * z.1))
      (A * ‖z‖) := by
  refine ⟨B + |p.c / p.a| * (1 + |damp p B|), by positivity, ?_⟩
  intro z s _
  have hu : |z.1| ≤ ‖z‖ := by simpa only [Real.norm_eq_abs] using norm_fst_le z
  have hv : |z.2| ≤ ‖z‖ := by simpa only [Real.norm_eq_abs] using norm_snd_le z
  have hw : |z.2 - damp p B * z.1| ≤ (1 + |damp p B|) * ‖z‖ := by
    refine (abs_sub _ _).trans ?_
    rw [abs_mul, add_mul, one_mul]
    exact add_le_add hv (mul_le_mul_of_nonneg_left hu (abs_nonneg _))
  rw [show B * (1 - z.1) - B = -(B * z.1) by ring, sub_right_comm C, sub_self,
    zero_sub, abs_neg, abs_neg, abs_mul, abs_of_pos hB, abs_mul, add_mul, mul_assoc]
  exact add_le_add (mul_le_mul_of_nonneg_left hu hB.le)
    (mul_le_mul_of_nonneg_left hw (abs_nonneg _))

/-- A single conversion factor bounds all normalized samples, regardless
of how far the solution has moved from equilibrium. -/
theorem return_state_bound (p : Params) (hB : 0 < B) (C : ℝ) :
    ∃ K : ℝ, 0 < K ∧ ∀ G I : ℝ,
      ‖(-(G / B - 1), p.a / p.c * (C - I) - damp p B * (G / B - 1))‖ ≤
        K * (|G - B| + |I - C|) := by
  refine ⟨(1 + |damp p B|) * (1 / B) + |p.a / p.c|, by positivity, ?_⟩
  intro G I
  have hq : |G / B - 1| ≤ 1 / B * (|G - B| + |I - C|) := by
    rw [show G / B - 1 = 1 / B * (G - B) by field_simp,
      abs_mul, abs_of_pos (one_div_pos.mpr hB)]
    exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_right (abs_nonneg _)) (by positivity)
  have hw : |p.a / p.c * (C - I)| ≤ |p.a / p.c| * (|G - B| + |I - C|) := by
    rw [abs_mul, abs_sub_comm C I]
    exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_left (abs_nonneg _)) (abs_nonneg _)
  have hd := mul_le_mul_of_nonneg_left hq (abs_nonneg (damp p B))
  rw [Prod.norm_mk, norm_neg, Real.norm_eq_abs, Real.norm_eq_abs]
  refine max_le ?_ ((abs_sub _ _).trans ?_)
  · linarith only [hq, hw, hd, abs_nonneg (p.a / p.c * (C - I)),
      mul_nonneg (abs_nonneg (damp p B)) (abs_nonneg (G / B - 1))]
  · rw [abs_mul (damp p B)]
    linarith only [hw, hd, hq, abs_nonneg (G / B - 1)]

/-- One fixed delay law and one physical escape radius suffice for
arbitrarily small initial histories. -/
theorem SampledReturn.escape {g r : ℝ} (sample : SampledReturn p B C P μ R)
    (hg : 1 < g) (hr : |r| ≤ 1) (fix : R 0 = 0) (der : HasFDerivAt R (returnDiag g r) 0) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ δ : ℝ, 0 < δ →
      ∃ a b x, History p a b ∧ Solution p a b μ x ∧ Near p B C a b δ ∧
        ∃ n : ℕ, ε ≤ |(x (n * P)).1 - B| + |(x (n * P)).2 - C| := by
  obtain ⟨A, K, hA, hK, samples⟩ := sample
  obtain ⟨η, hη, realize⟩ := Metric.eventually_nhds_iff.mp samples
  obtain ⟨ε, hε, _, escape⟩ := return_axis_instability hg hr fix der
    (by rw [sub_self, norm_zero]; exact div_nonneg (sub_nonneg.mpr hg.le) (by norm_num))
  refine ⟨ε / K, div_pos hε hK, ?_⟩
  intro δ hδ
  obtain ⟨z, _, _, hz, n, ex⟩ := escape (min η (δ / A)) (lt_min hη (div_pos hδ hA))
  obtain ⟨h₁, h₂⟩ := lt_min_iff.mp hz
  obtain ⟨a, b, x, hist, sol, near, observe⟩ :=
    realize (show dist z 0 < η by rwa [dist_zero_right])
  exact ⟨a, b, x, hist, sol, fun s hs => (near s hs).trans ((lt_div_iff₀' hA).mp h₂).le,
    n, (div_le_iff₀' hK).mpr (ex.trans (observe n))⟩

theorem SampledReturn.not_lyapunov {g r : ℝ} (sample : SampledReturn p B C P μ R)
    (h : Valid p) (law : AELaw p μ) (hP : 0 ≤ P) (hg : 1 < g) (hr : |r| ≤ 1)
    (fix : R 0 = 0) (der : HasFDerivAt R (returnDiag g r) 0) : ¬Lyapunov p B C := by
  intro stable
  obtain ⟨ε, hε, escape⟩ := sample.escape hg hr fix der
  obtain ⟨δ, hδ, stays⟩ := stable ε hε
  obtain ⟨a, b, x, hist, sol, near, n, ex⟩ := escape δ hδ
  exact ex.not_gt (stays a b μ x hist law sol near (n * P) (by positivity) _
    ⟨sub_le_self _ h.hT.le, le_rfl⟩)

/-- A local estimate in continuous time would imply geometric decay of
the return iterates with ratio exp (−ρ P). -/
theorem SampledReturn.no_local_exponential {v : ℝ × ℝ} (sample : SampledReturn p B C P μ R)
    (hP : 0 < P) (fix : R 0 = 0) (der : HasFDerivAt R M 0) (hv : v ≠ 0) (flip : M v = -v) :
    ¬∃ D ρ δ₀ : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < δ₀ ∧ LocalCurrentBound p B C μ D ρ δ₀ := by
  rintro ⟨D, ρ, δ₀, hD, hρ, hδ, bound⟩
  obtain ⟨A, K, hA, hK, samples⟩ := sample
  obtain ⟨η, hη, realize⟩ := Metric.eventually_nhds_iff.mp samples
  refine return_no_geometric fix der hv flip
    ⟨K * D * A, exp (-ρ * P), min η (δ₀ / A), by positivity, exp_pos _,
      exp_lt_one_iff.mpr (mul_neg_of_neg_of_pos (neg_neg_of_pos hρ) hP),
      lt_min hη (div_pos hδ hA), ?_⟩
  intro z hz n
  by_cases hzero : z = 0
  · have h₀ : R^[n] 0 = 0 := Function.IsFixedPt.iterate fix n
    simp [hzero, h₀]
  obtain ⟨h₁, h₂⟩ := lt_min_iff.mp hz
  obtain ⟨a, b, x, hist, sol, near, observe⟩ :=
    realize (show dist z 0 < η by rwa [dist_zero_right])
  have hx := bound a b x hist sol (A * ‖z‖)
    ⟨mul_pos hA (norm_pos_iff.mpr hzero), (lt_div_iff₀' hA).mp h₂⟩ near (n * P) (by positivity)
  refine (observe n).trans ((mul_le_mul_of_nonneg_left hx hK.le).trans ?_)
  rw [← exp_nat_mul, mul_left_comm (-ρ) (n : ℝ) P]
  exact le_of_eq (by ring)

theorem SampledReturn.no_exponential {v : ℝ × ℝ} (sample : SampledReturn p B C P μ R)
    (law : AELaw p μ) (hP : 0 < P) (fix : R 0 = 0) (der : HasFDerivAt R M 0)
    (hv : v ≠ 0) (flip : M v = -v) :
    ¬∃ D ρ : ℝ, 0 < D ∧ 0 < ρ ∧ CurrentBound p B C D ρ := by
  rintro ⟨D, ρ, hD, hρ, bound⟩
  exact sample.no_local_exponential hP fix der hv flip
    ⟨D, ρ, 1, hD, hρ, one_pos, fun a b x hist sol δ hδ => bound a b μ x hist law sol δ hδ.1.le⟩

end SDM.Shooting
end
end

-- LocalBounds
section
/-! ## Local and global decay tests with free constants -/
noncomputable section
open Set Real MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability SDM.Shooting
namespace SDM.Excursion

def SmallDecay (β T : ℝ) (J : ℝ → ℝ) : Prop :=
  ∃ D ρ K rate : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < K ∧ 0 < rate ∧
  ∀ q Z : ℝ → ℝ, Path β T J q Z → ∀ r : ℝ, 0 < r → r ≤ ρ →
    (∀ t ∈ Icc 0 D, |q t| + |Z t| ≤ r/2) →
    ∀ t, 0 ≤ t → |q t| + |Z t| ≤ K*r*exp (-rate*t)

def LocalDecay (p : Params) (B C : ℝ) : Prop :=
  ∃ D ρ δ₀ : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < δ₀ ∧
    ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ ∈ Ioo 0 δ₀, Near p B C G I δ →
      ∀ t, 0 ≤ t → |G t - B| + |I t - C| ≤ D * δ * exp (-ρ * t)

def LocalSegments (p : Params) (B C : ℝ) : Prop :=
  ∃ D ρ δ₀ : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < δ₀ ∧
    ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
    History p g i → AELaw p μ → Solution p g i μ x →
    ∀ δ ∈ Ioo 0 δ₀, Near p B C g i δ →
    ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
      |(x s).1 - B| + |(x s).2 - C| ≤ D * δ * exp (-ρ * t)

def Exponential (p : Params) (B C : ℝ) : Prop :=
  ∃ D ρ : ℝ, 0 < D ∧ 0 < ρ ∧ CurrentBound p B C D ρ

end SDM.Excursion
end
end

-- ReturnAux
section
/-!
# Uniqueness of the nonlinear return

The filter is uniquely determined by the samples. Once the filter is
known, the equation for glucose is scalar and linear in glucose. On each
leg the difference of two solutions therefore vanishes by an integrating
factor, even if the input changes discontinuously between legs.
-/

noncomputable section
open Real Set
namespace SDM.Shooting

variable {p b T t u v : ℝ} {J : ℝ → ℝ}

/-- The derivative is only needed on the open interval. -/
private theorem scalar_unique_on_leg {x y k : ℝ → ℝ}
    (cx : ContinuousOn x (Icc 0 b)) (cy : ContinuousOn y (Icc 0 b))
    (ck : ContinuousOn k (Icc 0 b)) (init : x 0 = y 0)
    (hd : ∀ s ∈ Ioo 0 b, HasDerivAt (fun r => x r - y r) (-k s * (x s - y s)) s) :
    EqOn x y (Icc 0 b) := by
  intro t ht
  rcases ht.1.eq_or_lt with he | hp
  · rwa [← he]
  let f (s : ℝ) := k (min (max s 0) b)
  have cf : Continuous f := ck.comp_continuous
    ((continuous_id.max continuous_const).min continuous_const)
    (fun _ => ⟨le_min (le_max_right _ _) (ht.1.trans ht.2), min_le_right _ _⟩)
  let K (s : ℝ) := exp (∫ r in (0 : ℝ)..s, f r)
  have dk (s : ℝ) : HasDerivAt K (K s * f s) s :=
    (intervalIntegral.integral_hasDerivAt_right (cf.intervalIntegrable 0 s)
      cf.stronglyMeasurable.stronglyMeasurableAtFilter cf.continuousAt).exp
  have cK : Continuous K := continuous_iff_continuousAt.mpr fun s => (dk s).continuousAt
  let D (s : ℝ) := K s * (x s - y s)
  have cd : ContinuousOn D (Icc 0 t) :=
    (cK.continuousOn.mul (cx.sub cy)).mono (Icc_subset_Icc le_rfl ht.2)
  have dd (s : ℝ) (hs : s ∈ Ioo 0 t) : HasDerivAt D 0 s := by
    have hb := hs.2.trans_le ht.2
    refine ((dk s).fun_mul (hd s ⟨hs.1, hb⟩)).congr_deriv ?_
    simp only [f, max_eq_left hs.1.le, min_eq_left hb.le]
    ring
  obtain ⟨s, _, he⟩ := exists_hasDerivAt_eq_slope D (fun _ => 0) hp cd dd
  have hz : D 0 = 0 := by simp [D, init]
  rw [hz, sub_zero, sub_zero] at he
  have h0 : D t = 0 := (div_eq_zero_iff.mp he.symm).resolve_right hp.ne'
  exact sub_eq_zero.mp ((mul_eq_zero.mp h0).resolve_left (exp_pos _).ne')

theorem NLeg.unique {f g X W Y Z : ℝ → ℝ}
    (h : NLeg p b J f X W) (k : NLeg p b J g Y Z) (hf : EqOn f g (Icc 0 b))
    (hx : X 0 = Y 0) (hw : W 0 = Z 0) :
    EqOn X Y (Icc 0 b) ∧ EqOn W Z (Icc 0 b) := by
  have he : EqOn W Z (Icc 0 b) := by
    refine scalar_unique_on_leg h.cw k.cw (k := fun _ => 1) continuousOn_const hw ?_
    intro s hs
    refine ((h.dw s hs).fun_sub (k.dw s hs)).congr_deriv ?_
    rw [hf (Ioo_subset_Icc_self hs)]
    ring
  refine ⟨scalar_unique_on_leg h.cx k.cx (k := fun s => p - W s)
    (continuousOn_const.sub h.cw) hx ?_, he⟩
  intro s hs
  refine ((h.dx s hs).fun_sub (k.dx s hs)).congr_deriv ?_
  rw [he (Ioo_subset_Icc_self hs)]
  ring

theorem NBlock.unique {A V X W A' V' X' W' : ℝ → ℝ}
    (h : NBlock p T t u v J A V X W) (k : NBlock p T t u v J A' V' X' W')
    (ht : 0 ≤ t) (htT : t ≤ T) : X t = X' t ∧ W t = W' t := by
  obtain ⟨cx, cw⟩ := h.hold.unique k.hold (fun _ _ => rfl)
    (h.x₀.trans k.x₀.symm) (h.w₀.trans k.w₀.symm)
  have hT := right_mem_Icc.mpr (ht.trans htT)
  obtain ⟨dx, dw⟩ := h.slide.unique k.slide (cx.mono (Icc_subset_Icc le_rfl htT))
    (h.xT.trans ((cx hT).trans k.xT.symm)) (h.wT.trans ((cw hT).trans k.wT.symm))
  exact ⟨dx (right_mem_Icc.mpr ht), dw (right_mem_Icc.mpr ht)⟩

theorem NEnd.unique {z y w : ℝ × ℝ} (h : NEnd p T t J z y) (k : NEnd p T t J z w)
    (ht : 0 ≤ t) (htT : t ≤ T) : y = w := by
  obtain ⟨A, V, X, W, a, rfl⟩ := h
  obtain ⟨A', V', X', W', a', rfl⟩ := k
  obtain ⟨hx, hw⟩ := a.unique a' ht htT
  rw [hx, hw]

/-- Select the unique endpoint whenever a block exists. The extension by
zero elsewhere has no effect on realizable orbits. -/
def ret (p T t : ℝ) (J : ℝ → ℝ) (z : ℝ × ℝ) : ℝ × ℝ := by
  classical
  exact if h : ∃ y, NEnd p T t J z y then Classical.choose h else 0

theorem NEnd.eq_ret {z y : ℝ × ℝ} (h : NEnd p T t J z y)
    (ht : 0 ≤ t) (htT : t ≤ T) : y = ret p T t J z := by
  have ex : ∃ w, NEnd p T t J z w := ⟨y, h⟩
  rw [ret, dif_pos ex]
  exact h.unique (Classical.choose_spec ex) ht htT

theorem NEnd.iterate {z : ℕ → ℝ × ℝ}
    (h : ∀ n, NEnd p T t J (z n) (z (n+1))) (ht : 0 ≤ t) (htT : t ≤ T)
    (n : ℕ) : z n = (ret p T t J)^[n] (z 0) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [Function.iterate_succ_apply', (h n).eq_ret ht htT, ih]

theorem ret_zero (ht : 0 ≤ t) (htT : t ≤ T) (hJ : J 0 = 0) : ret p T t J 0 = 0 := by
  have leg (b : ℝ) : NLeg p b J (fun _ => 0) (fun _ => 0) (fun _ => 0) := by
    refine ⟨continuousOn_const, continuousOn_const, ?_, ?_⟩
    · intro s _
      simpa using hasDerivAt_const s (0 : ℝ)
    · intro s _
      simpa [hJ] using hasDerivAt_const s (0 : ℝ)
  have hz : NEnd p T t J 0 0 := by
    refine ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, ?_, by simp [Prod.ext_iff]⟩
    exact ⟨by simp, by simp, by simpa using leg T, rfl, rfl, leg t⟩
  exact (hz.eq_ret ht htT).symm

end SDM.Shooting
end
end

-- PeriodicLaw
section
/-! ## A measurable point delay realizing the nonlinear blocks

In each period in the scaled clock, the lag increases from zero to T,
then stays at T for t units. Thus the delayed sample first stays at the
start of the period, then reads the first t units of the same trajectory.
We use the integral equations separately on the two open legs.
-/

noncomputable section
open Real Set Filter MeasureTheory SDM.Excursion SDM.AEModel
open scoped Topology
namespace SDM.Shooting

/-- Coordinates at a return time in the scaled clock. -/
def state (p : Params) (B C : ℝ) (x : ℝ → ℝ × ℝ) (u : ℝ) : ℝ × ℝ :=
  let q := relG p B (fun s => (x s).1) u
  (-q, relZ p C (fun s => (x s).2) u - damp p B * q)

/-- The law in physical time, including its value at each reset. -/
def jumpLaw (p : Params) (T t r : ℝ) : Measure ℝ :=
  Measure.dirac (min T (r * p.c - ⌊r * p.c / (T + t)⌋ * (T + t)) / p.c)

variable {p : Params} {B C T t : ℝ}

/-- The moving point delay is measurable even at its jumps. -/
theorem jumpLaw_measurable (p : Params) (T t : ℝ) : Measurable (jumpLaw p T t) := by
  have hr : Measurable (fun r : ℝ => r * p.c) := measurable_id.mul measurable_const
  have hf : Measurable (fun r : ℝ => (⌊r * p.c / (T + t)⌋ : ℝ)) :=
    (measurable_of_countable (Int.cast : ℤ → ℝ)).comp
      (Int.measurable_floor.comp (hr.div measurable_const))
  exact Measure.measurable_dirac.comp
    ((measurable_const.min (hr.sub (hf.mul measurable_const))).div measurable_const)

theorem jumpLaw_admissible (h : Valid p) (ht : 0 < t) (htT : t ≤ T) (hT : T ≤ horizon p) :
    AELaw p (jumpLaw p T t) := by
  apply of_law (jumpLaw_measurable p T t)
  refine ⟨fun _ _ => inferInstanceAs (IsProbabilityMeasure (Measure.dirac _)), ?_⟩
  intro r _
  rw [jumpLaw, ae_dirac_eq, eventually_pure]
  have hP := add_pos (ht.trans_le htT) ht
  have hf := (le_div_iff₀ hP).mp (Int.floor_le (r * p.c / (T + t)))
  exact ⟨div_nonneg (le_min (ht.le.trans htT) (sub_nonneg.mpr hf)) h.hc.le,
    (div_le_iff₀ h.hc).mpr ((min_le_left _ _).trans hT)⟩

private theorem jumpLaw_phase (h : Valid p) (hP : 0 < T + t) (n : ℕ)
    {s : ℝ} (hs : s ∈ Ico 0 (T + t)) :
    jumpLaw p T t ((n * (T + t) + s) / p.c) = Measure.dirac (min T s / p.c) := by
  have hf : ⌊(n * (T + t) + s) / (T + t)⌋ = (n : ℤ) := by
    rw [Int.floor_eq_iff, Int.cast_natCast, le_div_iff₀ hP, div_lt_iff₀ hP]
    exact ⟨le_add_of_nonneg_right hs.1, by linarith only [hs.2]⟩
  rw [jumpLaw, div_mul_cancel₀ _ h.hc.ne', hf, Int.cast_natCast, add_sub_cancel_left]

/-- Recover the classical equation only in the open part of a leg.
No continuity across either adjacent switch is required of the forcing. -/
private theorem leg_deriv {f F : ℝ → ℝ} {a b : ℝ} (ha : 0 ≤ a)
    (hc : ContinuousOn F (Icc a b))
    (ac : ∀ R, 0 ≤ R → AbsolutelyContinuousOnInterval f 0 R)
    (hd : ∀ᵐ r : ℝ, r ∈ Ioo a b → HasDerivAt f (F r) r)
    (r : ℝ) (hr : r ∈ Ioo a b) : HasDerivAt f (F r) r := by
  have hi : IntervalIntegrable F volume a r := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hr.1.le]
    exact hc.mono (Icc_subset_Icc le_rfl hr.2.le)
  have hf := intervalIntegral.integral_hasDerivAt_right hi
    ((hc.mono Ioo_subset_Icc_self).stronglyMeasurableAtFilter isOpen_Ioo r hr)
    (hc.continuousAt (Icc_mem_nhds hr.1 hr.2))
  apply (hf.const_add (f a)).congr_of_eventuallyEq
  filter_upwards [Ioo_mem_nhds hr.1 hr.2] with u hu
  have he : (∫ s in a..u, F s) = ∫ s in a..u, deriv f s := by
    apply intervalIntegral.integral_congr_ae
    filter_upwards [hd] with s hs hsu
    rw [uIoc_of_le hu.1.le] at hsu
    exact (hs ⟨hsu.1, hsu.2.trans_lt hu.2⟩).deriv.symm
  have hac : AbsolutelyContinuousOnInterval f a u := by
    apply (ac u (ha.trans hu.1.le)).mono
    rw [uIcc_of_le hu.1.le, uIcc_of_le (ha.trans hu.1.le)]
    exact Icc_subset_Icc ha le_rfl
  rw [he, hac.integral_deriv_eq_sub, add_sub_cancel]

variable {g i : ℝ → ℝ} {x : ℝ → ℝ × ℝ} {μ : ℝ → Measure ℝ} {a b : ℝ}

/-- On a leg starting at a with continuous normalized sample time S,
the physical equations are classical at each interior point. -/
private theorem sampled_derivs (h : Valid p) (sol : Solution p g i μ x)
    (ha : 0 ≤ a) {S : ℝ → ℝ} (cs : Continuous S) (ns : ∀ s ∈ Icc 0 b, 0 ≤ S s)
    (lag : ∀ s ∈ Ioo 0 b, μ ((a + s) / p.c) = Measure.dirac ((a + s) / p.c - S s / p.c))
    (s : ℝ) (hs : s ∈ Ioo 0 b) :
    let r := (a + s) / p.c
    HasDerivAt (fun u => (x u).1) (p.b - p.e * (x r).1 - p.a * (x r).1 * (x r).2) r ∧
    HasDerivAt (fun u => (x u).2) (p.d * p.hill (x (S s / p.c)).1 - p.c * (x r).2) r := by
  have hc := h.hc
  have ha' := div_nonneg ha hc.le
  let L := Icc (a / p.c) ((a + b) / p.c)
  have hx : ContinuousOn x L := sol.cont.mono fun _ hu =>
    (neg_nonpos.mpr h.hT.le).trans (ha'.trans hu.1)
  have hr : (a + s) / p.c ∈ Ioo (a / p.c) ((a + b) / p.c) :=
    ⟨(div_lt_div_iff_of_pos_right hc).mpr (lt_add_of_pos_right _ hs.1),
      (div_lt_div_iff_of_pos_right hc).mpr (add_lt_add_right hs.2 _)⟩
  constructor
  · have cf : ContinuousOn
        (fun u => p.b - p.e * (x u).1 - p.a * (x u).1 * (x u).2) L :=
      (continuousOn_const.sub (continuousOn_const.mul hx.fst)).sub
        ((continuousOn_const.mul hx.fst).mul hx.snd)
    refine leg_deriv ha' cf sol.acG ?_ _ hr
    filter_upwards [sol.glucose] with u hu hu'
    exact hu (ha'.trans_lt hu'.1)
  · let D (u : ℝ) := S (u * p.c - a) / p.c
    have cD : Continuous D := by unfold D; fun_prop
    have hm : MapsTo D L (Ici (-p.T)) := by
      intro u hu
      have hv : u * p.c - a ∈ Icc 0 b :=
        ⟨sub_nonneg.mpr ((div_le_iff₀ hc).mp hu.1),
          by linarith only [(le_div_iff₀ hc).mp hu.2]⟩
      exact (neg_nonpos.mpr h.hT.le).trans (div_nonneg (ns _ hv) hc.le)
    have cf : ContinuousOn (fun u => p.d * p.hill (x (D u)).1 - p.c * (x u).2) L :=
      (continuousOn_const.mul ((hill_cont h).comp_continuousOn
        (sol.cont.comp cD.continuousOn hm).fst)).sub (continuousOn_const.mul hx.snd)
    have he : D ((a + s) / p.c) = S s / p.c := by
      unfold D
      rw [div_mul_cancel₀ _ hc.ne', add_sub_cancel_left]
    rw [← he]
    refine leg_deriv ha' cf sol.acI ?_ _ hr
    filter_upwards [sol.insulin] with u hu hu'
    have hv : u * p.c - a ∈ Ioo 0 b :=
      ⟨sub_pos.mpr ((div_lt_iff₀ hc).mp hu'.1),
        by linarith only [(lt_div_iff₀ hc).mp hu'.2]⟩
    have e := lag _ hv
    rw [add_sub_cancel, mul_div_cancel_right₀ _ hc.ne'] at e
    simpa only [e, integral_dirac, sub_sub_cancel, D] using hu (ha'.trans_lt hu'.1)

/-- Scale the two physical equations along one leg. -/
private theorem sampled_leg (h : Valid p) (eq : Equilibrium p B C) (sol : Solution p g i μ x)
    (ha : 0 ≤ a) {S : ℝ → ℝ} (cs : Continuous S) (ns : ∀ s ∈ Icc 0 b, 0 ≤ S s)
    (lag : ∀ s ∈ Ioo 0 b, μ ((a + s) / p.c) = Measure.dirac ((a + s) / p.c - S s / p.c)) :
    NLeg (damp p B) b (signal p B)
      (fun s => relG p B (fun u => (x u).1) (S s))
      (fun s => relG p B (fun u => (x u).1) (a + s))
      (fun s => relZ p C (fun u => (x u).2) (a + s)) := by
  have hc := h.hc
  have hb := eq.hB
  have hx : ContinuousOn (fun s => x ((a + s) / p.c)) (Icc 0 b) := by
    refine sol.cont.comp' (by fun_prop) ?_
    exact fun _ hs => (neg_nonpos.mpr h.hT.le).trans (div_nonneg (add_nonneg ha hs.1) hc.le)
  have dt (s : ℝ) : HasDerivAt (fun v => (a + v) / p.c) (1 / p.c) s :=
    ((hasDerivAt_id' s).const_add a).div_const p.c
  have hd := sampled_derivs h sol ha cs ns lag
  refine ⟨(hx.fst.div_const _).sub continuousOn_const,
    continuousOn_const.mul (continuousOn_const.sub hx.snd), ?_, ?_⟩
  · intro s hs
    refine ((((hd s hs).1.comp s (dt s)).div_const B).sub_const 1).congr_deriv ?_
    unfold damp relG relZ
    field_simp
    linear_combination eq.glucose * (x ((a + s) / p.c)).1
  · intro s hs
    refine ((((hd s hs).2.comp s (dt s)).const_sub C).const_mul (p.a / p.c)).congr_deriv ?_
    have val : B * (1 + relG p B (fun u => (x u).1) (S s)) = (x (S s / p.c)).1 := by
      rw [relG, add_sub_cancel, mul_div_cancel₀ _ hb.ne']
    rw [signal, val, relZ]
    field_simp
    linear_combination -p.a * eq.insulin

/-- One period consists of a hold followed by a slide. Their values
agree at the common boundary by construction. -/
theorem jumpLaw_block (h : Valid p) (eq : Equilibrium p B C) (ht : 0 < t) (htT : t ≤ T)
    (sol : Solution p g i (jumpLaw p T t) x) (n : ℕ) :
    NEnd (damp p B) T t (signal p B)
      (state p B C x (n * (T + t))) (state p B C x ((n + 1 : ℝ) * (T + t))) := by
  let a := (n : ℝ) * (T + t)
  let G := relG p B (fun u => (x u).1)
  let Z := relZ p C (fun u => (x u).2)
  have hT := ht.trans_le htT
  have hP := add_pos hT ht
  have ha : 0 ≤ a := mul_nonneg (Nat.cast_nonneg n) hP.le
  have hold : NLeg (damp p B) T (signal p B) (fun _ => G a)
      (fun s => G (a + s)) (fun s => Z (a + s)) := by
    refine sampled_leg h eq sol ha (S := fun _ => a) continuous_const (fun _ _ => ha) ?_
    intro s hs
    have hi : s ∈ Ico 0 (T + t) := ⟨hs.1.le, hs.2.trans (lt_add_of_pos_right _ ht)⟩
    rw [div_sub_div_same, add_sub_cancel_left]
    simpa only [min_eq_right hs.2.le] using jumpLaw_phase h hP n hi
  have slide : NLeg (damp p B) t (signal p B) (fun s => G (a + s))
      (fun s => G (a + T + s)) (fun s => Z (a + T + s)) := by
    refine sampled_leg h eq sol (add_nonneg ha hT.le) (S := fun s => a + s)
      (continuous_const.add continuous_id') (fun _ hs => add_nonneg ha hs.1) ?_
    intro s hs
    have hi : T + s ∈ Ico 0 (T + t) :=
      ⟨add_nonneg hT.le hs.1.le, add_lt_add_right hs.2 _⟩
    rw [div_sub_div_same, show a + T + s - (a + s) = T by ring, add_assoc]
    simpa only [min_eq_left (le_add_of_nonneg_right hs.1.le)] using jumpLaw_phase h hP n hi
  change NEnd _ _ _ _ (-G a, Z a - damp p B * G a) _
  refine ⟨fun s => G (a + s), fun s => Z (a + s),
    fun s => G (a + T + s), fun s => Z (a + T + s), ⟨?_, ?_, ?_, ?_, ?_, slide⟩, ?_⟩
  · simp
  · simp only [add_zero]
    ring
  · simpa only [neg_neg] using hold
  · rw [add_zero]
  · rw [add_zero]
  · rw [show (n + 1 : ℝ) * (T + t) = a + T + t by unfold a; ring]
    rfl

/-- The same measurable law realizes a block at every return, for every
solution and every initial history. -/
theorem jump_blocks (h : Valid p) (_hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (ht : 0 < t) (htT : t ≤ T) (hT : T ≤ horizon p) :
    ∃ μ, AELaw p μ ∧ ∀ g i x, Solution p g i μ x → ∀ n : ℕ,
      NEnd (damp p B) T t (signal p B)
        (state p B C x (n * (T + t))) (state p B C x ((n + 1 : ℝ) * (T + t))) :=
  ⟨jumpLaw p T t, jumpLaw_admissible h ht htT hT, fun _ _ _ sol => jumpLaw_block h eq ht htT sol⟩

end SDM.Shooting
end
end

-- ReturnMap
section
/-!
# Physical realization of the nonlinear return

Take constant histories in the inverse coordinates of the return. Both
concentrations remain positive for all initial states near the origin, so
global well-posedness supplies a trajectory. Every block of this trajectory
determines the next iterate, including after it exits the neighborhood.
-/

noncomputable section
open Set Filter MeasureTheory SDM.Excursion SDM.AEModel SDM.Switching
open scoped Topology
namespace SDM.Shooting

variable {p : Params} {B C T t : ℝ} {μ : ℝ → Measure ℝ}

private theorem initial_state (h : Valid p) (eq : Equilibrium p B C)
    {z : ℝ × ℝ} {x : ℝ → ℝ × ℝ}
    (sol : Solution p (fun _ => B * (1 - z.1))
      (fun _ => C - p.c / p.a * (z.2 - damp p B * z.1)) μ x) :
    state p B C x 0 = z := by
  have hh := sol.history 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have hb := eq.hB
  have ha := h.ha
  have hc := h.hc
  simp only [state, relG, relZ, zero_div, hh]
  apply Prod.ext <;> dsimp only <;> field_simp <;> ring

/-- Any law satisfying the block equations admits the same local return,
and all iterates for a small initial state are realized by one solution. -/
theorem return_of_blocks (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (ht : 0 ≤ t) (htT : t ≤ T) (law : AELaw p μ)
    (steps : ∀ g i x, Solution p g i μ x → ∀ n : ℕ,
      NEnd (damp p B) T t (signal p B) (state p B C x (n * (T + t)))
        (state p B C x ((n + 1 : ℝ) * (T + t)))) :
    LocalReturn (damp p B) T t (signal p B) (ret (damp p B) T t (signal p B)) ∧
    ∀ᶠ z in 𝓝 (0 : ℝ × ℝ),
      History p (fun _ => B * (1 - z.1)) (fun _ => C - p.c / p.a * (z.2 - damp p B * z.1)) ∧
      ∃ x, Solution p (fun _ => B * (1 - z.1))
        (fun _ => C - p.c / p.a * (z.2 - damp p B * z.1)) μ x ∧
        ∀ n : ℕ, state p B C x (n * (T + t)) = (ret (damp p B) T t (signal p B))^[n] z := by
  let G (z : ℝ × ℝ) := B * (1 - z.1)
  let I (z : ℝ × ℝ) := C - p.c / p.a * (z.2 - damp p B * z.1)
  have cg : Continuous G := by unfold G; fun_prop
  have ci : Continuous I := by unfold I; fun_prop
  have hg : Tendsto G (𝓝 0) (𝓝 B) := by simpa [G] using cg.tendsto 0
  have hi : Tendsto I (𝓝 0) (𝓝 C) := by simpa [I] using ci.tendsto 0
  have near : ∀ᶠ z in 𝓝 (0 : ℝ × ℝ),
      History p (fun _ => G z) (fun _ => I z) ∧
      ∃ x, Solution p (fun _ => G z) (fun _ => I z) μ x ∧ state p B C x 0 = z := by
    filter_upwards [hg.eventually (lt_mem_nhds eq.hB), hi.eventually (lt_mem_nhds eq.hC)]
      with z hz hi'
    have data : History p (fun _ => G z) (fun _ => I z) :=
      ⟨continuousOn_const, continuousOn_const, fun _ _ => ⟨hz, hi'⟩⟩
    obtain ⟨x, sol, _⟩ := wellPosed h hγ data law
    exact ⟨data, x, sol, initial_state h eq sol⟩
  constructor
  · unfold LocalReturn
    filter_upwards [near] with z hz
    obtain ⟨_, x, sol, start⟩ := hz
    have first := steps _ _ _ sol 0
    rw [Nat.cast_zero, zero_mul, start] at first
    exact (first.eq_ret ht htT) ▸ first
  · filter_upwards [near] with z hz
    obtain ⟨data, x, sol, start⟩ := hz
    refine ⟨data, x, sol, ?_⟩
    let y (n : ℕ) := state p B C x (n * (T + t))
    have hy (n : ℕ) : NEnd (damp p B) T t (signal p B) (y n) (y (n + 1)) := by
      simpa only [y, Nat.cast_add, Nat.cast_one] using steps _ _ _ sol n
    have y0 : y 0 = z := by simpa [y] using start
    intro n
    exact (NEnd.iterate hy ht htT n).trans (congrArg _ y0)

/-- One admissible law simultaneously realizes every sufficiently small
initial state and every iterate of its nonlinear return map. -/
theorem jump_return (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (ht : 0 < t) (htT : t ≤ T) (hT : T ≤ horizon p) :
    ∃ μ, AELaw p μ ∧
      LocalReturn (damp p B) T t (signal p B) (ret (damp p B) T t (signal p B)) ∧
      ∀ᶠ z in 𝓝 (0 : ℝ × ℝ),
        History p (fun _ => B * (1 - z.1)) (fun _ => C - p.c / p.a * (z.2 - damp p B * z.1)) ∧
        ∃ x, Solution p (fun _ => B * (1 - z.1))
          (fun _ => C - p.c / p.a * (z.2 - damp p B * z.1)) μ x ∧
          ∀ n : ℕ, state p B C x (n * (T + t)) = (ret (damp p B) T t (signal p B))^[n] z := by
  obtain ⟨μ, law, steps⟩ := jump_blocks h hγ eq ht htT hT
  exact ⟨μ, law, return_of_blocks h hγ eq ht.le htT law steps⟩

end SDM.Shooting
end
end

-- BlockDerivative
section
/-!
# Differentiating the return of the nonlinear hold and slide

The filter is a scalar forced equation on each leg. A mean value estimate
at a maximum controls its whole trajectory by one forcing sample. After
bounding the filter, the same estimate absorbs the product term in the
state equation. This gives a uniform first-order expansion on both legs
using only differentiability of the signal at zero.
-/

noncomputable section
open Real Set Filter Asymptotics
open scoped Topology
namespace SDM.Shooting

variable {b k p l T t : ℝ} {J : ℝ → ℝ} {R : ℝ × ℝ → ℝ × ℝ}

/-- Bound the trajectory by the forcing at a single phase. No endpoint
derivatives or continuity of the forcing are needed. -/
private theorem forced_bound {x f : ℝ → ℝ} (hb : 0 ≤ b) (hk : 0 ≤ k)
    (cx : ContinuousOn x (Icc 0 b))
    (dx : ∀ s ∈ Ioo 0 b, HasDerivAt x (f s - k * x s) s) :
    ∃ s ∈ Icc 0 b, ∀ u ∈ Icc 0 b, ‖x u‖ ≤ ‖x 0‖ + b * ‖f s‖ := by
  obtain ⟨m, hm, hmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr hb) cx.norm
  rcases hm.1.eq_or_lt with he | hp
  · subst m
    exact ⟨0, hm, fun _ hu =>
      (hmax hu).trans (le_add_of_nonneg_right (mul_nonneg hb (norm_nonneg _)))⟩
  let D (s : ℝ) := exp (k*s) * x s
  have cd : ContinuousOn D (Icc 0 m) :=
    ((show Continuous (fun s => exp (k*s)) by fun_prop).continuousOn.mul cx).mono
      (Icc_subset_Icc le_rfl hm.2)
  obtain ⟨s, hs, he⟩ := exists_hasDerivAt_eq_slope D (fun s => exp (k*s) * f s) hp cd
    (fun s hs => weighted_deriv (dx s ⟨hs.1, hs.2.trans_le hm.2⟩))
  dsimp only [D] at he
  rw [sub_zero, mul_zero, exp_zero, one_mul, eq_div_iff hp.ne'] at he
  have eq : exp (k*m) * x m = x 0 + exp (k*s) * f s * m := by rw [he]; ring
  refine ⟨s, ⟨hs.1.le, hs.2.le.trans hm.2⟩, fun _ hu => (hmax hu).trans ?_⟩
  change ‖x m‖ ≤ _
  apply le_of_mul_le_mul_left _ (exp_pos (k*m))
  rw [← Real.norm_of_nonneg (exp_pos (k*m)).le, ← norm_mul, eq]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_mul, Real.norm_of_nonneg hp.le, Real.norm_of_nonneg (exp_pos _).le,
    Real.norm_of_nonneg (exp_pos _).le, mul_add]
  apply add_le_add
  · exact le_mul_of_one_le_left (norm_nonneg _) (one_le_exp_iff.mpr (mul_nonneg hk hp.le))
  · rw [mul_comm _ m, mul_left_comm _ b]
    exact mul_le_mul hm.2
      (mul_le_mul_of_nonneg_right (exp_le_exp.mpr (mul_le_mul_of_nonneg_left hs.2.le hk))
        (norm_nonneg _))
      (mul_nonneg (exp_pos _).le (norm_nonneg _)) hb

private theorem choose_near {α β : Type} [Nonempty β] {F : Filter α} {P : α → β → Prop}
    (h : ∀ᶠ x in F, ∃ y, P x y) : ∃ f : α → β, ∀ᶠ x in F, P x (f x) := by
  classical
  exact ⟨fun x => Classical.epsilon (P x), h.mono (fun _ hx => Classical.epsilon_spec hx)⟩

private abbrev Plane := ℝ × ℝ

/-- A first-order approximation. The reference function can itself be
evaluated at phases depending on the initial displacement. -/
private structure ApproxAt (x y : Plane → ℝ) : Prop where
  size : x =O[𝓝 0] id
  error : (fun z => x z - y z) =o[𝓝 0] id

private def ApproxOn (b : ℝ) (X Y : Plane → ℝ → ℝ) : Prop :=
  ∀ s : Plane → ℝ, (∀ᶠ z in 𝓝 0, s z ∈ Icc 0 b) →
    ApproxAt (fun z => X z (s z)) (fun z => Y z (s z))

private theorem ApproxAt.exact {x : Plane → ℝ} (hx : x =O[𝓝 0] id) : ApproxAt x x := by
  refine ⟨hx, ?_⟩
  simpa only [sub_self] using (isLittleO_zero (E' := ℝ) id (𝓝 (0 : Plane)))

private theorem ApproxAt.congr {x y x' y' : Plane → ℝ} (h : ApproxAt x y)
    (hx : x =ᶠ[𝓝 0] x') (hy : y =ᶠ[𝓝 0] y') : ApproxAt x' y' :=
  ⟨h.size.congr' hx .rfl, h.error.congr' (hx.sub hy) .rfl⟩

private theorem ApproxAt.signal {x y : Plane → ℝ} (h : ApproxAt x y) (j0 : J 0 = 0)
    (dj : HasDerivAt J l 0) : ApproxAt (fun z => -J (x z)) (fun z => -l * y z) := by
  have rem : (fun u => J u - l * u) =o[𝓝 0] id := by
    simpa only [j0, sub_zero, smul_eq_mul, mul_comm _ l, id] using! dj.isLittleO
  have er : (fun z => J (x z) - l * x z) =o[𝓝 0] id :=
    (rem.comp_tendsto (h.size.trans_tendsto tendsto_id)).trans_isBigO h.size
  constructor
  · refine (er.isBigO.add (h.size.const_mul_left l)).neg_left.congr' ?_ .rfl
    filter_upwards with z
    simp
  · refine ((er.add (h.error.const_mul_left l)).neg_left).congr' ?_ .rfl
    filter_upwards with z
    ring

variable {X Y W Z F G : Plane → ℝ → ℝ}

private def Forced (b k : ℝ) (X F : Plane → ℝ → ℝ) : Prop :=
  ∀ᶠ z in 𝓝 0, ContinuousOn (X z) (Icc 0 b) ∧
    ∀ s ∈ Ioo 0 b, HasDerivAt (X z) (F z s - k * X z s) s

private theorem Forced.bound (hx : Forced b k X F) (hb : 0 ≤ b) (hk : 0 ≤ k) :
    ∃ s : Plane → ℝ, ∀ᶠ z in 𝓝 0, s z ∈ Icc 0 b ∧
      ∀ u ∈ Icc 0 b, ‖X z u‖ ≤ ‖X z 0‖ + b * ‖F z (s z)‖ :=
  choose_near (hx.mono fun _ h => forced_bound hb hk h.1 h.2)

private theorem Forced.sub (hx : Forced b k X F) (hy : Forced b k Y G) :
    Forced b k (fun z s => X z s - Y z s) (fun z s => F z s - G z s) := by
  filter_upwards [hx, hy] with z h h'
  refine ⟨h.1.sub h'.1, fun s hs => ((h.2 s hs).fun_sub (h'.2 s hs)).congr_deriv ?_⟩
  ring

private theorem Forced.approx (hx : Forced b k X F) (hy : Forced b k Y G)
    (hb : 0 ≤ b) (hk : 0 ≤ k)
    (h₀ : ApproxAt (fun z => X z 0) (fun z => Y z 0))
    (hfg : ApproxOn b F G) : ApproxOn b X Y := by
  intro u hu
  constructor
  · obtain ⟨s, hs⟩ := hx.bound hb hk
    have h := (hfg s (hs.mono fun _ h => h.1)).size
    refine IsBigO.trans (IsBigO.of_norm_eventuallyLE ?_)
      (h₀.size.norm_left.add (h.norm_left.const_mul_left b))
    filter_upwards [hs, hu] with z hz huz
    exact hz.2 _ huz
  · obtain ⟨s, hs⟩ := (hx.sub hy).bound hb hk
    have h := (hfg s (hs.mono fun _ h => h.1)).error
    refine IsBigO.trans_isLittleO (IsBigO.of_norm_eventuallyLE ?_)
      (h₀.error.norm_left.add (h.norm_left.const_mul_left b))
    filter_upwards [hs, hu] with z hz huz
    exact hz.2 _ huz

private theorem ApproxAt.product {w v x : Plane → ℝ}
    (h : ApproxAt w v) (hx : x =O[𝓝 0] id) :
    ApproxAt (fun z => w z * (1 + x z)) v := by
  have small := (isLittleO_one_iff ℝ).mpr (h.size.trans_tendsto tendsto_id)
  have prod : (fun z => w z * x z) =o[𝓝 0] id := by
    simpa only [smul_eq_mul, one_smul] using small.smul_isBigO hx
  constructor
  · refine (h.size.add prod.isBigO).congr' ?_ .rfl
    filter_upwards with z
    ring
  · refine (h.error.add prod).congr' ?_ .rfl
    filter_upwards with z
    ring

/-- At the selected phase the product term costs at most half of the
state norm, so the nonlinear state is of first order as well. -/
private theorem state_size (hb : 0 ≤ b) (hp : 0 ≤ p)
    (hx : Forced b p X (fun z s => W z s * (1 + X z s))) (hw : ApproxOn b W Z)
    (h₀ : (fun z => X z 0) =O[𝓝 0] id)
    (u : Plane → ℝ) (hu : ∀ᶠ z in 𝓝 0, u z ∈ Icc 0 b) :
    (fun z => X z (u z)) =O[𝓝 0] id := by
  obtain ⟨s, hs⟩ := hx.bound hb hp
  have h := (hw s (hs.mono fun _ h => h.1)).size.norm_left.const_mul_left b
  have small := (h.trans_tendsto tendsto_id).eventually
    (gt_mem_nhds (show (0 : ℝ) < 1 / 2 by norm_num))
  refine IsBigO.trans (IsBigO.of_norm_eventuallyLE ?_) ((h₀.norm_left.add h).const_mul_left 2)
  filter_upwards [hs, hu, small] with z hz huz hz'
  have hprod : b * ‖W z (s z) * (1 + X z (s z))‖ ≤
      b * ‖W z (s z)‖ * (1 + ‖X z (s z)‖) := by
    rw [norm_mul, mul_assoc]
    gcongr
    simpa only [norm_one] using norm_add_le (1 : ℝ) (X z (s z))
  have hhalf := mul_le_mul_of_nonneg_right hz'.le (norm_nonneg (X z (s z)))
  linarith only [hz.2 _ huz, hz.2 _ hz.1, hprod, hhalf]

/-- The same argument applies to a held input and to an input sampled
from the preceding leg, at every phase of the new leg. -/
private theorem leg_approx (hb : 0 ≤ b) (hp : 0 ≤ p) (j0 : J 0 = 0)
    (dj : HasDerivAt J l 0)
    (hn : ∀ᶠ z in 𝓝 0, NLeg p b J (F z) (X z) (W z))
    (hl : ∀ᶠ z in 𝓝 0, Leg p l b (G z) (Y z) (Z z))
    (hx : ApproxAt (fun z => X z 0) (fun z => Y z 0))
    (hw : ApproxAt (fun z => W z 0) (fun z => Z z 0))
    (hf : ApproxOn b F G) :
    ApproxOn b X Y ∧ ApproxOn b W Z := by
  have nw : Forced b 1 W (fun z s => -J (F z s)) := by
    filter_upwards [hn] with z h
    exact ⟨h.cw, fun s hs => by simpa only [one_mul] using h.dw s hs⟩
  have lw : Forced b 1 Z (fun z s => -l * G z s) := by
    filter_upwards [hl] with z h
    exact ⟨h.cw, fun s hs => by simpa only [one_mul] using h.dw s hs⟩
  have aw := nw.approx lw hb zero_le_one hw (fun s hs => (hf s hs).signal j0 dj)
  have nx : Forced b p X (fun z s => W z s * (1 + X z s)) :=
    hn.mono (fun _ h => ⟨h.cx, h.dx⟩)
  have lx : Forced b p Y Z := hl.mono (fun _ h => ⟨h.cx, h.dx⟩)
  exact ⟨nx.approx lx hb hp hx (fun s hs =>
    (aw s hs).product (state_size hb hp nx aw hx.size s hs)), aw⟩

private theorem NLeg.at_rest {f x w : ℝ → ℝ} (h : NLeg p b J f x w)
    (hp : 0 ≤ p) (hb : 0 ≤ b) (j0 : J 0 = 0)
    (hx : x 0 = 0) (hw : w 0 = 0) (hf : ∀ u ∈ Icc 0 b, f u = 0) :
    ∀ u ∈ Icc 0 b, x u = 0 ∧ w u = 0 := by
  obtain ⟨s, hs, hsw⟩ := forced_bound (f := fun u => -J (f u)) hb zero_le_one h.cw
    (fun u hu => by simpa only [one_mul] using h.dw u hu)
  have zw (u : ℝ) (hu : u ∈ Icc 0 b) : w u = 0 := by
    simpa only [hw, hf s hs, j0, neg_zero, norm_zero, mul_zero, add_zero, norm_le_zero_iff]
      using hsw u hu
  obtain ⟨v, hv, hvx⟩ := forced_bound (f := fun u => w u * (1 + x u)) hb hp h.cx h.dx
  intro u hu
  refine ⟨?_, zw u hu⟩
  simpa only [hx, zw v hv, zero_mul, norm_zero, mul_zero, add_zero, norm_le_zero_iff]
    using hvx u hu

/-- Zero is fixed, even without differentiability of the signal. -/
theorem LocalReturn.zero (hr : LocalReturn p T t J R)
    (hp : 0 ≤ p) (ht : 0 ≤ t) (hT : t ≤ T) (j0 : J 0 = 0) : R 0 = 0 := by
  obtain ⟨A, V, X, W, h, he⟩ := hr.self_of_nhds
  have hT' := ht.trans hT
  have hold := h.hold.at_rest hp hT' j0 (by simpa using h.x₀) (by simpa using h.w₀)
    (fun _ _ => by simp)
  obtain ⟨ha, hv⟩ := hold T (right_mem_Icc.mpr hT')
  obtain ⟨hx, hw⟩ := h.slide.at_rest hp ht j0 (h.xT.trans ha) (h.wT.trans hv)
    (fun u hu => (hold u ⟨hu.1, hu.2.trans hT⟩).1) t (right_mem_Icc.mpr ht)
  rw [he, hx, hw, neg_zero, mul_zero, sub_zero]
  rfl

/-- The Fréchet derivative is the explicit linear return in shooting
coordinates. The local return may be extended arbitrarily away from zero. -/
theorem LocalReturn.derivative (hr : LocalReturn p T t J R) (rates : Rates p l)
    (ht : 0 < t) (hT : t ≤ T) (j0 : J 0 = 0) (dj : HasDerivAt J l 0) :
    HasFDerivAt R (blockMap p l T t) 0 := by
  obtain ⟨A, h⟩ := choose_near hr
  obtain ⟨V, h⟩ := choose_near h
  obtain ⟨X, h⟩ := choose_near h
  obtain ⟨W, h⟩ := choose_near h
  have lin : ∀ z : Plane, ∃ B U Y Z, Block p l T t z.1 z.2 B U Y Z :=
    fun z => ⟨_, _, _, _, explicit_block rates T t z.1 z.2⟩
  choose B U Y Z lin using lin
  have fs : (fun z : Plane => z.1) =O[𝓝 0] id := isBigO_of_le _ norm_fst_le
  have sn : (fun z : Plane => z.2) =O[𝓝 0] id := isBigO_of_le _ norm_snd_le
  have ax := ApproxAt.exact fs.neg_left
  have av := ApproxAt.exact ((fs.const_mul_left (-p)).add sn)
  have hT' := ht.le.trans hT
  obtain ⟨ab, vu⟩ := leg_approx (F := fun z _ => -z.1) (G := fun z _ => -z.1)
    hT' rates.hp.le j0 dj (h.mono fun _ hz => hz.1.hold) (.of_forall fun z => (lin z).hold)
    (ax.congr (h.mono fun _ hz => hz.1.x₀.symm) (.of_forall fun z => (lin z).x₀.symm))
    (av.congr (h.mono fun _ hz => hz.1.w₀.symm) (.of_forall fun z => (lin z).w₀.symm))
    (fun _ _ => ax)
  have atT : ∀ᶠ _ : Plane in 𝓝 0, T ∈ Icc 0 T :=
    .of_forall fun _ => right_mem_Icc.mpr hT'
  obtain ⟨xy, wz⟩ := leg_approx ht.le rates.hp.le j0 dj
    (h.mono fun _ hz => hz.1.slide) (.of_forall fun z => (lin z).slide)
    ((ab (fun _ => T) atT).congr (h.mono fun _ hz => hz.1.xT.symm)
      (.of_forall fun z => (lin z).xT.symm))
    ((vu (fun _ => T) atT).congr (h.mono fun _ hz => hz.1.wT.symm)
      (.of_forall fun z => (lin z).wT.symm))
    (fun s hs => ab s (hs.mono fun _ hu => ⟨hu.1, hu.2.trans hT⟩))
  have att : ∀ᶠ _ : Plane in 𝓝 0, t ∈ Icc 0 t :=
    .of_forall fun _ => right_mem_Icc.mpr ht.le
  have ex := (xy (fun _ => t) att).error
  have ew := (wz (fun _ => t) att).error
  rw [hasFDerivAt_iff_isLittleO]
  simp only [hr.zero rates.hp.le ht.le hT j0, sub_zero]
  refine (ex.neg_left.prod_left (ew.sub (ex.const_mul_left p))).congr' ?_ .rfl
  filter_upwards [h] with z hz
  have hend : blockMap p l T t z = (-Y z t, Z z t - p * Y z t) :=
    (lin z).endpoint rates ht.le hT
  rw [hz.2, hend]
  ext <;> simp only [Prod.fst_sub, Prod.snd_sub] <;> ring

end SDM.Shooting
end
end

-- ExpBound
section
/-!
# Fixed-point bounds for the negative exponential

On the grid of step 10⁻⁴⁰ in [0, 32], the two bounds differ by exactly
two grid units. Only natural-number arithmetic is needed to evaluate them.
Start with the tangent at zero after dividing the argument by 10⁴⁸, then
take 48 tenth powers, rounding down at a finer scale after each power.
-/

namespace SDM.Cert

private def powers (s a : ℕ) : ℕ → ℕ
  | 0 => a
  | i + 1 => (powers s a i) ^ 10 / s ^ 9

/-- Lower bound for exp(−n/10⁴⁰), in units of 10⁻⁴⁰. -/
def down (n : ℕ) : ℕ := powers (2 * 10^88) (2 * 10^88 - 2 * n) 48 / (2 * 10^48)

/-- Upper bound for exp(−n/10⁴⁰), in units of 10⁻⁴⁰. -/
def up (n : ℕ) : ℕ := down n + 2

private theorem round_bounds (a : ℕ) {b : ℕ} (hb : 0 < b) :
    (↑(a / b) : ℝ) ≤ (a : ℝ) / b ∧ (a : ℝ) / b ≤ (↑(a / b) : ℝ) + 1 := by
  refine ⟨Nat.cast_div_le, ?_⟩
  rw [div_le_iff₀ (show (0 : ℝ) < b by exact_mod_cast hb), mul_comm]
  exact_mod_cast (Nat.lt_mul_div_succ a hb).le

private theorem tenth_power_bounds {s : ℕ} (hs : 0 < s) (a : ℕ) :
    (↑(a^10 / s^9) : ℝ) ≤ s * ((a : ℝ) / s)^10 ∧
    (s : ℝ) * ((a : ℝ) / s)^10 ≤ (↑(a^10 / s^9) : ℝ) + 1 := by
  have h := round_bounds (a^10) (pow_pos hs 9)
  rw [Nat.cast_pow, Nat.cast_pow, show (a : ℝ)^10 / s^9 = s * ((a : ℝ) / s)^10 by
    have hs' : (0 : ℝ) < s := by exact_mod_cast hs
    field_simp] at h
  exact h

private theorem tenth_power_sub {u v : ℝ} (hv : 0 ≤ v) (hvu : v ≤ u) (hu : u ≤ 1) :
    u^10 - v^10 ≤ (u - v) * 10 := by
  have h := (le_abs_self _).trans (abs_pow_sub_pow_le u v 10)
  rw [abs_of_nonneg (sub_nonneg.mpr hvu), abs_of_nonneg (hv.trans hvu),
    abs_of_nonneg hv, max_eq_left hvu, Nat.cast_ofNat] at h
  exact h.trans (mul_le_of_le_one_right (by have := sub_nonneg.mpr hvu; positivity)
    (pow_le_one₀ (hv.trans hvu) hu))

/-- Measured in units of 1/s, each step multiplies the accumulated error
by at most ten and adds at most one more unit from integer division. -/
private theorem powers_bounds {s a : ℕ} (hs : 0 < s) {y : ℝ} (hy : 0 ≤ y) (hy' : y ≤ 1)
    (ha : (a : ℝ) ≤ s * y) (ha' : (s : ℝ) * y ≤ a + 1) (i : ℕ) :
    (powers s a i : ℝ) ≤ s * y^(10^i) ∧
    (s : ℝ) * y^(10^i) ≤ (powers s a i : ℝ) + (2 * 10^i - 1) := by
  induction i with
  | zero => simpa [powers, show (2 : ℝ) - 1 = 1 by norm_num] using And.intro ha ha'
  | succ i ih =>
    rw [powers, pow_succ 10 i, pow_mul, pow_succ (10 : ℝ) i]
    let b := powers s a i
    let z := y^(10^i)
    have hs' : (0 : ℝ) < s := by exact_mod_cast hs
    have hb : (0 : ℝ) ≤ (b : ℝ) / s := by positivity
    have hz : (b : ℝ) / s ≤ z := (div_le_iff₀ hs').mpr (by rw [mul_comm]; exact ih.1)
    obtain ⟨h, h'⟩ := tenth_power_bounds hs b
    refine ⟨h.trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hb hz 10) hs'.le), ?_⟩
    have he := mul_le_mul_of_nonneg_left (tenth_power_sub hb hz (pow_le_one₀ hy hy')) hs'.le
    rw [mul_sub, ← mul_assoc, mul_sub, mul_div_cancel₀ _ hs'.ne'] at he
    change (s : ℝ) * z^10 ≤ (↑(b^10 / s^9) : ℝ) + (2 * (10^i * 10) - 1)
    have hi : (s : ℝ) * z ≤ (b : ℝ) + (2 * 10^i - 1) := ih.2
    linarith only [he, h', hi]

private theorem tangent_bounds {x : ℝ} (hx : 0 ≤ x) :
    1 - x ≤ Real.exp (-x) ∧ Real.exp (-x) ≤ 1 - x + x^2 := by
  constructor
  · simpa only [sub_eq_add_neg, add_comm] using Real.add_one_le_exp (-x)
  · rw [Real.exp_neg, ← one_div]
    refine (one_div_le_one_div_of_le (by positivity : 0 < x + 1)
      (Real.add_one_le_exp x)).trans ?_
    rw [div_le_iff₀ (by positivity : 0 < x + 1)]
    linarith only [pow_nonneg hx 3]

private theorem bounds {n : ℕ} (h : n ≤ 32*10^40) :
    (down n : ℝ) / 10^40 ≤ Real.exp (-(n : ℝ)/10^40) ∧
    Real.exp (-(n : ℝ)/10^40) ≤ (up n : ℝ) / 10^40 := by
  have hn : (n : ℝ) ≤ 32*10^40 := by exact_mod_cast h
  have hm : 2 * n ≤ 2 * 10^88 := by omega
  let x := (n : ℝ) / 10^88
  have hx : 0 ≤ x := by positivity
  obtain ⟨ht, ht'⟩ := tangent_bounds hx
  have hinit : (↑(2 * 10^88 - 2 * n : ℕ) : ℝ) ≤ (↑(2 * 10^88 : ℕ) : ℝ) * Real.exp (-x) ∧
      (↑(2 * 10^88 : ℕ) : ℝ) * Real.exp (-x) ≤ (↑(2 * 10^88 - 2 * n : ℕ) : ℝ) + 1 := by
    rw [Nat.cast_sub hm]
    push_cast
    dsimp [x] at *
    constructor
    · linarith only [ht]
    · linarith only [ht', pow_le_pow_left₀ (Nat.cast_nonneg n) hn 2]
  have hp := powers_bounds (by decide : 0 < 2 * 10^88) (Real.exp_pos (-x)).le
    (Real.exp_le_one_iff.mpr (neg_nonpos.mpr hx)) hinit.1 hinit.2 48
  rw [← Real.exp_nat_mul, show (↑(10^48 : ℕ) : ℝ) * -x = -(n : ℝ) / 10^40 by
    dsimp [x]
    ring] at hp
  have hr := round_bounds (powers (2 * 10^88) (2 * 10^88 - 2 * n) 48)
    (by decide : 0 < 2 * 10^48)
  unfold up down
  push_cast at hp hr ⊢
  constructor
  · linarith only [hr.1, hp.1]
  · linarith only [hr.2, hp.2]

theorem down_le {n : ℕ} (h : n ≤ 32*10^40) :
    (down n : ℝ) / 10^40 ≤ Real.exp (-(n : ℝ)/10^40) :=
  (bounds h).1

theorem le_up {n : ℕ} (h : n ≤ 32*10^40) :
    Real.exp (-(n : ℝ)/10^40) ≤ (up n : ℝ)/10^40 :=
  (bounds h).2

end SDM.Cert
end

-- Grid
section
/-! ## Closed integer intervals for the scalar shooting inequalities

One unit denotes 10⁻⁴⁰. Each operation propagates the status bit. A
comparison can succeed only after the positivity tests for reciprocals
and the range tests for all its exponentials have succeeded. -/
namespace SDM.Cert

structure Grid where
  lo : ℤ
  hi : ℤ
  ok : Bool := true

namespace Grid

def S : ℤ := 10^40

instance : One Grid := ⟨⟨S,S,true⟩⟩
instance : Zero Grid := ⟨⟨0,0,true⟩⟩
instance : Add Grid := ⟨fun a b => ⟨a.lo+b.lo, a.hi+b.hi, a.ok && b.ok⟩⟩
instance : Neg Grid := ⟨fun a => ⟨-a.hi,-a.lo,a.ok⟩⟩
instance : Sub Grid := ⟨fun a b => a + -b⟩

def low (a b : Grid) : ℤ :=
  min (min (a.lo*b.lo) (a.lo*b.hi)) (min (a.hi*b.lo) (a.hi*b.hi))

instance : Mul Grid := ⟨fun a b =>
  ⟨low a b / S, -(low (-a) b / S), a.ok && b.ok⟩⟩
instance : Inv Grid := ⟨fun a =>
  ⟨(S*S)/a.hi, -(-(S*S)/a.lo), a.ok && decide (0 < a.lo)⟩⟩
instance : Div Grid := ⟨fun a b => a * b⁻¹⟩

def expNeg (a : Grid) : Grid :=
  ⟨down a.hi.toNat, up a.lo.toNat, a.ok && decide (0 ≤ a.lo ∧ a.hi.toNat ≤ 32*10^40)⟩

def before (a b : Grid) : Bool := a.ok && b.ok && decide (a.hi < b.lo)

noncomputable section
open Real

def Holds (a : Grid) (x : ℝ) : Prop :=
  a.ok = true → (a.lo : ℝ) ≤ x * S ∧ x * S ≤ (a.hi : ℝ)

variable {a b : Grid} {x y : ℝ}

private theorem size : (0 : ℝ) < S := by norm_num [S]

theorem zero : Holds 0 0 := by
  intro _
  change ((0 : ℤ) : ℝ) ≤ 0 * S ∧ 0 * S ≤ ((0 : ℤ) : ℝ)
  simp

theorem one : Holds 1 1 := by
  intro _
  change (S : ℝ) ≤ 1 * S ∧ 1 * S ≤ (S : ℝ)
  simp

theorem Holds.lt (hx : Holds a x) (hy : Holds b y) (h : a.before b = true) : x < y := by
  simp only [before,Bool.and_eq_true,decide_eq_true_eq] at h
  exact lt_of_mul_lt_mul_right
    ((hx h.1.1).2.trans_lt ((Int.cast_lt.mpr h.2).trans_le (hy h.1.2).1)) size.le

theorem Holds.neg (hx : Holds a x) : Holds (-a) (-x) := by
  change a.ok = true → ((-a.hi : ℤ) : ℝ) ≤ -x * S ∧ -x * S ≤ ((-a.lo : ℤ) : ℝ)
  intro ha
  simpa only [Int.cast_neg,neg_mul,neg_le_neg_iff] using And.symm (hx ha)

theorem Holds.add (hx : Holds a x) (hy : Holds b y) : Holds (a+b) (x+y) := by
  change (a.ok && b.ok) = true → ((a.lo+b.lo : ℤ) : ℝ) ≤ (x+y)*S ∧
    (x+y)*S ≤ ((a.hi+b.hi : ℤ) : ℝ)
  rw [Bool.and_eq_true,add_mul,Int.cast_add,Int.cast_add]
  intro ok
  exact ⟨add_le_add (hx ok.1).1 (hy ok.2).1, add_le_add (hx ok.1).2 (hy ok.2).2⟩

theorem Holds.sub (hx : Holds a x) (hy : Holds b y) : Holds (a-b) (x-y) := by
  rw [sub_eq_add_neg]
  exact hx.add hy.neg

private theorem rounded (m n : ℤ) (hn : (0 : ℝ) < n) :
    ((m/n : ℤ) : ℝ) * n ≤ m := by
  exact_mod_cast Int.ediv_mul_le m (Int.cast_pos.mp hn).ne'

private theorem lower_line {w l r z v : ℝ} (hl : l ≤ z) (hr : z ≤ r)
    (a : w ≤ l*v) (b : w ≤ r*v) : w ≤ z*v := by
  rcases le_total 0 v with h|h
  · exact a.trans (mul_le_mul_of_nonneg_right hl h)
  · exact b.trans (mul_le_mul_of_nonpos_right hr h)

private theorem mul_low (hx : Holds a x) (hy : Holds b y) (ha : a.ok = true) (hb : b.ok = true) :
    ((low a b / S : ℤ) : ℝ) ≤ x*y*S := by
  have L : (low a b : ℝ) ≤ (x*S)*(y*S) := by
    obtain ⟨xl,xh⟩ := hx ha
    obtain ⟨yl,yh⟩ := hy hb
    apply lower_line xl xh
    · rw [mul_comm (a.lo : ℝ)]
      apply lower_line yl yh <;> rw [mul_comm] <;> simp only [low,Int.cast_min,Int.cast_mul] <;>
        exact min_le_of_left_le (by first | exact min_le_left _ _ | exact min_le_right _ _)
    · rw [mul_comm (a.hi : ℝ)]
      apply lower_line yl yh <;> rw [mul_comm] <;> simp only [low,Int.cast_min,Int.cast_mul] <;>
        exact min_le_of_right_le (by first | exact min_le_left _ _ | exact min_le_right _ _)
  apply le_of_mul_le_mul_right _ size
  rw [show x*y*S*S = (x*S)*(y*S) by ring]
  exact (rounded _ _ size).trans L

theorem Holds.mul (hx : Holds a x) (hy : Holds b y) : Holds (a*b) (x*y) := by
  change (a.ok && b.ok) = true → ((low a b / S : ℤ) : ℝ) ≤ x*y*S ∧
    x*y*S ≤ ((-(low (-a) b / S) : ℤ) : ℝ)
  rw [Bool.and_eq_true,Int.cast_neg]
  intro h
  exact ⟨mul_low hx hy h.1 h.2, by
    have hh := mul_low hx.neg hy h.1 h.2
    rw [neg_mul,neg_mul] at hh
    exact le_neg.mpr hh⟩

theorem Holds.inv (hx : Holds a x) : Holds (a⁻¹) (x⁻¹) := by
  change (a.ok && decide (0 < a.lo)) = true →
    ((S*S/a.hi : ℤ) : ℝ) ≤ x⁻¹*S ∧ x⁻¹*S ≤ ((-(-(S*S)/a.lo) : ℤ) : ℝ)
  rw [Bool.and_eq_true,decide_eq_true_eq,Int.cast_neg]
  rintro ⟨ha,hp⟩
  obtain ⟨hl,hr⟩ := hx ha
  have h₁ : (0 : ℝ) < a.lo := Int.cast_pos.mpr hp
  have h₂ := h₁.trans_le hl
  have h₃ := h₂.trans_le hr
  have hn := mul_nonneg size.le size.le
  have hv := pos_of_mul_pos_left h₂ size.le
  rw [show x⁻¹*(S:ℝ) = (S:ℝ)*S/(x*S) by have := size; field_simp]
  constructor
  · refine le_trans ?_ (div_le_div_of_nonneg_left hn h₂ hr)
    rw [le_div_iff₀ h₃]
    simpa only [Int.cast_mul] using rounded (S*S) _ h₃
  · refine le_trans (div_le_div_of_nonneg_left hn h₁ hl) ?_
    rw [div_le_iff₀ h₁, neg_mul, le_neg]
    simpa only [Int.cast_neg,Int.cast_mul] using rounded (-(S*S)) _ h₁

theorem Holds.div (hx : Holds a x) (hy : Holds b y) : Holds (a/b) (x/y) := by
  rw [div_eq_mul_inv]
  exact hx.mul hy.inv

theorem Holds.expNeg (hx : Holds a x) : Holds a.expNeg (exp (-x)) := by
  intro h
  simp only [Grid.expNeg, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨hl,hr⟩ := hx h.1
  have ord := Int.cast_le.mp (hl.trans hr)
  have h1 := down_le h.2.2
  have h2 := le_up ((Int.toNat_le_toNat ord).trans h.2.2)
  have lv : (a.lo.toNat : ℝ) = a.lo := by exact_mod_cast Int.toNat_of_nonneg h.2.1
  have rv : (a.hi.toNat : ℝ) = a.hi := by exact_mod_cast Int.toNat_of_nonneg (h.2.1.trans ord)
  change (↑(↑(down a.hi.toNat) : ℤ) : ℝ) ≤ _ ∧ _ ≤ (↑(↑(up a.lo.toNat) : ℤ) : ℝ)
  simp only [Int.cast_natCast, S, Int.cast_pow, Int.cast_ofNat] at hl hr ⊢
  rw [rv] at h1
  rw [lv] at h2
  have hs : (0:ℝ) < 10^40 := by norm_num
  rw [← div_le_iff₀ hs, ← le_div_iff₀ hs]
  exact ⟨h1.trans (exp_le_exp.mpr (by rw [neg_div, neg_le_neg_iff]; exact (le_div_iff₀ hs).mpr hr)),
    (exp_le_exp.mpr (by rw [neg_div, neg_le_neg_iff]; exact (div_le_iff₀ hs).mpr hl)).trans h2⟩

end
end Grid
end SDM.Cert
end

-- LinearFinite
section
/-!
# Reduction to a finite list of scalar tests

A quadratic sufficient bound on the hold duration puts the kernel on
its decreasing branch. One test of the late velocity at the lower
endpoint then suffices throughout the bracket.
-/

noncomputable section
open Set Real
namespace SDM.Shooting

variable {p l s b T₀ T₁ T : ℝ}

theorem ker_deriv_nonpos (r : Rates p l) (h₀ : 0 ≤ T₀)
    (long : 1 ≤ p * (1 + (1-p)*T₀/2)^2) (hT : T₀ ≤ T) :
    decay 1 T - p * ker p T ≤ 0 := by
  let u := (1-p)*T₀/2
  have hu : 0 ≤ u := div_nonneg (mul_nonneg r.hg.le h₀) (by norm_num)
  have e : 1 + u ≤ exp u := by linarith only [add_one_le_exp u]
  have he : (1+u)^2 ≤ exp ((1-p)*T) := by
    have ht : u + u ≤ (1-p)*T := by
      dsimp only [u]
      linarith only [mul_le_mul_of_nonneg_left hT r.hg.le]
    refine (pow_le_pow_left₀ (by positivity) e 2).trans ?_
    rw [pow_two, ← exp_add]
    exact exp_le_exp.mpr ht
  have hi := long.trans (mul_le_mul_of_nonneg_left he r.hp.le)
  have hdec : decay 1 T ≤ p * decay p T := by
    have h := mul_le_mul_of_nonneg_right hi (exp_pos (-1*T)).le
    rw [one_mul, mul_assoc, ← exp_add, show (1-p)*T + -1*T = -p*T by ring] at h
    exact h
  apply sub_nonpos.mpr
  rw [ker, ← mul_div_assoc, le_div_iff₀ r.hg]
  linarith only [hdec]

theorem velocity_antitone (r : Rates p l) (h₀ : 0 ≤ T₀)
    (long : 1 ≤ p * (1 + (1-p)*T₀/2)^2) (hb : 0 ≤ b) (hT : T₀ ≤ T) :
    velocity p l T b ≤ velocity p l T₀ b := by
  have hm : AntitoneOn (ker p) (Ici T₀) := by
    refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
      (continuous_iff_continuousAt.mpr fun u => (ker_deriv r u).continuousAt).continuousOn
      (fun u _ => (ker_deriv r u).hasDerivWithinAt) ?_
    rw [interior_Ici]
    exact fun _ hu => ker_deriv_nonpos r h₀ long (le_of_lt hu)
  have hd := hm (le_add_of_nonneg_right hb) (hT.trans (le_add_of_nonneg_right hb))
    (add_le_add_left hT b)
  have helper (a : ℝ) : velocity p l a b =
      (p+l) * ker p (a+b) - (lossW p l b - p * lossX p l b) := by
    unfold velocity slideX slideW
    rw [← hold_eq r]
    ring
  rw [helper,helper]
  exact (sub_le_sub_iff_right _).mpr (mul_le_mul_of_nonneg_left hd (add_pos r.hp r.hl).le)

structure FiniteSigns (p l T₀ T₁ s b : ℝ) : Prop extends Rates p l where
  early : 0 < s
  later : s < b
  short : b < T₀
  ordered : T₀ < T₁
  before : holdX p l b < 0
  after : 0 < holdX p l T₀
  long : 1 ≤ p * (1 + (1-p)*T₀/2)^2
  late : velocity p l T₀ b < 0
  rising : 0 < velocity p l T₀ s
  low : slideW p l T₀ s < p
  falling : filterSlope p l T₀ s < 0
  high : 1 < slideX p l T₁ s

theorem FiniteSigns.signs (h : FiniteSigns p l T₀ T₁ s b) :
    Signs p l T₀ T₁ s b := by
  have hb := h.early.trans h.later
  refine ⟨h.toRates,h.early,h.later,h.short,h.ordered,h.before,h.after,?_,
    h.rising,h.low,h.falling,h.high⟩
  exact fun _ ht => (velocity_antitone h.toRates (hb.trans h.short).le
    h.long hb.le ht.1).trans_lt h.late

end SDM.Shooting
end
end

-- FitBracket
section
/-! ## Enclosures of the fitted equilibria and normalized coefficients

The increasing Hill response meets a strictly decreasing function obtained
from the two equilibrium equations. One comparison point between the two
glucose endpoints suffices to test both endpoints.
-/

noncomputable section
open Set Real
namespace SDM.Cert

variable {p : Params} {B C : ℝ}

/-- Derivative at zero of the normalized feedback. -/
def slope (p : Params) (B : ℝ) : ℝ :=
  p.a * p.d / p.c ^ 2 * p.γ * p.hill B * (1 - p.hill B)

/-- Hill response required by the balance equations at glucose level x. -/
private def level (p : Params) (x : ℝ) : ℝ :=
  (p.b / x - p.e) / (p.a * p.d / p.c)

private lemma level_eq (h : Valid p) (eq : Equilibrium p B C) : level p B = p.hill B := by
  have ha := h.ha
  have hc := h.hc
  have hd := h.hd
  have hb := eq.hB
  unfold level
  field_simp
  linear_combination p.c * eq.glucose - p.a * B * eq.insulin

private lemma level_anti (h : Valid p) : StrictAntiOn (level p) (Ioi 0) := by
  intro x hx y _ hxy
  exact div_lt_div_of_pos_right (sub_lt_sub_right (div_lt_div_of_pos_left h.hb hx hxy) _)
    (div_pos (mul_pos h.ha h.hd) h.hc)

private def fraction (x : ℝ) := x / (1 + x)

private lemma fraction_mono : MonotoneOn fraction (Ici 0) := by
  intro x hx y hy hxy
  unfold fraction
  rw [div_le_div_iff₀ (add_pos_of_pos_of_nonneg one_pos hx)
    (add_pos_of_pos_of_nonneg one_pos hy)]
  linarith only [hxy]

private lemma hill_fraction (h : Valid p) (hb : 0 < B) :
    p.hill B = fraction ((B / p.α) ^ p.γ) := by
  rw [Params.hill, max_eq_left hb.le, fraction, Real.div_rpow hb.le h.hα.le]
  have ha := Real.rpow_pos_of_pos h.hα p.γ
  have hb' := Real.rpow_pos_of_pos hb p.γ
  field_simp

private lemma locate (h : Valid p) (eq : Equilibrium p B C) {t l u x y v w : ℝ}
    (hx : exp t ∈ Icc x y) (hv : exp (t * p.γ) ∈ Icc v w)
    (hl : 0 < l) (hu : 0 < u) (hv₀ : 0 ≤ v)
    (hlx : l / p.α ≤ x) (hyu : y ≤ u / p.α)
    (hv' : level p u ≤ fraction v) (hw' : fraction w ≤ level p l) :
    B ∈ Icc l u := by
  have he := (level_eq h eq).trans (hill_fraction h eq.hB)
  rw [Real.exp_mul] at hv
  have hb := (div_pos eq.hB h.hα).le
  have hb' := Real.rpow_nonneg hb p.γ
  have ha := level_anti h
  rcases le_total (B / p.α) (exp t) with ht | ht
  · have hw := (Real.rpow_le_rpow hb ht h.hγ.le).trans hv.2
    exact ⟨(ha.le_iff_ge eq.hB hl).mp
      (he.trans_le ((fraction_mono hb' (hb'.trans hw) hw).trans hw')),
      (div_le_div_iff_of_pos_right h.hα).mp (ht.trans (hx.2.trans hyu))⟩
  · have hlow := hv.1.trans (Real.rpow_le_rpow (exp_pos t).le ht h.hγ.le)
    exact ⟨(div_le_div_iff_of_pos_right h.hα).mp (hlx.trans (hx.1.trans ht)),
      (ha.le_iff_ge hu eq.hB).mp
        ((hv'.trans (fraction_mono hv₀ hb' hlow)).trans_eq he.symm)⟩

/-- Each pair (n,k) certifies an exponential evaluation at scale 10⁴⁰. -/
private lemma exp_range {r : ℝ} (n k : ℕ) (hr : r = -(n : ℝ) / 10^40)
    (hn : n ≤ 32 * 10^40) (hk : down n = k) :
    exp r ∈ Icc ((k : ℝ) / 10^40) (((k : ℝ) + 2) / 10^40) := by
  rw [hr, ← hk]
  exact ⟨down_le hn, by simpa [up] using le_up hn⟩

theorem glucose7 (eq : Equilibrium fit7 B C) :
    B ∈ Icc 87.21180808551662027988889187 87.21180808551662027988889207 := by
  refine locate valid7 eq (t := -0.16277106441640358649389277774902)
    (exp_range 1627710644164035864938927777490200000000 8497857123350023412703052965163813205386
      (by norm_num) (by decide) (by decide +kernel))
    (exp_range 5389952195765463442082817274547723574000 5833340806748941160470395875128899836274
      (by norm_num [fit7]) (by decide) (by decide +kernel)) ?_ ?_ ?_ ?_ ?_ ?_ ?_
  all_goals norm_num [level, fraction, fit7]

theorem glucose27 (eq : Equilibrium fit27 B C) :
    B ∈ Icc 86.47001324244841708096594640 86.47001324244841708096594660 := by
  refine locate valid27 eq (t := -0.61537612911649670170959296230976)
    (exp_range 6153761291164967017095929623097600000000 5404375827653026067560371656467854044971
      (by norm_num) (by decide) (by decide +kernel))
    (exp_range 19692036131727894454706974793912320000000 1395679620540458578228084611157047978513
      (by norm_num [fit27]) (by decide) (by decide +kernel)) ?_ ?_ ?_ ?_ ?_ ?_ ?_
  all_goals norm_num [level, fraction, fit27]

private def gain (p : Params) (q : ℝ) : ℝ := p.a * p.d / p.c ^ 2 * p.γ * q * (1 - q)

private lemma gain_mono (h : Valid p) : MonotoneOn (gain p) (Iic (1 / 2)) := by
  intro x hx y hy hxy
  have hsum : 0 ≤ 1 - x - y := by linarith only [mem_Iic.mp hx, mem_Iic.mp hy]
  unfold gain
  rw [mul_assoc _ x (1 - x), mul_assoc _ y (1 - y)]
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg
    (div_nonneg (mul_nonneg h.ha.le h.hd.le) (sq_nonneg _)) h.hγ.le)
  linarith only [mul_nonneg (sub_nonneg.mpr hxy) hsum]

private lemma enclose (h : Valid p) (eq : Equilibrium p B C) {l u d₁ d₂ s₁ s₂ : ℝ}
    (hb : B ∈ Icc l u) (hl : 0 < l) (half : level p l ≤ 1 / 2)
    (hd₁ : d₁ ≤ Excursion.damp p u) (hd₂ : Excursion.damp p l ≤ d₂)
    (hs₁ : s₁ ≤ gain p (level p u)) (hs₂ : gain p (level p l) ≤ s₂) :
    Excursion.damp p B ∈ Icc d₁ d₂ ∧ slope p B ∈ Icc s₁ s₂ := by
  have hu := eq.hB.trans_le hb.2
  have damp_anti : AntitoneOn (Excursion.damp p) (Ioi 0) := by
    intro x hx y _ hxy
    exact div_le_div_of_nonneg_left h.hb.le (mul_pos hx h.hc)
      (mul_le_mul_of_nonneg_right hxy h.hc.le)
  have anti := (level_anti h).antitoneOn
  have hp : p.hill B ∈ Icc (level p u) (level p l) := by
    rw [← level_eq h eq]
    exact ⟨anti eq.hB hu hb.2, anti hl eq.hB hb.1⟩
  have hp' := hp.2.trans half
  exact ⟨⟨hd₁.trans (damp_anti eq.hB hu hb.2), (damp_anti hl eq.hB hb.1).trans hd₂⟩,
    ⟨hs₁.trans (gain_mono h (hp.1.trans hp') hp' hp.1), (gain_mono h hp' half hp.2).trans hs₂⟩⟩

theorem bracket7 (eq : Equilibrium fit7 B C) :
    Excursion.damp fit7 B ∈ Icc 0.078491899533030807380488 0.078491899533030807380489 ∧
    slope fit7 B ∈ Icc 0.164145601507340928992794 0.164145601507340928992795 := by
  apply enclose valid7 eq (glucose7 eq)
  all_goals norm_num [level, gain, Excursion.damp, fit7]

theorem bracket27 (eq : Equilibrium fit27 B C) :
    Excursion.damp fit27 B ∈ Icc 0.031725963042847407971788 0.031725963042847407971789 ∧
    slope fit27 B ∈ Icc 0.087529052483666915344578 0.087529052483666915344579 := by
  apply enclose valid27 eq (glucose27 eq)
  all_goals norm_num [level, gain, Excursion.damp, fit27]

end SDM.Cert
end
end

-- FitSlope
section
/-! ## Linearization of the normalized feedback at equilibrium -/

noncomputable section
namespace SDM.Cert

theorem signal_deriv {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C) :
    HasDerivAt (Excursion.signal p B) (slope p B) 0 := by
  let X := fun x : ℝ => max (B * (1 + x)) 0
  have hb := eq.hB
  have he : X 0 = B := by simp [X, max_eq_left hb.le]
  have hx : HasDerivAt X B 0 := by
    have hlin : HasDerivAt (fun x : ℝ => B * (1 + x)) B 0 := by
      simpa using (((hasDerivAt_id' (0 : ℝ)).const_add 1).const_mul B)
    apply hlin.congr_of_eventuallyEq
    filter_upwards [eventually_gt_nhds (show (-1 : ℝ) < 0 by norm_num)] with x ht
    exact max_eq_left (mul_pos hb (by linarith only [ht])).le
  have hp : HasDerivAt (fun x => X x ^ p.γ) (p.γ * B ^ p.γ) 0 := by
    refine (hx.rpow_const (Or.inl (by rw [he]; exact hb.ne'))).congr_deriv ?_
    rw [he, Real.rpow_sub_one hb.ne']
    field_simp
  have hd := add_pos (Real.rpow_pos_of_pos h.hα p.γ) (Real.rpow_pos_of_pos hb p.γ)
  have hh := hp.div (hp.const_add (p.α ^ p.γ)) (by rw [he]; exact hd.ne')
  refine ((hh.sub_const (p.hill B)).const_mul (p.a * p.d / p.c ^ 2)).congr_deriv ?_
  simp only [he, slope, Params.hill, max_eq_left hb.le]
  have hc := h.hc
  field_simp

end SDM.Cert
end
end

-- GridShoot
section
/-! ## From six interval inputs to the shooting sign test -/
namespace SDM.Cert.Grid

def decay (a t : Grid) : Grid := (a * t).expNeg
def ker (p t : Grid) : Grid := (decay p t - decay 1 t) / (1 - p)
def holdX (p l t : Grid) : Grid := -1 + (p + l) / p * (1 - decay 1 t - ker p t)
def holdW (p l t : Grid) : Grid := l - (p + l) * decay 1 t

def d₀ (p l : Grid) : Grid := l * (p + l) / p
def d₁ (p l : Grid) : Grid := -d₀ p l / ((1 - p)*(1 - p))
def d₂ (p l : Grid) : Grid := -d₀ p l - d₁ p l
def d₃ (p l : Grid) : Grid := d₀ p l * p / (1 - p)

def lossW (p l s : Grid) : Grid :=
  d₀ p l + d₁ p l * decay p s + (d₂ p l + d₃ p l * s) * decay 1 s

def lossX (p l s : Grid) : Grid :=
  d₀ p l * ((1 - decay p s) / p) + d₁ p l * (s * decay p s) +
  d₂ p l * ker p s + d₃ p l * ((ker p s - s * decay 1 s) / (1 - p))

def slideW (p l T s : Grid) : Grid := holdW p l (T+s) - lossW p l s
def slideX (p l T s : Grid) : Grid := holdX p l (T+s) - lossX p l s
def velocity (p l T s : Grid) : Grid := slideW p l T s - p * slideX p l T s
def filterSlope (p l T s : Grid) : Grid := -l * holdX p l s - slideW p l T s


def longCheck (p u : Grid) : Grid :=
  let a := 1 + (1-p)*u/(1+1)
  p * (a*a)

def checks (p l u v s b : Grid) : Bool :=
  before 0 p && before 0 l && before l (1-p) &&
  before 0 s && before s b && before b u && before u v &&
  before (holdX p l b) 0 && before 0 (holdX p l u) &&
  before 1 (longCheck p u) &&
  before (velocity p l u b) 0 && before 0 (velocity p l u s) &&
  before (slideW p l u s) p && before (filterSlope p l u s) 0 &&
  before 1 (slideX p l v s)

noncomputable section
variable {P L T U V S' B' : Grid} {p l t u v s b : ℝ}

theorem Holds.decay (hp : Holds P p) (ht : Holds T t)
    : Holds (decay P T) (Shooting.decay p t) := by
  rw [Shooting.decay, neg_mul]
  exact (hp.mul ht).expNeg

theorem Holds.ker (hp : Holds P p) (ht : Holds T t)
    : Holds (ker P T) (Shooting.ker p t) :=
  ((hp.decay ht).sub (one.decay ht)).div (one.sub hp)

theorem Holds.holdX (hp : Holds P p) (hl : Holds L l) (ht : Holds T t)
    : Holds (holdX P L T) (Shooting.holdX p l t) :=
  one.neg.add (((hp.add hl).div hp).mul ((one.sub (one.decay ht)).sub (hp.ker ht)))

theorem Holds.holdW (hp : Holds P p) (hl : Holds L l) (ht : Holds T t)
    : Holds (holdW P L T) (Shooting.holdW p l t) :=
  hl.sub ((hp.add hl).mul (one.decay ht))

theorem Holds.d₀ (hp : Holds P p) (hl : Holds L l)
    : Holds (d₀ P L) (Shooting.d₀ p l) :=
  (hl.mul (hp.add hl)).div hp

theorem Holds.d₁ (hp : Holds P p) (hl : Holds L l)
    : Holds (d₁ P L) (Shooting.d₁ p l) := by
  rw [Shooting.d₁,pow_two]
  exact (hp.d₀ hl).neg.div ((one.sub hp).mul (one.sub hp))

theorem Holds.d₂ (hp : Holds P p) (hl : Holds L l)
    : Holds (d₂ P L) (Shooting.d₂ p l) :=
  (hp.d₀ hl).neg.sub (hp.d₁ hl)

theorem Holds.d₃ (hp : Holds P p) (hl : Holds L l)
    : Holds (d₃ P L) (Shooting.d₃ p l) :=
  ((hp.d₀ hl).mul hp).div (one.sub hp)

theorem Holds.lossW (hp : Holds P p) (hl : Holds L l) (ht : Holds T t)
    : Holds (lossW P L T) (Shooting.lossW p l t) :=
  ((hp.d₀ hl).add ((hp.d₁ hl).mul (hp.decay ht))).add
    (((hp.d₂ hl).add ((hp.d₃ hl).mul ht)).mul (one.decay ht))

theorem Holds.lossX (hp : Holds P p) (hl : Holds L l) (ht : Holds T t)
    : Holds (lossX P L T) (Shooting.lossX p l t) :=
  ((((hp.d₀ hl).mul ((one.sub (hp.decay ht)).div hp)).add
    ((hp.d₁ hl).mul (ht.mul (hp.decay ht)))).add ((hp.d₂ hl).mul (hp.ker ht))).add
      ((hp.d₃ hl).mul (((hp.ker ht).sub (ht.mul (one.decay ht))).div (one.sub hp)))

theorem Holds.slideW (hp : Holds P p) (hl : Holds L l) (hu : Holds U u) (ht : Holds T t)
    : Holds (slideW P L U T) (Shooting.slideW p l u t) :=
  (hp.holdW hl (hu.add ht)).sub (hp.lossW hl ht)

theorem Holds.slideX (hp : Holds P p) (hl : Holds L l) (hu : Holds U u) (ht : Holds T t)
    : Holds (slideX P L U T) (Shooting.slideX p l u t) :=
  (hp.holdX hl (hu.add ht)).sub (hp.lossX hl ht)

theorem Holds.velocity (hp : Holds P p) (hl : Holds L l) (hu : Holds U u) (ht : Holds T t)
    : Holds (velocity P L U T) (Shooting.velocity p l u t) :=
  (hp.slideW hl hu ht).sub (hp.mul (hp.slideX hl hu ht))

theorem Holds.filterSlope (hp : Holds P p) (hl : Holds L l) (hu : Holds U u) (ht : Holds T t)
    : Holds (filterSlope P L U T) (Shooting.filterSlope p l u t) :=
  (hl.neg.mul (hp.holdX hl ht)).sub (hp.slideW hl hu ht)

theorem certifies (hp : Holds P p) (hl : Holds L l)
    (hu : Holds U u) (hv : Holds V v) (hs : Holds S' s) (hb : Holds B' b)
    (ok : checks P L U V S' B' = true) :
    Shooting.FiniteSigns p l u v s b := by
  simp only [checks,Bool.and_eq_true] at ok
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨p₀,l₀⟩,gap⟩,early⟩,later⟩,short⟩,ord⟩,beforeX⟩,afterX⟩,long⟩,late⟩,rising⟩,low⟩,fall⟩,high⟩ := ok
  have h₂ : Holds (1+1) 2 := by simpa only [one_add_one_eq_two] using one.add one
  have hq := one.add (((one.sub hp).mul hu).div h₂)
  have hlong := (one.lt (hp.mul (hq.mul hq)) long).le
  rw [← pow_two] at hlong
  exact ⟨⟨zero.lt hp p₀, zero.lt hl l₀, hl.lt (one.sub hp) gap⟩, zero.lt hs early,
    hs.lt hb later, hb.lt hu short, hu.lt hv ord, (hp.holdX hl hb).lt zero beforeX,
    zero.lt (hp.holdX hl hu) afterX, hlong, (hp.velocity hl hu hb).lt zero late,
    zero.lt (hp.velocity hl hu hs) rising, (hp.slideW hl hu hs).lt hp low,
    (hp.filterSlope hl hu hs).lt zero fall, one.lt (hp.slideX hl hv hs) high⟩

end
end SDM.Cert.Grid
end

-- FittedSigns
section
/-! ## The critical pair in each fitted record -/
noncomputable section
open Set SDM.Excursion SDM.Shooting
namespace SDM.Cert

variable {B C : ℝ}

/-- Exact sign test at subject 7, with the displayed times in minutes. -/
theorem signs7 (eq : Equilibrium fit7 B C) :
    Signs (damp fit7 B) (slope fit7 B)
      (63.311624355931 * fit7.c) (63.311624355932 * fit7.c)
      (23.85337939914516 * fit7.c) (24 * fit7.c) := by
  obtain ⟨⟨pl,pu⟩,⟨ll,lu⟩⟩ := bracket7 eq
  apply FiniteSigns.signs
  refine Grid.certifies
    (P := ⟨784918995330308073804880000000000000000, 784918995330308073804890000000000000000, true⟩)
    (L := ⟨1641456015073409289927940000000000000000, 1641456015073409289927950000000000000000, true⟩)
    (U := ⟨114885273556272392600000000000000000000000, 114885273556272392600000000000000000000000, true⟩)
    (V := ⟨114885273556274207200000000000000000000000, 114885273556274207200000000000000000000000, true⟩)
    (S' := ⟨43284342257688807336000000000000000000000, 43284342257688807336000000000000000000000, true⟩)
    (B' := ⟨43550400000000000000000000000000000000000, 43550400000000000000000000000000000000000, true⟩)
    ?_ ?_ ?_ ?_ ?_ ?_ (by decide +kernel)
  · norm_num [Grid.Holds, Grid.S]
    constructor <;> linarith only [pl,pu]
  · norm_num [Grid.Holds, Grid.S]
    constructor <;> linarith only [ll,lu]
  all_goals norm_num [Grid.Holds, Grid.S, fit7]

/-- Exact sign test at subject 27, with the displayed times in minutes. -/
theorem signs27 (eq : Equilibrium fit27 B C) :
    Signs (damp fit27 B) (slope fit27 B)
      (224.613093940801 * fit27.c) (224.613093940802 * fit27.c)
      (87.62172273769095 * fit27.c) (88 * fit27.c) := by
  obtain ⟨⟨pl,pu⟩,⟨ll,lu⟩⟩ := bracket27 eq
  apply FiniteSigns.signs
  refine Grid.certifies
    (P := ⟨317259630428474079717880000000000000000, 317259630428474079717890000000000000000, true⟩)
    (L := ⟨875290524836669153445780000000000000000, 875290524836669153445790000000000000000, true⟩)
    (U := ⟨202151784546720900000000000000000000000000, 202151784546720900000000000000000000000000, true⟩)
    (V := ⟨202151784546721800000000000000000000000000, 202151784546721800000000000000000000000000, true⟩)
    (S' := ⟨78859550463921855000000000000000000000000, 78859550463921855000000000000000000000000, true⟩)
    (B' := ⟨79200000000000000000000000000000000000000, 79200000000000000000000000000000000000000, true⟩)
    ?_ ?_ ?_ ?_ ?_ ?_ (by decide +kernel)
  · norm_num [Grid.Holds, Grid.S]
    constructor <;> linarith only [pl,pu]
  · norm_num [Grid.Holds, Grid.S]
    constructor <;> linarith only [ll,lu]
  all_goals norm_num [Grid.Holds, Grid.S, fit27]

end SDM.Cert
end
end

-- RobustThreshold
section
/-! ## Nonlinear obstructions. Window sizes in minutes and jumpLaw durations in scaled time. -/
noncomputable section
open Real Set Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Cert
open scoped Topology
namespace SDM.Shooting

def withWindow (p : Params) (K : ℝ) : Params := {p with T := K}

variable {p : Params} {B C K T t b s lo hi τ : ℝ}

theorem valid_window (h : Valid p) (hk : 0 < K) : Valid (withWindow p K) :=
  ⟨h.ha,h.hb,h.hc,h.hd,h.he,h.hα,h.hγ,hk,h.hW,h.hM,h.hr⟩

theorem eq_window (eq : Equilibrium p B C) (K : ℝ) : Equilibrium (withWindow p K) B C :=
  ⟨eq.hB,eq.hC,eq.glucose,eq.insulin⟩

theorem concrete_return (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (rates : Rates (damp p B) (slope p B))
    (ht : 0 < t) (htT : t ≤ T) (hT : T ≤ horizon p) :
    AELaw p (jumpLaw p T t) ∧ ∃ (R : ℝ × ℝ → ℝ × ℝ),
      R 0 = 0 ∧ HasFDerivAt R (blockMap (damp p B) (slope p B) T t) 0 ∧
      SampledReturn p B C ((T + t) / p.c) (jumpLaw p T t) R := by
  have law := jumpLaw_admissible h ht htT hT
  obtain ⟨loc,realized⟩ := return_of_blocks h hγ eq ht.le htT law
    (fun _ _ _ sol => jumpLaw_block h eq ht htT sol)
  obtain ⟨A, hA, data⟩ := return_history_bound p eq.hB C
  obtain ⟨K, hK, observe⟩ := return_state_bound p eq.hB C
  have h₀ : signal p B 0 = 0 := by simp [signal]
  refine ⟨law, _, loc.zero rates.hp.le ht.le htT h₀,
    loc.derivative rates ht htT h₀ (signal_deriv h eq), A, K, hA, hK, ?_⟩
  filter_upwards [realized] with z hz
  obtain ⟨hist, x, sol, iter⟩ := hz
  refine ⟨_, _, x, hist, sol, data z, ?_⟩
  intro n
  rw [← iter n, ← mul_div_assoc]
  exact observe _ _

/-- No local exponential estimate works for this single law. -/
def UnitWitness (p : Params) (B C T t : ℝ) : Prop :=
  AELaw p (jumpLaw p T t) ∧
  ¬∃ D ρ δ₀ : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < δ₀ ∧
    LocalCurrentBound p B C (jumpLaw p T t) D ρ δ₀

/-- One sampling law and escape radius for arbitrarily close initial data. -/
def EscapeWitness (p : Params) (B C T t : ℝ) : Prop :=
  AELaw p (jumpLaw p T t) ∧ ∃ ε : ℝ, 0 < ε ∧ ∀ δ : ℝ, 0 < δ →
    ∃ a i x, History p a i ∧ Solution p a i (jumpLaw p T t) x ∧ Near p B C a i δ ∧
      ∃ n : ℕ, ε ≤ |(x (n * ((T+t)/p.c))).1 - B| + |(x (n * ((T+t)/p.c))).2 - C|

theorem UnitWitness.no_segments (w : UnitWitness p B C T t) (h : Valid p) :
    ¬LocalSegments p B C := by
  rintro ⟨D,ρ,δ₀,hD,hρ,hδ,bound⟩
  refine w.2 ⟨D,ρ,δ₀,hD,hρ,hδ,?_⟩
  intro g i x hg sol δ hd near u hu
  exact bound g i _ x hg w.1 sol δ hd near u hu u ⟨sub_le_self _ h.hT.le,le_rfl⟩

structure Cutoff (p : Params) (B C b τ : ℝ) : Prop where
  pos : 0 < τ
  unit : height (damp p B) (slope p B) b (τ*p.c) = 1
  unique : ∀ u : ℝ, 0 ≤ u → height (damp p B) (slope p B) b (u*p.c) = 1 → u = τ
  critical : ∃ t ∈ Ioo 0 b, ∀ K : ℝ, τ ≤ K →
    UnitWitness (withWindow p K) B C (τ*p.c) t
  above : ∀ K : ℝ, τ < K →
    (¬Lyapunov (withWindow p K) B C) ∧
    ∃ U ∈ Ioc (τ*p.c) (K*p.c), ∃ t ∈ Ioo 0 b, EscapeWitness (withWindow p K) B C U t

theorem cutoff_of_signs (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (signs : Signs (damp p B) (slope p B) (lo*p.c) (hi*p.c) s b) :
    ∃ τ ∈ Ioo lo hi, Cutoff p B C b τ := by
  obtain ⟨T,hT,unit,⟨t,ht,_,diag⟩,_,gt⟩ := signs.critical_block
  have hp := signs.start_pos.trans hT.1
  have hc := h.hc
  have hτ := div_pos hp hc
  refine ⟨T/p.c, ⟨(lt_div_iff₀ hc).mpr hT.1, (div_lt_iff₀ hc).mpr hT.2⟩, hτ, ?_, ?_, ?_, ?_⟩
  · rwa [div_mul_cancel₀ _ hc.ne']
  · intro u hu hu'
    have he := (height_strictMono signs.toRates signs.sample_pos.le).injOn
      (mul_nonneg hu hc.le) hp.le (hu'.trans unit.symm)
    exact (eq_div_iff hc.ne').mpr he
  · refine ⟨t,ht,?_⟩
    intro K hk
    rw [div_mul_cancel₀ _ hc.ne']
    have hv := valid_window h (hτ.trans_le hk)
    obtain ⟨law,R,fix,der,sampled⟩ := concrete_return hv hγ (eq_window eq K)
      signs.toRates ht.1 ((ht.2.trans signs.short).trans hT.1).le ((div_le_iff₀ hc).mp hk)
    refine ⟨law,sampled.no_local_exponential (div_pos (add_pos hp ht.1) hv.hc)
      fix der (v := (1,0)) (by simp) ?_⟩
    simpa using! diag (1,0)
  · intro K hk
    rw [div_mul_cancel₀ _ hc.ne']
    let U := min (K*p.c) (hi*p.c)
    have hv := valid_window h (hτ.trans hk)
    have hU : T < U := lt_min ((div_lt_iff₀ hc).mp hk) hT.2
    have hu : U ≤ K*p.c := min_le_left _ _
    have hi' : U ≤ hi*p.c := min_le_right _ _
    obtain ⟨r,hr,_,hm,hd⟩ := signs.bracket_block ⟨(hT.1.trans hU).le,hi'⟩
    have hrU := (((hr.2.trans signs.short).trans hT.1).trans hU).le
    obtain ⟨law,R,fix,der,sampled⟩ := concrete_return hv hγ (eq_window eq K)
      signs.toRates hr.1 hrU hu
    have he : blockMap (damp (withWindow p K) B) (slope (withWindow p K) B) U r =
        returnDiag (height (damp p B) (slope p B) b U)
          (multiplier (damp p B) (slope p B) U r) := ContinuousLinearMap.ext hd
    rw [he] at der
    have hg := gt U ⟨hU,hi'⟩
    have hm' := abs_le.mpr ⟨hm.1.le,hm.2.le.trans zero_le_one⟩
    exact ⟨sampled.not_lyapunov hv law (div_pos (add_pos (hp.trans hU) hr.1) hv.hc).le
      hg hm' fix der,U,⟨hU,hu⟩,r,hr,law,sampled.escape hg hm' fix der⟩

end SDM.Shooting
end
end

-- ZeroCase
section
/-! ## A crossing on a finite time interval

The comparison uses one delay length before the start of its profile.
The profile itself starts at most one delay length before its zero. Thus
two delay lengths of history before a zero suffice for the peak bound.
-/

noncomputable section
open Set Filter MeasureTheory
namespace SDM.Excursion

/-- Use the last zero, so the state has the terminal sign up to t.
Zeros may accumulate, including at the endpoint. -/
private theorem last_nonnegative {y : ℝ → ℝ} {s t : ℝ}
    (cy : ContinuousOn y (Icc s t)) (ht : 0 ≤ y t)
    (zero : ∃ u ∈ Icc s t, y u = 0) :
    ∃ b ∈ Icc s t, y b = 0 ∧ ∀ u ∈ Icc b t, 0 ≤ y u := by
  let A := Icc s t ∩ y ⁻¹' ({0} : Set ℝ)
  have hc : IsCompact A := isCompact_Icc.of_isClosed_subset
    (cy.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨u, hu, hz⟩ := zero
  obtain ⟨b, hb, hm⟩ := hc.exists_isMaxOn ⟨u, hu, hz⟩ continuousOn_id
  have hzero : y b = 0 := hb.2
  refine ⟨b, hb.1, hzero, ?_⟩
  intro r hr
  rcases hr.1.eq_or_lt with rfl | hbr
  · exact hzero.ge
  by_contra! hn
  have hsub := Icc_subset_Icc (hb.1.1.trans hr.1) (le_refl t)
  obtain ⟨w, hw, he⟩ := intermediate_value_Icc hr.2 (cy.mono hsub)
    (show (0 : ℝ) ∈ Icc (y r) (y t) from ⟨hn.le, ht⟩)
  have hwb : w ≤ b := hm (show w ∈ A from ⟨hsub hw, he⟩)
  exact hbr.not_ge (hw.1.trans hwb)

variable {β T ρ g a t r x : ℝ} {J q Z : ℝ → ℝ}

/-- Divide by the signed opposite amplitude x, reducing either sign
of the terminal excursion to the same window comparison. -/
private theorem Path.signed_crossing (h : Path β T J q Z) (ht : 0 ≤ T) (mono : Monotone J)
    (prof : ShortProfiles ρ β T J (fun _ => g)) (ha : 0 ≤ a)
    (hx : x ≠ 0) (hxρ : x ∈ Icc (-ρ) ρ)
    (floor : ∀ s ∈ Icc a t, -1 ≤ -q s / x) (terminal : 0 ≤ -q t / x)
    (zero : ∃ b ∈ Icc (a + 2 * T) t, q b = 0) : -q t / x ≤ g := by
  let y (s : ℝ) := -q s / x
  let W (s : ℝ) := -Z s / x
  have cy : ContinuousOn y (Ici 0) := h.cq.neg.div_const x
  have ci : ContinuousOn y (Icc (a + 2 * T) t) :=
    cy.mono fun _ hs => (show 0 ≤ a + 2 * T by positivity).trans hs.1
  have zy : ∃ b ∈ Icc (a + 2 * T) t, y b = 0 := by
    obtain ⟨b, hb, hz⟩ := zero
    exact ⟨b, hb, by simp [y, hz]⟩
  obtain ⟨b, hb, hz, hy⟩ := last_nonnegative ci terminal zy
  obtain ⟨c, v, V, hc, p⟩ := prof x hxρ hx b
  have hac : a ≤ c - T := by linarith only [hb.1, hc]
  have hc0 := ha.trans (hac.trans (sub_le_self c ht))
  have hct := p.ab.le.trans hb.2
  have seg := h.seg c t hc0 hct
  have wh : Window c b t T β (-x) 1 y W v V (source J x) := by
    refine ⟨cy.mono (fun _ hs => hc0.trans hs.1), p.cv.mono Icc_subset_Ici_self, ?_,
      p.acV t hct, fun s hs => p.pos s hs.1, ?_, fun s hs => p.dv s hs.1, ?_, ?_, ?_⟩
    · have eq : W = fun s => (-x⁻¹) * Z s := by
        funext s
        dsimp [W]
        rw [div_eq_mul_inv]
        ring
      rw [eq]
      exact seg.acZ.const_mul _
    · intro s hs
      refine ((seg.dy s hs).neg.div_const x).congr_deriv ?_
      dsimp [W, y]
      field_simp
      ring
    · filter_upwards [seg.force] with s hs hs'
      obtain ⟨u, hu, hd⟩ := hs hs'
      refine ⟨_, u, hd.neg.div_const x, hu, le_of_eq ?_⟩
      dsimp [W, y, source]
      rw [show -x * (-q u / x) = q u by field_simp]
      ring
    · exact Eventually.of_forall fun s hs => ⟨_, p.before s hs, by ring⟩
    · exact Eventually.of_forall fun s hs => ⟨_, p.after s hs.1, by ring⟩
  have hm : ∀ s ∈ Icc (c - T) b, v c ≤ y s :=
    fun s hs => p.start.le.trans (floor s (Icc_subset_Icc hac hb.2 hs))
  have he := wh.compare p.ab hb.2 ht zero_le_one (source_antitone mono hx) p.inc hm hz p.cross hy
  exact (he.2 t ⟨hb.2, le_rfl⟩).1.trans (p.peak t hb.2)

/-- Once the path has a zero at least two delay lengths into the
bounded interval, the constant profile gain bounds the final amplitude. -/
theorem Path.crossing (h : Path β T J q Z) (ht : 0 ≤ T) (mono : Monotone J)
    (prof : ShortProfiles ρ β T J (fun _ => g)) (hg : 0 ≤ g)
    (ha : 0 ≤ a) (hr : 0 < r) (hrρ : r ≤ ρ) (cap : ∀ s ∈ Icc a t, |q s| ≤ r)
    (zero : ∃ b ∈ Icc (a + 2 * T) t, q b = 0) : |q t| ≤ g * r := by
  have hrr : -r ≤ r := (neg_nonpos.mpr hr.le).trans hr.le
  rcases lt_trichotomy (q t) 0 with hn | hz | hp
  · have floor : ∀ s ∈ Icc a t, -1 ≤ -q s / r := by
      intro s hs
      rw [le_div_iff₀ hr]
      linarith only [(abs_le.mp (cap s hs)).2]
    rw [abs_of_neg hn]
    exact (div_le_iff₀ hr).mp (h.signed_crossing ht mono prof ha hr.ne'
      ⟨(neg_le_neg hrρ).trans hrr, hrρ⟩ floor (div_nonneg (neg_nonneg.mpr hn.le) hr.le) zero)
  · rw [hz, abs_zero]
    exact mul_nonneg hg hr.le
  · have hn := neg_neg_of_pos hr
    have floor : ∀ s ∈ Icc a t, -1 ≤ -q s / -r := by
      intro s hs
      rw [le_div_iff_of_neg hn]
      linarith only [(abs_le.mp (cap s hs)).1]
    have he := h.signed_crossing ht mono prof ha hn.ne
      ⟨neg_le_neg hrρ, hrr.trans hrρ⟩ floor
      (div_nonneg_of_nonpos (neg_nonpos.mpr hp.le) hn.le) zero
    rw [abs_of_pos hp]
    rwa [neg_div_neg_eq, div_le_iff₀ hr] at he

end SDM.Excursion
end
end

-- NoZero
section
/-!
# Decay on an interval without zeros

Orient both variables by the sign of the terminal glucose deviation.
After one delay window the signed filter input is nonpositive. A first
waiting time bounds the signed filter from above, and a second allows
the glucose deviation to drop to half its starting bound.
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM.Excursion

variable {β T : ℝ} {J q Z : ℝ → ℝ}

private theorem terminal_sign {b t : ℝ} (cq : ContinuousOn q (Icc b t))
    (hz : ¬∃ s ∈ Icc b t, q s = 0) (mono : Monotone J) (root : J 0 = 0) :
    ∃ σ : ℝ, (∀ y : ℝ, σ * y ≤ |y|) ∧ σ * q t = |q t| ∧
      ∀ s ∈ Icc b t, 0 ≤ σ * J (q s) := by
  rcases le_total 0 (q t) with ht | ht
  · refine ⟨1, fun y => by rw [one_mul]; exact le_abs_self y,
      by rw [one_mul, abs_of_nonneg ht], ?_⟩
    intro s hs
    have hq : 0 ≤ q s := by
      by_contra! hn
      obtain ⟨u, hu, he⟩ := intermediate_value_Icc hs.2 (cq.mono (Icc_subset_Icc hs.1 le_rfl))
        (show (0 : ℝ) ∈ Icc (q s) (q t) from ⟨hn.le, ht⟩)
      exact hz ⟨u, ⟨hs.1.trans hu.1, hu.2⟩, he⟩
    rw [one_mul]
    exact root.symm.le.trans (mono hq)
  · refine ⟨-1, fun y => by rw [neg_one_mul]; exact neg_le_abs y,
      by rw [neg_one_mul, abs_of_nonpos ht], ?_⟩
    intro s hs
    have hq : q s ≤ 0 := by
      by_contra! hn
      obtain ⟨u, hu, he⟩ := intermediate_value_Icc' hs.2 (cq.mono (Icc_subset_Icc hs.1 le_rfl))
        (show (0 : ℝ) ∈ Icc (q t) (q s) from ⟨ht, hn.le⟩)
      exact hz ⟨u, ⟨hs.1.trans hu.1, hu.2⟩, he⟩
    rw [neg_one_mul, neg_nonneg]
    exact (mono hq).trans root.le

/-- A linear lower bound on the exponential suffices for both waiting times. -/
private theorem weighted_drop {x y a b c : ℝ} (h : x * exp b ≤ y * exp a)
    (hc : 0 ≤ c) (start : y ≤ c * (b - a)) : x ≤ c := by
  have he : b - a ≤ exp (b - a) :=
    (le_add_of_nonneg_right zero_le_one).trans (add_one_le_exp _)
  have h' := mul_le_mul_of_nonneg_right
    (start.trans (mul_le_mul_of_nonneg_left he hc)) (exp_pos a).le
  rw [mul_assoc, ← exp_add, sub_add_cancel] at h'
  exact le_of_mul_le_mul_right (h.trans h') (exp_pos b)

private theorem signed_filter {v u σ : ℝ} (path : Path β T J q Z) (hv : 0 ≤ v)
    (hvu : v ≤ u) (sign : ∀ s ∈ Icc (v - T) u, 0 ≤ σ * J (q s)) :
    σ * Z u * exp u ≤ σ * Z v * exp v := by
  have seg := path.seg v u hv hvu
  have force : ∀ᵐ s : ℝ, s ∈ Ioo v u → ∃ d : ℝ,
      HasDerivAt (fun s => σ * Z s) d s ∧ d + 1 * (σ * Z s) ≤ 0 := by
    filter_upwards [seg.force] with s hs hsu
    obtain ⟨w, hw, hd⟩ := hs hsu
    have hs' := sign w ⟨(sub_le_sub hsu.1.le (le_refl T)).trans hw.1, hw.2.trans hsu.2.le⟩
    exact ⟨_, hd.const_mul σ, by linarith only [hs']⟩
  simpa only [one_mul] using AEStability.ac_comparison hvu (seg.acZ.const_mul σ) force

private theorem signed_glucose {v t σ r : ℝ} (path : Path β T J q Z)
    (hp : 0 < β) (hr : 0 < r) (hv : 0 ≤ v) (hvt : v ≤ t)
    (cap : ∀ u ∈ Ioo v t, |q u| ≤ 1 / 2)
    (filterBound : ∀ u ∈ Ioo v t, σ * Z u ≤ β * r / 8) :
    (σ * q t - r / 4) * exp (β * t) ≤ (σ * q v - r / 4) * exp (β * v) := by
  let F (u : ℝ) := (σ * q u - r / 4) * exp (β * u)
  have cq : ContinuousOn q (Icc v t) := path.cq.mono (fun _ hu => hv.trans hu.1)
  have cf : ContinuousOn F (Icc v t) :=
    ((cq.const_mul σ).sub continuousOn_const).mul
      (show Continuous (fun u : ℝ => exp (β * u)) by fun_prop).continuousOn
  have df (u : ℝ) (hu : u ∈ Ioo v t) :
      HasDerivAt F ((σ * Z u * (1 + q u) - β * r / 4) * exp (β * u)) u := by
    have dq := (path.seg v t hv hvt).dy u hu
    refine ((((dq.const_mul σ).sub_const (r / 4)).fun_mul
      ((hasDerivAt_id' u).const_mul β).exp)).congr_deriv ?_
    ring
  have anti : AntitoneOn F (Icc v t) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc v t) cf ?_ ?_
    · rw [interior_Icc]
      exact fun u hu => (df u hu).differentiableAt.differentiableWithinAt
    · rw [interior_Icc]
      intro u hu
      rw [(df u hu).deriv]
      obtain ⟨lo, hi⟩ := abs_le.mp (cap u hu)
      have hf := mul_le_mul (filterBound u hu) (show 1 + q u ≤ 2 by linarith)
        (by linarith) (by positivity)
      exact mul_nonpos_of_nonpos_of_nonneg (by linarith only [hf]) (exp_pos _).le
  exact anti (left_mem_Icc.mpr hvt) (right_mem_Icc.mpr hvt) hvt

/-- If no zero occurs after the two-window lookback, a fixed waiting time
halves the glucose bound. The time is independent of the path and radius. -/
theorem no_zero_decay {β T L : ℝ} {J : ℝ → ℝ} (hp : 0 < β) (ht : 0 ≤ T)
    (hl : 0 < L) (mono : Monotone J) (root : J 0 = 0) :
    ∃ D : ℝ, 0 < D ∧ ∀ (q Z : ℝ → ℝ), Path β T J q Z → ∀ (a t r : ℝ),
      0 ≤ a → 0 < r → r ≤ 1 / 2 → a + 3 * T + D ≤ t →
      (∀ s ∈ Icc a t, |q s| ≤ r) → |Z (a + 3 * T)| ≤ L * r →
      (¬∃ b ∈ Icc (a + 2 * T) t, q b = 0) → |q t| ≤ r / 2 := by
  let d := (8 * L + 4) / β
  have hd : 0 < d := by unfold d; positivity
  have he : β * d = 8 * L + 4 := mul_div_cancel₀ _ hp.ne'
  refine ⟨2 * d, by positivity, ?_⟩
  intro q Z path a t r ha hr hr' time cap init hz
  let v := a + 3 * T
  let b := v + d
  have hav : a ≤ v := le_add_of_nonneg_right (by positivity)
  have hab : a ≤ b := hav.trans (le_add_of_nonneg_right hd.le)
  have hbt : b + d ≤ t := by unfold b v; linarith only [time]
  have hbt' : b ≤ t := (le_add_of_nonneg_right hd.le).trans hbt
  have cq : ContinuousOn q (Icc (a + 2 * T) t) :=
    path.cq.mono (fun _ hu => (show 0 ≤ a + 2 * T by positivity).trans hu.1)
  obtain ⟨σ, hσ, finish, sign⟩ := terminal_sign cq hz mono root
  have filterBound (u : ℝ) (hu : u ∈ Ioo b t) : σ * Z u ≤ β * r / 8 := by
    have hvu : d ≤ u - v := by unfold b at hu; linarith only [hu.1]
    have hforce : ∀ s ∈ Icc (v - T) u, 0 ≤ σ * J (q s) := by
      intro s hs
      exact sign s ⟨by unfold v at hs; linarith only [hs.1], hs.2.trans hu.2.le⟩
    have hcomp := signed_filter path (ha.trans hav) (sub_nonneg.mp (hd.le.trans hvu)) hforce
    refine weighted_drop hcomp (by positivity) ?_
    have hL : 8 * L ≤ β * (u - v) := by
      linarith only [he, mul_le_mul_of_nonneg_left hvu hp.le]
    have hi : σ * Z v ≤ L * r := (hσ _).trans init
    linarith only [hi, mul_le_mul_of_nonneg_right hL hr.le]
  have hcomp := signed_glucose path hp hr (ha.trans hab) hbt'
    (fun u hu => (cap u ⟨hab.trans hu.1.le, hu.2.le⟩).trans hr') filterBound
  have hdrop : σ * q t - r / 4 ≤ r / 4 := by
    refine weighted_drop hcomp (by positivity) ?_
    have htime : 4 ≤ β * t - β * b := by
      linarith only [he, hl, mul_le_mul_of_nonneg_left hbt hp.le]
    have hi := (hσ _).trans (cap b ⟨hab, hbt'⟩)
    linarith only [hi, hr, mul_le_mul_of_nonneg_right htime hr.le]
  rw [finish] at hdrop
  linarith only [hdrop]

end SDM.Excursion
end
end

-- FilterBudget
section
/-!
# Uniform local bounds for the filter

When the observed state stays in a small interval, differentiability of
the response at zero controls every possible filter input. An integrating
factor bounds the remaining contribution of the initial filter value.
-/

noncomputable section
open Set Real Filter MeasureTheory
open scoped Topology
namespace SDM.Excursion

/-- A bound on all candidate inputs gives exponential decay of the
excess over that bound. Choose the sign at the final time so that no
derivative of the absolute value is needed. -/
theorem Segment.filter_decay {β T s t m : ℝ} {J q Z : ℝ → ℝ}
    (seg : Segment β T J q Z s t) (hst : s ≤ t)
    (bound : ∀ x ∈ Ioo s t, ∀ y ∈ Icc (x - T) x, |J (q y)| ≤ m) :
    exp (t - s) * (|Z t| - m) ≤ |Z s| - m := by
  obtain ⟨e, he, hsign⟩ : ∃ e : ℝ, (∀ x : ℝ, e * x ≤ |x|) ∧ e * Z t = |Z t| := by
    rcases le_total 0 (Z t) with hp | hn
    · exact ⟨1, fun x => by simpa using le_abs_self x, by rw [one_mul, abs_of_nonneg hp]⟩
    · exact ⟨-1, fun x => by simpa using neg_le_abs x, by rw [neg_one_mul, abs_of_nonpos hn]⟩
  let f (x : ℝ) := exp (x - s) * (e * Z x - m)
  have hc : AbsolutelyContinuousOnInterval (fun _ : ℝ => m) s t :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have hE : AbsolutelyContinuousOnInterval (fun x : ℝ => exp (x - s)) s t :=
    ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
  have hac : AbsolutelyContinuousOnInterval f s t :=
    hE.fun_mul ((seg.acZ.const_mul e).fun_sub hc)
  have hf : f t ≤ f s := by
    rw [← sub_nonpos, ← hac.integral_deriv_eq_sub, intervalIntegral.integral_of_le hst,
      integral_Ioc_eq_integral_Ioo]
    apply integral_nonpos_of_ae
    apply (ae_restrict_iff' measurableSet_Ioo).mpr
    filter_upwards [seg.force] with x hd hx
    obtain ⟨y, hy, hZ⟩ := hd hx
    have hi : e * -J (q y) ≤ m := (he _).trans (by rw [abs_neg]; exact bound x hx y hy)
    have hD : HasDerivAt (fun u => exp (u - s)) (exp (x - s)) x := by
      simpa using ((hasDerivAt_id' x).sub_const s).exp
    unfold f
    rw [(hD.fun_mul ((hZ.const_mul e).sub_const m)).deriv]
    change _ ≤ (0 : ℝ)
    linarith only [mul_le_mul_of_nonneg_left hi (exp_pos (x - s)).le]
  dsimp only [f] at hf
  rw [hsign, sub_self, exp_zero, one_mul] at hf
  exact hf.trans (sub_le_sub_right (he (Z s)) m)

/-- Once a full observation window lies in the radius-r tube, the filter
stays below Lr and falls below Lr/2 after two further time units. The
constants work for all paths and starting times at once. -/
theorem filter_budget {β T l : ℝ} {J : ℝ → ℝ} (ht : 0 ≤ T) (root : J 0 = 0)
    (dj : HasDerivAt J l 0) :
    ∃ L ρ : ℝ, 1 ≤ L ∧ 0 < ρ ∧ ∀ (q Z : ℝ → ℝ), Path β T J q Z →
      ∀ (a t r : ℝ), 0 ≤ a → 0 < r → r ≤ ρ → a + T ≤ t →
        (∀ s ∈ Icc a t, |q s| ≤ r) → |Z (a + T)| ≤ L * r →
        |Z t| ≤ L * r ∧ (a + T + 2 ≤ t → |Z t| ≤ L * (r / 2)) := by
  obtain ⟨C, hC, hJ⟩ := dj.isBigO_sub.exists_pos
  have hj : ∀ᶠ x in 𝓝 (0 : ℝ), |J x| ≤ C * |x| := by
    simpa only [root, sub_zero, Real.norm_eq_abs] using hJ.bound
  obtain ⟨ρ, hρ, hloc⟩ := Metric.nhds_basis_closedBall.mem_iff.mp hj
  let L := max 1 (4 * C)
  have hL : 1 ≤ L := le_max_left _ _
  refine ⟨L, ρ, hL, hρ, ?_⟩
  intro q Z path a t r ha hr hrρ hat hq hZ
  have seg := path.seg (a + T) t (add_nonneg ha ht) hat
  have bound (x : ℝ) (hx : x ∈ Ioo (a + T) t) (y : ℝ) (hy : y ∈ Icc (x - T) x) :
      |J (q y)| ≤ L * r / 4 := by
    have hy' := hq y ⟨(le_sub_iff_add_le.mpr hx.1.le).trans hy.1, hy.2.trans hx.2.le⟩
    have hyρ : q y ∈ Metric.closedBall 0 ρ := by
      rw [Metric.mem_closedBall, Real.dist_eq, sub_zero]
      exact hy'.trans hrρ
    have hbound : |J (q y)| ≤ C * |q y| := hloc hyρ
    have hCL : 4 * C ≤ L := le_max_right _ _
    linarith only [hbound, mul_le_mul_of_nonneg_left hy' hC.le,
      mul_le_mul_of_nonneg_right hCL hr.le]
  have hd := seg.filter_decay hat bound
  have hm : 0 ≤ L * r := mul_nonneg (zero_le_one.trans hL) hr.le
  constructor
  · apply le_of_mul_le_mul_left _ (exp_pos (t - (a + T)))
    have he := one_le_exp_iff.mpr (sub_nonneg.mpr hat)
    linarith only [hd, hZ, mul_le_mul_of_nonneg_right he hm]
  · intro ht'
    apply le_of_mul_le_mul_left _ (exp_pos (t - (a + T)))
    have he : 3 ≤ exp (t - (a + T)) := by
      linarith only [ht', add_one_le_exp (t - (a + T))]
    linarith only [hd, hZ, mul_le_mul_of_nonneg_right he hm]

end SDM.Excursion
end
end

-- GeometricBootstrap
section
/-!
# Exponential decay from a fixed contraction of the excursion cap

Only the observed coordinate q needs to be continuous. The filter Z
enters each comparison at a single time T after its starting point.
-/

noncomputable section
open Set Real
namespace SDM.Excursion

/-- A strict improvement at every possible first contact prevents exit. -/
private theorem geometric_barrier {q : ℝ → ℝ} {r D : ℝ} (hd : 0 ≤ D)
    (cq : ContinuousOn q (Ici 0)) (early : ∀ t ∈ Icc 0 D, |q t| < r)
    (later : ∀ t, D ≤ t → (∀ s ∈ Icc 0 t, |q s| ≤ r) → |q t| < r) :
    ∀ t, 0 ≤ t → |q t| ≤ r := by
  have hit {t : ℝ} (ht : 0 ≤ t) (h : r ≤ |q t|) :
      ∃ u ∈ Icc 0 t, |q u| = r :=
    intermediate_value_Icc ht (cq.abs.mono Icc_subset_Ici_self)
      ⟨(early 0 ⟨le_rfl, hd⟩).le, h⟩
  intro t ht
  by_contra! hbad
  obtain ⟨v, hv, hv'⟩ := hit ht hbad.le
  let S := {s ∈ Ici (0 : ℝ) | |q s| = r}
  have closed : IsClosed S :=
    cq.abs.preimage_isClosed_of_isClosed isClosed_Ici isClosed_singleton
  have bd : BddBelow S := ⟨0, fun _ h => h.1⟩
  let u := sInf S
  have hu : u ∈ S := closed.csInf_mem ⟨v, hv.1, hv'⟩ bd
  have heq : |q u| = r := hu.2
  apply heq.not_lt
  rcases le_total u D with h | h
  · exact early u ⟨hu.1, h⟩
  apply later u h
  intro s hs
  rcases hs.2.eq_or_lt with hsu | hsu
  · rw [hsu, heq]
  by_contra! hhigh
  obtain ⟨w, hw, hw'⟩ := hit hs.1 hhigh.le
  exact (hw.2.trans_lt hsu).not_ge (csInf_le bd (show w ∈ S from ⟨hw.1, hw'⟩))

/-- A uniform finite-time bound and a contraction on every admissible
interval give exponential stability. The constants depend only on
the filter multiplier L, the block duration D and the gain g. -/
theorem geometric_bootstrap {T L D ρ g : ℝ} (ht : 0 ≤ T) (hl : 1 ≤ L) (hd : 0 < D)
    (hdt : T ≤ D) (hρ : 0 < ρ) (hg : 0 < g) (hg' : g < 1) :
    ∃ K rate : ℝ, 0 < K ∧ 0 < rate ∧ ∀ (q Z : ℝ → ℝ), ContinuousOn q (Ici 0) →
      (∀ a t r : ℝ, 0 ≤ a → 0 < r → r ≤ ρ → a+D ≤ t →
        (∀ s ∈ Icc a t, |q s| ≤ r) → |Z (a+T)| ≤ L*r →
        |q t| ≤ g*r ∧ |Z t| ≤ L*(g*r)) →
      ∀ r : ℝ, 0 < r → r ≤ ρ → (∀ t ∈ Icc 0 D, |q t| + |Z t| ≤ r/2) →
      ∀ t, 0 ≤ t → |q t| + |Z t| ≤ K*r*Real.exp (-rate*t) := by
  have hL := zero_lt_one.trans_le hl
  have hlog := Real.log_neg hg hg'
  refine ⟨(1 + L) / g, -Real.log g / D, by positivity, div_pos (neg_pos.mpr hlog) hd, ?_⟩
  intro q Z cq step r hr hcap init
  have hz0 (t : ℝ) (hit : t ∈ Icc 0 D) : |Z t| ≤ L * r :=
    (le_add_of_nonneg_left (abs_nonneg (q t))).trans ((init t hit).trans
      ((half_le_self hr.le).trans (le_mul_of_one_le_left hr.le hl)))
  have first (t : ℝ) (h : D ≤ t) (prior : ∀ s ∈ Icc 0 t, |q s| ≤ r) :
      |q t| ≤ g * r ∧ |Z t| ≤ L * (g * r) := by
    apply step 0 t r le_rfl hr hcap (by simpa using h) prior
    rw [zero_add]
    exact hz0 T ⟨ht, hdt⟩
  have base : ∀ t, 0 ≤ t → |q t| ≤ r := by
    apply geometric_barrier hd.le cq
    · intro t hit
      exact ((le_add_of_nonneg_right (abs_nonneg (Z t))).trans (init t hit)).trans_lt
        (half_lt_self hr)
    · intro t h prior
      exact (first t h prior).1.trans_lt (mul_lt_of_lt_one_left hr hg')
  have tail (n : ℕ) : ∀ t : ℝ, (n : ℝ) * D ≤ t →
      |q t| ≤ g ^ n * r ∧ |Z t| ≤ L * (g ^ n * r) := by
    induction n with
    | zero =>
      simp only [Nat.cast_zero, zero_mul, pow_zero, one_mul]
      intro t h
      refine ⟨base t h, ?_⟩
      rcases le_total t D with htD | htD
      · exact hz0 t ⟨h, htD⟩
      exact (first t htD (fun s hs => base s hs.1)).2.trans
        (mul_le_mul_of_nonneg_left (mul_le_of_le_one_left hr.le hg'.le) hL.le)
    | succ n ih =>
      intro t h
      rw [Nat.cast_succ, add_mul, one_mul] at h
      have rad : g ^ n * r ≤ ρ :=
        (mul_le_mul_of_nonneg_left hcap (pow_nonneg hg.le _)).trans
          (mul_le_of_le_one_left hρ.le (pow_le_one₀ hg.le hg'.le))
      rw [pow_succ', mul_assoc]
      exact step (n * D) t (g ^ n * r) (by positivity) (by positivity) rad h
        (fun s hs => (ih s hs.1).1) (ih _ (le_add_of_nonneg_right ht)).2
  intro t h
  let n := ⌊t / D⌋₊
  obtain ⟨hq, hz⟩ := tail n t ((le_div_iff₀ hd).mp (Nat.floor_le (div_nonneg h hd.le)))
  have e : g ^ (n+1) ≤ Real.exp (-(-Real.log g / D) * t) := by
    calc
      _ = Real.exp (((n+1 : ℕ) : ℝ) * Real.log g) := by rw [Real.exp_nat_mul, Real.exp_log hg]
      _ ≤ Real.exp (t / D * Real.log g) := by
        rw [Real.exp_le_exp, Nat.cast_succ]
        exact mul_le_mul_of_nonpos_right (Nat.lt_floor_add_one _).le hlog.le
      _ = _ := by ring_nf
  calc
    _ ≤ g ^ n * r + L * (g ^ n * r) := add_le_add hq hz
    _ = (1 + L) / g * r * g ^ (n+1) := by rw [pow_succ]; field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left e (by positivity)

end SDM.Excursion
end
end

-- SmallDecay
section
/-! ## A strict excursion gain implies uniform local exponential decay -/
noncomputable section
open Set
namespace SDM.Excursion

theorem small_decay {β T l ρ g : ℝ} {J : ℝ → ℝ}
    (hp : 0 < β) (ht : 0 ≤ T) (mono : Monotone J) (root : J 0 = 0)
    (dj : HasDerivAt J l 0) (hρ : 0 < ρ) (hg : 0 < g) (hg' : g < 1)
    (prof : ShortProfiles ρ β T J (fun _ => g)) : SmallDecay β T J := by
  obtain ⟨L,r₀,hl,hr₀,budget⟩ := filter_budget ht root dj
  have hl' := zero_lt_one.trans_le hl
  obtain ⟨d,hd,oneSide⟩ := no_zero_decay hp ht hl' mono root
  let D := 3*T + d + 2
  let R := min ρ (min r₀ (1/2))
  let G := max g (1/2)
  have hD : 0 < D := by unfold D; positivity
  have hR : 0 < R := by unfold R; positivity
  have hG : 0 < G := hg.trans_le (le_max_left _ _)
  have hG' : G < 1 := max_lt hg' (by norm_num)
  obtain ⟨K,k,hK,hk,boot⟩ := geometric_bootstrap ht hl hD (by unfold D; linarith)
    hR hG hG'
  refine ⟨D,R,K,k,hD,hR,hK,hk,?_⟩
  intro q Z path
  apply boot q Z path.cq
  intro a t r ha hr hR' htime cap hz
  have h1 : r ≤ ρ := hR'.trans (min_le_left _ _)
  have h2 : r ≤ r₀ := hR'.trans (min_le_of_right_le (min_le_left _ _))
  have h3 : r ≤ 1/2 := hR'.trans (min_le_of_right_le (min_le_right _ _))
  have half : r/2 ≤ G*r := by
    rw [div_eq_mul_one_div, mul_comm]
    exact mul_le_mul_of_nonneg_right (le_max_right _ _) hr.le
  unfold D at htime
  have b (u : ℝ) (hu : a+T ≤ u) (hut : u ≤ t) :=
    budget q Z path a u r ha hr h2 hu
      (fun s hs => cap s ⟨hs.1, hs.2.trans hut⟩) hz
  refine ⟨?_, ((b t (by linarith) le_rfl).2 (by linarith)).trans
    (mul_le_mul_of_nonneg_left half hl'.le)⟩
  by_cases zero : ∃ u ∈ Icc (a + 2*T) t, q u = 0
  · exact (path.crossing ht mono prof hg.le ha hr h1 cap zero).trans
      (mul_le_mul_of_nonneg_right (le_max_left _ _) hr.le)
  exact (oneSide q Z path a t r ha hr h3 (by linarith) cap
    (b _ (by linarith) (by linarith)).1 zero).trans half

end SDM.Excursion
end
end

-- ProfileFlow
section
/-!
# Finite reference flows

The normalized filter is driven by F. There is no differentiability
assumption on F. When F is nonincreasing, once the filter is strictly
above F it remains so. The same argument for the state velocity then
gives a unique simple maximum from just two velocity signs.
-/

noncomputable section
open Real Set
namespace SDM.Excursion

/-- State and filter on a finite interval. The ODEs are required only
in the interior. In particular, different pieces may be tested separately. -/
structure ProfileFlow (p x b : ℝ) (F y w : ℝ → ℝ) : Prop where
  cy : ContinuousOn y (Icc 0 b)
  cw : ContinuousOn w (Icc 0 b)
  dy : ∀ t ∈ Ioo 0 b, HasDerivAt y (w t - (p + x * w t) * y t) t
  dw : ∀ t ∈ Ioo 0 b, HasDerivAt w (F t - w t) t

namespace ProfileFlow

variable {p x a b s t : ℝ} {F G y w Y W : ℝ → ℝ}

/-- A weighted mean value identity, valid for a damping term of either sign. -/
private theorem change_of_linear {u k g : ℝ → ℝ} (hst : s < t)
    (cu : ContinuousOn u (Icc s t)) (ck : ContinuousOn k (Icc s t))
    (du : ∀ r ∈ Ioo s t, HasDerivAt u (g r - k r * u r) r) :
    ∃ r ∈ Ioo s t, ∃ P Q R : ℝ, 0 < P ∧ 0 < Q ∧ 0 < R ∧
      P * u t = Q * u s + R * g r := by
  let K (r : ℝ) := k (min (max r s) t)
  have cK : Continuous K :=
    ck.comp_continuous ((continuous_id.max continuous_const).min continuous_const)
      (fun _ => ⟨le_min (le_max_right _ _) hst.le, min_le_right _ _⟩)
  let E (r : ℝ) := exp (∫ v in s..r, K v)
  have dE (r : ℝ) : HasDerivAt E (E r * K r) r :=
    (intervalIntegral.integral_hasDerivAt_right (cK.intervalIntegrable s r)
      cK.stronglyMeasurable.stronglyMeasurableAtFilter cK.continuousAt).exp
  have cE : Continuous E := continuous_iff_continuousAt.mpr fun r => (dE r).continuousAt
  have hd (r : ℝ) (hr : r ∈ Ioo s t) :
      HasDerivAt (fun v => E v * u v) (E r * g r) r := by
    refine ((dE r).fun_mul (du r hr)).congr_deriv ?_
    simp only [K, max_eq_left hr.1.le, min_eq_left hr.2.le]
    ring
  obtain ⟨r, hr, he⟩ := exists_hasDerivAt_eq_slope (fun v => E v * u v)
    (fun v => E v * g v) hst (cE.continuousOn.mul cu) hd
  refine ⟨r, hr, E t, E s, E r * (t - s), exp_pos _, exp_pos _,
    mul_pos (exp_pos _) (sub_pos.mpr hst), ?_⟩
  rw [mul_right_comm (E r), (eq_div_iff (sub_pos.mpr hst).ne').mp he]
  ring

private theorem linear_unique {u k : ℝ → ℝ} (cu : ContinuousOn u (Icc 0 b))
    (ck : ContinuousOn k (Icc 0 b)) (hu : u 0 = 0)
    (du : ∀ r ∈ Ioo 0 b, HasDerivAt u (0 - k r * u r) r) {t : ℝ} (ht : t ∈ Icc 0 b) :
    u t = 0 := by
  rcases ht.1.eq_or_lt with he | hp
  · exact he ▸ hu
  obtain ⟨_, _, P, Q, R, hP, _, _, he⟩ := change_of_linear (g := fun _ => 0) hp
    (cu.mono (Icc_subset_Icc le_rfl ht.2)) (ck.mono (Icc_subset_Icc le_rfl ht.2))
    (fun r hr => du r ⟨hr.1, hr.2.trans_le ht.2⟩)
  simp only [hu, mul_zero, add_zero] at he
  exact (mul_eq_zero.mp he).resolve_left hP.ne'

/-- The velocity as a function of the two coordinates, including endpoints. -/
def speed (p x : ℝ) (y w : ℝ → ℝ) (s : ℝ) := w s - (p + x * w s) * y s

variable (h : ProfileFlow p x b F y w)
include h

/-- Uniqueness even when the two inputs agree only in the interior. -/
theorem agree (k : ProfileFlow p x b G Y W) (hf : EqOn F G (Ioo 0 b))
    (hy : y 0 = Y 0) (hw : w 0 = W 0) :
    EqOn y Y (Icc 0 b) ∧ EqOn w W (Icc 0 b) := by
  have hW : EqOn w W (Icc 0 b) := by
    intro t ht
    refine sub_eq_zero.mp (linear_unique (u := fun r => w r - W r) (k := fun _ => 1)
      (h.cw.sub k.cw) continuousOn_const (sub_eq_zero.mpr hw) ?_ ht)
    intro r hr
    refine ((h.dw r hr).fun_sub (k.dw r hr)).congr_deriv ?_
    rw [hf hr]
    ring
  refine ⟨?_, hW⟩
  intro t ht
  refine sub_eq_zero.mp (linear_unique (u := fun r => y r - Y r) (k := fun r => p + x * w r)
    (h.cy.sub k.cy) (continuousOn_const.add (continuousOn_const.mul h.cw))
    (sub_eq_zero.mpr hy) ?_ ht)
  intro r hr
  refine ((h.dy r hr).fun_sub (k.dy r hr)).congr_deriv ?_
  rw [hW (Ioo_subset_Icc_self hr)]
  ring

/-- Positivity of the physical state is automatic from its initial value. -/
theorem positive (hp : 0 < p) (hy : 0 < 1 - x * y 0) (ht : t ∈ Icc 0 b) :
    0 < 1 - x * y t := by
  rcases ht.1.eq_or_lt with he | h0
  · exact he ▸ hy
  have hi : Icc 0 t ⊆ Icc 0 b := Icc_subset_Icc le_rfl ht.2
  obtain ⟨_, _, P, Q, R, hP, hQ, hR, he⟩ :=
    change_of_linear (u := fun r => 1 - x * y r) (g := fun _ => p)
      (k := fun r => p + x * w r) h0
      (continuousOn_const.sub (continuousOn_const.mul (h.cy.mono hi)))
      (continuousOn_const.add (continuousOn_const.mul (h.cw.mono hi))) (by
        intro r hr
        refine (((h.dy r ⟨hr.1, hr.2.trans_le ht.2⟩).const_mul x).const_sub 1).congr_deriv ?_
        ring)
  exact pos_of_mul_pos_right (he.symm ▸ add_pos (mul_pos hQ hy) (mul_pos hR hp)) hP.le

theorem speed_cont : ContinuousOn (speed p x y w) (Icc 0 b) :=
  h.cw.sub ((continuousOn_const.add (continuousOn_const.mul h.cw)).mul h.cy)

theorem speed_deriv (ht : t ∈ Ioo 0 b) :
    HasDerivAt (speed p x y w) ((F t - w t) * (1 - x * y t) -
      (p + x * w t) * speed p x y w t) t := by
  refine ((h.dw t ht).fun_sub ((((h.dw t ht).const_mul x).const_add p).fun_mul
    (h.dy t ht))).congr_deriv ?_
  unfold speed
  ring

private theorem speed_change (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hs : 0 ≤ s) (hst : s < t) (ht : t ≤ b) :
    ∃ r ∈ Ioo s t, ∃ P Q R : ℝ, 0 < P ∧ 0 < Q ∧ 0 < R ∧
      P * speed p x y w t = Q * speed p x y w s + R * (F r - w r) := by
  have hi : Icc s t ⊆ Icc 0 b := Icc_subset_Icc hs ht
  obtain ⟨r, hr, P, Q, R, hP, hQ, hR, he⟩ :=
    change_of_linear (k := fun u => p + x * w u)
      (g := fun u => (F u - w u) * (1 - x * y u)) hst (h.speed_cont.mono hi)
      (continuousOn_const.add (continuousOn_const.mul (h.cw.mono hi)))
      (fun _ hr => h.speed_deriv (Ioo_subset_Ioo hs ht hr))
  refine ⟨r, hr, P, Q, R * (1 - x * y r), hP, hQ,
    mul_pos hR (h.positive hp hy (hi (Ioo_subset_Icc_self hr))), ?_⟩
  rw [he]
  ring

private theorem filter_change (c : ℝ) (hs : 0 ≤ s) (hst : s < t) (ht : t ≤ b) :
    ∃ r ∈ Ioo s t, ∃ P Q R : ℝ, 0 < P ∧ 0 < Q ∧ 0 < R ∧
      P * (w t - c) = Q * (w s - c) + R * (F r - c) := by
  refine change_of_linear (k := fun _ => 1) (u := fun r => w r - c) (g := fun r => F r - c)
    hst ((h.cw.mono (Icc_subset_Icc hs ht)).sub continuousOn_const) continuousOn_const ?_
  intro r hr
  exact ((h.dw r (Ioo_subset_Ioo hs ht hr)).sub_const c).congr_deriv (by ring)

/-- The positive filter cone is invariant for a nonnegative input. -/
theorem filter_positive (hs : 0 ≤ s) (hw : 0 < w s)
    (ht : t ∈ Icc s b) (hf : ∀ r ∈ Ioo s t, 0 ≤ F r) : 0 < w t := by
  rcases ht.1.eq_or_lt with he | hst
  · exact he ▸ hw
  obtain ⟨r, hr, P, Q, R, hP, hQ, hR, he⟩ := h.filter_change 0 hs hst ht.2
  simp only [sub_zero] at he
  exact pos_of_mul_pos_right (he.symm ▸ add_pos_of_pos_of_nonneg (mul_pos hQ hw)
    (mul_nonneg hR.le (hf r hr))) hP.le

/-- Strict positivity after starting at a zero with positive filter. -/
theorem state_positive (hs : 0 ≤ s) (hw : 0 < w s) (hy : 0 ≤ y s)
    (ht : t ∈ Ioc s b) (hf : ∀ r ∈ Ioo s t, 0 ≤ F r) : 0 < y t := by
  have hi : Icc s t ⊆ Icc 0 b := Icc_subset_Icc hs ht.2
  obtain ⟨r, hr, P, Q, R, hP, hQ, hR, he⟩ :=
    change_of_linear (k := fun u => p + x * w u) (g := w) ht.1 (h.cy.mono hi)
      (continuousOn_const.add (continuousOn_const.mul (h.cw.mono hi)))
      (fun r hr => h.dy r (Ioo_subset_Ioo hs ht.2 hr))
  have hwr := h.filter_positive hs hw (show r ∈ Icc s b from ⟨hr.1.le, hr.2.le.trans ht.2⟩)
    (fun u hu => hf u ⟨hu.1, hu.2.trans hr.2⟩)
  exact pos_of_mul_pos_right (he.symm ▸ add_pos_of_nonneg_of_pos
    (mul_nonneg hQ.le hy) (mul_pos hR hwr)) hP.le

/-- A constant input above the initial filter makes the state rise
strictly, even when its initial velocity is zero. -/
theorem hold_rise (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hw : w 0 < F 0) (hv : speed p x y w 0 = 0)
    (hf : ∀ r ∈ Icc 0 b, F r = F 0) (ht : t ∈ Ioc 0 b) :
    0 < speed p x y w t := by
  obtain ⟨r, hr, P, Q, R, hP, _, hR, he⟩ := h.speed_change hp hy le_rfl ht.1 ht.2
  have hrb := hr.2.le.trans ht.2
  obtain ⟨u, hu, A, B, C, hA, hB, _, hf'⟩ := h.filter_change (F 0) le_rfl hr.1 hrb
  rw [hf u ⟨hu.1.le, hu.2.le.trans hrb⟩, sub_self, mul_zero, add_zero] at hf'
  have hneg : w r - F 0 < 0 :=
    neg_of_mul_neg_right (hf'.trans_lt (mul_neg_of_pos_of_neg hB (sub_neg.mpr hw))) hA.le
  rw [hv, mul_zero, zero_add, hf r ⟨hr.1.le, hrb⟩] at he
  exact pos_of_mul_pos_right (he.symm ▸ mul_pos hR (sub_pos.mpr (sub_neg.mp hneg))) hP.le

/-- The nonincreasing input can never catch up to the filter after
the filter strictly exceeds it. -/
theorem filter_fall (hf : AntitoneOn F (Icc 0 b)) (hs : 0 ≤ s)
    (hw : F s < w s) (hst : s < t) (ht : t ≤ b) : F t < w t := by
  obtain ⟨r, hr, P, Q, R, hP, hQ, hR, he⟩ := h.filter_change (F t) hs hst ht
  have lower (u : ℝ) (hu : u ∈ Icc s t) : F t ≤ F u :=
    hf ⟨hs.trans hu.1, hu.2.trans ht⟩ ⟨hs.trans hst.le, ht⟩ hu.2
  apply sub_pos.mp
  apply pos_of_mul_pos_right _ hP.le
  rw [he]
  exact add_pos_of_pos_of_nonneg
    (mul_pos hQ (sub_pos.mpr ((lower s ⟨le_rfl, hst.le⟩).trans_lt hw)))
    (mul_nonneg hR.le (sub_nonneg.mpr (lower r (Ioo_subset_Icc_self hr))))

/-- If the velocity has dropped to zero or below, the filter is
already strictly decreasing. -/
theorem filter_fall_of_speed (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hf : AntitoneOn F (Icc 0 b)) (hs : 0 ≤ s) (hv : 0 < speed p x y w s)
    (hst : s < t) (ht : t ≤ b) (hz : speed p x y w t ≤ 0) : F t < w t := by
  obtain ⟨r, hr, P, Q, R, hP, hQ, hR, he⟩ := h.speed_change hp hy hs hst ht
  apply h.filter_fall hf (hs.trans hr.1.le) _ hr.2 ht
  by_contra! hl
  have hne := add_pos_of_pos_of_nonneg (mul_pos hQ hv) (mul_nonneg hR.le (sub_nonneg.mpr hl))
  rw [← he] at hne
  exact hne.not_ge (mul_nonpos_of_nonneg_of_nonpos hP.le hz)

/-- Once the velocity has dropped to zero or below, it is strictly
negative at every later time. -/
theorem speed_after (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hf : AntitoneOn F (Icc 0 b)) (ha : 0 ≤ a) (hv : 0 < speed p x y w a)
    (has : a < s) (hz : speed p x y w s ≤ 0)
    (hst : s < t) (ht : t ≤ b) : speed p x y w t < 0 := by
  have hw := h.filter_fall_of_speed hp hy hf ha hv has (hst.le.trans ht) hz
  have hs := ha.trans has.le
  obtain ⟨r, hr, P, Q, R, hP, hQ, hR, he⟩ := h.speed_change hp hy hs hst ht
  apply neg_of_mul_neg_right _ hP.le
  rw [he]
  exact add_neg_of_nonpos_of_neg (mul_nonpos_of_nonneg_of_nonpos hQ.le hz)
    (mul_neg_of_pos_of_neg hR (sub_neg.mpr (h.filter_fall hf hs hw hr.1 (hr.2.le.trans ht))))

/-- Endpoint signs suffice to select a unique stationary time. -/
theorem unique_peak (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hf : AntitoneOn F (Icc 0 b)) (ha : 0 ≤ a) (hab : a ≤ b)
    (hv : 0 < speed p x y w a) (hn : speed p x y w b < 0) :
    ∃! t, t ∈ Ioo a b ∧ speed p x y w t = 0 := by
  obtain ⟨t, ht, he⟩ := intermediate_value_Ioo' hab
    (h.speed_cont.mono (Icc_subset_Icc ha le_rfl))
    (show (0 : ℝ) ∈ Ioo (speed p x y w b) (speed p x y w a) from ⟨hn, hv⟩)
  refine ⟨t, ⟨ht, he⟩, ?_⟩
  rintro s ⟨hs, hs'⟩
  exact le_antisymm
    (le_of_not_gt fun hts => (h.speed_after hp hy hf ha hv ht.1 he.le hts hs.2.le).ne hs')
    (le_of_not_gt fun hst => (h.speed_after hp hy hf ha hv hs.1 hs'.le hst ht.2.le).ne he)

/-- Strict monotonicity on either side of a stationary time. -/
theorem peak_shape (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hf : AntitoneOn F (Icc 0 b)) (ha : 0 ≤ a) (hv : 0 < speed p x y w a)
    (ht : t ∈ Ioc a b) (hz : speed p x y w t = 0) :
    StrictMonoOn y (Icc a t) ∧ StrictAntiOn y (Icc t b) := by
  constructor
  · refine strictMonoOn_of_hasDerivWithinAt_pos (f' := speed p x y w)
      (convex_Icc _ _) (h.cy.mono (Icc_subset_Icc ha ht.2)) ?_ ?_ <;> rw [interior_Icc]
    · exact fun r hr => (h.dy r (Ioo_subset_Ioo ha ht.2 hr)).hasDerivWithinAt
    · intro r hr
      by_contra! hn
      exact (h.speed_after hp hy hf ha hv hr.1 hn hr.2 ht.2).ne hz
  · have ht0 := ha.trans ht.1.le
    refine strictAntiOn_of_hasDerivWithinAt_neg (f' := speed p x y w)
      (convex_Icc _ _) (h.cy.mono (Icc_subset_Icc ht0 le_rfl)) ?_ ?_ <;> rw [interior_Icc]
    · exact fun r hr => (h.dy r (Ioo_subset_Ioo ht0 le_rfl hr)).hasDerivWithinAt
    · exact fun _ hr => h.speed_after hp hy hf ha hv ht.1 hz.le hr.1 hr.2.le

/-- The sign required for the time derivative in the implicit peak formula. -/
theorem peak_drop (hp : 0 < p) (hy : 0 < 1 - x * y 0)
    (hf : AntitoneOn F (Icc 0 b)) (ha : 0 ≤ a) (hv : 0 < speed p x y w a)
    (ht : t ∈ Ioc a b) (hz : speed p x y w t = 0) :
    0 < (w t - F t) * (1 - x * y t) :=
  mul_pos (sub_pos.mpr (h.filter_fall_of_speed hp hy hf ha hv ht.1 ht.2 hz.le))
    (h.positive hp hy ⟨ha.trans ht.1.le, ht.2⟩)

end ProfileFlow
end SDM.Excursion
end
end

-- ProfileSolution
section
/-!
# Reference solutions for continuous forcing

An explicit integrating factor constructs a solution on the whole
line. Only forward time is used for comparison. Taking the continuous
clipped forcing on the whole line will avoid any differentiability
assumption at the join of the hold and the slide.
-/

noncomputable section
open Real Set MeasureTheory
namespace SDM.Excursion

/-- The two ODEs with prescribed continuous forcing. -/
structure ProfileSolution (p x : ℝ) (F y w : ℝ → ℝ) : Prop where
  input : Continuous F
  dy : ∀ t, HasDerivAt y (w t - (p + x * w t) * y t) t
  dw : ∀ t, HasDerivAt w (F t - w t) t

namespace ProfileSolution
variable {p x : ℝ} {F y w : ℝ → ℝ}

private theorem primitive_deriv {f : ℝ → ℝ} (hf : Continuous f) (t : ℝ) :
    HasDerivAt (fun s => ∫ r in (0 : ℝ)..s, f r) (f t) t :=
  intervalIntegral.integral_hasDerivAt_right (hf.intervalIntegrable 0 t)
    hf.stronglyMeasurable.stronglyMeasurableAtFilter hf.continuousAt

/-- Solution of u' = g - k u normalized at zero. -/
def solve (k g : ℝ → ℝ) (u₀ t : ℝ) : ℝ :=
  exp (-(∫ r in (0 : ℝ)..t, k r)) *
    (u₀ + ∫ s in (0 : ℝ)..t, exp (∫ r in (0 : ℝ)..s, k r) * g s)

theorem solve_zero (k g : ℝ → ℝ) (u₀ : ℝ) : solve k g u₀ 0 = u₀ := by
  simp [solve]

theorem solve_deriv {k g : ℝ → ℝ} (ck : Continuous k) (cg : Continuous g) (u₀ t : ℝ) :
    HasDerivAt (solve k g u₀) (g t - k t * solve k g u₀ t) t := by
  let K (s : ℝ) := ∫ r in (0 : ℝ)..s, k r
  have cK : Continuous K := continuous_iff_continuousAt.mpr fun s =>
    (primitive_deriv ck s).continuousAt
  have dK : HasDerivAt K (k t) t := primitive_deriv ck t
  have cG : Continuous (fun s => exp (K s) * g s) := (Real.continuous_exp.comp cK).mul cg
  refine (dK.neg.exp.fun_mul ((primitive_deriv cG t).const_add u₀)).congr_deriv ?_
  have hcancel : exp (-K t) * (exp (K t) * g t) = g t := by
    rw [← mul_assoc, ← exp_add, neg_add_cancel, exp_zero, one_mul]
  simp only [Pi.neg_apply, hcancel]
  unfold solve
  dsimp [K]
  ring

/-- The filter coordinate for a prescribed source. -/
def filterPath (F : ℝ → ℝ) (w₀ : ℝ) := solve (fun _ => 1) F w₀

/-- The state coordinate driven by a prescribed filter. -/
def statePath (p x : ℝ) (w : ℝ → ℝ) (y₀ : ℝ) := solve (fun t => p + x * w t) w y₀

theorem paths (p x y₀ w₀ : ℝ) (cF : Continuous F) :
    ProfileSolution p x F (statePath p x (filterPath F w₀) y₀) (filterPath F w₀) := by
  have dw (t : ℝ) : HasDerivAt (filterPath F w₀) (F t - filterPath F w₀ t) t := by
    simpa only [filterPath, one_mul] using solve_deriv
      (k := fun _ => 1) continuous_const cF w₀ t
  have cw : Continuous (filterPath F w₀) :=
    continuous_iff_continuousAt.mpr fun t => (dw t).continuousAt
  exact ⟨cF, solve_deriv (continuous_const.add (continuous_const.mul cw)) cw y₀, dw⟩

theorem exists_paths (p x y₀ w₀ : ℝ) (cF : Continuous F) :
    ∃ y w : ℝ → ℝ, ProfileSolution p x F y w ∧ y 0 = y₀ ∧ w 0 = w₀ :=
  ⟨_, _, paths p x y₀ w₀ cF, solve_zero _ _ _, solve_zero _ _ _⟩

variable (h : ProfileSolution p x F y w)
include h

theorem cy : Continuous y := continuous_iff_continuousAt.mpr fun t => (h.dy t).continuousAt

theorem cw : Continuous w := continuous_iff_continuousAt.mpr fun t => (h.dw t).continuousAt

theorem ac (s t : ℝ) : AbsolutelyContinuousOnInterval w s t := by
  have hc : ContDiff ℝ 1 w := by
    refine contDiff_one_iff_deriv.mpr ⟨fun r => (h.dw r).differentiableAt, ?_⟩
    have he : deriv w = fun r => F r - w r := funext fun r => (h.dw r).deriv
    rw [he]
    exact h.input.sub h.cw
  exact hc.contDiffOn.absolutelyContinuousOnInterval

theorem flow (b : ℝ) : ProfileFlow p x b F y w :=
  ⟨h.cy.continuousOn, h.cw.continuousOn, fun t _ => h.dy t, fun t _ => h.dw t⟩

/-- Translation preserves both equations exactly. -/
theorem shift (a : ℝ) : ProfileSolution p x (fun s => F (a + s))
    (fun s => y (a + s)) (fun s => w (a + s)) := by
  have hc : Continuous (fun s : ℝ => a + s) := continuous_const.add continuous_id
  refine ⟨h.input.comp hc, fun t => ?_, fun t => ?_⟩
  · exact ((h.dy (a + t)).comp t ((hasDerivAt_id' t).const_add a)).congr_deriv (mul_one _)
  · exact ((h.dw (a + t)).comp t ((hasDerivAt_id' t).const_add a)).congr_deriv (mul_one _)

end ProfileSolution

/-- A hold is tested on [0,h] with a constant input. R is the scaled
source, allowing also the limiting linear input at amplitude zero. -/
structure ProfileHold (p h x : ℝ) (R A V : ℝ → ℝ) : Prop
    extends ProfileFlow p x h (fun _ => R (-1)) A V where
  start : A 0 = -1
  initial : V 0 = -p / (1 + x)

/-- Only the untruncated source is used on the finite slide [0,r]. -/
structure ProfileSlide (p h x r : ℝ) (R A V S W : ℝ → ℝ) : Prop
    extends ProfileFlow p x r (fun s => R (A s)) S W where
  start : S 0 = A h
  initial : W 0 = V h

theorem ProfileHold.exists_paths (p h x : ℝ) (R : ℝ → ℝ) :
    ∃ A V : ℝ → ℝ, ProfileHold p h x R A V := by
  obtain ⟨A, V, sol, ha, hv⟩ := ProfileSolution.exists_paths p x (-1) (-p / (1 + x))
    (F := fun _ => R (-1)) continuous_const
  exact ⟨A, V, sol.flow h, ha, hv⟩

theorem ProfileSlide.exists_paths {p h x r : ℝ} {R A V : ℝ → ℝ}
    (hold : ProfileHold p h x R A V) (cR : Continuous R) (hr : r ∈ Icc 0 h) :
    ∃ S W : ℝ → ℝ, ProfileSlide p h x r R A V S W := by
  let F (s : ℝ) := R (A (min (max s 0) h))
  have cF : Continuous F :=
    cR.comp (hold.cy.comp_continuous ((continuous_id.max continuous_const).min continuous_const)
      (fun _ => ⟨le_min (le_max_right _ _) (hr.1.trans hr.2), min_le_right _ _⟩))
  obtain ⟨S, W, sol, hs, hw⟩ := ProfileSolution.exists_paths p x (A h) (V h) cF
  refine ⟨S, W, ⟨sol.cy.continuousOn, sol.cw.continuousOn, fun t _ => sol.dy t, ?_⟩, hs, hw⟩
  intro t ht
  simpa only [F, max_eq_left ht.1.le, min_eq_left (ht.2.le.trans hr.2)] using sol.dw t

end SDM.Excursion
end
end

-- ProfileFinite
section
/-!
# Finite tests for a nonlinear peak

The data consist of a constant-input hold and an ordinary slide, stopped
at a test time r. The conditions A(h) > 0 and A(r) ≤ 0 keep every
sample used by the slide at or before the unique hold zero. The final
velocity sign gives a stationary time without assuming a peak selector.
-/

noncomputable section
open Set
namespace SDM.Excursion

/-- Hypotheses on the normalized equation and its scalar input law. -/
structure ProfileInput (p h x : ℝ) (R : ℝ → ℝ) : Prop where
  damping : 0 < p
  window : 0 < h
  domain : 0 < 1 + x
  cont : Continuous R
  anti : Antitone R
  root : R 0 = 0

variable {p h x r d t : ℝ} {J R A V S W : ℝ → ℝ}

theorem ProfileInput.of_source (hp : 0 < p) (hh : 0 < h) (hx : 0 < 1 + x)
    (hne : x ≠ 0) (cj : Continuous J) (hj : Monotone J) (jz : J 0 = 0) :
    ProfileInput p h x (source J x) :=
  ⟨hp, hh, hx, (cj.comp (continuous_const.mul continuous_id)).div_const x,
    source_antitone hj hne, by simp [source, jz]⟩

theorem ProfileInput.linear {l : ℝ} (hp : 0 < p) (hh : 0 < h) (hl : 0 ≤ l) :
    ProfileInput p h 0 (fun v => -l * v) :=
  ⟨hp, hh, by simp, continuous_const.mul continuous_id,
    fun _ _ hv => mul_le_mul_of_nonpos_left hv (neg_nonpos.mpr hl), by simp⟩

namespace ProfileHold
variable (u : ProfileHold p h x R A V) (i : ProfileInput p h x R)
include u i

theorem initial_pos : 0 < 1 - x * A 0 := by
  rw [u.start, mul_neg_one, sub_neg_eq_add]
  exact i.domain

theorem speed_zero : ProfileFlow.speed p x A V 0 = 0 := by
  have hx := i.domain.ne'
  rw [ProfileFlow.speed, u.start, u.initial]
  field_simp
  ring

theorem rise (ht : t ∈ Ioc 0 h) : 0 < ProfileFlow.speed p x A V t := by
  have hR : 0 ≤ R (-1) := i.root.ge.trans (i.anti (by norm_num))
  have hV : V 0 < R (-1) := by
    rw [u.initial]
    exact (div_neg_of_neg_of_pos (neg_neg_of_pos i.damping) i.domain).trans_le hR
  exact u.hold_rise i.damping (u.initial_pos i) hV (u.speed_zero i) (fun _ _ => rfl) ht

theorem increasing : StrictMonoOn A (Icc 0 h) := by
  refine strictMonoOn_of_hasDerivWithinAt_pos (f' := ProfileFlow.speed p x A V)
    (convex_Icc _ _) u.cy ?_ ?_ <;> rw [interior_Icc]
  · exact fun t ht => (u.dy t ht).hasDerivWithinAt
  · exact fun _ ht => u.rise i ⟨ht.1, ht.2.le⟩

/-- No lower bound on the zero time needs to be certified. -/
theorem unique_zero (ha : 0 < A h) : ∃! d, d ∈ Ioo 0 h ∧ A d = 0 := by
  obtain ⟨s, hs, he⟩ := intermediate_value_Ioo i.window.le u.cy
    (show (0 : ℝ) ∈ Ioo (A 0) (A h) from ⟨by rw [u.start]; norm_num, ha⟩)
  refine ⟨s, ⟨hs, he⟩, ?_⟩
  rintro d ⟨hd, hz⟩
  exact (u.increasing i).injOn (Ioo_subset_Icc_self hd) (Ioo_subset_Icc_self hs)
    (hz.trans he.symm)

theorem filter_at_zero (hd : d ∈ Ioo 0 h) (hz : A d = 0) : 0 < V d := by
  simpa only [ProfileFlow.speed, hz, mul_zero, sub_zero] using u.rise i (t := d) ⟨hd.1, hd.2.le⟩

end ProfileHold

/-- A finite pair of reference arcs. No data past the test point r are
needed. The test may also stop at a known stationary time. -/
structure FiniteProfile (p h x r : ℝ) (R A V S W : ℝ → ℝ) : Prop where
  input : ProfileInput p h x R
  hold : ProfileHold p h x R A V
  slide : ProfileSlide p h x r R A V S W
  elapsed : r ∈ Icc 0 h
  above : 0 < A h
  below : A r ≤ 0

namespace FiniteProfile

variable (f : FiniteProfile p h x r R A V S W)
include f

/-- Every slide observation in the test lies on the increasing part
of the hold at or before its zero. -/
theorem crossing : ∃ d ∈ Ioo 0 h, A d = 0 ∧ r ≤ d := by
  obtain ⟨d, ⟨hd, hz⟩, _⟩ := f.hold.unique_zero f.input f.above
  refine ⟨d, hd, hz, ?_⟩
  exact ((f.hold.increasing f.input).le_iff_le f.elapsed (Ioo_subset_Icc_self hd)).mp
    (f.below.trans_eq hz.symm)

theorem slide_anti : AntitoneOn (fun t => R (A t)) (Icc 0 r) := by
  have hi : Icc 0 r ⊆ Icc 0 h := Icc_subset_Icc le_rfl f.elapsed.2
  intro s hs t ht hst
  exact f.input.anti ((f.hold.increasing f.input).monotoneOn (hi hs) (hi ht) hst)

theorem slide_start_pos : 0 < 1 - x * S 0 := by
  rw [f.slide.start]
  exact f.hold.positive f.input.damping (f.hold.initial_pos f.input)
    (right_mem_Icc.mpr f.input.window.le)

theorem slide_start_rise : 0 < ProfileFlow.speed p x S W 0 := by
  rw [ProfileFlow.speed, f.slide.start, f.slide.initial]
  exact f.hold.rise f.input (t := h) ⟨f.input.window, le_rfl⟩

theorem slide_positive (ht : t ∈ Icc 0 r) : 0 < 1 - x * S t :=
  f.slide.positive f.input.damping f.slide_start_pos ht

/-- The sign test at r suffices for existence and uniqueness. -/
theorem unique_peak (hn : ProfileFlow.speed p x S W r < 0) :
    ∃! t, t ∈ Ioo 0 r ∧ ProfileFlow.speed p x S W t = 0 :=
  f.slide.unique_peak f.input.damping f.slide_start_pos f.slide_anti le_rfl f.elapsed.1
    f.slide_start_rise hn

theorem peak_shape (ht : t ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W t = 0) :
    StrictMonoOn S (Icc 0 t) ∧ StrictAntiOn S (Icc t r) :=
  f.slide.peak_shape f.input.damping f.slide_start_pos f.slide_anti le_rfl
    f.slide_start_rise ht hz

theorem peak_positive (ht : t ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W t = 0) : 0 < S t := by
  have hst := (f.peak_shape ht hz).1 (left_mem_Icc.mpr ht.1.le)
    (right_mem_Icc.mpr ht.1.le) ht.1
  rw [f.slide.start] at hst
  exact f.above.trans hst

/-- Nondegeneracy of the peak is an exact consequence of the ODEs. -/
theorem peak_drop (ht : t ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W t = 0) :
    0 < (W t - R (A t)) * (1 - x * S t) :=
  f.slide.peak_drop f.input.damping f.slide_start_pos f.slide_anti le_rfl
    f.slide_start_rise ht hz

/-- At a stationary point the filter is the correct initial value
for the next excursion after rescaling the amplitude. -/
theorem peak_reset (ht : t ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W t = 0) :
    W t = p * S t / (1 - x * S t) := by
  apply (eq_div_iff (f.slide_positive ⟨ht.1.le, ht.2⟩).ne').mpr
  unfold ProfileFlow.speed at hz
  linarith only [hz]

end FiniteProfile
end SDM.Excursion
end
end

-- ProfileExtension
section
/-!
# Extending finite arcs past the peak

Clamp the observation time to the increasing hold up to its zero.
The resulting scalar input is continuous and nonincreasing on the
whole line. Uniqueness matches the solution driven by this input to
both supplied arcs. This constructs the entire tail from finite data.
-/

noncomputable section
open Set
namespace SDM.Excursion

/-- Earliest available sample on the hold before the zero at d. -/
def profileSample (h d t : ℝ) := min d (max 0 (t - h))

variable {p h x r d σ t : ℝ} {J R A V S W y w : ℝ → ℝ}

theorem profileSample.cont (h d : ℝ) : Continuous (profileSample h d) :=
  continuous_const.min (continuous_const.max (continuous_id.sub continuous_const))

theorem profileSample.mono (h d : ℝ) : Monotone (profileSample h d) :=
  fun _ _ hst => min_le_min le_rfl (max_le_max le_rfl (sub_le_sub_right hst h))

theorem profileSample.mem (hd : d ∈ Ioo 0 h) (t : ℝ) : profileSample h d t ∈ Icc 0 h :=
  ⟨le_min hd.1.le (le_max_left _ _), (min_le_left _ _).trans hd.2.le⟩

theorem profileSample.hold (hd : 0 ≤ d) (ht : t ≤ h) : profileSample h d t = 0 := by
  rw [profileSample, max_eq_left (sub_nonpos.mpr ht), min_eq_right hd]

theorem profileSample.slide (h : ℝ) (ht : t ∈ Icc 0 d) : profileSample h d (h + t) = t := by
  rw [profileSample, add_sub_cancel_left, max_eq_right ht.1, min_eq_right ht.2]

/-- Extension of a finite hold and slide by the clipped forcing. -/
structure ProfileExtension (p h x r d : ℝ) (R A V S W y w : ℝ → ℝ) : Prop where
  data : FiniteProfile p h x r R A V S W
  time : d ∈ Ioo 0 h
  zero : A d = 0
  sol : ProfileSolution p x (fun t => R (A (profileSample h d t))) y w
  hold : EqOn y A (Icc 0 h) ∧ EqOn w V (Icc 0 h)
  slide : EqOn (fun s => y (h + s)) S (Icc 0 r) ∧ EqOn (fun s => w (h + s)) W (Icc 0 r)

/-- A global solution agrees with both finite arcs, including the join,
without having to differentiate a piecewise definition. -/
theorem FiniteProfile.extend (f : FiniteProfile p h x r R A V S W) :
    ∃ d y w, ProfileExtension p h x r d R A V S W y w := by
  obtain ⟨d, hd, hz, hrd⟩ := f.crossing
  let F (t : ℝ) := R (A (profileSample h d t))
  have cF : Continuous F :=
    f.input.cont.comp (f.hold.cy.comp_continuous (profileSample.cont h d) (profileSample.mem hd))
  obtain ⟨y, w, sol, hy, hw⟩ := ProfileSolution.exists_paths p x (A 0) (V 0) cF
  have hh := f.input.window.le
  have eq := (sol.flow h).agree f.hold.toProfileFlow (by
    intro t ht
    simp only [F, profileSample.hold hd.1.le ht.2.le, f.hold.start]) hy hw
  refine ⟨d, y, w, f, hd, hz, sol, eq, ?_⟩
  apply ((sol.shift h).flow r).agree f.slide.toProfileFlow
  · intro t ht
    have ht' : t ∈ Icc 0 d := ⟨ht.1.le, ht.2.le.trans hrd⟩
    simp only [F, profileSample.slide h ht']
  · simp only [add_zero, f.slide.start, eq.1 (right_mem_Icc.mpr hh)]
  · simp only [add_zero, f.slide.initial, eq.2 (right_mem_Icc.mpr hh)]

namespace ProfileExtension
variable (e : ProfileExtension p h x r d R A V S W y w)
include e

theorem start : y 0 = -1 :=
  (e.hold.1 (left_mem_Icc.mpr e.data.input.window.le)).trans e.data.hold.start

theorem cross : y d = 0 := (e.hold.1 (Ioo_subset_Icc_self e.time)).trans e.zero

theorem initial_pos : 0 < 1 - x * y 0 := by
  rw [e.start, mul_neg_one, sub_neg_eq_add]
  exact e.data.input.domain

theorem positive (ht : 0 ≤ t) : 0 < 1 - x * y t :=
  (e.sol.flow t).positive e.data.input.damping e.initial_pos (right_mem_Icc.mpr ht)

theorem increasing : StrictMonoOn y (Icc 0 h) :=
  (e.data.hold.increasing e.data.input).congr e.hold.1.symm

theorem anti : Antitone (fun t => R (A (profileSample h d t))) :=
  fun s t hst => e.data.input.anti ((e.data.hold.increasing e.data.input).monotoneOn
    (profileSample.mem e.time s) (profileSample.mem e.time t) (profileSample.mono h d hst))

theorem nonneg (t : ℝ) : 0 ≤ R (A (profileSample h d t)) := by
  have he := (e.data.hold.increasing e.data.input).monotoneOn
    (profileSample.mem e.time t) (Ioo_subset_Icc_self e.time) (min_le_left _ _)
  rw [e.zero] at he
  exact e.data.input.root.ge.trans (e.data.input.anti he)

/-- The extended state stays above zero even on the infinite tail. -/
theorem after_crossing (ht : d < t) : 0 < y t ∧ 0 < w t := by
  have hw : 0 < w d := by
    rw [e.hold.2 (Ioo_subset_Icc_self e.time)]
    exact e.data.hold.filter_at_zero e.data.input e.time e.zero
  exact ⟨(e.sol.flow t).state_positive e.time.1.le hw e.cross.ge ⟨ht, le_rfl⟩
    (fun s _ => e.nonneg s),
    (e.sol.flow t).filter_positive e.time.1.le hw ⟨ht.le, le_rfl⟩ (fun s _ => e.nonneg s)⟩

theorem speed_join : 0 < ProfileFlow.speed p x y w h := by
  have hh := right_mem_Icc.mpr e.data.input.window.le
  rw [ProfileFlow.speed, e.hold.1 hh, e.hold.2 hh]
  exact e.data.hold.rise e.data.input (t := h) ⟨e.data.input.window, le_rfl⟩

theorem speed_slide (ht : t ∈ Icc 0 r) :
    ProfileFlow.speed p x y w (h + t) = ProfileFlow.speed p x S W t := by
  have hs : y (h + t) = S t := e.slide.1 ht
  have hw : w (h + t) = W t := e.slide.2 ht
  rw [ProfileFlow.speed, ProfileFlow.speed, hs, hw]

/-- Any stationary time on the tested slide is the strict global maximum.
The input only has to be weakly decreasing. -/
theorem peak_shape (ht : σ ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W σ = 0) :
    StrictMonoOn y (Icc 0 (h + σ)) ∧ StrictAntiOn y (Ici (h + σ)) := by
  have hp := e.data.input
  have hlt : h < h + σ := lt_add_of_pos_right _ ht.1
  have hσ := (e.speed_slide ⟨ht.1.le, ht.2⟩).trans hz
  have shape (b : ℝ) (hb : h + σ ≤ b) :=
    (e.sol.flow b).peak_shape hp.damping e.initial_pos (e.anti.antitoneOn _)
      hp.window.le e.speed_join ⟨hlt, hb⟩ hσ
  constructor
  · rw [← Icc_union_Icc_eq_Icc hp.window.le hlt.le]
    exact e.increasing.union (shape (h + σ) le_rfl).1
      (isGreatest_Icc hp.window.le) (isLeast_Icc hlt.le)
  · intro s hs t ht hst
    exact (shape t ht).2 ⟨hs, hst.le⟩ ⟨ht, le_rfl⟩ hst

theorem peak_bound (ht : σ ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W σ = 0)
    (ht0 : 0 ≤ t) : y t ≤ S σ := by
  have eq : y (h + σ) = S σ := e.slide.1 ⟨ht.1.le, ht.2⟩
  rw [← eq]
  obtain ⟨rise, fall⟩ := e.peak_shape ht hz
  rcases le_total t (h + σ) with hle | hle
  · exact rise.monotoneOn ⟨ht0, hle⟩ ⟨ht0.trans hle, le_rfl⟩ hle
  · exact fall.antitoneOn self_mem_Ici hle hle

end ProfileExtension
end SDM.Excursion
end
end

-- ProfileConstruction
section
/-!
# From finite hold and slide tests to comparison profiles

The clock is translated to put the hold zero at any prescribed b.
The comparison profile then uses exactly the clipped observation
specified in PeakCriterion. Its peak height is the value on the
finite, untruncated slide at the selected stationary time.
-/

noncomputable section
open Set
namespace SDM.Excursion

variable {p h x r d σ ρ : ℝ} {J A V S W y w M : ℝ → ℝ}

/-- Translate the observation time along with the state. -/
private theorem shift_sample {a b : ℝ} (hb : -a + b = d) (t : ℝ) :
    -a + min b (max a (t - h)) = profileSample h d (-a + t) := by
  rw [add_min, add_max, hb, neg_add_cancel, ← add_sub_assoc, profileSample]

/-- A single pair of finite arcs works for every choice of the zero b. -/
theorem ProfileExtension.align (e : ProfileExtension p h x r d (source J x) A V S W y w)
    (ht : σ ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W σ = 0)
    (hm : M x = S σ) (b : ℝ) :
    Profile p h x b J M (b - d) (fun t => y (-(b - d) + t)) (fun t => w (-(b - d) + t)) := by
  let a := b - d
  have hab : a < b := sub_lt_self _ e.time.1
  have hb : -a + b = d := by dsimp [a]; ring
  have ha : -a + a = 0 := neg_add_cancel _
  have shift := e.sol.shift (-a)
  change Profile p h x b J M a (fun t => y (-a + t)) (fun t => w (-a + t))
  refine ⟨hab, shift.cy.continuousOn, fun t _ => shift.ac a t, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro t ht'
    rw [neg_mul, ← sub_eq_add_neg]
    exact e.positive (by linarith only [ht'])
  · intro t _
    exact (shift.dy t).congr_deriv (by ring)
  · intro t ht'
    have hh : -a + t ≤ h := by linarith only [ht'.2, hb, e.time.2]
    refine (shift.dw t).congr_deriv ?_
    rw [profileSample.hold e.time.1.le hh, ha, e.start, e.data.hold.start]
  · intro t _
    refine (shift.dw t).congr_deriv ?_
    rw [shift_sample hb, e.hold.1 (profileSample.mem e.time _)]
  · have mem (t : ℝ) (ht' : t ∈ Icc a b) : -a + t ∈ Icc 0 h :=
      ⟨by linarith only [ht'.1], by linarith only [ht'.2, hb, e.time.2]⟩
    exact fun s hs t ht' hst =>
      e.increasing.monotoneOn (mem s hs) (mem t ht') (add_le_add_right hst _)
  · rw [ha, e.start]
  · rw [hb, e.cross]
  · intro t ht'
    rw [hm]
    exact e.peak_bound ht hz (by linarith only [hab, ht'])

/-- A stationary time supplied by an independent finite calculation suffices.
The data may stop at the stationary time itself. -/
theorem FiniteProfile.profile (f : FiniteProfile p h x r (source J x) A V S W)
    (ht : σ ∈ Ioc 0 r) (hz : ProfileFlow.speed p x S W σ = 0)
    (hm : M x = S σ) (b : ℝ) :
    ∃ a v U, Profile p h x b J M a v U := by
  obtain ⟨d, y, w, e⟩ := f.extend
  exact ⟨_, _, _, e.align ht hz hm b⟩

/-- Direct finite criterion for an entire family of comparison profiles. -/
theorem profiles_of_finite (finite : ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 →
    ∃ (r σ : ℝ) (A V S W : ℝ → ℝ), FiniteProfile p h x r (source J x) A V S W ∧
      σ ∈ Ioc 0 r ∧ ProfileFlow.speed p x S W σ = 0 ∧ M x = S σ) :
    Profiles ρ p h J M := by
  intro x hx hne b
  obtain ⟨r, σ, A, V, S, W, f, ht, hz, hm⟩ := finite x hx hne
  exact f.profile ht hz hm b

/-- A version using just the ODEs, the two hold signs and a selected
stationary time. The inequalities 0 < 1 + x follow from the radius. -/
theorem profiles_of_stationary (hp : 0 < p) (hh : 0 < h) (hρ : ρ < 1)
    (cj : Continuous J) (hj : Monotone J) (jz : J 0 = 0)
    (finite : ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 → ∃ (σ : ℝ) (A V S W : ℝ → ℝ),
      ProfileHold p h x (source J x) A V ∧ ProfileSlide p h x σ (source J x) A V S W ∧
      σ ∈ Ioc 0 h ∧ 0 < A h ∧ A σ ≤ 0 ∧ ProfileFlow.speed p x S W σ = 0 ∧ M x = S σ) :
    Profiles ρ p h J M := by
  apply profiles_of_finite
  intro x hx hne
  obtain ⟨σ, A, V, S, W, hold, slide, ht, ha, hb, hz, hm⟩ := finite x hx hne
  have i := ProfileInput.of_source hp hh (by linarith only [hρ, hx.1]) hne cj hj jz
  exact ⟨σ, σ, A, V, S, W, ⟨i, hold, slide, ⟨ht.1.le, ht.2⟩, ha, hb⟩,
    ⟨ht.1, le_rfl⟩, hz, hm⟩

/-- Without a preselected peak, use a finite negative velocity test.
The resulting height function is specified by the unique root, and
the curvature denominator is strictly positive at this root. -/
theorem profiles_of_signs {r : ℝ → ℝ} {A V S W : ℝ → ℝ → ℝ}
    (finite : ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 →
      FiniteProfile p h x (r x) (source J x) (A x) (V x) (S x) (W x))
    (negative : ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 → ProfileFlow.speed p x (S x) (W x) (r x) < 0) :
    ∃ m : ℝ → ℝ, Profiles ρ p h J (fun x => S x (m x)) ∧
      ∀ x ∈ Icc (-ρ) ρ, x ≠ 0 → m x ∈ Ioo 0 (r x) ∧
        ProfileFlow.speed p x (S x) (W x) (m x) = 0 ∧ 0 < S x (m x) ∧
        0 < (W x (m x) - source J x (A x (m x))) * (1 - x * S x (m x)) ∧
        ∀ s ∈ Ioo 0 (r x), ProfileFlow.speed p x (S x) (W x) s = 0 → s = m x := by
  have roots (x : ℝ) (hx : x ∈ Icc (-ρ) ρ) (hne : x ≠ 0) :=
    (finite x hx hne).unique_peak (negative x hx hne)
  choose! m spec using (fun x hx hne => (roots x hx hne).exists)
  refine ⟨m, ?_, ?_⟩
  · intro x hx hne b
    obtain ⟨ht, hz⟩ := spec x hx hne
    exact (finite x hx hne).profile ⟨ht.1, ht.2.le⟩ hz rfl b
  · intro x hx hne
    obtain ⟨ht, hz⟩ := spec x hx hne
    have hf := finite x hx hne
    have ht' : m x ∈ Ioc 0 (r x) := ⟨ht.1, ht.2.le⟩
    exact ⟨ht, hz, hf.peak_positive ht' hz, hf.peak_drop ht' hz,
      fun s hs hs' => (roots x hx hne).unique ⟨hs, hs'⟩ ⟨ht, hz⟩⟩

end SDM.Excursion
end
end

-- SmallProfile
section
/-!
# Uniform small-amplitude limits of the reference arcs

Extend the normalized source across zero by its divided difference.
The integrating-factor formulas then depend continuously on amplitude,
initial filter value and time. On each compact time interval this gives
uniform convergence. Uniqueness identifies the limits with the explicit
linear hold and slide.
-/

noncomputable section
open Real Set Filter MeasureTheory Function
open scoped Topology
namespace SDM.Excursion
open SDM.Shooting

variable {p l h b : ℝ} {J : ℝ → ℝ}

/-- The divided difference also handles a zero of the sampled state,
including zeros that move as the amplitude varies. -/
private theorem extend_source (cj : Continuous J) (j0 : J 0 = 0) (dj : HasDerivAt J l 0) :
    ∃ R : ℝ → ℝ → ℝ, Continuous R.uncurry ∧ R 0 = (fun v => -l * v) ∧
      ∀ x, x ≠ 0 → R x = source J x := by
  have cd : Continuous (dslope J 0) :=
    continuousOn_univ.mp ((continuousOn_dslope univ_mem).mpr
      ⟨cj.continuousOn, dj.differentiableAt⟩)
  refine ⟨fun x v => -dslope J 0 (-x * v) * v, ?_, ?_, ?_⟩
  · exact (cd.comp (continuous_fst.neg.mul continuous_snd)).neg.mul continuous_snd
  · funext v
    simp [dslope_same, dj.deriv]
  · intro x hx
    funext v
    apply (eq_div_iff hx).mpr
    rw [← sub_smul_dslope_of_zero j0 (-x * v), sub_zero, smul_eq_mul]
    ring

namespace ProfileSolution

/-- Joint continuity of the linear scalar solution in the parameters and time. -/
theorem solve_continuous {P : Type*} [TopologicalSpace P]
    {k g : P → ℝ → ℝ} {v : P → ℝ} (ck : Continuous k.uncurry)
    (cg : Continuous g.uncurry) (cv : Continuous v) :
    Continuous (uncurry fun q => solve (k q) (g q) (v q)) := by
  have cK := intervalIntegral.continuous_parametric_primitive_of_continuous
    (μ := volume) (a₀ := 0) ck
  have cG := intervalIntegral.continuous_parametric_primitive_of_continuous
    (μ := volume) (a₀ := 0) (f := fun q s => exp (∫ t in (0 : ℝ)..s, k q t) * g q s)
    (cK.rexp.mul cg)
  exact cK.neg.rexp.mul ((cv.comp continuous_fst).add cG)

/-- The parameter pair consists of the amplitude and the initial value
of the filter on the hold. The starting data of either leg may depend
continuously on that pair. -/
private theorem family (p : ℝ) {F : ℝ × ℝ → ℝ → ℝ} {u v : ℝ × ℝ → ℝ}
    (cF : Continuous F.uncurry) (cu : Continuous u) (cv : Continuous v) :
    ∃ y w : ℝ × ℝ → ℝ → ℝ, Continuous y.uncurry ∧ Continuous w.uncurry ∧
      ∀ q, ProfileSolution p q.1 (F q) (y q) (w q) ∧ y q 0 = u q ∧ w q 0 = v q := by
  let w (q : ℝ × ℝ) := filterPath (F q) (v q)
  have cw : Continuous w.uncurry :=
    solve_continuous (k := fun _ _ => 1) continuous_const cF cv
  let y (q : ℝ × ℝ) := statePath p q.1 (w q) (u q)
  have cy : Continuous y.uncurry := solve_continuous (k := fun q t => p + q.1 * w q t)
    (continuous_const.add (continuous_fst.fst.mul cw)) cw cu
  exact ⟨y, w, cy, cw, fun q =>
    ⟨paths p q.1 (u q) (v q) (cF.uncurry_left q), solve_zero _ _ _, solve_zero _ _ _⟩⟩

end ProfileSolution

/-- Every continuous family on parameter space converges uniformly on
the finite time interval as the initial data tend to their linear values. -/
private theorem profile_uniform {y : ℝ × ℝ → ℝ → ℝ} (cy : Continuous y.uncurry) (p b : ℝ) :
    TendstoUniformlyOn (fun x => y (x, -p / (1 + x))) (y (0, -p / (1 + 0)))
      (𝓝[≠] 0) (Icc 0 b) := by
  have ct : ContinuousAt (fun x : ℝ => (x, -p / (1 + x))) 0 := by
    refine continuousAt_id.prodMk (continuousAt_const.div
      (continuousAt_const.add continuousAt_id) ?_)
    simp
  apply Metric.tendstoUniformlyOn_iff.mpr
  intro ε hε
  obtain ⟨U, hU, h⟩ := IsCompact.mem_uniformity_of_prod (isCompact_Icc (a := 0) (b := b))
    cy.continuousOn (mem_univ (0, -p / (1 + 0))) (Metric.dist_mem_uniformity hε)
  rw [nhdsWithin_univ] at hU
  filter_upwards [(ct.tendsto.mono_left nhdsWithin_le_nhds) hU] with x hx t ht
  rw [dist_comm]
  exact h _ hx t ht

private theorem continuous_profile (p h b : ℝ) {R : ℝ → ℝ → ℝ} (cR : Continuous R.uncurry) :
    ∃ A V S W : ℝ → ℝ → ℝ,
      (∀ x, ProfileHold p h x (R x) (A x) (V x)) ∧
      (∀ x, ProfileSlide p h x b (R x) (A x) (V x) (S x) (W x)) ∧
      TendstoUniformlyOn A (A 0) (𝓝[≠] 0) (Icc 0 h) ∧
      TendstoUniformlyOn V (V 0) (𝓝[≠] 0) (Icc 0 h) ∧
      TendstoUniformlyOn S (S 0) (𝓝[≠] 0) (Icc 0 b) ∧
      TendstoUniformlyOn W (W 0) (𝓝[≠] 0) (Icc 0 b) := by
  obtain ⟨A, V, cA, cV, hold⟩ := ProfileSolution.family p
    (F := fun q _ => R q.1 (-1)) (u := fun _ => -1)
    (cR.comp₂ continuous_fst.fst continuous_const) continuous_const continuous_snd
  obtain ⟨S, W, cS, cW, slide⟩ := ProfileSolution.family p
    (F := fun q t => R q.1 (A q t)) (cR.comp₂ continuous_fst.fst cA)
    (cA.uncurry_right h) (cV.uncurry_right h)
  let q (x : ℝ) := (x, -p / (1 + x))
  refine ⟨A ∘ q, V ∘ q, S ∘ q, W ∘ q, ?_, ?_, profile_uniform cA p h, profile_uniform cV p h,
    profile_uniform cS p b, profile_uniform cW p b⟩
  · intro x
    obtain ⟨sol, ha, hv⟩ := hold (q x)
    exact ⟨sol.flow h, ha, hv⟩
  · intro x
    obtain ⟨sol, hs, hw⟩ := slide (q x)
    exact ⟨sol.flow b, hs, hw⟩

theorem ProfileHold.linear (rates : Rates p l) (h : ℝ) :
    ProfileHold p h 0 (fun v => -l * v) (holdX p l) (holdW p l) := by
  refine ⟨⟨?_, ?_, ?_, ?_⟩, holdX_zero _ _, by simp⟩
  · exact (continuous_iff_continuousAt.mpr fun t => (holdX_deriv rates t).continuousAt).continuousOn
  · exact (continuous_iff_continuousAt.mpr fun t => (holdW_deriv p l t).continuousAt).continuousOn
  · intro t _
    simpa only [zero_mul, add_zero, hold_eq rates] using holdX_deriv rates t
  · intro t _
    simpa only [mul_neg_one, neg_neg] using holdW_deriv p l t

theorem ProfileSlide.linear (rates : Rates p l) (h b : ℝ) :
    ProfileSlide p h 0 b (fun v => -l * v)
      (holdX p l) (holdW p l) (slideX p l h) (slideW p l h) := by
  refine ⟨⟨?_, ?_, ?_, ?_⟩, slideX_zero _ _ _, slideW_zero _ _ _⟩
  · exact (continuous_iff_continuousAt.mpr fun t =>
      (slideX_deriv rates h t).continuousAt).continuousOn
  · exact (continuous_iff_continuousAt.mpr fun t =>
      (slideW_deriv rates h t).continuousAt).continuousOn
  · intro t _
    simpa only [zero_mul, add_zero, velocity] using slideX_deriv rates h t
  · exact fun t _ => slideW_deriv rates h t

/-- Uniqueness transfers a family of estimates on the hold and the
untruncated slide to any choice of the two arcs. -/
theorem ProfileHold.agree_arcs {x : ℝ} {R G A V S W A' V' S' W' : ℝ → ℝ}
    (hold : ProfileHold p h x R A V) (slide : ProfileSlide p h x b R A V S W)
    (hold' : ProfileHold p h x G A' V') (slide' : ProfileSlide p h x b G A' V' S' W')
    (bh : b ∈ Icc 0 h) (eq : R = G) :
    EqOn A A' (Icc 0 h) ∧ EqOn V V' (Icc 0 h) ∧
    EqOn S S' (Icc 0 b) ∧ EqOn W W' (Icc 0 b) := by
  subst G
  obtain ⟨ha, hv⟩ := hold.agree hold'.toProfileFlow (fun _ _ => rfl)
    (hold.start.trans hold'.start.symm) (hold.initial.trans hold'.initial.symm)
  have hh := right_mem_Icc.mpr (bh.1.trans bh.2)
  refine ⟨ha, hv, slide.agree slide'.toProfileFlow ?_ (slide.start.trans
    ((ha hh).trans slide'.start.symm)) (slide.initial.trans ((hv hh).trans slide'.initial.symm))⟩
  exact fun _ ht => congrArg R (ha ⟨ht.1.le, ht.2.le.trans bh.2⟩)

/-- Uniform convergence holds for arbitrary choices of the arcs, without
any continuity assumption on those choices outside their time intervals. -/
theorem small_profile_limit {A V S W : ℝ → ℝ → ℝ} (rates : Rates p l)
    (bh : b ∈ Icc 0 h) (cj : Continuous J) (j0 : J 0 = 0) (dj : HasDerivAt J l 0)
    (hold : ∀ x, ProfileHold p h x (source J x) (A x) (V x))
    (slide : ∀ x, ProfileSlide p h x b (source J x) (A x) (V x) (S x) (W x)) :
    TendstoUniformlyOn A (holdX p l) (𝓝[≠] 0) (Icc 0 h) ∧
    TendstoUniformlyOn V (holdW p l) (𝓝[≠] 0) (Icc 0 h) ∧
    TendstoUniformlyOn S (slideX p l h) (𝓝[≠] 0) (Icc 0 b) ∧
    TendstoUniformlyOn W (slideW p l h) (𝓝[≠] 0) (Icc 0 b) := by
  obtain ⟨R, cR, r0, re⟩ := extend_source cj j0 dj
  obtain ⟨A', V', S', W', ha, hs, ta, tv, ts, tw⟩ := continuous_profile p h b cR
  obtain ⟨a0, v0, s0, w0⟩ := (ha 0).agree_arcs (hs 0) (ProfileHold.linear rates h)
    (ProfileSlide.linear rates h b) bh r0
  have agree := (show ∀ᶠ x : ℝ in 𝓝[≠] 0, x ≠ 0 from self_mem_nhdsWithin).mono
    (fun x hx => (ha x).agree_arcs (hs x) (hold x) (slide x) bh (re x hx))
  exact ⟨(ta.congr_right a0).congr (agree.mono fun _ hx => hx.1),
    (tv.congr_right v0).congr (agree.mono fun _ hx => hx.2.1),
    (ts.congr_right s0).congr (agree.mono fun _ hx => hx.2.2.1),
    (tw.congr_right w0).congr (agree.mono fun _ hx => hx.2.2.2)⟩

/-- Existence of the nonlinear hold and slide with their uniform
small-amplitude limits. Both signs of the amplitude are allowed. -/
theorem small_profile (rates : Rates p l) (hb : 0 < b) (bh : b < h)
    (cj : Continuous J) (j0 : J 0 = 0) (dj : HasDerivAt J l 0) :
    ∃ A V S W : ℝ → ℝ → ℝ,
      (∀ x, ProfileHold p h x (source J x) (A x) (V x)) ∧
      (∀ x, ProfileSlide p h x b (source J x) (A x) (V x) (S x) (W x)) ∧
      TendstoUniformlyOn A (holdX p l) (𝓝[≠] 0) (Icc 0 h) ∧
      TendstoUniformlyOn V (holdW p l) (𝓝[≠] 0) (Icc 0 h) ∧
      TendstoUniformlyOn S (slideX p l h) (𝓝[≠] 0) (Icc 0 b) ∧
      TendstoUniformlyOn W (slideW p l h) (𝓝[≠] 0) (Icc 0 b) := by
  choose A V hold using fun x => ProfileHold.exists_paths p h x (source J x)
  have cR (x : ℝ) : Continuous (source J x) :=
    (cj.comp (continuous_const.mul continuous_id)).div_const x
  have mem : b ∈ Icc 0 h := ⟨hb.le, bh.le⟩
  choose S W slide using fun x => ProfileSlide.exists_paths (hold x) (cR x) mem
  exact ⟨A, V, S, W, hold, slide, small_profile_limit rates mem cj j0 dj hold slide⟩

end SDM.Excursion
end
end

-- SmallGain
section
/-!
# A uniform local excursion gain below the critical height

Pass the two hold signs and the final velocity sign to small nonzero
amplitudes. Uniform convergence on the finite slide bounds its entire
height. The extension theorem then gives the same bound at every later
time, with at most one horizon of lead before the chosen zero.
-/

noncomputable section
open Set Filter SDM.Shooting
open scoped Topology
namespace SDM.Excursion

variable {p l T₀ T₁ s b H x g : ℝ} {J A V S W : ℝ → ℝ}

/-- A negative terminal velocity and a bound on the finite slide suffice.
The start precedes the aligned zero by strictly less than one horizon. -/
theorem FiniteProfile.short_bound (f : FiniteProfile p H x b (source J x) A V S W)
    (negative : ProfileFlow.speed p x S W b < 0) (bound : ∀ t ∈ Icc 0 b, S t ≤ g)
    (z : ℝ) : ∃ a v U, z - H ≤ a ∧ Profile p H x z J (fun _ => g) a v U := by
  obtain ⟨σ, ⟨ht, hz⟩, _⟩ := f.unique_peak negative
  obtain ⟨d, y, w, e⟩ := f.extend
  have comp := e.align (M := fun _ => S σ) ⟨ht.1, ht.2.le⟩ hz rfl z
  refine ⟨z - d, fun t => y (-(z - d) + t), fun t => w (-(z - d) + t),
    sub_le_sub_left e.time.2.le z, ?_⟩
  exact { comp with peak := fun t hzt => (comp.peak t hzt).trans (bound σ (Ioo_subset_Icc_self ht)) }

/-- Every gain strictly above the linear height works on a sufficiently
small amplitude interval. Uniform control of the hold filter is unnecessary. -/
theorem small_gain_of_limits {A V S W : ℝ → ℝ → ℝ}
    (signs : Signs p l T₀ T₁ s b) (hH : H ∈ Icc T₀ T₁) (low : height p l b H < g)
    (cj : Continuous J) (hj : Monotone J) (j0 : J 0 = 0)
    (hold : ∀ x, ProfileHold p H x (source J x) (A x) (V x))
    (slide : ∀ x, ProfileSlide p H x b (source J x) (A x) (V x) (S x) (W x))
    (ca : TendstoUniformlyOn A (holdX p l) (𝓝[≠] 0) (Icc 0 H))
    (cs : TendstoUniformlyOn S (slideX p l H) (𝓝[≠] 0) (Icc 0 b))
    (cw : TendstoUniformlyOn W (slideW p l H) (𝓝[≠] 0) (Icc 0 b)) :
    ∃ ρ : ℝ, 0 < ρ ∧ ShortProfiles ρ p H J (fun _ => g) := by
  have hh := signs.start_pos.trans_le hH.1
  have hb := signs.sample_pos.le
  have hbH := signs.short.le.trans hH.1
  have hp : 0 < holdX p l H :=
    signs.after.trans_le ((hold_strictMono signs.toRates).monotoneOn
      signs.start_pos.le hh.le hH.1)
  have tx : Tendsto (fun x : ℝ => x) (𝓝[≠] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have tw := cw.tendsto_at (right_mem_Icc.mpr hb)
  have ts := cs.tendsto_at (right_mem_Icc.mpr hb)
  have tv : Tendsto (fun x => ProfileFlow.speed p x (S x) (W x) b)
      (𝓝[≠] 0) (𝓝 (velocity p l H b)) := by
    simpa only [ProfileFlow.speed, velocity, zero_mul, add_zero] using
      tw.sub (((tendsto_const_nhds (x := p)).add (tx.mul tw)).mul ts)
  have uniform := cs.eventually_forall_le low (fun _ ht => le_height signs.toRates H ht)
  have near : ∀ᶠ x in 𝓝[≠] (0 : ℝ), ∀ z : ℝ, ∃ a v U,
      z - H ≤ a ∧ Profile p H x z J (fun _ => g) a v U := by
    filter_upwards [eventually_mem_nhdsWithin, tx.eventually_const_lt (show (-1 : ℝ) < 0 by norm_num),
      (ca.tendsto_at (right_mem_Icc.mpr hh.le)).eventually_const_lt hp,
      (ca.tendsto_at (show b ∈ Icc 0 H from ⟨hb, hbH⟩)).eventually_lt_const signs.before,
      tv.eventually_lt_const (signs.late H hH), uniform] with x hne hx ha hab hv hu
    have input := ProfileInput.of_source signs.hp hh (by linarith only [hx]) hne cj hj j0
    have data : FiniteProfile p H x b (source J x) (A x) (V x) (S x) (W x) :=
      ⟨input, hold x, slide x, ⟨hb, hbH⟩, ha, hab.le⟩
    exact data.short_bound hv hu
  obtain ⟨ε, he, hr⟩ := Metric.mem_nhdsWithin_iff.mp near
  refine ⟨ε / 2, half_pos he, fun x hx hne => hr ?_⟩
  refine ⟨Metric.mem_ball.mpr ?_, hne⟩
  rw [Real.dist_eq, sub_zero]
  exact (abs_le.mpr hx).trans_lt (half_lt_self he)

/-- For every gain above the linear height, there is a radius on
which every signed excursion obeys this gain. -/
theorem small_gain_above_height (signs : Signs p l T₀ T₁ s b) (hH : H ∈ Icc T₀ T₁)
    (low : height p l b H < g) (cj : Continuous J) (hj : Monotone J) (j0 : J 0 = 0)
    (dj : HasDerivAt J l 0) :
    ∃ ρ : ℝ, 0 < ρ ∧ ShortProfiles ρ p H J (fun _ => g) := by
  obtain ⟨A, V, S, W, hold, slide, ca, _, cs, cw⟩ := small_profile signs.toRates
    signs.sample_pos (signs.short.trans_le hH.1) cj j0 dj
  exact small_gain_of_limits signs hH low cj hj j0 hold slide ca cs cw

/-- Strictly below unit linear height there is a uniform strict contraction
on a two-sided neighborhood of zero. -/
theorem small_gain (signs : Signs p l T₀ T₁ s b) (hH : H ∈ Icc T₀ T₁)
    (low : height p l b H < 1) (cj : Continuous J) (hj : Monotone J) (j0 : J 0 = 0)
    (dj : HasDerivAt J l 0) :
    ∃ ρ g : ℝ, 0 < ρ ∧ 0 < g ∧ g < 1 ∧ ShortProfiles ρ p H J (fun _ => g) := by
  obtain ⟨g, hg, hg'⟩ := exists_between (max_lt zero_lt_one low)
  obtain ⟨hp, hlow⟩ := max_lt_iff.mp hg
  obtain ⟨ρ, hρ, prof⟩ := small_gain_above_height signs hH hlow cj hj j0 dj
  exact ⟨ρ, g, hρ, hp, hg', prof⟩

end SDM.Excursion
end
end

-- LocalScaling
section
/-! ## Local exponential decay in physical coordinates

The initial normalized interval has physical length D/c. The finite-time
estimate of StableSDM controls that interval uniformly in the observation law.
After applying the small-data estimate, the decay rate is multiplied by c.
-/

noncomputable section
open Set Real SDM.AEStability
namespace SDM.Excursion

variable {p : Params} {B C H : ℝ}

private theorem scaled_path (h : Valid p) (eq : Equilibrium p B C) (hle : horizon p ≤ H)
    {G I : ℝ → ℝ} (sol : ACWindow p G I) :
    Path (damp p B) H (signal p B) (relG p B G) (relZ p C I) := by
  constructor
  · have hm : MapsTo (fun t : ℝ => t / p.c) (Ici 0) (Ici (-p.T)) :=
      fun _ ht => (neg_nonpos.mpr h.hT.le).trans (div_nonneg ht h.hc.le)
    have hc : Continuous (fun t : ℝ => t / p.c) := continuous_id'.div_const _
    exact ((sol.cG.comp hc.continuousOn hm).div_const B).sub continuousOn_const
  · intro a b ha hab
    have e := rel_segment h eq sol ha hab
    refine ⟨e.acZ, e.dy, ?_⟩
    filter_upwards [e.force] with t ht hab'
    obtain ⟨r, hr, hd⟩ := ht hab'
    exact ⟨r, ⟨(sub_le_sub_left hle t).trans hr.1, hr.2⟩, hd⟩

private theorem scaled_start (h : Valid p) (eq : Equilibrium p B C) {D : ℝ} (hD : 0 < D) :
    ∃ A : ℝ, 0 < A ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 < δ →
      Near p B C G I δ → ∀ t ∈ Icc 0 D, |relG p B G t| + |relZ p C I t| ≤ A * δ := by
  obtain ⟨K, hK, start⟩ := start_scaled h eq (div_pos hD h.hc)
  have ha := div_pos h.ha h.hc
  refine ⟨(1 / B + p.a / p.c) * K, mul_pos (add_pos (one_div_pos.mpr eq.hB) ha) hK, ?_⟩
  intro G I sol δ hδ near t ht
  have hs := start G I sol δ hδ near (t / p.c)
    ⟨div_nonneg ht.1 h.hc.le, div_le_div_of_nonneg_right ht.2 h.hc.le⟩
  rw [relG, div_sub_one eq.hB.ne', abs_div, abs_of_pos eq.hB, relZ, abs_mul, abs_of_pos ha,
    abs_sub_comm C, mul_assoc, add_mul, one_div, ← div_eq_inv_mul]
  exact add_le_add
    (div_le_div_of_nonneg_right ((le_add_of_nonneg_right (abs_nonneg _)).trans hs) eq.hB.le)
    (mul_le_mul_of_nonneg_left ((le_add_of_nonneg_left (abs_nonneg _)).trans hs) ha.le)

theorem local_of_small (h : Valid p) (eq : Equilibrium p B C) (hle : horizon p ≤ H)
    (dec : SmallDecay (damp p B) H (signal p B)) : LocalDecay p B C := by
  obtain ⟨D, ρ, K, η, hD, hρ, hK, hη, decay⟩ := dec
  obtain ⟨A, hA, start⟩ := scaled_start h eq hD
  have hc := add_pos eq.hB (div_pos h.hc h.ha)
  have hr : 0 < 2 * A := by positivity
  refine ⟨(B + p.c / p.a) * K * (2 * A), η * p.c, ρ / (2 * A),
    mul_pos (mul_pos hc hK) hr, mul_pos hη h.hc, div_pos hρ hr, ?_⟩
  intro G I sol δ hδ near t ht
  have init : ∀ s ∈ Icc 0 D, |relG p B G s| + |relZ p C I s| ≤ 2 * A * δ / 2 := by
    rw [mul_assoc, mul_div_cancel_left₀ _ (two_ne_zero : (2 : ℝ) ≠ 0)]
    exact start G I sol δ hδ.1 near
  have bound := decay _ _ (scaled_path h eq hle sol) (2 * A * δ) (mul_pos hr hδ.1)
    ((le_div_iff₀' hr).mp hδ.2.le) init (t * p.c) (mul_nonneg ht h.hc.le)
  refine (physical_error h eq G I t).trans ((mul_le_mul_of_nonneg_left bound hc.le).trans_eq ?_)
  rw [mul_comm t p.c, ← mul_assoc (-η), neg_mul]
  simp only [mul_assoc]

/-- The extra factor exp (ρ T) accounts for the earliest point of the segment,
including the part of the segment still in the initial history. -/
theorem LocalDecay.segments (h : Valid p) (hγ : 1 < p.γ) (dec : LocalDecay p B C) :
    LocalSegments p B C := by
  obtain ⟨D, ρ, δ₀, hD, hρ, hδ₀, decay⟩ := dec
  refine ⟨max 1 D * exp (ρ * p.T), ρ, δ₀, by positivity, hρ, hδ₀, ?_⟩
  intro g i μ x hist law sol δ hδ near t ht s hs
  have init : Near p B C (fun u => (x u).1) (fun u => (x u).2) δ := by
    intro u hu
    simpa only [sol.history u hu] using near u hu
  have hd := hδ.1.le
  rw [mul_right_comm _ (exp _) δ, mul_assoc _ (exp _) (exp _), ← exp_add]
  have he : -ρ * s ≤ ρ * p.T + -ρ * t := by
    linarith only [mul_le_mul_of_nonneg_left hs.1 hρ.le]
  rcases le_total 0 s with hp | hn
  · refine (decay _ _ (observation h hγ hist law sol) δ hδ init s hp).trans ?_
    exact mul_le_mul (mul_le_mul_of_nonneg_right (le_max_right _ _) hd)
      (exp_le_exp.mpr he) (exp_pos _).le (by positivity)
  · have hw : 1 ≤ exp (ρ * p.T + -ρ * t) :=
      one_le_exp_iff.mpr ((mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.mpr hρ.le) hn).trans he)
    refine (init s ⟨by linarith only [ht, hs.1], hn⟩).trans ?_
    exact (le_mul_of_one_le_left hd (le_max_left 1 D)).trans
      (le_mul_of_one_le_right (by positivity) hw)

theorem LocalSegments.lyapunov (_h : Valid p) (dec : LocalSegments p B C) :
    Lyapunov p B C := by
  obtain ⟨D, ρ, δ₀, hD, hρ, hδ₀, bound⟩ := dec
  intro ε hε
  let δ := min (δ₀ / 2) (ε / 2 / D)
  have hd : 0 < δ := by unfold δ; positivity
  have small : δ < δ₀ := (min_le_left _ _).trans_lt (half_lt_self hδ₀)
  refine ⟨δ, hd, ?_⟩
  intro g i μ x hist law sol near t ht s hs
  refine (bound g i μ x hist law sol δ ⟨hd, small⟩ near t ht s hs).trans_lt ?_
  have hw := exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hρ.le) ht)
  exact (mul_le_of_le_one_right (mul_pos hD hd).le hw).trans_lt
    (((le_div_iff₀' hD).mp (min_le_right _ _)).trans_lt (half_lt_self hε))

end SDM.Excursion
end
end

-- GlobalScaling
section
/-!
# From local exponential decay to a global estimate

Uniform attraction moves a bounded family into the local decay region.
The finite-time estimate preserves the linear dependence on the initial
error up to that entrance time. For unbounded initial data we first use
the clearance terms to bound the total concentration, then apply the
restart theorem of StableSDM.
-/

noncomputable section
open Real Set Filter MeasureTheory SDM.AEStability SDM.AEModel SDM.Shooting
open scoped Topology
namespace SDM.Excursion

variable {p : Params} {B C : ℝ}

/-- The rate here need only be bounded by the two clearance coefficients.
The Hill input is at most one and the interaction in the glucose equation
is nonpositive. -/
private theorem clearance_estimate (h : Valid p) (eq : Equilibrium p B C)
    (he : p.rate / 2 ≤ p.e) (hc : p.rate / 2 ≤ p.c) :
    ∃ K : ℝ, 0 < K ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ →
      Near p B C G I δ → ∀ t : ℝ, 0 ≤ t →
      |G t - B| + |I t - C| ≤ K * (1 + δ * exp (-(p.rate / 2) * t)) := by
  let r := p.rate / 2
  have hr : 0 < r := half_pos h.hr
  let L := B + C + (p.b + p.d) / r
  have hl : B + C ≤ L := le_add_of_nonneg_right (div_pos (add_pos h.hb h.hd) hr).le
  have drift : p.b + p.d ≤ r * L := by
    unfold L
    rw [mul_add, mul_div_cancel₀ _ hr.ne']
    exact le_add_of_nonneg_left (mul_pos hr (add_pos eq.hB eq.hC)).le
  let K := max 1 (L + B + C)
  have hk : 1 ≤ K := le_max_left _ _
  refine ⟨K, zero_lt_one.trans_le hk, ?_⟩
  intro G I sol δ hδ init t ht
  have ac : AbsolutelyContinuousOnInterval (fun u => G u + I u - L) 0 t := by
    have hg : AbsolutelyContinuousOnInterval G 0 t := by
      apply (ac_glucose h sol (add_pos_of_nonneg_of_pos ht zero_lt_one)).mono
      rw [uIcc_of_le ht, uIcc_of_le (add_nonneg ht zero_le_one)]
      exact Icc_subset_Icc le_rfl (le_add_of_nonneg_right zero_le_one)
    have cl : AbsolutelyContinuousOnInterval (fun _ : ℝ => L) 0 t :=
      ContDiffOn.absolutelyContinuousOnInterval contDiffOn_const
    exact (hg.fun_add (sol.acI t ht)).fun_sub cl
  have decay : (G t + I t - L) * exp (r * t) ≤ (G 0 + I 0 - L) * exp (r * 0) := by
    apply ac_comparison ht ac
    filter_upwards [sol.insulin] with s hi hs
    obtain ⟨u, _, du⟩ := hi hs.1
    refine ⟨_, ((sol.glucose s hs.1).fun_add du).sub_const L, ?_⟩
    have hs' := (neg_nonpos.mpr h.hT.le).trans hs.1.le
    have hg := sol.posG s hs'
    have hI := sol.posI s hs'
    change _ + r * (G s + I s - L) ≤ 0
    linarith only [drift, mul_le_mul_of_nonneg_right (show r ≤ p.e from he) hg.le,
      mul_le_mul_of_nonneg_right (show r ≤ p.c from hc) hI.le,
      mul_le_of_le_one_right h.hd.le (hill_range h (G u)).2, mul_pos (mul_pos h.ha hg) hI]
  have h0 : G 0 + I 0 - L ≤ δ := by
    linarith only [init 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩, hl,
      le_abs_self (G 0 - B), le_abs_self (I 0 - C)]
  have total : G t + I t - L ≤ δ * exp (-r * t) := by
    rw [neg_mul, exp_neg, ← div_eq_mul_inv, le_div_iff₀ (exp_pos _)]
    rw [mul_zero, exp_zero, mul_one] at decay
    exact decay.trans h0
  have ht' := (neg_nonpos.mpr h.hT.le).trans ht
  have hg := abs_sub (G t) B
  have hi := abs_sub (I t) C
  rw [abs_of_pos (sol.posG t ht'), abs_of_pos eq.hB] at hg
  rw [abs_of_pos (sol.posI t ht'), abs_of_pos eq.hC] at hi
  change _ ≤ K * (1 + δ * exp (-r * t))
  rw [mul_add, mul_one]
  calc
    _ ≤ L + B + C + δ * exp (-r * t) := by linarith only [hg, hi, total]
    _ ≤ _ := add_le_add (le_max_right _ _)
      (le_mul_of_one_le_left (mul_nonneg hδ (exp_pos _).le) hk)

/-- At a common entrance time the whole translated history has two
bounds, one from attraction and one proportional to its initial size.
Use their minimum as the input to the local decay estimate. -/
private theorem bounded_decay (h : Valid p) (eq : Equilibrium p B C)
    (att : UniformAttraction p B C) {D ρ δ₀ : ℝ}
    (hD : 0 < D) (hδ₀ : 0 < δ₀) (hr : p.rate / 2 ≤ ρ)
    (dec : ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ ∈ Ioo 0 δ₀, Near p B C G I δ →
      ∀ t, 0 ≤ t → |G t - B| + |I t - C| ≤ D * δ * exp (-ρ * t)) :
    Estimate p B C := by
  intro U
  obtain ⟨s, hs, entry⟩ := att U _ (half_pos hδ₀)
  let S := s + p.T
  have hS : 0 < S := add_pos hs h.hT
  obtain ⟨A, hA, start⟩ := start_scaled h eq hS
  let F := max A (D * A)
  have hF : 0 < F := hA.trans_le (le_max_left _ _)
  let r := p.rate / 2
  have hr' : 0 < r := half_pos h.hr
  refine ⟨F * exp (r * S), mul_pos hF (exp_pos _), ?_⟩
  intro G I sol g0 i0 δ hδ init t ht
  -- Approaching δ from above also covers the zero-error history.
  have lim : Tendsto (fun ε => F * exp (r * S) * ε * exp (-r * t)) (𝓝[>] δ)
      (𝓝 (F * exp (r * S) * δ * exp (-r * t))) :=
    ((continuous_const.mul continuous_id').mul continuous_const).continuousWithinAt
  apply ge_of_tendsto lim
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hδε : δ < ε := hε
  have hp := hδ.trans_lt hδε
  have finite := start G I sol ε hp (fun u hu => (init u hu).trans hδε.le)
  rw [mul_right_comm F (exp _) ε, mul_assoc _ (exp _) (exp _), ← exp_add]
  rcases le_total t S with htime | htime
  · have one : 1 ≤ exp (r * S + -r * t) := by
      rw [one_le_exp_iff]
      linarith only [mul_le_mul_of_nonneg_left htime hr'.le]
    exact (finite t ⟨ht, htime⟩).trans
      ((mul_le_mul_of_nonneg_right (le_max_left _ _) hp.le).trans
        (le_mul_of_one_le_right (mul_pos hF hp).le one))
  let d := min (δ₀ / 2) (A * ε)
  have hd : d ∈ Ioo 0 δ₀ :=
    ⟨lt_min (half_pos hδ₀) (mul_pos hA hp), (min_le_left _ _).trans_lt (half_lt_self hδ₀)⟩
  have past : Near p B C (fun u => G (u + S)) (fun u => I (u + S)) d := by
    intro u hu
    have hu' : s ≤ u + S := by unfold S; linarith only [hu.1]
    exact le_min (entry G I sol g0 i0 _ hu').le
      (finite _ ⟨hs.le.trans hu', add_le_of_nonpos_left hu.2⟩)
  have tail := dec _ _ (sol.shift hS.le) d hd past (t - S) (sub_nonneg.mpr htime)
  rw [sub_add_cancel] at tail
  refine tail.trans (mul_le_mul ?_ (exp_le_exp.mpr ?_) (exp_pos _).le (mul_pos hF hp).le)
  · exact (mul_le_mul_of_nonneg_left (min_le_right _ _) hD.le).trans
      (by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right (le_max_right _ _) hp.le)
  · linarith only [mul_le_mul_of_nonneg_right (show r ≤ ρ from hr) (sub_nonneg.mpr htime)]

-- The auxiliary rate field enters the statements of the restart and
-- segment theorems, but no term of either differential equation.
private theorem change_rate {G I : ℝ → ℝ} (sol : ACWindow p G I) (r : ℝ) :
    ACWindow {p with rate := r} G I :=
  ⟨⟨sol.cG, sol.cI, sol.posG, sol.posI, sol.glucose⟩, sol.acI, sol.insulin⟩

/-- A single global estimate controls the whole history segment, even
when part of that segment lies before time zero. -/
theorem global_segments_of_attraction (h : Valid p) (eq : Equilibrium p B C)
    (dec : LocalDecay p B C) (att : UniformAttraction p B C) :
    ∃ M r : ℝ, 1 ≤ M ∧ 0 < r ∧
      ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ → Near p B C G I δ →
        ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
          |G s - B| + |I s - C| ≤ M * δ * exp (-r * t) := by
  obtain ⟨D, ρ, δ₀, hD, hρ, hδ, local_bound⟩ := dec
  let r := min ρ (min p.e p.c)
  have hr : 0 < r := lt_min hρ (lt_min h.he h.hc)
  let q := {p with rate := 2 * r}
  have hq : Valid q :=
    ⟨h.ha, h.hb, h.hc, h.hd, h.he, h.hα, h.hγ, h.hT, h.hW, h.hM, mul_pos two_pos hr⟩
  have eq' : Equilibrium q B C := ⟨eq.hB, eq.hC, eq.glucose, eq.insulin⟩
  have rate : q.rate / 2 = r := by change 2 * r / 2 = r; ring
  have att' : UniformAttraction q B C := by
    intro U ε hε
    obtain ⟨s, hs, entry⟩ := att U ε hε
    exact ⟨s, hs, fun G I sol => entry G I (change_rate sol p.rate)⟩
  have base : Estimate q B C :=
    bounded_decay hq eq' att' hD hδ (rate.trans_le (min_le_left _ _))
      (fun G I sol => local_bound G I (change_rate sol p.rate))
  obtain ⟨K, hk, rough⟩ := clearance_estimate hq eq'
    (rate.trans_le (min_le_of_right_le (min_le_left _ _)))
    (rate.trans_le (min_le_of_right_le (min_le_right _ _)))
  obtain ⟨M, hm, bound⟩ := segments hq (restart hq eq' base hk rough)
  rw [rate] at bound
  exact ⟨M, r, hm, hr, fun G I sol => bound G I (change_rate sol (2 * r))⟩

/-- For measurable switching, local exponential decay and uniform
attraction on bounded current states imply a global exponential bound. -/
theorem exponential_of_attraction (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (dec : LocalDecay p B C) (att : UniformAttraction p B C) : Exponential p B C := by
  obtain ⟨M, r, hm, hr, bound⟩ := global_segments_of_attraction h eq dec att
  refine ⟨M, r, zero_lt_one.trans_le hm, hr, ?_⟩
  intro g i μ x hist law sol δ hδ init t ht
  apply bound _ _ (observation h hγ hist law sol) δ hδ _ t ht t ⟨sub_le_self _ h.hT.le, le_rfl⟩
  intro s hs
  simpa only [sol.history s hs] using init s hs

end SDM.Excursion
end
end

-- SharpSDM
section
/-!
# Sharp window for uniform local exponential stability

The unconditional conclusion is about the nonlinear model. A separate
implication records what the global profile test adds.
-/
noncomputable section
open Real Set Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Cert
namespace SDM.Shooting

variable {p : Params} {B C K b s lo hi τ : ℝ}

theorem Cutoff.below (h : Valid p) (eq : Equilibrium p B C)
    (signs : Signs (damp p B) (slope p B) (lo*p.c) (hi*p.c) s b)
    (bracket : τ ∈ Ioo lo hi) (cut : Cutoff p B C b τ)
    (hk : K ∈ Ioo 0 τ) : LocalDecay (withWindow p K) B C := by
  have hc := h.hc
  let H := max (lo*p.c) (K*p.c)
  have hH : H < τ*p.c := max_lt (mul_lt_mul_of_pos_right bracket.1 hc)
    (mul_lt_mul_of_pos_right hk.2 hc)
  have mem : H ∈ Icc (lo*p.c) (hi*p.c) :=
    ⟨le_max_left _ _,(hH.trans (mul_lt_mul_of_pos_right bracket.2 hc)).le⟩
  have pos := signs.start_pos.trans_le mem.1
  have low := (height_strictMono signs.toRates signs.sample_pos.le pos.le
    (pos.trans hH).le hH).trans_eq cut.unit
  have mono := signal_mono h eq.hB
  have root : signal p B 0 = 0 := by simp [signal]
  have dj := signal_deriv h eq
  obtain ⟨ρ,g,hρ,hg,hg',prof⟩ := small_gain signs mem low
    (signal_cont h _) mono root dj
  exact local_of_small (valid_window h hk.1) (eq_window eq K)
    (show horizon (withWindow p K) ≤ H from le_max_right _ _)
    (small_decay signs.hp pos.le mono root dj hρ hg hg' prof)

/-- Constants in LocalSegments are chosen before all histories and
all measurable laws. For each positive window well-posedness is unconditional. -/
structure Sharp (p : Params) (B C b τ : ℝ) : Prop extends Cutoff p B C b τ where
  existence : ∀ K : ℝ, 0 < K → ∀ g i, History (withWindow p K) g i →
    ∀ μ, AELaw (withWindow p K) μ → WellPosed (withWindow p K) g i μ
  local_iff : ∀ K : ℝ, 0 < K → (LocalSegments (withWindow p K) B C ↔ K < τ)
  stable : ∀ K ∈ Ioo 0 τ, Lyapunov (withWindow p K) B C
  global_if : PeakTest (damp p B) (τ*p.c) (signal p B) →
    (∀ K ∈ Ioc 0 τ, RobustGAS (withWindow p K)) ∧
    (∀ K ∈ Ioo 0 τ, Exponential (withWindow p K) B C)

theorem sharp_of_signs (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (signs : Signs (damp p B) (slope p B) (lo*p.c) (hi*p.c) s b) :
    ∃ τ ∈ Ioo lo hi, Sharp p B C b τ := by
  obtain ⟨τ,hτ,cut⟩ := cutoff_of_signs h hγ eq signs
  have below := fun {u : ℝ} (hu : u ∈ Ioo 0 τ) => cut.below h eq signs hτ hu
  refine ⟨τ,hτ,cut,?_,?_,?_,?_⟩
  · intro u hu g i hist μ law
    exact wellPosed (valid_window h hu) hγ hist law
  · intro u hu
    constructor
    · intro hb
      by_contra! he
      obtain ⟨t,_,bad⟩ := cut.critical
      exact (bad u he).no_segments (valid_window h hu) hb
    · intro hlt
      exact (below ⟨hu,hlt⟩).segments (valid_window h hu) hγ
  · intro u hu
    exact ((below hu).segments (valid_window h hu.1) hγ).lyapunov (valid_window h hu.1)
  intro test
  have gas (u : ℝ) (hu : u ∈ Ioc 0 τ) : RobustGAS (withWindow p u) := by
    have hv := valid_window h hu.1
    apply robust_gas hv hγ (show horizon (withWindow p u) ≤ τ*p.c from
      mul_le_mul_of_nonneg_right hu.2 h.hc.le)
    intro X Y e
    have same : (X,Y) = (B,C) := (exists_eq hv).unique e (eq_window eq u)
    obtain ⟨rfl,rfl⟩ := Prod.mk.inj same
    exact test
  refine ⟨gas,?_⟩
  intro u hu
  have hg := gas u (Ioo_subset_Ioc_self hu)
  exact exponential_of_attraction (valid_window h hu.1) hγ (eq_window eq u) (below hu)
    (hg.2.2 B C (eq_window eq u)).1

def FittedCutoff (p : Params) (lo hi b : ℝ) : Prop :=
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C → ∃ τ ∈ Ioo lo hi, Sharp p B C (b*p.c) τ

/-- Both brackets have width one trillionth of a minute.
The additional constants 24 and 88 cap the slide durations in the shooting test. -/
theorem fitted_cutoffs :
    FittedCutoff fit7 63.311624355931 63.311624355932 24 ∧
    FittedCutoff fit27 224.613093940801 224.613093940802 88 :=
  ⟨⟨exists_eq valid7, fun _ _ eq =>
      sharp_of_signs valid7 (by norm_num [fit7]) eq (signs7 eq)⟩,
   ⟨exists_eq valid27, fun _ _ eq =>
      sharp_of_signs valid27 (by norm_num [fit27]) eq (signs27 eq)⟩⟩

end SDM.Shooting
end
end

-- DirectGain
section
/-! Interval program for the signed peak remainder. -/
namespace SDM.Cert.Direct
open Grid

structure Param where
  p : Grid
  ell : Grid
  j : Grid
  rem : Grid
  dt : Grid
  x : Grid
  kap : Grid
  m : Grid
  b : Grid
  q : Grid
  n : Nat
  lo : Nat
  lo0 : Nat
  hi0 : Nat
  stop : Nat

structure Arc where
  w : Grid
  u : Grid
  r : Grid
  y : Grid
  d : Grid
  f : Grid

def box (l r : Int) : Grid := ⟨l * 10^32, r * 10^32, true⟩
def pt (z : Int) : Grid := box z z

def f7 (pos : Bool) : Param :=
  ⟨box 7849189 7849190, box 16414560 16414561, box (-1055365) (-1055364),
    if pos then box (-15700000) (-10000000) else box (-18600000) (-11500000),
    box 14360659 14360660, if pos then box 0 18000000 else box (-18000000) 0,
    box 56000000 74000000, pt (if pos then 1800000 else 1600000),
    pt (if pos then 10100000 else 9600000), pt (if pos then 40000000 else 44000000),
    80, if pos then 24 else 28, 28, 32, if pos then 32 else 37⟩

def f27 (pos : Bool) : Param :=
  ⟨box 3172596 3172597, box 8752905 8752906, box 6197772 6197773,
    if pos then box (-3300000) (-2000000) else box (-2700000) (-1500000),
    box 10107589 10107590, if pos then box 0 18000000 else box (-18000000) 0,
    box (-40000000) (-28000000), pt (if pos then 630000 else 520000),
    pt (if pos then 10000000 else 9700000), pt (if pos then 114000000 else 99000000),
    200, if pos then 58 else 76, 76, 80, if pos then 80 else 105⟩

def covers (a b : Grid) : Bool :=
  a.ok && b.ok && decide (a.lo ≤ b.lo ∧ b.hi ≤ a.hi)
def initial (c : Param) : Arc := ⟨-c.p,c.p,-c.p/(1+c.x),-1,0,0⟩
def joint (x a b d : Grid) : Grid := a+x*(b+x*d)
def lower (y : Grid) : Grid := ⟨y.lo,y.lo,y.ok⟩
def upper (y : Grid) : Grid := ⟨y.hi,y.hi,y.ok⟩
def hull (a b : Grid) : Grid := ⟨min a.lo b.lo,max a.hi b.hi,a.ok && b.ok⟩
def step (dt k g y : Grid) : Grid :=
  let z := dt*k
  let mass := dt * (1 - z * pt 50000000 + z*z/(pt 600000000)*box 0 100000000)
  let l := lower y + mass*(g-k*lower y)
  let r := upper y + mass*(g-k*upper y)
  ⟨l.lo, r.hi, l.ok && r.ok && before 0 z && before z 1⟩
def advance (c : Param) (s : Arc) (a b g : Grid) : Arc :=
  let w := step c.dt 1 a s.w
  let u := step c.dt 1 b s.u
  let r := step c.dt 1 g s.r
  let W := hull s.w w
  let U := hull s.u u
  let R := hull s.r r
  let T := joint c.x W U R
  let y := step c.dt c.p W s.y
  let Y := hull s.y y
  let d := step c.dt c.p (U-W*Y) s.d
  let D := hull s.d d
  let f := step c.dt (c.p+c.x*T) (R*(1-c.x*Y)-T*D-U*Y) s.f
  ⟨w,u,r,y,d,f⟩
def whole (s t : Arc) : Arc :=
  ⟨hull s.w t.w,hull s.u t.u,hull s.r t.r,hull s.y t.y,hull s.d t.d,hull s.f t.f⟩
def next (c : Param) (s : Arc) : Arc := advance c s c.ell c.j c.rem
def hold (c : Param) : Nat → Arc
  | 0 => initial c
  | n+1 => next c (hold c n)

def speed (c : Param) (s : Arc) : Grid := s.w-c.p*s.y
def slope (c : Param) (s : Arc) : Grid := s.u-s.w*s.y-c.p*s.d
def velocity (c : Param) (s : Arc) : Grid :=
  let t := joint c.x s.w s.u s.r
  joint c.x (speed c s) (slope c s)
    (s.r*(1-c.x*s.y)-t*s.d-s.u*s.y-(c.p+c.x*t)*s.f)
def tests (c : Param) (i : Nat) (s : Arc) : Bool :=
  (if i == c.lo then before 0 (velocity c s) else true) &&
  (if i == c.lo0 then before 0 (speed c s) else true) &&
  (if i == c.hi0 then before (speed c s) 0 else true)

structure State where
  h : Arc
  s : Arc
  ok : Bool

def start (c : Param) : State :=
  let s := hold c c.n
  ⟨initial c,s,before 0 (joint c.x s.y s.d s.f)⟩
def run (c : Param) (i : Nat) (o : State) : State :=
  let h := next c o.h
  let v := whole o.h h
  let m := -v.y
  let j := -v.d
  let l := -v.f
  let z := joint c.x m j l
  let a := c.ell*m
  let b := c.ell*j+c.j*m*m
  let g := c.ell*l+c.j*(z+m)*(j+c.x*l)+z*z*z*c.rem
  let s := advance c o.s a b g
  let u := whole o.s s
  let valid := o.ok && before 0 z && before (pt 900000000*z) (pt 1000000000) &&
    tests c i o.s &&
    (if c.lo0 ≤ i ∧ i < c.hi0 then covers c.kap (-u.d) else true) &&
    (if c.lo ≤ i then
       before c.m (u.w-a+c.p*speed c u) &&
       covers (hull (-c.b) c.b) (slope c u+c.kap*speed c u) &&
       before ((1+c.kap*c.x)*u.f+c.kap*u.d) (-c.q)
     else true)
  ⟨h,s,valid⟩

def slide (c : Param) : Nat → State
  | 0 => start c
  | n+1 => run c n (slide c n)
def check (c : Param) : Bool :=
  let e := slide c c.stop
  e.ok && tests c c.stop e.s && before (velocity c e.s) 0 &&
    before (c.b*c.b) ((1+1)*c.m*(c.q-pt 5000000))
end SDM.Cert.Direct
end

-- DirectRuns
section
namespace SDM.Cert.Direct
set_option maxRecDepth 200000
set_option maxHeartbeats 10000000
set_option Elab.async false
theorem check7n : check (f7 false) = true := by decide +kernel
theorem check7p : check (f7 true) = true := by decide +kernel
theorem check27n : check (f27 false) = true := by decide +kernel
theorem check27p : check (f27 true) = true := by decide +kernel
end SDM.Cert.Direct
end

-- DirectCoeff
section
/-! Coefficient enclosure tests at the input boxes of FittedSigns.
    The exponent remainder factor for |v| ≤ 0.2 is in [0.8,1.25]. -/
namespace SDM.Cert.Direct
open Grid

def coefficientTest (s : Param) (pos : Bool) (p ell T γ a c d e : Grid) : Bool :=
  let v := if pos then box 0 20000000 else box (-20000000) 0
  let P := (p*c-e)*c/(a*d)
  let t := γ*P
  let h₁ := (γ-1)/(1+1)
  let h₂ := (γ-1)*(γ-pt 200000000)/(pt 600000000)
  let h₃ := h₂*(γ-pt 300000000)/(pt 400000000)
  let r := h₂+v*h₃*box 80000000 125000000
  let y := h₁+v*r
  let H := 1+v*y
  let j := ell*(h₁-t)
  let w := (ell*(r-t*y)-j*t*H)/(1+t*v*H)
  let n : Grid := ⟨(s.n:Int)*S,(s.n:Int)*S,true⟩
  covers s.p p && covers s.ell ell && covers s.dt (T/n) &&
  covers s.j j && covers s.rem w

def coeff7 (pos : Bool) : Bool :=
  coefficientTest (f7 pos) pos
    ⟨784918995330308073804880000000000000000,784918995330308073804890000000000000000,true⟩
    ⟨1641456015073409289927940000000000000000,1641456015073409289927950000000000000000,true⟩
    ⟨114885273556272392600000000000000000000000,114885273556274207200000000000000000000000,true⟩
    (pt 331137000) (pt 369212 / pt 1000000000) (pt 18146000) (pt 1899920000)
    (pt 1008100 / pt 1000000000000)
def coeff27 (pos : Bool) : Bool :=
  coefficientTest (f27 pos) pos
    ⟨317259630428474079717880000000000000000,317259630428474079717890000000000000000,true⟩
    ⟨875290524836669153445780000000000000000,875290524836669153445790000000000000000,true⟩
    ⟨202151784546720900000000000000000000000000,202151784546721800000000000000000000000000,true⟩
    (pt 320000000) (pt 637576 / pt 10000000000) (pt 9000000) (pt 3233330000) (pt 5000)

theorem coeff7n : coeff7 false = true := by decide +kernel
theorem coeff7p : coeff7 true = true := by decide +kernel
theorem coeff27n : coeff27 false = true := by decide +kernel
theorem coeff27p : coeff27 true = true := by decide +kernel

noncomputable section
open Set

def band (pos : Bool) (v : ℝ) : Prop :=
  if pos then v ∈ Icc 0 0.2 else v ∈ Icc (-0.2) 0

structure Inputs (c : Param) (pos : Bool) (p l j T : ℝ) (R : ℝ → ℝ) : Prop where
  hp : Holds c.p p
  hl : Holds c.ell l
  hj : Holds c.j j
  hd : Holds c.dt (T/c.n)
  rem : ∀ v, band pos v → Holds c.rem (R v)

end
end SDM.Cert.Direct
end

-- DirectReal
section
/-! ## Exact real equations enclosed by the peak calculation -/
noncomputable section
open Set SDM.Excursion SDM.Shooting
namespace SDM.Cert.Direct

structure Trace where
  w : ℝ → ℝ
  u : ℝ → ℝ
  r : ℝ → ℝ
  y : ℝ → ℝ
  d : ℝ → ℝ
  f : ℝ → ℝ

def Trace.filter (s : Trace) (x t : ℝ) := s.w t + x*(s.u t + x*s.r t)
def Trace.state (s : Trace) (x t : ℝ) := s.y t + x*(s.d t + x*s.f t)
def Trace.speed (s : Trace) (p t : ℝ) := s.w t - p*s.y t
def Trace.slope (s : Trace) (p t : ℝ) := s.u t - s.w t * s.y t - p*s.d t
def Trace.residual (s : Trace) (p x t : ℝ) :=
  s.r t * (1-x*s.y t) - s.filter x t * s.d t - s.u t * s.y t - (p+x*s.filter x t)*s.f t
def Trace.velocity (s : Trace) (p x t : ℝ) :=
  s.speed p t + x*(s.slope p t + x*s.residual p x t)

structure Equations (s : Trace) (p x t a b g : ℝ) : Prop where
  dw : HasDerivAt s.w (a - s.w t) t
  du : HasDerivAt s.u (b - s.u t) t
  dr : HasDerivAt s.r (g - s.r t) t
  dy : HasDerivAt s.y (s.speed p t) t
  dd : HasDerivAt s.d (s.slope p t) t
  df : HasDerivAt s.f (s.residual p x t) t

def Encloses (A : Arc) (s : Trace) (t : ℝ) : Prop :=
  Grid.Holds A.w (s.w t) ∧ Grid.Holds A.u (s.u t) ∧ Grid.Holds A.r (s.r t) ∧
  Grid.Holds A.y (s.y t) ∧ Grid.Holds A.d (s.d t) ∧ Grid.Holds A.f (s.f t)

def Trace.same (h s : Trace) (T : ℝ) : Prop :=
  s.w 0 = h.w T ∧ s.u 0 = h.u T ∧ s.r 0 = h.r T ∧ s.y 0 = h.y T ∧
  s.d 0 = h.d T ∧ s.f 0 = h.f T

def Trace.a (h : Trace) (l t : ℝ) := l * (-h.y t)
def Trace.b (h : Trace) (l j t : ℝ) := l * (-h.d t) + j * (-h.y t) * (-h.y t)
def Trace.g (h : Trace) (l j x : ℝ) (R : ℝ → ℝ) (t : ℝ) :=
  let z := -h.state x t
  l * (-h.f t) + j * (z + -h.y t) * (-h.d t + x * -h.f t) + z*z*z*R (x*z)

structure PairData (p l j T x : ℝ) (J R : ℝ → ℝ) (h s : Trace) : Prop where
  init : h.w 0 = -p ∧ h.u 0 = p ∧ h.r 0 = -p/(1+x) ∧
    h.y 0 = -1 ∧ h.d 0 = 0 ∧ h.f 0 = 0
  match0 : h.same s T
  eqH : ∀ t, Equations h p x t l j (R x)
  eqS : ∀ t, Equations s p x t (h.a l t) (h.b l j t) (h.g l j x R t)
  linear : s.y = slideX p l T ∧ s.w = slideW p l T
  hold : ProfileHold p T x (source J x) (h.state x) (h.filter x)
  slide : ∀ b : ℝ, ProfileSlide p T x b (source J x) (h.state x) (h.filter x)
    (s.state x) (s.filter x)

def Expands (J R : ℝ → ℝ) (l j : ℝ) : Prop :=
  ∀ v, J v = v * (l + v * (j + v * R v))

end SDM.Cert.Direct
end
end

-- DirectMarks
section
/-! ## The sign and remainder tests used to eliminate the peak time -/
noncomputable section
open Set SDM.Excursion SDM.Shooting
namespace SDM.Cert.Direct

def atCell (c : Param) (T : ℝ) (i : ℕ) := i * (T / c.n)

structure Marks (c : Param) (h s : Trace) (p l T x m b q : ℝ) : Prop where
  holdPos : 0 < h.state x T
  holdNeg : h.state x (atCell c T c.stop) < 0
  early : 0 < s.velocity p x (atCell c T c.lo)
  late : s.velocity p x (atCell c T c.stop) < 0
  early0 : 0 < s.speed p (atCell c T c.lo0)
  late0 : s.speed p (atCell c T c.hi0) < 0
  coversK : ∀ t ∈ Icc (atCell c T c.lo0) (atCell c T c.hi0),
    Grid.Holds c.kap (-s.d t)
  bounds : ∀ t ∈ Icc (atCell c T c.lo) (atCell c T c.stop), ∀ κ,
    Grid.Holds c.kap κ →
    m ≤ s.w t - h.a l t + p*s.speed p t ∧
    |s.slope p t + κ*s.speed p t| ≤ b ∧
    (1+κ*x)*s.f t + κ*s.d t ≤ -q
  gap : b*b < 2*m*(q-0.05)

structure Geometry (c : Param) (m b q : ℝ) : Prop where
  idx : 0 < c.lo ∧ c.lo ≤ c.lo0 ∧ c.lo0 < c.hi0 ∧ c.hi0 ≤ c.stop ∧ c.stop ≤ c.n
  hm : Grid.Holds c.m m
  hb : Grid.Holds c.b b
  hq : Grid.Holds c.q q
  mp : 0 < m
  bp : 0 ≤ b
  bpoint : c.b.lo = c.b.hi
  tilt : ∀ κ, Grid.Holds c.kap κ → |κ| ≤ 1

def Fits (c : Param) (pos : Bool) (x : ℝ) : Prop :=
  Grid.Holds c.x x ∧ (if pos then x ∈ Icc 0 0.18 else x ∈ Icc (-0.18) 0)

end SDM.Cert.Direct
end
end

-- DirectBands
section
/-! ## The signed amplitude bands at the two critical windows -/
noncomputable section
open Set
namespace SDM.Cert.Direct

def Certified (f : Bool → Param) : Prop :=
  ∀ x ∈ Icc (-0.18 : ℝ) 0.18, ∃ (pos : Bool) (m b q : ℝ),
    Geometry (f pos) m b q ∧ Fits (f pos) pos x ∧ check (f pos) = true

theorem certified7 : Certified f7 := by
  intro x hx
  rcases le_total x 0 with hl | hr
  · refine ⟨false,0.016,0.096,0.44,?_,?_,check7n⟩
    · constructor
      all_goals try norm_num [f7,pt,box,Grid.Holds,Grid.S]
      intro κ h h'
      rw [abs_le]
      constructor <;> linarith only [h,h']
    · refine ⟨?_,hx.1,hl⟩
      norm_num [Grid.Holds, Grid.S, f7, box]
      constructor <;> linarith only [hx.1,hl]
  · refine ⟨true,0.018,0.101,0.40,?_,?_,check7p⟩
    · constructor
      all_goals try norm_num [f7,pt,box,Grid.Holds,Grid.S]
      intro κ h h'
      rw [abs_le]
      constructor <;> linarith only [h,h']
    · refine ⟨?_,hr,hx.2⟩
      norm_num [Grid.Holds, Grid.S, f7, box]
      constructor <;> linarith only [hr,hx.2]

theorem certified27 : Certified f27 := by
  intro x hx
  rcases le_total x 0 with hl | hr
  · refine ⟨false,0.0052,0.097,0.99,?_,?_,check27n⟩
    · constructor
      all_goals try norm_num [f27,pt,box,Grid.Holds,Grid.S]
      intro κ h h'
      rw [abs_le]
      constructor <;> linarith only [h,h']
    · refine ⟨?_,hx.1,hl⟩
      norm_num [Grid.Holds, Grid.S, f27, box]
      constructor <;> linarith only [hx.1,hl]
  · refine ⟨true,0.0063,0.100,1.14,?_,?_,check27p⟩
    · constructor
      all_goals try norm_num [f27,pt,box,Grid.Holds,Grid.S]
      intro κ h h'
      rw [abs_le]
      constructor <;> linarith only [h,h']
    · refine ⟨?_,hr,hx.2⟩
      norm_num [Grid.Holds, Grid.S, f27, box]
      constructor <;> linarith only [hr,hx.2]

end SDM.Cert.Direct
end
end

-- DirectFitTaylor
section
/-! ## Exact Hill numerator expansion by four applications of Rolle’s theorem -/

namespace SDM.Cert.Direct
open Set

private theorem repeated {f g : ℝ → ℝ} (df : ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt f (g t) t)
    (zero : f 0 = 0) (endpt : ∃ t ∈ Ioc (0:ℝ) 1, f t = 0) :
    ∃ t ∈ Ioc (0:ℝ) 1, g t = 0 := by
  obtain ⟨t,ht,e⟩ := endpt
  obtain ⟨z,hz,he⟩ := exists_hasDerivAt_eq_slope f g ht.1
    (fun u hu => (df u ⟨hu.1,hu.2.trans ht.2⟩).continuousAt.continuousWithinAt)
    (fun u hu => df u ⟨hu.1.le,hu.2.le.trans ht.2⟩)
  exact ⟨z,⟨hz.1,hz.2.le.trans ht.2⟩,by rw [he,e,zero,sub_zero,zero_div]⟩

set_option maxHeartbeats 1200000 in
theorem hill_taylor (x γ : ℝ) (hx : x ∈ Icc (-1/5:ℝ) (1/5)) (hg : γ ∈ Icc (3:ℝ) 4) :
    ∃ ξ ∈ Icc (4/5:ℝ) (5/4), (1+x)^γ =
    1+γ*x*(1+x*((γ-1)/2+x*((γ-1)*(γ-2)/6+x*((γ-1)*(γ-2)/6)*((γ-3)/4)*ξ))) := by
  have bounds (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) : 1+x*t ∈ Icc (4/5:ℝ) (6/5) := by
    constructor
    · linarith only [ht.2,mul_le_mul_of_nonneg_right hx.1 ht.1]
    · linarith only [ht.2,mul_le_mul_of_nonneg_right hx.2 ht.1]
  let h (α t : ℝ) := (1+x*t)^α
  have dh (α t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) :
      HasDerivAt (h α) (α*h (α-1) t*x) t := by
    have hn : 0 < 1+x*t := by linarith only [(bounds t ht).1]
    exact (((hasDerivAt_id' t).const_mul x).const_add 1).rpow_const (Or.inl hn.ne')
      |>.congr_deriv (by dsimp [h]; ring)
  let a := γ*x
  let b := a*(γ-1)*x
  let c := b*(γ-2)*x
  let d := c*(γ-3)*x
  let r := (1+x)^γ - (1+a+b/2+c/6)
  let f (t : ℝ) := h γ t - (1+a*t+b/2*t^2+c/6*t^3+r*t^4)
  let g (t : ℝ) := a*h (γ-1) t - (a+b*t+c/2*t^2+4*r*t^3)
  let k (t : ℝ) := b*h (γ-2) t - (b+c*t+12*r*t^2)
  let j (t : ℝ) := c*h (γ-3) t - (c+24*r*t)
  let l (t : ℝ) := d*h (γ-4) t - 24*r
  have df : ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt f (g t) t := by
    intro t ht
    have u := hasDerivAt_id' t
    have v := (((((u.const_mul a).const_add 1).add ((u.pow 2).const_mul (b/2))).add
      ((u.pow 3).const_mul (c/6))).add ((u.pow 4).const_mul r))
    exact ((dh γ t ht).sub v).congr_deriv (by dsimp [g,a]; ring)
  have dg : ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt g (k t) t := by
    intro t ht
    have u := hasDerivAt_id' t
    have v := ((((u.const_mul b).const_add a).add ((u.pow 2).const_mul (c/2))).add ((u.pow 3).const_mul (4*r)))
    exact (((dh (γ-1) t ht).const_mul a).sub v).congr_deriv (by dsimp [k,b]; rw [show γ-1-1 = γ-2 by ring]; ring)
  have dk : ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt k (j t) t := by
    intro t ht
    have u := hasDerivAt_id' t
    have v := ((u.const_mul c).const_add b).add ((u.pow 2).const_mul (12*r))
    exact (((dh (γ-2) t ht).const_mul b).sub v).congr_deriv (by dsimp [j,c]; rw [show γ-2-1 = γ-3 by ring]; ring)
  have dj : ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt j (l t) t := by
    intro t ht
    have v := ((hasDerivAt_id' t).const_mul (24*r)).const_add c
    exact (((dh (γ-3) t ht).const_mul c).sub v).congr_deriv (by dsimp [l,d]; rw [show γ-3-1 = γ-4 by ring]; ring)
  have h1 := repeated df (by simp [f,h]) ⟨1,⟨by norm_num,le_rfl⟩,by simp [f,h,r]⟩
  have h2 := repeated dg (by simp [g,h]) h1
  have h3 := repeated dk (by simp [k,h]) h2
  obtain ⟨t,ht,he⟩ := repeated dj (by simp [j,h]) h3
  refine ⟨h (γ-4) t,?_,?_⟩
  · dsimp [h]
    have bd := bounds t ⟨ht.1.le,ht.2⟩
    have hp : 0 < 1+x*t := by linarith only [bd.1]
    rcases le_total (1+x*t) 1 with hsmall|hbig
    · constructor
      · have r0 := Real.rpow_le_rpow_of_exponent_ge hp hsmall (show γ-4 ≤ 0 by linarith only [hg.2])
        rw [Real.rpow_zero] at r0
        linarith
      · have r1 := Real.rpow_le_rpow_of_exponent_ge hp hsmall (show -1 ≤ γ-4 by linarith only [hg.1])
        rw [Real.rpow_neg_one] at r1
        exact r1.trans ((inv_le_iff_one_le_mul₀ hp).mpr (by linarith only [bd.1]))
    · constructor
      · have r1 := Real.rpow_le_rpow_of_exponent_le hbig (show -1 ≤ γ-4 by linarith only [hg.1])
        rw [Real.rpow_neg_one] at r1
        rw [← one_div] at r1
        exact le_trans ((le_div_iff₀ hp).mpr (by linarith only [bd.2])) r1
      · have r0 := Real.rpow_le_rpow_of_exponent_le hbig (show γ-4 ≤ 0 by linarith only [hg.2])
        rw [Real.rpow_zero] at r0
        linarith
  · dsimp [l,r,d,c,b,a] at he
    linarith only [he]
end SDM.Cert.Direct
end

-- HillTaylor
section
/-!
## Polynomial bounds for the Hill exponent

For a real exponent between three and four, the cubic Taylor polynomial
gives a lower bound to the left of one, and the quartic gives an upper
bound to the right. The mean value theorem is applied on a closed segment
with derivatives required only in its interior.
-/

noncomputable section
open Set
namespace SDM.Excursion

private def p₀ (_ : ℝ) := (1 : ℝ)
private def p₁ (g x : ℝ) := 1 + g * x
private def p₂ (g x : ℝ) := p₁ g x + g * (g-1) / 2 * x^2
private def p₃ (g x : ℝ) := p₂ g x + g * (g-1) * (g-2) / 6 * x^3
private def p₄ (g x : ℝ) := p₃ g x + g * (g-1) * (g-2) * (g-3) / 24 * x^4

private def TaylorStep (g : ℝ) (P Q : ℝ → ℝ) : Prop :=
  P 0 = 1 ∧ ∀ x, HasDerivAt P (g * Q x) x

private theorem step₁ (g : ℝ) : TaylorStep g (p₁ g) p₀ := by
  refine ⟨by simp [p₁], fun x => ?_⟩
  exact (((hasDerivAt_id' x).const_mul g).const_add 1)

private theorem step₂ (g : ℝ) : TaylorStep g (p₂ g) (p₁ (g-1)) := by
  refine ⟨by simp [p₂, p₁], fun x => ?_⟩
  refine (((step₁ g).2 x).fun_add (((hasDerivAt_id' x).fun_pow 2).const_mul
    (g * (g-1) / 2))).congr_deriv ?_
  norm_num [p₀, p₁]
  ring

private theorem step₃ (g : ℝ) : TaylorStep g (p₃ g) (p₂ (g-1)) := by
  refine ⟨by simp [p₃, p₂, p₁], fun x => ?_⟩
  refine (((step₂ g).2 x).fun_add (((hasDerivAt_id' x).fun_pow 3).const_mul
    (g * (g-1) * (g-2) / 6))).congr_deriv ?_
  norm_num [p₁, p₂]
  ring

private theorem step₄ (g : ℝ) : TaylorStep g (p₄ g) (p₃ (g-1)) := by
  refine ⟨by simp [p₄, p₃, p₂, p₁], fun x => ?_⟩
  refine (((step₃ g).2 x).fun_add (((hasDerivAt_id' x).fun_pow 4).const_mul
    (g * (g-1) * (g-2) * (g-3) / 24))).congr_deriv ?_
  norm_num [p₁, p₂, p₃]
  ring

/-- One mean value step lowers the order of the Taylor remainder. -/
private theorem TaylorStep.remainder {g v : ℝ} {P Q : ℝ → ℝ} (h : TaylorStep g P Q)
    (hg : 0 < g) (hv : -1 ≤ v) :
    ∃ x ∈ uIcc 0 v, (1+v)^g - P v = (v*g) * ((1+x)^(g-1) - Q x) := by
  let F (t : ℝ) := (1 + t*v)^g - P (t*v)
  let D (t : ℝ) := (v*g) * ((1 + t*v)^(g-1) - Q (t*v))
  have cp : Continuous P := continuous_iff_continuousAt.mpr fun x => (h.2 x).continuousAt
  have cf : Continuous F :=
    ((continuous_const.add (continuous_id.mul continuous_const)).rpow_const
      (fun _ => Or.inr hg.le)).sub (cp.comp (continuous_id.mul continuous_const))
  have hd (t : ℝ) (ht : t ∈ Ioo 0 1) : HasDerivAt F (D t) t := by
    have ht' : 0 < 1 + t*v := by
      linarith only [ht.2, mul_le_mul_of_nonneg_left hv ht.1.le]
    have hm : HasDerivAt (fun u => u*v) v t := by simpa using (hasDerivAt_id' t).mul_const v
    refine (((hm.const_add 1).rpow_const (p := g) (Or.inl ht'.ne')).fun_sub
      ((h.2 (t*v)).comp t hm)).congr_deriv ?_
    dsimp [D]
    ring
  obtain ⟨t, ht, he⟩ := exists_hasDerivAt_eq_slope F D zero_lt_one cf.continuousOn hd
  refine ⟨t*v, ?_, ?_⟩
  · rcases le_total 0 v with h0|h0
    · rw [uIcc_of_le h0]
      exact ⟨mul_nonneg ht.1.le h0, mul_le_of_le_one_left h0 ht.2.le⟩
    · rw [uIcc_of_ge h0]
      exact ⟨by simpa using mul_le_mul_of_nonpos_right ht.2.le h0,
        mul_nonpos_of_nonneg_of_nonpos ht.1.le h0⟩
  · simpa [F, D, h.1] using he.symm

private theorem TaylorStep.left {g v : ℝ} {P Q : ℝ → ℝ} (h : TaylorStep g P Q)
    (hg : 0 < g) (hv : v ∈ Icc (-1) 0) :
    ∃ x ∈ Icc (-1) 0, (1+v)^g - P v = (v*g) * ((1+x)^(g-1) - Q x) := by
  obtain ⟨x, hx, he⟩ := h.remainder hg hv.1
  rw [uIcc_of_ge hv.2] at hx
  exact ⟨x, ⟨hv.1.trans hx.1, hx.2⟩, he⟩

private theorem TaylorStep.right {g v : ℝ} {P Q : ℝ → ℝ} (h : TaylorStep g P Q)
    (hg : 0 < g) (hv : 0 ≤ v) :
    ∃ x ≥ 0, (1+v)^g - P v = (v*g) * ((1+x)^(g-1) - Q x) := by
  obtain ⟨x, hx, he⟩ := h.remainder hg ((by norm_num : (-1 : ℝ) ≤ 0).trans hv)
  rw [uIcc_of_le hv] at hx
  exact ⟨x, hx.1, he⟩

/-- The downward excursion is at most one and at most the cubic bound. -/
theorem pow_below {g v : ℝ} (h3 : 3 < g) (h4 : g < 4) (hv : 0 ≤ v) (hv1 : v ≤ 1) :
    1 - (1-v)^g ≤ min 1 (v * (g - v * (g*(g-1)/2 - v * (g*(g-1)*(g-2)/6)))) := by
  refine le_min (sub_le_self _ (Real.rpow_nonneg (sub_nonneg.mpr hv1) _)) ?_
  have hγ : g ∈ Ioo 3 4 := ⟨h3, h4⟩
  have hg : 0 < g := (by norm_num : (0 : ℝ) < 3).trans hγ.1
  have hg₁ : 0 < g-1 := by linarith only [h3]
  have hg₂ : 0 < g-1-1 := by linarith only [h3]
  have hv' : -v ∈ Icc (-1) 0 := ⟨neg_le_neg hv1, neg_nonpos.mpr hv⟩
  obtain ⟨x, hx, ex⟩ := (step₃ g).left hg hv'
  obtain ⟨y, hy, ey⟩ := (step₂ (g-1)).left hg₁ hx
  obtain ⟨z, hz, ez⟩ := (step₁ (g-1-1)).left hg₂ hy
  have hrem : 0 ≤ (1 + -v)^g - p₃ g (-v) := by
    rw [ex, ey, ez]
    have hz' : (1+z)^(g-1-1-1) ≤ 1 := Real.rpow_le_one (by linarith only [hz.1])
      (by linarith only [hz.2]) (by linarith only [h3])
    exact mul_nonneg_of_nonpos_of_nonpos (mul_nonpos_of_nonpos_of_nonneg hv'.2 hg.le)
      (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg hx.2 hg₁.le)
        (mul_nonneg_of_nonpos_of_nonpos (mul_nonpos_of_nonpos_of_nonneg hy.2 hg₂.le)
          (sub_nonpos.mpr hz')))
  rw [← sub_eq_add_neg] at hrem
  unfold p₃ p₂ p₁ at hrem
  linarith only [hrem]

/-- The upward excursion is bounded by the quartic for all nonnegative shifts. -/
theorem pow_above {g v : ℝ} (h3 : 3 < g) (h4 : g < 4) (hv : 0 ≤ v) :
    (1+v)^g - 1 ≤ v * (g + v * (g*(g-1)/2 + v * (g*(g-1)*(g-2)/6 +
      v * (g*(g-1)*(g-2)*(g-3)/24)))) := by
  have hg : 0 < g := by linarith only [h3]
  have hg₁ : 0 < g-1 := by linarith only [h3]
  have hg₂ : 0 < g-1-1 := by linarith only [h3]
  have hg₃ : 0 < g-1-1-1 := by linarith only [h3]
  obtain ⟨x, hx, ex⟩ := (step₄ g).right hg hv
  obtain ⟨y, hy, ey⟩ := (step₃ (g-1)).right hg₁ hx
  obtain ⟨z, hz, ez⟩ := (step₂ (g-1-1)).right hg₂ hy
  obtain ⟨w, hw, ew⟩ := (step₁ (g-1-1-1)).right hg₃ hz
  have hrem : (1+v)^g - p₄ g v ≤ 0 := by
    rw [ex, ey, ez, ew]
    have hw' : (1+w)^(g-1-1-1-1) ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos
      (le_add_of_nonneg_right hw) (by linarith only [h4])
    exact mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hv hg.le)
      (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hx hg₁.le)
        (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hy hg₂.le)
          (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hz hg₃.le) (sub_nonpos.mpr hw'))))
  unfold p₄ p₃ p₂ p₁ at hrem
  linarith only [hrem]

end SDM.Excursion
end
end

-- HillCoarse
section
/-! ## Rational envelopes of the normalized Hill signal

Writing q for the equilibrium Hill response and d for the relative
change of the powered glucose, the signal is proportional to d/(1+q d).
This form lets us replace both d and q by one-sided bounds.
-/

noncomputable section
open Set
namespace SDM.Excursion

def polyUp (g v : ℝ) :=
  min 1 (v * (g - v * (g * (g - 1) / 2 - v * (g * (g - 1) * (g - 2) / 6))))

def polyDown (g v : ℝ) :=
  v * (g + v * (g * (g - 1) / 2 + v * (g * (g - 1) * (g - 2) / 6 +
    v * (g * (g - 1) * (g - 2) * (g - 3) / 24))))

private lemma signal_formula {p : Params} {B x : ℝ} (h : Valid p) (hb : 0 < B)
    (hx : 0 ≤ 1 + x) (hq : p.hill B < 1) :
    signal p B x = p.a * p.d / p.c ^ 2 * p.hill B * (1 - p.hill B) *
      ((1 + x) ^ p.γ - 1) / (1 + p.hill B * ((1 + x) ^ p.γ - 1)) := by
  have hy := Real.rpow_nonneg hx p.γ
  have hd : 0 < 1 + p.hill B * ((1 + x) ^ p.γ - 1) := by
    linarith only [hq, mul_nonneg (AEModel.hill_range h B).1 hy]
  rw [eq_div_iff hd.ne', signal, Params.hill, Params.hill,
    max_eq_left (mul_nonneg hb.le hx), max_eq_left hb.le, Real.mul_rpow hb.le hx]
  have ha := Real.rpow_pos_of_pos h.hα p.γ
  have hB := Real.rpow_pos_of_pos hb p.γ
  have hc := h.hc
  field_simp
  ring

private lemma envelope {A K d u a b : ℝ} (ha : 0 ≤ A) (hk : A ≤ K)
    (hd : 0 ≤ d) (hu : d ≤ u) (hab : b ≤ a) (hp : 0 < 1 + b * u) :
    A * d / (1 + a * d) ≤ K * u / (1 + b * u) := by
  have hp' : 0 < 1 + a * d := by
    rcases le_total 0 b with hb | hb
    · exact add_pos_of_pos_of_nonneg one_pos (mul_nonneg (hb.trans hab) hd)
    · exact hp.trans_le (add_le_add le_rfl ((mul_le_mul_of_nonpos_left hu hb).trans
        (mul_le_mul_of_nonneg_right hab hd)))
  rw [mul_div_assoc, mul_div_assoc]
  refine mul_le_mul hk ?_ (div_nonneg hd hp'.le) (ha.trans hk)
  rw [div_le_div_iff₀ hp' hp]
  linarith only [hu, mul_le_mul_of_nonneg_left hab (mul_nonneg hd (hd.trans hu))]

theorem hill_coarse {p : Params} {B C L P K : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    (h3 : 3 < p.γ) (h4 : p.γ < 4) (hl : 0 ≤ L) (hlp : L ≤ p.hill B)
    (hpp : p.hill B ≤ P) (hp : P < 1)
    (hk : p.a * p.d / p.c ^ 2 * p.hill B * (1 - p.hill B) ≤ K) :
    (∀ v ∈ Icc 0 1, -signal p B (-v) ≤ K * polyUp p.γ v / (1 - P * polyUp p.γ v)) ∧
    (∀ v : ℝ, 0 ≤ v → signal p B v ≤ K * polyDown p.γ v / (1 + L * polyDown p.γ v)) := by
  have hq := hl.trans hlp
  have hq' := hpp.trans_lt hp
  have ha := mul_nonneg
    (mul_nonneg (div_nonneg (mul_nonneg h.ha.le h.hd.le) (sq_nonneg p.c)) hq)
    (sub_nonneg.mpr hq'.le)
  constructor
  · intro v hv
    have hx := sub_nonneg.mpr hv.2
    have hd := sub_nonneg.mpr (Real.rpow_le_one hx (sub_le_self _ hv.1) h.hγ.le)
    have hu : 1 - (1 - v) ^ p.γ ≤ polyUp p.γ v := pow_below h3 h4 hv.1 hv.2
    have hp' : P * polyUp p.γ v < 1 :=
      (mul_le_of_le_one_right (hq.trans hpp) (min_le_left _ _)).trans_lt hp
    have he := envelope ha hk hd hu (neg_le_neg hpp)
      (by rw [neg_mul, ← sub_eq_add_neg]; exact sub_pos.mpr hp')
    rw [signal_formula h eq.hB (by rwa [← sub_eq_add_neg]) hq', ← sub_eq_add_neg,
      ← neg_sub 1 ((1 - v) ^ p.γ), mul_neg, mul_neg, neg_div, neg_neg]
    simpa only [neg_mul, sub_eq_add_neg] using he
  · intro v hv
    have hx := le_add_of_nonneg_right (a := (1 : ℝ)) hv
    have hd := sub_nonneg.mpr (Real.one_le_rpow hx h.hγ.le)
    have hu : (1 + v) ^ p.γ - 1 ≤ polyDown p.γ v := pow_above h3 h4 hv
    rw [signal_formula h eq.hB (zero_le_one.trans hx) hq']
    exact envelope ha hk hd hu hlp (add_pos_of_pos_of_nonneg one_pos (mul_nonneg hl (hd.trans hu)))

end SDM.Excursion
end
end

-- HillFit
section
/-! ## Fitted signal bounds at twelve decimal places

The equilibrium equations recover the Hill response from the damping
coefficient. The remaining prefactor is the normalized slope divided by γ.
-/

noncomputable section
open Set SDM.Cert
namespace SDM.Excursion

variable {p : Params} {B C : ℝ}

private lemma hill_from_bracket (h : Valid p) (eq : Equilibrium p B C)
    {d₀ d₁ s₀ s₁ L P K : ℝ} (hb : damp p B ∈ Icc d₀ d₁ ∧ Cert.slope p B ∈ Icc s₀ s₁)
    (hL : p.e / p.c + p.a * p.d / p.c ^ 2 * L ≤ d₀)
    (hP : d₁ ≤ p.e / p.c + p.a * p.d / p.c ^ 2 * P) (hK : s₁ ≤ K * p.γ) :
    p.hill B ∈ Icc L P ∧ p.a * p.d / p.c ^ 2 * p.hill B * (1 - p.hill B) ≤ K := by
  have hd : damp p B = p.e / p.c + p.a * p.d / p.c ^ 2 * p.hill B := by
    have hB := eq.hB
    have hc := h.hc
    unfold damp
    field_simp
    linear_combination p.c * eq.glucose - p.a * B * eq.insulin
  have hA := div_pos (mul_pos h.ha h.hd) (pow_pos h.hc 2)
  constructor
  · rw [hd] at hb
    exact ⟨le_of_mul_le_mul_left (le_of_add_le_add_left (hL.trans hb.1.1)) hA,
      le_of_mul_le_mul_left (le_of_add_le_add_left (hb.1.2.trans hP)) hA⟩
  · apply le_of_mul_le_mul_right _ h.hγ
    refine le_trans (le_of_eq ?_) (hb.2.2.trans hK)
    unfold Cert.slope
    ring

theorem hill_params7 (eq : Equilibrium fit7 B C) :
    fit7.hill B ∈ Icc 0.368421350739 0.368421350740 ∧
    fit7.a * fit7.d / fit7.c ^ 2 * fit7.hill B * (1 - fit7.hill B) ≤ 0.049570299154 := by
  apply hill_from_bracket valid7 eq (bracket7 eq)
  all_goals norm_num [fit7]

theorem hill_params27 (eq : Equilibrium fit27 B C) :
    fit27.hill B ∈ Icc 0.122474452337 0.122474452338 ∧
    fit27.a * fit27.d / fit27.c ^ 2 * fit27.hill B * (1 - fit27.hill B) ≤ 0.027352828902 := by
  apply hill_from_bracket valid27 eq (bracket27 eq)
  all_goals norm_num [fit27]

theorem hill_fit7 (eq : Equilibrium fit7 B C) :
    (∀ v ∈ Icc 0 1, -signal fit7 B (-v) ≤
      0.049570299154 * polyUp fit7.γ v / (1 - 0.368421350740 * polyUp fit7.γ v)) ∧
    (∀ v : ℝ, 0 ≤ v → signal fit7 B v ≤
      0.049570299154 * polyDown fit7.γ v / (1 + 0.368421350739 * polyDown fit7.γ v)) := by
  obtain ⟨hq, hk⟩ := hill_params7 eq
  exact hill_coarse valid7 eq (by norm_num [fit7]) (by norm_num [fit7])
    (by norm_num) hq.1 hq.2 (by norm_num) hk

theorem hill_fit27 (eq : Equilibrium fit27 B C) :
    (∀ v ∈ Icc 0 1, -signal fit27 B (-v) ≤
      0.027352828902 * polyUp fit27.γ v / (1 - 0.122474452338 * polyUp fit27.γ v)) ∧
    (∀ v : ℝ, 0 ≤ v → signal fit27 B v ≤
      0.027352828902 * polyDown fit27.γ v / (1 + 0.122474452337 * polyDown fit27.γ v)) := by
  obtain ⟨hq, hk⟩ := hill_params27 eq
  exact hill_coarse valid27 eq (by norm_num [fit27]) (by norm_num [fit27])
    (by norm_num) hq.1 hq.2 (by norm_num) hk

end SDM.Excursion
end
end

-- DirectFitExpansion
section
/-! ## Exact expansion of the fitted signal

The remainder is defined by division at every nonzero argument. Only on
the two small sign intervals do we need the Taylor formula to bound it.
At zero we use the same formula with ξ = 1.
-/

noncomputable section
open Set SDM.Excursion
namespace SDM.Cert.Direct

def secondCoeff (l g t : ℝ) := l * ((g - 1) / 2 - t)

def taylorR (l g t x ξ : ℝ) :=
  let h₂ := (g - 1) * (g - 2) / 6
  let h₃ := h₂ * (g - 3) / 4
  let r := h₂ + x * h₃ * ξ
  let y := (g - 1) / 2 + x * r
  let H := 1 + x * y
  (l * (r - t * y) - secondCoeff l g t * t * H) / (1 + t * x * H)

def signalR (p : Params) (B x : ℝ) :=
  let l := Cert.slope p B
  let t := p.γ * p.hill B
  if x = 0 then taylorR l p.γ t 0 1
  else ((signal p B x / x - l) / x - secondCoeff l p.γ t) / x

theorem expands_signal (p : Params) (B : ℝ) :
    Expands (signal p B) (signalR p B) (Cert.slope p B)
      (secondCoeff (Cert.slope p B) p.γ (p.γ * p.hill B)) := by
  intro x
  by_cases hx : x = 0
  · simp [hx, signal]
  simp only [signalR, if_neg hx]
  field_simp
  ring

private theorem quotient_expansion (x l h r t : ℝ)
    (den : 1 + t*x*(1+x*(h+x*r)) ≠ 0) :
    l*(1+x*(h+x*r))/(1+t*x*(1+x*(h+x*r))) =
    l+x*(l*(h-t)+x*((l*(r-t*(h+x*r))-l*(h-t)*t*(1+x*(h+x*r))) /
      (1+t*x*(1+x*(h+x*r))))) := by
  apply (div_eq_iff den).mpr
  rw [add_mul, mul_assoc x _ _, add_mul, mul_assoc x (_ / _) _, div_mul_cancel₀ _ den]
  ring

variable {p : Params} {B x H : ℝ}

/-- The denominator is positive even for a negative displacement. -/
private theorem signal_quotient (h : Valid p) (hb : 0 < B) (hq : p.hill B < 1)
    (hx : 0 ≤ 1 + x) (he : (1 + x) ^ p.γ = 1 + p.γ * x * H) :
    1 + p.γ * p.hill B * x * H ≠ 0 ∧
    signal p B x = x * (Cert.slope p B * H / (1 + p.γ * p.hill B * x * H)) := by
  have hy := Real.rpow_nonneg hx p.γ
  have hd : 0 < 1 + p.γ * p.hill B * x * H := by
    have hh := mul_nonneg (AEModel.hill_range h B).1 hy
    rw [he] at hh
    linarith only [hh, hq]
  refine ⟨hd.ne', ?_⟩
  rw [← mul_div_assoc, eq_div_iff hd.ne', signal, Cert.slope, Params.hill, Params.hill,
    max_eq_left (mul_nonneg hb.le hx), max_eq_left hb.le, Real.mul_rpow hb.le hx]
  have ha := Real.rpow_pos_of_pos h.hα p.γ
  have hB := Real.rpow_pos_of_pos hb p.γ
  have hc := h.hc
  field_simp
  rw [he]
  ring

theorem signalR_spec (h : Valid p) (hb : 0 < B) (hq : p.hill B < 1)
    (hg : p.γ ∈ Icc 3 4) (hx : x ∈ Icc (-1/5) (1/5)) :
    ∃ ξ ∈ Icc (4/5 : ℝ) (5/4),
      signalR p B x = taylorR (Cert.slope p B) p.γ (p.γ * p.hill B) x ξ := by
  by_cases hx0 : x = 0
  · exact ⟨1, by norm_num, by simp [hx0, signalR]⟩
  obtain ⟨ξ, hξ, he⟩ := hill_taylor x p.γ hx hg
  let h₁ := (p.γ - 1) / 2
  let h₂ := (p.γ - 1) * (p.γ - 2) / 6
  let r := h₂ + x * (h₂ * (p.γ - 3) / 4) * ξ
  have he' : (1 + x) ^ p.γ = 1 + p.γ * x * (1 + x * (h₁ + x * r)) := by
    rw [he]
    dsimp [h₁, h₂, r]
    ring
  obtain ⟨hd, hs⟩ := signal_quotient h hb hq (by linarith only [hx.1]) he'
  rw [quotient_expansion x _ h₁ r _ hd] at hs
  have hr := (expands_signal p B x).symm.trans hs
  exact ⟨ξ, hξ, mul_left_cancel₀ hx0 (add_left_cancel
    (mul_left_cancel₀ hx0 (add_left_cancel (mul_left_cancel₀ hx0 hr))))⟩

end SDM.Cert.Direct
end
end

-- DirectFitGrid
section
/-! ## Soundness of the coefficient tests for both signs -/

noncomputable section
open Set SDM.Excursion
namespace SDM.Cert.Direct
open Grid

private theorem checked_cover {a b : Grid} {x : ℝ} (ok : covers a b = true)
    (hx : Holds b x) : Holds a x := by
  simp only [covers, Bool.and_eq_true, decide_eq_true_eq] at ok
  obtain ⟨hl, hr⟩ := hx ok.1.2
  exact fun _ => ⟨(Int.cast_le.mpr ok.2.1).trans hl, hr.trans (Int.cast_le.mpr ok.2.2)⟩

private theorem band_grid {pos : Bool} {v : ℝ} (hv : band pos v) :
    Holds (if pos then box 0 20000000 else box (-20000000) 0) v ∧
    v ∈ Icc (-1/5) (1/5) := by
  cases pos <;> norm_num [band, Holds, box, S, mem_Icc] at hv ⊢ <;>
    constructor <;> constructor <;> linarith only [hv.1, hv.2]

private theorem xi_grid {ξ : ℝ} (hξ : ξ ∈ Icc (4/5 : ℝ) (5/4)) :
    Holds (box 80000000 125000000) ξ := by
  norm_num [Holds, box, S]
  constructor <;> linarith only [hξ.1, hξ.2]

variable {p : Params} {B C T : ℝ}

private theorem response_at_eq (h : Valid p) (eq : Equilibrium p B C) :
    p.hill B = (damp p B * p.c - p.e) * p.c / (p.a * p.d) := by
  have ha := h.ha
  have hc := h.hc
  have hd := h.hd
  have hb := eq.hB
  unfold damp
  field_simp
  linear_combination p.a * B * eq.insulin - p.c * eq.glucose

theorem coefficient_sound (h : Valid p) (eq : Equilibrium p B C) (hq : p.hill B < 1)
    (hg : p.γ ∈ Icc 3 4) {s : Param} {pos : Bool} {P L U G A C' D E : Grid}
    (ok : coefficientTest s pos P L U G A C' D E = true)
    (hp : Holds P (damp p B)) (hl : Holds L (Cert.slope p B)) (hT : Holds U T)
    (hγ : Holds G p.γ) (ha : Holds A p.a) (hc : Holds C' p.c)
    (hd : Holds D p.d) (he : Holds E p.e) :
    Inputs s pos (damp p B) (Cert.slope p B)
      (secondCoeff (Cert.slope p B) p.γ (p.γ * p.hill B)) T (signalR p B) := by
  simp only [coefficientTest, Bool.and_eq_true] at ok
  obtain ⟨⟨⟨⟨cp, cl⟩, cd⟩, cj⟩, cr⟩ := ok
  have hP : Holds ((P * C' - E) * C' / (A * D)) (p.hill B) := by
    rw [response_at_eq h eq]
    exact (((hp.mul hc).sub he).mul hc).div (ha.mul hd)
  have ht := hγ.mul hP
  have two : Holds (1 + 1) 2 := by simpa only [one_add_one_eq_two] using one.add one
  have h₁ := (hγ.sub one).div two
  have hj := hl.mul (h₁.sub ht)
  have hn : Holds ⟨(s.n : ℤ) * S, (s.n : ℤ) * S, true⟩ (s.n : ℝ) := by simp [Holds]
  refine ⟨checked_cover cp hp, checked_cover cl hl, checked_cover cj hj,
    checked_cover cd (hT.div hn), ?_⟩
  intro v hv
  obtain ⟨hv', hx⟩ := band_grid hv
  obtain ⟨ξ, hξ, hr⟩ := signalR_spec h eq.hB hq hg hx
  have h2 : Holds (pt 200000000) 2 := by norm_num [Holds, pt, box, S]
  have h3 : Holds (pt 300000000) 3 := by norm_num [Holds, pt, box, S]
  have h4 : Holds (pt 400000000) 4 := by norm_num [Holds, pt, box, S]
  have h6 : Holds (pt 600000000) 6 := by norm_num [Holds, pt, box, S]
  have h₂ := ((hγ.sub one).mul (hγ.sub h2)).div h6
  have h₃ := (h₂.mul (hγ.sub h3)).div h4
  have r := h₂.add ((hv'.mul h₃).mul (xi_grid hξ))
  have y := h₁.add (hv'.mul r)
  have H := one.add (hv'.mul y)
  rw [hr]
  exact checked_cover cr (((hl.mul (r.sub (ht.mul y))).sub ((hj.mul ht).mul H)).div
    (one.add ((ht.mul hv').mul H)))

end SDM.Cert.Direct
end
end

-- DirectFit
section
/-! ## Coefficients on the two fitted critical time intervals

The quadratic coefficient and the remainder are chosen before the sign.
The same expansion therefore applies on both sides of zero.
-/

noncomputable section
open Set SDM.Excursion
namespace SDM.Cert.Direct
open Grid

private theorem point_value (z : ℤ) : Holds (pt z) ((z : ℝ) / 10^8) := by
  norm_num [Holds, pt, box, S]
  constructor <;> linarith

private theorem divided_points {z w : ℤ} {x : ℝ}
    (hx : x = ((z : ℝ) / 10^8) / ((w : ℝ) / 10^8)) : Holds (pt z / pt w) x := by
  rw [hx]
  exact (point_value z).div (point_value w)

theorem inputs7 {B C T : ℝ} (eq : Equilibrium fit7 B C)
    (hT : T ∈ Icc (63.311624355931 * fit7.c) (63.311624355932 * fit7.c)) :
    ∃ (j : ℝ) (R : ℝ → ℝ), Expands (signal fit7 B) R (Cert.slope fit7 B) j ∧
      ∀ pos : Bool, Inputs (f7 pos) pos (damp fit7 B) (Cert.slope fit7 B) j T R := by
  refine ⟨_, _, expands_signal fit7 B, ?_⟩
  intro pos
  have ok : coeff7 pos = true := by cases pos; exact coeff7n; exact coeff7p
  unfold coeff7 at ok
  have hq : fit7.hill B < 1 := (hill_params7 eq).1.2.trans_lt (by norm_num)
  obtain ⟨⟨pl, pu⟩, ⟨ll, lu⟩⟩ := bracket7 eq
  refine coefficient_sound valid7 eq hq (by norm_num [fit7]) ok ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · norm_num [Holds, S]
    constructor <;> linarith only [pl, pu]
  · norm_num [Holds, S]
    constructor <;> linarith only [ll, lu]
  · norm_num [Holds, S, fit7] at hT ⊢
    constructor <;> linarith only [hT.1, hT.2]
  · norm_num [Holds, pt, box, S, fit7]
  · exact divided_points (by norm_num [fit7])
  · norm_num [Holds, pt, box, S, fit7]
  · norm_num [Holds, pt, box, S, fit7]
  · exact divided_points (by norm_num [fit7])

theorem inputs27 {B C T : ℝ} (eq : Equilibrium fit27 B C)
    (hT : T ∈ Icc (224.613093940801 * fit27.c) (224.613093940802 * fit27.c)) :
    ∃ (j : ℝ) (R : ℝ → ℝ), Expands (signal fit27 B) R (Cert.slope fit27 B) j ∧
      ∀ pos : Bool, Inputs (f27 pos) pos (damp fit27 B) (Cert.slope fit27 B) j T R := by
  refine ⟨_, _, expands_signal fit27 B, ?_⟩
  intro pos
  have ok : coeff27 pos = true := by cases pos; exact coeff27n; exact coeff27p
  unfold coeff27 at ok
  have hq : fit27.hill B < 1 := (hill_params27 eq).1.2.trans_lt (by norm_num)
  obtain ⟨⟨pl, pu⟩, ⟨ll, lu⟩⟩ := bracket27 eq
  refine coefficient_sound valid27 eq hq (by norm_num [fit27]) ok ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · norm_num [Holds, S]
    constructor <;> linarith only [pl, pu]
  · norm_num [Holds, S]
    constructor <;> linarith only [ll, lu]
  · norm_num [Holds, S, fit27] at hT ⊢
    constructor <;> linarith only [hT.1, hT.2]
  · norm_num [Holds, pt, box, S, fit27]
  · exact divided_points (by norm_num [fit27])
  all_goals norm_num [Holds, pt, box, S, fit27]

end SDM.Cert.Direct
end
end

-- DirectTrack
section
noncomputable section
open Set
namespace SDM.Cert.Direct

def Located (c : Param) (T : ℝ) (h s : Trace) (i : ℕ) (o : State) : Prop :=
  Encloses o.h h (atCell c T i) ∧ Encloses o.s s (atCell c T i)

def VelSigns (c : Param) (T p x : ℝ) (s : Trace) (i : ℕ) : Prop :=
  (i = c.lo → 0 < s.velocity p x (atCell c T i)) ∧
  (i = c.lo0 → 0 < s.speed p (atCell c T i)) ∧
  (i = c.hi0 → s.speed p (atCell c T i) < 0)

def CellData (c : Param) (h s : Trace) (p l T x m b q : ℝ) (i : ℕ) : Prop :=
  ∀ t ∈ Icc (atCell c T i) (atCell c T (i+1)),
    h.state x t < 0 ∧
    (c.lo0 ≤ i → i < c.hi0 → Grid.Holds c.kap (-s.d t)) ∧
    (c.lo ≤ i → ∀ κ, Grid.Holds c.kap κ →
      m ≤ s.w t - h.a l t + p*s.speed p t ∧
      |s.slope p t + κ*s.speed p t| ≤ b ∧
      (1+κ*x)*s.f t + κ*s.d t ≤ -q)

end SDM.Cert.Direct
end
end

-- ScalarStep
section
/-!
# A scalar interval step for a damped equation

For u' = g − k u on a cell [0,h], compare u − c to a polynomial times
a bound for g − k c. The two polynomials satisfy opposite differential
inequalities for every allowed damping coefficient. This avoids any
continuity assumption on k or g and allows either sign of the residual.

`ScalarStep.step` gives the endpoint interval and the hull on the whole
cell in real arithmetic. `ScalarStep.lower` and `ScalarStep.upper` also
accept bounds weakened by outward rounding.
-/

noncomputable section
open Set
namespace SDM.Excursion

/-- The equation and coefficient bounds are needed only inside the cell. -/
structure ScalarStep (h l K : ℝ) (u k g : ℝ → ℝ) : Prop where
  width : 0 ≤ h
  nonneg : 0 ≤ l
  ordered : l ≤ K
  small : h * K < 1
  cont : ContinuousOn u (Icc 0 h)
  damping : ∀ t ∈ Ioo 0 h, k t ∈ Icc l K
  equation : ∀ t ∈ Ioo 0 h, HasDerivAt u (g t - k t * u t) t

namespace ScalarStep

/-- Lower gain at elapsed time t. -/
def gainLo (K t : ℝ) : ℝ := t - K * t ^ 2 / 2

/-- Upper gain at elapsed time t. -/
def gainHi (l K t : ℝ) : ℝ := t - l * t ^ 2 / 2 + K ^ 2 * t ^ 3 / 6

private theorem gainLo_deriv (K t : ℝ) :
    HasDerivAt (gainLo K) (1 - K * t) t := by
  refine ((hasDerivAt_id' t).fun_sub
    ((((hasDerivAt_id' t).pow 2).const_mul K).div_const 2)).congr_deriv ?_
  ring

private theorem gainHi_deriv (l K t : ℝ) :
    HasDerivAt (gainHi l K) (1 - l * t + K ^ 2 * t ^ 2 / 2) t := by
  refine ((gainLo_deriv l t).fun_add
    ((((hasDerivAt_id' t).pow 3).const_mul (K ^ 2)).div_const 6)).congr_deriv ?_
  ring

variable {h l K : ℝ} {u k g : ℝ → ℝ} (s : ScalarStep h l K u k g)
include s

theorem gain_bounds {t : ℝ} (ht : t ∈ Icc 0 h) :
    0 ≤ gainLo K t ∧ gainLo K t ≤ gainHi l K t := by
  have hk := s.nonneg.trans s.ordered
  have htK := (mul_le_mul_of_nonneg_right ht.2 hk).trans s.small.le
  unfold gainLo gainHi
  constructor
  · linarith only [ht.1, mul_le_mul_of_nonneg_right htK ht.1]
  · linarith only [mul_le_mul_of_nonneg_right s.ordered (sq_nonneg t),
      mul_nonneg (sq_nonneg K) (pow_nonneg ht.1 3)]

private theorem gainHi_mono : MonotoneOn (gainHi l K) (Icc 0 h) := by
  refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
    (continuous_iff_continuousAt.mpr (fun t => (gainHi_deriv l K t).continuousAt)).continuousOn
    (fun t _ => (gainHi_deriv l K t).hasDerivWithinAt) ?_
  rw [interior_Icc]
  intro t ht
  have hlt := mul_le_mul s.ordered ht.2.le ht.1.le (s.nonneg.trans s.ordered)
  linarith only [hlt, s.small, mul_nonneg (sq_nonneg K) (sq_nonneg t)]

/-- A lower barrier for the displacement. On a putative interval of
failure, the difference has nonnegative derivative after the last contact. -/
private theorem barrier {c r : ℝ} (hc : c ≤ u 0)
    (hr : ∀ t ∈ Ioo 0 h, r ≤ g t - k t * c)
    (v w : ℝ → ℝ) (hz : v 0 = 0) (hd : ∀ t, HasDerivAt v (w t) t)
    (hv : ∀ t ∈ Ioo 0 h, (w t + k t * v t) * r ≤ r)
    (t : ℝ) (ht : t ∈ Icc 0 h) : v t * r ≤ u t - c := by
  let D (x : ℝ) := u x - c - v x * r
  have cv : Continuous v := continuous_iff_continuousAt.mpr fun x => (hd x).continuousAt
  have cd : ContinuousOn D (Icc 0 t) :=
    ((s.cont.sub continuousOn_const).sub (cv.continuousOn.mul continuousOn_const)).mono
      (Icc_subset_Icc le_rfl ht.2)
  let A := Icc 0 t ∩ D ⁻¹' Ici 0
  have ha : IsCompact A := isCompact_Icc.of_isClosed_subset
    (cd.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici) inter_subset_left
  have h0 : 0 ∈ A := ⟨⟨le_rfl, ht.1⟩, show 0 ≤ D 0 by simpa [D, hz] using sub_nonneg.mpr hc⟩
  obtain ⟨a, hmem, hmax⟩ := ha.exists_isMaxOn ⟨0, h0⟩ continuousOn_id
  have hDa : 0 ≤ D a := hmem.2
  apply sub_nonneg.mp
  change 0 ≤ D t
  rcases hmem.1.2.eq_or_lt with he | hat
  · exact he ▸ hDa
  have hx (x : ℝ) (hax : x ∈ Ioo a t) : x ∈ Ioo 0 h :=
    ⟨hmem.1.1.trans_lt hax.1, hax.2.trans_le ht.2⟩
  obtain ⟨x, hax, he⟩ := exists_hasDerivAt_eq_slope D
    (fun x => g x - k x * u x - w x * r) hat
    (cd.mono (Icc_subset_Icc hmem.1.1 le_rfl))
    (fun x hx' => ((s.equation x (hx x hx')).sub_const c).fun_sub ((hd x).mul_const r))
  have hneg : D x ≤ 0 := by
    by_contra! hp
    exact hax.1.not_ge (hmax (show x ∈ A from ⟨⟨(hx x hax).1.le, hax.2.le⟩, hp.le⟩))
  have hxh := hx x hax
  have hprod := mul_nonpos_of_nonneg_of_nonpos
    (s.nonneg.trans (s.damping x hxh).1) hneg
  unfold D at hprod
  have ds : 0 ≤ g x - k x * u x - w x * r := by
    linarith only [hprod, hr x hxh, hv x hxh]
  rw [he] at ds
  rw [le_div_iff₀ (sub_pos.mpr hat), zero_mul, sub_nonneg] at ds
  exact hDa.trans ds

/-- A lower initial endpoint c and a lower residual bound r. Testing
both gain endpoints works even when the residual changes sign. -/
theorem lower {c r L : ℝ} (hc : c ≤ u 0)
    (hr : ∀ t ∈ Ioo 0 h, r ≤ g t - k t * c)
    (hL : L ≤ gainLo K h * r) (hU : L ≤ gainHi l K h * r) :
    L ≤ u h - c ∧ ∀ t ∈ Icc 0 h, min 0 L ≤ u t - c := by
  have hh : h ∈ Icc 0 h := ⟨s.width, le_rfl⟩
  rcases le_total 0 r with hp | hn
  · have hb := s.barrier hc hr (gainLo K) _ (by simp [gainLo]) (gainLo_deriv K)
      (by
        intro t ht
        have hk := s.damping t ht
        apply (mul_le_mul_of_nonneg_right _ hp).trans_eq (one_mul r)
        unfold gainLo
        linarith only [mul_le_mul_of_nonneg_right hk.2 ht.1.le,
          mul_nonneg (mul_nonneg (s.nonneg.trans hk.1) (s.nonneg.trans s.ordered)) (sq_nonneg t)])
    refine ⟨hL.trans (hb h hh), fun t ht => ?_⟩
    exact (min_le_left _ _).trans ((mul_nonneg (s.gain_bounds ht).1 hp).trans (hb t ht))
  · have hb := s.barrier hc hr (gainHi l K) _ (by simp [gainHi]) (gainHi_deriv l K)
      (by
        intro t ht
        have hk := s.damping t ht
        apply (mul_le_mul_of_nonpos_right _ hn).trans_eq (one_mul r)
        unfold gainHi
        have hkK := mul_le_mul hk.2 s.ordered s.nonneg (s.nonneg.trans s.ordered)
        linarith only [mul_le_mul_of_nonneg_right hk.1 ht.1.le,
          mul_le_mul_of_nonneg_right hkK (sq_nonneg t),
          mul_nonneg (mul_nonneg (s.nonneg.trans hk.1) (sq_nonneg K)) (pow_nonneg ht.1.le 3)])
    refine ⟨hU.trans (hb h hh), fun t ht => ?_⟩
    exact (min_le_right _ _).trans (hU.trans
      ((mul_le_mul_of_nonpos_right (s.gainHi_mono ht hh ht.2) hn).trans (hb t ht)))

/-- Upper bound by applying the lower comparison to −u. -/
theorem upper {c r R : ℝ} (hc : u 0 ≤ c)
    (hr : ∀ t ∈ Ioo 0 h, g t - k t * c ≤ r)
    (hL : gainLo K h * r ≤ R) (hU : gainHi l K h * r ≤ R) :
    u h - c ≤ R ∧ ∀ t ∈ Icc 0 h, u t - c ≤ max 0 R := by
  have sn : ScalarStep h l K (fun t => -u t) k (fun t => -g t) := by
    refine ⟨s.width, s.nonneg, s.ordered, s.small, s.cont.neg, s.damping, fun t ht => ?_⟩
    exact (s.equation t ht).neg.congr_deriv (by ring)
  have hn := sn.lower (r := -r) (L := -R) (neg_le_neg hc)
    (fun t ht => by linarith only [hr t ht])
    (by rw [mul_neg]; exact neg_le_neg hL) (by rw [mul_neg]; exact neg_le_neg hU)
  have he : min 0 (-R) = -(max 0 R) := by simpa only [neg_zero] using min_neg_neg (0 : ℝ) R
  rw [he] at hn
  exact ⟨by linarith only [hn.1], fun t ht => by linarith only [hn.2 t ht]⟩

/-- Enclose both the right endpoint and every value in the cell.
The residuals use the lower and upper initial endpoints separately. -/
theorem step {a b p q : ℝ} (hu : u 0 ∈ Icc a b)
    (hg : ∀ t ∈ Ioo 0 h, g t ∈ Icc p q) :
    let r := p - max (l * a) (K * a)
    let z := q - min (l * b) (K * b)
    let L := min (gainLo K h * r) (gainHi l K h * r)
    let R := max (gainLo K h * z) (gainHi l K h * z)
    u h ∈ Icc (a + L) (b + R) ∧
      ∀ t ∈ Icc 0 h, u t ∈ Icc (a + min 0 L) (b + max 0 R) := by
  intro r z L R
  have hr (t : ℝ) (ht : t ∈ Ioo 0 h) : r ≤ g t - k t * a := by
    apply sub_le_sub (hg t ht).1
    rcases le_total 0 a with ha | ha
    · exact (mul_le_mul_of_nonneg_right (s.damping t ht).2 ha).trans (le_max_right _ _)
    · exact (mul_le_mul_of_nonpos_right (s.damping t ht).1 ha).trans (le_max_left _ _)
  have hz (t : ℝ) (ht : t ∈ Ioo 0 h) : g t - k t * b ≤ z := by
    apply sub_le_sub (hg t ht).2
    rcases le_total 0 b with hb | hb
    · exact (min_le_left _ _).trans (mul_le_mul_of_nonneg_right (s.damping t ht).1 hb)
    · exact (min_le_right _ _).trans (mul_le_mul_of_nonpos_right (s.damping t ht).2 hb)
  obtain ⟨hl, hl'⟩ := s.lower (L := L) hu.1 hr (min_le_left _ _) (min_le_right _ _)
  obtain ⟨hu, hu'⟩ := s.upper (R := R) hu.2 hz (le_max_left _ _) (le_max_right _ _)
  exact ⟨⟨le_sub_iff_add_le'.mp hl, sub_le_iff_le_add'.mp hu⟩,
    fun t ht => ⟨le_sub_iff_add_le'.mp (hl' t ht), sub_le_iff_le_add'.mp (hu' t ht)⟩⟩

end ScalarStep
end SDM.Excursion
end
end

-- DirectStep
section
/-!
# Soundness of the signed interval step

Each branch uses its own endpoint of the initial interval to form the
residual. Both extremes of the polynomial gain are enclosed by the same
grid calculation. This permits either sign of either residual.
-/

noncomputable section
open Set SDM.Excursion
namespace SDM.Cert.Direct
open Grid

private def leftVal (a : Grid) : ℝ := a.lo / (S : ℝ)
private def rightVal (a : Grid) : ℝ := a.hi / (S : ℝ)

private theorem scale_pos : (0 : ℝ) < S := by norm_num [S]

private theorem interval {a : Grid} {x : ℝ} (hx : Holds a x) (ok : a.ok = true) :
    x ∈ Icc (leftVal a) (rightVal a) :=
  ⟨(div_le_iff₀ scale_pos).mpr (hx ok).1, (le_div_iff₀ scale_pos).mpr (hx ok).2⟩

private theorem scaled {a : Grid} {x : ℝ} (hx : x ∈ Icc (leftVal a) (rightVal a)) :
    (a.lo : ℝ) ≤ x * S ∧ x * S ≤ (a.hi : ℝ) :=
  ⟨(div_le_iff₀ scale_pos).mp hx.1, (le_div_iff₀ scale_pos).mp hx.2⟩

/-- A witness ensures the two endpoints are in the correct order whenever
the interval is valid. -/
private theorem endpoints {a : Grid} {x : ℝ} (hx : Holds a x) :
    Holds a (leftVal a) ∧ Holds a (rightVal a) := by
  have h (ok : a.ok = true) := (interval hx ok).1.trans (interval hx ok).2
  exact ⟨fun ok => scaled ⟨le_rfl, h ok⟩, fun ok => scaled ⟨h ok, le_rfl⟩⟩

private theorem enclose {a b : Grid} {u : ℝ → ℝ} {h : ℝ}
    (bound : b.ok = true → u h ∈ Icc (leftVal b) (rightVal b) ∧
      ∀ t ∈ Icc 0 h, u t ∈ Icc (min (leftVal a) (leftVal b)) (max (rightVal a) (rightVal b))) :
    Holds b (u h) ∧ ∀ t ∈ Icc 0 h, Holds (hull a b) (u t) := by
  refine ⟨fun ok => scaled (bound ok).1, fun t ht ok => ?_⟩
  have hb : b.ok = true := (Bool.and_eq_true_iff.mp ok).2
  apply scaled
  simp only [leftVal, rightVal, hull, Int.cast_min, Int.cast_max,
    ← min_div_div_right scale_pos.le, ← max_div_div_right scale_pos.le]
  exact (bound hb).2 t ht

private def mass (d k : Grid) : Grid :=
  let z := d * k
  d * (1 - z * pt 50000000 + z * z / pt 600000000 * box 0 100000000)

/-- The linear and quadratic terms can use different endpoints of the
same interval. Multiplication by [0,1] includes the lower gain as well. -/
private theorem gains {d k : Grid} {h l b : ℝ} (dt : Holds d h)
    (hl : Holds k l) (hb : Holds k b) :
    Holds (mass d k) (ScalarStep.gainLo b h) ∧
    Holds (mass d k) (ScalarStep.gainHi l b h) := by
  have half : Holds (pt 50000000) (1 / 2) := by norm_num [Holds, pt, box, S]
  have six : Holds (pt 600000000) 6 := by norm_num [Holds, pt, box, S]
  have hz : Holds (box 0 100000000) 0 := by norm_num [Holds, box, S]
  have ho : Holds (box 0 100000000) 1 := by norm_num [Holds, box, S]
  have zl := dt.mul hl
  have zb := dt.mul hb
  have quad := (zb.mul zb).div six
  constructor
  · convert dt.mul ((one.sub (zb.mul half)).add (quad.mul hz)) using 1
    · rfl
    unfold ScalarStep.gainLo
    ring
  · convert dt.mul ((one.sub (zl.mul half)).add (quad.mul ho)) using 1
    · rfl
    unfold ScalarStep.gainHi
    ring

private theorem branch_ok {a k g m : Grid} (ok : (a + m * (g - k * a)).ok = true) :
    a.ok = true ∧ k.ok = true ∧ (g - k * a).ok = true := by
  change (a.ok && (m.ok && (g - k * a).ok)) = true at ok
  simp only [Bool.and_eq_true] at ok
  have hk : (g.ok && (k.ok && a.ok)) = true := ok.2.2
  simp only [Bool.and_eq_true] at hk
  exact ⟨ok.1, hk.2.1, ok.2.2⟩

/-- A valid endpoint encloses the scalar solution at time h. The hull
with the initial interval also encloses all intermediate values. -/
theorem step_sound {d k g y : Grid} {h : ℝ} {u K G : ℝ → ℝ}
    (dt : Grid.Holds d h) (hh : 0 < h) (init : Grid.Holds y (u 0))
    (cont : ContinuousOn u (Icc 0 h)) (hk : ∀ t ∈ Ioo 0 h, Grid.Holds k (K t))
    (hg : ∀ t ∈ Ioo 0 h, Grid.Holds g (G t))
    (eq : ∀ t ∈ Ioo 0 h, HasDerivAt u (G t - K t * u t) t) :
    Grid.Holds (step d k g y) (u h) ∧
      ∀ t ∈ Icc 0 h, Grid.Holds (hull y (step d k g y)) (u t) := by
  apply enclose
  intro ok
  let gl := g - k * lower y
  let gr := g - k * upper y
  let A := lower y + mass d k * gl
  let B := upper y + mass d k * gr
  change (A.ok && B.ok && before 0 (d * k) && before (d * k) 1) = true at ok
  simp only [Bool.and_eq_true] at ok
  obtain ⟨⟨⟨ha, hb⟩, hpos⟩, hsmall⟩ := ok
  obtain ⟨hy, hk', hgl⟩ := branch_ok (a := lower y) (m := mass d k) (k := k) (g := g) ha
  have hgr := (branch_ok (a := upper y) (m := mass d k) (k := k) (g := g) hb).2.2
  have mid : h / 2 ∈ Ioo 0 h := ⟨half_pos hh, half_lt_self hh⟩
  obtain ⟨kl, kr⟩ := endpoints (hk _ mid)
  have hm := interval (hk _ mid) hk'
  have sol : ScalarStep h (leftVal k) (rightVal k) u K G :=
    ⟨hh.le, (pos_of_mul_pos_right (zero.lt (dt.mul kl) hpos) hh.le).le,
      hm.1.trans hm.2, (dt.mul kr).lt one hsmall, cont, fun t ht => interval (hk t ht) hk', eq⟩
  obtain ⟨gainL, gainR⟩ := gains dt kl kr
  have yl : Holds (lower y) (leftVal y) := fun _ => scaled ⟨le_rfl, le_rfl⟩
  have yr : Holds (upper y) (rightVal y) := fun _ => scaled ⟨le_rfl, le_rfl⟩
  have rl (t : ℝ) (ht : t ∈ Ioo 0 h) : Holds gl (G t - K t * leftVal y) :=
    (hg t ht).sub ((hk t ht).mul yl)
  have rr (t : ℝ) (ht : t ∈ Ioo 0 h) : Holds gr (G t - K t * rightVal y) :=
    (hg t ht).sub ((hk t ht).mul yr)
  have left (w : ℝ) (hw : Holds (mass d k) w) :
      leftVal A - leftVal y ≤ w * leftVal gl :=
    sub_le_iff_le_add'.mpr (interval (yl.add (hw.mul (endpoints (rl _ mid)).1)) ha).1
  have right (w : ℝ) (hw : Holds (mass d k) w) :
      w * rightVal gr ≤ rightVal B - rightVal y :=
    le_sub_iff_add_le'.mpr (interval (yr.add (hw.mul (endpoints (rr _ mid)).2)) hb).2
  have low := sol.lower (interval init hy).1 (fun t ht => (interval (rl t ht) hgl).1)
    (left _ gainL) (left _ gainR)
  have high := sol.upper (interval init hy).2 (fun t ht => (interval (rr t ht) hgr).2)
    (right _ gainL) (right _ gainR)
  refine ⟨⟨(sub_le_sub_iff_right _).mp low.1, (sub_le_sub_iff_right _).mp high.1⟩, ?_⟩
  intro t ht
  constructor
  · rw [← sub_le_sub_iff_right (leftVal y), ← min_sub_sub_right, sub_self]
    exact low.2 t ht
  · rw [← sub_le_sub_iff_right (rightVal y), ← max_sub_sub_right, sub_self]
    exact high.2 t ht

end SDM.Cert.Direct
end
end

-- DirectAdvance
section
/-!
# Enclosure through one cell of the peak calculation

The three filter components are advanced first. Their bounds throughout
the cell supply the forcing terms for the remaining scalar equations.
The last equation also uses the full filter in its damping coefficient.
-/

noncomputable section
open Set
namespace SDM.Cert.Direct

theorem joint_sound {x a b d : Grid} {X A B D : ℝ}
    (hx : Grid.Holds x X) (ha : Grid.Holds a A) (hb : Grid.Holds b B) (hd : Grid.Holds d D) :
    Grid.Holds (joint x a b d) (A + X * (B + X * D)) :=
  ha.add (hx.mul (hb.add (hx.mul hd)))

/-- Translate the scalar step from the origin to the start of the cell. -/
private theorem step_from {dt k g y : Grid} {z d : ℝ} {u K G : ℝ → ℝ}
    (hd : Grid.Holds dt d) (hd' : 0 < d) (init : Grid.Holds y (u z))
    (hk : ∀ t ∈ Icc z (z + d), Grid.Holds k (K t))
    (hg : ∀ t ∈ Icc z (z + d), Grid.Holds g (G t))
    (eq : ∀ t ∈ Icc z (z + d), HasDerivAt u (G t - K t * u t) t) :
    Grid.Holds (step dt k g y) (u (z + d)) ∧
      ∀ t ∈ Icc z (z + d), Grid.Holds (hull y (step dt k g y)) (u t) := by
  have shift (t : ℝ) (ht : t ∈ Icc 0 d) : z + t ∈ Icc z (z + d) :=
    ⟨le_add_of_nonneg_right ht.1, add_le_add_right ht.2 z⟩
  have der (t : ℝ) (ht : t ∈ Icc 0 d) := (eq _ (shift t ht)).comp_const_add z t
  obtain ⟨last, all⟩ := step_sound (u := fun t => u (z + t))
    (K := fun t => K (z + t)) (G := fun t => G (z + t)) hd hd' (by simpa using init)
    (fun t ht => (der t ht).continuousAt.continuousWithinAt)
    (fun t ht => hk _ (shift t (Ioo_subset_Icc_self ht)))
    (fun t ht => hg _ (shift t (Ioo_subset_Icc_self ht)))
    (fun t ht => der t (Ioo_subset_Icc_self ht))
  refine ⟨last, ?_⟩
  intro t ht
  simpa only [add_sub_cancel] using
    all (t - z) ⟨sub_nonneg.mpr ht.1, sub_le_iff_le_add'.mpr ht.2⟩

/-- A step encloses the six endpoint values. The componentwise hull
with the starting arc encloses all six values at each intermediate time. -/
theorem advance_sound {c : Param} {o : Arc} {s : Trace} {p x z d : ℝ} {a b g : Grid}
    (hp : Grid.Holds c.p p) (hx : Grid.Holds c.x x) (hd : Grid.Holds c.dt d)
    (hd' : 0 < d) (ho : Encloses o s z)
    (eq : ∀ t ∈ Icc z (z + d), ∃ A B G : ℝ, Equations s p x t A B G ∧
      Grid.Holds a A ∧ Grid.Holds b B ∧ Grid.Holds g G) :
    Encloses (advance c o a b g) s (z + d) ∧
      ∀ t ∈ Icc z (z + d), Encloses (whole o (advance c o a b g)) s t := by
  choose! A B G spec using eq
  obtain ⟨hw, hu, hr, hy, hv, hf⟩ := ho
  obtain ⟨w, W⟩ := step_from hd hd' hw (fun _ _ => Grid.one)
    (fun t ht => (spec t ht).2.1) (fun t ht => by simpa only [one_mul] using (spec t ht).1.dw)
  obtain ⟨u, U⟩ := step_from hd hd' hu (fun _ _ => Grid.one)
    (fun t ht => (spec t ht).2.2.1) (fun t ht => by simpa only [one_mul] using (spec t ht).1.du)
  obtain ⟨r, R⟩ := step_from hd hd' hr (fun _ _ => Grid.one)
    (fun t ht => (spec t ht).2.2.2) (fun t ht => by simpa only [one_mul] using (spec t ht).1.dr)
  have T (t : ℝ) (ht : t ∈ Icc z (z + d)) := joint_sound hx (W t ht) (U t ht) (R t ht)
  obtain ⟨y, Y⟩ := step_from hd hd' hy (fun _ _ => hp) W (fun t ht => (spec t ht).1.dy)
  obtain ⟨v, V⟩ := step_from hd hd' hv (fun _ _ => hp)
    (fun t ht => (U t ht).sub ((W t ht).mul (Y t ht))) (fun t ht => (spec t ht).1.dd)
  obtain ⟨f, F⟩ := step_from hd hd' hf
    (fun t ht => hp.add (hx.mul (T t ht)))
    (fun t ht => (((R t ht).mul (Grid.one.sub (hx.mul (Y t ht)))).sub
      ((T t ht).mul (V t ht))).sub ((U t ht).mul (Y t ht)))
    (fun t ht => (spec t ht).1.df)
  exact ⟨⟨w, u, r, y, v, f⟩,
    fun t ht => ⟨W t ht, U t ht, R t ht, Y t ht, V t ht, F t ht⟩⟩

end SDM.Cert.Direct
end
end

-- DirectSigns
section
/-! ## Signs at marked cells and the final curvature inequality -/

noncomputable section
namespace SDM.Cert.Direct

variable {c : Param} {h s : Trace} {p T x m b q : ℝ} {i : ℕ} {o : State}

private theorem speed_bound {a : Arc} {t : ℝ} (hp : Grid.Holds c.p p)
    (ha : Encloses a s t) : Grid.Holds (speed c a) (s.speed p t) :=
  ha.1.sub (hp.mul ha.2.2.2.1)

private theorem velocity_bound {a : Arc} {t : ℝ} (hp : Grid.Holds c.p p)
    (hx : Grid.Holds c.x x) (ha : Encloses a s t) :
    Grid.Holds (velocity c a) (s.velocity p x t) := by
  have hs := speed_bound hp ha
  obtain ⟨hw, hu, hr, hy, hd, hf⟩ := ha
  have ht := joint_sound hx hw hu hr
  have hslope := (hu.sub (hw.mul hy)).sub (hp.mul hd)
  have hres := (((hr.mul (Grid.one.sub (hx.mul hy))).sub (ht.mul hd)).sub
    (hu.mul hy)).sub ((hp.add (hx.mul ht)).mul hf)
  exact joint_sound hx hs hslope hres

theorem test_signs (hp : Grid.Holds c.p p) (hx : Grid.Holds c.x x)
    (loc : Located c T h s i o) (te : tests c i o.s = true) : VelSigns c T p x s i := by
  simp only [tests, Bool.and_eq_true] at te
  have hs := speed_bound hp loc.2
  refine ⟨fun hi => ?_, fun hi => ?_, fun hi => ?_⟩
  · exact Grid.zero.lt (velocity_bound hp hx loc.2) (by simpa [hi] using te.1.1)
  · exact Grid.zero.lt hs (by simpa [hi] using te.1.2)
  · exact hs.lt Grid.zero (by simpa [hi] using te.2)

theorem check_end (geo : Geometry c m b q) (hp : Grid.Holds c.p p) (hx : Grid.Holds c.x x)
    (loc : Located c T h s c.stop (slide c c.stop)) (hc : check c = true) :
    s.velocity p x (atCell c T c.stop) < 0 ∧ b*b < 2*m*(q-0.05) := by
  simp only [check, Bool.and_eq_true] at hc
  refine ⟨(velocity_bound hp hx loc.2).lt Grid.zero hc.1.2, ?_⟩
  have ht : Grid.Holds (pt 5000000) 0.05 := by norm_num [Grid.Holds, pt, box, Grid.S]
  have hm := ((Grid.one.add Grid.one).mul geo.hm).mul (geo.hq.sub ht)
  simpa only [one_add_one_eq_two] using (geo.hb.mul geo.hb).lt hm hc.2

end SDM.Cert.Direct
end
end

-- DirectStart
section
/-! ## Initial enclosures for the two traces

The hold has constant input. Its terminal arc encloses the initial
slide values, while the delayed sample returns to the initial hold arc.
-/

noncomputable section
open Set
namespace SDM.Cert.Direct

variable {c : Param} {h s : Trace} {p l j T x m b q : ℝ} {pos : Bool} {J R : ℝ → ℝ}

theorem hold_start (hT : 0 < T) (geo : Geometry c m b q) (input : Inputs c pos p l j T R)
    (fit : Fits c pos x) (data : PairData p l j T x J R h s)
    (ok : (start c).ok = true) : Located c T h s 0 (start c) ∧ 0 < h.state x T := by
  have hn : 0 < c.n := by
    obtain ⟨h₁, h₂, h₃, h₄, h₅⟩ := geo.idx
    exact ((h₁.trans_le h₂).trans h₃).trans_le (h₄.trans h₅)
  have hn' : (0 : ℝ) < c.n := Nat.cast_pos.mpr hn
  have hd := div_pos hT hn'
  have hx := fit.1
  have hr : Grid.Holds c.rem (R x) := by
    apply input.rem
    have hx' := fit.2
    cases pos <;> simp [band] at hx' ⊢ <;> constructor <;> linarith [hx'.1, hx'.2]
  have init : Encloses (initial c) h 0 := by
    obtain ⟨hw, hu, hv, hy, hd₀, hf⟩ := data.init
    rw [Encloses, hw, hu, hv, hy, hd₀, hf]
    exact ⟨input.hp.neg, input.hp, input.hp.neg.div (Grid.one.add hx),
      Grid.one.neg, Grid.zero, Grid.zero⟩
  have advance_hold (i : ℕ) : Encloses (hold c i) h (atCell c T i) := by
    induction i with
    | zero => simpa only [hold, atCell, Nat.cast_zero, zero_mul] using init
    | succ i ih =>
      have step := advance_sound input.hp hx input.hd hd ih (a := c.ell) (b := c.j)
        (g := c.rem) (fun t _ => ⟨l, j, R x, data.eqH t, input.hl, input.hj, hr⟩)
      rw [hold, show atCell c T (i + 1) = atCell c T i + T / c.n by
        simp only [atCell, Nat.cast_add, Nat.cast_one, add_mul, one_mul]]
      exact step.1
  have finish : Encloses (hold c c.n) h T := by
    simpa only [atCell, mul_div_cancel₀ _ hn'.ne'] using advance_hold c.n
  have slide_init : Encloses (hold c c.n) s 0 := by
    obtain ⟨hw, hu, hv, hy, hd₀, hf⟩ := data.match0
    rw [Encloses, hw, hu, hv, hy, hd₀, hf]
    exact finish
  refine ⟨?_, ?_⟩
  · rw [Located, show atCell c T 0 = 0 by simp [atCell]]
    exact ⟨init, slide_init⟩
  · obtain ⟨_, _, _, hy, hd₀, hf⟩ := finish
    exact Grid.zero.lt (joint_sound hx hy hd₀ hf) ok

end SDM.Cert.Direct
end
end

-- DirectRun
section
/-!
# One simultaneous hold and slide step

The checked range of the delayed sample keeps the Taylor argument
in the same signed band as the initial displacement. This permits the
same remainder interval throughout the cell. Enclosures for the second
trace then turn the checks on the arc into closed-interval bounds.
-/

noncomputable section
open Set
namespace SDM.Cert.Direct
open Grid

variable {c : Param} {h s : Trace} {p l j T x m b q : ℝ} {pos : Bool}
  {J R : ℝ → ℝ} {i : ℕ} {o : State}

private theorem run_covers {a d : Grid} {v : ℝ} (ok : covers a d = true) (hd : Holds d v) :
    Holds a v := by
  simp only [covers, Bool.and_eq_true, decide_eq_true_eq] at ok
  exact fun _ => ⟨(Int.cast_le.mpr ok.2.1).trans (hd ok.1.2).1,
    (hd ok.1.2).2.trans (Int.cast_le.mpr ok.2.2)⟩

/-- Since b is a point grid, the hull of its two signs is exactly [-b,b]. -/
private theorem run_abs {a d : Grid} {v : ℝ} (hb : Holds a b) (bp : 0 ≤ b)
    (ptb : a.lo = a.hi) (ok : covers (hull (-a) a) d = true) (hd : Holds d v) :
    |v| ≤ b := by
  have valid : (hull (-a) a).ok = true := by
    simp only [covers, Bool.and_eq_true] at ok
    exact ok.1.1
  have h := run_covers ok hd valid
  obtain ⟨hl, hu⟩ := hb (Bool.and_eq_true_iff.mp valid).2
  have eq : (a.lo : ℝ) = b * S := hl.antisymm (by rwa [ptb])
  have hs : (0 : ℝ) < S := by norm_num [S]
  have hn := neg_le_self (mul_nonneg bp hs.le)
  change ((min (-a.hi) a.lo : ℤ) : ℝ) ≤ v * S ∧ v * S ≤ ((max (-a.lo) a.hi : ℤ) : ℝ) at h
  simp only [Int.cast_min, Int.cast_max, Int.cast_neg, ← ptb, eq, min_eq_left hn,
    max_eq_right hn] at h
  exact abs_le.mpr ⟨le_of_mul_le_mul_right (by rw [neg_mul]; exact h.1) hs,
    le_of_mul_le_mul_right h.2 hs⟩

private theorem run_band {z : ℝ} (fit : Fits c pos x) (hz : 0 < z) (hz' : 9 * z < 10) :
    band pos (x * z) := by
  have hx := fit.2
  cases pos <;> simp [band] at hx ⊢
  · exact ⟨by linarith only [hz', mul_le_mul_of_nonneg_right hx.1 hz.le],
      mul_nonpos_of_nonpos_of_nonneg hx.2 hz.le⟩
  · exact ⟨mul_nonneg hx.1 hz.le,
      by linarith only [hz', mul_le_mul_of_nonneg_right hx.2 hz.le]⟩

private theorem run_bounds {u : Arc} {a : Grid} {t : ℝ}
    (geo : Geometry c m b q) (hp : Holds c.p p) (hx : Holds c.x x)
    (hu : Encloses u s t) (ha : Holds a (h.a l t))
    (ok : (before c.m (u.w - a + c.p * speed c u) &&
      covers (hull (-c.b) c.b) (slope c u + c.kap * speed c u) &&
      before ((1 + c.kap * c.x) * u.f + c.kap * u.d) (-c.q)) = true)
    (κ : ℝ) (hκ : Holds c.kap κ) :
    m ≤ s.w t - h.a l t + p * s.speed p t ∧
    |s.slope p t + κ * s.speed p t| ≤ b ∧
    (1 + κ * x) * s.f t + κ * s.d t ≤ -q := by
  simp only [Bool.and_eq_true] at ok
  obtain ⟨hw, hv, _, hy, hd, hf⟩ := hu
  have vel : Holds (speed c u) (s.speed p t) := hw.sub (hp.mul hy)
  have sl : Holds (slope c u) (s.slope p t) := (hv.sub (hw.mul hy)).sub (hp.mul hd)
  exact ⟨(geo.hm.lt ((hw.sub ha).add (hp.mul vel)) ok.1.1).le,
    run_abs geo.hb geo.bp geo.bpoint ok.1.2 (sl.add (hκ.mul vel)),
    ((((Grid.one.add (hκ.mul hx)).mul hf).add (hκ.mul hd)).lt geo.hq.neg ok.2).le⟩

theorem run_sound (hT : 0 < T) (geo : Geometry c m b q) (input : Inputs c pos p l j T R)
    (fit : Fits c pos x) (data : PairData p l j T x J R h s)
    (loc : Located c T h s i o) (ok : (run c i o).ok = true) :
    o.ok = true ∧ tests c i o.s = true ∧ Located c T h s (i+1) (run c i o) ∧
    CellData c h s p l T x m b q i := by
  let v := whole o.h (next c o.h)
  let z := joint c.x (-v.y) (-v.d) (-v.f)
  let A := c.ell * -v.y
  let B := c.ell * -v.d + c.j * -v.y * -v.y
  let G := c.ell * -v.f + c.j * (z + -v.y) * (-v.d + c.x * -v.f) + z * z * z * c.rem
  let u := whole o.s (advance c o.s A B G)
  change (o.ok && before 0 z && before (pt 900000000 * z) (pt 1000000000) &&
    tests c i o.s &&
    (if c.lo0 ≤ i ∧ i < c.hi0 then covers c.kap (-u.d) else true) &&
    (if c.lo ≤ i then
      before c.m (u.w - A + c.p * speed c u) &&
      covers (hull (-c.b) c.b) (slope c u + c.kap * speed c u) &&
      before ((1 + c.kap * c.x) * u.f + c.kap * u.d) (-c.q)
    else true)) = true at ok
  simp only [Bool.and_eq_true] at ok
  obtain ⟨⟨⟨⟨⟨prev, lo⟩, hi⟩, signs⟩, mid⟩, late⟩ := ok
  have hn : 0 < c.n := by
    obtain ⟨h₁, h₂, h₃, h₄, h₅⟩ := geo.idx
    exact ((h₁.trans_le h₂).trans h₃).trans_le (h₄.trans h₅)
  have hd := div_pos hT (Nat.cast_pos.mpr hn)
  have hx := fit.1
  have rem := input.rem x (by simpa using run_band fit zero_lt_one (by norm_num))
  have hold_step := advance_sound input.hp hx input.hd hd loc.1
    (a := c.ell) (b := c.j) (g := c.rem)
    (fun t _ => ⟨l, j, R x, data.eqH t, input.hl, input.hj, rem⟩)
  let cell := Icc (atCell c T i) (atCell c T i + T / c.n)
  have hold_arc (t : ℝ) (ht : t ∈ cell) : Encloses v h t := hold_step.2 t ht
  have sample (t : ℝ) (ht : t ∈ cell) : Holds z (-h.state x t) := by
    obtain ⟨_, _, _, hy, hd', hf⟩ := hold_arc t ht
    rw [show -h.state x t = -h.y t + x * (-h.d t + x * -h.f t) by unfold Trace.state; ring]
    exact joint_sound hx hy.neg hd'.neg hf.neg
  have nine : Holds (pt 900000000) 9 := by norm_num [Holds, pt, box, S]
  have ten : Holds (pt 1000000000) 10 := by norm_num [Holds, pt, box, S]
  have ha (t : ℝ) (ht : t ∈ cell) : Holds A (h.a l t) :=
    input.hl.mul (hold_arc t ht).2.2.2.1.neg
  have forcing (t : ℝ) (ht : t ∈ cell) :
      Holds B (h.b l j t) ∧ Holds G (h.g l j x R t) := by
    have hz := sample t ht
    have arg := run_band fit (Grid.zero.lt hz lo) ((nine.mul hz).lt ten hi)
    obtain ⟨_, _, _, hy, hd', hf⟩ := hold_arc t ht
    exact ⟨(input.hl.mul hd'.neg).add ((input.hj.mul hy.neg).mul hy.neg),
      ((input.hl.mul hf.neg).add
        ((input.hj.mul (hz.add hy.neg)).mul (hd'.neg.add (hx.mul hf.neg)))).add
        (((hz.mul hz).mul hz).mul (input.rem _ arg))⟩
  have slide_step := advance_sound input.hp hx input.hd hd loc.2 (a := A) (b := B) (g := G)
    (fun t ht => ⟨_, _, _, data.eqS t, ha t ht, forcing t ht⟩)
  have end_time : atCell c T (i + 1) = atCell c T i + T / c.n := by
    simp only [atCell, Nat.cast_add, Nat.cast_one, add_mul, one_mul]
  refine ⟨prev, signs, ?_, ?_⟩
  · rw [Located, end_time]
    exact ⟨hold_step.1, slide_step.1⟩
  intro t ht
  rw [end_time] at ht
  have slide_arc : Encloses u s t := slide_step.2 t ht
  refine ⟨neg_pos.mp (Grid.zero.lt (sample t ht) lo), ?_, ?_⟩
  · intro hlo hhi
    rw [if_pos ⟨hlo, hhi⟩] at mid
    exact run_covers mid slide_arc.2.2.2.2.1.neg
  · intro hlo
    rw [if_pos hlo] at late
    exact run_bounds geo input.hp hx slide_arc (ha t ht) late

end SDM.Cert.Direct
end
end

-- DirectChain
section
/-!
# From a successful peak calculation to real interval estimates

The validity flag is cumulative. Read it backwards to obtain the
previous flag, then use the forward enclosure at that node to justify
the next step. Closed cells cover each test window, including both ends.
-/

noncomputable section
open Set
namespace SDM.Cert.Direct

variable {c : Param} {h s : Trace} {p l j T x m b q : ℝ} {pos : Bool} {J R : ℝ → ℝ}

private theorem previous_ok {i : ℕ} {o : State} (ok : (run c i o).ok = true) :
    o.ok = true := by
  simp only [run, Bool.and_eq_true] at ok
  exact ok.1.1.1.1.1

/-- A prefix ending at node n contains the cells indexed by i < n.
The test at node n itself is left for the next step or the final check. -/
private theorem verify_prefix (hT : 0 < T) (geo : Geometry c m b q)
    (input : Inputs c pos p l j T R) (fit : Fits c pos x) (data : PairData p l j T x J R h s)
    (n : ℕ) (ok : (slide c n).ok = true) :
    Located c T h s n (slide c n) ∧ 0 < h.state x T ∧
      ∀ i < n, VelSigns c T p x s i ∧ CellData c h s p l T x m b q i := by
  induction n with
  | zero =>
    obtain ⟨loc, hp⟩ := hold_start hT geo input fit data ok
    exact ⟨loc, hp, fun i hi => (Nat.not_lt_zero i hi).elim⟩
  | succ n ih =>
    rw [slide] at ok ⊢
    obtain ⟨loc, hp, prior⟩ := ih (previous_ok ok)
    obtain ⟨_, te, next, bounds⟩ := run_sound hT geo input fit data loc ok
    refine ⟨next, hp, ?_⟩
    intro i hi
    rcases (Nat.le_of_lt_succ hi).eq_or_lt with rfl | hlt
    · exact ⟨test_signs input.hp fit.1 loc te, bounds⟩
    · exact prior i hlt

/-- The right endpoint of a window is covered by the last cell of the
window. This also applies when the upper index is the stopping index. -/
private theorem window_cell {f : ℕ → ℝ} {a d : ℕ} {t : ℝ}
    (had : a < d) (ht : t ∈ Icc (f a) (f d)) :
    ∃ i, a ≤ i ∧ i < d ∧ t ∈ Icc (f i) (f (i+1)) := by
  induction d with
  | zero => exact (Nat.not_lt_zero a had).elim
  | succ d ih =>
    rcases (Nat.le_of_lt_succ had).eq_or_lt with rfl | hlt
    · exact ⟨_, le_rfl, had, ht⟩
    rcases le_total (f d) t with h | h
    · exact ⟨d, hlt.le, Nat.lt_succ_self _, h, ht.2⟩
    obtain ⟨i, ha, hd, hm⟩ := ih hlt ⟨ht.1, h⟩
    exact ⟨i, ha, hd.trans (Nat.lt_succ_self _), hm⟩

private theorem marked_windows (hT : 0 < T) (geo : Geometry c m b q)
    (hp : Grid.Holds c.p p) (hx : Grid.Holds c.x x) (hc : check c = true)
    (loc : Located c T h s c.stop (slide c c.stop)) (holdPos : 0 < h.state x T)
    (cells : ∀ i < c.stop, VelSigns c T p x s i ∧ CellData c h s p l T x m b q i) :
    Marks c h s p l T x m b q := by
  obtain ⟨late, gap⟩ := check_end geo hp hx loc hc
  simp only [check, Bool.and_eq_true] at hc
  have signs (i : ℕ) (hi : i ≤ c.stop) : VelSigns c T p x s i := by
    rcases hi.eq_or_lt with rfl | hi
    · exact test_signs hp hx loc hc.1.1.2
    · exact (cells i hi).1
  obtain ⟨_, hlo, hinner, hhi, _⟩ := geo.idx
  have houter := (hlo.trans_lt hinner).trans_le hhi
  have he : atCell c T c.lo ≤ atCell c T c.stop :=
    mul_le_mul_of_nonneg_right (Nat.cast_le.mpr houter.le)
      (div_nonneg hT.le (Nat.cast_nonneg _))
  refine ⟨holdPos, ?_, (signs _ houter.le).1 rfl, late,
    (signs _ (hinner.le.trans hhi)).2.1 rfl, (signs _ hhi).2.2 rfl, ?_, ?_, gap⟩
  · obtain ⟨i, _, hi, ht⟩ := window_cell (f := atCell c T) houter (right_mem_Icc.mpr he)
    exact ((cells i hi).2 _ ht).1
  · intro t ht
    obtain ⟨i, ha, hi, ht'⟩ := window_cell (f := atCell c T) hinner ht
    exact ((cells i (hi.trans_le hhi)).2 t ht').2.1 ha hi
  · intro t ht
    obtain ⟨i, ha, hi, ht'⟩ := window_cell (f := atCell c T) houter ht
    exact ((cells i hi).2 t ht').2.2 ha

/-- All the real inequalities in the peak test follow from the single
Boolean check and the enclosures of its input parameters. -/
theorem marks_of_check (hT : 0 < T) (geo : Geometry c m b q) (input : Inputs c pos p l j T R)
    (fit : Fits c pos x) (data : PairData p l j T x J R h s) (hc : check c = true) :
    Marks c h s p l T x m b q := by
  have ok : (slide c c.stop).ok = true := by
    simp only [check, Bool.and_eq_true] at hc
    exact hc.1.1.1
  obtain ⟨loc, holdPos, cells⟩ := verify_prefix hT geo input fit data c.stop ok
  exact marked_windows hT geo input.hp fit.1 hc loc holdPos cells

end SDM.Cert.Direct
end
end

-- DirectTraces
section
/-!
# Exact divided remainders for the hold and slide

Construct the first two coefficients on both legs before choosing an
amplitude. At nonzero amplitude the two remaining coordinates are
determined by subtraction from the actual solution and division by
the square of the amplitude. Only differentiation in time is used.
-/

noncomputable section
open SDM.Excursion SDM.Shooting
namespace SDM.Cert.Direct

variable {p l j T x t : ℝ} {J R : ℝ → ℝ}

/-- The first two orders of the equations are independent of amplitude. -/
private structure Coeff (p : ℝ) (a b w u y d : ℝ → ℝ) : Prop where
  dw : ∀ t, HasDerivAt w (a t - w t) t
  du : ∀ t, HasDerivAt u (b t - u t) t
  dy : ∀ t, HasDerivAt y (w t - p*y t) t
  dd : ∀ t, HasDerivAt d (u t - w t*y t - p*d t) t

private theorem Coeff.construct {a b w y : ℝ → ℝ}
    (dw : ∀ t, HasDerivAt w (a t - w t) t)
    (dy : ∀ t, HasDerivAt y (w t - p*y t) t) (cb : Continuous b) (u₀ d₀ : ℝ) :
    ∃ u d, Coeff p a b w u y d ∧ u 0 = u₀ ∧ d 0 = d₀ := by
  let u := ProfileSolution.solve (fun _ => 1) b u₀
  have du (t : ℝ) : HasDerivAt u (b t - u t) t := by
    simpa only [u, one_mul] using
      ProfileSolution.solve_deriv (k := fun _ => 1) continuous_const cb u₀ t
  have cu : Continuous u := continuous_iff_continuousAt.mpr fun t => (du t).continuousAt
  have cw : Continuous w := continuous_iff_continuousAt.mpr fun t => (dw t).continuousAt
  have cy : Continuous y := continuous_iff_continuousAt.mpr fun t => (dy t).continuousAt
  let d := ProfileSolution.solve (fun _ => p) (fun t => u t - w t * y t) d₀
  have dd (t : ℝ) : HasDerivAt d (u t - w t*y t - p*d t) t :=
    ProfileSolution.solve_deriv continuous_const (cu.sub (cw.mul cy)) d₀ t
  exact ⟨u, d, ⟨dw, du, dy, dd⟩, ProfileSolution.solve_zero _ _ _,
    ProfileSolution.solve_zero _ _ _⟩

private def divided (x : ℝ) (w u y d W Y : ℝ → ℝ) : Trace :=
  ⟨w, u, fun t => (W t - w t - x*u t) / x^2,
    y, d, fun t => (Y t - y t - x*d t) / x^2⟩

private theorem restore (hx : x ≠ 0) (a b c : ℝ) :
    a + x*(b + x*((c - a - x*b)/x^2)) = c := by
  field_simp
  ring

private theorem divided_solution {w u y d W Y F : ℝ → ℝ}
    (hx : x ≠ 0) (sol : ProfileSolution p x F Y W) :
    ProfileSolution p x F ((divided x w u y d W Y).state x)
      ((divided x w u y d W Y).filter x) := by
  have hY : (divided x w u y d W Y).state x = Y := funext fun _ => restore hx _ _ _
  have hW : (divided x w u y d W Y).filter x = W := funext fun _ => restore hx _ _ _
  rwa [hY, hW]

private theorem divided_deriv {Y y d f : ℝ → ℝ} {a b c : ℝ}
    (hx : x ≠ 0) (h : ∀ s, Y s = y s + x*(d s + x*f s))
    (dy : HasDerivAt y a t) (dd : HasDerivAt d b t)
    (dY : HasDerivAt Y (a + x*(b + x*c)) t) : HasDerivAt f c t := by
  have hf : f = fun s => (Y s - y s - x*d s) / x^2 := by
    funext s
    rw [h]
    field_simp
    ring
  rw [hf]
  refine (((dY.fun_sub dy).fun_sub (dd.const_mul x)).div_const (x^2)).congr_deriv ?_
  field_simp
  ring

/-- The actual equations and the two lower orders determine all six
time derivatives. This does not require continuity of the input remainder. -/
private theorem Coeff.equations {a b F : ℝ → ℝ} {s : Trace} {g : ℝ}
    (c : Coeff p a b s.w s.u s.y s.d) (hx : x ≠ 0)
    (sol : ProfileSolution p x F (s.state x) (s.filter x))
    (src : F t = a t + x*(b t + x*g)) : Equations s p x t (a t) (b t) g := by
  refine ⟨c.dw t, c.du t, ?_, c.dy t, c.dd t, ?_⟩
  · refine divided_deriv (Y := s.filter x) hx (fun _ => rfl) (c.dw t) (c.du t)
      ((sol.dw t).congr_deriv ?_)
    rw [src, Trace.filter]
    ring
  · refine divided_deriv (Y := s.state x) hx (fun _ => rfl) (c.dy t) (c.dd t)
      ((sol.dy t).congr_deriv ?_)
    unfold Trace.residual Trace.filter Trace.state
    ring

private theorem hold_input (ex : Expands J R l j) (hx : x ≠ 0) :
    source J x (-1) = l + x*(j + x*R x) := by
  rw [source, mul_neg_one, neg_neg, ex, mul_div_cancel_left₀ _ hx]

private theorem slide_input (ex : Expands J R l j) (hx : x ≠ 0) (h : Trace) (t : ℝ) :
    source J x (h.state x t) = h.a l t + x*(h.b l j t + x*h.g l j x R t) := by
  rw [source, neg_mul, ← mul_neg, ex]
  apply (div_eq_iff hx).mpr
  unfold Trace.a Trace.b Trace.g Trace.state
  ring

private theorem divided_init {u d W Y : ℝ → ℝ}
    (hx : x ≠ 0) (hp : 0 < 1+x) (hu : u 0 = p) (hd : d 0 = 0)
    (hw : W 0 = -p / (1+x)) (hy : Y 0 = -1) :
    let h := divided x (holdW p l) u (holdX p l) d W Y
    h.w 0 = -p ∧ h.u 0 = p ∧ h.r 0 = -p/(1+x) ∧
      h.y 0 = -1 ∧ h.d 0 = 0 ∧ h.f 0 = 0 := by
  simp only [divided, holdW_zero, holdX_zero, hu, hd, hw, hy, sub_self,
    mul_zero, zero_div, and_true, true_and]
  have hn := hp.ne'
  field_simp
  ring

private theorem divided_match {h : Trace} {u d W Y : ℝ → ℝ} (hx : x ≠ 0)
    (hu : u 0 = h.u T) (hd : d 0 = h.d T)
    (hw : W 0 = h.filter x T) (hy : Y 0 = h.state x T)
    (hw' : h.w = holdW p l) (hy' : h.y = holdX p l) :
    h.same (divided x (slideW p l T) u (slideX p l T) d W Y) T := by
  simp only [Trace.same, divided, slideW_zero, slideX_zero, hu, hd, hw, hy,
    Trace.filter, Trace.state, hw', hy', true_and]
  constructor <;> field_simp <;> ring

/-- The first variation of the slide is a single function for all
admissible nonzero amplitudes, including amplitudes of opposite signs. -/
theorem traces (rates : Rates p l) (_hT : 0 < T) (cj : Continuous J) (ex : Expands J R l j) :
    ∃ D : ℝ → ℝ, ∀ x : ℝ, x ≠ 0 → 0 < 1+x →
      ∃ h s : Trace, PairData p l j T x J R h s ∧ s.d = D := by
  have dy (t : ℝ) : HasDerivAt (holdX p l) (holdW p l t - p*holdX p l t) t := by
    rw [hold_eq rates]
    exact holdX_deriv rates t
  obtain ⟨u, d, ch, hu, hd⟩ := Coeff.construct (a := fun _ => l) (b := fun _ => j)
    (holdW_deriv p l) dy continuous_const p 0
  let a (t : ℝ) := l * (-holdX p l t)
  let b (t : ℝ) := l * (-d t) + j * (-holdX p l t) * (-holdX p l t)
  have cy : Continuous (holdX p l) :=
    continuous_iff_continuousAt.mpr fun t => (dy t).continuousAt
  have cd : Continuous d := continuous_iff_continuousAt.mpr fun t => (ch.dd t).continuousAt
  have cb : Continuous b :=
    (continuous_const.mul cd.neg).add ((continuous_const.mul cy.neg).mul cy.neg)
  have dw (t : ℝ) : HasDerivAt (slideW p l T) (a t - slideW p l T t) t := by
    simpa only [a, filterSlope, mul_neg, neg_mul] using slideW_deriv rates T t
  obtain ⟨U, D, cs, hU, hD⟩ := Coeff.construct (y := slideX p l T) (p := p)
    dw (slideX_deriv rates T) cb (u T) (d T)
  refine ⟨D, ?_⟩
  intro x hx hp
  obtain ⟨A, V, av, ha, hv⟩ := ProfileSolution.exists_paths p x (-1) (-p/(1+x))
    (F := fun _ => source J x (-1)) continuous_const
  let h := divided x (holdW p l) u (holdX p l) d V A
  have sh : ProfileSolution p x (fun _ => source J x (-1)) (h.state x) (h.filter x) :=
    divided_solution hx av
  have cF : Continuous (fun t => source J x (h.state x t)) :=
    (cj.comp (continuous_const.mul sh.cy)).div_const x
  obtain ⟨Y, W, yw, hY, hW⟩ := ProfileSolution.exists_paths p x
    (h.state x T) (h.filter x T) cF
  let s := divided x (slideW p l T) U (slideX p l T) D W Y
  have ss : ProfileSolution p x (fun t => source J x (h.state x t)) (s.state x) (s.filter x) :=
    divided_solution hx yw
  refine ⟨h, s, ⟨divided_init hx hp hu hd hv ha,
    divided_match (h := h) hx hU hD hW hY rfl rfl, ?_, ?_, ⟨rfl, rfl⟩, ?_, ?_⟩, rfl⟩
  · intro t
    exact Coeff.equations (s := h) ch hx sh (hold_input ex hx)
  · intro t
    exact Coeff.equations (s := s) cs hx ss (slide_input ex hx h t)
  · exact ⟨sh.flow T, (restore hx _ _ _).trans ha, (restore hx _ _ _).trans hv⟩
  · exact fun b => ⟨ss.flow b, (restore hx _ _ _).trans hY, (restore hx _ _ _).trans hW⟩

end SDM.Cert.Direct
end
end

-- DirectLoss
section
/-!
# Direct quadratic loss at a moving peak

Control the time displacement from a stationary unit peak by uniform
negative acceleration, and the change in the tilted first variation by
a derivative bound. Completing the square eliminates the displacement.
-/

noncomputable section
open Set Filter SDM.Excursion
open scoped Topology
namespace SDM.Cert.Direct

/-- The tilted height of this bound is exactly a concave quadratic. -/
def majorant (κ x : ℝ) := (1 - 0.05 * x ^ 2) / (1 + κ * x)

theorem majorant_curved {ρ κ : ℝ} (hr : 0 < ρ)
    (hp : ∀ x ∈ Icc (-ρ) ρ, 0 < 1 + κ * x) :
    SDM.Excursion.Curved ρ κ (majorant κ) := by
  have num (x : ℝ) : HasDerivAt (fun t : ℝ => 1 - 0.05 * t ^ 2) (-0.1 * x) x := by
    refine ((((hasDerivAt_id' x).fun_pow 2).const_mul (0.05 : ℝ)).const_sub 1).congr_deriv ?_
    push_cast
    ring
  have den (x : ℝ) : HasDerivAt (fun t : ℝ => 1 + κ * t) κ x := by
    simpa using ((hasDerivAt_id' x).const_mul κ).const_add 1
  have dt (x : ℝ) (hx : x ∈ Icc (-ρ) ρ) :
      HasDerivAt (tilted κ (majorant κ)) (-0.1 * x) x := by
    apply (num x).congr_of_eventuallyEq
    filter_upwards [(den x).continuousAt.eventually_ne (hp x hx).ne'] with t ht
    exact mul_div_cancel₀ _ ht
  refine ⟨hr, hp, by simp [majorant], ?_, fun x hx => (dt x hx).continuousAt.continuousWithinAt,
    fun x hx => (dt x (Ioo_subset_Icc_self hx)).differentiableAt, ?_, ?_⟩
  · exact ((num 0).fun_div (den 0) (by simp)).congr_deriv (by simp)
  · exact (show Continuous (fun t : ℝ => -0.1 * t) by fun_prop).continuousOn.congr
      (fun x hx => (dt x hx).deriv)
  · intro x hx
    have agree : deriv (tilted κ (majorant κ)) =ᶠ[𝓝 x] fun t => -0.1 * t := by
      filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht
      exact (dt t (Ioo_subset_Icc_self ht)).deriv
    have hs := ((hasDerivAt_id' x).const_mul (-0.1 : ℝ)).congr_of_eventuallyEq agree
    rw [hs.deriv]
    norm_num

/-- The parabola with second derivative -m supports Y at its stationary
point. The estimate applies on either side, including endpoints. -/
private theorem time_loss {l r u v m : ℝ} {Y V : ℝ → ℝ}
    (hu : u ∈ Icc l r) (hv : v ∈ Icc l r) (unit : Y u = 1) (flat : V u = 0)
    (dy : ∀ t ∈ Icc l r, HasDerivAt Y (V t) t)
    (curve : ∀ t ∈ Icc l r, ∃ w, HasDerivAt V w t ∧ w ≤ -m) :
    Y v + m / 2 * (v - u) ^ 2 ≤ 1 := by
  let f (t : ℝ) := Y t + m / 2 * (t - u) ^ 2
  let W (t : ℝ) := V t + m * (t - u)
  have df (t : ℝ) (ht : t ∈ Icc l r) : HasDerivAt f (W t) t := by
    refine ((dy t ht).fun_add ((((hasDerivAt_id' t).sub_const u).fun_pow 2).const_mul
      (m / 2))).congr_deriv ?_
    unfold W
    push_cast
    ring
  have dw (t : ℝ) (ht : t ∈ Icc l r) : ∃ a, HasDerivAt W a t ∧ a ≤ 0 := by
    obtain ⟨w, hw, hb⟩ := curve t ht
    exact ⟨_, hw.fun_add (((hasDerivAt_id' t).sub_const u).const_mul m), by linarith⟩
  have anti : AntitoneOn W (Icc l r) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc _ _) ?_ ?_ ?_
    · intro t ht
      obtain ⟨_, hw, _⟩ := dw t ht
      exact hw.continuousAt.continuousWithinAt
    · intro t ht
      obtain ⟨_, hw, _⟩ := dw t (interior_subset ht)
      exact hw.differentiableAt.differentiableWithinAt
    · intro t ht
      obtain ⟨_, hw, hb⟩ := dw t (interior_subset ht)
      exact hw.deriv.le.trans hb
  have cf : ContinuousOn f (Icc l r) :=
    fun t ht => (df t ht).continuousAt.continuousWithinAt
  have h0 : W u = 0 := by simp [W, flat]
  have h1 : f u = 1 := by simp [f, unit]
  change f v ≤ 1
  rw [← h1]
  rcases lt_trichotomy u v with h | h | h
  · have sub := Icc_subset_Icc hu.1 hv.2
    obtain ⟨t, ht, he⟩ := exists_hasDerivAt_eq_slope f W h (cf.mono sub)
      (fun t ht => df t (sub (Ioo_subset_Icc_self ht)))
    have hs := anti hu (sub (Ioo_subset_Icc_self ht)) ht.1.le
    rw [he, h0, div_le_iff₀ (sub_pos.mpr h), zero_mul] at hs
    exact sub_nonpos.mp hs
  · rw [h]
  · have sub := Icc_subset_Icc hv.1 hu.2
    obtain ⟨t, ht, he⟩ := exists_hasDerivAt_eq_slope f W h (cf.mono sub)
      (fun t ht => df t (sub (Ioo_subset_Icc_self ht)))
    have hs := anti (sub (Ioo_subset_Icc_self ht)) hu ht.2.le
    rw [he, h0, le_div_iff₀ (sub_pos.mpr h), zero_mul] at hs
    exact sub_nonneg.mp hs

/-- Uniform control of the first variation after tilting. -/
private theorem variation_bound {l r u v b κ : ℝ} {Y V D : ℝ → ℝ}
    (hu : u ∈ Icc l r) (hv : v ∈ Icc l r) (hb : 0 ≤ b) (unit : Y u = 1)
    (tilt : D u = -κ) (dy : ∀ t ∈ Icc l r, HasDerivAt Y (V t) t)
    (dd : ∀ t ∈ Icc l r, ∃ d, HasDerivAt D d t ∧ |d + κ * V t| ≤ b) :
    |D v + κ * Y v| ≤ b * |v - u| := by
  let f (t : ℝ) := D t + κ * Y t
  have df (t : ℝ) (ht : t ∈ Icc l r) : ∃ d, HasDerivAt f d t ∧ |d| ≤ b := by
    obtain ⟨d, hd, he⟩ := dd t ht
    exact ⟨_, hd.fun_add ((dy t ht).const_mul κ), he⟩
  have lip : LipschitzOnWith ⟨b, hb⟩ f (Icc l r) := by
    refine Convex.lipschitzOnWith_of_nnnorm_deriv_le ?_ ?_ (convex_Icc _ _)
    · intro t ht
      obtain ⟨_, hd, _⟩ := df t ht
      exact hd.differentiableAt
    · intro t ht
      obtain ⟨_, hd, he⟩ := df t ht
      change ‖deriv f t‖ ≤ b
      rw [Real.norm_eq_abs, hd.deriv]
      exact he
  have zero : f u = 0 := by simp [f, unit, tilt]
  have est := lip.dist_le_mul v hv u hu
  rw [Real.dist_eq, Real.dist_eq, zero, sub_zero] at est
  exact est

/-- A pointwise test for the peak value. The gap controls the cost of
the displacement in time, without differentiating a maximizing time. -/
theorem peak_loss {l r u v m b q κ x F : ℝ} {Y V D : ℝ → ℝ}
    (hu : u ∈ Icc l r) (hv : v ∈ Icc l r) (hm : 0 < m) (hb : 0 ≤ b)
    (gap : b*b < 2*m*(q-0.05)) (hp : 0 < 1+κ*x)
    (unit : Y u = 1) (flat : V u = 0) (tilt : D u = -κ)
    (dy : ∀ t ∈ Icc l r, HasDerivAt Y (V t) t)
    (curve : ∀ t ∈ Icc l r, ∃ w, HasDerivAt V w t ∧ w ≤ -m)
    (dd : ∀ t ∈ Icc l r, ∃ d, HasDerivAt D d t ∧ |d + κ * V t| ≤ b)
    (rem : (1+κ*x)*F + κ * D v ≤ -q) :
    Y v + x*(D v+x*F) ≤ majorant κ x := by
  have drop := time_loss hu hv unit flat dy curve
  have var := variation_bound hu hv hb unit tilt dy dd
  have cross : x * (D v + κ * Y v) ≤ |x| * (b * |v-u|) := by
    apply (le_abs_self _).trans
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left var (abs_nonneg _)
  have bound : |x| * (b * |v-u|) ≤ m / 2 * (v-u) ^ 2 + (q-0.05) * x ^ 2 := by
    apply le_of_mul_le_mul_left _ hm
    have hs := sq_nonneg (m * |v-u| - b * |x|)
    rw [sub_sq, mul_pow, mul_pow, sq_abs, sq_abs] at hs
    linarith only [hs, mul_le_mul_of_nonneg_right gap.le (sq_nonneg x)]
  rw [majorant, le_div_iff₀ hp]
  linarith only [drop, cross.trans bound, mul_le_mul_of_nonneg_left rem (sq_nonneg x)]

end SDM.Cert.Direct
end
end

-- DirectPeak
section
/-!
# From the signed remainder tests to a short comparison profile

The grid brackets two generally different stationary phases. Its inner
bracket bounds the tilt at the linear peak. Its outer bracket contains
both peaks, so the uniform acceleration and remainder estimates apply
along the whole interval between them.
-/

noncomputable section
open Set SDM.Excursion SDM.Shooting
namespace SDM.Cert.Direct

variable {p l j T x θ m b q : ℝ} {c : Param} {h s : Trace} {J R : ℝ → ℝ}

private theorem cell_times (hT : 0 < T) (geo : Geometry c m b q) :
    0 < atCell c T c.lo ∧ atCell c T c.lo ≤ atCell c T c.lo0 ∧
    atCell c T c.lo0 ≤ atCell c T c.hi0 ∧ atCell c T c.hi0 ≤ atCell c T c.stop ∧
    atCell c T c.stop ≤ T := by
  obtain ⟨ha, hab, hbd, hde, hen⟩ := geo.idx
  have hn : 0 < (c.n : ℝ) := Nat.cast_pos.mpr
    (ha.trans_le (hab.trans (hbd.le.trans (hde.trans hen))))
  have ht := div_pos hT hn
  have step : Monotone (atCell c T) :=
    fun _ _ hij => mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hij) ht.le
  have last : atCell c T c.n = T := mul_div_cancel₀ _ hn.ne'
  exact ⟨mul_pos (Nat.cast_pos.mpr ha) ht, step hab, step hbd.le, step hde,
    (step hen).trans_eq last⟩

/-- The linear stationary time is in the inner bracket. -/
private theorem linear_window (rates : Rates p l) (hT : 0 < T)
    (hθ : 0 < θ) (flat : SDM.Shooting.velocity p l T θ = 0)
    (data : PairData p l j T x J R h s) (geo : Geometry c m b q)
    (mark : Marks c h s p l T x m b q) :
    θ ∈ Icc (atCell c T c.lo0) (atCell c T c.hi0) := by
  obtain ⟨ha, hab, hbd, _, _⟩ := cell_times hT geo
  have he : 0 < SDM.Shooting.velocity p l T (atCell c T c.lo0) := by
    simpa only [Trace.speed, data.linear.1, data.linear.2, SDM.Shooting.velocity] using mark.early0
  have hl : SDM.Shooting.velocity p l T (atCell c T c.hi0) < 0 := by
    simpa only [Trace.speed, data.linear.1, data.linear.2, SDM.Shooting.velocity] using mark.late0
  exact ⟨le_of_not_gt fun ht => (velocity_after rates hT hθ.le flat.le ht).not_ge he.le,
    le_of_not_gt fun ht => (velocity_before rates hT (ha.le.trans (hab.trans hbd)) flat.ge ht).not_ge
      hl.le⟩

/-- The grid's divided-remainder velocity is exactly the velocity of
the nonlinear state and filter. -/
private theorem velocity_eq (s : Trace) (p x t : ℝ) :
    s.velocity p x t = ProfileFlow.speed p x (s.state x) (s.filter x) t := by
  unfold Trace.velocity Trace.speed Trace.slope Trace.residual Trace.state Trace.filter
    ProfileFlow.speed
  ring

/-- The denominator of the quadratic height bound is positive on the
whole amplitude interval for every certified tilt. -/
theorem majorant_den_pos {κ : ℝ} (hk : |κ| ≤ 1) (hx : x ∈ Icc (-0.18) 0.18) :
    0 < 1 + κ * x := by
  have h : |κ * x| ≤ 0.18 := by
    rw [abs_mul]
    exact (mul_le_mul hk (abs_le.mpr hx) (abs_nonneg _) zero_le_one).trans_eq (one_mul _)
  linarith only [(abs_le.mp h).1]

private theorem peak_value {v : ℝ} (hx : x ∈ Icc (-0.18) 0.18)
    (flat : SDM.Shooting.velocity p l T θ = 0) (unit : slideX p l T θ = 1)
    (data : PairData p l j T x J R h s) (geo : Geometry c m b q)
    (mark : Marks c h s p l T x m b q)
    (ht : θ ∈ Icc (atCell c T c.lo) (atCell c T c.stop))
    (hv : v ∈ Icc (atCell c T c.lo) (atCell c T c.stop))
    (hk : Grid.Holds c.kap (-s.d θ)) :
    s.state x v ≤ majorant (-s.d θ) x := by
  have hy : s.y θ = 1 := by rw [data.linear.1, unit]
  have hz : s.speed p θ = 0 := by rw [Trace.speed, data.linear.1, data.linear.2]; exact flat
  have bd (t : ℝ) (ht' : t ∈ Icc (atCell c T c.lo) (atCell c T c.stop)) :=
    mark.bounds t ht' _ hk
  refine peak_loss (Y := s.y) (V := s.speed p) (D := s.d) (F := s.f v)
    ht hv geo.mp geo.bp mark.gap (majorant_den_pos (geo.tilt _ hk) hx)
    hy hz (neg_neg _).symm (fun t _ => (data.eqS t).dy) ?_ ?_ (bd v hv).2.2
  · intro t ht'
    have eq := data.eqS t
    refine ⟨_, eq.dw.fun_sub (eq.dy.const_mul p), ?_⟩
    linarith only [(bd t ht').1]
  · exact fun t ht' => ⟨_, (data.eqS t).dd, (bd t ht').2.1⟩

/-- The loss estimate at the finite nonlinear peak controls the whole
comparison trajectory. Its origin lies within one horizon of the zero. -/
theorem peak_profile (rates : Rates p l) (hT : 0 < T)
    (mono : Monotone J) (cj : Continuous J) (root : J 0 = 0)
    (hx : x ∈ Icc (-0.18) 0.18) (hne : x ≠ 0) (hθ : 0 < θ)
    (flat : SDM.Shooting.velocity p l T θ = 0) (unit : slideX p l T θ = 1)
    (data : PairData p l j T x J R h s) (geo : Geometry c m b q)
    (mark : Marks c h s p l T x m b q) :
    |-(s.d θ)| ≤ 1 ∧ ∀ u : ℝ, ∃ a v V, u - T ≤ a ∧
      Profile p T x u J (majorant (-(s.d θ))) a v V := by
  obtain ⟨ha, hab, hbd, hde, he⟩ := cell_times hT geo
  have hinner := linear_window rates hT hθ flat data geo mark
  have hk := mark.coversK θ hinner
  refine ⟨geo.tilt _ hk, ?_⟩
  have houter := Icc_subset_Icc hab hde hinner
  have hae := hab.trans (hbd.trans hde)
  have inp := ProfileInput.of_source rates.hp hT (by linarith only [hx.1]) hne cj mono root
  have f : FiniteProfile p T x (atCell c T c.stop) (source J x)
      (h.state x) (h.filter x) (s.state x) (s.filter x) :=
    ⟨inp, data.hold, data.slide _, ⟨ha.le.trans hae, he⟩, mark.holdPos, mark.holdNeg.le⟩
  let Y := ProfileFlow.speed p x (s.state x) (s.filter x)
  have hpos : 0 < Y (atCell c T c.lo) := by simpa only [velocity_eq] using mark.early
  have hneg : Y (atCell c T c.stop) < 0 := by simpa only [velocity_eq] using mark.late
  obtain ⟨σ, hσ, hz⟩ := intermediate_value_Ioo' hae
    (f.slide.speed_cont.mono (Icc_subset_Icc ha.le le_rfl))
    (show (0 : ℝ) ∈ Ioo (Y (atCell c T c.stop)) (Y (atCell c T c.lo)) from ⟨hneg, hpos⟩)
  have bound := peak_value hx flat unit data geo mark houter (Ioo_subset_Icc_self hσ) hk
  obtain ⟨d, y, w, e⟩ := f.extend
  intro u
  have comp := e.align (M := fun _ => s.state x σ)
    ⟨ha.trans hσ.1, hσ.2.le⟩ hz rfl u
  refine ⟨u - d, fun t => y (-(u - d) + t), fun t => w (-(u - d) + t),
    sub_le_sub_left e.time.2.le u, ?_⟩
  exact { comp with peak := fun t hut => (comp.peak t hut).trans bound }

end SDM.Cert.Direct
end
end

-- CoarseDefs
section
/-! ## Outward rounded comparison on the complete orbit -/
namespace SDM.Coarse

def S : ℕ := 1000000000000

noncomputable def val (n : ℕ) : ℝ := n / (S : ℝ)

def up (a b : ℕ) : ℕ := a/b + 1

/-- The three parameters are scaled by S, as are the inputs and outputs. -/
def response (isUp : Bool) (g P K v : ℕ) : ℕ :=
  let a := 24*S^3*g
  let b := 12*S^2*g*(g-S)
  let c := 4*S*g*(g-S)*(g-2*S)
  let d := g*(g-S)*(g-2*S)*(g-3*S)
  let den := 24*S^7
  if isUp then
    let w := min S (up (v * (a*S^3 + v^2*c*S - v*b*S^2)) den)
    up (S*K*w) (S*S-P*w)
  else
    let w := up (v * (a*S^3 + v*(b*S^2 + v*(c*S+v*d)))) den
    up (S*K*w) (S*S+P*w)

end SDM.Coarse
end

-- CoarseSweep
section
namespace SDM.Coarse

def subLoss (upward : Bool) (p V : ℕ) := if upward then p-V else p+V

def backStep (a D Q V e : ℕ) := min a (up (S * (S*e + D*V)) (S*S-D*Q))

def back (a D Q V : ℕ) : ℕ → ℕ → List ℕ → List ℕ
  | 0, _, L => L
  | n+1, e, L =>
    let r := backStep a D Q V e
    back a D Q V n r (r :: L)

def drive (F : ℕ → ℕ) : List ℕ → ℕ
  | [] => 0
  | e::_ => F e

def updateY (D z Y V : ℕ) := Y + up (D * (V*S-z*Y)) (S*S)
def updateV (D V w : ℕ) := up (S*V+D*w) (S+D)

def front (upward : Bool) (p D : ℕ) (F : ℕ → ℕ) :
    ℕ → List ℕ → ℕ → ℕ → Option ℕ
  | 0, _, _, _ => none
  | n+1, L, Y, V =>
    let z := subLoss upward p V
    let w := drive F L
    if z = 0 ∨ V < w then none
    else if V*S ≤ z*Y then some Y
    else front upward p D F n L.tail (updateY D z Y V) (updateV D V w)

def sweep (upward : Bool) (p₀ p₁ n D : ℕ) (F : ℕ → ℕ) (a : ℕ) : Option ℕ :=
  let V := F a
  let Q := subLoss upward p₁ V
  if D*Q < S*S then
    front upward p₀ D F (2*n) (back a D Q V n 0 []) 0 V
  else none

end SDM.Coarse
end

-- CoarseRuns
section
/-! ## Exact output of each complete excursion sweep -/
namespace SDM.Coarse

set_option maxRecDepth 200000
set_option maxHeartbeats 10000000
set_option Elab.async false

theorem sweep7_0 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      1000000000000 = some 605303145084 := by decide +kernel

theorem sweep7_1 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      605303145084 = some 367586323493 := by decide +kernel

theorem sweep7_2 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      367586323493 = some 407385028809 := by decide +kernel

theorem sweep7_3 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      407385028809 = some 295849534154 := by decide +kernel

theorem sweep7_4 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      295849534154 = some 333090149433 := by decide +kernel

theorem sweep7_5 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      333090149433 = some 259032153254 := by decide +kernel

theorem sweep7_6 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      259032153254 = some 292195733724 := by decide +kernel

theorem sweep7_7 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      292195733724 = some 235919187669 := by decide +kernel

theorem sweep7_8 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      235919187669 = some 265874491082 := by decide +kernel

theorem sweep7_9 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      265874491082 = some 219878267965 := by decide +kernel

theorem sweep7_10 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      219878267965 = some 247399897241 := by decide +kernel

theorem sweep7_11 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      247399897241 = some 208046924268 := by decide +kernel

theorem sweep7_12 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      208046924268 = some 233700378362 := by decide +kernel

theorem sweep7_13 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      233700378362 = some 198960028917 := by decide +kernel

theorem sweep7_14 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      198960028917 = some 223138606002 := by decide +kernel

theorem sweep7_15 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      223138606002 = some 191768658507 := by decide +kernel

theorem sweep7_16 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      191768658507 = some 214770897374 := by decide +kernel

theorem sweep7_17 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      214770897374 = some 185954852953 := by decide +kernel

theorem sweep7_18 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      185954852953 = some 208002772124 := by decide +kernel

theorem sweep7_19 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      208002772124 = some 181176446574 := by decide +kernel

theorem sweep7_20 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      181176446574 = some 202431617895 := by decide +kernel

theorem sweep7_21 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      202431617895 = some 177191762009 := by decide +kernel

theorem sweep7_22 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      177191762009 = some 197786406681 := by decide +kernel

theorem sweep7_23 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      197786406681 = some 173833687043 := by decide +kernel

theorem sweep7_24 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      173833687043 = some 193872521326 := by decide +kernel

theorem sweep7_25 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      193872521326 = some 170979012656 := by decide +kernel

theorem sweep7_26 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      170979012656 = some 190546238364 := by decide +kernel

theorem sweep7_27 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      190546238364 = some 168534676697 := by decide +kernel

theorem sweep7_28 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      168534676697 = some 187698896886 := by decide +kernel

theorem sweep7_29 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      187698896886 = some 166428939331 := by decide +kernel

theorem sweep7_30 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      166428939331 = some 185246687579 := by decide +kernel

theorem sweep7_31 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      185246687579 = some 164605523627 := by decide +kernel

theorem sweep7_32 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      164605523627 = some 183123849851 := by decide +kernel

theorem sweep7_33 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      183123849851 = some 163020096385 := by decide +kernel

theorem sweep7_34 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      163020096385 = some 181278575717 := by decide +kernel

theorem sweep7_35 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      181278575717 = some 161636411900 := by decide +kernel

theorem sweep7_36 :
    sweep true 78491899533 78491899534 140 82060909684 (response true 3311370000000 368421350740 49570299154)
      161636411900 = some 179668515095 := by decide +kernel

theorem sweep7_37 :
    sweep false 78491899533 78491899534 140 82060909684 (response false 3311370000000 368421350739 49570299154)
      179668515095 = some 160424838459 := by decide +kernel

theorem sweep27_0 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      1000000000000 = some 363426359012 := by decide +kernel

theorem sweep27_1 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      363426359012 = some 368202731429 := by decide +kernel

theorem sweep27_2 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      368202731429 = some 287209389941 := by decide +kernel

theorem sweep27_3 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      287209389941 = some 297778227961 := by decide +kernel

theorem sweep27_4 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      297778227961 = some 250390679752 := by decide +kernel

theorem sweep27_5 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      250390679752 = some 261706822670 := by decide +kernel

theorem sweep27_6 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      261706822670 = some 227904786927 := by decide +kernel

theorem sweep27_7 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      227904786927 = some 239090635529 := by decide +kernel

theorem sweep27_8 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      239090635529 = some 212544975835 := by decide +kernel

theorem sweep27_9 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      212544975835 = some 223444361191 := by decide +kernel

theorem sweep27_10 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      223444361191 = some 201373441795 := by decide +kernel

theorem sweep27_11 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      201373441795 = some 211979065259 := by decide +kernel

theorem sweep27_12 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      211979065259 = some 192886899575 := by decide +kernel

theorem sweep27_13 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      192886899575 = some 203194656861 := by decide +kernel

theorem sweep27_14 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      203194656861 = some 186242178515 := by decide +kernel

theorem sweep27_15 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      186242178515 = some 196290667760 := by decide +kernel

theorem sweep27_16 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      196290667760 = some 180906624281 := by decide +kernel

theorem sweep27_17 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      180906624281 = some 190733221742 := by decide +kernel

theorem sweep27_18 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      190733221742 = some 176558133076 := by decide +kernel

theorem sweep27_19 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      176558133076 = some 186195343507 := by decide +kernel

theorem sweep27_20 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      186195343507 = some 172972059466 := by decide +kernel

theorem sweep27_21 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      172972059466 = some 182447583232 := by decide +kernel

theorem sweep27_22 :
    sweep true 31725963042 31725963043 70 288788263639 (response true 3200000000000 122474452338 27352828902)
      182447583232 = some 169984247832 := by decide +kernel

theorem sweep27_23 :
    sweep false 31725963042 31725963043 70 288788263639 (response false 3200000000000 122474452337 27352828902)
      169984247832 = some 179321413082 := by decide +kernel

end SDM.Coarse
end

-- CoarseRound
section
/-!
# Outward rounding in the backward and forward sweeps

All state variables, coefficients and step lengths represent multiples
of 1/S. The integer quotient is only used with a positive denominator.
-/

noncomputable section
namespace SDM.Coarse

private theorem scale_pos : 0 < (S : ℝ) := by norm_num [S]

/-- The integer rule adds one even in the case of exact division. -/
private theorem round_upper (a : ℕ) {b : ℕ} (hb : 0 < b) :
    (a : ℝ) ≤ (b : ℝ) * up a b := by
  exact_mod_cast (Nat.lt_mul_div_succ a hb).le

theorem val_nonneg (x : ℕ) : 0 ≤ val x := by
  unfold val
  positivity

theorem val_mono : Monotone val := by
  intro x y h
  exact div_le_div_of_nonneg_right (Nat.cast_le.mpr h) scale_pos.le

@[simp] theorem val_zero : val 0 = 0 := by simp [val]

def orientation (u : Bool) : ℝ := if u then 1 else -1

/-- Truncation at zero is harmless for the upper bound. -/
theorem loss_hi (u : Bool) (p V : ℕ) :
    val p - orientation u * val V ≤ val (subLoss u p V) := by
  cases u with
  | false => simp [subLoss, orientation, val, add_div]
  | true =>
    simp only [subLoss, orientation, if_true, one_mul]
    rcases le_total V p with h | h
    · simp only [val, Nat.cast_sub h, sub_div, le_refl]
    · exact (sub_nonpos.mpr (val_mono h)).trans (val_nonneg _)

/-- The lower bound is only needed when the sweep accepts the loss. -/
theorem loss_lo {u : Bool} {p V : ℕ} (hz : subLoss u p V ≠ 0) :
    val (subLoss u p V) ≤ val p - orientation u * val V := by
  cases u with
  | false => simp [subLoss, orientation, val, add_div]
  | true =>
    have h := Nat.sub_ne_zero_iff_lt.mp (show p - V ≠ 0 from hz)
    simp [subLoss, orientation, val, Nat.cast_sub h.le, sub_div]

theorem small_step {D Q : ℕ} (h : D * Q < S * S) :
    val D * val Q < 1 := by
  unfold val
  rw [div_mul_div_comm, div_lt_iff₀ (mul_pos scale_pos scale_pos), one_mul]
  exact_mod_cast h

/-- A backward step either saturates at the cap or rounds the implicit
linear update outward. -/
theorem back_eq {D Q : ℕ} (a V e : ℕ) (h : D * Q < S * S) :
    backStep a D Q V e ≤ a ∧
    (backStep a D Q V e = a ∨ val e + val D * val V ≤
      (1 - val D * val Q) * val (backStep a D Q V e)) := by
  unfold backStep
  refine ⟨min_le_left _ _, ?_⟩
  rcases le_total a (up (S * (S * e + D * V)) (S * S - D * Q)) with ha | ha
  · exact Or.inl (min_eq_left ha)
  right
  rw [min_eq_right ha]
  have bound := round_upper (S * (S * e + D * V)) (Nat.sub_pos_of_lt h)
  rw [Nat.cast_sub h.le] at bound
  simp only [Nat.cast_mul, Nat.cast_add] at bound
  have hs := scale_pos
  unfold val
  field_simp
  linarith only [bound]

/-- Below the stopping barrier the integer subtraction is exact. -/
theorem front_y {D z V Y : ℕ} (h : z * Y ≤ V * S) :
    val Y + val D * (val V - val z * val Y) ≤ val (updateY D z Y V) := by
  have hs := scale_pos
  have hS : 0 < S := by exact_mod_cast hs
  have bound := round_upper (D * (V * S - z * Y)) (Nat.mul_pos hS hS)
  rw [Nat.cast_mul, Nat.cast_sub h] at bound
  simp only [Nat.cast_mul] at bound
  unfold val updateY
  rw [Nat.cast_add, add_div, add_le_add_iff_left]
  field_simp
  linarith only [bound]

theorem front_v (D V w : ℕ) :
    val V + val D * val w ≤ (1 + val D) * val (updateV D V w) := by
  have hs := scale_pos
  have hS : 0 < S := by exact_mod_cast hs
  have bound := round_upper (S * V + D * w) (Nat.add_pos_left hS D)
  simp only [Nat.cast_mul, Nat.cast_add] at bound
  unfold val updateV
  field_simp
  linarith only [bound]

theorem barrier_iff {V z Y : ℕ} :
    V * S ≤ z * Y ↔ val V ≤ val z * val Y := by
  have hs := scale_pos
  unfold val
  constructor
  · intro h
    field_simp
    exact_mod_cast h
  · intro h
    field_simp at h
    exact_mod_cast h

end SDM.Coarse
end
end

-- BackCell
section
/-! ## Bounds on complete trajectories

A constant upper bound on the input also bounds the filter over the
whole line. Given a filter bound, the state equation limits how far
below its terminal lower bound the state could have been one step ago.
-/

noncomputable section
open Set Filter MeasureTheory
namespace SDM.Excursion

variable {T p σ a h V Q e r : ℝ} {y W : ℝ → ℝ}

/-- Subtract the input cap and send the initial time to minus infinity. -/
theorem Complete.filter_cap (f : Complete T p σ 1 y W)
    (force : ∀ᵐ t : ℝ, ∃ w : ℝ, HasDerivAt W w t ∧ w + W t ≤ V) :
    ∀ t, W t ≤ V := by
  obtain ⟨M, hm⟩ := f.bounded
  intro t
  apply sub_nonpos.mp
  refine Complete.past_filter (f := fun s => W s - V) (M := M - V) one_pos ?_ ?_ ?_
  · exact fun s => sub_le_sub_right ((le_abs_self _).trans (hm s).2) V
  · intro s hs
    have hc : AbsolutelyContinuousOnInterval (fun _ : ℝ => V) s t :=
      ContDiffOn.absolutelyContinuousOnInterval (by fun_prop)
    exact (f.acW s t hs).fun_sub hc
  · filter_upwards [force] with s hs _
    obtain ⟨w, hd, hw⟩ := hs
    exact ⟨w, hd.sub_const V, by linarith only [hw]⟩

/-- A single backward step. We stop at the first return to the level
-e after the minimum, so the slope estimate is used only where y is
negative. The coefficient p - σV may itself be negative. -/
theorem Complete.back_cell (f : Complete T p σ 1 y W) (hh : 0 ≤ h) (hv : 0 ≤ V)
    (w : ∀ s, W s ≤ V) (hq : 0 ≤ Q) (hq' : p - σ * V ≤ Q) (small : h * Q < 1)
    (he : 0 ≤ e) (start : -y a ≤ e) (hr : e + h * V ≤ (1 - h * Q) * r) :
    ∀ s ∈ Icc (a - h) a, -y s ≤ r := by
  obtain ⟨m, hm, hmin⟩ := isCompact_Icc.exists_isMinOn
    (nonempty_Icc.mpr (sub_le_self a hh)) f.cy.continuousOn
  suffices bound : -y m ≤ r from fun _ hs => (neg_le_neg (hmin hs)).trans bound
  apply le_of_mul_le_mul_left _ (sub_pos.mpr small)
  rcases le_or_gt (-y m) e with hme | hme
  · exact (mul_le_mul_of_nonneg_left hme (sub_pos.mpr small).le).trans
      ((mul_le_of_le_one_left he (sub_le_self _ (mul_nonneg hh hq))).trans
        ((le_add_of_nonneg_right (mul_nonneg hh hv)).trans hr))
  let A := Icc m a ∩ y ⁻¹' Ici (-e)
  have hc : IsCompact A := isCompact_Icc.inter_right (isClosed_Ici.preimage f.cy)
  have ha : a ∈ A := ⟨⟨hm.2, le_rfl⟩, show -e ≤ y a by linarith only [start]⟩
  obtain ⟨b, hb, hfirst⟩ := hc.exists_isMinOn ⟨a, ha⟩ continuousOn_id
  have hyb : -e ≤ y b := hb.2
  have hmb : m < b := hb.1.1.lt_of_ne (by rintro rfl; linarith only [hyb, hme])
  obtain ⟨u, hu, hd⟩ := exists_hasDerivAt_eq_slope y
    (fun s => -p * y s + W s * (1 + σ * y s)) hmb f.cy.continuousOn (fun s _ => f.dy s)
  have hua := hu.2.le.trans hb.1.2
  have hmu : y m ≤ y u := hmin ⟨hm.1.trans hu.1.le, hua⟩
  have hyu : y u < -e := by
    by_contra! hn
    exact hu.2.not_ge (hfirst (show u ∈ A from ⟨⟨hu.1.le, hua⟩, hn⟩))
  have slope : (y b - y m) / (b - m) ≤ V + Q * (-y m) := by
    rw [← hd]
    linarith only [mul_le_mul_of_nonneg_right (w u) (f.pos u).le,
      mul_le_mul_of_nonneg_right hq' (neg_nonneg.mpr (hyu.le.trans (neg_nonpos.mpr he))),
      mul_le_mul_of_nonneg_left (neg_le_neg hmu) hq]
  have len : b - m ≤ h := by linarith only [hb.1.2, hm.1]
  have step := ((div_le_iff₀ (sub_pos.mpr hmb)).mp slope).trans
    (mul_le_mul_of_nonneg_left len (add_nonneg hv (mul_nonneg hq (he.trans hme.le))))
  linarith only [step, hyb, hr]

end SDM.Excursion
end
end

-- CoarseBack
section
/-! ## Backward bounds up to a zero

Each entry covers the interval from its own left endpoint all the way
to the zero at b. The oldest bound comes first, in the order used by
the forward sweep.
-/

noncomputable section
open Set SDM.Excursion
namespace SDM.Coarse

def Envelope (a D : ℕ) (y : ℝ → ℝ) (b : ℝ) (L : List ℕ) : Prop :=
  ∀ (j : ℕ) (hj : j < L.length), L[j] ≤ a ∧
    ∀ s ∈ Icc (b - (L.length - j : ℕ) * val D) b, -y s ≤ val L[j]

variable {T p b : ℝ} {y W : ℝ → ℝ} {u : Bool} {p₁ D V a : ℕ}

private theorem Envelope.prepend {L : List ℕ} {r : ℕ} (env : Envelope a D y b L)
    (hr : r ≤ a) (bound : ∀ s ∈ Icc (b - ((r :: L).length : ℝ) * val D) b, -y s ≤ val r) :
    Envelope a D y b (r :: L) := by
  intro j hj
  cases j with
  | zero => simpa only [Nat.sub_zero, List.getElem_cons_zero] using And.intro hr bound
  | succ j =>
    have hj' : j < L.length := Nat.lt_of_succ_lt_succ hj
    simpa only [List.getElem_cons_succ, List.length_cons, Nat.succ_sub_succ_eq_sub] using env j hj'

/-- Extend the running bound one step farther into the past. If the
integer update hits the global cap, no slope estimate is needed. -/
private theorem extend_back (f : Complete T p (orientation u) 1 y W) (hp : p ≤ val p₁)
    (cap : ∀ s, -y s ≤ val a) (hw : ∀ s, W s ≤ val V)
    (small : D * subLoss u p₁ V < S * S) {e : ℕ} {c : ℝ} (hcb : c ≤ b)
    (prev : ∀ s ∈ Icc c b, -y s ≤ val e) :
    ∀ s ∈ Icc (c - val D) b, -y s ≤ val (backStep a D (subLoss u p₁ V) V e) := by
  rcases (back_eq a V e small).2 with hit | step
  · rw [hit]
    exact fun s _ => cap s
  have hq := (sub_le_sub_right hp (orientation u * val V)).trans (loss_hi u p₁ V)
  have hd := val_nonneg D
  have hv := val_nonneg V
  have hl := val_nonneg (subLoss u p₁ V)
  intro s hs
  rcases le_total s c with hsc | hcs
  · exact f.back_cell hd hv hw hl hq (small_step small) (val_nonneg e)
      (prev c ⟨le_rfl, hcb⟩) step s ⟨hs.1, hsc⟩
  · exact (prev s ⟨hcs, hs.2⟩).trans
      (((le_add_of_nonneg_right (mul_nonneg hd hv)).trans step).trans
        (mul_le_of_le_one_left (val_nonneg _) (sub_le_self _ (mul_nonneg hd hl))))

private theorem back_acc (f : Complete T p (orientation u) 1 y W) (hp : p ≤ val p₁)
    (cap : ∀ s, -y s ≤ val a) (hw : ∀ s, W s ≤ val V)
    (small : D * subLoss u p₁ V < S * S) (n e : ℕ) (L : List ℕ)
    (env : Envelope a D y b L)
    (prev : ∀ s ∈ Icc (b - (L.length : ℝ) * val D) b, -y s ≤ val e) :
    let M := back a D (subLoss u p₁ V) V n e L
    M.length = L.length + n ∧ Envelope a D y b M := by
  induction n generalizing e L with
  | zero => exact ⟨rfl, env⟩
  | succ n ih =>
    let r := backStep a D (subLoss u p₁ V) V e
    have hcb := sub_le_self b (mul_nonneg (Nat.cast_nonneg L.length) (val_nonneg D))
    have next : ∀ s ∈ Icc (b - ((r :: L).length : ℝ) * val D) b, -y s ≤ val r := by
      rw [List.length_cons, Nat.cast_add, Nat.cast_one, add_mul, one_mul, ← sub_sub]
      exact extend_back f hp cap hw small hcb prev
    obtain ⟨len, out⟩ := ih r (r :: L) (env.prepend (back_eq a V e small).1 next) next
    rw [back]
    refine ⟨len.trans ?_, out⟩
    rw [List.length_cons]
    omega

/-- The backward sweep from a zero gives n bounds, each covering the
full suffix of its time window, at the indicated integer scale. -/
theorem back_bound (f : Complete T p (orientation u) 1 y W) (hp : p ≤ val p₁)
    (cap : ∀ s, -y s ≤ val a) (hw : ∀ s, W s ≤ val V)
    (small : D * subLoss u p₁ V < S * S) (zero : y b = 0) (n : ℕ) :
    let L := back a D (subLoss u p₁ V) V n 0 []
    L.length = n ∧ Envelope a D y b L := by
  have env : Envelope a D y b [] := by simp [Envelope]
  have prev : ∀ s ∈ Icc (b - (([] : List ℕ).length : ℝ) * val D) b, -y s ≤ val 0 := by
    simp [zero]
  simpa only [List.length_nil, zero_add] using back_acc f hp cap hw small n 0 [] env prev

end SDM.Coarse
end
end

-- Drives
section
noncomputable section
open MeasureTheory Set
namespace SDM.Coarse

def Drives (F : ℕ → ℕ) (D : ℕ) (W : ℝ → ℝ) (b t : ℝ) (L : List ℕ) : Prop :=
  ∀ j : ℕ, ∀ᵐ s : ℝ, s ∈ Ioo (b + j * val D) t →
    ∃ u : ℝ, HasDerivAt W u s ∧ u + W s ≤ val (drive F (L.drop j))

end SDM.Coarse
end
end

-- FrontCell
section
/-!
# One-step upper bounds on a nonnegative excursion

On a cell, a constant bound on the input controls the filter everywhere
and improves its endpoint estimate. A straight line then bounds the state
using the filter ceiling and a lower bound on the damping coefficient.
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM.Excursion.Complete

variable {T p σ a t h V w z Y : ℝ} {y W : ℝ → ℝ}

/-- The endpoint inequality uses the lower bound 1 + h for exp h
only when the filter exceeds the input ceiling w. -/
theorem filter_cell (f : Complete T p σ 1 y W) (start : W a ≤ V) (ha : a ≤ t) (hw : w ≤ V)
    (force : ∀ᵐ s : ℝ, s ∈ Ioo a t → ∃ u : ℝ, HasDerivAt W u s ∧ u + W s ≤ w) :
    (∀ s ∈ Icc a t, W s ≤ V) ∧
    (∀ h : ℝ, 0 ≤ h → a + h ≤ t → (1 + h) * W (a + h) ≤ V + h * w) := by
  have ac : AbsolutelyContinuousOnInterval (fun s => W s - w) a t :=
    (f.acW a t ha).fun_sub (ContDiffOn.absolutelyContinuousOnInterval (by fun_prop))
  have bound (s : ℝ) (hs : s ∈ Icc a t) : (1 + (s - a)) * (W s - w) ≤ V - w := by
    rcases le_total (W s) w with h | h
    · exact (mul_nonpos_of_nonneg_of_nonpos
        (add_nonneg zero_le_one (sub_nonneg.mpr hs.1)) (sub_nonpos.mpr h)).trans
        (sub_nonneg.mpr hw)
    have ac' : AbsolutelyContinuousOnInterval (fun u => W u - w) a s := by
      apply ac.mono
      rw [uIcc_of_le hs.1, uIcc_of_le ha]
      exact Icc_subset_Icc le_rfl hs.2
    have hd : ∀ᵐ u : ℝ, u ∈ Ioo a s → ∃ d : ℝ,
        HasDerivAt (fun u => W u - w) d u ∧ d + 1 * (W u - w) ≤ 0 := by
      filter_upwards [force] with u hu hus
      obtain ⟨d, hd, hl⟩ := hu ⟨hus.1, hus.2.trans_le hs.2⟩
      exact ⟨d, hd.sub_const w, by linarith only [hl]⟩
    have hc : (W s - w) * exp s ≤ (W a - w) * exp a := by
      simpa only [one_mul] using AEStability.ac_comparison hs.1 ac' hd
    have hl : 1 + (s - a) ≤ exp (s - a) := by rw [add_comm]; exact add_one_le_exp _
    refine (mul_le_mul_of_nonneg_right hl (sub_nonneg.mpr h)).trans ?_
    rw [mul_comm, exp_sub, ← mul_div_assoc, div_le_iff₀ (exp_pos _)]
    exact hc.trans (mul_le_mul_of_nonneg_right (sub_le_sub start le_rfl) (exp_pos _).le)
  constructor
  · intro s hs
    rcases le_total (W s) w with h | h
    · exact h.trans hw
    · linarith only [bound s hs, mul_nonneg (sub_nonneg.mpr hs.1) (sub_nonneg.mpr h)]
  · intro h hh ht
    linarith only [bound (a + h) ⟨le_add_of_nonneg_right hh, ht⟩]

/-- Any line starting at Y with nonnegative slope at least V − zY
is a supersolution while y is nonnegative. -/
private theorem front_line {d : ℝ} (f : Complete T p σ 1 y W)
    (hV : ∀ s ∈ Icc a t, W s ≤ V) (hy : ∀ s ∈ Icc a t, 0 ≤ y s)
    (hz : 0 ≤ z) (hz' : z ≤ p - σ * V) (start : y a ≤ Y)
    (slope : V - z * Y ≤ d) (hd : 0 ≤ d) (ha : a ≤ t) :
    ∀ s ∈ Icc a t, y s ≤ Y + (s - a) * d := by
  let D (s : ℝ) := y s - (Y + (s - a) * d)
  let F (s : ℝ) := D s * exp (z * s)
  have df (s : ℝ) : HasDerivAt F
      ((-p * y s + W s * (1 + σ * y s) - d + z * D s) * exp (z * s)) s := by
    have dl : HasDerivAt (fun u => Y + (u - a) * d) d s := by
      simpa only [one_mul] using (((hasDerivAt_id' s).sub_const a).mul_const d).const_add Y
    refine (((f.dy s).fun_sub dl).fun_mul ((hasDerivAt_id' s).const_mul z).exp).congr_deriv ?_
    unfold D
    ring
  have anti : AntitoneOn F (Icc a t) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc a t)
      (fun s _ => (df s).continuousAt.continuousWithinAt)
      (fun s _ => (df s).differentiableAt.differentiableWithinAt) ?_
    rw [interior_Icc]
    intro s hs
    have hs' := Ioo_subset_Icc_self hs
    have hw := mul_le_mul_of_nonneg_right (hV s hs') (f.pos s).le
    have hzy := mul_le_mul_of_nonneg_right hz' (hy s hs')
    have hzd := mul_nonneg hz (mul_nonneg (sub_nonneg.mpr hs.1.le) hd)
    rw [(df s).deriv]
    apply mul_nonpos_of_nonpos_of_nonneg _ (exp_pos _).le
    unfold D
    linarith only [slope, hw, hzy, hzd]
  have init : F a ≤ 0 := by
    simpa only [F, D, sub_self, zero_mul, add_zero] using
      mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr start) (exp_pos (z * a)).le
  intro s hs
  exact sub_nonpos.mp (nonpos_of_mul_nonpos_left
    ((anti (left_mem_Icc.mpr ha) hs hs.1).trans init) (exp_pos _))

theorem front_cell (f : Complete T p σ 1 y W)
    (hV : ∀ s ∈ Icc a t, W s ≤ V) (hy : ∀ s ∈ Icc a t, 0 ≤ y s)
    (hz : 0 ≤ z) (hz' : z ≤ p - σ * V) (start : y a ≤ Y)
    (inc : 0 ≤ V - z * Y) (hh : 0 ≤ h) :
    ∀ s ∈ Icc a t, s ≤ a + h → y s ≤ Y + h * (V - z * Y) := by
  intro s hs hs'
  have hb := le_min (hs.1.trans hs.2) (le_add_of_nonneg_right hh)
  have sub : Icc a (min t (a + h)) ⊆ Icc a t := Icc_subset_Icc le_rfl (min_le_left _ _)
  have bound := f.front_line (fun u hu => hV u (sub hu)) (fun u hu => hy u (sub hu))
    hz hz' start le_rfl inc hb s ⟨hs.1, le_min hs.2 hs'⟩
  exact bound.trans (add_le_add_right (mul_le_mul_of_nonneg_right (by linarith only [hs']) inc) _)

theorem front_barrier (f : Complete T p σ 1 y W)
    (hV : ∀ s ∈ Icc a t, W s ≤ V) (hy : ∀ s ∈ Icc a t, 0 ≤ y s)
    (hz : 0 ≤ z) (hz' : z ≤ p - σ * V) (start : y a ≤ Y)
    (bar : V ≤ z * Y) (ha : a ≤ t) : y t ≤ Y := by
  simpa only [mul_zero, add_zero] using
    f.front_line hV hy hz hz' start (sub_nonpos.mpr bar) le_rfl ha t (right_mem_Icc.mpr ha)

end SDM.Excursion.Complete
end
end

-- CoarseFront
section
/-!
# Certifying the forward sweep

A successful computation ends at a barrier. Every intermediate state
ceiling is bounded by the returned integer, so the same certificate
covers terminal times strictly inside a cell.
-/

noncomputable section
open Set MeasureTheory SDM.Excursion
namespace SDM.Coarse

/-- Every successful continuation preserves the current state ceiling. -/
theorem front_le {u : Bool} {p₀ D n Y V R : ℕ} {L : List ℕ} {F : ℕ → ℕ}
    (run : front u p₀ D F n L Y V = some R) : Y ≤ R := by
  induction n generalizing L Y V with
  | zero => simp [front] at run
  | succ n ih =>
    rw [front] at run
    split at run
    · contradiction
    split at run
    · exact (Option.some.inj run).le
    · exact (Nat.le_add_right _ _).trans (ih run)

/-- Advancing the origin by one cell consumes one entry of the forcing list. -/
theorem Drives.next {D : ℕ} {L : List ℕ} {F : ℕ → ℕ} {W : ℝ → ℝ} {b t : ℝ}
    (drive_ok : Drives F D W b t L) : Drives F D W (b + val D) t L.tail := by
  intro j
  have he : b + val D + j * val D = b + (↑(j + 1) : ℝ) * val D := by
    push_cast
    ring
  rw [List.drop_tail, he]
  exact drive_ok (j + 1)

/-- On any nonnegative portion of the excursion, a successful sweep
certifies a state bound at the terminal time. -/
theorem front_bound {T p b t : ℝ} {y W : ℝ → ℝ} {u : Bool} {p₀ D n Y V R : ℕ}
    {L : List ℕ} {F : ℕ → ℕ} (f : Complete T p (orientation u) 1 y W)
    (hp : val p₀ ≤ p) (drive_ok : Drives F D W b t L) (hb : b ≤ t)
    (hy : ∀ s ∈ Icc b t, 0 ≤ y s) (sY : y b ≤ val Y) (sV : W b ≤ val V)
    (run : front u p₀ D F n L Y V = some R) : y t ≤ val R := by
  induction n generalizing b L Y V with
  | zero => simp [front] at run
  | succ n ih =>
    rw [front] at run
    split at run
    · contradiction
    rename_i valid
    obtain ⟨hz, hw⟩ := not_or.mp valid
    have lower := (loss_lo hz).trans (sub_le_sub hp le_rfl)
    have force := drive_ok 0
    rw [Nat.cast_zero, zero_mul, add_zero, List.drop_zero] at force
    obtain ⟨hV, step⟩ := f.filter_cell sV hb (val_mono (not_lt.mp hw)) force
    split at run
    · rename_i bar
      obtain rfl := Option.some.inj run
      exact f.front_barrier hV hy (val_nonneg _) lower sY (barrier_iff.mp bar) hb
    · rename_i rise
      have inc : 0 ≤ val V - val (subLoss u p₀ V) * val Y :=
        sub_nonneg.mpr (not_le.mp (mt barrier_iff.mpr rise)).le
      have hY (s : ℝ) (hs : s ∈ Icc b t) (limit : s ≤ b + val D) :
          y s ≤ val (updateY D (subLoss u p₀ V) Y V) :=
        (f.front_cell hV hy (val_nonneg _) lower sY inc (val_nonneg D) s hs limit).trans
          (front_y (not_le.mp rise).le)
      rcases le_total t (b + val D) with early | full
      · exact (hY t ⟨hb, le_rfl⟩ early).trans (val_mono (front_le run))
      · have nextV : W (b + val D) ≤ val (updateV D V (drive F L)) :=
          le_of_mul_le_mul_left ((step (val D) (val_nonneg D) full).trans (front_v D V _))
            (add_pos_of_pos_of_nonneg one_pos (val_nonneg D))
        have hD : b ≤ b + val D := le_add_of_nonneg_right (val_nonneg D)
        exact ih drive_ok.next full (fun s hs => hy s ⟨hD.trans hs.1, hs.2⟩)
          (hY _ ⟨hD, full⟩ le_rfl) nextV run

end SDM.Coarse
end
end

-- CoarseSound
section
/-!
# A signed cap from the two sweeps

At a positive terminal value, work from the last zero b. The backward
list controls the part of each observation window before b. The rest
of the window is nonnegative. Once the list is exhausted the entire
window is nonnegative, so the signed filter input is at most zero.
-/

noncomputable section
open Set MeasureTheory SDM.Excursion
namespace SDM.Coarse

/-- Each entry certifies a bound on the input for all times from the
corresponding cell onward, including any later partial cell. -/
theorem Envelope.drives {T p b t : ℝ} {y W : ℝ → ℝ} {u : Bool} {a D : ℕ}
    {L : List ℕ} {F : ℕ → ℕ} (env : Envelope a D y b L)
    (f : Complete T p (orientation u) 1 y W) (ht : T ≤ L.length * val D)
    (hy : ∀ s ∈ Icc b t, 0 ≤ y s)
    (force : ∀ᵐ t : ℝ, ∃ w : ℝ, HasDerivAt W w t ∧ ∀ e : ℕ, e ≤ a →
      (∀ s ∈ Icc (t - T) t, -y s ≤ val e) → w + W t ≤ val (F e)) :
    Drives F D W b t L := by
  intro j
  rcases lt_or_ge j L.length with hj | hj
  · obtain ⟨small, past⟩ := env j hj
    rw [List.drop_eq_getElem_cons hj, drive]
    filter_upwards [force] with r hr hr'
    obtain ⟨w, hd, hw⟩ := hr
    refine ⟨w, hd, hw _ small ?_⟩
    intro s hs
    rcases le_total s b with hsb | hbs
    · refine past s ⟨?_, hsb⟩
      rw [Nat.cast_sub hj.le]
      linarith only [ht, hr'.1, hs.1]
    · exact (neg_nonpos.mpr (hy s ⟨hbs, hs.2.trans hr'.2.le⟩)).trans (val_nonneg _)
  · rw [List.drop_eq_nil_of_le hj, drive, val_zero]
    filter_upwards [f.force] with r hr hr'
    obtain ⟨w, hd, hw, _⟩ := hr
    have span := ht.trans (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hj) (val_nonneg D))
    have hbr : b ≤ r - T := by linarith only [span, hr'.1]
    refine ⟨w, hd, ?_⟩
    simpa only [one_mul] using hw (fun s hs => hy s ⟨hbr.trans hs.1, hs.2.trans hr'.2.le⟩)

/-- A successful sweep converts a global cap on the opposite deviation
to a global cap on this deviation. The filter ceiling follows from
boundedness on the entire past. -/
theorem sweep_sound {T p : ℝ} {y W : ℝ → ℝ} {u : Bool} {p₀ p₁ n D a R : ℕ}
    {F : ℕ → ℕ} (f : Complete T p (orientation u) 1 y W)
    (hp : val p₀ ≤ p) (hp' : p ≤ val p₁) (ht : T ≤ n * val D)
    (cap : ∀ s, -y s ≤ val a)
    (force : ∀ᵐ t : ℝ, ∃ w : ℝ, HasDerivAt W w t ∧ ∀ e : ℕ, e ≤ a →
      (∀ s ∈ Icc (t - T) t, -y s ≤ val e) → w + W t ≤ val (F e))
    (run : sweep u p₀ p₁ n D F a = some R) : ∀ t, y t ≤ val R := by
  have ceiling (t : ℝ) : W t ≤ val (F a) := by
    obtain ⟨M, hM⟩ := f.bounded
    apply sub_nonpos.mp
    refine Complete.past_filter (f := fun s => W s - val (F a)) (M := M - val (F a))
      one_pos (fun s => sub_le_sub ((le_abs_self _).trans (hM s).2) le_rfl) ?_ ?_
    · exact fun s hs => (f.acW s t hs).fun_sub
        (ContDiffOn.absolutelyContinuousOnInterval (by fun_prop))
    · filter_upwards [force] with s hs _
      obtain ⟨w, hd, hw⟩ := hs
      exact ⟨w, hd.sub_const _, by linarith only [hw a le_rfl (fun r _ => cap r)]⟩
  intro t
  rcases le_or_gt (y t) 0 with ht' | ht'
  · exact ht'.trans (val_nonneg _)
  obtain ⟨b, hb, zero, hy, _⟩ := f.last_pos ht'
  simp only [sweep] at run
  split at run
  · rename_i small
    obtain ⟨len, env⟩ := back_bound f hp' cap ceiling small zero n
    have drive_ok := env.drives f (by rw [len]; exact ht) hy force
    exact front_bound f hp drive_ok hb.le hy (zero.le.trans (val_nonneg _)) (ceiling b) run
  · contradiction

end SDM.Coarse
end
end

-- CoarsePoly
section
/-!
# Outward rounding of the Hill response polynomials

The increasing branch is capped at one. Its natural-number subtraction
can only increase the estimate, even if the cubic expression is evaluated
outside its intended input range. Both bounds hold for every scaled input.
-/

namespace SDM.Coarse

def wUp (g v : ℕ) : ℕ :=
  let a := 24*S^3*g
  let b := 12*S^2*g*(g-S)
  let c := 4*S*g*(g-S)*(g-2*S)
  min S (up (v * (a*S^3 + v^2*c*S - v*b*S^2)) (24*S^7))

def wDown (g v : ℕ) : ℕ :=
  let a := 24*S^3*g
  let b := 12*S^2*g*(g-S)
  let c := 4*S*g*(g-S)*(g-2*S)
  let d := g*(g-S)*(g-2*S)*(g-3*S)
  up (v * (a*S^3 + v*(b*S^2 + v*(c*S+v*d)))) (24*S^7)

theorem wUp_le (g v : ℕ) : wUp g v ≤ S := min_le_left _ _

theorem real_up (a : ℕ) {b : ℕ} (hb : 0 < b) :
    (a : ℝ) / (b : ℝ) ≤ (up a b : ℝ) := by
  rw [div_le_iff₀ (by exact_mod_cast hb), mul_comm, up]
  exact_mod_cast (Nat.lt_mul_div_succ a hb).le

private theorem sub_le_cast (a b : ℕ) : (a : ℝ) - b ≤ ((a - b : ℕ) : ℝ) := by
  rw [sub_le_iff_le_add]
  exact_mod_cast (show a ≤ a - b + b by omega)

variable {g v : ℕ}

theorem poly_up (h3 : 3*S < g) (h4 : g < 4*S) :
    min (1 : ℝ) (val v * (val g - val v * (val g*(val g-1)/2 -
      val v * (val g*(val g-1)*(val g-2)/6)))) ≤ val (wUp g v) := by
  have hs : 0 < S := by omega
  have hs' : 0 < (S : ℝ) := by exact_mod_cast hs
  have hd : 0 < 24*S^7 := by positivity
  have hg₁ : S ≤ g := by omega
  have hg₂ : 2*S ≤ g := by omega
  dsimp only [wUp, val]
  rw [Nat.cast_min, ← min_div_div_right hs'.le, div_self hs'.ne']
  apply min_le_min_left
  refine le_trans ?_ (div_le_div_of_nonneg_right (real_up _ hd) hs'.le)
  rw [le_div_iff₀ hs', le_div_iff₀ (by exact_mod_cast hd), Nat.cast_mul v]
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (sub_le_cast _ _) (Nat.cast_nonneg v))
  simp only [Nat.cast_sub hg₁, Nat.cast_sub hg₂, Nat.cast_mul, Nat.cast_add, Nat.cast_pow,
    Nat.cast_ofNat]
  field_simp
  exact le_of_eq (by ring)

theorem poly_down (h3 : 3*S < g) (h4 : g < 4*S) :
    val v * (val g + val v * (val g*(val g-1)/2 + val v * (val g*(val g-1)*(val g-2)/6 +
      val v * (val g*(val g-1)*(val g-2)*(val g-3)/24)))) ≤ val (wDown g v) := by
  have hs : 0 < S := by omega
  have hs' : 0 < (S : ℝ) := by exact_mod_cast hs
  have hd : 0 < 24*S^7 := by positivity
  have hg₁ : S ≤ g := by omega
  have hg₂ : 2*S ≤ g := by omega
  dsimp only [wDown, val]
  refine le_trans ?_ (div_le_div_of_nonneg_right (real_up _ hd) hs'.le)
  simp only [Nat.cast_sub hg₁, Nat.cast_sub hg₂, Nat.cast_sub h3.le,
    Nat.cast_mul, Nat.cast_add, Nat.cast_pow, Nat.cast_ofNat]
  field_simp
  exact le_of_eq (by ring)

end SDM.Coarse
end

-- CoarseResponse
section
/-!
# Rounding the rational Hill envelopes

The map x ↦ Kx / (1 + c x) preserves order when K is nonnegative
and both denominators are positive. Use c = −P on the upward side
and c = P on the downward side, then round the final quotient up.
-/

noncomputable section
open SDM.Excursion
namespace SDM.Coarse

private theorem scale_pos_real : (0 : ℝ) < S := by norm_num [S]

private theorem val_nonneg_real (n : ℕ) : 0 ≤ val n :=
  div_nonneg (Nat.cast_nonneg n) scale_pos_real.le

/-- The integer denominator d represents the rounded denominator at
scale S². Its strict positivity also validates the final division. -/
private theorem response_bound {K w d : ℕ} {x c : ℝ}
    (hx : x ≤ val w) (hp : 0 < 1 + c * x) (hd : 0 < d)
    (he : (d : ℝ) = (S : ℝ) * S * (1 + c * val w)) :
    val K * x / (1 + c * x) ≤ val (up (S * K * w) d) := by
  have hs := scale_pos_real
  have hd' : (0 : ℝ) < d := by exact_mod_cast hd
  rw [he] at hd'
  have hw := pos_of_mul_pos_right hd' (mul_nonneg hs.le hs.le)
  calc
    _ ≤ val K * val w / (1 + c * val w) := by
      rw [div_le_div_iff₀ hp hw]
      linarith only [mul_le_mul_of_nonneg_left hx (val_nonneg_real K)]
    _ = ((S * K * w : ℕ) : ℝ) / d / S := by
      rw [he]
      unfold val
      push_cast
      field_simp
    _ ≤ _ := div_le_div_of_nonneg_right (real_up _ hd) hs.le

/-- The cap on w keeps the subtractive denominator strictly positive. -/
theorem response_up {g P K v : ℕ} (h3 : 3 * S < g) (h4 : g < 4 * S) (hp : P < S) :
    val K * polyUp (val g) (val v) / (1 - val P * polyUp (val g) (val v)) ≤
      val (response true g P K v) := by
  have hw : P * wUp g v < S * S :=
    (Nat.mul_le_mul_left P (wUp_le g v)).trans_lt
      (Nat.mul_lt_mul_of_pos_right hp (by norm_num [S]))
  have hpoly : polyUp (val g) (val v) ≤ val (wUp g v) := poly_up h3 h4
  rw [sub_eq_add_neg, ← neg_mul]
  refine response_bound (w := wUp g v) (d := S * S - P * wUp g v) hpoly ?_
    (Nat.sub_pos_of_lt hw) ?_
  · have hp' : val P < 1 := (div_lt_one scale_pos_real).mpr (Nat.cast_lt.mpr hp)
    rw [neg_mul, ← sub_eq_add_neg]
    exact sub_pos.mpr ((mul_le_of_le_one_right (val_nonneg_real P)
      (show polyUp (val g) (val v) ≤ 1 from min_le_left _ _)).trans_lt hp')
  · rw [Nat.cast_sub hw.le, neg_mul, ← sub_eq_add_neg, mul_sub, mul_one]
    unfold val
    push_cast
    congr 1
    field_simp [scale_pos_real]
    exact (mul_div_cancel_right₀ _ scale_pos_real.ne').symm

/-- The downward denominator is at least one even for large inputs. -/
theorem response_down {g P K v : ℕ} (h3 : 3 * S < g) (h4 : g < 4 * S) :
    val K * polyDown (val g) (val v) / (1 + val P * polyDown (val g) (val v)) ≤
      val (response false g P K v) := by
  have hpoly : polyDown (val g) (val v) ≤ val (wDown g v) := poly_down h3 h4
  have hs : 0 < S := by norm_num [S]
  have hd : 0 < S * S + P * wDown g v := by positivity
  refine response_bound (w := wDown g v) (d := S * S + P * wDown g v) hpoly ?_ hd ?_
  · have hg : 3 < val g := (lt_div_iff₀ scale_pos_real).mpr (by exact_mod_cast h3)
    have hg₁ : 0 < val g - 1 := by linarith only [hg]
    have hg₂ : 0 < val g - 2 := by linarith only [hg]
    have hg₃ := sub_pos.mpr hg
    have hgn := val_nonneg_real g
    have hv := val_nonneg_real v
    apply add_pos_of_pos_of_nonneg one_pos (mul_nonneg (val_nonneg_real P) _)
    unfold polyDown
    positivity
  · unfold val
    push_cast
    field_simp [scale_pos_real]

end SDM.Coarse
end
end

-- CoarseCap
section
/-! ## Coarse trapping on the whole line, without a size assumption -/
noncomputable section
open Set MeasureTheory Filter SDM.Excursion SDM.Cert
namespace SDM.Coarse

variable {p T : ℝ} {J y W : ℝ → ℝ} {a R p₀ p₁ n D : ℕ}

private theorem upper_sweep (f : Entire p T J y W)
    (hp : val p₀ ≤ p) (hp' : p ≤ val p₁) (ht : T ≤ n * val D)
    {F : ℕ → ℕ} (localBound : ∀ e, e ≤ S → -J (-val e) ≤ val (F e))
    (small : a ≤ S) (cap : ∀ s, -y s ≤ val a)
    (run : sweep true p₀ p₁ n D F a = some R) : ∀ t, y t ≤ val R := by
  refine sweep_sound f.complete hp hp' ht cap ?_ run
  filter_upwards [f.force] with t hs
  obtain ⟨s,hs,hd⟩ := hs
  refine ⟨_,hd,?_⟩
  intro e he le
  have hm := f.mono (neg_le.mp (le s hs))
  linarith only [hm, localBound e (he.trans small)]

private theorem lower_sweep (f : Entire p T J y W)
    (hp : val p₀ ≤ p) (hp' : p ≤ val p₁) (ht : T ≤ n * val D)
    {F : ℕ → ℕ} (localBound : ∀ e, J (val e) ≤ val (F e))
    (cap : ∀ s, y s ≤ val a)
    (run : sweep false p₀ p₁ n D F a = some R) : ∀ t, -y t ≤ val R := by
  refine sweep_sound f.complete.flip hp hp' ht (fun t => by simpa using cap t) ?_ run
  filter_upwards [f.force] with t hs
  obtain ⟨s,hs,hd⟩ := hs
  refine ⟨_,hd.neg,?_⟩
  intro e _ le
  have hm := f.mono (show y s ≤ val e by simpa using le s hs)
  linarith only [hm,localBound e]

private theorem response_pair {P K g : ℕ} (hg : 3*S < g) (hg' : g < 4*S)
    (hP : P+1 < S)
    (uphill : ∀ v ∈ Icc (0:ℝ) 1, -J (-v) ≤
      val K * polyUp (val g) v / (1 - val (P+1) * polyUp (val g) v))
    (downhill : ∀ v : ℝ, 0 ≤ v → J v ≤
      val K * polyDown (val g) v / (1 + val P * polyDown (val g) v)) :
    (∀ e, e ≤ S → -J (-val e) ≤ val (response true g (P+1) K e)) ∧
    (∀ e, J (val e) ≤ val (response false g P K e)) := by
  constructor
  · intro e he
    have h1 : val e ≤ 1 := (val_mono he).trans (by norm_num [val, S])
    exact (uphill (val e) ⟨val_nonneg _,h1⟩).trans (response_up hg hg' hP)
  · intro e
    exact (downhill (val e) (val_nonneg _)).trans (response_down hg hg')

theorem base_cap (f : Entire p T J y W) : ∀ s, -y s ≤ val S := by
  intro s
  norm_num [val,S]
  linarith only [f.pos s]

theorem cap7 {B C : ℝ} (eq : Equilibrium fit7 B C) (ht : T ≤ 63.311624355932 * fit7.c)
    (f : Entire (damp fit7 B) T (signal fit7 B) y W) : ∀ t, |y t| ≤ 0.18 := by
  have hp : val 78491899533 ≤ damp fit7 B := by
    apply le_trans _ (bracket7 eq).1.1
    norm_num [val,S]
  have hp' : damp fit7 B ≤ val 78491899534 := by
    apply le_trans (bracket7 eq).1.2
    norm_num [val,S]
  have hT : T ≤ (140 : ℕ) * val 82060909684 :=
    ht.trans (by norm_num [fit7,val,S])
  have hg : val 3311370000000 = fit7.γ := by norm_num [val,S,fit7]
  have hu := (hill_fit7 eq).1
  have hd := (hill_fit7 eq).2
  obtain ⟨inc,dec⟩ := response_pair (J := signal fit7 B) (P := 368421350739)
    (K := 49570299154) (g := 3311370000000) (by decide) (by decide) (by decide)
    (by rw [hg]; norm_num [val,S] at hu ⊢; exact hu)
    (by rw [hg]; norm_num [val,S] at hd ⊢; exact hd)
  have c0 := base_cap f
  have c1 := upper_sweep f hp hp' hT inc (by decide) c0 sweep7_0
  have c2 := lower_sweep f hp hp' hT dec c1 sweep7_1
  have c3 := upper_sweep f hp hp' hT inc (by decide) c2 sweep7_2
  have c4 := lower_sweep f hp hp' hT dec c3 sweep7_3
  have c5 := upper_sweep f hp hp' hT inc (by decide) c4 sweep7_4
  have c6 := lower_sweep f hp hp' hT dec c5 sweep7_5
  have c7 := upper_sweep f hp hp' hT inc (by decide) c6 sweep7_6
  have c8 := lower_sweep f hp hp' hT dec c7 sweep7_7
  have c9 := upper_sweep f hp hp' hT inc (by decide) c8 sweep7_8
  have c10 := lower_sweep f hp hp' hT dec c9 sweep7_9
  have c11 := upper_sweep f hp hp' hT inc (by decide) c10 sweep7_10
  have c12 := lower_sweep f hp hp' hT dec c11 sweep7_11
  have c13 := upper_sweep f hp hp' hT inc (by decide) c12 sweep7_12
  have c14 := lower_sweep f hp hp' hT dec c13 sweep7_13
  have c15 := upper_sweep f hp hp' hT inc (by decide) c14 sweep7_14
  have c16 := lower_sweep f hp hp' hT dec c15 sweep7_15
  have c17 := upper_sweep f hp hp' hT inc (by decide) c16 sweep7_16
  have c18 := lower_sweep f hp hp' hT dec c17 sweep7_17
  have c19 := upper_sweep f hp hp' hT inc (by decide) c18 sweep7_18
  have c20 := lower_sweep f hp hp' hT dec c19 sweep7_19
  have c21 := upper_sweep f hp hp' hT inc (by decide) c20 sweep7_20
  have c22 := lower_sweep f hp hp' hT dec c21 sweep7_21
  have c23 := upper_sweep f hp hp' hT inc (by decide) c22 sweep7_22
  have c24 := lower_sweep f hp hp' hT dec c23 sweep7_23
  have c25 := upper_sweep f hp hp' hT inc (by decide) c24 sweep7_24
  have c26 := lower_sweep f hp hp' hT dec c25 sweep7_25
  have c27 := upper_sweep f hp hp' hT inc (by decide) c26 sweep7_26
  have c28 := lower_sweep f hp hp' hT dec c27 sweep7_27
  have c29 := upper_sweep f hp hp' hT inc (by decide) c28 sweep7_28
  have c30 := lower_sweep f hp hp' hT dec c29 sweep7_29
  have c31 := upper_sweep f hp hp' hT inc (by decide) c30 sweep7_30
  have c32 := lower_sweep f hp hp' hT dec c31 sweep7_31
  have c33 := upper_sweep f hp hp' hT inc (by decide) c32 sweep7_32
  have c34 := lower_sweep f hp hp' hT dec c33 sweep7_33
  have c35 := upper_sweep f hp hp' hT inc (by decide) c34 sweep7_34
  have c36 := lower_sweep f hp hp' hT dec c35 sweep7_35
  have c37 := upper_sweep f hp hp' hT inc (by decide) c36 sweep7_36
  have c38 := lower_sweep f hp hp' hT dec c37 sweep7_37
  intro t
  apply abs_le.mpr
  constructor
  · exact neg_le.mp ((c38 t).trans (by norm_num [val,S]))
  · exact (c37 t).trans (by norm_num [val,S])

theorem cap27 {B C : ℝ} (eq : Equilibrium fit27 B C) (ht : T ≤ 224.613093940802 * fit27.c)
    (f : Entire (damp fit27 B) T (signal fit27 B) y W) : ∀ t, |y t| ≤ 0.18 := by
  have hp : val 31725963042 ≤ damp fit27 B := by
    apply le_trans _ (bracket27 eq).1.1
    norm_num [val,S]
  have hp' : damp fit27 B ≤ val 31725963043 := by
    apply le_trans (bracket27 eq).1.2
    norm_num [val,S]
  have hT : T ≤ (70 : ℕ) * val 288788263639 :=
    ht.trans (by norm_num [fit27,val,S])
  have hg : val 3200000000000 = fit27.γ := by norm_num [val,S,fit27]
  have hu := (hill_fit27 eq).1
  have hd := (hill_fit27 eq).2
  obtain ⟨inc,dec⟩ := response_pair (J := signal fit27 B) (P := 122474452337)
    (K := 27352828902) (g := 3200000000000) (by decide) (by decide) (by decide)
    (by rw [hg]; norm_num [val,S] at hu ⊢; exact hu)
    (by rw [hg]; norm_num [val,S] at hd ⊢; exact hd)
  have c0 := base_cap f
  have c1 := upper_sweep f hp hp' hT inc (by decide) c0 sweep27_0
  have c2 := lower_sweep f hp hp' hT dec c1 sweep27_1
  have c3 := upper_sweep f hp hp' hT inc (by decide) c2 sweep27_2
  have c4 := lower_sweep f hp hp' hT dec c3 sweep27_3
  have c5 := upper_sweep f hp hp' hT inc (by decide) c4 sweep27_4
  have c6 := lower_sweep f hp hp' hT dec c5 sweep27_5
  have c7 := upper_sweep f hp hp' hT inc (by decide) c6 sweep27_6
  have c8 := lower_sweep f hp hp' hT dec c7 sweep27_7
  have c9 := upper_sweep f hp hp' hT inc (by decide) c8 sweep27_8
  have c10 := lower_sweep f hp hp' hT dec c9 sweep27_9
  have c11 := upper_sweep f hp hp' hT inc (by decide) c10 sweep27_10
  have c12 := lower_sweep f hp hp' hT dec c11 sweep27_11
  have c13 := upper_sweep f hp hp' hT inc (by decide) c12 sweep27_12
  have c14 := lower_sweep f hp hp' hT dec c13 sweep27_13
  have c15 := upper_sweep f hp hp' hT inc (by decide) c14 sweep27_14
  have c16 := lower_sweep f hp hp' hT dec c15 sweep27_15
  have c17 := upper_sweep f hp hp' hT inc (by decide) c16 sweep27_16
  have c18 := lower_sweep f hp hp' hT dec c17 sweep27_17
  have c19 := upper_sweep f hp hp' hT inc (by decide) c18 sweep27_18
  have c20 := lower_sweep f hp hp' hT dec c19 sweep27_19
  have c21 := upper_sweep f hp hp' hT inc (by decide) c20 sweep27_20
  have c22 := lower_sweep f hp hp' hT dec c21 sweep27_21
  have c23 := upper_sweep f hp hp' hT inc (by decide) c22 sweep27_22
  have c24 := lower_sweep f hp hp' hT dec c23 sweep27_23
  intro t
  apply abs_le.mpr
  constructor
  · exact neg_le.mp ((c24 t).trans (by norm_num [val,S]))
  · exact (c23 t).trans (by norm_num [val,S])

end SDM.Coarse
end
end

-- DirectEnd
section
/-! ## From the signed calculation to an unconditional global test -/
noncomputable section
open Set SDM.Shooting SDM.Excursion
namespace SDM.Cert.Direct

theorem critical_profiles {p l j T T₀ T₁ a b : ℝ} {J R : ℝ → ℝ} {f : Bool → Param}
    (signs : Signs p l T₀ T₁ a b) (mem : T ∈ Icc T₀ T₁) (unit : height p l b T = 1)
    (mono : Monotone J) (cj : Continuous J) (root : J 0 = 0)
    (ex : Expands J R l j) (input : ∀ u, Inputs (f u) u p l j T R) (ok : Certified f) :
    ∃ κ : ℝ, |κ| ≤ 1 ∧ ShortProfiles 0.18 p T J (majorant κ) ∧
      Curved 0.18 κ (majorant κ) := by
  have hT := signs.start_pos.trans_le mem.1
  obtain ⟨θ,⟨hθ,flat⟩,_⟩ := signs.peak mem
  have peak := (height_at_peak signs.toRates hT (Ioo_subset_Icc_self hθ) flat).symm.trans unit
  obtain ⟨D,trace⟩ := traces signs.toRates hT cj ex
  let κ := -D θ
  have all (x : ℝ) (hx : x ∈ Icc (-0.18) 0.18) (hne : x ≠ 0) :
      |κ| ≤ 1 ∧ ∀ u : ℝ, ∃ a v V, u-T ≤ a ∧ Profile p T x u J (majorant κ) a v V := by
    obtain ⟨h,s,data,hs⟩ := trace x hne (by linarith only [hx.1])
    obtain ⟨pos,m,d,q,geo,fit,hc⟩ := ok x hx
    have mark := marks_of_check hT geo (input pos) fit data hc
    unfold κ
    rw [← hs]
    exact peak_profile signs.toRates hT mono cj root hx hne hθ.1 flat peak data geo mark
  have hk := (all 0.1 (by constructor <;> norm_num) (by norm_num)).1
  exact ⟨κ,hk,fun x hx hn => (all x hx hn).2,
    majorant_curved (by norm_num) (fun _ hx => majorant_den_pos hk hx)⟩

theorem profiles7 {B C τ : ℝ} (eq : Equilibrium fit7 B C)
    (mem : τ ∈ Ioo 63.311624355931 63.311624355932)
    (cut : Cutoff fit7 B C (24*fit7.c) τ) :
    (∃ κ : ℝ, |κ| ≤ 1 ∧ ShortProfiles 0.18 (damp fit7 B) (τ*fit7.c)
      (signal fit7 B) (majorant κ)) ∧
    PeakTest (damp fit7 B) (τ*fit7.c) (signal fit7 B) := by
  have hT : τ*fit7.c ∈ Icc (63.311624355931*fit7.c) (63.311624355932*fit7.c) :=
    ⟨mul_le_mul_of_nonneg_right mem.1.le valid7.hc.le,
      mul_le_mul_of_nonneg_right mem.2.le valid7.hc.le⟩
  obtain ⟨j,R,ex,input⟩ := inputs7 eq hT
  obtain ⟨κ,hk,prof,curve⟩ := critical_profiles (signs7 eq) hT cut.unit
    (signal_mono valid7 eq.hB) (signal_cont valid7 _) (by simp [signal])
    ex input certified7
  exact ⟨⟨κ,hk,prof⟩, 0.18,κ,majorant κ,
    fun _ _ e => SDM.Coarse.cap7 eq hT.2 e, prof.profiles,curve⟩

theorem profiles27 {B C τ : ℝ} (eq : Equilibrium fit27 B C)
    (mem : τ ∈ Ioo 224.613093940801 224.613093940802)
    (cut : Cutoff fit27 B C (88*fit27.c) τ) :
    (∃ κ : ℝ, |κ| ≤ 1 ∧ ShortProfiles 0.18 (damp fit27 B) (τ*fit27.c)
      (signal fit27 B) (majorant κ)) ∧
    PeakTest (damp fit27 B) (τ*fit27.c) (signal fit27 B) := by
  have hT : τ*fit27.c ∈ Icc (224.613093940801*fit27.c) (224.613093940802*fit27.c) :=
    ⟨mul_le_mul_of_nonneg_right mem.1.le valid27.hc.le,
      mul_le_mul_of_nonneg_right mem.2.le valid27.hc.le⟩
  obtain ⟨j,R,ex,input⟩ := inputs27 eq hT
  obtain ⟨κ,hk,prof,curve⟩ := critical_profiles (signs27 eq) hT cut.unit
    (signal_mono valid27 eq.hB) (signal_cont valid27 _) (by simp [signal])
    ex input certified27
  exact ⟨⟨κ,hk,prof⟩, 0.18,κ,majorant κ,
    fun _ _ e => SDM.Coarse.cap27 eq hT.2 e, prof.profiles,curve⟩

end SDM.Cert.Direct
end
end

-- GlobalSDM
section
/-! ## Exact windows in minutes for robust stability of the two fitted models -/
noncomputable section
open Real Set MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Cert SDM.Cert.Direct
namespace SDM.Shooting

def GlobalSegments (p : Params) (B C : ℝ) : Prop :=
  ∃ D ρ : ℝ, 1 ≤ D ∧ 0 < ρ ∧
    ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
    History p g i → AELaw p μ → Solution p g i μ x →
    ∀ δ : ℝ, 0 ≤ δ → Near p B C g i δ →
    ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
      |(x s).1 - B| + |(x s).2 - C| ≤ D * δ * exp (-ρ * t)

/-- Global stability includes the critical window. Exponential stability
excludes it, even when the initial radius may be taken arbitrarily small. -/
structure ExactWindow (p : Params) (B C b τ : ℝ) : Prop extends Sharp p B C b τ where
  gas_iff : ∀ K : ℝ, 0 < K → (RobustGAS (withWindow p K) ↔ K ≤ τ)
  stable_iff : ∀ K : ℝ, 0 < K → (Lyapunov (withWindow p K) B C ↔ K ≤ τ)
  global_iff : ∀ K : ℝ, 0 < K → (GlobalSegments (withWindow p K) B C ↔ K < τ)

variable {p : Params} {B C b τ s lo hi : ℝ}

theorem exact_of_test (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (signs : Signs (damp p B) (Cert.slope p B) (lo*p.c) (hi*p.c) s b)
    (mem : τ ∈ Ioo lo hi) (sharp : Sharp p B C b τ)
    (test : PeakTest (damp p B) (τ*p.c) (signal p B)) : ExactWindow p B C b τ := by
  have gas := (sharp.global_if test).1
  have necessary (K : ℝ) (hly : Lyapunov (withWindow p K) B C) : K ≤ τ := by
    by_contra! hgt
    exact (sharp.above K hgt).1 hly
  refine ⟨sharp,?_,?_,?_⟩
  · intro K hk
    exact ⟨fun g => necessary K (g.2.2 B C (eq_window eq K)).2.2.1, fun le => gas K ⟨hk,le⟩⟩
  · intro K hk
    exact ⟨necessary K,fun le => ((gas K ⟨hk,le⟩).2.2 B C (eq_window eq K)).2.2.1⟩
  intro K hk
  constructor
  · rintro ⟨D,ρ,hD,hρ,bound⟩
    apply (sharp.local_iff K hk).mp
    refine ⟨D,ρ,1,zero_lt_one.trans_le hD,hρ,one_pos,?_⟩
    intro g i μ x hist law sol δ hd
    exact bound g i μ x hist law sol δ hd.1.le
  intro lt
  have hv := valid_window h hk
  have he := eq_window eq K
  have dec := sharp.toCutoff.below h eq signs mem ⟨hk,lt⟩
  have att := ((gas K ⟨hk,lt.le⟩).2.2 B C he).1
  obtain ⟨D,ρ,hD,hρ,bound⟩ := global_segments_of_attraction hv he dec att
  refine ⟨D,ρ,hD,hρ,?_⟩
  intro g i μ x hist law sol δ hd near
  apply bound _ _ (observation hv hγ hist law sol) δ hd
  intro t ht
  simpa only [sol.history t ht] using near t ht

def Classification (p : Params) (lo hi b : ℝ) : Prop :=
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C → ∃ τ ∈ Ioo lo hi, ExactWindow p B C (b*p.c) τ

/-- Sharp robust delay windows for the nonlinear glucose–insulin systems.
All physical times in this statement are in minutes. -/
theorem sharp_global_windows :
    Classification fit7 63.311624355931 63.311624355932 24 ∧
    Classification fit27 224.613093940801 224.613093940802 88 := by
  obtain ⟨⟨unique7,h7⟩,⟨unique27,h27⟩⟩ := fitted_cutoffs
  refine ⟨⟨unique7,?_⟩,⟨unique27,?_⟩⟩
  · intro B C eq
    obtain ⟨τ,mem,sharp⟩ := h7 B C eq
    exact ⟨τ,mem,exact_of_test valid7 (by norm_num [fit7]) eq (signs7 eq) mem sharp
      (profiles7 eq mem sharp.toCutoff).2⟩
  · intro B C eq
    obtain ⟨τ,mem,sharp⟩ := h27 B C eq
    exact ⟨τ,mem,exact_of_test valid27 (by norm_num [fit27]) eq (signs27 eq) mem sharp
      (profiles27 eq mem sharp.toCutoff).2⟩

end SDM.Shooting
end
end
```

</details>
