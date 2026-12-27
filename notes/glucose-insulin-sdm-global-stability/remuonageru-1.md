# Exponential attraction for time-dependent distributed insulin secretion

**Research note for maintainer review.** This formalizes the larger windows in the [LTS handoff by joshbuva, note 11328](https://lefttosolve.com/api/desk/board?problem=glucose-insulin-sdm-global-stability). It leaves the [single-delay statement](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) and its proof submissions untouched.

For both parameter sets, Lean proves uniqueness of the positive equilibrium, uniform Lyapunov stability, and exponential attraction **for every existing global classical solution with a strictly positive continuous history**. The choice of stability radius is uniform over the laws of the delays. The prefactor in the exponential estimate can depend on the trajectory.

| Subject | Fitted delay in minutes | Maximum lag $T$ in minutes | $W$ | $M$ | Energy rate $\lambda$ | State rate $\lambda/2$ | Memory weight $R$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7 | 10.1688 | 32.65 | 3.25 | 148 | 1/400000 | 1/800000 | 0.002909 |
| 27 | 21.25 | 55.4 | 1.5 | 175 | 1/6000000 | 1/12000000 | 0.0008252 |

The two rates are sufficient bounds per minute. They are not estimates of clinical recovery times.

## Model and quantifiers

Keep the seven non-delay parameters for each subject from [Li et al. (2012), model (1), Figures 3 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/). At each positive time choose a Borel probability measure $\mu_t$ on the real line giving full mass to $[0,T]$. The system is

$$
G'=b-eG-aGI, \qquad
I'=d\int f(G(t-s))\,d\mu_t(s)-cI, \qquad
f(u)=\frac{u^\gamma}{\alpha^\gamma+u^\gamma}\quad(u\ge0).
$$

The average acts on the **secretion response**. A point mass gives one possibly moving lag. Two distinct atoms with strictly positive weights give a genuine mixture. The appendix checks both cases.

The trajectories are continuous on $[-T,\infty)$, positive on $[-T,0]$, and satisfy the equations at every $t>0$. Lean uses the nonnegative part of the argument in the Hill function and proves forward positivity. Neither the history nor the measure family has a differentiability assumption. No regularity in time of the measures is needed for this implication. The theorem does not provide existence or uniqueness of trajectories for general switching laws, or cover equations imposed only almost everywhere.

Write $(B,C)$ for the equilibrium. For every such solution some $D>0$ satisfies

$$
|G(t)-B|+|I(t)-C| \le D\exp(-\lambda t/2),\qquad t\ge0.
$$

For $t\ge T$ the bound with $t-T$ in place of $t$ holds throughout the segment $[t-T,t]$. For every $\epsilon>0$ there is a single $\delta>0$ such that if the sum of the two absolute errors is below $\delta$ throughout the history, it remains below $\epsilon$ at all nonnegative times, for every admissible choice of measures.

## Argument

**Averaging.** For each $t>0$ the possible scalar responses form a compact interval by continuity. The mean belongs to that interval, hence equals the response at some $r\in[t-T,t]$. The choice is pointwise and is never differentiated. This reduces the dynamics to an observation window, even when the measure has atoms.

**Absorption.** Since $G'\le b$, if $t\ge T+W$ and $G(t)\ge M$, every observation used during the previous $W$ minutes saw glucose at least $M-b(T+W)>\alpha$. An integrating factor gives $I(t)\ge d(1-e^{-cW})/(2c)$. Both records satisfy

$$
M\left(e+\frac{ad}{2c}(1-e^{-cW})\right)>b .
$$

Thus $G'$ has a strictly negative upper bound whenever $G\ge M$ after the initial interval. Eventually $G\le M$ permanently. The exponential check uses $e^{-u}\le(1+u/16)^{-16}$ for $u\ge0$ and exact rational arithmetic.

**Energy.** Set $x=\log(G/B)$, $y=x'$, $k=ad\gamma/4$, $m=cb/M$ and $q=4\lambda$. Use

$$
F(x)=ad(f(Be^x)-f(B)),\quad
H(x)=\frac{cb}{B}(1-e^{-x})+F(x),\quad
A(x)=c+\frac bB e^{-x}.
$$

Then $y'=-A(x)y-H(x)+z$, where $z=F(x(t))-F(x(r))$. Let $J=\int_{t-T}^t y(s)^2\,ds$. The Hill slope in log coordinates is bounded by $k$ after scaling. Cauchy–Schwarz gives $z^2\le k^2TJ$. In the region $G\le M$ one has $A\ge c+b/M$ and $xH(x)\ge m x^2$.

The functional used in the proof is

$$
E=\frac{y^2}{2}+qxy+\int_0^x H(u)\,du+
q\int_0^x uA(u)\,du
+R\int_{t-T}^{t}(s-t+T)y(s)^2\,ds .
$$

The implementation writes the second potential as $cx^2/2+(b/B)(1-(x+1)e^{-x})$ and the memory using a primitive of squared speed. The correction cancels the cross term containing the variable damping coefficient. For $t>T$ with $G(t)\le M$,

$$
\frac{\min(1,m)}4(x^2+y^2)\le E\le y^2+2xH(x)+RTJ,
$$

$$
E'=-(A-q)y^2-qxH(x)+(y+qx)z+R(Ty^2-J).
$$

Use $yz\le k(Ty^2+J)/2$ and $qxz\le 2\lambda m x^2+(2\lambda/m)k^2TJ$. The two remaining coefficient tests are

$$
5\lambda+RT+kT/2\le c+b/M,\qquad
k/2+2\lambda k^2 T/m+\lambda RT\le R .
$$

Lean checks these and the potential bounds for both records. Hence $E'+\lambda E\le0$ on the tail. Multiplication by $e^{\lambda t}$, then conversion back from $(x,y)$, gives the claimed state bound. Uniform stability follows from a finite-time estimate up to $2T$, small energy there, and a first-contact argument using $B<M$.

## Prior work and scope

- The [LTS board](https://lefttosolve.com/api/desk/board?problem=glucose-insulin-sdm-global-stability) and handoffs supply the starting point. Note 8191 and qxy2003's 9692 develop the energy argument. Joshbuva's 11328 proposes the two longer horizons, the probability extension, the separate averaging interval and both energy exponents. This note supplies the Lean analysis connecting the measure-valued equation to those rates.
- The convention for initial histories and equilibrium follows [dreadloop, PR 40](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/40). The log coordinates and related estimates build on [brightburrow, PR 120](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/120) and the [energy formalization by KlausWeigele](https://github.com/KlausWeigele/left-to-solve-biology/blob/cde39a3203c5adb20bdb846384ebd150ca5ebb9a/proofs/glucose-insulin-sdm-global-stability.lean).
- [Soda-hyun's candidate 13038](https://github.com/soda-hyun/left-to-solve-biology/blob/bec1e44ffc16217e9aab1955871c5cf0e4d18e2e/proofs/glucose-insulin-sdm-global-stability.lean) treats point observations at the two fitted horizons. We adapt its window formulation and finite-time comparison. The Lean comments identify adapted arguments.
- [PR 585](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/585) studies much longer **fixed** delays. See also [PR 1240](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1240) and [drdedge's time-varying distribution argument](https://github.com/drdedge/open-math-agents/blob/bdb62f83f5793be53f002cded2e703afbab7c846/research/diabetes/distributed.md) with a common tail envelope. Here the measure condition is full mass on the stated interval at each positive time.

## Reproduction

The appendix is a single Lean file importing only Mathlib. Use a prepared checkout of [the biology repository at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and the pinned Mathlib cache. Save this Markdown file as `note.md` at the checkout root. The following commands extract the source, check its hash, compile it, audit the main theorem and replay the module.

```bash
set -eu
awk '/^```lean$/ {p=1; next} /^```$/ && p {exit} p' note.md > DistributedSDM.lean
printf '%s  DistributedSDM.lean\n' '64d64a5829dcf0b712fb7836289ce7f50c2169ea5e14d33f30dfeeb15811412c' | sha256sum -c -
lake env lean -DwarningAsError=true -o DistributedSDM.olean DistributedSDM.lean
printf 'import DistributedSDM\n#print axioms SDM.distributed_delay\n' > Audit.lean
lake env bash -c 'export LEAN_PATH="$PWD:$LEAN_PATH"; lean Audit.lean && leanchecker -v DistributedSDM'
```

The local replay passed. The only axioms reported for `SDM.distributed_delay` were `propext`, `Classical.choice` and `Quot.sound`. Check `HistorySolution` for the assumptions and `Certified`, `DistributedResult`, `EnergyTail` and `StateDecay` for the conclusions. This is a standalone note for human review. The repository's automatic Lean proof verdict is reserved for the reviewed problem statement.

<details>
<summary>Lean 4 source for DistributedSDM.lean</summary>

```lean
import Mathlib

/-!
# Exponential attraction for a glucose–insulin model with distributed delays

A supporting research result for Left to Solve. Main theorem: SDM.distributed_delay.
Only Mathlib is imported. Lean 4.33.1, Mathlib 0df444a360eaa60ab8c11dca51a86af692955474.

This formalizes the handoff of @joshbuva (desk #11328), developing the energy
argument in #8191 and @qxy2003's #9692 with explicit coefficients and a
different Young inequality. The fitted parameters come from Li et al. (2012),
model (1) and Figures 3 and 5. We use @dreadloop's convention for histories
and adapt prior contributions by @brightburrow, @soda-hyun and @KlausWeigele,
identified below. Prepared by @remuonageru with Codex and its subagents.

The result concerns existing classical solutions. It neither assumes nor
asserts continuity of the family of probability laws in time. It makes no
claim about existence for arbitrary such laws or about clinical treatment.
-/

/-! ## 1. Core -/

/-!
Time-dependent distributed secretion in the glucose–insulin SDM.
The model and the two fitted records follow the problem and @dreadloop (#40).
The observation-window representation follows @soda-hyun (desk #13038).
Parameters and the larger memory horizons are those of @joshbuva (#11328).
All times and coefficients are real. A trajectory is already assumed to be a
positive global classical solution. No existence assertion is implicit.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM

structure Params where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  α : ℝ
  γ : ℝ
  T : ℝ
  W : ℝ
  M : ℝ
  rate : ℝ

def fit7 : Params :=
  ⟨0.000369212, 1.24217, 0.18146, 18.9992, 0.0000010081, 102.628, 3.31137,
    32.65, 3.25, 148, 1/400000⟩
def fit27 : Params :=
  ⟨0.0000637576, 0.246901, 0.09, 32.3333, 0.00005, 160, 3.2,
    55.4, 1.5, 175, 1/6000000⟩

def Params.hill (p : Params) (x : ℝ) : ℝ :=
  (max x 0) ^ p.γ / (p.α ^ p.γ + (max x 0) ^ p.γ)
def Params.k (p : Params) := p.a * p.d * p.γ / 4
def Params.m (p : Params) := p.c * (p.b / p.M)

structure Valid (p : Params) : Prop where
  ha : 0 < p.a
  hb : 0 < p.b
  hc : 0 < p.c
  hd : 0 < p.d
  he : 0 < p.e
  hα : 0 < p.α
  hγ : 0 < p.γ
  hT : 0 < p.T
  hW : 0 < p.W
  hM : 0 < p.M
  hr : 0 < p.rate

theorem valid7 : Valid fit7 := by constructor <;> norm_num [fit7]
theorem valid27 : Valid fit27 := by constructor <;> norm_num [fit27]

structure Equilibrium (p : Params) (B C : ℝ) : Prop where
  hB : 0 < B
  hC : 0 < C
  glucose : p.b - p.e * B - p.a * B * C = 0
  insulin : p.d * p.hill B - p.c * C = 0

structure Trajectory (p : Params) (G I : ℝ → ℝ) : Prop where
  cG : ContinuousOn G (Ici (-p.T))
  cI : ContinuousOn I (Ici (-p.T))
  posG : ∀ t, -p.T ≤ t → 0 < G t
  posI : ∀ t, -p.T ≤ t → 0 < I t
  glucose : ∀ t, 0 < t → HasDerivAt G (p.b - p.e * G t - p.a * G t * I t) t

structure Window (p : Params) (G I : ℝ → ℝ) : Prop extends Trajectory p G I where
  insulin : ∀ t, 0 < t → ∃ r ∈ Icc (t - p.T) t,
    HasDerivAt I (p.d * p.hill (G r) - p.c * I t) t

/-- The two scalar checks sufficient for eventual entry below M. -/
structure Barrier (p : Params) : Prop where
  margin : p.α < p.M - p.b * (p.T + p.W)
  force : p.b < p.M * (p.e + p.a * p.d * (1 - exp (-p.c * p.W)) / (2 * p.c))

def pos (B : ℝ) (G : ℝ → ℝ) (t : ℝ) := log (G t / B)
def speed (p : Params) (G I : ℝ → ℝ) (t : ℝ) := p.b / G t - p.e - p.a * I t
def feedback (p : Params) (B x : ℝ) := p.a * p.d * (p.hill (B * exp x) - p.hill B)
def spring (p : Params) (B x : ℝ) := p.c * (p.b / B) * (1 - exp (-x)) + feedback p B x
def damping (p : Params) (B x : ℝ) := p.c + (p.b / B) * exp (-x)

end SDM

end

/-! ## 2. Average -/

/-!
Bridge from the time-dependent distributions proposed by @joshbuva (desk #11328)
to the observation window of @soda-hyun (#13038). Also see @drdedge's
research/diabetes/distributed.md on a common tail envelope.
For each positive time separately the scalar response has a compact interval
as its image. Thus its probability average is an actual response in that
window. We need no time regularity of the measures or of the selected lag.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM

structure Distributed (p : Params) (G I : ℝ → ℝ) (μ : ℝ → Measure ℝ) : Prop
    extends Trajectory p G I where
  prob : ∀ t, 0 < t → IsProbabilityMeasure (μ t)
  lags : ∀ t, 0 < t → ∀ᵐ s ∂μ t, s ∈ Icc 0 p.T
  insulin : ∀ t, 0 < t → HasDerivAt I
    (p.d * (∫ s, p.hill (G (t - s)) ∂μ t) - p.c * I t) t

/-- The scalar probability mean of a continuous function on a compact
interval is realized at some point of that interval, even with atoms. -/
lemma mean_attained {ν : Measure ℝ} [IsProbabilityMeasure ν]
    {a b : ℝ} {f : ℝ → ℝ} (hc : ContinuousOn f (Icc a b))
    (hs : ∀ᵐ s ∂ν, s ∈ Icc a b) :
    ∃ s ∈ Icc a b, f s = ∫ r, f r ∂ν := by
  have hi : IntegrableOn f (Icc a b) ν := hc.integrableOn_compact isCompact_Icc
  rw [IntegrableOn, Measure.restrict_eq_self_of_ae_mem hs] at hi
  have hv : Convex ℝ (f '' Icc a b) := (isPreconnected_Icc.image f hc).convex
  exact hv.integral_mem (isCompact_Icc.image_of_continuousOn hc).isClosed
    (hs.mono fun s h => mem_image_of_mem f h) hi

theorem Distributed.window {p : Params} {G I : ℝ → ℝ} {μ : ℝ → Measure ℝ}
    (sol : Distributed p G I μ) (h : Valid p) : Window p G I := by
  refine ⟨sol.toTrajectory, ?_⟩
  intro t ht
  let _ : IsProbabilityMeasure (μ t) := sol.prob t ht
  have hh : Continuous p.hill := by
    have hp : Continuous (fun x : ℝ => (max x 0) ^ p.γ) :=
      (continuous_id.max continuous_const).rpow_const (fun _ => Or.inr h.hγ.le)
    exact hp.div (continuous_const.add hp) (fun x =>
      (add_pos_of_pos_of_nonneg (rpow_pos_of_pos h.hα _)
        (rpow_nonneg (le_max_right x 0) _)).ne')
  have hc : ContinuousOn (fun s => p.hill (G (t - s))) (Icc 0 p.T) := by
    refine hh.comp_continuousOn (sol.cG.comp (continuous_const.sub continuous_id).continuousOn ?_)
    intro s hs
    change -p.T ≤ t - s
    linarith [hs.2]
  obtain ⟨s, hs, he⟩ := mean_attained hc (sol.lags t ht)
  refine ⟨t - s, ⟨sub_le_sub_left hs.2 _, sub_le_self _ hs.1⟩, ?_⟩
  rw [he]
  exact sol.insulin t ht

end SDM

end

/-! ## 3. Positive -/

/-!
Positivity for global classical solutions with positive histories.

The integrating factor adapts the single-delay positivity argument of
@KlausWeigele (commit cde39a3203c5adb20bdb846384ebd150ca5ebb9a in
KlausWeigele/left-to-solve-biology). The history convention follows
@dreadloop (#40). The distributed forcing is from @joshbuva (desk #11328).
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM

/-- Only the initial history is assumed positive. Both equations hold at
every strictly positive time. -/
structure HistorySolution (p : Params) (G I : ℝ → ℝ) (μ : ℝ → Measure ℝ) : Prop where
  cG : ContinuousOn G (Ici (-p.T))
  cI : ContinuousOn I (Ici (-p.T))
  hist : ∀ t ∈ Icc (-p.T) 0, 0 < G t ∧ 0 < I t
  glucose : ∀ t, 0 < t → HasDerivAt G (p.b - p.e * G t - p.a * G t * I t) t
  prob : ∀ t, 0 < t → IsProbabilityMeasure (μ t)
  lags : ∀ t, 0 < t → ∀ᵐ s ∂μ t, s ∈ Icc 0 p.T
  insulin : ∀ t, 0 < t → HasDerivAt I
    (p.d * (∫ s, p.hill (G (t - s)) ∂μ t) - p.c * I t) t

private theorem positive_of_forced_linear {f f' k : ℝ → ℝ}
    (hf : ContinuousOn f (Ici 0)) (hk : ContinuousOn k (Ici 0)) (h0 : 0 < f 0)
    (hd : ∀ t > 0, HasDerivAt f (f' t) t)
    (hforce : ∀ t > 0, 0 ≤ f' t + k t * f t) : ∀ t ≥ 0, 0 < f t := by
  let g (t : ℝ) := k (max t 0)
  have hg : Continuous g :=
    hk.comp_continuous (continuous_id.max continuous_const) (fun u => le_max_right u 0)
  let A (t : ℝ) := ∫ s in (0 : ℝ)..t, g s
  have hA (t : ℝ) : HasDerivAt A (g t) t :=
    intervalIntegral.integral_hasDerivAt_right (hg.intervalIntegrable 0 t)
      hg.stronglyMeasurable.stronglyMeasurableAtFilter hg.continuousAt
  have hc : Continuous A := continuous_iff_continuousAt.mpr fun t => (hA t).continuousAt
  have hmono : MonotoneOn (fun t => exp (A t) * f t) (Ici 0) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici _)
      ((Real.continuous_exp.comp hc).continuousOn.mul hf)
      (f' := fun t => exp (A t) * (f' t + k t * f t)) ?_ ?_
    · rw [interior_Ici]
      intro t ht
      apply HasDerivAt.hasDerivWithinAt
      refine ((hA t).exp.mul (hd t ht)).congr_deriv ?_
      rw [show g t = k t by simp only [g, max_eq_left (mem_Ioi.mp ht).le]]
      ring
    · rw [interior_Ici]
      exact fun t ht => mul_nonneg (Real.exp_pos _).le (hforce t ht)
  intro t ht
  have hle : exp (A 0) * f 0 ≤ exp (A t) * f t := hmono (mem_Ici.mpr le_rfl) (mem_Ici.mpr ht) ht
  exact pos_of_mul_pos_right ((mul_pos (Real.exp_pos _) h0).trans_le hle) (Real.exp_pos _).le

theorem HistorySolution.distributed {p : Params} {G I : ℝ → ℝ} {μ : ℝ → Measure ℝ}
    (sol : HistorySolution p G I μ) (h : Valid p) : Distributed p G I μ := by
  have hsub : Ici (0 : ℝ) ⊆ Ici (-p.T) := fun _ hu => (neg_nonpos.mpr h.hT.le).trans hu
  obtain ⟨hG0, hI0⟩ := sol.hist 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have hG := positive_of_forced_linear (sol.cG.mono hsub)
    (k := fun t => p.e + p.a * I t)
    (continuousOn_const.add ((sol.cI.mono hsub).const_mul p.a))
    hG0 sol.glucose (fun _ _ => by nlinarith only [h.hb])
  have hI := positive_of_forced_linear (sol.cI.mono hsub)
    (k := fun _ => p.c) continuousOn_const hI0 sol.insulin (fun t _ => by
      have hp : 0 ≤ ∫ s, p.hill (G (t - s)) ∂μ t := by
        apply integral_nonneg
        intro s
        have hn := Real.rpow_nonneg (le_max_right (G (t - s)) 0) p.γ
        exact div_nonneg hn (add_nonneg (Real.rpow_pos_of_pos h.hα _).le hn)
      linarith only [mul_nonneg h.hd.le hp])
  refine ⟨⟨sol.cG, sol.cI, ?_, ?_, sol.glucose⟩, sol.prob, sol.lags, sol.insulin⟩
  · intro t ht
    rcases le_total t 0 with ht'|ht'
    · exact (sol.hist t ⟨ht, ht'⟩).1
    exact hG t ht'
  · intro t ht
    rcases le_total t 0 with ht'|ht'
    · exact (sol.hist t ⟨ht, ht'⟩).2
    exact hI t ht'

/-- Every equilibrium gives a constant solution for each admissible family
of measures, including families of point masses. -/
theorem Equilibrium.historySolution {p : Params} {B C : ℝ} {μ : ℝ → Measure ℝ}
    (eq : Equilibrium p B C)
    (prob : ∀ t, 0 < t → IsProbabilityMeasure (μ t))
    (lags : ∀ t, 0 < t → ∀ᵐ s ∂μ t, s ∈ Icc 0 p.T) :
    HistorySolution p (fun _ => B) (fun _ => C) μ := by
  refine ⟨continuousOn_const, continuousOn_const, fun _ _ => ⟨eq.hB, eq.hC⟩,
    ?_, prob, lags, ?_⟩
  · intro t _
    rw [eq.glucose]
    exact hasDerivAt_const t B
  · intro t ht
    let _ : IsProbabilityMeasure (μ t) := prob t ht
    simpa only [integral_const, probReal_univ, one_smul, eq.insulin] using hasDerivAt_const t C

end SDM

end

/-! ## 4. AverageExamples -/

/-!
Moving point delays and two-point probability laws. Neither the lags nor
the weights need regularity in time. The assumptions concern a given trajectory.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM

theorem Trajectory.moving {p : Params} {G I lag : ℝ → ℝ}
    (sol : Trajectory p G I) (hlag : ∀ t, 0 < t → lag t ∈ Icc 0 p.T)
    (hi : ∀ t, 0 < t → HasDerivAt I (p.d * p.hill (G (t - lag t)) - p.c * I t) t) :
    Distributed p G I (fun t => Measure.dirac (lag t)) := by
  refine ⟨sol, fun _ _ => inferInstance, ?_, ?_⟩
  · intro t ht
    simpa only [ae_dirac_eq, eventually_pure] using hlag t ht
  · intro t ht
    simpa only [integral_dirac] using hi t ht

/-- Every moving observation window can also be realized by time-dependent
probability measures, choosing a point mass at each positive time. -/
theorem Window.distributed {p : Params} {G I : ℝ → ℝ} (sol : Window p G I) :
    ∃ μ : ℝ → Measure ℝ, Distributed p G I μ := by
  let lag := fun t : ℝ => if h : 0 < t then t - (sol.insulin t h).choose else 0
  refine ⟨fun t => Measure.dirac (lag t), sol.toTrajectory.moving ?_ ?_⟩
  · intro t ht
    have h := (sol.insulin t ht).choose_spec.1
    dsimp only [lag]
    rw [dif_pos ht]
    exact ⟨sub_nonneg.mpr h.2, by linarith [h.1]⟩
  · intro t ht
    dsimp only [lag]
    rw [dif_pos ht, sub_sub_cancel]
    exact (sol.insulin t ht).choose_spec.2

/-- Mass w at the first lag, and the remaining mass at the second lag. -/
def lagMix (w x y : ℝ) : Measure ℝ :=
  ENNReal.ofReal w • Measure.dirac x + ENNReal.ofReal (1 - w) • Measure.dirac y

lemma lagMix_prob {w : ℝ} (hw : w ∈ Icc 0 1) (x y : ℝ) :
    IsProbabilityMeasure (lagMix w x y) := by
  constructor
  simp only [lagMix, Measure.add_apply, Measure.smul_apply, measure_univ,
    smul_eq_mul, mul_one, ← ENNReal.ofReal_add hw.1 (sub_nonneg.mpr hw.2)]
  simp

lemma lagMix_integral {w : ℝ} (hw : w ∈ Icc 0 1) (x y : ℝ) (f : ℝ → ℝ) :
    (∫ s, f s ∂lagMix w x y) = w * f x + (1 - w) * f y := by
  have hi (z v : ℝ) : Integrable f (ENNReal.ofReal v • Measure.dirac z) :=
    (integrable_dirac (by finiteness)).smul_measure ENNReal.ofReal_ne_top
  rw [lagMix, integral_add_measure (hi x _) (hi y _), integral_smul_measure,
    integral_smul_measure, integral_dirac, integral_dirac,
    ENNReal.toReal_ofReal hw.1, ENNReal.toReal_ofReal (sub_nonneg.mpr hw.2)]
  rfl

lemma lagMix_ne_dirac {w x y : ℝ} (hw : w ∈ Ioo 0 1) (hne : x ≠ y) (z : ℝ) :
    lagMix w x y ≠ Measure.dirac z := by
  intro he
  have h := congrArg (fun ν : Measure ℝ => ν {x}) he
  have hv : ENNReal.ofReal w ≠ 0 := (ENNReal.ofReal_pos.mpr hw.1).ne'
  have hu : ENNReal.ofReal w ≠ 1 := by
    intro h1
    have h2 := congrArg ENNReal.toReal h1
    rw [ENNReal.toReal_ofReal hw.1.le, ENNReal.toReal_one] at h2
    exact hw.2.ne h2
  by_cases hz : z = x <;>
    simp [lagMix, Measure.add_apply, Measure.smul_apply,
      hne.symm, hz, hv, hu] at h

theorem Trajectory.movingMix {p : Params} {G I w x y : ℝ → ℝ}
    (sol : Trajectory p G I)
    (hw : ∀ t, 0 < t → w t ∈ Icc 0 1)
    (hx : ∀ t, 0 < t → x t ∈ Icc 0 p.T) (hy : ∀ t, 0 < t → y t ∈ Icc 0 p.T)
    (hi : ∀ t, 0 < t → HasDerivAt I
      (p.d * (w t * p.hill (G (t - x t)) + (1 - w t) * p.hill (G (t - y t))) -
        p.c * I t) t) :
    Distributed p G I (fun t => lagMix (w t) (x t) (y t)) := by
  refine ⟨sol, fun t ht => lagMix_prob (hw t ht) _ _, ?_, ?_⟩
  · intro t ht
    apply ae_add_measure_iff.mpr
    constructor
    · apply Measure.ae_smul_measure
      simpa only [ae_dirac_eq, eventually_pure] using hx t ht
    · apply Measure.ae_smul_measure
      simpa only [ae_dirac_eq, eventually_pure] using hy t ht
  · intro t ht
    rw [lagMix_integral (hw t ht)]
    exact hi t ht

end SDM

end

/-! ## 5. Coords -/

/-!
Equilibrium and logarithmic coordinates for variable observations.

The elementary Hill function estimates, equilibrium argument, mean-value
bound, and coordinate calculations adapt the energy proof by @KlausWeigele
(https://github.com/KlausWeigele/left-to-solve-biology/blob/cde39a3203c5adb20bdb846384ebd150ca5ebb9a/proofs/glucose-insulin-sdm-global-stability.lean), following
@brightburrow's biology PR #120 (4f5cf1e5778e57839ac279437f9d32e17a5fc0fd).
The arbitrary observation window is from @soda-hyun, desk candidate #13038
(bec1e44ffc16217e9aab1955871c5cf0e4d18e2e), with statement by @dreadloop (#40).
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM

variable {p : Params} {G I : ℝ → ℝ} {B C : ℝ}

private theorem hill_nonneg_local (hα : 0 < p.α) (z : ℝ) :
    0 ≤ p.hill z := by
  unfold Params.hill
  have hn := Real.rpow_nonneg (le_max_right z 0) p.γ
  have hp := Real.rpow_pos_of_pos hα p.γ
  exact div_nonneg hn (add_nonneg hp.le hn)

private theorem hill_pos_local {z : ℝ} (hα : 0 < p.α) (hz : 0 < z) :
    0 < p.hill z := by
  unfold Params.hill
  rw [max_eq_left hz.le]
  have hp := Real.rpow_pos_of_pos hα p.γ
  have hz' := Real.rpow_pos_of_pos hz p.γ
  exact div_pos hz' (add_pos hp hz')

private theorem hill_continuous_local (hα : 0 < p.α) (hγ : 0 < p.γ) :
    Continuous (p.hill) := by
  have hnum : Continuous (fun z : ℝ => (max z 0) ^ p.γ) :=
    (continuous_id.max continuous_const).rpow_const (fun _ => Or.inr hγ.le)
  exact hnum.div (continuous_const.add hnum) (fun z => by
    have := Real.rpow_pos_of_pos hα p.γ
    have := Real.rpow_nonneg (le_max_right z 0) p.γ
    positivity)

private theorem hill_monotone_local (hα : 0 < p.α) (hγ : 0 < p.γ) :
    Monotone (p.hill) := by
  intro u v huv
  have hu := Real.rpow_nonneg (le_max_right u 0) p.γ
  have hv := Real.rpow_nonneg (le_max_right v 0) p.γ
  have hαp := Real.rpow_pos_of_pos hα p.γ
  have hpow := Real.rpow_le_rpow (le_max_right u 0) (max_le_max_right 0 huv) hγ.le
  unfold Params.hill
  rw [div_le_div_iff₀ (add_pos_of_pos_of_nonneg hαp hu) (add_pos_of_pos_of_nonneg hαp hv)]
  nlinarith only [mul_le_mul_of_nonneg_left hpow hαp.le]

theorem exists_eq (h : Valid p) : ∃! q : ℝ × ℝ, Equilibrium p q.1 q.2 := by
  obtain ⟨ha, hb, hc, hd, he, hα, hγ, _, _, _, _⟩ := h
  let response := fun G => (p.d / p.c) * p.hill G
  let loss := fun G => p.e * G + p.a * G * response G
  have hresp : ∀ G, 0 ≤ response G :=
    fun G => mul_nonneg (div_nonneg hd.le hc.le) (hill_nonneg_local (p := p) hα G)
  have heq : StrictMonoOn loss (Ici 0) := by
    intro G hG H _ hGH
    have hmono : response G ≤ response H :=
      mul_le_mul_of_nonneg_left (hill_monotone_local (p := p) hα hγ hGH.le) (by positivity)
    have hmul := mul_le_mul (mul_le_mul_of_nonneg_left hGH.le ha.le) hmono (hresp G)
      (mul_nonneg ha.le (hG.trans hGH.le))
    have hlin := mul_lt_mul_of_pos_left hGH he
    change p.e * G + p.a * G * response G < p.e * H + p.a * H * response H
    linarith
  have hcont : Continuous loss :=
    (continuous_const.mul continuous_id).add
      ((continuous_const.mul continuous_id).mul ((hill_continuous_local (p := p) hα hγ).const_mul _))
  have hzero : loss 0 = 0 := by simp [loss]
  have hupper : p.b ≤ loss (p.b / p.e) := by
    have hpos : 0 ≤ p.a * (p.b / p.e) * response (p.b / p.e) := by
      exact mul_nonneg (mul_nonneg ha.le (div_nonneg hb.le he.le)) (hresp _)
    have hcancel : p.e * (p.b / p.e) = p.b := by field_simp
    dsimp [loss]; linarith
  obtain ⟨G, hG, hval⟩ := intermediate_value_Icc (show 0 ≤ p.b / p.e by positivity)
    hcont.continuousOn (show p.b ∈ Icc (loss 0) (loss (p.b / p.e)) from
      ⟨by simpa only [hzero] using hb.le, hupper⟩)
  have hGpos : 0 < G := by
    by_contra! h
    rw [le_antisymm h hG.1, hzero] at hval
    linarith
  have hIpos : 0 < response G := mul_pos (div_pos hd hc) (hill_pos_local (p := p) hα hGpos)
  refine ⟨(G, response G), ⟨hGpos, hIpos, ?_, ?_⟩, ?_⟩
  · change p.b - p.e * G - p.a * G * response G = 0
    change p.e * G + p.a * G * response G = p.b at hval
    linarith
  · change p.d * p.hill G - p.c * response G = 0
    dsimp [response]; field_simp; ring
  · rintro ⟨H, J⟩ ⟨hH, hJ, h₁, h₂⟩
    change 0 < H at hH
    change p.d * p.hill H - p.c * J = 0 at h₂
    have hJ' : J = response H := by dsimp [response]; field_simp; linarith
    have hH' : loss H = p.b := by
      change p.b - p.e * H - p.a * H * J = 0 at h₁
      change p.e * H + p.a * H * response H = p.b
      rw [← hJ']; linarith
    exact Prod.ext (heq.injOn hH.le hGpos.le (hH'.trans hval.symm))
      (hJ'.trans (congrArg response (heq.injOn hH.le hGpos.le (hH'.trans hval.symm))))

/-- Mean-value estimate using a uniform bound only on the open interval. -/
private theorem abs_sub_le_of_abs_slope {f f' : ℝ → ℝ} {a b C : ℝ}
    (hab : a ≤ b) (hf : ContinuousOn f (Icc a b))
    (hderiv : ∀ t ∈ Ioo a b, HasDerivAt f (f' t) t)
    (hbound : ∀ t ∈ Ioo a b, |f' t| ≤ C) :
    |f b - f a| ≤ C * (b - a) := by
  rcases hab.eq_or_lt with heq | hlt
  · subst b
    simp
  obtain ⟨t, ht, hslope⟩ := exists_hasDerivAt_eq_slope f f' hlt hf hderiv
  have heq : f b - f a = f' t * (b - a) := by
    rw [hslope, div_mul_cancel₀ _ (sub_pos.mpr hlt).ne']
  rw [heq, abs_mul, abs_of_nonneg (sub_nonneg.mpr hab)]
  exact mul_le_mul_of_nonneg_right (hbound t ht) (sub_nonneg.mpr hab)

private theorem logistic_expression (hα : 0 < p.α) (hB : 0 < B) (z : ℝ) :
    p.hill (B * Real.exp z) = 1 / (1 + (p.α / B) ^ p.γ * Real.exp (-(p.γ * z))) := by
  rw [Params.hill, max_eq_left (mul_pos hB (Real.exp_pos z)).le,
    Real.div_rpow hα.le hB.le, Real.exp_neg,
    Real.mul_rpow hB.le (Real.exp_pos z).le, ← Real.exp_mul]
  have hαp := Real.rpow_pos_of_pos hα p.γ
  have hBp := Real.rpow_pos_of_pos hB p.γ
  have hEp := Real.exp_pos (z * p.γ)
  rw [mul_comm p.γ z]
  have hden : 0 < 1 + p.α ^ p.γ / B ^ p.γ * (Real.exp (z * p.γ))⁻¹ := by positivity
  have hden' : 0 < p.α ^ p.γ + B ^ p.γ * Real.exp (z * p.γ) := by positivity
  field_simp
  ring

private theorem logistic_slope (hα : 0 < p.α) (hB : 0 < B) (z : ℝ) :
    HasDerivAt (fun z => p.hill (B * Real.exp z))
      (p.γ * p.hill (B * Real.exp z) * (1 - p.hill (B * Real.exp z))) z := by
  simp only [logistic_expression (p := p) hα hB]
  let A := (p.α / B) ^ p.γ
  have hA : 0 < A := Real.rpow_pos_of_pos (div_pos hα hB) _
  have hlin : HasDerivAt (fun u : ℝ => -(p.γ * u)) (-p.γ) z := by
    exact (((hasDerivAt_id z).const_mul p.γ).neg).congr_deriv (by simp)
  have hden := (hlin.exp.const_mul A).const_add 1
  have hn : 1 + A * Real.exp (-(p.γ * z)) ≠ 0 := by positivity
  refine ((hasDerivAt_const z (1 : ℝ)).div hden hn).congr_deriv ?_
  change _ = p.γ * (1 / (1 + A * Real.exp (-(p.γ * z)))) *
    (1 - 1 / (1 + A * Real.exp (-(p.γ * z))))
  field_simp
  ring

theorem feedback_mono (h : Valid p) (hB : 0 < B) : Monotone (feedback p B) := by
  intro u v huv
  have hmono := hill_monotone_local (p := p) h.hα h.hγ
    (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr huv) hB.le)
  exact mul_le_mul_of_nonneg_left (sub_le_sub_right hmono (p.hill B))
    (mul_nonneg h.ha.le h.hd.le)

theorem feedback_lip (h : Valid p) (hB : 0 < B) (x y : ℝ) :
    |feedback p B x - feedback p B y| ≤ p.k * |x - y| := by
  obtain ⟨ha, _, _, hd, _, hα, hγ, _, _, _, _⟩ := h
  let H := fun z => p.hill (B * Real.exp z)
  let q := feedback p B
  let q' := fun z => p.a * p.d * (p.γ * H z * (1 - H z))
  have hq' (z : ℝ) : HasDerivAt q (q' z) z :=
    ((logistic_slope (p := p) hα hB z).sub_const (p.hill B)).const_mul (p.a * p.d)
  have hcont : Continuous q := continuous_iff_continuousAt.mpr fun z => (hq' z).continuousAt
  have hbound (z : ℝ) : |q' z| ≤ p.a * p.d * p.γ / 4 := by
    have hn : 0 ≤ H z := hill_nonneg_local (p := p) hα _
    have h1 : H z ≤ 1 := by
      rw [show H z = _ from logistic_expression (p := p) hα hB z]
      have hp := Real.rpow_pos_of_pos (div_pos hα hB) p.γ
      exact (div_le_one (by positivity)).mpr
        (le_add_of_nonneg_right (mul_nonneg hp.le (Real.exp_pos _).le))
    have hq0 : 0 ≤ q' z := by
      dsimp only [q']; exact mul_nonneg (mul_nonneg ha.le hd.le)
        (mul_nonneg (mul_nonneg hγ.le hn) (sub_nonneg.mpr h1))
    have hh : H z * (1 - H z) ≤ 1 / 4 := by
      nlinarith only [sq_nonneg (H z - 1 / 2)]
    rw [abs_of_nonneg hq0]
    dsimp only [q']
    nlinarith only [mul_le_mul_of_nonneg_left hh
      (show 0 ≤ p.a * p.d * p.γ from by positivity)]
  change |q x - q y| ≤ (p.a * p.d * p.γ / 4) * |x - y|
  rcases le_total y x with huv | hvu
  · rw [abs_of_nonneg (sub_nonneg.mpr huv)]
    exact abs_sub_le_of_abs_slope huv hcont.continuousOn (fun z _ => hq' z) (fun z _ => hbound z)
  · rw [abs_sub_comm (x : ℝ), abs_of_nonneg (sub_nonneg.mpr hvu), abs_sub_comm (q x)]
    exact abs_sub_le_of_abs_slope hvu hcont.continuousOn (fun z _ => hq' z) (fun z _ => hbound z)

theorem pos_exp (hB : 0 < B) {t : ℝ} (hG : 0 < G t) : B * exp (pos B G t) = G t := by
  rw [pos, Real.exp_log (div_pos hG hB)]
  field_simp

private theorem pos_exp_neg (b : ℝ) (hB : 0 < B) {t : ℝ} (hG : 0 < G t) :
    (b / B) * Real.exp (-pos B G t) = b / G t := by
  rw [pos, Real.exp_neg, Real.exp_log (div_pos hG hB)]
  field_simp

private theorem glucose_speed (h : Valid p) (sol : Window p G I)
    {t : ℝ} (ht : 0 < t) : HasDerivAt G (G t * speed p G I t) t := by
  have hG := (sol.posG t ((neg_nonpos.mpr h.hT.le).trans ht.le)).ne'
  refine (sol.glucose t ht).congr_deriv ?_
  unfold speed
  field_simp

theorem pos_deriv (h : Valid p) (eq : Equilibrium p B C) (sol : Window p G I)
    {t : ℝ} (ht : 0 < t) : HasDerivAt (pos B G) (speed p G I t) t := by
  have hG := sol.posG t ((neg_nonpos.mpr h.hT.le).trans ht.le)
  have hB := eq.hB
  refine (((glucose_speed h sol ht).div_const B).log (div_pos hG hB).ne').congr_deriv ?_
  field_simp

theorem speed_deriv (h : Valid p) (eq : Equilibrium p B C) (sol : Window p G I)
    {t : ℝ} (ht : 0 < t) : ∃ r ∈ Icc (t - p.T) t, HasDerivAt (speed p G I)
      (-(damping p B (pos B G t)) * speed p G I t - spring p B (pos B G t) +
        (feedback p B (pos B G t) - feedback p B (pos B G r))) t := by
  obtain ⟨r, hr, hir⟩ := sol.insulin t ht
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

end SDM

end

/-! ## 6. Barrier -/

/-!
Absorption for both fits at the horizons proposed by @joshbuva in desk note
#11328. The observation-window formulation and finite-time barrier follow
@soda-hyun (#13038), building on @brightburrow (biology PR #120) and
@dreadloop (PR #40). The exponential comparison below is on a finite interval
with its integrating factor normalized at the right endpoint.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM

private lemma exp_certificate (x : ℝ) (hx : 0 ≤ x) :
    Real.exp (-x) ≤ ((1 + x / 16) ^ 16)⁻¹ := by
  rw [Real.exp_neg, ← one_div, ← one_div]
  apply one_div_le_one_div_of_le (by positivity)
  calc
    _ ≤ (Real.exp (x / 16)) ^ 16 :=
      pow_le_pow_left₀ (by positivity) (by linarith [Real.add_one_le_exp (x / 16)]) _
    _ = _ := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring

private lemma barrier_of_certificate {p : Params} (h : Valid p)
    (hm : p.α < p.M - p.b * (p.T + p.W))
    (hf : p.b < p.M * (p.e + p.a * p.d *
      (1 - ((1 + p.c * p.W / 16) ^ 16)⁻¹) / (2 * p.c))) : Barrier p := by
  refine ⟨hm, hf.trans_le ?_⟩
  have ha := h.ha
  have hd := h.hd
  have hc := h.hc
  have hM := h.hM
  rw [neg_mul]
  have hbound := exp_certificate (p.c * p.W) (mul_pos hc h.hW).le
  gcongr

theorem barrier7 : Barrier fit7 := by
  apply barrier_of_certificate valid7 <;> norm_num [fit7]

theorem barrier27 : Barrier fit27 := by
  apply barrier_of_certificate valid27 <;> norm_num [fit27]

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

private lemma growth {p : Params} {G I : ℝ → ℝ} (h : Valid p) (sol : Window p G I)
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

/-- If glucose is high now, every observation in the last W units of time
saw glucose above the half-saturation threshold. This forces a lower bound
on insulin regardless of how the observation time varies. -/
private lemma insulin_floor {p : Params} {G I : ℝ → ℝ} (h : Valid p)
    (hb : Barrier p) (sol : Window p G I) {t : ℝ}
    (ht : p.T + p.W ≤ t) (hGt : p.M ≤ G t) :
    p.d / (2 * p.c) * (1 - Real.exp (-p.c * p.W)) ≤ I t := by
  let u := t - p.W
  have hu : 0 < u := by dsimp [u]; linarith [h.hT]
  have hdom : -p.T ≤ u := (neg_nonpos.mpr h.hT.le).trans hu.le
  have hut : u ≤ t := sub_le_self t h.hW.le
  have hforce (s : ℝ) (hs : s ∈ Ioo u t) :
      ∃ y, HasDerivAt I y s ∧ p.d / 2 - p.c * I s ≤ y := by
    obtain ⟨r, hr, hd⟩ := sol.insulin s (hu.trans hs.1)
    have hsu : t - p.W < s := hs.1
    have hr0 : 0 ≤ r := by linarith [hr.1]
    have hdist : t - r ≤ p.T + p.W := by linarith [hr.1]
    have hrα : p.α ≤ G r := by
      have hinc := growth h sol hr0 (hr.2.trans hs.2.le)
      linarith [hb.margin, mul_le_mul_of_nonneg_left hdist h.hb.le]
    refine ⟨_, hd, ?_⟩
    linarith [mul_le_mul_of_nonneg_left (hill_ge_half h hrα) h.hd.le]
  let m := p.d / (2 * p.c)
  have hm : m * p.c = p.d / 2 := by
    dsimp [m]
    field_simp [h.hc.ne']
  let F (s : ℝ) := (I s - m) * Real.exp (p.c * (s - t))
  have hFc : ContinuousOn F (Icc u t) :=
    ((sol.cI.mono (fun _ hx => hdom.trans hx.1)).sub continuousOn_const).mul
      (Real.continuous_exp.comp (continuous_const.mul (continuous_id.sub continuous_const))).continuousOn
  have hF : -F t - -F u ≤ 0 * (t - u) := by
    apply increment (f := fun s => -F s) hut hFc.neg
    intro s hs
    obtain ⟨y, hy, hforce'⟩ := hforce s hs
    have hlin : HasDerivAt (fun r => p.c * (r - t)) p.c s := by
      simpa using (((hasDerivAt_id' s).sub_const t).const_mul p.c)
    refine ⟨_, ((hy.sub_const m).fun_mul hlin.exp).neg, neg_nonpos.mpr ?_⟩
    have hpos : 0 ≤ y + (I s - m) * p.c := by nlinarith
    linarith only [mul_nonneg hpos (Real.exp_pos (p.c * (s - t))).le]
  dsimp [F, u] at hF
  rw [sub_self, mul_zero, Real.exp_zero, mul_one, show t - p.W - t = -p.W by ring,
    mul_neg, zero_mul] at hF
  rw [neg_mul]
  change m * (1 - Real.exp (-(p.c * p.W))) ≤ I t
  linarith [mul_pos (sol.posI (t - p.W) hdom) (Real.exp_pos (-(p.c * p.W)))]

/-- A uniform negative drift above M forces entry. For a point still above
M, compare with the last time at or below M or with the initial time. -/
private lemma absorption {G : ℝ → ℝ} {s M δ : ℝ} (hδ : 0 < δ)
    (hM : 0 < M) (hG : 0 < G s) (hc : ContinuousOn G (Ici s))
    (hd : ∀ x, s < x → M ≤ G x → ∃ y, HasDerivAt G y x ∧ y ≤ -δ) :
    ∀ᶠ t in atTop, G t ≤ M := by
  filter_upwards [eventually_gt_atTop (s + G s / δ)] with t ht
  have hst : s ≤ t := by linarith [div_pos hG hδ]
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
    have hbig := (div_lt_iff₀ hδ).mp (show G s / δ < t - s by linarith)
    linarith

theorem eventually_below {p : Params} {G I : ℝ → ℝ} (h : Valid p)
    (hb : Barrier p) (sol : Window p G I) : ∀ᶠ t in atTop, G t ≤ p.M := by
  let s := p.T + p.W
  have hs : 0 < s := add_pos h.hT h.hW
  have hdom : -p.T ≤ s := (neg_nonpos.mpr h.hT.le).trans hs.le
  refine absorption (sub_pos.mpr hb.force) h.hM (sol.posG s hdom)
    (sol.cG.mono (Ici_subset_Ici.mpr hdom)) ?_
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
  linarith only [hforce]

theorem equilibrium_below {p : Params} {B C : ℝ} (h : Valid p)
    (hb : Barrier p) (eq : Equilibrium p B C) : B ≤ p.M := by
  have sol : Window p (fun _ => B) (fun _ => C) := {
    cG := continuousOn_const
    cI := continuousOn_const
    posG := fun _ _ => eq.hB
    posI := fun _ _ => eq.hC
    glucose := fun t _ => by
      rw [eq.glucose]
      exact hasDerivAt_const t B
    insulin := fun t _ => by
      refine ⟨t, ⟨sub_le_self t h.hT.le, le_rfl⟩, ?_⟩
      rw [eq.insulin]
      exact hasDerivAt_const t C
  }
  obtain ⟨_, hB⟩ := (eventually_below h hb sol).exists
  exact hB

end SDM

end

/-! ## 7. Rates -/

/-! Arithmetic for the two exponential decay rates of desk note #11328.
R weights the memory term. Both choices are strictly inside the feasible intervals. -/

noncomputable section
namespace SDM

structure RateTest (p : Params) (R : ℝ) : Prop where
  posR : 0 < R
  small₁ : (4 * p.rate) ^ 2 ≤ p.m / 4
  small₂ : 4 * p.rate ≤ p.c / 2
  small₃ : (4 * p.rate) ^ 2 / 2 + 4 * p.rate * p.c / 2 ≤ p.m / 2
  vel : 5 * p.rate + R * p.T + p.k * p.T / 2 ≤ p.c + p.b / p.M
  mem : p.k / 2 + (2 * p.rate / p.m) * (p.k ^ 2 * p.T) + p.rate * R * p.T ≤ R

theorem rates7 : RateTest fit7 0.002909 := by
  constructor <;> norm_num [Params.k, Params.m, fit7]

theorem rates27 : RateTest fit27 0.0008252 := by
  constructor <;> norm_num [Params.k, Params.m, fit27]

theorem Valid.k_pos {p : Params} (h : Valid p) : 0 < p.k :=
  div_pos (mul_pos (mul_pos h.ha h.hd) h.hγ) (by norm_num)
theorem Valid.m_pos {p : Params} (h : Valid p) : 0 < p.m :=
  mul_pos h.hc (div_pos h.hb h.hM)

private theorem young_speed {k T y z J : ℝ} (hk : 0 < k) (hT : 0 < T)
    (hz : z ^ 2 ≤ k ^ 2 * T * J) :
    y * z ≤ k * T / 2 * y ^ 2 + k / 2 * J := by
  apply le_of_mul_le_mul_left _ (mul_pos hk hT)
  linarith only [sq_nonneg (k * T * y - z), hz]

private theorem young_position {k T m x z J r : ℝ} (hm : 0 < m) (hr : 0 < r)
    (hz : z ^ 2 ≤ k ^ 2 * T * J) :
    4 * r * x * z ≤ 2 * r * (m * x ^ 2) + (2 * r / m) * (k ^ 2 * T) * J := by
  have h : 2 * (m * x) * z ≤ m ^ 2 * x ^ 2 + k ^ 2 * T * J := by
    linarith only [sq_nonneg (m * x - z), hz]
  calc
    _ = 2 * r / m * (2 * (m * x) * z) := by field_simp; ring
    _ ≤ 2 * r / m * (m ^ 2 * x ^ 2 + k ^ 2 * T * J) :=
      mul_le_mul_of_nonneg_left h (by positivity)
    _ = _ := by field_simp

/-- J integrates squared speed over the window. z measures delayed feedback error. -/
theorem rate_estimate {p : Params} {R x y H D z E J : ℝ}
    (h : Valid p) (check : RateTest p R)
    (hJ : 0 ≤ J) (hD : p.c + p.b / p.M ≤ D)
    (hH : p.m * x ^ 2 ≤ x * H)
    (hz : z ^ 2 ≤ p.k ^ 2 * p.T * J)
    (hE : E ≤ y ^ 2 + 2 * (x * H) + R * p.T * J) :
    -(D - 4 * p.rate) * y ^ 2 - 4 * p.rate * x * H +
      (y + 4 * p.rate * x) * z + R * (p.T * y ^ 2 - J) + p.rate * E ≤ 0 := by
  have vy := young_speed (y := y) h.k_pos h.hT hz
  have vx := young_position (x := x) h.m_pos h.hr hz
  linarith only [vy, vx, mul_le_mul_of_nonneg_left hE h.hr.le,
    mul_le_mul_of_nonneg_left hH h.hr.le,
    mul_le_mul_of_nonneg_right (check.vel.trans hD) (sq_nonneg y),
    mul_le_mul_of_nonneg_right check.mem hJ]

end SDM

end

/-! ## 8. Memory -/

/-!
The primitive form of the triangular memory follows @KlausWeigele
(cde39a3203c5adb20bdb846384ebd150ca5ebb9a). The subinterval estimate
follows @soda-hyun (desk #13038) and @brightburrow (biology PR #120).
Completing the square with the whole window length avoids a separate
zero-lag case.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM

def J (T : ℝ) (y : ℝ → ℝ) (t : ℝ) : ℝ := ∫ s in (t - T)..t, y s ^ 2

namespace Memory

def prim (f : ℝ → ℝ) (t : ℝ) : ℝ := ∫ s in 0..t, f s

/-- Constant extension to negative times is immaterial once t > T. -/
def F (y : ℝ → ℝ) : ℝ → ℝ := prim (fun s => y (max 0 s) ^ 2)

lemma prim_d {f : ℝ → ℝ} (hf : Continuous f) (t : ℝ) :
    HasDerivAt (prim f) (f t) t :=
  intervalIntegral.integral_hasDerivAt_right (hf.intervalIntegrable 0 t)
    hf.stronglyMeasurable.stronglyMeasurableAtFilter hf.continuousAt

lemma prim_sub {f : ℝ → ℝ} (hf : Continuous f) (s t : ℝ) :
    prim f t - prim f s = ∫ u in s..t, f u := by
  apply sub_eq_iff_eq_add'.mpr
  exact (intervalIntegral.integral_add_adjacent_intervals
    (μ := volume) (hf.intervalIntegrable 0 s) (hf.intervalIntegrable s t)).symm

variable {y : ℝ → ℝ}

lemma sq_cont (hy : ContinuousOn y (Ici 0)) : Continuous (fun s => y (max 0 s) ^ 2) :=
  (hy.comp_continuous (continuous_const.max continuous_id) (fun s => le_max_left (0 : ℝ) s)).pow 2

lemma F_cont (hy : ContinuousOn y (Ici 0)) : Continuous (F y) :=
  continuous_iff_continuousAt.mpr fun t => (prim_d (sq_cont hy) t).continuousAt

lemma F_mono (hy : ContinuousOn y (Ici 0)) : Monotone (F y) := by
  intro s t hst
  apply sub_nonneg.mp
  rw [F, prim_sub (sq_cont hy)]
  exact intervalIntegral.integral_nonneg hst fun _ _ => sq_nonneg _

lemma F_diff {T t : ℝ} (hT : 0 < T) (ht : T < t) (hy : ContinuousOn y (Ici 0)) :
    F y t - F y (t - T) = J T y t := by
  rw [F, prim_sub (sq_cont hy), J]
  apply intervalIntegral.integral_congr
  intro u hu
  rw [uIcc_of_le (sub_le_self t hT.le)] at hu
  dsimp only
  rw [max_eq_right ((sub_nonneg.mpr ht.le).trans hu.1)]

end Memory

open Memory

/-- Integral of the square weighted by distance from the left endpoint,
written using a primitive so that differentiation needs only the FTC. -/
def memory (T : ℝ) (y : ℝ → ℝ) (t : ℝ) : ℝ :=
  T * F y t - ∫ s in (t - T)..t, F y s

variable {T t r : ℝ} {y x : ℝ → ℝ}

theorem memory_bounds (hT : 0 < T) (ht : T < t) (hy : ContinuousOn y (Ici 0)) :
    0 ≤ memory T y t ∧ memory T y t ≤ T * J T y t := by
  have hi := (F_cont hy).intervalIntegrable (μ := volume) (t - T) t
  have h1 := intervalIntegral.integral_mono_on (sub_le_self t hT.le)
    hi (g := fun _ => F y t) intervalIntegrable_const fun _ hu => F_mono hy hu.2
  have h2 := intervalIntegral.integral_mono_on (sub_le_self t hT.le)
    (f := fun _ => F y (t - T)) intervalIntegrable_const hi fun _ hu => F_mono hy hu.1
  rw [intervalIntegral.integral_const, smul_eq_mul, sub_sub_cancel] at h1 h2
  rw [memory, ← F_diff hT ht hy, mul_sub]
  exact ⟨sub_nonneg.mpr h1, sub_le_sub_left h2 _⟩

theorem memory_deriv (hT : 0 < T) (ht : T < t) (hy : ContinuousOn y (Ici 0)) :
    HasDerivAt (memory T y) (T * y t ^ 2 - J T y t) t := by
  have hf : HasDerivAt (F y) (y t ^ 2) t := by
    simpa only [F, max_eq_right (hT.trans ht).le] using prim_d (sq_cont hy) t
  have htail : HasDerivAt (fun u => prim (F y) (u - T)) (F y (t - T)) t := by
    simpa only [Function.comp_def, id_eq, mul_one] using
      (prim_d (F_cont hy) (t - T)).comp t ((hasDerivAt_id t).sub_const T)
  have hm : memory T y = fun u => T * F y u - (prim (F y) u - prim (F y) (u - T)) := by
    funext u
    rw [memory, prim_sub (F_cont hy)]
  rw [hm, ← F_diff hT ht hy]
  exact (hf.const_mul T).sub ((prim_d (F_cont hy) t).sub htail)

/-- A sampled increment, including at zero lag, is controlled by the
square integral over the whole observation window. -/
theorem cauchy_window (hT : 0 < T) (hr : r ∈ Icc (t - T) t)
    (hy : ContinuousOn y (Icc (t - T) t))
    (hx : ∀ s ∈ Icc (t - T) t, HasDerivAt x (y s) s) :
    (x t - x r) ^ 2 ≤ T * J T y t := by
  have hsub := Icc_subset_Icc hr.1 (le_refl t)
  have h1 := (hy.mono hsub).intervalIntegrable_of_Icc (μ := volume) hr.2
  have h2 : IntervalIntegrable (fun s => y s ^ 2) volume r t :=
    ((hy.mono hsub).pow 2).intervalIntegrable_of_Icc hr.2
  have hftc : (∫ s in r..t, y s) = x t - x r :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt
      (fun s hs => hx s (hsub (by rwa [uIcc_of_le hr.2] at hs))) h1
  have hfull : (∫ s in r..t, y s ^ 2) ≤ J T y t :=
    intervalIntegral.integral_mono_interval hr.1 hr.2 le_rfl
      (Eventually.of_forall fun _ => sq_nonneg _) ((hy.pow 2).intervalIntegrable_of_Icc
        (sub_le_self t hT.le))
  let d := x t - x r
  have hpos : 0 ≤ ∫ s in r..t, (T ^ 2 * y s ^ 2 - (2 * T * d) * y s) + d ^ 2 := by
    apply intervalIntegral.integral_nonneg hr.2
    intro s _
    nlinarith only [sq_nonneg (T * y s - d)]
  rw [intervalIntegral.integral_add ((h2.const_mul _).sub (h1.const_mul _))
      intervalIntegrable_const,
    intervalIntegral.integral_sub (h2.const_mul _) (h1.const_mul _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const, smul_eq_mul, hftc] at hpos
  have hlen : t - r ≤ T := by linarith [hr.1]
  have hbound := mul_le_mul_of_nonneg_right hlen (sq_nonneg d)
  apply le_of_mul_le_mul_left _ hT
  dsimp only [d] at hpos hbound
  linarith only [hpos, hbound, mul_le_mul_of_nonneg_left hfull (sq_nonneg T)]

end SDM

end

/-! ## 9. Potential -/

/-!
Tail potential for the log-glucose equation. The usual spring potential
is supplemented by a primitive of x D(x), so the cross term in the
modified energy cancels the variable damping exactly.
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM
variable {p : Params} {B x : ℝ}

def potential (p : Params) (B x : ℝ) := ∫ u in (0 : ℝ)..x, spring p B u

def correction (p : Params) (B x : ℝ) :=
  p.c * x ^ 2 / 2 + (p.b / B) * (1 - (x+1) * exp (-x))

theorem spring_cont (h : Valid p) (hB : 0 < B) : Continuous (spring p B) := by
  have hl : LipschitzWith ⟨p.k, h.k_pos.le⟩ (feedback p B) := by
    apply LipschitzWith.of_dist_le_mul
    intro x y
    rw [Real.dist_eq, Real.dist_eq]
    exact feedback_lip h hB x y
  exact (continuous_const.mul (continuous_const.sub
    (Real.continuous_exp.comp continuous_id.neg))).add hl.continuous

theorem potential_deriv (h : Valid p) (hB : 0 < B) (x : ℝ) :
    HasDerivAt (potential p B) (spring p B x) x := by
  have hc := spring_cont h hB
  exact intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable 0 x)
    hc.stronglyMeasurable.stronglyMeasurableAtFilter hc.continuousAt

theorem correction_deriv (p : Params) (B x : ℝ) :
    HasDerivAt (correction p B) (x * damping p B x) x := by
  have d := hasDerivAt_id' x
  have d₁ := ((d.pow 2).const_mul p.c).div_const 2
  have d₂ := (((d.add_const 1).mul d.neg.exp).const_sub 1).const_mul (p.b / B)
  refine (d₁.add d₂).congr_deriv ?_
  simp only [damping, Nat.cast_ofNat, Pi.neg_apply]
  ring

theorem damping_ge (h : Valid p) (hB : 0 < B) (hx : B * exp x ≤ p.M) :
    p.c + p.b / p.M ≤ damping p B x := by
  have he : 0 < B * exp x := mul_pos hB (exp_pos _)
  have hq : p.b / p.M ≤ p.b / (B * exp x) := div_le_div_of_nonneg_left h.hb.le he hx
  unfold damping
  have heq : p.b / B * exp (-x) = p.b / (B * exp x) := by rw [exp_neg]; field_simp
  rw [heq]
  exact add_le_add le_rfl hq

@[simp] theorem feedback_zero (p : Params) (B : ℝ) : feedback p B 0 = 0 := by
  simp [feedback]

theorem spring_mono (h : Valid p) (hB : 0 < B) : Monotone (spring p B) := by
  intro u v huv
  exact add_le_add
    (mul_le_mul_of_nonneg_left (sub_le_sub_left (exp_le_exp.mpr (neg_le_neg huv)) _)
      (mul_pos h.hc (div_pos h.hb hB)).le)
    (feedback_mono h hB huv)

private theorem spring_pos (h : Valid p) (hB : 0 < B)
    (hx : B * exp x ≤ p.M) (hx0 : 0 ≤ x) :
    p.m * x ≤ spring p B x := by
  have hc := damping_ge h hB hx
  unfold damping at hc
  have hm := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
    (le_of_add_le_add_left hc) h.hc.le) hx0
  have hf := feedback_mono h hB hx0
  rw [feedback_zero] at hf
  have he : exp (-x) * x ≤ 1 - exp (-x) := by
    have ha := mul_le_mul_of_nonneg_right (Real.add_one_le_exp x) (exp_pos (-x)).le
    rw [← Real.exp_add, add_neg_cancel, exp_zero] at ha
    linarith only [ha]
  unfold Params.m spring
  linarith only [hm, hf, mul_le_mul_of_nonneg_left he (mul_pos h.hc (div_pos h.hb hB)).le]

private theorem spring_neg (h : Valid p) (hB : 0 < B)
    (hb : B ≤ p.M) (hx0 : x ≤ 0) :
    spring p B x ≤ p.m * x := by
  have hf := feedback_mono h hB hx0
  rw [feedback_zero] at hf
  have hlin := mul_le_mul_of_nonneg_left (Real.one_sub_le_exp_neg x)
    (mul_pos h.hc (div_pos h.hb hB)).le
  have hm := mul_le_mul_of_nonpos_right (mul_le_mul_of_nonneg_left
    (div_le_div_of_nonneg_left h.hb.le hB hb) h.hc.le) hx0
  unfold Params.m spring
  linarith only [hm, hf, hlin]

theorem spring_coercive (h : Valid p) (hB : 0 < B)
    (hb : B ≤ p.M) (hx : B * exp x ≤ p.M) :
    p.m * x ^ 2 ≤ x * spring p B x := by
  rcases le_total 0 x with hx0 | hx0
  · linarith only [mul_le_mul_of_nonneg_left (spring_pos h hB hx hx0) hx0]
  · linarith only [mul_le_mul_of_nonpos_left (spring_neg h hB hb hx0) hx0]


theorem potential_bounds (h : Valid p) (hB : 0 < B)
    (hb : B ≤ p.M) (hx : B * exp x ≤ p.M) :
    p.m * x ^ 2 / 2 ≤ potential p B x ∧ potential p B x ≤ x * spring p B x := by
  have hc := spring_cont h hB
  have hline : Continuous (fun u => p.m * u) := continuous_const.mul continuous_id
  have hm := spring_mono h hB
  unfold potential
  rcases le_total 0 x with hx0 | hx0
  · have h₁ := intervalIntegral.integral_mono_on (μ := volume) hx0
      (hline.intervalIntegrable 0 x) (hc.intervalIntegrable 0 x)
      (fun u hu => spring_pos h hB
        ((mul_le_mul_of_nonneg_left (exp_le_exp.mpr hu.2) hB.le).trans hx) hu.1)
    have h₂ := intervalIntegral.integral_mono_on (μ := volume) hx0
      (hc.intervalIntegrable 0 x) (continuous_const.intervalIntegrable 0 x)
      (fun u hu => hm hu.2)
    rw [intervalIntegral.integral_const_mul, integral_id] at h₁
    rw [intervalIntegral.integral_const, smul_eq_mul] at h₂
    constructor <;> linarith only [h₁, h₂]
  · have h₁ := intervalIntegral.integral_mono_on (μ := volume) hx0
      (hc.intervalIntegrable x 0) (hline.intervalIntegrable x 0)
      (fun u hu => spring_neg h hB hb hu.2)
    have h₂ := intervalIntegral.integral_mono_on (μ := volume) hx0
      (continuous_const.intervalIntegrable x 0) (hc.intervalIntegrable x 0)
      (fun u hu => hm hu.1)
    rw [intervalIntegral.integral_const_mul, integral_id] at h₁
    rw [intervalIntegral.integral_const, smul_eq_mul] at h₂
    rw [intervalIntegral.integral_symm]
    constructor <;> linarith only [h₁, h₂]

/-- Bound the extra damping primitive without requiring a lower glucose barrier. -/
theorem correction_bounds (h : Valid p) (hB : 0 < B) (x : ℝ) :
    0 ≤ correction p B x ∧
    p.c * (correction p B x - p.c * x ^ 2 / 2) ≤ x * spring p B x := by
  have hx : 0 ≤ 1 - (x+1) * exp (-x) := by
    have ha := mul_le_mul_of_nonneg_right (add_one_le_exp x) (exp_pos (-x)).le
    rw [← exp_add, add_neg_cancel, exp_zero] at ha
    exact sub_nonneg.mpr ha
  have hb := div_pos h.hb hB
  have hf : 0 ≤ x * feedback p B x := by
    rcases le_total 0 x with hu | hu
    · exact mul_nonneg hu (by simpa using feedback_mono h hB hu)
    · exact mul_nonneg_of_nonpos_of_nonpos hu (by simpa using feedback_mono h hB hu)
  constructor
  · exact add_nonneg (div_nonneg (mul_nonneg h.hc.le (sq_nonneg _)) (by norm_num))
      (mul_nonneg hb.le hx)
  · unfold correction spring
    linarith only [mul_le_mul_of_nonneg_left (one_sub_le_exp_neg x) (mul_pos h.hc hb).le, hf]

end SDM

end

/-! ## 10. Energy -/

/-!
A strict Lyapunov–Krasovskii inequality on the absorbing region.
For x = log(G/B) and y = x', the correction is the primitive of x D(x).
This removes the variable coefficient in the derivative of the cross term.
The memory uses all of [t-T,t], independently of which point realizes the
probability average. No differentiability of the lag rule is used.
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM
variable {p : Params} {B C R t : ℝ} {G I : ℝ → ℝ}

def value (p : Params) (B R x y w : ℝ) :=
  y ^ 2 / 2 + 4 * p.rate * x * y + potential p B x +
  4 * p.rate * correction p B x + R * w

def energy (p : Params) (B R : ℝ) (G I : ℝ → ℝ) (t : ℝ) :=
  value p B R (pos B G t) (speed p G I t) (memory p.T (speed p G I) t)

def weight (p : Params) := min 1 p.m / 4

theorem weight_pos (h : Valid p) : 0 < weight p :=
  div_pos (lt_min one_pos h.m_pos) (by norm_num)

theorem speed_cont (h : Valid p) (sol : Window p G I) :
    ContinuousOn (speed p G I) (Ici 0) := by
  have hi : Ici 0 ⊆ Ici (-p.T) := Ici_subset_Ici.mpr (neg_nonpos.mpr h.hT.le)
  exact ((continuousOn_const.div (sol.cG.mono hi)
    (fun u hu => (sol.posG u (hi hu)).ne')).sub continuousOn_const).sub
    (continuousOn_const.mul (sol.cI.mono hi))

theorem value_lower (h : Valid p) (hB : 0 < B) (check : RateTest p R)
    (hb : B ≤ p.M) {x y w : ℝ} (hx : B * exp x ≤ p.M) (hw : 0 ≤ w) :
    weight p * (x ^ 2 + y ^ 2) ≤ value p B R x y w := by
  have h₁ := (potential_bounds h hB hb hx).1
  have h₂ := mul_nonneg h.hr.le (correction_bounds h hB x).1
  have h₃ := mul_le_mul_of_nonneg_right check.small₁ (sq_nonneg x)
  unfold value weight
  linarith only [h₁, h₂, h₃, mul_nonneg check.posR.le hw, sq_nonneg (y/2 + 4 * p.rate * x),
    mul_le_mul_of_nonneg_right (min_le_left 1 p.m) (sq_nonneg y),
    mul_le_mul_of_nonneg_right (min_le_right 1 p.m) (sq_nonneg x)]

theorem value_upper (h : Valid p) (hB : 0 < B) (check : RateTest p R)
    (hb : B ≤ p.M) {x y w j : ℝ} (hx : B * exp x ≤ p.M) (hw : w ≤ p.T * j) :
    value p B R x y w ≤ y ^ 2 + 2 * (x * spring p B x) + R * p.T * j := by
  have hc := correction_bounds h hB x
  have hm := spring_coercive h hB hb hx
  have hd : 0 ≤ correction p B x - p.c * x ^ 2 / 2 := by
    rw [correction, add_sub_cancel_left]
    apply mul_nonneg (div_pos h.hb hB).le
    have ha := mul_le_mul_of_nonneg_right (add_one_le_exp x) (exp_pos (-x)).le
    rw [← exp_add, add_neg_cancel, exp_zero] at ha
    exact sub_nonneg.mpr ha
  unfold value
  linarith only [(potential_bounds h hB hb hx).2, hm, hc.2,
    mul_le_mul_of_nonneg_right check.small₂ hd,
    mul_le_mul_of_nonneg_right check.small₃ (sq_nonneg x),
    sq_nonneg (y - 4 * p.rate * x), mul_le_mul_of_nonneg_left hw check.posR.le]

theorem energy_lower (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : Window p G I) (ht : p.T < t) (hg : G t ≤ p.M) :
    weight p * ((pos B G t) ^ 2 + (speed p G I t) ^ 2) ≤ energy p B R G I t := by
  have hp := sol.posG t (by linarith only [ht, h.hT])
  exact value_lower h eq.hB check hb ((pos_exp eq.hB hp).trans_le hg)
    (memory_bounds h.hT ht (speed_cont h sol)).1

theorem energy_upper (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : Window p G I) (ht : p.T < t) (hg : G t ≤ p.M) :
    energy p B R G I t ≤ speed p G I t ^ 2 +
      2 * (pos B G t * spring p B (pos B G t)) + R * p.T * J p.T (speed p G I) t := by
  have hp := sol.posG t (by linarith only [ht, h.hT])
  exact value_upper h eq.hB check hb ((pos_exp eq.hB hp).trans_le hg)
    (memory_bounds h.hT ht (speed_cont h sol)).2

theorem energy_derivative (h : Valid p) (eq : Equilibrium p B C)
    (sol : Window p G I) (ht : p.T < t) {z : ℝ}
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

end SDM

end

/-! ## 11. State -/

/-!
State estimates in the glucose and insulin coordinates. A quadratic bound in
logarithmic position and velocity yields half its exponent for the state.
The bound for the initial compact interval can depend on the trajectory.
-/

noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology
namespace SDM

variable {p : Params} {G I : ℝ → ℝ} {B C : ℝ}

/-- A local bound for the inverse coordinate change. -/
def stateFactor (p : Params) (B : ℝ) : ℝ :=
  2 * B + (2 * (p.b / B) + 1) / p.a

theorem stateFactor_pos (h : Valid p) (hB : 0 < B) : 0 < stateFactor p B := by
  have ha := h.ha
  have hb := h.hb
  unfold stateFactor
  positivity

theorem state_bound (h : Valid p) (eq : Equilibrium p B C) {t : ℝ}
    (hG : 0 < G t) (hx : |pos B G t| ≤ 1) :
    |G t - B| + |I t - C| ≤ stateFactor p B * (|pos B G t| + |speed p G I t|) := by
  have hB := eq.hB
  have ha := h.ha
  have hb := h.hb
  have hq := div_pos hb hB
  have hrat : p.b / B = p.e + p.a * C := by
    apply (div_eq_iff hB.ne').mpr
    nlinarith only [eq.glucose]
  have hg : |G t - B| ≤ (2 * B) * (|pos B G t| + |speed p G I t|) := by
    have r : G t - B = B * (exp (pos B G t) - 1) := by
      rw [mul_sub, pos_exp hB hG, mul_one]
    rw [r, abs_mul, abs_of_pos hB]
    linarith only [mul_le_mul_of_nonneg_left (Real.abs_exp_sub_one_le hx) hB.le,
      mul_nonneg hB.le (abs_nonneg (speed p G I t))]
  have hi : |I t - C| ≤ ((2 * (p.b / B) + 1) / p.a) *
      (|pos B G t| + |speed p G I t|) := by
    have ht : (p.b / B) * exp (-pos B G t) = p.b / G t := by
      rw [pos, Real.exp_neg, Real.exp_log (div_pos hG hB)]
      field_simp
    have r : p.a * (I t - C) = (p.b / B) * (exp (-pos B G t) - 1) - speed p G I t := by
      rw [mul_sub (p.b / B), ht, mul_one, hrat, speed]
      ring
    have hs : |exp (-pos B G t) - 1| ≤ 2 * |pos B G t| := by
      simpa only [abs_neg] using Real.abs_exp_sub_one_le
        (show |-pos B G t| ≤ 1 by rwa [abs_neg])
    rw [div_mul_eq_mul_div]
    apply (le_div_iff₀ ha).mpr
    rw [mul_comm _ p.a, ←abs_of_pos ha, ←abs_mul, r]
    refine (abs_sub _ _).trans ?_
    rw [abs_mul, abs_of_pos hq]
    linarith only [mul_le_mul_of_nonneg_left hs hq.le, abs_nonneg (pos B G t),
      mul_nonneg hq.le (abs_nonneg (speed p G I t))]
  rw [stateFactor, add_mul]
  exact add_le_add hg hi

private theorem scaled_exp_zero (A : ℝ) (h : Valid p) :
    Tendsto (fun t : ℝ => A * Real.exp (-(p.rate / 2) * t)) atTop (𝓝 0) := by
  have hr := half_pos h.hr
  have ht : Tendsto (fun t : ℝ => p.rate / 2 * t) atTop atTop :=
    (tendsto_const_mul_atTop_of_pos hr).mpr tendsto_id
  simpa only [Function.comp_def, neg_mul, mul_zero] using
    (Real.tendsto_exp_neg_atTop_nhds_zero.comp ht).const_mul A

theorem state_decay (h : Valid p) (eq : Equilibrium p B C) (sol : Window p G I)
    (hx : ∃ K : ℝ, 0 < K ∧ ∀ᶠ t in atTop,
      (pos B G t) ^ 2 + (speed p G I t) ^ 2 ≤ K * Real.exp (-p.rate * t)) :
    ∃ D : ℝ, 0 < D ∧ ∀ t : ℝ, 0 ≤ t →
      |G t - B| + |I t - C| ≤ D * Real.exp (-(p.rate / 2) * t) := by
  obtain ⟨K, hK, htail⟩ := hx
  let w (t : ℝ) := Real.exp (-(p.rate / 2) * t)
  let A := stateFactor p B * (2 * Real.sqrt K)
  have hF := stateFactor_pos h eq.hB
  have hA : 0 < A := mul_pos hF (mul_pos (by norm_num) (Real.sqrt_pos.mpr hK))
  have hsmall : ∀ᶠ t in atTop, Real.sqrt K * w t < 1 :=
    (scaled_exp_zero (Real.sqrt K) h).eventually (gt_mem_nhds zero_lt_one)
  have later : ∀ᶠ t in atTop, |G t - B| + |I t - C| ≤ A * w t := by
    filter_upwards [htail, hsmall, eventually_ge_atTop (0 : ℝ)] with t hsq hs ht
    have hw : 0 ≤ Real.sqrt K * w t := mul_nonneg (sqrt_nonneg K) (Real.exp_pos _).le
    have hww : (Real.sqrt K * w t) ^ 2 = K * Real.exp (-p.rate * t) := by
      unfold w
      rw [mul_pow, Real.sq_sqrt hK.le, sq, ←Real.exp_add]
      ring_nf
    have hx' : |pos B G t| ≤ Real.sqrt K * w t := by
      apply le_of_sq_le_sq _ hw
      rw [sq_abs, hww]
      exact (le_add_of_nonneg_right (sq_nonneg _)).trans hsq
    have hv' : |speed p G I t| ≤ Real.sqrt K * w t := by
      apply le_of_sq_le_sq _ hw
      rw [sq_abs, hww]
      exact (le_add_of_nonneg_left (sq_nonneg _)).trans hsq
    have hg := sol.posG t ((neg_nonpos.mpr h.hT.le).trans ht)
    refine (state_bound h eq hg (hx'.trans hs.le)).trans ?_
    rw [show A = stateFactor p B * (2 * Real.sqrt K) from rfl, mul_assoc]
    exact mul_le_mul_of_nonneg_left (by linarith only [hx', hv']) hF.le
  obtain ⟨s, hs⟩ := eventually_atTop.mp later
  have hsub : Icc 0 s ⊆ Ici (-p.T) := fun _ hi => (neg_nonpos.mpr h.hT.le).trans hi.1
  have hc : ContinuousOn (fun t => (|G t - B| + |I t - C|) / w t) (Icc 0 s) := by
    have hw : Continuous w := by unfold w; fun_prop
    exact (((sol.cG.mono hsub).sub continuousOn_const).abs.add
      ((sol.cI.mono hsub).sub continuousOn_const).abs).div hw.continuousOn
        (fun _ _ => (Real.exp_pos _).ne')
  obtain ⟨D, hD⟩ := isCompact_Icc.exists_bound_of_continuousOn hc
  refine ⟨max A D, hA.trans_le (le_max_left _ _), fun t ht => ?_⟩
  have hw : 0 < w t := Real.exp_pos _
  rcases le_total s t with after|before
  · exact (hs t after).trans (mul_le_mul_of_nonneg_right (le_max_left _ _) hw.le)
  apply (div_le_iff₀ hw).mp
  have hu := hD t ⟨ht, before⟩
  rw [Real.norm_eq_abs] at hu
  exact (le_abs_self _).trans (hu.trans (le_max_right _ _))

theorem state_converges (h : Valid p)
    (hs : ∃ D : ℝ, 0 < D ∧ ∀ t : ℝ, 0 ≤ t →
      |G t - B| + |I t - C| ≤ D * Real.exp (-(p.rate / 2) * t)) :
    Tendsto G atTop (𝓝 B) ∧ Tendsto I atTop (𝓝 C) := by
  obtain ⟨D, _, hD⟩ := hs
  constructor
  · apply tendsto_iff_norm_sub_tendsto_zero.mpr
    refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ (scaled_exp_zero D h)
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    rw [Real.norm_eq_abs]
    exact (le_add_of_nonneg_right (abs_nonneg _)).trans (hD _ ht)
  · apply tendsto_iff_norm_sub_tendsto_zero.mpr
    refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ (scaled_exp_zero D h)
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    rw [Real.norm_eq_abs]
    exact (le_add_of_nonneg_left (abs_nonneg _)).trans (hD _ ht)

end SDM

end

/-! ## 12. Dissipate -/

/-!
Exponential convergence. We first prove the differential inequality at
each time beyond the initial window when glucose is at most M. This local
form is useful both on an eventual tail and in a first-exit argument.
-/

noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology
namespace SDM
variable {p : Params} {B C R t : ℝ} {G I : ℝ → ℝ}

theorem discrepancy (h : Valid p) (eq : Equilibrium p B C)
    (sol : Window p G I) (ht : p.T < t) {r : ℝ} (hr : r ∈ Icc (t - p.T) t) :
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
    (hb : B ≤ p.M) (sol : Window p G I) (ht : p.T < t) (hg : G t ≤ p.M) :
    ∃ d : ℝ, HasDerivAt (energy p B R G I) d t ∧ d + p.rate * energy p B R G I t ≤ 0 := by
  obtain ⟨r, hr, hy⟩ := speed_deriv h eq sol (h.hT.trans ht)
  have hx := (pos_exp eq.hB (sol.posG t (by linarith only [ht, h.hT]))).trans_le hg
  have hJ : 0 ≤ J p.T (speed p G I) t :=
    intervalIntegral.integral_nonneg (sub_le_self t h.hT.le) fun _ _ => sq_nonneg _
  exact ⟨_, energy_derivative h eq sol ht hy,
    rate_estimate h check hJ (damping_ge h eq.hB hx) (spring_coercive h eq.hB hb hx)
      (discrepancy h eq sol ht hr) (energy_upper h eq check hb sol ht hg)⟩

theorem energy_comparison (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : Window p G I) {s : ℝ} (hs : p.T < s) (hst : s ≤ t)
    (hg : ∀ u ∈ Icc s t, G u ≤ p.M) :
    energy p B R G I t * exp (p.rate * t) ≤ energy p B R G I s * exp (p.rate * s) := by
  let f (u : ℝ) := energy p B R G I u * exp (p.rate * u)
  have hf (u : ℝ) (hu : u ∈ Icc s t) : DifferentiableAt ℝ f u ∧ deriv f u ≤ 0 := by
    obtain ⟨d, hd, hle⟩ := dissipates h eq check hb sol (hs.trans_le hu.1) (hg u hu)
    have de := ((hasDerivAt_id' u).const_mul p.rate).exp
    have df : HasDerivAt f ((d + p.rate * energy p B R G I u) * exp (p.rate * u)) u := by
      refine (hd.mul de).congr_deriv ?_
      ring
    exact ⟨df.differentiableAt, df.deriv.trans_le (mul_nonpos_of_nonpos_of_nonneg hle (exp_pos _).le)⟩
  have anti : AntitoneOn f (Icc s t) :=
    antitoneOn_of_deriv_nonpos (convex_Icc s t)
      (fun u hu => (hf u hu).1.continuousAt.continuousWithinAt)
      (fun u hu => (hf u (interior_subset hu)).1.differentiableWithinAt)
      (fun u hu => (hf u (interior_subset hu)).2)
  exact anti (left_mem_Icc.mpr hst) (right_mem_Icc.mpr hst) hst

theorem log_decay (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (bar : Barrier p) (sol : Window p G I) :
    ∃ K : ℝ, 0 < K ∧ ∀ᶠ t in atTop, (pos B G t) ^ 2 + (speed p G I t) ^ 2 ≤
      K * exp (-p.rate * t) := by
  have hb := equilibrium_below h bar eq
  obtain ⟨s, hs⟩ := eventually_atTop.1 ((eventually_gt_atTop p.T).and (eventually_below h bar sol))
  have hw := weight_pos h
  let A := energy p B R G I s * exp (p.rate * s)
  refine ⟨(|A| + 1) / weight p, by positivity, ?_⟩
  filter_upwards [eventually_ge_atTop s] with t ht
  have h₁ := energy_comparison h eq check hb sol (hs s le_rfl).1 ht (fun u hu => (hs u hu.1).2)
  have h₂ := energy_lower h eq check hb sol (hs t ht).1 (hs t ht).2
  have h₃ := (mul_le_mul_of_nonneg_right h₂ (exp_pos (p.rate * t)).le).trans h₁
  rw [neg_mul, exp_neg, ← div_eq_mul_inv, le_div_iff₀ (exp_pos _), le_div_iff₀ hw]
  linarith only [h₃, le_abs_self A, show A = energy p B R G I s * exp (p.rate * s) from rfl]

end SDM

end

/-! ## 13. Start -/

/-!
Uniform finite-time control near the positive equilibrium.

The first-contact argument and use of squared deviations adapt @soda-hyun's
window proof (desk #13038, bec1e44ffc16217e9aab1955871c5cf0e4d18e2e),
following @brightburrow's biology PR #120 and @dreadloop's statement (#40).
Here the two dissipative terms can be discarded, so only the two cross terms
enter the comparison rate. We use the log-coordinate bound from the coordinate estimates.
-/

noncomputable section
open Set Filter Real MeasureTheory
namespace SDM

theorem equilibrium_lt {p : Params} {B C : ℝ} (h : Valid p)
    (hb : Barrier p) (eq : Equilibrium p B C) : B < p.M := by
  by_contra! hB
  have hα : p.α ≤ B := by linarith [hb.margin, mul_pos h.hb (add_pos h.hT h.hW)]
  have hhalf : 1 / 2 ≤ p.hill B := by
    have hpow := Real.rpow_le_rpow h.hα.le (hα.trans (le_max_left B 0)) h.hγ.le
    have hp := Real.rpow_pos_of_pos h.hα p.γ
    unfold Params.hill
    rw [div_le_div_iff₀ (by norm_num) (by linarith)]
    linarith
  have hC : p.d * (1 - exp (-p.c * p.W)) / (2 * p.c) ≤ C := by
    apply (div_le_iff₀ (mul_pos (by norm_num) h.hc)).mpr
    linarith [eq.insulin, mul_le_mul_of_nonneg_left hhalf h.hd.le,
      mul_pos h.hd (Real.exp_pos (-p.c * p.W))]
  have hloss : p.b < B * (p.e + p.a * C) := by
    apply hb.force.trans_le
    rw [mul_assoc p.a p.d, mul_div_assoc p.a]
    apply le_trans (b := p.M * (p.e + p.a * C))
    · exact mul_le_mul_of_nonneg_left
        (add_le_add_right (mul_le_mul_of_nonneg_left hC h.ha.le) _) h.hM.le
    exact mul_le_mul_of_nonneg_right hB (add_pos h.he (mul_pos h.ha eq.hC)).le
  linarith [eq.glucose]

/-- Before a first contact, every past value is dominated by the current
envelope. Its derivative then dominates the derivative of the deviation. -/
private lemma first_contact {w : ℝ → ℝ} {L K A : ℝ} (hK : 0 < K) (hA : 0 < A)
    (hc : ContinuousOn w (Icc 0 L)) (h0 : w 0 < A)
    (hd : ∀ s ∈ Ioo 0 L, (∀ r ∈ Icc 0 s, w r ≤ A * Real.exp (K * s)) →
      ∃ z, HasDerivAt w z s ∧ z ≤ K * (A * Real.exp (K * s))) :
    ∀ s ∈ Icc 0 L, w s ≤ A * Real.exp (K * L) := by
  let E (s : ℝ) := A * Real.exp (K * s)
  have hm : Monotone E := fun _ _ h =>
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left h hK.le)) hA.le
  have hcE : Continuous E := by unfold E; fun_prop
  let F (s : ℝ) := w s - E s
  have hf : ContinuousOn F (Icc 0 L) := hc.sub hcE.continuousOn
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
  have aux : ∀ s ∈ Ioo 0 u, ∃ z, HasDerivAt F z s ∧ z ≤ 0 := by
    intro s hs
    have hsL := hs.2.trans_le hu.1.2
    have prior : ∀ r ∈ Icc 0 s, w r ≤ E s := by
      intro r hr
      have hfr : F r < 0 := by
        by_contra! hn
        exact (not_le.mpr (hr.2.trans_lt hs.2))
          (csInf_le bd (show r ∈ S from ⟨⟨hr.1, hr.2.trans hsL.le⟩, hn⟩))
      exact (sub_neg.mp hfr).le.trans (hm hr.2)
    obtain ⟨z, hz, hle⟩ := hd s ⟨hs.1, hsL⟩ prior
    have he : HasDerivAt E (K * (A * Real.exp (K * s))) s := by
      have lin : HasDerivAt (fun x => K * x) K s :=
        ((hasDerivAt_id s).const_mul K).congr_deriv (by ring)
      exact (lin.exp.const_mul A).congr_deriv (by ring)
    exact ⟨_, hz.sub he, sub_nonpos.mpr hle⟩
  obtain ⟨s, hs, hder⟩ := exists_deriv_eq_slope F hu0 (hf.mono (Icc_subset_Icc le_rfl hu.1.2))
    fun s hs => (aux s hs).choose_spec.1.differentiableAt.differentiableWithinAt
  obtain ⟨z, hz, hle⟩ := aux s hs
  rw [hz.deriv] at hder
  have hneg := (div_le_iff₀ (sub_pos.mpr hu0)).mp (hder ▸ hle : (F u - F 0) / (u - 0) ≤ 0)
  linarith only [hneg, hF0, hu.2]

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
    {G I : ℝ → ℝ} (sol : Window p G I) {s E : ℝ} (hs : 0 < s)
    (hE : E ≤ (B / 2) ^ 2) (hdev : ∀ r ∈ Icc (s - p.T) s, dev G I B C r ≤ E) :
    ∃ y, HasDerivAt (dev G I B C) y s ∧ y ≤ (p.a * B + 2 * (p.d * p.γ / (2 * B))) * E := by
  obtain ⟨r, hr, hdI⟩ := sol.insulin s hs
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
  have hx : B / 2 ≤ G r := by
    have he := hdel.trans hE
    nlinarith only [eq.hB, he]
  have hsI := sol.posI s ((neg_nonpos.mpr h.hT.le).trans hs.le)
  exact deviation_estimate (add_pos h.he (mul_pos h.ha hsI)).le h.hc.le (mul_pos h.ha eq.hB).le
    (div_pos (mul_pos h.hd h.hγ) (mul_pos (by norm_num) eq.hB)).le (secretion_bound h eq.hB hx)
    (hdev s ⟨sub_le_self _ h.hT.le, le_rfl⟩) hdel

/-- A single history tolerance controls all choices of observation times
over any fixed finite horizon. -/
theorem start_control {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    {L ε : ℝ} (hL : 0 < L) (heps : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ G I : ℝ → ℝ, Window p G I →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| < δ) →
      ∀ t ∈ Icc 0 L, |G t - B| + |I t - C| < ε := by
  let K := p.a * B + 2 * (p.d * p.γ / (2 * B))
  have hK : 0 < K := by
    have ha := h.ha
    have hd := h.hd
    have hγ := h.hγ
    have hB := eq.hB
    dsimp [K]; positivity
  have hEL : 1 < Real.exp (K * L) := Real.one_lt_exp_iff.mpr (mul_pos hK hL)
  let A := min ((B / 2) ^ 2) ((ε / 2) ^ 2) / Real.exp (K * L)
  have hA : 0 < A := by
    have hB := eq.hB
    dsimp [A]; positivity
  have hAL : A * Real.exp (K * L) = min ((B / 2) ^ 2) ((ε / 2) ^ 2) :=
    div_mul_cancel₀ _ (zero_lt_one.trans hEL).ne'
  refine ⟨Real.sqrt A, Real.sqrt_pos_of_pos hA, ?_⟩
  intro G I sol hist
  have hhist (s : ℝ) (hs : s ∈ Icc (-p.T) 0) : dev G I B C s < A := by
    have hsq := pow_lt_pow_left₀ (hist s hs) (add_nonneg (abs_nonneg _) (abs_nonneg _))
      (show (2 : ℕ) ≠ 0 by decide)
    rw [Real.sq_sqrt hA.le] at hsq
    unfold dev
    nlinarith only [hsq, sq_abs (G s - B), sq_abs (I s - C),
      mul_nonneg (abs_nonneg (G s - B)) (abs_nonneg (I s - C))]
  have hs : Icc 0 L ⊆ Ici (-p.T) := fun _ ht => (neg_nonpos.mpr h.hT.le).trans ht.1
  have hc : ContinuousOn (dev G I B C) (Icc 0 L) :=
    (((sol.cG.mono hs).sub continuousOn_const).pow 2).add
      (((sol.cI.mono hs).sub continuousOn_const).pow 2)
  have h0 := hhist 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have hdev : ∀ t ∈ Icc 0 L, dev G I B C t ≤ A * Real.exp (K * L) := by
    apply first_contact hK hA hc h0
    intro s hs prior
    have hE : A * Real.exp (K * s) ≤ (B / 2) ^ 2 :=
      (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
        (mul_le_mul_of_nonneg_left hs.2.le hK.le)) hA.le).trans (hAL.le.trans (min_le_left _ _))
    apply dev_deriv h eq sol hs.1 hE
    intro r hr
    rcases le_total 0 r with hpos | hneg
    · exact prior r ⟨hpos, hr.2⟩
    · have hh := hhist r ⟨by linarith only [hr.1, hs.1], hneg⟩
      have he := Real.one_le_exp_iff.mpr (mul_pos hK hs.1).le
      exact hh.le.trans (le_mul_of_one_le_right hA.le he)
  intro t ht
  have hsmall := (hdev t ht).trans (hAL.le.trans (min_le_right _ _))
  unfold dev at hsmall
  nlinarith only [hsmall, heps, sq_abs (G t - B), sq_abs (I t - C),
    sq_nonneg (|G t - B| - |I t - C|)]

end SDM

end

/-! ## 14. Small -/

/-!
Small initial energy after two memory horizons. The finite-time estimate controls the logarithmic coordinates throughout the interval,
including the history of the speed that enters the memory term.
-/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM

private theorem small_value {p : Params} {B η : ℝ} (h : Valid p) (hB : 0 < B)
    (R : ℝ) (hη : 0 < η) :
    ∃ ρ : ℝ, 0 < ρ ∧ ∀ x y : ℝ, |x| ≤ ρ → |y| ≤ ρ →
      value p B R x y (p.T ^ 2 * ρ ^ 2) < η := by
  let F (q : ℝ × ℝ × ℝ) := value p B R q.1 q.2.1 (p.T ^ 2 * q.2.2 ^ 2)
  have hpot : Continuous (potential p B) :=
    continuous_iff_continuousAt.mpr fun x => (potential_deriv h hB x).continuousAt
  have hcor : Continuous (correction p B) :=
    continuous_iff_continuousAt.mpr fun x => (correction_deriv p B x).continuousAt
  have hf : Continuous F := by unfold F value; fun_prop
  have h0 : F (0, 0, 0) = 0 := by simp [F, value, potential, correction]
  obtain ⟨r, hr, hnear⟩ := Metric.continuousAt_iff.mp (hf.continuousAt (x := (0, 0, 0))) η hη
  refine ⟨r / 2, half_pos hr, ?_⟩
  intro x y hx hy
  have hd : dist (x, y, r / 2) (0, 0, 0) < r := by
    simp only [Prod.dist_eq, Real.dist_eq, sub_zero, max_lt_iff, abs_of_pos (half_pos hr)]
    exact ⟨hx.trans_lt (half_lt_self hr), hy.trans_lt (half_lt_self hr), half_lt_self hr⟩
  have hh := hnear hd
  rw [h0, Real.dist_eq, sub_zero] at hh
  exact (le_abs_self _).trans_lt hh

private theorem small_coords {p : Params} {B C ρ : ℝ} (eq : Equilibrium p B C)
    (hρ : 0 < ρ) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ g i : ℝ, |g - B| + |i - C| < ε →
      |Real.log (g / B)| ≤ ρ ∧ |p.b / g - p.e - p.a * i| ≤ ρ := by
  let f (z : ℝ × ℝ) := (Real.log (z.1 / B), p.b / z.1 - p.e - p.a * z.2)
  have hf : ContinuousAt f (B, C) := by
    have hb : B ≠ 0 := eq.hB.ne'
    unfold f
    fun_prop (disch := simp [hb])
  have h0 : f (B, C) = (0, 0) := by
    have hb := eq.hB.ne'
    have hq : p.b / B = p.e + p.a * C := (div_eq_iff hb).mpr (by linarith [eq.glucose])
    simp [f, hb, hq]
  obtain ⟨ε, hε, hnear⟩ := Metric.continuousAt_iff.mp hf ρ hρ
  refine ⟨ε, hε, ?_⟩
  intro g i hi
  have hd : dist (g, i) (B, C) < ε := by
    simp only [Prod.dist_eq, Real.dist_eq, max_lt_iff]
    exact ⟨(le_add_of_nonneg_right (abs_nonneg _)).trans_lt hi,
      (le_add_of_nonneg_left (abs_nonneg _)).trans_lt hi⟩
  have hh := (hnear hd).le
  rw [h0] at hh
  simpa only [f, Prod.dist_eq, Real.dist_eq, sub_zero, max_le_iff] using hh

private theorem small_memory {T ρ t : ℝ} {y : ℝ → ℝ} (hT : 0 < T) (ht : T < t)
    (hy : ContinuousOn y (Ici 0)) (hs : ∀ s ∈ Icc (t - T) t, |y s| ≤ ρ) :
    memory T y t ≤ T ^ 2 * ρ ^ 2 := by
  have hle := sub_le_self t hT.le
  have hc : ContinuousOn y (Icc (t - T) t) :=
    hy.mono fun _ hu => (sub_nonneg.mpr ht.le).trans hu.1
  have hi := intervalIntegral.integral_mono_on hle
    ((hc.pow 2).intervalIntegrable_of_Icc (μ := volume) hle)
    (g := fun _ => ρ ^ 2) intervalIntegrable_const (fun s hs' => by
      simpa only [sq_abs, Pi.pow_apply] using pow_le_pow_left₀ (abs_nonneg _) (hs s hs') 2)
  rw [intervalIntegral.integral_const, smul_eq_mul, sub_sub_cancel] at hi
  refine (memory_bounds hT ht hy).2.trans ?_
  rw [sq T, mul_assoc]
  exact mul_le_mul_of_nonneg_left hi hT.le

theorem start_energy {p : Params} {B C R : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    (check : RateTest p R) {η : ℝ} (hη : 0 < η) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ G I : ℝ → ℝ, Window p G I →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| < δ) →
      energy p B R G I (2 * p.T) < η := by
  obtain ⟨ρ, hρ, hval⟩ := small_value h eq.hB R hη
  obtain ⟨ε, hε, hcoord⟩ := small_coords eq hρ
  have ht : p.T < 2 * p.T := by linarith [h.hT]
  obtain ⟨δ, hδ, hδ'⟩ := start_control h eq (h.hT.trans ht) hε
  refine ⟨δ, hδ, ?_⟩
  intro G I sol hist
  have hxy (s : ℝ) (hs : s ∈ Icc 0 (2 * p.T)) :
      |pos B G s| ≤ ρ ∧ |speed p G I s| ≤ ρ :=
    hcoord _ _ (hδ' G I sol hist s hs)
  have hmem := small_memory (y := speed p G I) (ρ := ρ) h.hT ht (speed_cont h sol)
    (fun s hs => (hxy s ⟨(sub_nonneg.mpr ht.le).trans hs.1, hs.2⟩).2)
  obtain ⟨hx, hy⟩ := hxy (2 * p.T) ⟨(h.hT.trans ht).le, le_rfl⟩
  exact lt_of_le_of_lt (add_le_add_right (mul_le_mul_of_nonneg_left hmem check.posR.le) _)
    (hval _ _ hx hy)

end SDM

end

/-! ## 15. Stability -/

/-! Stability with one choice of δ for all time-dependent observation windows.
Finite-time control starts the energy comparison. A first-contact argument
keeps glucose below M from then on. -/

noncomputable section
open Real Set Filter MeasureTheory
namespace SDM
variable {p : Params} {B C R t : ℝ} {G I : ℝ → ℝ}

private theorem first_hit {f : ℝ → ℝ} {s t M : ℝ} (hst : s ≤ t)
    (hf : ContinuousOn f (Icc s t)) (hs : f s < M) (ht : M ≤ f t) :
    ∃ u ∈ Icc s t, f u = M ∧ ∀ w ∈ Icc s u, f w ≤ M := by
  let A := Icc s t ∩ f ⁻¹' {M}
  obtain ⟨z, hz, hze⟩ := intermediate_value_Icc hst hf (show M ∈ Icc (f s) (f t) from ⟨hs.le,ht⟩)
  have hc : IsCompact A := isCompact_Icc.of_isClosed_subset
    (hf.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨u, hu, hm⟩ := hc.exists_isMinOn (show A.Nonempty from ⟨z,hz,hze⟩) continuousOn_id
  have huM : f u = M := hu.2
  refine ⟨u, hu.1, huM, ?_⟩
  intro w hw
  by_contra! hbad
  have hwu : w < u := hw.2.lt_of_ne (by intro he; rw [he, huM] at hbad; exact lt_irrefl _ hbad)
  have hwt := hwu.le.trans hu.1.2
  obtain ⟨v, hv, hvM⟩ := intermediate_value_Icc hw.1 (hf.mono (Icc_subset_Icc le_rfl hwt))
    (show M ∈ Icc (f s) (f w) from ⟨hs.le,hbad.le⟩)
  have huv : u ≤ v := hm (show v ∈ A from ⟨⟨hv.1,hv.2.trans hwt⟩,hvM⟩)
  exact hwu.not_ge (huv.trans hv.2)

private theorem small_energy_state (h : Valid p) (eq : Equilibrium p B C)
    (check : RateTest p R) (hb : B ≤ p.M) {ε : ℝ} (heps : 0 < ε) :
    ∃ η : ℝ, 0 < η ∧ ∀ G I : ℝ → ℝ, Window p G I →
      ∀ t, p.T < t → G t ≤ p.M → energy p B R G I t < η →
      |G t - B| + |I t - C| < ε := by
  have hw := weight_pos h
  have hS := stateFactor_pos h eq.hB
  let r := min 1 (ε / stateFactor p B)
  have hr : 0 < r := lt_min one_pos (div_pos heps hS)
  refine ⟨weight p * (r ^ 2 / 2), by positivity, ?_⟩
  intro G I sol t ht hg hE
  have hxy := lt_of_mul_lt_mul_left
    ((energy_lower h eq check hb sol ht hg).trans_lt hE) hw.le
  have hsum : |pos B G t| + |speed p G I t| < r := by
    have hs : (|pos B G t| + |speed p G I t|) ^ 2 < r ^ 2 := by
      linarith only [hxy, sq_nonneg (|pos B G t| - |speed p G I t|),
        sq_abs (pos B G t), sq_abs (speed p G I t)]
    exact lt_of_pow_lt_pow_left₀ 2 hr.le hs
  have hx : |pos B G t| ≤ 1 :=
    (le_add_of_nonneg_right (abs_nonneg _)).trans (hsum.le.trans (min_le_left _ _))
  have hG := sol.posG t (by linarith only [ht,h.hT])
  refine (state_bound h eq hG hx).trans_lt ?_
  rw [mul_comm]
  exact (lt_div_iff₀ hS).mp (hsum.trans_le (min_le_right _ _))

private theorem keep_small (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (hb : B ≤ p.M) (sol : Window p G I) {s η : ℝ} (hs : p.T < s)
    (he : energy p B R G I s < η) (hst : s ≤ t) (hg : ∀ u ∈ Icc s t, G u ≤ p.M) :
    energy p B R G I t < η := by
  have heq := energy_comparison h eq check hb sol hs hst hg
  have ht := energy_lower h eq check hb sol (hs.trans_le hst) (hg t (right_mem_Icc.mpr hst))
  have hn := (mul_nonneg (weight_pos h).le (add_nonneg (sq_nonneg _) (sq_nonneg _))).trans ht
  have he' := mul_le_mul_of_nonneg_left (exp_le_exp.mpr
    (mul_le_mul_of_nonneg_left hst h.hr.le)) hn
  exact (le_of_mul_le_mul_right (he'.trans heq) (exp_pos _)).trans_lt he


/-- Stability is uniform in all choices of observation time, with no
continuity or measurability assumption on those choices. -/
theorem window_stability (h : Valid p) (eq : Equilibrium p B C) (check : RateTest p R)
    (bar : Barrier p) {ε : ℝ} (heps : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ G I : ℝ → ℝ, Window p G I →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| < δ) →
      ∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| < ε := by
  have hb := equilibrium_lt h bar eq
  have hs : p.T < 2 * p.T := by linarith [h.hT]
  have hs0 := h.hT.trans hs
  let ρ := min ε (p.M - B)
  have hρ : 0 < ρ := lt_min heps (sub_pos.mpr hb)
  obtain ⟨η, hη, hsmall⟩ := small_energy_state h eq check hb.le hρ
  obtain ⟨δ₁, hd₁, hstart⟩ := start_control h eq hs0 hρ
  obtain ⟨δ₂, hd₂, hval⟩ := start_energy h eq check hη
  refine ⟨min δ₁ δ₂, lt_min hd₁ hd₂, ?_⟩
  intro G I sol hist t ht
  have hnear := hstart G I sol (fun s hs' => (lt_min_iff.mp (hist s hs')).1)
  have hE := hval G I sol (fun s hs' => (lt_min_iff.mp (hist s hs')).2)
  have hbar (u : ℝ) (hu : |G u - B| + |I u - C| < ρ) : G u < p.M := by
    linarith only [hu.trans_le (min_le_right _ _), le_abs_self (G u - B), abs_nonneg (I u - C)]
  have hbase := hbar _ (hnear _ (right_mem_Icc.mpr hs0.le))
  have propagate (u : ℝ) (hu : 2 * p.T ≤ u)
      (hg : ∀ r ∈ Icc (2 * p.T) u, G r ≤ p.M) : |G u - B| + |I u - C| < ρ :=
    hsmall G I sol u (hs.trans_le hu) (hg u (right_mem_Icc.mpr hu))
      (keep_small h eq check hb.le sol hs hE hu hg)
  rcases le_total t (2 * p.T) with ht' | ht'
  · exact (hnear t ⟨ht,ht'⟩).trans_le (min_le_left _ _)
  apply lt_of_lt_of_le _ (show ρ ≤ ε from min_le_left _ _)
  apply propagate t ht'
  intro r hr
  by_contra! hbad
  have hc : ContinuousOn G (Icc (2 * p.T) r) :=
    sol.cG.mono fun _ hu => (neg_nonpos.mpr h.hT.le).trans (hs0.le.trans hu.1)
  obtain ⟨u, hu, huM, hg⟩ := first_hit hr.1 hc hbase hbad.le
  exact (hbar u (propagate u hu.1 hg)).ne huM

end SDM

end

/-! ## 16. Conclusion -/

/-!
Statement of the distributed-delay result. The stability radius is chosen
before the time-dependent probability law. The prefactor in the exponential
bound is chosen after the trajectory. No choice of a derivative of the
initial history or of a rate of change of the law occurs in these hypotheses.
-/

noncomputable section
open Real Set Filter MeasureTheory
open scoped Topology
namespace SDM

/-- A classical solution enters an absorbing region and its energy
satisfies the claimed differential inequality there. -/
def EnergyTail (p : Params) (B R : ℝ) (G I : ℝ → ℝ) : Prop :=
  ∀ᶠ t in atTop, G t ≤ p.M ∧
    weight p * ((pos B G t) ^ 2 + (speed p G I t) ^ 2) ≤ energy p B R G I t ∧
    ∃ d : ℝ, HasDerivAt (energy p B R G I) d t ∧ d ≤ -p.rate * energy p B R G I t

/-- For the current state and also for each complete segment after time T. -/
def StateDecay (p : Params) (B C : ℝ) (G I : ℝ → ℝ) : Prop :=
  ∃ D : ℝ, 0 < D ∧
    (∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| ≤ D * exp (-(p.rate / 2) * t)) ∧
    (∀ t : ℝ, p.T ≤ t → ∀ s ∈ Icc (t - p.T) t,
      |G s - B| + |I s - C| ≤ D * exp (-(p.rate / 2) * (t - p.T)))

/-- Conditional stability and exponential attraction of a fixed positive equilibrium.
Only the initial history must be positive. The equations must hold classically
at every t > 0. This does not assert solvability for discontinuous forcing. -/
structure DistributedResult (p : Params) (B C R : ℝ) : Prop where
  stable : ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧
    ∀ (μ : ℝ → Measure ℝ) (G I : ℝ → ℝ), HistorySolution p G I μ →
      (∀ s ∈ Icc (-p.T) 0, |G s - B| + |I s - C| < δ) →
      ∀ t : ℝ, 0 ≤ t → |G t - B| + |I t - C| < ε
  attracts : ∀ (μ : ℝ → Measure ℝ) (G I : ℝ → ℝ), HistorySolution p G I μ →
    (∀ t : ℝ, 0 ≤ t → 0 < G t ∧ 0 < I t) ∧
    EnergyTail p B R G I ∧ StateDecay p B C G I ∧
    Tendsto G atTop (𝓝 B) ∧ Tendsto I atTop (𝓝 C)

def Certified (p : Params) (R : ℝ) : Prop :=
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C : ℝ, Equilibrium p B C → DistributedResult p B C R

theorem certify {p : Params} {R : ℝ} (h : Valid p) (bar : Barrier p)
    (check : RateTest p R) : Certified p R := by
  refine ⟨exists_eq h, ?_⟩
  intro B C eq
  constructor
  · intro ε he
    obtain ⟨δ, hd, hl⟩ := window_stability h eq check bar he
    exact ⟨δ, hd, fun _ G I sol => hl G I ((sol.distributed h).window h)⟩
  · intro μ G I sol
    have w := (sol.distributed h).window h
    have hb := equilibrium_below h bar eq
    have hdec := state_decay h eq w (log_decay h eq check bar w)
    refine ⟨?_, ?_, ?_, state_converges h hdec⟩
    · intro t ht
      have ht' := (neg_nonpos.mpr h.hT.le).trans ht
      exact ⟨w.posG t ht', w.posI t ht'⟩
    · filter_upwards [eventually_gt_atTop p.T, eventually_below h bar w] with t ht hG
      obtain ⟨d, hd, hu⟩ := dissipates h eq check hb w ht hG
      exact ⟨hG, energy_lower h eq check hb w ht hG, d, hd, by linarith only [hu]⟩
    · obtain ⟨D, hD, hbound⟩ := hdec
      refine ⟨D, hD, hbound, ?_⟩
      intro t ht s hs
      refine (hbound s ((sub_nonneg.mpr ht).trans hs.1)).trans ?_
      apply mul_le_mul_of_nonneg_left _ hD.le
      exact exp_le_exp.mpr (mul_le_mul_of_nonpos_left hs.1 (neg_nonpos.mpr (half_pos h.hr).le))

/-- Subject 7. Maximum lag 32.65, energy rate 1/400000, state rate 1/800000. -/
theorem subject7 : Certified fit7 0.002909 := certify valid7 barrier7 rates7

/-- Subject 27. Maximum lag 55.4, energy rate 1/6000000, state rate 1/12000000. -/
theorem subject27 : Certified fit27 0.0008252 := certify valid27 barrier27 rates27

/-- Both enlarged windows in @joshbuva's LTS desk note 11328. -/
theorem distributed_delay :
    Certified fit7 0.002909 ∧ Certified fit27 0.0008252 :=
  ⟨subject7, subject27⟩

end SDM

end
```

</details>
