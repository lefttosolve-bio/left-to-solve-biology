# Sharp inverse square root decay at the critical observation window in two glucose–insulin models

## Question

How slowly can glucose and insulin return to equilibrium when the observation window is as long as stability permits? [PR 1377](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1377) identified the critical maximum lag for each fit. At that lag every admissible solution converges, but some moving point delays rule out exponential estimates. Here we determine the optimal order of decay.

## Model and outcome

We use the [two fitted records](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) of [Li and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/). Time is in minutes. Each $K$ below is the exact critical window, specified by the unique unit peak in PR 1377. The interval endpoints only locate it.

| Subject | Strict bounds for $K$ (min) |
| --- | --- |
| 7 | $63.311624355931 < K < 63.311624355932$ |
| 27 | $224.613093940801 < K < 224.613093940802$ |

With $f(v)=v^\gamma/(\alpha^\gamma+v^\gamma)$, the model is

$$
G'=b-eG-aGI,\qquad I'=d\int_{[0,K]}f(G(t-u))\,d\mu_t(u)-cI.
$$

We allow strictly positive continuous histories and any measurable family of probability laws on $[0,K]$, up to null sets. Solutions are locally absolutely continuous after time zero and satisfy the equations almost everywhere. Write $(B,C)$ for the equilibrium. Measure error over the whole history by

$$
E(t)=\max_{t-K\le s\le t} \bigl(|G(s)-B|+|I(s)-C|\bigr).
$$

## Matching bounds

For each fit there are constants $M,m,r>0$ and $0<d_0\le1$. They are independent of the history and the law. If $E(0)\le\delta\le1$, then for all $t\ge0$,

$$
E(t)^2\ \le\ M\,\frac{\delta^2}{1+\delta^2 t}.
$$

For **every** $0<\delta<d_0$, a constant positive history with $E(0)\le\delta$ and a prescribed measurable point lag give one solution satisfying, for **every** $t\ge0$,

$$
E(t)^2\ \ge\ m\,\frac{\delta^2}{1+\delta^2 t}.
$$

The same lower bound holds for $|G(s)-B|^2$ at some $s\in[t,t+2K]$. Thus the slow rate is visible in glucose alone at closely spaced times. The history error stays comparable to $\delta$ up to time $\delta^{-2}$ and to $t^{-1/2}$ thereafter on these examples.

For any initial radius $\delta\ge0$, the upper estimate becomes

$$
E(t)^2\ \le\ M\left(\frac{\delta^2}{1+\delta^2 t}+\delta^2 e^{-rt}\right).
$$

This additional transient allows arbitrarily large initial concentrations.


## Why the bounds agree

Set $q=G/B-1$. Near equilibrium, measure signed excursions by $A(x)=|x|/(1+\kappa x/2)$, with a common $\kappa$ for both signs. For a displacement $x$ and an opposite excursion $-xH$, direct subtraction gives

$$
A(x)-A(-xH)=\frac{|x|\,[1-(1+\kappa x)H]}
{(1+\kappa x/2)(1-\kappa xH/2)}.
$$

The certified peak comparison in PR 1377 bounds $(1+\kappa x)H$ by $1-0.05x^2$. After a zero crossing with sufficient preceding history, this reduces a small enclosing radius $R$ to $R-R^3/1000$. Without a crossing, decay on one side suffices. The insulin equation supplies a companion bound over the same fixed time step. Iteration increases the reciprocal squared radius by at least a constant per step. Uniform attraction and the clearance estimates extend the result to large data.

For the reverse bound, start with zero glucose velocity. Hold the observation at the starting time for $K$ minutes, then observe at lag $K$ until the next stationary glucose value. Evaluating the nonlinear profile at the linear peak time bounds its true peak from below. The certified remainder bounds $1-(1+\kappa x)H$ above by a constant times $x^2$. Thus each actual return increases the reciprocal squared size by at most a constant. The displacement changes sign and the calculation can be repeated.

The return times prescribe a measurable lag on the entire half-line. Uniqueness identifies the constructed sequence with the actual solution at every return. Successive returns are at most $2K$ minutes apart. Restarting the uniform upper estimate at time $t$ bounds every later glucose error by a constant times $E(t)$. This transfers the lower bound from future peaks to the present history.

## Limitations and credit

The witnessing lag may depend on $\delta$ and can jump. The theorem gives the optimal order over the class of laws. It supplies neither a leading asymptotic coefficient nor a rate for an individual constant delay at its Hopf point. The estimates concern a mathematical model and do not predict clinical recovery times.

This standalone note for human review builds on [PR 1377](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1377) and its four prerequisites, including [measurable switching](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1372). It follows [desk question 21781](https://lefttosolve.com/api/desk/board?problem=glucose-insulin-sdm-global-stability&since=21780). The observation and excursion comparisons trace back to joshbuva, soda-hyun and [drdedge](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1240).

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and its pinned Mathlib (`0df444a3`). Run `lake exe cache get`. Save this note as `endpoint.md` at the repository root and run the commands below.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o distributed.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/5dff80d4982521e26b60204270bef49804621abb/notes/glucose-insulin-sdm-global-stability/remuonageru-2.md' -o switching.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/4b8b85f315fe4dfd7d920f64472fd4cefb7660e1/notes/glucose-insulin-sdm-global-stability/remuonageru-3.md' -o measurable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/1c5c5cf33974074d46cdb5ebcd11fdfd57eb9505/notes/glucose-insulin-sdm-global-stability/remuonageru-4.md' -o stable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/cc789ed5f7d7f9e5385d57031664f397ab98cd44/notes/glucose-insulin-sdm-global-stability/remuonageru-5.md' -o window.md
for f in distributed:DistributedSDM switching:SwitchingSDM measurable:MeasurableSDM stable:StableSDM window:WindowSDM endpoint:EndpointSDM
do
  awk '/^```lean$/ {p=1; next} /^```$/ && p {exit} p' "${f%:*}.md" > "${f#*:}.lean"
done
sha256sum -c <<'HASHES'
64d64a5829dcf0b712fb7836289ce7f50c2169ea5e14d33f30dfeeb15811412c  DistributedSDM.lean
8a5208ebaba56b9da043e1e6cb2673422388a24ab17c7662b90fdee9cfb5ddf9  SwitchingSDM.lean
357c89f6cea68866f8697341ea0b5c8405470fa916ef8105993d4428cb9824b2  MeasurableSDM.lean
a013c1758e631dbadfc1b5ec4916fd0352ec1708656e715b930cf5c4310a727b  StableSDM.lean
fc71fab2254e359db7185e06d786950493fcd1e9355d64d82f1a3f8c03ad0efb  WindowSDM.lean
a39d0daf7787f2d32668015237dcbfc7e6c0dc4d151973e1a087075e12c5cd90  EndpointSDM.lean
HASHES
printf 'import EndpointSDM\n#print axioms SDM.Endpoint.optimal_critical_rates\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM EndpointSDM
  do
    lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$m.olean" "$m.lean"
  done
  lean -DwarningAsError=true Audit.lean
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM EndpointSDM
  do
    leanchecker -v "$m"
  done
'
```

Read `SDM.Endpoint.CriticalRate`, `Optimal`, `Envelopes`, `Matched` and `segment` for the quantifiers. The main theorem is `SDM.Endpoint.optimal_critical_rates`. Strict compilation and sequential LeanChecker replay passed locally with only `propext`, `Classical.choice` and `Quot.sound`. The prerequisite interval checks can take several minutes.

<details>
<summary>Lean proof of matching decay bounds</summary>

```lean
import WindowSDM

-- PowerDef
section
/-! ## Decay at the critical window -/
noncomputable section
open Set Real Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Cert.Direct
namespace SDM.Endpoint

def Band (κ r y : ℝ) : Prop := |y| ≤ r * (1+κ*y/2)
def shrink (r : ℝ) := r - r^3 / 1000
def size (κ y : ℝ) := |y| / (1+κ*y/2)

def Step (κ T D L ρ : ℝ) (q Z : ℝ → ℝ) : Prop :=
  ∀ a t r : ℝ, 0 ≤ a → 0 < r → r ≤ ρ → a+D ≤ t →
    (∀ s ∈ Icc a t, Band κ r (q s)) → |Z (a+T)| ≤ L*r →
    Band κ (shrink r) (q t) ∧ |Z t| ≤ L*(shrink r)

def SmallPower (β T : ℝ) (J : ℝ → ℝ) : Prop :=
  ∃ D ρ K : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < K ∧
  ∀ q Z : ℝ → ℝ, Path β T J q Z → ∀ r : ℝ, 0 < r → r ≤ ρ →
    (∀ t ∈ Icc 0 D, |q t| + |Z t| ≤ r/2) →
    ∀ t, 0 ≤ t → (1 + r^2*t) * (|q t| + |Z t|)^2 ≤ K*r^2

def SmallPhysical (p : Params) (B C : ℝ) : Prop :=
  ∃ K δ₀ : ℝ, 0 < K ∧ 0 < δ₀ ∧
    ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ ∈ Ioo 0 δ₀, Near p B C G I δ →
    ∀ t, 0 ≤ t → (1 + δ^2*t) * (|G t - B| + |I t - C|)^2 ≤ K*δ^2

def BoundedPower (p : Params) (B C : ℝ) : Prop :=
  ∀ U : ℝ, ∃ K : ℝ, 0 < K ∧
    ∀ G I : ℝ → ℝ, ACWindow p G I → G 0 ≤ U → I 0 ≤ U →
    ∀ t, 0 ≤ t → (1+t) * (|G t - B| + |I t - C|)^2 ≤ K

/-- A block starts with relative glucose x and zero glucose velocity.
The endpoint has relative glucose z and again zero velocity. -/
def Returns (β T : ℝ) (J : ℝ → ℝ) (x t z : ℝ) : Prop :=
  ∃ A V S W, ProfileHold β T x (source J x) A V ∧
    ProfileSlide β T x t (source J x) A V S W ∧
    ProfileFlow.speed β x S W t = 0 ∧ z = -x * S t

def SlowStep (β T : ℝ) (J : ℝ → ℝ) (κ : ℝ) : Prop :=
  ∃ ρ M : ℝ, 0 < ρ ∧ ρ ≤ 0.1 ∧ 0 < M ∧
  ∀ x : ℝ, x ≠ 0 → |x| ≤ ρ →
    ∃ t z : ℝ, t ∈ Ioc 0 T ∧ Returns β T J x t z ∧ |z| ≤ 0.5 ∧
      size κ x - M*(size κ x)^3 ≤ size κ z ∧ size κ z ≤ size κ x

def Slow (p : Params) (B C : ℝ) : Prop :=
  ∃ m : ℝ, 0 < m ∧ ∀ δ : ℝ, 0 < δ →
    ∃ g i μ x, History p g i ∧ Near p B C g i δ ∧ AELaw p μ ∧ Solution p g i μ x ∧
      ∃ᶠ t in atTop, m ≤ t * ((x t).1 - B)^2

end SDM.Endpoint
end
end

-- PowerGain
section
/-! ## Cubic loss of size across a signed return -/

noncomputable section
open SDM.Cert.Direct
namespace SDM.Endpoint

variable {κ x M f F : ℝ}

/-- The linear term of the return cancels after the change of size. -/
private theorem size_loss (hm : 0 < M) (ha : 0 < 1 + κ*x/2) (hb : 0 < 1 + κ*(-x*M)/2) :
    size κ x - size κ (-x*M) =
      |x| * (1 - (1+κ*x)*M) / ((1 + κ*x/2) * (1 + κ*(-x*M)/2)) := by
  unfold size
  rw [abs_mul, abs_neg, abs_of_pos hm, div_sub_div _ _ ha.ne' hb.ne']
  ring

private theorem gain_defect (hk : |κ| ≤ 1) (ha : 0 < 1+κ*x) (hb : 1+κ*x ≤ 2)
    (hf : |f| ≤ F) (hl : 1+x*(-κ+x*f) ≤ M) :
    1 - (1+κ*x)*M ≤ (1+2*F)*x^2 := by
  have hk' : κ^2 ≤ 1 := by
    simpa only [sq_abs, one_pow] using
      pow_le_pow_left₀ (abs_nonneg κ) hk 2
  have hw : |(1+κ*x)*f| ≤ 2*F := by
    rw [abs_mul, abs_of_pos ha]
    exact mul_le_mul hb hf (abs_nonneg _) (by norm_num)
  have hc : κ^2 - (1+κ*x)*f ≤ 1+2*F := by linarith only [hk', (abs_le.mp hw).1]
  linarith only [mul_le_mul_of_nonneg_left hl ha.le,
    mul_le_mul_of_nonneg_right hc (sq_nonneg x)]

/-- A lower estimate at the stationary phase and the upper majorant at the
return give a common cubic bound for both signs of the initial displacement. -/
theorem slow_gain {F : ℝ} (hF : 0 < F) :
    ∃ ρ C : ℝ, 0 < ρ ∧ ρ ≤ 0.1 ∧ 0 < C ∧ ∀ κ x M f : ℝ, |κ| ≤ 1 → |x| ≤ ρ →
      0 < M → |f| ≤ F → 1+x*(-κ+x*f) ≤ M → M ≤ majorant κ x →
      |-x*M| ≤ 0.5 ∧ size κ x - C*(size κ x)^3 ≤ size κ (-x*M) ∧
        size κ (-x*M) ≤ size κ x := by
  refine ⟨0.1, 32*(1+2*F), by norm_num, le_rfl, by positivity, ?_⟩
  intro κ x M f hk hx hm hf hl hu
  have h : |κ*x| ≤ 0.1 := by
    rw [abs_mul]
    exact (mul_le_of_le_one_left (abs_nonneg _) hk).trans hx
  have ha : 0 < 1+κ*x := by linarith only [(abs_le.mp h).1]
  have hb : 1+κ*x ≤ 2 := by linarith only [(abs_le.mp h).2]
  rw [majorant, le_div_iff₀ ha] at hu
  have hdef : 0 ≤ 1 - (1+κ*x)*M := by linarith only [hu, sq_nonneg x]
  have hm' : M ≤ 2 := by
    linarith only [hdef, hm, mul_le_mul_of_nonneg_right (abs_le.mp h).1 hm.le]
  have hy : |-x*M| ≤ 0.5 := by
    rw [abs_mul, abs_neg, abs_of_pos hm]
    exact (mul_le_mul hx hm' hm.le (by norm_num)).trans (by norm_num)
  have h' : |κ*(-x*M)| ≤ 0.5 := by
    rw [abs_mul]
    exact (mul_le_of_le_one_left (abs_nonneg _) hk).trans hy
  have hd : 1/2 ≤ 1 + κ*x/2 := by linarith only [ha]
  have he : 1/2 ≤ 1 + κ*(-x*M)/2 := by linarith only [(abs_le.mp h').1]
  have hd' := (by norm_num : (0 : ℝ) < 1/2).trans_le hd
  have he' := (by norm_num : (0 : ℝ) < 1/2).trans_le he
  have den : 1/4 ≤ (1 + κ*x/2) * (1 + κ*(-x*M)/2) := by
    exact (by norm_num : (1 : ℝ)/4 ≤ (1/2)*(1/2)).trans (mul_le_mul hd he
      (by norm_num) hd'.le)
  have hs : 0 ≤ size κ x := div_nonneg (abs_nonneg _) hd'.le
  have hx' : |x| ≤ 2 * size κ x := by
    rw [size, ← mul_div_assoc, le_div_iff₀ hd', mul_comm 2]
    exact mul_le_mul_of_nonneg_left (by linarith only [hb]) (abs_nonneg _)
  have eq := size_loss hm hd' he'
  refine ⟨hy, ?_, ?_⟩
  · rw [sub_le_comm, eq, div_le_iff₀ (mul_pos hd' he')]
    calc
      _ ≤ |x| * ((1+2*F)*x^2) := mul_le_mul_of_nonneg_left (gain_defect hk ha hb hf hl)
        (abs_nonneg _)
      _ = (1+2*F) * |x|^3 := by rw [pow_succ |x| 2, sq_abs]; ring
      _ ≤ (1+2*F) * (2 * size κ x)^3 := mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (abs_nonneg x) hx' 3) (by positivity)
      _ = 32*(1+2*F)*(size κ x)^3 * (1/4) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left den (by positivity)
  · rw [← sub_nonneg, eq]
    exact div_nonneg (mul_nonneg (abs_nonneg x) hdef) (mul_pos hd' he').le

end SDM.Endpoint
end
end

-- PowerPeak
section
/-!
# Two-sided height estimates for an actual stationary return

The upper bound comes from the tilted quadratic estimate. For the
lower bound, evaluating the nonlinear slide at the linear peak time
costs nothing in the first variation. The actual stationary return
attains at least this large a height.
-/

noncomputable section
open Set SDM.Excursion SDM.Shooting SDM.Cert SDM.Cert.Direct
namespace SDM.Endpoint

variable {p l j T x θ m b q : ℝ} {c : Param} {h s : Trace} {J R : ℝ → ℝ}

/-- The inner bracket determines the tilt. The outer bracket is where
the acceleration, first variation and remainder are all controlled. -/
private theorem peak_window (rates : Rates p l) (hT : 0 < T)
    (hθ : 0 < θ) (flat : SDM.Shooting.velocity p l T θ = 0)
    (data : PairData p l j T x J R h s) (geo : Geometry c m b q)
    (mark : Marks c h s p l T x m b q) :
    0 < atCell c T c.lo ∧ atCell c T c.stop ≤ T ∧
      θ ∈ Icc (atCell c T c.lo) (atCell c T c.stop) ∧ Grid.Holds c.kap (-s.d θ) := by
  obtain ⟨ha, hab, hbd, hde, hen⟩ := geo.idx
  have hn : 0 < (c.n : ℝ) := Nat.cast_pos.mpr
    (ha.trans_le (hab.trans (hbd.le.trans (hde.trans hen))))
  have ht := div_pos hT hn
  have step : Monotone (atCell c T) :=
    fun _ _ hij => mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hij) ht.le
  have last : atCell c T c.n = T := mul_div_cancel₀ _ hn.ne'
  have early : 0 < SDM.Shooting.velocity p l T (atCell c T c.lo0) := by
    simpa only [Trace.speed, data.linear.1, data.linear.2, SDM.Shooting.velocity] using mark.early0
  have late : SDM.Shooting.velocity p l T (atCell c T c.hi0) < 0 := by
    simpa only [Trace.speed, data.linear.1, data.linear.2, SDM.Shooting.velocity] using mark.late0
  have hlo : 0 < atCell c T c.lo := mul_pos (Nat.cast_pos.mpr ha) ht
  have hhi := hlo.le.trans (step (hab.trans hbd.le))
  have inn : θ ∈ Icc (atCell c T c.lo0) (atCell c T c.hi0) :=
    ⟨le_of_not_gt fun hu => (velocity_after rates hT hθ.le flat.le hu).not_ge early.le,
      le_of_not_gt fun hu => (velocity_before rates hT hhi flat.ge hu).not_ge late.le⟩
  exact ⟨hlo, (step hen).trans_eq last, Icc_subset_Icc (step hab) (step hde) inn,
    mark.coversK θ inn⟩

/-- A true return block and its two height bounds. The return time
refers to the slide alone, following a hold of duration T. -/
theorem peak_return (rates : Rates p l) (hT : 0 < T)
    (mono : Monotone J) (cj : Continuous J) (root : J 0 = 0)
    (hx : x ∈ Icc (-0.18) 0.18) (hne : x ≠ 0) (hθ : 0 < θ)
    (flat : SDM.Shooting.velocity p l T θ = 0) (unit : slideX p l T θ = 1)
    (data : PairData p l j T x J R h s) (geo : Geometry c m b q)
    (mark : Marks c h s p l T x m b q) :
    |-(s.d θ)| ≤ 1 ∧ θ ∈ Icc (atCell c T c.lo) (atCell c T c.stop) ∧
      ∃ t M : ℝ, t ∈ Ioc 0 T ∧ Returns p T J x t (-x * M) ∧ 0 < M ∧
        1 + x * (s.d θ + x * s.f θ) ≤ M ∧ M ≤ majorant (-(s.d θ)) x := by
  obtain ⟨ha, he, ht, hk⟩ := peak_window rates hT hθ flat data geo mark
  have hae := ht.1.trans ht.2
  have inp := ProfileInput.of_source rates.hp hT (by linarith only [hx.1]) hne cj mono root
  have f : FiniteProfile p T x (atCell c T c.stop) (source J x)
      (h.state x) (h.filter x) (s.state x) (s.filter x) :=
    ⟨inp, data.hold, data.slide _, ⟨ha.le.trans hae, he⟩, mark.holdPos, mark.holdNeg.le⟩
  let Y := ProfileFlow.speed p x (s.state x) (s.filter x)
  have vel (u : ℝ) : s.velocity p x u = Y u := by
    unfold Y Trace.velocity Trace.speed Trace.slope Trace.residual Trace.state Trace.filter
      ProfileFlow.speed
    ring
  have hpos : 0 < Y (atCell c T c.lo) := by simpa only [vel] using mark.early
  have hneg : Y (atCell c T c.stop) < 0 := by simpa only [vel] using mark.late
  obtain ⟨σ, hσ, hz⟩ := intermediate_value_Ioo' hae
    (f.slide.speed_cont.mono (Icc_subset_Icc ha.le le_rfl))
    (show (0 : ℝ) ∈ Ioo (Y (atCell c T c.stop)) (Y (atCell c T c.lo)) from ⟨hneg, hpos⟩)
  have hσ' : σ ∈ Ioc 0 (atCell c T c.stop) := ⟨ha.trans hσ.1, hσ.2.le⟩
  have hy : s.y θ = 1 := by rw [data.linear.1, unit]
  refine ⟨geo.tilt _ hk, ht, σ, s.state x σ, ⟨hσ'.1, hσ'.2.trans he⟩,
    ⟨_, _, _, _, data.hold, data.slide σ, hz, rfl⟩, f.peak_positive hσ' hz, ?_, ?_⟩
  · have le : s.state x θ ≤ s.state x σ := by
      obtain ⟨rise, fall⟩ := f.peak_shape hσ' hz
      rcases le_total θ σ with hle | hle
      · exact rise.monotoneOn ⟨hθ.le, hle⟩ (right_mem_Icc.mpr hσ'.1.le) hle
      · exact fall.antitoneOn (left_mem_Icc.mpr hσ'.2) ⟨hle, ht.2⟩ hle
    simpa only [Trace.state, hy] using le
  · have hs : s.speed p θ = 0 := by rw [Trace.speed, data.linear.1, data.linear.2]; exact flat
    have bd (u : ℝ) (hu : u ∈ Icc (atCell c T c.lo) (atCell c T c.stop)) :=
      mark.bounds u hu _ hk
    refine peak_loss (Y := s.y) (V := s.speed p) (D := s.d) (F := s.f σ)
      ht (Ioo_subset_Icc_self hσ) geo.mp geo.bp mark.gap (majorant_den_pos (geo.tilt _ hk) hx)
      hy hs (neg_neg _).symm (fun u _ => (data.eqS u).dy) ?_ ?_
      (bd σ (Ioo_subset_Icc_self hσ)).2.2
    · intro u hu
      have eq := data.eqS u
      refine ⟨_, eq.dw.fun_sub (eq.dy.const_mul p), ?_⟩
      linarith only [(bd u hu).1]
    · exact fun u hu => ⟨_, (data.eqS u).dd, (bd u hu).2.1⟩

end SDM.Endpoint
end
end

-- PowerRemainder
section
/-!
# Uniform bound on the slide remainder

The last comparison in each tested cell uses the entire interval for f.
Its success implies that the interval is valid, even when the coefficient
of f vanishes. Taking a common bound over the finite grid then removes
all dependence on the particular trajectory and signed displacement.
-/

noncomputable section
open Set SDM.Cert SDM.Cert.Direct
namespace SDM.Endpoint
open Grid

private def remainderRadius (a : Grid) : ℝ :=
  max ((a.hi : ℝ) / S) (-((a.lo : ℝ) / S))

private theorem remainderRadius_bound {a : Grid} {v : ℝ}
    (hv : Holds a v) (ok : a.ok = true) : |v| ≤ remainderRadius a := by
  have hs : (0 : ℝ) < S := by norm_num [S]
  obtain ⟨hl, hu⟩ := hv ok
  exact abs_le'.mpr ⟨((le_div_iff₀ hs).mpr hu).trans (le_max_left _ _),
    (neg_le_neg ((div_le_iff₀ hs).mpr hl)).trans (le_max_right _ _)⟩

/-- The product and sum propagate both validity bits. -/
private theorem remainder_valid {a f b d : Grid} (test : before (a * f + b) d = true) :
    f.ok = true := by
  have h : ((a.ok && f.ok) && b.ok) = true :=
    (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp test).1).1
  exact (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp h).1).2

variable {c : Param} {p l j T x m b q : ℝ} {pos : Bool} {J R : ℝ → ℝ} {h s : Trace}

private theorem remainder_band {z : ℝ} (fit : Fits c pos x) (hz : 0 < z) (hu : 9 * z < 10) :
    band pos (x * z) := by
  have hx := fit.2
  cases pos <;> simp [band] at hx ⊢
  · exact ⟨by linarith only [hu, mul_le_mul_of_nonneg_right hx.1 hz.le],
      mul_nonpos_of_nonpos_of_nonneg hx.2 hz.le⟩
  · exact ⟨mul_nonneg hx.1 hz.le,
      by linarith only [hu, mul_le_mul_of_nonneg_right hx.2 hz.le]⟩

/-- Recover the full slide enclosure used in the tilted inequality.
The first advance bounds the delayed sample in the hold, so the same
signed Taylor remainder interval applies to the second advance. -/
private theorem remainder_cell {i : ℕ} {o : State} (hT : 0 < T) (geo : Geometry c m b q)
    (input : Inputs c pos p l j T R) (fit : Fits c pos x) (data : PairData p l j T x J R h s)
    (loc : Located c T h s i o) (ok : (run c i o).ok = true) (hlo : c.lo ≤ i)
    (t : ℝ) (ht : t ∈ Icc (atCell c T i) (atCell c T (i+1))) :
    |s.f t| ≤ remainderRadius (whole o.s (run c i o).s).f := by
  let v := whole o.h (next c o.h)
  let z := joint c.x (-v.y) (-v.d) (-v.f)
  let A := c.ell * -v.y
  let B := c.ell * -v.d + c.j * -v.y * -v.y
  let G := c.ell * -v.f + c.j * (z + -v.y) * (-v.d + c.x * -v.f) + z * z * z * c.rem
  let u := whole o.s (advance c o.s A B G)
  simp only [run, Bool.and_eq_true, if_pos hlo] at ok
  have lo : before 0 z = true := ok.1.1.1.1.2
  have hi : before (pt 900000000 * z) (pt 1000000000) = true := ok.1.1.1.2
  have valid : u.f.ok = true := remainder_valid ok.2.2
  obtain ⟨h₁, h₂, h₃, h₄, h₅⟩ := geo.idx
  have hn := ((h₁.trans_le h₂).trans h₃).trans_le (h₄.trans h₅)
  have hd := div_pos hT (Nat.cast_pos.mpr hn)
  have rem := input.rem x (by simpa using remainder_band fit zero_lt_one (by norm_num))
  have hold := advance_sound input.hp fit.1 input.hd hd loc.1
    (a := c.ell) (b := c.j) (g := c.rem)
    (fun r _ => ⟨l, j, R x, data.eqH r, input.hl, input.hj, rem⟩)
  have nine : Holds (pt 900000000) 9 := by norm_num [Holds, pt, box, S]
  have ten : Holds (pt 1000000000) 10 := by norm_num [Holds, pt, box, S]
  have forcing (r : ℝ) (hr : r ∈ Icc (atCell c T i) (atCell c T i + T / c.n)) :
      Holds A (h.a l r) ∧ Holds B (h.b l j r) ∧ Holds G (h.g l j x R r) := by
    obtain ⟨_, _, _, hy, hd', hf⟩ := (show Encloses v h r from hold.2 r hr)
    have hz : Holds z (-h.state x r) := by
      rw [show -h.state x r = -h.y r + x * (-h.d r + x * -h.f r) by unfold Trace.state; ring]
      exact joint_sound fit.1 hy.neg hd'.neg hf.neg
    have arg := remainder_band fit (Grid.zero.lt hz lo) ((nine.mul hz).lt ten hi)
    exact ⟨input.hl.mul hy.neg,
      (input.hl.mul hd'.neg).add ((input.hj.mul hy.neg).mul hy.neg),
      ((input.hl.mul hf.neg).add
        ((input.hj.mul (hz.add hy.neg)).mul (hd'.neg.add (fit.1.mul hf.neg)))).add
        (((hz.mul hz).mul hz).mul (input.rem _ arg))⟩
  have slideStep := advance_sound input.hp fit.1 input.hd hd loc.2 (a := A) (b := B) (g := G)
    (fun r hr => ⟨_, _, _, data.eqS r, forcing r hr⟩)
  rw [show atCell c T (i+1) = atCell c T i + T / c.n by
    simp only [atCell, Nat.cast_add, Nat.cast_one, add_mul, one_mul]] at ht
  exact remainderRadius_bound (slideStep.2 t ht).2.2.2.2.2 valid

private def remainderCellRadius (c : Param) (i : ℕ) : ℝ :=
  remainderRadius (whole (slide c i).s (slide c (i+1)).s).f

/-- A checked prefix covers all its closed cells, including the final
node. The bound for any time comes from one of these cells. -/
private theorem remainder_prefix (hT : 0 < T) (geo : Geometry c m b q)
    (input : Inputs c pos p l j T R) (fit : Fits c pos x) (data : PairData p l j T x J R h s)
    (n : ℕ) (ok : (slide c n).ok = true) :
    Located c T h s n (slide c n) ∧
      (c.lo < n → ∀ t ∈ Icc (atCell c T c.lo) (atCell c T n),
        ∃ i < n, |s.f t| ≤ remainderCellRadius c i) := by
  induction n with
  | zero =>
    exact ⟨(hold_start hT geo input fit data ok).1, fun h => (Nat.not_lt_zero _ h).elim⟩
  | succ n ih =>
    rw [slide] at ok ⊢
    have prior : (slide c n).ok = true := by
      simp only [run, Bool.and_eq_true] at ok
      exact ok.1.1.1.1.1
    obtain ⟨loc, prev⟩ := ih prior
    refine ⟨(run_sound hT geo input fit data loc ok).2.2.1, ?_⟩
    intro hn t ht
    have hlo := Nat.le_of_lt_succ hn
    rcases lt_or_ge t (atCell c T n) with he | he
    · have hl : c.lo < n := hlo.lt_of_ne (by
        intro e
        rw [← e] at he
        exact he.not_ge ht.1)
      obtain ⟨i, hi, hf⟩ := prev hl t ⟨ht.1, he.le⟩
      exact ⟨i, Nat.lt_succ_of_lt hi, hf⟩
    · exact ⟨n, Nat.lt_succ_self _, remainder_cell hT geo input fit data loc ok hlo t ⟨he, ht.2⟩⟩

/-- A single positive constant for every admissible choice of real
parameters, traces and times in the outer peak window. -/
theorem remainder_cap (c : Param) :
    ∃ F : ℝ, 0 < F ∧ ∀ {p l j T x m b q : ℝ} {pos : Bool} {J R : ℝ → ℝ} {h s : Trace},
      0 < T → Geometry c m b q → Inputs c pos p l j T R → Fits c pos x →
      PairData p l j T x J R h s → check c = true →
      ∀ t ∈ Icc (atCell c T c.lo) (atCell c T c.stop), |s.f t| ≤ F := by
  obtain ⟨M, hM⟩ := ((finite_Iio c.stop).image (remainderCellRadius c)).bddAbove
  refine ⟨max 1 M, zero_lt_one.trans_le (le_max_left _ _), ?_⟩
  intro p l j T x m b q pos J R h s hT geo input fit data hc t ht
  simp only [check, Bool.and_eq_true] at hc
  obtain ⟨_, h₁, h₂, h₃, _⟩ := geo.idx
  have hlt := (h₁.trans_lt h₂).trans_le h₃
  obtain ⟨i, hi, hf⟩ := (remainder_prefix hT geo input fit data c.stop hc.1.1.1).2 hlt t ht
  exact hf.trans ((hM (mem_image_of_mem _ hi)).trans (le_max_right _ _))

end SDM.Endpoint
end
end

-- PowerLower
section
/-! ## One tilt works on both sides of the equilibrium -/
noncomputable section
open Set SDM.Excursion SDM.Shooting SDM.Cert SDM.Cert.Direct
namespace SDM.Endpoint

theorem slow_of_check {p l j T T₀ T₁ a b : ℝ} {J R : ℝ → ℝ} {f : Bool → Param}
    (signs : Signs p l T₀ T₁ a b) (mem : T ∈ Icc T₀ T₁) (unit : height p l b T = 1)
    (mono : Monotone J) (cj : Continuous J) (root : J 0 = 0)
    (ex : Expands J R l j) (input : ∀ u, Inputs (f u) u p l j T R) (ok : SDM.Cert.Direct.Certified f) :
    ∃ κ : ℝ, |κ| ≤ 1 ∧ SlowStep p T J κ := by
  have hT := signs.start_pos.trans_le mem.1
  obtain ⟨θ,⟨hθ,flat⟩,_⟩ := signs.peak mem
  have peak := (height_at_peak signs.toRates hT (Ioo_subset_Icc_self hθ) flat).symm.trans unit
  obtain ⟨D,trace⟩ := traces signs.toRates hT cj ex
  let κ := -D θ
  obtain ⟨P,hP,pos⟩ := remainder_cap (f true)
  obtain ⟨N,_,neg⟩ := remainder_cap (f false)
  let F := max P N
  have hF : 0 < F := hP.trans_le (le_max_left _ _)
  have data_at (x : ℝ) (hx : x ∈ Icc (-0.18) 0.18) (hne : x ≠ 0) :
      |κ| ≤ 1 ∧ ∃ t M w : ℝ, t ∈ Ioc 0 T ∧ Returns p T J x t (-x*M) ∧
        0 < M ∧ |w| ≤ F ∧ 1+x*(-κ+x*w) ≤ M ∧ M ≤ majorant κ x := by
    obtain ⟨h,s,data,hs⟩ := trace x hne (by linarith only [hx.1])
    obtain ⟨u,m,d,q,geo,fit,hc⟩ := ok x hx
    have mark := marks_of_check hT geo (input u) fit data hc
    obtain ⟨hk,inner,t,M,ht,ret,hm,lo,hi⟩ :=
      peak_return signs.toRates hT mono cj root hx hne hθ.1 flat peak data geo mark
    have hw : |s.f θ| ≤ F := by
      cases u
      · exact (neg hT geo (input false) fit data hc θ inner).trans (le_max_right _ _)
      · exact (pos hT geo (input true) fit data hc θ inner).trans (le_max_left _ _)
    unfold κ
    rw [← hs, neg_neg]
    exact ⟨hk,t,M,s.f θ,ht,ret,hm,hw,lo,hi⟩
  have hk := (data_at 0.1 (by constructor <;> norm_num) (by norm_num)).1
  obtain ⟨ρ,C,hρ,hcap,hC,loss⟩ := slow_gain hF
  refine ⟨κ,hk,ρ,C,hρ,hcap,hC,?_⟩
  intro x hn hx
  have memx : x ∈ Icc (-0.18) 0.18 := by
    rcases abs_le.mp (hx.trans hcap) with ⟨hl,hr⟩
    constructor <;> linarith only [hl,hr]
  obtain ⟨t,M,w,ht,ret,hm,hw,lo,hi⟩ := (data_at x memx hn).2
  exact ⟨t,-x*M,ht,ret,loss κ x M w hk hx hm hw lo hi⟩

end SDM.Endpoint
end
end

-- PowerCross
section
/-! ## Loss of tilted amplitude after a zero

Select the boundary point x on the side opposite the terminal sign.
In units of -x the finite-window comparison bounds the final state by
the profile height for x. The quadratic loss in that height pays for
a cubic decrease of the tilted radius.
-/

noncomputable section
open Set Filter MeasureTheory SDM.Excursion SDM.Cert.Direct
namespace SDM.Endpoint

/-- Use the last zero, so the state has the terminal sign up to t.
Zeros may accumulate, including at the endpoint. -/
private theorem last_nonnegative_tilt {y : ℝ → ℝ} {s t : ℝ}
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

variable {β T ρ a t r x κ : ℝ} {J q Z M : ℝ → ℝ}

/-- Divide by the signed opposite amplitude x, reducing either sign
of the terminal excursion to the same window comparison. -/
private theorem compare_tilt (h : Path β T J q Z) (ht : 0 ≤ T) (mono : Monotone J)
    (prof : ShortProfiles ρ β T J M) (ha : 0 ≤ a)
    (hx : x ≠ 0) (hxρ : x ∈ Icc (-ρ) ρ)
    (floor : ∀ s ∈ Icc a t, -1 ≤ -q s / x) (terminal : 0 ≤ -q t / x)
    (zero : ∃ b ∈ Icc (a + 2 * T) t, q b = 0) : -q t / x ≤ M x := by
  let y (s : ℝ) := -q s / x
  let W (s : ℝ) := -Z s / x
  have cy : ContinuousOn y (Ici 0) := h.cq.neg.div_const x
  have ci : ContinuousOn y (Icc (a + 2 * T) t) :=
    cy.mono fun _ hs => (show 0 ≤ a + 2 * T by positivity).trans hs.1
  have zy : ∃ b ∈ Icc (a + 2 * T) t, y b = 0 := by
    obtain ⟨b, hb, hz⟩ := zero
    exact ⟨b, hb, by simp [y, hz]⟩
  obtain ⟨b, hb, hz, hy⟩ := last_nonnegative_tilt ci terminal zy
  obtain ⟨c, v, V, hc, p⟩ := prof x hxρ hx b
  have hac : a ≤ c - T := by linarith only [hb.1, hc]
  have hc0 := ha.trans (hac.trans (sub_le_self c ht))
  have hct := p.ab.le.trans hb.2
  have seg := h.seg c t hc0 hct
  have wh : Excursion.Window c b t T β (-x) 1 y W v V (source J x) := by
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

/-- The cap determines two possible signed amplitudes. Choose the
one whose sign makes the terminal quotient nonnegative. -/
private theorem opposite_bound (hk : |κ| ≤ 1) (hr : 0 < r) (hrρ : r ≤ 1 / 16)
    (cap : ∀ s ∈ Icc a t, Band κ r (q s)) :
    ∃ x ∈ Icc (-0.18) 0.18, x ≠ 0 ∧ |x| = r * (1 + κ * x / 2) ∧
      (∀ s ∈ Icc a t, -1 ≤ -q s / x) ∧ 0 ≤ -q t / x := by
  have hkr : |κ * r| ≤ r := by
    rw [abs_mul, abs_of_pos hr]
    exact mul_le_of_le_one_left hr.le hk
  obtain ⟨lo, hi⟩ := abs_le.mp hkr
  rcases le_total (q t) 0 with hn | hp
  · let x := r / (1 - κ * r / 2)
    have hd : 0 < 1 - κ * r / 2 := by linarith only [hi, hrρ]
    have hx : 0 < x := div_pos hr hd
    have hb : x ≤ 0.18 := (div_le_iff₀ hd).mpr (by linarith only [hi, hrρ])
    refine ⟨x, ⟨by linarith only [hx], hb⟩, hx.ne', ?_, ?_,
      div_nonneg (neg_nonneg.mpr hn) hx.le⟩
    · have he : x * (1 - κ * r / 2) = r := div_mul_cancel₀ _ hd.ne'
      rw [abs_of_pos hx]
      linarith only [he]
    · intro s hs
      have hq : q s ≤ x := (le_div_iff₀ hd).mpr (by
        linarith only [(le_abs_self _).trans (cap s hs)])
      rw [le_div_iff₀ hx]
      linarith only [hq]
  · let x := -r / (1 + κ * r / 2)
    have hd : 0 < 1 + κ * r / 2 := by linarith only [lo, hrρ]
    have hx : x < 0 := div_neg_of_neg_of_pos (neg_neg_of_pos hr) hd
    have hb : -0.18 ≤ x := (le_div_iff₀ hd).mpr (by linarith only [lo, hrρ])
    refine ⟨x, ⟨hb, by linarith only [hx]⟩, hx.ne, ?_, ?_,
      div_nonneg_of_nonpos (neg_nonpos.mpr hp) hx.le⟩
    · have he : x * (1 + κ * r / 2) = -r := div_mul_cancel₀ _ hd.ne'
      rw [abs_of_neg hx]
      linarith only [he]
    · intro s hs
      have hq : x ≤ q s := (div_le_iff₀ hd).mpr (by
        linarith only [(neg_le_abs _).trans (cap s hs)])
      rw [le_div_iff_of_neg hx]
      linarith only [hq]

/-- At the opposite boundary, |x| is at least r/2. The terminal tilt
factor is at most two, so the loss 0.05 r x² covers the full decrement
in the tilted band. -/
private theorem loss_in_band {y : ℝ} (hk : |κ| ≤ 1) (hr : 0 < r) (hrρ : r ≤ 1 / 16)
    (hx : x ∈ Icc (-0.18) 0.18) (edge : |x| = r * (1 + κ * x / 2))
    (hy : 0 ≤ y) (gain : y ≤ majorant κ x) (cap : Band κ r (-x * y)) :
    Band κ (shrink r) (-x * y) := by
  have den := majorant_den_pos hk hx
  have hxr : r / 2 ≤ |x| := by
    rw [edge]
    linarith only [mul_nonneg hr.le den.le]
  have hsq : (r / 2) ^ 2 ≤ x ^ 2 := by
    simpa only [sq_abs] using pow_le_pow_left₀ (by positivity) hxr 2
  have hz : κ * (-x * y) ≤ 1 := by
    have hkz : κ * (-x * y) ≤ |(-x * y)| := by
      refine (le_abs_self _).trans ?_
      rw [abs_mul κ]
      exact mul_le_of_le_one_left (abs_nonneg _) hk
    apply hkz.trans
    unfold Band at cap
    linarith only [cap, hrρ, mul_le_mul_of_nonneg_left hkz hr.le,
      mul_le_mul_of_nonneg_right hrρ (abs_nonneg (-x * y))]
  have loss : r ^ 3 / 1000 * (1 + κ * (-x * y) / 2) ≤ r * (0.05 * x ^ 2) := by
    linarith only [mul_le_mul_of_nonneg_left hsq hr.le,
      mul_le_mul_of_nonneg_left hz (pow_nonneg hr.le 3), pow_nonneg hr.le 3]
  unfold majorant at gain
  rw [Band, abs_mul, abs_neg, abs_of_nonneg hy, edge, shrink]
  linarith only [loss, mul_le_mul_of_nonneg_left ((le_div_iff₀ den).mp gain) hr.le]

/-- A zero with two delay lengths of bounded history forces a cubic
drop of the tilted radius at the end of the interval. -/
theorem tilted_crossing (h : Path β T J q Z) (ht : 0 ≤ T) (mono : Monotone J)
    (prof : ShortProfiles 0.18 β T J (majorant κ)) (hk : |κ| ≤ 1) (ha : 0 ≤ a)
    (hr : 0 < r) (hrρ : r ≤ 1 / 16) (cap : ∀ s ∈ Icc a t, Band κ r (q s))
    (zero : ∃ b ∈ Icc (a + 2 * T) t, q b = 0) : Band κ (shrink r) (q t) := by
  obtain ⟨x, hx, hn, edge, floor, terminal⟩ := opposite_bound hk hr hrρ cap
  have gain := compare_tilt h ht mono prof ha hn hx floor terminal zero
  obtain ⟨b, hb, _⟩ := zero
  have last := cap t ⟨by linarith only [hb.1, hb.2, ht], le_rfl⟩
  have eq : -x * (-q t / x) = q t := by field_simp
  rw [← eq] at last ⊢
  exact loss_in_band hk hr hrρ hx edge terminal gain last

end SDM.Endpoint
end
end

-- PowerBoot
section
/-!
# Algebraic decay from cubic contraction of the tilted band

The first contact argument uses a continuous difference, with no
division by the tilt factor. On each subsequent block the inverse
square of the radius increases by at least 1/1000.
-/

noncomputable section
open Set
namespace SDM.Endpoint

private theorem power_barrier {f : ℝ → ℝ} {D : ℝ} (hd : 0 ≤ D)
    (cf : ContinuousOn f (Ici 0)) (early : ∀ t ∈ Icc 0 D, f t < 0)
    (later : ∀ t, D ≤ t → (∀ s ∈ Icc 0 t, f s ≤ 0) → f t < 0) :
    ∀ t, 0 ≤ t → f t ≤ 0 := by
  have hit {t : ℝ} (ht : 0 ≤ t) (h : 0 ≤ f t) :
      ∃ u ∈ Icc 0 t, f u = 0 :=
    intermediate_value_Icc ht (cf.mono Icc_subset_Ici_self)
      ⟨(early 0 ⟨le_rfl, hd⟩).le, h⟩
  intro t ht
  by_contra! hbad
  obtain ⟨v, hv, hv'⟩ := hit ht hbad.le
  let A := {s ∈ Ici (0 : ℝ) | f s = 0}
  have closed : IsClosed A :=
    cf.preimage_isClosed_of_isClosed isClosed_Ici isClosed_singleton
  have bd : BddBelow A := ⟨0, fun _ h => h.1⟩
  let u := sInf A
  have hu : u ∈ A := closed.csInf_mem ⟨v, hv.1, hv'⟩ bd
  have heq : f u = 0 := hu.2
  apply heq.not_lt
  rcases le_total u D with h | h
  · exact early u ⟨hu.1, h⟩
  apply later u h
  intro s hs
  rcases hs.2.eq_or_lt with hsu | hsu
  · rw [hsu, heq]
  by_contra! hhigh
  obtain ⟨w, hw, hw'⟩ := hit hs.1 hhigh.le
  exact (hw.2.trans_lt hsu).not_ge (csInf_le bd (show w ∈ A from ⟨hw.1, hw'⟩))

private theorem power_shrink {x : ℝ} (hx : 0 < x) (hx1 : x ≤ 1) :
    0 < shrink x ∧ shrink x < x ∧ 1 / x ^ 2 + 1 / 1000 ≤ 1 / (shrink x) ^ 2 := by
  have hlt : shrink x < x := sub_lt_self _ (by positivity)
  have hpos : 0 < shrink x := by
    unfold shrink
    linarith only [pow_le_of_le_one hx.le hx1 (by decide : (3 : ℕ) ≠ 0), hx]
  refine ⟨hpos, hlt, ?_⟩
  have hq : x ^ 2 * (shrink x) ^ 2 ≤ 1000 * (x ^ 2 - (shrink x) ^ 2) := calc
    _ ≤ x ^ 2 * x ^ 2 :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hpos.le hlt.le 2) (sq_nonneg _)
    _ = 1000 * x * (x - shrink x) := by unfold shrink; ring
    _ ≤ _ := by linarith only [mul_nonneg hpos.le (sub_nonneg.mpr hlt.le)]
  field_simp
  linarith only [hq]

private theorem power_band_abs {κ s y : ℝ} (hk : |κ| ≤ 1) (hs : 0 < s) (hs1 : s ≤ 1)
    (band : Band κ s y) : |y| ≤ 2 * s := by
  have hky : κ * y ≤ |y| := (le_abs_self _).trans
    ((abs_mul κ y).le.trans (mul_le_of_le_one_left (abs_nonneg _) hk))
  have bound := (mul_le_mul_of_nonneg_left hky hs.le).trans
    (mul_le_of_le_one_left (abs_nonneg y) hs1)
  unfold Band at band
  linarith only [band, bound]

/-- Convert the discrete inverse-square bound to a bound throughout
the block. The extra additive term accounts for its full duration. -/
private theorem power_time {r s ρ D t : ℝ} {n : ℕ} (hr : 0 < r) (hr1 : r ≤ 1)
    (hcap : r ≤ ρ) (hs : 0 < s) (hd : 0 < D) (ht : t < ((n : ℝ) + 1) * D)
    (inv : 1 / r ^ 2 + (n : ℝ) / 1000 ≤ 1 / s ^ 2) :
    (1 + r ^ 2 * t) * s ^ 2 ≤ (1 + (1000 + ρ) * D) * r ^ 2 := by
  have hρ := hr.trans_le hcap
  have hsq : (1 + r ^ 2 * n / 1000) * s ^ 2 ≤ r ^ 2 := by
    field_simp at inv
    linarith only [inv]
  have hr2 := (pow_le_of_le_one hr.le hr1 (by decide : (2 : ℕ) ≠ 0)).trans hcap
  have bound : 1 + r ^ 2 * t ≤ (1 + (1000 + ρ) * D) * (1 + r ^ 2 * n / 1000) := by
    linarith only [mul_le_mul_of_nonneg_left ht.le (sq_nonneg r),
      mul_le_mul_of_nonneg_right hr2 hd.le, hd, show 0 ≤ r ^ 2 * n by positivity,
      show 0 ≤ ρ * D * r ^ 2 * n by positivity]
  exact (mul_le_mul_of_nonneg_right bound (sq_nonneg s)).trans
    ((mul_assoc _ _ _).le.trans (mul_le_mul_of_nonneg_left hsq (by positivity)))

/-- A contraction after time D gives uniform decay with the initial
scale r retained. The estimate allows arbitrarily small positive r and
requires continuity only of the observed coordinate. -/
theorem power_boot {T L D ρ κ : ℝ} (ht : 0 ≤ T) (hl : 1 ≤ L) (hd : 0 < D)
    (hdt : T ≤ D) (hρ : 0 < ρ) (hs : ρ ≤ 1/16) (hk : |κ| ≤ 1) :
    ∃ K : ℝ, 0 < K ∧ ∀ (q Z : ℝ → ℝ), ContinuousOn q (Ici 0) →
      Step κ T D L ρ q Z → ∀ r : ℝ, 0 < r → r ≤ ρ →
      (∀ t ∈ Icc 0 D, |q t| + |Z t| ≤ r/2) →
      ∀ t, 0 ≤ t → (1 + r^2*t) * (|q t| + |Z t|)^2 ≤ K*r^2 := by
  have hL := zero_lt_one.trans_le hl
  refine ⟨(2 + L) ^ 2 * (1 + (1000 + ρ) * D), by positivity, ?_⟩
  intro q Z cq step r hr hcap init
  have hr1 : r ≤ 1 := hcap.trans (hs.trans (by norm_num))
  have hloss := (power_shrink hr hr1).2.1
  have hz0 (t : ℝ) (hit : t ∈ Icc 0 D) : |Z t| ≤ L * r :=
    (le_add_of_nonneg_left (abs_nonneg (q t))).trans ((init t hit).trans
      ((half_le_self hr.le).trans (le_mul_of_one_le_left hr.le hl)))
  have first (t : ℝ) (h : D ≤ t) (prior : ∀ s ∈ Icc 0 t, Band κ r (q s)) :
      Band κ (shrink r) (q t) ∧ |Z t| ≤ L * shrink r := by
    apply step 0 t r le_rfl hr hcap (by simpa using h) prior
    rw [zero_add]
    exact hz0 T ⟨ht, hdt⟩
  have base : ∀ t, 0 ≤ t → Band κ r (q t) := by
    let f (t : ℝ) := |q t| - r * (1 + κ * q t / 2)
    have cf : ContinuousOn f (Ici 0) := by unfold f; fun_prop
    suffices H : ∀ t, 0 ≤ t → f t ≤ 0 from fun t h => sub_nonpos.mp (H t h)
    apply power_barrier hd.le cf
    · intro t h
      have b := (le_add_of_nonneg_right (abs_nonneg (Z t))).trans (init t h)
      have hb : |κ * q t| ≤ 1 / 2 := by
        rw [abs_mul]
        exact (mul_le_of_le_one_left (abs_nonneg _) hk).trans
          (b.trans (div_le_div_of_nonneg_right hr1 (by norm_num)))
      unfold f
      linarith only [b, hr, mul_le_mul_of_nonneg_left (abs_le.mp hb).1 hr.le]
    · intro t h prior
      have H : ∀ s ∈ Icc 0 t, Band κ r (q s) := fun s hs' => sub_nonpos.mp (prior s hs')
      have hden : 0 < 1 + κ * q t / 2 := by
        rcases eq_or_ne (q t) 0 with hz | hn
        · simp [hz]
        exact pos_of_mul_pos_right ((abs_pos.mpr hn).trans_le
          (H t ⟨hd.le.trans h, le_rfl⟩)) hr.le
      exact sub_neg.mpr (lt_of_le_of_lt (first t h H).1 (mul_lt_mul_of_pos_right hloss hden))
  have tail (n : ℕ) : ∃ s : ℝ, 0 < s ∧ s ≤ r ∧
      1 / r ^ 2 + (n : ℝ) / 1000 ≤ 1 / s ^ 2 ∧
      ∀ t : ℝ, (n : ℝ) * D ≤ t → Band κ s (q t) ∧ |Z t| ≤ L * s := by
    induction n with
    | zero =>
      refine ⟨r, hr, le_rfl, by simp, ?_⟩
      simp only [Nat.cast_zero, zero_mul]
      intro t h
      refine ⟨base t h, ?_⟩
      rcases le_total t D with htD | htD
      · exact hz0 t ⟨h, htD⟩
      exact (first t htD (fun s hs' => base s hs'.1)).2.trans
        (mul_le_mul_of_nonneg_left hloss.le hL.le)
    | succ n ih =>
      obtain ⟨s, hpos, hsr, inv, prior⟩ := ih
      obtain ⟨hp, hlt, hi⟩ := power_shrink hpos (hsr.trans hr1)
      refine ⟨shrink s, hp, hlt.le.trans hsr, ?_, ?_⟩
      · rw [Nat.cast_succ]
        linarith only [inv, hi]
      intro t h
      rw [Nat.cast_succ, add_mul, one_mul] at h
      exact step (n * D) t s (by positivity) hpos (hsr.trans hcap) h
        (fun w hw => (prior w hw.1).1) (prior _ (le_add_of_nonneg_right ht)).2
  intro t h
  let n := ⌊t / D⌋₊
  obtain ⟨s, hpos, hsr, inv, prior⟩ := tail n
  obtain ⟨hq, hz⟩ := prior t ((le_div_iff₀ hd).mp (Nat.floor_le (div_nonneg h hd.le)))
  have sum : |q t| + |Z t| ≤ (2 + L) * s := by
    rw [add_mul]
    exact add_le_add (power_band_abs hk hpos (hsr.trans hr1) hq) hz
  have time := power_time hr hr1 hcap hpos hd
    ((div_lt_iff₀ hd).mp (Nat.lt_floor_add_one (t / D))) inv
  calc
    _ ≤ (1 + r ^ 2 * t) * ((2 + L) * s) ^ 2 :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) sum 2) (by positivity)
    _ = (2 + L) ^ 2 * ((1 + r ^ 2 * t) * s ^ 2) := by ring
    _ ≤ _ := (mul_le_mul_of_nonneg_left time (sq_nonneg (2 + L))).trans_eq
      (mul_assoc _ _ _).symm

end SDM.Endpoint
end
end

-- PowerUpper
section
/-!
# Local inverse square-root decay at the critical horizon

The tilted band permits a slightly larger ordinary amplitude budget.
After two delay lengths either a zero allows the tilted comparison,
or one sign persists and the ordinary amplitude budget is halved.
-/

noncomputable section
open Set SDM.Excursion SDM.Cert.Direct
namespace SDM.Endpoint

private theorem power_unband {κ r y : ℝ} (hk : |κ| ≤ 1) (hr : 0 < r)
    (hs : r ≤ 1 / 16) (band : Band κ r y) : |y| ≤ 5 * r / 4 := by
  have hky : κ * y ≤ |y| := (le_abs_self _).trans
    ((abs_mul κ y).le.trans (mul_le_of_le_one_left (abs_nonneg _) hk))
  unfold Band at band
  linarith only [band, hr, mul_le_mul_of_nonneg_left hky hr.le,
    mul_le_mul_of_nonneg_right hs (abs_nonneg y)]

private theorem power_reband {κ r y : ℝ} (hk : |κ| ≤ 1) (hr : 0 < r)
    (hs : r ≤ 1 / 16) (lower : 3 * r / 4 ≤ shrink r) (hy : |y| ≤ 5 * r / 4 / 2) :
    Band κ (shrink r) y := by
  have hky : |κ * y| ≤ |y| := by
    rw [abs_mul]
    exact mul_le_of_le_one_left (abs_nonneg _) hk
  have factor : 7 / 8 ≤ 1 + κ * y / 2 := by
    linarith only [(abs_le.mp hky).1, hy, hs]
  have hpos : 0 ≤ shrink r := (by positivity : 0 ≤ 3 * r / 4).trans lower
  exact (show |y| ≤ 3 * r / 4 * (7 / 8) by linarith only [hy, hr]).trans
    (mul_le_mul lower factor (by norm_num) hpos)

/-- A quadratic tilted profile bound gives the critical decay rate for
every admissible path. The constants are uniform in the starting radius. -/
theorem small_power {β T κ l : ℝ} {J : ℝ → ℝ}
    (hp : 0 < β) (ht : 0 ≤ T) (mono : Monotone J) (root : J 0 = 0)
    (dj : HasDerivAt J l 0) (hk : |κ| ≤ 1)
    (pr : ShortProfiles 0.18 β T J (majorant κ)) : SmallPower β T J := by
  obtain ⟨L, r₀, hl, hr₀, budget⟩ := filter_budget (β := β) ht root dj
  have hl' := zero_lt_one.trans_le hl
  have hL : 1 ≤ 5 * L / 4 := by linarith only [hl]
  obtain ⟨d, hd, oneSide⟩ := no_zero_decay hp ht hl' mono root
  let D := 3 * T + d + 2
  let ρ := min (1 / 16) (r₀ / 2)
  have hD : 0 < D := by unfold D; positivity
  have hρ : 0 < ρ := by unfold ρ; positivity
  obtain ⟨K, hK, boot⟩ := power_boot ht hL hD (by unfold D; linarith only [ht, hd])
    hρ (min_le_left _ _) hk
  refine ⟨D, ρ, K, hD, hρ, hK, ?_⟩
  intro q Z path
  apply boot q Z path.cq
  intro a t r ha hr hcap htime cap hz
  have hs : r ≤ 1 / 16 := hcap.trans (min_le_left _ _)
  have hs' : r ≤ r₀ / 2 := hcap.trans (min_le_right _ _)
  have lower : 3 * r / 4 ≤ shrink r := by
    have hr1 : r ≤ 1 := hs.trans (by norm_num)
    unfold shrink
    linarith only [pow_le_of_le_one hr.le hr1 (by decide : (3 : ℕ) ≠ 0), hr]
  let R := 5 * r / 4
  have hR : 0 < R := by unfold R; positivity
  have hR₀ : R ≤ r₀ := by unfold R; linarith only [hs', hr]
  have hR₁ : R ≤ 1 / 2 := by unfold R; linarith only [hs]
  have amp (s : ℝ) (hs' : s ∈ Icc a t) : |q s| ≤ R := power_unband hk hr hs (cap s hs')
  have start : |Z (a + T)| ≤ L * R := by unfold R; linarith only [hz]
  have b (u : ℝ) (hu : a + T ≤ u) (hut : u ≤ t) :=
    budget q Z path a u R ha hR hR₀ hu
      (fun s h => amp s ⟨h.1, h.2.trans hut⟩) start
  unfold D at htime
  constructor
  · by_cases zero : ∃ u ∈ Icc (a + 2 * T) t, q u = 0
    · exact tilted_crossing path ht mono pr hk ha hr hs cap zero
    exact power_reband hk hr hs lower (oneSide q Z path a t R ha hR hR₁
      (by linarith only [htime]) amp
      (b _ (by linarith only [ht]) (by linarith only [htime, hd])).1 zero)
  · have he := (b t (by linarith only [htime, ht, hd]) le_rfl).2
      (by linarith only [htime, ht, hd])
    apply he.trans
    unfold R
    linarith only [mul_le_mul_of_nonneg_left lower hl'.le, mul_pos hl' hr]

end SDM.Endpoint
end
end

-- PowerSegments
section
/-! ## Decay on the whole history segment

A fixed enlargement of the coefficient covers the prescribed history
and the first two delay lengths. Later every point of the segment has
elapsed time at least t/2. The exponential rate is unchanged.
-/

noncomputable section
open Set Real SDM.AEStability
namespace SDM.Endpoint

def FullPower (p : Params) (B C : ℝ) : Prop :=
  ∃ M r : ℝ, 0 < M ∧ 0 < r ∧
    ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ → Near p B C G I δ →
    ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
      (|G s - B| + |I s - C|)^2 ≤ M * (δ^2 / (1 + δ^2*t) + δ^2 * exp (-r*t))

theorem full_power {p : Params} {B C : ℝ} (h : Valid p)
    (est : ∃ M r : ℝ, 0 < M ∧ 0 < r ∧
      ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 ≤ δ → Near p B C G I δ →
      ∀ t : ℝ, 0 ≤ t →
        (|G t - B| + |I t - C|)^2 ≤ M * (δ^2 / (1 + δ^2*t) + δ^2 * exp (-r*t))) :
    FullPower p B C := by
  obtain ⟨M, r, hM, hr, point⟩ := est
  let L := exp (2*r*p.T)
  have hL : 1 ≤ L := by
    have ht := h.hT
    exact one_le_exp_iff.mpr (by positivity)
  have hl := zero_lt_one.trans_le hL
  refine ⟨(2*M+1)*L, r, by positivity, hr, ?_⟩
  intro G I sol δ hδ near t ht s hs
  have at_s := point G I sol δ hδ near s
  rw [mul_add ((2*M+1)*L)]
  rcases le_total t (2*p.T) with early | late
  · have init : (|G s - B| + |I s - C|)^2 ≤ (2*M+1)*δ^2 := by
      rcases le_total s 0 with neg | pos
      · have past := near s ⟨by linarith only [hs.1, ht], neg⟩
        exact (pow_le_pow_left₀ (by positivity) past 2).trans
          (le_mul_of_one_le_left (sq_nonneg δ) (by linarith only [hM]))
      have alg := div_le_self (sq_nonneg δ)
        (show 1 ≤ 1 + δ^2*s from le_add_of_nonneg_right (by positivity))
      have ex : exp (-r*s) ≤ 1 := exp_le_one_iff.mpr
        (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hr.le) pos)
      have raw := add_le_add alg (mul_le_of_le_one_right (sq_nonneg δ) ex)
      exact (at_s pos).trans ((mul_le_mul_of_nonneg_left raw hM.le).trans
        (by linarith only [sq_nonneg δ]))
    have gain : 1 ≤ L * exp (-r*t) := by
      unfold L
      rw [← exp_add, one_le_exp_iff]
      linarith only [mul_le_mul_of_nonneg_left early hr.le]
    refine le_trans ?_ (le_add_of_nonneg_left (by positivity))
    exact init.trans ((le_mul_of_one_le_right (by positivity) gain).trans_eq (by ring))
  · have half : t ≤ 2*s := by linarith only [hs.1, late]
    have pos : 0 ≤ s := by linarith only [half, ht]
    have alg : δ^2 / (1 + δ^2*s) ≤ 2 * (δ^2 / (1 + δ^2*t)) := by
      rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
      linarith only [sq_nonneg δ, mul_le_mul_of_nonneg_left half (sq_nonneg (δ^2))]
    have ex : exp (-r*s) ≤ L * exp (-r*t) := by
      unfold L
      rw [← exp_add, exp_le_exp]
      linarith only [mul_le_mul_of_nonneg_left hs.1 hr.le, mul_pos hr h.hT]
    apply (at_s pos).trans
    rw [mul_add M]
    refine add_le_add ?_ ?_
    · have big : M * 2 ≤ (2*M+1)*L := by
        linarith only [le_mul_of_one_le_right (show 0 ≤ 2*M+1 by positivity) hL]
      exact (mul_le_mul_of_nonneg_left alg hM.le).trans
        (by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right big (by positivity))
    · calc
        _ ≤ (2*M+1) * (δ^2 * (L * exp (-r*t))) :=
          mul_le_mul (by linarith only [hM]) (mul_le_mul_of_nonneg_left ex (sq_nonneg δ))
            (by positivity) (by positivity)
        _ = _ := by ring

end SDM.Endpoint
end
end

-- PowerScale
section
/-! ## Critical decay in physical coordinates

We enlarge the factor converting the initial error so that the scaled
time weight dominates the physical one. To obtain a bound on each family
with bounded current states, we restart once the entire history lies in
the small neighborhood.
-/

noncomputable section
open Set SDM.AEStability SDM.Excursion
namespace SDM.Endpoint

variable {p : Params} {B C : ℝ}

private theorem relative_path (h : Valid p) (eq : Equilibrium p B C)
    {G I : ℝ → ℝ} (sol : ACWindow p G I) :
    Path (damp p B) (horizon p) (signal p B) (relG p B G) (relZ p C I) := by
  refine ⟨?_, fun _ _ ha hab => rel_segment h eq sol ha hab⟩
  have hm : MapsTo (fun t : ℝ => t / p.c) (Ici 0) (Ici (-p.T)) :=
    fun _ ht => (neg_nonpos.mpr h.hT.le).trans (div_nonneg ht h.hc.le)
  have hc : Continuous (fun t : ℝ => t / p.c) := continuous_id'.div_const _
  exact ((sol.cG.comp hc.continuousOn hm).div_const B).sub continuousOn_const

/-- The same A controls the initial interval and absorbs the time change. -/
private theorem relative_start (h : Valid p) (eq : Equilibrium p B C) {D : ℝ} (hD : 0 < D) :
    ∃ A : ℝ, 0 < A ∧ 1 ≤ A^2 * p.c ∧
      ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, 0 < δ → Near p B C G I δ →
      ∀ t ∈ Icc 0 D, |relG p B G t| + |relZ p C I t| ≤ A * δ / 2 := by
  obtain ⟨K, _, start⟩ := start_scaled h eq (div_pos hD h.hc)
  let F := (1 / B + p.a / p.c) * K
  let A := max (2 * F) (max 1 (1 / p.c))
  have hA : 1 ≤ A := le_max_of_le_right (le_max_left _ _)
  have hAc : 1 ≤ A * p.c := (div_le_iff₀ h.hc).mp (le_max_of_le_right (le_max_right _ _))
  refine ⟨A, zero_lt_one.trans_le hA, ?_, ?_⟩
  · rw [sq, mul_assoc]
    exact one_le_mul_of_one_le_of_one_le hA hAc
  intro G I sol δ hδ near t ht
  have hs := start G I sol δ hδ near (t / p.c)
    ⟨div_nonneg ht.1 h.hc.le, div_le_div_of_nonneg_right ht.2 h.hc.le⟩
  have bound : F * δ ≤ A * δ / 2 := by
    linarith only [mul_le_mul_of_nonneg_right (show 2 * F ≤ A from le_max_left _ _) hδ.le]
  apply le_trans _ bound
  have ha := div_pos h.ha h.hc
  unfold F
  rw [relG, div_sub_one eq.hB.ne', abs_div, abs_of_pos eq.hB, relZ, abs_mul, abs_of_pos ha,
    abs_sub_comm C, mul_assoc, add_mul,
    one_div, ← div_eq_inv_mul]
  exact add_le_add
    (div_le_div_of_nonneg_right ((le_add_of_nonneg_right (abs_nonneg _)).trans hs) eq.hB.le)
    (mul_le_mul_of_nonneg_left ((le_add_of_nonneg_left (abs_nonneg _)).trans hs) ha.le)

theorem small_physical (h : Valid p) (eq : Equilibrium p B C)
    (dec : SmallPower (damp p B) (horizon p) (signal p B)) : SmallPhysical p B C := by
  obtain ⟨D, ρ, K, hD, hρ, hK, decay⟩ := dec
  obtain ⟨A, hA, clock, start⟩ := relative_start h eq hD
  let F := B + p.c / p.a
  have hF : 0 < F := add_pos eq.hB (div_pos h.hc h.ha)
  refine ⟨F^2 * K * A^2, ρ / A, by positivity, div_pos hρ hA, ?_⟩
  intro G I sol δ hδ near t ht
  have bound := decay _ _ (relative_path h eq sol) (A * δ) (mul_pos hA hδ.1)
    ((le_div_iff₀' hA).mp hδ.2.le) (start G I sol δ hδ.1 near) (t * p.c) (mul_nonneg ht h.hc.le)
  have weight : 1 + δ^2 * t ≤ 1 + (A * δ)^2 * (t * p.c) := by
    refine add_le_add le_rfl ((le_mul_of_one_le_left (mul_nonneg (sq_nonneg δ) ht) clock).trans_eq ?_)
    ring
  have hs := pow_le_pow_left₀ (add_nonneg (abs_nonneg _) (abs_nonneg _))
    (physical_error h eq G I t) 2
  have hw := mul_le_mul weight hs (sq_nonneg _) ((by positivity : 0 ≤ 1 + δ^2 * t).trans weight)
  rw [mul_pow (B + p.c / p.a), mul_left_comm _ ((B + p.c / p.a)^2)] at hw
  refine hw.trans ((mul_le_mul_of_nonneg_left bound (sq_nonneg F)).trans_eq ?_)
  ring

/-- The current-state caps control the contribution of the entrance time
to the bound. Only the term weighted by time since entrance needs decay. -/
theorem bounded_power (h : Valid p) (eq : Equilibrium p B C)
    (dec : SmallPhysical p B C) (att : UniformAttraction p B C) : BoundedPower p B C := by
  obtain ⟨K, δ₀, hK, hδ₀, decay⟩ := dec
  let δ := δ₀ / 2
  have hδ : δ ∈ Ioo 0 δ₀ := ⟨half_pos hδ₀, half_lt_self hδ₀⟩
  intro U
  obtain ⟨s, hs, entry⟩ := att U δ hδ.1
  let S := s + p.T
  have hS : 0 < S := add_pos hs h.hT
  let M := (max U (p.b / p.e) + B) + (max U (p.d / p.c) + C)
  refine ⟨(1 + S) * M^2 + K, by positivity, ?_⟩
  intro G I sol g0 i0 t ht
  let E := |G t - B| + |I t - C|
  have cap : E ≤ M := by
    have ht' := (neg_nonpos.mpr h.hT.le).trans ht
    have eg := abs_sub (G t) B
    have ei := abs_sub (I t) C
    rw [abs_of_pos (sol.posG t ht'), abs_of_pos eq.hB] at eg
    rw [abs_of_pos (sol.posI t ht'), abs_of_pos eq.hC] at ei
    exact add_le_add (eg.trans (add_le_add (glucose_cap h sol g0 i0 t ht) le_rfl))
      (ei.trans (add_le_add (insulin_cap h sol i0 t ht) le_rfl))
  have tail : (t - S) * E^2 ≤ K := by
    rcases le_total t S with he | he
    · exact (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr he) (sq_nonneg E)).trans hK.le
    have past : Near p B C (fun u => G (u + S)) (fun u => I (u + S)) δ := by
      intro u hu
      exact (entry G I sol g0 i0 _ (by unfold S; linarith only [hu.1])).le
    have bound := decay _ _ (sol.shift hS.le) δ hδ past (t - S) (sub_nonneg.mpr he)
    rw [sub_add_cancel] at bound
    change (1 + δ^2 * (t - S)) * E^2 ≤ K * δ^2 at bound
    apply le_of_mul_le_mul_left _ (sq_pos_of_pos hδ.1)
    linarith only [bound, sq_nonneg E]
  calc
    _ = (1 + S) * E^2 + (t - S) * E^2 := by unfold E; ring
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ (add_nonneg (abs_nonneg _) (abs_nonneg _)) cap 2) (by positivity)) tail

end SDM.Endpoint
end
end

-- PowerGlobal
section
/-! ## A single critical decay estimate for every initial error

The first term retains the small-data time scale. For large errors,
clearance either bounds the state halfway to the observation time,
or its exponential transient still controls the error at that time.
-/

noncomputable section
open Real Set SDM.AEStability SDM.AEModel
namespace SDM.Endpoint

def AllPower (p : Params) (B C : ℝ) : Prop :=
  ∃ M r : ℝ, 0 < M ∧ 0 < r ∧ ∀ G I : ℝ → ℝ, ACWindow p G I →
    ∀ δ : ℝ, 0 ≤ δ → Near p B C G I δ → ∀ t : ℝ, 0 ≤ t →
    (|G t - B| + |I t - C|)^2 ≤ M * (δ^2 / (1 + δ^2 * t) + δ^2 * exp (-r * t))

variable {p : Params} {B C : ℝ}

/-- The clearance argument from WindowSDM, retaining the bound on the
total concentration itself so that it controls both restart values. -/
private theorem total_clearance (h : Valid p) (eq : Equilibrium p B C) {r : ℝ}
    (hr : 0 < r) (he : r ≤ p.e) (hc : r ≤ p.c) :
    ∃ L : ℝ, 0 < L ∧ ∀ G I : ℝ → ℝ, ACWindow p G I → ∀ δ : ℝ, Near p B C G I δ →
    ∀ t : ℝ, 0 ≤ t → G t + I t ≤ L + δ * exp (-r * t) := by
  let L := B + C + (p.b + p.d) / r
  have hl : B + C ≤ L := le_add_of_nonneg_right (div_pos (add_pos h.hb h.hd) hr).le
  have drift : p.b + p.d ≤ r * L := by
    unfold L
    rw [mul_add, mul_div_cancel₀ _ hr.ne']
    exact le_add_of_nonneg_left (mul_pos hr (add_pos eq.hB eq.hC)).le
  refine ⟨L, (add_pos eq.hB eq.hC).trans_le hl, ?_⟩
  intro G I sol δ near t ht
  have init : G 0 + I 0 - L ≤ δ := by
    linarith only [near 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩, hl,
      le_abs_self (G 0 - B), le_abs_self (I 0 - C)]
  rw [← sub_le_iff_le_add', neg_mul, exp_neg, ← div_eq_mul_inv, le_div_iff₀ (exp_pos _)]
  rcases ht.eq_or_lt with ht | ht
  · simpa [← ht] using init
  have ac : AbsolutelyContinuousOnInterval (fun u => G u + I u - L) 0 t := by
    have cl : AbsolutelyContinuousOnInterval (fun _ : ℝ => L) 0 t :=
      ContDiffOn.absolutelyContinuousOnInterval contDiffOn_const
    exact ((ac_glucose h sol ht).fun_add (sol.acI t ht.le)).fun_sub cl
  refine le_trans (ac_comparison (r := r) ht.le ac ?_) (by simpa using init)
  filter_upwards [sol.insulin] with s hi hs
  obtain ⟨u, _, du⟩ := hi hs.1
  refine ⟨_, ((sol.glucose s hs.1).fun_add du).sub_const L, ?_⟩
  have hs' := (neg_nonpos.mpr h.hT.le).trans hs.1.le
  have hg := sol.posG s hs'
  have hI := sol.posI s hs'
  change _ + r * (G s + I s - L) ≤ 0
  linarith only [drift, mul_le_mul_of_nonneg_right he hg.le, mul_le_mul_of_nonneg_right hc hI.le,
    mul_le_of_le_one_right h.hd.le (hill_range h (G u)).2, mul_pos (mul_pos h.ha hg) hI]

/-- Take the limit from above, including at zero initial error. -/
private theorem close_radius {δ δ₀ K E t : ℝ} (hd : δ < δ₀)
    (est : ∀ d ∈ Ioo δ δ₀, (1 + d^2 * t) * E^2 ≤ K * d^2) :
    (1 + δ^2 * t) * E^2 ≤ K * δ^2 := by
  have hc : IsClosed {d : ℝ | (1 + d^2 * t) * E^2 ≤ K * d^2} :=
    isClosed_le (by fun_prop) (by fun_prop)
  apply closure_minimal (s := Ioo δ δ₀) (fun d h => est d h) hc
  rw [closure_Ioo hd.ne]
  exact ⟨le_rfl, hd.le⟩

/-- Convert the estimate after a restart at t/2 to the initial-error
time scale. The factor depends only on the local radius. -/
private theorem after_restart {δ δ₀ t E K : ℝ} (hd : 0 < δ₀) (hδ : δ₀ ≤ δ) (ht : 0 ≤ t)
    (est : (1 + t / 2) * E^2 ≤ K) :
    (1 + δ^2 * t) * E^2 ≤ (K * max 2 (1 / δ₀^2)) * δ^2 := by
  let W := max 2 (1 / δ₀^2)
  have hw : 0 ≤ W := by unfold W; positivity
  have hw₀ : 1 ≤ W * δ^2 :=
    ((div_le_iff₀ (sq_pos_of_pos hd)).mp (le_max_right _ _)).trans
      (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hd.le hδ 2) hw)
  have weight : 1 + δ^2 * t ≤ W * δ^2 * (1 + t / 2) := by
    linarith only [hw₀, mul_le_mul_of_nonneg_right (show 2 ≤ W from le_max_left _ _)
      (mul_nonneg (sq_nonneg δ) ht)]
  refine (mul_le_mul_of_nonneg_right weight (sq_nonneg E)).trans ?_
  rw [mul_assoc (W * δ^2)]
  exact (mul_le_mul_of_nonneg_left est (mul_nonneg hw (sq_nonneg δ))).trans_eq
    (by unfold W; ring)

/-- A transient of size at least one at t/2 absorbs the constant term
in the clearance bound. Squaring recovers the full exponential rate. -/
private theorem before_restart {r δ t E L : ℝ} (hr : 0 < r) (hδ : 0 ≤ δ) (ht : 0 ≤ t)
    (hE : 0 ≤ E) (hL : 0 ≤ L) (est : E ≤ L + δ * exp (-r * t))
    (large : 1 ≤ δ * exp (-r * (t / 2))) :
    E^2 ≤ (L + 1)^2 * (δ^2 * exp (-r * t)) := by
  have hdec := exp_le_exp.mpr (mul_le_mul_of_nonpos_left (half_le_self ht) (neg_nonpos.mpr hr.le))
  have he : E ≤ (L + 1) * (δ * exp (-r * (t / 2))) := by
    rw [add_mul, one_mul]
    exact est.trans (add_le_add (le_mul_of_one_le_right hL large)
      (mul_le_mul_of_nonneg_left hdec hδ))
  have hs := pow_le_pow_left₀ hE he 2
  rwa [mul_pow, mul_pow, sq (exp _), ← exp_add, ← mul_add, add_halves] at hs

theorem all_power (h : Valid p) (eq : Equilibrium p B C) (small : SmallPhysical p B C)
    (big : BoundedPower p B C) : AllPower p B C := by
  obtain ⟨D, δ₀, hD, hδ₀, local_bound⟩ := small
  let r := min p.e p.c
  have hr : 0 < r := lt_min h.he h.hc
  obtain ⟨L, hL, clearance⟩ := total_clearance h eq hr (min_le_left _ _) (min_le_right _ _)
  obtain ⟨K, _, restart⟩ := big (L + 1)
  let M := max D (max (K * max 2 (1 / δ₀^2)) ((L + B + C + 1)^2))
  have hM : 0 < M := hD.trans_le (le_max_left _ _)
  refine ⟨M, r, hM, hr, ?_⟩
  intro G I sol δ hδ init t ht
  let E := |G t - B| + |I t - C|
  have use_power {N : ℝ} (hn : N ≤ M) (bound : (1 + δ^2 * t) * E^2 ≤ N * δ^2) :
      E^2 ≤ M * (δ^2 / (1 + δ^2 * t) + δ^2 * exp (-r * t)) := by
    refine le_trans ?_ (mul_le_mul_of_nonneg_left
      (le_add_of_nonneg_right (mul_nonneg (sq_nonneg _) (exp_pos _).le)) hM.le)
    rw [← mul_div_assoc, le_div_iff₀' (by positivity : 0 < 1 + δ^2 * t)]
    exact bound.trans (mul_le_mul_of_nonneg_right hn (sq_nonneg _))
  rcases lt_or_ge δ δ₀ with hsmall | hlarge
  · apply use_power (le_max_left _ _)
    refine close_radius hsmall (fun d hd => ?_)
    exact local_bound G I sol d ⟨hδ.trans_lt hd.1, hd.2⟩
      (fun u hu => (init u hu).trans hd.1.le) t ht
  have total := clearance G I sol δ init
  rcases le_total (δ * exp (-r * (t / 2))) 1 with low | high
  · apply use_power (le_max_of_le_right (le_max_left _ _))
    apply after_restart hδ₀ hlarge ht
    have hu : 0 ≤ t / 2 := by positivity
    have hh := (neg_nonpos.mpr h.hT.le).trans hu
    have cap := (total _ hu).trans (add_le_add le_rfl low)
    have hg : G (0 + t / 2) ≤ L + 1 := by
      rw [zero_add]
      exact (le_add_of_nonneg_right (sol.posI _ hh).le).trans cap
    have hi : I (0 + t / 2) ≤ L + 1 := by
      rw [zero_add]
      exact (le_add_of_nonneg_left (sol.posG _ hh).le).trans cap
    have bound := restart _ _ (sol.shift hu) hg hi (t / 2) hu
    rwa [add_halves] at bound
  · have ht' := (neg_nonpos.mpr h.hT.le).trans ht
    have hg := abs_sub (G t) B
    have hi := abs_sub (I t) C
    rw [abs_of_pos (sol.posG _ ht'), abs_of_pos eq.hB] at hg
    rw [abs_of_pos (sol.posI _ ht'), abs_of_pos eq.hC] at hi
    have est : E ≤ L + B + C + δ * exp (-r * t) := by
      unfold E
      linarith only [hg, hi, total t ht]
    have hsum := add_pos (add_pos hL eq.hB) eq.hC
    exact (before_restart hr hδ ht (add_nonneg (abs_nonneg _) (abs_nonneg _)) hsum.le est high).trans
      (mul_le_mul (le_max_of_le_right (le_max_right _ _)) (le_add_of_nonneg_left (by positivity))
        (by positivity) hM.le)

end SDM.Endpoint
end
end

-- PowerFit
section
/-! ## Passage to physical time at the critical windows -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Cert SDM.Cert.Direct
namespace SDM.Endpoint

variable {p : Params} {B C b τ : ℝ}

theorem critical_power (h : Valid p) (eq : Equilibrium p B C)
    (w : ExactWindow p B C b τ)
    (profile : ∃ κ : ℝ, |κ| ≤ 1 ∧ ShortProfiles 0.18 (damp p B) (τ*p.c)
      (signal p B) (majorant κ)) :
    FullPower (withWindow p τ) B C ∧ BoundedPower (withWindow p τ) B C := by
  obtain ⟨κ,hk,pr⟩ := profile
  have hv := valid_window h w.pos
  have he := eq_window eq τ
  have hp : 0 < damp p B := div_pos h.hb (mul_pos eq.hB h.hc)
  have small := small_physical hv he (small_power hp (mul_pos w.pos h.hc).le
    (signal_mono hv he.hB) (by simp [signal]) (signal_deriv hv he) hk pr)
  have gas := (w.gas_iff τ w.pos).mpr le_rfl
  have big := bounded_power hv he small (gas.2.2 B C he).1
  exact ⟨full_power hv (all_power hv he small big), big⟩

theorem slow7 {B C τ : ℝ} (eq : Equilibrium fit7 B C)
    (mem : τ ∈ Ioo 63.311624355931 63.311624355932)
    (cut : Cutoff fit7 B C (24*fit7.c) τ) :
    ∃ κ : ℝ, |κ| ≤ 1 ∧ SlowStep (damp fit7 B) (τ*fit7.c) (signal fit7 B) κ := by
  have hT : τ*fit7.c ∈ Icc (63.311624355931*fit7.c) (63.311624355932*fit7.c) :=
    ⟨mul_le_mul_of_nonneg_right mem.1.le valid7.hc.le,
      mul_le_mul_of_nonneg_right mem.2.le valid7.hc.le⟩
  obtain ⟨j,R,ex,input⟩ := inputs7 eq hT
  exact slow_of_check (signs7 eq) hT cut.unit
    (signal_mono valid7 eq.hB) (signal_cont valid7 _) (by simp [signal])
    ex input certified7

theorem slow27 {B C τ : ℝ} (eq : Equilibrium fit27 B C)
    (mem : τ ∈ Ioo 224.613093940801 224.613093940802)
    (cut : Cutoff fit27 B C (88*fit27.c) τ) :
    ∃ κ : ℝ, |κ| ≤ 1 ∧ SlowStep (damp fit27 B) (τ*fit27.c) (signal fit27 B) κ := by
  have hT : τ*fit27.c ∈ Icc (224.613093940801*fit27.c) (224.613093940802*fit27.c) :=
    ⟨mul_le_mul_of_nonneg_right mem.1.le valid27.hc.le,
      mul_le_mul_of_nonneg_right mem.2.le valid27.hc.le⟩
  obtain ⟨j,R,ex,input⟩ := inputs27 eq hT
  exact slow_of_check (signs27 eq) hT cut.unit
    (signal_mono valid27 eq.hB) (signal_cont valid27 _) (by simp [signal])
    ex input certified27


end SDM.Endpoint
end
end

-- PowerRest
section
/-!
# Returning from one stationary glucose value to the next

The profile variables use units of −x, where x is the signed starting
deviation. Undoing that scaling gives the two legs of the physical
return in the shooting coordinates. A stationary endpoint determines
the filter coordinate from glucose alone.
-/

noncomputable section
open Set Filter SDM.Switching SDM.AEModel SDM.AEStability SDM.Excursion SDM.Shooting
open scoped Topology
namespace SDM.Endpoint

/-- Shooting coordinates for relative glucose x at zero glucose velocity. -/
def rest (β x : ℝ) : ℝ × ℝ := (-x, β * x / (1 + x) - β * x)

private theorem scaled_leg {β b x : ℝ} {J sample y w : ℝ → ℝ} (hx : x ≠ 0)
    (leg : ProfileFlow β x b (fun s => source J x (sample s)) y w) :
    NLeg β b J (fun s => -x * sample s) (fun s => -x * y s) (fun s => -x * w s) := by
  refine ⟨leg.cy.const_mul _, leg.cw.const_mul _, ?_, ?_⟩
  · intro s hs
    refine ((leg.dy s hs).const_mul (-x)).congr_deriv ?_
    ring
  · intro s hs
    refine ((leg.dw s hs).const_mul (-x)).congr_deriv ?_
    rw [source, mul_sub, neg_mul, mul_div_cancel₀ _ hx]

/-- A finite stationary profile produces an actual nonlinear block. -/
theorem Returns.block {β T t x z : ℝ} {J : ℝ → ℝ} (h : Returns β T J x t z)
    (hx : x ≠ 0) (hz : 0 < 1 + z) : NEnd β T t J (rest β x) (rest β z) := by
  obtain ⟨A, V, S, W, hold, slide, stop, finish⟩ := h
  have finalW : β * z / (1 + z) = -x * W t := by
    rw [div_eq_iff hz.ne', finish]
    unfold ProfileFlow.speed at stop
    linear_combination x * stop
  refine ⟨fun s => -x * A s, fun s => -x * V s, fun s => -x * S s, fun s => -x * W s,
    ⟨?_, ?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · simp [rest, hold.start]
  · simp only [rest, hold.initial]
    ring
  · simpa only [rest, mul_neg_one] using
      scaled_leg (sample := fun _ => -1) hx hold.toProfileFlow
  · rw [slide.start]
  · rw [slide.initial]
  · exact scaled_leg (sample := A) hx slide.toProfileFlow
  · rw [rest, finalW, finish]

/-- Constant positive histories realize all sufficiently small stationary
starting deviations. Their size is measured in the original concentrations. -/
theorem rest_history {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    {δ : ℝ} (hd : 0 < δ) :
    ∀ᶠ z in 𝓝 (0 : ℝ), ∃ g i, History p g i ∧ Near p B C g i δ ∧
      ∀ μ x, Solution p g i μ x → state p B C x 0 = rest (damp p B) z := by
  let G (z : ℝ) := B * (1 + z)
  let I (z : ℝ) := C - p.c / p.a * (damp p B * z / (1 + z))
  have cg : ContinuousAt G 0 := by unfold G; fun_prop
  have ci : ContinuousAt I 0 := by unfold I; fun_prop (disch := norm_num)
  have lg : Tendsto G (𝓝 0) (𝓝 B) := by simpa [G] using cg.tendsto
  have li : Tendsto I (𝓝 0) (𝓝 C) := by simpa [I] using ci.tendsto
  have near : Tendsto (fun z => |G z - B| + |I z - C|) (𝓝 0) (𝓝 0) := by
    simpa only [sub_self, abs_zero, add_zero] using
      (lg.sub_const B).abs.add (li.sub_const C).abs
  filter_upwards [lg.eventually (lt_mem_nhds eq.hB), li.eventually (lt_mem_nhds eq.hC),
    near.eventually (gt_mem_nhds hd)] with z hg hi he
  refine ⟨fun _ => G z, fun _ => I z, ⟨continuousOn_const, continuousOn_const,
    fun _ _ => ⟨hg, hi⟩⟩, fun _ _ => he.le, ?_⟩
  intro μ x sol
  have init := sol.history 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
  have q : G z / B - 1 = z := by
    unfold G
    rw [mul_div_cancel_left₀ _ eq.hB.ne', add_sub_cancel_left]
  have w : p.a / p.c * (C - I z) = damp p B * z / (1 + z) := by
    unfold I
    rw [sub_sub_cancel, ← mul_assoc, div_mul_div_cancel₀ h.hc.ne', div_self h.ha.ne', one_mul]
  simp only [state, relG, relZ, zero_div, init, q, w, rest]

end SDM.Endpoint
end
end

-- PowerInitial
section
/-! ## Linear control of the stationary initial histories

For a positive relative glucose displacement z, the corresponding
insulin displacement contains the factor z/(1+z), which is at most z.
This gives a common linear constant and a positive admissible radius.
-/

noncomputable section
open Set SDM.Switching SDM.AEModel SDM.AEStability SDM.Excursion SDM.Shooting
namespace SDM.Endpoint

theorem initial_linear {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C) :
    ∃ A r : ℝ, 1 ≤ A ∧ 0 < r ∧ ∀ z ∈ Ioo (0 : ℝ) r, ∃ g i : ℝ,
      History p (fun _ => g) (fun _ => i) ∧
      Near p B C (fun _ => g) (fun _ => i) (A * z) ∧
      ∀ μ x, Solution p (fun _ => g) (fun _ => i) μ x →
        state p B C x 0 = rest (damp p B) z := by
  let k := p.c / p.a * damp p B
  have hd : 0 < damp p B := div_pos h.hb (mul_pos eq.hB h.hc)
  have hc := div_pos h.hc h.ha
  have hk : 0 < k := mul_pos hc hd
  refine ⟨1 + B + k, C / k, by linarith only [eq.hB, hk], div_pos eq.hC hk, ?_⟩
  intro z hz
  let v := damp p B * z / (1 + z)
  let g := B * (1 + z)
  let i := C - p.c / p.a * v
  have h₁ := add_pos one_pos hz.1
  have hv : 0 < v := div_pos (mul_pos hd hz.1) h₁
  have bound : p.c / p.a * v ≤ k * z := by
    unfold k
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left
      (div_le_self (mul_pos hd hz.1).le (le_add_of_nonneg_right hz.1.le)) hc.le
  have hi : 0 < i := sub_pos.mpr (bound.trans_lt ((lt_div_iff₀' hk).mp hz.2))
  refine ⟨g, i, ⟨continuousOn_const, continuousOn_const,
    fun _ _ => ⟨mul_pos eq.hB h₁, hi⟩⟩, ?_, ?_⟩
  · intro _ _
    rw [show g - B = B * z by unfold g; ring, abs_of_pos (mul_pos eq.hB hz.1),
      show i - C = -(p.c / p.a * v) by unfold i; ring, abs_neg, abs_of_pos (mul_pos hc hv)]
    linarith only [bound, hz.1]
  · intro μ x sol
    have init := sol.history 0 ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
    have q : g / B - 1 = z := by
      unfold g
      rw [mul_div_cancel_left₀ _ eq.hB.ne', add_sub_cancel_left]
    have w : p.a / p.c * (C - i) = v := by
      unfold i
      rw [sub_sub_cancel, ← mul_assoc, div_mul_div_cancel₀ h.hc.ne', div_self h.ha.ne', one_mul]
    simp only [state, relG, relZ, zero_div, init, q, w, v, rest]

end SDM.Endpoint
end
end

-- PowerSeqAll
section
/-!
## A sequence of returns with a lower bound on its amplitude

The size of a return decreases by at most a cubic term. In a small
neighborhood this gives a uniform upper bound on the increment of the
reciprocal squared size. Retaining the initial value in the sum
gives the correct starting scale and a bound at every return, including
return number zero.
-/

noncomputable section
open Set Filter
open scoped Topology
namespace SDM.Endpoint

variable {κ ρ M x : ℝ}

private theorem size_comparison (hk : |κ| ≤ 1) (hx : |x| ≤ 0.5) :
    |x| / 2 ≤ size κ x ∧ size κ x ≤ 2 * |x| := by
  have h : |κ*x| ≤ 0.5 := by
    rw [abs_mul]
    exact (mul_le_of_le_one_left (abs_nonneg x) hk).trans hx
  have hd : 0 < 1 + κ*x/2 := by linarith only [(abs_le.mp h).1]
  unfold size
  rw [le_div_iff₀ hd, div_le_iff₀ hd]
  constructor
  · linarith only [mul_le_mul_of_nonneg_left (abs_le.mp h).2 (abs_nonneg x), abs_nonneg x]
  · linarith only [mul_le_mul_of_nonneg_left (abs_le.mp h).1 (abs_nonneg x), abs_nonneg x]

private structure SmallReturn (κ ρ M x : ℝ) : Prop where
  half : |x| ≤ 0.5
  pos : 0 < size κ x
  cap : size κ x ≤ ρ/2
  cubic : M * (size κ x)^2 ≤ 1/2

private theorem SmallReturn.ne (h : SmallReturn κ ρ M x) : x ≠ 0 := by
  rintro rfl
  simpa [size] using h.pos

private theorem small_initial (hk : |κ| ≤ 1) (hρ : 0 < ρ) (M : ℝ) :
    ∀ᶠ z in 𝓝[≠] (0 : ℝ), SmallReturn κ ρ M z := by
  have hs : ContinuousAt (size κ) 0 := by
    unfold size
    fun_prop (disch := norm_num)
  have hm : ContinuousAt (fun z => M * (size κ z)^2) 0 :=
    continuousAt_const.mul (hs.pow 2)
  have he : ∀ᶠ z in 𝓝 (0 : ℝ), |z| < 0.5 ∧ size κ z < ρ/2 ∧ M * (size κ z)^2 < 1/2 := by
    refine Filter.Eventually.and ?_ (Filter.Eventually.and ?_ ?_)
    · exact continuousAt_id.abs.eventually_lt continuousAt_const (by norm_num)
    · exact hs.eventually_lt continuousAt_const (by simp [size, hρ])
    · exact hm.eventually_lt continuousAt_const (by norm_num [size])
  filter_upwards [eventually_mem_nhdsWithin, he.filter_mono nhdsWithin_le_nhds]
    with z hz hz'
  have hp := abs_pos.mpr (mem_compl_singleton_iff.mp hz)
  exact ⟨hz'.1.le, (half_pos hp).trans_le (size_comparison hk hz'.1.le).1,
    hz'.2.1.le, hz'.2.2.le⟩

private theorem reciprocal_step {r s : ℝ} (hm : 0 < M) (hr : 0 < r)
    (hc : M*r^2 ≤ 1/2) (hl : r - M*r^3 ≤ s) (hu : s ≤ r) :
    0 < s ∧ 1/s^2 ≤ 1/r^2 + 8*M := by
  have half : r/2 ≤ s := by
    linarith only [hl, mul_le_mul_of_nonneg_right hc hr.le]
  have hs := (half_pos hr).trans_le half
  have diff : r^2 - s^2 ≤ 2*M*r^4 := by
    calc
      r^2 - s^2 = (r-s)*(r+s) := by ring
      _ ≤ (M*r^3)*(2*r) :=
        mul_le_mul (by linarith only [hl]) (by linarith only [hu]) (by positivity)
          (by positivity)
      _ = _ := by ring
  have hq := pow_le_pow_left₀ (half_pos hr).le half 2
  refine ⟨hs, ?_⟩
  field_simp
  linarith only [diff, mul_le_mul_of_nonneg_left hq (show 0 ≤ M*r^2 by positivity)]

private theorem all_lower {r y : ℕ → ℝ} {z : ℝ} (init : |z| / 2 ≤ r 0)
    (hp : ∀ n, 0 < r n) (hc : ∀ n, r n ≤ 2 * |y n|)
    (hstep : ∀ n, 1/(r (n+1))^2 ≤ 1/(r n)^2 + 8*M) :
    ∀ n : ℕ, 1 / (4 * max 4 (8*M)) * z^2 ≤ (1 + (n : ℝ)*z^2) * (y n)^2 := by
  have hsum (n : ℕ) : 1/(r n)^2 ≤ 1/(r 0)^2 + (n : ℝ)*(8*M) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Nat.cast_succ]
      linarith only [ih, hstep n]
  have base : z^2 / (r 0)^2 ≤ 4 := by
    rw [div_le_iff₀ (pow_pos (hp 0) 2)]
    have h := pow_le_pow_left₀ (by positivity) init 2
    rw [div_pow, sq_abs] at h
    linarith only [h]
  let C := max 4 (8*M)
  have hC : 0 < C := (show (0 : ℝ) < 4 by norm_num).trans_le (le_max_left _ _)
  intro n
  have hb : z^2 / (r n)^2 ≤ C * (1 + (n : ℝ)*z^2) := by
    calc
      _ = z^2 * (1 / (r n)^2) := by ring
      _ ≤ z^2 * (1 / (r 0)^2 + (n : ℝ)*(8*M)) :=
        mul_le_mul_of_nonneg_left (hsum n) (sq_nonneg z)
      _ = z^2 / (r 0)^2 + 8*M * ((n : ℝ)*z^2) := by ring
      _ ≤ C + C * ((n : ℝ)*z^2) := add_le_add (base.trans (le_max_left _ _))
        (mul_le_mul_of_nonneg_right (le_max_right _ _) (by positivity))
      _ = _ := by ring
  have hq : (r n)^2 ≤ 4*(y n)^2 := by
    have h := pow_le_pow_left₀ (hp n).le (hc n) 2
    rw [mul_pow, sq_abs] at h
    norm_num at h
    exact h
  rw [div_le_iff₀ (pow_pos (hp n) 2)] at hb
  change 1 / (4 * C) * z^2 ≤ _
  rw [one_div, inv_mul_eq_div, div_le_iff₀ (by positivity)]
  exact hb.trans ((mul_le_mul_of_nonneg_left hq
    (show 0 ≤ C * (1 + (n : ℝ)*z^2) by positivity)).trans_eq (by ring))

/-- Every sufficiently small nonzero initial amplitude z admits a
sequence of returns with a common lower bound at the scale
|z| / √(1 + n z²), valid for every block number n. -/
theorem slow_sequence_all {β T κ : ℝ} {J : ℝ → ℝ} (hk : |κ| ≤ 1) (slow : SlowStep β T J κ) :
    ∃ m : ℝ, 0 < m ∧ ∀ᶠ z in 𝓝[≠] (0 : ℝ), ∃ s y : ℕ → ℝ, y 0 = z ∧
      (∀ n, y n ≠ 0 ∧ 0 < 1 + y n ∧ s n ∈ Ioc 0 T ∧
        Returns β T J (y n) (s n) (y (n+1))) ∧
      ∀ n : ℕ, m*z^2 ≤ (1 + (n : ℝ)*z^2)*(y n)^2 := by
  obtain ⟨ρ, M, hρ, _, hm, step⟩ := slow
  let A := {x : ℝ // SmallReturn κ ρ M x}
  have advance (u : A) : ∃ t : ℝ, ∃ v : A, t ∈ Ioc 0 T ∧ Returns β T J u.val t v.val ∧
      1/(size κ v.val)^2 ≤ 1/(size κ u.val)^2 + 8*M := by
    have hu := u.property
    have hcap : |u.val| ≤ ρ := by
      linarith only [(size_comparison hk hu.half).1, hu.cap]
    obtain ⟨t, v, ht, ret, hv, hl, hr⟩ := step u.val hu.ne hcap
    obtain ⟨hpos, hrec⟩ := reciprocal_step hm hu.pos hu.cubic hl hr
    have hc := (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hpos.le hr 2) hm.le).trans hu.cubic
    exact ⟨t, ⟨v, hv, hpos, hr.trans hu.cap, hc⟩, ht, ret, hrec⟩
  choose time next hnext using advance
  refine ⟨1 / (4 * max 4 (8*M)), by positivity, ?_⟩
  filter_upwards [small_initial hk hρ M] with z hz
  let u : ℕ → A := Nat.rec ⟨z, hz⟩ (fun _ a => next a)
  let y (n : ℕ) := (u n).val
  refine ⟨fun n => time (u n), y, rfl, ?_, ?_⟩
  · intro n
    have h := (u n).property
    have hy : 0 < 1 + y n := by
      dsimp only [y]
      linarith only [(abs_le.mp h.half).1]
    exact ⟨h.ne, hy, (hnext (u n)).1, (hnext (u n)).2.1⟩
  · exact all_lower (r := fun n => size κ (y n)) (size_comparison hk hz.half).1
      (fun n => (u n).property.pos)
      (fun n => (size_comparison hk (u n).property.half).2) (fun n => (hnext (u n)).2.2)

end SDM.Endpoint
end
end

-- PowerLaw
section
/-!
# A measurable point delay with variable return times

Time is scaled by the clearance rate. On each half-open block the lag
grows from zero to the full horizon, then stays there until the next
reset. Only the slide lengths vary. The construction depends on the
prescribed times, so one law works for all histories and solutions.
-/

noncomputable section
open Set Filter MeasureTheory SDM.Excursion SDM.Shooting SDM.AEModel
open scoped Topology
namespace SDM.Endpoint

/-- Time since the latest reset. Outside the blocks every term vanishes. -/
private def elapsed (u : ℕ → ℝ) (v : ℝ) : ℝ :=
  ∑' n : ℕ, (Ico (u n) (u (n + 1))).indicator (fun r => r - u n) v

private theorem elapsed_measurable (u : ℕ → ℝ) : Measurable (elapsed u) :=
  Measurable.tsum (fun _ => (measurable_id.sub measurable_const).indicator measurableSet_Ico)

private theorem elapsed_on {u : ℕ → ℝ} (mono : Monotone u) (n : ℕ)
    {v : ℝ} (hv : v ∈ Ico (u n) (u (n + 1))) : elapsed u v = v - u n := by
  rw [elapsed, tsum_eq_single n, indicator_of_mem hv]
  intro m hm
  apply indicator_of_notMem
  intro hmem
  rcases lt_or_gt_of_ne hm with hmn | hnm
  · exact hmem.2.not_ge ((mono (Nat.succ_le_of_lt hmn)).trans hv.1)
  · exact hv.2.not_ge ((mono (Nat.succ_le_of_lt hnm)).trans hmem.1)

/-- On the open leg, continuity of the forcing upgrades the almost
everywhere equation before we change clocks. No derivative at a reset
is needed. -/
private theorem scaled_deriv {a b c : ℝ} {f F : ℝ → ℝ} (hc : 0 < c) (ha : 0 ≤ a)
    (cf : ContinuousOn F (Icc 0 b))
    (ac : ∀ R, 0 ≤ R → AbsolutelyContinuousOnInterval f 0 R)
    (aeq : ∀ᵐ v : ℝ, v * c - a ∈ Ioo 0 b → HasDerivAt f (F (v * c - a)) v)
    (r : ℝ) (hr : r ∈ Ioo 0 b) :
    HasDerivAt (fun q => f ((a + q) / c)) (F r * (1 / c)) r := by
  let H (v : ℝ) := F (v * c - a)
  have h₀ : 0 ≤ a / c := div_nonneg ha hc.le
  have ch : ContinuousOn H (Icc (a / c) ((a + b) / c)) := by
    refine cf.comp' (by fun_prop) ?_
    intro v hv
    exact ⟨sub_nonneg.mpr ((div_le_iff₀ hc).mp hv.1),
      sub_le_iff_le_add'.mpr ((le_div_iff₀ hc).mp hv.2)⟩
  have hs : (a + r) / c ∈ Ioo (a / c) ((a + b) / c) :=
    ⟨(div_lt_div_iff_of_pos_right hc).mpr (lt_add_of_pos_right _ hr.1),
      (div_lt_div_iff_of_pos_right hc).mpr (add_lt_add_right hr.2 _)⟩
  have hi : IntervalIntegrable H volume (a / c) ((a + r) / c) := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hs.1.le]
    exact ch.mono (Icc_subset_Icc le_rfl hs.2.le)
  have hd := intervalIntegral.integral_hasDerivAt_right hi
    ((ch.mono Ioo_subset_Icc_self).stronglyMeasurableAtFilter isOpen_Ioo _ hs)
    (ch.continuousAt (Icc_mem_nhds hs.1 hs.2))
  have df : HasDerivAt f (H ((a + r) / c)) ((a + r) / c) := by
    apply (hd.const_add (f (a / c))).congr_of_eventuallyEq
    filter_upwards [Ioo_mem_nhds hs.1 hs.2] with v hv
    have same : (∫ w in (a / c)..v, H w) = ∫ w in (a / c)..v, deriv f w := by
      apply intervalIntegral.integral_congr_ae
      filter_upwards [aeq] with w hw hwv
      rw [uIoc_of_le hv.1.le] at hwv
      exact (hw ⟨sub_pos.mpr ((div_lt_iff₀ hc).mp hwv.1),
        sub_lt_iff_lt_add'.mpr ((lt_div_iff₀ hc).mp (hwv.2.trans_lt hv.2))⟩).deriv.symm
    have hac : AbsolutelyContinuousOnInterval f (a / c) v := by
      apply (ac v (h₀.trans hv.1.le)).mono
      rw [uIcc_of_le hv.1.le, uIcc_of_le (h₀.trans hv.1.le)]
      exact Icc_subset_Icc h₀ le_rfl
    rw [same, hac.integral_deriv_eq_sub, add_sub_cancel]
  have clock : HasDerivAt (fun q => (a + q) / c) (1 / c) r :=
    ((hasDerivAt_id' r).const_add a).div_const c
  rw [show H ((a + r) / c) = F r by unfold H; rw [div_mul_cancel₀ _ hc.ne', add_sub_cancel_left]]
    at df
  exact df.comp r clock

variable {p : Params} {B C : ℝ}

/-- A continuous sample time on one block leg gives the normalized
pointwise equations on its interior. -/
private theorem variable_leg {g i : ℝ → ℝ} {x : ℝ → ℝ × ℝ} {μ : ℝ → Measure ℝ}
    {a b : ℝ} (h : Valid p) (eq : Equilibrium p B C) (sol : Solution p g i μ x)
    (ha : 0 ≤ a) {S : ℝ → ℝ} (cs : Continuous S) (ns : ∀ r ∈ Icc 0 b, 0 ≤ S r)
    (lag : ∀ r ∈ Ioo 0 b, μ ((a + r) / p.c) = Measure.dirac ((a + r) / p.c - S r / p.c)) :
    NLeg (damp p B) b (signal p B)
      (fun r => relG p B (fun v => (x v).1) (S r))
      (fun r => relG p B (fun v => (x v).1) (a + r))
      (fun r => relZ p C (fun v => (x v).2) (a + r)) := by
  have hc := h.hc
  have hb := eq.hB
  let X (r : ℝ) := x ((a + r) / p.c)
  let Y (r : ℝ) := x (S r / p.c)
  have cx : ContinuousOn X (Icc 0 b) := by
    refine sol.cont.comp' (by fun_prop) ?_
    exact fun _ hr => (neg_nonpos.mpr h.hT.le).trans (div_nonneg (add_nonneg ha hr.1) hc.le)
  have cy : ContinuousOn Y (Icc 0 b) := by
    refine sol.cont.comp' (cs.div_const _).continuousOn ?_
    exact fun _ hr => (neg_nonpos.mpr h.hT.le).trans (div_nonneg (ns _ hr) hc.le)
  have pos (v : ℝ) (hv : v * p.c - a ∈ Ioo 0 b) : 0 < v :=
    pos_of_mul_pos_left (ha.trans_lt (sub_pos.mp hv.1)) hc.le
  refine ⟨(cx.fst.div_const _).sub continuousOn_const,
    continuousOn_const.mul (continuousOn_const.sub cx.snd), ?_, ?_⟩
  · let F (r : ℝ) := p.b - p.e * (X r).1 - p.a * (X r).1 * (X r).2
    have cf : ContinuousOn F (Icc 0 b) :=
      (continuousOn_const.sub (continuousOn_const.mul cx.fst)).sub
        ((continuousOn_const.mul cx.fst).mul cx.snd)
    have aeG : ∀ᵐ v : ℝ, v * p.c - a ∈ Ioo 0 b →
        HasDerivAt (fun q => (x q).1) (F (v * p.c - a)) v := by
      filter_upwards [sol.glucose] with v hv hv'
      simpa only [F, X, add_sub_cancel, mul_div_cancel_right₀ _ hc.ne'] using hv (pos v hv')
    intro r hr
    refine (((scaled_deriv hc ha cf sol.acG aeG r hr).div_const B).sub_const 1).congr_deriv ?_
    unfold F X damp relG relZ
    field_simp
    linear_combination eq.glucose * (x ((a + r) / p.c)).1
  · let F (r : ℝ) := p.d * p.hill (Y r).1 - p.c * (X r).2
    have cf : ContinuousOn F (Icc 0 b) :=
      (continuousOn_const.mul ((hill_cont h).comp_continuousOn cy.fst)).sub
        (continuousOn_const.mul cx.snd)
    have aeI : ∀ᵐ v : ℝ, v * p.c - a ∈ Ioo 0 b →
        HasDerivAt (fun q => (x q).2) (F (v * p.c - a)) v := by
      filter_upwards [sol.insulin] with v hv hv'
      have law := lag _ hv'
      rw [add_sub_cancel, mul_div_cancel_right₀ _ hc.ne'] at law
      simpa only [F, X, Y, law, integral_dirac, sub_sub_cancel, add_sub_cancel,
        mul_div_cancel_right₀ _ hc.ne'] using hv (pos v hv')
    intro r hr
    refine (((scaled_deriv hc ha cf sol.acI aeI r hr).const_sub C).const_mul
      (p.a / p.c)).congr_deriv ?_
    have val : B * (1 + relG p B (fun v => (x v).1) (S r)) = (Y r).1 := by
      rw [relG, add_sub_cancel, mul_div_cancel₀ _ hb.ne']
    rw [signal, val, relZ]
    unfold F X
    field_simp
    linear_combination -p.a * eq.insulin

/-- A prescribed sequence of slide lengths determines a measurable
point delay. Each block of every solution has the prescribed return. -/
theorem variable_law {s u : ℕ → ℝ} (h : Valid p) (eq : Equilibrium p B C)
    (hs : ∀ n, s n ∈ Ioc 0 (horizon p)) (hu : u 0 = 0)
    (step : ∀ n, u (n + 1) = u n + horizon p + s n) :
    ∃ μ, AELaw p μ ∧
      (∃ τ : ℝ → ℝ, Measurable τ ∧ (∀ t, τ t ∈ Icc 0 p.T) ∧
        μ = fun t => Measure.dirac (τ t)) ∧
      ∀ g i x, Solution p g i μ x → ∀ n : ℕ,
        NEnd (damp p B) (horizon p) (s n) (signal p B)
          (state p B C x (u n)) (state p B C x (u (n + 1))) := by
  let T := horizon p
  have hT : 0 < T := mul_pos h.hT h.hc
  have mono : Monotone u := by
    apply monotone_nat_of_le_succ
    intro n
    rw [step]
    exact (le_add_of_nonneg_right hT.le).trans (le_add_of_nonneg_right (hs n).1.le)
  let τ (v : ℝ) := min T (max 0 (elapsed u (v * p.c))) / p.c
  have meas : Measurable τ :=
    (measurable_const.min (measurable_const.max
      ((elapsed_measurable u).comp (measurable_id.mul measurable_const)))).div measurable_const
  have range (v : ℝ) : τ v ∈ Icc 0 p.T :=
    ⟨div_nonneg (le_min hT.le (le_max_left _ _)) h.hc.le,
      (div_le_iff₀ h.hc).mpr (min_le_left T _)⟩
  let μ (v : ℝ) := Measure.dirac (τ v)
  have law : AELaw p μ := by
    apply of_law (Measure.measurable_dirac.comp meas)
    refine ⟨fun _ _ => inferInstanceAs (IsProbabilityMeasure (Measure.dirac _)), ?_⟩
    intro v _
    rw [Function.comp_apply, ae_dirac_eq, eventually_pure]
    exact range v
  refine ⟨μ, law, ⟨τ, meas, range, rfl⟩, ?_⟩
  intro g i x sol n
  let a := u n
  have ha : 0 ≤ a := hu.symm.trans_le (mono (Nat.zero_le n))
  have phase (r : ℝ) (hr : r ∈ Ico 0 (T + s n)) :
      μ ((a + r) / p.c) = Measure.dirac (min T r / p.c) := by
    have hv : a + r ∈ Ico (u n) (u (n + 1)) := by
      rw [step, add_assoc]
      exact ⟨le_add_of_nonneg_right hr.1, add_lt_add_right hr.2 a⟩
    unfold μ τ
    rw [div_mul_cancel₀ _ h.hc.ne', elapsed_on mono n hv,
      show a + r - u n = r from add_sub_cancel_left _ _, max_eq_right hr.1]
  let G := relG p B (fun v => (x v).1)
  let Z := relZ p C (fun v => (x v).2)
  have hold : NLeg (damp p B) T (signal p B) (fun _ => G a)
      (fun r => G (a + r)) (fun r => Z (a + r)) := by
    refine variable_leg h eq sol ha (S := fun _ => a) continuous_const (fun _ _ => ha) ?_
    intro r hr
    have hi : r ∈ Ico 0 (T + s n) := ⟨hr.1.le, hr.2.trans (lt_add_of_pos_right _ (hs n).1)⟩
    rw [div_sub_div_same, add_sub_cancel_left, phase r hi, min_eq_right hr.2.le]
  have slide : NLeg (damp p B) (s n) (signal p B) (fun r => G (a + r))
      (fun r => G (a + T + r)) (fun r => Z (a + T + r)) := by
    refine variable_leg h eq sol (add_nonneg ha hT.le) (S := fun r => a + r)
      (continuous_const.add continuous_id') (fun _ hr => add_nonneg ha hr.1) ?_
    intro r hr
    have hi : T + r ∈ Ico 0 (T + s n) :=
      ⟨add_nonneg hT.le hr.1.le, add_lt_add_right hr.2 _⟩
    rw [div_sub_div_same, show a + T + r - (a + r) = T by ring, add_assoc,
      phase _ hi, min_eq_left (le_add_of_nonneg_right hr.1.le)]
  change NEnd _ _ _ _ (-G a, Z a - damp p B * G a) _
  refine ⟨fun r => G (a + r), fun r => Z (a + r),
    fun r => G (a + T + r), fun r => Z (a + T + r), ⟨?_, ?_, ?_, ?_, ?_, slide⟩, ?_⟩
  · simp
  · simp only [add_zero]
    ring
  · simpa only [neg_neg] using hold
  · rw [add_zero]
  · rw [add_zero]
  · rw [step]
    rfl

end SDM.Endpoint
end
end

-- PowerTight
section
/-!
# Lower bound at every time scale

Start at a stationary displacement proportional to the requested history
radius. Consecutive returns occur between one and two horizons apart.
Selecting the first return at or after t transfers the discrete lower
estimate to every interval [t, t + 2T], including the initial interval.
-/

noncomputable section
open Set Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability SDM.Excursion SDM.Shooting
open scoped Topology
namespace SDM.Endpoint

def Tight (p : Params) (B C : ℝ) : Prop :=
  ∃ m d : ℝ, 0 < m ∧ 0 < d ∧ ∀ δ ∈ Ioo (0 : ℝ) d,
    ∃ g i : ℝ, ∃ μ x, History p (fun _ => g) (fun _ => i) ∧
      Near p B C (fun _ => g) (fun _ => i) δ ∧ AELaw p μ ∧
      (∃ τ : ℝ → ℝ, Measurable τ ∧ (∀ t, τ t ∈ Icc 0 p.T) ∧
        μ = fun t => Measure.dirac (τ t)) ∧ Solution p (fun _ => g) (fun _ => i) μ x ∧
      ∀ t : ℝ, 0 ≤ t → ∃ s ∈ Icc t (t + 2 * p.T),
        m * δ^2 ≤ (1 + δ^2 * t) * ((x s).1 - B)^2

private theorem first_sample {T t : ℝ} {v : ℕ → ℝ} (hT : 0 < T) (init : v 0 = 0)
    (lower : ∀ n : ℕ, (n : ℝ) * T ≤ v n)
    (upper : ∀ n, v (n + 1) ≤ v n + 2 * T) (ht : 0 ≤ t) :
    ∃ n, v n ∈ Icc t (t + 2 * T) := by
  classical
  have ex : ∃ n, t ≤ v n := by
    obtain ⟨n, hn⟩ := exists_nat_gt (t / T)
    exact ⟨n, ((div_lt_iff₀ hT).mp hn).le.trans (lower n)⟩
  let n := Nat.find ex
  refine ⟨n, Nat.find_spec ex, ?_⟩
  rcases Nat.eq_zero_or_pos n with he | hn
  · rw [he, init]
    positivity
  have prev : v (n - 1) < t :=
    lt_of_not_ge (Nat.find_min ex (Nat.sub_lt hn one_pos))
  have next := upper (n - 1)
  rw [Nat.sub_add_cancel hn] at next
  exact next.trans (add_le_add_left prev.le _)

/-- The loss from changing clocks is uniform for all positive horizons.
Here n is a return number and y its signed relative glucose deviation. -/
private theorem time_scale {T A B m δ t z y : ℝ} {n : ℕ}
    (hT : 0 < T) (hA : 1 ≤ A) (hz : 0 < z) (init : A * z = δ) (hd : δ ≤ 1)
    (ht : 0 ≤ t) (hn : (n : ℝ) * T ≤ t + 2 * T)
    (rate : m * z^2 ≤ (1 + (n : ℝ) * z^2) * y^2) :
    T * B^2 * m / (A^2 * (3 * T + 1)) * δ^2 ≤ (1 + δ^2 * t) * (B * y)^2 := by
  have ha := zero_lt_one.trans_le hA
  have hzd : z ≤ δ := (le_mul_of_one_le_left hz.le hA).trans_eq init
  have hd' : δ^2 ≤ 1 := pow_le_one₀ (hz.le.trans hzd) hd
  have comp : T * (1 + (n : ℝ) * z^2) ≤ (3 * T + 1) * (1 + δ^2 * t) := by
    have hsum := mul_le_mul hn (pow_le_pow_left₀ hz.le hzd 2) (sq_nonneg z) (by positivity)
    have hpos : 0 ≤ T * δ^2 * t := by positivity
    linarith only [hsum, hpos, mul_le_mul_of_nonneg_left hd' hT.le]
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  calc
    _ = A^2 * B^2 * (T * (m * z^2)) := by rw [← init]; ring
    _ ≤ A^2 * B^2 * (T * ((1 + (n : ℝ) * z^2) * y^2)) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left rate hT.le) (by positivity)
    _ = A^2 * B^2 * y^2 * (T * (1 + (n : ℝ) * z^2)) := by ring
    _ ≤ A^2 * B^2 * y^2 * ((3 * T + 1) * (1 + δ^2 * t)) :=
      mul_le_mul_of_nonneg_left comp (by positivity)
    _ = _ := by ring

/-- A measurable point delay and constant histories realize the lower
bound uniformly in the starting radius and the observation time. -/
theorem tight {p : Params} {B C κ : ℝ} (h : Valid p) (hγ : 1 < p.γ)
    (eq : Equilibrium p B C) (hk : |κ| ≤ 1)
    (slow : SlowStep (damp p B) (horizon p) (signal p B) κ) : Tight p B C := by
  obtain ⟨A, r, hA, hr, initial⟩ := initial_linear h eq
  obtain ⟨m, hm, seq⟩ := slow_sequence_all hk slow
  obtain ⟨ε, hε, pick⟩ := Metric.eventually_nhds_iff.mp (eventually_nhdsWithin_iff.mp seq)
  have ha := zero_lt_one.trans_le hA
  have hT := h.hT
  have hB := eq.hB
  refine ⟨p.T * B^2 * m / (A^2 * (3 * p.T + 1)), min 1 (min r ε), by positivity,
    by positivity, ?_⟩
  intro δ hd
  obtain ⟨h₁, h₂⟩ := lt_min_iff.mp hd.2
  let z := δ / A
  have hz : 0 < z := div_pos hd.1 ha
  have hzd : A * z = δ := mul_div_cancel₀ _ ha.ne'
  have small : z < min r ε := (div_le_self hd.1.le hA).trans_lt h₂
  obtain ⟨g, i, hist, near, init⟩ := initial z ⟨hz, (lt_min_iff.mp small).1⟩
  rw [hzd] at near
  have close : dist z 0 < ε := by
    rw [Real.dist_eq, sub_zero, abs_of_pos hz]
    exact (lt_min_iff.mp small).2
  obtain ⟨s, y, first, data, rate⟩ := pick close (mem_compl_singleton_iff.mpr hz.ne')
  let u : ℕ → ℝ := Nat.rec 0 (fun n a => a + horizon p + s n)
  have step (n : ℕ) : u (n + 1) = u n + horizon p + s n := rfl
  have hs (n : ℕ) : s n ∈ Ioc 0 (horizon p) := (data n).2.2.1
  obtain ⟨μ, law, point, blocks⟩ := variable_law h eq hs (u := u) rfl step
  obtain ⟨x, sol, _⟩ := wellPosed h hγ hist law
  refine ⟨g, i, μ, x, hist, near, law, point, sol, ?_⟩
  have hit (n : ℕ) : state p B C x (u n) = rest (damp p B) (y n) := by
    induction n with
    | zero => rw [first]; exact init μ x sol
    | succ n ih =>
      have live := blocks _ _ x sol n
      rw [ih] at live
      have target := (data n).2.2.2.block (data n).1 (data (n + 1)).2.1
      exact live.unique target (hs n).1.le (hs n).2
  let v (n : ℕ) := u n / p.c
  have actual (n : ℕ) : (x (v n)).1 - B = B * y n := by
    have q := congrArg Prod.fst (hit n)
    change -((x (v n)).1 / B - 1) = -y n at q
    have ratio : (x (v n)).1 / B = 1 + y n := by linarith only [neg_inj.mp q]
    rw [(div_eq_iff eq.hB.ne').mp ratio]
    ring
  have lower (n : ℕ) : (n : ℝ) * p.T ≤ v n := by
    unfold v
    rw [le_div_iff₀ h.hc]
    induction n with
    | zero => simp [u]
    | succ n ih =>
      rw [Nat.cast_succ, step, horizon]
      linarith only [ih, (hs n).1]
  have upper (n : ℕ) : v (n + 1) ≤ v n + 2 * p.T := by
    unfold v
    rw [div_le_iff₀ h.hc, step, add_mul, div_mul_cancel₀ _ h.hc.ne']
    have hi : s n ≤ p.T * p.c := (hs n).2
    unfold horizon
    linarith only [hi]
  intro t ht
  obtain ⟨n, hn⟩ := first_sample h.hT (v := v) (by simp [v, u]) lower upper ht
  refine ⟨v n, hn, ?_⟩
  rw [actual]
  exact time_scale h.hT hA hz hzd h₁.le ht ((lower n).trans hn.2) (rate n)

end SDM.Endpoint
end
end

-- PowerSup
section
/-! ## Maximum deviation over the current history

The maximum is attained at a point of the segment. Hence the segment
bound applies directly to the supremum, including the part of the
prescribed history still in the window.
-/

noncomputable section
open Set Real SDM.Switching SDM.AEModel SDM.AEStability
namespace SDM.Endpoint

def segment (p : Params) (B C : ℝ) (x : ℝ → ℝ × ℝ) (t : ℝ) :=
  sSup ((fun u => |(x u).1 - B| + |(x u).2 - C|) '' Icc (t - p.T) t)

variable {p : Params} {B C : ℝ}

/-- The maximum also bounds the history translated to time zero. -/
theorem segment_max (h : Valid p) {x : ℝ → ℝ × ℝ}
    (sol : ACWindow p (fun t => (x t).1) (fun t => (x t).2)) (t : ℝ) (ht : 0 ≤ t) :
    (∃ s ∈ Icc (t - p.T) t, segment p B C x t = |(x s).1 - B| + |(x s).2 - C|) ∧
    Near p B C (fun u => (x (u + t)).1) (fun u => (x (u + t)).2) (segment p B C x t) ∧
    0 ≤ segment p B C x t := by
  let d (u : ℝ) := |(x u).1 - B| + |(x u).2 - C|
  have sub : Icc (t - p.T) t ⊆ Ici (-p.T) :=
    fun u hu => show -p.T ≤ u by linarith only [hu.1, ht]
  have cd : ContinuousOn d (Icc (t - p.T) t) :=
    (((sol.cG.sub continuousOn_const).abs).add (sol.cI.sub continuousOn_const).abs).mono sub
  obtain ⟨s, hs, best⟩ := isCompact_Icc.exists_isMaxOn
    (nonempty_Icc.mpr (sub_le_self t h.hT.le)) cd
  have top : IsGreatest (d '' Icc (t - p.T) t) (d s) := by
    refine ⟨mem_image_of_mem d hs, ?_⟩
    rintro _ ⟨u, hu, rfl⟩
    exact best hu
  have eq : segment p B C x t = d s := top.csSup_eq
  refine ⟨⟨s, hs, eq⟩, ?_, eq.ge.trans' (add_nonneg (abs_nonneg _) (abs_nonneg _))⟩
  intro u hu
  rw [eq]
  exact best (show u + t ∈ Icc (t - p.T) t from
    ⟨by linarith only [hu.1], by linarith only [hu.2]⟩)

/-- For initial radius at most one, the exponential term can be
absorbed into the same rational decay as the first term. -/
private theorem segment_weight {r t δ : ℝ} (hr : 0 < r) (ht : 0 ≤ t)
    (hδ : 0 ≤ δ) (small : δ ≤ 1) :
    (1 + δ^2*t) * exp (-r*t) ≤ 1 + 1/r := by
  have sq : δ^2 ≤ 1 := pow_le_one₀ hδ small
  have hr' : 0 < 1/r := by positivity
  have eq : 1/r * (r*t) = t := by field_simp
  rw [neg_mul, exp_neg, ← div_eq_mul_inv, div_le_iff₀ (exp_pos _)]
  calc
    _ ≤ 1 + t := add_le_add le_rfl (mul_le_of_le_one_left ht sq)
    _ ≤ (1 + 1/r) * (r*t + 1) := by linarith only [hr', eq, mul_nonneg hr.le ht]
    _ ≤ _ := mul_le_mul_of_nonneg_left (add_one_le_exp _) (by positivity)

def Envelopes (p : Params) (B C : ℝ) : Prop :=
  ∃ M r : ℝ, 0 < M ∧ 0 < r ∧ ∀ g i μ x,
    History p g i → AELaw p μ → Solution p g i μ x → ∀ δ : ℝ, 0 ≤ δ →
    Near p B C g i δ → ∀ t : ℝ, 0 ≤ t →
      (segment p B C x t)^2 ≤ M * (δ^2 / (1 + δ^2*t) + δ^2 * exp (-r*t)) ∧
      (δ ≤ 1 → (1 + δ^2*t) * (segment p B C x t)^2 ≤ M * δ^2)

theorem envelopes (h : Valid p) (hγ : 1 < p.γ) (est : FullPower p B C) :
    Envelopes p B C := by
  obtain ⟨M, r, hM, hr, bound⟩ := est
  have hr' : 0 < 1/r := by positivity
  refine ⟨M * (2 + 1/r), r, by positivity, hr, ?_⟩
  intro g i μ x hist law sol δ hδ near t ht
  have ac := observation h hγ hist law sol
  have init : Near p B C (fun u => (x u).1) (fun u => (x u).2) δ := by
    intro u hu
    simpa only [sol.history u hu] using near u hu
  obtain ⟨s, hs, eq⟩ := (segment_max (B := B) (C := C) h ac t ht).1
  rw [eq]
  have at_s := bound _ _ ac δ hδ init t ht s hs
  constructor
  · exact at_s.trans (mul_le_mul_of_nonneg_right
      (le_mul_of_one_le_right hM.le (by linarith only [hr'])) (by positivity))
  intro small
  have hw : 0 < 1 + δ^2*t := by positivity
  apply (mul_le_mul_of_nonneg_left at_s hw.le).trans
  rw [mul_left_comm (1 + δ^2*t) M, mul_add (1 + δ^2*t), mul_div_cancel₀ _ hw.ne',
    mul_left_comm (1 + δ^2*t) (δ^2)]
  refine (mul_le_mul_of_nonneg_left (add_le_add le_rfl
    (mul_le_mul_of_nonneg_left (segment_weight hr ht hδ small) (sq_nonneg δ))) hM.le).trans_eq ?_
  ring

end SDM.Endpoint
end
end

-- PowerMatch
section
/-! ## A history attaining the critical order throughout its evolution -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Cert SDM.Cert.Direct
namespace SDM.Endpoint

variable {p : Params} {B C b τ : ℝ}

/-- Restart the upper bound on an arbitrary history segment. Any later
glucose measurement supplies a lower bound on this segment's size. -/
theorem forward_control (h : Valid p) (est : FullPower p B C) :
    ∃ L : ℝ, 1 ≤ L ∧ ∀ x : ℝ → ℝ × ℝ,
      ACWindow p (fun t => (x t).1) (fun t => (x t).2) →
      ∀ t s : ℝ, 0 ≤ t → t ≤ s →
        ((x s).1 - B)^2 ≤ L * (segment p B C x t)^2 := by
  obtain ⟨M,r,hM,hr,bd⟩ := est
  refine ⟨2*M+1,le_add_of_nonneg_left (by positivity),?_⟩
  intro x ac t s ht hts
  let e := segment p B C x t
  have hu := sub_nonneg.mpr hts
  obtain ⟨_,past,he⟩ := segment_max (B := B) (C := C) h ac t ht
  have hs := bd _ _ (ac.shift ht) e he past (s-t) hu (s-t)
    ⟨sub_le_self _ h.hT.le,le_rfl⟩
  rw [sub_add_cancel] at hs
  have hp : e^2/(1+e^2*(s-t)) ≤ e^2 :=
    div_le_self (sq_nonneg _) (le_add_of_nonneg_right (by positivity))
  have hx : e^2*exp (-r*(s-t)) ≤ e^2 := mul_le_of_le_one_right (sq_nonneg _)
    (exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hr.le) hu))
  calc
    _ = |(x s).1-B|^2 := (sq_abs _).symm
    _ ≤ (|(x s).1-B|+|(x s).2-C|)^2 := pow_le_pow_left₀ (abs_nonneg _)
      (le_add_of_nonneg_right (abs_nonneg _)) 2
    _ ≤ _ := hs.trans ((mul_le_mul_of_nonneg_left (add_le_add hp hx) hM.le).trans
      (show M*(e^2+e^2) ≤ (2*M+1)*e^2 by linarith only [sq_nonneg e]))

/-- One prescribed measurable lag and one constant initial history
per small radius. Both lower estimates hold for all nonnegative times. -/
def Matched (p : Params) (B C : ℝ) : Prop :=
  ∃ m d : ℝ, 0 < m ∧ 0 < d ∧ d ≤ 1 ∧ ∀ δ ∈ Ioo (0 : ℝ) d,
    ∃ g i : ℝ, ∃ μ x, History p (fun _ => g) (fun _ => i) ∧
      Near p B C (fun _ => g) (fun _ => i) δ ∧ AELaw p μ ∧
      (∃ τ : ℝ → ℝ, Measurable τ ∧ (∀ t, τ t ∈ Icc 0 p.T) ∧
        μ = fun t => Measure.dirac (τ t)) ∧ Solution p (fun _ => g) (fun _ => i) μ x ∧
      ∀ t : ℝ, 0 ≤ t →
        m * δ^2 ≤ (1 + δ^2 * t) * (segment p B C x t)^2 ∧
        ∃ s ∈ Icc t (t + 2 * p.T), m * δ^2 ≤ (1 + δ^2 * t) * ((x s).1 - B)^2

theorem matched (h : Valid p) (hγ : 1 < p.γ) (est : FullPower p B C)
    (w : Tight p B C) : Matched p B C := by
  obtain ⟨L,hL,ctrl⟩ := forward_control h est
  obtain ⟨m,d,hm,hd,choose⟩ := w
  have hl := zero_lt_one.trans_le hL
  refine ⟨m/L,min d 1,div_pos hm hl,lt_min hd one_pos,min_le_right _ _,?_⟩
  intro δ hδ
  obtain ⟨g,i,μ,x,hist,near,law,point,sol,hits⟩ :=
    choose δ ⟨hδ.1,hδ.2.trans_le (min_le_left _ _)⟩
  refine ⟨g,i,μ,x,hist,near,law,point,sol,?_⟩
  intro t ht
  obtain ⟨s,hs,lo⟩ := hits t ht
  refine ⟨?_,s,hs,(mul_le_mul_of_nonneg_right (div_le_self hm.le hL) (sq_nonneg _)).trans lo⟩
  have cmp := ctrl x (observation h hγ hist law sol) t s ht hs.1
  rw [div_mul_eq_mul_div,div_le_iff₀ hl]
  apply lo.trans
  rw [mul_assoc, mul_comm ((segment p B C x t)^2)]
  exact mul_le_mul_of_nonneg_left cmp (by positivity)

end SDM.Endpoint
end
end

-- PowerFinal
section
/-! ## Matching estimates at each sharp delay window -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Cert SDM.Cert.Direct
namespace SDM.Endpoint

variable {p : Params} {B C b τ : ℝ}

/-- The exponent is attained on one trajectory from each sufficiently
small initial ball. The critical window is the one in ExactWindow. -/
structure Optimal (p : Params) (B C : ℝ) : Prop where
  upper : Envelopes p B C
  lower : Matched p B C
  bounded : BoundedPower p B C

theorem optimal (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (w : ExactWindow p B C b τ)
    (profile : ∃ κ : ℝ, |κ| ≤ 1 ∧ ShortProfiles 0.18 (damp p B) (τ*p.c)
      (signal p B) (majorant κ))
    (slow : ∃ κ : ℝ, |κ| ≤ 1 ∧ SlowStep (damp p B) (τ*p.c) (signal p B) κ) :
    Optimal (withWindow p τ) B C := by
  obtain ⟨power,bounded⟩ := critical_power h eq w profile
  obtain ⟨κ,hk,step⟩ := slow
  have hv := valid_window h w.pos
  have near := tight hv hγ (eq_window eq τ) hk step
  exact ⟨envelopes hv hγ power, matched hv hγ power near, bounded⟩

def CriticalRate (p : Params) (lo hi b : ℝ) : Prop :=
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C → ∃ τ ∈ Ioo lo hi,
    ExactWindow p B C (b*p.c) τ ∧ Optimal (withWindow p τ) B C

/-- Sharp decay at both critical maximum lags, in minutes. -/
theorem optimal_critical_rates :
    CriticalRate fit7 63.311624355931 63.311624355932 24 ∧
    CriticalRate fit27 224.613093940801 224.613093940802 88 := by
  obtain ⟨⟨uniq7,left⟩,⟨uniq27,right⟩⟩ := sharp_global_windows
  refine ⟨⟨uniq7,?_⟩,⟨uniq27,?_⟩⟩
  · intro B C eq
    obtain ⟨τ,mem,w⟩ := left B C eq
    exact ⟨τ,mem,w,optimal valid7 (by norm_num [fit7]) eq w
      (profiles7 eq mem w.toCutoff).1 (slow7 eq mem w.toCutoff)⟩
  · intro B C eq
    obtain ⟨τ,mem,w⟩ := right B C eq
    exact ⟨τ,mem,w,optimal valid27 (by norm_num [fit27]) eq w
      (profiles27 eq mem w.toCutoff).1 (slow27 eq mem w.toCutoff)⟩

end SDM.Endpoint
end
end
```

</details>
