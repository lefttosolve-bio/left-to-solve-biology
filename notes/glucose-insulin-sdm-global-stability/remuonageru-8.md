# Countably many analytic delays determine the sharp uniform stability bounds of a glucose–insulin model

## Question and result

Does allowing abrupt changes in a delay distribution make the worst uniform stability guarantees weaker? For the single-delay model with a variable observation rule, **a countable family of analytic point delays already gives the same sharp bounds**. The family is fixed before the initial history is chosen.

Write $K>0$ for the largest allowed lag. Use the positive parameters and continuous positive histories of the [LTS problem](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability), with $\gamma>1$. The equations are

$$
G'=b-eG-aGI,\qquad
I'=d\int_{[0,K]} f(G(t-s))\,d\mu_t(s)-cI,\qquad
f(v)=\frac{v^\gamma}{\alpha^\gamma+v^\gamma}.
$$

We allow a measurable family of probability distributions, up to changes on a null set in time. Solutions are locally absolutely continuous for nonnegative time and satisfy both equations almost everywhere. The test family uses a point mass at

$$
u(t)=Q\big(\cos(\pi t/n)\big),\qquad n\in\{1,2,\ldots\},\quad Q\in\mathbb Q[X],\quad 0<u(t)<K\ \text{for all }t.
$$

These lags have period $2n$ minutes. Both equations hold at every positive time for the corresponding solutions. For **any** admissible solution, finite horizon and positive tolerance, some test law with the very same initial history approximates both concentrations uniformly within that tolerance up to the horizon.

## Consequences for the two fits

Let $(B,C)$ denote equilibrium and $E(t)$ the maximum of $|G-B|+|I-C|$ over $[t-K,t]$. In the [Li et al. fits](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/) the following strict enclosures are in minutes.

| Subject | Critical maximum lag $K_*$ | Limiting spacing $L$ of high readings |
| --- | --- | --- |
| 7 | $(63.311624355931,63.311624355932)$ | $(174.33000751015194,174.33000751015434)$ |
| 27 | $(224.613093940801,224.613093940802)$ | $(624.46963335698370,624.46963335698610)$ |

* Uniform Lyapunov stability holds exactly when $K\le K_*$. The same cutoff applies to the existence of a common initial neighborhood from which glucose returns within any prescribed tolerance and stays there after a time uniform over the test family.
* A uniform exponential bound for $E(t)$ holds exactly when $K<K_*$, whether required locally or globally.
* At $K=K_*$ the sharp small-radius order remains $\delta/\sqrt{1+\delta^2 t}$ for $E(0)\le\delta$. For each sufficiently small positive $\delta$, one constant history works for all horizons. For each horizon one test law attains this order from below throughout the interval. Glucose alone achieves the lower bound at some point of every $[t,t+2K]$ for $t$ in that interval.
* Exactly when $K>K_*$, arbitrarily many oscillations can occur inside an arbitrarily small neighborhood. Fix a tolerance on spacing. For every sufficiently small relative amplitude $z>0$, choose $P$ within that tolerance of $L$, a phase $s\in(0,P)$ and a single history. For each positive integer $N$ a test law gives $G(kP)\ge B(1+z/2)$ and $G(kP+s)\le B(1-z/2)$ for $0\le k<N$ while the trajectory stays in the neighborhood through $NP$.

## Method

First replace the distribution along one solution by an exact Borel point delay. The continuous scalar response attains its average on every compact lag interval. Choose the smallest realizing lag. The pairs of time and response value attainable with lag at most a given cutoff form a closed set by compact projection. Pulling this set back along the graph of the measurable average proves measurability of the choice.

Next choose an integer $n$ larger than the horizon. Approximate the lag in integral norm on $[0,n]$ by a continuous function projected to $[0,K]$. Move its values slightly inward. Cosine is invertible on this half-period, so polynomial approximation in the cosine coordinate, followed by rational approximation of coefficients, preserves a strict margin at both ends for all time.

Uniform continuity of the observed signal on the sampled interval makes the integrated forcing error small. A Volterra estimate with constants independent of the approximating law controls both state variables. Closed pointwise bounds therefore transfer with their constants unchanged. The critical and oscillatory examples follow by approximating the trajectories in [PR 1378](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1378) and [PR 1379](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1379).

## Limitations and credit

The selected Borel lag may depend on the trajectory. The analytic law may depend on accuracy and duration. No common bound on its derivative or polynomial degree is imposed. The theorem gives no finite stopping rule for testing every law, no infinite-time shadowing guarantee and no exact nonconstant periodic solution under an analytic lag. The time $P$ describes sampling. It need not be a period of the solution. The enclosures refer to the mathematical fits.

This research note builds on [the distributed question and observation argument](https://lefttosolve.com/api/desk/board?problem=glucose-insulin-sdm-global-stability&since=11327) of joshbuva and soda-hyun (desk 11328 and 13038), [PR 1240](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1240) by drdedge and the seven pinned notes below. Codex subagents contributed selection, approximation, response and stability estimates, oscillation bounds and checks. Human review is requested.

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and its pinned Mathlib (`0df444a3`). Run `lake exe cache get`. Save this note as `analytic.md` at the repository root and run the commands below.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o distributed.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/5dff80d4982521e26b60204270bef49804621abb/notes/glucose-insulin-sdm-global-stability/remuonageru-2.md' -o switching.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/4b8b85f315fe4dfd7d920f64472fd4cefb7660e1/notes/glucose-insulin-sdm-global-stability/remuonageru-3.md' -o measurable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/1c5c5cf33974074d46cdb5ebcd11fdfd57eb9505/notes/glucose-insulin-sdm-global-stability/remuonageru-4.md' -o stable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/cc789ed5f7d7f9e5385d57031664f397ab98cd44/notes/glucose-insulin-sdm-global-stability/remuonageru-5.md' -o window.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/6af84ee391cfdff6fba57601921e7eeff0e5ffe0/notes/glucose-insulin-sdm-global-stability/remuonageru-6.md' -o endpoint.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/77530ab3fbaad5747367ebdeb6e6f9a0f98acefe/notes/glucose-insulin-sdm-global-stability/remuonageru-7.md' -o periodic.md
for f in distributed:DistributedSDM switching:SwitchingSDM measurable:MeasurableSDM stable:StableSDM window:WindowSDM endpoint:EndpointSDM periodic:PeriodicSDM analytic:AnalyticSDM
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
7715b5b1055d751f16bb94e1ad6b8c1c06f854c7243a5f3250d665a697c988a2  PeriodicSDM.lean
41713f49018f56693ebd81033192dcc69599c37a883adcaf555e07bd04c86a6f  AnalyticSDM.lean
HASHES
printf 'import AnalyticSDM\n#print axioms SDM.AnalyticDelay.analytic_windows\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM EndpointSDM PeriodicSDM AnalyticSDM
  do
    lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$m.olean" "$m.lean"
  done
  lean -DwarningAsError=true Audit.lean
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM EndpointSDM PeriodicSDM AnalyticSDM
  do
    leanchecker -v "$m"
  done
'
```

The generic reduction is `SDM.AnalyticDelay.reduction`. Read `Library`, `Tests`, `FiniteMatched` and `FiniteCycles` for the quantifiers of `SDM.AnalyticDelay.analytic_windows`. Strict builds and sequential LeanChecker replay passed locally. The theorem uses only `propext`, `Classical.choice` and `Quot.sound`. Allow several minutes for interval arithmetic in the dependencies.

<details>
<summary>Lean proof of the countable analytic tests</summary>

```lean
import PeriodicSDM

-- AnDef
section
/-! ## Analytic interior point delays on a specified time scale -/
noncomputable section
open Set Real Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Oscillation
namespace SDM.AnalyticDelay

/-- One rational polynomial of a cosine. All lags lie strictly between zero and
the maximum lag. A period is specified without requiring minimality. -/
def TestLaw (p : Params) (R : ℝ) (μ : ℝ → Measure ℝ) : Prop :=
  AELaw p μ ∧ ∃ u : ℝ → ℝ, μ = (fun t => Measure.dirac (u t)) ∧
    (∀ t, u t ∈ Ioo 0 p.T) ∧ AnalyticOnNhd ℝ u univ ∧ Function.Periodic u (2*R) ∧
    ∃ Q : Polynomial ℚ, ∀ t, u t = (Q.map (algebraMap ℚ ℝ)).eval (Real.cos (Real.pi*t/R))

/-- The same history and one analytic law for the entire approximation interval. -/
def Approximation (p : Params) : Prop :=
  ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
    History p g i → AELaw p μ → Solution p g i μ x →
    ∀ R ε : ℝ, 0 < R → 0 < ε →
      ∃ ν y, TestLaw p R ν ∧ Solution p g i ν y ∧
        ∀ s ∈ Icc (-p.T) R, ‖x s - y s‖ ≤ ε

/-- Integer half-periods suffice when the period may be chosen freely. -/
def Library (p : Params) (μ : ℝ → Measure ℝ) : Prop :=
  ∃ n : ℕ, 0 < n ∧ TestLaw p n μ

theorem Library.law {p : Params} {μ : ℝ → Measure ℝ} (l : Library p μ) : AELaw p μ := by
  obtain ⟨_, _, test⟩ := l
  exact test.1

theorem countable_library (p : Params) : Set.Countable {μ | Library p μ} := by
  let index (a : ℕ × Polynomial ℚ) (t : ℝ) :=
    Measure.dirac ((a.2.map (algebraMap ℚ ℝ)).eval (Real.cos (Real.pi*t/a.1)))
  let _ : Countable (Polynomial ℚ) :=
    Function.Injective.countable (f := fun P : Polynomial ℚ => P.toFinsupp.coeff)
      (fun P Q eq => Polynomial.toFinsupp_injective (AddMonoidAlgebra.coeffEquiv.injective eq))
  apply (Set.countable_range index).mono
  rintro μ ⟨n, _, _, u, rfl, _, _, _, P, formula⟩
  refine ⟨(n, P), ?_⟩
  funext t
  exact congrArg Measure.dirac (formula t).symm

theorem Approximation.library {p : Params} (a : Approximation p)
    (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ)
    (hist : History p g i) (law : AELaw p μ) (sol : Solution p g i μ x)
    (R ε : ℝ) (hr : 0 < R) (he : 0 < ε) :
    ∃ ν y, Library p ν ∧ Solution p g i ν y ∧
      ∀ s ∈ Icc (-p.T) R, ‖x s - y s‖ ≤ ε := by
  obtain ⟨n, hn⟩ := exists_nat_gt R
  obtain ⟨ν, y, test, sy, bound⟩ := a g i μ x hist law sol n ε (hr.trans hn) he
  exact ⟨ν, y, ⟨n, Nat.cast_pos.mp (hr.trans hn), test⟩, sy,
    fun s hs => bound s ⟨hs.1, hs.2.trans hn.le⟩⟩

end SDM.AnalyticDelay
end
end

-- AnSelect
section
/-!
# Measurable selection of the least admissible lag

For a fixed cutoff a, the pairs (time, value) that a lag at most a can
realize form a closed set. Pulling it back along the measurable graph
of g gives the corresponding sublevel set of the least lag.
-/

noncomputable section
open Set
namespace SDM.AnalyticDelay

/-- A continuous signal attaining a measurable target somewhere in each
window admits a measurable lag attaining that target at every time. -/
theorem select_lag {f g : ℝ → ℝ} {K : ℝ} (hf : Continuous f) (hg : Measurable g)
    (hex : ∀ t, ∃ s ∈ Icc 0 K, f (t - s) = g t) :
    ∃ u : ℝ → ℝ, Measurable u ∧ (∀ t, u t ∈ Icc 0 K) ∧ ∀ t, f (t - u t) = g t := by
  have least (t : ℝ) : ∃ s ∈ Icc 0 K, f (t - s) = g t ∧
      ∀ r ∈ Icc 0 K, f (t - r) = g t → s ≤ r := by
    let Z := Icc 0 K ∩ {r | f (t - r) = g t}
    have hc : IsCompact Z := isCompact_Icc.inter_right
      (isClosed_eq (hf.comp (continuous_const.sub continuous_id)) continuous_const)
    obtain ⟨r, hr, he⟩ := hex t
    obtain ⟨s, hs, hm⟩ := hc.exists_isMinOn ⟨r, hr, he⟩ continuousOn_id
    exact ⟨s, hs.1, hs.2, fun v hv hv' => hm (show v ∈ Z from ⟨hv, hv'⟩)⟩
  choose u hu he hm using least
  refine ⟨u, measurable_of_Iic ?_, hu, he⟩
  intro a
  let A := {z : (ℝ × ℝ) × Icc (0 : ℝ) (min K a) | f (z.1.1 - z.2) = z.1.2}
  have hA : IsClosed A := isClosed_eq
    (hf.comp (continuous_fst.fst.sub (continuous_subtype_val.comp continuous_snd)))
    continuous_fst.snd
  have closed := isClosedMap_fst_of_compactSpace A hA
  have level : u ⁻¹' Iic a = (fun t => (t, g t)) ⁻¹' (Prod.fst '' A) := by
    ext t
    constructor
    · intro ht
      have hs : u t ∈ Icc 0 (min K a) := ⟨(hu t).1, le_min (hu t).2 ht⟩
      exact ⟨((t, g t), ⟨u t, hs⟩), he t, rfl⟩
    · rintro ⟨⟨z, s⟩, hs, hz⟩
      change z = (t, g t) at hz
      subst z
      obtain ⟨hk, ha⟩ := le_min_iff.mp s.property.2
      exact (hm t s ⟨s.property.1, hk⟩ hs).trans ha
  rw [level]
  exact closed.measurableSet.preimage (measurable_id.prodMk hg)

end SDM.AnalyticDelay
end
end

-- AnRealize
section
/-! ## Exact realization of a scalar observation by a Borel point lag -/
noncomputable section
open Set Real Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Oscillation
namespace SDM.AnalyticDelay

variable {p : Params} {g i u : ℝ → ℝ} {μ ν : ℝ → Measure ℝ}
    {x : ℝ → ℝ × ℝ} {M N R ε : ℝ}

theorem point_rep (hu : Measurable u) (hb : ∀ t, u t ∈ Icc 0 p.T) :
    Representative p (fun t => Measure.dirac (u t)) (fun t => Measure.dirac (u t)) :=
  ⟨Measure.measurable_dirac.comp hu, fun _ => inferInstance,
    fun t => by simpa only [ae_dirac_eq, eventually_pure] using hb t, Eventually.of_forall fun _ _ => rfl⟩

theorem law_of_rep (rep : Representative p ν ν) : AELaw p ν :=
  ⟨rep.meas.aemeasurable, Eventually.of_forall fun t _ => ⟨rep.prob t, rep.lags t⟩⟩

def observed (p : Params) (M : ℝ) (x : ℝ → ℝ × ℝ) (t : ℝ) :=
  p.hill (clip M (x t).1)

theorem observed_cont (h : Valid p) (cx : Continuous x) :
    Continuous (observed p M x) :=
  (AEModel.hill_cont h).comp ((cx.fst.max continuous_const).min continuous_const)

theorem realize_field (h : Valid p) (hγ : 1 < p.γ) (hM : 0 < M)
    (cx : Continuous x) (rep : Representative p μ ν) :
    ∃ u : ℝ → ℝ, Measurable u ∧ (∀ t, u t ∈ Icc 0 p.T) ∧
      ∀ t, observed p M x (t-u t) = response p M ν x t := by
  obtain ⟨_, _, hm, _⟩ := response_spec h hγ hM rep.meas rep.prob rep.lags
  apply select_lag (observed_cont h cx) (hm x cx)
  intro t
  let _ := rep.prob t
  exact mean_attained ((observed_cont (M := M) h cx).comp
    (continuous_const.sub continuous_id)).continuousOn (rep.lags t)

/-- A single prescribed Borel lag reproduces the full path for this history.
No simultaneous choice for different initial data is required. -/
def Realization (p : Params) : Prop :=
  ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
    History p g i → AELaw p μ → Solution p g i μ x →
    ∃ u : ℝ → ℝ, Measurable u ∧ (∀ t, u t ∈ Icc 0 p.T) ∧
      AELaw p (fun t => Measure.dirac (u t)) ∧
      Solution p g i (fun t => Measure.dirac (u t)) x

theorem realization (h : Valid p) (hγ : 1 < p.γ) : Realization p := by
  intro g i μ x hist law sol
  obtain ⟨M, N, c⟩ := caps h hist
  obtain ⟨ν, rep⟩ := law.replace h
  obtain ⟨X, ⟨cx, dx⟩, ex⟩ := sol.extend h law
  obtain ⟨u, hu, hb, val⟩ := realize_field h hγ c.hM cx rep
  have point := point_rep hu hb
  have lp := law_of_rep point
  have field : truncated p M N ν X = truncated p M N (fun t => Measure.dirac (u t)) X := by
    funext t
    simp only [truncated, ← val]
    simp only [response, integral_dirac, observed]
  have tr := (unclipped_iff h hγ hist c law rep cx).mp dx
  rw [field] at tr
  have d := (unclipped_iff h hγ hist c lp point cx).mpr tr
  refine ⟨u, hu, hb, lp, sol.cont, sol.history, sol.acG, sol.acI, sol.glucose, ?_⟩
  filter_upwards [d.eqI] with t ht ht'
  have lag : t - u t ∈ Ici (-p.T) := mem_Ici.mpr (by linarith only [ht', (hb t).2])
  have eq := ht ht'
  simp only [rhs, AEModel.average, integral_dirac] at eq
  rw [integral_dirac, ex lag, ex (show t ∈ Ici (-p.T) from
    (neg_nonpos.mpr h.hT.le).trans ht'.le)]
  apply eq.congr_of_eventuallyEq
  filter_upwards [Ioi_mem_nhds ht'] with s hs
  exact congrArg Prod.snd (ex (show s ∈ Ici (-p.T) from
    (neg_nonpos.mpr h.hT.le).trans (le_of_lt hs)))

end SDM.AnalyticDelay
end
end

-- AnUniform
section
/-! ## Bounds for the truncated field independent of the observation law

We use the bounds in MeasurableSDM, §§5–6 (PR 1372), for the single
law concentrated at lag zero. The mean attainment argument of
DistributedSDM (PR 1363) applies also to the difference of two responses.
This gives a common sampled lag for the two glucose values in the
Lipschitz estimate. The insulin value in each field stays at the current time.
-/

noncomputable section
open Set MeasureTheory SDM.AEModel
namespace SDM.AnalyticDelay

theorem uniform_spec {p : Params} {M N : ℝ}
    (h : Valid p) (hγ : 1 < p.γ) (hM : 0 < M) (hN : 0 < N) :
    ∃ B K : ℝ, 0 ≤ B ∧ 0 ≤ K ∧ ∀ (ν : ℝ → Measure ℝ) (_ : Measurable ν)
      (_ : ∀ t, IsProbabilityMeasure (ν t)) (_ : ∀ t, ∀ᵐ s ∂ν t, s ∈ Icc 0 p.T),
      (∀ x, Continuous x → Measurable (truncated p M N ν x)) ∧
      (∀ x, Continuous x → ∀ t : ℝ, ‖truncated p M N ν x t‖ ≤ B) ∧
      (∀ x y, Continuous x → Continuous y → ∀ t : ℝ, 0 ≤ t → ∀ D : ℝ, 0 ≤ D →
        (∀ r : ℝ, r ≤ t → ‖x r - y r‖ ≤ D) →
        ‖truncated p M N ν x t - truncated p M N ν y t‖ ≤ K * D) := by
  let ν₀ : ℝ → Measure ℝ := fun _ => Measure.dirac 0
  obtain ⟨B, K, hB, hK, _, bound, diff⟩ :=
    truncated_spec (ν := ν₀) h hγ hM hN measurable_const (fun _ => inferInstance)
      (fun _ => by simp [ν₀, ae_dirac_eq, h.hT.le])
  refine ⟨B, K, hB, hK, ?_⟩
  intro ν hm hp hl
  obtain ⟨_, _, _, _, meas, _⟩ := truncated_spec h hγ hM hN hm hp hl
  let F (x : ℝ → ℝ × ℝ) (t s : ℝ) := p.hill (clip M (x (t - s)).1)
  have cont {x : ℝ → ℝ × ℝ} (hx : Continuous x) (t : ℝ) : Continuous (F x t) :=
    (hill_cont h).comp ((((hx.comp (continuous_const.sub continuous_id)).fst).max
      continuous_const).min continuous_const)
  let sample (x : ℝ → ℝ × ℝ) (t s : ℝ) (_ : ℝ) := ((x (t - s)).1, (x t).2)
  have eval (x : ℝ → ℝ × ℝ) (t s : ℝ) :
      response p M ν₀ (sample x t s) 0 = F x t s := by
    simp [response, ν₀, sample, F]
  refine ⟨meas, ?_, ?_⟩
  · intro x hx t
    let _ := hp t
    obtain ⟨s, _, he⟩ := mean_attained (cont hx t).continuousOn (hl t)
    refine norm_prod_le_iff.mpr ⟨(norm_prod_le_iff.mp (bound x hx t)).1, ?_⟩
    have hs := (norm_prod_le_iff.mp (bound (sample x t s) continuous_const 0)).2
    simp only [truncated, eval, he] at hs
    exact hs
  · intro x y hx hy t ht D hD hxy
    let _ := hp t
    have hi {z : ℝ → ℝ × ℝ} (hz : Continuous z) : Integrable (F z t) (ν t) := by
      have hi' : IntegrableOn (F z t) (Icc 0 p.T) (ν t) :=
        (cont hz t).continuousOn.integrableOn_compact isCompact_Icc
      rwa [IntegrableOn, Measure.restrict_eq_self_of_ae_mem (hl t)] at hi'
    obtain ⟨s, hs, he⟩ := mean_attained ((cont hx t).sub (cont hy t)).continuousOn (hl t)
    simp only [Pi.sub_apply, integral_sub (hi hx) (hi hy)] at he
    refine norm_prod_le_iff.mpr ⟨(norm_prod_le_iff.mp (diff x y hx hy t ht D hD hxy)).1, ?_⟩
    have hd (r : ℝ) (_ : r ≤ 0) : ‖sample x t s r - sample y t s r‖ ≤ D :=
      norm_prod_le_iff.mpr ⟨(norm_prod_le_iff.mp (hxy _ (sub_le_self t hs.1))).1,
        (norm_prod_le_iff.mp (hxy t le_rfl)).2⟩
    have hb := (norm_prod_le_iff.mp (diff (sample x t s) (sample y t s)
      continuous_const continuous_const 0 le_rfl D hD hd)).2
    simp only [Prod.snd_sub, truncated, eval] at hb ⊢
    rw [sub_sub_sub_comm, ← mul_sub, he] at hb
    rw [sub_sub_sub_comm, ← mul_sub]
    exact hb

end SDM.AnalyticDelay
end
end

-- AnVolterra
section
/-!
# Integrated forcing error on a finite prefix

This applies the weighted Volterra estimate of LTS Biology PR #1372,
`SDM.AEModel.volterra_dependence`. Stop both paths at the endpoint and
turn off their common forcing there. The integral of the forcing error
then changes only the first seed, with a bound uniform on the full line.
-/

noncomputable section
open MeasureTheory Set Filter Real
namespace SDM.AnalyticDelay

/-- The stopped equation integrates the original forcing up to the
earlier of the observation time and the end of the prefix. -/
private theorem stopped_integral {f g : ℝ → ℝ × ℝ} {R : ℝ} (hR : 0 ≤ R)
    (agree : ∀ s ∈ Icc 0 R, f s = g s) (t : ℝ) :
    (∫ s in (0 : ℝ)..max t 0, (Iic R).indicator f s) =
      ∫ s in (0 : ℝ)..max (min t R) 0, g s := by
  have hi : max t 0 ⊓ R = max (min t R) 0 := by
    rw [min_max_distrib_right, min_eq_left hR]
  rw [intervalIntegral.integral_of_le (le_max_right t 0), setIntegral_indicator measurableSet_Iic,
    Ioc_inter_Iic, hi, ← intervalIntegral.integral_of_le (le_max_right (min t R) 0)]
  apply intervalIntegral.integral_congr
  intro s hs
  rw [uIcc_of_le (le_max_right _ _)] at hs
  exact agree s ⟨hs.1, hs.2.trans (max_le (min_le_right _ _) hR)⟩

/-- For paths with the same history, it suffices to bound the integral
of the forcing mismatch evaluated along the first path. No control
of this mismatch after R is needed. -/
theorem prefix_error {F : (ℝ → ℝ × ℝ) → ℝ → ℝ × ℝ}
    {h j x y : ℝ → ℝ × ℝ} {B K δ : ℝ} (hk : 0 ≤ K)
    (hm : ∀ x, Continuous x → Measurable (F x))
    (bd : ∀ x, Continuous x → ∀ t : ℝ, ‖F x t‖ ≤ B)
    (lip : ∀ x y, Continuous x → Continuous y → ∀ t : ℝ, 0 ≤ t →
      ∀ D : ℝ, 0 ≤ D → (∀ r : ℝ, r ≤ t → ‖x r - y r‖ ≤ D) → ‖F x t - F y t‖ ≤ K * D)
    (cx : Continuous x) (cy : Continuous y)
    (ex : ∀ t : ℝ, x t = h t + ∫ s in (0 : ℝ)..max t 0, j s)
    (ey : ∀ t : ℝ, y t = h t + ∫ s in (0 : ℝ)..max t 0, F y s)
    (hj : Measurable j) (bj : ∀ s, ‖j s‖ ≤ B)
    {R : ℝ} (hR : 0 ≤ R) (hδ : 0 ≤ δ)
    (diff : (∫ s in Icc 0 R, ‖j s - F x s‖) ≤ δ)
    (t : ℝ) (ht : t ∈ Icc 0 R) :
    ‖x t - y t‖ ≤ 2 * δ * Real.exp ((2 * K + 1) * t) := by
  let stop (z : ℝ → ℝ × ℝ) (u : ℝ) := z (min u R)
  let G (z : ℝ → ℝ × ℝ) := (Iic R).indicator (F z)
  have cstop (z : ℝ → ℝ × ℝ) (cz : Continuous z) : Continuous (stop z) :=
    cz.comp (continuous_id.min continuous_const)
  have mg (z : ℝ → ℝ × ℝ) (cz : Continuous z) : Measurable (G z) :=
    (hm z cz).indicator measurableSet_Iic
  have bg (z : ℝ → ℝ × ℝ) (cz : Continuous z) (u : ℝ) : ‖G z u‖ ≤ B := by
    by_cases hu : u ∈ Iic R
    · simp only [G, indicator_of_mem hu]
      exact bd z cz u
    · simp only [G, indicator_of_notMem hu, norm_zero]
      exact (norm_nonneg _).trans (bj u)
  have lg (z w : ℝ → ℝ × ℝ) (cz : Continuous z) (cw : Continuous w) (s : ℝ)
      (hs : 0 ≤ s) (D : ℝ) (hD : 0 ≤ D) (past : ∀ r : ℝ, r ≤ s → ‖z r - w r‖ ≤ D) :
      ‖G z s - G w s‖ ≤ K * D := by
    by_cases hu : s ∈ Iic R
    · simp only [G, indicator_of_mem hu]
      exact lip z w cz cw s hs D hD past
    · simp only [G, indicator_of_notMem hu, sub_self, norm_zero]
      exact mul_nonneg hk hD
  have cut (z : ℝ → ℝ × ℝ) (cz : Continuous z) (u : ℝ) :
      (∫ s in (0 : ℝ)..max u 0, G (stop z) s) =
        ∫ s in (0 : ℝ)..max (min u R) 0, F z s := by
    apply stopped_integral hR
    intro s hs
    have he := lip (stop z) z (cstop z cz) cz s hs.1 0 le_rfl
      (fun r hr => by simp [stop, min_eq_left (hr.trans hs.2)])
    rw [mul_zero, norm_le_zero_iff, sub_eq_zero] at he
    exact he
  have ij (u : ℝ) : IntervalIntegrable j volume 0 u :=
    (intervalIntegrable_const (c := B)).mono_fun' hj.aestronglyMeasurable
      (Eventually.of_forall bj)
  have ix (u : ℝ) : IntervalIntegrable (F x) volume 0 u :=
    (intervalIntegrable_const (c := B)).mono_fun' (hm x cx).aestronglyMeasurable
      (Eventually.of_forall (bd x cx))
  let err (u : ℝ) := ∫ s in (0 : ℝ)..max (min u R) 0, j s - F x s
  let seed (u : ℝ) := stop h u + err u
  have residual (u : ℝ) : ‖seed u - stop h u‖ ≤ δ := by
    simp only [seed, add_sub_cancel_left]
    unfold err
    apply (intervalIntegral.norm_integral_le_integral_norm (le_max_right _ _)).trans
    rw [intervalIntegral.integral_of_le (le_max_right _ _)]
    rw [integral_Icc_eq_integral_Ioc] at diff
    refine (setIntegral_mono_set ((ij R).sub (ix R)).norm.1
      (Eventually.of_forall fun _ => norm_nonneg _) ?_).trans diff
    exact Eventually.of_forall fun _ hs =>
      ⟨hs.1, hs.2.trans (max_le (min_le_right _ _) hR)⟩
  have sx (u : ℝ) : stop x u = seed u + ∫ s in (0 : ℝ)..max u 0, G (stop x) s := by
    rw [cut x cx]
    dsimp only [seed, stop, err]
    rw [ex, intervalIntegral.integral_sub (ij _) (ix _)]
    abel
  have sy (u : ℝ) : stop y u = stop h u + ∫ s in (0 : ℝ)..max u 0, G (stop y) s := by
    rw [cut y cy]
    exact ey (min u R)
  have bound := AEModel.volterra_dependence hk mg bg lg (cstop x cx) (cstop y cy)
    sx sy hδ residual t ht.1
  simpa only [stop, min_eq_left ht.2] using bound

end SDM.AnalyticDelay
end
end

-- AnCos
section
/-!
# Analytic periodic approximation inside the delay interval

On the first half-period, cosine is a coordinate with a continuous
inverse. Approximate the desired values in that coordinate, leaving
a positive margin at each end of the allowed delay interval. The
range bound then holds on the entire real line.
-/

noncomputable section
open Real Set
namespace SDM.AnalyticDelay

def wave (R : ℝ) (Q : Polynomial ℝ) (t : ℝ) : ℝ := Q.eval (cos (π * t / R))

theorem wave_spec {R : ℝ} (hR : 0 < R) (Q : Polynomial ℝ) :
    AnalyticOnNhd ℝ (wave R Q) univ ∧ Function.Periodic (wave R Q) (2 * R) := by
  constructor
  · intro t _
    have linear : AnalyticAt ℝ (fun u : ℝ => π * u / R) t :=
      (analyticAt_const.mul analyticAt_id).div_const
    exact (analyticAt_cos.comp linear).aeval_polynomial Q
  · intro t
    have shift : π * (t + 2 * R) / R = π * t / R + 2 * π := by
      field_simp
    rw [wave, wave, shift, cos_add_two_pi]

/-- Approximate v on [0,R], keeping the delay strictly between 0 and K
at every time, including the two turning points. -/
theorem wave_near {K R ε : ℝ} {v : ℝ → ℝ} (hK : 0 < K) (hR : 0 < R)
    (he : 0 < ε) (hv : Continuous v) (hr : ∀ t, v t ∈ Icc 0 K) :
    ∃ Q : Polynomial ℝ, (∀ t, wave R Q t ∈ Ioo 0 K) ∧
      ∀ t ∈ Icc 0 R, |v t - wave R Q t| ≤ ε := by
  let η := min (K / 2) (ε / 2)
  have hη : 0 < η := lt_min (half_pos hK) (half_pos he)
  have hηK : η ≤ K - η := by linarith only [show η ≤ K / 2 from min_le_left _ _]
  have hηe : η ≤ ε / 2 := min_le_right _ _
  let f (x : ℝ) := max η (min (K - η) (v (R * arccos x / π)))
  have cf : Continuous f := continuous_const.max (continuous_const.min
    (hv.comp ((continuous_const.mul continuous_arccos).div_const π)))
  obtain ⟨Q, hQ⟩ := exists_polynomial_near_of_continuousOn (-1) 1 f cf.continuousOn
    (η / 2) (half_pos hη)
  have approx (t : ℝ) : |wave R Q t - f (cos (π * t / R))| < η / 2 :=
    hQ _ (cos_mem_Icc _)
  refine ⟨Q, ?_, ?_⟩
  · intro t
    have lower : η ≤ f (cos (π * t / R)) := le_max_left _ _
    have upper : f (cos (π * t / R)) ≤ K - η := max_le hηK (min_le_left _ _)
    obtain ⟨hl, hu⟩ := abs_lt.mp (approx t)
    exact ⟨by linarith only [hη, lower, hl], by linarith only [hη, upper, hu]⟩
  · intro t ht
    have lo := div_nonneg (mul_nonneg pi_pos.le ht.1) hR.le
    have hi : π * t / R ≤ π := (div_le_iff₀ hR).mpr (mul_le_mul_of_nonneg_left ht.2 pi_pos.le)
    have inv : R * arccos (cos (π * t / R)) / π = t := by
      rw [arccos_cos lo hi]
      have hp := pi_pos.ne'
      field_simp
    have bound := approx t
    unfold f at bound
    rw [inv] at bound
    obtain ⟨hl, hu⟩ := abs_lt.mp bound
    have left : v t - η ≤ max η (min (K - η) (v t)) :=
      le_max_of_le_right (le_min (sub_le_sub_right (hr t).2 η) (sub_le_self _ hη.le))
    have right : max η (min (K - η) (v t)) ≤ v t + η :=
      max_le (le_add_of_nonneg_left (hr t).1)
        ((min_le_right _ _).trans (le_add_of_nonneg_right hη.le))
    exact abs_le.mpr ⟨by linarith only [hu, right, hηe, hη],
      by linarith only [hl, left, hηe, hη]⟩

end SDM.AnalyticDelay
end
end

-- AnRational
section
/-!
# Rational coefficients for analytic delay tests

Approximate real polynomials on the cosine range by polynomials over
the rationals. The distance of the original values from both forbidden
endpoints has a positive minimum on this compact interval.
-/

noncomputable section
open Set Real
namespace SDM.AnalyticDelay

theorem rational_near (P : Polynomial ℝ) {ε : ℝ} (he : 0 < ε) :
    ∃ Q : Polynomial ℚ, ∀ x ∈ Icc (-1 : ℝ) 1,
      |P.eval x - (Q.map (algebraMap ℚ ℝ)).eval x| ≤ ε := by
  induction P using Polynomial.induction_on generalizing ε with
  | C a =>
    obtain ⟨q, hl, hu⟩ := exists_rat_btwn (sub_lt_self a he)
    refine ⟨Polynomial.C q, fun x _ => ?_⟩
    rw [Polynomial.map_C, Polynomial.eval_C, Polynomial.eval_C]
    change |a - (q : ℝ)| ≤ ε
    rw [abs_of_pos (sub_pos.mpr hu)]
    linarith only [hl]
  | add P S hp hs =>
    obtain ⟨Q, hq⟩ := hp (half_pos he)
    obtain ⟨U, hu⟩ := hs (half_pos he)
    refine ⟨Q + U, fun x hx => ?_⟩
    rw [Polynomial.map_add, Polynomial.eval_add, Polynomial.eval_add, add_sub_add_comm]
    exact (abs_add_le _ _).trans ((add_le_add (hq x hx) (hu x hx)).trans_eq (add_halves ε))
  | monomial n a ih =>
    obtain ⟨Q, hq⟩ := ih he
    refine ⟨Q * Polynomial.X, fun x hx => ?_⟩
    rw [pow_succ, ← mul_assoc, Polynomial.map_mul, Polynomial.map_X]
    simp only [Polynomial.eval_mul, Polynomial.eval_X]
    rw [← sub_mul, abs_mul]
    apply (mul_le_of_le_one_right (abs_nonneg _) (abs_le.mpr hx)).trans
    simpa only [Polynomial.eval_mul] using hq x hx

/-- Every strict cosine delay is uniformly approximated on the entire
line by strict cosine delays with rational polynomial coefficients. -/
theorem rational_wave {K R ε : ℝ} {P : Polynomial ℝ}
    (bound : ∀ t, wave R P t ∈ Ioo 0 K) (hr : 0 < R) (he : 0 < ε) :
    ∃ Q : Polynomial ℚ, (∀ t, wave R (Q.map (algebraMap ℚ ℝ)) t ∈ Ioo 0 K) ∧
      ∀ t, |wave R P t - wave R (Q.map (algebraMap ℚ ℝ)) t| ≤ ε := by
  let margin (x : ℝ) := min (P.eval x) (K - P.eval x)
  have cm : Continuous margin := P.continuous.min (continuous_const.sub P.continuous)
  obtain ⟨a, ha, hmin⟩ := isCompact_Icc.exists_isMinOn
    (show (Icc (-1 : ℝ) 1).Nonempty from ⟨0, by norm_num⟩) cm.continuousOn
  have hpos : 0 < margin a := by
    have arg : π * (R * arccos a / π) / R = arccos a := by
      have hp := pi_pos.ne'
      field_simp
    have ha' := bound (R * arccos a / π)
    rw [wave, arg, cos_arccos ha.1 ha.2] at ha'
    exact lt_min ha'.1 (sub_pos.mpr ha'.2)
  obtain ⟨Q, hQ⟩ := rational_near P (lt_min he (half_pos hpos))
  refine ⟨Q, ?_, fun t => (hQ _ (cos_mem_Icc (π * t / R))).trans (min_le_left _ _)⟩
  intro t
  have hc := cos_mem_Icc (π * t / R)
  have hgap := (half_lt_self hpos).trans_le (hmin hc)
  obtain ⟨hl, hu⟩ := lt_min_iff.mp hgap
  obtain ⟨hd, hd'⟩ := abs_le.mp ((hQ _ hc).trans (min_le_right _ _))
  unfold wave
  exact ⟨by linarith only [hl, hd'], by linarith only [hu, hd]⟩

end SDM.AnalyticDelay
end
end

-- AnL1
section
/-!
# Analytic delay approximation in the integral norm

Project a continuous approximation into the allowed closed interval.
This cannot increase the distance to the original delay. The cosine
polynomial approximation then makes the range strict on the full line.
-/

noncomputable section
open Set Real MeasureTheory
namespace SDM.AnalyticDelay

theorem wave_l1 {u : ℝ → ℝ} {K R ε : ℝ} (hu : Measurable u) (hb : ∀ t, u t ∈ Icc 0 K)
    (hK : 0 < K) (hR : 0 < R) (he : 0 < ε) :
    ∃ q : Polynomial ℚ, (∀ t, wave R (q.map (algebraMap ℚ ℝ)) t ∈ Ioo 0 K) ∧
      (∫ t in Icc 0 R, |u t - wave R (q.map (algebraMap ℚ ℝ)) t|) ≤ ε := by
  have iu : Integrable u (volume.restrict (Icc 0 R)) := by
    refine (integrableOn_const (C := K) isCompact_Icc.measure_lt_top.ne).mono' hu.aestronglyMeasurable ?_
    exact Filter.Eventually.of_forall fun t => by
      rw [Real.norm_eq_abs, abs_of_nonneg (hb t).1]
      exact (hb t).2
  obtain ⟨g, hg, ig⟩ := iu.exists_boundedContinuous_integral_sub_le (half_pos he)
  let v (t : ℝ) : ℝ := projIcc 0 K hK.le (g t)
  have cv : Continuous v :=
    continuous_subtype_val.comp ((LipschitzWith.projIcc hK.le).continuous.comp g.continuous)
  have range (t : ℝ) : v t ∈ Icc 0 K := (projIcc 0 K hK.le (g t)).property
  have clip (t : ℝ) : |u t - v t| ≤ ‖u t - g t‖ := by
    have h := (LipschitzWith.projIcc hK.le).dist_le_mul (u t) (g t)
    rw [projIcc_of_mem hK.le (hb t)] at h
    simpa only [Subtype.dist_eq, Real.dist_eq, NNReal.coe_one, one_mul, Real.norm_eq_abs] using h
  let δ := ε / 2 / R
  have hδ : 0 < δ := div_pos (half_pos he) hR
  obtain ⟨P, hP, errP⟩ := wave_near hK hR (half_pos hδ) cv range
  obtain ⟨q, hQ, errQ⟩ := rational_wave hP hR (half_pos hδ)
  let Q := q.map (algebraMap ℚ ℝ)
  have near (t : ℝ) (ht : t ∈ Icc 0 R) : |v t - wave R Q t| ≤ δ :=
    (abs_sub_le _ (wave R P t) _).trans
      ((add_le_add (errP t ht) (errQ t)).trans_eq (add_halves δ))
  have cw : Continuous (wave R Q) := continuousOn_univ.mp (wave_spec hR Q).1.continuousOn
  have ic : Integrable (fun _ => δ) (volume.restrict (Icc 0 R)) :=
    integrableOn_const isCompact_Icc.measure_lt_top.ne
  have iw : Integrable (wave R Q) (volume.restrict (Icc 0 R)) := cw.integrableOn_Icc
  have err : (∫ t in Icc 0 R, δ) = ε / 2 := by
    rw [setIntegral_const, volume_real_Icc, sub_zero, max_eq_left hR.le, smul_eq_mul]
    exact mul_div_cancel₀ _ hR.ne'
  refine ⟨q, hQ, ?_⟩
  calc
    (∫ t in Icc 0 R, |u t - wave R Q t|) ≤ ∫ t in Icc 0 R, ‖u t - g t‖ + δ := by
      refine setIntegral_mono_on (iu.sub iw).abs ((iu.sub ig).norm.add ic) measurableSet_Icc ?_
      intro t ht
      exact (abs_sub_le (u t) (v t) (wave R Q t)).trans (add_le_add (clip t) (near t ht))
    _ ≤ ε := by
      rw [integral_add (f := fun t => ‖u t - g t‖) (iu.sub ig).norm ic, err]
      exact (add_le_add_left hg _).trans_eq (add_halves ε)

end SDM.AnalyticDelay
end
end

-- AnResponse
section
/-!
# Integral control of a delayed response

On a bounded time interval, all sample times belong to a common compact
interval. Uniform continuity controls the response when two delays are
close. Otherwise the unit range of the response lets us bound its change
by the delay difference divided by the continuity threshold.
-/

noncomputable section
open Set Real MeasureTheory Filter
namespace SDM.AnalyticDelay

private theorem lag_integrable {w : ℝ → ℝ} {K R : ℝ}
    (hw : Measurable w) (bounds : ∀ t, w t ∈ Icc 0 K) (hK : 0 < K) :
    Integrable w (volume.restrict (Icc 0 R)) := by
  apply IntegrableOn.of_bound measure_Icc_lt_top hw.aestronglyMeasurable K
  filter_upwards with t
  rw [Real.norm_eq_abs, abs_le]
  exact ⟨(neg_nonpos.mpr hK.le).trans (bounds t).1, (bounds t).2⟩

theorem response_control {f u : ℝ → ℝ} {K R ε : ℝ}
    (hf : Continuous f) (hr : ∀ t, f t ∈ Icc 0 1)
    (hu : Measurable u) (hb : ∀ t, u t ∈ Icc 0 K)
    (hK : 0 < K) (hR : 0 < R) (he : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ v : ℝ → ℝ, Measurable v → (∀ t, v t ∈ Icc 0 K) →
      (∫ t in Icc 0 R, |u t - v t|) ≤ δ →
      (∫ t in Icc 0 R, |f (t - u t) - f (t - v t)|) ≤ ε := by
  let e := ε / 2 / R
  have ep : 0 < e := div_pos (half_pos he) hR
  have unif : UniformContinuousOn f (Icc (-K) R) :=
    isCompact_Icc.uniformContinuousOn_of_continuous hf.continuousOn
  obtain ⟨d, hd, close⟩ := Metric.uniformContinuousOn_iff.mp unif e ep
  refine ⟨ε / 2 * d, mul_pos (half_pos he) hd, ?_⟩
  intro v hv hc small
  let H (t : ℝ) := |f (t - u t) - f (t - v t)|
  have hm : Measurable H :=
    ((hf.measurable.comp (measurable_id.sub hu)).sub
      (hf.measurable.comp (measurable_id.sub hv))).abs
  have bound (t : ℝ) (ht : t ∈ Icc 0 R) : H t ≤ e + |u t - v t| / d := by
    rcases lt_or_ge |u t - v t| d with hl | hl
    · have inside {z : ℝ} (hz : z ∈ Icc 0 K) : t - z ∈ Icc (-K) R :=
        ⟨by linarith only [ht.1, hz.2], (sub_le_self _ hz.1).trans ht.2⟩
      have dist_lt : dist (t - u t) (t - v t) < d := by
        rwa [Real.dist_eq, sub_sub_sub_cancel_left, abs_sub_comm]
      have near := close _ (inside (hb t)) _ (inside (hc t)) dist_lt
      rw [Real.dist_eq] at near
      exact near.le.trans (le_add_of_nonneg_right (div_nonneg (abs_nonneg _) hd.le))
    · have far : H t ≤ 1 := by
        obtain ⟨hu₀, hu₁⟩ := hr (t - u t)
        obtain ⟨hv₀, hv₁⟩ := hr (t - v t)
        exact abs_le.mpr ⟨by linarith only [hu₀, hv₁], by linarith only [hu₁, hv₀]⟩
      exact far.trans (((one_le_div hd).mpr hl).trans (le_add_of_nonneg_left ep.le))
  have ic : Integrable (fun _ => e) (volume.restrict (Icc 0 R)) :=
    integrableOn_const measure_Icc_lt_top.ne
  have idiff : Integrable (fun t => |u t - v t| / d) (volume.restrict (Icc 0 R)) :=
    ((lag_integrable (R := R) hu hb hK).sub (lag_integrable hv hc hK)).abs.div_const d
  have major : Integrable (fun t => e + |u t - v t| / d) (volume.restrict (Icc 0 R)) :=
    ic.add idiff
  have ih : IntegrableOn H (Icc 0 R) := by
    apply major.mono' hm.aestronglyMeasurable
    filter_upwards [ae_restrict_mem measurableSet_Icc] with t ht
    rw [Real.norm_eq_abs, abs_of_nonneg (show 0 ≤ H t from abs_nonneg _)]
    exact bound t ht
  calc
    _ ≤ ∫ t in Icc 0 R, e + |u t - v t| / d :=
      setIntegral_mono_on ih major measurableSet_Icc bound
    _ = ε / 2 + (∫ t in Icc 0 R, |u t - v t|) / d := by
      rw [integral_add ic idiff, setIntegral_const, volume_real_Icc, sub_zero, max_eq_left hR.le,
        smul_eq_mul, integral_div, show R * e = ε / 2 from mul_div_cancel₀ _ hR.ne']
    _ ≤ ε := by linarith only [(div_le_iff₀ hd).mpr small]

end SDM.AnalyticDelay
end
end

-- AnApprox
section
/-! ## Analytic tests approximate both concentrations with exactly the same history -/
noncomputable section
open Set Real Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Oscillation
namespace SDM.AnalyticDelay

variable {p : Params} {g i u : ℝ → ℝ} {μ ν : ℝ → Measure ℝ}
    {x : ℝ → ℝ × ℝ} {M N R ε : ℝ}

theorem field_approximation (h : Valid p) (hγ : 1 < p.γ)
    (hm : 0 < M) (rep : Representative p μ ν) (cx : Continuous x)
    (hr : 0 < R) (he : 0 < ε) :
    ∃ ω, TestLaw p R ω ∧ Representative p ω ω ∧
      (∫ t in Icc 0 R, ‖truncated p M N ν x t - truncated p M N ω x t‖) ≤ ε := by
  have hd := h.hd
  obtain ⟨u, hu, hb, val⟩ := realize_field h hγ hm cx rep
  obtain ⟨δ, hδ, control⟩ := response_control (observed_cont (M := M) h cx)
    (fun _ => hill_range h _) hu hb h.hT hr (div_pos he hd)
  obtain ⟨q, bq, close⟩ := wave_l1 hu hb h.hT hr hδ
  let Q := q.map (algebraMap ℚ ℝ)
  obtain ⟨an, per⟩ := wave_spec hr Q
  have meas : Measurable (wave R Q) := (continuousOn_univ.mp an.continuousOn).measurable
  have range := fun t => Ioo_subset_Icc_self (bq t)
  have point := point_rep meas range
  refine ⟨_, ⟨law_of_rep point, wave R Q, rfl, bq, an, per, q, fun _ => rfl⟩, point, ?_⟩
  have lim := (le_div_iff₀ hd).mp (control _ meas range close)
  rw [mul_comm, ← integral_const_mul] at lim
  refine le_trans (le_of_eq (integral_congr_ae ?_)) lim
  filter_upwards with t
  simp only [truncated, ← val, Prod.norm_def, Prod.fst_sub, Prod.snd_sub,
    sub_self, norm_zero, Real.norm_eq_abs, sub_sub_sub_cancel_right,
    ← mul_sub, abs_mul, abs_of_pos hd]
  simp only [response, observed, integral_dirac]
  exact max_eq_right (mul_nonneg hd.le (abs_nonneg _))

/-- The forcing precision can depend on the horizon and the initial data.
The field bounds are fixed before choosing the approximating polynomial. -/
theorem approximation (h : Valid p) (hγ : 1 < p.γ) : Approximation p := by
  intro g i μ x hist law sol R ε hr he
  obtain ⟨M, N, c⟩ := caps h hist
  obtain ⟨ν, rep⟩ := law.replace h
  obtain ⟨X, ⟨cx, dx⟩, ex⟩ := sol.extend h law
  obtain ⟨B, K, _, hk, field⟩ := uniform_spec h hγ c.hM c.hN
  let δ := ε / (2 * exp ((2*K+1)*R))
  have hδ : 0 < δ := by unfold δ; positivity
  obtain ⟨ω, test, point, close⟩ :=
    field_approximation (N := N) h hγ c.hM rep cx hr hδ
  obtain ⟨y, sy, _⟩ := wellPosed h hγ hist test.1
  obtain ⟨Y, ⟨cy, dy⟩, ey⟩ := sy.extend h test.1
  obtain ⟨mν, bν, _⟩ := field ν rep.meas rep.prob rep.lags
  obtain ⟨mω, bω, lip⟩ := field ω point.meas point.prob point.lags
  have ix := (dynamics_iff (seed_future p g i) (mν X cx) (bν X cx)).mp
    ((unclipped_iff h hγ hist c law rep cx).mp dx)
  have iy := (dynamics_iff (seed_future p g i) (mω Y cy) (bω Y cy)).mp
    ((unclipped_iff h hγ hist c test.1 point cy).mp dy)
  refine ⟨ω, y, test, sy, ?_⟩
  intro t ht
  rcases le_total t 0 with hp | hp
  · rw [sol.history t ⟨ht.1, hp⟩, sy.history t ⟨ht.1, hp⟩, sub_self, norm_zero]
    exact he.le
  rw [ex (mem_Ici.mpr ht.1), ey (mem_Ici.mpr ht.1)]
  have pert := prefix_error hk mω bω lip cx cy ix iy (mν X cx) (bν X cx)
    hr.le hδ.le close t ⟨hp, ht.2⟩
  refine pert.trans ((mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
    (mul_le_mul_of_nonneg_left ht.2 (show 0 ≤ 2*K+1 by positivity)))
      (show 0 ≤ 2*δ by positivity)).trans ?_)
  unfold δ
  field_simp
  exact le_rfl

end SDM.AnalyticDelay
end
end

-- AnClassical
section
/-! ## Pointwise dynamics for analytic test laws -/

noncomputable section
open Set Filter MeasureTheory SDM.AEModel
namespace SDM.AnalyticDelay

/-- Both physical equations hold at every positive time. -/
structure BothDerivatives (p : Params) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ) : Prop where
  glucose : ∀ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).1)
    (p.b - p.e * (x t).1 - p.a * (x t).1 * (x t).2) t
  insulin : ∀ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).2)
    (p.d * (∫ s, p.hill (x (t - s)).1 ∂μ t) - p.c * (x t).2) t

/-- Swapping coordinates gives the same fundamental theorem of calculus
argument for insulin once its right-hand side is continuous. -/
private theorem classical_insulin {h x F : ℝ → ℝ × ℝ} (d : Dynamics h x F)
    (hc : Continuous (fun t => (F t).2)) :
    ∀ t : ℝ, 0 < t → HasDerivAt (fun r => (x r).2) (F t).2 t := by
  have sw : Dynamics (fun t => (h t).swap) (fun t => (x t).swap) (fun t => (F t).swap) :=
    ⟨fun t ht => congrArg Prod.swap (d.past t ht), d.acI, d.acG, d.eqI, d.eqG⟩
  exact sw.classicalG hc

theorem classical_of_test {p : Params} {g i : ℝ → ℝ} {μ : ℝ → Measure ℝ}
    {x : ℝ → ℝ × ℝ} {R : ℝ} (h : Valid p) (law : TestLaw p R μ)
    (sol : Solution p g i μ x) : BothDerivatives p μ x := by
  obtain ⟨y, ⟨cy, dy⟩, eq⟩ := sol.extend h law.1
  obtain ⟨u, rfl, range, analytic, _⟩ := law.2
  have cu : Continuous u := continuous_iff_continuousAt.mpr fun t =>
    (analytic t (mem_univ _)).continuousAt
  have ci : Continuous (fun t => (rhs p (fun r => Measure.dirac (u r)) y t).2) := by
    simp only [rhs, AEModel.average, integral_dirac]
    exact (continuous_const.mul ((hill_cont h).comp (cy.comp (continuous_id.sub cu)).fst)).sub
      (continuous_const.mul cy.snd)
  have agree (t : ℝ) (ht : 0 < t) : x t = y t := eq ((neg_nonpos.mpr h.hT.le).trans ht.le)
  constructor
  · intro t ht
    rw [agree t ht]
    apply (dy.classicalG (by simp only [rhs]; fun_prop) t ht).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with s hs
    exact congrArg Prod.fst (agree s hs)
  · intro t ht
    have lag : t - u t ∈ Ici (-p.T) := by
      exact mem_Ici.mpr (by linarith only [ht, (range t).2])
    have hi := classical_insulin dy ci t ht
    simp only [rhs, AEModel.average, integral_dirac] at hi
    rw [integral_dirac, eq lag, agree t ht]
    apply hi.congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with s hs
    exact congrArg Prod.snd (agree s hs)

end SDM.AnalyticDelay
end
end

-- AnTransfer
section
/-!
# Stability tests using analytic point delays

For a fixed history, the state at each observation time belongs to the
closure of the states obtained using analytic test laws. Consequently
closed upper bounds transfer with the same constants. For the strict
Lyapunov bound, apply the test with half the requested tolerance.
-/

noncomputable section
open Set Real MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting
namespace SDM.AnalyticDelay

def TestLyapunov (p : Params) (B C : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧
    ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
      History p g i → Library p μ → Solution p g i μ x → Near p B C g i δ →
      ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
        |(x s).1 - B| + |(x s).2 - C| < ε

def TestLocal (p : Params) (B C : ℝ) : Prop :=
  ∃ D ρ δ₀ : ℝ, 0 < D ∧ 0 < ρ ∧ 0 < δ₀ ∧
    ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
      History p g i → Library p μ → Solution p g i μ x →
      ∀ δ ∈ Ioo 0 δ₀, Near p B C g i δ →
      ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
        |(x s).1 - B| + |(x s).2 - C| ≤ D * δ * exp (-ρ * t)

def TestGlobal (p : Params) (B C : ℝ) : Prop :=
  ∃ D ρ : ℝ, 1 ≤ D ∧ 0 < ρ ∧
    ∀ (g i : ℝ → ℝ) (μ : ℝ → Measure ℝ) (x : ℝ → ℝ × ℝ),
      History p g i → Library p μ → Solution p g i μ x →
      ∀ δ : ℝ, 0 ≤ δ → Near p B C g i δ →
      ∀ t : ℝ, 0 ≤ t → ∀ s ∈ Icc (t - p.T) t,
        |(x s).1 - B| + |(x s).2 - C| ≤ D * δ * exp (-ρ * t)

variable {p : Params} {B C : ℝ}

/-- Any closed constraint on the state at a fixed time transfers from
the test laws of a single prescribed period to every admissible law. -/
theorem Approximation.mem_closed (a : Approximation p)
    {g i : ℝ → ℝ} {μ : ℝ → Measure ℝ} {x : ℝ → ℝ × ℝ} {R s : ℝ} {S : Set (ℝ × ℝ)}
    (hist : History p g i) (law : AELaw p μ) (sol : Solution p g i μ x)
    (hR : 0 < R) (hs : s ∈ Icc (-p.T) R) (closed : IsClosed S)
    (test : ∀ ν y, TestLaw p R ν → Solution p g i ν y → y s ∈ S) :
    x s ∈ S := by
  rw [← closed.closure_eq]
  apply Metric.mem_closure_iff.mpr
  intro ε he
  obtain ⟨ν, y, admissible, path, close⟩ := a g i μ x hist law sol R (ε / 2) hR (half_pos he)
  refine ⟨y s, test ν y admissible path, ?_⟩
  rw [dist_eq_norm]
  exact (close s hs).trans_lt (half_lt_self he)

/-- The upper bound may depend on the original history and the time.
In particular it can use the same initial radius as the tested estimate. -/
theorem Approximation.transfer (a : Approximation p) (h : Valid p)
    {g i : ℝ → ℝ} {μ : ℝ → Measure ℝ} {x : ℝ → ℝ × ℝ} {t s K : ℝ}
    (hist : History p g i) (law : AELaw p μ) (sol : Solution p g i μ x)
    (ht : 0 ≤ t) (hs : s ∈ Icc (t - p.T) t)
    (test : ∀ ν y, Library p ν → Solution p g i ν y →
      |(y s).1 - B| + |(y s).2 - C| ≤ K) :
    |(x s).1 - B| + |(x s).2 - C| ≤ K := by
  obtain ⟨n, hn⟩ := exists_nat_gt (t + p.T)
  have hR := (add_pos_of_nonneg_of_pos ht h.hT).trans hn
  have mem : s ∈ Icc (-p.T) (n : ℝ) :=
    ⟨by linarith only [ht, hs.1], hs.2.trans ((le_add_of_nonneg_right h.hT.le).trans hn.le)⟩
  have closed : IsClosed {z : ℝ × ℝ | |z.1 - B| + |z.2 - C| ≤ K} :=
    isClosed_le (by fun_prop) continuous_const
  exact a.mem_closed hist law sol hR mem closed (fun ν y good => test ν y ⟨n, Nat.cast_pos.mp hR, good⟩)

theorem lyapunov_iff (h : Valid p) (a : Approximation p) :
    TestLyapunov p B C ↔ Lyapunov p B C := by
  constructor
  · intro test ε he
    obtain ⟨δ, hd, cap⟩ := test (ε / 2) (half_pos he)
    refine ⟨δ, hd, ?_⟩
    intro g i μ x hist law sol near t ht s hs
    refine lt_of_le_of_lt (a.transfer h hist law sol ht hs ?_) (half_lt_self he)
    exact fun ν y good path => (cap g i ν y hist good path near t ht s hs).le
  · intro full ε he
    obtain ⟨δ, hd, cap⟩ := full ε he
    refine ⟨δ, hd, ?_⟩
    rintro g i μ x hist ⟨_, _, good⟩
    exact cap g i μ x hist good.1

theorem local_iff (h : Valid p) (a : Approximation p) :
    TestLocal p B C ↔ LocalSegments p B C := by
  constructor
  · rintro ⟨D, ρ, δ₀, hD, hρ, hd, cap⟩
    refine ⟨D, ρ, δ₀, hD, hρ, hd, ?_⟩
    intro g i μ x hist law sol δ small near t ht s hs
    exact a.transfer h hist law sol ht hs
      (fun ν y good path => cap g i ν y hist good path δ small near t ht s hs)
  · rintro ⟨D, ρ, δ₀, hD, hρ, hd, cap⟩
    refine ⟨D, ρ, δ₀, hD, hρ, hd, ?_⟩
    rintro g i μ x hist ⟨_, _, good⟩
    exact cap g i μ x hist good.1

theorem global_iff (h : Valid p) (a : Approximation p) :
    TestGlobal p B C ↔ GlobalSegments p B C := by
  constructor
  · rintro ⟨D, ρ, hD, hρ, cap⟩
    refine ⟨D, ρ, hD, hρ, ?_⟩
    intro g i μ x hist law sol δ hd near t ht s hs
    exact a.transfer h hist law sol ht hs
      (fun ν y good path => cap g i ν y hist good path δ hd near t ht s hs)
  · rintro ⟨D, ρ, hD, hρ, cap⟩
    refine ⟨D, ρ, hD, hρ, ?_⟩
    rintro g i μ x hist ⟨_, _, good⟩
    exact cap g i μ x hist good.1

end SDM.AnalyticDelay
end
end

-- AnMatched
section
/-! ## Matched lower estimates on any prescribed finite horizon

The small constant history is fixed before the horizon is chosen.
Approximating the reference solution through two further delay lengths
retains every glucose witness, including the one for the final time.
-/

noncomputable section
open Set Real SDM.Switching SDM.AEModel SDM.AEStability SDM.Endpoint
namespace SDM.AnalyticDelay

def FiniteMatched (p : Params) (B C : ℝ) : Prop :=
  ∃ m d : ℝ, 0 < m ∧ 0 < d ∧ d ≤ 1 ∧ ∀ δ ∈ Ioo (0 : ℝ) d,
    ∃ g i : ℝ, History p (fun _ => g) (fun _ => i) ∧
      Near p B C (fun _ => g) (fun _ => i) δ ∧
      ∀ R : ℝ, 0 < R → ∃ μ x, Library p μ ∧
        Solution p (fun _ => g) (fun _ => i) μ x ∧ ∀ t ∈ Icc 0 R,
          m * δ^2 ≤ (1 + δ^2 * t) * (Endpoint.segment p B C x t)^2 ∧
          ∃ s ∈ Icc t (t + 2 * p.T), m * δ^2 ≤ (1 + δ^2 * t) * ((x s).1 - B)^2

private theorem coord_error {x y : ℝ × ℝ} {ε : ℝ} (B C : ℝ) (close : ‖x - y‖ ≤ ε) :
    |x.1 - B| ≤ |y.1 - B| + ε ∧ |x.2 - C| ≤ |y.2 - C| + ε := by
  have cmp (u v z : ℝ) (e : ‖u - v‖ ≤ ε) : |u - z| ≤ |v - z| + ε := by
    have h := norm_sub_norm_le (u - z) (v - z)
    rw [sub_sub_sub_cancel_right] at h
    rw [← Real.norm_eq_abs, ← Real.norm_eq_abs]
    exact sub_le_iff_le_add'.mp (h.trans e)
  exact ⟨cmp _ _ _ ((norm_fst_le _).trans close), cmp _ _ _ ((norm_snd_le _).trans close)⟩

/-- An error of at most 2ε in either amplitude costs at most half
the lower bound, uniformly over all weights up to the last time. -/
private theorem transfer_lower {m δ t ε X Y : ℝ} (ht : 0 ≤ t) (hx : 0 ≤ X)
    (lower : m * δ^2 ≤ (1 + δ^2 * t) * X^2)
    (close : X ≤ Y + 2 * ε)
    (small : 48 * (1 + δ^2 * t) * ε^2 ≤ m * δ^2) :
    m / 2 * δ^2 ≤ (1 + δ^2 * t) * Y^2 := by
  have quad : X^2 ≤ 3/2 * Y^2 + 12 * ε^2 := by
    linarith only [pow_le_pow_left₀ hx close 2, sq_nonneg (Y - 4*ε)]
  have hw : 0 ≤ 1 + δ^2 * t := by positivity
  linarith only [lower, small, mul_le_mul_of_nonneg_left quad hw]

theorem finite_matched {p : Params} {B C : ℝ} (h : Valid p) (hγ : 1 < p.γ)
    (a : Approximation p) (w : Optimal p B C) : FiniteMatched p B C := by
  obtain ⟨m, d, hm, hd, hd₁, choose⟩ := w.lower
  refine ⟨m / 2, d, half_pos hm, hd, hd₁, ?_⟩
  intro δ hδ
  obtain ⟨g, i, μ, x, hist, near, law, _, sol, hits⟩ := choose δ hδ
  refine ⟨g, i, hist, near, ?_⟩
  intro R hR
  have hT := h.hT
  have hδ' := hδ.1
  let ε := Real.sqrt (m * δ^2 / (48 * (1 + δ^2 * R)))
  have den : 0 < 48 * (1 + δ^2 * R) := by positivity
  have hε : 0 < ε := Real.sqrt_pos.mpr (by positivity)
  have budget : 48 * (1 + δ^2 * R) * ε^2 = m * δ^2 := by
    unfold ε
    rw [Real.sq_sqrt (by positivity), mul_div_cancel₀ _ den.ne']
  obtain ⟨ν, y, test, approx, close⟩ := a.library _ _ _ _ hist law sol (R + 2*p.T) ε
    (by positivity) hε
  refine ⟨ν, y, test, approx, ?_⟩
  intro t ht
  have small : 48 * (1 + δ^2 * t) * ε^2 ≤ m * δ^2 := by
    refine le_trans ?_ budget.le
    gcongr
    exact ht.2
  obtain ⟨lower, s, hs, hit⟩ := hits t ht.1
  constructor
  · obtain ⟨⟨u, hu, eq⟩, _, hx⟩ := segment_max (B := B) (C := C) h
      (observation h hγ hist law sol) t ht.1
    have past := (segment_max (B := B) (C := C) h
      (observation h hγ hist test.law approx) t ht.1).2.1
    have bound := past (u - t) ⟨by linarith only [hu.1], sub_nonpos.mpr hu.2⟩
    simp only [sub_add_cancel] at bound
    have hu' : u ∈ Icc (-p.T) (R + 2 * p.T) :=
      ⟨by linarith only [hu.1, ht.1], by linarith only [hu.2, ht.2, hT]⟩
    obtain ⟨hg, hi⟩ := coord_error B C (close u hu')
    refine transfer_lower ht.1 hx lower ?_ small
    rw [eq]
    linarith only [hg, hi, bound]
  · refine ⟨s, hs, ?_⟩
    have hs' : s ∈ Icc (-p.T) (R + 2 * p.T) :=
      ⟨(neg_nonpos.mpr hT.le).trans (ht.1.trans hs.1), hs.2.trans (add_le_add_left ht.2 _)⟩
    rw [← sq_abs ((x s).1 - B)] at hit
    rw [← sq_abs ((y s).1 - B)]
    refine transfer_lower ht.1 (abs_nonneg _) hit ?_ small
    linarith only [(coord_error B C (close s hs')).1, hε]

end SDM.AnalyticDelay
end
end

-- AnShadow
section
/-! ## Arbitrarily long trains of oscillations under analytic point delays -/

noncomputable section
open Set SDM.Switching SDM.AEModel SDM.Oscillation
namespace SDM.AnalyticDelay

/-- Fix the period, history and phase before specifying the number of
cycles. The analytic law may depend on that number. -/
def FiniteCycles (p : Params) (B C L : ℝ) : Prop :=
  ∀ ε η : ℝ, 0 < ε → 0 < η → ∃ d > (0 : ℝ), ∀ z ∈ Ioo (0 : ℝ) d,
    ∃ P : ℝ, ∃ g i : ℝ → ℝ, ∃ s : ℝ,
      0 < P ∧ |P-L| < η ∧ s ∈ Ioo 0 P ∧ History p g i ∧
      ∀ n : ℕ, 1 ≤ n → ∃ μ x, Library p μ ∧ Solution p g i μ x ∧
        (∀ t ∈ Icc (-p.T) (n*P), |(x t).1-B| + |(x t).2-C| < ε) ∧
        ∀ k : ℕ, k < n →
          B*(1+z/2) ≤ (x (k*P)).1 ∧ (x (s+k*P)).1 ≤ B*(1-z/2)

/-- Approximate the periodic orbit once on the entire requested time
interval. The tolerance simultaneously preserves the neighborhood and
at least half of the signed glucose displacement at both sample phases. -/
theorem finite_cycles {p : Params} {B C L : ℝ} (eq : Equilibrium p B C)
    (a : Approximation p) (cy : Cycles p B C L) : FiniteCycles p B C L := by
  intro ε η he hη
  obtain ⟨d, hd, pick⟩ := cy (ε/2) η (half_pos he) hη
  refine ⟨d, hd, ?_⟩
  intro z hz
  obtain ⟨P, x, τ, close, orbit, _⟩ := pick z hz
  obtain ⟨hp, span, _, _, _, law, per, hist, sol, small, high, ⟨s, hs, low⟩, _⟩ := orbit
  refine ⟨P, _, _, s, hp, close, hs, hist, ?_⟩
  intro n hn
  have hn' : 0 < (n : ℝ) := Nat.cast_pos.mpr hn
  let δ := min (ε/8) (B*z/2)
  have hd' : 0 < δ := lt_min (by positivity) (half_pos (mul_pos eq.hB hz.1))
  obtain ⟨μ, y, test, actual, err⟩ := a.library _ _ _ x hist law sol (n*P) δ (mul_pos hn' hp) hd'
  have approx (t : ℝ) (ht : t ∈ Icc (-p.T) (n*P)) :
      |(y t).1 - (x t).1| ≤ δ ∧ |(y t).2 - (x t).2| ≤ δ := by
    have estimate := err t ht
    rwa [norm_sub_rev, Prod.norm_def, Prod.fst_sub, Prod.snd_sub, Real.norm_eq_abs,
      Real.norm_eq_abs, max_le_iff] at estimate
  refine ⟨μ, y, test, actual, ?_, ?_⟩
  · intro t ht
    obtain ⟨eg, ei⟩ := approx t ht
    linarith only [(small t).2.2.1, eg, ei, show δ ≤ ε/8 from min_le_left _ _, he,
      abs_sub_le (y t).1 (x t).1 B, abs_sub_le (y t).2 (x t).2 C]
  intro k hk
  have endTime := mul_le_mul_of_nonneg_right
    (show (k : ℝ) + 1 ≤ n by exact_mod_cast hk) hp.le
  rw [add_mul, one_mul] at endTime
  have startTime : -p.T ≤ (k : ℝ)*P :=
    (show -p.T ≤ 0 by linarith only [hp, span]).trans (by positivity)
  have first := (approx (k*P) ⟨startTime, (le_add_of_nonneg_right hp.le).trans endTime⟩).1
  have second := (approx (s+k*P) ⟨startTime.trans (le_add_of_nonneg_left hs.1.le),
    by linarith only [hs.2, endTime]⟩).1
  rw [per.nat_mul_eq k, high] at first
  rw [per.nat_mul k s, low] at second
  have tol : δ ≤ B*z/2 := min_le_right _ _
  constructor
  · linarith only [(abs_le.mp first).1, tol]
  · linarith only [(abs_le.mp second).2, tol]

end SDM.AnalyticDelay
end
end

-- AnTransient
section
/-! ## Uniform return time for analytic point delays -/

noncomputable section
open Set SDM.Switching SDM.AEModel SDM.AEStability
namespace SDM.AnalyticDelay

/-- A common initial ball and a common settling time for every analytic
test law, irrespective of its period. -/
def UniformReturn (p : Params) (B C : ℝ) : Prop :=
  ∃ δ : ℝ, 0 < δ ∧ ∀ ε : ℝ, 0 < ε → ∃ T : ℝ, 0 ≤ T ∧
    ∀ g i μ x, History p g i → Library p μ → Solution p g i μ x →
      Near p B C g i δ → ∀ t : ℝ, T ≤ t → |(x t).1-B| < ε

/-- Choose the amplitude before the proposed settling time. A sufficiently
long train of oscillations then has a glucose peak after that time. -/
theorem no_uniform {p : Params} {B C L : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    (cy : FiniteCycles p B C L) : ¬ UniformReturn p B C := by
  rintro ⟨δ, hδ, settle⟩
  obtain ⟨d, hd, pick⟩ := cy δ p.T hδ h.hT
  obtain ⟨z, hz, hzd⟩ := exists_between hd
  obtain ⟨P, g, i, _, hp, _, _, hist, trains⟩ := pick z ⟨hz, hzd⟩
  have amplitude := mul_pos eq.hB hz
  obtain ⟨T, _, after⟩ := settle (B*z/4) (by positivity)
  obtain ⟨k, hk⟩ := exists_nat_gt (T/P)
  obtain ⟨μ, x, test, sol, close, peaks⟩ := trains (k+1) (Nat.succ_pos k)
  have length : 0 < ((k+1 : ℕ) : ℝ)*P := mul_pos (Nat.cast_pos.mpr (Nat.succ_pos k)) hp
  have near : Near p B C g i δ := by
    intro t ht
    have small := close t ⟨ht.1, ht.2.trans length.le⟩
    simpa only [sol.history t ht] using small.le
  have bound := after g i μ x hist test sol near (k*P) ((div_lt_iff₀ hp).mp hk).le
  linarith only [(abs_lt.mp bound).2, (peaks k (Nat.lt_succ_self k)).1, amplitude]

end SDM.AnalyticDelay
end
end

-- AnReturn
section
/-!
# Uniform return below and at the critical window

Use the unit initial ball in both cases. For exponential decay, a
linear lower bound for the exponential suffices. At the critical
window the squared segment estimate gives a return time of M / ε².
-/

noncomputable section
open Set Real SDM.AEModel SDM.AEStability SDM.Shooting SDM.Endpoint
namespace SDM.AnalyticDelay

theorem return_of_estimate {p : Params} {B C : ℝ} (h : Valid p) (hγ : 1 < p.γ)
    (bound : GlobalSegments p B C ∨ Optimal p B C) : UniformReturn p B C := by
  refine ⟨1, one_pos, ?_⟩
  intro ε he
  rcases bound with exponential | critical
  · obtain ⟨D, ρ, hD, hρ, cap⟩ := exponential
    have hT : 0 ≤ D / (ρ * ε) := div_nonneg (zero_le_one.trans hD) (mul_pos hρ he).le
    refine ⟨_, hT, ?_⟩
    rintro g i μ x hist ⟨_, _, test⟩ sol near t ht
    have est := cap g i μ x hist test.1 sol 1 zero_le_one near t (hT.trans ht)
      t ⟨sub_le_self _ h.hT.le, le_rfl⟩
    refine ((le_add_of_nonneg_right (abs_nonneg _)).trans est).trans_lt ?_
    rw [neg_mul, exp_neg, ← div_eq_mul_inv, div_lt_iff₀ (exp_pos _)]
    linarith only [he, (div_le_iff₀ (mul_pos hρ he)).mp ht,
      mul_le_mul_of_nonneg_left (add_one_le_exp (ρ * t)) he.le]
  · obtain ⟨M, _, hM, _, cap⟩ := critical.upper
    have hT : 0 ≤ M / ε^2 := by positivity
    refine ⟨_, hT, ?_⟩
    rintro g i μ x hist ⟨_, _, test⟩ sol near t ht
    have ht' := hT.trans ht
    have est := (cap g i μ x hist test.1 sol 1 zero_le_one near t ht').2 le_rfl
    have ac := observation h hγ hist test.1 sol
    have now := (segment_max (B := B) (C := C) h ac t ht').2.1 0
      ⟨neg_nonpos.mpr h.hT.le, le_rfl⟩
    simp only [zero_add] at now
    refine ((le_add_of_nonneg_right (abs_nonneg _)).trans now).trans_lt ?_
    by_contra! large
    have sq := pow_le_pow_left₀ he.le large 2
    linarith only [est, pow_pos he 2, (div_le_iff₀ (pow_pos he 2)).mp ht,
      mul_le_mul_of_nonneg_left sq (add_nonneg zero_le_one ht')]

end SDM.AnalyticDelay
end
end

-- AnFinal
section
/-! ## A countable family with sharp stability and return thresholds -/
noncomputable section
open Set Real Filter MeasureTheory SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Oscillation
namespace SDM.AnalyticDelay

/-- A general result, independent of the fitted values. -/
structure Reduction (p : Params) : Prop where
  exact_point : Realization p
  analytic : Approximation p
  countable : Set.Countable {μ | Library p μ}
  classical : ∀ g i μ x, Library p μ → Solution p g i μ x → BothDerivatives p μ x
  stable : ∀ B C, TestLyapunov p B C ↔ Lyapunov p B C
  global_bound : ∀ B C, TestGlobal p B C ↔ GlobalSegments p B C
  local_bound : ∀ B C, TestLocal p B C ↔ LocalSegments p B C

theorem reduction {p : Params} (h : Valid p) (hγ : 1 < p.γ) : Reduction p := by
  have a := approximation h hγ
  refine ⟨realization h hγ, a, countable_library p, ?_, fun _ _ => lyapunov_iff h a,
    fun _ _ => global_iff h a, fun _ _ => local_iff h a⟩
  rintro _ _ _ _ ⟨_, _, law⟩ sol
  exact classical_of_test h law sol

/-- Only integer half-periods and rational polynomial coefficients are
used on the left of each equivalence. The critical time is the same as
for all measurable distributed laws in the preceding papers. -/
structure Tests (p : Params) (B C b τ L : ℝ) : Prop where
  sharp : ExactWindow p B C b τ
  reduction : ∀ K : ℝ, 0 < K → Reduction (withWindow p K)
  stable : ∀ K : ℝ, 0 < K → (TestLyapunov (withWindow p K) B C ↔ K ≤ τ)
  global_bound : ∀ K : ℝ, 0 < K → (TestGlobal (withWindow p K) B C ↔ K < τ)
  local_bound : ∀ K : ℝ, 0 < K → (TestLocal (withWindow p K) B C ↔ K < τ)
  uniform : ∀ K : ℝ, 0 < K → (UniformReturn (withWindow p K) B C ↔ K ≤ τ)
  trains : ∀ K : ℝ, 0 < K → (FiniteCycles (withWindow p K) B C L ↔ τ < K)
  upper : Envelopes (withWindow p τ) B C
  lower : FiniteMatched (withWindow p τ) B C

variable {p : Params} {B C τ b L lo hi c d : ℝ}

theorem tests (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (w : PeriodicThreshold p B C b τ L) (opt : Optimal (withWindow p τ) B C) :
    Tests p B C b τ L := by
  have rd (K : ℝ) (hk : 0 < K) := reduction (valid_window h hk) hγ
  have returns (K : ℝ) (hk : 0 < K) (le : K ≤ τ) :
      UniformReturn (withWindow p K) B C := by
    apply return_of_estimate (valid_window h hk) hγ
    rcases le.eq_or_lt with h' | lt
    · exact Or.inr (h'.symm ▸ opt)
    · exact Or.inl ((w.global_iff K hk).mpr lt)
  have trains (K : ℝ) (hk : 0 < K) (gt : τ < K) :=
    finite_cycles (eq_window eq K) (rd K hk).analytic ((w.cycles_iff K hk).mpr gt)
  have excl (K : ℝ) (hk : 0 < K) :=
    no_uniform (L := L) (valid_window h hk) (eq_window eq K)
  exact ⟨w.toExactWindow, rd,
    fun K hk => ((rd K hk).stable B C).trans (w.stable_iff K hk),
    fun K hk => ((rd K hk).global_bound B C).trans (w.global_iff K hk),
    fun K hk => ((rd K hk).local_bound B C).trans (w.local_iff K hk),
    fun K hk => ⟨fun r => le_of_not_gt fun gt => excl K hk (trains K hk gt) r, returns K hk⟩,
    fun K hk => ⟨fun tr => lt_of_not_ge fun le => excl K hk tr (returns K hk le), trains K hk⟩,
    opt.upper, finite_matched (valid_window h w.pos) hγ (rd τ w.pos).analytic opt⟩

def Classification (p : Params) (lo hi b c d : ℝ) : Prop :=
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C → ∃ τ ∈ Ioo lo hi,
    ∃ L ∈ Ioo c d, Tests p B C (b*p.c) τ L

theorem classify (h : Valid p) (hγ : 1 < p.γ)
    (rates : CriticalRate p lo hi b) (period : PeriodTest p lo hi b c d) :
    Classification p lo hi b c d := by
  refine ⟨rates.1, ?_⟩
  intro B C eq
  obtain ⟨τ, mem, w, opt⟩ := rates.2 B C eq
  obtain ⟨u, _, θ, _, _, range, osc⟩ := period.2 B C eq
  have same := w.unique u osc.pos.le osc.unit
  subst u
  exact ⟨τ, mem, _, range, tests h hγ eq osc opt⟩

/-- Critical maximum lags and spacings between prescribed high readings,
in minutes. The latter need not be periods of the analytic solutions. -/
theorem analytic_windows :
    Classification fit7 63.311624355931 63.311624355932 24 174.33000751015194 174.33000751015434 ∧
    Classification fit27 224.613093940801 224.613093940802 88 624.46963335698370 624.46963335698610 :=
  ⟨classify valid7 (by norm_num [fit7]) optimal_critical_rates.1 periodic_windows.1,
   classify valid27 (by norm_num [fit27]) optimal_critical_rates.2 periodic_windows.2⟩

end SDM.AnalyticDelay
end
end
```

</details>
