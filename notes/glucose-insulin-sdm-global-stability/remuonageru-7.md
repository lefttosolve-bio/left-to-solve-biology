# Small periodic glucose–insulin oscillations above the sharp window for time-varying delays

## Question and result

If arbitrarily small perturbations can leave a neighborhood of equilibrium, must some solutions fail to return in the long run? For each of two fitted glucose–insulin systems the answer is yes, as soon as the maximum allowed lag exceeds the sharp window $K_*$ of [PR 1377](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1377).

For every $K>K_*$, **a periodic moving point delay can sustain a nonconstant positive periodic solution arbitrarily close to equilibrium**. We can prescribe the relative glucose amplitude throughout a sufficiently small interval. The oscillations have fundamental periods approaching a definite limit as the amplitude shrinks.

| Subject | Critical maximum lag $K_*$ (min) | Limiting period $P_*$ (min) |
| --- | --- | --- |
| 7 | $(63.311624355931, 63.311624355932)$ | $(174.33000751015194, 174.33000751015434)$ |
| 27 | $(224.613093940801, 224.613093940802)$ | $(624.46963335698370, 624.46963335698610)$ |

These are strict mathematical enclosures for the decimal fits. The precision of the measurements is a separate matter.

## Model and quantifiers

Use the [LTS coefficients](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) from [Li and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/), changing only the observation rule. Write $(B,C)$ for the basal equilibrium and $f(v)=v^\gamma/(\alpha^\gamma+v^\gamma)$. The broader class in [PR 1372](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1372) averages secretion over a measurable probability distribution of lags in $[0,K]$. The examples use a point mass at a measurable lag $\tau(t)$, so the equations are

$$
G'=b-eG-aGI,\qquad I'=d\,f(G(t-\tau(t)))-cI.
$$

Fix any $K>K_*$, error tolerance $\varepsilon>0$ and period tolerance $\eta>0$. There is a $z_0>0$ such that for **every** $0<z<z_0$ one can choose a lag and solution with the following properties.

* The lag takes values in $[0,K]$. It and the concentrations have a common period $P$ with $|P-P_*|<\eta$.
* Both concentrations are positive and absolutely continuous on each compact real interval. The equations hold almost everywhere on the entire real line. In particular, the initial history is itself part of the periodic trajectory.
* At all times, $|G-B|+|I-C|<\varepsilon$. Glucose has maximum $B(1+z)$ at time zero and minimum $B(1-z)$ within one period. For every $0<t<P$, $G(t)<G(0)$. Consequently $P$ is the least positive period of glucose and of the concentration pair.

At and below $K_*$, all positive continuous histories converge under every law in the broader class. Every periodic solution must therefore equal the equilibrium. Above $K_*$ even glucose convergence from a common neighborhood fails for the class of periodic point delays.

## Construction

Use scaled time $u=ct$. Start at relative glucose displacement $x=G/B-1$ with zero glucose velocity. For a duration $H$ observe the starting glucose, letting the lag grow from zero. Then keep the lag fixed at $H$ in scaled units. The observation now moves along the first part of the trajectory. Normalize the relative displacement by dividing by $-x$, so the starting value is $-1$.

The normalized slide extends continuously through $x=0$ by a divided difference of the feedback. Its maximum over a fixed compact time interval varies continuously with $(x,H)$. At zero amplitude the maximum increases strictly with $H$ and equals one at $H_*=cK_*$. It is attained at a unique interior time $\theta$.

Choose two nearby holding times on either side of $H_*$ within the allowed window. The strict inequalities for the maximum persist for small signed amplitudes. The intermediate value theorem supplies a holding time giving maximum exactly one. Compactness confines every maximizing time to a neighborhood of $\theta$, so the derivative there vanishes. The glucose displacement is now $-x$. Stationarity fixes the insulin concentration too.

Repeat from the opposite displacement. This closes both coordinates. Repeating the two observation schedules prescribes a periodic lag independently of subsequent measurements. Uniqueness on each portion identifies the observed solution with the constructed arcs. Strict monotonicity between the turning points excludes shorter periods. The two holding times can be made as close as desired to $H_*$ and both slide durations to $\theta$, giving $P_*=2(H_*+\theta)/c$. Interval bounds on the linear slide velocity certify the brackets in the table.

## Limitations and credit

The lag may jump and may depend on the amplitude and tolerances. We prove existence and nonconvergence. Orbital stability remains open here. This result does not give a constant-delay periodic orbit or address the direction of a fixed-lag Hopf branch studied in [PR 1233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1233).

This standalone note for human review follows [desk question 21791](https://lefttosolve.com/api/desk/board?problem=glucose-insulin-sdm-global-stability&since=21790). It uses the stationary returns in [PR 1378](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1378), the critical profiles of PR 1377 and the earlier observation framework. The underlying comparisons draw on joshbuva, soda-hyun and [drdedge](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1240).

## Reproduction

Use a fresh [biology checkout at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with Lean 4.33.1 and its pinned Mathlib (`0df444a3`). Run `lake exe cache get`. Save this note as `periodic.md` at the repository root and run the commands below.

```bash
set -eu
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/17127ac354dbd2a963f1921864b81aebff2ac2c3/notes/glucose-insulin-sdm-global-stability/remuonageru-1.md' -o distributed.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/5dff80d4982521e26b60204270bef49804621abb/notes/glucose-insulin-sdm-global-stability/remuonageru-2.md' -o switching.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/4b8b85f315fe4dfd7d920f64472fd4cefb7660e1/notes/glucose-insulin-sdm-global-stability/remuonageru-3.md' -o measurable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/1c5c5cf33974074d46cdb5ebcd11fdfd57eb9505/notes/glucose-insulin-sdm-global-stability/remuonageru-4.md' -o stable.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/cc789ed5f7d7f9e5385d57031664f397ab98cd44/notes/glucose-insulin-sdm-global-stability/remuonageru-5.md' -o window.md
curl -fsSL 'https://raw.githubusercontent.com/remuonageru/left-to-solve-biology/6af84ee391cfdff6fba57601921e7eeff0e5ffe0/notes/glucose-insulin-sdm-global-stability/remuonageru-6.md' -o endpoint.md
for f in distributed:DistributedSDM switching:SwitchingSDM measurable:MeasurableSDM stable:StableSDM window:WindowSDM endpoint:EndpointSDM periodic:PeriodicSDM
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
HASHES
printf 'import PeriodicSDM\n#print axioms SDM.Oscillation.periodic_windows\n' > Audit.lean
lake env bash -ec '
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM EndpointSDM PeriodicSDM
  do
    lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$m.olean" "$m.lean"
  done
  lean -DwarningAsError=true Audit.lean
  for m in DistributedSDM SwitchingSDM MeasurableSDM StableSDM WindowSDM EndpointSDM PeriodicSDM
  do
    leanchecker -v "$m"
  done
'
```

Read `SDM.Oscillation.PeriodTest`, `PeriodicThreshold`, `Cycles`, `Orbit` and `Whole` for the quantifiers. The main theorem is `SDM.Oscillation.periodic_windows`. The least-period deduction is `Orbit.fundamental`. Strict compilation and sequential LeanChecker replay passed locally with only `propext`, `Classical.choice` and `Quot.sound`. Allow several minutes for the interval arithmetic in the dependencies.

<details>
<summary>Lean proof of periodic solutions and the attraction threshold</summary>

```lean
import EndpointSDM

-- CycleDef
section
/-! ## Two stationary returns under periodic observation -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

/-- A normalized hold and slide taking x to its opposite, with
the glucose coordinate staying between the two endpoint values. -/
def Swing (p T t x : ℝ) (J : ℝ → ℝ) : Prop :=
  t ∈ Ioc 0 T ∧ ∃ A V S W,
    ProfileHold p T x (source J x) A V ∧
    ProfileSlide p T x t (source J x) A V S W ∧
    ProfileFlow.speed p x S W t = 0 ∧ S t = 1 ∧
    (∀ r ∈ Icc 0 T, |A r| ≤ 1) ∧ (∀ r ∈ Icc 0 t, |S r| ≤ 1)

/-- In scaled time, read the initial time of this block and then
slide at unit speed. Endpoints can be reset without affecting the ODE. -/
def Reads (p : Params) (μ : ℝ → Measure ℝ) (a T t : ℝ) : Prop :=
  (∀ r ∈ Ioo 0 T, μ ((a+r)/p.c) = Measure.dirac (((a+r)/p.c) - a/p.c)) ∧
  (∀ r ∈ Ioo 0 t, μ ((a+T+r)/p.c) = Measure.dirac (((a+T+r)/p.c) - (a+r)/p.c))

def liveG (p : Params) (B : ℝ) (x : ℝ → ℝ × ℝ) (a r : ℝ) :=
  relG p B (fun s => (x s).1) (a+r)
def liveZ (p : Params) (C : ℝ) (x : ℝ → ℝ × ℝ) (a r : ℝ) :=
  relZ p C (fun s => (x s).2) (a+r)

/-- The two arcs traced out in one block by an actual solution. -/
def Live (p : Params) (B C : ℝ) (x : ℝ → ℝ × ℝ) (a T t : ℝ) : Prop :=
  NBlock (damp p B) T t (state p B C x a).1 (state p B C x a).2 (signal p B)
    (liveG p B x a) (liveZ p C x a) (liveG p B x (a+T)) (liveZ p C x (a+T))

def cycleTime (T t U u : ℝ) := T+t+(U+u)

end SDM.Oscillation
end
end

-- CycleFamily
section
/-!
# A slide continuous in amplitude, hold duration and phase

Use the divided difference of the signal to include zero amplitude.
The initial filter denominator is bounded away from zero outside the
amplitude range of interest. At the join, evaluate the hold at the
duration specified by the second parameter.
-/

noncomputable section
open Set Filter Function SDM.Excursion SDM.Shooting
namespace SDM.Oscillation

variable {p l b : ℝ} {J : ℝ → ℝ}

private theorem regular_source (cj : Continuous J) (root : J 0 = 0) (dj : HasDerivAt J l 0) :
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
    rw [← sub_smul_dslope_of_zero root (-x * v), sub_zero, smul_eq_mul]
    ring

/-- A single arc with initial coordinates depending on both parameters. -/
private theorem arc_family (p : ℝ) {F : ℝ × ℝ → ℝ → ℝ} {u v : ℝ × ℝ → ℝ}
    (cF : Continuous F.uncurry) (cu : Continuous u) (cv : Continuous v) :
    ∃ y w : ℝ × ℝ → ℝ → ℝ, Continuous y.uncurry ∧ Continuous w.uncurry ∧
      ∀ q, ProfileSolution p q.1 (F q) (y q) (w q) ∧ y q 0 = u q ∧ w q 0 = v q := by
  let w (q : ℝ × ℝ) := ProfileSolution.filterPath (F q) (v q)
  have cw : Continuous w.uncurry :=
    ProfileSolution.solve_continuous (k := fun _ _ => 1) continuous_const cF cv
  let y (q : ℝ × ℝ) := ProfileSolution.statePath p q.1 (w q) (u q)
  have cy : Continuous y.uncurry :=
    ProfileSolution.solve_continuous (k := fun q t => p + q.1 * w q t)
      (continuous_const.add (continuous_fst.fst.mul cw)) cw cu
  exact ⟨y, w, cy, cw, fun q => ⟨ProfileSolution.paths p q.1 (u q) (v q) (cF.uncurry_left q),
    ProfileSolution.solve_zero _ _ _, ProfileSolution.solve_zero _ _ _⟩⟩

/-- A continuous slide on the entire parameter space. Its central slice
is the linear shooting solution, and the small nonzero slices solve
the nonlinear equations. -/
theorem slide_family (rates : Rates p l) (hb : 0 < b) (cj : Continuous J)
    (root : J 0 = 0) (dj : HasDerivAt J l 0) :
    ∃ S : ℝ × ℝ → ℝ → ℝ, Continuous S.uncurry ∧
      (∀ T : ℝ, b ≤ T → EqOn (S (0, T)) (slideX p l T) (Icc 0 b)) ∧
      ∀ x T : ℝ, x ≠ 0 → |x| < 1/2 → b < T → ∃ A V W : ℝ → ℝ,
        ProfileHold p T x (source J x) A V ∧
        ProfileSlide p T x b (source J x) A V (S (x, T)) W := by
  obtain ⟨R, cR, r0, re⟩ := regular_source cj root dj
  let init (q : ℝ × ℝ) := -p / max (1 + q.1) (1/2)
  have ci : Continuous init := continuous_const.div
    ((continuous_const.add continuous_fst).max continuous_const)
    (fun _ => (lt_of_lt_of_le (by norm_num : (0 : ℝ) < 1/2) (le_max_right _ _)).ne')
  obtain ⟨A, V, cA, cV, hold⟩ := arc_family p
    (F := fun q _ => R q.1 (-1)) (u := fun _ => -1) (v := init)
    (cR.comp₂ continuous_fst.fst continuous_const) continuous_const ci
  obtain ⟨S, W, cS, _, slide⟩ := arc_family p
    (F := fun q t => R q.1 (A q t)) (u := fun q => A q q.2) (v := fun q => V q q.2)
    (cR.comp₂ continuous_fst.fst cA) (cA.comp₂ continuous_id continuous_snd)
    (cV.comp₂ continuous_id continuous_snd)
  have ha (x T : ℝ) (hx : |x| < 1/2) : ProfileHold p T x (R x) (A (x, T)) (V (x, T)) := by
    obtain ⟨sol, hA, hV⟩ := hold (x, T)
    have hl : 1/2 ≤ 1 + x := by linarith only [(abs_lt.mp hx).1]
    exact ⟨sol.flow T, hA, by simpa only [init, max_eq_left hl] using hV⟩
  have hs (x T : ℝ) :
      ProfileSlide p T x b (R x) (A (x, T)) (V (x, T)) (S (x, T)) (W (x, T)) := by
    obtain ⟨sol, hS, hW⟩ := slide (x, T)
    exact ⟨sol.flow b, hS, hW⟩
  refine ⟨S, cS, ?_, ?_⟩
  · intro T hT
    exact ((ha 0 T (by norm_num)).agree_arcs (hs 0 T) (ProfileHold.linear rates T)
      (ProfileSlide.linear rates T b) ⟨hb.le, hT⟩ r0).2.2.1
  · intro x T hne hx _
    rw [← re x hne]
    exact ⟨_, _, _, ha x T hx, hs x T⟩

end SDM.Oscillation
end
end

-- CycleLocalize
section
/-! ## Localizing unit-height hits near the critical peak -/

open Set
namespace SDM.Oscillation

/-- On the compact set of excluded times the reference profile is
strictly below one. This remains true for all nearby parameter pairs. -/
theorem localize_hits {S : ℝ × ℝ → ℝ → ℝ} {H b θ : ℝ}
    (cs : Continuous S.uncurry) (ht : θ ∈ Ioo 0 b)
    (strict : ∀ t ∈ Icc 0 b, t ≠ θ → S (0,H) t < 1) {ε : ℝ} (he : 0 < ε) :
    ∃ d : ℝ, 0 < d ∧ ∀ x T t : ℝ, |x| < d → |T-H| < d → t ∈ Icc 0 b →
      S (x,T) t = 1 → t ∈ Ioo 0 b ∧ |t-θ| < ε := by
  let U := Ioo 0 b ∩ Metric.ball θ ε
  have hU : IsOpen U := isOpen_Ioo.inter Metric.isOpen_ball
  have hθ : θ ∈ U := ⟨ht, Metric.mem_ball_self he⟩
  have sub : {(0,H)} ×ˢ (Icc 0 b \ U) ⊆ S.uncurry ⁻¹' Iio 1 := by
    rintro ⟨z, t⟩ ⟨(rfl : z = (0,H)), htb, out⟩
    exact strict t htb (fun eq => out (eq.symm ▸ hθ))
  obtain ⟨V, W, hv, _, center, cover, bound⟩ := generalized_tube_lemma
    isCompact_singleton (isCompact_Icc.diff hU) (isOpen_Iio.preimage cs) sub
  obtain ⟨d, hd, inside⟩ := Metric.mem_nhds_iff.mp (hv.mem_nhds (singleton_subset_iff.mp center))
  refine ⟨d, hd, ?_⟩
  intro x T t hx hT htb hit
  have near : (x,T) ∈ V := inside (by
    rw [Metric.mem_ball, Prod.dist_eq, Real.dist_eq, Real.dist_eq, sub_zero]
    exact max_lt hx hT)
  rw [← Real.dist_eq]
  change t ∈ U
  by_contra out
  have low : S (x,T) t < 1 := bound (mk_mem_prod near (cover ⟨htb, out⟩))
  exact low.ne hit

end SDM.Oscillation
end

-- CycleMax
section
/-!
# A swing from an interior maximum

At a unit maximum the slide has zero velocity. The increasing hold
makes the slide input nonincreasing, so the slide rises from the join
up to the maximum. Both pieces consequently stay within [−1, 1].
-/

noncomputable section
open Set SDM.Excursion
namespace SDM.Oscillation

theorem swing_of_max {p T t x b : ℝ} {J A V S W : ℝ → ℝ} (hp : 0 < p) (cj : Continuous J)
    (mono : Monotone J) (root : J 0 = 0) (hn : x ≠ 0) (hx : |x| < 1/2) (hb : b < T)
    (hand : ProfileHold p T x (source J x) A V)
    (slide : ProfileSlide p T x b (source J x) A V S W)
    (ht : t ∈ Ioo 0 b) (eq : S t = 1) (upper : ∀ r ∈ Icc 0 b, S r ≤ 1) :
    Swing p T t x J := by
  have hmax : IsMaxOn S (Icc 0 b) t := fun r hr => (upper r hr).trans_eq eq.symm
  have hz : ProfileFlow.speed p x S W t = 0 :=
    (hmax.isLocalMax (Icc_mem_nhds ht.1 ht.2)).hasDerivAt_eq_zero (slide.dy t ht)
  have htT := ht.2.trans hb
  have hT := ht.1.trans htT
  have input := ProfileInput.of_source hp hT (by linarith only [(abs_lt.mp hx).1]) hn cj mono root
  have inc := (hand.increasing input).monotoneOn
  have anti : AntitoneOn (fun r => source J x (A r)) (Icc 0 b) := by
    have sub : Icc 0 b ⊆ Icc 0 T := Icc_subset_Icc le_rfl hb.le
    exact fun _ hr _ hs hrs => input.anti (inc (sub hr) (sub hs) hrs)
  have hpos : 0 < 1 - x * S 0 := by
    rw [slide.start]
    exact hand.positive hp (hand.initial_pos input) (right_mem_Icc.mpr hT.le)
  have hvel : 0 < ProfileFlow.speed p x S W 0 := by
    rw [ProfileFlow.speed, slide.start, slide.initial]
    exact hand.rise input (t := T) ⟨hT, le_rfl⟩
  have rise := (slide.peak_shape hp hpos anti le_rfl hvel ⟨ht.1, ht.2.le⟩ hz).1.monotoneOn
  have closed : Icc 0 t ⊆ Icc 0 b := Icc_subset_Icc le_rfl ht.2.le
  have inside : Ioo 0 t ⊆ Ioo 0 b := Ioo_subset_Ioo le_rfl ht.2.le
  have part : ProfileSlide p T x t (source J x) A V S W :=
    ⟨⟨slide.cy.mono closed, slide.cw.mono closed, fun r hr => slide.dy r (inside hr),
      fun r hr => slide.dw r (inside hr)⟩, slide.start, slide.initial⟩
  have floor (r : ℝ) (hr : r ∈ Icc 0 T) : -1 ≤ A r :=
    hand.start.symm.trans_le (inc (left_mem_Icc.mpr hT.le) hr hr.1)
  have top : A T ≤ 1 := slide.start.symm.trans_le (upper 0 (left_mem_Icc.mpr (ht.1.trans ht.2).le))
  refine ⟨⟨ht.1, htT.le⟩, A, V, S, W, hand, part, hz, eq, ?_, ?_⟩
  · intro r hr
    exact abs_le.mpr ⟨floor r hr, (inc hr (right_mem_Icc.mpr hT.le) hr.2).trans top⟩
  · intro r hr
    have join : -1 ≤ S 0 := (floor T (right_mem_Icc.mpr hT.le)).trans_eq slide.start.symm
    exact abs_le.mpr ⟨join.trans (rise (left_mem_Icc.mpr ht.1.le) hr hr.1), upper r (closed hr)⟩

end SDM.Oscillation
end
end

-- CycleShoot
section
/-! ## Closing a single excursion by varying the observation window -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

variable {p l b H θ : ℝ} {J : ℝ → ℝ}

/-- Strict inequalities at two nearby windows persist by continuity. -/
theorem unit_crossing {f : ℝ × ℝ → ℝ} (cf : Continuous f)
    (hb : b < H) (unit : f (0,H) = 1)
    (rise : StrictMonoOn (fun T => f (0,T)) (Ici b)) {ε : ℝ} (he : 0 < ε) :
    ∃ δ > (0 : ℝ), ∀ x : ℝ, |x| < δ →
      ∃ T : ℝ, b < T ∧ |T-H| < ε ∧ f (x,T) = 1 := by
  obtain ⟨L,hL,hLH⟩ := exists_between (max_lt hb (sub_lt_self H he))
  obtain ⟨U,hHU,hU⟩ := exists_between (lt_add_of_pos_right H he)
  have hbl := (max_lt_iff.mp hL).1
  have lo : f (0,L) < 1 := (rise hbl.le hb.le hLH).trans_eq unit
  have hi : 1 < f (0,U) := unit.symm.trans_lt (rise hb.le (hb.trans hHU).le hHU)
  have left : Continuous (fun x => f (x,L)) := cf.comp (continuous_id.prodMk continuous_const)
  have right : Continuous (fun x => f (x,U)) := cf.comp (continuous_id.prodMk continuous_const)
  have ev : ∀ᶠ x : ℝ in 𝓝 0, f (x,L) < 1 ∧ 1 < f (x,U) :=
    (left.continuousAt.eventually (gt_mem_nhds lo)).and
      (right.continuousAt.eventually (lt_mem_nhds hi))
  obtain ⟨δ,hd,hδ⟩ := Metric.eventually_nhds_iff.mp ev
  refine ⟨δ,hd,?_⟩
  intro x hx
  have side := hδ (show dist x 0 < δ by simpa [Real.dist_eq])
  have cc : Continuous (fun T => f (x,T)) := cf.comp (continuous_const.prodMk continuous_id)
  obtain ⟨T,hT,hit⟩ := intermediate_value_Ioo (hLH.trans hHU).le cc.continuousOn
    (show (1 : ℝ) ∈ Ioo (f (x,L)) (f (x,U)) from side)
  exact ⟨T,hbl.trans hT.1,abs_lt.mpr (by constructor <;>
    linarith only [(max_lt_iff.mp hL).2,hT.1,hT.2,hU]),hit⟩

/-- For every sufficiently small nonzero signed displacement there is
a hold time and a slide time arbitrarily close to the critical pair
which reset the glucose velocity and reverse the displacement. -/
theorem opposite_swing (rates : Rates p l) (cj : Continuous J) (mono : Monotone J)
    (root : J 0 = 0) (dj : HasDerivAt J l 0) (hb : b < H) (ht : θ ∈ Ioo 0 b)
    (flat : velocity p l H θ = 0) (unit : height p l b H = 1)
    {ε : ℝ} (he : 0 < ε) :
    ∃ δ > (0 : ℝ), ∀ x : ℝ, x ≠ 0 → |x| < δ →
      ∃ T t : ℝ, |T-H| < ε ∧ |t-θ| < ε ∧ Swing p T t x J := by
  have bpos := ht.1.trans ht.2
  have pos := bpos.trans hb
  obtain ⟨S,cs,linear,arcs⟩ := slide_family rates bpos cj root dj
  let f (q : ℝ × ℝ) := sSup (S q '' Icc 0 b)
  have cf : Continuous f := isCompact_Icc.continuous_sSup (f := S) cs
  have base (T : ℝ) (hT : b ≤ T) : f (0,T) = height p l b T := by
    unfold f height
    rw [(linear T hT).image_eq]
  have hu := (base H hb.le).trans unit
  have rise : StrictMonoOn (fun T => f (0,T)) (Ici b) := by
    intro T hT U hU lt
    change f (0,T) < f (0,U)
    rw [base T hT,base U hU]
    exact height_strictMono rates bpos.le (bpos.le.trans hT) (bpos.le.trans hU) lt
  have val := (height_at_peak rates pos (Ioo_subset_Icc_self ht) flat).symm.trans unit
  have strict (t : ℝ) (mem : t ∈ Icc 0 b) (ne : t ≠ θ) : S (0,H) t < 1 := by
    rw [linear H hb.le mem,← val]
    rcases ne.lt_or_gt with lt | gt
    · exact peak_rise rates pos flat ⟨mem.1,lt.le⟩ (right_mem_Icc.mpr ht.1.le) lt
    exact peak_fall rates pos ht.1.le flat b (left_mem_Icc.mpr ht.2.le) ⟨gt.le,mem.2⟩ gt
  obtain ⟨d,hd,loc⟩ := localize_hits cs ht strict he
  obtain ⟨δ,hδ,pick⟩ := unit_crossing cf hb hu rise (lt_min hd he)
  refine ⟨min δ (min d (1/2)),lt_min hδ (lt_min hd (by norm_num)),?_⟩
  intro x hn hx
  obtain ⟨hxδ,hxd,hx2⟩ := (show |x| < δ ∧ |x| < d ∧ |x| < 1/2 by
    simpa only [lt_min_iff] using hx)
  obtain ⟨T,hT,hnear,one⟩ := pick x hxδ
  obtain ⟨t,mem,mx,cap⟩ := isCompact_Icc.exists_sSup_image_eq_and_ge (nonempty_Icc.mpr bpos.le)
    (cs.uncurry_left (x,T)).continuousOn
  have eq : S (x,T) t = 1 := mx.symm.trans one
  obtain ⟨mem',close⟩ := loc x T t hxd (lt_min_iff.mp hnear).1 mem eq
  obtain ⟨A,V,W,a,s⟩ := arcs x T hn hx2 hT
  exact ⟨T,t,(lt_min_iff.mp hnear).2,close,swing_of_max rates.hp cj mono root hn hx2
    hT a s mem' eq (fun r hr => (cap r hr).trans_eq eq)⟩

end SDM.Oscillation
end
end

-- CycleLive
section
/-! ## Lifting a pair of prescribed observation rules to the two live arcs

The equations come from the traces of the given solution throughout
the two legs. As in the variable return construction, we use absolute
continuity separately on each leg, allowing jumps at the resets.
-/

noncomputable section
open Set Filter MeasureTheory SDM.Excursion SDM.Shooting SDM.AEModel
open scoped Topology
namespace SDM.Oscillation

/-- On the open leg, continuity of the forcing upgrades the almost
everywhere equation before we change clocks. No derivative at a reset
is needed. -/
private theorem read_deriv {a b c : ℝ} {f F : ℝ → ℝ} (hc : 0 < c) (ha : 0 ≤ a)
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
private theorem read_leg {g i : ℝ → ℝ} {x : ℝ → ℝ × ℝ} {μ : ℝ → Measure ℝ}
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
    refine (((read_deriv hc ha cf sol.acG aeG r hr).div_const B).sub_const 1).congr_deriv ?_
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
    refine (((read_deriv hc ha cf sol.acI aeI r hr).const_sub C).const_mul
      (p.a / p.c)).congr_deriv ?_
    have val : B * (1 + relG p B (fun v => (x v).1) (S r)) = (Y r).1 := by
      rw [relG, add_sub_cancel, mul_div_cancel₀ _ hb.ne']
    rw [signal, val, relZ]
    unfold F X
    field_simp
    linear_combination -p.a * eq.insulin

/-- The hold observes the block start and the slide observes the hold
at the same local time. Both normalized coordinates agree at the join. -/
theorem live_of_reads {a T t : ℝ} {μ : ℝ → Measure ℝ} {g i : ℝ → ℝ} {x : ℝ → ℝ × ℝ}
    (h : Valid p) (eq : Equilibrium p B C) (sol : Solution p g i μ x)
    (ha : 0 ≤ a) (ht : t ∈ Ioc 0 T) (read : Reads p μ a T t) :
    Live p B C x a T t := by
  have hT := ht.1.le.trans ht.2
  have hold := read_leg h eq sol ha (b := T) (S := fun _ => a) continuous_const
    (fun _ _ => ha) read.1
  have slide := read_leg h eq sol (add_nonneg ha hT) (b := t) (S := fun r => a + r)
    (continuous_const.add continuous_id') (fun _ hr => add_nonneg ha hr.1) read.2
  refine ⟨?_, ?_, ?_, ?_, ?_, slide⟩
  · simp [liveG, state]
  · simp only [liveZ, state, add_zero]
    ring
  · simp only [state, neg_neg]
    exact hold
  · simp [liveG]
  · simp [liveZ]

end SDM.Oscillation
end
end

-- CycleEqual
section
/-! ## Equality throughout a repeated hold and slide -/

noncomputable section
open Set SDM.Excursion SDM.Shooting SDM.Endpoint
namespace SDM.Oscillation

private theorem live_point {p : Params} {B C a d r : ℝ} {x : ℝ → ℝ × ℝ}
    (h : Valid p) (eq : Equilibrium p B C)
    (hg : liveG p B x a r = liveG p B x d r) (hz : liveZ p C x a r = liveZ p C x d r) :
    x ((a+r)/p.c) = x ((d+r)/p.c) := by
  apply Prod.ext
  · simpa only [liveG, relG, add_sub_cancel, mul_div_cancel₀ _ eq.hB.ne'] using
      congrArg (fun y => B * (1 + y)) hg
  · simp only [liveZ, relZ] at hz
    have hi := mul_left_cancel₀ (div_pos h.ha h.hc).ne' hz
    simpa only [sub_sub_cancel] using congrArg (fun y => C - y) hi

/-- An equal starting state fixes the entire hold. The slide then sees
the same samples because its length is at most the length of the hold. -/
theorem live_equal {p : Params} {B C a d T t : ℝ} {x : ℝ → ℝ × ℝ} (h : Valid p)
    (eq : Equilibrium p B C) (ht : t ∈ Ioc 0 T) (first : Live p B C x a T t)
    (second : Live p B C x d T t) (init : state p B C x a = state p B C x d) :
    ∀ r ∈ Icc 0 (T+t), x ((a+r)/p.c) = x ((d+r)/p.c) := by
  unfold Live at first second
  rw [init] at first
  obtain ⟨hg, hz⟩ := first.hold.unique second.hold (fun _ _ => rfl)
    (first.x₀.trans second.x₀.symm) (first.w₀.trans second.w₀.symm)
  have hT := right_mem_Icc.mpr (ht.1.le.trans ht.2)
  obtain ⟨sg, sz⟩ := first.slide.unique second.slide (hg.mono (Icc_subset_Icc le_rfl ht.2))
    (first.xT.trans ((hg hT).trans second.xT.symm))
    (first.wT.trans ((hz hT).trans second.wT.symm))
  intro r hr
  rcases le_total r T with hlo | hhi
  · exact live_point h eq (hg ⟨hr.1, hlo⟩) (hz ⟨hr.1, hlo⟩)
  · have hs : r-T ∈ Icc 0 t := ⟨sub_nonneg.mpr hhi, sub_le_iff_le_add'.mpr hr.2⟩
    simpa only [add_assoc, add_sub_cancel] using live_point h eq (sg hs) (sz hs)

/-- Recover glucose at a stationary return from the first shooting coordinate. -/
theorem state_value {p : Params} {B C a z : ℝ} {x : ℝ → ℝ × ℝ}
    (eq : Equilibrium p B C) (init : state p B C x a = rest (damp p B) z) :
    (x (a/p.c)).1 = B*(1+z) := by
  have hg : -((x (a/p.c)).1 / B - 1) = -z := congrArg Prod.fst init
  rw [← neg_inj.mp hg, add_sub_cancel, mul_div_cancel₀ _ eq.hB.ne']

end SDM.Oscillation
end
end

-- CycleStrict
section
/-! ## Strict increase up to a stationary return

The hold supplies a positive velocity at the join. Its strict increase
also makes the slide input nonincreasing. A stationary endpoint then
forces strict increase throughout the slide, including both endpoints.
-/

noncomputable section
open Set SDM.Excursion
namespace SDM.Oscillation

theorem strict_swing {p T t z : ℝ} {J A V S W : ℝ → ℝ} (hp : 0 < p) (cj : Continuous J)
    (mono : Monotone J) (root : J 0 = 0) (hn : z ≠ 0) (hz : |z| < 1) (ht : t ∈ Ioc 0 T)
    (hand : ProfileHold p T z (source J z) A V)
    (slide : ProfileSlide p T z t (source J z) A V S W)
    (stop : ProfileFlow.speed p z S W t = 0) :
    StrictMonoOn A (Icc 0 T) ∧ StrictMonoOn S (Icc 0 t) := by
  have hT := ht.1.trans_le ht.2
  have input := ProfileInput.of_source hp hT (by linarith only [(abs_lt.mp hz).1]) hn cj mono root
  have inc := hand.increasing input
  have anti : AntitoneOn (fun r => source J z (A r)) (Icc 0 t) := by
    have sub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
    exact fun _ hr _ hs hrs => input.anti (inc.monotoneOn (sub hr) (sub hs) hrs)
  have hpos : 0 < 1 - z * S 0 := by
    rw [slide.start]
    exact hand.positive hp (hand.initial_pos input) (right_mem_Icc.mpr hT.le)
  have hvel : 0 < ProfileFlow.speed p z S W 0 := by
    rw [ProfileFlow.speed, slide.start, slide.initial]
    exact hand.rise input (t := T) ⟨hT, le_rfl⟩
  exact ⟨inc, (slide.peak_shape hp hpos anti le_rfl hvel ⟨ht.1, le_rfl⟩ stop).1⟩

end SDM.Oscillation
end
end

-- CycleSwing
section
/-!
# A stationary swing on a live block

Block uniqueness gives the terminal state. To control the whole trace
we identify the two legs separately, first on the hold and then on the
slide with the already identified hold as its input.
-/

noncomputable section
open Set SDM.Excursion SDM.Shooting SDM.Endpoint
namespace SDM.Oscillation

private theorem unscale_leg {β b z : ℝ} {J sample y w : ℝ → ℝ} (hz : z ≠ 0)
    (leg : ProfileFlow β z b (fun s => source J z (sample s)) y w) :
    NLeg β b J (fun s => -z * sample s) (fun s => -z * y s) (fun s => -z * w s) := by
  refine ⟨leg.cy.const_mul _, leg.cw.const_mul _, ?_, ?_⟩
  · intro s hs
    refine ((leg.dy s hs).const_mul (-z)).congr_deriv ?_
    ring
  · intro s hs
    refine ((leg.dw s hs).const_mul (-z)).congr_deriv ?_
    rw [source, mul_sub, neg_mul, mul_div_cancel₀ _ hz]

/-- The signed glucose displacement reverses at rest. Its magnitude is
strictly smaller throughout the interior, including the hold-slide junction. -/
theorem apply_swing {p : Params} {B C a T t z : ℝ} {x : ℝ → ℝ × ℝ}
    (h : Valid p) (eq : Equilibrium p B C) (live : Live p B C x a T t)
    (init : state p B C x a = rest (damp p B) z) (hz : z ≠ 0) (hs : |z| < 1)
    (swing : Swing (damp p B) T t z (signal p B)) :
    state p B C x (a + (T + t)) = rest (damp p B) (-z) ∧
      (∀ r ∈ Icc 0 (T + t), |liveG p B x a r| ≤ |z|) ∧
      ∀ r ∈ Ioo 0 (T + t), |liveG p B x a r| < |z| := by
  obtain ⟨ht, A, V, S, W, hold, slide, stop, finish, capA, capS⟩ := swing
  unfold Live at live
  rw [init] at live
  constructor
  · have actual : NEnd (damp p B) T t (signal p B) (rest (damp p B) z)
        (state p B C x (a + (T + t))) := by
      refine ⟨_, _, _, _, live, ?_⟩
      rw [← add_assoc]
      rfl
    have back : Returns (damp p B) T (signal p B) z t (-z) :=
      ⟨A, V, S, W, hold, slide, stop, by rw [finish, mul_one]⟩
    have htarget : 0 < 1 + -z := by linarith only [hs, le_abs_self z]
    exact actual.unique (back.block hz htarget) ht.1.le ht.2
  · have first := unscale_leg (sample := fun _ => -1) hz hold.toProfileFlow
    obtain ⟨aG, aZ⟩ := live.hold.unique first (fun _ _ => by simp [rest])
      (by simp [live.x₀, rest, hold.start])
      (by simp only [live.w₀, rest, hold.initial]; ring)
    have atT := right_mem_Icc.mpr (ht.1.le.trans ht.2)
    have second := unscale_leg (sample := A) hz slide.toProfileFlow
    obtain ⟨sG, _⟩ := live.slide.unique second (aG.mono (Icc_subset_Icc le_rfl ht.2))
      (by simpa only [slide.start] using live.xT.trans (aG atT))
      (by simpa only [slide.initial] using live.wT.trans (aZ atT))
    have hp : 0 < damp p B := div_pos h.hb (mul_pos eq.hB h.hc)
    obtain ⟨incA, incS⟩ := strict_swing hp (signal_cont h B) (signal_mono h eq.hB)
      (by simp [signal]) hz hs ht hold slide stop
    have hT := ht.1.trans_le ht.2
    have leftA := left_mem_Icc.mpr hT.le
    have leftS := left_mem_Icc.mpr ht.1.le
    have rightS := right_mem_Icc.mpr ht.1.le
    have lo : -1 < S 0 := by
      rw [slide.start, ← hold.start]
      exact incA leftA atT hT
    have hi : A T < 1 := by
      rw [← slide.start, ← finish]
      exact incS leftS rightS ht.1
    have bounds (r : ℝ) (hr : r ∈ Icc 0 (T + t)) :
        |liveG p B x a r| ≤ |z| ∧ (r ∈ Ioo 0 (T + t) → |liveG p B x a r| < |z|) := by
      rcases le_total r T with h₁ | h₂
      · have hmem : r ∈ Icc 0 T := ⟨hr.1, h₁⟩
        rw [aG hmem, abs_mul, abs_neg]
        refine ⟨mul_le_of_le_one_right (abs_nonneg _) (capA r hmem), ?_⟩
        intro inner
        exact mul_lt_of_lt_one_right (abs_pos.mpr hz) (abs_lt.mpr
          ⟨hold.start.symm.trans_lt (incA leftA hmem inner.1),
            (incA.monotoneOn hmem atT h₁).trans_lt hi⟩)
      · have hmem : r - T ∈ Icc 0 t := ⟨sub_nonneg.mpr h₂, by linarith only [hr.2]⟩
        have shift : liveG p B x a r = liveG p B x (a + T) (r - T) := by
          unfold liveG
          rw [add_assoc, add_sub_cancel]
        rw [shift, sG hmem, abs_mul, abs_neg]
        refine ⟨mul_le_of_le_one_right (abs_nonneg _) (capS _ hmem), ?_⟩
        intro inner
        have hrt : r - T < t := by linarith only [inner.2]
        exact mul_lt_of_lt_one_right (abs_pos.mpr hz) (abs_lt.mpr
          ⟨lo.trans_le (incS.monotoneOn leftS hmem hmem.1),
            (incS hmem rightS hrt).trans_eq finish⟩)
    exact ⟨fun r hr => (bounds r hr).1,
      fun r hr => (bounds r (Ioo_subset_Icc_self hr)).2 hr⟩

end SDM.Oscillation
end
end

-- CycleSplit
section
/-! ## Decomposition into the two arcs of a forward cycle -/
noncomputable section
open Set SDM.Switching SDM.AEModel SDM.AEStability
namespace SDM.Oscillation

/-- Every nonnegative time belongs to one of two consecutive blocks.
Both representations are valid at the common endpoint. -/
theorem split_cycle {d e r : ℝ} (hd : 0 < d) (he : 0 < e) (hr : 0 ≤ r) :
    ∃ n : ℕ, (∃ u ∈ Icc 0 d, r = (n : ℝ) * (d + e) + u) ∨
      (∃ u ∈ Icc 0 e, r = ((n : ℝ) * (d + e) + d) + u) := by
  have hp := add_pos hd he
  let n := ⌊r / (d + e)⌋₊
  have lo : (n : ℝ) * (d + e) ≤ r :=
    (le_div_iff₀ hp).mp (Nat.floor_le (div_nonneg hr hp.le))
  have hi : r < ((n : ℝ) + 1) * (d + e) :=
    (div_lt_iff₀ hp).mp (Nat.lt_floor_add_one _)
  refine ⟨n, ?_⟩
  rcases le_total r ((n : ℝ) * (d + e) + d) with h | h
  · exact Or.inl ⟨r - n * (d + e), ⟨sub_nonneg.mpr lo, by linarith only [h]⟩,
      (add_sub_cancel _ _).symm⟩
  · exact Or.inr ⟨r - (n * (d + e) + d), ⟨sub_nonneg.mpr h, by linarith only [hi]⟩,
      (add_sub_cancel _ _).symm⟩

/-- Convert forward periodicity in clearance units to physical time. -/
theorem forward_scaled {p : Params} {x : ℝ → ℝ × ℝ} {P : ℝ} (h : Valid p)
    (per : ∀ r : ℝ, 0 ≤ r → x ((r+P)/p.c) = x (r/p.c)) :
    ∀ t : ℝ, 0 ≤ t → x (t+P/p.c) = x t := by
  intro t ht
  have eq := per (t * p.c) (mul_nonneg ht h.hc.le)
  rwa [add_div, mul_div_cancel_right₀ _ h.hc.ne'] at eq

end SDM.Oscillation
end
end

-- CycleLaw
section
/-! ## A periodic point delay for two successive swings

In each block the delay first grows at unit speed and then remains
constant. The two blocks may have different lengths and different
maximal delays. The phase is defined on the whole real line.
-/

noncomputable section
open Set Filter MeasureTheory SDM.AEModel SDM.Excursion
namespace SDM.Oscillation

variable {p : Params} {T t U u : ℝ}

/-- A growing delay samples the start of the block. Once saturated,
it samples successive times on the first leg of the same block. -/
private theorem reads_of_delay {τ : ℝ → ℝ} {a : ℝ} (ht : t ∈ Ioc 0 T)
    (delay : ∀ s ∈ Ioo 0 (T + t), τ ((a + s) / p.c) = min T s / p.c) :
    Reads p (fun r => Measure.dirac (τ r)) a T t := by
  constructor
  · intro s hs
    have hi : s ∈ Ioo 0 (T + t) := ⟨hs.1, hs.2.trans (lt_add_of_pos_right _ ht.1)⟩
    dsimp only
    rw [delay s hi, min_eq_right hs.2.le, div_sub_div_same, add_sub_cancel_left]
  · intro s hs
    have hi : T + s ∈ Ioo 0 (T + t) :=
      ⟨add_pos (ht.1.trans_le ht.2) hs.1, add_lt_add_right hs.2 _⟩
    have he := delay (T + s) hi
    rw [← add_assoc, min_eq_left (le_add_of_nonneg_right hs.1.le)] at he
    dsimp only
    rw [he, div_sub_div_same, show a + T + s - (a + s) = T by ring]

/-- One measurable physical delay realizes both normalized blocks on
every cycle. At either block boundary it resets to zero. -/
theorem cycle_law (h : Valid p) (ht : t ∈ Ioc 0 T) (hu : u ∈ Ioc 0 U)
    (hT : T ≤ horizon p) (hU : U ≤ horizon p) :
    ∃ τ : ℝ → ℝ, Measurable τ ∧ (∀ r, τ r ∈ Icc 0 p.T) ∧
      Function.Periodic τ (cycleTime T t U u / p.c) ∧
      AELaw p (fun r => Measure.dirac (τ r)) ∧ ∀ n : ℕ,
        Reads p (fun r => Measure.dirac (τ r)) ((n : ℝ) * cycleTime T t U u) T t ∧
        Reads p (fun r => Measure.dirac (τ r)) ((n : ℝ) * cycleTime T t U u + (T + t)) U u := by
  let P := cycleTime T t U u
  have h₁ := add_pos (ht.1.trans_le ht.2) ht.1
  have h₂ := add_pos (hu.1.trans_le hu.2) hu.1
  have hP : 0 < P := add_pos h₁ h₂
  let φ (r : ℝ) := r * p.c - ⌊r * p.c / P⌋ * P
  let τ (r : ℝ) := (if φ r < T + t then min T (φ r) else min U (φ r - (T + t))) / p.c
  have hm : Measurable τ := by
    have hr : Measurable (fun r : ℝ => r * p.c) := measurable_id.mul measurable_const
    have hf : Measurable (fun r : ℝ => (⌊r * p.c / P⌋ : ℝ)) :=
      (measurable_of_countable (Int.cast : ℤ → ℝ)).comp
        (Int.measurable_floor.comp (hr.div measurable_const))
    have hφ : Measurable φ := hr.sub (hf.mul measurable_const)
    exact (Measurable.ite (measurableSet_lt hφ measurable_const) (measurable_const.min hφ)
      (measurable_const.min (hφ.sub measurable_const))).div measurable_const
  have range (r : ℝ) : τ r ∈ Icc 0 p.T := by
    have hφ : 0 ≤ φ r := sub_nonneg.mpr ((le_div_iff₀ hP).mp (Int.floor_le (r * p.c / P)))
    unfold τ
    split
    · exact ⟨div_nonneg (le_min (ht.1.le.trans ht.2) hφ) h.hc.le,
        (div_le_iff₀ h.hc).mpr ((min_le_left _ _).trans hT)⟩
    · rename_i hs
      exact ⟨div_nonneg (le_min (hu.1.le.trans hu.2) (sub_nonneg.mpr (not_lt.mp hs))) h.hc.le,
        (div_le_iff₀ h.hc).mpr ((min_le_left _ _).trans hU)⟩
  have periodic : Function.Periodic φ (P / p.c) := by
    intro r
    unfold φ
    rw [add_mul, div_mul_cancel₀ _ h.hc.ne', add_div, div_self hP.ne', Int.floor_add_one,
      Int.cast_add, Int.cast_one]
    ring
  refine ⟨τ, hm, range, ?_, ?_, ?_⟩
  · intro r
    unfold τ
    rw [periodic r]
  · apply of_law (μ := fun r => Measure.dirac (τ r)) (Measure.measurable_dirac.comp hm)
    refine ⟨fun _ _ => inferInstance, ?_⟩
    intro r _
    rw [ae_dirac_eq, eventually_pure]
    exact range r
  · intro n
    have phase (s : ℝ) (hs : s ∈ Ico 0 P) : φ ((n * P + s) / p.c) = s := by
      have hf : ⌊(n * P + s) / P⌋ = (n : ℤ) := by
        rw [Int.floor_eq_iff, Int.cast_natCast, le_div_iff₀ hP, div_lt_iff₀ hP]
        exact ⟨le_add_of_nonneg_right hs.1, by linarith only [hs.2]⟩
      unfold φ
      rw [div_mul_cancel₀ _ h.hc.ne', hf, Int.cast_natCast, add_sub_cancel_left]
    constructor
    · apply reads_of_delay ht
      intro s hs
      have hi : s ∈ Ico 0 P := ⟨hs.1.le, hs.2.trans (lt_add_of_pos_right _ h₂)⟩
      unfold τ
      rw [phase s hi, if_pos hs.2]
    · apply reads_of_delay hu
      intro s hs
      have hi : T + t + s ∈ Ico 0 P :=
        ⟨add_nonneg h₁.le hs.1.le, add_lt_add_right hs.2 _⟩
      unfold τ
      rw [add_assoc (n * cycleTime T t U u), phase _ hi,
        if_neg (not_lt.mpr (le_add_of_nonneg_right hs.1.le)), add_sub_cancel_left]

end SDM.Oscillation
end
end

-- CyclePair
section
/-! ## Joining two unequal observation blocks -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

variable {p : Params} {B C T t U u z : ℝ} {x : ℝ → ℝ × ℝ}

/-- Abstract a priori statement on consecutive blocks in physical coordinates. -/
theorem two_swings (h : Valid p) (eq : Equilibrium p B C)
    (a : Swing (damp p B) T t z (signal p B))
    (b : Swing (damp p B) U u (-z) (signal p B))
    (hz : 0 < z) (hs : z < 1)
    (init : state p B C x 0 = rest (damp p B) z)
    (blocks : ∀ n : ℕ, Live p B C x ((n:ℝ)*cycleTime T t U u) T t ∧
      Live p B C x ((n:ℝ)*cycleTime T t U u+(T+t)) U u) :
    (∀ s : ℝ, 0 ≤ s → x (s + cycleTime T t U u / p.c) = x s) ∧
    (∀ s : ℝ, 0 ≤ s → |(x s).1 / B - 1| ≤ z) ∧
    (x 0).1 = B*(1+z) ∧ (x ((T+t)/p.c)).1 = B*(1-z) ∧
    ∀ q ∈ Ioo 0 (cycleTime T t U u / p.c), (x q).1 < (x 0).1 := by
  let D := T+t
  let E := U+u
  let P := D+E
  let v (n : ℕ) := (n:ℝ)*P
  have hd : 0 < D := add_pos (a.1.1.trans_le a.1.2) a.1.1
  have he : 0 < E := add_pos (b.1.1.trans_le b.1.2) b.1.1
  have step (n : ℕ) : v (n+1) = v n + P := by simp only [v, Nat.cast_succ]; ring
  have size : |z| < 1 := (abs_of_pos hz).trans_lt hs
  have start (n : ℕ) : state p B C x (v n) = rest (damp p B) z := by
    induction n with
    | zero => simpa [v] using init
    | succ n ih =>
      have flip := (apply_swing h eq (blocks n).1 ih hz.ne' size a).1
      have back := (apply_swing h eq (blocks n).2 flip (neg_ne_zero.mpr hz.ne')
        (by rwa [abs_neg]) b).1
      rw [neg_neg] at back
      rw [step,show P = T+t+(U+u) from rfl,← add_assoc]
      exact back
  have first (n : ℕ) := apply_swing h eq (blocks n).1 (start n) hz.ne' size a
  have second (n : ℕ) := apply_swing h eq (blocks n).2 (first n).1 (neg_ne_zero.mpr hz.ne')
    (by rwa [abs_neg]) b
  have cycle (r : ℝ) (hr : 0 ≤ r) :
      x ((r+P)/p.c) = x (r/p.c) ∧ |(x (r/p.c)).1 / B - 1| ≤ z := by
    obtain ⟨n,hi|lo⟩ := split_cycle hd he hr
    · obtain ⟨s,hs',rfl⟩ := hi
      have same := live_equal h eq a.1 (blocks (n+1)).1 (blocks n).1
        ((start _).trans (start n).symm) s hs'
      have cap := (first n).2.1 s hs'
      rw [abs_of_pos hz] at cap
      have rewriteTime : (n:ℝ)*(D+E)+s+P = v (n+1)+s := by
        rw [step]
        unfold v P
        ring
      rw [rewriteTime]
      exact ⟨same,cap⟩
    · obtain ⟨s,hs',rfl⟩ := lo
      have same := live_equal h eq b.1 (blocks (n+1)).2 (blocks n).2
        ((first _).1.trans (first n).1.symm) s hs'
      have cap := (second n).2.1 s hs'
      rw [abs_neg,abs_of_pos hz] at cap
      have rewriteTime : (n:ℝ)*(D+E)+D+s+P = v (n+1)+D+s := by
        rw [step]
        unfold v P
        ring
      rw [rewriteTime]
      exact ⟨same,cap⟩
  have max0 : (x 0).1 = B*(1+z) := by simpa using state_value eq init
  have minD : (x ((T+t)/p.c)).1 = B*(1-z) := by
    simpa [sub_eq_add_neg] using state_value eq (first 0).1
  have strict (q : ℝ) (hq : q ∈ Ioo 0 (P/p.c)) : (x q).1 < (x 0).1 := by
    let r := q*p.c
    have hr : r ∈ Ioo 0 P := ⟨mul_pos hq.1 h.hc,(lt_div_iff₀ h.hc).mp hq.2⟩
    have same : r / p.c = q := mul_div_cancel_right₀ _ h.hc.ne'
    rw [max0,← same]
    rcases lt_trichotomy r D with lt|mid|gt
    · have cap := (first 0).2.2 r ⟨hr.1,lt⟩
      simp only [Nat.cast_zero,zero_mul,liveG,zero_add,relG,abs_of_pos hz] at cap
      exact (div_lt_iff₀' eq.hB).mp (by linarith only [(abs_lt.mp cap).2])
    · rw [mid,minD]
      linarith only [mul_pos eq.hB hz]
    · have hi : r-D < E := sub_lt_iff_lt_add'.mpr hr.2
      have cap := (second 0).2.2 (r-D) ⟨sub_pos.mpr gt,hi⟩
      simp only [Nat.cast_zero,zero_mul,zero_add,liveG,relG,abs_neg,abs_of_pos hz] at cap
      rw [show T+t+(r-D) = r by unfold D;ring] at cap
      exact (div_lt_iff₀' eq.hB).mp (by linarith only [(abs_lt.mp cap).2])
  refine ⟨forward_scaled h (fun r hr => (cycle r hr).1),?_,max0,minD,strict⟩
  · intro s hs'
    have cap := (cycle (s*p.c) (mul_nonneg hs' h.hc.le)).2
    rwa [mul_div_cancel_right₀ _ h.hc.ne'] at cap

end SDM.Oscillation
end
end

-- CycleSmall
section
/-! ## Uniform smallness and nonconvergence of a periodic solution -/

noncomputable section
open Set Filter SDM.AEStability
open scoped Topology
namespace SDM.Oscillation

private theorem repeat_at {x : ℝ → ℝ × ℝ} {P : ℝ} (hp : 0 < P)
    (per : ∀ t : ℝ, 0 ≤ t → x (t + P) = x t) {t : ℝ} (ht : 0 ≤ t) (n : ℕ) :
    x (t + n * P) = x t := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ, add_mul, one_mul, ← add_assoc, per _ (by positivity), ih]

/-- A single initial radius works for every positive period up to four
delay lengths, including the prescribed history before time zero. -/
theorem periodic_small {p : Params} {B C : ℝ} (h : Valid p) (eq : Equilibrium p B C)
    {ε : ℝ} (he : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ (x : ℝ → ℝ × ℝ) (P : ℝ),
      ACWindow p (fun r => (x r).1) (fun r => (x r).2) →
      Near p B C (fun r => (x r).1) (fun r => (x r).2) δ →
      0 < P → P ≤ 4 * p.T → (∀ t : ℝ, 0 ≤ t → x (t + P) = x t) →
      ∀ t : ℝ, -p.T ≤ t → |(x t).1 - B| + |(x t).2 - C| < ε := by
  obtain ⟨K, hK, start⟩ := start_scaled h eq (show 0 < 4 * p.T from mul_pos (by norm_num) h.hT)
  let δ := min (ε / 2) (ε / 2 / K)
  have hd : 0 < δ := by unfold δ; positivity
  refine ⟨δ, hd, ?_⟩
  intro x P sol near hp hP per t ht
  rcases le_total t 0 with hn | ht'
  · exact (near t ⟨ht, hn⟩).trans_lt ((min_le_left _ _).trans_lt (half_lt_self he))
  let n := ⌊t / P⌋₊
  have hlow : 0 ≤ t - n * P :=
    sub_nonneg.mpr ((le_div_iff₀ hp).mp (Nat.floor_le (div_nonneg ht' hp.le)))
  have hhigh : t - n * P ≤ 4 * p.T := by
    have hu : t < (n + 1 : ℝ) * P := (div_lt_iff₀ hp).mp (Nat.lt_floor_add_one (t / P))
    linarith only [hu, hP]
  have same := repeat_at hp per hlow n
  rw [sub_add_cancel] at same
  rw [same]
  exact (start _ _ sol δ hd near _ ⟨hlow, hhigh⟩).trans_lt
    (((le_div_iff₀' hK).mp (min_le_right _ _)).trans_lt (half_lt_self he))

/-- The glucose values at the integer multiples of P all equal the
initial value. Any limit of the full trajectory must agree with them. -/
theorem periodic_nonconvergence {x : ℝ → ℝ × ℝ} {P B : ℝ} (hp : 0 < P)
    (per : ∀ t : ℝ, 0 ≤ t → x (t + P) = x t) (hne : (x 0).1 ≠ B) :
    ¬Tendsto (fun t => (x t).1) atTop (𝓝 B) := by
  intro lim
  have grow : Tendsto (fun n : ℕ => (n : ℝ) * P) atTop atTop :=
    tendsto_natCast_atTop_atTop.atTop_mul_const hp
  have same (n : ℕ) : x (n * P) = x 0 := by simpa using repeat_at hp per le_rfl n
  have seq := lim.comp grow
  simp only [Function.comp_def, same] at seq
  exact hne (tendsto_nhds_unique tendsto_const_nhds seq)

end SDM.Oscillation
end
end

-- CycleExtend
section
/-! ## Extending a periodic forward trajectory to all times -/

namespace SDM.Oscillation

/-- Keep the phase in [0,P). Every value of the extension is already
attained in the first period, even when the original history differs. -/
theorem periodic_extension {x : ℝ → ℝ × ℝ} {P : ℝ} (hp : 0 < P)
    (per : ∀ t : ℝ, 0 ≤ t → x (t + P) = x t) :
    ∃ y : ℝ → ℝ × ℝ, Function.Periodic y P ∧ (∀ t, 0 ≤ t → y t = x t) ∧
      ∀ t, ∃ u : ℝ, 0 ≤ u ∧ y t = x u := by
  refine ⟨x ∘ toIcoMod hp 0, (toIcoMod_periodic hp 0).comp x, ?_,
    fun t => ⟨_, left_le_toIcoMod hp 0 t, rfl⟩⟩
  intro t ht
  have hn : 0 ≤ toIcoDiv hp 0 t := by
    rw [toIcoDiv_eq_floor, sub_zero]
    exact Int.floor_nonneg.mpr (div_nonneg ht hp.le)
  have step (n : ℕ) : x (toIcoMod hp 0 t + n * P) = x (toIcoMod hp 0 t) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Nat.cast_succ, add_mul, one_mul, ← add_assoc]
      exact (per _ (add_nonneg (left_le_toIcoMod hp 0 t)
        (mul_nonneg (Nat.cast_nonneg _) hp.le))).trans ih
  have same := step (toIcoDiv hp 0 t).toNat
  rw [← Int.cast_natCast, Int.toNat_of_nonneg hn, toIcoMod_add_toIcoDiv_mul] at same
  exact same.symm

/-- Shift all times forward by a common whole number of periods. -/
theorem move_forward {x : ℝ → ℝ × ℝ} {P : ℝ} (hp : 0 < P)
    (per : Function.Periodic x P) (T : ℝ) :
    ∃ n : ℕ, T ≤ (n : ℝ) * P ∧ ∀ t, x (t + n * P) = x t := by
  obtain ⟨n, hn⟩ := exists_nat_gt (T / P)
  exact ⟨n, ((div_lt_iff₀ hp).mp hn).le, per.nat_mul n⟩

end SDM.Oscillation
end

-- CycleHistory
section
/-!
# A periodic history for the same point delay

Moving forward by enough whole periods places the entire initial window
in the given solution's future. The translated insulin equation then
uses precisely the periodic continuation, even during the first delay
window where the original history could differ.
-/

noncomputable section
open Set Filter MeasureTheory SDM.Switching SDM.AEModel
namespace SDM.Oscillation

private theorem ac_same_future {f k : ℝ → ℝ} {R : ℝ} (hr : 0 ≤ R)
    (hf : AbsolutelyContinuousOnInterval f 0 R) (agree : ∀ t, 0 ≤ t → k t = f t) :
    AbsolutelyContinuousOnInterval k 0 R := by
  rw [absolutelyContinuousOnInterval_iff] at hf ⊢
  intro ε hε
  obtain ⟨δ, hd, bound⟩ := hf ε hε
  refine ⟨δ, hd, ?_⟩
  intro E hE small
  refine lt_of_eq_of_lt ?_ (bound E hE small)
  apply Finset.sum_congr rfl
  intro j hj
  obtain ⟨hl, hu⟩ := hE.1 j hj
  rw [uIcc_of_le hr] at hl hu
  rw [agree _ hl.1, agree _ hu.1]

theorem give_history {p : Params} {x y : ℝ → ℝ × ℝ} {g i : ℝ → ℝ} {τ : ℝ → ℝ} {P : ℝ}
    (h : Valid p) (sol : Solution p g i (fun t => Measure.dirac (τ t)) x)
    (pos : ∀ t ∈ Ici (-p.T), 0 < (x t).1 ∧ 0 < (x t).2)
    (lags : ∀ t, τ t ∈ Icc 0 p.T) (period : Function.Periodic τ P)
    (agree : ∀ t, 0 ≤ t → y t = x t) (n : ℕ) (hn : p.T ≤ (n : ℝ) * P)
    (shift : ∀ t, y (t + n * P) = y t) :
    History p (fun r => (y r).1) (fun r => (y r).2) ∧
    Solution p (fun r => (y r).1) (fun r => (y r).2) (fun t => Measure.dirac (τ t)) y := by
  have hn' := h.hT.le.trans hn
  have past (t : ℝ) (ht : -p.T ≤ t) : y t = x (t + n * P) :=
    (shift t).symm.trans (agree _ (by linarith only [ht, hn]))
  have mt : MapsTo (fun t => t + n * P) (Ici (-p.T)) (Ici (-p.T)) :=
    fun _ ht => (mem_Ici.mp ht).trans (le_add_of_nonneg_right hn')
  have cy : ContinuousOn y (Ici (-p.T)) :=
    (sol.cont.comp' (continuous_id'.add continuous_const).continuousOn mt).congr
      (fun t ht => past t ht)
  refine ⟨⟨cy.fst.mono Icc_subset_Ici_self, cy.snd.mono Icc_subset_Ici_self, ?_⟩,
    ⟨cy, fun _ _ => rfl, ?_, ?_, ?_, ?_⟩⟩
  · intro t ht
    rw [past t ht.1]
    exact pos _ (mt ht.1)
  · exact fun R hr => ac_same_future hr (sol.acG R hr) (fun t ht => congrArg Prod.fst (agree t ht))
  · exact fun R hr => ac_same_future hr (sol.acI R hr) (fun t ht => congrArg Prod.snd (agree t ht))
  · filter_upwards [sol.glucose] with t hg ht
    rw [agree t ht.le]
    apply (hg ht).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with r hr
    exact congrArg Prod.fst (agree r (le_of_lt hr))
  · filter_upwards [
      (measurePreserving_add_right volume (n * P)).quasiMeasurePreserving.ae sol.insulin]
      with t hi ht
    have hd := hi (add_pos_of_pos_of_nonneg ht hn')
    have hl : -p.T ≤ t - τ t := by linarith only [ht, (lags t).2]
    have same : x (t + n * P - τ t) = y (t - τ t) := by
      rw [past _ hl, add_sub_right_comm]
    rw [integral_dirac, period.nat_mul n t, same, ← past t ((neg_nonpos.mpr h.hT.le).trans ht.le)]
      at hd
    rw [integral_dirac]
    apply (hd.comp_add_const t (n * P)).congr_of_eventuallyEq
    filter_upwards [Ioi_mem_nhds ht] with r hr
    exact congrArg Prod.snd (past r ((neg_nonpos.mpr h.hT.le).trans (le_of_lt hr)))

end SDM.Oscillation
end
end

-- CycleReal
section
/-! ## Positive periodic solutions with exact glucose amplitude -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

variable {p : Params} {B C T t U u z ε : ℝ}

/-- A periodic point lag and a positive solution with the same period.
The history is the corresponding portion of the periodic solution itself.
Glucose reaches its initial maximum only once per period. -/
def Orbit (p : Params) (B C P z ε : ℝ) (x : ℝ → ℝ × ℝ) (τ : ℝ → ℝ) : Prop :=
  0 < P ∧ P ≤ 4*p.T ∧ Measurable τ ∧ (∀ r, τ r ∈ Icc 0 p.T) ∧
  Function.Periodic τ P ∧ AELaw p (fun r => Measure.dirac (τ r)) ∧
  Function.Periodic x P ∧ History p (fun r => (x r).1) (fun r => (x r).2) ∧
  Solution p (fun r => (x r).1) (fun r => (x r).2) (fun r => Measure.dirac (τ r)) x ∧
  (∀ r, 0 < (x r).1 ∧ 0 < (x r).2 ∧ |(x r).1-B| + |(x r).2-C| < ε ∧
    |(x r).1 / B - 1| ≤ z) ∧
  (x 0).1 = B*(1+z) ∧ (∃ s ∈ Ioo 0 P, (x s).1 = B*(1-z)) ∧
  (∀ s ∈ Ioo 0 P, (x s).1 < (x 0).1) ∧
  ¬Tendsto (fun r => (x r).1) atTop (𝓝 B)

/-- The smallness threshold is independent of either chosen holding time. -/
theorem realize (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C) (he : 0 < ε) :
    ∃ d > (0 : ℝ), ∀ z ∈ Ioo (0 : ℝ) d, ∀ T t U u : ℝ,
      Swing (damp p B) T t z (signal p B) → Swing (damp p B) U u (-z) (signal p B) →
      T ≤ horizon p → U ≤ horizon p →
      ∃ x τ, Orbit p B C (cycleTime T t U u / p.c) z ε x τ := by
  obtain ⟨δ,hd,small⟩ := periodic_small h eq he
  obtain ⟨A,r,hA,hr,launch⟩ := initial_linear h eq
  have ha := zero_lt_one.trans_le hA
  refine ⟨min r (min 1 (δ/A)),lt_min hr (lt_min one_pos (div_pos hd ha)),?_⟩
  intro z hz T t U u a b hT hU
  obtain ⟨hzr,hz1,hzδ⟩ := (show z < r ∧ z < 1 ∧ z < δ/A by simpa only [lt_min_iff] using hz.2)
  obtain ⟨g,i,hist,near,init⟩ := launch z ⟨hz.1,hzr⟩
  obtain ⟨τ,mt,range,pt,law,read⟩ := cycle_law h a.1 b.1 hT hU
  obtain ⟨x,sol,_,pos,_⟩ := wellPosed h hγ hist law
  let P := cycleTime T t U u
  have first : 0 < T+t := add_pos (a.1.1.trans_le a.1.2) a.1.1
  have next : T+t < P := lt_add_of_pos_right _ (add_pos (b.1.1.trans_le b.1.2) b.1.1)
  have hp := first.trans next
  have time := div_pos hp h.hc
  have limit : P/p.c ≤ 4*p.T := by
    rw [div_le_iff₀ h.hc]
    unfold P cycleTime
    unfold horizon at hT hU
    linarith only [hT,hU,a.1.2,b.1.2]
  have blocks (n : ℕ) :
      Live p B C x ((n:ℝ)*P) T t ∧ Live p B C x ((n:ℝ)*P+(T+t)) U u := by
    have nn : 0 ≤ (n:ℝ)*P := by positivity
    exact ⟨live_of_reads h eq sol nn a.1 (read n).1,
      live_of_reads h eq sol (add_nonneg nn first.le) b.1 (read n).2⟩
  obtain ⟨per,cap,high,low,strict⟩ := two_swings h eq a b hz.1 hz1 (init _ x sol) blocks
  have past : Near p B C (fun t => (x t).1) (fun t => (x t).2) δ := by
    intro s hs
    change |(x s).1-B| + |(x s).2-C| ≤ δ
    rw [sol.history s hs]
    exact (near s hs).trans ((lt_div_iff₀' ha).mp hzδ).le
  have close := small x _ (observation h hγ hist law sol) past time limit per
  obtain ⟨y,py,agree,back⟩ := periodic_extension time per
  obtain ⟨n,hn,shift⟩ := move_forward time py p.T
  obtain ⟨data,path⟩ := give_history h sol pos range pt agree n hn shift
  have hi : (y 0).1 = B*(1+z) := by rwa [agree _ le_rfl]
  refine ⟨y,τ,time,limit,mt,range,pt,law,py,data,path,?_,hi,?_,?_,?_⟩
  · intro r
    obtain ⟨s,hs,hy⟩ := back r
    have les := (neg_nonpos.mpr h.hT.le).trans hs
    rw [hy]
    exact ⟨(pos s les).1,(pos s les).2,close s les,cap s hs⟩
  · refine ⟨(T+t)/p.c,⟨div_pos first h.hc,div_lt_div_of_pos_right next h.hc⟩,?_⟩
    rwa [agree _ (div_pos first h.hc).le]
  · intro s hs
    rw [agree s hs.1.le,agree _ le_rfl]
    exact strict s hs
  · apply periodic_nonconvergence time (fun t _ => py t)
    rw [hi]
    exact ne_of_gt (by linarith only [mul_pos eq.hB hz.1])

/-- The period is fundamental, even if only glucose is observed. -/
theorem Orbit.fundamental {P : ℝ} {x : ℝ → ℝ × ℝ} {τ : ℝ → ℝ}
    (orb : Orbit p B C P z ε x τ) :
    IsLeast {q : ℝ | 0 < q ∧ Function.Periodic (fun t => (x t).1) q} P ∧
    IsLeast {q : ℝ | 0 < q ∧ Function.Periodic x q} P := by
  obtain ⟨hp,_,_,_,_,_,per,_,_,_,_,_,strict,_⟩ := orb
  have least : IsLeast {q : ℝ | 0 < q ∧ Function.Periodic (fun t => (x t).1) q} P := by
    refine ⟨⟨hp,fun t => congrArg Prod.fst (per t)⟩,?_⟩
    rintro q ⟨hq,eq⟩
    have same : (x q).1 = (x 0).1 := by simpa using eq 0
    exact le_of_not_gt fun lt => (strict q ⟨hq,lt⟩).ne same
  refine ⟨least,⟨hp,per⟩,?_⟩
  rintro q ⟨hq,eq⟩
  exact least.2 ⟨hq,fun t => congrArg Prod.fst (eq t)⟩

end SDM.Oscillation
end
end

-- CycleEntire
section
/-!
# A periodic solution on the entire real line

Compact intervals can be moved forward by whole periods. For the
differential equations, first intersect the countably many translated
sets of full measure, then choose a shift for each time.
-/

noncomputable section
open Set Filter MeasureTheory SDM.AEModel
namespace SDM.Oscillation

/-- A continuous pair of locally absolutely continuous concentrations
satisfying the point-delay equations almost everywhere on ℝ. -/
def Whole (p : Params) (x : ℝ → ℝ × ℝ) (τ : ℝ → ℝ) : Prop :=
  Continuous x ∧
  (∀ a b : ℝ, a ≤ b →
    AbsolutelyContinuousOnInterval (fun t => (x t).1) a b ∧
    AbsolutelyContinuousOnInterval (fun t => (x t).2) a b) ∧
  (∀ᵐ t : ℝ, HasDerivAt (fun r => (x r).1)
    (p.b - p.e * (x t).1 - p.a * (x t).1 * (x t).2) t ∧
    HasDerivAt (fun r => (x r).2) (p.d * p.hill (x (t - τ t)).1 - p.c * (x t).2) t)

private theorem ac_shift_forward {f : ℝ → ℝ} {a b d : ℝ} (hab : a ≤ b) (ha : 0 ≤ a + d)
    (hf : AbsolutelyContinuousOnInterval f 0 (b + d)) :
    AbsolutelyContinuousOnInterval (fun t => f (t + d)) a b := by
  rw [absolutelyContinuousOnInterval_iff] at hf ⊢
  intro ε hε
  obtain ⟨δ, hd, bound⟩ := hf ε hε
  refine ⟨δ, hd, ?_⟩
  intro E hE small
  let F : ℕ × (ℕ → ℝ × ℝ) := (E.1, fun j => ((E.2 j).1 + d, (E.2 j).2 + d))
  apply bound F
  · have inside {t : ℝ} (ht : t ∈ uIcc a b) : t + d ∈ uIcc 0 (b + d) := by
      rw [uIcc_of_le hab] at ht
      rw [uIcc_of_le (ha.trans (add_le_add_left hab _))]
      exact ⟨ha.trans (add_le_add_left ht.1 _), add_le_add_left ht.2 _⟩
    have back {t u v : ℝ} (ht : t ∈ uIoc (u + d) (v + d)) : t - d ∈ uIoc u v := by
      simpa only [mem_uIoc, lt_sub_iff_add_lt, sub_le_iff_le_add] using ht
    refine ⟨fun j hj => ⟨inside (hE.1 j hj).1, inside (hE.1 j hj).2⟩, ?_⟩
    intro j hj k hk hjk
    exact Set.disjoint_left.mpr fun _ hu hv =>
      Set.disjoint_left.mp (hE.2 hj hk hjk) (back hu) (back hv)
  · simpa only [F, dist_add_right] using small

private theorem ae_shift_forward {P : ℝ} {Q : ℝ → Prop} (hp : 0 < P)
    (future : ∀ᵐ t : ℝ, 0 < t → Q t) (back : ∀ (n : ℕ) t, Q (t + n * P) → Q t) :
    ∀ᵐ t : ℝ, Q t := by
  have all : ∀ᵐ t : ℝ, ∀ n : ℕ, 0 < t + n * P → Q (t + n * P) := by
    apply ae_all_iff.mpr
    intro n
    exact (measurePreserving_add_right volume (n * P)).quasiMeasurePreserving.ae future
  filter_upwards [all] with t ht
  obtain ⟨n, hn⟩ := exists_nat_gt (-t / P)
  exact back n t (ht n (by linarith only [(div_lt_iff₀ hp).mp hn]))

/-- Periodicity of both the trajectory and its lag extends a forward
solution to the whole line, including the delayed insulin equation. -/
theorem whole {p : Params} {x : ℝ → ℝ × ℝ} {τ g i : ℝ → ℝ} {P : ℝ}
    (h : Valid p) (hp : 0 < P) (px : Function.Periodic x P) (pt : Function.Periodic τ P)
    (sol : Solution p g i (fun r => Measure.dirac (τ r)) x) : Whole p x τ := by
  refine ⟨continuous_iff_continuousAt.mpr ?_, ?_, ?_⟩
  · intro t
    obtain ⟨n, hn, shift⟩ := move_forward hp px (-t)
    have ht : -p.T < t + n * P := by linarith only [hn, h.hT]
    have hc : ContinuousAt (fun r => x (r + n * P)) t :=
      (sol.cont.continuousAt (Ici_mem_nhds ht)).comp (f := fun r => r + n * P)
        (continuousAt_id.add continuousAt_const)
    simpa only [shift] using hc
  · intro a b hab
    obtain ⟨n, hn, shift⟩ := move_forward hp px (-a)
    have ha : 0 ≤ a + n * P := by linarith only [hn]
    have hb := ha.trans (add_le_add_left hab _)
    exact ⟨by simpa only [shift] using ac_shift_forward hab ha (sol.acG _ hb),
      by simpa only [shift] using ac_shift_forward hab ha (sol.acI _ hb)⟩
  · apply ae_shift_forward hp
    · filter_upwards [sol.glucose, sol.insulin] with t hg hi ht
      exact ⟨hg ht, by simpa only [integral_dirac] using hi ht⟩
    · rintro n t ⟨hg, hi⟩
      have shift (r : ℝ) := px.nat_mul n r
      rw [pt.nat_mul n t, add_sub_right_comm] at hi
      exact ⟨by simpa only [shift] using hg.comp_add_const t (n * P),
        by simpa only [shift] using hi.comp_add_const t (n * P)⟩

end SDM.Oscillation
end
end

-- CycleAny
section
/-! ## The critical window separates attraction from periodic solutions -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

variable {p : Params} {B C H θ b K τ : ℝ}

/-- For each choice of tolerances, every sufficiently small positive
relative amplitude is realized. The period tends to twice the critical
linear block length in the sense of these quantifiers. -/
def Cycles (p : Params) (B C L : ℝ) : Prop :=
  ∀ ε η : ℝ, 0 < ε → 0 < η → ∃ d > (0 : ℝ), ∀ z ∈ Ioo (0 : ℝ) d,
    ∃ P : ℝ, ∃ x τ, |P-L| < η ∧ Orbit p B C P z ε x τ ∧ Whole p x τ

theorem cycles_above (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (rates : Rates (damp p B) (slope p B)) (hb : b < H) (ht : θ ∈ Ioo 0 b)
    (flat : velocity (damp p B) (slope p B) H θ = 0)
    (unit : height (damp p B) (slope p B) b H = 1) (room : H < horizon p) :
    Cycles p B C (2*(H+θ)/p.c) := by
  intro ε η he hh
  have hc := h.hc
  let d := min (horizon p-H) (η*p.c/4)
  have hd : 0 < d := lt_min (sub_pos.mpr room) (by positivity)
  obtain ⟨r,hr,build⟩ := realize h hγ eq he
  obtain ⟨ρ,hρ,shoot⟩ := opposite_swing rates (signal_cont h _) (signal_mono h eq.hB)
    (by simp [signal]) (signal_deriv h eq) hb ht flat unit hd
  refine ⟨min r ρ,lt_min hr hρ,?_⟩
  intro z hz
  obtain ⟨h1,h2⟩ := lt_min_iff.mp hz.2
  have sz : |z| < ρ := (abs_of_pos hz.1).trans_lt h2
  obtain ⟨T,t,cT,ct,a⟩ := shoot z hz.1.ne' sz
  obtain ⟨U,u,cU,cu,b'⟩ := shoot (-z) (neg_ne_zero.mpr hz.1.ne') (by rwa [abs_neg])
  have cap {v : ℝ} (hv : |v-H| < d) : v ≤ horizon p := by
    linarith only [(abs_lt.mp hv).2,show d ≤ horizon p-H from min_le_left _ _]
  obtain ⟨x,τ,orbit⟩ := build z ⟨hz.1,h1⟩ T t U u a b' (cap cT) (cap cU)
  refine ⟨_,x,τ,?_,orbit,?_⟩
  · rw [← sub_div,abs_div,abs_of_pos hc,div_lt_iff₀ hc]
    unfold cycleTime
    apply abs_lt.mpr
    constructor <;> linarith only [(abs_lt.mp cT).1,(abs_lt.mp cT).2,
      (abs_lt.mp ct).1,(abs_lt.mp ct).2,(abs_lt.mp cU).1,(abs_lt.mp cU).2,
      (abs_lt.mp cu).1,(abs_lt.mp cu).2,show d ≤ η*p.c/4 from min_le_right _ _]
  · obtain ⟨hp,_,_,_,pt,_,px,_,sol,_⟩ := orbit
    exact whole h hp px pt sol

/-- A single neighborhood is required to work for every observation law. -/
def LocalAttraction (p : Params) (B C : ℝ) : Prop :=
  ∃ δ > (0 : ℝ), ∀ g i μ x, History p g i → AELaw p μ → Solution p g i μ x →
    Near p B C g i δ → Tendsto (fun t => (x t).1) atTop (𝓝 B)

/-- No periodicity condition on the law is needed for this implication. -/
def Rigidity (p : Params) (B C : ℝ) : Prop :=
  ∀ g i μ x, History p g i → AELaw p μ → Solution p g i μ x →
    ∀ P : ℝ, 0 < P → Function.Periodic x P → ∀ t, x t = (B,C)

theorem attraction_rigidity (att : Attraction p B C) : Rigidity p B C := by
  intro g i μ x hist law sol P hp per t
  have tend : Tendsto (fun n : ℕ => t+(n:ℝ)*P) atTop atTop :=
    tendsto_atTop_add_const_left _ _ (tendsto_natCast_atTop_atTop.atTop_mul_const hp)
  obtain ⟨lg,li⟩ := att g i μ x hist law sol
  have per' : ∀ n : ℕ, x (t+(n:ℝ)*P) = x t := fun n => per.nat_mul n t
  apply Prod.ext
  · have lim : Tendsto (fun _ : ℕ => (x t).1) atTop (𝓝 B) := by
      simpa only [Function.comp_def,per'] using lg.comp tend
    exact tendsto_nhds_unique tendsto_const_nhds lim
  · have lim : Tendsto (fun _ : ℕ => (x t).2) atTop (𝓝 C) := by
      simpa only [Function.comp_def,per'] using li.comp tend
    exact tendsto_nhds_unique tendsto_const_nhds lim

theorem cycles_exclude {L : ℝ} (eq : Equilibrium p B C) (cy : Cycles p B C L) :
    ¬LocalAttraction p B C ∧ ¬Rigidity p B C := by
  constructor
  · rintro ⟨δ,hδ,att⟩
    obtain ⟨d,hd,all⟩ := cy δ 1 hδ one_pos
    obtain ⟨P,x,τ,_,o,_⟩ := all (d/2) ⟨half_pos hd,half_lt_self hd⟩
    obtain ⟨_,_,_,_,_,law,_,hist,sol,close,_,_,_,fail⟩ := o
    exact fail (att _ _ _ _ hist law sol (fun t _ => (close t).2.2.1.le))
  · intro rigid
    obtain ⟨d,hd,all⟩ := cy 1 1 one_pos one_pos
    obtain ⟨P,x,τ,_,o,_⟩ := all (d/2) ⟨half_pos hd,half_lt_self hd⟩
    obtain ⟨hp,_,_,_,_,law,px,hist,sol,_,hi,_⟩ := o
    rw [rigid _ _ _ _ hist law sol P hp px 0] at hi
    change B = B * (1+d/2) at hi
    linarith only [hi,mul_pos eq.hB hd]

end SDM.Oscillation
end
end

-- CycleThreshold
section
/-! ## Classification by the maximum lag alone -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

variable {p : Params} {B C b τ θ L s lo hi : ℝ}

structure PeriodicThreshold (p : Params) (B C b τ L : ℝ) : Prop
    extends ExactWindow p B C b τ where
  attraction_iff : ∀ K : ℝ, 0 < K → (Attraction (withWindow p K) B C ↔ K ≤ τ)
  local_iff_attract : ∀ K : ℝ, 0 < K → (LocalAttraction (withWindow p K) B C ↔ K ≤ τ)
  rigid_iff : ∀ K : ℝ, 0 < K → (Rigidity (withWindow p K) B C ↔ K ≤ τ)
  cycles_iff : ∀ K : ℝ, 0 < K → (Cycles (withWindow p K) B C L ↔ τ < K)

theorem threshold_of_cycles (eq : Equilibrium p B C) (w : ExactWindow p B C b τ)
    (more : ∀ K : ℝ, τ < K → Cycles (withWindow p K) B C L) :
    PeriodicThreshold p B C b τ L := by
  have access (K : ℝ) (hk : 0 < K) (le : K ≤ τ) : Attraction (withWindow p K) B C :=
    (((w.gas_iff K hk).mpr le).2.2 B C (eq_window eq K)).2.2.2
  have loc (K : ℝ) (att : Attraction (withWindow p K) B C) :
      LocalAttraction (withWindow p K) B C :=
    ⟨1,one_pos,fun g i μ x hist law sol _ => (att g i μ x hist law sol).1⟩
  have no (K : ℝ) (gt : τ < K) := cycles_exclude (eq_window eq K) (more K gt)
  refine ⟨w,?_,?_,?_,?_⟩
  · intro K hk
    exact ⟨fun att => le_of_not_gt fun gt => (no K gt).1 (loc K att),access K hk⟩
  · intro K hk
    exact ⟨fun att => le_of_not_gt fun gt => (no K gt).1 att,
      fun le => loc K (access K hk le)⟩
  · intro K hk
    exact ⟨fun rigid => le_of_not_gt fun gt => (no K gt).2 rigid,
      fun le => attraction_rigidity (access K hk le)⟩
  intro K hk
  exact ⟨fun cy => lt_of_not_ge fun le =>
    (cycles_exclude (eq_window eq K) cy).1 (loc K (access K hk le)),more K⟩

/-- The limiting period uses the physical time scale. -/
def PeriodRange (p : Params) (B C b τ a d : ℝ) : Prop :=
  ∃ θ ∈ Ioo 0 b, velocity (damp p B) (slope p B) (τ*p.c) θ = 0 ∧
    2*(τ*p.c+θ)/p.c ∈ Ioo a d ∧
    PeriodicThreshold p B C b τ (2*(τ*p.c+θ)/p.c)

theorem period_range {a d : ℝ} (h : Valid p) (hγ : 1 < p.γ) (eq : Equilibrium p B C)
    (signs : Signs (damp p B) (slope p B) (lo*p.c) (hi*p.c) s b)
    (mem : τ ∈ Ioo lo hi) (w : ExactWindow p B C b τ)
    (bounds : ∀ {θ : ℝ}, θ ∈ Ioo 0 b → velocity (damp p B) (slope p B) (τ*p.c) θ = 0 →
      2*(τ*p.c+θ)/p.c ∈ Ioo a d) :
    PeriodRange p B C b τ a d := by
  have range : τ*p.c ∈ Icc (lo*p.c) (hi*p.c) :=
    ⟨mul_le_mul_of_nonneg_right mem.1.le h.hc.le, mul_le_mul_of_nonneg_right mem.2.le h.hc.le⟩
  obtain ⟨θ,⟨ht,flat⟩,_⟩ := signs.peak range
  refine ⟨θ,ht,flat,bounds ht flat,threshold_of_cycles eq w ?_⟩
  intro K hk
  have hv := valid_window h (w.pos.trans hk)
  exact cycles_above hv hγ (eq_window eq K) signs.toRates
    (signs.short.trans_le range.1) ht flat w.unit (mul_lt_mul_of_pos_right hk h.hc)

def PeriodTest (p : Params) (lo hi b a d : ℝ) : Prop :=
  (∃! q : ℝ × ℝ, Equilibrium p q.1 q.2) ∧
  ∀ B C, Equilibrium p B C → ∃ τ ∈ Ioo lo hi, PeriodRange p B C (b*p.c) τ a d

end SDM.Oscillation
end
end

-- CycleBracket
section
/-!
# Limiting periods in minutes

Evaluate the slide velocity at two fixed phases for the entire certified
range of the critical delay. Its sign change traps any stationary phase.
-/

noncomputable section
open Set SDM.Excursion SDM.Shooting SDM.Cert
namespace SDM.Oscillation

/-- Integer endpoints with n decimal places, embedded in the 40-place grid. -/
private def decimals (n : ℕ) (a b : ℤ) : Grid :=
  ⟨a * 10^(40-n), b * 10^(40-n), true⟩

private def point (n : ℕ) (a : ℤ) := decimals n a a

private theorem phase_bound {p l τ c θ a b : ℝ} {P L U C A B : Grid}
    (rates : Rates p l) (ht : 0 < τ*c) (hθ : 0 < θ)
    (flat : velocity p l (τ*c) θ = 0)
    (hp : Grid.Holds P p) (hl : Grid.Holds L l) (hu : Grid.Holds U τ)
    (hc : Grid.Holds C c) (ha : Grid.Holds A a) (hb : Grid.Holds B b)
    (ok : (Grid.before 0 (B*C) && Grid.before 0 (Grid.velocity P L (U*C) (A*C)) &&
      Grid.before (Grid.velocity P L (U*C) (B*C)) 0) = true) :
    θ ∈ Icc (a*c) (b*c) := by
  simp only [Bool.and_eq_true] at ok
  have hpos := Grid.zero.lt (hb.mul hc) ok.1.1
  have early := Grid.zero.lt (hp.velocity hl (hu.mul hc) (ha.mul hc)) ok.1.2
  have late := (hp.velocity hl (hu.mul hc) (hb.mul hc)).lt Grid.zero ok.2
  exact ⟨le_of_not_gt fun h => (velocity_after rates ht hθ.le flat.le h).not_ge early.le,
    le_of_not_gt fun h => (velocity_before rates ht hpos.le flat.ge h).not_ge late.le⟩

variable {B C τ θ : ℝ}

theorem period7 (eq : Equilibrium fit7 B C)
    (mem : τ ∈ Ioo 63.311624355931 63.311624355932)
    (ht : θ ∈ Ioo 0 (24*fit7.c))
    (flat : velocity (damp fit7 B) (SDM.Cert.slope fit7 B) (τ*fit7.c) θ = 0) :
    2*(τ*fit7.c+θ)/fit7.c ∈ Ioo 174.33000751015194 174.33000751015434 := by
  obtain ⟨⟨pl, pu⟩, ⟨ll, lu⟩⟩ := bracket7 eq
  have phase : θ ∈ Icc (23.85337939914497 * fit7.c) (23.85337939914517 * fit7.c) := by
    refine phase_bound (signs7 eq).toRates (mul_pos (by linarith only [mem.1]) valid7.hc)
      ht.1 flat
      (P := decimals 24 78491899533030807380488 78491899533030807380489)
      (L := decimals 24 164145601507340928992794 164145601507340928992795)
      (U := decimals 12 63311624355931 63311624355932) (C := point 5 18146)
      (A := point 14 2385337939914497) (B := point 14 2385337939914517)
      ?_ ?_ ?_ ?_ ?_ ?_ (by decide +kernel)
    · norm_num [Grid.Holds, Grid.S, decimals]
      constructor <;> linarith only [pl, pu]
    · norm_num [Grid.Holds, Grid.S, decimals]
      constructor <;> linarith only [ll, lu]
    · norm_num [Grid.Holds, Grid.S, decimals]
      constructor <;> linarith only [mem.1, mem.2]
    all_goals norm_num [Grid.Holds, Grid.S, point, decimals, fit7]
  norm_num [fit7] at phase ⊢
  constructor <;> linarith only [mem.1, mem.2, phase.1, phase.2]

theorem period27 (eq : Equilibrium fit27 B C)
    (mem : τ ∈ Ioo 224.613093940801 224.613093940802)
    (ht : θ ∈ Ioo 0 (88*fit27.c))
    (flat : velocity (damp fit27 B) (SDM.Cert.slope fit27 B) (τ*fit27.c) θ = 0) :
    2*(τ*fit27.c+θ)/fit27.c ∈ Ioo 624.46963335698370 624.46963335698610 := by
  obtain ⟨⟨pl, pu⟩, ⟨ll, lu⟩⟩ := bracket27 eq
  have phase : θ ∈ Icc (87.62172273769085 * fit27.c) (87.62172273769105 * fit27.c) := by
    refine phase_bound (signs27 eq).toRates (mul_pos (by linarith only [mem.1]) valid27.hc)
      ht.1 flat
      (P := decimals 24 31725963042847407971788 31725963042847407971789)
      (L := decimals 24 87529052483666915344578 87529052483666915344579)
      (U := decimals 12 224613093940801 224613093940802) (C := point 2 9)
      (A := point 14 8762172273769085) (B := point 14 8762172273769105)
      ?_ ?_ ?_ ?_ ?_ ?_ (by decide +kernel)
    · norm_num [Grid.Holds, Grid.S, decimals]
      constructor <;> linarith only [pl, pu]
    · norm_num [Grid.Holds, Grid.S, decimals]
      constructor <;> linarith only [ll, lu]
    · norm_num [Grid.Holds, Grid.S, decimals]
      constructor <;> linarith only [mem.1, mem.2]
    all_goals norm_num [Grid.Holds, Grid.S, point, decimals, fit27]
  norm_num [fit27] at phase ⊢
  constructor <;> linarith only [mem.1, mem.2, phase.1, phase.2]

end SDM.Oscillation
end
end

-- CycleFinal
section
/-! ## Periods and sharp attraction thresholds for both fitted systems -/
noncomputable section
open Set Real MeasureTheory Filter SDM.Switching SDM.AEModel SDM.AEStability
open SDM.Excursion SDM.Shooting SDM.Endpoint SDM.Cert
open scoped Topology
namespace SDM.Oscillation

/-- The two intervals on each line enclose the critical maximum lag
and the limiting period of the small periodic solutions, in minutes. -/
theorem periodic_windows :
    PeriodTest fit7 63.311624355931 63.311624355932 24 174.33000751015194 174.33000751015434 ∧
    PeriodTest fit27 224.613093940801 224.613093940802 88 624.46963335698370 624.46963335698610 := by
  obtain ⟨⟨uniq7,left⟩,⟨uniq27,right⟩⟩ := sharp_global_windows
  refine ⟨⟨uniq7,?_⟩,⟨uniq27,?_⟩⟩
  · intro B C eq
    obtain ⟨τ,mem,w⟩ := left B C eq
    exact ⟨τ,mem,period_range valid7 (by norm_num [fit7]) eq (signs7 eq) mem w
      (fun ht flat => period7 eq mem ht flat)⟩
  · intro B C eq
    obtain ⟨τ,mem,w⟩ := right B C eq
    exact ⟨τ,mem,period_range valid27 (by norm_num [fit27]) eq (signs27 eq) mem w
      (fun ht flat => period27 eq mem ht flat)⟩

end SDM.Oscillation
end
end
```

</details>
