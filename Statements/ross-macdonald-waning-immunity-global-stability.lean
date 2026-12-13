import Mathlib

/-!
# Global asymptotic stability of the endemic equilibrium of the Ross-Macdonald SIRS-SI model with
waning immunity

Formal statement of the biology problem `ross-macdonald-waning-immunity-global-stability`
(https://lefttosolve.com/biology/p/ross-macdonald-waning-immunity-global-stability).

## The model

The age-integrated ODE (equation (4) of Djaoue, Richard, Perasso and Damakoa, *Global stability in
an age-structured SIRS malaria transmission model*, Nonlinear Anal. Real World Appl. (2026),
doi:10.1016/j.nonrwa.2026.104716, arXiv:2603.15201) is

  S_h' = Lambda_h - beta_v I_v S_h - mu_h S_h + r2 R_h
  I_h' = beta_v I_v S_h - (mu_h + delta + r1) I_h
  R_h' = r1 I_h - (r2 + mu_h) R_h
  S_v' = Lambda_v - beta_h S_v I_h - mu_v S_v
  I_v' = beta_h S_v I_h - mu_v I_v

with `Lambda_h, Lambda_v, beta_h, beta_v, mu_h, mu_v, r1, r2 > 0` and `delta >= 0` (disease-induced
death). The state is `(S_h, I_h, R_h, S_v, I_v)` and the feasible region is its interior, where all
five components are positive.

## The statement

`R0` is the basic reproduction number of the model, the spectral radius of the next-generation
matrix at the disease-free state `(Lambda_h / mu_h, 0, 0, Lambda_v / mu_v, 0)`:

  R0 = sqrt (beta_h * beta_v * Lambda_h * Lambda_v / (mu_h * mu_v^2 * (mu_h + delta + r1))),

which is the standard Ross-Macdonald threshold (the square root appears because the two infected
compartments alternate; equivalently `R0^2` is the product of the two next-generation entries).

For `R0 > 1` there is a unique endemic equilibrium `E*` and it is globally asymptotically stable in
the interior of the feasible region. The theorem states exactly that: a unique interior zero of the
vector field, and Lyapunov stability plus global attraction of every such zero (which is `E*`).

## What is known and what is open

Djaoue, Richard, Perasso and Damakoa prove uniqueness of `E*` for `R0 > 1` (their Theorem 7) and
local stability (Theorem 8, written for `r2 = 0`); they point out gaps in earlier global-stability
arguments (Niger and Gumel 2008; Roop-O and coauthors), and their simulations suggesting global
stability concern the age-structured PDE, not this ODE. Whether `E*` is globally asymptotically
stable for `r2 > 0` is open; `delta = 0` is the first target. A counterexample would be parameters
with `r2 > 0`, `R0 > 1` at which `E*` is unstable or coexists with a periodic orbit, so a periodic
solution in the interior refutes the statement.

## Formalization conventions

* A solution is an integral curve of the vector field on `[0, infinity)` (`IsIntegralCurveOn` with
  `Set.Ici 0`) that stays in the interior of the feasible region. Existence, uniqueness and forward
  completeness are not asserted: they are part of what is quantified over.
* The interior of the feasible region is `{x | 0 < x i for all i}`; the nonnegativity of the total
  host population is not part of the statement, exactly as in the problem, which asks about the
  interior.
* The endemic equilibrium is characterized by its defining equations (`field P e = 0` with `e` in
  the interior) instead of by a closed formula for its coordinates, and the statement includes
  existence and uniqueness of that point, so it is not vacuous.
* Stability and convergence use the product metric on `R^5` (the supremum norm). All norms on a
  finite-dimensional space are equivalent, so which one is used does not change the notions of
  Lyapunov stability and convergence; the product metric is the one Mathlib gives the coordinate
  space.
-/

namespace Bio.ross_macdonald_waning_immunity_global_stability

/-- The state `(S_h, I_h, R_h, S_v, I_v)` of the model, as the five coordinates. -/
abbrev State : Type := Fin 5 → ℝ

/-- The parameters of one instance of the model: the recruitments, the transmission rates, the
death rates, the disease-induced death rate, the recovery rate and the waning rate. -/
structure Params where
  Lamh : ℝ
  Lamv : ℝ
  betah : ℝ
  betav : ℝ
  muh : ℝ
  muv : ℝ
  delt : ℝ
  r1 : ℝ
  r2 : ℝ

/-- The legal range of the parameters: the recruitments, the transmission rates, the death rates,
the recovery rate and the waning rate are positive; the disease-induced death rate is nonnegative.
-/
def Params.Legal (P : Params) : Prop :=
  0 < P.Lamh ∧ 0 < P.Lamv ∧ 0 < P.betah ∧ 0 < P.betav ∧ 0 < P.muh ∧ 0 < P.muv ∧
    0 ≤ P.delt ∧ 0 < P.r1 ∧ 0 < P.r2

/-- The interior of the feasible region: all five components positive. -/
def InInterior (x : State) : Prop := ∀ i : Fin 5, 0 < x i

/-- The vector field of the model, in the order `S_h, I_h, R_h, S_v, I_v`. -/
noncomputable def field (P : Params) (x : State) : State :=
  ![ P.Lamh - P.betav * x 4 * x 0 - P.muh * x 0 + P.r2 * x 2,
     P.betav * x 4 * x 0 - (P.muh + P.delt + P.r1) * x 1,
     P.r1 * x 1 - (P.r2 + P.muh) * x 2,
     P.Lamv - P.betah * x 3 * x 1 - P.muv * x 3,
     P.betah * x 3 * x 1 - P.muv * x 4 ]

/-- The basic reproduction number `R0`, the spectral radius of the next-generation matrix at the
disease-free state: `R0^2 = beta_h beta_v Lambda_h Lambda_v / (mu_h mu_v^2 (mu_h + delta + r1))`. -/
noncomputable def R0 (P : Params) : ℝ :=
  Real.sqrt (P.betah * P.betav * P.Lamh * P.Lamv /
    (P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1)))

/-- An endemic equilibrium: a zero of the vector field in the interior of the feasible region. -/
def EndemicEq (P : Params) (e : State) : Prop :=
  field P e = 0 ∧ InInterior e

/-- A forward solution of the model: an integral curve on `[0, infinity)` that stays in the
interior of the feasible region. -/
def ForwardSolution (P : Params) (x : ℝ → State) : Prop :=
  IsIntegralCurveOn x (fun _ : ℝ => field P) (Set.Ici 0) ∧ ∀ t ∈ Set.Ici 0, InInterior (x t)

/-- Lyapunov stability of the point `e` in the interior: for every `eps > 0` there is `d > 0` such
that every forward solution starting within `d` of `e` stays within `eps` of `e` for all
`t >= 0`. -/
def LyapunovStable (P : Params) (e : State) : Prop :=
  ∀ eps : ℝ, 0 < eps → ∃ d : ℝ, 0 < d ∧
    ∀ x : ℝ → State, ForwardSolution P x → dist (x 0) e < d →
      ∀ t ∈ Set.Ici 0, dist (x t) e < eps

/-- Global attraction of the point `e`: every forward solution converges to `e`. -/
def GloballyAttracting (P : Params) (e : State) : Prop :=
  ∀ x : ℝ → State, ForwardSolution P x → Filter.Tendsto x Filter.atTop (nhds e)

/-- Global asymptotic stability of the point `e`. -/
def GloballyAsymptoticallyStable (P : Params) (e : State) : Prop :=
  LyapunovStable P e ∧ GloballyAttracting P e

/-- **The statement.** For every legal parameter set of the Ross-Macdonald SIRS-SI model with
waning immunity and `R0 > 1`, there is a unique endemic equilibrium `E*` in the interior of the
feasible region, and it is globally asymptotically stable there. The `r2 > 0` case is the open
part; a periodic solution in the interior at such parameters refutes the statement. -/
theorem statement : ∀ P : Params, P.Legal → 1 < R0 P →
    (∃! e : State, EndemicEq P e) ∧ ∀ e : State, EndemicEq P e → GloballyAsymptoticallyStable P e := by
  sorry

end Bio.ross_macdonald_waning_immunity_global_stability
