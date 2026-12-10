import Mathlib

/-!
# Global stability of the endemic state in the reduced prion model with general incidence

Formal statement of the biology problem `prion-general-incidence-global-stability`
(https://lefttosolve.com/biology/p/prion-general-incidence-global-stability).

## The model

With `k = 1 / gamma`, `p >= 0` and `f(I) = tau / (1 + omega * Mp * I)`, the limiting
(asymptotically autonomous, `eps_p = 0`) system of the exact moment reduction of the prion
growth-fragmentation equation (Gabriel 2015, equation (13)) with polymerisation `tau * x` and
fragmentation `beta * x ^ gamma` is

  V' = lambda - V * (delta + f (W ^ (k * p) * Q) * W ^ k * Q)
  W' = gamma * W * (f (W ^ (k * p) * Q) * V - mu * W)
  Q' = mu * Q * (W - 1)

on the positive orthant `V > 0`, `W > 0`, `Q > 0`. Here `Mp` is the `p`-th moment of the polymer
distribution of the limiting reduction: a nonnegative constant of the equations, entering only
through the product `omega * Mp`. The power is the real power of a positive base,
`Real.rpow W (p / gamma)`; it is written `W ^ (p / gamma)` in the text.

## The statement

`R0 = lambda * tau / (delta * mu)`. For `R0 > 1` the endemic equilibrium is `(Vinf, 1, Qinf)` with

  Vinf = (mu + lambda * omega * Mp) / (tau + delta * omega * Mp),
  Qinf = (R0 - 1) / (tau / delta + omega * Mp),

which is the point where `f Qinf * Vinf = mu` and `lambda = Vinf * (delta + f Qinf * Qinf)`.

The theorem states that for every legal parameter set (`gamma, lambda, delta, tau, mu > 0` and
`omega, Mp, p >= 0`) with `R0 > 1`, the endemic equilibrium is globally asymptotically stable on
the positive orthant: Lyapunov stable there, and globally attracting (every forward solution with
positive initial data converges to it as `t` tends to infinity).

## What is known and what is open

Gabriel (Math. Biosci. Eng. 12 (2015) 789-801, doi:10.3934/mbe.2015.12.789, arXiv:1406.1807)
proves that the disease-free state is globally asymptotically stable for `R0 <= 1`, that the
endemic state is locally stable for `R0 > 1`, and that it is globally asymptotically stable when
`p >= 1` and `delta >= mu`, where the system is cooperative. The statement above is the full
conjecture, so outside those parameter sets it is exactly the open question; proving it settles
the problem positively, and a periodic solution at legal parameters with `R0 > 1` (the problem's
"otherwise" branch) refutes it, since a periodic solution is a forward solution with positive data
that does not converge to the equilibrium.

## Formalization conventions

A solution is an integral curve of the vector field on `[0, infinity)` (`IsIntegralCurveOn` with
`Set.Ici 0`) that stays in the positive orthant. Existence, uniqueness and forward completeness of
solutions are not asserted here; they are hypotheses of every curve quantified over, so the
statement is about the dynamics of the model and not about the existence theory. Stability and
convergence are measured with the product metric on `R x R x R`: `dist` is the Euclidean-type
product distance `sqrt ((V - V')^2 + (W - W')^2 + (Q - Q')^2)` up to the usual definition of the
product metric, and convergence is `Tendsto` along `atTop`.
-/

namespace Bio.prion_general_incidence_global_stability

/-- The state space `V x W x Q` of the reduced model. -/
abbrev State : Type := ℝ × ℝ × ℝ

/-- The parameters of one instance of the reduced prion model.

* `gamma` is the fragmentation exponent, `k = 1 / gamma` the exponent `k` of the text;
* `lambda` is the inflow, `delta` the degradation rate of `V`, `tau` the polymerisation rate;
* `omega` is the saturation constant of the incidence and `Mp` the `p`-th moment;
* `mu` is the fragmentation (removal) rate of `W`;
* `p` is the moment order of the incidence, `p >= 0`. -/
structure Params where
  gamma : ℝ
  lambda : ℝ
  delta : ℝ
  tau : ℝ
  omega : ℝ
  mu : ℝ
  Mp : ℝ
  p : ℝ

/-- The legal range of the parameters: the rates are positive, the saturation, the moment and the
moment order are nonnegative. -/
def Params.Legal (P : Params) : Prop :=
  0 < P.gamma ∧ 0 < P.lambda ∧ 0 < P.delta ∧ 0 < P.tau ∧ 0 ≤ P.omega ∧ 0 < P.mu ∧
    0 ≤ P.Mp ∧ 0 ≤ P.p

/-- The positive orthant, the domain of the model. -/
def InOrthant (x : State) : Prop :=
  0 < x.1 ∧ 0 < x.2.1 ∧ 0 < x.2.2

/-- `W ^ (k * p) * Q` with `k = 1 / gamma`, the argument of the incidence `f`; the power is the
real power of the positive base `W`. -/
noncomputable def incidenceArg (P : Params) (x : State) : ℝ :=
  Real.rpow x.2.1 (P.p / P.gamma) * x.2.2

/-- The saturating incidence `f(I) = tau / (1 + omega * Mp * I)`. -/
noncomputable def incidence (P : Params) (I : ℝ) : ℝ :=
  P.tau / (1 + P.omega * P.Mp * I)

/-- `f (W ^ (k * p) * Q) * W ^ k`, the factor that multiplies `Q` in the equation for `V` and `V`
in the equation for `W` (the two occurrences of the incidence in the system). -/
noncomputable def incidenceTimesPower (P : Params) (x : State) : ℝ :=
  incidence P (incidenceArg P x) * Real.rpow x.2.1 (1 / P.gamma)

/-- The vector field of the reduced model on `State`. -/
noncomputable def field (P : Params) (x : State) : State :=
  ( P.lambda - x.1 * (P.delta + incidenceTimesPower P x * x.2.2),
    P.gamma * x.2.1 * (incidence P (incidenceArg P x) * x.1 - P.mu * x.2.1),
    P.mu * x.2.2 * (x.2.1 - 1) )

/-- A forward solution of the model: an integral curve on `[0, infinity)` that stays in the
positive orthant. -/
def ForwardSolution (P : Params) (x : ℝ → State) : Prop :=
  IsIntegralCurveOn x (fun _ : ℝ => field P) (Set.Ici 0) ∧ ∀ t ∈ Set.Ici 0, InOrthant (x t)

/-- The basic reproduction number `R0 = lambda * tau / (delta * mu)`. -/
noncomputable def R0 (P : Params) : ℝ :=
  P.lambda * P.tau / (P.delta * P.mu)

/-- The `V`-coordinate of the endemic equilibrium. -/
noncomputable def Vinf (P : Params) : ℝ :=
  (P.mu + P.lambda * P.omega * P.Mp) / (P.tau + P.delta * P.omega * P.Mp)

/-- The `Q`-coordinate of the endemic equilibrium. -/
noncomputable def Qinf (P : Params) : ℝ :=
  (R0 P - 1) / (P.tau / P.delta + P.omega * P.Mp)

/-- The endemic equilibrium `(Vinf, 1, Qinf)`. -/
noncomputable def endemic (P : Params) : State :=
  (Vinf P, 1, Qinf P)

/-- Lyapunov stability of the endemic equilibrium on the positive orthant: for every `eps > 0`
there is `delta > 0` such that every forward solution with positive data starting within `delta`
of the equilibrium stays within `eps` of it for all `t >= 0`. -/
def LyapunovStable (P : Params) : Prop :=
  ∀ eps : ℝ, 0 < eps → ∃ d : ℝ, 0 < d ∧
    ∀ x : ℝ → State, ForwardSolution P x → dist (x 0) (endemic P) < d →
      ∀ t ∈ Set.Ici 0, dist (x t) (endemic P) < eps

/-- Global attraction of the endemic equilibrium on the positive orthant: every forward solution
with positive data converges to it as `t` tends to infinity. -/
def GloballyAttracting (P : Params) : Prop :=
  ∀ x : ℝ → State, ForwardSolution P x →
    Filter.Tendsto x Filter.atTop (nhds (endemic P))

/-- Global asymptotic stability of the endemic equilibrium on the positive orthant. -/
def GloballyAsymptoticallyStable (P : Params) : Prop :=
  LyapunovStable P ∧ GloballyAttracting P

/-- **The statement.** For every legal parameter set of the reduced prion model with
`R0 = lambda * tau / (delta * mu) > 1`, the endemic equilibrium `(Vinf, 1, Qinf)` is globally
asymptotically stable on the positive orthant: Lyapunov stable there, and the limit of every
forward solution with positive initial data. Gabriel (2015) proved the cases `p >= 1` and
`delta >= mu`; the statement covers all legal parameters, so the case `p < 1` or `delta < mu` is
the open part. A periodic solution at legal parameters with `R0 > 1` refutes it. -/
theorem statement : ∀ P : Params, P.Legal → 1 < R0 P → GloballyAsymptoticallyStable P := by
  sorry

end Bio.prion_general_incidence_global_stability
