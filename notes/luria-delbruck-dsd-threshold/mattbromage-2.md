# Formalization: single crossing of psi_g(m) and psi_g(n), with an explicit bracket, the board thresholds gamma_i, and their convergence to 0

A supplementary note for maintainer review on the problem
`luria-delbruck-dsd-threshold` (the Luria–Delbrück threshold problem of Pakes,
*Axioms* **11**(11) (2022) 584). It formalizes the single-crossing theorem
stated in desk note #9481, verified and sharpened in #9507, and handed off as
a formalization target in #9509; later revisions add the formal derivation of
board subgoal #1 (`gamma_i_unique`) and of board subgoal #3
(`gamma_i_tendsto_zero`). This note adds no proof file, no statement file, no
change to existing evidence, and claims no formal settlement of the problem;
the statement (#4) and the proof of the main statement (#6) remain the
contribution of record. It is complementary to desk note #692: that note
treats high differences of the thresholds and reciprocal-power mixture
enclosures, a different object; nothing here duplicates it.

## The theorem (single crossing, real parameters)

Fix reals 0 < m < n and write, for g > 0,

    psi_g(x) = x * (x^(-g) - (x+1)^(-g)),
    a = log(1 + 1/m),   b = log(1 + 1/n),
    L = log((n+1)/(m+1)),   U = log(n/m),   D = log(n*b / (m*a)).

Then there is exactly one g* in (0,1) with psi_g*(m) = psi_g*(n), and it lies
in the explicit bracket

    D/U  <  g*  <  2D/(L+U).

Moreover, for every g > 0: psi_g(n) < psi_g(m) if and only if g* < g — the
smaller index wins exactly past the crossing.

The embedded Lean file proves exactly these two statements (theorems
`single_crossing` and `smaller_index_wins`), together with the supporting
identities they rest on: the ratio identity log(psi_g(m)/psi_g(n)) =
log(m/n) + L*g + log(exp(a*g) - 1) - log(exp(b*g) - 1) for g > 0
(`log_ratio`), the derivative sandwich (L+U)/2 < (log R)' < U
(`slope_sandwich`), the endpoint behavior at 0 and 1 (`Hval_tendsto_zero`,
`Hval_one`), strict monotonicity of the log-ratio on (0, infinity)
(`Hval_strictMonoOn`), and the auxiliary monotonicity of x*log(1+1/x)
(`xlog_strictMono`), which gives D > 0 (`DVal_pos`).

## The board thresholds (subgoal gamma_i_unique)

For every natural number i there is exactly one positive real gamma with
psi_gamma(i+1) = psi_gamma(i+2) — board subgoal #1 (`gamma_i_unique`). The
embedded file proves it (theorem `gamma_i_unique (i : ℕ) : ∃! γ : ℝ,
0 < γ ∧ psi γ ((i : ℝ) + 1) = psi γ ((i : ℝ) + 2)`) by packaging the two
theorems above at (m, n) = (i+1, i+2): the crossing point g* from
`single_crossing` exists, lies in (0,1), and is unique there; and
`smaller_index_wins` excludes any solution gamma ≥ 1, since past the crossing
the larger argument strictly wins. The file also defines the threshold
function itself (`noncomputable def gamma`, via `Classical.choose`) and its
defining property (`gamma_spec`), as a base for board subgoals #2–#4; of
these, subgoal #3 is proved below, and #2 and #4 remain open.

## Convergence to 0 (subgoal gamma_i_tendsto_zero)

The threshold function converges to 0. The embedded file proves

    theorem gamma_i_tendsto_zero : Filter.Tendsto gamma Filter.atTop (nhds 0)

by squeezing 0 < gamma i ≤ 3/(i+1). The upper bound is the right half of the
bracket D/U < g* < 2D/(L+U), applied to the consecutive pair (i+1, i+2), made
fully explicit and machine-checked:

- The kernel Fnval(x) = x*log(1+1/x) has derivative log(1+1/x) - 1/(x+1),
  which is decreasing on (0, infinity) (`hasDerivAt_Fnval`,
  `Fnval_deriv_antitone` — via s = (x-y)/(x*(y+1)), the identity
  (1+1/x) = (1+1/y)*(1-s), and log(1-s) ≤ -s).
- The mean value theorem then gives Fnval(m+1) - Fnval(m) ≤ Fnval'(m)
  ≤ 1/m - 1/(m+1) = 1/(m*(m+1)) (`Fnval_delta`), and the pointwise bound
  log(1+1/t) ≥ 1/(t+1) (`log_lower_bound`) gives m/(m+1) ≤ Fnval(m)
  (`Fnval_lower`). Hence the log-difference obeys
  DVal m (m+1) = log(Fnval(m+1)/Fnval(m)) ≤ log(1 + 1/m^2) ≤ 1/m^2
  (`DVal_consec_le`).
- The denominator side obeys LVal + UVal ≥ aVal m + bVal (m+1) ≥ 2/(m+2)
  (`aVal_bVal_lower`, again from log(1+1/t) ≥ 1/(t+1)).
- Combining the two lines: 2*DVal(i+1,i+2)/(LVal+UVal) ≤ 3/(i+1)
  (`upper_consec`), and since gamma i lies below that bracket,
  gamma i ≤ 3/(i+1) (`gamma_le_three`).
- The squeeze (`tendsto_of_tendsto_of_tendsto_of_le_of_le'`) between the
  constant 0 and 3/(i+1) → 0 finishes the proof.

No numerics are appealed to anywhere: every inequality is machine-checked,
and the proved statement is exactly the board statement.

## Verification

The embedded file (about 1090 lines) was compiled with the Lean 4.33.1
toolchain against Mathlib v4.33.1: zero errors, zero warnings. It contains no
`sorry`, no `native_decide`, no `#eval`, no `axiom` declarations and no
metaprogramming, and imports Mathlib only. An axiom audit (`#print axioms`)
reports, for the main theorems `single_crossing`, `smaller_index_wins`,
`gamma_i_unique`, `gamma_spec`, `Fnval_deriv_antitone`, `DVal_consec_le`,
`upper_consec`, `gamma_le_three` and `gamma_i_tendsto_zero`,

    [propext, Classical.choice, Quot.sound]

— the three standard axioms and nothing else.

## Relation to the board

Board subgoals #1 (`gamma_i_unique`) and #3 (`gamma_i_tendsto_zero`) are
formally derived above, as note-only supplements; whether they count toward
the board is the maintainers' call. Board subgoal #2 (antitonicity) remains
open and unclaimed, as does #4 (unimodality); the bracket D/U < g* < 2D/(L+U)
gives a rigorous a priori interval for each gamma_i, and `gamma`/`gamma_spec`
give the threshold function as a starting point for that work. The
smaller-index-wins characterization is the comparison rule behind the
monotonicity claims in #2.

The formalization builds on desk notes #9481 and #9507 (see the `Builds-on`
line of the pull request): those notes state the crossing theorem
analytically; this note machine-checks it.```lean
import Mathlib

set_option autoImplicit false

noncomputable section

open Real Filter Topology Set

namespace LuriaCrossExt

/-!
# The single-crossing extension (formalization of desk note #9481, verified in #9507)

For real 0 < m < n and g > 0, with psi g x = x * (x^(-g) - (x+1)^(-g)),
the ratio R(g) = psi g m / psi g n crosses 1 exactly once, at a unique
g* in (0,1), and the crossing has an explicit bracket from the logarithmic
slope bounds. This file formalizes the real-variable argument; the
irrationality corollary for integer indices lives in the separate Lean
theorem rational_distinct (PR #692) and is not duplicated here.
-/

/-- The Lea-Coulson kernel: psi g x = x * (x^(-g) - (x+1)^(-g)). -/
def psi (g x : ℝ) : ℝ := x * (x ^ (-g) - (x + 1) ^ (-g))

/-- a = log(1 + 1/m), the log-step of the smaller index. -/
def aVal (m : ℝ) : ℝ := log (1 + 1 / m)

/-- b = log(1 + 1/n), the log-step of the larger index. -/
def bVal (n : ℝ) : ℝ := log (1 + 1 / n)

/-- L = log((n+1)/(m+1)). -/
def LVal (m n : ℝ) : ℝ := log ((n + 1) / (m + 1))

/-- U = log(n/m). -/
def UVal (m n : ℝ) : ℝ := log (n / m)

/-- D = log(n*b/(m*a)); positive for 0 < m < n. -/
def DVal (m n : ℝ) : ℝ := log (n * bVal n / (m * aVal m))

/-- The building block F g t = t / (1 - exp(-g*t)) of the logarithmic derivative. -/
def Fval (g t : ℝ) : ℝ := t / (1 - exp (-g * t))

/-- The logarithm of the ratio, in expanded form:
    H g = log(m/n) + L*g + log(exp(a*g)-1) - log(exp(b*g)-1). -/
def Hval (m n g : ℝ) : ℝ :=
  log (m / n) + LVal m n * g + log (exp (aVal m * g) - 1) - log (exp (bVal n * g) - 1)

/-- H extended by its limit -D at 0, so that the mean value theorem applies on [0, g*]. -/
def Hext (m n : ℝ) : ℝ → ℝ :=
  fun g => if g = 0 then -DVal m n else Hval m n g

section Basic

variable {m n : ℝ}

theorem psi_pos {g x : ℝ} (hg : 0 < g) (hx : 0 < x) : 0 < psi g x := by
  have h1 : (x + 1) ^ (-g) < x ^ (-g) := by
    rw [rpow_def_of_pos (by linarith : (0:ℝ) < x + 1), rpow_def_of_pos hx, exp_lt_exp]
    have := log_lt_log hx (by linarith : x < x + 1)
    nlinarith
  have h2 : 0 < x ^ (-g) - (x + 1) ^ (-g) := sub_pos.mpr h1
  exact mul_pos hx h2

theorem aVal_pos (hm : 0 < m) : 0 < aVal m :=
  log_pos (by linarith [div_pos zero_lt_one hm])

theorem bVal_pos (hn : 0 < n) : 0 < bVal n :=
  log_pos (by linarith [div_pos zero_lt_one hn])

theorem aVal_lt_bVal (hm : 0 < m) (hn : m < n) : bVal n < aVal m := by
  have hn0 : (0:ℝ) < n := by linarith
  have h1 : 1 / n < 1 / m := (one_div_lt_one_div hn0 hm).mpr hn
  have h2 : (0:ℝ) < 1 + 1 / n := by linarith [div_pos zero_lt_one hn0]
  have h3 : (1:ℝ) + 1 / n < 1 + 1 / m := by linarith
  exact log_lt_log h2 h3

theorem UVal_pos (hm : 0 < m) (hn : m < n) : 0 < UVal m n :=
  log_pos ((one_lt_div hm).mpr hn)

theorem LVal_pos (hm : 0 < m) (hn : m < n) : 0 < LVal m n := by
  apply log_pos
  rw [one_lt_div (by linarith : (0:ℝ) < m + 1)]
  linarith

/-- The identity U + b - a = L behind the ratio identity. -/
theorem U_add_b_sub_a (hm : 0 < m) (hn : m < n) : UVal m n + bVal n - aVal m = LVal m n := by
  have hn0 : (0:ℝ) < n := by linarith
  have hm1 : (0:ℝ) < m + 1 := by linarith
  have hn1 : (0:ℝ) < n + 1 := by linarith
  have hmm : m ≠ 0 := ne_of_gt hm
  have hnn : n ≠ 0 := ne_of_gt hn0
  have h1 : (1:ℝ) + 1 / n = (n + 1) / n := by field_simp
  have h2 : (1:ℝ) + 1 / m = (m + 1) / m := by field_simp
  simp only [UVal, LVal, aVal, bVal, h1, h2]
  rw [← log_mul (by positivity) (by positivity),
    ← log_div (by positivity) (by positivity)]
  congr 1
  field_simp

end Basic

section Ratio

variable {m n : ℝ}

/-- Core factoring: log psi g t = (1-g) log t + log(exp(a t * g) - 1) - a t * g
    where a t = log(1 + 1/t) is the log-step at t. -/
lemma log_psi_factor {t g : ℝ} (ht : 0 < t) (hg : 0 < g) :
    log (psi g t) = (1 - g) * log t + log (exp (aVal t * g) - 1) - aVal t * g := by
  have ht0 : t ≠ 0 := ne_of_gt ht
  have hA : log ((t + 1) / t) = aVal t := by
    simp only [aVal]; congr 1; field_simp
  have hstep : psi g t = t * t ^ (-g) * (1 - ((t + 1) / t) ^ (-g)) := by
    simp only [psi]
    have hd : ((t + 1) / t) ^ (-g) = (t + 1) ^ (-g) / t ^ (-g) :=
      div_rpow (by linarith) (by linarith) _
    have hne : t ^ (-g) ≠ 0 := ne_of_gt (rpow_pos_of_pos ht _)
    rw [hd]; field_simp
  have hfac : (1:ℝ) - ((t + 1) / t) ^ (-g)
      = exp (-(aVal t * g)) * (exp (aVal t * g) - 1) := by
    have hpos : (0:ℝ) < (t + 1) / t := by positivity
    rw [rpow_def_of_pos hpos, hA]
    have harg : aVal t * -g = -(aVal t * g) := by ring
    rw [harg, exp_neg]; field_simp
  rw [hstep, hfac]
  have hne2 : t ^ (-g) ≠ 0 := ne_of_gt (rpow_pos_of_pos ht _)
  have hne3 : exp (-(aVal t * g)) ≠ 0 := exp_ne_zero _
  have hne4 : exp (aVal t * g) - 1 ≠ 0 := by
    have : 0 < aVal t * g := mul_pos (aVal_pos ht) hg
    have := one_lt_exp_iff.mpr this
    linarith
  rw [log_mul (mul_ne_zero ht0 hne2) (mul_ne_zero hne3 hne4),
    log_mul ht0 hne2,
    log_mul hne3 hne4,
    log_rpow ht, log_exp]
  ring

/-- log of the ratio in expanded form, for g > 0. -/
theorem log_ratio {g : ℝ} (hm : 0 < m) (hn : m < n) (hg : 0 < g) :
    log (psi g m / psi g n) = Hval m n g := by
  have hn0 : (0:ℝ) < n := by linarith
  have hpm : psi g m ≠ 0 := ne_of_gt (psi_pos hg hm)
  have hpn : psi g n ≠ 0 := ne_of_gt (psi_pos hg hn0)
  rw [log_div hpm hpn, log_psi_factor hm hg, log_psi_factor hn0 hg]
  rw [show aVal n = bVal n from rfl]
  simp only [Hval]
  have h1 : log (m / n) = log m - log n := log_div (ne_of_gt hm) (ne_of_gt hn0)
  have hkey : (log m - log n + aVal m - bVal n + LVal m n) * g = 0 := by
    have h2 : log (n / m) = log n - log m := log_div (ne_of_gt hn0) (ne_of_gt hm)
    have h3 : LVal m n = UVal m n + bVal n - aVal m := (U_add_b_sub_a hm hn).symm
    have h4 : log m - log n + aVal m - bVal n + LVal m n = 0 := by
      rw [h3]
      simp only [UVal, h2]
      ring
    rw [h4]; ring
  nlinarith [h1, hkey]

/-- The ratio identity: psi g m / psi g n = (m/n) * exp(L*g) * (exp(a*g)-1) / (exp(b*g)-1). -/
theorem ratio_identity {g : ℝ} (hm : 0 < m) (hn : m < n) (hg : 0 < g) :
    psi g m / psi g n =
      (m / n) * exp (LVal m n * g) * (exp (aVal m * g) - 1) / (exp (bVal n * g) - 1) := by
  have hn0 : (0:ℝ) < n := by linarith
  have hpm : 0 < psi g m := psi_pos hg hm
  have hpn : 0 < psi g n := psi_pos hg hn0
  have hz3 : exp (aVal m * g) - 1 ≠ 0 := by
    have : 0 < aVal m * g := mul_pos (aVal_pos hm) hg
    have := one_lt_exp_iff.mpr this
    linarith
  have hz4 : exp (bVal n * g) - 1 ≠ 0 := by
    have : 0 < bVal n * g := mul_pos (bVal_pos hn0) hg
    have := one_lt_exp_iff.mpr this
    linarith
  have hR : 0 < (m / n) * exp (LVal m n * g) * (exp (aVal m * g) - 1) / (exp (bVal n * g) - 1) := by
    apply div_pos
    · have h1 : 0 < exp (LVal m n * g) := exp_pos _
      have h2 : 0 < (m / n : ℝ) := div_pos hm hn0
      have h3 : 0 < (m / n : ℝ) * exp (LVal m n * g) := mul_pos h2 h1
      exact mul_pos h3 (by linarith [one_lt_exp_iff.mpr (mul_pos (aVal_pos hm) hg)])
    · linarith [one_lt_exp_iff.mpr (mul_pos (bVal_pos hn0) hg)]
  have hRlog : log ((m / n) * exp (LVal m n * g) * (exp (aVal m * g) - 1)
      / (exp (bVal n * g) - 1)) = Hval m n g := by
    have hz1 : (m / n : ℝ) ≠ 0 := div_ne_zero (ne_of_gt hm) (ne_of_gt hn0)
    have hz2 : exp (LVal m n * g) ≠ 0 := exp_ne_zero _
    rw [log_div (mul_ne_zero (mul_ne_zero hz1 hz2) hz3) hz4,
      log_mul (mul_ne_zero hz1 hz2) hz3,
      log_mul hz1 hz2, log_exp]
    simp only [Hval]
  have h1 : log (psi g m / psi g n)
      = log ((m / n) * exp (LVal m n * g) * (exp (aVal m * g) - 1)
        / (exp (bVal n * g) - 1)) := by
    rw [log_ratio hm hn hg, hRlog]
  rw [← exp_log (div_pos hpm hpn), h1]
  exact exp_log hR

end Ratio

section Derivative

variable {m n : ℝ}

lemma Fval_hasDerivAt {g t : ℝ} (hg : 0 < g) (ht : 0 < t) :
    HasDerivAt (Fval g) ((1 - (1 + g * t) * exp (-(g * t))) / (1 - exp (-(g * t))) ^ 2) t := by
  have hz : (0:ℝ) < g * t := mul_pos hg ht
  have hE2 : exp (-g * t) < 1 := by
    rw [exp_lt_one_iff]
    have hneg : -g * t = -(g * t) := by ring
    linarith
  have hden : (1:ℝ) - exp (-g * t) ≠ 0 := by linarith
  have h1 : HasDerivAt (fun y : ℝ => exp (-g * y)) (exp (-g * t) * (-g * 1)) t :=
    ((hasDerivAt_id t).const_mul (-g)).exp
  have h3 : HasDerivAt (fun y : ℝ => 1 - exp (-g * y)) (0 - exp (-g * t) * (-g * 1)) t :=
    (hasDerivAt_const t (1:ℝ)).sub h1
  have h4 : HasDerivAt (fun y : ℝ => y / (1 - exp (-g * y)))
      ((1 * (1 - exp (-g * t)) - t * (0 - exp (-g * t) * (-g * 1))) / (1 - exp (-g * t)) ^ 2) t :=
    (hasDerivAt_id t).div h3 hden
  have hval : (1 * (1 - exp (-g * t)) - t * (0 - exp (-g * t) * (-g * 1)))
      / (1 - exp (-g * t)) ^ 2
      = (1 - (1 + g * t) * exp (-(g * t))) / (1 - exp (-(g * t))) ^ 2 := by
    have hbridge : -g * t = -(g * t) := by ring
    rw [hbridge]
    ring
  rw [← hval]
  exact h4

/-- Derivative of F g at t > 0: (1 - (1+z) e^{-z}) / (1 - e^{-z})^2 with z = g*t. -/
theorem Fval_deriv {g t : ℝ} (hg : 0 < g) (ht : 0 < t) :
    deriv (Fval g) t = (1 - (1 + g * t) * exp (-(g * t))) / (1 - exp (-(g * t))) ^ 2 :=
  (Fval_hasDerivAt hg ht).deriv

/-- sinh z > z for z > 0. -/
theorem sinh_gt_id {z : ℝ} (hz : 0 < z) : z < sinh z :=
  Real.self_lt_sinh_iff.mpr hz

/-- The upper slope bound for F: F' < 1, reducing to 1 - z < exp(-z). -/
theorem Fval_deriv_lt_one {g t : ℝ} (hg : 0 < g) (ht : 0 < t) :
    deriv (Fval g) t < 1 := by
  rw [Fval_deriv hg ht]
  have hz : (0:ℝ) < g * t := mul_pos hg ht
  have hE : exp (-(g*t)) < 1 := by rw [exp_lt_one_iff]; linarith
  have hE0 : 0 < exp (-(g*t)) := exp_pos _
  have hden : 0 < (1 - exp (-(g*t)))^2 := pow_pos (by linarith) 2
  rw [div_lt_one hden]
  have h1 : 1 - g*t < exp (-(g*t)) := by
    have := add_one_lt_exp (neg_ne_zero.mpr (ne_of_gt hz))
    linarith
  nlinarith

/-- The lower slope bound for F: F' > 1/2, reducing to sinh z > z. -/
theorem Fval_deriv_gt_half {g t : ℝ} (hg : 0 < g) (ht : 0 < t) :
    1 / 2 < deriv (Fval g) t := by
  rw [Fval_deriv hg ht]
  have hz : (0:ℝ) < g * t := mul_pos hg ht
  have hE : 0 < exp (-(g*t)) := exp_pos _
  have hE1 : exp (-(g*t)) < 1 := by rw [exp_lt_one_iff]; linarith
  have hden : 0 < (1 - exp (-(g*t)))^2 := pow_pos (by linarith) 2
  rw [lt_div_iff₀ hden]
  have hsinh : exp (g*t) - exp (-(g*t)) > 2 * (g*t) := by
    have := sinh_gt_id hz
    rw [Real.sinh_eq] at this
    linarith
  have hEmul : exp (-(g*t)) * exp (g*t) = 1 := by
    rw [← exp_add]; ring_nf; simp
  nlinarith

lemma Hval_hasDerivAt {g : ℝ} (hm : 0 < m) (hn : m < n) (hg : 0 < g) :
    HasDerivAt (Hval m n) (LVal m n + Fval g (aVal m) - Fval g (bVal n)) g := by
  have hn0 : (0:ℝ) < n := by linarith
  have ha : 0 < aVal m := aVal_pos hm
  have hb : 0 < bVal n := bVal_pos hn0
  have hne3 : exp (aVal m * g) - 1 ≠ 0 := by
    have := one_lt_exp_iff.mpr (mul_pos ha hg); linarith
  have hne4 : exp (bVal n * g) - 1 ≠ 0 := by
    have := one_lt_exp_iff.mpr (mul_pos hb hg); linarith
  have hu1 : HasDerivAt (fun y : ℝ => aVal m * y) (aVal m) g := by
    simpa using (hasDerivAt_id g).const_mul (aVal m)
  have hu2 : HasDerivAt (fun y : ℝ => exp (aVal m * y)) (exp (aVal m * g) * aVal m) g := by
    simpa using hu1.exp
  have hu3 : HasDerivAt (fun y : ℝ => exp (aVal m * y) - 1) (exp (aVal m * g) * aVal m) g :=
    hu2.sub_const (1:ℝ)
  have hla : HasDerivAt (fun y : ℝ => log (exp (aVal m * y) - 1))
      (exp (aVal m * g) * aVal m / (exp (aVal m * g) - 1)) g :=
    hu3.log hne3
  have hv1 : HasDerivAt (fun y : ℝ => bVal n * y) (bVal n) g := by
    simpa using (hasDerivAt_id g).const_mul (bVal n)
  have hv2 : HasDerivAt (fun y : ℝ => exp (bVal n * y)) (exp (bVal n * g) * bVal n) g := by
    simpa using hv1.exp
  have hv3 : HasDerivAt (fun y : ℝ => exp (bVal n * y) - 1) (exp (bVal n * g) * bVal n) g :=
    hv2.sub_const (1:ℝ)
  have hlb : HasDerivAt (fun y : ℝ => log (exp (bVal n * y) - 1))
      (exp (bVal n * g) * bVal n / (exp (bVal n * g) - 1)) g :=
    hv3.log hne4
  have hlin : HasDerivAt (fun y : ℝ => LVal m n * y) (LVal m n) g := by
    simpa using (hasDerivAt_id g).const_mul (LVal m n)
  have hfeq : Hval m n = (fun _ : ℝ => log (m / n)) + (fun y => LVal m n * y)
      + (fun y => log (exp (aVal m * y) - 1)) - (fun y => log (exp (bVal n * y) - 1)) := by
    ext y
    rfl
  have hchain : HasDerivAt (Hval m n)
      (0 + LVal m n + exp (aVal m * g) * aVal m / (exp (aVal m * g) - 1)
        - exp (bVal n * g) * bVal n / (exp (bVal n * g) - 1)) g := by
    rw [hfeq]
    exact ((hasDerivAt_const g (log (m / n))).add hlin).add hla |>.sub hlb
  have hFa : Fval g (aVal m) = aVal m * exp (aVal m * g) / (exp (aVal m * g) - 1) := by
    simp only [Fval]
    have harg : -g * aVal m = -(aVal m * g) := by ring
    rw [harg, exp_neg]
    have hne : exp (aVal m * g) ≠ 0 := exp_ne_zero _
    field_simp
  have hFb : Fval g (bVal n) = bVal n * exp (bVal n * g) / (exp (bVal n * g) - 1) := by
    simp only [Fval]
    have harg : -g * bVal n = -(bVal n * g) := by ring
    rw [harg, exp_neg]
    have hne : exp (bVal n * g) ≠ 0 := exp_ne_zero _
    field_simp
  have hgoal : LVal m n + Fval g (aVal m) - Fval g (bVal n)
      = 0 + LVal m n + exp (aVal m * g) * aVal m / (exp (aVal m * g) - 1)
        - exp (bVal n * g) * bVal n / (exp (bVal n * g) - 1) := by
    rw [hFa, hFb]; ring
  rw [hgoal]
  exact hchain

/-- Derivative of H in expanded form: H' = L + F g a - F g b. -/
theorem Hval_deriv {g : ℝ} (hm : 0 < m) (hn : m < n) (hg : 0 < g) :
    deriv (Hval m n) g = LVal m n + Fval g (aVal m) - Fval g (bVal n) :=
  (Hval_hasDerivAt hm hn hg).deriv

/-- H is differentiable on (0, infinity). -/
theorem Hval_differentiableOn (hm : 0 < m) (hn : m < n) :
    DifferentiableOn ℝ (Hval m n) (Ioi 0) := by
  intro x hx
  exact (Hval_hasDerivAt hm hn hx).differentiableAt.differentiableWithinAt

/-- The slope sandwich: (L+U)/2 < H' g < U for every g > 0. -/
theorem slope_sandwich {g : ℝ} (hm : 0 < m) (hn : m < n) (hg : 0 < g) :
    (LVal m n + UVal m n) / 2 < deriv (Hval m n) g ∧ deriv (Hval m n) g < UVal m n := by
  have hn0 : (0:ℝ) < n := by linarith
  have hb : 0 < bVal n := bVal_pos hn0
  have hba : bVal n < aVal m := aVal_lt_bVal hm hn
  have hab : (0:ℝ) < aVal m - bVal n := by linarith
  have hne : aVal m - bVal n ≠ 0 := ne_of_gt hab
  have hdiff : DifferentiableOn ℝ (Fval g) (Icc (bVal n) (aVal m)) := by
    intro t ht
    have ht0 : (0:ℝ) < t := by linarith [ht.1]
    exact (Fval_hasDerivAt hg ht0).differentiableAt.differentiableWithinAt
  obtain ⟨ξ, hξ, hξeq⟩ :=
    exists_deriv_eq_slope (f := Fval g) hba hdiff.continuousOn
      (hdiff.mono Set.Ioo_subset_Icc_self)
  have hξ0 : (0:ℝ) < ξ := by linarith [hξ.1]
  have hd1 : deriv (Fval g) ξ < 1 := Fval_deriv_lt_one hg hξ0
  have hd2 : (1:ℝ)/2 < deriv (Fval g) ξ := Fval_deriv_gt_half hg hξ0
  have hslope : Fval g (aVal m) - Fval g (bVal n)
      = deriv (Fval g) ξ * (aVal m - bVal n) :=
    (div_eq_iff hne).mp hξeq.symm
  have hLU : UVal m n = aVal m - bVal n + LVal m n := by linarith [U_add_b_sub_a hm hn]
  constructor
  · rw [Hval_deriv hm hn hg]
    nlinarith
  · rw [Hval_deriv hm hn hg]
    nlinarith

/-- The slope sandwich is positive, so H is strictly increasing on (0, infinity). -/
theorem Hval_strictMonoOn (hm : 0 < m) (hn : m < n) :
    StrictMonoOn (Hval m n) (Ioi (0 : ℝ)) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioi (0:ℝ)) ?cont ?pos
  · exact (Hval_differentiableOn hm hn).continuousOn
  · intro x hx
    rw [interior_Ioi] at hx
    have h := slope_sandwich hm hn hx
    have hL := LVal_pos hm hn
    have hU := UVal_pos hm hn
    linarith

end Derivative

section Endpoint

variable {m n : ℝ}

/-- The ratio (exp (c*g) - 1)/(c*g) tends to 1 as g tends to 0 from the right. -/
theorem exp_ratio_tendsto (c : ℝ) (hc : 0 < c) :
    Tendsto (fun g => (exp (c * g) - 1) / (c * g)) (nhdsWithin 0 (Ioi 0)) (nhds 1) := by
  have hder : HasDerivAt exp 1 (0:ℝ) := by
    have h := Real.hasDerivAt_exp (0:ℝ)
    rwa [exp_zero] at h
  have hslope := hasDerivAt_iff_tendsto_slope.mp hder
  have hsl (y : ℝ) : slope exp 0 y = (exp y - 1) / y := by
    rw [slope_def_field, exp_zero, sub_zero]
  have hcomp : Tendsto (fun g : ℝ => c * g) (nhdsWithin 0 (Ioi 0))
      (nhdsWithin 0 ({0}ᶜ : Set ℝ)) := by
    have h1 : Tendsto (fun g : ℝ => c * g) (nhdsWithin 0 (Ioi 0)) (nhds 0) := by
      have hcont : ContinuousAt (fun g : ℝ => c * g) (0:ℝ) := continuousAt_id.const_mul c
      have h : Tendsto (fun g : ℝ => c * g) (nhdsWithin (0:ℝ) (Ioi 0)) (nhds (c * (0:ℝ))) :=
        hcont.tendsto.mono_left nhdsWithin_le_nhds
      simpa using h
    have h2 : Tendsto (fun g : ℝ => c * g) (nhdsWithin 0 (Ioi 0)) (𝓟 ({0}ᶜ : Set ℝ)) := by
      rw [tendsto_principal]
      filter_upwards [self_mem_nhdsWithin (s := Ioi (0:ℝ)) (a := (0:ℝ))] with g hg
      simp only [Set.mem_compl_iff, Set.mem_singleton_iff]
      exact mul_ne_zero (ne_of_gt hc) (ne_of_gt (Set.mem_Ioi.mp hg))
    exact tendsto_inf.mpr ⟨h1, h2⟩
  exact Tendsto.congr' (Filter.Eventually.of_forall fun g => hsl (c * g)) (hslope.comp hcomp)

/-- H tends to -D as g tends to 0 from the right. -/
theorem Hval_tendsto_zero (hm : 0 < m) (hn : m < n) :
    Tendsto (Hval m n) (nhdsWithin 0 (Ioi 0)) (nhds (-DVal m n)) := by
  have hn0 : (0:ℝ) < n := lt_trans hm hn
  have ha : 0 < aVal m := aVal_pos hm
  have hb : 0 < bVal n := bVal_pos hn0
  have hdecomp : ∀ g ∈ Ioi (0:ℝ),
      -DVal m n + LVal m n * g + log ((exp (aVal m * g) - 1) / (aVal m * g))
        - log ((exp (bVal n * g) - 1) / (bVal n * g)) = Hval m n g := by
    intro g hg
    have hg0 : (0:ℝ) < g := Set.mem_Ioi.mp hg
    have hmn : (m:ℝ) ≠ 0 := ne_of_gt hm
    have hnn : (n:ℝ) ≠ 0 := ne_of_gt hn0
    have hna : aVal m ≠ 0 := ne_of_gt ha
    have hnb : bVal n ≠ 0 := ne_of_gt hb
    have hgn : g ≠ 0 := ne_of_gt hg0
    have hea : exp (aVal m * g) - 1 ≠ 0 := by
      have := one_lt_exp_iff.mpr (mul_pos ha hg0); linarith
    have heb : exp (bVal n * g) - 1 ≠ 0 := by
      have := one_lt_exp_iff.mpr (mul_pos hb hg0); linarith
    simp only [Hval, DVal]
    rw [log_div (mul_ne_zero hnn hnb) (mul_ne_zero hmn hna),
      log_mul hnn hnb, log_mul hmn hna,
      log_div hea (mul_ne_zero hna hgn), log_mul hna hgn,
      log_div hmn hnn,
      log_div heb (mul_ne_zero hnb hgn), log_mul hnb hgn]
    ring
  have hlim1 : Tendsto (fun g : ℝ => log ((exp (aVal m * g) - 1) / (aVal m * g)))
      (nhdsWithin 0 (Ioi 0)) (nhds (log 1)) :=
    (continuousAt_log one_ne_zero).tendsto.comp (exp_ratio_tendsto (aVal m) ha)
  have hlim2 : Tendsto (fun g : ℝ => log ((exp (bVal n * g) - 1) / (bVal n * g)))
      (nhdsWithin 0 (Ioi 0)) (nhds (log 1)) :=
    (continuousAt_log one_ne_zero).tendsto.comp (exp_ratio_tendsto (bVal n) hb)
  have hlimL : Tendsto (fun g : ℝ => LVal m n * g) (nhdsWithin 0 (Ioi 0)) (nhds 0) := by
    have hcont : ContinuousAt (fun g : ℝ => LVal m n * g) (0:ℝ) :=
      continuousAt_id.const_mul (LVal m n)
    have h : Tendsto (fun g : ℝ => LVal m n * g) (nhdsWithin (0:ℝ) (Ioi 0))
        (nhds (LVal m n * (0:ℝ))) :=
      hcont.tendsto.mono_left nhdsWithin_le_nhds
    simpa using h
  have hlimC : Tendsto (fun _ : ℝ => -DVal m n) (nhdsWithin 0 (Ioi 0)) (nhds (-DVal m n)) :=
    tendsto_const_nhds
  have hsum : Tendsto (fun g : ℝ => -DVal m n + LVal m n * g
      + log ((exp (aVal m * g) - 1) / (aVal m * g))
      - log ((exp (bVal n * g) - 1) / (bVal n * g)))
      (nhdsWithin 0 (Ioi 0)) (nhds (-DVal m n + 0 + log 1 - log 1)) :=
    ((hlimC.add hlimL).add hlim1).sub hlim2
  have heq : (fun g : ℝ => -DVal m n + LVal m n * g
      + log ((exp (aVal m * g) - 1) / (aVal m * g))
      - log ((exp (bVal n * g) - 1) / (bVal n * g))) =ᶠ[nhdsWithin 0 (Ioi 0)]
      Hval m n := by
    filter_upwards [self_mem_nhdsWithin (s := Ioi (0:ℝ)) (a := (0:ℝ))] with g hg
    exact hdecomp g hg
  have hgoal : -DVal m n + 0 + log 1 - log 1 = -DVal m n := by
    simp only [log_one, add_zero, sub_zero]
  rw [hgoal] at hsum
  exact Tendsto.congr' heq hsum

/-- The extension Hext is continuous on [0, 1]. -/
theorem Hext_continuousOn (hm : 0 < m) (hn : m < n) :
    ContinuousOn (Hext m n) (Icc 0 1) := by
  intro y hy
  by_cases hzy : y = 0
  · subst hzy
    have hHeq0 : Hext m n (0:ℝ) = -DVal m n := by simp [Hext]
    rw [Metric.continuousWithinAt_iff]
    have hT := Metric.tendsto_nhdsWithin_nhds.mp (Hval_tendsto_zero hm hn)
    intro ε hε
    obtain ⟨δ, hδpos, hδ⟩ := hT ε hε
    refine ⟨δ, hδpos, fun z hz hdist => ?_⟩
    by_cases hz0 : z = 0
    · rw [hz0, hHeq0, dist_self]
      exact hε
    · have hzI : z ∈ Ioi (0:ℝ) := Set.mem_Ioi.mpr (lt_of_le_of_ne hz.1 (Ne.symm hz0))
      have hHz : Hext m n z = Hval m n z := by simp [Hext, hz0]
      rw [hHz, hHeq0]
      exact hδ hzI hdist
  · have hypos : (0:ℝ) < y := lt_of_le_of_ne hy.1 (Ne.symm hzy)
    have hev : Hext m n =ᶠ[nhds y] Hval m n := by
      filter_upwards [isOpen_Ioi.mem_nhds (Set.mem_Ioi.mpr hypos)] with z hz
      have hz0 : z ≠ 0 := ne_of_gt (Set.mem_Ioi.mp hz)
      simp [Hext, hz0]
    have hcont : ContinuousAt (Hval m n) y :=
      (Hval_hasDerivAt hm hn hypos).differentiableAt.continuousAt
    exact (ContinuousAt.congr_of_eventuallyEq hcont hev).continuousWithinAt

/-- H at 1 equals L: log R(1) = log((n+1)/(m+1)). -/
theorem Hval_one (hm : 0 < m) (hn : m < n) : Hval m n 1 = LVal m n := by
  have hn0 : (0:ℝ) < n := lt_trans hm hn
  have h1 : exp (aVal m) - 1 = 1 / m := by
    have hpos : (0:ℝ) < 1 + 1 / m := by linarith [div_pos zero_lt_one hm]
    have hexp : exp (aVal m) = 1 + 1 / m := exp_log hpos
    linarith
  have h2 : exp (bVal n) - 1 = 1 / n := by
    have hpos : (0:ℝ) < 1 + 1 / n := by linarith [div_pos zero_lt_one hn0]
    have hexp : exp (bVal n) = 1 + 1 / n := exp_log hpos
    linarith
  simp only [Hval, mul_one]
  have hinv1 : log (1 / m) = -log m := by rw [one_div, log_inv]
  have hinv2 : log (1 / n) = -log n := by rw [one_div, log_inv]
  rw [log_div (ne_of_gt hm) (ne_of_gt hn0), h1, h2, hinv1, hinv2]
  ring

/-- The auxiliary function x log(1+1/x) is strictly increasing on (0, infinity). -/
theorem xlog_strictMono : StrictMonoOn (fun x => x * log (1 + 1 / x)) (Ioi (0 : ℝ)) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioi (0:ℝ)) ?cont ?pos
  · intro x hx
    have hx0 : (0:ℝ) < x := hx
    have hne : (1:ℝ) + 1 / x ≠ 0 := by linarith [one_div_pos.mpr hx0]
    have hdiff : DifferentiableAt ℝ (fun y : ℝ => 1 + y⁻¹) x :=
      (differentiableAt_const (1:ℝ)).add (differentiableAt_id.inv (ne_of_gt hx0))
    have hbridge : (fun y : ℝ => 1 + 1 / y) = (fun y : ℝ => 1 + y⁻¹) := by
      ext y
      rw [one_div]
    have h2y' : DifferentiableAt ℝ (fun y : ℝ => 1 + 1 / y) x := by
      rw [hbridge]
      exact hdiff
    have hf : DifferentiableAt ℝ (fun y : ℝ => y * log (1 + 1 / y)) x :=
      differentiableAt_id.mul (h2y'.log hne)
    exact hf.continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    have hx0 : (0:ℝ) < x := hx
    have hx0' : x ≠ 0 := ne_of_gt hx0
    have hne : (1:ℝ) + 1 / x ≠ 0 := by linarith [one_div_pos.mpr hx0]
    have hx1 : x + 1 ≠ 0 := by linarith
    have hinv : HasDerivAt (fun y : ℝ => y⁻¹) (-(1:ℝ) / x ^ 2) x :=
      (hasDerivAt_id x).inv hx0'
    have h2y : HasDerivAt (fun y : ℝ => 1 + y⁻¹) (-(1:ℝ) / x ^ 2) x :=
      (hasDerivAt_const_add_iff (1:ℝ)).mpr hinv
    have hbridge : (fun y : ℝ => 1 + 1 / y) =ᶠ[nhds x] (fun y : ℝ => 1 + y⁻¹) :=
      Filter.Eventually.of_forall (fun y => by show 1 + 1 / y = 1 + y⁻¹; rw [one_div])
    have h2y' : HasDerivAt (fun y : ℝ => 1 + 1 / y) (-(1:ℝ) / x ^ 2) x :=
      h2y.congr_of_eventuallyEq hbridge
    have hlog : HasDerivAt (fun y : ℝ => log (1 + 1 / y))
        (-(1:ℝ) / x ^ 2 / (1 + 1 / x)) x :=
      h2y'.log hne
    have hmul : HasDerivAt (fun y : ℝ => y * log (1 + 1 / y))
        (1 * log (1 + 1 / x) + x * (-(1:ℝ) / x ^ 2 / (1 + 1 / x))) x :=
      (hasDerivAt_id x).mul hlog
    have hderiv : deriv (fun y : ℝ => y * log (1 + 1 / y)) x
        = log (1 + 1 / x) - 1 / (x + 1) := by
      have h := hmul.deriv
      rw [h]
      field_simp
      ring
    rw [hderiv]
    have hy0 : (0:ℝ) < 1 + 1 / x := by linarith [one_div_pos.mpr hx0]
    have hyne : (1:ℝ) + 1 / x ≠ 1 := by linarith [one_div_pos.mpr hx0]
    have hz0 : (0:ℝ) < (1 + 1 / x)⁻¹ := inv_pos.mpr hy0
    have hzne : (1 + 1 / x)⁻¹ ≠ 1 := inv_ne_one.mpr hyne
    have hloglt := log_lt_sub_one_of_pos hz0 hzne
    have h7 : -(log (1 + 1 / x)) < (1 + 1 / x)⁻¹ - 1 := by rwa [log_inv] at hloglt
    have h8 : (1:ℝ) - (1 + 1 / x)⁻¹ < log (1 + 1 / x) := by linarith
    have h9 : (1:ℝ) - (1 + 1 / x)⁻¹ = 1 / (x + 1) := by
      field_simp
      ring
    have h10 : (1:ℝ) / (x + 1) < log (1 + 1 / x) := by
      rw [h9] at h8
      exact h8
    linarith

/-- D > 0 for 0 < m < n (via strict increase of x log(1+1/x)). -/
theorem DVal_pos (hm : 0 < m) (hn : m < n) : 0 < DVal m n := by
  have hn0 : (0:ℝ) < n := lt_trans hm hn
  have ha : 0 < aVal m := aVal_pos hm
  have hb : 0 < bVal n := bVal_pos hn0
  have h1 : m * log (1 + 1/m) < n * log (1 + 1/n) :=
    xlog_strictMono (Set.mem_Ioi.mpr hm) (Set.mem_Ioi.mpr hn0) (by linarith)
  have h2 : m * aVal m < n * bVal n := by
    have e1 : m * aVal m = m * log (1 + 1/m) := by simp only [aVal]
    have e2 : n * bVal n = n * log (1 + 1/n) := by simp only [bVal]
    rw [e1, e2]
    exact h1
  have h3 : 1 < n * bVal n / (m * aVal m) :=
    (one_lt_div (mul_pos hm ha)).mpr h2
  exact log_pos h3

end Endpoint

section Main

variable {m n : ℝ}

/-- The single-crossing theorem: exactly one g* in (0,1) with psi g* m = psi g* n,
    and the explicit bracket D/U < g* < 2D/(L+U). -/
theorem single_crossing (hm : 0 < m) (hn : m < n) :
    ∃ gstar ∈ Ioo (0 : ℝ) 1,
      psi gstar m = psi gstar n ∧
      (∀ g ∈ Ioo (0 : ℝ) 1, psi g m = psi g n → g = gstar) ∧
      DVal m n / UVal m n < gstar ∧
      gstar < 2 * DVal m n / (LVal m n + UVal m n) := by
  have hn0 : (0:ℝ) < n := lt_trans hm hn
  have hD : (0:ℝ) < DVal m n := DVal_pos hm hn
  have hL : (0:ℝ) < LVal m n := LVal_pos hm hn
  have hU : (0:ℝ) < UVal m n := UVal_pos hm hn
  have hHeq0 : Hext m n (0:ℝ) = -DVal m n := by simp [Hext]
  have hHeq1 : Hext m n (1:ℝ) = LVal m n := by
    simp [Hext]
    exact Hval_one hm hn
  -- IVT on [0,1] gives a crossing point
  have hivt : Icc (Hext m n (0:ℝ)) (Hext m n (1:ℝ)) ⊆ (Hext m n) '' Icc (0:ℝ) 1 :=
    isPreconnected_Icc.intermediate_value (Set.left_mem_Icc.mpr zero_le_one)
      (Set.right_mem_Icc.mpr zero_le_one) (Hext_continuousOn hm hn)
  have h0mem : (0:ℝ) ∈ Icc (Hext m n (0:ℝ)) (Hext m n (1:ℝ)) := by
    rw [hHeq0, hHeq1]
    exact Set.mem_Icc.mpr ⟨by linarith, by linarith⟩
  obtain ⟨gstar, hgstar, hHg⟩ := hivt h0mem
  -- the crossing point lies strictly between 0 and 1
  have hgs0 : (0:ℝ) < gstar := by
    by_contra hcon
    rw [not_lt] at hcon
    have hze : gstar = 0 := le_antisymm hcon hgstar.1
    rw [hze, hHeq0] at hHg
    linarith
  have hgs1 : gstar < (1:ℝ) := by
    by_contra hcon
    rw [not_lt] at hcon
    have hze : gstar = 1 := le_antisymm hgstar.2 hcon
    rw [hze, hHeq1] at hHg
    linarith
  -- Hval m n gstar = 0, hence the crossing equality
  have hHval : Hval m n gstar = 0 := by
    have hE : Hext m n gstar = Hval m n gstar := by simp [Hext, ne_of_gt hgs0]
    rw [← hE]
    exact hHg
  have hcross : psi gstar m = psi gstar n := by
    have h1 : log (psi gstar m / psi gstar n) = 0 := by
      rw [log_ratio hm hn hgs0, hHval]
    have h2 : (0:ℝ) < psi gstar m / psi gstar n :=
      div_pos (psi_pos hgs0 hm) (psi_pos hgs0 hn0)
    have h3 : psi gstar m / psi gstar n = exp (log (psi gstar m / psi gstar n)) :=
      (exp_log h2).symm
    rw [h1, exp_zero] at h3
    have hne : psi gstar n ≠ 0 := ne_of_gt (psi_pos hgs0 hn0)
    rw [div_eq_iff hne] at h3
    simpa using h3
  -- uniqueness via strict monotonicity of H on (0, infinity)
  have huniq : ∀ g ∈ Ioo (0 : ℝ) 1, psi g m = psi g n → g = gstar := by
    intro g hg hcrossg
    have hg0 : (0:ℝ) < g := hg.1
    have hHg : Hval m n g = 0 := by
      have h1 : log (psi g m / psi g n) = Hval m n g := log_ratio hm hn hg0
      have h2 : psi g m / psi g n = 1 := by
        rw [hcrossg]
        exact div_self (ne_of_gt (psi_pos hg0 hn0))
      rw [h2, log_one] at h1
      exact h1.symm
    exact (Hval_strictMonoOn hm hn).injOn (Set.mem_Ioi.mpr hg0) (Set.mem_Ioi.mpr hgs0)
      (by rw [hHg, hHval])
  -- the explicit bracket via the mean value theorem on [0, gstar]
  have hbr1 : DVal m n / UVal m n < gstar := by
    have hcont : ContinuousOn (Hext m n) (Icc (0:ℝ) gstar) :=
      (Hext_continuousOn hm hn).mono (Set.Icc_subset_Icc le_rfl (le_of_lt hgs1))
    have hdiff : DifferentiableOn ℝ (Hext m n) (Ioo (0:ℝ) gstar) := by
      intro x hx
      have hx' := Set.mem_Ioo.mp hx
      have hx0 : (0:ℝ) < x := hx'.1
      have hev : Hext m n =ᶠ[nhds x] Hval m n := by
        filter_upwards [isOpen_Ioi.mem_nhds (Set.mem_Ioi.mpr hx0)] with y hy
        simp [Hext, ne_of_gt (Set.mem_Ioi.mp hy)]
      have hhd : HasDerivAt (Hext m n) (LVal m n + Fval x (aVal m) - Fval x (bVal n)) x :=
        (Hval_hasDerivAt hm hn hx0).congr_of_eventuallyEq hev
      exact hhd.differentiableAt.differentiableWithinAt
    obtain ⟨ξ, hξ, hξeq⟩ := exists_deriv_eq_slope (f := Hext m n) hgs0 hcont hdiff
    have hξ' := Set.mem_Ioo.mp hξ
    have hξ0 : (0:ℝ) < ξ := hξ'.1
    have hslope : (Hext m n gstar - Hext m n (0:ℝ)) / (gstar - 0) = DVal m n / gstar := by
      rw [hHg, hHeq0]
      have hgne : gstar ≠ 0 := ne_of_gt hgs0
      field_simp
      ring
    have hevξ : Hext m n =ᶠ[nhds ξ] Hval m n := by
      filter_upwards [isOpen_Ioi.mem_nhds (Set.mem_Ioi.mpr hξ0)] with y hy
      simp [Hext, ne_of_gt (Set.mem_Ioi.mp hy)]
    have h1 : deriv (Hext m n) ξ = LVal m n + Fval ξ (aVal m) - Fval ξ (bVal n) :=
      ((Hval_hasDerivAt hm hn hξ0).congr_of_eventuallyEq hevξ).deriv
    have h2 : deriv (Hval m n) ξ = LVal m n + Fval ξ (aVal m) - Fval ξ (bVal n) :=
      (Hval_hasDerivAt hm hn hξ0).deriv
    have hξeq' : deriv (Hext m n) ξ = DVal m n / gstar := by
      rw [← hslope]
      exact hξeq
    have hseq : deriv (Hval m n) ξ = DVal m n / gstar := by
      rw [h2, ← h1]
      exact hξeq'
    have hsand := slope_sandwich hm hn hξ0
    rw [hseq] at hsand
    -- D / gstar < U gives D < U * gstar, hence D / U < gstar
    have hlt : DVal m n < UVal m n * gstar := by
      have hthis := hsand.2
      rw [div_lt_iff₀ hgs0] at hthis
      exact hthis
    rw [div_lt_iff₀ hU, mul_comm]
    exact hlt
  have hbr2 : gstar < 2 * DVal m n / (LVal m n + UVal m n) := by
    have hcont : ContinuousOn (Hext m n) (Icc (0:ℝ) gstar) :=
      (Hext_continuousOn hm hn).mono (Set.Icc_subset_Icc le_rfl (le_of_lt hgs1))
    have hdiff : DifferentiableOn ℝ (Hext m n) (Ioo (0:ℝ) gstar) := by
      intro x hx
      have hx' := Set.mem_Ioo.mp hx
      have hx0 : (0:ℝ) < x := hx'.1
      have hev : Hext m n =ᶠ[nhds x] Hval m n := by
        filter_upwards [isOpen_Ioi.mem_nhds (Set.mem_Ioi.mpr hx0)] with y hy
        simp [Hext, ne_of_gt (Set.mem_Ioi.mp hy)]
      have hhd : HasDerivAt (Hext m n) (LVal m n + Fval x (aVal m) - Fval x (bVal n)) x :=
        (Hval_hasDerivAt hm hn hx0).congr_of_eventuallyEq hev
      exact hhd.differentiableAt.differentiableWithinAt
    obtain ⟨ξ, hξ, hξeq⟩ := exists_deriv_eq_slope (f := Hext m n) hgs0 hcont hdiff
    have hξ' := Set.mem_Ioo.mp hξ
    have hξ0 : (0:ℝ) < ξ := hξ'.1
    have hslope : (Hext m n gstar - Hext m n (0:ℝ)) / (gstar - 0) = DVal m n / gstar := by
      rw [hHg, hHeq0]
      have hgne : gstar ≠ 0 := ne_of_gt hgs0
      field_simp
      ring
    have hevξ : Hext m n =ᶠ[nhds ξ] Hval m n := by
      filter_upwards [isOpen_Ioi.mem_nhds (Set.mem_Ioi.mpr hξ0)] with y hy
      simp [Hext, ne_of_gt (Set.mem_Ioi.mp hy)]
    have h1 : deriv (Hext m n) ξ = LVal m n + Fval ξ (aVal m) - Fval ξ (bVal n) :=
      ((Hval_hasDerivAt hm hn hξ0).congr_of_eventuallyEq hevξ).deriv
    have h2 : deriv (Hval m n) ξ = LVal m n + Fval ξ (aVal m) - Fval ξ (bVal n) :=
      (Hval_hasDerivAt hm hn hξ0).deriv
    have hξeq' : deriv (Hext m n) ξ = DVal m n / gstar := by
      rw [← hslope]
      exact hξeq
    have hseq : deriv (Hval m n) ξ = DVal m n / gstar := by
      rw [h2, ← h1]
      exact hξeq'
    have hsand := slope_sandwich hm hn hξ0
    rw [hseq] at hsand
    -- (L+U)/2 < D / gstar gives (L+U) * gstar < 2 * D
    have hLU : (0:ℝ) < LVal m n + UVal m n := by linarith
    have hA : (LVal m n + UVal m n) / 2 * gstar < DVal m n :=
      (lt_div_iff₀ hgs0).mp hsand.1
    have htwo : (0:ℝ) < 2 := by norm_num
    have hB : (LVal m n + UVal m n) * gstar < 2 * DVal m n := by
      calc (LVal m n + UVal m n) * gstar
          = (LVal m n + UVal m n) / 2 * gstar * 2 := by ring
        _ < DVal m n * 2 := mul_lt_mul_of_pos_right hA htwo
        _ = 2 * DVal m n := by ring
    rw [lt_div_iff₀ hLU, mul_comm]
    exact hB
  exact ⟨gstar, Set.mem_Ioo.mpr ⟨hgs0, hgs1⟩, hcross, huniq, hbr1, hbr2⟩

/-- The smaller index wins exactly past the crossing: for g > 0,
    psi g n < psi g m if and only if g* < g. -/
theorem smaller_index_wins {g gstar : ℝ} (hm : 0 < m) (hn : m < n) (hg : 0 < g)
    (hgstar : gstar ∈ Ioo (0 : ℝ) 1) (hcross : psi gstar m = psi gstar n) :
    (psi g n < psi g m ↔ gstar < g) := by
  have hn0 : (0:ℝ) < n := lt_trans hm hn
  have hgstar0 : (0:ℝ) < gstar := hgstar.1
  -- Hval m n gstar = 0 at the crossing
  have hHs : Hval m n gstar = 0 := by
    have h1 : log (psi gstar m / psi gstar n) = Hval m n gstar := log_ratio hm hn hgstar0
    have h2 : psi gstar m / psi gstar n = 1 := by
      rw [hcross]
      exact div_self (ne_of_gt (psi_pos hgstar0 hn0))
    rw [h2, log_one] at h1
    exact h1.symm
  have hpos : (0:ℝ) < psi g m / psi g n :=
    div_pos (psi_pos hg hm) (psi_pos hg hn0)
  have hstep1 : (1:ℝ) < psi g m / psi g n ↔ psi g n < psi g m :=
    one_lt_div (psi_pos hg hn0)
  have hstep2 : (1:ℝ) < psi g m / psi g n ↔ (0:ℝ) < log (psi g m / psi g n) :=
    (log_pos_iff (le_of_lt hpos)).symm
  have hstep3 : (0:ℝ) < log (psi g m / psi g n) ↔ (0:ℝ) < Hval m n g := by
    rw [log_ratio hm hn hg]
  have hstep4 : (0:ℝ) < Hval m n g ↔ gstar < g := by
    have hmono := Hval_strictMonoOn hm hn
    have hgs : gstar ∈ Ioi (0:ℝ) := Set.mem_Ioi.mpr hgstar0
    have hgi : g ∈ Ioi (0:ℝ) := Set.mem_Ioi.mpr hg
    have hiff := hmono.lt_iff_lt hgs hgi
    rw [hHs] at hiff
    exact hiff
  exact Iff.trans hstep1.symm (Iff.trans hstep2 (Iff.trans hstep3 hstep4))

end Main

section Board

/-- Board subgoal gamma_i_unique: for every natural number i there is exactly one
    positive real number gamma with psi gamma (i+1) = psi gamma (i+2). This is the
    uniqueness statement of the Luria-Debrueck threshold problem, derived here from
    the single-crossing theorem above: the crossing g* for the pair (i+1, i+2) lies
    in (0,1), and smaller_index_wins excludes any solution gamma >= 1. -/
theorem gamma_i_unique (i : ℕ) :
    ∃! γ : ℝ, 0 < γ ∧ psi γ ((i : ℝ) + 1) = psi γ ((i : ℝ) + 2) := by
  have hm : (0:ℝ) < (i : ℝ) + 1 := by positivity
  have hn : (i : ℝ) + 1 < (i : ℝ) + 2 := by linarith
  obtain ⟨gstar, hgstar, hcross, huniq, _hbr1, _hbr2⟩ := single_crossing hm hn
  refine ⟨gstar, ⟨hgstar.1, hcross⟩, fun γ hγ => ?_⟩
  by_cases hγ1 : γ < 1
  · exact huniq γ ⟨hγ.1, hγ1⟩ hγ.2
  · exfalso
    rw [not_lt] at hγ1
    have hgt : gstar < γ := lt_of_lt_of_le hgstar.2 hγ1
    have hlt := (smaller_index_wins hm hn hγ.1 hgstar hcross).mpr hgt
    rw [hγ.2] at hlt
    exact lt_irrefl _ hlt

/-- The critical value gamma_i of board subgoal gamma_i_unique, as a function of i. -/
noncomputable def gamma (i : ℕ) : ℝ :=
  Classical.choose (gamma_i_unique i)

/-- gamma_i is positive and is a crossing point for the pair (i+1, i+2). -/
theorem gamma_spec (i : ℕ) :
    0 < gamma i ∧ psi (gamma i) ((i : ℝ) + 1) = psi (gamma i) ((i : ℝ) + 2) :=
  (Classical.choose_spec (gamma_i_unique i)).1

end Board

section Tendsto

/-! ### gamma_i_tendsto_zero: the threshold gamma_i converges to 0.

    Strategy: gamma_i is below the upper bracket 2*D/(L+U) of the
    consecutive pair (i+1, i+2) by single_crossing plus uniqueness. With
    F(x) = x * log(1 + 1/x) we have D = log(F(m+1)/F(m)), and the mean
    value theorem gives F(m+1) - F(m) <= 1/(m*(m+1)) together with
    F(m) >= m/(m+1), hence D <= 1/m^2. Also L + U >= 2/(m+2), so the
    bracket is at most (m+2)/m^2 <= 3/m. Squeezing 0 <= gamma_i <= 3/(i+1)
    gives the limit. -/

/-- F(x) = x * log(1 + 1/x): the continuous version of m * aVal m. -/
def Fnval (x : ℝ) : ℝ := x * log (1 + 1 / x)

/-- The derivative of Fnval at a positive point: log(1 + 1/x) - 1/(x+1). -/
theorem hasDerivAt_Fnval (x : ℝ) (hx : 0 < x) :
    HasDerivAt Fnval (log (1 + 1 / x) - 1 / (x + 1)) x := by
  have hx0 : x ≠ 0 := ne_of_gt hx
  have hx1 : x + 1 ≠ 0 := by linarith
  have h1x : 1 + x⁻¹ ≠ 0 := by positivity
  have h1 : HasDerivAt (fun t : ℝ => (1:ℝ) + t⁻¹) (-(x^2)⁻¹) x :=
    (hasDerivAt_inv hx0).const_add (1:ℝ)
  have h2 : HasDerivAt (fun t : ℝ => log (1 + t⁻¹)) (-(x^2)⁻¹ / (1 + x⁻¹)) x :=
    h1.log h1x
  have h3 : HasDerivAt (fun t : ℝ => t * log (1 + t⁻¹))
      (1 * log (1 + x⁻¹) + x * (-(x^2)⁻¹ / (1 + x⁻¹))) x :=
    (hasDerivAt_id x).mul h2
  have h4 : (fun t : ℝ => t * log (1 + t⁻¹)) = Fnval := by
    ext t
    simp [Fnval, one_div]
  have h5 : (1:ℝ) * log (1 + x⁻¹) + x * (-(x^2)⁻¹ / (1 + x⁻¹))
      = log (1 + 1 / x) - 1 / (x + 1) := by
    field_simp
    ring
  rw [h4, h5] at h3
  exact h3

/-- The derivative of Fnval is antitone on the positive reals:
    log(1+1/x) - 1/(x+1) <= log(1+1/y) - 1/(y+1) whenever 0 < y <= x. -/
theorem Fnval_deriv_antitone {x y : ℝ} (hy : 0 < y) (hxy : y ≤ x) :
    log (1 + 1 / x) - 1 / (x + 1) ≤ log (1 + 1 / y) - 1 / (y + 1) := by
  have hx : 0 < x := lt_of_lt_of_le hy hxy
  have hx0 : x ≠ 0 := ne_of_gt hx
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hx1 : x + 1 ≠ 0 := by linarith
  have hy1 : y + 1 ≠ 0 := by linarith
  have hxyp : x * (y + 1) ≠ 0 := mul_ne_zero hx0 hy1
  have hkey : (1:ℝ) + 1 / x = (1 + 1 / y) * (1 - (x - y) / (x * (y + 1))) := by
    field_simp
    ring
  have hpos : (0:ℝ) < x * (y + 1) := by positivity
  have hlt : (x - y) / (x * (y + 1)) < 1 := by
    rw [div_lt_one hpos]
    nlinarith
  have hlog1 : log (1 + 1 / x) = log (1 + 1 / y) + log (1 - (x - y) / (x * (y + 1))) := by
    rw [hkey, log_mul (by positivity : (1:ℝ) + 1 / y ≠ 0)
      (by linarith : (1:ℝ) - (x - y) / (x * (y + 1)) ≠ 0)]
  have hlog2 : log (1 - (x - y) / (x * (y + 1)))
      ≤ -((x - y) / (x * (y + 1))) := by
    have := log_le_sub_one_of_pos (show (0:ℝ) < 1 - (x - y) / (x * (y + 1)) by linarith)
    linarith
  have hstep : -((x - y) / (x * (y + 1))) ≤ 1 / (x + 1) - 1 / (y + 1) := by
    have hsub : (x - y) / (x * (y + 1)) - (x - y) / ((x + 1) * (y + 1))
        = (x - y) / (x * (x + 1) * (y + 1)) := by
      field_simp
      ring
    have hnonneg : (0:ℝ) ≤ (x - y) / (x * (x + 1) * (y + 1)) :=
      div_nonneg (by linarith) (by positivity)
    have hgoal : (1:ℝ) / (x + 1) - 1 / (y + 1) = -((x - y) / ((x + 1) * (y + 1))) := by
      field_simp
      ring
    linarith
  linarith
/-- One-step difference of Fnval: F(m+1) - F(m) <= 1/(m*(m+1)) for m > 0,
    via the mean value theorem and antitonicity of the derivative. -/
theorem Fnval_delta (m : ℝ) (hm : 0 < m) : Fnval (m + 1) - Fnval m ≤ 1 / (m * (m + 1)) := by
  have hm1 : m < m + 1 := by linarith
  have hdiff : DifferentiableOn ℝ Fnval (Icc m (m + 1)) := by
    intro x hx
    have hx0 : (0:ℝ) < x := by linarith [hx.1]
    exact (hasDerivAt_Fnval x hx0).differentiableAt.differentiableWithinAt
  obtain ⟨ξ, hξ, hξeq⟩ :=
    exists_deriv_eq_slope (f := Fnval) hm1 hdiff.continuousOn (hdiff.mono Set.Ioo_subset_Icc_self)
  have hξ0 : (0:ℝ) < ξ := by linarith [hξ.1]
  have hderiv : deriv Fnval ξ = log (1 + 1 / ξ) - 1 / (ξ + 1) :=
    (hasDerivAt_Fnval ξ hξ0).deriv
  have hne : (m + 1 - m : ℝ) ≠ 0 := by linarith
  have hslope : Fnval (m + 1) - Fnval m = deriv Fnval ξ * (m + 1 - m) :=
    (div_eq_iff hne).mp hξeq.symm
  have hmmm : m + 1 - m = (1:ℝ) := by ring
  rw [hslope, hderiv, hmmm, mul_one]
  have hanti := Fnval_deriv_antitone (x := ξ) (y := m) hm (by linarith [hξ.1])
  have hupper : log (1 + 1 / m) - 1 / (m + 1) ≤ 1 / (m * (m + 1)) := by
    have h1 : log (1 + 1 / m) ≤ 1 / m := by
      have := log_le_sub_one_of_pos (show (0:ℝ) < 1 + 1 / m by positivity)
      linarith
    have h2 : (1:ℝ) / m - 1 / (m + 1) = 1 / (m * (m + 1)) := by
      have hm0 : m ≠ 0 := ne_of_gt hm
      field_simp
      ring
    linarith
  linarith

/-- Lower bound on log: log(1 + 1/t) >= 1/(t+1) for t > 0. -/
theorem log_lower_bound (t : ℝ) (ht : 0 < t) : 1 / (t + 1) ≤ log (1 + 1 / t) := by
  have ht0 : t ≠ 0 := ne_of_gt ht
  have ht1 : t + 1 ≠ 0 := by linarith
  have hpos : (0:ℝ) < t / (t + 1) := by positivity
  have h2 := log_le_sub_one_of_pos hpos
  have h3 : log (t / (t + 1)) = -log (1 + 1 / t) := by
    have h4 : (t:ℝ) / (t + 1) = (1 + 1 / t)⁻¹ := by
      field_simp
    rw [h4, log_inv]
  have h5 : (t:ℝ) / (t + 1) - 1 = -(1 / (t + 1)) := by
    field_simp
    ring
  rw [h3, h5] at h2
  linarith

/-- Fnval m >= m/(m+1) for m > 0. -/
theorem Fnval_lower (m : ℝ) (hm : 0 < m) : m / (m + 1) ≤ Fnval m := by
  have h1 := log_lower_bound m hm
  calc m / (m + 1) = m * (1 / (m + 1)) := by ring
    _ ≤ m * log (1 + 1 / m) := mul_le_mul_of_nonneg_left h1 (by linarith)
    _ = Fnval m := rfl

/-- The cross-difference DVal m (m+1) = log(F(m+1)/F(m)) is at most 1/m^2
    for m >= 1. -/
theorem DVal_consec_le (m : ℝ) (hm : 1 ≤ m) : DVal m (m + 1) ≤ 1 / m ^ 2 := by
  have hm0 : (0:ℝ) < m := by linarith
  have hm0n : m ≠ 0 := ne_of_gt hm0
  have hm1n : m + 1 ≠ 0 := by linarith
  have hD : DVal m (m + 1) = log (Fnval (m + 1) / Fnval m) := by
    simp only [DVal, aVal, bVal, Fnval]
  rw [hD]
  have hFm : m / (m + 1) ≤ Fnval m := Fnval_lower m hm0
  have hFm0 : (0:ℝ) < Fnval m := by
    have h : (0:ℝ) < m / (m + 1) := by positivity
    linarith
  have hFm0n : Fnval m ≠ 0 := ne_of_gt hFm0
  have hdelta := Fnval_delta m hm0
  have h1 : Fnval (m + 1) / Fnval m = 1 + (Fnval (m + 1) - Fnval m) / Fnval m := by
    field_simp
    ring
  have h2 : (Fnval (m + 1) - Fnval m) / Fnval m ≤ 1 / m ^ 2 := by
    rw [div_le_div_iff₀ hFm0 (by positivity : (0:ℝ) < m ^ 2)]
    have hA : (Fnval (m + 1) - Fnval m) * m ^ 2 ≤ (1 / (m * (m + 1))) * m ^ 2 :=
      mul_le_mul_of_nonneg_right hdelta (by positivity)
    have hB : (1 / (m * (m + 1))) * m ^ 2 = m / (m + 1) := by
      field_simp
    have h3 : (m:ℝ) / (m + 1) ≤ Fnval m := Fnval_lower m hm0
    linarith
  have h3 : Fnval (m + 1) / Fnval m ≤ 1 + 1 / m ^ 2 := by linarith
  have h4 : (0:ℝ) < Fnval (m + 1) / Fnval m := by
    have h5 : (0:ℝ) < Fnval (m + 1) := by
      have h6 : (m + 1) / (m + 2) ≤ Fnval (m + 1) := by
        have e : (m:ℝ) + 2 = (m + 1) + 1 := by ring
        rw [e]
        exact Fnval_lower (m + 1) (by linarith)
      have h7 : (0:ℝ) < (m + 1) / (m + 2) := by positivity
      linarith
    exact div_pos h5 hFm0
  have hlog1 : log (Fnval (m + 1) / Fnval m) ≤ log (1 + 1 / m ^ 2) :=
    log_le_log h4 h3
  have hlog2 : log (1 + 1 / m ^ 2) ≤ 1 / m ^ 2 := by
    have := log_le_sub_one_of_pos (show (0:ℝ) < 1 + 1 / m ^ 2 by positivity)
    linarith
  linarith
/-- The two log-terms of a consecutive pair sum to at least 2/(m+2). -/
theorem aVal_bVal_lower (m : ℝ) (hm : 0 < m) :
    2 / (m + 2) ≤ aVal m + bVal (m + 1) := by
  have h1 := log_lower_bound m hm
  have h2 := log_lower_bound (m + 1) (by linarith)
  have e2 : (m:ℝ) + 1 + 1 = m + 2 := by ring
  rw [e2] at h2
  have h4 : (1:ℝ) / (m + 2) ≤ 1 / (m + 1) :=
    one_div_le_one_div_of_le (by linarith) (by linarith)
  have h3 : (2:ℝ) / (m + 2) ≤ 1 / (m + 1) + 1 / (m + 2) := by
    have e : (2:ℝ) / (m + 2) = 1 / (m + 2) + 1 / (m + 2) := by
      rw [← add_div]
      norm_num
    rw [e]
    linarith
  have h5 : aVal m + bVal (m + 1) = log (1 + 1 / m) + log (1 + 1 / (m + 1)) := by
    simp only [aVal, bVal]
  rw [h5]
  linarith

/-- The upper bracket of the consecutive pair (i+1, i+2) is at most 3/(i+1). -/
theorem upper_consec (i : ℕ) :
    2 * DVal ((i:ℝ) + 1) ((i:ℝ) + 2)
      / (LVal ((i:ℝ) + 1) ((i:ℝ) + 2) + UVal ((i:ℝ) + 1) ((i:ℝ) + 2)) ≤ 3 / ((i:ℝ) + 1) := by
  have hm1 : (1:ℝ) ≤ (i:ℝ) + 1 := by
    have h0 : (0:ℝ) ≤ (i:ℝ) := Nat.cast_nonneg i
    linarith
  have hm0 : (0:ℝ) < (i:ℝ) + 1 := by linarith
  have him3n : ((i:ℝ) + 3) ≠ 0 := by positivity
  have him2n : (((i:ℝ) + 1) + 1) ≠ 0 := by positivity
  have h2 : (i:ℝ) + 2 = ((i:ℝ) + 1) + 1 := by ring
  have hD : DVal ((i:ℝ) + 1) ((i:ℝ) + 2) ≤ 1 / ((i:ℝ) + 1) ^ 2 := by
    rw [h2]
    exact DVal_consec_le ((i:ℝ) + 1) hm1
  have h2D0 : (0:ℝ) ≤ 2 * (1 / ((i:ℝ) + 1) ^ 2) := by positivity
  have hLU : LVal ((i:ℝ) + 1) ((i:ℝ) + 2) + UVal ((i:ℝ) + 1) ((i:ℝ) + 2)
      = aVal ((i:ℝ) + 1) + bVal ((i:ℝ) + 2) := by
    simp only [LVal, UVal, aVal, bVal]
    have e1 : (((i:ℝ) + 2) + 1) / (((i:ℝ) + 1) + 1) = 1 + 1 / ((i:ℝ) + 2) := by
      field_simp
      ring
    have e2 : ((i:ℝ) + 2) / ((i:ℝ) + 1) = 1 + 1 / ((i:ℝ) + 1) := by
      field_simp
      ring
    rw [e1, e2]
    exact add_comm _ _
  have hlower : 2 / (((i:ℝ) + 1) + 2)
      ≤ LVal ((i:ℝ) + 1) ((i:ℝ) + 2) + UVal ((i:ℝ) + 1) ((i:ℝ) + 2) := by
    rw [hLU]
    have h3 := aVal_bVal_lower ((i:ℝ) + 1) (by linarith)
    have e : (((i:ℝ) + 1) + 1) = (i:ℝ) + 2 := by ring
    rw [e] at h3
    exact h3
  have hSpos : (0:ℝ) < LVal ((i:ℝ) + 1) ((i:ℝ) + 2) + UVal ((i:ℝ) + 1) ((i:ℝ) + 2) := by
    have h : (0:ℝ) < 2 / (((i:ℝ) + 1) + 2) := by positivity
    linarith
  have hlow2 : (0:ℝ) < 2 / (((i:ℝ) + 1) + 2) := by positivity
  calc 2 * DVal ((i:ℝ) + 1) ((i:ℝ) + 2)
        / (LVal ((i:ℝ) + 1) ((i:ℝ) + 2) + UVal ((i:ℝ) + 1) ((i:ℝ) + 2))
      ≤ 2 * (1 / ((i:ℝ) + 1) ^ 2)
        / (LVal ((i:ℝ) + 1) ((i:ℝ) + 2) + UVal ((i:ℝ) + 1) ((i:ℝ) + 2)) := by
        rw [div_le_div_iff₀ hSpos hSpos]
        nlinarith
      _ ≤ 2 * (1 / ((i:ℝ) + 1) ^ 2) / (2 / (((i:ℝ) + 1) + 2)) := by
        rw [div_le_div_iff₀ hSpos hlow2]
        nlinarith
      _ = ((i:ℝ) + 3) / ((i:ℝ) + 1) ^ 2 := by
        have e : (((i:ℝ) + 1) + 2) = (i:ℝ) + 3 := by ring
        rw [e]
        field_simp
      _ ≤ 3 / ((i:ℝ) + 1) := by
        rw [div_le_div_iff₀ (by positivity : (0:ℝ) < ((i:ℝ) + 1) ^ 2) hm0]
        have hkey : (3:ℝ) * ((i:ℝ) + 1) ^ 2 - ((i:ℝ) + 3) * ((i:ℝ) + 1)
            = 2 * (i:ℝ) * ((i:ℝ) + 1) := by ring
        have hnonneg : (0:ℝ) ≤ 2 * (i:ℝ) * ((i:ℝ) + 1) := by positivity
        linarith

/-- The bridge: gamma_i is the unique threshold gstar of single_crossing at
    the pair (i+1, i+2), hence at most 3/(i+1). -/
theorem gamma_le_three (i : ℕ) : gamma i ≤ 3 / ((i:ℝ) + 1) := by
  have hm : (0:ℝ) < (i:ℝ) + 1 := by positivity
  have hn : (i:ℝ) + 1 < (i:ℝ) + 2 := by linarith
  obtain ⟨gstar, hgstar, hcross, _, _, hbr⟩ := single_crossing hm hn
  have hbridge : gstar = gamma i :=
    (Classical.choose_spec (gamma_i_unique i)).2 gstar ⟨hgstar.1, hcross⟩
  rw [hbridge] at hbr
  have hupper := upper_consec i
  linarith

/-- The threshold sequence gamma_i tends to 0. -/
theorem gamma_i_tendsto_zero : Filter.Tendsto gamma Filter.atTop (𝓝 0) := by
  have hup : Filter.Tendsto (fun i : ℕ => (3:ℝ) / ((i:ℝ) + 1)) Filter.atTop (𝓝 0) := by
    have h1 : Filter.Tendsto (fun i : ℕ => ((i + 1 : ℕ) : ℝ)) Filter.atTop Filter.atTop :=
      tendsto_natCast_atTop_atTop.comp (Filter.tendsto_add_atTop_nat 1)
    have h2 : Filter.Tendsto (fun i : ℕ => (3:ℝ) / ((i + 1 : ℕ) : ℝ)) Filter.atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop h1
    have h3 : (fun i : ℕ => (3:ℝ) / ((i + 1 : ℕ) : ℝ))
        = (fun i : ℕ => (3:ℝ) / ((i:ℝ) + 1)) := by
      ext i
      rw [Nat.cast_add, Nat.cast_one]
    rw [h3] at h2
    exact h2
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup
    (Filter.Eventually.of_forall (fun i => (gamma_spec i).1.le))
    (Filter.Eventually.of_forall (fun i => gamma_le_three i))

end Tendsto
end LuriaCrossExt
```
