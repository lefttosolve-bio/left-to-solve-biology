# The AAS conjecture near the cure threshold, and the Hopf threshold: Lean-checked partial results

Problem: `oncolytic-virotherapy-abernathy-conjecture`
(https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture).

**Status: partial results. This note does not prove the formal statement.** The statement proposed in
pull request #10 says: a Hopf threshold `N₀` exists, and part (a) of the conjecture holds for every `N`
in `(N₀, δ_V)`. Proved here: the Hopf threshold exists, and part (a) holds for every `N` in
`[7.415, δ_V)`, next to the cure threshold `δ_V = 7.41935`. The range `N₀ < N < 7.415`
(`N₀ ≈ 8.19·10⁻⁴`) is not covered, and that range is the conjecture. The problem page lists
"(a) at one explicit rational N" as a partial target; this gives it at `N = 7.415` and at every other
`N` up to `δ_V`.

## What is proved

With the definitions of pull request #10 copied verbatim (`State`, `rhs`, `IsPosEquilibrium`,
`IsSolution`, `jacobian`, `routhHurwitz`, `IsHopfThreshold`, the six parameters), the Lean file at the
end of this note proves, with no `sorry` and only the axioms `propext`, `Classical.choice`,
`Quot.sound`:

```lean
theorem statement_near_threshold :
    ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧
      ∀ N : ℝ, 7415 / 1000 ≤ N → N < δ_V →
        ∃ P : State, IsPosEquilibrium N P ∧
          ∀ x : ℝ → State,
            IsSolution N x →
            0 < U (x 0) →
            Filter.Tendsto x Filter.atTop (nhds P)

theorem exists_hopfThreshold : ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧ N₀ < 83 / 100000

theorem part_a_near_threshold (N : ℝ) (hN1 : 7415 / 1000 ≤ N) (hN2 : N < δ_V) :
    ∃ P : State, IsPosEquilibrium N P ∧
      ∀ x : ℝ → State, IsSolution N x → 0 < U (x 0) →
        Filter.Tendsto x Filter.atTop (nhds P)

theorem posEquilibrium_unique (N : ℝ) (hN1 : 7415 / 1000 ≤ N) (hN2 : N < δ_V) :
    ∃! P : State, IsPosEquilibrium N P
```

`statement_near_threshold` is word for word the proposed `statement` with the hypothesis `N₀ < N`
replaced by `7415 / 1000 ≤ N`. So what is left of the full statement is exactly part (a) on
`N₀ < N < 7.415`.

## How to check it

Copy the Lean block at the end of this note into a file, say `Check.lean`, in a clone of this
repository (Lean v4.33.1, Mathlib v4.33.1, the pins of `lean-toolchain` and `lake-manifest.json`),
append the line
`#print axioms Bio.oncolytic_virotherapy_abernathy_conjecture.statement_near_threshold`
and run `lake env lean Check.lean`. It takes about 25 seconds once Mathlib is built and prints
`[propext, Classical.choice, Quot.sound]`. The file is 1401 lines, imports only Mathlib, and uses
no `native_decide`, no `decide`, no custom axioms or options.

## Proof of the convergence (`part_a_near_threshold`)

Write `x = (U, I, E, V)`, `P* = (U*, I*, E*, V*)` and `(u, i, e, v) = x − P*`, `s = u + i + e + v`.
At a positive equilibrium `U* + I* + E* + V* = 1`, which gives the exact identities

    U' = −U s
    I' = V u + U* v − (δ_I + E) i − I* e
    E' = c i − δ_E e
    V' = α δ_I i − δ_V v.

1. **Equilibrium** (`exists_equilibrium`). Eliminating `E = (c/δ_E) I`, `V = N/δ_V + (α δ_I/δ_V) I`,
   `U = 1 − I − E − V` leaves one quadratic in `I` that changes sign on `[0, (1 − N/δ_V)/(1 + a + k)]`;
   the intermediate value theorem gives a positive equilibrium with `U* ≤ 6·10⁻⁴` and `I* ≤ 5·10⁻⁸`.
   No closed form is needed: only these two bounds and the four equilibrium equations are used later.
   (Numerically, at `N = 7.415`: `U* ≈ 1.57·10⁻⁷`, `I* ≈ 4.87·10⁻⁸`, `E* ≈ 5.85·10⁻⁴`, `V* ≈ 0.99941`.)

2. **Positivity** (`pos_of_logistic`). `U' = U g` with `g` continuous, so `U(0) > 0` gives `U(t) > 0`.

3. **Absorbing box** (`absorb`). Seven scalar linear comparisons, each of the form
   `y' ≤ b (m − y)` ⇒ `y ≤ m + η` eventually (`eventually_le`, `eventually_ge`), in this order:
   `V' ≥ δ_V (N/δ_V − V)` gives `V ≥ 0.9994`; `U' ≤ U (0.0006 − U)` gives `U ≤ 0.00062`;
   `Z = V + 2αI` satisfies `Z' ≤ (δ_I/2)(2δ_V/δ_I − Z)`, which gives `V ≤ 5`; then `I ≤ 0.00098`,
   `V ≤ 1.013`, `I ≤ 0.000195` and `E ≤ 2.35` from the `I`, `V`, `I`, `E` equations in turn.
   The box used afterwards is `0 < U ≤ 0.00062`, `0 ≤ E ≤ 2.35`, `0.9994 ≤ V ≤ 1.013`.

4. **Lyapunov function** (`deriv_bound`, `key`). Let

       L = (1/500) (U − U* − U* log(U/U*)) + Q(u, i, e, v),
       Q = 43 ξ₀² + 8 ξ₁² + 48 ξ₂² + ξ₃² + 30 ξ₀ξ₁ + 82 ξ₀ξ₂ + 20 ξ₁ξ₂,
       ξ₀ = 5u/16,  ξ₁ = i − ξ₀,  ξ₂ = e/12000 − ξ₀,  ξ₃ = v/13 − ξ₀.

   Along solutions, `dL/dt = −(1/500) u s + ∇Q · x'`, and by the identities above this is **affine in the
   three coefficients `(U, E, V)`** once the two small terms `U* v` and `I* e` of `I'` are bounded by
   Young's inequality using `U* ≤ 6·10⁻⁴`, `I* ≤ 5·10⁻⁸`. Hence
   `dL/dt + Q/100 + u²/10 ≤ F₀ + U·F_U + E·F_E + V·F_V`, a quadratic form in `(u, i, e, v)` that is
   affine in `(U, E, V)`; it is ≤ 0 on the whole box as soon as it is ≤ 0 at the 8 corners (`affine_box`).
   Each corner is a 4×4 negative semidefinite check, proved by `nlinarith` from an exact rational
   `LDLᵀ` decomposition (`c000 … c111`). The matrix of `Q` was found by a small LMI solve in floating
   point and then rounded to integers; nothing numerical is trusted.
   The equilibrium enters only through the two bounds on `U*`, `I*`, so one certificate serves every
   `N` in the interval.

5. **Decay and convergence** (`lyap_decay`, `tendsto_of_sq_le`). The Volterra part satisfies
   `0 ≤ G ≤ u²/U`, so `dL/dt ≤ −Q/100 − u²/10` makes `L` nonincreasing and then `Q(x(t) − P*) ≤ C e^{−ρ t}`
   for some `ρ > 0`. Since `Q ≥ u²/25, 2 i², 10⁻⁸ e², v²/1000`, every coordinate converges.

6. **Uniqueness** is a corollary: a second positive equilibrium is a constant solution with `U > 0`,
   so it converges to the first one.

## Proof that the Hopf threshold exists (`exists_hopfThreshold`)

1. **Characteristic polynomial** (`charpoly_sparse`, `routhHurwitz_eq`). The Jacobian has two rows
   with only two nonzero entries. Its characteristic polynomial is computed in closed form from a
   4×4 determinant, so `routhHurwitz P` is an explicit polynomial `RH4` in the coordinates of `P`.
2. **All positive equilibria, rationally** (`isPosEquilibrium_Peq`, `param_of_isPosEquilibrium`).
   With `t = I/V` and `k = c/δ_E`, a positive equilibrium satisfies
   `V = (1 − δ_I t)/(k t² + (1 + k) t + 1)`, `I = tV`, `E = ktV`, `U = t(E + δ_I)` and
   `N = V(δ_V − α δ_I t)`. Conversely these formulas give a positive equilibrium for `0 < t < 1/δ_I`.
   `N > 0` means `t < tmax = δ_V/(α δ_I) ≈ 0.0763`, and `t ↦ N` is nonincreasing on `[0, tmax]`
   (`Nfun_antitone`): a decreasing nonnegative numerator over an increasing positive denominator.
3. **A sign change** (`g_pos`, `g_neg`, `g_tmax`). `g(t) = routhHurwitz (Peq t)` is continuous on
   `[0, ∞)`; by exact rational arithmetic `g(0.067) > 0` (there `N ≈ 8.23·10⁻⁴`), `g(0.07) < 0`
   (`N ≈ 5.26·10⁻⁴`) and `g(tmax) < 0` (the limit `N → 0`).
4. **The smallest root in `N`**. The zero set of `g` on `[0.067, tmax]` is compact and nonempty; let
   `t₀` be its greatest element and `N₀ = Nfun t₀`. Then `t₀ < tmax`, so `0 < N₀ < δ_V`, and
   `Peq t₀` is a positive equilibrium with `routhHurwitz = 0`. If a positive equilibrium at some
   `0 < N' < N₀` had `routhHurwitz = 0`, its parameter `t'` would be a zero of `g` with `t' > t₀`
   (because `Nfun` is nonincreasing), which contradicts the choice of `t₀`. Also
   `N₀ ≤ Nfun(0.067) < 8.3·10⁻⁴`.

Numerically `g` has exactly one zero on `(0, tmax)`, at `t₀ ≈ 0.0670382`, which gives
`N₀ ≈ 8.19195·10⁻⁴`, in agreement with the value `8.19·10⁻⁴` of the paper. The Lean proof does not
need uniqueness of the zero, and does not give a lower bound on `N₀`.

## Why it stops at 7.415, and what was tried

- The scheme (absorbing box by scalar comparison + one quadratic-plus-Volterra function + corner check)
  was scanned in floating point in `ε = 1 − N/δ_V`: the corner LMI is feasible for `ε ≤ 7·10⁻⁴`
  (`N ≥ 7.4142`) and infeasible at `ε = 10⁻³`. The obstruction is the size of the box, not the
  equilibrium: comparison only gives `0 ≤ E ≤ 2.35` while `E* ≈ ε`, and `E` multiplies `i` in `I'`.
  A constant `Q` has to work for the fast immune loop (`c ≈ 1.4·10⁴`) at both `E = 0` and `E = 2.35`.
- Heuristic reason (not proved): the loop `U → I → E → U` has gain `c V/(δ_I δ_E) · U ≈ 3730·U`, and on
  the box `U` ranges over `(0, ε]` while `U* ≈ ε/3730`. A single quadratic form treats `U`, `E`, `V` as
  free time-varying coefficients, and a three-lag negative feedback loop with a time-varying gain of a
  few units can be destabilised by switching; `3730 ε` reaches 2.2 at `N = 7.415`.
  Simulations show what really happens for larger `ε`: one large excursion (`E` overshoots, `U`
  collapses far below `U*`), then `U` regrows at rate at most `ε` with `E` following quasi-statically,
  and the approach to `P*` is monotone. A proof for larger `ε` has to use that slow–fast structure.
- To go lower one needs either a tighter absorbing set (a lower bound on `E` needs persistence of `U`,
  which is not available before convergence), or a function whose quadratic part depends on the
  state (`E`-dependent weights, or a polynomial multiplier certificate), or a different argument far
  from `δ_V`.
- Desk note #434 (the author of pull request #10) records dead ends for the full interval: the system
  is not monotone, the Jacobian is not diagonally stable over the relevant region, and a constant-weight
  second-compound-matrix criterion fails. Nothing here contradicts those findings; near `N₀` the
  equilibrium is a weak focus and a proof must be of a different kind.
- Not attempted: part (b) (the periodic orbit for `N < N₀`).

## Credits and tools

- The Lean definitions are those of pull request #10 (the proposed formal statement, by GitHub user
  brightburrow). Model and conjecture: Abernathy, Abernathy and Stevens, AIMS Mathematics 5(5) (2020)
  4136–4150, doi:10.3934/math.2020265.
- Written by Claude (model `claude-fable-5-2`, tool `claude-code`). The Lyapunov certificate was
  searched with cvxpy/Clarabel and verified in exact rational arithmetic in Python; the Routh–Hurwitz
  expression along the equilibrium curve was explored with sympy. Everything stated above as proved
  is proved in Lean 4 with Mathlib.

## Lean source

```lean
import Mathlib

/-!
# Partial results on the Abernathy–Abernathy–Stevens oncolytic virotherapy conjecture

Problem `oncolytic-virotherapy-abernathy-conjecture`
(https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture).

Two theorems, combined in `statement_near_threshold`:

* `part_a_near_threshold`: for every infusion rate `N` with `7.415 ≤ N < δ_V = 7.41935` the model has a
  positive equilibrium `P` such that every forward-global nonnegative solution with `U(0) > 0` converges
  to `P`.  This is part (a) of the conjecture on the sub-interval `[7.415, δ_V)` of `(N₀, δ_V)`; in
  particular it holds at the explicit rationals `N = 7.415, 7.416, …, 7.419`.
* `exists_hopfThreshold`: a Hopf threshold exists, i.e. there is a smallest positive infusion rate `N₀`
  at which the Routh–Hurwitz expression `a₃ a₂ a₁ - (a₁² + a₃² a₀)` of the positive equilibrium vanishes
  (`IsHopfThreshold N₀`), and `N₀ < 8.3·10⁻⁴`.

All definitions (`State … IsSolution`, `jacobian`, `routhHurwitz`, `IsHopfThreshold`) are copied verbatim
from the formal statement proposed in
https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10 (written by GitHub user brightburrow),
so that the theorems speak about exactly the same objects.  `statement_near_threshold` is that statement
with the hypothesis `N₀ < N` replaced by `7.415 ≤ N`; the range `N₀ < N < 7.415` is not covered.

Proof idea for the convergence.
1. Scalar comparison gives an absorbing box: eventually `V ≥ 0.9994`, then `U ≤ 0.00062`, then
   `V ≤ 5`, `I ≤ 0.00098`, `V ≤ 1.013`, `I ≤ 0.000195`, `E ≤ 2.35`.
2. With `(u,i,e,v) = x - P`, the function
   `L = (1/500) (U - U* - U* log (U/U*)) + Q(u,i,e,v)` (`Q` an explicit positive definite quadratic form in
   slow-fast coordinates) satisfies `dL/dt ≤ -(Q/100 + u²/10)` on the box.  The derivative is affine in
   the coefficients `(U, E, V)`, so it is enough to check the eight corners of the box, each by an exact
   `LDLᵀ` decomposition.
3. `L` decays exponentially, hence `x → P`.

Proof idea for the threshold.
1. The characteristic polynomial of the (sparse) Jacobian is computed in closed form, so `routhHurwitz`
   is an explicit polynomial in the coordinates of the equilibrium.
2. All positive equilibria are parametrised rationally by `t = I/V`: `P = Peq t` at the rate `N = Nfun t`,
   and `Nfun` is nonincreasing on `[0, tmax]`, `Nfun tmax = 0`.
3. `t ↦ routhHurwitz (Peq t)` is continuous, positive at `t = 0.067`, negative at `t = 0.07` and at `tmax`.
   Its greatest zero `t₀` in `[0.067, tmax]` gives `N₀ = Nfun t₀`: an equilibrium at a smaller positive rate
   has a larger `t`, where there is no zero.
-/

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

/-! ## Definitions (verbatim from the proposed formal statement) -/

/-- State vector `(U, I, E, V)` represented as `Fin 4 → ℝ`. -/
abbrev State := Fin 4 → ℝ

/-- Uninfected tumor cells `U`. -/
def U (x : State) : ℝ := x 0

/-- Infected tumor cells `I`. -/
def I (x : State) : ℝ := x 1

/-- Immune effector cells `E`. -/
def E (x : State) : ℝ := x 2

/-- Oncolytic virus population `V`. -/
def V (x : State) : ℝ := x 3

/-- Parameter `γ = 1`. -/
def γ : ℝ := 1

/-- Parameter `δ_I = 3.22581`. -/
noncomputable def δ_I : ℝ := 322581 / 100000

/-- Parameter `c = 13579.6`. -/
noncomputable def c : ℝ := 135796 / 10

/-- Parameter `δ_E = 1.12903`. -/
noncomputable def δ_E : ℝ := 112903 / 100000

/-- Parameter `α = 30.1451`. -/
noncomputable def α : ℝ := 301451 / 10000

/-- Parameter `δ_V = 7.41935`. -/
noncomputable def δ_V : ℝ := 741935 / 100000

/-- The nondimensional Abernathy-Abernathy-Stevens (2020) vector field at infusion rate `N`. -/
noncomputable def rhs (N : ℝ) (x : State) : State
  | 0 => U x * (1 - I x - U x) - U x * V x - U x * E x
  | 1 => U x * V x - γ * I x * E x - δ_I * I x
  | 2 => c * I x - δ_E * E x
  | 3 => N + α * δ_I * I x - δ_V * V x

/-- Membership in the nonnegative orthant `ℝ⁴_{≥ 0}`. -/
def InNonnegOrthant (x : State) : Prop :=
  ∀ k : Fin 4, 0 ≤ x k

/-- Membership in the strictly positive orthant `ℝ⁴_{> 0}`. -/
def InPosOrthant (x : State) : Prop :=
  ∀ k : Fin 4, 0 < x k

/-- A strictly positive equilibrium `P*` of the ODE at infusion rate `N`. -/
def IsPosEquilibrium (N : ℝ) (P : State) : Prop :=
  InPosOrthant P ∧ rhs N P = 0

/-- A forward-global nonnegative solution of `x'(t) = rhs N (x(t))` for `t ≥ 0`. -/
def IsSolution (N : ℝ) (x : ℝ → State) : Prop :=
  (∀ t : ℝ, 0 ≤ t → InNonnegOrthant (x t)) ∧
  (∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x (rhs N (x t)) (Set.Ici 0) t)

/-! ## Scalar comparison lemmas -/

/-- Linear comparison on a compact interval: if `y' ≤ b (m - y)` on `(T, T₁)` then
`y T₁ - m ≤ (y T - m) e^{-b (T₁ - T)}`. -/
theorem cmp_core {y y' : ℝ → ℝ} {T T₁ b m : ℝ} (hT : T ≤ T₁)
    (hc : ContinuousOn y (Set.Icc T T₁))
    (hd : ∀ t ∈ Set.Ioo T T₁, HasDerivAt y (y' t) t)
    (hle : ∀ t ∈ Set.Ioo T T₁, y' t ≤ b * (m - y t)) :
    y T₁ - m ≤ (y T - m) * Real.exp (-(b * (T₁ - T))) := by
  have hder : ∀ t ∈ Set.Ioo T T₁,
      HasDerivAt (fun t => (y t - m) * Real.exp (b * t))
        (y' t * Real.exp (b * t) + (y t - m) * (Real.exp (b * t) * (b * 1))) t := by
    intro t ht
    exact ((hd t ht).sub_const m).mul (((hasDerivAt_id' t).const_mul b).exp)
  have hanti : AntitoneOn (fun t => (y t - m) * Real.exp (b * t)) (Set.Icc T T₁) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc T T₁)
    · exact (hc.sub continuousOn_const).mul
        (Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn
    · intro t ht
      rw [interior_Icc] at ht
      exact (hder t ht).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      rw [(hder t ht).deriv]
      have h1 := hle t ht
      have hpos := Real.exp_pos (b * t)
      have h2 : y' t * Real.exp (b * t) + (y t - m) * (Real.exp (b * t) * (b * 1))
          = (y' t - b * (m - y t)) * Real.exp (b * t) := by ring
      rw [h2]
      exact mul_nonpos_of_nonpos_of_nonneg (by linarith) hpos.le
  have h3 := hanti (Set.left_mem_Icc.mpr hT) (Set.right_mem_Icc.mpr hT) hT
  simp only at h3
  have hpos : 0 < Real.exp (b * T₁) := Real.exp_pos _
  have h4 : Real.exp (-(b * (T₁ - T))) = Real.exp (b * T) / Real.exp (b * T₁) := by
    rw [← Real.exp_sub]; congr 1; ring
  rw [h4, ← mul_div_assoc, le_div_iff₀ hpos]
  exact h3

/-- If `y' ≤ b (m - y)` on `(T, ∞)` with `b > 0`, then eventually `y ≤ m + η`. -/
theorem eventually_le {y y' : ℝ → ℝ} {T b m η : ℝ} (hb : 0 < b) (hη : 0 < η)
    (hc : ContinuousOn y (Set.Ici T))
    (hd : ∀ t, T < t → HasDerivAt y (y' t) t)
    (hle : ∀ t, T < t → y' t ≤ b * (m - y t)) :
    ∃ T' : ℝ, T ≤ T' ∧ ∀ t, T' ≤ t → y t ≤ m + η := by
  refine ⟨T + |y T - m| / (b * η), ?_, ?_⟩
  · have : 0 ≤ |y T - m| / (b * η) := div_nonneg (abs_nonneg _) (mul_pos hb hη).le
    linarith
  · intro t ht
    have h0 : 0 ≤ |y T - m| / (b * η) := div_nonneg (abs_nonneg _) (mul_pos hb hη).le
    have hTt : T ≤ t := by linarith
    have hcore := cmp_core (y := y) (y' := y') (b := b) (m := m) hTt
      (hc.mono (fun s hs => hs.1))
      (fun s hs => hd s hs.1) (fun s hs => hle s hs.1)
    set s := b * (t - T) with hs
    have hs1 : |y T - m| ≤ η * s := by
      have : |y T - m| / (b * η) ≤ t - T := by linarith
      rw [div_le_iff₀ (mul_pos hb hη)] at this
      rw [hs]; linarith [this]
    have hexp : s + 1 ≤ Real.exp s := Real.add_one_le_exp s
    have hs0 : 0 ≤ s := by rw [hs]; exact mul_nonneg hb.le (by linarith)
    have h5 : (y T - m) * Real.exp (-s) ≤ η := by
      have h6 : (y T - m) * Real.exp (-s) ≤ |y T - m| * Real.exp (-s) :=
        mul_le_mul_of_nonneg_right (le_abs_self _) (Real.exp_pos _).le
      have h7 : |y T - m| * Real.exp (-s) ≤ (η * Real.exp s) * Real.exp (-s) := by
        apply mul_le_mul_of_nonneg_right _ (Real.exp_pos _).le
        have : η * s ≤ η * Real.exp s := by
          apply mul_le_mul_of_nonneg_left _ hη.le; linarith
        linarith
      have h8 : (η * Real.exp s) * Real.exp (-s) = η := by
        rw [mul_assoc, ← Real.exp_add]; simp
      linarith
    linarith

/-- If `y' ≥ b (m - y)` on `(T, ∞)` with `b > 0`, then eventually `y ≥ m - η`. -/
theorem eventually_ge {y y' : ℝ → ℝ} {T b m η : ℝ} (hb : 0 < b) (hη : 0 < η)
    (hc : ContinuousOn y (Set.Ici T))
    (hd : ∀ t, T < t → HasDerivAt y (y' t) t)
    (hle : ∀ t, T < t → b * (m - y t) ≤ y' t) :
    ∃ T' : ℝ, T ≤ T' ∧ ∀ t, T' ≤ t → m - η ≤ y t := by
  obtain ⟨T', hT', h⟩ := eventually_le (y := fun t => -y t) (y' := fun t => -y' t) (m := -m) hb hη
    hc.neg (fun t ht => (hd t ht).neg) (fun t ht => by have := hle t ht; linarith)
  exact ⟨T', hT', fun t ht => by have := h t ht; linarith⟩

/-! ## The quadratic part of the Lyapunov function -/

/-- Quadratic part of the Lyapunov function, written in the slow-fast coordinates
`ξ₀ = 5u/16`, `ξ₁ = i - ξ₀`, `ξ₂ = e/12000 - ξ₀`, `ξ₃ = v/13 - ξ₀`. -/
noncomputable def Q (u i e v : ℝ) : ℝ :=
  43 * (5 / 16 * u) ^ 2 + 8 * (i - 5 / 16 * u) ^ 2 + 48 * (e / 12000 - 5 / 16 * u) ^ 2
    + (v / 13 - 5 / 16 * u) ^ 2
    + 30 * ((5 / 16 * u) * (i - 5 / 16 * u)) + 82 * ((5 / 16 * u) * (e / 12000 - 5 / 16 * u))
    + 20 * ((i - 5 / 16 * u) * (e / 12000 - 5 / 16 * u))

/-- `∂Q/∂i`. -/
noncomputable def Qi (u i e v : ℝ) : ℝ :=
  16 * (i - 5 / 16 * u) + 30 * (5 / 16 * u) + 20 * (e / 12000 - 5 / 16 * u) + 0 * v

/-- `∂Q/∂e`. -/
noncomputable def Qe (u i e v : ℝ) : ℝ :=
  (96 * (e / 12000 - 5 / 16 * u) + 82 * (5 / 16 * u) + 20 * (i - 5 / 16 * u)) / 12000 + 0 * v

/-- `∂Q/∂v`. -/
noncomputable def Qv (u i e v : ℝ) : ℝ :=
  2 * (v / 13 - 5 / 16 * u) / 13 + 0 * (i + e)

/-- `∂Q/∂u`. -/
noncomputable def Qu (u i e v : ℝ) : ℝ :=
  5 / 16 * ((86 * (5 / 16 * u) + 30 * (i - 5 / 16 * u) + 82 * (e / 12000 - 5 / 16 * u))
    - (16 * (i - 5 / 16 * u) + 30 * (5 / 16 * u) + 20 * (e / 12000 - 5 / 16 * u))
    - (96 * (e / 12000 - 5 / 16 * u) + 82 * (5 / 16 * u) + 20 * (i - 5 / 16 * u))
    - 2 * (v / 13 - 5 / 16 * u))

/-- Chain rule for `Q` along four differentiable functions. -/
theorem hasDerivAt_Q {fu fi fe fv : ℝ → ℝ} {u' i' e' v' t : ℝ}
    (hu : HasDerivAt fu u' t) (hi : HasDerivAt fi i' t) (he : HasDerivAt fe e' t)
    (hv : HasDerivAt fv v' t) :
    HasDerivAt (fun s => Q (fu s) (fi s) (fe s) (fv s))
      (Qu (fu t) (fi t) (fe t) (fv t) * u' + Qi (fu t) (fi t) (fe t) (fv t) * i'
        + Qe (fu t) (fi t) (fe t) (fv t) * e' + Qv (fu t) (fi t) (fe t) (fv t) * v') t := by
  have h0 : HasDerivAt (fun s => 5 / 16 * fu s) (5 / 16 * u') t := hu.const_mul _
  have h1 : HasDerivAt (fun s => fi s - 5 / 16 * fu s) (i' - 5 / 16 * u') t := hi.sub h0
  have h2 : HasDerivAt (fun s => fe s / 12000 - 5 / 16 * fu s) (e' / 12000 - 5 / 16 * u') t :=
    (he.div_const _).sub h0
  have h3 : HasDerivAt (fun s => fv s / 13 - 5 / 16 * fu s) (v' / 13 - 5 / 16 * u') t :=
    (hv.div_const _).sub h0
  have hA := ((h0.pow 2).const_mul 43).add ((h1.pow 2).const_mul 8)
  have hB := (hA.add ((h2.pow 2).const_mul 48)).add (h3.pow 2)
  have hC := ((hB.add ((h0.mul h1).const_mul 30)).add ((h0.mul h2).const_mul 82)).add
    ((h1.mul h2).const_mul 20)
  have hD : HasDerivAt (fun s => Q (fu s) (fi s) (fe s) (fv s)) _ t := hC
  refine hD.congr_deriv ?_
  simp only [Qu, Qi, Qe, Qv]
  push_cast
  ring

/-! ## The key inequality

With `s = u + i + e + v`, the derivative of the Lyapunov function along a solution is bounded by
`F0 + U * FU + E * FE + V * FV - (Q/100 + u²/10)`, where `(U, E, V)` are the current values of three
coordinates.  The expression `F0 + U * FU + E * FE + V * FV` is affine in `(U, E, V)`. -/

/-- Part of the Lyapunov derivative that does not depend on `(U, E, V)`, including the margins
`Q/100 + u²/10` and the bounds for the two small terms that involve the equilibrium. -/
noncomputable def F0 (u i e v : ℝ) : ℝ :=
  -(1 / 500) * u * (u + i + e + v)
    + Qi u i e v * (-(322581 / 100000) * i)
    + Qe u i e v * (135796 / 10 * i - 112903 / 100000 * e)
    + Qv u i e v * (301451 / 10000 * (322581 / 100000) * i - 741935 / 100000 * v)
    + 3 / 5000 * (13 * (Qi u i e v / 2) ^ 2 + v ^ 2 / 13)
    + 1 / 20000000 * (12000 * (Qi u i e v / 2) ^ 2 + e ^ 2 / 12000)
    + 1 / 100 * Q u i e v + 1 / 10 * u ^ 2

/-- Coefficient of `U`. -/
noncomputable def FU (u i e v : ℝ) : ℝ := -(Qu u i e v * (u + i + e + v))

/-- Coefficient of `E`. -/
noncomputable def FE (u i e v : ℝ) : ℝ := -(Qi u i e v * i)

/-- Coefficient of `V`. -/
noncomputable def FV (u i e v : ℝ) : ℝ := Qi u i e v * u

/-! ### The eight corner inequalities (exact `LDLᵀ` certificates, generated by exact rational arithmetic) -/

theorem c000 (u i e v : ℝ) :
    F0 u i e v + 0 * FU u i e v + 0 * FE u i e v + 4997 / 5000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-324063534907/219732825000) * i + (-1235231/6761010000) * e + (-22670/225367) * v),
    sq_nonneg (i + (-78771116414556053605/1345526447480362385002702) * e + (-3277402255070134170000/96109031962883027500193) * v),
    sq_nonneg (e + (-94846413563239128249456223009000/700448378396431909457303838033) * v),
    sq_nonneg (v)]

theorem c001 (u i e v : ℝ) :
    F0 u i e v + 0 * FU u i e v + 0 * FE u i e v + 1013 / 1000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-337641774907/222915225000) * i + (-1278751/6858930000) * e + (-22670/228631) * v),
    sq_nonneg (i + (-81580444785326575205/1350086114710399090282702) * e + (-23470466355982991670000/675043057355199545141351) * v),
    sq_nonneg (e + (-884562016261319411298712322601000/6242926178450743861963780622297) * v),
    sq_nonneg (v)]

theorem c010 (u i e v : ℝ) :
    F0 u i e v + 0 * FU u i e v + 47 / 20 * FE u i e v + 4997 / 5000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-599013534907/219732825000) * i + (-1235231/6761010000) * e + (-22670/225367) * v),
    sq_nonneg (i + (6558548821193946395/2900110140101643785002702) * e + (-29019104372990939190000/1450055070050821892501351) * v),
    sq_nonneg (e + (-10116790968722460130469492643000/231095941397309336268975888691) * v),
    sq_nonneg (v)]

theorem c011 (u i e v : ℝ) :
    F0 u i e v + 0 * FU u i e v + 47 / 20 * FE u i e v + 1013 / 1000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-612591774907/222915225000) * i + (-1278751/6858930000) * e + (-22670/228631) * v),
    sq_nonneg (i + (4526999010423424795/2919603155683680490282702) * e + (-29547754943482991670000/1459801577841840245141351) * v),
    sq_nonneg (e + (-714447298797361984163062322601000/15515293911687222153749430622297) * v),
    sq_nonneg (v)]

theorem c100 (u i e v : ℝ) :
    F0 u i e v + 31 / 50000 * FU u i e v + 0 * FE u i e v + 4997 / 5000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-324075624907/219853725000) * i + (41581/450982000) * e + (-1469644/14656915) * v),
    sq_nonneg (i + (-71554011990583232175/1346302873504782482482702) * e + (-22948134338410105740000/673151436752391241241351) * v),
    sq_nonneg (e + (-455160615543006911387534790848125/1158063080067640852496673242922) * v),
    sq_nonneg (v)]

theorem c101 (u i e v : ℝ) :
    F0 u i e v + 31 / 50000 * FU u i e v + 0 * FE u i e v + 1013 / 1000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-337653864907/223036125000) * i + (116039/1372530000) * e + (-1469644/14869075) * v),
    sq_nonneg (i + (-73184616208992153775/1350860960685948787762702) * e + (-23476226130380558220000/675430480342974393881351) * v),
    sq_nonneg (e + (-484028152354079532890527986368125/1164964351764145396601343322922) * v),
    sq_nonneg (v)]

theorem c110 (u i e v : ℝ) :
    F0 u i e v + 31 / 50000 * FU u i e v + 47 / 20 * FE u i e v + 4997 / 5000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-599025624907/219853725000) * i + (41581/450982000) * e + (-1469644/14656915) * v),
    sq_nonneg (i + (47057367340666767825/2902007911208063882482702) * e + (-29009313605410105740000/1451003955604031941241351) * v),
    sq_nonneg (e + (413152602139043383672402709151875/3750195962687417337684573242922) * v),
    sq_nonneg (v)]

theorem c111 (u i e v : ℝ) :
    F0 u i e v + 31 / 50000 * FU u i e v + 47 / 20 * FE u i e v + 1013 / 1000 * FV u i e v ≤ 0 := by
  unfold F0 FU FE FV Qu Qi Qe Qv Q
  nlinarith [sq_nonneg (u + (-612603864907/223036125000) * i + (116039/1372530000) * e + (-1469644/14869075) * v),
    sq_nonneg (i + (46204541682257846225/2921499346741230187762702) * e + (-29537405397380558220000/1460749673370615093881351) * v),
    sq_nonneg (e + (376867003210520383801409513631875/3843309193410334708669243322922) * v),
    sq_nonneg (v)]

theorem Q_ge_u (u i e v : ℝ) : (1/25) * u ^ 2 ≤ Q u i e v := by
  unfold Q
  nlinarith [sq_nonneg (i + (1/9600) * e + (-15/128) * u),
    sq_nonneg (e + (-99375/71) * u),
    sq_nonneg (v + (-65/16) * u),
    sq_nonneg (u)]

theorem Q_ge_i (u i e v : ℝ) : 2 * i ^ 2 ≤ Q u i e v := by
  unfold Q
  nlinarith [sq_nonneg (u + (-17/30000) * e + (-2/65) * v + (-6/5) * i),
    sq_nonneg (e + (-40800/247) * v + (69600/19) * i),
    sq_nonneg (v + (338/47) * i),
    sq_nonneg (i)]

theorem Q_ge_e (u i e v : ℝ) : (1/100000000) * e ^ 2 ≤ Q u i e v := by
  unfold Q
  nlinarith [sq_nonneg (u + (-6/5) * i + (-2/65) * v + (-17/30000) * e),
    sq_nonneg (i + (-3/715) * v + (29/660000) * e),
    sq_nonneg (v + (-689/282000) * e),
    sq_nonneg (e)]

theorem Q_ge_v (u i e v : ℝ) : (1/1000) * v ^ 2 ≤ Q u i e v := by
  unfold Q
  nlinarith [sq_nonneg (u + (-6/5) * i + (-17/30000) * e + (-2/65) * v),
    sq_nonneg (i + (29/660000) * e + (-3/715) * v),
    sq_nonneg (e + (-318000/1781) * v),
    sq_nonneg (v)]
/-- A function that is affine in three variables is `≤ 0` on a box as soon as it is at the corners. -/
theorem affine_box {a fU fE fV x y z x1 y1 z0 z1 : ℝ}
    (hx0 : 0 ≤ x) (hx1 : x ≤ x1) (hy0 : 0 ≤ y) (hy1 : y ≤ y1) (hz0 : z0 ≤ z) (hz1 : z ≤ z1)
    (h000 : a + 0 * fU + 0 * fE + z0 * fV ≤ 0) (h001 : a + 0 * fU + 0 * fE + z1 * fV ≤ 0)
    (h010 : a + 0 * fU + y1 * fE + z0 * fV ≤ 0) (h011 : a + 0 * fU + y1 * fE + z1 * fV ≤ 0)
    (h100 : a + x1 * fU + 0 * fE + z0 * fV ≤ 0) (h101 : a + x1 * fU + 0 * fE + z1 * fV ≤ 0)
    (h110 : a + x1 * fU + y1 * fE + z0 * fV ≤ 0) (h111 : a + x1 * fU + y1 * fE + z1 * fV ≤ 0) :
    a + x * fU + y * fE + z * fV ≤ 0 := by
  have hxU : x * fU ≤ 0 * fU ∨ x * fU ≤ x1 * fU := by
    rcases le_total 0 fU with h | h
    · right; exact mul_le_mul_of_nonneg_right hx1 h
    · left; rw [zero_mul]; exact mul_nonpos_of_nonneg_of_nonpos hx0 h
  have hyE : y * fE ≤ 0 * fE ∨ y * fE ≤ y1 * fE := by
    rcases le_total 0 fE with h | h
    · right; exact mul_le_mul_of_nonneg_right hy1 h
    · left; rw [zero_mul]; exact mul_nonpos_of_nonneg_of_nonpos hy0 h
  have hzV : z * fV ≤ z0 * fV ∨ z * fV ≤ z1 * fV := by
    rcases le_total 0 fV with h | h
    · right; exact mul_le_mul_of_nonneg_right hz1 h
    · left; exact mul_le_mul_of_nonpos_right hz0 h
  rcases hxU with a1 | a1 <;> rcases hyE with a2 | a2 <;> rcases hzV with a3 | a3 <;> linarith

/-- The key inequality on the absorbing box. -/
theorem key (u i e v Uc Ec Vc : ℝ) (hU0 : 0 ≤ Uc) (hU1 : Uc ≤ 31 / 50000) (hE0 : 0 ≤ Ec)
    (hE1 : Ec ≤ 47 / 20) (hV0 : 4997 / 5000 ≤ Vc) (hV1 : Vc ≤ 1013 / 1000) :
    F0 u i e v + Uc * FU u i e v + Ec * FE u i e v + Vc * FV u i e v ≤ 0 :=
  affine_box hU0 hU1 hE0 hE1 hV0 hV1 (c000 u i e v) (c001 u i e v) (c010 u i e v) (c011 u i e v)
    (c100 u i e v) (c101 u i e v) (c110 u i e v) (c111 u i e v)

/-! ## The positive equilibrium -/

/-- For `7.415 ≤ N < δ_V` there is a positive equilibrium, with `U* ≤ 0.0006` and `I* ≤ 5·10⁻⁸`. -/
theorem exists_equilibrium {N : ℝ} (h1 : 7415 / 1000 ≤ N) (h2 : N < 741935 / 100000) :
    ∃ Us Is Es Vs : ℝ, 0 < Us ∧ 0 < Is ∧ 0 < Es ∧ 0 < Vs ∧ Us ≤ 3 / 5000 ∧ Is ≤ 1 / 20000000 ∧
      Us + Is + Es + Vs = 1 ∧ Us * Vs - Is * Es - 322581 / 100000 * Is = 0 ∧
      135796 / 10 * Is - 112903 / 100000 * Es = 0 ∧
      N + 301451 / 10000 * (322581 / 100000) * Is - 741935 / 100000 * Vs = 0 := by
  obtain ⟨n, hn⟩ : ∃ n : ℝ, n = N * (100000 / 741935) := ⟨_, rfl⟩
  have hn0 : 9994 / 10000 ≤ n := by rw [hn]; linarith
  have hn1 : n < 1 := by rw [hn]; linarith
  obtain ⟨k, hk⟩ : ∃ k : ℝ, k = 1357960000 / 112903 := ⟨_, rfl⟩
  obtain ⟨a, ha⟩ : ∃ a : ℝ, a = 301451 / 10000 * (322581 / 100000) * (100000 / 741935) :=
    ⟨_, rfl⟩
  have hk0 : 12000 ≤ k := by rw [hk]; norm_num
  have ha0 : 0 < a := by rw [ha]; norm_num
  obtain ⟨f, hf⟩ : ∃ f : ℝ → ℝ, ∀ x, f x =
      (1 - n - (1 + a + k) * x) * (n + a * x) - x * (k * x + 322581 / 100000) :=
    ⟨_, fun _ => rfl⟩
  have hκ : 0 < 1 + a + k := by linarith
  obtain ⟨Im, hIm⟩ : ∃ Im : ℝ, Im = (1 - n) / (1 + a + k) := ⟨_, rfl⟩
  have hIm0 : 0 < Im := by rw [hIm]; exact div_pos (by linarith) hκ
  have hIm1 : (1 + a + k) * Im = 1 - n := by rw [hIm]; field_simp
  have hf0 : 0 < f 0 := by
    have : f 0 = (1 - n) * n := by rw [hf]; ring
    rw [this]; exact mul_pos (by linarith) (by linarith)
  have hfm : f Im < 0 := by
    have : f Im = -(Im * (k * Im + 322581 / 100000)) := by rw [hf, hIm1]; ring
    rw [this]
    have : 0 < Im * (k * Im + 322581 / 100000) :=
      mul_pos hIm0 (add_pos (mul_pos (by linarith) hIm0) (by norm_num))
    linarith
  have hcont : ContinuousOn f (Set.Icc 0 Im) := by
    have : f = fun x => (1 - n - (1 + a + k) * x) * (n + a * x) - x * (k * x + 322581 / 100000) :=
      funext hf
    rw [this]
    exact Continuous.continuousOn (by fun_prop)
  obtain ⟨Is, hIs, hfI⟩ := intermediate_value_Icc' hIm0.le hcont ⟨hfm.le, hf0.le⟩
  have hIs0 : 0 < Is := lt_of_le_of_ne hIs.1 (fun h => by rw [← h] at hfI; linarith)
  have hIs1 : Is < Im := lt_of_le_of_ne hIs.2 (fun h => by rw [h] at hfI; linarith)
  have hUs : 0 < 1 - n - (1 + a + k) * Is := by
    have := mul_lt_mul_of_pos_left hIs1 hκ
    linarith
  refine ⟨1 - n - (1 + a + k) * Is, Is, k * Is, n + a * Is, hUs, hIs0, by positivity,
    by positivity, ?_, ?_, by ring, ?_, ?_, ?_⟩
  · have : 0 < (1 + a + k) * Is := mul_pos hκ hIs0
    linarith
  · nlinarith [mul_pos hκ hIs0, mul_pos ha0 hIs0]
  · have := hf Is
    rw [hfI] at this
    linarith
  · rw [hk]; ring
  · rw [hn, ha]; ring

/-! ## Positivity of `U` -/

/-- A nonnegative solution of `U' = U g` that starts positive stays positive. -/
theorem pos_of_logistic {fU g : ℝ → ℝ} (nnU : ∀ t, 0 ≤ t → 0 ≤ fU t)
    (cU : ContinuousOn fU (Set.Ici 0)) (cg : ContinuousOn g (Set.Ici 0))
    (dU : ∀ t, 0 < t → HasDerivAt fU (fU t * g t) t) (hU0 : 0 < fU 0) :
    ∀ t, 0 ≤ t → 0 < fU t := by
  intro t ht
  obtain ⟨s, _, hmin⟩ := isCompact_Icc.exists_isMinOn (Set.nonempty_Icc.mpr ht)
    (cg.mono (fun r hr => hr.1))
  have hcore := cmp_core (y := fun r => -fU r) (y' := fun r => -(fU r * g r)) (b := -g s) (m := 0)
    ht (cU.neg.mono (fun r hr => hr.1)) (fun r hr => (dU r hr.1).neg)
    (fun r hr => by
      have h1 : g s ≤ g r := hmin ⟨hr.1.le, hr.2.le⟩
      have h2 := nnU r hr.1.le
      nlinarith [mul_le_mul_of_nonneg_left h1 h2])
  have hexp : 0 < Real.exp (-(-g s * (t - 0))) := Real.exp_pos _
  nlinarith [mul_pos hU0 hexp]

/-! ## The absorbing box -/

/-- Every nonnegative solution eventually enters (and stays in) the box
`U ≤ 0.00062`, `E ≤ 2.35`, `0.9994 ≤ V ≤ 1.013`. -/
theorem absorb {N : ℝ} (h1 : 7415 / 1000 ≤ N) (h2 : N < 741935 / 100000) {fU fI fE fV : ℝ → ℝ}
    (nnU : ∀ t, 0 ≤ t → 0 ≤ fU t) (nnI : ∀ t, 0 ≤ t → 0 ≤ fI t) (nnE : ∀ t, 0 ≤ t → 0 ≤ fE t)
    (nnV : ∀ t, 0 ≤ t → 0 ≤ fV t)
    (cU : ContinuousOn fU (Set.Ici 0)) (cI : ContinuousOn fI (Set.Ici 0))
    (cE : ContinuousOn fE (Set.Ici 0)) (cV : ContinuousOn fV (Set.Ici 0))
    (dU : ∀ t, 0 < t → HasDerivAt fU (fU t * (1 - fI t - fU t) - fU t * fV t - fU t * fE t) t)
    (dI : ∀ t, 0 < t → HasDerivAt fI (fU t * fV t - fI t * fE t - 322581 / 100000 * fI t) t)
    (dE : ∀ t, 0 < t → HasDerivAt fE (135796 / 10 * fI t - 112903 / 100000 * fE t) t)
    (dV : ∀ t, 0 < t → HasDerivAt fV
      (N + 301451 / 10000 * (322581 / 100000) * fI t - 741935 / 100000 * fV t) t) :
    ∃ T : ℝ, 0 < T ∧ ∀ t, T ≤ t →
      fU t ≤ 31 / 50000 ∧ fE t ≤ 47 / 20 ∧ 4997 / 5000 ≤ fV t ∧ fV t ≤ 1013 / 1000 := by
  -- Stage 1: `V' ≥ δ_V (N/δ_V - V)`, so eventually `V ≥ 0.9994`.
  obtain ⟨T1, hT1, s1⟩ := eventually_ge (y := fV)
    (y' := fun t => N + 301451 / 10000 * (322581 / 100000) * fI t - 741935 / 100000 * fV t)
    (T := 0) (b := 741935 / 100000) (m := N * (100000 / 741935)) (η := 1 / 100000)
    (by norm_num) (by norm_num) cV dV
    (fun t ht => by
      have := nnI t ht.le
      linarith)
  have V1 : ∀ t, T1 ≤ t → 4997 / 5000 ≤ fV t := fun t ht => by
    have := s1 t ht; linarith
  -- Stage 2: `U' ≤ U (0.0006 - U)`, so eventually `U ≤ 0.00062`.
  obtain ⟨T2, hT2, s2⟩ := eventually_le (y := fU)
    (y' := fun t => fU t * (1 - fI t - fU t) - fU t * fV t - fU t * fE t)
    (T := T1) (b := 3 / 5000) (m := 3 / 5000) (η := 1 / 50000) (by norm_num) (by norm_num)
    (cU.mono (Set.Ici_subset_Ici.mpr hT1)) (fun t ht => dU t (by linarith))
    (fun t ht => by
      have hU := nnU t (by linarith)
      have hI := nnI t (by linarith)
      have hE := nnE t (by linarith)
      have hV := V1 t ht.le
      nlinarith [mul_nonneg hU hI, mul_nonneg hU hE, mul_nonneg hU (sub_nonneg.mpr hV),
        sq_nonneg (fU t - 3 / 5000)])
  have U2 : ∀ t, T2 ≤ t → fU t ≤ 31 / 50000 := fun t ht => by
    have := s2 t ht; linarith
  -- Stage 3: `Z = V + 2 α I` satisfies `Z' ≤ (δ_I/2) (2 δ_V/δ_I - Z)`, so eventually `V ≤ 5`.
  obtain ⟨T3, hT3, s3⟩ := eventually_le (y := fun t => fV t + 2 * (301451 / 10000) * fI t)
    (y' := fun t => (N + 301451 / 10000 * (322581 / 100000) * fI t - 741935 / 100000 * fV t)
      + 2 * (301451 / 10000) * (fU t * fV t - fI t * fE t - 322581 / 100000 * fI t))
    (T := T2) (b := 322581 / 200000) (m := 2 * (741935 / 100000) * (100000 / 322581))
    (η := 2 / 5) (by norm_num) (by norm_num)
    ((cV.add (continuousOn_const.mul cI)).mono (Set.Ici_subset_Ici.mpr (by linarith)))
    (fun t ht => (dV t (by linarith)).add ((dI t (by linarith)).const_mul _))
    (fun t ht => by
      have hI := nnI t (by linarith)
      have hE := nnE t (by linarith)
      have hV := nnV t (by linarith)
      have hUle := U2 t ht.le
      nlinarith [mul_nonneg hI hE, mul_nonneg hV (sub_nonneg.mpr hUle)])
  have V3 : ∀ t, T3 ≤ t → fV t ≤ 5 := fun t ht => by
    have := s3 t ht
    have hI := nnI t (by linarith)
    linarith
  -- Stage 4: `I' ≤ 0.00062 · 5 - δ_I I`, so eventually `I ≤ 0.00098`.
  obtain ⟨T4, hT4, s4⟩ := eventually_le (y := fI)
    (y' := fun t => fU t * fV t - fI t * fE t - 322581 / 100000 * fI t)
    (T := T3) (b := 322581 / 100000) (m := 31 / 50000 * 5 * (100000 / 322581))
    (η := 49 / 50000 - 31 / 50000 * 5 * (100000 / 322581)) (by norm_num) (by norm_num)
    (cI.mono (Set.Ici_subset_Ici.mpr (by linarith))) (fun t ht => dI t (by linarith))
    (fun t ht => by
      have hU := nnU t (by linarith)
      have hI := nnI t (by linarith)
      have hE := nnE t (by linarith)
      have hV := nnV t (by linarith)
      have hUle := U2 t (by linarith)
      have hVle := V3 t ht.le
      nlinarith [mul_nonneg hI hE, mul_le_mul hUle hVle hV (by norm_num : (0:ℝ) ≤ 31 / 50000)])
  have I4 : ∀ t, T4 ≤ t → fI t ≤ 49 / 50000 := fun t ht => by
    have := s4 t ht; linarith
  -- Stage 5: `V' ≤ δ_V (1 + α δ_I · 0.00098/δ_V - V)`, so eventually `V ≤ 1.013`.
  obtain ⟨T5, hT5, s5⟩ := eventually_le (y := fV)
    (y' := fun t => N + 301451 / 10000 * (322581 / 100000) * fI t - 741935 / 100000 * fV t)
    (T := T4) (b := 741935 / 100000)
    (m := 1 + 301451 / 10000 * (322581 / 100000) * (49 / 50000) * (100000 / 741935))
    (η := 1013 / 1000 - (1 + 301451 / 10000 * (322581 / 100000) * (49 / 50000) * (100000 / 741935)))
    (by norm_num) (by norm_num)
    (cV.mono (Set.Ici_subset_Ici.mpr (by linarith))) (fun t ht => dV t (by linarith))
    (fun t ht => by
      have hIle := I4 t ht.le
      linarith)
  have V5 : ∀ t, T5 ≤ t → fV t ≤ 1013 / 1000 := fun t ht => by
    have := s5 t ht; linarith
  -- Stage 6: `I' ≤ 0.00062 · 1.013 - δ_I I`, so eventually `I ≤ 0.000195`.
  obtain ⟨T6, hT6, s6⟩ := eventually_le (y := fI)
    (y' := fun t => fU t * fV t - fI t * fE t - 322581 / 100000 * fI t)
    (T := T5) (b := 322581 / 100000) (m := 31 / 50000 * (1013 / 1000) * (100000 / 322581))
    (η := 39 / 200000 - 31 / 50000 * (1013 / 1000) * (100000 / 322581)) (by norm_num)
    (by norm_num)
    (cI.mono (Set.Ici_subset_Ici.mpr (by linarith))) (fun t ht => dI t (by linarith))
    (fun t ht => by
      have hI := nnI t (by linarith)
      have hE := nnE t (by linarith)
      have hV := nnV t (by linarith)
      have hUle := U2 t (by linarith)
      have hVle := V5 t ht.le
      nlinarith [mul_nonneg hI hE, mul_le_mul hUle hVle hV (by norm_num : (0:ℝ) ≤ 31 / 50000)])
  have I6 : ∀ t, T6 ≤ t → fI t ≤ 39 / 200000 := fun t ht => by
    have := s6 t ht; linarith
  -- Stage 7: `E' ≤ c · 0.000195 - δ_E E`, so eventually `E ≤ 2.35`.
  obtain ⟨T7, hT7, s7⟩ := eventually_le (y := fE)
    (y' := fun t => 135796 / 10 * fI t - 112903 / 100000 * fE t)
    (T := T6) (b := 112903 / 100000) (m := 135796 / 10 * (39 / 200000) * (100000 / 112903))
    (η := 47 / 20 - 135796 / 10 * (39 / 200000) * (100000 / 112903)) (by norm_num) (by norm_num)
    (cE.mono (Set.Ici_subset_Ici.mpr (by linarith))) (fun t ht => dE t (by linarith))
    (fun t ht => by
      have hIle := I6 t ht.le
      linarith)
  have E7 : ∀ t, T7 ≤ t → fE t ≤ 47 / 20 := fun t ht => by
    have := s7 t ht; linarith
  exact ⟨T7 + 1, by linarith, fun t ht =>
    ⟨U2 t (by linarith), E7 t (by linarith), V1 t (by linarith), V5 t (by linarith)⟩⟩

/-! ## The Lyapunov derivative on the box -/

/-- On the box, the derivative of `L = (1/500) (U - U* - U* log (U/U*)) + Q(x - P*)` along the vector
field is at most `-(Q/100 + u²/10)`. -/
theorem deriv_bound {N Us Is Es Vs fu fi fe fv u i e v : ℝ}
    (hu : u = fu - Us) (hi : i = fi - Is) (he : e = fe - Es) (hv : v = fv - Vs)
    (hUs : 0 < Us) (hIs : 0 < Is) (hUsHi : Us ≤ 3 / 5000) (hIsHi : Is ≤ 1 / 20000000)
    (eq0 : Us + Is + Es + Vs = 1) (eq1 : Us * Vs - Is * Es - 322581 / 100000 * Is = 0)
    (eq2 : 135796 / 10 * Is - 112903 / 100000 * Es = 0)
    (eq3 : N + 301451 / 10000 * (322581 / 100000) * Is - 741935 / 100000 * Vs = 0)
    (hfu0 : 0 ≤ fu) (hfu1 : fu ≤ 31 / 50000) (hfe0 : 0 ≤ fe) (hfe1 : fe ≤ 47 / 20)
    (hfv0 : 4997 / 5000 ≤ fv) (hfv1 : fv ≤ 1013 / 1000) :
    1 / 500 * (u * (1 - fi - fu - fv - fe))
      + (Qu u i e v * (fu * (1 - fi - fu - fv - fe))
        + Qi u i e v * (fu * fv - fi * fe - 322581 / 100000 * fi)
        + Qe u i e v * (135796 / 10 * fi - 112903 / 100000 * fe)
        + Qv u i e v * (N + 301451 / 10000 * (322581 / 100000) * fi - 741935 / 100000 * fv))
      ≤ -(1 / 100 * Q u i e v + 1 / 10 * u ^ 2) := by
  have hkey := key u i e v fu fe fv hfu0 hfu1 hfe0 hfe1 hfv0 hfv1
  have hpert : Qi u i e v * (Us * v - Is * e)
      ≤ 3 / 5000 * (13 * (Qi u i e v / 2) ^ 2 + v ^ 2 / 13)
        + 1 / 20000000 * (12000 * (Qi u i e v / 2) ^ 2 + e ^ 2 / 12000) := by
    obtain ⟨q, hq⟩ : ∃ q : ℝ, q = Qi u i e v / 2 := ⟨_, rfl⟩
    have hq2 : Qi u i e v = 2 * q := by rw [hq]; ring
    rw [← hq, hq2]
    have a1 : 0 ≤ 13 * q ^ 2 + v ^ 2 / 13 - 2 * q * v := by nlinarith [sq_nonneg (13 * q - v)]
    have a2 : 0 ≤ 12000 * q ^ 2 + e ^ 2 / 12000 + 2 * q * e := by
      nlinarith [sq_nonneg (12000 * q + e)]
    have a3 : 0 ≤ 13 * q ^ 2 + v ^ 2 / 13 := by positivity
    have a4 : 0 ≤ 12000 * q ^ 2 + e ^ 2 / 12000 := by positivity
    nlinarith [mul_nonneg hUs.le a1, mul_nonneg hIs.le a2, mul_nonneg (sub_nonneg.mpr hUsHi) a3,
      mul_nonneg (sub_nonneg.mpr hIsHi) a4]
  have hid : 1 / 500 * (u * (1 - fi - fu - fv - fe))
      + (Qu u i e v * (fu * (1 - fi - fu - fv - fe))
        + Qi u i e v * (fu * fv - fi * fe - 322581 / 100000 * fi)
        + Qe u i e v * (135796 / 10 * fi - 112903 / 100000 * fe)
        + Qv u i e v * (N + 301451 / 10000 * (322581 / 100000) * fi - 741935 / 100000 * fv))
      = (F0 u i e v + fu * FU u i e v + fe * FE u i e v + fv * FV u i e v)
        - (3 / 5000 * (13 * (Qi u i e v / 2) ^ 2 + v ^ 2 / 13)
          + 1 / 20000000 * (12000 * (Qi u i e v / 2) ^ 2 + e ^ 2 / 12000))
        - 1 / 100 * Q u i e v - 1 / 10 * u ^ 2 + Qi u i e v * (Us * v - Is * e) := by
    unfold F0 FU FE FV
    subst hu hi he hv
    linear_combination (-(1 / 500 * (fu - Us) + Qu (fu - Us) (fi - Is) (fe - Es) (fv - Vs) * fu)) * eq0
      + Qi (fu - Us) (fi - Is) (fe - Es) (fv - Vs) * eq1
      + Qe (fu - Us) (fi - Is) (fe - Es) (fv - Vs) * eq2
      + Qv (fu - Us) (fi - Is) (fe - Es) (fv - Vs) * eq3
  linarith

/-! ## Exponential decay of the Lyapunov function -/

/-- Inside the box the quadratic part `Q(x(t) - P*)` decays exponentially. -/
theorem lyap_decay {N Us Is Es Vs T : ℝ} {fU fI fE fV : ℝ → ℝ} (hT : 0 < T)
    (hUs : 0 < Us) (hIs : 0 < Is) (hUsHi : Us ≤ 3 / 5000) (hIsHi : Is ≤ 1 / 20000000)
    (eq0 : Us + Is + Es + Vs = 1) (eq1 : Us * Vs - Is * Es - 322581 / 100000 * Is = 0)
    (eq2 : 135796 / 10 * Is - 112903 / 100000 * Es = 0)
    (eq3 : N + 301451 / 10000 * (322581 / 100000) * Is - 741935 / 100000 * Vs = 0)
    (posU : ∀ t, 0 ≤ t → 0 < fU t) (nnE : ∀ t, 0 ≤ t → 0 ≤ fE t)
    (dU : ∀ t, 0 < t → HasDerivAt fU (fU t * (1 - fI t - fU t) - fU t * fV t - fU t * fE t) t)
    (dI : ∀ t, 0 < t → HasDerivAt fI (fU t * fV t - fI t * fE t - 322581 / 100000 * fI t) t)
    (dE : ∀ t, 0 < t → HasDerivAt fE (135796 / 10 * fI t - 112903 / 100000 * fE t) t)
    (dV : ∀ t, 0 < t → HasDerivAt fV
      (N + 301451 / 10000 * (322581 / 100000) * fI t - 741935 / 100000 * fV t) t)
    (box : ∀ t, T ≤ t →
      fU t ≤ 31 / 50000 ∧ fE t ≤ 47 / 20 ∧ 4997 / 5000 ≤ fV t ∧ fV t ≤ 1013 / 1000) :
    ∃ C ρ : ℝ, 0 < ρ ∧ ∀ t, T ≤ t →
      Q (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs) ≤ C * Real.exp (-(ρ * (t - T))) := by
  obtain ⟨G, hG⟩ : ∃ G : ℝ → ℝ, ∀ t, G t = fU t - Us - Us * (Real.log (fU t) - Real.log Us) :=
    ⟨_, fun _ => rfl⟩
  obtain ⟨W, hW⟩ : ∃ W : ℝ → ℝ, ∀ t, W t = Q (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs) :=
    ⟨_, fun _ => rfl⟩
  obtain ⟨L, hL⟩ : ∃ L : ℝ → ℝ, ∀ t, L t = 1 / 500 * G t + W t := ⟨_, fun _ => rfl⟩
  obtain ⟨L', hL'⟩ : ∃ L' : ℝ → ℝ, ∀ t, L' t =
      1 / 500 * ((fU t - Us) * (1 - fI t - fU t - fV t - fE t))
      + (Qu (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs) * (fU t * (1 - fI t - fU t - fV t - fE t))
        + Qi (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs)
          * (fU t * fV t - fI t * fE t - 322581 / 100000 * fI t)
        + Qe (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs)
          * (135796 / 10 * fI t - 112903 / 100000 * fE t)
        + Qv (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs)
          * (N + 301451 / 10000 * (322581 / 100000) * fI t - 741935 / 100000 * fV t)) :=
    ⟨_, fun _ => rfl⟩
  -- the derivative of `L`
  have hLd : ∀ t, 0 < t → HasDerivAt L (L' t) t := by
    intro t ht
    have hp := posU t ht.le
    have dU' : HasDerivAt fU (fU t * (1 - fI t - fU t - fV t - fE t)) t :=
      (dU t ht).congr_deriv (by ring)
    have hlog : HasDerivAt (fun s => Real.log (fU s)) (1 - fI t - fU t - fV t - fE t) t :=
      (dU'.log hp.ne').congr_deriv (by field_simp)
    have hGd := (dU'.sub_const Us).sub ((hlog.sub_const (Real.log Us)).const_mul Us)
    have hQd := hasDerivAt_Q (dU'.sub_const Us) ((dI t ht).sub_const Is) ((dE t ht).sub_const Es)
      ((dV t ht).sub_const Vs)
    have hsum := (hGd.const_mul (1 / 500)).add hQd
    have hfun : L = fun s => 1 / 500 * (fU s - Us - Us * (Real.log (fU s) - Real.log Us))
        + Q (fU s - Us) (fI s - Is) (fE s - Es) (fV s - Vs) := by
      funext s; rw [hL, hG, hW]
    rw [hfun, hL']
    exact hsum.congr_deriv (by ring)
  have hLcont : ∀ t, T ≤ t → ContinuousOn L (Set.Icc T t) := fun t _ s hs =>
    (hLd s (by linarith [hs.1])).continuousAt.continuousWithinAt
  -- the bound on the derivative inside the box
  have hbound : ∀ t, T ≤ t → L' t ≤ -(1 / 100 * W t + 1 / 10 * (fU t - Us) ^ 2) := by
    intro t ht
    obtain ⟨b1, b2, b3, b4⟩ := box t ht
    rw [hL', hW]
    exact deriv_bound rfl rfl rfl rfl hUs hIs hUsHi hIsHi eq0 eq1 eq2 eq3
      (posU t (by linarith)).le b1 (nnE t (by linarith)) b2 b3 b4
  -- elementary facts on the Volterra part `G` and on `W`
  have hW0 : ∀ t, 0 ≤ W t := fun t => by
    rw [hW]
    have := Q_ge_u (fU t - Us) (fI t - Is) (fE t - Es) (fV t - Vs)
    nlinarith [sq_nonneg (fU t - Us)]
  have hlogdiv : ∀ t, 0 ≤ t → Real.log (fU t / Us) = Real.log (fU t) - Real.log Us := fun t ht =>
    Real.log_div (posU t ht).ne' hUs.ne'
  have hG0 : ∀ t, 0 ≤ t → 0 ≤ G t := fun t ht => by
    have hp := posU t ht
    have h3 := Real.log_le_sub_one_of_pos (div_pos hp hUs)
    rw [hlogdiv t ht] at h3
    have h4 : Us * (fU t / Us - 1) = fU t - Us := by field_simp
    have h5 := mul_le_mul_of_nonneg_left h3 hUs.le
    rw [hG]; linarith
  have hG1 : ∀ t, 0 ≤ t → G t ≤ (fU t - Us) ^ 2 / fU t := fun t ht => by
    have hp := posU t ht
    have h3 := Real.one_sub_inv_le_log_of_pos (div_pos hp hUs)
    rw [hlogdiv t ht] at h3
    have h4 : Us * (1 - (fU t / Us)⁻¹) = Us - Us ^ 2 / fU t := by field_simp
    have h5 := mul_le_mul_of_nonneg_left h3 hUs.le
    have h6 : (fU t - Us) ^ 2 / fU t = fU t - 2 * Us + Us ^ 2 / fU t := by field_simp; ring
    rw [hG, h6]; linarith
  -- `L` is nonincreasing after time `T`
  have hLT : ∀ t, T ≤ t → L t ≤ L T := by
    intro t ht
    have h3 := cmp_core (y := L) (y' := L') (b := 0) (m := 0) ht (hLcont t ht)
      (fun s hs => hLd s (by linarith [hs.1]))
      (fun s hs => by
        have h4 := hbound s hs.1.le
        have h5 := hW0 s
        nlinarith [sq_nonneg (fU s - Us)])
    simpa using h3
  -- hence `U` stays away from `0`
  obtain ⟨m₀, hm0, hm⟩ : ∃ m₀ : ℝ, 0 < m₀ ∧ ∀ t, T ≤ t → m₀ ≤ fU t := by
    refine ⟨Us * Real.exp (-1 - 500 * L T / Us), by positivity, fun t ht => ?_⟩
    have ht0 : 0 ≤ t := by linarith
    have hp := posU t ht0
    have h3 : G t ≤ 500 * L T := by
      have h4 := hLT t ht
      have h5 := hW0 t
      rw [hL t] at h4
      linarith
    have h6 : -1 - 500 * L T / Us ≤ Real.log (fU t) - Real.log Us := by
      have h7 : Us * (-1 - 500 * L T / Us) = -Us - 500 * L T := by field_simp
      have h8 : Us * (-1 - 500 * L T / Us) ≤ Us * (Real.log (fU t) - Real.log Us) := by
        rw [h7]
        have h9 := hG t
        linarith
      exact le_of_mul_le_mul_left h8 hUs
    have h10 : Real.exp (Real.log Us + (-1 - 500 * L T / Us)) ≤ Real.exp (Real.log (fU t)) :=
      Real.exp_le_exp.mpr (by linarith)
    rw [Real.exp_add, Real.exp_log hUs, Real.exp_log hp] at h10
    exact h10
  -- exponential decay
  obtain ⟨ρ, hρdef⟩ : ∃ ρ : ℝ, ρ = min (1 / 100) (50 * m₀) := ⟨_, rfl⟩
  have hρ : 0 < ρ := by rw [hρdef]; exact lt_min (by norm_num) (by positivity)
  have hρ1 : ρ ≤ 1 / 100 := by rw [hρdef]; exact min_le_left _ _
  have hρ2 : ρ ≤ 50 * m₀ := by rw [hρdef]; exact min_le_right _ _
  have hrate : ∀ t, T ≤ t → L' t ≤ ρ * (0 - L t) := by
    intro t ht
    have ht0 : 0 ≤ t := by linarith
    have hb := hbound t ht
    have hmt := hm t ht
    have hsq : 0 ≤ (fU t - Us) ^ 2 := sq_nonneg _
    have h3 : G t ≤ (fU t - Us) ^ 2 / m₀ :=
      le_trans (hG1 t ht0) (div_le_div_of_nonneg_left hsq hm0 hmt)
    have h4 : ρ * G t ≤ 50 * m₀ * ((fU t - Us) ^ 2 / m₀) := by
      have h5 : ρ * G t ≤ ρ * ((fU t - Us) ^ 2 / m₀) := mul_le_mul_of_nonneg_left h3 hρ.le
      have h6 : ρ * ((fU t - Us) ^ 2 / m₀) ≤ 50 * m₀ * ((fU t - Us) ^ 2 / m₀) :=
        mul_le_mul_of_nonneg_right hρ2 (div_nonneg hsq hm0.le)
      linarith
    have h7 : 50 * m₀ * ((fU t - Us) ^ 2 / m₀) = 50 * (fU t - Us) ^ 2 := by field_simp
    have h8 : ρ * W t ≤ 1 / 100 * W t := mul_le_mul_of_nonneg_right hρ1 (hW0 t)
    rw [hL t]
    nlinarith
  refine ⟨L T, ρ, hρ, fun t ht => ?_⟩
  have h3 := cmp_core (y := L) (y' := L') (b := ρ) (m := 0) ht (hLcont t ht)
    (fun s hs => hLd s (by linarith [hs.1])) (fun s hs => hrate s hs.1.le)
  have h4 : W t ≤ L t := by
    have := hG0 t (by linarith)
    rw [hL t]; linarith
  rw [← hW t]
  simp only [sub_zero] at h3
  linarith


/-! ## Convergence -/

/-- Exponential decay of a weighted square forces convergence. -/
theorem tendsto_of_sq_le {f : ℝ → ℝ} {l a C ρ T : ℝ} (ha : 0 < a) (hρ : 0 < ρ)
    (h : ∀ t, T ≤ t → a * (f t - l) ^ 2 ≤ C * Real.exp (-(ρ * (t - T)))) :
    Filter.Tendsto f Filter.atTop (nhds l) := by
  have hexp : Filter.Tendsto (fun t : ℝ => C / a * Real.exp (-(ρ * (t - T))))
      Filter.atTop (nhds 0) := by
    have h1 : Filter.Tendsto (fun t : ℝ => ρ * (t - T)) Filter.atTop Filter.atTop := by
      apply Filter.Tendsto.const_mul_atTop hρ
      simpa [sub_eq_add_neg] using
        Filter.tendsto_atTop_add_const_right Filter.atTop (-T) Filter.tendsto_id
    have h2 := Real.tendsto_exp_neg_atTop_nhds_zero.comp h1
    have h3 := h2.const_mul (C / a)
    simpa using h3
  have hsq : Filter.Tendsto (fun t => (f t - l) ^ 2) Filter.atTop (nhds 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hexp ?_ ?_
    · exact Filter.Eventually.of_forall (fun t => sq_nonneg _)
    · filter_upwards [Filter.eventually_ge_atTop T] with t ht
      have := h t ht
      rw [div_mul_eq_mul_div, le_div_iff₀ ha]
      linarith
  have habs : Filter.Tendsto (fun t => |f t - l|) Filter.atTop (nhds 0) := by
    have h5 := (Real.continuous_sqrt.tendsto 0).comp hsq
    rw [Real.sqrt_zero] at h5
    refine Filter.Tendsto.congr (fun t => ?_) h5
    show Real.sqrt ((f t - l) ^ 2) = |f t - l|
    exact Real.sqrt_sq_eq_abs _
  have h0 : Filter.Tendsto (fun t => f t - l) Filter.atTop (nhds 0) :=
    (tendsto_zero_iff_abs_tendsto_zero _).mpr habs
  have h4 := h0.add_const l
  simpa using h4

/-! ## The vector field in coordinates -/

theorem rhs_zero (N : ℝ) (x : State) :
    rhs N x 0 = x 0 * (1 - x 1 - x 0) - x 0 * x 3 - x 0 * x 2 := rfl

theorem rhs_one (N : ℝ) (x : State) :
    rhs N x 1 = x 0 * x 3 - x 1 * x 2 - 322581 / 100000 * x 1 := by
  show U x * V x - γ * I x * E x - δ_I * I x = _
  simp only [U, I, E, V, γ, δ_I]
  ring

theorem rhs_two (N : ℝ) (x : State) :
    rhs N x 2 = 135796 / 10 * x 1 - 112903 / 100000 * x 2 := by
  show c * I x - δ_E * E x = _
  simp only [I, E, c, δ_E]

theorem rhs_three (N : ℝ) (x : State) :
    rhs N x 3 = N + 301451 / 10000 * (322581 / 100000) * x 1 - 741935 / 100000 * x 3 := by
  show N + α * δ_I * I x - δ_V * V x = _
  simp only [I, V, α, δ_I, δ_V]

/-! ## Main theorem -/

/-- **Part (a) of the Abernathy–Abernathy–Stevens conjecture near the cure threshold.**
For every infusion rate `N` with `7.415 ≤ N < δ_V` there is a positive equilibrium `P` such that
every forward-global nonnegative solution with `U(0) > 0` converges to `P`. -/
theorem part_a_near_threshold (N : ℝ) (hN1 : 7415 / 1000 ≤ N) (hN2 : N < δ_V) :
    ∃ P : State, IsPosEquilibrium N P ∧
      ∀ x : ℝ → State, IsSolution N x → 0 < U (x 0) →
        Filter.Tendsto x Filter.atTop (nhds P) := by
  have hN2' : N < 741935 / 100000 := hN2
  obtain ⟨Us, Is, Es, Vs, hUs, hIs, hEs, hVs, hUsHi, hIsHi, eq0, eq1, eq2, eq3⟩ :=
    exists_equilibrium hN1 hN2'
  refine ⟨![Us, Is, Es, Vs], ⟨?_, ?_⟩, ?_⟩
  · intro k
    fin_cases k
    · exact hUs
    · exact hIs
    · exact hEs
    · exact hVs
  · funext k
    fin_cases k
    · show rhs N ![Us, Is, Es, Vs] 0 = 0
      rw [rhs_zero]
      show Us * (1 - Is - Us) - Us * Vs - Us * Es = 0
      linear_combination (-Us) * eq0
    · show rhs N ![Us, Is, Es, Vs] 1 = 0
      rw [rhs_one]
      exact eq1
    · show rhs N ![Us, Is, Es, Vs] 2 = 0
      rw [rhs_two]
      exact eq2
    · show rhs N ![Us, Is, Es, Vs] 3 = 0
      rw [rhs_three]
      exact eq3
  · intro x hsol hU0
    obtain ⟨hnn, hder⟩ := hsol
    have comp : ∀ (k : Fin 4) (t : ℝ), 0 ≤ t →
        HasDerivWithinAt (fun s => x s k) (rhs N (x t) k) (Set.Ici 0) t :=
      fun k t ht => (hasDerivWithinAt_pi.mp (hder t ht)) k
    have cont : ∀ k : Fin 4, ContinuousOn (fun s => x s k) (Set.Ici 0) :=
      fun k t ht => (comp k t ht).continuousWithinAt
    have dU : ∀ t, 0 < t → HasDerivAt (fun s => x s 0)
        (x t 0 * (1 - x t 1 - x t 0) - x t 0 * x t 3 - x t 0 * x t 2) t := fun t ht => by
      have := (comp 0 t ht.le).hasDerivAt (Ici_mem_nhds ht)
      rw [rhs_zero] at this
      exact this
    have dI : ∀ t, 0 < t → HasDerivAt (fun s => x s 1)
        (x t 0 * x t 3 - x t 1 * x t 2 - 322581 / 100000 * x t 1) t := fun t ht => by
      have := (comp 1 t ht.le).hasDerivAt (Ici_mem_nhds ht)
      rw [rhs_one] at this
      exact this
    have dE : ∀ t, 0 < t → HasDerivAt (fun s => x s 2)
        (135796 / 10 * x t 1 - 112903 / 100000 * x t 2) t := fun t ht => by
      have := (comp 2 t ht.le).hasDerivAt (Ici_mem_nhds ht)
      rw [rhs_two] at this
      exact this
    have dV : ∀ t, 0 < t → HasDerivAt (fun s => x s 3)
        (N + 301451 / 10000 * (322581 / 100000) * x t 1 - 741935 / 100000 * x t 3) t :=
      fun t ht => by
        have := (comp 3 t ht.le).hasDerivAt (Ici_mem_nhds ht)
        rw [rhs_three] at this
        exact this
    have posU : ∀ t, 0 ≤ t → 0 < x t 0 :=
      pos_of_logistic (fU := fun s => x s 0)
        (g := fun s => 1 - x s 1 - x s 0 - x s 3 - x s 2)
        (fun t ht => hnn t ht 0) (cont 0)
        ((((continuousOn_const.sub (cont 1)).sub (cont 0)).sub (cont 3)).sub (cont 2))
        (fun t ht => (dU t ht).congr_deriv (by ring)) hU0
    obtain ⟨T, hT, box⟩ := absorb hN1 hN2' (fU := fun s => x s 0) (fI := fun s => x s 1)
      (fE := fun s => x s 2) (fV := fun s => x s 3)
      (fun t ht => hnn t ht 0) (fun t ht => hnn t ht 1) (fun t ht => hnn t ht 2)
      (fun t ht => hnn t ht 3) (cont 0) (cont 1) (cont 2) (cont 3) dU dI dE dV
    obtain ⟨C, ρ, hρ, hdec⟩ := lyap_decay (N := N) (fU := fun s => x s 0) (fI := fun s => x s 1)
      (fE := fun s => x s 2) (fV := fun s => x s 3) hT hUs hIs hUsHi hIsHi eq0 eq1 eq2 eq3
      posU (fun t ht => hnn t ht 2) dU dI dE dV box
    have tU : Filter.Tendsto (fun s => x s 0) Filter.atTop (nhds Us) :=
      tendsto_of_sq_le (a := 1 / 25) (by norm_num) hρ
        (fun t ht => le_trans (Q_ge_u _ _ _ _) (hdec t ht))
    have tI : Filter.Tendsto (fun s => x s 1) Filter.atTop (nhds Is) :=
      tendsto_of_sq_le (a := 2) (by norm_num) hρ
        (fun t ht => le_trans (Q_ge_i _ _ _ _) (hdec t ht))
    have tE : Filter.Tendsto (fun s => x s 2) Filter.atTop (nhds Es) :=
      tendsto_of_sq_le (a := 1 / 100000000) (by norm_num) hρ
        (fun t ht => le_trans (Q_ge_e _ _ _ _) (hdec t ht))
    have tV : Filter.Tendsto (fun s => x s 3) Filter.atTop (nhds Vs) :=
      tendsto_of_sq_le (a := 1 / 1000) (by norm_num) hρ
        (fun t ht => le_trans (Q_ge_v _ _ _ _) (hdec t ht))
    rw [tendsto_pi_nhds]
    intro k
    fin_cases k
    · exact tU
    · exact tI
    · exact tE
    · exact tV

/-- Part (a) at the explicit rational infusion rate `N = 7.415`. -/
theorem part_a_at_7415 :
    ∃ P : State, IsPosEquilibrium (7415 / 1000) P ∧
      ∀ x : ℝ → State, IsSolution (7415 / 1000) x → 0 < U (x 0) →
        Filter.Tendsto x Filter.atTop (nhds P) :=
  part_a_near_threshold _ le_rfl (by unfold δ_V; norm_num)

/-- For `7.415 ≤ N < δ_V` the positive equilibrium is unique (a constant solution at a second
positive equilibrium would have to converge to the first one). -/
theorem posEquilibrium_unique (N : ℝ) (hN1 : 7415 / 1000 ≤ N) (hN2 : N < δ_V) :
    ∃! P : State, IsPosEquilibrium N P := by
  obtain ⟨P, hP, hconv⟩ := part_a_near_threshold N hN1 hN2
  refine ⟨P, hP, fun P' hP' => ?_⟩
  have hsol : IsSolution N (fun _ => P') := by
    refine ⟨fun t _ k => (hP'.1 k).le, fun t _ => ?_⟩
    show HasDerivWithinAt (fun _ : ℝ => P') (rhs N P') (Set.Ici 0) t
    rw [hP'.2]
    exact hasDerivWithinAt_const _ _ _
  have h := hconv (fun _ => P') hsol (hP'.1 0)
  exact tendsto_nhds_unique tendsto_const_nhds h

/-! ## The Hopf threshold `N₀`

The remaining definitions of the proposed formal statement (`jacobian`, `routhHurwitz`,
`IsHopfThreshold`, copied verbatim), then a proof that a Hopf threshold exists. -/

/-- The exact Jacobian matrix `D(rhs N)(P)` (independent of `N`). -/
noncomputable def jacobian (P : State) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![1 - I P - 2 * U P - V P - E P, -U P,               -U P,       -U P;
     V P,                           -γ * E P - δ_I,     -γ * I P,    U P;
     0,                              c,                 -δ_E,        0;
     0,                              α * δ_I,            0,         -δ_V]

/-- Routh-Hurwitz Hopf expression `a_3 * a_2 * a_1 - (a_1^2 + a_3^2 * a_0)` for the monic
characteristic polynomial `det(λ I - J(P)) = λ^4 + a_3 λ^3 + a_2 λ^2 + a_1 λ + a_0`. -/
noncomputable def routhHurwitz (P : State) : ℝ :=
  let p := (jacobian P).charpoly
  let a₀ := p.coeff 0
  let a₁ := p.coeff 1
  let a₂ := p.coeff 2
  let a₃ := p.coeff 3
  a₃ * a₂ * a₁ - (a₁ ^ 2 + a₃ ^ 2 * a₀)

/-- `N₀ ∈ (0, δ_V)` is the smallest positive root of `a_3 a_2 a_1 = a_1^2 + a_3^2 a_0`
evaluated at the positive equilibrium `P*(N₀)`. -/
def IsHopfThreshold (N₀ : ℝ) : Prop :=
  0 < N₀ ∧ N₀ < δ_V ∧
  (∃ P : State, IsPosEquilibrium N₀ P ∧ routhHurwitz P = 0) ∧
  (∀ N' : ℝ, 0 < N' → N' < N₀ → ∀ P : State, IsPosEquilibrium N' P → routhHurwitz P ≠ 0)

/-! ### The characteristic polynomial of the Jacobian -/

theorem det4 {R : Type*} [CommRing R]
    (a00 a01 a02 a03 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33 : R) :
    Matrix.det !![a00, a01, a02, a03; a10, a11, a12, a13; a20, a21, a22, a23; a30, a31, a32, a33]
      = a00 * (a11 * (a22 * a33 - a23 * a32) - a12 * (a21 * a33 - a23 * a31)
            + a13 * (a21 * a32 - a22 * a31))
        - a01 * (a10 * (a22 * a33 - a23 * a32) - a12 * (a20 * a33 - a23 * a30)
            + a13 * (a20 * a32 - a22 * a30))
        + a02 * (a10 * (a21 * a33 - a23 * a31) - a11 * (a20 * a33 - a23 * a30)
            + a13 * (a20 * a31 - a21 * a30))
        - a03 * (a10 * (a21 * a32 - a22 * a31) - a11 * (a20 * a32 - a22 * a30)
            + a12 * (a20 * a31 - a21 * a30)) := by
  rw [Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Fin.succAbove, Matrix.submatrix]
  ring

open Polynomial in
theorem charmatrix_sparse (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) :
    (!![m00, m01, m02, m03; m10, m11, m12, m13; 0, m21, m22, 0; 0, m31, 0, m33] :
        Matrix (Fin 4) (Fin 4) ℝ).charmatrix
      = !![X - C m00, -C m01, -C m02, -C m03; -C m10, X - C m11, -C m12, -C m13;
           0, -C m21, X - C m22, 0; 0, -C m31, 0, X - C m33] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp

open Polynomial in
/-- The characteristic polynomial of a matrix with the sparsity pattern of the Jacobian. -/
theorem charpoly_sparse (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) :
    (!![m00, m01, m02, m03; m10, m11, m12, m13; 0, m21, m22, 0; 0, m31, 0, m33] :
        Matrix (Fin 4) (Fin 4) ℝ).charpoly
      = X ^ 4 + C (-m00 - m11 - m22 - m33) * X ^ 3
        + C (m00*m11 + m00*m22 + m00*m33 - m01*m10 + m11*m22 + m11*m33 - m12*m21 - m13*m31 + m22*m33) * X ^ 2
        + C (-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31) * X
        + C (m00*m11*m22*m33 - m00*m12*m21*m33 - m00*m13*m22*m31 - m01*m10*m22*m33
      + m02*m10*m21*m33 + m03*m10*m22*m31) := by
  rw [Matrix.charpoly, charmatrix_sparse, det4]
  simp only [map_add, map_sub, map_mul, map_neg]
  ring

open Polynomial in
theorem quartic_coeff_zero (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 0 = a0 := by
  simp [Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_X_pow]

open Polynomial in
theorem quartic_coeff_one (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 1 = a1 := by
  simp [Polynomial.coeff_C, Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

open Polynomial in
theorem quartic_coeff_two (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 2 = a2 := by
  simp [Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

open Polynomial in
theorem quartic_coeff_three (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 3 = a3 := by
  simp [Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

/-- The Routh–Hurwitz expression `a₃ a₂ a₁ - (a₁² + a₃² a₀)` in terms of the matrix entries. -/
noncomputable def RH4 (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) : ℝ :=
  (-m00 - m11 - m22 - m33) * (m00*m11 + m00*m22 + m00*m33 - m01*m10 + m11*m22 + m11*m33 - m12*m21 - m13*m31 + m22*m33)
      * (-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31)
    - ((-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31) ^ 2
      + (-m00 - m11 - m22 - m33) ^ 2 * (m00*m11*m22*m33 - m00*m12*m21*m33 - m00*m13*m22*m31 - m01*m10*m22*m33
      + m02*m10*m21*m33 + m03*m10*m22*m31))

/-- `routhHurwitz` as an explicit polynomial in the coordinates of `P`. -/
theorem routhHurwitz_eq (P : State) :
    routhHurwitz P = RH4 (1 - I P - 2 * U P - V P - E P) (-U P) (-U P) (-U P) (V P)
      (-γ * E P - δ_I) (-γ * I P) (U P) c (-δ_E) (α * δ_I) (-δ_V) := by
  unfold routhHurwitz jacobian
  rw [charpoly_sparse]
  simp only [quartic_coeff_zero, quartic_coeff_one, quartic_coeff_two, quartic_coeff_three]
  rfl

/-! ### A rational parametrisation of the positive equilibria

Every positive equilibrium is `Peq t` with `t = I/V`, at the infusion rate `Nfun t`. -/

/-- `k = c / δ_E`. -/
noncomputable def kk : ℝ := 1357960000 / 112903

/-- Denominator of the parametrisation. -/
noncomputable def Dt (t : ℝ) : ℝ := kk * t ^ 2 + (1 + kk) * t + 1

/-- The `V`-coordinate of the equilibrium with `I/V = t`. -/
noncomputable def Vt (t : ℝ) : ℝ := (1 - 322581 / 100000 * t) / Dt t

/-- The equilibrium with `I/V = t`. -/
noncomputable def Peq (t : ℝ) : State :=
  ![t * (kk * t * Vt t + 322581 / 100000), t * Vt t, kk * t * Vt t, Vt t]

/-- The infusion rate at which `Peq t` is an equilibrium. -/
noncomputable def Nfun (t : ℝ) : ℝ :=
  Vt t * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t)

/-- The value of `t` at which `Nfun` vanishes (`δ_V / (α δ_I)`). -/
noncomputable def tmax : ℝ := 7419350000 / 97242365031

theorem kk_pos : 0 < kk := by unfold kk; norm_num

theorem Dt_pos {t : ℝ} (ht : 0 ≤ t) : 0 < Dt t := by
  unfold Dt
  have := kk_pos
  positivity

theorem Vt_mul_Dt {t : ℝ} (ht : 0 ≤ t) : Vt t * Dt t = 1 - 322581 / 100000 * t := by
  unfold Vt
  exact div_mul_cancel₀ _ (Dt_pos ht).ne'

theorem Vt_pos {t : ℝ} (h0 : 0 ≤ t) (h1 : t < 100000 / 322581) : 0 < Vt t := by
  unfold Vt
  exact div_pos (by linarith) (Dt_pos h0)

theorem Vt_lt_one {t : ℝ} (h0 : 0 < t) : Vt t < 1 := by
  unfold Vt
  rw [div_lt_one (Dt_pos h0.le)]
  unfold Dt
  have := kk_pos
  nlinarith [mul_pos this h0, mul_pos (mul_pos this h0) h0]

/-- `Peq t` is a positive equilibrium at the infusion rate `Nfun t`. -/
theorem isPosEquilibrium_Peq {t : ℝ} (h0 : 0 < t) (h1 : t < 100000 / 322581) :
    IsPosEquilibrium (Nfun t) (Peq t) := by
  have hV := Vt_pos h0.le h1
  have hk := kk_pos
  have hVD := Vt_mul_Dt h0.le
  unfold Dt at hVD
  refine ⟨?_, ?_⟩
  · intro j
    fin_cases j
    · show 0 < t * (kk * t * Vt t + 322581 / 100000)
      positivity
    · show 0 < t * Vt t
      positivity
    · show 0 < kk * t * Vt t
      positivity
    · exact hV
  · funext j
    fin_cases j
    · show rhs (Nfun t) (Peq t) 0 = 0
      rw [rhs_zero]
      show t * (kk * t * Vt t + 322581 / 100000)
          * (1 - t * Vt t - t * (kk * t * Vt t + 322581 / 100000))
          - t * (kk * t * Vt t + 322581 / 100000) * Vt t
          - t * (kk * t * Vt t + 322581 / 100000) * (kk * t * Vt t) = 0
      linear_combination (-(t * (kk * t * Vt t + 322581 / 100000))) * hVD
    · show rhs (Nfun t) (Peq t) 1 = 0
      rw [rhs_one]
      show t * (kk * t * Vt t + 322581 / 100000) * Vt t - t * Vt t * (kk * t * Vt t)
          - 322581 / 100000 * (t * Vt t) = 0
      ring
    · show rhs (Nfun t) (Peq t) 2 = 0
      rw [rhs_two]
      show 135796 / 10 * (t * Vt t) - 112903 / 100000 * (kk * t * Vt t) = 0
      unfold kk
      ring
    · show rhs (Nfun t) (Peq t) 3 = 0
      rw [rhs_three]
      show Nfun t + 301451 / 10000 * (322581 / 100000) * (t * Vt t) - 741935 / 100000 * Vt t = 0
      unfold Nfun
      ring

/-- Every positive equilibrium is of the form `Peq t`. -/
theorem param_of_isPosEquilibrium {N : ℝ} {P : State} (h : IsPosEquilibrium N P) :
    ∃ t : ℝ, 0 < t ∧ t < 100000 / 322581 ∧ P = Peq t ∧ N = Nfun t := by
  obtain ⟨hpos, heq⟩ := h
  have p0 := hpos 0
  have p1 := hpos 1
  have p3 := hpos 3
  have e0 := congrFun heq 0
  have e1 := congrFun heq 1
  have e2 := congrFun heq 2
  have e3 := congrFun heq 3
  rw [rhs_zero] at e0
  rw [rhs_one] at e1
  rw [rhs_two] at e2
  rw [rhs_three] at e3
  simp only [Pi.zero_apply] at e0 e1 e2 e3
  have hk := kk_pos
  -- the four coordinates sum to one
  have hsum : P 0 + P 1 + P 2 + P 3 = 1 := by
    have : P 0 * (1 - (P 0 + P 1 + P 2 + P 3)) = 0 := by linear_combination e0
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h p0.ne'
    · linarith
  have hE : P 2 = kk * P 1 := by unfold kk; linarith
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = P 1 / P 3 := ⟨_, rfl⟩
  have ht0 : 0 < t := by rw [ht]; exact div_pos p1 p3
  have htV : t * P 3 = P 1 := by rw [ht]; exact div_mul_cancel₀ _ p3.ne'
  have hU : P 0 = t * (kk * P 1 + 322581 / 100000) := by
    have h1 : P 0 * P 3 = t * (kk * P 1 + 322581 / 100000) * P 3 := by
      rw [hE] at e1
      linear_combination e1 - (kk * P 1 + 322581 / 100000) * htV
    exact mul_right_cancel₀ p3.ne' h1
  have hD : P 3 * Dt t = 1 - 322581 / 100000 * t := by
    unfold Dt
    rw [hE, hU] at hsum
    linear_combination (kk * t + 1 + kk) * htV + hsum
  have hDpos := Dt_pos ht0.le
  have hV : Vt t = P 3 := by
    unfold Vt
    rw [div_eq_iff hDpos.ne']
    exact hD.symm
  have ht1 : t < 100000 / 322581 := by
    have : 0 < P 3 * Dt t := mul_pos p3 hDpos
    rw [hD] at this
    rw [lt_div_iff₀ (by norm_num)]
    linarith
  refine ⟨t, ht0, ht1, ?_, ?_⟩
  · funext j
    fin_cases j
    · show P 0 = t * (kk * t * Vt t + 322581 / 100000)
      rw [hV, hU, ← htV]; ring
    · show P 1 = t * Vt t
      rw [hV, htV]
    · show P 2 = kk * t * Vt t
      rw [hV, hE, ← htV]; ring
    · show P 3 = Vt t
      exact hV.symm
  · unfold Nfun
    rw [hV]
    linear_combination e3 + 301451 / 10000 * (322581 / 100000) * htV

theorem tmax_lt : tmax < 100000 / 322581 := by unfold tmax; norm_num

/-- `Nfun` is positive below `tmax` and stays below `δ_V`. -/
theorem Nfun_pos {t : ℝ} (h0 : 0 < t) (h1 : t < tmax) : 0 < Nfun t := by
  unfold Nfun
  have hV := Vt_pos h0.le (h1.trans tmax_lt)
  have : 0 < 741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t := by
    unfold tmax at h1
    rw [lt_div_iff₀ (by norm_num)] at h1
    linarith
  positivity

theorem Nfun_lt {t : ℝ} (h0 : 0 < t) (h1 : t < tmax) : Nfun t < 741935 / 100000 := by
  unfold Nfun
  have hV := Vt_pos h0.le (h1.trans tmax_lt)
  have hV1 := Vt_lt_one h0
  have h2 : 0 < 741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t := by
    unfold tmax at h1
    rw [lt_div_iff₀ (by norm_num)] at h1
    linarith
  nlinarith [mul_pos hV h0, mul_pos (sub_pos.mpr hV1) h2]

theorem lt_tmax_of_Nfun_pos {t : ℝ} (h0 : 0 < t) (h1 : t < 100000 / 322581) (hN : 0 < Nfun t) :
    t < tmax := by
  unfold Nfun at hN
  have hV := Vt_pos h0.le h1
  have : 0 < 741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t :=
    (pos_iff_pos_of_mul_pos hN).mp hV
  unfold tmax
  rw [lt_div_iff₀ (by norm_num)]
  linarith

/-- `Nfun` is nonincreasing on `[0, tmax]`. -/
theorem Nfun_antitone {s t : ℝ} (hs : 0 ≤ s) (hst : s ≤ t) (ht : t ≤ tmax) : Nfun t ≤ Nfun s := by
  have hDs := Dt_pos hs
  have hDt := Dt_pos (hs.trans hst)
  have htm : tmax < 100000 / 322581 := tmax_lt
  have key : ∀ x : ℝ, Nfun x = (1 - 322581 / 100000 * x)
      * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * x) / Dt x := by
    intro x; unfold Nfun Vt; ring
  rw [key s, key t, div_le_div_iff₀ hDt hDs]
  have a_t : 0 ≤ 1 - 322581 / 100000 * t := by
    have : t < 100000 / 322581 := lt_of_le_of_lt ht htm
    rw [lt_div_iff₀ (by norm_num)] at this
    linarith
  have b_t : 0 ≤ 741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t := by
    unfold tmax at ht
    rw [le_div_iff₀ (by norm_num)] at ht
    linarith
  have a_st : 1 - 322581 / 100000 * t ≤ 1 - 322581 / 100000 * s := by linarith
  have b_st : 741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t
      ≤ 741935 / 100000 - 301451 / 10000 * (322581 / 100000) * s := by
    have : (0:ℝ) ≤ 301451 / 10000 * (322581 / 100000) := by norm_num
    nlinarith
  have hnum : (1 - 322581 / 100000 * t) * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t)
      ≤ (1 - 322581 / 100000 * s) * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * s) :=
    mul_le_mul a_st b_st b_t (a_t.trans a_st)
  have hD : Dt s ≤ Dt t := by
    unfold Dt
    have := kk_pos
    nlinarith [mul_nonneg this.le hs, mul_nonneg this.le (sub_nonneg.mpr hst),
      mul_nonneg (mul_nonneg this.le (sub_nonneg.mpr hst)) (add_nonneg hs (hs.trans hst))]
  have hnt : 0 ≤ (1 - 322581 / 100000 * t)
      * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t) := mul_nonneg a_t b_t
  calc (1 - 322581 / 100000 * t) * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t) * Dt s
      ≤ (1 - 322581 / 100000 * t) * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * t) * Dt t :=
        mul_le_mul_of_nonneg_left hD hnt
    _ ≤ (1 - 322581 / 100000 * s) * (741935 / 100000 - 301451 / 10000 * (322581 / 100000) * s) * Dt t :=
        mul_le_mul_of_nonneg_right hnum hDt.le

/-! ### The Routh–Hurwitz expression along the equilibrium curve -/

/-- `routhHurwitz (Peq t)` as a polynomial in `t` and `v = Vt t`. -/
noncomputable def Fpoly (t v : ℝ) : ℝ :=
  RH4 (1 - t * v - 2 * (t * (kk * t * v + 322581 / 100000)) - v - kk * t * v)
    (-(t * (kk * t * v + 322581 / 100000))) (-(t * (kk * t * v + 322581 / 100000)))
    (-(t * (kk * t * v + 322581 / 100000))) v (-1 * (kk * t * v) - 322581 / 100000) (-1 * (t * v))
    (t * (kk * t * v + 322581 / 100000)) (135796 / 10) (-(112903 / 100000))
    (301451 / 10000 * (322581 / 100000)) (-(741935 / 100000))

theorem routhHurwitz_Peq (t : ℝ) : routhHurwitz (Peq t) = Fpoly t (Vt t) := by
  rw [routhHurwitz_eq]
  rfl

theorem continuous_Fpoly : Continuous (fun p : ℝ × ℝ => Fpoly p.1 p.2) := by
  unfold Fpoly RH4
  fun_prop

theorem continuousOn_Vt : ContinuousOn Vt (Set.Ici 0) := by
  unfold Vt
  exact ContinuousOn.div (by fun_prop) (by unfold Dt; fun_prop) (fun t ht => (Dt_pos ht).ne')

theorem continuousOn_g : ContinuousOn (fun t => Fpoly t (Vt t)) (Set.Ici 0) := by
  have h1 : ContinuousOn (fun t : ℝ => (t, Vt t)) (Set.Ici 0) :=
    continuousOn_id.prodMk continuousOn_Vt
  have h2 : ContinuousOn ((fun p : ℝ × ℝ => Fpoly p.1 p.2) ∘ fun t : ℝ => (t, Vt t)) (Set.Ici 0) :=
    continuous_Fpoly.comp_continuousOn h1
  exact h2

/-- The Routh–Hurwitz expression is positive at `t = 0.067` (`N ≈ 8.23·10⁻⁴`). -/
theorem g_pos : 0 < Fpoly (67 / 1000) (Vt (67 / 1000)) := by
  have hV : Vt (67 / 1000) = 8850135702919 / 9719966994100000 := by
    unfold Vt Dt kk; norm_num
  rw [hV]
  unfold Fpoly RH4 kk
  norm_num

/-- The Routh–Hurwitz expression is negative at `t = 0.07` (`N ≈ 5.26·10⁻⁴`). -/
theorem g_neg : Fpoly (7 / 100) (Vt (7 / 100)) < 0 := by
  have hV : Vt (7 / 100) = 124869637357 / 145474300300000 := by
    unfold Vt Dt kk; norm_num
  rw [hV]
  unfold Fpoly RH4 kk
  norm_num

/-- The Routh–Hurwitz expression is negative at `t = tmax` (the limit `N → 0`). -/
theorem g_tmax : Fpoly tmax (Vt tmax) < 0 := by
  have hV : Vt tmax = 1609711323338495260365102495 / 2111269498660668186836409879566 := by
    unfold Vt Dt kk tmax; norm_num
  rw [hV]
  unfold Fpoly RH4 kk tmax
  norm_num

/-! ### Existence of the Hopf threshold -/

/-- **A Hopf threshold exists**: there is a smallest positive infusion rate `N₀` at which the
Routh–Hurwitz expression of the positive equilibrium vanishes, and `N₀ < 8.3·10⁻⁴`. -/
theorem exists_hopfThreshold : ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧ N₀ < 83 / 100000 := by
  have htm : (7 : ℝ) / 100 ≤ tmax := by unfold tmax; norm_num
  have hcont : ContinuousOn (fun t => Fpoly t (Vt t)) (Set.Icc (67 / 1000) tmax) :=
    continuousOn_g.mono (fun t ht => by
      have : (0 : ℝ) ≤ 67 / 1000 := by norm_num
      exact this.trans ht.1)
  -- the zero set of the Routh–Hurwitz expression on `[0.067, tmax]`
  obtain ⟨S, hS⟩ : ∃ S : Set ℝ, S = Set.Icc (67 / 1000) tmax ∩ (fun t => Fpoly t (Vt t)) ⁻¹' {0} :=
    ⟨_, rfl⟩
  have hclosed : IsClosed S := by
    rw [hS]
    exact hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton
  have hcompact : IsCompact S :=
    isCompact_Icc.of_isClosed_subset hclosed (by rw [hS]; exact Set.inter_subset_left)
  have hne : S.Nonempty := by
    have hc2 : ContinuousOn (fun t => Fpoly t (Vt t)) (Set.Icc (67 / 1000) (7 / 100)) :=
      hcont.mono (Set.Icc_subset_Icc le_rfl htm)
    obtain ⟨t, ht, hgt⟩ := intermediate_value_Icc' (by norm_num) hc2 ⟨g_neg.le, g_pos.le⟩
    refine ⟨t, ?_⟩
    rw [hS]
    exact ⟨⟨ht.1, ht.2.trans htm⟩, hgt⟩
  obtain ⟨t₀, ht₀S, ht₀max⟩ := hcompact.exists_isGreatest hne
  have ht₀' : t₀ ∈ Set.Icc (67 / 1000) tmax ∩ (fun t => Fpoly t (Vt t)) ⁻¹' {0} := by
    rw [← hS]; exact ht₀S
  obtain ⟨⟨ht₀a, ht₀b⟩, hg₀⟩ := ht₀'
  have hg₀' : Fpoly t₀ (Vt t₀) = 0 := hg₀
  have ht₀pos : 0 < t₀ := lt_of_lt_of_le (by norm_num) ht₀a
  have ht₀lt : t₀ < tmax := by
    rcases eq_or_lt_of_le ht₀b with h | h
    · rw [h] at hg₀'
      exact absurd hg₀' g_tmax.ne
    · exact h
  have hN₀pos := Nfun_pos ht₀pos ht₀lt
  have hN₀lt := Nfun_lt ht₀pos ht₀lt
  refine ⟨Nfun t₀, ⟨hN₀pos, hN₀lt, ?_, ?_⟩, ?_⟩
  · exact ⟨Peq t₀, isPosEquilibrium_Peq ht₀pos (ht₀lt.trans tmax_lt),
      by rw [routhHurwitz_Peq]; exact hg₀'⟩
  · intro N' hN'pos hN'lt P hP hRH
    obtain ⟨t, ht0, ht1, hPt, hNt⟩ := param_of_isPosEquilibrium hP
    have htlt : t < tmax := lt_tmax_of_Nfun_pos ht0 ht1 (by rw [← hNt]; exact hN'pos)
    rw [hPt, routhHurwitz_Peq] at hRH
    by_cases hcase : t ≤ t₀
    · have := Nfun_antitone ht0.le hcase ht₀lt.le
      rw [← hNt] at this
      exact absurd hN'lt (not_lt.mpr this)
    · have hmem : t ∈ S := by
        rw [hS]
        exact ⟨⟨ht₀a.trans (not_le.mp hcase).le, htlt.le⟩, hRH⟩
      exact hcase (ht₀max hmem)
  · have h1 := Nfun_antitone (by norm_num) ht₀a ht₀lt.le
    have h2 : Nfun (67 / 1000) < 83 / 100000 := by
      have hV : Vt (67 / 1000) = 8850135702919 / 9719966994100000 := by
        unfold Vt Dt kk; norm_num
      unfold Nfun
      rw [hV]
      norm_num
    exact lt_of_le_of_lt h1 h2

/-- The proposed formal statement with the convergence clause restricted to `7.415 ≤ N < δ_V`:
a Hopf threshold `N₀` exists, and for every such `N` there is a positive equilibrium to which every
nonnegative solution with `U(0) > 0` converges. What separates this from the full statement is the
range `N₀ < N < 7.415`. -/
theorem statement_near_threshold :
    ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧
      ∀ N : ℝ, 7415 / 1000 ≤ N → N < δ_V →
        ∃ P : State, IsPosEquilibrium N P ∧
          ∀ x : ℝ → State,
            IsSolution N x →
            0 < U (x 0) →
            Filter.Tendsto x Filter.atTop (nhds P) := by
  obtain ⟨N₀, hN₀, -⟩ := exists_hopfThreshold
  exact ⟨N₀, hN₀, fun N h1 h2 => part_a_near_threshold N h1 h2⟩

end Bio.oncolytic_virotherapy_abernathy_conjecture
```
