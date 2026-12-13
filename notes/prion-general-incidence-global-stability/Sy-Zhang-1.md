# Reduced prion model with general incidence: global stability of the endemic state in four parameter regions outside the known case (proofs on paper), and the equilibrium of the statement checked in Lean

Problem: `prion-general-incidence-global-stability`
(https://lefttosolve.com/biology/p/prion-general-incidence-global-stability).

**Status: partial results. This note does not prove the formal statement.** The statement proposed in
pull request #32 says: for every legal parameter set with `R0 = λτ/(δμ) > 1` the endemic equilibrium
`(V∞, 1, Q∞)` is globally asymptotically stable on the positive orthant. According to the problem page,
Gabriel (2015) proved the case `p ≥ 1` and `δ ≥ μ`; everything else is open. This note contributes:

1. **Lean-checked:** the point `endemic P` named in the statement is an equilibrium in the positive
   orthant when `R0 > 1`, it is the only equilibrium there, and an equilibrium in the positive orthant
   exists only if `R0 > 1`. So the statement is about the right point and the right threshold.
2. **On paper, not formalized:** the endemic equilibrium is globally asymptotically stable in four
   regions that lie outside the known case:

   | | region (original parameters) | method |
   |---|---|---|
   | R1 | `δ = μ`, every `p ≥ 0` | exact reduction to a planar system, Bendixson |
   | R2 | `p ≥ 1` and `δ > μ/2` | Li-Muldowney second compound criterion |
   | R3 | `1/2 ≤ p < 1`, `δ > μ/2` and `R0·((1 − p) − γ(2p − 1)/p) < 1` | same |
   | R4 | `p = 1` (or `ω·M_p = 0`), every `δ > 0` | Volterra-type Lyapunov function |

   R3 holds in particular when `1/2 < p < 1` and `γ ≥ p(1 − p)/(2p − 1)`, and when `1/2 ≤ p < 1` and
   `R0 < 1/(1 − p)`. A persistence lemma (Lemma A below) is proved for every `p ≥ 0`.
3. **Search for a counterexample:** none found (local stability at 300,000 random parameter sets, 750
   long simulations in the region that the proofs do not cover).

The proofs in item 2 rest on standard theorems that are not in Mathlib (Poincaré-Bendixson, LaSalle,
the Li-Muldowney theorem), so they are offered for human review and are not machine-checked.

Open after this note: `δ ≤ μ/2` with `p ≠ 1`; `p < 1/2` with `δ ≠ μ`; and the part of
`1/2 ≤ p < 1`, `δ > μ/2`, `δ ≠ μ` where `R0·((1 − p) − γ(2p − 1)/p) ≥ 1`.

## What is proved in Lean

With the definitions of pull request #32 copied unchanged (`State`, `Params`, `Params.Legal`,
`InOrthant`, `incidenceArg`, `incidence`, `incidenceTimesPower`, `field`, `R0`, `Vinf`, `Qinf`,
`endemic`, and the stability definitions, which are not used), the Lean file at the end of this note
proves, with no `sorry` and only the axioms `propext`, `Classical.choice`, `Quot.sound`:

```lean
theorem endemic_isEquilibrium (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    field P (endemic P) = 0 ∧ InOrthant (endemic P)

theorem equilibrium_unique (P : Params) (hP : P.Legal) (x : State) (hx : InOrthant x)
    (h0 : field P x = 0) : x = endemic P

theorem R0_gt_one_of_equilibrium (P : Params) (hP : P.Legal) (x : State) (hx : InOrthant x)
    (h0 : field P x = 0) : 1 < R0 P
```

These are sanity checks of the statement, not steps of a proof of it. They do matter for the
statement: `Real.rpow` is used with real exponents `p/γ` and `1/γ`, and the lemmas confirm that with
these conventions the closed forms `Vinf`, `Qinf` are right for every legal parameter set, including
`ω = 0`, `M_p = 0` and `p = 0`.

## How to check it

In a checkout of the biology repository (Lean `v4.33.1` and the pinned Mathlib), save the Lean block
at the end of this note as `Prion.lean` and run `lake env lean Prion.lean` (about 20 seconds). Adding

```lean
#print axioms Bio.prion_general_incidence_global_stability.endemic_isEquilibrium
#print axioms Bio.prion_general_incidence_global_stability.equilibrium_unique
#print axioms Bio.prion_general_incidence_global_stability.R0_gt_one_of_equilibrium
```

prints `[propext, Classical.choice, Quot.sound]` three times. The scripts named under "Checks that
were run" need only `python3` with `numpy`, `scipy`, `sympy` and `mpmath`.

## The model in reduced form

The system is, with `k = 1/γ` and `f(I) = τ/(1 + ω M_p I)`,

```
V' = λ − V (δ + f W^k Q),    W' = γ W (f V − μ W),    Q' = μ Q (W − 1),    f = f(W^{kp} Q).
```

**The quantity `P = W^k Q`.** `P'/P = k W'/W + Q'/Q = (f V − μ W) + μ (W − 1) = f V − μ`. So

```
V' = λ − δ V − f V P,    P' = P (f V − μ),
```

and `W` enters this pair only through the argument of `f`, which is `W^{kp} Q = W^{(p−1)/γ} P`.

**Scaling.** Put `v = μV/λ`, `ρ = μP/λ`, `q = μQ/λ`, measure time in units of `1/μ`, and write

```
d = δ/μ,   g = γ,   T = τλ/μ²,   c = ω M_p λ/μ,   s = (p − 1)/γ,   R0 = T/d.
```

Then, with `ρ = W^k q`,

```
v' = 1 − d v − f v ρ
ρ' = ρ (f v − 1)
W' = g W (f v − W)
q' = q (W − 1)
f  = T / (1 + χ),    χ = c W^{kp} q = c W^s ρ.
```

Throughout, `φ = f v` and `σ = χ/(1 + χ) ∈ [0, 1)`. The endemic point is `W = 1`, `φ = 1`,
`ρ* = q* = (T − d)/(T + c d)`, `v* = (1 + c)/(T + c d)`; it satisfies `1 = d v* + ρ*`.

**Coordinates.** `x = (m, y, z)` with `m = v + ρ`, `y = ln ρ`, `z = ln W − g ln ρ = −g ln q`. This is
a diffeomorphism of the open orthant onto `D = {(m, y, z) : m > e^y}`, an open simply connected set,
and the system becomes

```
m' = 1 − d m + (d − 1) e^y
y' = φ − 1
z' = g (1 − W),         W = e^{z + g y},   χ = c e^{s z + p y},   φ = f·(m − e^y).
```

The vector field is real-analytic on `D` for every `p ≥ 0` (no fractional power of a variable that can
vanish). Using `∂f/∂y = −f σ p` and `∂f/∂z = −f σ s`, its Jacobian is

```
        [ −d        (d − 1) ρ          0     ]
J  =    [  f       −f ρ − φ σ p     −φ σ s   ]
        [  0        −g² W            −g W    ]
```

(`lm_symbolic.py` checks symbolically that this field is the model.)

## Lemma A: bounds and uniform persistence, for every `p ≥ 0`

**Lemma A.** Let the parameters be legal with `R0 > 1`. There are constants `0 < v₋ < v₊`,
`0 < W₋ < W₊`, `0 < q₋ < q₊`, depending only on the parameters, such that the box
`K = [v₋, v₊] × [W₋, W₊] × [q₋, q₊]` (in the variables `v, W, q`) absorbs every compact subset of the
open orthant: each such set is mapped into `K` for all large times. Moreover, for every `ε > 0` the
set `{v ≤ 1/d + ε, W ≤ R0 + Tε}` is positively invariant and absorbing, and eventually
`v + ρ ≤ max(1, 1/d) + ε`.

*Proof.* All times below are explicit in the parameters and in bounds on the initial point, which gives
the uniformity on compact sets.

1. `v' ≤ 1 − d v`, so `{v ≤ 1/d + ε}` is positively invariant and absorbing. With `m = v + ρ`,
   `m' = 1 − d v − ρ ≤ 1 − min(1, d) m`, so eventually `m ≤ ρ₊ := max(1, 1/d) + ε`; in particular
   `ρ ≤ ρ₊`.
2. `W' ≤ g W (T v − W)`, so on `{v ≤ 1/d + ε}` the set `{W ≤ R0 + Tε}` is positively invariant and
   absorbing. Put `W₊ = R0 + Tε`.
3. If `q > ρ₊` then `W^k = ρ/q < 1`, so `q' < 0`; more precisely `q ≥ ρ₊ + ε` forces
   `W ≤ w₀ < 1` and `q' ≤ −(1 − w₀) q`. So eventually `q ≤ q₊ := ρ₊ + ε`.
4. `v' ≥ 1 − v (d + T ρ₊)`, so eventually `v ≥ v₋ := 1/(2(d + Tρ₊))`.
5. *`W` is bounded below.* Fix a small `ε₀ < 1` and suppose `W ≤ ε₀` on an interval `[t₁, t₂]` with
   `W(t₁) = ε₀`. There `q' ≤ −(1 − ε₀) q`, so `χ = c W^{kp} q ≤ c q₊ e^{−(1−ε₀)(t−t₁)}` (as
   `W^{kp} ≤ 1`), and `v' ≥ 1 − v (d + T ε₀^k q₊)`. Hence after a time `τ₀` that depends only on the
   constants, `f ≥ T/(1 + η)` and `v ≥ 1/(d + Tε₀^k q₊) − η`. Since `T/d = R0 > 1`, `ε₀` and `η` can be
   chosen so small that then `φ = f v ≥ (1 + R0)/2`, and so `(ln W)' = g (φ − W) > 0`. Before that,
   `(ln W)' ≥ −g W ≥ −g ε₀`. So `W ≥ W₋ := ε₀ e^{−g ε₀ τ₀}` on the whole interval, and an interval of
   this kind cannot be infinite. The same computation shows that a solution cannot stay below `ε₀`
   forever from the start.
6. *`q` is bounded below.* Now `W ≥ W₋`. Fix a small `ε₁` and suppose `q ≤ ε₁` on `[t₁, t₂]` with
   `q(t₁) = ε₁`. There `χ ≤ c W₊^{kp} ε₁` and `v' ≥ 1 − v (d + T W₊^k ε₁)`, so after a time `τ₁`
   depending only on the constants, `φ ≥ a` with `a` as close to `R0` as we like (choose `ε₁` small).
   Then `W' ≥ g W (a − W)` with `W ≥ W₋`, so after a further time `τ₂` (logistic comparison, uniform
   because of `W₋`) `W ≥ (1 + R0)/2 > 1` and `(ln q)' = W − 1 > 0`. Before that `(ln q)' ≥ −1`. So
   `q ≥ q₋ := ε₁ e^{−(τ₁+τ₂)}` on the interval. ∎

Steps 5 and 6 never use the sign of `p − 1`; the order (first `W`, then `q`) is what makes the
argument work for `p < 1`, where `χ = c W^s ρ` is unbounded near `W = 0` in the variables `(ρ, W)`
but `χ = c W^{kp} q` is bounded in the variables `(W, q)`.

**Local stability.** The endemic point is a hyperbolic sink for all parameters (known from Gabriel;
re-derived here by hand, not formalized): with `x = f ρ` and `σ` evaluated at the endemic point, the
characteristic polynomial of `J` is `z³ + a₁ z² + a₂ z + a₃` with

```
a₁ = d + x + g + σ p,   a₂ = (d + x) g + d σ p + x + g σ,   a₃ = g (d σ + x),
```

all positive, and `a₁ a₂ − a₃ > 0`: the product `a₁ a₂` contains `g·x` and `d·gσ`, whose sum is `a₃`,
and every other term of the product is positive.
`scan.py` found no parameter set with an eigenvalue of nonnegative real part among 300,000.

## R1: `δ = μ`, every `p ≥ 0`

Here `d = 1` and `m' = 1 − m`: the plane `m = 1` is invariant and attracts everything exponentially.
On it, in the coordinates `(y, z)` with `y < 0`,

```
y' = f·(1 − e^y) − 1,     z' = g (1 − W),
div = ∂y'/∂y + ∂z'/∂z = −f ρ − φ σ p − g W < 0     for every p ≥ 0.
```

The region `{y < 0, z ∈ ℝ}` is simply connected, so by Bendixson's criterion the planar system has no
periodic orbit and no closed curve made of equilibria and connecting orbits. Its only equilibrium is
the endemic point `e*`, which is a sink (trace `< 0`, determinant `g (f ρ + σ) > 0`).

Let `Ω` be the ω-limit set of a solution of the full system with positive initial data. By Lemma A,
`Ω` is a nonempty compact invariant subset of the open orthant, and `Ω ⊂ {m = 1}`. Take `x₀ ∈ Ω`. The
full orbit through `x₀` stays in `Ω`, so it is a bounded orbit of the planar system whose α- and
ω-limit sets lie in the compact set `Ω` inside the open region. By the Poincaré-Bendixson theorem and
the previous paragraph both limit sets are `{e*}`. A point whose α-limit set is a stable equilibrium
is that equilibrium. So `Ω = {e*}`: every positive solution converges to the endemic point. The full
Jacobian at `e*` is block triangular (eigenvalue `−1` in the `m` direction and the planar sink), so
`e*` is Lyapunov stable. Together: global asymptotic stability, for every `p ≥ 0`, when `δ = μ`. ∎

For `p ≥ 1` this is inside the known case; for `0 ≤ p < 1` it is new as far as the problem page says.

## R2 and R3: the Li-Muldowney criterion for `δ > μ/2`

**Theorem (Li and Muldowney 1996, Theorem 3.5).** Let `D ⊂ ℝⁿ` be open and simply connected and
`x' = F(x)` a `C¹` system on `D` with a compact absorbing set `K ⊂ D` and a unique equilibrium `x̄` in
`D`. If there are a `C¹` invertible matrix function `P(x)` on `D` and a vector norm with Lozinskii
measure `μ` such that

```
limsup_{t→∞}  sup_{x₀ ∈ K}  (1/t) ∫₀ᵗ μ(B(x(s, x₀))) ds  <  0,      B = P_F P⁻¹ + P J^[2] P⁻¹,
```

then `x̄` is globally asymptotically stable in `D`. (`J^[2]` is the second additive compound of the
Jacobian and `P_F` the derivative of `P` along the flow.)

Lemma A gives `K`, the Lean lemma `equilibrium_unique` gives uniqueness, and `D` is simply connected.

**The second compound.** In the coordinates `(m, y, z)`,

```
          [ −A₁       −φ σ s        0       ]        A₁ = d + f ρ + φ σ p
J^[2]  =  [ −g² W     −A₂        (d − 1) ρ  ]        A₂ = d + g W
          [  0          f          −A₃      ]        A₃ = f ρ + φ σ p + g W
```

**The weight.** Assume `d > 1/2`, fix a constant `κ` with `|d − 1| < κ < d`, and for `p ≠ 1` put
`k₂ = |s|/p = |p − 1|/(γ p)`. Take `P = diag(1, k₂, k₂ κ/f)`. Along the flow
`f'/f = −σ (p y' + s z') = −σ (p φ − 1 − (p − 1) W)`, so `P_F P⁻¹ = diag(0, 0, σ (pφ − 1 − (p − 1)W))`
and

```
       [ −A₁            −φ σ s / k₂                 0                       ]
B  =   [ −g² W k₂       −A₂                    (d − 1) ρ f / κ              ]
       [  0               κ             −f ρ − g W − σ − σ (p − 1) W        ]
```

The term `φ σ p` has cancelled in the last entry; this is the reason for the factor `1/f` in the
weight. (`lm_symbolic.py` checks this matrix symbolically.)

**The norm.** With `|(u₁, u₂, u₃)| = max(|u₁|, |u₂| + |u₃|)`, the Lozinskii measure satisfies
`μ(B) ≤ max(g₁, g₂)` where `g₁ = B₁₁ + max(|B₁₂|, |B₁₃|)` and
`g₂ = |B₂₁| + |B₃₁| + max(B₂₂ + |B₃₂|, B₃₃ + |B₂₃|)` (Li and Muldowney 1995). Because
`|s|/k₂ = p` and `g² k₂ = g |p − 1|/p`, with `θ = 1 − |p − 1|/p`:

```
g₁  =  −d − f ρ
g₂  =  max(  −(d − κ) − g θ W ,   −f ρ (1 − |d − 1|/κ) − σ − W (g θ + σ (p − 1))  ).
```

`lm_prion2.py` compares this bound with the true Lozinskii measure of `B` (computed in 40-digit
arithmetic) at 20,000 random points: the largest excess is `3.7e-16`.

**R2: `p ≥ 1`, `d > 1/2`.** Here `θ = 1/p > 0` and `p − 1 ≥ 0`, so on the orthant

```
g₁ ≤ −d,     first term of g₂ ≤ −(d − κ),     second term of g₂ ≤ −(g/p) W.
```

Orbits starting in `K` stay in a compact subset of `D`, on which `W ≥ W₋ > 0`. So
`μ(B) ≤ −min(d − κ, g W₋/p) < 0` along them and the criterion holds. (For `p = 1`, where `s = 0`, take
any `k₂ < 1/g`; R4 covers that case anyway.) ∎

**R3: `1/2 ≤ p < 1`, `d > 1/2`, `R0·Λ < 1` with `Λ = (1 − p) − g (2p − 1)/p`.** Here
`θ = (2p − 1)/p ≥ 0`. `g₁ ≤ −d` and the first term of `g₂` is at most `−(d − κ)` as before. The second
term is `−f ρ (1 − |d − 1|/κ) − σ (1 − (1 − p) W) − g θ W`.

* Where `(1 − p) W ≤ 1` it is at most `−f ρ (1 − |d − 1|/κ)`.
* Where `(1 − p) W > 1`, use `σ < 1`: it is at most `−f ρ (1 − |d − 1|/κ) + Λ W − 1`.

By Lemma A the set `K` can be taken inside the positively invariant set `{W ≤ R0 + Tε}`, and
`Λ·(R0 + Tε) < 1` for small `ε`. So `Λ W − 1 ≤ −η < 0` on the orbits of `K` (if `Λ ≤ 0` this is
trivial), and `f ρ` is bounded below by a positive constant there. Hence `μ(B) ≤ −η' < 0` along the
orbits of `K` and the criterion holds. ∎

`lm_regions.py` evaluates the bound at 369,864 random parameter sets and states in the two regions
(states in the absorbing box of Lemma A); it is negative at all of them.

In the original parameters `d > 1/2` is `δ > μ/2` and `g = γ`. R2 extends the known case
`p ≥ 1, δ ≥ μ` to `p ≥ 1, δ > μ/2`.

## R4: `p = 1` (or `ω M_p = 0`), every `δ > 0`

For `p = 1`, `s = 0` and `f = T/(1 + cρ)` depends on `ρ` only, so `(v, ρ)` is an autonomous planar
system. Let `a = v/v*`, `r = f/f*`, `y = ρ/ρ*` and

```
L = v − v* − v* ln(v/v*) + ρ − ρ* − ρ* ln(ρ/ρ*).
```

For any positive `f` (this identity does not use `p = 1`; `lyap_p1.py` checks it symbolically):

```
L' = −d (v − v*)²/v + ρ* (3 − 1/a − r a − 1/r) + ρ* (r − 1)(r y − 1)/r.
```

The middle bracket is `≤ 0` by the inequality of arithmetic and geometric means. For `p = 1`,
`(r − 1)(r y − 1) = −c (ρ − ρ*)² / (ρ* (1 + cρ)²) ≤ 0`. So `L' ≤ 0` on the open quadrant, `L` is proper
there, and the largest invariant set in `{L' = 0}` is the equilibrium (if `c > 0`, `L' = 0` forces
`v = v*`, `ρ = ρ*`; if `c = 0`, it forces `v = v*` and then invariance forces `ρ = ρ*`). By LaSalle,
`(v, ρ) → (v*, ρ*)`. Then `W' = g W (φ(t) − W)` with `φ(t) → 1` and `W > 0`, so `W → 1`, and
`q = ρ/W^k → ρ*`. The equilibrium is a hyperbolic sink, so it is Lyapunov stable. ∎

This is the classical argument for saturated incidence; it is listed because the slice `p = 1`,
`δ < μ` lies outside the known case as the problem page states it.

## What is open, and what did not work

* **The Lyapunov function `L` for `p ≠ 1`.** In the identity above, `r = (1 + cρ*)/(1 + c W^s ρ)` and
  `(r − 1)(r y − 1)` is proportional to `(ρ* − W^s ρ)·(ρ − ρ* + cρρ*(1 − W^s))`, which changes sign
  when `W ≠ 1`. Adding `κ (W − 1 − ln W)` contributes `−κ g (W − 1)² + κ g (W − 1)(φ − 1)`, again
  with an indefinite cross term. No combination tried was sign-definite.
* **Why the method stops at `δ = μ/2`.** In `J^[2]` the entries `(d − 1)ρ` and `f` couple the second
  and third components; their product is `(1 − d) f ρ` whatever diagonal weight is used. With a
  constant ratio `κ` and a sum or maximum norm, the two columns need `κ < d` and `κ > 1 − d`. This
  is exactly `d > 1/2`.
* **A state-dependent ratio.** The weight `P₃/P₂ = sqrt((1 − d)ρ/f)` with the Euclidean norm on the
  last two components makes the coupling antisymmetric, so it disappears from the Lozinskii measure.
  The price is the term `½ (ln ρ)' − ½ (ln f)'` in one diagonal entry, which leaves
  `−f ρ − ½ φ σ p − g θ W − ½ σ (1 + (p − 1) W) + ½ (φ − 1)` there. `½ (φ − 1) = ½ y'` has zero time
  average, but it sits inside a maximum with the other bounds, so the averaged criterion does not
  follow; pointwise it is positive where `ρ` and `W` are small (`φ` close to `R0`). An interpolated
  ratio (`κ² = (1 − d) f ρ + ε²`) keeps the derivative term under control only if `ε²` is of the order
  of `(1 − d) R0`, and then the remaining symmetric coupling of size `ε/2` is not dominated where `ρ`
  and `W` are small. A proof for
  `δ ≤ μ/2` along these lines needs either quantitative lower bounds on `W`, or a weight that
  equalises the three bounds so that total derivatives can be averaged out. That is the lead I would
  follow next.
* **`p < 1/2`.** The weight `k₂` has to satisfy `k₂ ≥ |s|/p` (first row) and `k₂ < 1/g` (first
  column); this is possible only for `p > 1/2` (with equality allowed at `p = 1/2` because of the
  other terms). For `p < 1/2` only `δ = μ` (R1) is covered.
* **Other coordinates.** `n = v + θρ` with `θ ≠ 1` brings `f` back into the first equation and makes
  the first row worse; `θ = 1` is the only value for which the first row of `J` is free of `f`.
* **Formalization.** None of R1-R4 is formalized. Mathlib has no Poincaré-Bendixson theorem, no
  LaSalle principle and no Li-Muldowney theorem, so a Lean proof of any of them is a large project of
  its own. The Lean part of this note is the algebra of the equilibrium only.
* **Counterexample.** `sim2.py` integrates the system from random positive initial data (log-normal
  spread of two units around the equilibrium) for 750 random parameter sets in the region not
  covered (`p < 1/2`, or `δ < μ/2`); every run converges to the endemic point. The six runs that an
  earlier, cruder integration flagged all converge under a stiff solver with long horizons
  (`recheck.py`). So there is no numerical sign of a periodic orbit.

## Checks that were run

* `lake env lean` on the Lean file: no errors, no warnings; the three theorems depend only on
  `propext`, `Classical.choice`, `Quot.sound`. The statement of pull request #32 compiles unchanged
  (one `sorry`, as intended).
* `lm_symbolic.py` (sympy): the field in `(m, y, z)` is the model; `B` equals the displayed matrix;
  the column sum `B₃₃ + |B₂₃|` equals `−fρ(1 − |d − 1|/κ) − σ − W (g + σ(p − 1))`.
* `lm_prion2.py`: bound against the true Lozinskii measure, 20,000 points, largest excess `3.7e-16`.
* `lm_regions.py`: the bound is negative at 200,217 samples in region R2 and 169,647 in region R3
  (largest values `−1.6e-6` and `−6.1e-6`, approached only where `ρ` and `W` are both tiny).
* `lyap_p1.py` (sympy): the identity for `L'` and the sign of the cross term for `p = 1`.
* `charpoly.py` (sympy): the coefficients `a₁, a₂, a₃` of the characteristic polynomial at the endemic
  point, and that `a₁ a₂ − a₃` expands into 16 terms, all positive.
* `scan.py`: 300,000 random legal parameter sets with `R0 > 1`, largest real part of an eigenvalue at
  the endemic point always negative.
* `sim2.py`, `recheck.py`: the simulations described above.

The scripts are in the public copy of this work:
https://github.com/Sy-Zhang/open-math-agents/tree/claude/project-thread-0u9cvg/biology-drafts/prion-general-incidence-global-stability

## Credits

* Formal statement and definitions: pull request #32 (@theopavlove). The definitions in the Lean
  file are copied from it unchanged.
* P. Gabriel, *Global stability for the prion equation with general incidence*, Math. Biosci. Eng. 12
  (2015), arXiv:1406.1807: the reduction to this system, local stability, and global stability for
  `p ≥ 1`, `δ ≥ μ`.
* M. Y. Li and J. S. Muldowney, *A geometric approach to global-stability problems*, SIAM J. Math.
  Anal. 27 (1996); *Global stability for the SEIR model in epidemiology*, Math. Biosci. 125 (1995)
  (the norm used here).

## Lean source

```lean
import Mathlib

/-!
# Reduced prion model with general incidence: the endemic point of the statement, checked

Problem `prion-general-incidence-global-stability`
(https://lefttosolve.com/biology/p/prion-general-incidence-global-stability).

The definitions below (`State`, `Params`, `Params.Legal`, `InOrthant`, `incidenceArg`, `incidence`,
`incidenceTimesPower`, `field`, `ForwardSolution`, `R0`, `Vinf`, `Qinf`, `endemic`, and the stability
definitions) are copied unchanged from the proposed formal statement (pull request 32 of the biology
repository). This file does NOT prove that statement. It proves that the point `endemic P` named in
the statement is what the statement needs it to be:

* `endemic_isEquilibrium`: for legal parameters with `R0 > 1`, `endemic P` is a zero of the field in
  the positive orthant;
* `equilibrium_unique`: every zero of the field in the positive orthant is `endemic P`;
* `R0_gt_one_of_equilibrium`: a zero in the positive orthant exists only if `R0 > 1`.

Global attraction is the open part; the accompanying note proves it on paper in four parameter
regions that were open, and nothing of that is formalized here.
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


/-! ## The endemic point is the unique positive equilibrium -/

theorem R0_gt_one_iff (P : Params) (hP : P.Legal) :
    1 < R0 P ↔ P.delta * P.mu < P.lambda * P.tau := by
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  unfold R0
  rw [lt_div_iff₀ (by positivity), one_mul]

theorem Vinf_pos (P : Params) (hP : P.Legal) : 0 < Vinf P := by
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  unfold Vinf
  have h1 : 0 ≤ P.lambda * P.omega * P.Mp := by positivity
  have h2 : 0 ≤ P.delta * P.omega * P.Mp := by positivity
  apply div_pos <;> linarith

theorem Qinf_pos (P : Params) (hP : P.Legal) (hR : 1 < R0 P) : 0 < Qinf P := by
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  unfold Qinf
  have h1 : 0 ≤ P.omega * P.Mp := by positivity
  have h2 : 0 < P.tau / P.delta := by positivity
  apply div_pos <;> linarith

/-- At the endemic point the incidence times `Vinf` equals `mu`. -/
theorem incidence_Qinf (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    incidence P (Qinf P) * Vinf P = P.mu := by
  have hQ := Qinf_pos P hP hR
  have hR' := (R0_gt_one_iff P hP).mp hR
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  have hc : 0 ≤ P.omega * P.Mp := by positivity
  have h1 : 0 < P.tau + P.delta * P.omega * P.Mp := by nlinarith [mul_nonneg hd.le hc]
  have h2 : 0 < P.tau / P.delta + P.omega * P.Mp := by positivity
  have h3 : 0 < 1 + P.omega * P.Mp * Qinf P := by positivity
  have h4 : 0 < P.tau + P.omega * P.Mp * P.delta := by nlinarith [mul_nonneg hd.le hc]
  unfold incidence Vinf
  rw [div_mul_div_comm, div_eq_iff (by positivity)]
  unfold Qinf R0
  field_simp
  ring

/-- The endemic point of the statement is an equilibrium in the positive orthant. -/
theorem endemic_isEquilibrium (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    field P (endemic P) = 0 ∧ InOrthant (endemic P) := by
  have hV := Vinf_pos P hP
  have hQ := Qinf_pos P hP hR
  have hf := incidence_Qinf P hP hR
  have hR' := (R0_gt_one_iff P hP).mp hR
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  have hc : 0 ≤ P.omega * P.Mp := by positivity
  refine ⟨?_, hV, one_pos, hQ⟩
  have harg : incidenceArg P (endemic P) = Qinf P := by
    simp [incidenceArg, endemic]
  have hitp : incidenceTimesPower P (endemic P) = incidence P (Qinf P) := by
    unfold incidenceTimesPower
    rw [harg]
    simp [endemic]
  have hbal : P.lambda = Vinf P * P.delta + P.mu * Qinf P := by
    have h1 : 0 < P.tau + P.delta * P.omega * P.Mp := by nlinarith [mul_nonneg hd.le hc]
    have h2 : 0 < P.tau / P.delta + P.omega * P.Mp := by positivity
    unfold Vinf Qinf R0
    field_simp
    ring
  refine Prod.ext ?_ (Prod.ext ?_ ?_)
  · show P.lambda - (endemic P).1 * (P.delta + incidenceTimesPower P (endemic P) * (endemic P).2.2) = 0
    rw [hitp]
    show P.lambda - Vinf P * (P.delta + incidence P (Qinf P) * Qinf P) = 0
    linear_combination hbal - Qinf P * hf
  · show P.gamma * (endemic P).2.1 *
        (incidence P (incidenceArg P (endemic P)) * (endemic P).1 - P.mu * (endemic P).2.1) = 0
    rw [harg]
    show P.gamma * 1 * (incidence P (Qinf P) * Vinf P - P.mu * 1) = 0
    rw [hf]
    ring
  · show P.mu * (endemic P).2.2 * ((endemic P).2.1 - 1) = 0
    show P.mu * Qinf P * (1 - 1) = 0
    ring

/-- Every equilibrium in the positive orthant is the endemic point of the statement. -/
theorem equilibrium_unique (P : Params) (hP : P.Legal) (x : State) (hx : InOrthant x)
    (h0 : field P x = 0) : x = endemic P := by
  obtain ⟨hV, hW, hQ⟩ := hx
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  have hc : 0 ≤ P.omega * P.Mp := by positivity
  have e1 : P.lambda - x.1 * (P.delta + incidenceTimesPower P x * x.2.2) = 0 :=
    congrArg Prod.fst h0
  have e2 : P.gamma * x.2.1 * (incidence P (incidenceArg P x) * x.1 - P.mu * x.2.1) = 0 :=
    congrArg (fun y : State => y.2.1) h0
  have e3 : P.mu * x.2.2 * (x.2.1 - 1) = 0 := congrArg (fun y : State => y.2.2) h0
  have hW1 : x.2.1 = 1 := by
    have := (mul_eq_zero.mp e3).resolve_left (mul_pos hm hQ).ne'
    linarith
  have harg : incidenceArg P x = x.2.2 := by
    simp [incidenceArg, hW1]
  have hitp : incidenceTimesPower P x = incidence P x.2.2 := by
    simp [incidenceTimesPower, harg, hW1]
  rw [harg, hW1] at e2
  rw [hitp] at e1
  have hfV : incidence P x.2.2 * x.1 = P.mu := by
    have := (mul_eq_zero.mp e2).resolve_left (by positivity)
    linarith
  have hden : 0 < 1 + P.omega * P.Mp * x.2.2 := by positivity
  have hfV' : P.tau * x.1 = P.mu * (1 + P.omega * P.Mp * x.2.2) := by
    unfold incidence at hfV
    rw [div_mul_eq_mul_div, div_eq_iff hden.ne'] at hfV
    exact hfV
  have hbal : P.lambda = x.1 * P.delta + P.mu * x.2.2 := by
    linear_combination e1 + x.2.2 * hfV
  have h1 : 0 < P.tau + P.delta * P.omega * P.Mp := by nlinarith [mul_nonneg hd.le hc]
  have h2 : 0 < P.tau / P.delta + P.omega * P.Mp := by positivity
  have hQe : x.2.2 = Qinf P := by
    unfold Qinf R0
    rw [eq_div_iff h2.ne']
    field_simp
    linear_combination (-P.tau) * hbal - P.delta * hfV'
  have hVe : x.1 = Vinf P := by
    unfold Vinf
    rw [eq_div_iff h1.ne']
    linear_combination hfV' - (P.omega * P.Mp) * hbal
  exact Prod.ext hVe (Prod.ext hW1 hQe)

/-- An equilibrium in the positive orthant exists only if `R0 > 1`. -/
theorem R0_gt_one_of_equilibrium (P : Params) (hP : P.Legal) (x : State) (hx : InOrthant x)
    (h0 : field P x = 0) : 1 < R0 P := by
  have hxe := equilibrium_unique P hP x hx h0
  have hQ : 0 < Qinf P := by
    have := hx.2.2
    rw [hxe] at this
    exact this
  obtain ⟨hg, hl, hd, ht, ho, hm, hM, hp⟩ := hP
  have h2 : 0 < P.tau / P.delta + P.omega * P.Mp := by positivity
  unfold Qinf at hQ
  have := (div_pos_iff_of_pos_right h2).mp hQ
  linarith

end Bio.prion_general_incidence_global_stability
```
