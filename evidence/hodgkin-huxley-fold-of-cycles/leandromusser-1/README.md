# Fold of cycles in the Hodgkin–Huxley equations: a Krawczyk certificate

## Result

`run.py` proves the following for the space-clamped Hodgkin–Huxley system with the 1952 rate
functions and constants (C = 1, gNa = 120, gK = 36, gl = 0.3, ENa = 115, EK = −12, El = 10.613;
u is the depolarization in mV, as in Hodgkin–Huxley 1952 and in Hendrick's hh-dynamics):

* The fold-extended system for the Poincaré map has a **unique** zero in an explicit small box,
  and it is **regular** (all Jacobians on the box are nonsingular). Its J-component, J_LPC, lies in

  **J_LPC ∈ [6.2603212744557, 6.2603212745717]**,

  well inside (6.0, 6.5). The claim is the slightly wider interval [6.2603212744, 6.2603212746].
* At J_LPC the corresponding periodic orbit has a Floquet multiplier exactly 1 with eigenvector w.
  By Moore & Spence (1980), the regular zero gives three facts:
  * the kernel of DP − I is one-dimensional;
  * the fold is transversal in J (P_J ∉ range(DP − I));
  * the quadratic coefficient ψ·D²P[w,w] is nonzero.

  This is a nondegenerate saddle-node of cycles.
* **Stability.** The two other multipliers satisfy |μ₂|, |μ₃| ≤ 2.73·10⁻³ < 1. So the multiplier 1
  is algebraically simple and the orbit is on the stable side.
* **Direction.** Normalize ψ by ψ·P_J = 1. Then a = ψ·D²P[w,w] ∈ [−134.293, −134.277] < 0, so the
  branch near the fold is J − J_LPC ≈ −a s²/2 > 0. Cycles near the fold exist only for J > J_LPC.
* The period of the fold cycle is in [19.8952407060, 19.8952407190] ms. The cycle crosses the
  section {u = 20, u′ > 0} once per period, so the return map used is the first-return map.

The run takes about 2 minutes on one core with Python + NumPy 2.2.6 + mpmath 1.3.0. Progress goes to
stderr, and the last line of stdout is `{"interval": [lo, hi]}`.

## Method

### 1. Ball arithmetic (Part 1 of run.py)

* **Representation.** Every quantity is a ball (midpoint m, radius r) of float64 numbers.
* **Rounding model.** IEEE binary64 with round to nearest, unit roundoff u = 2⁻⁵³, plus an
  absolute term η = 2⁻¹⁰⁷² per operation to cover underflow.
* **Radius of each operation.**
  * For +, −, ×, the radius is the exact propagation formula, plus u·|result| for the rounding
    of the midpoint.
  * Radii are computed in floating point and then multiplied by 1 + (2n+16)u, which dominates the
    rounding of the radius computation itself.
  * For sums and matrix products (any summation order, with or without FMA), the radius uses
    γ_n ≤ (n+2)u (Higham, *Accuracy and Stability*, Thm 3.1).
* **Exponential.** exp is evaluated with mpmath interval arithmetic at 80 bits and rounded outward
  by two ulps.
* **Inverses.** An inverse of an exact float matrix B is enclosed by R = fl(B⁻¹) and
  E = I − RB (balls). If ‖E‖∞ ≤ δ < ½, then |B⁻¹ − R| ≤ δ/(1−δ)·‖R‖∞ entrywise.
* **NaN safety.** Every acceptance test is a strict comparison, which is false on NaN, so overflow
  in a rejected trial can never pass a test.

### 2. Taylor coefficients (Part 2)

The integrated system has the state y = (u, m, n, h, J, ξ) ∈ R⁹:

* the HH vector field f;
* J′ = 0;
* the first variational equation ξ′ = D_x f · ξ.

For a ball of initial conditions y(0), the code computes enclosures of the time-Taylor coefficients
y_k, k ≤ 21. It also computes their gradients A_k = ∂y_k/∂y(0), by forward-mode automatic
differentiation (G = 10 columns).

The rate functions are expanded around u₀ = u(0) and composed with D(t) = u(t) − u₀ through a table
of the powers of D:

* **Exponential rates.** r_j(u₀) = c·e^{a u₀} a^j / j!.
* **Psi(w) = w/(e^w − 1) = 1/E(w).** Here E(w) = ∫₀¹ e^{sw} ds. Its Taylor coefficients are
  e_j(w) = I_j(w)/j!, with I_j = ∫₀¹ s^j e^{sw} ds.
  * They are computed by the backward recurrence I_{j−1} = (e^w − w·I_j)/j.
  * The recurrence starts at j = deg + 60 with the exact enclosure
    I_J ∈ [min(1, e^w), max(1, e^w)]/(J+1).
  * Since e_j is increasing in w, a ball of w is handled by the hull of its two endpoints.
  * The coefficients of Psi are those of the reciprocal series (E > 0).
* **β_h = 1/(1 + e^{(30−u)/10}).** This is the reciprocal series.
* **Gradients.** The gradient of r_j(u₀) is (j+1)·r_{j+1}(u₀)·e_u.

The coefficient mids were checked against an independent floating-point vector field and an RK4
reference (agreement to about 1e−14).

### 3. C⁰/C¹ Lohner integrator (Part 3)

The integrator follows the algorithm of C. Hendrick's `code/hh_lohner.py` (hh-dynamics, Apache
License 2.0) and P. Zgliczyński's C¹ Lohner algorithm (Found. Comput. Math. 2 (2002) 429–465). It
is an independent NumPy/mpmath implementation.

**Sets.** The set of points is x = x̄ + C r₀ + B r. Derivatives are V = V̄ + B_V R_V.

**Steps.** Each step of size h uses the following.

* **A priori enclosure.** The high-order enclosure test (Corliss & Rihm 1996; Nedialkov, Jackson &
  Corliss 1999) is
  Σ_{k≤p} x_k(X)·[0,h]^k + [0,h^{p+1}]·x_{p+1}(Y) ⊂ int Y.
  It proves that φ([0,h], X) ⊂ Y, where X is the hull of the set.
  * The same test for the variational system,
    Σ A_k(X)[0,h]^k + [0,h^{p+1}]·A_{p+1}(Y)·Y_V ⊂ int Y_V,
    encloses Dφ on the step.
* **Taylor step.** The solution is enclosed by
  φ_s(x₀) ∈ Σ x_k(x̄)s^k + x_{p+1}(Y)s^{p+1} + M(s)(x₀ − x̄),
  with M(s) = Σ A_k(X)s^k (Lagrange remainder plus the mean value theorem).
  * For the derivative, Dφ_s ∈ M(s) + A_{p+1}(Y)·Y_V·s^{p+1}. This is valid because
    d^k/ds^k Dφ_s = k!·A_k(φ_s)·Dφ_s.
* **Lohner update.** The frame B is chosen by a column-pivoted QR, and the inverse of B is enclosed
  rigorously. The QR is computed in scaled coordinates (u and ξ_u divided by 128), so that the very
  different sizes of voltage and gating variables do not cause wrapping. Any invertible B is valid,
  so the scaling only affects sharpness, not rigor.
* **Parameters.** The order is p = 20. The step size control is heuristic and is not part of the
  proof.

### 4. Section maps

There are eleven sections Σ_i = {u = c_i, sign u′ = s_i}:

(20,+) → (50,+) → (85,−) → (40,−) → (0,−) → (−9,+) → (−5,+) → (2,+) → (7,+) → (10,+) → (13,+) → (20,+).

Each map P_i is the first hit of Σ_{i+1} in its direction, certified step by step from the a priori
enclosures. A step commits only if one of these holds on the whole enclosure:

* it does not meet the section;
* g = s(u − c) is strictly decreasing;
* g is strictly increasing from a positive value;
* g is increasing and negative at the end.

In the step that hits the section:

* **Time window.** g is increasing on the whole enclosure, g < 0 at t_lo and g > 0 at t_hi. So the
  hitting time τ is unique and lies in [t_lo, t_hi].
* **Hit point.** By the mean value theorem in t, the hit point is
  P_j = φ_{s_m,j} − (f_j/f_u)(φ_{s_m,u} − c), with f_j and f_u evaluated over the enclosure on the
  window. The result is intersected with that enclosure.
* **Derivative.** The derivative of the hitting map is DP = (I − g e_uᵀ/g_u)·Dφ_τ.

**First return.** On segments 0–9, every step also checks that the orbit cannot cross
{u = 20, u′ > 0}. On the first step of segment 0 this requires u′ > 0 on the whole enclosure.

**Tangent vector.** For a tangent vector w of Σ_i (ξ_u = 0), D_yP_i·w = η_mnh with
η = ξ(τ) − f·ξ_u(τ)/f_u. Its Jacobian with respect to (y, J, w) is obtained from DP by the chain
rule (`deta_ball`), and evaluated in ball arithmetic over the hit enclosure.

### 5. Multiple-shooting fold system and Krawczyk test (Part 4)

The unknowns are z = (y_0, w_0, …, y_10, w_10, J) ∈ R⁶⁷. The equations, for i = 0..10 (indices
mod 11), are

  P_i(y_i, J) − y_{i+1} = 0,   D_yP_i(y_i, J)·w_i − w_{i+1} = 0,   ℓ·w_0 − 1 = 0,

with ℓ = (0.314172, 0.439907, −0.841295) as floats.

* **Equivalence.** Eliminating y_1..y_10 and w_1..w_10 (identity blocks) gives the Moore–Spence
  system for the return map P = P_10∘…∘P_0. So a regular zero of one system is a regular zero of
  the other.
* **F(ẑ).** This comes from eleven thin integrations at the float point ẑ (embedded in hex, found
  by a non-rigorous Newton iteration).
* **DF(Z).** This comes from eleven C¹ integrations over the box Z = ẑ + [−ρ, ρ], where ρ is
  embedded and is about 3× the expected Newton correction.
* **Test.** With R = fl(mid DF(Z))⁻¹, the program checks

  K − ẑ = −R F(ẑ) + (I − R·DF(Z))·[−ρ, ρ] ⊂ int [−ρ, ρ]   (componentwise).

  The worst ratio is 0.3333.
* **Conclusion.** By the Krawczyk theorem (Krawczyk 1969; Moore 1977; Rump, Acta Numerica 2010,
  Sec. 13), F has a unique zero in Z, and R and every matrix in DF(Z) are nonsingular. The printed
  interval is the J-component of K, rounded outward to 13 decimals with exact rationals.

### 6. Extra checks at the solution

All of these use blocks enclosed over Z, which contains the zero.

* **Monodromy.** M = Π D_yP_i. With s = tr M − 1 and d = det M, the other two multipliers are the
  roots of λ² − sλ + d. They are bounded by |s|/2 + (s²/4 + |d|)^{1/2}.
* **Left null vector.** ψ of M − I, normalized by ψ·P_J = 1, is the solution of a 3×3 interval
  system. Its rows are two columns of M − I and P_J. The system is solved with an
  ‖I − R A‖ < ½ bound, and its nonsingularity also proves transversality.
* **Quadratic coefficient.** The total D²P[w_0, w_0] and P_J are accumulated by the chain rule
  through the eleven blocks. From them, a = ψ·D²P[w_0, w_0] is enclosed and its sign checked.

## Error analysis in short

Every number that enters a conclusion is an enclosure. The table lists each source of error and how
the program bounds it.

| Source | How it is bounded |
|---|---|
| Floating-point rounding | Ball radii (Section 1) |
| Taylor truncation | Lagrange remainder over a verified a priori enclosure |
| Rate functions | Rigorous exp and the exact enclosure that starts the Psi recurrence |
| Hitting times | Certified window plus the mean value theorem |
| Frame inverses | Rigorous inverse bound |
| Nonlinearity over the box | Interval Jacobian DF(Z) in Krawczyk |

The resulting residuals are:

* |F(ẑ)| ≤ 4·10⁻¹¹;
* widths of DF(Z) ≤ 9·10⁻⁴;
* the contraction part of K is at most 10⁻⁴·ρ;
* the width of the J interval (1.2·10⁻¹⁰) comes from the residual of the thin runs.

## Scope

The certificate is for El = 10.613 only. It says nothing about the chaos near J = 7.86. The
direction and stability statements concern the cycles near this fold.

## Credits

* Written with Claude Code (model claude-opus-5-5).
* Problem data and the numerical value 6.260321: C. Hendrick, hh-dynamics and Zenodo
  doi:10.5281/zenodo.23096223.
* Integrator design after hh-dynamics `code/hh_lohner.py` (Apache-2.0) and Zgliczyński (2002).
* Fold system: G. Moore & A. Spence, SIAM J. Numer. Anal. 17 (1980) 567–576.
