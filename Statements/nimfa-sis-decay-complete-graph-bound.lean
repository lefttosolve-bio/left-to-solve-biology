import Mathlib

/-!
Formal statement of the biology problem
nimfa-sis-decay-complete-graph-bound, specialised to the complete
bipartite case (a brief-sanctioned partial progress class):
Network SIS epidemics (NIMFA): is the complete graph at threshold the
slowest possible decay, `y(t) ≤ 1 / (1 + t)`?
https://lefttosolve.com/biology/p/nimfa-sis-decay-complete-graph-bound

Persoons, Sensi, Prasse, Van Mieghem, Phys. Rev. E 109, 034308 (2024),
arXiv:2305.12446, Conjecture 1 at threshold, from the all-infected
initial state.  The full conjecture quantifies over all graphs; this
statement is the case of the complete bipartite graph `K_{a,b}` with
parts of sizes `a` and `b` (both positive), for `a = b` included (the
regular case, where the bound is an equality along the symmetric
solution; no separate argument is made and none is assumed).

For `K_{a,b}` the adjacency matrix has spectral radius
`lambda_1 = sqrt (a * b)`, so the threshold is
`tau_c = 1 / sqrt (a * b)`, written below with the casts
`((a : ℝ) * (b : ℝ))`.  By the symmetry of the complete bipartite
graph and the all-ones initial state, every vertex in the first part
carries the same NIMFA value `x t` and every vertex in the second part
carries the same value `y t`.  The NIMFA system
`v_i' = -v_i + tau (1 - v_i) * sum_j a_ij v_j` therefore reduces, at
`tau = tau_c`, to

  `x' = -x + tau (1 - x) * b * y`,
  `y' = -y + tau (1 - y) * a * x`,

with `x 0 = 1` and `y 0 = 1` (the all-infected state `u`).  Here `x`
is a vertex value in the part of size `a` (it has `b` neighbours, all
with value `y`), and `y` is a vertex value in the part of size `b`
(it has `a` neighbours, all with value `x`).  The prevalence is the
plain average over all `a + b` vertices,
`y(t) = (a * x t + b * y t) / (a + b)`, and the claimed bound is
`y(t) ≤ 1 / (1 + t)` for all `t ≥ 0`.

Packaging decisions, for reviewer scrutiny:

* Derivatives are `HasDerivWithinAt ... (Set.Ici 0) t` for `t ≥ 0`,
  that is, the right derivative on `[0, ∞)` at `0` and the ordinary
  derivative at `t > 0`.  This is the faithful encoding of an ODE
  solution on `[0, ∞)`: values at negative times are unconstrained and
  irrelevant.  Requiring `HasDerivAt` at every real `t` instead would
  be wrong, not merely stronger: already for `a = b = 1` the symmetric
  solution is `1 / (1 + t)`, which blows up at `t = -1`, so no
  all-of-`ℝ` solution from `(1, 1)` exists and the statement would be
  vacuous in that case.
* No positivity or `[0, 1]` bounds on `x` and `y` are hypothesised;
  this is the weakest faithful packaging.  The right-hand sides are
  locally Lipschitz, so a solution on `Ici 0` with `x 0 = y 0 = 1` is
  the NIMFA solution (uniqueness), and any bounds must be derived as
  part of a proof, not assumed.
* The theorem quantifies over all solution functions `x`, `y`
  satisfying the equations on `[0, ∞)`; existence of such functions
  is the standard global existence for this system on `[0, ∞)` and
  is not asserted inside the statement.

How the full-graph statement would generalise (comments only, not
part of this theorem): quantify over `N : ℕ` with `1 ≤ N`, an
adjacency matrix `A : Matrix (Fin N) (Fin N) ℝ` with `0/1` entries,
zero diagonal and symmetry, a chosen Perron pair
`lambda1 > 0` and `phi : Fin N → ℝ` positive with
`A.mulVec phi = lambda1 • phi` (so `tau := 1 / lambda1` is the
threshold `tau_c`, with `lambda1` the spectral radius), and solution
functions `v : ℝ → Fin N → ℝ` satisfying, for every `t ≥ 0` and `i`,
the within-`Ici 0` derivative equation at `t` with right-hand side
`-v t i + tau (1 - v t i) * sum_j A i j * v t j`, with initial value
`v 0 = fun _ => 1`.  The conclusion would be
`(1 / N) * sum i, v t i ≤ 1 / (1 + t)` for all `t ≥ 0`.  In the
bipartite case above, `A` is built from the two parts, and symmetry
collapses `v t` to the pair `(x t, y t)`.

Relation to the community full-graph proposal (PR #76, by
gabriellignelli, same problem): #76 states the conjecture over all
graphs, with the threshold in Rayleigh-quotient form
`tau * (∑ i, x i * ∑ j, A i j * x j) ≤ ∑ i, x i * x i` for all `x`,
uniformly over sub-threshold `tau`, and with `HasDerivAt` at every
real `t`.  Two deliberate divergences here: (i) this file keeps the
specialised `K_{a,b}` case at exactly `tau = tau_c` — this is the
case proved in the companion proof PR #30, and no sub-threshold
`tau` is quantified over; (ii) the within-`Ici 0` packaging above is
retained over all-of-`ℝ` derivatives, for the blow-up reason given
in the packaging notes (the same vacuity concern applies to any
all-graph statement whose solutions are only required on `[0, ∞)`).
Maintainers may prefer the #76 full-graph form as the canonical
statement; if so, PR #30 would need to be reworked against it and
does not transfer as-is.
-/

theorem Bio.nimfa_sis_decay_complete_graph_bound.statement :
    ∀ (a b : ℕ), 1 ≤ a → 1 ≤ b →
      ∀ x y : ℝ → ℝ,
        x 0 = 1 →
        y 0 = 1 →
        (∀ t : ℝ, 0 ≤ t →
          HasDerivWithinAt x
            (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
            (Set.Ici 0) t) →
        (∀ t : ℝ, 0 ≤ t →
          HasDerivWithinAt y
            (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
            (Set.Ici 0) t) →
        ∀ t : ℝ, 0 ≤ t →
          ((a : ℝ) * x t + (b : ℝ) * y t) / ((a : ℝ) + (b : ℝ)) ≤ 1 / (1 + t) := by
  sorry
