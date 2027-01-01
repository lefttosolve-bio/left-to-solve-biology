# Note: Exact certification of 2n - 1 steady states for n = 5, 6, 7

This submission certifies the sharp Wang–Sontag upper bound of $2n - 1$ nondegenerate positive steady states in a single stoichiometric compatibility class for:

- **$n = 5$**: 9 nondegenerate positive steady states (the primary target `["9", "9"]`),
- **$n = 6$**: 11 nondegenerate positive steady states,
- **$n = 7$**: 13 nondegenerate positive steady states.

All three parameter sets are verified in `run.py` using Python's standard library only (`fractions.Fraction` exact arithmetic) via both an exact Sturm sequence on the $(2n + 1)$-degree eliminating polynomial and an independent $3n$-dimensional Krawczyk fixed-point certification directly on the reduced mass-action ODE system. Total runtime is under 5 seconds.

## Companion General-$n$ Proof and Lean 4 Formalization

Independently of the compact rational parameter sets certified above for $n = 5, 6, 7$, we also constructed an explicit dyadic rational family settling the conjecture for **every integer $n \ge 1$**:

1. **Theorem 1 (Multistationarity and Nondegeneracy for all $n \ge 1$):** At fixed dyadic $t = 1/16$ and totals $(E_{\mathrm{tot}}, F_{\mathrm{tot}}, S_{\mathrm{tot}}) = (1, 1, 2)$, the network attains **exactly $2n - 1$ nondegenerate positive steady states** for every $n \ge 1$.
2. **Theorem 2 (Hyperbolic Multistability for all $n \ge 1$):** Extending the construction to a two-parameter dyadic family $(\tau = 2^{-r}, M \ge 1)$ with unit phosphatase catalytic rates $\ell_{3,j} = 1$ yields **exactly $n$ hyperbolic sinks and $n - 1$ hyperbolic saddles of Morse index $1$** (all $3n$ eigenvalues of the reduced Jacobian — equivalently of the full ODE Jacobian restricted to the stoichiometric subspace $\operatorname{im} S = \ker Z$ — having nonzero real parts).
3. **Machine-Checked Lean 4 Formalization:** Both theorems have been formally proved in Lean 4 (`v4.33.1`) / Mathlib (`v4.33.1`, matching this repository's pins) with zero `sorry`, zero `admit`, zero `native_decide`, zero warnings, and axioms restricted to `[propext, Classical.choice, Quot.sound]`. A standalone `Statements/n-site-phosphorylation-2n-1-steady-states.lean` and single-file `proofs/n-site-phosphorylation-2n-1-steady-states.lean` passing `tools/guard.py` are prepared for a separate Lean submission if desired.
