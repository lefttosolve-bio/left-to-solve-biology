# sirs-nonmonotone-saturated-incidence-four-limit-cycles: certified enclosure [3, 3]

Problem: https://lefttosolve.com/biology/p/sirs-nonmonotone-saturated-incidence-four-limit-cycles

Builds on PR lefttosolve-bio/left-to-solve-biology#75 (thijsmissiaen-1), which certified that the
maximum weak-focus multiplicity of an endemic equilibrium in the Lu–Huang–Ruan–Yu SIRS model with
nonmonotone saturated incidence `k I S / (1 + b I + a I^2)`, `b > -2 sqrt(a)`, is EXACTLY 3. This
submission re-runs that certified computation in `run.py` and re-confirms the same enclosure.

## Quantity

The maximum number of small-amplitude limit cycles that can bifurcate from an endemic equilibrium,
equivalently the maximum weak-focus multiplicity. The record was a weak focus of multiplicity 3
(`L1 = L2 = 0`, `L3 != 0`, Theorem 4.9), giving 3 small limit cycles; the open question was whether
multiplicity 4 (`L1 = L2 = L3 = 0`, `L4 != 0`, codimension-3 Hopf) is attainable. Answer: no, the
maximum is exactly 3, so the certified enclosure is `["3", "3"]`.

## Method (all rigorous; no float is trusted)

1. **Exact Lyapunov recursion.** The normalised planar system is reduced to a Poincaré–Lyapunov
   recursion over `Q(p, q, D0, k)`; `L1, L2, L3` are exact rational functions (38, 354, 1463 terms).
   `self_verify_lyapunov` re-checks every recursion residual at 50 dps (< 1e-42) before anything else.
2. **Lower bound >= 3 (witness).** A 2D interval-Krawczyk (`mpmath.iv`, 60 dps, radius 1e-25) at
   `p0 = 7/100`, `q0 = 1/50` isolates `D0* = 0.923464812277374`, `k* = 0.0100960428944309` with
   `L1 = L2 = 0` and `L3 < 0` on the whole box, and the Krawczyk operator maps the box strictly into
   itself with non-singular Jacobian. This is a genuine multiplicity-3 weak focus, so >= 3 limit cycles.
3. **Upper bound <= 3 (no multiplicity 4).** Exact factorisations over `Q`:
   `Res_k(A, B/k) = -(1/32768) p^4 D0^3 (1 - D0) (2 + p)^3`, the sign identity for `omega^2`, and the
   exact q-resultants `R12_true` (18 terms) and `R13_true` (134 terms). A certified covering of the
   whole biologically feasible Hopf manifold `B` by nine charts (Chart 1 for `p >= 6` via pure
   `mpmath.iv` bisection; Charts A/B for `p in [0.15, 6]`; Charts C1/C2/C3-a/C3-b blow-ups for
   `p <= 0.20`; Chart C3-outer via an exact convexity identity) shows `L1` cannot vanish together with
   `L2 = L3 = 0` off the lower charts, so no `L1 = L2 = L3 = 0, L4 != 0` witness exists.

## Error analysis

Every approximation is an interval: the Krawczyk uses `mpmath.iv` at 60 dps with a verified radius and
a self-map check; the chart covering uses outward-rounded IEEE-754 centered-form evaluation
(`U_EPS = 2^-53`) with a gradient error term, so each box either excludes the manifold or is certified
by the covering. The exact rational identities are checked over `Q`, not numerically. Total runtime
~21 s on one core, well inside the 10-minute / 2 GB budget.

## Output

`run.py` prints, on the last line, `{"interval": ["3", "3"]}` — the exact rational endpoints of the
certified enclosure.