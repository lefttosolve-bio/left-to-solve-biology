# A 12-Strategy Symmetric Integer Game with Exactly 112 Evolutionarily Stable Strategies (`U_12 >= 112`)

This certified submission exhibits an explicit `12 x 12` symmetric positive-integer payoff matrix `A` (all entries in `[1, 14,146,549,365]`) that possesses **exactly `112` evolutionarily stable strategies (ESSs)** — strict local maximizers of $x^\top A x$ on the simplex $\Delta_{12}$.

- **Bound established:** $U_{12} \ge 112$.
- **Comparison:** Strictly improves the published per-dimension lower bound $U_{12} \ge 105$ (Bomze, Schachinger and Ullrich 2018) by **`+7` (`+6.7%`)**.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["112", "112"]}` required by `tools/biology_claim.py`. Note $112^{24} < 15120^{12}$, so this advances the per-dimension target $U_{12}$, not the asymptotic base $\gamma$.

## Construction

Starting from the `11 x 11` symmetric integer matrix of PR #1467 (`heitorefernandes-2`, `76` ESSs), shift all entries by the constant offset `9,999,900,002` (so all entries are `>= 2`, leaving $x^\top A x$ shifted by a constant and all ESSs unchanged on $\Delta_{11}$), and clone strategy `k = 8` (present in `36` of the `76` supports) into index `11` with cross-payoff `A[8][11] = A[11][8] = 1 < A[8][8] = 9,602,472,470`.

Because $(e_8 - e_{11})^\top A (e_8 - e_{11}) = 2(A_{8,8} - 1) > 0$, no ESS contains both `8` and `11`, and every ESS containing `8` splits strictly into two distinct ESSs (`76 + 36 = 112`). All `112` ESSs are verified from scratch by `run.py` without referencing PR #1467.

## Exact Verification

`run.py` uses only the Python 3.12 standard library and exact integer / `fractions.Fraction` arithmetic (zero floats, no external inputs):

1. Verifies `A` is a `12 x 12` symmetric integer matrix.
2. Runs a complete fraction-free Sylvester/Schur-complement census over all $2^{12} - 1 = 4{,}095$ nonempty subsets of `{0..11}` on $B = c J - A$ ($c = \max(A) + 1$), finding **exactly `112`** ESS supports.
3. Independently verifies every one of the `112` supports using exact `fractions.Fraction` tangent-space `LDL^T`, exact KKT positivity, and strict complementarity.
