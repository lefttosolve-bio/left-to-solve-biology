# An 18-Strategy Symmetric Integer Game with Exactly 1,256 Evolutionarily Stable Strategies (`U_18 >= 1256`)

This certified submission exhibits an explicit `18 x 18` symmetric integer payoff matrix `A` (all entries in `[-100,079,767,717, 50,237,028]`) that possesses **exactly `1,256` evolutionarily stable strategies (ESSs)** — strict local maximizers of $x^\top A x$ on the simplex $\Delta_{18}$.

- **Bound established:** $U_{18} \ge 1256$.
- **Comparison:** Strictly improves the published per-dimension lower bound $U_{18} \ge 1164$ (Bomze, Schachinger and Ullrich 2018) by **`+92` (`+7.9%`)**, and upgrades our previous PR #1528 bound (`1,226`) by **`+30`**.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["1256", "1256"]}` required by `tools/biology_claim.py`, counting the exact number of ESSs of this explicit `18 x 18` game. Note $1256^{24} < 15120^{18}$, so this advances the per-dimension target $U_{18}$, not the asymptotic base $\gamma$.

## Construction

Starting from the `17 x 17` symmetric integer matrix `A17` of PR #1132 (`0thomas-2`, `884` ESSs, in which strategy `0` appears in `372` ESS supports), clone strategy `k = 0` into index `17`: copy row/column `0` and diagonal `A[17][17] = A[0][0] = -79,767,717`, and set the cross-payoff to `A[0][17] = A[17][0] = A[0][0] - 10^11 = -100,079,767,717`.

Because the cloned pair `(0, 17)` satisfies $(e_0 - e_{17})^\top A (e_0 - e_{17}) = 2 \cdot 10^{11} > 0$, no ESS can contain both copies, and every ESS containing `0` splits strictly into two distinct ESSs (one using `0`, one using `17`), giving `884 + 372 = 1,256` ESSs. All `1,256` ESSs are verified completely from scratch by `run.py` without referencing PR #1132.

## Exact Verification

`run.py` uses only the Python 3.12 standard library and exact integer / `fractions.Fraction` arithmetic (zero floating-point operations, no external inputs):

1. Verifies `A` is an `18 x 18` symmetric integer matrix.
2. Runs a complete fraction-free Sylvester/Schur-complement census over all $2^{18} - 1 = 262{,}143$ nonempty subsets of `{0..17}` on $B = c J - A$ ($c = \max(A) + 1$), finding **exactly `1,256`** ESS supports.
3. Independently verifies every one of the `1,256` supports using exact `fractions.Fraction` arithmetic:
   - Exact `LDL^T` decomposition of the simplex-tangent matrix $-B_{\mathrm{tan}}^\top A_{SS} B_{\mathrm{tan}}$ on $\{u : \sum u = 0\}$ (every pivot strictly positive $\implies$ strict negative definiteness).
   - Exact solution $x_S$ of $A_{SS} x_S = v \mathbf{1}$, $\sum x_i = 1$, confirming $x_i > 0$ for all $i \in S$.
   - Exact strict complementarity $(A x)_j < v$ for all $j \notin S$.
