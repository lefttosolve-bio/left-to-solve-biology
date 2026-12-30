# A 26-strategy symmetric integer game with 33,840 evolutionarily stable strategies (`U(26) >= 33,840`)

**Claim.** For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), cell `U(26)`, we exhibit an explicit $26 \times 26$ symmetric integer payoff matrix $A$ (entries in $\{0, 9, 19\}$) with at least **33,840** distinct evolutionarily stable strategies (strict local maximizers of $x^\top A x$ on the simplex $\Delta_{26}$):

$$U_{26} \ge 33{,}840 > 33{,}716, \qquad 33{,}840^{1/26} \approx 1.4935125 > 15{,}120^{1/24} \approx 1.4933032.$$

This certifies the unclaimed machine-checked cell `U(26)` (strictly exceeding the catalog target `33,716` by `+124` and improving the published Bomze–Schachinger–Ullrich growth bound $15120^{1/24}$). The singleton interval `["33840", "33840"]` counts the certified ESS supports of **this** explicit game (no claim of optimality for $U_{26}$ or $\gamma$ is made; larger games in open pull requests achieve higher asymptotic rates).

## Construction and Proof

Builds on the merged $4 \times 7$ Rook's-graph construction of `jaykobdetar-1` (`evidence/max-number-of-ess/jaykobdetar-1/`):

1. **Ambient $4 \times 7$ game $A_{\mathrm{full}}$:** Index 28 strategies by the cells $(r, c) \in \{0, 1, 2, 3\} \times \{0, \dots, 6\}$ with diagonal entries $0$, entry $9$ when two distinct cells share a row or a column, and entry $19$ otherwise. Under the row-and-column permutation group $S_4 \times S_7$, all 80,640 supports consisting of 3 degree-2 columns forming a spanning tree on the 4 rows together with 4 degree-1 columns covering each row once fall into **exactly two** symmetry orbits (corresponding to the two isomorphism classes of 4-vertex trees: the path $P_4$ and the star $K_{1,3}$).
2. **Principal submatrix $A$ ($n = 26$):** Delete the two non-aligned cells $(0, 0)$ and $(1, 1)$ (different rows and different columns). By the induced-submatrix property of strict local maximizers, every ESS support $I$ of $A_{\mathrm{full}}$ contained in the remaining 26 strategies remains a strict ESS of the $26 \times 26$ principal submatrix $A$: the equilibrium system $A_{II} x_I = v \mathbf{1}$ and tangent-space negative definiteness depend only on $I$, while strict complementarity $(A x)_j < v$ is inherited on the smaller set of outside strategies.
3. **Exact count ($33{,}840$):** Enumerating all supports in the 80,640-element family that avoid $(0, 0)$ and $(1, 1)$ yields exactly **33,840** distinct 10-element supports (an improvement over deleting two cells in the same row, `30,960`, or the same column, `28,800`).

## Verification and Error Analysis

- **`object.json`** (`296,605` bytes, under the 500 KB limit) stores the exact $26 \times 26$ integer matrix $A$ and all 33,840 distinct 26-bit support masks for the trusted checker `tools/checkers/max_number_of_ess.py` (`tools/biology_verify.py`), which independently checks every single one of the 33,840 supports in exact rational arithmetic (unique positive equilibrium, strict complementarity on all 16 outside strategies, and negative-definite projected Hessian via exact $LDL^\top$).
- **`run.py`** uses only the Python standard library and exact `fractions.Fraction` / `int` arithmetic (zero floating-point operations, zero rounding error). It verifies both canonical tree orbits on $A_{\mathrm{full}}$, independently checks one representative per row tree (all 16 trees) directly on $A$, cross-checks `object.json`, and checks the exact integer inequalities $33840 > 33716$ and $33840^{24} > 15120^{26}$ in under 1 second.

## Credit
- Builds on `jaykobdetar-1` (merged $4 \times 7$ Rook's-graph ESS construction on `main`).
- Catalog benchmark: Bomze, Schachinger, and Ullrich, *Math. Oper. Res.* 43 (2018), 651–674.
