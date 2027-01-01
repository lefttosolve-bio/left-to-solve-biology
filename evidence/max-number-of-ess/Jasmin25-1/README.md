# An 18-strategy symmetric integer game with 1,262 evolutionarily stable strategies (`U(18) >= 1,262`)

For [`max-number-of-ess`](https://lefttosolve.com/biology/p/max-number-of-ess), cell `U(18)`, this certified submission exhibits an explicit $18 \times 18$ symmetric integer payoff matrix $A$ (stored in `object.json`, `11,238` bytes) with **1,262 distinct evolutionarily stable strategies (ESSs)** — strict local maximizers of $x^\top A x$ on the simplex $\Delta_{18}$, all of support size $7$.

$$U_{18} \ge 1{,}262 > 1{,}164.$$

- Strictly beats the published Bomze–Schachinger–Ullrich (2018) bound $U_{18} \ge 1{,}164$ by **`+98` (`+8.4%`)**.
- Strictly beats open **PR `#1528`** (`Faisven22-2`, $U_{18} \ge 1{,}256$) by **`+6`**, and includes `object.json` and `"cell": "U(18)"` for direct verification by `tools/checkers/max_number_of_ess.py`.
- Note $1262^{24} < 15120^{18}$, so this advances the per-dimension target `U(18)`, not the asymptotic base $\gamma$.

## Construction

Starting from the $17 \times 17$ symmetric integer matrix $A_{17}$ of **PR `#1216`** (`PengbiaoXuEPFL-1`, $887$ ESS supports of size $7$, in which strategy $0$ appears in $375$ supports), clone strategy $k = 0$ into index $17$:

- $A_{i,17} = A_{17,i} = (A_{17})_{i,0}$ for all $i \in \{1, \dots, 16\}$,
- $A_{17,17} = (A_{17})_{0,0} = -304{,}962{,}323$,
- $A_{0,17} = A_{17,0} = (A_{17})_{0,0} - 10^{11} = -100{,}304{,}962{,}323$.

Because $(e_0 - e_{17})^\top A (e_0 - e_{17}) = 2 \cdot 10^{11} > 0$, no ESS contains both $0$ and $17$, and each of the $375$ ESSs containing $0$ splits into two distinct ESSs (one using $0$, one using $17$), yielding $887 + 375 = 1{,}262$ distinct ESSs (in fact, this equals the exact count $U(A_{18}) = 1{,}262$).

## Verification & Credits

- **`object.json`** (`11,238` bytes) passes `tools/checkers/max_number_of_ess.py` directly in exact rational arithmetic (unique positive equilibrium, strict complementarity on all $11$ outside strategies, and negative-definite projected Hessian via exact pivots for all $1{,}262$ supports).
- **`run.py`** uses only the Python 3.12 standard library and exact `fractions.Fraction` arithmetic (zero floats) to independently verify all $1{,}262$ supports directly from `object.json`.
- **Credits:** Builds on **PR `#1216`** (`PengbiaoXuEPFL-1`), **PR `#1132`** (`0thomas-2`), **PR `#1528`** (`Faisven22-2`), `mrcoven94`, `woud420`, and Bomze, Schachinger, and Ullrich (*Math. Oper. Res.* 43, 2018).
