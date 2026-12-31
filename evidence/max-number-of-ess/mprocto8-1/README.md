# Certified Per-Dimension Record: $U_{23} \ge 9{,}252$ (Beating $9{,}060$ by $+192$)

## Claim

We exhibit an explicit $23 \times 23$ symmetric integer payoff matrix $A \in \mathbb{Z}^{23 \times 23}$ with **9,252 certified distinct evolutionarily stable strategies (ESSs)** (strict local maximizers of $x^\top A x$ on the simplex $\Delta_{23}$). Together with Sperner's theorem for antichains on $[23]$, this certifies the exact enclosure

$$9{,}252 \le U_{23} \le \binom{23}{11} = 1{,}352{,}078,$$

printed on the last line of `run.py` as `{"interval": ["9252", "1352078"]}`.

This improves the published per-$n$ record $U_{23} \ge 9{,}060$ from Bomze, Schachinger, and Ullrich (*Math. Oper. Res.* 43 (2018) 651–674) by **$+192$ ESSs**, addressing the secondary target of `max-number-of-ess` (*"beat any single per-$n$ record above"*). No open pull request touches $n = 23$ (open PR `#53` by `@jaykobdetar` treats $n = 28$, and we build directly on its $4 \times 7$ rook's-graph matrix).

## Construction (Building on PR `#53`)

Start from the $28 \times 28$ rook's-graph matrix of PR `#53` (`jaykobdetar-1`), indexed by the cells $(r, c) \in \{0,1,2,3\} \times \{0,1,2,3,4,5,6\}$, with $A_{u,u} = 0$, $A_{u,v} = 490$ if $u$ and $v$ share a row or column, and $A_{u,v} = 1000$ otherwise. Delete the 5 cells

$$D = \{(0, 0),\, (0, 4),\, (1, 1),\, (2, 2),\, (3, 3)\}$$

and take the resulting $23 \times 23$ principal submatrix $A$. Because every ESS of a symmetric partnership game whose support avoids $D$ automatically remains an ESS of the principal submatrix (fewer off-support strategies to dominate, identical restricted quadratic form), every one of the $80{,}640$ tree-plus-singleton supports on the $4 \times 7$ board that avoids all 5 cells of $D$ yields a distinct ESS of $A$. Choosing $D$ to maximize pairwise non-co-occurrence (one deleted cell in each of 5 distinct columns, spread across all 4 rows with minimal row/column collisions) preserves **9,252** distinct supports of size 10 (out of $80{,}640$), exceeding $9{,}060$.

## Verification Method and Error Analysis

`run.py` uses **Python 3.12 standard library only** and performs **exclusively exact integer arithmetic** (zero floating-point operations, zero rounding error, zero symmetry shortcuts):

1. **Matrix & support generation.** `run.py` builds the explicit $23 \times 23$ integer matrix $A$, asserts symmetry $A_{ij} = A_{ji}$, generates all 16 labeled spanning trees on 4 rows via Prüfer codes, assigns the 3 tree-edge columns and 4 singleton columns over all $7! = 5{,}040$ column permutations, filters to supports avoiding $D$, and asserts there are exactly $9{,}252$ pairwise distinct subsets of $\{0,\dots,22\}$, each of size 10.
2. **Individual exact ESS verification of every single support (all 9,252).** For every support $I$ ($|I| = 10$):
   - **Condition (1) (Unique positive stationary point):** Solves the $11 \times 11$ integer linear system $A_{II} x_I = v \mathbf{1},\; \mathbf{1}^\top x_I = 1$ using exact fraction-free Bareiss elimination (`bareiss_solve`), asserting $\det \neq 0$ (uniqueness), exact divisibility (`rem == 0`) at every step, common denominator $D > 0$, $\sum_i x_i = D$, and $x_i > 0$ for all $i \in I$.
   - **Condition (1b) & (2) (Independent stationarity & strict complementarity):** Recomputes $(A x_{\text{num}})_j$ directly by exact integer dot products for all $j \in \{0,\dots,22\}$, asserting $(A x_{\text{num}})_j = v_{\text{num}}$ for $j \in I$ and $(A x_{\text{num}})_j < v_{\text{num}}$ strictly for every $j \notin I$.
   - **Condition (3) (Strict negative-definiteness on the tangent hyperplane):** Forms the exact $9 \times 9$ integer matrix $H_{ab} = -(e_a - e_\ell)^\top A (e_b - e_\ell) = A_{i_a, i_\ell} + A_{i_b, i_\ell} - A_{i_a, i_b} - A_{i_\ell, i_\ell}$ (where $\ell = |I|-1$) and verifies strict positive-definiteness via Sylvester's criterion using exact fraction-free Bareiss elimination without pivoting (`bareiss_is_pos_def`), checking every leading principal minor is strictly positive.
3. **Endpoints & runtime.** Lower endpoint `9252` is the exact verified count of distinct ESS supports; upper endpoint `1352078` is $\binom{23}{11}$ via `math.comb(23, 11)` (Sperner's theorem for antichains on $[23]$). Because every arithmetic operation is exact arbitrary-precision integer arithmetic, there is no numerical error budget or floating-point rounding. Runtime is ~3 seconds on a single CPU core with negligible memory.

## Credit

- Builds directly on the $4 \times 7$ rook's-graph payoff matrix of open PR `#53` (`jaykobdetar-1`, `Builds-on: #53, jaykobdetar-1`).
- Literature baseline: Bomze, Schachinger, and Ullrich (*Math. Oper. Res.* 43 (2018) 651–674), $U_{23} \ge 9{,}060$.
