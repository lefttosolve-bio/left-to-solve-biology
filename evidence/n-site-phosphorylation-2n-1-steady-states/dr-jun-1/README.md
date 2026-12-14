# 100-site sequential distributive phosphorylation with 199 nondegenerate positive steady states

This contribution certifies an explicit positive dyadic-rational parameter set and stoichiometric compatibility class for the **100-site** sequential distributive phosphorylation/dephosphorylation network attaining the **Wang-Sontag theoretical upper bound of $2n - 1 = 199$ nondegenerate positive steady states** in a single compatibility class (`{"interval": ["199", "199"]}`).

This builds on the explicit power-of-2 tropical construction of [PR #106 (`sobrien032-10`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/106) ($n=14$, $N=27$), [PR #101 (`AkiRA-COM-FP-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/101) ($n=5$, $N=9$), and [PR #94 (`chambersmason-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/94) ($n=5$, $N=9$), extending the certified realization of the Wang-Sontag maximum $2n - 1$ from $n = 14$ ($N = 27$) to $n = 100$ ($N = 199$) while replacing $O(n^2)$ bisection trees and cancellation-prone 3x3 Jacobian determinants with exact dyadic interval arithmetic (`DBox`) and a cancellation-free unimodular `SL(3, Z)` determinant reduction.

## Parameter Schedule

For any even $n \ge 4$ (here $n = 100$, $m = n/2 = 50$, with spacing `STEP = 12`, `D1 = 10`, `D2 = 5`, `P_LAST = 5`, `EPS_POW = 20`), define the exact integer exponents:

- $\Delta g = [(2k-1)\cdot 12,\; (2k-1)\cdot 12]_{k=m-1}^{1} \mathbin{\Vert} [0]$, with $g_0 = -24(m-1)$ and $g_{i+1} = g_i + \Delta g_i$ for $i = 0, \dots, n-2$.
- $t_i = g_i - 10$ for even $i$ and $t_i = g_i - 5$ for odd $i$ ($i = 0, \dots, n-2$).
- $p_0 = 0$, $p_i = g_i + 24(m-1) + 9 + 12(i-1)$ for $1 \le i \le n-2$, $p_{n-1} = g_{n-1} + 24(m-1) + 9 + 12(n-3)$, and $p_n = p_{n-1} + 5$.
- $F_{\text{tot}} = 2^{p_{n-1} - g_{n-1} + 24}$, $E_{\text{tot}} = (1 - 2^{-20}) F_{\text{tot}}$, $S_{\text{tot}} = 2 F_{\text{tot}}$.

Setting $P_i = 2^{p_i}$, $G_i = 2^{g_i}$, $T_i = 2^{t_i}$ ($T_{-1} = T_{n-1} = 0$), $a_i = G_i - T_{i-1} > 0$, and $b_i = G_i - T_i > 0$, the $6n = 600$ positive dyadic-rational mass-action rate constants at step $i = 0, \dots, n-1$ are:

$$(k_{\mathrm{on},i},\; k_{\mathrm{off},i},\; k_{\mathrm{cat},i}) = \left(\frac{2 a_i b_i}{P_i},\; b_i,\; b_i\right), \qquad (\ell_{\mathrm{on},i},\; \ell_{\mathrm{off},i},\; \ell_{\mathrm{cat},i}) = \left(\frac{2 a_i b_i}{P_{i+1}},\; a_i,\; a_i\right).$$

Every Michaelis constant and equilibrium ratio simplifies identically:
$$K_i = \frac{k_{\mathrm{off},i} + k_{\mathrm{cat},i}}{k_{\mathrm{on},i}} = \frac{P_i}{a_i}, \qquad L_i = \frac{\ell_{\mathrm{off},i} + \ell_{\mathrm{cat},i}}{\ell_{\mathrm{on},i}} = \frac{P_{i+1}}{b_i}, \qquad \frac{k_{\mathrm{cat},i} L_i}{\ell_{\mathrm{cat},i} K_i} = \frac{P_{i+1}}{P_i}.$$

## Exact Elimination, Root Isolation, and Error Analysis

`run.py` uses **zero floating-point operations** and only the Python standard library (`math`, `json`, `fractions`).

1. **Exact univariate elimination polynomial $Q(u)$:** Writing $u = E/F$ and $r = E_{\text{tot}}/F_{\text{tot}} = 1 - 2^{-20}$, the steady-state kinetic balances give $S_i = s_0 P_i u^i$, $ES_i = s_0 f a_i u^{i+1}$, and $FS_{i+1} = s_0 f b_i u^{i+1}$. Eliminating $f$ and $s_0 = (u - r)/H(u)$ from the three conservation laws produces the primitive degree-$(2n+1) = 201$ integer polynomial $Q(u) = (u-r) P(u) D(u) + F_{\text{tot}} (u-r)(A(u)+\beta(u)) H(u) - S_{\text{tot}} H(u) D(u)$ (cleared of common power-of-2 denominators and integer content). `run.py` checks $D(r) \ne 0$ exactly.
2. **Exact root count and pairwise disjoint isolation:** Descartes' rule of signs on the exact integer coefficients of $Q(u)$ certifies at most $2n = 200$ positive roots counting multiplicity. Evaluating $Q(u)$ at a sorted explicit dyadic sample grid produces exactly $200$ strict sign changes, certifying at least $200$ distinct simple positive roots by the Intermediate Value Theorem. Hence $Q(u)$ has **exactly $200$ simple positive roots**, strictly separated into pairwise disjoint positive intervals.
3. **Outward-rounded exact dyadic interval arithmetic (`DBox`):** Every interval `[lo * 2^e, hi * 2^e]` stores exact Python integers `(lo, hi, e)`. Whenever a mantissa exceeds `PREC_BITS`, `lo` is shifted via exact floor division (`lo >> sh`) and `hi` via exact ceiling division (`-((-hi) >> sh)`). Reciprocals use exact integer floor/ceil division `num // hi` and `(num + lo - 1) // lo`. Every sign test (`fast_exact_poly_dyadic_sign`) relies on a `DBox` enclosure strictly excluding `0` and falls back to full-precision exact integer evaluation if `0` is ever included.
4. **Bracketed Newton refinement & direct steady-state verification:** Each root bracket is tightened to relative width $< 2^{-128}$ (with exact opposite endpoint signs re-confirmed after refinement). One root has $s_0 < 0$ (certified strictly negative, inadmissible). At each of the remaining **199 admissible roots**, `run.py` directly constructs outward-rounded enclosures of all $3n + 3 = 303$ species concentrations $(E, F, S_0, \dots, S_{100}, ES_0, \dots, ES_{99}, FS_1, \dots, FS_{100})$, verifies every concentration has `lo > 0`, checks that all $3n = 300$ mass-action steady-state equations (`ES`, `FS`, catalytic flux) and all 3 conservation laws contain `0`, and certifies nondegeneracy of the restricted Jacobian.
5. **Cancellation-free unimodular restricted Jacobian:** On the 3-dimensional kinetic steady-state manifold parametrized by $(\log s_0, \log f, \log u)$, the Jacobian of the three conservation totals is
   $$J_{\text{tot}} = \begin{pmatrix} \sum c_j & E_{\text{tot}} & e + \sum j c_j \\ \sum d_j & F_{\text{tot}} & \sum j d_j \\ S_{\text{tot}} & \sum c_j + \sum d_j & \sum j s_j + \sum j c_j + \sum j d_j \end{pmatrix}.$$
   Applying three determinant-1 (`SL(3, Z)`) elementary operations (`col1 -= col0`, `row2 -= row0 + row1`, and `col2 -= m * col0`, where $m \in \{1,\dots,n\}$ is the dominant complex index at that root) yields
   $$\det(J_{\text{tot}}) = \det\begin{pmatrix} \sum c_j & e & e + \sum (j-m) c_j \\ \sum d_j & f & \sum (j-m) d_j \\ \sum s_j & -(\sum s_j + e + f) & \sum (j-m) s_j - e \end{pmatrix},$$
   which avoids $>1000$-bit synthetic cancellation at small $u$ while preserving the determinant identically (self-checked in exact `Fraction` arithmetic at startup, plus an independent $n = 4$ sanity check certifying $N = 7$). At every one of the 199 admissible roots, $\det(J_{\text{tot}})$ has a certified strict sign matching $-\operatorname{sgn}(Q'(u))\operatorname{sgn}(D(u))$.

## Reproduction

Run from this directory:

```bash
python3 -I run.py
```

The script completes in ~75 seconds on one CPU core with ~30 MiB peak memory and prints `{"interval": ["199", "199"]}` on its last line.
