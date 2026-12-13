# 200-site sequential distributive phosphorylation with 399 nondegenerate positive steady states

For the [n-site phosphorylation problem](https://lefttosolve.com/biology/p/n-site-phosphorylation-2n-1-steady-states), this certificate constructs an explicit positive dyadic-rational mass-action parameter set ($6n = 1{,}200$ rate constants and $3$ conservation totals) for the **$n = 200$** sequential distributive phosphorylation/dephosphorylation network and certifies that it attains the **Wang–Sontag theoretical upper bound of $2n - 1 = 399$ nondegenerate positive steady states** in a single stoichiometric compatibility class (`{"interval": ["399", "399"]}`).

This builds on the explicit power-of-2 tropical schedule of [PR #255 (`dr-jun-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/255) ($n = 100$, $N = 199$) and [PR #106 (`sobrien032-10`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/106) ($n = 14$, $N = 27$), doubling the certified $2n - 1$ realization from $n = 100$ ($199$ steady states) to $n = 200$ ($399$ steady states) with an independent, zero-float, standard-library-only exact verifier.

## Network and Parameter Schedule

The sequential distributive $n$-site network ($n = 200$, $m = n/2 = 100$) has $3n + 3 = 603$ species ($E, F, S_0, \dots, S_{200}, ES_0, \dots, ES_{199}, FS_1, \dots, FS_{200}$) and $6n = 1{,}200$ reactions:
$$S_i + E \underset{k_{\mathrm{off},i}}{\overset{k_{\mathrm{on},i}}{\rightleftharpoons}} ES_i \overset{k_{\mathrm{cat},i}}{\longrightarrow} S_{i+1} + E, \qquad S_{i+1} + F \underset{\ell_{\mathrm{off},i}}{\overset{\ell_{\mathrm{on},i}}{\rightleftharpoons}} FS_{i+1} \overset{\ell_{\mathrm{cat},i}}{\longrightarrow} S_i + F \qquad (i = 0, \dots, n - 1).$$

Using spacing constants `step = 12`, `d1 = 10`, `d2 = 5`, `p_last = 5`, `eps_pow = 20`, define the integer exponents:
- $\Delta g = [(2k - 1)\cdot 12,\; (2k - 1)\cdot 12]_{k=m-1}^{1} \mathbin{\Vert} [0]$, $g_0 = -24(m - 1)$, $g_{i+1} = g_i + \Delta g_i$ ($0 \le i \le n - 2$);
- $t_i = g_i - 10$ for even $i$ and $t_i = g_i - 5$ for odd $i$ ($0 \le i \le n - 2$);
- $p_0 = 0$, $p_i = g_i + 24(m - 1) + 9 + 12(i - 1)$ ($1 \le i \le n - 2$), $p_{n-1} = g_{n-1} + 24(m - 1) + 9 + 12(n - 3)$, and $p_n = p_{n-1} + 5$.

Setting $P_i = 2^{p_i}$, $G_i = 2^{g_i}$, $T_i = 2^{t_i}$ ($T_{-1} = T_{n-1} = 0$), $a_i = G_i - T_{i-1} > 0$, $b_i = G_i - T_i > 0$, and positive totals
$$F_{\mathrm{tot}} = 2^{p_{n-1} - g_{n-1} + 24}, \qquad E_{\mathrm{tot}} = (1 - 2^{-20}) F_{\mathrm{tot}}, \qquad S_{\mathrm{tot}} = 2 F_{\mathrm{tot}},$$
the $6n = 1{,}200$ strictly positive dyadic-rational rate constants are
$$(k_{\mathrm{on},i},\; k_{\mathrm{off},i},\; k_{\mathrm{cat},i}) = \left(\frac{2 a_i b_i}{P_i},\; b_i,\; b_i\right), \qquad (\ell_{\mathrm{on},i},\; \ell_{\mathrm{off},i},\; \ell_{\mathrm{cat},i}) = \left(\frac{2 a_i b_i}{P_{i+1}},\; a_i,\; a_i\right).$$

## Exact Verification and Proof of Nondegeneracy

`run.py` uses **zero floating-point operations** and only `json` from the Python standard library (re-verifying from scratch in ~40 s under `python3 -I run.py`):

1. **Steady-state elimination.** Setting $u = E/F > 0$ and $r = E_{\mathrm{tot}}/F_{\mathrm{tot}} = 1 - 2^{-20}$, the $3n$ steady-state kinetic equations yield $S_i = s_0 P_i u^i$, $ES_i = s_0 F a_i u^{i+1}$, and $FS_{i+1} = s_0 F b_i u^{i+1}$. With $A(u) = \sum_{i=0}^{n-1} a_i u^{i+1} = u A_1(u)$, $B(u) = \sum_{i=0}^{n-1} b_i u^{i+1} = u B_1(u)$, $H(u) = r B(u) - A(u) = u H_1(u)$, and $D(u) = u B(u) - A(u) = u D_1(u)$, the kinase and phosphatase conservation laws give
   $$s_0(u) = \frac{u - r}{u H_1(u)}, \qquad F(u) = F_{\mathrm{tot}} \frac{H_1(u)}{D_1(u)}, \qquad E(u) = u F(u).$$
   Substituting into the substrate conservation law $s_0 P(u) + s_0 F (A(u) + B(u)) = S_{\mathrm{tot}}$ and clearing denominators yields the exact integer polynomial $Q(u)$ of degree $2n + 1 = 401$ (checked $Q(0) \ne 0$ and $D_1(r) \ne 0$).
2. **Exact root count and simplicity.** Descartes' rule of signs on the exact integer coefficients of $Q(u)$ certifies **at most $2n = 400$** positive roots counted with multiplicity. Evaluating $Q(u)$ exactly on a strictly increasing dyadic grid derived from its Newton-polygon slopes exhibits **exactly $2n = 400$** strict sign changes, certifying at least $400$ distinct positive roots by the Intermediate Value Theorem. Hence $Q(u)$ has **exact count $400$** positive roots and **every root $u_k$ is simple** ($Q'(u_k) \ne 0$).
3. **Exact positivity of all $603$ species.** On each of the $400$ disjoint root intervals, exact integer interval arithmetic (using positive/negative coefficient splitting and dyadic bisection where needed) certifies that:
   - on **399** intervals, $u - r < 0$, $H_1(u) < 0$, and $D_1(u) < 0$ everywhere on the interval, so $s_0(u_k) > 0$, $F(u_k) > 0$, $E(u_k) > 0$, and all $3n + 3 = 603$ species concentrations are strictly positive;
   - on the remaining **1** interval ($u > r$), the signs do not match, certifying it is non-positive.
4. **Exact nondegeneracy on the stoichiometric compatibility class.** By Schur-complement elimination of the $3n$ linear kinetic relations (whose $3n \times 3n$ block is strictly nonsingular at every positive state) and the coordinate change $(E, F, S_0) = (uF, F, S_0)$, the Jacobian determinant of the reduced conservation map $\Phi(E, F, S_0) = (E_{\mathrm{tot}}, F_{\mathrm{tot}}, S_{\mathrm{tot}})$ satisfies
   $$\det \frac{\partial(E_{\mathrm{tot}}, F_{\mathrm{tot}}, S_{\mathrm{tot}})}{\partial(E, F, S_0)}\Big|_{u_k} = \frac{1}{F(u_k)} \cdot F(u_k) D(u_k) g'(u_k) = \frac{1}{H(u_k)} \cdot \frac{Q'(u_k)}{R_{\mathrm{den}}^2 / u_k} \ne 0,$$
   since $H_1(u_k) \ne 0$, $D_1(u_k) \ne 0$, and $Q'(u_k) \ne 0$ for all $399$ roots. Thus all $399$ positive steady states are strictly nondegenerate, attaining the Wang–Sontag upper bound $2n - 1 = 399$.
