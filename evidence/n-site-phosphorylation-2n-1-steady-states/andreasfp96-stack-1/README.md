# n-site-phosphorylation-2n-1-steady-states: certified 9 positive steady states for n = 5

Problem: https://lefttosolve.com/biology/p/n-site-phosphorylation-2n-1-steady-states

## Summary

`run.py` exhibits explicit strictly positive rational mass-action rate constants ($6n = 30$ rates) and positive rational conservation totals $(E_{\text{tot}}, F_{\text{tot}}, S_{\text{tot}}) = (100, 1, 100811/1000)$ for the sequential distributive $n = 5$ phosphorylation/dephosphorylation network, and certifies in exact `fractions.Fraction` arithmetic that the corresponding stoichiometric compatibility class contains **9 nondegenerate strictly positive steady states**, attaining the Wang–Sontag (2008) theoretical upper bound $2n - 1 = 9$ for $n = 5$.

Output interval: `{"interval": ["9", "9"]}`.

## Method and Exact Verification

All verification steps inside `run.py` use exact Python arbitrary-precision integers and `fractions.Fraction` arithmetic only (no floating-point arithmetic is used in any proof, root count, sign test, or matrix bound; floats are formatted only for human-readable diagnostic printouts).

1. **Explicit $n = 5$ Mass-Action System:**
   - The network has $18$ species ($S_0,\dots,S_5, E, F, ES_0,\dots,ES_4, FS_1,\dots,FS_5$), $30$ elementary reactions ($S_i + E \rightleftharpoons ES_i \to S_{i+1} + E$ and $S_{i+1} + F \rightleftharpoons FS_{i+1} \to S_i + F$ for $i = 0,\dots,4$), and $3$ conservation laws.
   - `run.py` lists all $30$ positive rational rate constants (`K_ON`, `K_OFF`, `K_CAT`, `L_ON`, `L_OFF`, `L_CAT`) and totals (`E_TOT`, `F_TOT`, `S_TOT`) explicitly and verifies strict positivity of all $33$ rationals.

2. **Exact Algebraic Parametrization and Sturm Root Count:**
   - Re-derives the Wang–Sontag steady-state parameters $K_i$, $L_i$, $\lambda_i$, $\alpha_k$, $\beta_i$, $\gamma_i$ directly from the $30$ rate constants, constructs the rational parametrization $x(u)$ in $u = [E]/[F]$ and the degree-$11$ univariate steady-state polynomial $H(u)$, and checks at $13$ distinct rationals $u$ that all $18$ raw mass-action ODEs vanish identically on $x(u)$.
   - Exact Sturm sequences prove that $H(u)$ is squarefree ($\gcd(H, H') = 1$), has exactly $9$ roots in $(0, E_{\text{tot}}/F_{\text{tot}}) = (0, 100)$ isolated by the explicit rational grid $\{1/100, 1/25, 3/20, 9/20, 6/5, 7/2, 10, 23, 50, 90\}$, that $D_1(u) > 0$ on $[0, 100]$ (giving strict positivity of all $18$ concentrations), and that the single root in $(100, +\infty)$ lies in $(100, 100.6)$ where $D_1 > 0$, making $[S_0] < 0$ (strictly inadmissible).

3. **Independent 18-Dimensional Exact Rational Krawczyk Certification:**
   - On the full $18$-species reduced steady-state and conservation system $G(x) = 0$ (whose $18 \times 18$ Jacobian $J_G(x)$ matches the Jacobian restricted to the $15$-dimensional stoichiometric compatibility class up to constant full-rank conservation rows), `run.py` bisects each bracket to locate a $240$-bit dyadic center $m_j$ and constructs a component-scaled rational box $X_j = m_j + [-r_j, r_j]$ with $r_{j,i} \approx 10^{-22} m_{j,i}$ strictly inside $\mathbb{R}_{>0}^{18}$.
   - Using a $200$-bit dyadic approximate inverse $Y_j \approx J_G(m_j)^{-1}$ and exact quadratic Jacobian interval bounds $J_G(X_j) \subseteq J_G(m_j) + [-R_j, R_j]$, `run.py` verifies in exact `Fraction` arithmetic that for all $j = 1,\dots,9$:
     - $\max_i (|(Y_j G(m_j))_i| + ((|I - Y_j J_G(m_j)| + |Y_j| R_j) r_j)_i) / r_{j,i} < 10^{-3} < 1$ (existence and uniqueness in $X_j$),
     - contraction factor $q_j < 10^{-3} < 1$ (proving $J_G(x)$ is nonsingular for every $x \in X_j$, hence every steady state is nondegenerate in the compatibility class),
     - all $\binom{9}{2} = 36$ pairs of boxes are strictly disjoint.

## Runtime and Dependencies

- Dependencies: Python 3.12 standard library only (`json`, `fractions.Fraction`).
- Expected run time: ~2–3 seconds on one CPU core with negligible memory.
