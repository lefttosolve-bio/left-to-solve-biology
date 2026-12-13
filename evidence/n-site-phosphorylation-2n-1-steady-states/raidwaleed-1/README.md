# n-site-phosphorylation-2n-1-steady-states: Certified 9 Nondegenerate Positive Steady States for $n = 5$

Problem: https://lefttosolve.com/biology/p/n-site-phosphorylation-2n-1-steady-states

## Result

We settle the $n = 5$ case of the Wang–Sontag / Flockerzi–Holstein–Conradi conjecture by exhibiting **30 explicit positive rational mass-action rate constants** and **3 positive rational conservation totals** $(E_{\text{tot}}, F_{\text{tot}}, S_{\text{tot}}) = (1, 1, 304/125)$ for which the sequential distributive 5-site phosphorylation/dephosphorylation network has **exactly 9 nondegenerate positive steady states** in one stoichiometric compatibility class (`claim.json`: `{"interval": ["9", "9"]}`), attaining the theoretical Wang–Sontag upper bound $2n - 1 = 9$.

## Network & Exact Parameters

For $i = 0, 1, 2, 3, 4$, the $6n = 30$ mass-action reactions are
$$S_i + E \underset{b_i}{\overset{a_i}{\rightleftharpoons}} ES_i \xrightarrow{c_i} S_{i+1} + E, \qquad S_{i+1} + F \underset{\beta_i}{\overset{\alpha_i}{\rightleftharpoons}} FS_{i+1} \xrightarrow{\gamma_i} S_i + F,$$
with 18 species $(E, F, S_0, \dots, S_5, ES_0, \dots, ES_4, FS_1, \dots, FS_5)$ and 3 conservation laws:
$$E + \sum_{i=0}^4 ES_i = E_{\text{tot}}, \qquad F + \sum_{i=0}^4 FS_{i+1} = F_{\text{tot}}, \qquad \sum_{k=0}^5 S_k + \sum_{i=0}^4 (ES_i + FS_{i+1}) = S_{\text{tot}}.$$
All 30 positive rational rate constants are given explicitly in `get_parameters()` inside `run.py` and yield Michaelis-like combinations $p_i = \Lambda_i / K_i > q_i = \Lambda_{i+1} / L_i > 0$ at 5 separated scales of $u = E/F \in (0, 1)$, causing the exact substrate-total curve $\Psi(u)$ to cross $S_{\text{tot}} = 304/125$ nine times on $(0, 1)$ at
$$u \approx 1.09\times 10^{-5},\ 2.03\times 10^{-5},\ 1.03\times 10^{-4},\ 2.65\times 10^{-4},\ 1.09\times 10^{-3},\ 3.39\times 10^{-3},\ 1.14\times 10^{-2},\ 3.11\times 10^{-2},\ 1.14\times 10^{-1}.$$

## Method & Rigor (Zero Floating-Point Arithmetic)

No IEEE-754 floating-point arithmetic is used anywhere in `run.py`.
1. **Symbolic Verification of Exact Rational Elimination:** Starting solely from the 30 rational rate constants and 3 totals, `derive_and_verify_elimination` constructs the exact rational parametrization $X(u)$ ($u = E/F$) and verifies **symbolically in exact $\mathbb{Q}[u]$** that all 18 mass-action ODE right-hand sides and both enzyme conservation laws ($E_{\text{tot}}, F_{\text{tot}}$) vanish identically, while the substrate conservation residual equals $N_{\text{raw}}(u) / (u D(u) G(u))$ identically, yielding the primitive integer polynomial $N(u) \in \mathbb{Z}[u]$ of degree $2n + 1 = 11$.
2. **Exact Primitive Sturm Sequence Root Isolation:** Computes $\gcd(N, N') = 1$ (proving all roots are simple) and builds the exact primitive Sturm sequence over $\mathbb{Z}[u]$ to certify $V(0^+) - V(1^-) = 9$, isolating all 9 distinct real roots into pairwise disjoint exact rational brackets $[l_m, r_m] \subset (0, 1)$ of width $< 10^{-35}$ with $N(l_m) N(r_m) < 0$.
3. **80-Digit Directed-Rounding Interval Certification of Positivity & Nondegeneracy:** Using `decimal.Decimal` with explicit `ROUND_FLOOR` / `ROUND_CEILING` outward rounding at 80 digits of precision, `verify_root_box_iv` verifies at every one of the 9 isolated root boxes:
   - All 18 species concentrations have strictly positive lower bounds ($\underline{X}_k > 0$);
   - All 18 mass-action ODE residuals and all 3 conservation law residuals enclose $0$;
   - The $18 \times 18$ augmented Jacobian $M_{\text{aug}}([x])$ — obtained by replacing the $(E, F, S_0)$ rows of the full mass-action Jacobian $J([x])$ with the 3 conservation-law gradients $(\nabla E_{\text{tot}}, \nabla F_{\text{tot}}, \nabla S_{\text{tot}})$, whose invertibility is algebraically equivalent to nonsingularity of the $15 \times 15$ reduced Jacobian restricted to the stoichiometric compatibility class (since the conservation gradients have the $3 \times 3$ identity submatrix on $(E, F, S_0)$ and $W J \equiv 0$) — has strictly nonzero interval pivots under interval Gaussian elimination, certifying $0 \notin \det M_{\text{aug}}([x])$ at all 9 steady states.

## Runtime & Resources
Runs deterministically in < 1 second under Python 3.12 stdlib only (zero external packages needed), peak memory < 30 MB.
