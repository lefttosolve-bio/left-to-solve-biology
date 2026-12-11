# Exact Rational Certification of $2n - 1$ Nondegenerate Positive Steady States for $n = 5, 6, 7$

## Result Summary

For the sequential distributive $n$-site phosphorylation/dephosphorylation network under mass-action kinetics
($3n + 3$ species, $6n$ reactions, $3$ conservation laws), Wang and Sontag (2008) proved that every stoichiometric compatibility class admits at most $2n - 1$ positive steady states. As summarized in Feliu et al. (2023, arXiv:2206.08908), attaining $2n - 1$ positive steady states was established for $n \le 4$ (with $n = 3$ and $n = 4$ constructed explicitly by Flockerzi, Holstein, and Conradi, 2014, and $n = 2$ earlier in the literature, e.g. Holstein et al., 2013), while $n \ge 5$ remained open.

This contribution provides explicit positive rational rate constants ($6n$ values) and positive rational conservation totals ($E_{\mathrm{tot}}, F_{\mathrm{tot}}, S_{\mathrm{tot}}$) achieving the sharp Wang–Sontag upper bound $2n - 1$ for:

- **$n = 5$ (primary target)**: **9** nondegenerate positive steady states in one compatibility class (claimed interval `["9", "9"]`).
- **$n = 6$ (additional certified instance)**: **11** nondegenerate positive steady states in one compatibility class.
- **$n = 7$ (additional certified instance)**: **13** nondegenerate positive steady states in one compatibility class.

All three instances are certified in exact rational arithmetic (`fractions.Fraction`, Python standard library only, zero floating-point trust on the proof path; all proof obligations use unconditional runtime checks so they cannot be stripped by `python -O`). On a single desktop CPU core (CPython 3.12 / 3.14), the full certification of $n = 5, 6, 7$ ran in approximately 4 seconds.

## Reaction Network and Conservation Laws

For each site $i = 0, \dots, n - 1$, `INSTANCES[n]["rates"][i]` lists the six strictly positive rational rate constants $(k_{1,i}, k_{2,i}, k_{3,i}, \ell_{1,i}, \ell_{2,i}, \ell_{3,i})$ for

$$S_i + E \underset{k_{2,i}}{\overset{k_{1,i}}{\rightleftharpoons}} ES_i \xrightarrow{k_{3,i}} S_{i+1} + E, \qquad S_{i+1} + F \underset{\ell_{2,i}}{\overset{\ell_{1,i}}{\rightleftharpoons}} FS_{i+1} \xrightarrow{\ell_{3,i}} S_i + F.$$

The three conservation laws verified directly against the stoichiometric matrix $S \in \mathbb{Z}^{(3n+3)\times 6n}$ ($Z S = 0$, with $\operatorname{im} S = \ker Z$ of dimension $3n$) are:

- $E_{\mathrm{tot}} = [E] + \sum_{i=0}^{n-1} [ES_i]$
- $F_{\mathrm{tot}} = [F] + \sum_{i=1}^{n} [FS_i]$
- $S_{\mathrm{tot}} = \sum_{i=0}^{n} [S_i] + \sum_{i=0}^{n-1} [ES_i] + \sum_{i=1}^{n} [FS_i]$

## Construction Method

Using the toric steady-state parametrization and scalar determining equation $\theta_0(\xi, a) = 0$ of Flockerzi, Holstein, and Conradi (2014, eq. 4.18d, under hypothesis 4.17), the $n$ kinase-complex concentrations $(a_4, a_7, \dots, a_{3n+1})$ enter linearly. Fixing the remaining positive concentrations and prescribing $n$ positive roots $\xi_1, \dots, \xi_n \neq 1$ (alongside the automatic root $\xi = 1$) yields an $n \times n$ linear system for $(a_4, \dots, a_{3n+1})$; whenever that system is nonsingular with a strictly positive solution, it defines a positive steady state $a \in \mathbb{R}_{>0}^{3n+3}$. Searching over well-separated candidate roots, rounding $a$ to compact rationals, and setting $\kappa = \operatorname{diag}(a^{-Y^T}) E \mathbf{1}$ produces the explicit rational rate constants and totals in `INSTANCES`. The final certificates in `run.py` depend only on those explicit rational rates and totals, not on the search heuristic.

## Certification Procedure and Soundness

`run.py` uses **exact rational arithmetic** (`fractions.Fraction`) for every proof step:

1. **Exact univariate elimination and Sturm isolation (candidate generation and root accounting)**: From the raw $6n$ rational rates and 3 totals, `run.py` constructs the $(2n + 1)$-degree integer polynomial $Q(u)$ in $u = [E]/[F]$, verifies $\gcd(Q, Q') = 1$ (squarefreeness), isolates all positive real roots via an exact rational Sturm sequence with verified nonroot splits and strict sign-change brackets, refines each bracket by exact bisection, and certifies either strict positivity ($[E](u) > 0$ and $[E][S_0](u) > 0$) or strict rejection ($[E](u) < 0$ or $[E][S_0](u) < 0$) on every isolated bracket (no inconclusive brackets are silently skipped).
2. **Logically independent $3n$-dimensional Krawczyk certification on the raw mass-action ODE**: Once the rational candidate centers $z_0 \in \mathbb{Q}^{3n}$ and fixed rational preconditioning matrices $M \in \mathbb{Q}^{3n \times 3n}$ are proposed (via 75-digit `Decimal` Gauss–Jordan, whose numerical accuracy is never trusted—soundness uses only the fixed rational values of $z_0$ and $M$), `run.py` eliminates $([E], [S_0], [F])$ using the three exact conservation laws to obtain the $3n$-dimensional reduced ODE $F_{\mathrm{red}}(z) = 0$ and its exact Jacobian $J_{\mathrm{red}}(z)$ on the stoichiometric compatibility class. For each candidate real box $Z = z_0 + [-r, r] \subset \mathbb{R}^{3n}$ with exact rational endpoints, exact rational interval arithmetic (`Iv`) verifies:
   - every lifted species concentration $x \in \mathbb{R}^{3n+3}$ is strictly positive throughout $Z$ ($\underline{x}_j > 0$ for all $j$),
   - the Krawczyk enclosure $K(Z) := z_0 - M F_{\mathrm{red}}(z_0) + (I - M J_{\mathrm{red}}(Z))(Z - z_0)$ lies strictly in the interior of $Z$,
   - the weighted $\infty$-norm contraction factor $\|I - M J_{\mathrm{red}}(Z)\|_{w,\infty} < 1$ holds strictly (norm $\|v\|_{w,\infty} = \max_i |v_i|/r_i$).
   By the Banach contraction / Krawczyk theorem and the Neumann-series criterion, $T(z) = z - M F_{\mathrm{red}}(z)$ has a unique fixed point $z^* \in Z$ and $M J_{\mathrm{red}}(z)$ is invertible for every $z \in Z$, so both $M$ and $J_{\mathrm{red}}(z^*)$ are nonsingular; hence $F_{\mathrm{red}}(z^*) = 0$ (which together with $Z S = 0$ forces $S r(\kappa, x(z^*)) = 0$) and $z^*$ is nondegenerate on the compatibility class. Finally, pairwise disjointness of all $2n - 1$ closed real boxes in $\mathbb{R}^{3n}$ is verified exactly.

## Certified Steady-State Summary

| $n$ | Species / Reactions | Certified Steady States | Max Krawczyk Contraction | Approximate $u = [E]/[F]$ Extrema | Numerical Stability Check (offline; not certified by `run.py`) |
|---:|---|---:|---:|---|---|
| 5 | 18 / 30 | **9 / 9** | $4.68 \times 10^{-19}$ | $\approx [0.0805, 11.27]$ | 5 stable, 4 saddles (alternating) |
| 6 | 21 / 36 | **11 / 11** | $1.33 \times 10^{-15}$ | $\approx [0.0504, 20.46]$ | 6 stable, 5 saddles (alternating) |
| 7 | 24 / 42 | **13 / 13** | $9.80 \times 10^{-3}$ | $\approx [0.00781, 4991]$ | 7 stable, 6 saddles (alternating) |

## References

- L. Wang and E. D. Sontag, *On the number of steady states in a multiple futile cycle*, J. Math. Biol. 57 (2008), 29–52.
- K. Holstein, D. Flockerzi, and C. Conradi, *Multistationarity in sequential distributed multisite phosphorylation networks*, Bull. Math. Biol. 75 (2013), 2028–2058.
- D. Flockerzi, K. Holstein, and C. Conradi, *N-site phosphorylation systems with 2N-1 steady states*, Bull. Math. Biol. 76 (2014), 1892–1916 (arXiv:1312.4774).
- E. Feliu, N. Kaihnsa, T. de Wolff, and O. Yürük, *Parameter region for multistationarity in $n$-site phosphorylation networks* (2023, arXiv:2206.08908).
