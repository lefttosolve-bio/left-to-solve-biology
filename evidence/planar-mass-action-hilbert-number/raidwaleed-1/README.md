# planar-mass-action-hilbert-number: Certified $W(3) \ge 4$ (and $M(3) \ge 4$) in a Reversible Trimolecular Network

Problem: https://lefttosolve.com/biology/p/planar-mass-action-hilbert-number

## Result

We rigorously certify **$W(3) \ge 4$** — and consequently **$M(3) \ge 4$** (since $\mathbb{W}_3 \subset \mathbb{M}_3$) — beating the published lower bounds $W(3) \ge 3$ and $M(3) \ge 3$ (Craciun & Erban, *J. Math. Biol.* 2025, arXiv:2406.05057; Boros & Hofbauer, *EJQTDE* 2022, arXiv:2202.10406), with `claim.json`: `{"interval": ["4", "4"]}`.

## Network (Class $\mathbb{W}_3$: Reversible & Trimolecular)

Our explicit two-species mass-action reaction network consists of **10 reversible reaction pairs (20 directed reactions)** on complexes of molecularity $\alpha + \beta \le 3$:
$$0 \rightleftharpoons X, \quad 0 \rightleftharpoons Y, \quad X \rightleftharpoons Y, \quad X \rightleftharpoons 2X, \quad Y \rightleftharpoons 2Y,$$
$$2X \rightleftharpoons 2X+Y, \quad X+Y \rightleftharpoons 2X+Y, \quad 2Y \rightleftharpoons X+2Y, \quad 3X \rightleftharpoons 2X+Y, \quad X+2Y \rightleftharpoons 3Y.$$
Every reactant and product complex has molecularity at most 3 ($\mathbb{M}_3$), and every reaction is paired with its exact reverse, forming a single strongly connected component of 10 complexes ($\mathbb{W}_3$).

## Method & Rigor (Zero Floating-Point Arithmetic)

`run.py` runs purely in Python 3.12 stdlib with zero IEEE-754 floating-point arithmetic, using exact `fractions.Fraction` linear algebra and 80-digit directed-rounding `decimal.Decimal` (`ROUND_FLOOR` / `ROUND_CEILING`, `copy_negate`) interval arithmetic with exact forward-mode automatic differentiation (`IVDual`):

1. **Exact Class & Network Check:** Verifies nonnegative integer complexes with $\alpha + \beta \le 3$ and checks weak reversibility via exact directed reachability on the reaction graph.
2. **Exact Equilibrium & Canonical Linearization at $(1, 1) \in \mathbb{R}_{>0}^2$:** Expands the mass-action ODE around $(x, y) = (1 + U, 1 + V)$ in exact integers and solves the 6 linear constraints $f(1,1) = g(1,1) = 0$, $J(1,1) = \begin{pmatrix} \mu & -1 \\ 1 & \mu \end{pmatrix}$ for the 6 dependent rates $k_0, \dots, k_5$ via exact `Fraction` inversion of the unimodular integer constraint matrix ($\det = 1$). At $\mu = 0$, the equilibrium $(1,1)$ has eigenvalues $\pm i$ and exact Hopf transversality $\frac{\partial \operatorname{tr} J}{\partial \mu} = 2 \ne 0$.
3. **Exact Poincaré–Lyapunov Focal Values $L_1, L_2, L_3, L_4$:** Precomputes exact `Fraction` inverses of the homological operators $\mathcal{L}(H_m) = -V\partial_U H_m + U\partial_V H_m$ for degrees $m = 3, \dots, 10$ (verifying $M M^{-1} = I$ identically and self-testing $L_1$ against Bautin's closed-form quadratic formula).
4. **80-Digit Interval Krawczyk Certification of Order-4 Weak Focus & Full-Rank Bautin Unfolding:** Fixing 11 free rates to clean 2-decimal rationals and taking $p = (k_9, k_{16}, k_{19})$ on the rational box $X = p_0 + [-10^{-25}, 10^{-25}]^3$:
   - Certifies strict Krawczyk contraction $\|I - Y \, DF(X)\|_\infty < 10^{-10} < 1$ and strict inclusion $K(X) \subset \operatorname{int}(X)$, proving the existence of a unique exact zero $p^* \in \operatorname{int}(X)$ of $(L_1, L_2, L_3) = 0$ and strict nonsingularity of the $3 \times 3$ Jacobian $DF(p^*)$ (hence full rank of the $4 \times 4$ Bautin–Hopf–Takens Jacobian $\partial(\operatorname{tr}, L_1, L_2, L_3)/\partial(\mu, p_0, p_1, p_2)$, whose determinant is $2 \det DF(p^*) \ne 0$);
   - Certifies $L_4(X) \subset [2.3359, 2.3360]$ (strictly positive, proving exact weak-focus order 4);
   - Certifies all 20 rate constants satisfy $k_j(X) \ge 0.09 > 0$ across the entire box $X$.

By the Bautin / Hopf–Takens bifurcation theorem, unfolding $(\mu, p)$ around $(0, p^*)$ yields a nonempty open subset of $\mathbb{R}_{>0}^{20}$ (hence containing positive rational rate constants by density of $\mathbb{Q}_{>0}^{20}$) for which this reversible trimolecular network has at least 4 hyperbolic limit cycles nested around $(1, 1)$ strictly inside $\mathbb{R}_{>0}^2$.

## Runtime & Resources
Runs deterministically in < 1 second under Python 3.12 stdlib only, peak memory < 30 MB.
