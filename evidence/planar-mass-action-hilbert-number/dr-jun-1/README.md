# W(3) >= 10: Explicit Trimolecular Weakly Reversible Network with 10 Certified Limit Cycles

## Claim

We construct an explicit two-species mass-action chemical reaction network in the trimolecular weakly reversible (in fact fully reversible) class $\mathbb{W}_3 \subset \mathbb{M}_3 \subset \mathbb{S}_3$ with strictly positive rational rate constants and certify at least **10 pairwise-disjoint isolated limit cycles** in the open positive quadrant $\mathbb{R}^2_{>0}$.

This improves the published lower bounds $W(3) \ge 3$, $M(3) \ge 3$, $S(3) \ge 6$ (Craciun and Erban, *J. Math. Biol.* 2025, arXiv:2406.05057) and advances beyond the open pull request `#109` (`sobrien032-1`, $W(3) \ge 9$), yielding:

$$W(3) \ge 10, \qquad M(3) \ge 10, \qquad S(3) \ge 10.$$

The claim interval `["10", "10"]` records the exact count of certified limit cycles for this explicit rational network (a rigorous lower bound on $W(3)$).

## Network Structure

The network consists of **30 directed reactions** forming **15 reversible reaction pairs** over all **10 trimolecular complexes** $\{aX + bY : a, b \in \mathbb{Z}_{\ge 0},\; a + b \le 3\}$:

- 12 lattice reversible pairs: $(a, b) \rightleftharpoons (a+1, b)$ and $(a, b) \rightleftharpoons (a, b+1)$ within $a + b \le 3$,
- 3 diagonal reversible pairs: $(3, 0) \rightleftharpoons (2, 1) \rightleftharpoons (1, 2) \rightleftharpoons (0, 3)$.

All 30 rate constants are strictly positive exact rational numbers (ranging between approximately $0.0568$ and $2.7983$, represented with denominator $10^{225}$). The reaction graph is a single strongly connected linkage class, so the network is both weakly reversible and reversible, and every reactant and product complex has molecularity at most $3$.

## Certification Method and Error Analysis

`run.py` uses **only the Python standard library** (`fractions.Fraction`, `collections.deque`, `json`) with **zero floating-point arithmetic in any assertion**:

1. **Class and ODE verification.** `run.py` checks every reaction's molecularity ($\le 3$), positivity of all 30 rational rate constants, presence of every reverse reaction, and strong connectivity on all 10 complexes via BFS. It assembles the exact rational mass-action ODE $(\dot x, \dot y) = (f(x, y), g(x, y))$ directly from the reaction list and verifies $f(1, 1) = g(1, 1) = 0$.
2. **Exact rational normal-form coordinate change.** Shifting $(u, v) = (x - 1, y - 1)$ and applying the exact invertible rational linear map $T(u, v) = (X, Y) = (u, -(A_0 u + B v))$ with exact algebraic inverse $T^{-1}(X, Y) = (X, (-A_0/B) X + (-1/B) Y)$ transforms the ODE exactly in $\mathbb{Q}[X, Y]$ to $(\dot X, \dot Y) = (F(X, Y), G(X, Y))$ with linear part close to $(-Y, X)$ and equilibrium $(0, 0)$.
3. **Exact degree-24 Lyapunov polynomial and exact Lie derivative.** `run.py` constructs an explicit rational polynomial $H(X, Y) = \frac{1}{2}(X^2 + Y^2) + \sum_{d=3}^{24} H_d(X, Y) \in \mathbb{Q}[X, Y]$ (coefficients rounded to denominator $10^{225}$ purely to keep polynomial denominators bounded; every downstream inequality is proved for this exact polynomial $H$). It expands the exact Lie derivative $P(X, Y) = H_X F + H_Y G$ through degree 26 in `Fraction` arithmetic and decomposes
   $$P(X, Y) = \sum_{k=0}^{11} L_k (X^2 + Y^2)^{k+1} + E(X, Y).$$
4. **Rigorous geometric and dynamical bounds on the disk $r \le R_{\max} = 11 \varepsilon$ ($\varepsilon = 10^{-10}$).** Using the exact triangle inequality $|X^a Y^b| \le r^{a+b}$ for $X^2 + Y^2 = r^2$, `run.py` proves in exact `Fraction` arithmetic:
   - **Positivity:** the entire disk $r \le R_{\max}$ maps under $T^{-1}$ into $(1/2, 3/2)^2 \subset \mathbb{R}^2_{>0}$.
   - **Star-shaped nested Jordan barriers:** $X H_X + Y H_Y \ge r^2 (1 - \mathrm{star\_err}) > 0$ on $0 < r \le R_{\max}$ (with $\mathrm{star\_err} < 10^{-8}$) and $H|_{r = R_{\max}} > c_{10}$, so the 11 level curves $C_m = \{H(X, Y) = \frac{1}{2} r_m^2\}$ for $r_m = (m + \frac{1}{2})\varepsilon$ ($m = 0, \dots, 10$) are strictly nested smooth Jordan curves inside $0 < r < R_{\max}$, with every point of $C_m$ enclosed in the exact radial interval $r^2 \in [r_m^2/(1+\delta_H),\; r_m^2/(1-\delta_H)]$.
   - **Positive angular velocity and absence of other equilibria:** $X G - Y F \ge r^2 (1 - \mathrm{flow\_err}) > 0$ on $0 < r \le R_{\max}$ (with $\mathrm{flow\_err} < 10^{-8}$), so there are no equilibria in $0 < r \le R_{\max}$ and every orbit crosses the positive $X$-axis ray transversely with strictly positive angular speed.
   - **Strictly alternating barrier signs:** on every $C_m$ ($m = 0, \dots, 10$), exact rational interval evaluation of $Q(r^2) = \sum_{k=0}^{11} L_k r^{2k+2}$ over $[u_{\mathrm{lo}}, u_{\mathrm{hi}}]$ minus the exact $L_1$ coefficient-norm upper bound $\sum_{d=2}^{26} \|E_d\|_1 r_{\mathrm{hi}}^d$ certifies a strict, alternating sign $(-1)^{m+1}$ of $\dot H$ with signal-to-error margin exceeding $2 \times 10^8\times$ on all 11 curves.
5. **Conclusion.** Each of the 10 pairwise-disjoint compact annuli $A_j = \{c_{j-1} \le H(X, Y) \le c_j\}$ ($j = 1, \dots, 10$) is either positively or negatively invariant, contains no equilibrium, and induces a real-analytic one-turn Poincaré return map along the positive $X$-axis whose displacement has opposite nonzero signs at the two boundary points of $A_j$. By the Intermediate Value Theorem and real-analyticity of polynomial vector fields (non-constant analytic displacement has isolated zeros only), each open annulus $\operatorname{int}(A_j)$ contains at least one isolated limit cycle $\Gamma_j$. Since the 10 annuli are pairwise disjoint and lie inside $(1/2, 3/2)^2 \subset \mathbb{R}^2_{>0}$, the network has at least 10 pairwise-disjoint limit cycles in $\mathbb{R}^2_{>0}$.
