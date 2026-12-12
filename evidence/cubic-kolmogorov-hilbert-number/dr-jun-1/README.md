# cubic-kolmogorov-hilbert-number: $H_K(3) \ge M_K(3) \ge 8$ (double-certified, with explicit rational witness)

## Result

We prove that the Hilbert number of planar cubic Kolmogorov systems

$$\dot x = x\,p(x, y), \qquad \dot y = y\,q(x, y), \qquad p, q \in \mathbb{Q}[x, y], \quad \deg p, \deg q \le 2,$$

satisfies **$H_K(3) \ge M_K(3) \ge 8$** (`claim.json`: `{"interval": ["8", "8"]}`).

- **Record improvement:** Beats the 24-year-old published lower bound $H_K(3) \ge 6$ (Lloyd–Pearson–Sáez–Szántó 2002; Carvalho–da Cruz–Gouveia 2023; Gasull–Santana Dec 2025) by **two full limit cycles**, directly answers the headline degree-3 question ("at least 7 limit cycles in $\{x > 0, y > 0\}$"), and improves on open PR #193 ($H_K(3) \ge 7$, double focus $6 + 1$ without an explicit rational witness) by one full cycle while also providing a single explicit rational system. (Open PR #134 addressed the degree-4 problem $H_K(4) \ge 14$.)

## Verification Architecture (Two Independent Zero-Float Certificates)

`run.py` uses only the Python 3.12+ standard library (`decimal`, `fractions`, `json`, `math`, `sys`, `time`), arms `FloatOperation` and rounding traps on the default `Decimal` context so no floating-point operation can occur anywhere, and runs both certificates in ~1.5 seconds on a single CPU:

### Certificate 1 (Route B: 8D Directed-Rounded `Decimal` Interval Krawczyk at $(1, 1)$)
- In shifted coordinates $U = x - 1$, $V = y - 1$ with $p(1, 1) = q(1, 1) = 0$, we fix two exact rationals $p_{01} = -1$ (time scaling) and $q_{10} = 21/16$, leaving 8 raw degree-2 monomial coefficients $u = (p_{10}, q_{01}, p_{20}, p_{11}, p_{02}, q_{20}, q_{11}, q_{02})$.
- Using 160-digit outward-rounded `Decimal` interval arithmetic (`ROUND_FLOOR` / `ROUND_CEILING`), self-certifying `iv_sqrt`, exact rational homological inverses $A_d^{-1}$ ($d = 3, \dots, 18$) checked via $A_d A_d^{-1} = I$, and forward-mode automatic differentiation, we apply Krawczyk's operator to $F(u) = (L_0(u), L_1(u), \dots, L_7(u))$ on $B_8 = u_0 + [-10^{-60}, 10^{-60}]^8$.
- This rigorously certifies:
  1. $\Omega(1, 1; B_8) = \det J - (\operatorname{tr} J / 2)^2 > 0$ strictly on $B_8$ (nondegenerate focus/center);
  2. $K(B_8) \subset \operatorname{int}(B_8)$ and $\kappa_8 = \|I - Y_8 J_8(B_8)\|_\infty \ll 1$, proving a unique algebraic order-8 weak focus $u^* \in B_8$ with $L_0(u^*) = \dots = L_7(u^*) = 0$ and strictly invertible $8 \times 8$ Bautin Jacobian $J_8(u^*)$;
  3. $L_8(B_8) \subset [+5.13514911 \times 10^{-7}, +5.13514912 \times 10^{-7}] > 0$ (strictly nonzero);
  4. A full 64-entry Mean Value Theorem cross-check of the forward-mode AD Jacobian.
- By Bautin's theorem and hyperbolic persistence, every neighborhood of $u^*$ contains an open set of rational systems with at least **8 hyperbolic small-amplitude limit cycles** in $\{x > 0, y > 0\}$.

### Certificate 2 (Explicit Rational System $p_{\mathbb{Q}}, q_{\mathbb{Q}} \in \mathbb{Q}[x, y]$ + Exact `Fraction` Poincaré–Bendixson Annuli)
- To directly satisfy the explicit-rational formulation without relying on density alone, we unfold the order-8 weak focus at exact rational frequency $w = 632/625$ ($q_{10} = A_0^2 + w^2 \in \mathbb{Q}$, eliminating all square roots) with scale $\varepsilon = 10^{-10}$, obtaining one explicit rational degree-2 polynomial pair $p_{\mathbb{Q}}, q_{\mathbb{Q}} \in \mathbb{Q}[x, y]$ (common denominator $10^{175}$).
- In **100% exact `fractions.Fraction` arithmetic**, `run.py` verifies:
  1. Exact algebraic inverse coordinate map $T(X, Y) = (1 + X, 1 + A_0 X + w Y)$ mapping the working disk $D_{R_{\max}}$ ($R_{\max} = 10^{-8}$) strictly inside $(1/2, 3/2)^2 \subset \mathbb{R}^2_{>0}$;
  2. Exact rational degree-20 Lyapunov polynomial $H(X, Y) = \frac{1}{2}(X^2 + Y^2) + \sum_{d=3}^{20} H_d(X, Y)$ and exact coefficient-by-coefficient symbolic verification of the degree-22 Lie derivative identity $\dot H(X, Y) = \sum_{k=0}^{9} L_k (X^2 + Y^2)^{k+1} + R(X, Y)$ rebuilt directly from $(x p_{\mathbb{Q}}, y q_{\mathbb{Q}})$;
  3. Exact star-shapedness ($X H_X + Y H_Y > 0$) and positive angular velocity ($X G - Y F > 0$) on $0 < r \le R_{\max}$ (every level curve $C_m$ is a smooth simple closed Jordan curve and the punctured disk is equilibrium-free);
  4. Nine strictly nested Jordan curves $C_0 \subset C_1 \subset \dots \subset C_8 \subset D_{R_{\max}}$ with rigorously enclosed radial brackets and strictly alternating signs $(+, -, +, -, +, -, +, -, +)$ of $\dot H|_{C_m}$.
- By the Poincaré–Bendixson theorem, each of the 8 pairwise-disjoint compact annuli $A_1, \dots, A_8$ in $(1/2, 3/2)^2 \subset \mathbb{R}^2_{>0}$ contains at least one periodic orbit; because the polynomial system is real-analytic and $\dot H|_{C_8} > 0$ rules out a center/continuum of periodic orbits, each annulus contains at least one **isolated limit cycle**, giving **at least 8 pairwise-disjoint isolated limit cycles** for this single explicit rational cubic Kolmogorov system.

## Error Analysis

- **Certificate 1:** Every arithmetic operation on intervals uses directed rounding (`ROUND_FLOOR` / `ROUND_CEILING`) at 160 decimal digits; `iv_sqrt` explicitly certifies $\text{lo}^2 \le a_{\text{lo}}$ and $\text{hi}^2 \ge a_{\text{hi}}$ after outward rounding; the Krawczyk test includes the full residual and interval Jacobian enclosure over all of $B_8$.
- **Certificate 2:** Zero rounding or truncation error in the ODE transformation, Lyapunov construction, or Lie derivative identity (all exact `Fraction` arithmetic). Bounds on homogeneous polynomials use exact $\ell_1$ norms ($|P_d(X, Y)| \le \|P_d\|_1 r^d$ since $|X|, |Y| \le r$), and radial brackets $[r_{\text{lo}}, r_{\text{hi}}]$ for each level curve $C_m$ are verified exactly by $\max_{r=r_{\text{lo}}} H < \frac{1}{2} r_m^2 < \min_{r=r_{\text{hi}}} H$.
