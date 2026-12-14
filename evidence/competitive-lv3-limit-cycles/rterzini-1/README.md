# Certified Order-6 Weak Focus in Zeeman Class 26 for the 3-Species Competitive Lotka–Volterra System (At Least 6 Limit Cycles)

## Result Summary

We rigorously certify the existence of a non-degenerate **order-6 weak focus** $A^* \in \mathbb{R}_{>0}^{3\times 3}$ strictly inside **Zeeman (1993) Class 26** for the normalized three-species strictly competitive Lotka–Volterra system

$$\dot{x}_i = x_i \sum_{j=1}^3 a_{ij}(1 - x_j), \qquad i = 1, 2, 3, \qquad A = (a_{ij}) \in \mathbb{R}_{>0}^{3\times 3},$$

with positive equilibrium at $\mathbf{1} = (1, 1, 1)^T$, together with a **nonsingular $6 \times 6$ Bautin Jacobian** of the Poincaré–Lyapunov displacement coefficients $(\alpha_0, \alpha_1, \dots, \alpha_5)$ and strictly negative sixth focal value $L_6(A^*) < 0$.

By the Bautin / Hopf–Takens bifurcation theorem, small perturbations of $A^*$ yield **6 pairwise distinct hyperbolic small-amplitude limit cycles** in $\mathbb{R}_{>0}^3$ strictly inside the open Zeeman Class 26 parameter region. Because hyperbolic limit cycles persist under sufficiently small smooth perturbations and $\mathbb{Q}_{>0}^{3\times 3}$ is dense in $\mathbb{R}_{>0}^{3\times 3}$, this rigorously certifies the existence of infinitely many rational matrices $A \in \mathbb{Q}_{>0}^{3\times 3}$ in Zeeman Class 26 admitting **at least 6 distinct hyperbolic limit cycles** in $\mathbb{R}_{>0}^3$.

This improves the previously reported per-class lower bound for **Zeeman Class 26** from **5** (Wang–Shao–Dai, Dec 2026, `arXiv:2611.29524`) to **6** (and exceeds the refereed global frontier of **4**), directly addressing the Class 26 secondary progress target in `problems/competitive-lv3-limit-cycles.json` via the exact Bautin focal-value alternative route in `verify_note`.

---

## Exact Rational Hopf Chart & Certified Parameter Enclosure

Let $A = \begin{pmatrix} a & b & c \\ d & e & f \\ g & h & i \end{pmatrix}$ with $T = \operatorname{tr}(A) = a + e + i$, principal $2\times 2$ minors $M_1 = ei - fh$, $M_2 = ai - cg$, $M_3 = ae - bd$, $M = M_1 + M_2 + M_3$, and $D = \det(A)$. At $x = \mathbf{1}$, the Jacobian $J = -A$ has characteristic polynomial $\mu^3 + T\mu^2 + M\mu + D$, so $J$ has a Hopf spectrum $\{-T, +i\sqrt{M}, -i\sqrt{M}\}$ if and only if $D = T M$ and $M > 0$.

Since $TM - D$ is affine-linear in $b = a_{12}$ with strictly positive coefficient $(a + e)d + fg > 0$ on $\mathbb{R}_{>0}^8$, fixing the three exact small rational entries

$$a_{11} = 1, \qquad a_{13} = \frac{443}{1000}, \qquad a_{23} = \frac{71}{25}$$

and solving $D = TM$ rationally for $a_{12}$ defines an exact rational Hopf chart $\Phi: \mathbb{R}_{>0}^5 \to \mathcal{H}$ on the 5 remaining positive coordinates $u = (a_{21}, a_{22}, a_{31}, a_{32}, a_{33}) = (d, e, g, h, i)$:

$$a_{12}(u) = \frac{a^2 e + a^2 i + a e^2 + 2 a e i + a i^2 + e^2 i + e i^2 - a c g - c d h - c g i - e f h - f h i}{(a + e) d + f g}.$$

The verifier `run.py` constructs an explicit closed 5-dimensional box $\mathcal{B} = u_0 + [-10^{-70}, 10^{-70}]^5$ centered at a 95-digit exact decimal rational $u_0 \in \mathbb{Q}_{>0}^5$ (converted via exact integer ratios in `mpmath.iv`, with zero IEEE-754 `float` conversions):

- $a_{21}^* \approx 0.82514841159455308374$
- $a_{22}^* \approx 1.70401930457082012194$
- $a_{31}^* \approx 0.15231890058819705777$
- $a_{32}^* \approx 0.24357818405334157990$
- $a_{33}^* \approx 0.28632496407278012560$
- $a_{12}^* \approx 2.01600124139589883892$

Across the **entire** box $\mathcal{B}$, outward-rounded interval arithmetic (`mpmath.iv` at `dps = 110`) certifies:

- Every entry $a_{ij}(\mathcal{B}) > 0$ (with $\min a_{ij} \ge 0.1523$),
- $T(\mathcal{B}) \approx 2.990344 > 0$, $M(\mathcal{B}) \approx 0.055508 > 0$, $D(\mathcal{B}) \approx 0.165988 > 0$, and $0 \in (D(\mathcal{B}) - T(\mathcal{B})M(\mathcal{B}))$,
- Flat carrying-simplex invariant $\Pi(A(\mathcal{B})) \approx -0.635339 \ne 0$ (strictly excluding the codimension-2 integrable center stratum).

---

## Rigorous Zeeman (1993) Class 26 Certification over $\mathcal{B}$

With $r_i = \sum_{j=1}^3 a_{ij} > 0$, the axial equilibrium $E_i = (r_i / a_{ii}) e_i$ has invasion eigenvalue $\lambda_{ij} = b_{ij} / a_{ii}$ along edge $(i, j)$, where $b_{ij} = a_{ii} r_j - a_{ji} r_i$. Over the entire box $\mathcal{B}$, `run.py` verifies all six $b_{ij}(\mathcal{B})$ are finite and strictly nonzero ($\min |b_{ij}| \ge 0.14529$), with exact signs:

- $b_{12}(\mathcal{B}) > 0$, $b_{21}(\mathcal{B}) < 0$ (directed edge $E_1 \to E_2$),
- $b_{23}(\mathcal{B}) < 0$, $b_{32}(\mathcal{B}) < 0$ (bistable edge with planar saddle $E_{23}$),
- $b_{31}(\mathcal{B}) > 0$, $b_{13}(\mathcal{B}) > 0$ (coexistence edge with planar saddle $E_{13}$).

Under the species permutation $(3, 2, 1)$ (0-indexed `(2, 1, 0)`), the canonical invasion sign 6-tuple $(s_{p_0 p_1}, s_{p_1 p_0}, s_{p_1 p_2}, s_{p_2 p_1}, s_{p_2 p_0}, s_{p_0 p_2})$ equals `(-1, -1, -1, 1, 1, 1)`, which uniquely identifies **Zeeman Class 26** (since $\det(A) > 0$). Furthermore, `run.py` explicitly verifies both planar boundary equilibria $E_{23}$ and $E_{13}$ in the open positive coordinate faces ($x_i, x_j > 0$), checks their equilibrium residuals enclose $0$, and confirms their transverse eigenvalues $\mu_k = r_k - a_{ki} x_i - a_{kj} x_j = D / M_k$ have strict opposite signs ($\mu_1(\mathcal{B}) < 0$ at $E_{23}$, $\mu_2(\mathcal{B}) > 0$ at $E_{13}$), matching the mixed boundary portrait of Class 26.

---

## Dual-Engine Focal-Value Computation, Krawczyk Existence/Uniqueness, and Bautin Rank

Shifting $x = \mathbf{1} + y$ yields the purely quadratic ODE $\dot{y} = -Ay - \operatorname{diag}(y) A y$. Using the canonical polynomial eigenbasis $P(A) = [(A - TI)e_1,\, -A(A - TI)e_1,\, (A^2 + MI)e_1]$ (which is nowhere singular on $\mathcal{H}$ and requires zero square roots) and the quadratic algebra $\mathbb{R}[\eta]/(\eta^2 + M)$ ($\eta^2 = -M$), the system transforms into a 5-term quadratic ODE in $(z, \bar{z}, w)$ (with $c_{110} \equiv 0$ identically).

To eliminate algorithmic or implementation single-point-of-failure risk, `run.py` independently certifies the entire Krawczyk proof with **two mathematically distinct focal-value engines**, both using exact forward-mode `MultiDual` differentiation over outward-rounded `mpmath.iv` intervals (`dps = 110`):

1. **Engine 1 — Method C (Direct 3D Complex Formal Lyapunov Function with Exact $w$-Pruning)**:
   Constructs $V(z, \bar{z}, w) = z\bar{z} + \sum_{k=3}^{14} V_k(z, \bar{z}, w)$ satisfying $\dot{V} = \sum_{j=1}^6 L_j^{\text{C}} (z\bar{z})^{j+1} + O(\|(z, \bar{z}, w)\|^{15})$, pruning $w$-degrees $c > \min(k, 14 - k)$ which cannot contribute to $c = 0$ at degree $\le 14$.
2. **Engine 2 — Method A (Explicit 2D Center Manifold $w = h(z, \bar{z})$ + Planar Complex Poincaré–Lyapunov)**:
   Independently computes the 2D center manifold jet $w = h(z, \bar{z})$ up to degree $12$, substitutes into $\dot{z}$ to obtain the reduced 2D vector field $\dot{z} = \eta z + \tilde{F}(z, \bar{z})$ up to degree $13$, and computes the planar formal Lyapunov function $V(z, \bar{z})$ up to degree $14$ with canonical gauge $v_{r,r} = 0$.

For $F(u) = (L_1(\Phi(u)), \dots, L_5(\Phi(u)))$, with exact midpoint $u_0$ and fixed point-matrix preconditioner $C \approx DF(u_0)^{-1}$, the Krawczyk operator

$$K(\mathcal{B}) := u_0 - C F(u_0) + \bigl(I - C\,DF(\mathcal{B})\bigr)(\mathcal{B} - u_0)$$

is rigorously evaluated over $\mathcal{B}$ in both engines:

- **Method C**: $\|I - C\,DF^{\text{C}}(\mathcal{B})\|_\infty \le 5.57 \times 10^{-54} < 1$, strict containment $K^{\text{C}}(\mathcal{B}) \subset \operatorname{int}(\mathcal{B})$ with radius ratio $\le 5.04 \times 10^{-26}$, and $L_6^{\text{C}}(\mathcal{B}) \approx -9.365974708341053 \times 10^{-7} < 0$.
- **Method A**: $\|I - C\,DF^{\text{A}}(\mathcal{B})\|_\infty \le 2.06 \times 10^{-54} < 1$, strict containment $K^{\text{A}}(\mathcal{B}) \subset \operatorname{int}(\mathcal{B})$ with radius ratio $\le 5.02 \times 10^{-26}$, and $L_6^{\text{A}}(\mathcal{B}) \approx -9.365974708341053 \times 10^{-7} < 0$.
- **Cross-engine consistency**: $L_6^{\text{C}}(\mathcal{B}) \cap L_6^{\text{A}}(\mathcal{B}) \ne \emptyset$ strictly below $0$, and $\det DF_{\text{mid}}^{\text{C}} \approx \det DF_{\text{mid}}^{\text{A}} \approx 7.71627 \times 10^{-16}$.

By Krawczyk's theorem, $\|I - C\,DF(\mathcal{B})\|_\infty < 1$ and $K(\mathcal{B}) \subset \operatorname{int}(\mathcal{B})$ prove that:
1. $C$ and $DF(u)$ are nonsingular for **every** $u \in \mathcal{B}$ (hence $\det DF(u^*) \ne 0$);
2. There exists a **unique** root $u^* \in \mathcal{B}$ of $L_1 = \dots = L_5 = 0$, giving a real-algebraic weak focus $A^* = \Phi(u^*)$ of exact order $6$ ($L_6(A^*) < 0$).

Finally, from the exact Vieta identity $D - TM = 2\alpha(T^2 + M) + 8\alpha^2 T + 8\alpha^3$ (where $L_0 = \alpha = \operatorname{Re}\lambda_{1,2}$), the transverse Hopf derivative satisfies

$$\left.\frac{\partial L_0}{\partial a_{12}}\right|_{\mathcal{H}} = \frac{(a_{11} + a_{22}) a_{21} + a_{23} a_{31}}{2(T^2 + M)} \in [0.14802742525, 0.14802742525] > 0 \qquad \text{on } \mathcal{B}.$$

Because $L_0 \equiv 0$ identically along $\Phi(u) \in \mathcal{H}$, the $6 \times 6$ Jacobian of $(\alpha_0, \alpha_1, \dots, \alpha_5)$ with respect to $(a_{12}, u_1, \dots, u_5)$ at $A^*$ is block lower-triangular with determinant $\frac{\pi\,\partial_{a_{12}}(D - TM)}{\omega^*(T^{*2}+M^*)} \left(\frac{\pi}{\omega^*}\right)^5 \det DF(u^*) \ne 0$. Hence full $6 \times 6$ Bautin rank holds at $A^*$, rigorously certifying **6** distinct hyperbolic limit cycles in Zeeman Class 26.

---

## Error Analysis & Reproducibility

- **Outward rounding**: All certified computations use `mpmath.iv` (`mpmath==1.3.0`) at `dps = 110` decimal digits. Exact rationals and decimal midpoints are constructed via exact integer division (`IV.mpf(num) / IV.mpf(den)`), never via `float`.
- **Three-valued interval logic & finiteness**: Every denominator and sign test checks finiteness (`mp.isfinite` on both endpoints) and strict Boolean inequalities (`(v.a > 0) is True`, `(v.b < 0) is True`, `(inner.a > outer.a) is True and (inner.b < outer.b) is True`), preventing silent NaN/Inf or `None` bypasses.
- **Wrapping margin**: At `dps = 110` and box radius $r = 10^{-70}$, interval wrapping in the degree-14 recurrence costs ~10 digits and multiplication by $C \approx DF^{-1}$ ($\kappa \approx 3.2 \times 10^7$) costs ~7 digits, leaving $> 53$ orders of magnitude of contraction margin ($\|I - C\,DF(\mathcal{B})\|_\infty < 10^{-53}$) and $> 25$ orders of magnitude of Krawczyk containment margin.
- **Runtime**: Complete dual-engine verification executes in ~10 seconds on a single CPU core using only Python 3.12 stdlib and `mpmath`.
