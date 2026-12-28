# Research Note: Certifying $H_K(4) \ge 14$ and Structural Findings for $H_K(3)$

## 1. Main Breakthrough: $H_K(4) \ge M_K(4) \ge 14$

We isolate and rigorously certify an algebraic planar quartic Kolmogorov weak focus of order 14 at the exact rational equilibrium $(1, 1) \in \{x > 0, y > 0\}$ with full unfolding rank 14, establishing

$$H_K(4) \ge M_K(4) \ge 14,$$

which improves the published record $H_K(4) \ge 13$ of Carvalho–da Cruz–Gouveia (2023) and Gasull–Santana (Dec 2025). By Bautin's theorem, hyperbolic persistence, and density of $\mathbb{Q}^{20}$ in $\mathbb{R}^{20}$, this proves the existence of rational quartic Kolmogorov systems $p, q \in \mathbb{Q}[x, y]$ with at least 14 hyperbolic limit cycles in $\{x > 0, y > 0\}$.

### Discovery Mechanism

Starting from the 1-parameter cubic Kolmogorov Darboux center $\mathcal{C}_8(m)$:

$$p_0(x, y) = (1 - y)(y + m x - 2m), \qquad q_0(x, y) = (1 - x)(m^2 x + m y - 2m),$$

which admits the exact Darboux integrating factor $V_0 = \frac{y - m x}{x y ((2y-y^2) - m^2(2x-x^2))}$, multiplying both $p_0$ and $q_0$ by an affine cofactor $L(x, y) = 1 + a(x - 1) + b(y - 1)$ preserves $(1, 1)$ as an exact analytic center for all $m \in (0, 1)$ and $(a, b) \in \mathbb{R}^2$ (with $V = V_0 / L$), while lifting the degree from 3 to 4 (in uncertified exploratory computations, increasing the generic first-order Melnikov rank from 8 in degree 3 to 12 in degree 4).

Excluding three codimension-1 degenerate lines observed during exploration ($b = 0$, $1 - a - b = 0$, and $a + m b = 0$), applying Deuflhard affine-invariant damped Newton to the three reduced first-order focal conditions $(f_{11}, f_{12}, f_{13}) = (0, 0, 0)$ yields an isolated nondegenerate root

$$(m^*, a^*, b^*) \approx (0.2217137140,\; 2.3584013100,\; -2.0143810510)$$

(with its exact involution partner $(1/m^*, b^*, a^*)$ under $x \leftrightarrow y$) where:
- across the 12 perturbation columns $u_0, \dots, u_{11}$ rigorously certified in `run.py`, the $11 \times 11$ linear block $A_{11}$ is uniformly invertible, $(f_{11}, f_{12}, f_{13}) = (0, 0, 0)$ with invertible $3 \times 3$ Christopher Jacobian $D(f_{11}, f_{12}, f_{13})/D(m, a, b)$, and $f_{14} < 0$ (uncertified exploratory 115-digit computations on all 18 fixed-$(1,1)$ columns also indicated that rows $\ell_0, L_1, \dots, L_{10}$ have rank 11, rows $\ell_0, \dots, L_{13}$ remain rank 11, and adding row $L_{14}$ raises the rank to 12).

Stepping off $(m^*, a^*, b^*)$ into the linear unfolding regime ($\delta = 10^{-26}$) and continuing $L_{14}$ upward via tangent-predicted 15D Newton produces a concrete finite order-14 weak focus $u^*$ at $(1, 1)$ with exact rational target $L_{14}(u^*) = -27 / 10^{16}$ (under radial scaling $\rho = 1/4$) and exact rational fixed coefficients $q_{2,1} = -1578084995051/10^{12}$, $q_{1,2} = 1662772663277/10^{12}$, $q_{0,3} = 0$.

Both proof routes—direct 15D Route-B weak-focus Krawczyk isolation (Certificate 1, $\kappa_{15} \le 2.608 \times 10^{-18}$, with value-slot residual checks and a 225-entry Mean Value Theorem AD cross-check) and the Darboux center + two-step Christopher/IFT unfolding (Certificate 2, $\kappa_3 \le 9.980 \times 10^{-12}$, with exact $\mathbb{Z}[m, x, y]$ integrating-factor verification)—are machine-certified in ~22 s by `evidence/cubic-kolmogorov-hilbert-number/AkiRA-COM-FP-1/run.py` using only the Python standard library with self-certifying directed-rounded `Decimal` interval arithmetic.

## 2. Uncertified Exploratory Notes on Attempted Routes Toward $H_K(3) \ge 7$ and $H_K(4) \ge 15$

The observations below are **uncertified exploratory findings** (not re-verified by `run.py`), recorded to save future contributors duplicate effort:

1. **Cubic first-order Melnikov on $\mathcal{C}_8(m)$:** Evaluating the Abelian integral $M_1(r)$ on the outer period annulus around $(1, 1)$ at the Carvalho–da Cruz–Gouveia order-6 bifurcation point yields 0 outer zeros at the critical parameter $a_3^* \approx 7.10869$, and 1 outer zero for $a_3 \in (7.11, \sim 8.5)$ corresponding to the 6th small cycle migrating outward (giving $5 + 1 = 6$, not $7$).
2. **Cubic 5-moduli Darboux bi-centers ($H = x^a y^b Q(x, y)$):** The joint first-order Lyapunov matrix across both positive equilibria $(E_1, E_2)$ has exact generic rank 4 and Christopher Jacobian rank 5 (theoretically permitting $4+3=7$ or $4+4=8$), but contains a codimension-1 reducible-conic locus where rank collapses to 3 and all reduced focal values vanish simultaneously; after normalizing away the rank-3 factor, multi-start continuation found no real root in the positive quadrant.
3. **Quartic 5-parameter generalized $\widetilde{\mathcal{C}}_8(m, r_y, Q_{11})\cdot(1 + a(x-1) + b(y-1))$:** Although extending $\mathcal{C}_8$ to nonzero cofactor parameter $\sigma$ adds two free moduli, the generic 18-column first-order Melnikov rank remains 12, and continuing the 14-cycle curve in $r_y$ toward $f_{14} = 0$ encountered a degenerate rank-11 submanifold ($r_y \approx 7.608$) where all $f_{11}, \dots, f_{16}$ vanish simultaneously. Reaching $H_K(4) \ge 15$ will likely require either a distinct Darboux/reversible center component with higher first-order rank ($\ge 13$) or a simultaneous two-focus / outer-Melnikov configuration.
