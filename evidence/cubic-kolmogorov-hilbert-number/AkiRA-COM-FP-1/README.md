# Rigorous Certification of $H_K(4) \ge 14$ for Planar Quartic Kolmogorov Systems

## Result Summary

This contribution rigorously certifies a new lower bound on the Hilbert number of planar quartic Kolmogorov systems:

$$H_K(4) \ge M_K(4) \ge 14,$$

improving the previously known record $H_K(4) \ge 13$ (Carvalho–da Cruz–Gouveia, arXiv:2304.05111, 2023; Gasull–Santana, arXiv:2510.11705, Dec 2025). As specified in `problems/cubic-kolmogorov-hilbert-number.json`, improving the degree-4 record $H_K(4) \ge 13$ counts directly as progress on this problem.

Following Route B (small-amplitude Bautin bifurcation), we rigorously isolate an algebraic organizing weak focus $u^*$ of order 14 at the exact rational equilibrium $(1, 1) \in \{x > 0, y > 0\}$ with full unfolding rank 14, proving the existence of planar quartic Kolmogorov systems

$$\dot{x} = x\,p(x, y), \qquad \dot{y} = y\,q(x, y), \qquad p, q \in \mathbb{Q}[x, y],\quad \deg p, \deg q \le 3,$$

with at least **14 hyperbolic limit cycles** strictly contained in the open first quadrant $\{x > 0, y > 0\}$. (Here `claim.json` `{"interval": ["14", "14"]}` encodes the certified cycle count $N = 14$ for degree 4; it makes no upper-bound claim on $H_K(4)$.)

> **Note on `verify_note` scope:** The unperturbed Route-B organizing system $u^*$ is not given by exact rational coefficients. Its equilibrium $(1, 1)$, three fixed coefficients $(q_{2,1}, q_{1,2}, q_{0,3})$, and target $c_{14}$ are exact rationals, while the remaining 15 coefficients are real algebraic numbers isolated inside the rational box $B_{15} = u_0 \pm 10^{-65}$. The vanishing conditions $\ell_0 = L_1 = \dots = L_{13} = 0$, nonvanishing $L_{14} = c_{14} < 0$, and rank-14 Jacobian are proved via outward-directed `Decimal` interval Krawczyk rather than exact rational arithmetic at a rational focus. Existence of rational 14-cycle systems $p, q \in \mathbb{Q}[x, y]$ follows from Bautin's theorem, hyperbolic persistence, and density of $\mathbb{Q}^{20} \subset \mathbb{R}^{20}$; no single perturbed rational system with 14 separated Route-A Poincaré return intervals is exhibited.

## Pure Standard-Library Dual Proof-Route Verification (`run.py`)

`run.py` uses **only the Python standard library** (`decimal`, `json`, `math`, `sys`, `time`) with **no external dependencies** and **no floating-point trust** in any certified bound. All interval arithmetic uses outward-directed rounding (`decimal.Context(prec=160, rounding=ROUND_FLOOR / ROUND_CEILING)`), relying on CPython's standard `decimal` (`_decimal` / `libmpdec`) directed-rounding implementation for `+`, `-`, `*`, `/`:
- Since Python's `Decimal.sqrt()` rounds to nearest-even regardless of context rounding mode, `iv_sqrt` steps outward as needed and explicitly verifies $0 < \mathrm{lo}^2 \le a_0$ and $\mathrm{hi}^2 \ge a_1$ via outward-rounded multiplication.
- All rounding and float-mixing traps (`FloatOperation`, `Inexact`, `Rounded`, `InvalidOperation`, `DivisionByZero`, `Overflow`, `Underflow`, `Subnormal`) are enabled on the default thread-local `Decimal` context (and `FloatOperation` on `CTX_DN`/`CTX_UP`/`CTX_MID`) so no undirected Python operator or accidental float conversion can occur; all error flags on `CTX_DN`/`CTX_UP` are audited after each certificate.
- Every assertion uses an explicit `RuntimeError` check that cannot be stripped by `python -O`.

`run.py` verifies **two proof routes** targeting the same bifurcation (sharing the same audited interval primitives and focal-value recurrence; Cert 1 uses radial scale $\rho = 1/4$ while Cert 2 uses $\rho = 1/8$, and the numerical magnitudes of $c_{14}$ and $f_{14}$ depend on $\rho$) in ~22 seconds:

### Certificate 1 (Primary, Route B: Direct 15D Krawczyk Isolation of a Finite Order-14 Weak Focus at $(1, 1)$)

Enforce $(1, 1) \in \{x > 0, y > 0\}$ as an equilibrium structurally via $p_{0,0} = -\sum_{(i,j)\ne(0,0)} p_{i,j}$ and $q_{0,0} = -\sum_{(i,j)\ne(0,0)} q_{i,j}$, fix three exact rational coefficients

$$q_{2,1} = -\frac{1578084995051}{10^{12}}, \qquad q_{1,2} = \frac{1662772663277}{10^{12}}, \qquad q_{0,3} = 0,$$

and let $u = (p_{1,0}, p_{0,1}, p_{2,0}, p_{1,1}, p_{0,2}, p_{3,0}, p_{2,1}, p_{1,2}, p_{0,3}, q_{1,0}, q_{0,1}, q_{2,0}, q_{1,1}, q_{0,2}, q_{3,0}) \in \mathbb{R}^{15}$ be the remaining 15 monomial coefficients.

**Normal form and Lyapunov recurrence.** At $(1, 1)$, shifting $X = x - 1$, $Y = y - 1$ gives linear part $A_{\mathrm{lin}} = \left(\begin{smallmatrix}a_0 & b_0 \\ c_0 & d_0\end{smallmatrix}\right)$ with raw trace $\tau = a_0 + d_0$, $s = (d_0 - a_0)/2$, $\Omega = \det A_{\mathrm{lin}} - \tau^2/4 > 0$, $\omega_0 = \sqrt{\Omega} > 0$, and normalized trace $\ell_0 = \tau / \omega_0$. With $M = \left(\begin{smallmatrix}b_0 & 0 \\ s & \omega_0\end{smallmatrix}\right)$ ($b_0 \ne 0$), setting $(X, Y)^T = \rho M (U, V)^T$ ($\rho = 1/4$) and $T = \omega_0 t$ yields

$$\omega_0^{-1} M^{-1} A_{\mathrm{lin}} M = \begin{pmatrix} \ell_0/2 & 1 \\ -1 & \ell_0/2 \end{pmatrix},$$

with nonlinear terms $F_n(U, V) = A_{\mathrm{nl}}(\rho M(U, V)^T)/(\rho b_0 \omega_0)$ and $G_n(U, V) = (B_{\mathrm{nl}} - (s/b_0) A_{\mathrm{nl}})(\rho M(U, V)^T)/(\rho \omega_0^2)$. For the trace-free vector field $(V + F_n, -U + G_n)$, writing $H = U^2 + V^2 + \sum_{d=3}^{30} H_d(U, V)$ with $H_d = \sum_{j=0}^d h_{d,j} U^{d-j} V^j$, the coefficient of $U^{d-j} V^j$ in $(V\partial_U - U\partial_V) H_d$ is $(d - j + 1) h_{d, j-1} - (j + 1) h_{d, j+1}$. Solving degree by degree (fixing $h_{d,0} = 0$ in even degree $d = 2q + 2$) uniquely determines $H_3, \dots, H_{30}$ and the focal constants $L_1, \dots, L_{14}$ satisfying

$$(V + F_n)\frac{\partial H}{\partial U} + (-U + G_n)\frac{\partial H}{\partial V} = \sum_{q=1}^{14} L_q (U^2 + V^2)^{q+1} + O(r^{31}).$$

We apply the 15-dimensional Krawczyk operator to

$$F(u) = \big(\ell_0(u),\, L_1(u), \dots, L_{13}(u),\, L_{14}(u) - c_{14}\big), \qquad c_{14} = -\frac{27}{10^{16}},$$

on the rational box $B_{15} = u_0 + [-r_{15}, r_{15}]^{15}$ ($r_{15} = 10^{-65}$). Note that the 110-digit rational midpoint $u_0$ is the Krawczyk center, not the exact focus itself. Directed-rounded interval forward-mode AD certifies:

1. **Nondegenerate focus/center on all of $B_{15}$:** $\Omega(1,1; B_{15}) \subset [1.861454444, 1.861454445] > 0$ and $0 \notin b_0(B_{15})$.
2. **Krawczyk contraction and uniqueness:**
   - $\kappa_{15} = \|I - Y_{15} J_{15}(B_{15})\|_\infty \le 2.608 \times 10^{-18} < 1$, proving $J_{15}(u)$ is invertible for every $u \in B_{15}$;
   - $\max_i |K_{15}(B_{15})_i - u_{0,i}| / r_{15} \le 2.608 \times 10^{-18} < 1$, proving existence and uniqueness of an isolated algebraic root $u^* \in B_{15}$ with $\ell_0(u^*) = L_1(u^*) = \dots = L_{13}(u^*) = 0$ and $L_{14}(u^*) = c_{14} = -2.7 \times 10^{-15} < 0$;
   - $L_{14}(B_{15}) \subset [-2.70001 \times 10^{-15}, -2.69999 \times 10^{-15}] < 0$.
3. **Residual consistency checks and Mean Value Theorem AD cross-check on $B_{15}$:** Direct bivariate polynomial evaluation confirms zero containment for every value-slot monomial of the coordinate-change identity ($\deg \le 4$, max width $\le 1.392 \times 10^{-62}$) and the Poincaré–Lyapunov identity ($\deg \le 30$, max width $\le 5.795 \times 10^{-27}$). Additionally, a Mean Value Theorem check verifies across all $15 \times 15 = 225$ Jacobian entries that $F(u_0 + r_{15} e_j) - F(u_0)$ intersects $J_{15}(B_{15})_{:, j}\, r_{15}$, cross-checking the AD derivative slots against the value slots.

**Proof of $H_K(4) \ge 14$ over $\mathbb{Q}$.** Because $J_{15}(u^*)$ is invertible, its top 14 rows $D(\ell_0, L_1, \dots, L_{13})(u^*)$ have exact rank 14. Consider the Poincaré return map $P(r)$ on the positive $U$-axis ($V = 0$, $r = U > 0$), with full Taylor expansion $P(r) - r = \eta_0(u)\,r + \sum_{m \ge 2} \tilde{\eta}_m(u)\,r^m$, and let $\eta_k(u) := \tilde{\eta}_{2k+1}(u)$ denote the coefficient of $r^{2k+1}$ for $k \ge 1$.
- For $k = 0$: globally, the linear normalized field has growth rate $\ell_0 / 2$, so one clockwise revolution ($T = 2\pi$) gives $\eta_0(u) = e^{\pi \ell_0(u)} - 1$; hence on the trace-zero locus $\{\ell_0 = 0\}$, $d\eta_0(u^*) = \pi\,d\ell_0(u^*)$.
- For $k \ge 1$: on the smooth stratum $\Sigma_k = \{\ell_0 = L_1 = \dots = L_{k-1} = 0\}$, the trace-free vector field coincides identically with the full normalized vector field. Along one clockwise revolution ($T \in [0, 2\pi + O(r)]$), $\frac{dH}{dT} = L_k r^{2k+2} + O(r^{2k+3})$ yields $H(P(r), 0) - H(r, 0) = 2\pi L_k r^{2k+2} + O(r^{2k+3})$; since $H_r(r, 0) = 2r + O(r^2)$, this gives $P(r) - r = \pi L_k r^{2k+1} + O(r^{2k+2})$ on $\Sigma_k$.
- Because $D(\ell_0, L_1, \dots, L_{13})(u^*)$ has full rank 14, $(\ell_0, L_1, \dots, L_{13})$ extend to regular local coordinates near $u^*$. By Hadamard's lemma, for each $k = 1, \dots, 14$, both $\eta_k - \pi L_k \in \langle \ell_0, L_1, \dots, L_{k-1} \rangle$ and the even-order Taylor coefficients satisfy $\tilde{\eta}_{2k} \in \langle \ell_0, L_1, \dots, L_{k-1} \rangle$. Hence at $u^*$,
  $$D(\eta_0, \eta_1, \dots, \eta_{13})(u^*) = T(u^*)\,D(\ell_0, L_1, \dots, L_{13})(u^*)$$
  where $T(u^*)$ is lower-triangular with every diagonal entry equal to $\pi \ne 0$, proving $\operatorname{rank} D(\eta_0, \dots, \eta_{13})(u^*) = 14$ while $\eta_{14}(u^*) = \pi c_{14} < 0$. Choosing local unfolding coordinates with $\eta_j = \varepsilon^{2(14-j)} c_j$ ($j = 0, \dots, 13$) and rescaling $r = \varepsilon \rho$, the even-order terms vanish in the limit and $(P(r) - r)/\varepsilon^{29} \to \rho(c_0 + c_1 \rho^2 + \dots + c_{13}\rho^{26} + \pi c_{14} \rho^{28})$ in $C^1$ on compact sets. Selecting $c_0, \dots, c_{13}$ so this polynomial has 14 distinct simple positive roots yields 14 hyperbolic limit cycles inside an arbitrarily small neighborhood of $(1, 1)$, strictly within $\{x > 0, y > 0\}$.

Because hyperbolic limit cycles persist under sufficiently small coefficient perturbations, there is a nonempty open ball $U \subset \mathbb{R}^{20}$ of quartic Kolmogorov systems having at least 14 hyperbolic limit cycles in $\{x > 0, y > 0\}$. Density of $\mathbb{Q}^{20}$ in $\mathbb{R}^{20}$ yields rational systems $p, q \in \mathbb{Q}[x, y]$ with $\ge 14$ limit cycles in $\{x > 0, y > 0\}$.

### Certificate 2 (Second Proof Route: Darboux Center + Two-Step Christopher/IFT Unfolding)

Consider the 3-parameter quartic Kolmogorov Darboux center family parametrized by $\theta = (m, a, b)$:

$$\dot{x} = x(1 - y)(y + m x - 2m)\big(1 + a(x-1) + b(y-1)\big),$$
$$\dot{y} = y(1 - x)(m^2 x + m y - 2m)\big(1 + a(x-1) + b(y-1)\big).$$

1. **Exact symbolic proof of center ($\mathbb{Z}[m, x, y]$):** `run.py` verifies identically in $\mathbb{Z}[m, x, y]$ (zero remainder) that $p_0(1,1) = q_0(1,1) = 0$ and $\operatorname{div}(V\cdot(x p_0 L, y q_0 L)) \equiv 0$ for the Darboux integrating factor
   $$V(x, y) = \frac{y - m x}{x\,y\,\big((2y - y^2) - m^2(2x - x^2)\big)\,\big(1 + a(x-1) + b(y-1)\big)}.$$
   For every $m \in (0, 1)$ and $(a, b) \in \mathbb{R}^2$, $L(1,1) = 1$, $Q(1,1) = 1 - m^2 > 0$, $V(1,1) = \frac{1}{1+m} > 0$, and $\Omega(1,1) = m(1-m)^2 > 0$. By Poincaré's lemma, the rescaled divergence-free field admits a local analytic Hamiltonian near $(1, 1)$ with Hessian determinant $V(1,1)^2 m(1-m)^2 > 0$, so $(1, 1)$ is an exact analytic center on the entire parameter region $m \in (0, 1)$, $(a, b) \in \mathbb{R}^2$.
2. **3D Bilinear Interval Krawczyk on perturbation columns $u_0, \dots, u_{11}$ (radial scale $\rho = 1/8$):** On $B_3 = \theta_0 + [-10^{-85}, 10^{-85}]^3$ around $(m^*, a^*, b^*) \in [0.2217137139, 0.2217137140] \times \dots$, building $(p_0, q_0)$ mechanically from the verified $\mathbb{Z}[m, x, y]$ dictionaries, `run.py` certifies:
   - $m \in (0, 1)$, $\Omega(1,1; B_3) \subset [0.1342985466, 0.1342985467] > 0$, and $0 \in L_k(\text{base}; B_3)$ for $k = 0, \dots, 14$;
   - the $11 \times 11$ first-order Lyapunov block $A_{11}(B_3)$ (rows $\ell_0, L_1, \dots, L_{10}$, columns $u_0, \dots, u_{10}$) is uniformly invertible ($\|I - Y_{11} A_{11}(B_3)\|_\infty \le 1.317 \times 10^{-51} < 1$);
   - unique root $\theta^* = (m^*, a^*, b^*) \in B_3$ of $(f_{11}, f_{12}, f_{13}) = (0, 0, 0)$ with $\kappa_3 \le 9.980 \times 10^{-12} < 1$, containment ratio $\le 9.980 \times 10^{-12} < 1$, and $f_{14}(B_3) \subset [-2.59685 \times 10^{-33}, -2.59684 \times 10^{-33}] < 0$.

**Two-step unfolding (Christopher 2005; Carvalho–da Cruz–Gouveia 2023, Prop. 2.5):** Let $t = u_{11}$ be the 12th perturbation coordinate. Uniform invertibility of $A_{11}$ solves $\ell_0 = L_1 = \dots = L_{10} = 0$ uniquely for $(u_0, \dots, u_{10}) = \Phi(\theta, t)$ as analytic functions near $(\theta^*, 0)$, with tangent $\partial_t \Phi(\theta, 0) = -A_{11}(\theta)^{-1} c_{11}(\theta)$. Because $(\theta, 0)$ is a center, $L_k(\theta, \Phi(\theta, t), t)$ vanishes identically at $t = 0$, so $\widetilde{L}_k(\theta, t) := L_k(\theta, \Phi(\theta, t), t) / t$ extends analytically to $t = 0$ with value $f_k(\theta)$. Invertibility of $J_3(\theta^*) = D_\theta(f_{11}, f_{12}, f_{13})(\theta^*)$ then solves $\widetilde{L}_{11} = \widetilde{L}_{12} = \widetilde{L}_{13} = 0$ for $\theta = \theta(t) = \theta^* + O(t)$ while $\widetilde{L}_{14}(\theta(t), t) = f_{14}(\theta^*) + O(t) < 0$. In local coordinates $(\ell_0, L_1, \dots, L_{10}, \theta, t)$, the reduced block satisfies $\partial(L_{11}, L_{12}, L_{13}) / \partial \theta = t(J_3(\theta^*) + O(t))$, which is invertible for all sufficiently small $t \ne 0$, yielding full unfolding rank $11 + 3 = 14$ across the 15 parameters $(\theta, u_0, \dots, u_{11})$ and confirming $H_K(4) \ge M_K(4) \ge 14$.

## Reproduction

```bash
python3 -O -I -X utf8 evidence/cubic-kolmogorov-hilbert-number/AkiRA-COM-FP-1/run.py
```

Expected runtime: ~22 s on a single CPU (pure stdlib), printing outward-rounded diagnostic bounds to `stderr` and `{"interval": ["14", "14"]}` on `stdout`.
