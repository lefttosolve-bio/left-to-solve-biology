# 30 certified limit cycles for planar quintic Kolmogorov systems ($H_K(5) \ge 30$)

## Claim

For planar degree-5 (quintic) Kolmogorov systems

$$\dot x = x\,p(x, y), \qquad \dot y = y\,q(x, y), \qquad \deg p, \deg q \le 4,$$

on the invariant open first quadrant $\{x > 0, y > 0\}$, `run.py` certifies a configuration of six pairwise disjoint equilibria inside $\{x > 0, y > 0\}$ that unfolds to **30 pairwise disjoint hyperbolic limit cycles** via a rigorous two-stage Route-B argument (time-reversible Bautin unfolding followed by first-order Christopher unfolding at two exact reversible centers). By persistence of hyperbolic periodic orbits and density of $\mathbb{Q}^{30} \subset \mathbb{R}^{30}$, there exist degree-5 Kolmogorov systems with explicit rational coefficients $p, q \in \mathbb{Q}[x, y]$ and at least 30 limit cycles in $\{x > 0, y > 0\}$, establishing

$$H_K(5) \ge 30$$

(`claim.json`: `{"interval": ["30", "30"]}`).

This strictly improves the published degree-5 record $H_K(5) \ge 28$ of Gasull and Santana (arXiv:2510.11705, Dec 2025; building on Carvalho, da Cruz, and Gouveia, arXiv:2304.05111, 2023, who gave $M_K(5) \ge 22$), and is the first degree-5 submission on `cubic-kolmogorov-hilbert-number` (all open PRs target degree 3 or degree 4).

## Mathematical Method: Two-Stage Reversible + Christopher Unfolding

The reflection $R(x, y) = (y, x)$ splits the 30-dimensional coefficient space of $(p, q)$ ($\deg p, \deg q \le 4$, 15 monomials each) into two 15-dimensional eigenspaces:
- the **time-reversible** subspace $X_0$: $q_0(x, y) = -p_0(y, x)$, satisfying $R_* X_0 = -X_0$;
- the **$\mathbb{Z}_2$-symmetric** subspace $X_1$: $q_1(x, y) = +p_1(y, x)$, satisfying $R_* X_1 = +X_1$.

Note that a generic degree-5 Kolmogorov system has $30 - 3 = 27$ continuous parameters after the three Kolmogorov symmetries $(x, y, t) \mapsto (a x, b y, c t)$, so a pure asymmetric Route-B weak-focus unfolding cannot exceed 27 cycles. Exploiting the reflection $R(x, y) = (y, x)$ breaks through this parameter ceiling rigorously in two stages:

### Stage 1: Reversible multi-focus Bautin unfolding inside $X_0$ ($5 + 5 + 4 + 4 = 18$ cycles)

Using the monomial basis $(1, x, y, x^2, xy, y^2, x^3, x^2 y, x y^2, y^3, x^4, x^3 y, x^2 y^2, x y^3, y^4)$ for $p_0$, we fix four exact rational quartic coefficients:
$$p_{10} = 1, \quad p_{11} = -\frac{13817}{125000}, \quad p_{13} = -\frac{184167}{1000000}, \quad p_{14} = \frac{751277}{250000}.$$
For $z = (a_1, b_1, a_2, b_2, p_8, p_9, p_{12}) \in \mathbb{R}^7$ and trace parameters $(\delta\tau_1, \delta\tau_2) \in \mathbb{R}^2$, an $8 \times 8$ linear chart solves $p_0[0..7]$ to enforce identically:
$$p_0(1, 1) = p_0(2, 2) = p_0(E_1) = p_0(R(E_1)) = p_0(E_3) = p_0(R(E_3)) = 0, \quad \operatorname{tr} J_{X_0}(E_1) = \delta\tau_1, \quad \operatorname{tr} J_{X_0}(E_3) = \delta\tau_2,$$
where $E_1 = (a_1, b_1)$, $E_2 = R(E_1) = (b_1, a_1)$, $E_3 = (a_2, b_2)$, and $E_4 = R(E_3) = (b_2, a_2)$.

On the closed box $B = z_0 + [-10^{-50}, 10^{-50}]^7$ around the 80-digit rational centre $z_0$ (and $B_{\text{full}} = [-10^{-50}, 10^{-50}]^2 \times B$), `run.py` certifies:
1. **Disjoint open-quadrant geometry:** All six equilibria $C_1 = (1, 1)$, $C_2 = (2, 2)$, $E_1, E_2, E_3, E_4$ lie in $\{x > 0, y > 0\}$ at pairwise $\ell_\infty$-distance $> 2\rho$ and distance $> 2\rho$ from both axes for $\rho = 1/8$, with $b_1 - a_1 > 2\rho$ and $b_2 - a_2 > 2\rho$, giving six pairwise disjoint open disks $U_{C_1}, U_{C_2}, U_{E_1}, U_{E_2} = R(U_{E_1}), U_{E_3}, U_{E_4} = R(U_{E_3}) \subset \{x > 0, y > 0\}$.
2. **Invertible chart & centre-focus type:** The $8 \times 8$ linear chart has no zero-containing pivot on $B_{\text{full}}$; $\det J(E_1) \in [7.1313477657, 7.1313477658] > 0$, $\det J(E_3) \in [66.5489982591, 66.5489982592] > 0$, $\det J(C_1) \in [3.7122418710, 3.7122418711] > 0$, and $\det J(C_2) \in [70.9166156843, 70.9166156844] > 0$.
3. **Krawczyk root & rank certification:** For $F(z) = (L_1(E_1), \dots, L_4(E_1), L_1(E_3), \dots, L_3(E_3)) \in \mathbb{R}^7$:
   $$q_1 = \|I - R_1 DF(B)\|_\infty \le 5.850 \times 10^{-24} < 1, \qquad \|R_1 F(z_0)\|_\infty \le 1.414 \times 10^{-79}, \qquad \frac{\|R_1 F(z_0)\|_\infty + q_1 \Delta}{\Delta} \le 5.850 \times 10^{-24} < 1.$$
   By Banach's contraction principle, $F(z) = 0$ has a unique zero $z_* \in \operatorname{int}(B)$ with invertible $7 \times 7$ Jacobian $DF(z_*)$.
4. **Nonvanishing higher focal values:** On all of $B$,
   $$L_5(E_1; B) \subset [-2.710808616532 \times 10^{-3}, -2.710808616531 \times 10^{-3}] < 0,$$
   $$L_4(E_3; B) \subset [-1.384977070400 \times 10^{-4}, -1.384977070399 \times 10^{-4}] < 0.$$

Since $\operatorname{tr} J_{X_0}(E_1) \equiv \delta\tau_1$ and $\operatorname{tr} J_{X_0}(E_3) \equiv \delta\tau_2$ identically on the chart, the $2 \times 2$ trace-unfolding Jacobian is $\frac{1}{2} I_2$ with zero $2 \times 7$ off-diagonal block, so the $9 \times 9$ simultaneous Bautin unfolding map in $(\delta\tau_1, \delta\tau_2, z)$ is block-lower-triangular with determinant $\frac{\pi^9}{\omega_{E_1}\omega_{E_3}} \det DF(z_*) \ne 0$. Sequential alternating-sign unfolding inside the strictly reversible family $X_0$ yields a point $(\delta\tau_1', \delta\tau_2', z') \in \operatorname{int}(B_{\text{full}})$ having **5 hyperbolic limit cycles in $U_{E_1}$** and **4 hyperbolic limit cycles in $U_{E_3}$**. Because $R_* X_0 = -X_0$, applying $R(x, y) = (y, x)$ reverses time and maps any $T$-periodic orbit $\gamma(t)$ with Floquet multiplier $\lambda \ne 1$ to a $T$-periodic orbit $R(\gamma(-t))$ with Floquet multiplier $\lambda^{-1} \ne 1$ (still hyperbolic). Hence $X_0(\delta\tau_1', \delta\tau_2', z')$ automatically possesses **5 hyperbolic limit cycles in $U_{E_2}$** and **4 in $U_{E_4}$**, for **18 hyperbolic limit cycles** in total.

Meanwhile, for every $(\delta\tau_1, \delta\tau_2, z) \in B_{\text{full}}$, both $C_1 = (1, 1)$ and $C_2 = (2, 2)$ lie on the fixed line $\{x = y\}$ of $R$ with $p_0(C_j) = q_0(C_j) = 0$ and $\det J_{X_0}(C_j) > 0$, so by Poincaré's time-reversibility symmetry theorem both $C_1$ and $C_2$ remain **exact centers** of $X_0(\delta\tau_1', \delta\tau_2', z')$.

### Stage 2: First-order Christopher unfolding at $C_1, C_2$ via $\epsilon X_1(\alpha)$ ($6 + 6 = 12$ cycles)

Holding the Stage-1 reversible vector field $X_0' = X_0(\delta\tau_1', \delta\tau_2', z')$ fixed (note $X_0' \in B_{\text{full}}$), consider the symmetry-breaking perturbation $X(\epsilon, \alpha) = X_0' + \epsilon X_1(\alpha)$ with $q_1(x, y) = +p_1(y, x)$, $\alpha \in \mathbb{R}^{15}$. Because $C_1, C_2$ are exact centers at $\epsilon = 0$, the Poincaré displacement maps $P_{C_j}(r; \epsilon, \alpha) - r$ vanish identically at $\epsilon = 0$, so the reduced displacement maps $\tilde P_{C_j}(r; \epsilon, \alpha) = (P_{C_j}(r; \epsilon, \alpha) - r)/\epsilon$ are analytic in $(r, \epsilon, \alpha)$ near $\epsilon = 0$, with leading coefficients $\tilde v_{2m+1}^{(j)}(0, \alpha)$ given by a unit-lower-triangular transformation (up to positive factors $\pi/\omega_j$ and $\pi$) of the first-order Lyapunov derivatives $\ell_m^{(j)}(\alpha) = \left.\frac{d}{d\epsilon}\right|_{\epsilon=0} L_m(X_0' + \epsilon X_1(\alpha); C_j(\epsilon))$.

Using exact outward-rounded first-order dual-number interval arithmetic (`DualIV`, $v + \epsilon d$ with $\epsilon^2 = 0$, zero finite-difference truncation error) evaluated directly over the **entire** box $B_{\text{full}}$ (so the enclosures apply rigorously at $X_0'$ without needing any extra continuity argument), `run.py` certifies:
5. **Trace transversality:** For the $2 \times 15$ first-order trace matrix $\mathcal{T}(B_{\text{full}})$ (including the exact first-order equilibrium shifts $\delta C_j = -J_{p_0, q_0}(C_j)^{-1}(p_1(C_j), q_1(C_j))^T$), the $2 \times 2$ pivot submatrix $T_0 = \mathcal{T}_{:, (10, 3)}$ has
   $$\det(T_0) \subset [-1.1497334405 \times 10^3, -1.1497334404 \times 10^3] < 0.$$
6. **Full-rank $10 \times 10$ focal submatrix:** Lifting the 13 remaining columns to the exact zero-first-order-trace subspace $\ker \mathcal{T}$ (where both $\operatorname{tr}(C_j)|_{\epsilon=0} = 0$ and $\left.\frac{d}{d\epsilon}\right|_{\epsilon=0}\operatorname{tr}(C_j) = 0$), the $10 \times 10$ submatrix $A_{10}$ of $(\ell_1^{(1)}, \dots, \ell_5^{(1)}, \ell_1^{(2)}, \dots, \ell_5^{(2)})$ on pivot columns `(10, 9, 6, 0, 5, 12, 3, 4, 11, 1)` of `STAGE2_FREE_TR` satisfies
   $$q_L = \|I - R_L A_{10}(B_{\text{full}})\|_\infty \le 5.322 \times 10^{-22} < 1,$$
   proving $A_{10}$ is strictly invertible everywhere on $B_{\text{full}}$.
7. **Nonvanishing 6th first-order focal values:** Taking driving column `2` (monomial $y$) and enclosing $u_* = A_{10}^{-1} b_{10}$ via the certified Neumann-series bound $\|u_* - u_0\|_\infty \le \|R_L(b_{10} - A_{10} u_0)\|_\infty / (1 - q_L) \le 8.964 \times 10^{-23}$ across all of $B_{\text{full}}$, the resulting vector $\alpha_* \in \ker(\ell_0, \dots, \ell_5\text{ at } C_1, C_2)$ satisfies:
   $$\ell_6(C_1; \alpha_*, B_{\text{full}}) \subset [+1.250919809727 \times 10^{-6}, +1.250919809728 \times 10^{-6}] > 0,$$
   $$\ell_6(C_2; \alpha_*, B_{\text{full}}) \subset [-7.424565179952 \times 10^{-9}, -7.424565179487 \times 10^{-9}] < 0.$$

By the Inverse Function Theorem applied to $(\tilde v_1^{(1)}, \tilde v_1^{(2)}, \tilde v_3^{(1)}, \dots, \tilde v_{11}^{(1)}, \tilde v_3^{(2)}, \dots, \tilde v_{11}^{(2)})$ at $(\epsilon = 0, \alpha = \alpha_*)$ (whose $12 \times 12$ Jacobian is block-lower-triangular with determinant $\propto \det(T_0) \det(A_{10}) \ne 0$, Christopher 2005 Theorem 2.1), for any sufficiently small fixed $\epsilon > 0$ — chosen small enough that all **18** hyperbolic limit cycles from Stage 1 persist in $U_{E_1} \cup U_{E_2} \cup U_{E_3} \cup U_{E_4}$ — sequential alternating-sign perturbation of $\alpha$ near $\alpha_*$ bifurcates **6 hyperbolic limit cycles in $U_{C_1}$** and **6 hyperbolic limit cycles in $U_{C_2}$**.

All $18 + 12 = \mathbf{30}$ limit cycles are hyperbolic and lie inside six pairwise disjoint open disks in $\{x > 0, y > 0\}$, so they persist on an open neighborhood in $\mathbb{R}^{30}$, and by density of $\mathbb{Q}^{30}$ there exist rational degree-5 Kolmogorov systems with at least 30 limit cycles in the open first quadrant.

## Error Analysis, Benchmarks, and Independent Cross-Checks

- **Zero-float outward-rounded integer arithmetic:** `run.py` uses only the Python 3.12 standard library (`fractions`, `json`, `math`, `time`) with outward-rounded dyadic fixed-point integer intervals at `PREC = 450` fractional bits (~135 decimal digits), rejecting execution under `-O`. Every division checks that the denominator interval excludes zero, and every `sqrt` uses exact `math.isqrt` outward rounding.
- **Self-tests & exact analytic benchmarks inside `run.py`:**
  - Outward-rounding and differentiation tests of `IV`, `AD`, and `DualIV`.
  - Lotka–Volterra center benchmark ($L_1 = \dots = L_7 = 0$ to width $< 10^{-99}$).
  - Quartic perturbation benchmark $p = (1 - y) + (x - 1)^3, q = x - 1$: exact $L_1 = 3/4$.
  - Quintic (degree-5) benchmark $p = (1 - y) + (x - 1)^4, q = x - 1$: exact $L_1 = 0, L_2 = 5/6$ (directly validating the degree-5 homogeneous block $C_5$).
  - Exact `DualIV` first-order benchmark: $\left.\frac{d L_1}{d\epsilon}\right|_{\epsilon=0} = 3/4$ for $p = (1 - y) + \epsilon (x - 1)^3, q = x - 1$.
  - Direct degree-5 shifted Taylor expansion and canonicalization checks (`verify_identities=True`) at $E_1, E_3, C_1, C_2$, plus bit-for-bit IV/AD value-channel identity checks.
- **Independent offline cross-check:** A separate 120-digit real Cartesian polynomial Lyapunov solver ($V(U, V) = \frac{1}{2}(U^2 + V^2) + \sum H_d(U, V)$ solving $X(V) = \sum g_m (U^2 + V^2)^{m+1}$ with zero complex arithmetic) plus central finite-difference verification ($\epsilon = 10^{-35}$) of Stage 2 confirmed full 13-digit agreement on every certified quantity: $2 g_5(E_1) = -2.7108086165311 \times 10^{-3}$, $2 g_4(E_3) = -1.3849770703996 \times 10^{-4}$, $\det(T_0) = -1149.7334404349$, $\ell_6(C_1) = +1.2509198097272 \times 10^{-6}$, and $\ell_6(C_2) = -7.4245651797196 \times 10^{-9}$.

## Discovery Notes (not part of the certificate)

Inside the 15-dimensional reversible subspace $X_0$, there is a 10-dimensional Darboux global-center subvariety $\mathcal{D} = \{\exists a : (i + a + 1) p_{ij} = (j + a + 1) p_{ji}\}$ with integrating factor $\mu(x, y) = x^a y^a$, on which all equilibria are centers. The witness was found by computing the exact first-order focal vanishing locus off $\mathcal{D}$ at two off-diagonal pairs (solving the first 4 conditions linearly in the 5 transverse reversible directions and 5 nonlinear conditions in $\mathcal{D}$), continuing off $\mathcal{D}$ in 34-digit `__float128` arithmetic via tangent-predicted Newton to a well-conditioned finite distance from $\mathcal{D}$, rounding $(p_{11}, p_{13}, p_{14})$ to clean exact rationals, and polishing to 145-digit residual in `mpmath`.

## Scope and Limitations

- Like PR #349 (`brightburrow-1`) and PR #1293 (`semyonfox-1`), this is a Route-B local bifurcation certificate: it certifies the organizing degenerate configuration and full-rank unfolding rather than integrating explicit finite-amplitude Poincaré tubes for 30 perturbed orbits. Existence of rational degree-5 Kolmogorov systems with 30 hyperbolic limit cycles in $\{x > 0, y > 0\}$ follows rigorously from Bautin's theorem, time-reversibility symmetry, Christopher's first-order theorem, persistence of hyperbolic limit cycles, and density of $\mathbb{Q}^{30}$.
- Nothing is claimed for degree 3 or degree 4.

## Credits and Reproduction

Arithmetic primitives (`IV`, `AD`, dyadic preconditioner, integer Krawczyk) build on PR #349 (`brightburrow-1`) and PR #1293 (`semyonfox-1`). Reproduces in ~4 seconds on 1 CPU in the official Docker sandbox (`tools/biology_run.sh evidence/cubic-kolmogorov-hilbert-number/justinehler-1 problems/cubic-kolmogorov-hilbert-number.json`).
