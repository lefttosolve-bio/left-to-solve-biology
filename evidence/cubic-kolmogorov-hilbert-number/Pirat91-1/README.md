# 31 certified limit cycles for planar quintic (degree 5) Kolmogorov systems ($H_K(5) \ge 31$)

Problem: https://lefttosolve.com/biology/p/cubic-kolmogorov-hilbert-number

## Result

`run.py` certifies a Route-B local bifurcation lower bound of **$H_K(5) \ge 31$** (`claim.json`: `{"interval": ["31", "31"]}`) for planar degree-5 Kolmogorov systems
$$\dot x = x\,p(x, y), \qquad \dot y = y\,q(x, y), \qquad \deg p, \deg q \le 4,$$
in the open first quadrant $\{x > 0, y > 0\}$.

- Beats the published record $H_K(5) \ge 28$ (Gasull & Santana 2025, arXiv:2510.11705v2) by **+3 limit cycles**.
- Strictly improves on the leading open degree-5 PR `#1310` (`justinehler-1`, $H_K(5) \ge 30$) by **+1 full limit cycle**, reaching the **exact sharp first-order Lie-symmetry ceiling of 13 Stage-2 cycles** ($18 + 13 = 31$), while using a fresh, much better-conditioned reversible witness located ~700× farther from the Darboux global-center variety $\mathcal{D}$ ($\mathrm{dist}_{\mathcal{D}} \approx 0.0328$ vs. $4.6 \times 10^{-5}$ in `#1310`, with $|L_5(E_1)| \approx 0.7535$ and $|L_4(E_3)| \approx 0.1045$).

## Mathematical Theorem and Proof Structure

The reflection $R(x, y) = (y, x)$ splits the 30-dimensional space of degree-5 Kolmogorov systems into two 15-dimensional subspaces:
- **Time-reversible subspace $X_0$:** $q_0(x, y) = -p_0(y, x)$, satisfying $R_* X_0 = -X_0$. Any elliptic equilibrium on the diagonal $y = x$ is automatically an exact reversible center by Poincaré's symmetry theorem, and reflection maps any hyperbolic limit cycle around an off-diagonal focus $E$ to a distinct mirror hyperbolic limit cycle around $R(E)$.
- **$\mathbb{Z}_2$-symmetric subspace $X_1$:** $q_1(x, y) = +p_1(y, x)$, satisfying $R_* X_1 = +X_1$. Because the infinitesimal scaling $S = (x, -y)$ generating $(x, y) \mapsto (e^\epsilon x, e^{-\epsilon} y)$ is $R$-antisymmetric, the Lie bracket $[S, X_0] \in X_1$ always spans a 1-dimensional universal kernel of all first-order Lyapunov constants at every equilibrium. Hence the maximum possible first-order rank in $X_1$ is $15 - 1 = 14$, giving a sharp first-order Christopher ceiling of **13** simultaneous Stage-2 limit cycles.

### Stage 1: Reversible Bi-Pair Weak Foci inside $X_0$ (18 hyperbolic limit cycles)

Fix the two diagonal equilibria $C_1 = (1, 1)$ and $C_2 = (c_2, c_2)$ with exact rational $c_2 = 2369/1250 = 1.8952$, and four exact rational quartic coefficients:
$$p_{10} = 1, \quad p_{11} = \frac{13697}{100000}, \quad p_{13} = \frac{36403}{100000}, \quad p_{14} = \frac{311607}{100000}.$$
For $z = (a_1, b_1, a_2, b_2, p_8, p_9, p_{12}) \in \mathbb{R}^7$ and trace unfoldings $(\delta\tau_1, \delta\tau_2) \in \mathbb{R}^2$, an $8 \times 8$ linear chart solves $p_0[0..7]$ so that $p_0(1,1) = p_0(c_2, c_2) = p_0(E_1) = p_0(R(E_1)) = p_0(E_3) = p_0(R(E_3)) = 0$, $\operatorname{tr} J(E_1) = \delta\tau_1$, and $\operatorname{tr} J(E_3) = \delta\tau_2$ identically, where $E_1 = (a_1, b_1)$, $E_2 = (b_1, a_1)$, $E_3 = (a_2, b_2)$, $E_4 = (b_2, a_2)$.

On the closed box $B = z_0 + [-\Delta, \Delta]^7$ ($\Delta = 10^{-50}$) around the 95-digit rational centre $z_0$ and $B_{\text{full}} = [-\Delta, \Delta]^2 \times B \subset \mathbb{R}^9$, `run.py` certifies in exact outward-rounded 550-bit dyadic integer interval arithmetic:
1. **Disjoint open disks in $\{x > 0, y > 0\}$:** All six equilibria $C_1, C_2, E_1, E_2, E_3, E_4$ lie in $\{x > 0, y > 0\}$ at distance $> 2\rho$ ($\rho = 1/8$) from both axes and from each other, with $b_1 - a_1 > 2\rho$ and $b_2 - a_2 > 2\rho$, yielding six pairwise disjoint open disks inside $\{x > 0, y > 0\}$ with $U_{E_2} = R(U_{E_1})$ and $U_{E_4} = R(U_{E_3})$.
2. **Chart invertibility & center-focus conditions:** The $8 \times 8$ linear chart pivots exclude zero across all of $B_{\text{full}}$; $\det J(E_1) \in [6.3814521799, 6.3814521800] > 0$, $\det J(E_3) \in [30.0526013602, 30.0526013603] > 0$, $\det J(C_1) \in [2.6852653503, 2.6852653504] > 0$, and $\det J(C_2) \in [7.3538959551, 7.3538959552] > 0$ on $B_{\text{full}}$.
3. **Krawczyk contraction on $B$ ($\delta\tau_1 = \delta\tau_2 = 0$):** For $F(z) = (L_1..L_4(E_1), L_1..L_3(E_3))$ with exact forward-AD interval Jacobian $DF(B)$ (value channel verified bit-for-bit against plain `IV`),
   $$q_1 = \|I - R_1 DF(B)\|_\infty \le 1.760 \times 10^{-29} < 1, \quad \|R_1 F(z_0)\|_\infty \le 1.473 \times 10^{-94},$$
   $$\frac{\|R_1 F(z_0)\|_\infty + q_1 \Delta}{\Delta} \le 1.760 \times 10^{-29} < 1.$$
   Hence $F$ has a unique zero $z_* \in \operatorname{int}(B)$ with invertible Jacobian $DF(z_*)$.
4. **Strict leading focal signs:**
   $$L_5(E_1; B) \subset [-7.534637892917 \times 10^{-1}, -7.534637892916 \times 10^{-1}] < 0,$$
   $$L_4(E_3; B) \subset [-1.045302241463 \times 10^{-1}, -1.045302241462 \times 10^{-1}] < 0.$$

Combined with the exact $2 \times 2$ identity trace block $\partial(\operatorname{tr} E_1, \operatorname{tr} E_3)/\partial(\delta\tau_1, \delta\tau_2) = I_2$, the $9 \times 9$ unfolding map $\Phi(\delta\tau_1, \delta\tau_2, z) = (\delta\tau_1, \delta\tau_2, F(z))$ is a local diffeomorphism near $(0, 0, z_*) \in \Omega := \operatorname{int}(B_{\text{full}})$. By Bautin's theorem (sequential alternating-sign unfolding at $E_1$ and $E_3$), persistence of hyperbolic limit cycles, and exact time-reversibility $R_* X_0 = -X_0$, there exists a **non-empty open subset** $W_{\text{Bautin}} \subset \Omega$ such that every $w \in W_{\text{Bautin}}$ gives a strictly reversible system $X_0(w)$ having $5 + 5 + 4 + 4 = \mathbf{18}$ hyperbolic limit cycles in $U_{E_1} \cup U_{E_2} \cup U_{E_3} \cup U_{E_4}$, while $C_1$ and $C_2$ remain exact reversible centers.

### Stage 2: Full-Rank Lie-Ceiling Christopher Unfolding at $C_1, C_2$ (13 hyperbolic limit cycles)

On the codimension-2 locus $\delta\tau_1 = \delta\tau_2 = 0$, an algebraic syzygy drops the first-order Stage-2 rank in $X_1$ from 14 to 13 (limiting `#1310` to $6 + 6 = 12$ Stage-2 cycles). However, Stage 1 already unfolds into the non-empty open set $W_{\text{Bautin}} \subset \Omega = \operatorname{int}(B_{\text{full}})$ where $\delta\tau_1, \delta\tau_2 \ne 0$ break this syzygy and restore full Lie-ceiling rank 14 (giving $7 + 6 = \mathbf{13}$ Stage-2 cycles).

Using exact outward-rounded first-order dual-number intervals `DualIV` ($v + \epsilon d$, $\epsilon^2 = 0$), `run.py` certifies:
5. **Global real-analyticity and full rank 13 on all of $B_{\text{full}}$:** Across the entire closed convex box $B_{\text{full}}$:
   - The $2 \times 2$ first-order trace pivot block $T_0$ (columns 3, 10) satisfies $\det T_0(B_{\text{full}}) \subset [+1.0227891634 \times 10^3, +1.0227891635 \times 10^3] > 0$.
   - On the 13-dimensional zero-first-order-trace subspace, the $11 \times 11$ first-order focal pivot matrix $A_{11}(B_{\text{full}})$ for $(\ell_1..\ell_6(C_1), \ell_1..\ell_5(C_2))$ satisfies
     $$q_L(B_{\text{full}}) = \|I - R_{11} A_{11}(B_{\text{full}})\|_\infty \le 6.571 \times 10^{-17} < 1.$$
   Because every denominator ($8 \times 8$ chart pivots, $\det J(C_j) > 0$, $a_{01}(C_j) \ne 0$, $\det T_0 \ne 0$, $\det A_{11} \ne 0$) is strictly nonvanishing on $B_{\text{full}}$, the unique driving vector $\alpha_*(w) \in \ker(\ell_0..\ell_6(C_1), \ell_0..\ell_5(C_2))$ (with driving monomial 13 coefficient $= 1$ and monomial 14 coefficient $= 0$) and the two next first-order focal values
   $$g_1(w) := \ell_7(C_1; \alpha_*(w), w), \qquad g_2(w) := \ell_6(C_2; \alpha_*(w), w)$$
   are **real-analytic functions** on the convex (hence connected) open set $\Omega = \operatorname{int}(B_{\text{full}})$.
6. **Nonvanishing at an explicit rational interior witness $w_1 \in \Omega$:** At $w_1 = (5 \times 10^{-51}, -5 \times 10^{-51}, z_0) \in \operatorname{int}(B_{\text{full}})$ (with $p_0(w_1) \subset p_0(B_{\text{full}})$ explicitly verified), exact point `DualIV` + certified Neumann-series enclosure ($q_L(w_1) \le 1.049 \times 10^{-111}$, Neumann radius $\le 3.304 \times 10^{-112}$) certifies:
   $$g_1(w_1) \in [+2.364555504995 \times 10^{-50}, +2.364555504996 \times 10^{-50}] > 0,$$
   $$g_2(w_1) \in [+7.873719061573 \times 10^{-49}, +7.873719061574 \times 10^{-49}] > 0.$$
7. **Identity Theorem & Christopher unfolding:** Since $g_1(w) g_2(w)$ is real-analytic on the connected open set $\Omega$ and strictly nonzero at $w_1 \in \Omega$, its zero set $\{w \in \Omega : g_1(w) g_2(w) = 0\}$ is closed with empty interior. Therefore the non-empty open Stage-1 Bautin set $W_{\text{Bautin}} \subset \Omega$ contains a point $w'$ where $X_0(w')$ has 18 hyperbolic limit cycles in $U_{E_1} \cup \dots \cup U_{E_4}$, exact reversible centers at $C_1, C_2$, $\det T_0(w') \ne 0$, $\det A_{11}(w') \ne 0$, $g_1(w') \ne 0$, and $g_2(w') \ne 0$.
   By Christopher's first-order theorem (2005, Thm. 2.1; IFT on the 13-component reduced displacement map $\Psi(\epsilon, \beta) = (\tilde v_1^{(1)}, \tilde v_1^{(2)}, \tilde v_3^{(1)}, \dots, \tilde v_{13}^{(1)}, \tilde v_3^{(2)}, \dots, \tilde v_{11}^{(2)})$ whose $13 \times 13$ Jacobian at $\epsilon = 0$ is block-lower-triangular with determinant $\propto \det T_0(w') \det A_{11}(w') \ne 0$), for sufficiently small fixed $\epsilon > 0$ (preserving all 18 Stage-1 hyperbolic cycles), sequential alternating-sign perturbation of $\beta$ near $\alpha_*(w')$ bifurcates **7 hyperbolic limit cycles in $U_{C_1}$** and **6 hyperbolic limit cycles in $U_{C_2}$**.

All $18 + 13 = \mathbf{31}$ limit cycles are hyperbolic and lie in six pairwise disjoint open disks inside $\{x > 0, y > 0\}$, so they persist on an open neighborhood in $\mathbb{R}^{30}$ and by density of $\mathbb{Q}^{30}$ yield explicit rational degree-5 Kolmogorov systems with at least 31 limit cycles in $\{x > 0, y > 0\}$.

## Error Analysis, Self-Tests, and Independent Cross-Checks

- **Zero-float outward-rounded integer arithmetic:** `run.py` uses only the Python 3.12 standard library (`fractions`, `json`, `math`, `time`) with outward-rounded dyadic fixed-point integer intervals at `PREC = 550` fractional bits (~165 decimal digits), rejecting execution under `-O`. Every division checks that the denominator interval excludes zero; every `sqrt` uses exact `math.isqrt` outward rounding.
- **Built-in self-tests & analytic benchmarks inside `run.py`:**
  - Outward-rounding and differentiation tests of `IV`, `AD`, and `DualIV`.
  - Lotka–Volterra center benchmark ($L_1 = \dots = L_7 = 0$ to width $< 10^{-126}$).
  - Quartic perturbation benchmark $p = (1-y) + (x-1)^3, q = x-1$: exact $L_1 = 3/4$.
  - Quintic (degree-5) benchmark $p = (1-y) + (x-1)^4, q = x-1$: exact $L_1 = 0, L_2 = 5/6$.
  - Exact `DualIV` first-order benchmark: $\left.\frac{dL_1}{d\epsilon}\right|_{\epsilon=0} = 3/4$.
  - Direct degree-5 shifted Taylor expansion and canonicalization identity checks (`verify_identities=True`) at $E_1, E_3, C_1, C_2$, plus bit-for-bit IV/AD value-channel identity checks.
- **Independent offline cross-check:** A separate 140-digit real Cartesian polynomial Lyapunov solver ($H = \frac{1}{2}(U^2 + V^2) + \sum H_n$ solving $X(H) = \sum g_m (U^2 + V^2)^{m+1}$ with zero complex arithmetic) plus central finite differences ($\epsilon = 10^{-65}$, Newton-tracked shifted equilibria) independently confirmed 13+ significant digits on every certified quantity:
  - $L_5(E_1) = -0.753463789291668$, $L_4(E_3) = -0.1045302241462413$
  - $\det T_0(w_1) = +1022.7891634098$
  - $\ell_7(C_1; w_1) = +2.3645555049959 \times 10^{-50}$, $\ell_6(C_2; w_1) = +7.8737190615732 \times 10^{-49}$.

## Runtime and Reproduction

Runs in **~9 seconds** on 1 CPU with zero external dependencies and minimal memory. Verified with `BIOLOGY_SANDBOX=unshare tools/oma.sh check cubic-kolmogorov-hilbert-number` (format check + offline sandboxed re-run + exact rational claim comparison).

## Credits and References

- Builds on PR `#1310` (`justinehler-1`, $H_K(5) \ge 30$), PR `#349` (`brightburrow-1`), and PR `#1293` (`semyonfox-1`) for the outward-rounded dyadic `IV`/`AD`/`DualIV` arithmetic, focal value recursion, and two-stage reversible + Christopher architecture.
- Literature: Gasull & Santana (arXiv:2510.11705v2, 2025) for $H_K(5) \ge 28$; Carvalho, da Cruz & Gouveia (arXiv:2304.05111, 2023); Christopher, *Estimating limit cycle bifurcations from centers*, Trends in Mathematics (2005), Theorem 2.1.
