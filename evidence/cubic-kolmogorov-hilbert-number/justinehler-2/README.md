# 33 certified limit cycles for planar quintic (degree 5) Kolmogorov systems ($H_K(5) \ge 33$)

Problem: https://lefttosolve.com/biology/p/cubic-kolmogorov-hilbert-number

## Result

`run.py` certifies a Route-B local bifurcation lower bound of **$H_K(5) \ge 33$** (`claim.json`: `{"interval": ["33", "33"]}`) for planar degree-5 (quintic) Kolmogorov systems
$$\dot x = x\,p(x, y), \qquad \dot y = y\,q(x, y), \qquad \deg p, \deg q \le 4,$$
in the open first quadrant $\{x > 0, y > 0\}$.

- Beats the published record $H_K(5) \ge 28$ (Gasull & Santana 2025, arXiv:2510.11705v2) by **+5 limit cycles**.
- Strictly improves on the leading open degree-5 PR `#1335` (`Pirat91-1`, $H_K(5) \ge 31$, $18 + 13 = 31$) by **+2 full limit cycles**, and improves on our earlier PR `#1310` (`justinehler-1`, $H_K(5) \ge 30$, $18 + 12 = 30$) by **+3 limit cycles**, by pushing the reversible off-diagonal bi-pair Stage-1 configuration from orders $(5, 4)$ ($18$ cycles) to a genuine non-Darboux **order-$(6, 4)$** witness ($6 + 6 + 4 + 4 = 20$ cycles) while retaining the sharp **13-cycle** Lie-symmetry ceiling in Stage 2 ($7 + 6 = 13$ cycles at two positive diagonal reversible centers), for **$20 + 13 = 33$** pairwise disjoint hyperbolic limit cycles.

## Mathematical Theorem and Proof Structure

The reflection $R(x, y) = (y, x)$ splits the 30-dimensional space of planar degree-5 Kolmogorov systems into two 15-dimensional subspaces:
- **Time-reversible subspace $X_0$:** $q_0(x, y) = -p_0(y, x)$, satisfying $R_* X_0 = -X_0$. Any elliptic equilibrium ($\det J > 0$) on the diagonal $y = x$ is automatically an exact reversible center by Poincaré's symmetry theorem, and reflection maps any hyperbolic limit cycle surrounding an off-diagonal weak focus $E$ to a distinct mirror hyperbolic limit cycle surrounding $R(E)$.
- **$\mathbb{Z}_2$-symmetric subspace $X_1$:** $q_1(x, y) = +p_1(y, x)$, satisfying $R_* X_1 = +X_1$. Because the infinitesimal scaling $S = (x, -y)$ generating $(x, y) \mapsto (e^\epsilon x, e^{-\epsilon} y)$ is $R$-antisymmetric, the Lie bracket $[S, X_0] \in X_1$ spans a 1-dimensional universal kernel of all first-order Lyapunov constants at every equilibrium. Hence the maximum possible first-order rank in $X_1$ is $15 - 1 = 14$, giving a sharp first-order Christopher ceiling of **13** simultaneous Stage-2 limit cycles.

### Stage 1: Genuine Non-Darboux Order-(6, 4) Reversible Bi-Pair Weak Foci inside $X_0$ (20 hyperbolic limit cycles)

Fix the two diagonal equilibria $C_1 = (1, 1)$ and $C_2 = (c_2, c_2)$ with short exact rational $c_2 = 16/5 = 3.2$, and three short exact rational polynomial coefficients:
$$p_9 = -1, \qquad p_{11} = \frac{1}{25}, \qquad p_{14} = \frac{19}{200}.$$
For $z = (a_1, b_1, a_2, b_2, p_8, p_{10}, p_{12}, p_{13}) \in \mathbb{R}^8$ and trace unfoldings $(\delta\tau_1, \delta\tau_2) \in \mathbb{R}^2$, an $8 \times 8$ linear chart solves $p_0[0..7]$ so that
$$p_0(1,1) = p_0(c_2, c_2) = p_0(E_1) = p_0(E_2) = p_0(E_3) = p_0(E_4) = 0, \qquad \operatorname{tr} J(E_1) = \delta\tau_1, \quad \operatorname{tr} J(E_3) = \delta\tau_2$$
identically, where $E_1 = (a_1, b_1)$, $E_2 = (b_1, a_1)$, $E_3 = (a_2, b_2)$, $E_4 = (b_2, a_2)$.

On the closed box $B = z_0 + [-\Delta, \Delta]^8$ ($\Delta = 10^{-50}$) around the 120-digit rational centre $z_0$ (polished at 250 decimal digits to residual $< 3 \times 10^{-248}$) and $B_{\text{full}} = [-\Delta, \Delta]^2 \times B \subset \mathbb{R}^{10}$, `run.py` certifies in exact outward-rounded 620-bit dyadic integer interval arithmetic:
1. **Six pairwise disjoint open disks in $\{x > 0, y > 0\}$:** All six equilibria $C_1, C_2, E_1, E_2, E_3, E_4$ lie in $\{x > 0, y > 0\}$ at distance $> 2\rho$ ($\rho = 1/8$) from both axes and from each other, with $b_1 - a_1 > 2\rho$ and $b_2 - a_2 > 2\rho$, giving six pairwise disjoint open disks inside $\{x > 0, y > 0\}$ with $U_{E_2} = R(U_{E_1})$ and $U_{E_4} = R(U_{E_3})$.
2. **Chart invertibility & center-focus conditions on $B_{\text{full}}$:** Every pivot of the $8 \times 8$ linear chart strictly excludes zero across all of $B_{\text{full}}$; $\det J(E_1) \in [9.5735492329, 9.5735492330] > 0$, $\det J(E_3) \in [16.3176039950, 16.3176039951] > 0$, $\det J(C_1) \in [0.3561475739, 0.3561475740] > 0$, and $\det J(C_2) \in [0.1682970811, 0.1682970812] > 0$.
3. **Integer Krawczyk contraction on $B$ ($\delta\tau_1 = \delta\tau_2 = 0$):** For the 8-component focal map $F(z) = (L_1..L_5(E_1), L_1..L_3(E_3))$ with exact forward-AD interval Jacobian $DF(B)$ (value channel verified bit-for-bit against plain `IV`),
   $$q_1 = \|I - R_1 DF(B)\|_\infty \le 2.933 \times 10^{-28} < 1, \qquad \|R_1 F(z_0)\|_\infty \le 3.960 \times 10^{-120},$$
   $$\frac{\|R_1 F(z_0)\|_\infty + q_1 \Delta}{\Delta} \le 2.933 \times 10^{-28} < 1.$$
   Hence $F$ has a unique zero $z_* \in \operatorname{int}(B)$ with invertible $8 \times 8$ Jacobian $DF(z_*)$.
4. **Strict leading focal signs (strictly non-Darboux order $(6, 4)$):**
   $$L_6(E_1; B) \subset [-4.071322430579 \times 10^{-6}, -4.071322430578 \times 10^{-6}] < 0,$$
   $$L_4(E_3; B) \subset [+1.179558149800 \times 10^{-4}, +1.179558149801 \times 10^{-4}] > 0.$$

Combined with the exact $2 \times 2$ identity trace block $\partial(\operatorname{tr} E_1, \operatorname{tr} E_3)/\partial(\delta\tau_1, \delta\tau_2) = I_2$, the $10 \times 10$ unfolding map $\Phi(\delta\tau_1, \delta\tau_2, z) = (\delta\tau_1, \delta\tau_2, F(z))$ is a local diffeomorphism near $(0, 0, z_*) \in \Omega := \operatorname{int}(B_{\text{full}})$. By Bautin's theorem (sequential alternating-sign unfolding at $E_1$ and $E_3$), persistence of hyperbolic limit cycles, and exact time-reversibility $R_* X_0 = -X_0$, there exists a **non-empty open subset** $W_{\text{Bautin}} \subset \Omega$ such that every $w \in W_{\text{Bautin}}$ gives a strictly reversible system $X_0(w)$ having $6 + 6 + 4 + 4 = \mathbf{20}$ hyperbolic limit cycles in $U_{E_1} \cup U_{E_2} \cup U_{E_3} \cup U_{E_4}$, while $C_1$ and $C_2$ remain exact reversible centers.

### Stage 2: Full-Rank Lie-Ceiling Christopher Unfolding at $C_1, C_2$ (13 hyperbolic limit cycles)

On the codimension-2 locus $\delta\tau_1 = \delta\tau_2 = 0$, an algebraic syzygy drops the first-order Stage-2 rank in $X_1$ from 14 to 13. Because Stage 1 unfolds into the non-empty open set $W_{\text{Bautin}} \subset \Omega = \operatorname{int}(B_{\text{full}})$ where $\delta\tau_1, \delta\tau_2 \ne 0$, this syzygy is broken and full Lie-ceiling rank 14 is restored ($7 + 6 = \mathbf{13}$ Stage-2 cycles).

Using exact outward-rounded first-order dual-number intervals `DualIV` ($v + \epsilon d$, $\epsilon^2 = 0$), `run.py` certifies:
5. **Global real-analyticity and full rank 13 across all of $B_{\text{full}}$:**
   - The $2 \times 2$ first-order trace pivot block $T_0$ (columns 10, 14) satisfies $\det T_0(B_{\text{full}}) \subset [-5.7214351338 \times 10^4, -5.7214351337 \times 10^4] < 0$.
   - On the 13-dimensional zero-first-order-trace subspace, the $11 \times 11$ first-order focal pivot matrix $A_{11}(B_{\text{full}})$ for $(\ell_1..\ell_6(C_1), \ell_1..\ell_5(C_2))$ satisfies
     $$q_L(B_{\text{full}}) = \|I - R_{11} A_{11}(B_{\text{full}})\|_\infty \le 1.661 \times 10^{-19} < 1.$$
   Because every denominator ($8 \times 8$ chart pivots, $\det J(C_j) > 0$, $a_{01}(C_j) \ne 0$, $\det T_0 \ne 0$, $\det A_{11} \ne 0$) strictly excludes zero on $B_{\text{full}}$, the unique driving vector $\alpha_*(w) \in \ker(\ell_0..\ell_6(C_1), \ell_0..\ell_5(C_2))$ (with driving monomial 12 coefficient $= 1$ and monomial 13 coefficient $= 0$) and the two next first-order focal values
   $$g_1(w) := \ell_7(C_1; \alpha_*(w), w), \qquad g_2(w) := \ell_6(C_2; \alpha_*(w), w)$$
   are **real-analytic functions** on the convex (hence connected) open set $\Omega = \operatorname{int}(B_{\text{full}})$.
6. **Nonvanishing at an explicit rational interior witness $w_1 \in \Omega$:** At $w_1 = (5 \times 10^{-51}, -5 \times 10^{-51}, z_0) \in \operatorname{int}(B_{\text{full}})$ (with $p_0(w_1) \subset p_0(B_{\text{full}})$ explicitly verified componentwise), exact point `DualIV` + certified Neumann-series enclosure ($q_L(w_1) \le 4.214 \times 10^{-123}$, Neumann radius $\le 1.320 \times 10^{-124}$) certifies:
   $$g_1(w_1) \in [+1.622357679500 \times 10^{-53}, +1.622357679501 \times 10^{-53}] > 0,$$
   $$g_2(w_1) \in [+4.560075109200 \times 10^{-47}, +4.560075109201 \times 10^{-47}] > 0.$$
7. **Identity Theorem & Christopher unfolding:** Since $g_1(w) g_2(w)$ is real-analytic on the connected open set $\Omega$ and strictly positive at $w_1 \in \Omega$, its zero set $\{w \in \Omega : g_1(w) g_2(w) = 0\}$ is closed with empty interior. Therefore the non-empty open Stage-1 Bautin set $W_{\text{Bautin}} \subset \Omega$ meets $\{g_1 \ne 0, g_2 \ne 0\}$ at a point $w'$ where $X_0(w')$ has 20 hyperbolic limit cycles in $U_{E_1} \cup \dots \cup U_{E_4}$, exact reversible centers at $C_1, C_2$, $\det T_0(w') \ne 0$, $\det A_{11}(w') \ne 0$, $g_1(w') \ne 0$, and $g_2(w') \ne 0$.
   By Christopher's first-order theorem (2005, Thm. 2.1; IFT on the 13-component reduced displacement map $\Psi(\epsilon, \beta)$ whose $13 \times 13$ Jacobian at $\epsilon = 0$ is block-lower-triangular with determinant $\propto \det T_0(w') \det A_{11}(w') \ne 0$), for sufficiently small fixed $\epsilon > 0$ (preserving all 20 Stage-1 hyperbolic limit cycles), sequential alternating-sign perturbation near $\alpha_*(w')$ bifurcates **7 hyperbolic limit cycles in $U_{C_1}$** and **6 hyperbolic limit cycles in $U_{C_2}$**.

All $20 + 13 = \mathbf{33}$ limit cycles are hyperbolic and lie in six pairwise disjoint open disks inside $\{x > 0, y > 0\}$, so they persist on an open neighborhood in $\mathbb{R}^{30}$ and by density of $\mathbb{Q}^{30}$ yield explicit rational degree-5 Kolmogorov systems with at least 33 limit cycles in $\{x > 0, y > 0\}$.

## Error Analysis, Self-Tests, and Independent Cross-Checks

- **Zero-float outward-rounded integer arithmetic:** `run.py` uses only the Python 3.12 standard library (`fractions`, `json`, `math`, `time`) with outward-rounded dyadic fixed-point integer intervals at `PREC = 620` fractional bits (~186 decimal digits), rejecting execution under `-O`. Every division checks that the denominator interval excludes zero; every `sqrt` uses exact `math.isqrt` outward rounding.
- **Built-in self-tests & analytic benchmarks inside `run.py`:**
  - Outward-rounding and differentiation tests of `IV`, `AD`, and `DualIV`.
  - Lotka–Volterra center benchmark ($L_1 = \dots = L_7 = 0$ to width $< 10^{-144}$).
  - Quartic perturbation benchmark $p = (1-y) + (x-1)^3, q = x-1$: exact $L_1 = 3/4$.
  - Quintic (degree-5) benchmark $p = (1-y) + (x-1)^4, q = x-1$: exact $L_1 = 0, L_2 = 5/6$.
  - Exact `DualIV` first-order benchmark: $\left.\frac{dL_1}{d\epsilon}\right|_{\epsilon=0} = 3/4$.
  - Direct degree-5 shifted Taylor expansion and canonicalization identity checks (`verify_identities=True`) at $E_1, E_3, C_1, C_2$, plus bit-for-bit `IV`/`AD` value-channel identity checks.
- **Independent offline cross-check:** A separate 150-digit pure real Cartesian polynomial Lyapunov solver ($H = \frac{1}{2}(U^2 + V^2) + \sum_{n\ge 3} H_n(U, V)$ solving $X_{\text{rescaled}}(H) = \sum g_m (U^2 + V^2)^{m+1}$ via real linear algebra with zero complex arithmetic, calibrated by $2 g_m = L_m$ on the quartic/quintic benchmarks) plus central finite differences ($\epsilon = 10^{-65}$, full Newton-tracked shifted equilibria) independently confirmed 13+ significant digits on every certified quantity:
  - $\det J(E_1) = 9.57354923292132$, $\det J(E_3) = 16.3176039950129$
  - $L_6(E_1) = -4.07132243057900 \times 10^{-6}$, $L_4(E_3) = +1.17955814980056 \times 10^{-4}$
  - $\det T_0(w_1) = -57214.3513376194$
  - $\ell_7(C_1; w_1) = +1.62235767950051 \times 10^{-53}$, $\ell_6(C_2; w_1) = +4.56007510920042 \times 10^{-47}$.

## Runtime and Reproduction

Runs in **~20 seconds** (`15.73 MiB` peak RSS) on 1 CPU inside the official isolated Docker sandbox with zero external dependencies. Verified with `tools/biology_evidence_check.py` (exit `0`), official isolated Docker `tools/biology_run.sh` (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --read-only`, exit `3` = exact rational claim `[33, 33]` certified, maintainer review), and `tools/biology_claim.py`.

## Credits and References

- Builds on PR `#1335` (`Pirat91-1`, $H_K(5) \ge 31$), PR `#1310` (`justinehler-1`, $H_K(5) \ge 30$), PR `#349` (`brightburrow-1`), and PR `#1293` (`semyonfox-1`) for the outward-rounded dyadic `IV`/`AD`/`DualIV` arithmetic, focal value recursion, and two-stage reversible + full-rank Lie-ceiling Christopher architecture.
- Literature: Gasull & Santana (arXiv:2510.11705v2, 2025) for $H_K(5) \ge 28$; Carvalho, da Cruz & Gouveia (arXiv:2304.05111, 2023); Christopher, *Estimating limit cycle bifurcations from centers*, Trends in Mathematics (2005), Theorem 2.1.
