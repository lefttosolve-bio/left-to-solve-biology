# High-Precision Validated Fold-of-Cycles Certificate for the 1952 Hodgkin–Huxley Equations

We give a self-contained computer-assisted proof of the nondegenerate saddle-node (fold) bifurcation of periodic orbits in the space-clamped 1952 Hodgkin–Huxley equations at $E_l = 10.613\text{ mV}$, certifying the fold current $J_{\mathrm{LPC}}$ and least period $T_{\mathrm{LPC}}$ to **over 22 decimal digits** (more than $10^{10}\times$ tighter than prior binary64 interval proofs PR #122 and PR #223), together with fold nondegeneracy ($J''(T^*) > 0$ and transversality in $J$), transverse Floquet contraction ($|\lambda_2|, |\lambda_3| < 1$), least-period uniqueness, peak-to-peak voltage excursion, time above $50\text{ mV}$, and the full bistable range $(J_{\mathrm{LPC}}, J_{H1})$ via a certified subcritical Hopf enclosure for $J_{H1}$.

### Certified Results (at $E_l = 10.613\text{ mV}$, 1952 constants)

| Quantity | Certified Enclosure (`dr-jun-2`) | Width | Prior Record (PR #223 / Hendrick) |
| :--- | :--- | :--- | :--- |
| Fold current $J_{\mathrm{LPC}}$ ($\mu\text{A/cm}^2$) | `[6.26032127451372257217447, 6.26032127451372257217449]` (claimed `[...44, ...46]`) | `8.93e-24` (raw) / `2.0e-22` (claim) | `6.44e-12` (PR #223) |
| Least period $T_{\mathrm{LPC}}$ ($\text{ms}$) | `[19.895240712521930625449, 19.895240712521930625451]` | `2.0e-21` | `1.3e-8` (PR #116/#223) |
| Fold curvature $J''(T^*)$ ($\mu\text{A/(cm}^2\cdot\text{ms}^2)$) | `[0.095328561, 0.095328563] > 0` | `2.0e-9` | nondegenerate fold opening to $J > J_{\mathrm{LPC}}$ |
| Transverse Floquet $s = \operatorname{tr}(DP)-1$, $p = \det(DP)$ | $s \in [-5.12\times 10^{-6}, 5.12\times 10^{-6}]$, $p \in [-1.38\times 10^{-6}, 1.38\times 10^{-6}]$ | Jury certified $|\lambda_2|, |\lambda_3| < 1$ | `< 1` (PR #223) |
| Peak-to-peak voltage $u_{\max} - u_{\min}$ ($\text{mV}$) | `[101.77947506813909225, 101.77947506813910034]` | `8.1e-15` | `3.6e-7` (PR #223) |
| Time above $50\text{ mV}$ ($\text{ms}$) | `[1.23089332834311975, 1.23089332834311978]` | `3.0e-17` | `1.0e-8` (PR #223) |
| Subcritical Hopf $J_{H1}$ ($\mu\text{A/cm}^2$) | `[9.7754379953931263325136133, 9.7754379953931263325136134]` | `1.0e-25` | `1.0e-12` (Hendrick) |
| Bistable range width $J_{H1} - J_{\mathrm{LPC}}$ ($\mu\text{A/cm}^2$) | `[3.5151167208794037603391, 3.5151167208794037603392]` | `1.0e-22` | — |

## Mathematical Formulation & Hybrid Krawczyk Proof

Let $f(y, J)$ denote the 1952 Hodgkin–Huxley vector field for $y = (u, m, n, h)$ with exact rational constants $C = 1$, $\bar g_{\mathrm{Na}} = 120$, $E_{\mathrm{Na}} = 115$, $\bar g_K = 36$, $E_K = -12$, $\bar g_l = 3/10$, $E_l = 10613/1000$. Rescaling time by the period $T$ onto $s \in [0, 1]$, we formulate the **8D fold-extended ODE**
$$\frac{dy}{ds} = T\,f(y, J), \qquad \frac{dz}{ds} = f(y, J) + T\,Df(y, J)\,z,$$
representing the periodic orbit $y(s)$ and its period-parameterized tangent $z(s) = \partial y / \partial T$ at a fold ($dJ/dT = 0$), anchored on the transverse upward Poincaré section $u(0) = 40\text{ mV}$ ($z_u(0) = 0$).

We partition $[0, 1]$ into $M = 128$ adaptive dyadic panels $0 = s_0 < s_1 < \dots < s_M = 1$ (every panel width and substep $h_j = (s_{j+1}-s_j)/N_{\mathrm{sub}}$ is an exact dyadic binary64 rational, summing identically to $1$) and form the $8M$-dimensional multiple-shooting system $H(x) = 0$ in the $8M$ unknowns $(m_0, n_0, h_0, z_{m,0}, z_{n,0}, z_{h,0}, y_1, z_1, \dots, y_{M-1}, z_{M-1}, T, J)$.

### Rigorous Hybrid DDI + IV64 Arithmetic & Krawczyk Theorem

All three validated components execute through a single unified 8D Dual Taylor recurrence `hh_taylor_8d(ops, ...)`:

1. **Rigorous 106-bit Double-Double Interval (`DDI`) Thin-Point Residual $H(c)$:**
   Uses exact Knuth `TwoSum` and Dekker `TwoProd` (Veltkamp split $2^{27}+1$, no FMA required) with explicit IEEE-754 rounding error bounds accumulated into a conservative radius (`TINY = 1e-280` subnormal floor), range-reduced Taylor exponentials (`exp(r/4)^4`), and analytic power-series `exprel` derivatives near the removable singularities $u \in \{10, 25\}$. On every substep $[s, s+h]$, a Picard–Lindelöf rough enclosure tube $Y_{\mathrm{tube}}$ is validated in outward-rounded `IV64` ($Y_0 + [0, h] F(Y_{\mathrm{tube}}) \subseteq Y_{\mathrm{tube}}$) and used to enclose the exact order-19 Lagrange remainder $c_{19}(Y_{\mathrm{tube}}) h^{19}$. The entire arithmetic backend and a full validated 8D step are self-checked at runtime against 55-digit `mpmath.iv`.

2. **Rigorous Binary64-Interval (`IV64` + 10-Channel Forward-Mode `JetIV64`) Jacobian $DH(B_{64})$:**
   Using IEEE-754 outward rounding (`np.nextafter` + self-contained range-reduced Taylor exponentials, zero platform `libm` assumptions), the exact 10-channel variational system propagates $(Y(s), \partial Y(s)/\partial(Y_j, T, J))$ over a box $B_{64} = c + [-10^{-13}, +10^{-13}]$ enclosing the Krawczyk ball $B = c + S[-r_w, r_w]$, with validated Picard–Lindelöf rough enclosures for both state and tangent columns and exact order-11 Lagrange remainders.

3. **Scaled Hybrid Krawczyk Contraction:**
   Let $A \approx DH(c)^{-1}$ be an exact binary64 preconditioner and $S$ a positive diagonal scaling. We rigorously compute upper bounds on
   $$Y_0 = \|S^{-1} A\, H(c)\|_\infty \quad\text{and}\quad Z = \|I - S^{-1} A\, DH(B_{64})\, S\|_\infty$$
   (using Rump's outward-rounded floating-point matrix-product error bound). Verifying $Z < 1$ and $B = c + S[-r_w, r_w] \subset B_{64}$ with $r_w > Y_0/(1 - Z)$ proves by Krawczyk's theorem that $H(x) = 0$ has a **unique** zero $x^* \in B$ and that $DH(x^*)$ is nonsingular.

4. **Nondegeneracy, Fold Direction, Transverse Spectrum, Waveform & Bistable Range:**
   - **Fold curvature $J''(T^*) > 0$:** Differentiating the $4M$-equation periodic sub-system $G(w(T), T, J(T)) = 0$ twice along the branch yields the exact square linear system $[G_w, G_J][\ddot w, J''(T^*)]^T = -(H_{z,w} v + H_{z,T})$, whose entries are already enclosed inside $DH(B_{64})$. An outward-rounded linear enclosure certifies $J''(T^*) > 0$, proving the fold is quadratic, transversal in $J$, and opens toward $J > J_{\mathrm{LPC}}$.
   - **Transverse Floquet multipliers:** Validated Lohner QR propagation of the $4 \times 4$ state variational matrices across all $M$ panels and projection onto the 3D section $u = 40$ encloses the Poincaré return map $DP$ and proves via Jury's criterion that both transverse multipliers satisfy $|\lambda_2|, |\lambda_3| < 1$.
   - **Least period & waveform invariants:** Every validated substep tube is audited to verify a unique upward crossing of $u = 40\text{ mV}$ per period, and 1D `DDI` interval Newton on the validated Taylor polynomials encloses $u_{\max}$, $u_{\min}$, peak-to-peak excursion $u_{\max} - u_{\min}$, and duration above $50\text{ mV}$.
   - **Subcritical Hopf $J_{H1}$:** Independent 55-digit `mpmath.iv` Routh–Hurwitz sign-change certification encloses $J_{H1}$ to $< 10^{-32}$ and certifies the bistable range width $J_{H1} - J_{\mathrm{LPC}}$.

## Reproduction & Verification Stats

Run with `OPENBLAS_NUM_THREADS=1 python3 -I run.py` (Python 3.12+, NumPy 2.2.6, mpmath 1.3.0).

Observed verification stats (`OPENBLAS_NUM_THREADS=1 python3 -I run.py`, macOS Python 3.13 / NumPy 2.5 / mpmath 1.3):
- Self-check: `DDI` and `IV64` `exp` / `exprel_derivs` verified against 55-digit `mpmath.iv` (`PASSED`)
- Multiple shooting: `M = 128` exact dyadic panels (`K = 8192`, `Nsub = 16`, `2,048` validated substeps, `ORDER_DD = 20`, `ORDER_JAC = 10`)
- Validated residual: `max|H_mid| = 3.155e-30`, `max H_rad = 6.585e-21`, `max Lagrange rem = 1.834e-23`
- Scaled Krawczyk contraction: `Y0 = 6.730e-22`, `Z = 1.315e-06 << 1`, `r_w = 7.067e-22`, `max_x_rad = 7.067e-20 << B_64 pad 1.0e-13`
- Runtime: `45.6 s` CPU (`43.7 s` user + `1.9 s` sys); peak memory footprint: `226 MiB` (`237,421,264` bytes)

## Provenance

Builds on the validated fold-of-cycles certificates of PR #122 (`woud420-2`) and PR #223 (`CleitinBala-1`), as well as Hendrick's certified Hopf/bistability analysis (`doi:10.5281/zenodo.23096223`). The unified multi-backend 8D Dual Taylor recurrence (`DD` / `DDI` / `IV64` / `JetIV64`), hybrid 106-bit Krawczyk refinement, direct sub-block $J''(T^*)$ curvature certification, and combined 22+ digit waveform and bistable-window enclosures were designed and implemented for this submission.
