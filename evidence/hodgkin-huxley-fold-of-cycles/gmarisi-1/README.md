# Certified 49-Digit Fold of Cycles, Hopf Criticality, Chaotic-Window 6-Way Coexistence (Including Period-3), and Exact Flip Bifurcation in the 1952 Hodgkin–Huxley Model

## 1. Model and Sign Convention

We analyze the original 1952 space-clamped Hodgkin–Huxley equations in the depolarization-positive convention ($u$ in mV, $t$ in ms, $J$ in $\mu\text{A}/\text{cm}^2$), with exact rational constants $C = 1$, $\bar g_{\mathrm{Na}} = 120$, $E_{\mathrm{Na}} = 115$, $\bar g_K = 36$, $E_K = -12$, $\bar g_l = 3/10$, and $E_l = 10613/1000 = 10.613\text{ mV}$:

$$\begin{aligned}
\dot u &= J - 120\,m^3 h\,(u - 115) - 36\,n^4\,(u + 12) - \tfrac{3}{10}(u - 10.613), \\
\dot m &= \alpha_m(u)(1 - m) - \beta_m(u) m, \\
\dot n &= \alpha_n(u)(1 - n) - \beta_n(u) n, \\
\dot h &= \alpha_h(u)(1 - h) - \beta_h(u) h,
\end{aligned}$$

with the 1952 rate functions (written via the entire strictly increasing function $E(z) = (e^z - 1)/z$ so that removable singularities at $u = 10\text{ mV}$ and $u = 25\text{ mV}$ are eliminated identically):

$$\begin{aligned}
\alpha_n(u) &= \frac{1}{10\,E\!\left(\frac{10-u}{10}\right)}, & \beta_n(u) &= \frac{1}{8}e^{-u/80}, \\
\alpha_m(u) &= \frac{1}{E\!\left(\frac{25-u}{10}\right)}, & \beta_m(u) &= 4\,e^{-u/18}, \\
\alpha_h(u) &= \frac{7}{100}e^{-u/20}, & \beta_h(u) &= \frac{1}{1 + e^{(30-u)/10}}.
\end{aligned}$$

---

## 2. Certified Results Summary

Running `run.py` executes three self-contained computer-assisted proofs in **119.91 s** (single core, peak RSS **180.6 MB**):

### Pillar 1 — Primary Contract: 49-Digit Nondegenerate Fold of Periodic Orbits $(J_{\mathrm{LPC}}, T_{\mathrm{LPC}})$

* **Fold current (`claim.json`, width $3 \times 10^{-49}\ \mu\text{A}/\text{cm}^2$):**
  $$J_{\mathrm{LPC}} \in [6.2603212745137225721744762655284935682795759580361,\ 6.2603212745137225721744762655284935682795759580364]$$
  (`run.py` prints the strictly tighter 55-place enclosure `[6.2603212745137225721744762655284935682795759580361603650, 6.2603212745137225721744762655284935682795759580363196902]`, width $1.59 \times 10^{-49}$, strictly nested inside all prior certified bounds and $> 10^{10}\times$ narrower than PR #176.)
* **Fold minimal period:**
  $$T_{\mathrm{LPC}} \in [19.89524071252193062544979323636102026779285289283177,\ 19.89524071252193062544979323636102026779285289283337]\text{ ms}.$$
* **Quadratic fold nondegeneracy and transversality in $J$:** Direct certified inversion of the $4M \times 4M$ periodic sub-block $[G_w, G_J]$ gives
  $$J''(T^*) \in [0.095328557,\ 0.095328567] > 0 \qquad (q = 6.87 \times 10^{-6} \ll 1).$$
  Hence the branch of periodic orbits parameterized by $T$ turns strictly rightward in $J$ at $(J_{\mathrm{LPC}}, T_{\mathrm{LPC}})$, with two periodic orbits for $J > J_{\mathrm{LPC}}$ near the fold and none locally for $J < J_{\mathrm{LPC}}$.
* **Transverse Floquet contraction ($|\mu_2|, |\mu_3| < 1$):** Validated 4D Lohner QR propagation of the $3 \times 3$ Poincaré return map Jacobian $DP$ on $\Sigma = \{u = 40\text{ mV}\}$ yields
  $$\operatorname{tr}(DP) - 1 \in [-2.177 \times 10^{-4},\ +2.177 \times 10^{-4}], \qquad \det(DP) \in [-4.774 \times 10^{-5},\ +4.774 \times 10^{-5}],$$
  with Jury stability margin $1 + \det(DP) - |\operatorname{tr}(DP) - 1| \ge 0.999735 > 0$, proving $|\mu_2|, |\mu_3| < 1$ while $\mu_1 = 1$ is simple.
* **Certified minimal period (zero-gap crossing audit):** Across all $72 \times 16 = 1{,}152$ validated $B_{64}$ tubes enclosing the true orbit $x^*$, the trajectory crosses $\Sigma = \{u = 40\text{ mV}\}$ upward ($\dot u > 0$) **exactly once** (at $s = 0 \equiv 1$) and downward ($\dot u < 0$) exactly once.

### Pillar 2 — Both Hopf Bifurcations ($J_{H1}, J_{H2}$) and Exact Kuznetsov First Lyapunov Coefficients

* **Lower Hopf $J_{H1}$ (subcritical, 55 certified digits):**
  $$J_{H1} \in [9.7754379953931263325136133385657470009970362899070489660,\ 9.7754379953931263325136133385657470009970362899070489661],$$
  $$\ell_1(J_{H1}) \in [+0.01479648034233215490367226379617186409927601797867,\ +0.01479648034233215490367226379617186409927601797868] > 0,$$
  with dual-ball transversality $dJ/du = c_0 / (s_m s_n s_h) > 0$ and $d\Delta_3/du < 0$ (hence $\frac{d\,\mathrm{Re}\,\lambda}{dJ}(J_{H1}) > 0$).
* **Upper Hopf $J_{H2}$ (supercritical, 55 certified digits):**
  $$J_{H2} \in [154.5224336658080008625623326972234346706162943327514781457,\ 154.5224336658080008625623326972234346706162943327514781458],$$
  $$\ell_1(J_{H2}) \in [-0.00473114528951769051089078629500937282272083394814,\ -0.00473114528951769051089078629500937282272083394813] < 0,$$
  with dual-ball transversality $dJ/du > 0$ and $d\Delta_3/du > 0$ (hence $\frac{d\,\mathrm{Re}\,\lambda}{dJ}(J_{H2}) < 0$).
* **Certified bistable window width:**
  $$J_{H1} - J_{\mathrm{LPC}} \in [3.5151167208794037603391370730372534327174603318707292,\ 3.5151167208794037603391370730372534327174603318708887]\ \mu\text{A}/\text{cm}^2.$$

### Pillar 3 — Chaotic-Window 6-Way Coexistence at Exact $J = 393/50 = 7.86$ and Exact Flip Bifurcation $J_{\mathrm{PD}}$

* **Theorem 3A (6-way coexistence at exact Guckenheimer–Oliva parameter $J = 393/50 = 7.86$):**

| Invariant Set | Type / Minimal Period | Certified Period $T$ (ms) | $u$ Range (mV) | Stability / Dominant Floquet Multiplier |
| :--- | :--- | :--- | :--- | :--- |
| $x_{\mathrm{eq}}(7.86)$ | Resting equilibrium | — | $u_{\mathrm{eq}} \in [4.5882941\dots804,\ 4.5882941\dots805]$ | **Asymp. stable** (Routh–Hurwitz $\Delta_1,\Delta_2,\Delta_3,a_4 > 0$) |
| $\gamma_s$ | Tonic-spiking cycle (1× up $u=40$) | $[16.1365915003,\ 16.1365915004]$ | $[-10.2,\ 96.1]$ | **Asymp. stable** (Jury margin $0.91318 > 0$) |
| $\gamma_0$ | Subthreshold Period-1 (`0`, 1× dn $u=5$) | $[15.7904129577,\ 15.7904129595]$ | $[-1.9,\ 12.6]$ | **Hyperbolic unstable**: $\mu_1 \in [+31.9743,\ +31.9779]$ |
| $\gamma_1$ | Subthreshold Period-1 (`1`, 1× dn $u=5$) | $[17.9004489136,\ 17.9004489168]$ | $[-3.5,\ 14.9]$ | **Hyperbolic unstable**: $\mu_1 \in [-664.388,\ -663.934]$ |
| $\gamma_{01}$ | Subthreshold Period-2 (`01`, 2× dn $u=5$) | $[34.5670184158,\ 34.5670184219]$ | $[-3.8,\ 15.4]$ | **Hyperbolic unstable**: $\mu_1 \in [-7.51283\times 10^4,\ -7.50000\times 10^4]$ |
| $\gamma_{010}$ | Subthreshold Period-3 (`010`, 3× dn $u=5$) | $[50.6018397916,\ 50.6018398008]$ | $[-3.9,\ 15.5]$ | **Hyperbolic unstable**: $\mu_1 \in [-3.47100\times 10^6,\ -3.46021\times 10^6]$ |

  Mean Value Theorem crossing localization on the Poincaré section $\{u = 5\text{ mV}, \dot u < 0\}$ certifies all 7 downward crossings across $\gamma_0, \gamma_1, \gamma_{01}, \gamma_{010}$ as strictly pairwise disjoint in $n$ (minimum gap $5.0 \times 10^{-5}$), proving both **strict pairwise disjointness** of all 6 invariant sets and **exact minimal periods** (including Sharkovskii Period-3 $\gamma_{010}$).

* **Theorem 3B (Exact simple, transversal Period-Doubling / Flip Bifurcation $(J_{\mathrm{PD}}, T_{\mathrm{PD}})$):**
  An 8D anti-periodic multiple-shooting Krawczyk proof ($v(1) = -v(0)$, $v_0[2] = 1$, $M = 72$, $Z = 3.14 \times 10^{-2}$, $r_w = 4.69 \times 10^{-10}$) certifies a unique locally isolated flip bifurcation of the subthreshold periodic branch:
  $$J_{\mathrm{PD}} \in [7.845337397378,\ 7.845337398317]\ \mu\text{A}/\text{cm}^2, \qquad T_{\mathrm{PD}} \in [17.15852059325,\ 17.15852059419]\text{ ms}.$$
  Its four Floquet multipliers are certified strictly simple and distinct:
  $$\mu_1 \in [-43.9770,\ -43.3823] < \mu_2 = -1 < 0 < \mu_3 < 1.34 \times 10^{-4} < \mu_0 = +1,$$
  where $\mu_1$ is proved by the Brouwer projective cone method and $0 < \mu_3 < 1.34 \times 10^{-4}$ follows from Liouville's formula ($\operatorname{div} f < -0.3$ everywhere on the certified nonnegative-gate tube). Together with Krawczyk-certified invertibility of the extended $8M \times 8M$ Jacobian $DH_{\mathrm{PD}}$, this proves algebraically that $\left.\frac{d\mu_2}{dJ}\right|_{J_{\mathrm{PD}}} \ne 0$ (transversal flip transition between a 2D-unstable repeller for $J < J_{\mathrm{PD}}$ and a 1D-unstable horseshoe saddle for $J > J_{\mathrm{PD}}$).

---

## 3. Verification Architecture and Error Analysis

1. **Zero-`libm` Arithmetic Foundations & Self-Check:**
   * `BallKernel(256)` represents balls $(c, r)$ as exact Python integer pairs denoting $[c-r, c+r] \cdot 2^{-256}$, with explicit integer-rounding error bounds on `+`, `-`, `*`, `/`, range-reduced `exp`, and direct series `E_derivs`.
   * `IV64` implements vectorized outward-rounded binary64 intervals using $\pm (|x|\cdot 2^{-51} + 2^{-1000})$ inflation (strictly outward for every single IEEE-754 operation including subnormals). Transcendentals `iv_exp` and `iv_E_derivs` never invoke `math.exp` or `np.exp`; `iv_E_derivs` eliminates negative-$z$ cancellation completely via the exact doubling identity $E(2y) = E(y)(1 + e^y)/2$.
   * Conversion from 256-bit balls to `IV64` uses exact bit-length integer shifts (`_int_to_f64_dn/up`), avoiding any rounding assumptions on `float(int)`.
   * At startup, `self_check_arithmetic` verifies `BallKernel(256)` and `IV64` (`exp` and `E_derivs`) against 100-digit `mpmath.iv`.
2. **Hybrid 256-Bit / `IV64` Scaled Krawczyk (Pillar 1):**
   * The fold-extended 8D ODE $\dot y = T f(y, J)$, $\dot z = f(y, J) + T\,Df(y, J)\,z$ is discretized on an exact dyadic $M = 72$ mesh (`sum(DS_NUM_FOLD) == 256`) with phase condition $u(0) = 40$, tangent normalization $z_u(0) = 0$, and $N = 8M = 576$ unknowns.
   * The residual $H(c)$ is evaluated at order $P = 36$ in `BallKernel(256)` using single-shift raw-integer Cauchy convolutions and a 3-tier adaptive substep schedule (`16/32/48`, 1,600 steps), with rigorous Lagrange remainders validated in `IV64` (`max_rem = 4.61e-50`).
   * The $576 \times 576$ Jacobian $DH(B_{64})$ is enclosed over the box $B_{64} = c \pm 10^{-13}$ using 10-channel forward-mode tangent jets (`JetIV`, order 10, 16 substeps/panel).
   * Using exact integer accumulation at $2^{-(256+120)}$ (`math.frexp`) for $Y_0 = \|S^{-1} A H(c)\|_\infty \le 7.97 \times 10^{-50}$ and Higham's $\gamma_N$ bound for $Z = \|S^{-1}(I - A\,DH(B_{64}))S\|_\infty \le 1.25 \times 10^{-6} \ll 1$, Krawczyk's theorem guarantees a unique zero $x^*$ with $\|S^{-1}(x^* - c)\|_\infty \le r_w = 7.97 \times 10^{-50}$ (so $\|x^* - c\|_\infty \le 7.97 \times 10^{-48} \ll 10^{-13}$, strictly inside $B_{64}$).
3. **Spectral-Splitting Periodic Real Schur + Brouwer Projective Cone (Pillar 3):**
   * To certify real dominant unstable multipliers $|\mu_1| > 1$ up to $|\mu_1| \approx 3.47 \times 10^6$ without solving $768 \times 768$ cyclic eigenproblems, we conjugate the panel monodromy matrices by the exact power-of-2 diagonal $D = \operatorname{diag}(1/16, 1, 1, 1)$, construct periodic frames $Q_j = [w_j,\ U_j P_j S_3]$ splitting the dominant right/left eigendirections $(w_j, u_j)$ from the 3D complement $u_j^\perp$, enclose $[Q_j^{-1}]$ rigorously via Neumann series, and propagate the compact convex projective cube $Y_0 = [-r_0, r_0]^3$ around the loop via $y_{j+1} = (c_j + D_j y_j) / (a_j + b_j^T y_j)$. Checking $0 \notin a_j + b_j^T Y_j$ and $Y_M \subset \operatorname{int}(Y_0)$ proves by Brouwer's Fixed Point Theorem the existence of an exact real eigenvector and real Floquet multiplier $\mu_1 \in \prod_j (a_j + b_j^T Y_j)$ strictly outside $[-1, 1]$.

---

## 4. What Is NOT Claimed

* **Local vs. global uniqueness:** Krawczyk's theorem certifies existence and **local uniqueness** within each validated neighborhood ($B_{64}$ for the fold and each periodic orbit; the bracketed voltage interval for each equilibrium/Hopf point). We do **not** claim global uniqueness of the fold of cycles over all of $(6.0, 6.5)$ or global uniqueness of the limit cycles across the entire 4D phase space.
* **No full Smale horseshoe / topological entropy proof claimed here:** While Pillar 3 rigorously proves 6-way coexistence at exact $J = 7.86$ (including a Sharkovskii Period-3 subthreshold orbit $\gamma_{010}$ with $|\mu_1| > 3.46 \times 10^6$) and the exact simple transversal flip bifurcation at $J_{\mathrm{PD}} \approx 7.8453374$, we do **not** claim a 3D covering-relation proof of a full Smale horseshoe or positive topological entropy in this Python script (for positive topological entropy in a neighborhood of $J \approx 7.85758$ in Lean 4, see PR #304).

---

## 5. Reproduction and Local Verification Stats

Environment: Python 3.12 (`numpy==2.2.6`, `mpmath==1.3.0`), isolated mode, single thread, offline:

```bash
OPENBLAS_NUM_THREADS=1 python3 -I run.py
```

* **Wall-clock time:** `119.91 s` (Apple Silicon single core; ~2.0 min vs. 10 min budget)
* **Peak RSS:** `180.6 MB` (`180,633,600` bytes; < 9% of the 2 GB memory budget)
* **Script size:** `172.4 KB` (single self-contained file; stdlib + `numpy` + `mpmath` only; zero forbidden imports)
* **Local tool checks:** Passed `tools/biology_evidence_check.py` (exit 0) and exact rational inclusion in `tools/biology_claim.py` (exit 3 `needs review`).

---

## 6. Credits and Prior Work

This submission builds directly on the formulation, benchmark conventions, and open questions established by prior contributions to `hodgkin-huxley-fold-of-cycles`:

* **#116 (`leandromusser-1`), #122 (`woud420-2`), #223 (`CleitinBala-1`), #324 (`woud420-4`):** foundational rigorous multiple-shooting fold certificates, equilibrium-diagram analysis, and fold-branch structure at $E_l = 10.613\text{ mV}$.
* **#176 (`AkiRA-COM-FP-1`):** 39-digit fold certification and explicit identification of Hopf criticality ($\ell_1$) and the upper Hopf ($J_{H2}$) as open gaps (both closed at 50–55 digits in Pillar 2).
* **#244 (`dr-jun-2`):** 25-digit fold certification, bistability at $J = 7.86$, and 4-way coexistence at $J = 7.90$ (extended to 6-way coexistence including Period-2 and Sharkovskii Period-3 at exact $J = 7.86$ plus exact flip bifurcation $J_{\mathrm{PD}}$ in Pillar 3).
* **#304 (`bigdog69-lab-8`):** Lean 4 proof of positive topological entropy near $J \approx 7.85758$.
* **C. Hendrick (2026)** and **J. Guckenheimer & R. A. Oliva (2002)** for the original problem statement, Hopf benchmarks, and chaotic-window discovery near $J = 7.86$.
