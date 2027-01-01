# SAIRS Model: Certified Global Stability Across 9 Disjoint Macro-Regions (584 Boxes, Exact Volume `242064869293896579/320000000000000`)

**Problem:** `sairs-global-stability-conjecture` — Ottaviano, Sensi, Sottile, *Nonlinear Analysis: Real World Applications* **65** (2022) 103501 (arXiv:2109.05122), Conjecture 15.  
**Contract:** Certified computation (`run.py` + `claim.json` + `README.md`, pure Python 3.12+ standard library, zero floating-point arithmetic in verification).

---

## 1. Summary of Certified Result

`run.py` certifies, in **exact zero-float rational and integer arithmetic**, that the unique endemic equilibrium $x^* = (S^*, A^*, I^*) \in \operatorname{int}(\Delta)$ of the SAIRS epidemic model is **globally asymptotically stable (GAS)** on $\Omega = \Delta \setminus \{A = I = 0\}$ for every parameter vector $p = (\mu, \nu, \gamma, \alpha, \delta_A, \delta_I, \beta_A, \beta_I)$ in a union of **584 pairwise interior-disjoint rational 8D boxes** lying strictly inside $\{\beta_A \ge \delta_I,\ R_0 > 1\}$.

- **Exact total certified 8D volume:** `242064869293896579/320000000000000` ($\approx 756.4527165434$)
- **Total certified boxes / verified leaf pieces:** `584` boxes (`18,495` exact-arithmetic Schur–Sylvester pieces)
- **Prior-art containment and improvement:**
  - **PR `#33` (`andreasfp96-stack`):** Volume `1/16000000000` ($6.25 \times 10^{-11}$, 1 box). Strictly contained inside macro-region **P** (which certifies $5{,}184\times$ PR `#33`'s volume in 1 box, 1 piece). Total certified volume is **$1.21 \times 10^{13}\times$** larger than PR `#33`.
  - **`Sy-Zhang` (desk notes `#1130, #1132`):** Volume `521721011907/12800000000000` ($\approx 0.040759$, 623 boxes: 100% of Region B and 98.17% of Region A, leaving a missing 1.83% corner at $\beta_A \ge 6, \beta_I \le 2$). Strictly contained and superseded: **100.00%** of Region B (`B0`) and **100.00%** of Region A (`A`, closing the missing 1.83% corner) are covered, plus 6 new disjoint epidemiological macro-regions (`B1`, `N`, `S`, `E`, `D`, `C`), achieving **$18{,}559\times$** larger total volume with **fewer boxes (584 vs 623)**.

### 1.1 Per-Macro-Region Coverage Breakdown (100.000000% Exact Tiling)

Every macro-region below is 100.000000% tiled (exact `Fraction` volume sum equals the macro-region box volume) and satisfies $\beta_{A,\min} \ge \delta_{I,\max}$ and $R_{0,\min} > 1$ uniformly:

| Region | Epidemiological Role | $\mu$ | $\nu$ | $\gamma$ | $\alpha$ | $\delta_A$ | $\delta_I$ | $\beta_A$ | $\beta_I$ | Boxes (AG / IG) | Pieces | Exact Volume | Decimal Vol |
|---|---|---|---|---|---|---|---|---|---|---:|---:|---:|---:|
| **P** | PR `#33` Superset ($5{,}184\times$) | $[1, \frac{21}{20}]$ | $[\frac{1}{100}, \frac{1}{20}]$ | $[\frac{1}{10}, \frac{3}{10}]$ | $[\frac{1}{10}, \frac{3}{20}]$ | $[1, \frac{21}{20}]$ | $[2, \frac{21}{10}]$ | $[\frac{12}{5}, 6]$ | $[\frac{1}{10}, 1]$ | 1 (1 / 0) | 1 | `81/250000000` | `0.000000324` |
| **B0** | `Sy-Zhang` Region B (100%) | $[\frac{3}{400}, \frac{3}{200}]$ | $[\frac{3}{400}, \frac{3}{200}]$ | $[\frac{7}{200}, \frac{7}{100}]$ | $[\frac{1}{5}, \frac{2}{5}]$ | $[\frac{3}{40}, \frac{3}{20}]$ | $[\frac{3}{20}, \frac{3}{10}]$ | $[\frac{3}{5}, \frac{6}{5}]$ | $[\frac{7}{20}, \frac{7}{10}]$ | 3 (3 / 0) | 62 | `11907/12800000000000` | `0.000000001` |
| **B1** | Ultra-slow demography | $[\frac{1}{500}, \frac{3}{400}]$ | $[\frac{1}{500}, \frac{3}{200}]$ | $[\frac{7}{200}, \frac{3}{20}]$ | $[\frac{1}{5}, \frac{2}{5}]$ | $[\frac{3}{40}, \frac{3}{20}]$ | $[\frac{3}{20}, \frac{3}{10}]$ | $[\frac{3}{5}, 3]$ | $[\frac{7}{20}, \frac{7}{5}]$ | 35 (33 / 2) | 885 | `1864863/40000000000000` | `0.000000047` |
| **A** | `Sy-Zhang` Region A (100%) | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{1}{4}, 1]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[3, 12]$ | $[1, 4]$ | 47 (47 / 0) | 1,390 | `531441/12800000` | `0.041518828` |
| **N** | Near-threshold moderate spread | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{1}{20}, \frac{1}{10}]$ | $[\frac{3}{10}, \frac{3}{2}]$ | $[\frac{1}{4}, \frac{1}{2}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{2}, 3]$ | $[\frac{1}{2}, 4]$ | 29 (29 / 0) | 716 | `15309/6400000` | `0.002392031` |
| **S** | Symptomatic-dominant ($\beta_I > \beta_A$) | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{3}{10}, \frac{3}{2}]$ | $[\frac{1}{4}, 1]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{2}, 3]$ | $[4, 16]$ | 83 (17 / 66) | 2,562 | `59049/800000` | `0.073811250` |
| **E** | Wide $\beta_I$ extension of A | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{1}{20}, \frac{1}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{1}{4}, 1]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[3, 12]$ | $[4, 16]$ | 120 (79 / 41) | 3,983 | `531441/3200000` | `0.166075313` |
| **D** | Fast waning & vaccination | $[\frac{1}{20}, \frac{2}{5}]$ | $[\frac{1}{20}, \frac{2}{5}]$ | $[\frac{3}{5}, 3]$ | $[\frac{1}{4}, 1]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[\frac{3}{20}, \frac{3}{5}]$ | $[3, 12]$ | $[1, 16]$ | 85 (74 / 11) | 3,718 | `964467/160000` | `6.027918750` |
| **C** | High-transmissibility broad | $[\frac{1}{20}, \frac{4}{5}]$ | $[\frac{1}{20}, \frac{4}{5}]$ | $[\frac{3}{5}, 3]$ | $[\frac{1}{4}, 2]$ | $[\frac{3}{20}, \frac{6}{5}]$ | $[\frac{3}{10}, \frac{6}{5}]$ | $[12, 36]$ | $[2, 16]$ | 181 (178 / 3) | 5,178 | `750141/1000` | `750.141000000` |
| **TOTAL** | **9 Pairwise-Disjoint Regions** | | | | | | | | | **584 (461 / 123)** | **18,495** | **`242064869293896579/320000000000000`** | **`756.4527165434`** |

### 1.2 Time-Scale Invariance & Dimensionless Coverage Normalized by $\delta_I$

Multiplying all 8 rates by $k > 0$ rescales time without changing $R_0$, $S^*$, $\kappa$, or global stability, so every certified box $B$ certifies its positive cone $\{k p : p \in B, k > 0\}$. Because raw 8D box volume scales as $k^8$, we keep the symptomatic recovery rate $\delta_I$ anchored at natural order-1 epidemiological scales ($\delta_I \in [3/20, 6/5]$, plus `P` at $[2, 21/10]$) and report the resulting **7 dimensionless ratio ranges** normalized by $\delta_I$:

| Dimensionless Ratio | Minimum (Region) | Maximum (Region) | Dynamic Span |
|---|---|---|---|
| $\mu / \delta_I$ | `1/150` (`B1`) | `8/3` (`C`) | **400×** |
| $\nu / \delta_I$ | `1/210` (`P`) | `8/3` (`C`) | **560×** |
| $\gamma / \delta_I$ | `1/21` (`P`) | `20` (`D`) | **420×** |
| $\alpha / \delta_I$ | `1/21` (`P`) | `20/3` (`A, S, E, D, C`) | **140×** |
| $\delta_A / \delta_I$ | `1/8` (`C`) | `4` (`A, N, S, E, D, C`) | **32×** |
| $\beta_A / \delta_I$ | `8/7` (`P`) | `120` (`C`) | **105×** |
| $\beta_I / \delta_I$ | `1/21` (`P`) | `320/3` (`S, E, D`) | **2,240×** |

---

## 2. Mathematical Proof & Parameter-Adaptive Lyapunov Framework

### 2.1 SAIRS ODE, Positive Invariance, and Endemic Equilibrium

On $\Delta = \{(S, A, I) \in \mathbb{R}_{\ge 0}^3 : S + A + I \le 1\}$ with $R = 1 - S - A - I$ and shorthand $a = \alpha + \delta_A + \mu$, $b = \delta_I + \mu$, $m = \mu + \nu + \gamma$, $D = \beta_A b + \beta_I \alpha$, $\lambda = \beta_A A + \beta_I I$:
$$
S' = \mu - \lambda S - (\mu + \nu) S + \gamma R, \qquad
A' = \lambda S - a A, \qquad
I' = \alpha A - b I.
$$
Since $S'|_{S=0} = \mu + \gamma R > 0$, $A'|_{A=0} = \beta_I I S \ge 0$, $I'|_{I=0} = \alpha A \ge 0$, and $R'|_{R=0} = \delta_A A + \delta_I I + \nu S > 0$, $\Delta$ is compact and positively invariant. For
$$
R_0 = \left(\beta_A + \frac{\alpha\beta_I}{\delta_I+\mu}\right)\frac{\gamma+\mu}{(\alpha+\delta_A+\mu)(\nu+\gamma+\mu)} = \frac{D(\gamma+\mu)}{abm} > 1,
$$
there is a unique endemic equilibrium $x^* = (S^*, A^*, I^*) \in \operatorname{int}(\Delta)$ with
$$
S^* = \frac{ab}{D}, \qquad A^* = \frac{\mu + \gamma - m S^*}{\gamma(1 + \alpha/b) + a} > 0, \qquad I^* = \frac{\alpha A^*}{b} > 0, \qquad R^* = 1 - S^* - A^* - I^* > 0.
$$

### 2.2 Parameter-Adaptive Lyapunov Function (Modes `AG` and `IG`)

Following `Sy-Zhang` (`#1130`), let $s = S - S^*$, $y = A - A^*$, $z = I - I^*$, $u = (s, y, z)^T$, $\kappa = \beta_I S^* / b = \beta_I a / D > 0$, $W = A + \kappa I$, and $W^* = A^* + \kappa I^*$. Because $\kappa b = \beta_I S^*$ and $a - \kappa \alpha = \beta_A S^*$, we have the exact identity $W' = \lambda s$. Writing $\rho = \lambda / W = \frac{\beta_A A + (b/S^*)(\kappa I)}{A + \kappa I}$ on $\Omega = \Delta \setminus \{A = I = 0\}$ shows $W > 0$ and $\rho \in [\min(\beta_A, b/S^*), \max(\beta_A, b/S^*)]$ everywhere on $\Omega$. By Grönwall's inequality on $W' = (\rho s) W$, $\Omega$ is positively invariant.

For any fixed parameter vector $p$ in a certified box $B$, the Lyapunov theorem applies for each $p$ individually—so the Volterra weight $c = c(p) > 0$ only needs to be independent of the **state** $(S, A, I)$, not constant across the parameter box! We use two parameter-adaptive scalings parameterized by 6 integers $(q, \tau, r, w, c_a, c_\gamma)$ with $q > 0, \tau \ge 0, w > 0, q w > r^2, c_a \ge 0, c_\gamma \ge 0, c_a + c_\gamma > 0$:
$$
V(S,A,I) = \frac{1}{2}\big[q(s+y)^2 + \tau s^2 + 2r(s+y)z + w z^2\big] + c(p)\big(W - W^* - W^*\ln(W/W^*)\big),
$$
with
- **Mode `AG`** (general / $\beta_A$-dominant): $c(p) = \frac{c_a a + c_\gamma \gamma}{\beta_A} > 0$,
- **Mode `IG`** (symptomatic-dominant $\beta_I > \beta_A$): $c(p) = \frac{c_a a + c_\gamma \gamma}{\beta_I} > 0$.

Differentiating along the SAIRS trajectories yields the exact identity:
$$
V' = -u^T P(\rho) u - \tau \lambda s^2,
$$
where $P(\rho)$ is symmetric $3 \times 3$ and affine in $\rho$:
$$
\begin{aligned}
P_{ss} &= (q+\tau)m, & 2P_{sy} &= q(a+\gamma+m) + \tau(\beta_A S^* + \gamma) - r\alpha - c(p)\rho, \\
P_{yy} &= q(a+\gamma) - r\alpha, & 2P_{sz} &= q\gamma + r(m+b) + \tau(\beta_I S^* + \gamma) - c(p)\rho\kappa, \\
P_{zz} &= r\gamma + wb, & 2P_{yz} &= q\gamma + r(a+b+\gamma) - w\alpha.
\end{aligned}
$$
**Global Stability Proof on $\Omega$:**
1. $V$ is $C^\infty$ on $\{A + \kappa I > 0\} \supset \Omega$, with zero boundary singularities on $S = 0$, $A = 0\,(I > 0)$, $I = 0\,(A > 0)$, or $R = 0$.
2. $V \ge 0$ on $\Omega$, and $V(x) = 0 \iff z = 0,\ s+y = 0,\ y + \kappa z = 0 \iff x = x^*$ (even when $\tau = 0$).
3. Since $c(p) > 0$, $V(x) \to +\infty$ as $W \to 0^+$, so every sublevel set $\{x \in \Omega : V(x) \le L\}$ is compact and bounded strictly away from $\{A = I = 0\}$.
4. If $P(\beta_A) \succ 0$ and $P(b/S^*) \succ 0$, convexity of the positive-definite cone implies $P(\rho) \succeq \varepsilon I_3$ for all $\rho$ between $\beta_A$ and $b/S^*$, where $\varepsilon = \min(\lambda_{\min}(P(\beta_A)), \lambda_{\min}(P(b/S^*))) > 0$. Since $\tau \lambda s^2 \ge 0$, $V'(x) \le -\varepsilon |x - x^*|^2 < 0$ for all $x \in \Omega \setminus \{x^*\}$. By Lyapunov's Direct Method / LaSalle's Invariance Principle, $x^*$ is GAS on all of $\Omega$. $\square$

### 2.3 Exact Monotonicity, Convexity Bounds, and Zero-Float Schur–Sylvester Verification

- **Side conditions (`side_conditions`):** $R_0 = R_{0,1} \cdot R_{0,2}$ where $R_{0,2} = \frac{\gamma+\mu}{\nu+\gamma+\mu}$ is strictly increasing in $\gamma,\mu$ and decreasing in $\nu$, and $R_{0,1} = \frac{1}{S^*} = \frac{\beta_A + \alpha\beta_I/(\delta_I+\mu)}{\alpha+\delta_A+\mu}$ is strictly increasing in $\beta_A,\beta_I$, strictly decreasing in $\mu,\delta_A,\delta_I$, and Möbius in $\alpha$. Thus exact minima give $R_{0,\min} > 1$ and $\beta_{A,\min} \ge \delta_{I,\max}$ uniformly on each box.
- **Exact linear-residual separation:** Substituting $c(p) = (c_a a + c_\gamma \gamma)/\beta_A$ (Mode `AG`) or $(c_a a + c_\gamma \gamma)/\beta_I$ (Mode `IG`) causes the dominant linear parts of $c(p)\rho$ and $c(p)\rho\kappa$ to merge **linearly** into the 6 base-parameter rows $G_6(\mu, \nu, \gamma, \alpha, \delta_A, \delta_I)$, eliminating wrapping error.
- **Monotonicity & quadratic-over-linear convexity:** All remaining nonlinear residual terms ($\tau T_1, \tau T_2$, $\kappa$, $D/(\beta_A a)$, $D/(\beta_I a)$, $\beta_A a/D$, and $\beta_I a^2/D$, $\beta_A a^2/D$) are either coordinatewise monotone with $(\mu,\alpha)$ Möbius (exact 2-corner or 4-corner extrema) or convex in $(\mu,\alpha)$ via $g''(x) = \frac{2K^2 d_1^2}{(d_0 + d_1 x)^3} \ge 0$ (exact 4-corner maximum; exact lower bound at $(\mu_0,\alpha_0)$ when partial derivatives are non-negative, else sound product lower bound $a_{\min}\cdot\kappa_{\min}$ or $a_{\min}\cdot q_{\min}$).
- **Zero-float integer Schur–Sylvester verifier (`check_piece`):** Nonlinear residuals are rounded outward to multiples of $2^{-40}$ via exact integer floor/ceil (`DDEN = 1 << 40`). Permuting Sylvester's criterion to $(y, z, s)$:
  $$
  P_{yy} > 0, \qquad d_2 := 4 P_{yy} P_{zz} - (2 P_{yz})^2 > 0, \qquad P_{ss} d_2 > P_{yy}(2P_{sz})^2 + P_{zz}(2P_{sy})^2 - (2P_{sy})(2P_{sz})(2P_{yz}),
  $$
  decouples the 6 base parameters ($2^6 = 64$ outer Gray-code vertices) from the nonlinear residual intervals ($\le 4 + 4 = 8$ inner shift corners), verified in pure integer arithmetic with geometric-midpoint rational bisection (`isqrt`, zero `float`).

---

## 3. Running Verification

Run in isolated pure-Python 3.12+ standard-library mode on a single core:

```bash
python -I run.py
```

`run.py` executes:
1. `identity_selftest(200)`: Exact rational checks of ODE equilibria, $W' = \lambda s$, and $V' = -(u^T P(\rho) u + \tau \lambda s^2)$ at 200 random parameter sets including boundary faces $S=0, A=0, I=0, R=0$ for both Modes `AG` and `IG`, plus 500 random-point exact inclusion checks of `eval_T1_T2`, `ranges_AG`, and `ranges_IG`.
2. Macro-region side-condition, pairwise-disjointness, and prior-art containment checks (`PR #33` $\subset P$, `Sy-Zhang B` $= B_0$, `Sy-Zhang A` $= A$).
3. Exact `verify_box` verification of all 584 boxes (`18,495` leaf pieces), exact pairwise disjointness across all 584 boxes, exact per-region 100.000000% volume summation, exact rational endemic equilibrium enclosures $(S^*, A^*, I^*)$, and final JSON interval output `{"interval": ["242064869293896579/320000000000000", "242064869293896579/320000000000000"]}`.

---

## 4. References

1. S. Ottaviano, M. Sensi, S. Sottile, *Global stability of SAIRS epidemic models*, Nonlinear Analysis: Real World Applications **65** (2022) 103501, arXiv:2109.05122 (Conjecture 15).
2. `andreasfp96-stack`, PR `#33` (`sairs-global-stability-conjecture`, certified volume `1/16000000000`).
3. `Sy-Zhang`, desk notes `#1130`, `#1131`, `#1132` (`github.com/Sy-Zhang/open-math-agents`, commit `105347fe63`, certified volume `521721011907/12800000000000`, `V' = -u^T P(\rho) u - \tau\lambda s^2` Lyapunov framework).
