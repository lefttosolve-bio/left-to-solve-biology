# Certified Li–Muldowney Global Asymptotic Stability Box (Volume 15,360) for the SAIRS Model

## Claim
We certify an explicit 8-dimensional rational parameter box $\mathcal{B} \subset \mathbb{R}_{>0}^8$ of exact volume **$15{,}360$** strictly inside the open-problem regime $\beta_A \ge 4\delta_I$ (hence $\beta_A > \delta_I$) and $R_0 > 1$, on which the unique endemic equilibrium $x^*$ of the SAIRS model (Ottaviano, Sensi, Sottile 2022, Conjecture 15) is **uniformly globally asymptotically stable** in the interior of the feasible simplex.

## Parameter Box $\mathcal{B}$
$$\begin{aligned}
\mu &\in \left[\tfrac{1}{2}, 1\right], & \nu &\in [16, 24], & \gamma &\in [6, 10], & \alpha &\in [10, 18], \\
\delta_A &\in [1, 5], & \delta_I &\in \left[\tfrac{1}{2}, 1\right], & \beta_A &\in [4, 10], & \beta_I &\in [25, 35].
\end{aligned}$$
Its exact 8D volume is $\frac{1}{2} \cdot 8 \cdot 4 \cdot 8 \cdot 4 \cdot \frac{1}{2} \cdot 6 \cdot 10 = 15{,}360$.

## Proof Structure (100% Exact `fractions.Fraction` Verification)
1. **Regime Containment:** Every $p \in \mathcal{B}$ satisfies $\beta_A \ge 4 \ge 4\delta_I > \delta_I$ and $R_0(p) \ge \frac{559}{488} > 1.1454 > 1$.
2. **Compact Absorbing Set $\Delta_{\mathrm{abs}}$:** Eliminating $R = 1 - S - A - I$ reduces the SAIRS model to the 3D ODE on $\Delta = \{(S,A,I) \ge 0 : S+A+I \le 1\}$. On the face $S = S_{\mathrm{hi}} = \frac{1}{2}$,
   $$S' \le (1 - S_{\mathrm{hi}})(\mu + \gamma) - S_{\mathrm{hi}}\nu \le \frac{11}{2} - 8 = -\frac{5}{2} < 0$$
   uniformly over $\mathcal{B}$. Hence the 6-vertex polytope $\Delta_{\mathrm{abs}} = \{(S,A,I) \in \Delta : S \le \frac{1}{2}\}$ is positively invariant and globally absorbing. By Ottaviano–Sensi–Sottile (2022, Theorem 2 & Proposition 3), $R_0 > 1$ implies uniform persistence and a unique endemic equilibrium $x^* \in \operatorname{int}(\Delta_{\mathrm{abs}})$ (with $S^* = S_0 / R_0 \le \frac{5368}{15093} < \frac{1}{2}$).
3. **Li–Muldowney Second-Compound Criterion:** With $P = I_3$ ($G = P^T P = I_3$) and $\varepsilon = \frac{1}{100}$, the symmetric matrix
   $$M(p, x) = -\big(J^{[2]}(p, x) + J^{[2]}(p, x)^T\big) - 2\varepsilon I_3$$
   is affine in $x \in \Delta_{\mathrm{abs}}$ for fixed $p$, and affine in $p \in \mathcal{B}$ for fixed $x$. By convexity of the positive-definite cone, $M(p, x) \succ 0$ holds uniformly on $\mathcal{B} \times \Delta_{\mathrm{abs}}$ if and only if all three leading principal (Sylvester) minors $\Delta_1, \Delta_2, \Delta_3$ of $M(c, v)$ are strictly positive at all $2^8 \times 6 = 1{,}536$ extreme corner-vertex pairs $(c, v)$.
4. **Conclusion:** `run.py` verifies every inequality above in exact Python `fractions.Fraction` arithmetic (< 0.2s), proving $\mu_2(J^{[2]}(p, x)) < -\frac{1}{100} < 0$ uniformly on $\mathcal{B} \times \Delta_{\mathrm{abs}}$. By Li–Muldowney (1996, Theorem 3.5), $x^*$ is globally asymptotically stable for every $p \in \mathcal{B}$.
