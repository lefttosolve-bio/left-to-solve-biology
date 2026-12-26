# Certified Positive-Volume Box for `sairs-global-stability-conjecture`

## Result

We rigorously certify an 8-dimensional positive-volume rational parameter box

$$B = \prod_{k=1}^{8} \left[p_k - \frac{1}{100},\ p_k + \frac{1}{100}\right], \qquad \operatorname{vol}(B) = \left(\frac{1}{50}\right)^8 = \frac{1}{39062500000000},$$

centered at $(\mu, \nu, \gamma, \alpha, \delta_A, \delta_I, \beta_A, \beta_I) = \left(\frac{1}{2}, \frac{1}{10}, \frac{1}{2}, \frac{1}{10}, \frac{1}{2}, 1, \frac{3}{2}, \frac{1}{10}\right)$, throughout which the endemic equilibrium of the SAIRS model is globally asymptotically stable in the open simplex interior.

## Proof (Li & Muldowney 1996, Second Additive Compound Matrix)

In exact `fractions.Fraction` interval arithmetic, `run.py` certifies over the entire 8D box $B$:
1. **Positivity:** Every parameter is strictly positive throughout $B$.
2. **Regime condition:** $\beta_A > \delta_I$ strictly throughout $B$ ($\min \beta_A = 1.49 > 1.01 = \max \delta_I$).
3. **Basic reproduction number:** $R_0 > 1$ strictly throughout $B$ (center $R_0 = 452/363 \approx 1.2452$).
4. **Lozinskii measure negativity:** With constant diagonal matrix $P = \operatorname{diag}(1/2, 1, 1)$, the exact interval upper bound on the $\ell_\infty$ Lozinskii measure $\mu_\infty(P J^{[2]}(x) P^{-1})$ is strictly negative over $B$ at all 4 vertices of the simplex $\Delta_3$ (center $\mu_\infty \le -7/20 = -0.35$). Because $J^{[2]}$ is affine-linear in $(S, A, I)$ and $\mu_\infty$ is convex, $\mu_\infty(P J^{[2]}(x) P^{-1}) < 0$ holds uniformly on the entire compact positively invariant simplex $\Delta_3$.

By Li & Muldowney (1996, *SIAM J. Math. Anal.* 27, 1105–1116), this rules out periodic orbits and establishes global asymptotic stability of the endemic equilibrium throughout $B$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `json` and `fractions.Fraction` only).
- Runtime: `~0.356` seconds on a single core.
- Last-line output: `{"interval": ["1/39062500000000", "1/39062500000000"]}`.
