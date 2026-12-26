# Certified Lower Bound for `contact-process-z2-critical-rate-lower-bound`: $\lambda_c(\mathbb{Z}^2) \ge \frac{3621}{10000} = 0.3621$

## Result

We rigorously certify that the critical infection rate $\lambda_c(\mathbb{Z}^2)$ of the 2D contact process satisfies:

$$\lambda_c(\mathbb{Z}^2) \in \left[\frac{3621}{10000},\ 1\right] = [0.3621,\ 1].$$

The lower endpoint $3621/10000 = 0.3621$ strictly beats Cho (2025, `arXiv:2505.13609`) lower bound $0.362$.

## Method (Exact Integer Weak LP Duality Certificate)

1. **Finite window:** The 13-site $L_1$ diamond $W = \{(x, y) \in \mathbb{Z}^2 : |x| + |y| \le 2\}$ with 5-site cross interior $I = \{|x| + |y| \le 1\}$.
2. **$D_4$ orbit reduction:** Quotienting all $2^{13} = 8,192$ configurations by the dihedral group $D_4$ yields **1,236 orbits**.
3. **Exact constraints:** We form **212 exact integer-coefficient equality constraints** (all RHS $= 0$):
   - stationarity $\mathbb{E}[\mathcal{L}\mathbf{1}_\tau] = 0$ on the interior $I$, and
   - translation / $D_4$ invariance of all 1-, 2-, and 3-site subset marginals in $W$.
4. **Weak LP duality:** `run.py` embeds an exact integer dual vector `Y_INT` (with denominator `D_SCALE = 10000`, found via HiGHS LP) and verifies in **100% exact integer arithmetic** that for **every orbit** $\omega \in \{0, \dots, 1235\}$:
   $$\lambda_{\text{den}} (A_0^T y)_\omega + \lambda_{\text{num}} (A_1^T y)_\omega \ge \lambda_{\text{den}} D_{\text{scale}}\, c_\omega.$$
   By weak LP duality, any translation-invariant stationary distribution at $\lambda = 3621/10000$ has $\rho = \mathbb{E}[\sigma_0] \le 0$, certifying extinction and hence $\lambda_c(\mathbb{Z}^2) \ge 3621/10000$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `json` only).
- Runtime: `~0.3` seconds on a single core.
- Last-line output: `{"interval": ["3621/10000", "1"]}`.
