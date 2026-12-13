# Exact Weak-Focus Multiplicity for the SIRS Model with Nonmonotone Saturated Incidence

**Problem:** `sirs-nonmonotone-saturated-incidence-four-limit-cycles`  
**Certified Answer:** `{"interval": ["3", "3"]}`

## Main Theorem

Consider the 3D SIRS epidemic model of Lu, Huang, Ruan & Yu (2021) with nonmonotone saturated incidence:
$$
\begin{aligned}
S' &= b - dS - \frac{kIS}{1 + \beta I + \alpha I^2} + \delta R, \\
I' &= \frac{kIS}{1 + \beta I + \alpha I^2} - (d + \mu)I, \\
R' &= \mu I - (d + \delta)R,
\end{aligned}
$$
with biologically valid parameters $b, d, k, \delta, \mu, \alpha > 0$ and $\beta > -2\sqrt{\alpha}$ (so that $1 + \beta I + \alpha I^2 > 0$ for all $I \ge 0$).

**Theorem.** *The maximum weak-focus multiplicity of a positive endemic equilibrium $(S^*, I^*, R^*) > 0$ on the attracting invariant plane $S + I + R = b/d$ is **exactly $3$**.*

1. **Lower bound ($\ge 3$):** There exists a biologically valid parameter point with an endemic weak focus of order $3$ ($L_1 = L_2 = 0$, $L_3 < 0$, nondegenerate $2\times 2$ Jacobian $\det D(L_1, L_2) \neq 0$), certified via a 2D interval-Krawczyk proof in 60-digit `mpmath.iv` arithmetic.
2. **Upper bound ($\le 3$):** The system $L_1 = L_2 = L_3 = 0$ has **no** biologically valid solution anywhere on the Hopf manifold $\mathcal{B}$. Consequently, no endemic equilibrium of this model can undergo a degenerate Hopf bifurcation of codimension $\ge 4$ (producing $4$ small-amplitude limit cycles from a single weak focus).

---

## 1. Exact Reduction to a Planar Polynomial System

Since $(S + I + R)' = b - d(S + I + R)$, all trajectories approach the globally attracting invariant plane $S + I + R = N := b/d$, on which $R = N - S - I$. Substituting $R$ yields the exact 2D system in $(I, S)$.

Without loss of generality (and corresponding to valid unscaled parameters of the 3D model), rescale time by $d + \mu = 1$ and state variables by $I^* = 1$. Multiplying the planar vector field by the strictly positive denominator $D(I) = 1 + \beta I + \alpha I^2$ preserves phase portraits, equilibrium stability, and the exact multiplicity of any weak focus.

Define the shifted coordinates $u = I - 1$, $v = S - S^*$ and the dimensionless Hopf parameters:
$$
p = d + \delta > 0, \qquad q = \delta \in (0, p), \qquad d = p - q \in (0, 1), \qquad \mu = 1 - d = 1 + q - p \in (0, 1),
$$
together with the Taylor coefficients of $D(1 + u) = D_0 + D_1 u + D_2 u^2$:
$$
D_0 = 1 + \beta + \alpha > 0, \qquad D_1 = \beta + 2\alpha, \qquad D_2 = \alpha > 0,
$$
which satisfy $D_0 - D_1 + D_2 = 1$ and $S^* = D_0 / k > 0$, $R^* = \mu / p > 0$, $b = d(S^* + 1 + R^*) > 0$.

At $(u, v) = (0, 0)$, the Jacobian of the polynomialized system has trace
$$
\operatorname{tr}(J) = -D_1 - (p D_0 + k) = 0 \iff D_1 = -(p D_0 + k),
$$
which eliminates $D_1$ and expresses $D_2 = 1 - (1 + p) D_0 - k$. The determinant is
$$
\omega^2 := \det(J) = D_0 \big(k(1 + q - p) - p^2 D_0\big) > 0.
$$
The positivity condition $\beta > -2\sqrt{\alpha}$ is equivalent to $D_0 > (1 - \sqrt{D_2})^2$. Thus the biologically feasible Hopf manifold $\mathcal{B}$ in $(p, q, D_0, k)$ is defined by:
$$
p > 0, \quad q \in (0, p), \quad 1 + q - p \in (0, 1), \quad D_0 > (1 - \sqrt{D_2})^2, \quad k > 0, \quad D_2 = 1 - (1+p)D_0 - k > 0, \quad k(1+q-p) > p^2 D_0.
$$
From $\mu = 1 + q - p < 1$, every point in $\mathcal{B}$ satisfies $k > p^2 D_0$, hence
$$
(1 - \sqrt{D_2})^2 < D_0 < \frac{1 - D_2}{1 + p + p^2}, \qquad \sqrt{D_2} > \frac{p}{2 + p}, \qquad D_2 \in (0, 1).
$$

---

## 2. Exact Symbolic Lyapunov Constants ($\omega^2$-Parity Recursion)

Putting the system in Poincaré normal form $\dot{x} = -y + P(x,y)$, $\dot{y} = x + Q(x,y)$ via $x = u$, $y = -((p D_0 + k) u + k v)/\omega$, $\tau = \omega t$, we solve $\dot{H} = \sum_{m=1}^{3} L_m (x^2 + y^2)^{m+1} + O(r^9)$ with $H_2 = \tfrac{1}{2}(x^2 + y^2)$ over $\mathbb{Q}[p, q, D_0, k]$.

Because every monomial $x^{d-j} y^j$ in $P, Q, H$ carries a fixed parity in $\omega^{-1}$, scaling by $\omega^{2k - 4 - (j \bmod 2)}$ eliminates $\omega$ completely and yields exact polynomials
$$
\hat{L}_1 = \omega^3 L_1 \text{ (38 terms)}, \qquad
\hat{L}_2 = \omega^7 L_2 \text{ (354 terms)}, \qquad
\hat{L}_3 = \omega^{11} L_3 \text{ (1,463 terms)} \quad \in \mathbb{Q}[p, q, D_0, k].
$$
`run.py` recomputes $\hat{L}_1, \hat{L}_2, \hat{L}_3$ from scratch and directly verifies $\nabla H \cdot (-y + P, x + Q) = \sum_{m=1}^3 L_m (x^2+y^2)^{m+1} + O(r^9)$ to $< 10^{-42}$ at 50 digits of precision.

---

## 3. Lower Bound ($\ge 3$): 2D Interval-Krawczyk Certificate

Fixing $p = 7/100$ and $q = 1/50$ (so $d = 1/20$, $\mu = 19/20$, $\delta = 1/50$), `run.py` computes a 60-digit interval box $B = [D_0^* \pm 10^{-25}] \times [k^* \pm 10^{-25}]$ around
$$
D_0^* \approx 0.923464812277374, \qquad k^* \approx 0.0100960428944309,
$$
and verifies in `mpmath.iv` (60 dps):
1. **Existence & uniqueness:** The 2D Krawczyk operator satisfies $K(B) \subset \operatorname{int}(B)$ for $(\hat{L}_1, \hat{L}_2) = (0, 0)$.
2. **Order 3 & nondegeneracy:** $\hat{L}_3(B) < 0$ strictly and $0 \notin \det D_{D_0, k}(\hat{L}_1, \hat{L}_2)(B)$.
3. **Biological validity:** All ten quantities $b, d, k, \delta, \mu, \alpha, \beta + 2\sqrt{\alpha}, S^*, R^*, \omega^2$ are strictly positive on $B$.

---

## 4. Upper Bound ($\le 3$): Exact Algebraic Reductions & Certified Covering

### 4.1 Exact $\mathbb{Q}$-Polynomial Identities (Verified Symbolically in `run.py`)

1. **Linearity in $q$:** $\hat{L}_1(p, q, D_0, k) = A(p, D_0, k) + q \, B(p, D_0, k)$, with $k \mid B$.
2. **Case 0 ($B = 0$) is impossible:**
   $$
   \operatorname{Res}_k(A, B/k) = -\frac{1}{32768}\, p^4 D_0^3 (1 - D_0)(2 + p)^3 < 0 \quad \text{on } \mathcal{B}.
   $$
   Hence $B \neq 0$ and $q = -A / B$ is uniquely determined on $\hat{L}_1 = 0$.
3. **Exact Hopf determinant sign identity on $\hat{L}_1 = 0$:**
   $$
   8\big(k(A + (p - 1)B) + p^2 D_0 B\big) = -p D_0 D_2 k \big(p(1 - D_2) - 2 D_2\big).
   $$
   Substituting $q = -A/B$ into $\omega^2 = D_0(k(1 + q - p) - p^2 D_0)$ gives $\omega^2 > 0 \iff B \cdot \big(p(1 - D_2) - 2 D_2\big) > 0$.
4. **Exact factorization of the $q$-resultants:**
   Eliminating $q$ via $R_{1m} = \operatorname{Res}_q(\hat{L}_1, \hat{L}_m)$ and substituting $k = 1 - (1 + p)D_0 - D_2$ reveals exact nonvanishing factors:
   $$
   R_{12} = p^3 D_0^4 k^3 D_2^3 \big(p(1 - D_2) - 2 D_2\big)^2 \cdot R_{12,\text{true}}(p, D_0, D_2),
   $$
   $$
   R_{13} = p^4 D_0^6 k^5 D_2^4 \big(p(1 - D_2) - 2 D_2\big)^2 \cdot R_{13,\text{true}}(p, D_0, D_2),
   $$
   where $R_{12,\text{true}}$ has **only 18 terms** (degree $(2,2,3)$) and $R_{13,\text{true}}$ has **134 terms** (degree $(6,4,8)$). Since $p, D_0, k, D_2 > 0$ and $p(1 - D_2) - 2 D_2 \neq 0$ (as $\omega^2 > 0$), any solution to $L_1 = L_2 = L_3 = 0$ in $\mathcal{B}$ must satisfy
   $$
   R_{12,\text{true}} = 0, \qquad R_{13,\text{true}} = 0, \qquad B\big(p(1 - D_2) - 2 D_2\big) > 0, \qquad A \cdot (A + p B) < 0 \text{ (from } q \in (0, p)\text{)}.
   $$

### 4.2 Complete Certified 8-Chart Partition of $\mathcal{B}$

Every point of $\mathcal{B}$ falls into at least one of the following eight regions, each certified empty of solutions to $L_1 = L_2 = L_3 = 0$:

| Chart | Region of $\mathcal{B}$ | Method & Quantity Certified | Boxes | Time |
| :--- | :--- | :--- | ---: | ---: |
| **Chart 1** | $p \ge 6$ | Pure `mpmath.iv` (30 dps), $\hat{L}_1 > 0$ | 303 | 0.39s |
| **Chart A** | $p \in [0.15, 6], \; D_2 \in [0.5, 1)$ | Blow-up $y = 1 - D_2, D_0 = y\eta$; $R_{12,\text{true}} \neq 0$ | 1,069 | 0.01s |
| **Chart B** | $p \in [0.20, 6], \; D_2 \in (0, 0.5]$ | $R_{12,\text{true}} = 0$ incompatible with $\omega^2 > 0, q \in (0, p)$ | 15,175 | 0.08s |
| **Chart C1** | $p \in (0, 0.20], \; D_2 \le p^2, \; k + D_2 \le 5 p^2$ | Blow-up $D_2 = p^2 d_{2t}, D_0 = \frac{1-p^2 w}{1+p}$; $R_{12,\text{true}} = R_{13,\text{true}} = 0$ empty | 11,463 | 0.25s |
| **Chart C2** | $p \in (0, 0.20], \; D_2 \le p^2, \; k + D_2 \ge 5 p^2$ | Blow-up $p = z v, k + D_2 = z v^2$; $R_{12,\text{true}} = 0, q \in (0,p)$ empty | 487 | 0.03s |
| **Chart C3-in-a** | $p \in (0, 0.20], \; D_2 \in [p^2, \min(25p^2, 0.60)], \; k + D_2 \le 30 p^2$ | Blow-up $(p, w, d_{2t})$; $R_{12,\text{true}} \neq 0$ | 5,855 | 0.01s |
| **Chart C3-in-b** | $p \in (0, 0.20], \; D_2 \in [p^2, \min(25p^2, 0.60)], \; k + D_2 \ge 30 p^2$ | Blow-up $(z, v, d_{2t})$; $R_{12,\text{true}} \neq 0$ | 4,265 | 0.02s |
| **Chart C3-outer** | $p \in (0, 0.20], \; D_2 \in [25 p^2, 1)$ | Exact convexity identity + `mpmath.iv` (30 dps), $R_{12,\text{true}} < 0$ | 41 | <0.01s |

**Completeness check:** For $p \in (0, 0.20]$ and $D_2 \in [p^2, 25 p^2]$, if $D_2 > 0.60$ then $25 p^2 > 0.60 \implies p > \sqrt{0.024} > 0.1549 > 0.15$ and $D_2 > 0.50$, which is already covered by Chart A. On Chart C3-outer, with $y = 1 - D_2$ and $D_0 = (y - k)/(1 + p)$, we verify the exact $\mathbb{Q}$-identity $24576(1+p)^2 R_{12,\text{true}} = K_0 + K_1 k + K_2 k^2$ with $K_2 > 0$ (strictly convex in $k$), $K_0 < 0$ (since $2p^2 D_2 y(3+D_2) \ge 150 p^4 y > 2 p^4 y^3$), and at the upper endpoint $k_{\max} < 2s(1-s)$ ($s = \sqrt{D_2} \ge 5p$, $\lambda = p/s \in (0, 0.20]$), $K_1 + 2s(1-s)K_2 = s^3(-12s + \lambda G(\lambda, s)) < 0$ with $G(\lambda, s) < 0$ certified on $[0, 0.20] \times [0, 1]$ by `mpmath.iv`.

### 4.3 Rigorous Floating-Point Error Accounting

In Charts A, B, C1, C2, C3-in-a, and C3-in-b, polynomial enclosures use centered-form mean-value evaluation $P(B) \subseteq P(m) + \sum_i |\nabla_i P(B)| \cdot r_i$ in IEEE-754 `float64` with explicit outward rounding (`u = 2^{-53}`): exact `Fraction` coefficient rounding radii `c_rad`, Higham $\gamma$-bounds for BLAS dot products, multiplicative `(1 ± k u)` safety margins on all powers and feasibility bounds, `+ 1e-300` subnormal guards, and `np.nextafter(..., ±inf)` on final interval endpoints. Chart 1, Chart C3-outer, and the lower-bound Krawczyk proof use pure `mpmath.iv` arbitrary-precision interval arithmetic.

---

## 5. Reproduction

```bash
python3 -I run.py
```

Total runtime: **~9–10 seconds** (using only Python 3.12 stdlib, `numpy`, and `mpmath`).

## References

- M. Lu, J. Huang, S. Ruan & P. Yu (2021), *Global analysis of an SIRS epidemic model with a generalized nonmonotone and saturated incidence rate*, J. Differential Equations **267**(3), 1859–1898.
- P. Yu, Y. Tang & Y. Zeng (2026), *Limit cycles in epidemic models with nonmonotone incidence rates*.
