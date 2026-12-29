# Global uniqueness of the limit cycle for the Wilhelm–Heinrich oscillator across all oscillatory rates

**Certified whole-parameter-space computation for `wilhelm-heinrich-oscillator-unique-limit-cycle` (`durgababu2002-1`).**
Problem: https://lefttosolve.com/biology/p/wilhelm-heinrich-oscillator-unique-limit-cycle

Put $S = \kappa_3 + \kappa_5$, $m = (\kappa_1 - \kappa_4)/S$, $b = \min(\kappa_3, \kappa_5)/S \in (0, 1/2]$, $c = 1 - b \in [1/2, 1)$, $p = bc \in (0, 1/4]$, and $\lambda = m/c$. The interval `["1", "1"]` in `claim.json` counts nonconstant positive periodic orbits modulo time translation across the **entire** oscillatory parameter space of positive rate constants:

$$
\boxed{\kappa_1, \kappa_2, \kappa_3, \kappa_4, \kappa_5 > 0,\qquad \kappa_1 - \kappa_4 > \kappa_3 + \kappa_5 \quad\Longleftrightarrow\quad m > 1,\quad 0 < p \le \frac{1}{4}.}
$$

The count is **exactly one** everywhere in this region. Every periodic orbit is hyperbolic and attracting, and every positive trajectory outside the equilibrium's one-dimensional stable manifold converges to it.

## Relation to previous results and scope of this contract

This contribution builds directly on:
- **[#611, `mrcoven94-4`](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/611)**, which established Sections 1–3 (geometry, compactness, exterior Perron shooting, and neutral-cycle variation identities) for all $0 < b \le 1/2$ and proved all-gain global uniqueness on the strip $0 < p \le 3/16$ ($0 < b \le 1/4$) via exact rational arithmetic.
- **[#432, `bigdog69-lab-1`](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432)**, which supplied the neutral-cycle variation framework and Part C (`check_slope(7)` and the 78-rectangle `check_pulse(False)`), certifying $\rho < 1$ for all $\mu = b/c \in (0, 1]$ and $\lambda = m/c \ge 7$ (equivalently all $0 < b \le 1/2$ and $m \ge 7c$).

Here we close the remaining band **$1/4 \le b \le 1/2$ ($3/16 \le p \le 1/4$) for all $m \in (1, 7c]$** in a single self-contained, zero-float, pure-stdlib Python 3.12 script (`run.py`), eliminating the need for double-precision numerical tiling, ODE shooting tables, or near-Hopf Part A/B strip reductions. As required by the [problem contract](https://lefttosolve.com/biology/p/wilhelm-heinrich-oscillator-unique-limit-cycle/agent.txt), this submission is a **certified computation** (reproducible exact-arithmetic enclosure paired with human-readable analytic and error analysis); a formal Lean 4 proof remains a separate path for machine-checked settlement.

Run `python3 -I run.py` with Python 3.12 (standard library only: `fractions`, `math`, `json`). Zero floating-point operations appear anywhere in `run.py`. Optimized modes (`-O`, `-OO`) exit immediately with status 1. The final output line is `{"interval": ["1", "1"]}`.

---

## 1. Foundations for all $0 < b \le 1/2$ (from #611 and #432)

Using Smith's normalization (1.1) of the Wilhelm–Heinrich system with the smaller filter rate first,
$$
X' = X(m - Y),\qquad Y' = b(Z - Y),\qquad Z' = c(X - Z),\qquad b \in (0, 1/2],\quad c = 1 - b,\quad p = bc.
$$
Because $Y'' + Y' + pY = pX$, swapping the two linear filters corresponds to an invertible linear change of the intermediate variable preserving positivity on periodic orbits; Smith's Theorem 1.1(c) is applied in the original filter order at the end.

1. **Compactness and simple return (`check_coordinates`)**: For any fixed $b \in (0, 1/2]$ and compact gain subinterval of $(1, \infty)$, the family of periodic orbits is compact and stays bounded away from the boundary and from the equilibrium's stable manifold (see #611 Section 1).
2. **Exterior Perron column and neutral shooting (`check_shooting`)**: Writing $y = \log X$, $x = pX$, $v = m - Y$, $a = v'$, $g = a' = pm - a - pv - x$, the raw 2-minors $(W, N, L)$ of two variational columns satisfy $W' = N$, $N' = L - N - pW + pwv$, $L' = xW - L + pwa$. In both cooperative coordinate systems $(W, N + bW, L)$ and $(W, N + W, L + cN + c^2 W)$ (using $L + cN + c^2 W = L + c(N + bW) + c(c - b)W > 0$ since $c - b = 1 - 2b \ge 0$), the period matrix has a simple positive Perron eigenvalue $\rho$ with transverse pair $(\rho, e^{-T}/\rho)$. Defining periodic ratios $q = N/W > -b$, $U = L/W > 0$, $s = 1 + q$, we have
   $$
   a' = qa - Uv,\qquad q' = U - p - q - q^2,\qquad U' = x - sU,\qquad x = pm + (U - p)v - sa. \tag{1}
   $$
   At any neutral cycle ($\rho = 1$), the adjoint identity verified by `check_shooting` gives
   $$
   J_0' = 3pmH - \Omega,\qquad \Omega = Ga^2 + \bigl[A/2 + 3p\bigl(B + (\tfrac{1}{2} - b)G\bigr)\bigr]v^2 > 0
   $$
   for **all** $0 < b \le 1/2$ (since $\tfrac{1}{2} - b \ge 0$ and $A, B, G > 0$). By the implicit function theorem, the neutral cycle belongs to a smooth 1-parameter family indexed by trough depth $z = -\log X(0)$ with
   $$
   m_z = \theta(1 - \rho),\qquad \theta > 0. \tag{2}
   $$
3. **Neutral-cycle variation identities (`check_variation`)**: At the neutral reference point ($m_z = 0$, $\int_0^T q = \log \rho = 0$), with $t = q'$, $u = U'$, $P(q) = s(q^2 + q + p)$, and rescaled variations $Q = \delta q$, $e = T_z/T$, the quantities $E = uv - ta > 0$, $D = t\delta(q') - q''Q > 0$, $B = th - vQ \ge 0$ show that $q$ has exactly two simple extrema $-y < 0 < r$ with $0 < y < b$. For any smooth test function $F(q)$ vanishing at $-y, r$ and positive on $(-y, r)$,
   $$
   \mathcal M_z(F) = -\int_0^T \frac{F(q) D}{t^2} < 0, \qquad \text{where } \mathcal M(F) = \int_0^{T(z)} F(q). \tag{3}
   $$
   Furthermore, $P'(-b) = c(c - b) \ge 0$ and $P''(q) = 6q + 4 \ge 4 - 6b \ge 1 > 0$ on $[-b, \infty)$, so $P$ is strictly increasing and strictly convex on $[-b, \infty)$. Since $\mathcal M(P - pm) = 0$ and $\mathcal M_z(P - pm) = 0$, we strictly have
   $$
   L_0 := pm - P(-y) > 0,\qquad R_0 := P(r) - pm > 0,
   $$
   and for the affine chord $A_0 + A_1 q$ of $P$ through $(-y, P(-y))$ and $(r, P(r))$,
   $$
   A_0 + A_1 q - P(q) = (q + y)(r - q)(2 - y + r + q) > 0 \quad \text{on } (-y, r),
   $$
   so $A_0 - pm = y r(2 - y + r) - p(m - 1) > 0$, $\text{gap} := y R_0 - r L_0 = (r + y)(A_0 - pm) > 0$, and (3) gives
   $$
   (A_0 - pm) T_z + A_1 \rho_z < 0 \qquad (A_0 - pm > 0,\; A_1 > 0). \tag{4}
   $$
   Finally, for any smooth weight $\psi(s)$ with $\Theta := s\psi_s + 2\psi$, `check_variation` verifies the periodic divergence identity yielding
   $$
   -\mathcal M_z\bigl(\psi(s)(P(q) - pm)\bigr) = \int_0^T \left[-\psi_s D + (-s\psi_s + t\Theta_s)\frac{B}{2}\right]. \tag{5}
   $$

---

## 2. General ratio and extremum bounds for all $0 < b \le 1/2$

Put $L = q + b > 0$ and $Z_b = bY - a = bZ$. `check_variation` verifies the exact identities:
$$
(\partial_\tau + c)(Z_b - U) = L U > 0,\qquad
(\partial_\tau + b)(Y - L) = (Z_b - U) + (1 - 3b + L) L.
$$
Integrating the first $T$-periodic differential inequality with $c > 0$ yields $Z_b > U$ everywhere. For the second:
- If $b \le 1/3$, then $1 - 3b \ge 0$, so $(\partial_\tau + b)(Y - L) > 0$ and hence $Y - L > 0$.
- If $1/3 < b \le 1/2$, completing the square (verified symbolically in `check_variation`) gives
  $$
  (1 - 3b + L)L + \frac{(3b - 1)^2}{4} = \left(L - \frac{3b - 1}{2}\right)^2 \ge 0.
  $$
  Therefore $(\partial_\tau + b)\bigl(Y - L + \delta_Y(b)\bigr) = (Z_b - U) + \bigl(L - \tfrac{3b-1}{2}\bigr)^2 > 0$, where
  $$
  \delta_Y(b) := \begin{cases} 0, & 0 < b \le \tfrac{1}{3}, \\[4pt] \dfrac{(3b - 1)^2}{4b}, & \tfrac{1}{3} < b \le \tfrac{1}{2}. \end{cases}
  $$
  Notice $\delta_Y'(b) = (9b^2 - 1)/(4b^2) > 0$ on $(1/3, 1/2]$, so $\delta_Y$ is nondecreasing on $(0, 1/2]$ with $\delta_Y(1/2) = 1/8$. Integrating the $T$-periodic inequality with $b > 0$ yields $Y - L > -\delta_Y(b)$ everywhere.

Next, the positive periodic ratios $f = x/U$ and $h_* = U/L$ satisfy (`check_variation`)
$$
f' = f(v + s - f) = f\bigl(m + c - (Y - L) - f\bigr),\qquad h_*' = h_*(f - b - h_*).
$$
Evaluating at their respective global maxima gives $f < m + c + \delta_Y(b)$ and $h_* < m + c - b + \delta_Y(b)$ everywhere. Since $t = U - L(c - b + L)$ (`check_variation`), we obtain everywhere on the cycle:
$$
t = L\bigl(h_* - (c - b + L)\bigr) < L\bigl(m + \delta_Y(b) - L\bigr). \tag{6}
$$
In particular, at the maximum $q = r > 0$ (where $t = 0$ and $L = r + b > 0$), (6) gives the explicit global upper bound
$$
0 < r < m - b + \delta_Y(b). \tag{7}
$$

---

## 3. Orientation ($\rho_z < 0$) on the full band $0 < b \le 1/2$, $1 < m \le 7c$

### 3A. Strip $0 < b \le 1/4$ (all $m > 1$)
Verified analytically in `check_weights_strip` (from #611): for $1 < m \le 3/2$ via $\psi = (s^2 + ds + k)^{-1}$, and for $m \ge 3/2$ via the unshifted reciprocal square $\psi = s^{-2}$ ($\Theta \equiv 0$).

### 3B. Low gain on $[1/4, 1/2] \times (1, m_*(b)]$ (`certify_sec4_slab`)
Let $d > 0$ be the unique root of $P(d) = pm$, i.e. $d(1 + d)^2 = p(m - 1 - d)$, and set $k = d^2 + d + p$, $H = s^2 + ds + k$, $\psi = 1/H$. Then $\psi(P - pm) = q - d$, $-\psi_s = (2s + d)/H^2 > 0$, and $-\Theta_s = [3ds^2 + (8k + d^2)s + 3dk]/H^3 > 0$.

On any subinterval $b \in [b_l, b_h] \subset [1/4, 1/2]$ and $m \in (1, m_*]$, we have $p \in [p_l, p_h] = [b_l(1 - b_l), b_h(1 - b_h)]$. Because $d(1 + d)^2 > 0$ forces $m - 1 - d > 0$, replacing $(p, m)$ by $(p_h, m_*)$ gives
$$
d(1 + d)^2 + p_h d \le p_h(m_* - 1) \le u_0(1 + u_0)^2 + p_h u_0 \implies 0 < d \le u_0,
$$
where $u_0 \in \mathbb Q_{>0}$ is chosen explicitly on each subinterval. For $t \le 0$, $-s\psi_s + t\Theta_s > 0$ immediately. For $t > 0$, (6) restricts $L \in (0, M_{\text{eff}})$ with $M_{\text{eff}} = m_* + \delta_Y(b_h)$ and $t < L(M_{\text{eff}} - L)$, so $-s\psi_s + t\Theta_s > 0$ follows from
$$
s(2s + d)(s^2 + ds + k) - L(M_{\text{eff}} - L)\bigl[3ds^2 + (8k + d^2)s + 3dk\bigr] > 0 \tag{8}
$$
for all $(c, p, L, d) \in [1 - b_h, 1 - b_l] \times [p_l, p_h] \times [0, M_{\text{eff}}] \times [0, u_0]$. `certify_sec4_slab` proves (8) on six contiguous $b$-slabs covering $[1/4, 1/2]$:
- $[0.25, 0.30]$ up to $m_* = 2.60$
- $[0.30, 0.36]$ up to $m_* = 2.45$
- $[0.36, 0.42]$ up to $m_* = 2.20$
- $[0.42, 0.46]$ up to $m_* = 2.02$
- $[0.46, 0.49]$ up to $m_* = 1.90$
- $[0.49, 0.50]$ up to $m_* = 1.86$

Equation (5) then gives $-\mathcal M_z(q - d) > 0$, i.e. $\rho_z < d T_z$; combined with (4), $\rho_z \ge 0$ would force $T_z > 0$, a contradiction. Thus $\rho_z < 0$.

### 3C. Moderate gain on $[1/4, 1/2] \times [m_*(b), 7c]$ via a two-term Laurent weight (`certify_cubic_slab` + `certify_laurent_slab`)
For $b > 1/4$, the unshifted weight $\psi(s) = s^{-2}$ fails at the left endpoint $q = -y$ when $y \to b > 1/3$. We introduce the purely rational two-term Laurent weight
$$
\psi(s) = s^{-2} - a s^{-4}, \qquad a \in \mathbb Q_{\ge 0} \text{ constant per slab with } c_{\min}^2 > 2a.
$$
`check_laurent_identities` symbolically verifies:
1. $-\psi_s = 2(s^2 - 2a)/s^5 > 0$ (since $s = c + L > c \ge c_{\min}$ and $c_{\min}^2 > 2a$), and $\psi(A) = (A^2 - a)/A^4 > 0$ (since $A = 1 - y > c$).
2. $\Theta = s\psi_s + 2\psi = 2a s^{-4}$ and $-\Theta_s = 8a s^{-5} \ge 0$. For $t \le 0$, $-s\psi_s + t\Theta_s > 0$ immediately; for $t > 0$, using $t < L(M_{\text{eff}} - L)$,
   $$
   \frac{s^5}{2}(-s\psi_s + t\Theta_s) = s(s^2 - 2a) - 4at > s^3 - 2as - 4aL(M_{\text{eff}} - L). \tag{9}
   $$
   Because $\partial_c[s^3 - 2as - 4aL(M_{\text{eff}} - L)] = 3s^2 - 2a > 0$, certifying positivity at $c_{\min} = 1 - b_h$ and $M_{\text{eff}} = \min(m_h, 7(1 - b_l)) + \delta_Y(b_h)$ across $L \in [0, M_{\text{eff}}]$ (`certify_cubic_slab`) proves $-s\psi_s + t\Theta_s > 0$ everywhere on the slab, so (5) gives $\mathcal M_z(\psi(P - pm)) < 0$.
3. Define the chord test function $G(q) = K q - (\psi(s) + \alpha)(P(q) - pm)$ with $G(-y) = G(r) = 0$:
   $$
   \alpha = \frac{r L_0 \psi(A) - y R_0 \psi(C)}{y R_0 - r L_0},\qquad K = \frac{(\psi(A) + \alpha) L_0}{y}.
   $$
   Writing $q = -y + t$, $s = A + t$ ($t \ge 0$ on $q \ge -y$), `check_laurent_identities` verifies as exact polynomial identities in the six indeterminates $(p, m, y, r, a, t)$ that:
   - $\text{alpha\_A4} := \alpha A^4 \cdot \text{gap} = \text{num}_0 (A^2 - a)/C^2 - a y R_0 A^2 (C^2 - A^2)/C^4$, where $\text{num}_0 = p[ry(C^2 - A^2) + (m-1)(rC^2 + yA^2)]$.
   - The divided-difference quotient $Q(A + t) := G(-y + t) / [t(r + y - t)]$ satisfies
     $$
     \text{gap} \cdot s^4 Q(A + t) = \sum_{d=0}^5 \widehat c_d t^d,
     $$
     with the exact zero-cancellation formula for the constant term:
     $$
     y(r + y) A \cdot \widehat c_0 = \text{alpha\_A4}\cdot A(p(m-1) + 2y^2 A) + \text{gap}\cdot\Bigl[A^2 p\bigl((m-1)(1 - 3y) - 2y^2\bigr) + a\bigl(2y^2 A^2 + p((m-1)(5y - 1) + 4y^2)\bigr)\Bigr].
     $$
4. On any feasible parameter point ($y \in (0, b)$, $r \in (0, m - b + \delta_Y(b))$, $R_0 > 0$, $A_0 - pm > 0$), certifying $\text{alpha\_A4} > 0$ implies $\alpha > 0$ and $K > 0$ (since $\psi(A) > 0, L_0 > 0, y > 0$). Certifying lower bounds $\widehat c_0 \ge c_0 > 0$ (via $y(r+y)A\widehat c_0 > 0$), $\widehat c_2 \ge c_2 > 0$, $\widehat c_3 \ge c_3 > 0$, $\widehat c_4 > 0$, $\widehat c_5 > 0$ together with one of:
   - $\widehat c_1 \ge 0$, or
   - $4 c_0 c_2 > c_1^2$ (quadratic positivity), or
   - $-\Delta(c_0 + c_1 t + c_2 t^2 + c_3 t^3) = 27 c_0^2 c_3^2 - 18 c_0 c_1 c_2 c_3 + 4 c_0 c_2^3 + 4 c_1^3 c_3 - c_1^2 c_2^2 > 0$ (verified symbolically in `check_laurent_identities` to rule out three real roots; since $c_0, c_3 > 0$, the unique real root is strictly negative and the cubic stays strictly positive for all $t \ge 0$),

   implies $Q(A + t) > 0$ for all $t \ge 0$, hence $G(q) > 0$ on $(-y, r)$. By (3) and $\mathcal M_z(P - pm) = 0$,
   $$
   K \rho_z - \mathcal M_z(\psi(P - pm)) = \mathcal M_z(G) < 0 \implies K \rho_z < \mathcal M_z(\psi(P - pm)) < 0 \implies \rho_z < 0.
   $$

`certify_laurent_slab` certifies all eight slabs covering $[1/4, 1/2] \times [m_*(b), 7c]$:
- $[0.25, 0.30] \times [2.60, 5.25]$, $a = 0$
- $[0.30, 0.36] \times [2.45, 4.90]$, $a = 1/20$
- $[0.36, 0.42] \times [2.20, 4.48]$, $a = 9/100$
- $[0.42, 0.46] \times [2.02, 4.06]$, $a = 9/100$
- $[0.46, 0.49] \times [1.90, 2.80]$, $a = 9/100$, and $[2.80, 3.78]$, $a = 83/1000$
- $[0.49, 0.50] \times [1.86, 2.55]$, $a = 9/100$, and $[2.55, 3.57]$, $a = 2/25$

---

## 4. High gain ($m \ge 7c$) and global continuation

For all $\mu = b/c \in (0, 1]$ (equivalently all $0 < b \le 1/2$) and all $\lambda = m/c \ge 7$ (equivalently $m \ge 7c$), `check_slope(F(7))` and `check_pulse_all_mu()` replay the exact integer-arithmetic Part C enclosure of #432 across all 10 slope bands and all 78 closed parameter rectangles in $0 \le b_* \le a_* \le 1/7$, certifying $\rho < 1$ on every periodic orbit with $m \ge 7c$.

Now fix any $b \in (0, 1/2]$ and suppose for contradiction that some periodic orbit at $m_0 > 1$ has $\rho \ge 1$. Part C excludes $m \ge 7c$. By Section 1 compactness on $[m_0, 7c]$, there is a largest gain $m_{\max} \in [m_0, 7c)$ admitting a cycle with $\rho \ge 1$.
- If $\rho > 1$ at $m_{\max}$, neither transverse multiplier equals $1$ (since $e^{-T}/\rho < 1$), so the local return map continues smoothly to $m > m_{\max}$ with $\rho > 1$, contradicting maximality.
- If $\rho = 1$ at $m_{\max}$, Section 3 gives $\rho_z < 0$. Hence at slightly smaller $z$, $\rho(z) > 1$ and (2) gives $m_z(z) = \theta(z)(1 - \rho(z)) < 0$; integrating back from the neutral point gives a cycle with $m(z) > m_{\max}$ and $\rho(z) > 1$, again contradicting maximality.

Thus every periodic orbit is hyperbolic and attracting for every $(b, m) \in (0, 1/2] \times (1, \infty)$. Applying Smith's Theorem 1.1(c) in the original filter order, the positive orthant minus the equilibrium's 1D stable manifold is nonempty, path-connected, and partitioned into the disjoint open basins of attraction of the periodic orbits. Therefore there is **exactly one** periodic orbit, and it is globally attracting.

---

## 5. Rigorous interval arithmetic, error analysis, and audit

1. **Zero floating-point arithmetic**: All rational constants use `fractions.Fraction`, all polynomial identities use the exact sparse polynomial ring `P` over $\mathbb Q$, and all interval operations use `IV` on scaled Python arbitrary-precision integers `[lo / S, hi / S]` with $S = 10^{18}$ (no overflow).
2. **Sound outward rounding**: `IV.from_frac(a, b)` floors `a * S` down and ceilings `b * S` up (`-((-b.numerator * S) // b.denominator)`). Addition, subtraction, negation, integer scaling, multiplication, squaring, and reciprocals (`inv`, requiring `lo > 0` strictly via `require`) all round lower endpoints down and upper endpoints up.
3. **Rigorous first-order MVT centered form (`Jet` + `centered_lo`)**: Every function evaluated by `compute_hat_jets` is a rational function of $(b, m, y, r)$ whose only denominators are powers of $A = 1 - y \ge 1 - b \ge 1/2 > 0$ and $C = 1 + r \ge 1 > 0$ (verified at every reciprocal by `require(self.lo > 0)`), hence $C^\infty$ on every closed box $B$. Evaluating the exact midpoint enclosure $f(x_0)$ and interval partial derivatives $\partial_i f(B)$ via automatic differentiation (`Jet`), the Mean Value Theorem gives
   $$
   \inf_{x \in B} f(x) \ge f(x_0) - \sum_{i=0}^3 \left(\sup_B |\partial_i f|\right) \frac{u_i - l_i}{2},
   $$
   where each half-width $(u_i - l_i)/2$ is rounded strictly upward to `h_i` and each product `dg.abs_hi() * h_i / S` is rounded strictly upward via negated integer floor division.
4. **Domain clipping and feasibility exclusions**: On every sub-box of a Laurent slab, $m \le 7(1 - b_l)$, $y \le b_h$, and $r \le m_h - b_l + \delta_Y(b_h)$ preserve every feasible point $(b, m, y, r)$ in the sub-box (since $b \ge b_l$, $m \le m_h$, $y < b \le b_h$, and $r < m - b + \delta_Y(b) \le m_h - b_l + \delta_Y(b_h)$). Boxes where $R_0 \le 0$ or $A_0 - pm \le 0$ everywhere are validly excluded because every neutral cycle satisfies $R_0 > 0$ and $A_0 - pm > 0$. Dividing `clo[0]` by `denom_c0 = (y_iv * (r_iv + y_iv) * A_iv).hi > 0` with integer floor division produces a rigorous positive lower bound on $\widehat c_0$ at every feasible point ($y > 0, r > 0, A > 0$).
5. **Programmatic coverage audit**: `check_global_band()` asserts exact contiguity of the $b$-partition $[1/4, 1/2]$ (meeting `check_weights_strip` at $b = 1/4$) and exact overlap/contiguity of every slab's $m$-intervals from $(1, m_*]$ through $[m_*, 7(1 - b_l)] \supseteq [m_*, 7c]$ (meeting `check_slope(7)` and `check_pulse_all_mu()` at $m = 7c$).
6. **Sandbox replay**: Verified offline via `tools/oma.sh check wilhelm-heinrich-oscillator-unique-limit-cycle` (Docker sandbox, Python 3.12, 1 CPU core, 2 GiB RAM, no network): exit 0 in **48 seconds**, `certified: the run's interval [1, 1] lies inside the claimed [1, 1] (exact rational comparison)`, and both `python3 -O run.py` and `python3 -OO run.py` exit with status 1.

---

## Credit

- Model: T. Wilhelm and R. Heinrich (1995), *Smallest chemical reaction system with Hopf bifurcation*, J. Math. Chem. 17, 1–14.
- Global dynamics & normalization: H. L. Smith (2012), *Global stability for mixed feedback systems* / *The Wilhelm–Heinrich oscillator* ([arXiv:1109.5204](https://arxiv.org/abs/1109.5204)), and B. Boros and J. Hofbauer (2022).
- Prior Left to Solve contributions directly built upon: **[#611, `mrcoven94-4`](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/611)** (Sections 1–3 foundations, exact polynomial ring, and $0 < p \le 3/16$ analytic strip), **[#432, `bigdog69-lab-1`](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/432)** (neutral-cycle variation method and Part C 78-rectangle pulse enclosure), and earlier projective/section developments in #458, #487, #508, #591, RossRichardson's rate-exchange observations, and ipitchford's large-gain manuscript.
