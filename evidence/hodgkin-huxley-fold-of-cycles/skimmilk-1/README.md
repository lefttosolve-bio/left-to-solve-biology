# Computer-Assisted Proof of the Fold of Periodic Orbits in the 1952 Hodgkin–Huxley Equations (`hodgkin-huxley-fold-of-cycles`)

## Certified Result

- **Certified interval (`claim.json`):** `["6.260321274513", "6.260321274514"]` (width $10^{-12}$, strictly inside $(6.0, 6.5)\,\mu\text{A/cm}^2$ at $E_l = 10.613\text{ mV}$; internal Krawczyk enclosure $[6.260321274513722,\, 6.260321274513723]$, width $8.042\times 10^{-16}$).
- **Minimal period of the fold orbit:** $T^* \in [19.8952406,\, 19.8952407]\text{ ms}$ (center crossing $T(z_0) = 19.8952407125219306\text{ ms}$).
- **Runtime & verification:** Self-contained single-core Python 3.12 (`numpy`, `mpmath`, standard library only; zero network, zero external solvers), taking **about 1 to 2 minutes on a single CPU core** (78 s native, 104 s in the 1-CPU / 2 GB Docker sandbox — well under the 10-minute limit) under `python -I -B run.py`, `tools/physics_claim.py`, and `tools/biology_evidence_check.py`.

## Problem Statement

Consider the 1952 space-clamped Hodgkin–Huxley system ($C = 1$, $\bar g_{Na} = 120$, $E_{Na} = 115$, $\bar g_K = 36$, $E_K = -12$, $\bar g_l = 0.3$, $E_l = 10.613$):
$$\begin{aligned}
\dot u &= J - 120 m^3 h (u - 115) - 36 n^4 (u + 12) - 0.3 (u - 10.613), \\
\dot m &= \alpha_m(u)(1 - m) - \beta_m(u) m, \\
\dot h &= \alpha_h(u)(1 - h) - \beta_h(u) h, \\
\dot n &= \alpha_n(u)(1 - n) - \beta_n(u) n,
\end{aligned}$$
with
$$\alpha_m(u) = \psi\!\left(\frac{25 - u}{10}\right),\quad \beta_m(u) = 4 e^{-u/18},\quad \alpha_h(u) = 0.07 e^{-u/20},$$
$$\beta_h(u) = \frac{1}{e^{(30-u)/10} + 1},\quad \alpha_n(u) = 0.1\,\psi\!\left(\frac{10 - u}{10}\right),\quad \beta_n(u) = 0.125 e^{-u/80},$$
where $\psi(z) = z / (e^z - 1)$ is extended analytically through $z = 0$ ($\psi(0) = 1$).

Let $P(m, h, n; J)$ be the first-return Poincaré map on the transverse section $\Sigma = \{u = 20\text{ mV},\; \dot u > 0\}$, and define the $6\times 6$ fold system $F(z) = \bigl(P(x, J) - x,\; (DP(x, J) - I_3) v\bigr)$ for $z = (m, h, n, J, v_0, v_2)$ with $x = (m, h, n)$ and $v = (v_0, 1, v_2)^\top$. We prove rigorously that $F(z) = 0$ has a **unique solution $z^* = (m^*, h^*, n^*, J^*, v_0^*, v_2^*)$ inside the Krawczyk box $B = z_0 + [-r_B, r_B]$** (and in fact inside $K(z_0, B) \subset \operatorname{int}(B)$), with fold parameter $J_{\mathrm{LPC}} = J^*$ lying in the certified interval `["6.260321274513", "6.260321274514"]`. At $(x^*, J^*)$, the system possesses a minimal-period periodic orbit $\gamma^*$ undergoing a **nondegenerate saddle-node (fold) bifurcation of periodic orbits**:
1. $x^*$ is a fixed point of the first-return Poincaré map $P(\cdot; J^*)$ with Floquet multiplier $\lambda_1 = 1$ and nonzero right eigenvector $v^* = (v_0^*, 1, v_2^*)^\top$.
2. The multiplier $\lambda_1 = 1$ is strictly simple and the other two nontrivial Floquet multipliers satisfy $|\lambda_2|, |\lambda_3| \le \rho_{\max} < 1$ (transverse asymptotic stability).
3. **Transversality in $J$:** $b := w^{*\top} \frac{\partial P}{\partial J}(x^*, J^*) > 0$ (where $w^{*\top} DP(x^*, J^*) = w^{*\top}$ and $w^{*\top} v^* = 1$).
4. **Nonzero quadratic normal-form coefficient:** $a := \frac{1}{2} w^{*\top} D^2 P(x^*, J^*)[v^*, v^*] < 0$.

By the Lyapunov–Schmidt / saddle-node bifurcation theorem for $C^2$ maps, the local branch of periodic orbits satisfies $J(s) = J_{\mathrm{LPC}} - \frac{a}{b} s^2 + O(s^3)$ with $-a/b > 0$ and leading Floquet multiplier $\lambda_1(s) = 1 + 2as + O(s^2)$. Hence **locally** (near $\gamma^*$ and for $J$ sufficiently close to $J_{\mathrm{LPC}}$), there are no periodic orbits for $J < J_{\mathrm{LPC}}$, while for $J > J_{\mathrm{LPC}}$ exactly two branches exist: one asymptotically stable ($s > 0$, $\lambda_1(s) < 1$ and $|\lambda_{2,3}| < 1$) and one unstable saddle ($s < 0$, $\lambda_1(s) > 1$).

## Proof Architecture Verified by `run.py`

### 1. Exact Linear Rescaling & Removable-Singularity Regularization
- Introducing $U = u / 100$ (exact rational conjugacy verified in `fractions.Fraction`) maps $\Sigma = \{u = 20\}$ to $\{U = 1/5\}$ and balances the $4\times 4$ Jacobian norm by $\sim 80\times$ without altering $P$, $T$, $DP$, $D^2 P$, or any Floquet multiplier.
- Both $\alpha_m(u)$ and $\alpha_n(u)$ cross the removable singularity $z = 0$ ($u = 25$ and $u = 10\text{ mV}$) twice per period. Writing $\psi(z) = 1 / g(z)$ where $g(z) = (e^z - 1)/z = \sum_{m=0}^\infty z^m / (m+1)!$ is entire and strictly positive for all real $z$, `run.py` uses:
  - the direct quotient $z / (e^z - 1)$ whenever $|z| > 0.65$, and
  - the Taylor expansion $g(z_0 + w) = \sum_{r \ge 0} c_r w^r$ with $c_r = \frac{1}{r!}\sum_{j \ge 0} \frac{z_0^j}{j!(r+j+1)}$ plus an explicit geometric tail bound whenever $|z| \le 0.65$.
  Both $\psi'(z)$ and $\psi''(z)$ are obtained from exact algebraic identities without dividing near zero.

### 2. High-Precision $C^1$ Center Evaluation $F(z_0)$
- Starting at an explicit 20-decimal-digit exact rational center $z_0 = (m_0, h_0, n_0, J_0, v_0, v_2) \in \mathbb{Q}^6$, `run.py` integrates **both** the state trajectory (order $p = 18$, truncation cap $10^{-18}$) and the exact point variational flow $V_{\mathrm{pt}}(h)$ (order $q = 14$, remainder cap $10^{-18}$) in 30-digit outward-rounded `mpmath.iv` arithmetic using exact dyadic step sizes $h = h_{\mathrm{num}}/2^{24}$.
- Lagrange remainders and the state-variation defect $|V_{\mathrm{true}}(h) - V_{\mathrm{pt}}(h)| \le D_V$ (via the Mean Value Theorem on $Df$ over the rough enclosure $B_n$ and sparse $D^2 f(B_n)$ bounds) are bounded in conservative midpoint-radius binary64 arithmetic using zero-trust direct forward Picard inclusion checks with explicit positive slack on sparse zeros and a column-pivoted $4\times 4$ QR-Lohner orthogonal frame (`qr_lohner_frame`).
- On the crossing window $[T_-^{(0)}, T_+^{(0)}] = [T_{\mathrm{est}} - 2\times 10^{-6},\, T_{\mathrm{est}} + 2\times 10^{-6}]$, `run.py` verifies $U(T_-^{(0)}) < 1/5 < U(T_+^{(0)})$ and $\dot U > 0$ on the crossing rough enclosure, refines the first-return time $\tau_0$ via 1D interval Newton in 30-digit `mpmath.iv`, and encloses $F(z_0) = \bigl(P(x_0, J_0) - x_0,\; (DP(x_0, J_0) - I_3)v_0\bigr)$.

### 3. Validated $C^2$ Box Integration $DF(B)$ & Minimal-Period Certification
- Over the 6D Krawczyk box $B = z_0 + [-r_B, r_B]$ with $r_B = (2\times 10^{-12}, 2\times 10^{-12}, 2\times 10^{-12}, 2\times 10^{-12}, 2\times 10^{-11}, 2\times 10^{-11})$, `run.py` advances the box center trajectory $(\hat y, J_0)$ in 30-digit `mpmath.iv` (order $p = 14$, adding linear $J$-variation $b^{(J)}_h \cdot J_r$) and propagates the state $y$, the $C^1$ directional variations $M_k = \partial_{x_k}\Phi$ ($k = 1,2,3$) and $w_J = \partial_J \Phi$ (order $q = 8$), and the $C^2$ directional variations $H_k = D^2_x\Phi[e_k, \hat v]$ ($k = 1,2,3$) and $H_J = \partial_J(D_x\Phi\,\hat v)$ in the shared $4\times 4$ QR-Lohner frame via Zgliczyński's $C^2$-Lohner composition:
  $$M_k(t_{n+1}) = A_n M_k(t_n),\qquad w_J(t_{n+1}) = A_n w_J(t_n) + b^{(J)}_n,$$
  $$H_k(t_{n+1}) = A_n H_k(t_n) + \zeta^{(k)}_n,\qquad H_J(t_{n+1}) = A_n H_J(t_n) + \zeta^{(J)}_n.$$
- **Minimal-period proof:** Along every step $[t_{n-1}, t_n] \subset [0, T_-]$, `run.py` certifies continuously on the rough enclosure that: (i) $U(t)$ leaves $1/5$ strictly upward ($\dot U > 0$) to enter $U > 1/5$; (ii) during the downstroke, every step meeting $1/5$ has $\dot U < 0$ strictly; and (iii) once below $1/5$, $U(t) < 1/5$ holds continuously through $T_-$, followed by a unique transverse upward crossing on $[T_-, T_+] = [T_{\mathrm{est}} - 5\times 10^{-8},\, T_{\mathrm{est}} + 5\times 10^{-8}]$ ($U(T_-) < 1/5 < U(T_+)$ and $\dot U > 0$). Thus $\tau(x, J) \in (T_-, T_+)$ is the exact first return time for every $(x, J) \in B$.
- Rigorous crossing-window hulls over $[T_-, T_+]$ are substituted into exact implicit-differentiation formulas to enclose $DP(B)$, $\partial_J P(B)$, $D^2 P(B)[\cdot, v]$, $\partial_J(DP(B))v$, and the full $6\times 6$ Jacobian $DF(B)$ (assembled directly in 30-digit `mpmath.iv`).

### 4. Krawczyk Existence, Uniqueness & Nondegeneracy Certificate
All final checks are carried out in 30-digit outward-rounded `mpmath.iv`:
- **Krawczyk contraction:** With fixed real preconditioner $C \approx \operatorname{mid}(DF(B))^{-1}$, `run.py` certifies $\kappa := \|I_6 - C\,DF(B)\|_\infty < 1$ and $K(z_0, B) = z_0 - C F(z_0) + (I_6 - C\,DF(B))(B - z_0) \subset \operatorname{int}(B)$, proving that $F(z) = 0$ has a unique solution $z^* \in B$ (with $z^* \in K(z_0, B)$) and enclosing $J_{\mathrm{LPC}} = J^*$.
- **Simple multiplier $1$ and transverse stability:** Since $\lambda_1 = 1$ is an exact eigenvalue of $DP(x^*, J^*)$, the remaining two eigenvalues satisfy $\lambda_2 + \lambda_3 = s := \operatorname{tr}(DP) - 1$ and $\lambda_2 \lambda_3 = p := \det(DP)$, whence $|\lambda_2|, |\lambda_3| \le \frac{|s| + \sqrt{s^2 + 4|p|}}{2} \le \rho_{\max} < 1$.
- **Left eigenvector $w^*$, transversality $b$, and quadratic coefficient $a$:** Solving the $3\times 3$ bordered linear system $\bigl((DP^\top - I)_0;\; v^{*\top};\; (DP^\top - I)_2\bigr) w = (0, 1, 0)^\top$ rigorously in `mpmath.iv` (the middle row of $(DP^\top - I)w = 0$ follows identically from $v^{*\top}(DP^\top - I)w = 0$ and $v^*_1 = 1$) yields $W \ni w^*$, from which `run.py` certifies $b = w^{*\top}\frac{\partial P}{\partial J}(x^*, J^*) > 0$ and $a = \frac{1}{2} w^{*\top} D^2 P(x^*, J^*)[v^*, v^*] < 0$.

## Key Technical Bounds (QR-Lohner & $C^2$ Forcing)

To aid line-by-line review of the two core propagation helpers in `run.py`:

- **QR-Lohner frame (`qr_lohner_frame`):** Both $Q_{\mathrm{old}}$ and $Q_{\mathrm{new}}$ (the latter obtained from column-pivoted QR of $A_m Q_{\mathrm{old}}$) are treated as exact binary64 matrices; the QR factorization itself is untrusted and certified a posteriori. Setting $Q^\top := Q_{\mathrm{new}}^\top$ and $G := I_4 - Q^\top Q_{\mathrm{new}}$, `qr_lohner_frame` bounds $\|G\|_\infty \le \eta_q < 10^{-10}$ (including $4 U_{\mathrm{eps}} |Q^\top||Q_{\mathrm{new}}|$ for $4\times 4$ matmul error). By the Neumann series, $Q_{\mathrm{new}}^{-1} = (I_4 - G)^{-1} Q^\top = Q^\top + \Delta$ with $\|\Delta\|_\infty \le \frac{\eta_q}{1-\eta_q}\|Q^\top\|_\infty \le \mathrm{qinv\_rad}$. This gives entrywise $|Q_{\mathrm{new}}^{-1}| \le |Q^\top| + \mathrm{qinv\_rad}$ (`qinv_abs`) and, for any $4\times 4$ matrix $M$, $|(\Delta M)_{ij}| \le \|\Delta\|_\infty \max_k |M_{kj}| \le \mathrm{qinv\_rad}\sum_k |M_{kj}|$. Splitting $Q_{\mathrm{new}}^{-1}(A Q_{\mathrm{old}}) = Q^\top \widehat{MQ} + Q^\top(A Q_{\mathrm{old}} - \widehat{MQ}) + \Delta(A Q_{\mathrm{old}})$ with $\widehat{MQ} = \mathrm{fl}(A_m Q_{\mathrm{old}})$ and $|A Q_{\mathrm{old}} - \widehat{MQ}| \le \mathrm{mq\_rad}$ gives $|Q_{\mathrm{new}}^{-1} A Q_{\mathrm{old}}| \le |\mathrm{fl}(Q^\top \widehat{MQ})| + \mathrm{r\_rad} \le R_{\mathrm{abs}}$ (`r_mat_abs`), with every intermediate sum/product inflated outward by $U_1 = 1 + U_{\mathrm{eps}}$ and $U_{\mathrm{abs}}$.
- **$C^2$ local forcing (`solve_local_c2_zetas`):** On $[0, h]$, each $\zeta$ satisfies $\dot\zeta = Df(y)\zeta + D^2 f(y)[\alpha,\beta]$, $\zeta(0)=0$, where $\beta(t) = V(t)\eta_0$ and $\alpha(t) = V(t)\alpha_0$ (plus $\xi(t)$ for the $J$-derivative). The Taylor jet of $g(t) = D^2 f(y(t))[\alpha(t),\beta(t)]$ is evaluated via sparse $O(q^2)$ bilinear convolution (`eval_d2f_taylor_O2`) at $t=0$ (for the order-$q$ polynomial $\zeta_0,\dots,\zeta_q$) and over the rough enclosure $B$ (yielding $g_{0,\mathrm{abs}} \ge \sup_{[0,h]} |g(t)|$). A direct forward Picard check $h(J_{0,\mathrm{abs}} z_{\mathrm{rough}} + g_{0,\mathrm{abs}}) \le z_{\mathrm{rough}}$ certifies $|\zeta(t)| \le z_{\mathrm{rough}}$ uniformly on $[0, h]$, from which the degree-$(q+1)$ rough-enclosure Taylor recursion bounds the Lagrange remainder by $(|b\zeta_{q+1}| + r_{b\zeta_{q+1}}) h^{q+1}\cdot 1.01$ (added outward with $U_1$ and $U_{\mathrm{abs}}$).

## Rounding Model & Trust Assumptions

- **High-precision layer (`mpmath.iv`, 30 decimal digits, outward-rounded):** Used for all rational constants, trajectory center propagation (`y_hat`), center point variational flow (`V_pt_iv`), crossing-time interval Newton refinement, full $6\times 6$ Krawczyk verification ($\kappa < 1$, $K(z_0, B) \subset \operatorname{int}(B)$), Floquet multiplier bound, bordered left eigenvector, and $b > 0$, $a < 0$ assertions. All `mpmath`-to-binary64 conversion defects are explicitly absorbed into binary64 radii.
- **Binary64 midpoint-radius layer (`U_EPS = 1e-14`, `U_ABS = 1e-300`):** Used for local Taylor remainders, rough Picard enclosures, and QR-Lohner matrix/vector radii. This layer does **not** use hardware directed rounding; instead, every scalar primitive inflates its radius by relative cushion $U_{\mathrm{eps}} = 10^{-14}$ ($\approx 90\times$ IEEE-754 binary64 unit roundoff $u = 2^{-53} \approx 1.11\times 10^{-16}$) plus $U_{\mathrm{abs}} = 10^{-300}$, and every $4\times 4$ matrix product/sum inflates by $4 U_{\mathrm{eps}}$. Soundness of this layer rests on the explicit assumption that IEEE-754 binary64 arithmetic, Python's `math.exp`, and NumPy's $4\times 4$ matrix products and sums incur relative error well below $10^{-14}$ (which holds by roughly two orders of magnitude on standard glibc, macOS, and musl libm / IEEE-754 platforms).

## Verified Diagnostics (`python -I -B run.py`)

```text
[1/4] Center C1 (1327 steps, 42.3s): max |F(z_0)| <= 2.541e-14, T(z_0) in [19.8952407125219306, 19.8952407125219306]
[2/4] Box C2 (1165 steps, 35.3s): minimal period certified on [0, 19.8952406], crossing in [19.8952406, 19.8952407]
[3/4] Krawczyk check: kappa = 2.5421e-01, max(|C*F0|) = 2.869e-14, ratios = [0.0009, 0.0021, 0.0011, 0.0002, 0.0269, 0.0073]
[3/4] Krawczyk PASSED: kappa = 2.5421e-01 < 1, max(|K-z0|/r_B) = 2.6897e-02 < 1
      J_LPC in [6.260321274513722, 6.260321274513723] (width = 8.042e-16)
[4/4] Nondegeneracy PASSED: |lam2|,|lam3| <= 2.564e-03 < 1, b in [0.418965, 0.419018] > 0, a in [-39.796787, -39.697200] < 0 (total 77.7s)
{"interval": ["6.260321274513", "6.260321274514"]}
```
