# Exact Misspecification Geometry, 4-Cell Score-Nullspace Sign Locking, Offspring-Family Blind Spots, and Tail-Split Resolution for Discretised Lea–Coulson Fitting

- **Problem:** [`luria-delbruck-dsd-threshold`](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold) (*Critical values for the mode of the canonical sequence of discretised Lea–Coulson mutant-number laws*)
- **Author:** `@Carson1903` (supplementary research note `Carson1903-5`)
- **Builds-on:** `#4`, `#6`, `#493` (`Carson1903-1`), `#496` (`Carson1903-2`), `#498` (`Carson1903-3`), `#499` (`Carson1903-4`)
- **Desk notes used:** `#6075`, `#6138`, `#6205`, `#6234`, `#6238`, `#6293`, `#6334`, `#6350`
- **Honest scope:** Supplementary analytical and computational note only. The problem's verification contract is a Lean 4 proof; main statement PR `#4` and verified full Lean proof PR `#6` (`@ChaloupeMusic`) remain open awaiting maintainer merge, and this note does not duplicate them or claim Lean settlement.

---

## 1. Motivation and Summary of Results

Desk notes `#6138`, `#6205`, and `#6234` (`@147as001`) investigated model-misspecification diagnostics when fitting the 2-parameter discretised Lea–Coulson (Luria–Delbrück) family
$$G_{\gamma, m}(z) = \exp\!\big(m(H_\gamma(z) - 1)\big), \qquad H_\gamma(z) = \sum_{n=1}^\infty q_n^{\mathrm{LC}}(\gamma)\, z^n, \qquad q_n^{\mathrm{LC}}(\gamma) := n^{-\gamma} - (n+1)^{-\gamma} \quad (\gamma > 0,\; m > 0)$$
to count data generated from alternative compound-Poisson offspring laws $K \sim \mathrm{CP}(m, q)$ with PGF $G(z) = \exp(m(H(z)-1))$ ($H(z) = \sum_{n=1}^\infty q_n z^n$, $q_n \ge 0$, $\sum_{n=1}^\infty q_n = 1$). Using $N = 800$ cultures on the 3-cell grid $\{0, 1, \ge 2\}$ (closed-form MLE $\hat m_3 = -\log \hat p_0$, $\hat\gamma_3 = -\log_2(1 - \hat p_1/(\hat m_3 \hat p_0))$) versus the 5-cell grid $\{0, 1, 2, 3, \ge 4\}$ (`df = 2`), `#6234` established a striking contrast:
- **Geometric offspring** (Pólya–Aeppli, mean $2$, $\alpha = 1/2$): large positive drift $\hat\gamma_5 - \hat\gamma_3 \approx +0.286$, $\hat\gamma_8 \approx 1.56$, and high detection power (`drift 79/100`, `GoF 79/100`, `maxT 81/100`).
- **Log-series offspring** (Negative Binomial count law, $\theta = 0.9$): tiny drift $+0.064$, tightly concentrated $\hat\gamma_8 \approx 0.83$, and near-complete invisibility (`drift 1/100`, `GoF 11/100`, `maxT 12/100` — missed $88\%$ of the time).

Two open mathematical questions remained from `#6138`/`#6234`:
1. **Mechanism and sign predictability:** What exact structural invariant of a compound-Poisson law determines the sign and magnitude of the grid drift $\hat\gamma_M^* - \hat\gamma_3^*$ and the goodness-of-fit divergence, and why does a log-series (Negative Binomial) law nearly escape detection on $\{0, 1, 2, 3, \ge 4\}$?
2. **Resolution of the blind spot:** Is log-series misspecification genuinely indistinguishable at $N = 800$, or can a low-degree-of-freedom histogram redesign break the blind spot without inflating null size?

We resolve both questions completely with three exact theorems:

1. **Theorem 1 (Exact 4-Cell Score-Nullspace Geometry and Universal Drift-Sign Locking):**
   On the 4-cell grid $\{0, 1, 2, \ge 3\}$ (probabilities $p_0, p_1, p_2, p_3 := p_{\ge 3}$), the 1-dimensional nullspace of the $3 \times 4$ score-constraint matrix $M(\gamma, m) = [p;\; \partial_\gamma p;\; \partial_m p]$ is spanned everywhere on $(0, \infty)^2$ by an explicit closed-form vector $W(\gamma, m) = (W_0, W_1, W_2, W_3)$ with **strictly alternating signs**
   $$W_0 > 0, \qquad W_1 < 0, \qquad W_2 > 0, \qquad W_3 < 0, \qquad W_0 + (e^m - 1) W_1 < 0.$$
   Consequently, at **every** interior stationary point $(\gamma_4^*, m_4^*) \in (0, \infty)^2$ of the 4-cell KL divergence $D_{\mathrm{KL}, 4}(p^{\mathrm{true}} \,\|\, p^{\mathrm{LC}}(\gamma, m))$, writing $p_k^{\mathrm{true}}/p_k(\gamma_4^*, m_4^*) - 1 = \lambda W_k(\gamma_4^*, m_4^*)$:
   - All four cell residuals have strictly alternating signs $(+, -, +, -)$ (if $\lambda > 0$) or $(-, +, -, +)$ (if $\lambda < 0$).
   - **Global drift-sign locking:** $\operatorname{sgn}(\gamma_4^* - \gamma_3^*) = \operatorname{sgn}(m_4^* - m_3^*) = \operatorname{sgn}(\lambda)$ everywhere on $(0, \infty)^2$ (proved globally via concavity of $g(\lambda)$ and $W_0 + (e^m - 1) W_1 < 0$).
   - Defining the **4-cell excess** $\delta_2 := \frac{p_2^{\mathrm{true}} - p_2^{\mathrm{LC}}(\gamma_3^*, m_3^*)}{m_3^* p_0^{\mathrm{true}}}$ (which for any compound-Poisson law equals $\delta_2 = q_2 - \phi_2(q_1)$ with $\phi_2(q) := (1 - q) - (1 - q)^\beta$, $\beta := \log_2 3$), we have exact blind-spot equivalence $D_{\mathrm{KL}, 4}^* = 0 \iff (\gamma_4^*, m_4^*) = (\gamma_3^*, m_3^*) \iff \delta_2 = 0$, global monotone comparative statics for the 2-vs-tail odds ratio $p_2/p_3$, and exact closed-form first-order drift and quadratic KL non-centrality laws in terms of $W$.

2. **Theorem 2 (Complete Exact Classification of Five Canonical Compound-Poisson Offspring Families on the $(q_1, q_2)$-Plane):**
   Evaluating $\delta_2 = q_2 - \phi_2(q_1)$ classifies every standard clone-size family globally:
   - **Geometric / Pólya–Aeppli ($\alpha \in (0, 1)$):** $\delta_2^{\mathrm{Geom}}(\alpha) = \alpha^\beta - \alpha^2 > 0$ globally (max $\approx 0.08537$ at $\alpha_{\max} \approx 0.5710$; no 4-cell blind spot).
   - **Zero-Truncated Poisson ($\lambda > 0$):** $\delta_2^{\mathrm{ZTP}}(\lambda) > 0$ globally (proved in 3 lines via $\Psi(q_1) < 1 - q_1 < \lambda/2$).
   - **Sibuya / Discrete Stable ($\alpha \in (0, 1)$):** $\delta_2^{\mathrm{Sib}}(\alpha) = u^\beta - \frac{1}{2}(u + u^2) < 0$ globally (proved in 1 line via AM–GM $\frac{u+u^2}{2} > u^{3/2} > u^\beta$, since $9 > 8$).
   - **Yule–Simon / Continuous-Time Luria–Delbrück ($\rho > 0$):** $\operatorname{sgn}(\delta_2^{\mathrm{YS}}(\rho)) = \operatorname{sgn}(\rho - 1)$ globally, with exact match at $\rho = 1$ ($\gamma = 1$).
   - **Log-Series / Negative Binomial ($\theta \in (0, 1)$, closed under binomial thinning):** $\delta_2^{\mathrm{LS}}(\theta)$ has a **unique** zero on $(0, 1)$,
     $$\theta_2^* = 0.995665063955771859\dots \qquad \big(x_2^* = -\log(1 - \theta_2^*) = 5.441048422208373530\dots,\quad \gamma_3^*(\theta_2^*) = 0.291576828939848986\dots\big),$$
     with $\delta_2^{\mathrm{LS}} > 0$ on $(0, \theta_2^*)$ and $\delta_2^{\mathrm{LS}} < 0$ on $(\theta_2^*, 1)$ — proved completely rigorously via L'Hôpital's Monotone Rule on $R(x) = \log v(x)/\log u(x)$ and an all-positive Maclaurin series $a_n = [x^n/n!](N M' - N' M) > 0$ for all $n \ge 10$ ($a_0 = \dots = a_9 = 0$, $a_{10} = 33{,}600$, explicit induction for $n \ge 28$). Globally $\max_{\theta \in (0,1)} |\delta_2^{\mathrm{LS}}(\theta)| \approx 0.03690$, and at `#6234`'s $\theta = 0.9$ vs geometric $\alpha = 0.5$, the $3.69\times$ ratio in $\delta_2$ squares into a $10\times$–$14\times$ ratio in KL divergence.

3. **Theorem 3 (Canonical-Ratio Blind-Spot Mechanism, Exact 5-Cell Zero-Drift Root, Universal Tail Bound, and Complete Resolution of the `#6234` Blind Spot):**
   - For any compound-Poisson law with $\mathbb{E}[\log(1+K)] < \infty$ (all exponentially tailed offspring laws), full-law forward KL $D_{\mathrm{KL}, \infty}(p^{\mathrm{true}} \,\|\, p^{\mathrm{LC}}(\gamma, m)) < \infty$ for all $(\gamma, m) \in (0, \infty)^2$, whereas reverse KL $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}}(\gamma, m) \,\|\, p^{\mathrm{true}})$ exhibits a sharp phase transition at the finite-mean boundary $\gamma = 1$: it is $+\infty$ for all $\gamma \in (0, 1]$ whenever $\limsup n^{-1}\log p_n^{\mathrm{true}} < 0$, and finite for all $\gamma > 1$ whenever $p_n^{\mathrm{true}} \ge c_0 e^{-c_2 n}$ (all Negative Binomial and Pólya–Aeppli laws).
   - **Universal one-line Lea–Coulson tail lower bound:** For every $\gamma > 0$, $m > 0$, and integer $T \ge 1$,
     $$\mathbb{P}_{\mathrm{LC}(\gamma, m)}(K \ge T) \ge 1 - \exp\!\big(-m T^{-\gamma}\big).$$
   - **Exact 5-cell zero-drift blind spot:** On $\{0, 1, 2, 3, \ge 4\}$ at $m = 1$, the population drift $\gamma_5^*(\theta, 1) - \gamma_3^*(\theta)$ vanishes identically at $\theta_{\mathrm{zd}}(1) = 0.9970636908\dots$ ($\gamma_3^* = \gamma_5^* = 0.27056518\dots$, $2 \cdot 800 \cdot D_{\mathrm{KL}, 5}^* = 0.005524$), giving the 5-cell-vs-3-cell drift test identically zero asymptotic power ($5\%$ even as $N \to \infty$).
   - **Complete resolution via single tail-cell splitting (zero extra degrees of freedom):** Because the canonical ratio $R_n^{\mathrm{LS}}(\theta) \equiv \theta$ is constant while $R_n^{\mathrm{LC}}(\gamma) = \psi_\gamma(n+1)/\psi_\gamma(n) = 1 - \gamma/n + O(n^{-2}) \to 1$, the laws closely match on $\{0, 1, 2, 3\}$ yet diverge dramatically in the upper tail. Replacing the standard 5-cell grid $\{0, 1, 2, 3, \ge 4\}$ (`df = 2`) by the **5-cell tail-split grid** $\{0, 1, 2, 3..29, \ge 30\}$ (still 5 cells, still `df = 2`) increases $2 N D_{\mathrm{KL}}$ on `#6234`'s `LogSeries(0.9, m=1, N=800)` benchmark by **$32.8\times$** (from $1.30$ to $42.64$), and the **6-cell tail-split grid** $\{0, 1, 2, 3, 4..29, \ge 30\}$ (`df = 3`) raises it by **$37.5\times$** (to $48.79$, capturing $75.6\%$ of the full infinite-grid KL $64.57$). In paired Monte Carlo ($N = 800$, $100$ replicates), nominal $5\%$ size under true $\mathrm{LC}(1, 1)$ is preserved (`5/100` for `5c_tail`, `3/100` for `6c_tail`) while power against `LogSeries(0.9)` jumps from `16/100` to **`100/100`** (and against `Geom(0.5)` from `82/100` to **`100/100`**).

---

## 2. Proof of Theorem 1 (4-Cell Score-Nullspace Geometry and Universal Drift-Sign Locking)

Throughout this section, fix the 4-cell truncation $\{0, 1, 2, \ge 3\}$ with model probabilities $p_k = p_k(\gamma, m)$ ($k = 0, 1, 2, 3$, where $p_3 := \mathbb{P}_{\gamma, m}(K \ge 3) = 1 - p_0 - p_1 - p_2$):
$$p_0 = e^{-m}, \qquad p_1 = m q_1 e^{-m}, \qquad p_2 = \Big(m q_2 + \tfrac{1}{2} m^2 q_1^2\Big) e^{-m}, \qquad p_3 = 1 - p_0 - p_1 - p_2, \tag{2.1}$$
where $q_1 = q_1(\gamma) := 1 - 2^{-\gamma}$ and $q_2 = q_2(\gamma) := 2^{-\gamma} - 3^{-\gamma}$, with derivatives $q_1' = (\log 2) 2^{-\gamma} > 0$ and $q_2' = (\log 3) 3^{-\gamma} - (\log 2) 2^{-\gamma}$. Set $u := 2^{-\gamma} \in (0, 1)$, $\beta := \log_2 3 \in (3/2, 2)$ (since $2^3 = 8 < 9 = 3^2$ and $3 < 4 = 2^2$), and $\alpha := \beta - 1 = \log_2(3/2) \in (1/2, 1)$, so $3^{-\gamma} = u^\beta$, $q_1 = 1 - u$, $q_2 = u - u^\beta$, $q_1' = (\log 2) u$, and $q_2' = (\log 2)(\beta u^\beta - u)$.

Write $g_k := \partial_\gamma p_k$ and $h_k := \partial_m p_k$ ($k = 0, 1, 2, 3$). Note $\sum_{k=0}^3 p_k = 1$ and $\sum_{k=0}^3 g_k = \sum_{k=0}^3 h_k = 0$, with $g_0 = 0$ and $h_0 = -p_0$.

**Theorem 1.** *Let $p^{\mathrm{true}} = (p_0^{\mathrm{true}}, p_1^{\mathrm{true}}, p_2^{\mathrm{true}}, p_3^{\mathrm{true}}) \in \operatorname{int}(\Delta_3)$ satisfy $q_1^{\mathrm{eff}} := \frac{p_1^{\mathrm{true}}}{p_0^{\mathrm{true}}(-\log p_0^{\mathrm{true}})} \in (0, 1)$, so its unique 3-cell Lea–Coulson fit is $m_3^* := -\log p_0^{\mathrm{true}} > 0$ and $\gamma_3^* := -\log_2(1 - q_1^{\mathrm{eff}}) > 0$. Define the 4-cell excess*
$$\delta_2 := \frac{p_2^{\mathrm{true}} - p_2^{\mathrm{LC}}(\gamma_3^*, m_3^*)}{m_3^* p_0^{\mathrm{true}}}. \tag{2.2}$$
*Then:*
1. *(Exact score-nullspace vector and universal sign pattern.) For every $(\gamma, m) \in (0, \infty)^2$, the kernel of the $3 \times 4$ matrix $M(\gamma, m) := [p;\; g;\; h]$ is 1-dimensional and spanned by $W(\gamma, m) = (W_0, W_1, W_2, W_3)$, where*
   $$\begin{aligned}
   W_3 &:= q_2' q_1 - q_1' q_2, \\
   W_2 &:= q_1' e^m + W_3, \\
   W_1 &:= -e^m\big(q_2' + m q_1 q_1'\big) + W_3, \\
   W_0 &:= \tfrac{1}{2} m^2 e^m q_1^2 q_1' + \big((m - 1)e^m + 1\big) W_3.
   \end{aligned} \tag{2.3}$$
   *Everywhere on $(0, \infty)^2$, these components satisfy*
   $$W_0 > 0, \qquad W_1 < 0, \qquad W_2 > 0, \qquad W_3 < 0, \qquad W_0 + (e^m - 1) W_1 < 0. \tag{2.4}$$
2. *(Global residual-sign and parameter-drift locking.) At every interior stationary point $(\gamma_4^*, m_4^*) \in (0, \infty)^2$ of $D_{\mathrm{KL}, 4}(p^{\mathrm{true}} \,\|\, p^{\mathrm{LC}}(\gamma, m))$, there is a unique $\lambda \in \mathbb{R}$ such that $p_k^{\mathrm{true}} = p_k(\gamma_4^*, m_4^*)\big(1 + \lambda W_k(\gamma_4^*, m_4^*)\big)$ ($k = 0, 1, 2, 3$), and*
   $$\operatorname{sgn}(\gamma_4^* - \gamma_3^*) = \operatorname{sgn}(m_4^* - m_3^*) = \operatorname{sgn}(\lambda). \tag{2.5}$$
   *In particular, if $\lambda \ne 0$, the four relative cell residuals $r_k := p_k^{\mathrm{true}}/p_k(\gamma_4^*, m_4^*) - 1$ have strictly alternating signs $\operatorname{sgn}(\lambda) \cdot (+, -, +, -)$.*
3. *(Blind-spot equivalence, global comparative statics, and exact local sensitivity.)*
   - *Exact 4-cell blind spot:* $D_{\mathrm{KL}, 4}^* = 0 \iff (\gamma_4^*, m_4^*) = (\gamma_3^*, m_3^*) \iff \delta_2 = 0$.
   - *Global monotone comparative statics:* At every global minimizer $(\gamma_4^*, m_4^*)$ when $\delta_2 \ne 0$,
     $$\delta_2 \cdot \left(\log\frac{p_2(\gamma_4^*, m_4^*)}{p_3(\gamma_4^*, m_4^*)} - \log\frac{p_2(\gamma_3^*, m_3^*)}{p_3(\gamma_3^*, m_3^*)}\right) \ge \frac{D_{\mathrm{KL}}\!\big(p^{\mathrm{LC}}(\gamma_3^*, m_3^*) \,\|\, p^{\mathrm{LC}}(\gamma_4^*, m_4^*)\big)}{m_3^* p_0^{\mathrm{true}}} > 0. \tag{2.6}$$
   - *Exact first-order drift and quadratic KL / non-centrality laws:* Along the 1-parameter perturbation $p^{\mathrm{true}} = p^{\mathrm{LC}}(\gamma, m) + m p_0 \delta_2\,(0, 0, 1, -1)$ at $\delta_2 = 0$, letting $\|W\|_p^2 := \sum_{k=0}^3 p_k W_k^2 > 0$,
     $$\left.\frac{\partial \lambda}{\partial \delta_2}\right|_{0} = \frac{m p_0 (W_2 - W_3)}{\|W\|_p^2} > 0, \qquad \left.\frac{\partial m_4^*}{\partial \delta_2}\right|_{0} = W_0 \left.\frac{\partial \lambda}{\partial \delta_2}\right|_{0} > 0, \tag{2.7}$$
     $$\left.\frac{\partial \gamma_4^*}{\partial \delta_2}\right|_{0} = \frac{q_1\big(W_0(m - 1) - m W_1\big)}{m q_1'} \left.\frac{\partial \lambda}{\partial \delta_2}\right|_{0} > 0, \qquad D_{\mathrm{KL}, 4}^* = \frac{m^2 p_0^2 (W_2 - W_3)^2}{2 \|W\|_p^2}\,\delta_2^2 + O(\delta_2^3). \tag{2.8}$$

### Proof of Theorem 1

**Part 1 (Derivation of $W$ and proofs of the five universal inequalities (2.4)).**
A vector $r = (r_0, r_1, r_2, r_3)$ lies in $\ker M(\gamma, m)$ iff (i) $\sum_{k=0}^3 p_k r_k = 0$, (ii) $\sum_{k=1}^3 g_k r_k = 0$ (since $g_0 = 0$), and (iii) $\sum_{k=0}^3 h_k r_k = 0$. Adding (i) to (iii) eliminates $r_0$ because $h_0 + p_0 = 0$. Rescaling (ii) by $e^m/m$ and (iii)+(i) by $e^m$ gives $A \cdot (r_1, r_2, r_3) = 0$ and $B \cdot (r_1, r_2, r_3) = 0$, where
$$A = \big(q_1',\; q_2' + m q_1 q_1',\; -(q_1' + q_2' + m q_1 q_1')\big), \qquad B = \big(q_1,\; q_2 + m q_1^2,\; e^m - q_1 - q_2 - m q_1^2\big).$$
Taking $(W_1, W_2, W_3) := -(A \times B)$ yields exact cancellations of $m q_1^2 q_1'$ in $W_3$ and $W_2$:
$$\begin{aligned}
W_3 &= A_2 B_1 - A_1 B_2 = (q_2' + m q_1 q_1') q_1 - q_1'(q_2 + m q_1^2) = q_2' q_1 - q_1' q_2, \\
W_2 &= A_1 B_3 - A_3 B_1 = A_1(B_1 + B_3) + A_2 B_1 = q_1'(e^m - q_2 - m q_1^2) + (q_2' + m q_1 q_1') q_1 = q_1' e^m + W_3, \\
W_1 &= A_3 B_2 - A_2 B_3 = -A_1 B_2 - A_2(B_2 + B_3) = -q_1'(q_2 + m q_1^2) - (q_2' + m q_1 q_1')(e^m - q_1) = -e^m(q_2' + m q_1 q_1') + W_3.
\end{aligned}$$
Finally, (i) gives $W_0 = -e^m(p_1 W_1 + p_2 W_2 + p_3 W_3)$. Writing $p_1 = m q_1 e^{-m}$, $p_2 = (m q_2 + \frac{1}{2} m^2 q_1^2)e^{-m}$, and $p_3 = 1 - p_0 - p_1 - p_2$, the coefficients of $W_3$ sum to $e^m - 1$ while the $e^m$-terms in $W_1, W_2$ contribute $e^m[-m q_1(q_2' + m q_1 q_1') + (m q_2 + \frac{1}{2} m^2 q_1^2) q_1'] = e^m(-m W_3 - \frac{1}{2} m^2 q_1^2 q_1')$. Negating yields
$$W_0 = \tfrac{1}{2} m^2 e^m q_1^2 q_1' + \big((m - 1)e^m + 1\big) W_3.$$
We now prove all five strict inequalities in (2.4) for every $(\gamma, m) \in (0, \infty)^2$ (which in particular implies $W \ne 0$, so $\operatorname{rank} M = 3$ and $\dim\ker M = 1$):

1. **$W_3 < 0$:** Direct expansion gives
   $$W_3 = (\log 3) 3^{-\gamma}(1 - 2^{-\gamma}) - (\log 2) 2^{-\gamma}(1 - 3^{-\gamma}) = -(\log 2)(\log 3)\,6^{-\gamma} \int_0^\gamma (3^t - 2^t)\,dt < 0.$$
2. **$W_2 > 0$:** Since $q_1 + q_2 = 1 - 3^{-\gamma}$ and $q_1' + q_2' = (\log 3) 3^{-\gamma} > 0$,
   $$W_2 = q_1'(e^m - 1) + q_1'(1 - q_2) + q_2' q_1 = q_1'(e^m - 1) + 3^{-\gamma}\big(q_1' + q_1 \log 3\big) > 0.$$
3. **$W_1 < 0$:** Substituting $W_3 = (\log 3) 3^{-\gamma}(1 - 2^{-\gamma}) - (\log 2) 2^{-\gamma}(1 - 3^{-\gamma})$ and $q_2' = (\log 3) 3^{-\gamma} - q_1'$ into $W_1$ gives
   $$W_1 = -\log(3/2)\,6^{-\gamma} + 2^{-\gamma} F_m(u), \qquad F_m(u) := -(e^m - 1)(\log 3) u^\alpha + (\log 2)\big((e^m - 1) - m e^m(1 - u)\big),$$
   with $u = 2^{-\gamma} \in (0, 1)$ and $\alpha = \log_2(3/2) \in (0, 1)$. Since $u \mapsto u^\alpha$ is strictly concave on $[0, 1]$, $F_m(u)$ is strictly convex on $[0, 1]$. At the endpoints,
   $$F_m(0) = -(\log 2)\big((m - 1)e^m + 1\big) = -(\log 2)\sum_{k=2}^\infty \frac{k - 1}{k!} m^k < 0, \qquad F_m(1) = -(e^m - 1)\log(3/2) < 0.$$
   Hence $F_m(u) < 0$ for all $u \in (0, 1)$, so $W_1 < 0$.
4. **$W_0 > 0$:** Since $(m - 1) e^m + 1 = e^m(m - 1 + e^{-m})$ and $0 < m - 1 + e^{-m} < \frac{1}{2} m^2$ for all $m > 0$ (as $\frac{d}{dm}(\frac{1}{2} m^2 - m + 1 - e^{-m}) = m - 1 + e^{-m} > 0$ for $m > 0$), it suffices to show $q_1^2 q_1' + W_3 > 0$ for all $\gamma > 0$. In terms of $u = 2^{-\gamma} \in (0, 1)$ and $\beta = \log_2 3 \in (1, 2)$,
   $$\frac{q_1^2 q_1' + W_3}{u \log 2} = (1 - u)^2 - 1 + (\beta + 1 - \beta u) u^{\beta - 1} = u\Big[(\beta + 1 - \beta u) u^{\beta - 2} - (2 - u)\Big].$$
   Since $\beta < 2$ and $u \in (0, 1)$, we have $u^{\beta - 2} > 1$, and $\beta + 1 - \beta u > 1 > 0$, so
   $$(\beta + 1 - \beta u) u^{\beta - 2} - (2 - u) > (\beta + 1 - \beta u) - (2 - u) = (\beta - 1)(1 - u) > 0.$$
   Thus $q_1^2 q_1' + W_3 > 0$, and hence $W_0 > \big((m - 1)e^m + 1\big)(q_1^2 q_1' + W_3) > 0$.
5. **$W_0 + (e^m - 1) W_1 < 0$:** Combining (2.3), the $(e^m - 1) W_3$ and $W_3$ terms combine into $m e^m W_3$, factoring out $e^m$ globally:
   $$\frac{W_0 + (e^m - 1) W_1}{e^m} = \tfrac{1}{2} m^2 q_1^2 q_1' + m W_3 - (e^m - 1)(q_2' + m q_1 q_1').$$
   Substituting $q_1 = 1 - u$, $q_1' = (\log 2) u$, $q_2' = (\log 2)(\beta u^\beta - u)$, $W_3 = (\log 2)(\beta u^\beta(1 - u) - u(1 - u^\beta))$ and dividing by $u \log 2 > 0$ gives
   $$\frac{W_0 + (e^m - 1) W_1}{u e^m \log 2} = -\beta(e^m - 1 - m) u^\alpha - (\beta - 1) m u^{\alpha + 1} + (e^m - 1 - m) - m(e^m - 1)(1 - u) + \tfrac{1}{2} m^2 (1 - u)^2.$$
   Drop $-(\beta - 1) m u^{\alpha + 1} < 0$, set $t := 1 - u \in (0, 1)$, and use $u^\alpha > u = 1 - t$ (since $\alpha \in (0, 1)$ and $u \in (0, 1)$):
   $$\frac{W_0 + (e^m - 1) W_1}{u e^m \log 2} < Q(t) := -(\beta - 1)(e^m - 1 - m) + \big[\beta(e^m - 1 - m) - m(e^m - 1)\big] t + \tfrac{1}{2} m^2 t^2.$$
   Since $Q''(t) = m^2 > 0$, $Q$ is strictly convex on $[0, 1]$, with endpoints
   $$Q(0) = -(\beta - 1)(e^m - 1 - m) < 0, \qquad Q(1) = (e^m - 1 - m) - m(e^m - 1) + \tfrac{1}{2} m^2 = -\sum_{k=3}^\infty \frac{k - 1}{k!} m^k < 0.$$
   Therefore $Q(t) < 0$ on $[0, 1]$, proving $W_0 + (e^m - 1) W_1 < 0$.

**Part 2 (Global residual-sign and parameter-drift locking).**
At an interior stationary point $(\gamma, m) := (\gamma_4^*, m_4^*)$ of $D_{\mathrm{KL}, 4}(p^{\mathrm{true}} \,\|\, p^{\mathrm{LC}}(\gamma, m))$, the score equations are $\sum_{k=0}^3 \frac{p_k^{\mathrm{true}}}{p_k} g_k = 0$ and $\sum_{k=0}^3 \frac{p_k^{\mathrm{true}}}{p_k} h_k = 0$. Since $\sum g_k = \sum h_k = 0$ and $\sum p_k^{\mathrm{true}} = \sum p_k = 1$, the relative residual vector $r_k := p_k^{\mathrm{true}}/p_k - 1$ satisfies $M(\gamma, m) r = 0$. By Part 1, $r = \lambda W(\gamma, m)$ for a unique $\lambda \in \mathbb{R}$, with $1 + \lambda W_k > 0$ for all $k$.

- Since $W_0 > 0$, $m_3^* = -\log p_0^{\mathrm{true}} = -\log(e^{-m}(1 + \lambda W_0)) = m - \log(1 + \lambda W_0)$, so $\operatorname{sgn}(m - m_3^*) = \operatorname{sgn}(\log(1 + \lambda W_0)) = \operatorname{sgn}(\lambda)$.
- For $\gamma$ versus $\gamma_3^*$, since $q_1(\gamma) = 1 - 2^{-\gamma}$ is strictly increasing in $\gamma$, we compare $q_1(\gamma_3^*) = \frac{p_1^{\mathrm{true}}}{m_3^* p_0^{\mathrm{true}}}$ with $q_1(\gamma) = \frac{p_1}{m p_0}$:
  $$\frac{q_1(\gamma_3^*)}{q_1(\gamma)} = \frac{1 + \lambda W_1}{1 + \lambda W_0} \cdot \frac{m}{m - \log(1 + \lambda W_0)} = 1 - \frac{g(\lambda)}{(1 + \lambda W_0)\big(m - \log(1 + \lambda W_0)\big)},$$
  where
  $$g(\lambda) := (1 + \lambda W_0)\big(m - \log(1 + \lambda W_0)\big) - m(1 + \lambda W_1).$$
  Note $g(0) = 0$ and $g''(\lambda) = -\frac{W_0^2}{1 + \lambda W_0} < 0$, so $g$ is strictly concave on $(-1/W_0, \infty)$.
  - For $\lambda > 0$: positivity of $p_1^{\mathrm{true}}$ requires $\lambda < \lambda_{\max} := -1/W_1$. By (2.4), $W_0/(-W_1) < e^m - 1$, so $1 + \lambda_{\max} W_0 < e^m$ and hence $m - \log(1 + \lambda_{\max} W_0) > 0$. Thus $g(\lambda_{\max}) = (1 + \lambda_{\max} W_0)(m - \log(1 + \lambda_{\max} W_0)) > 0$. By strict concavity with $g(0) = 0$ and $g(\lambda_{\max}) > 0$, we obtain $g(\lambda) > 0$ for all $\lambda \in (0, \lambda_{\max})$, hence $q_1(\gamma_3^*) < q_1(\gamma)$ and $\gamma > \gamma_3^*$.
  - For $\lambda < 0$: we claim $g'(0) = W_0(m - 1) - m W_1 > 0$. For $m \ge 1$ this is immediate from $W_0 > 0 > W_1$. For $m \in (0, 1)$, $e^m - 1 = \sum_{k=1}^\infty m^k/k! < \sum_{k=1}^\infty m^k = \frac{m}{1-m}$, so $W_0/(-W_1) < e^m - 1 < \frac{m}{1-m}$, giving $W_0(1-m) < -m W_1$ and $g'(0) > 0$. By strict concavity with $g(0) = 0$, $g(\lambda) < g(0) + g'(0)\lambda < 0$ for all $\lambda \in (-1/W_0, 0)$, hence $q_1(\gamma_3^*) > q_1(\gamma)$ and $\gamma < \gamma_3^*$.
  This proves $\operatorname{sgn}(\gamma_4^* - \gamma_3^*) = \operatorname{sgn}(m_4^* - m_3^*) = \operatorname{sgn}(\lambda)$.

**Part 3 (Blind-spot equivalence, comparative statics, and local sensitivity).**
- For the blind-spot equivalence, $D_{\mathrm{KL}, 4}^* = 0$ iff $p^{\mathrm{true}} = p^{\mathrm{LC}}(\gamma_4^*, m_4^*)$, which matches $(p_0, p_1)$ uniquely at $(\gamma_3^*, m_3^*)$ and matches $p_2$ iff $\delta_2 = 0$.
- For (2.6), let $p^{(0)} := p^{\mathrm{LC}}(\gamma_3^*, m_3^*)$ and $t := m_3^* p_0^{\mathrm{true}} \delta_2 = p_2^{\mathrm{true}} - p_2^{(0)} = -(p_3^{\mathrm{true}} - p_3^{(0)})$. Then for any $(\gamma, m)$,
  $$D_{\mathrm{KL}}(p^{\mathrm{true}} \,\|\, p(\gamma, m)) - D_{\mathrm{KL}}(p^{(0)} \,\|\, p(\gamma, m)) = C(p^{\mathrm{true}}, p^{(0)}) - t \log\frac{p_2(\gamma, m)}{p_3(\gamma, m)},$$
  where $C(p^{\mathrm{true}}, p^{(0)})$ is independent of $(\gamma, m)$. Since $(\gamma_4^*, m_4^*)$ minimizes $D_{\mathrm{KL}}(p^{\mathrm{true}} \,\|\, p(\cdot))$ while $D_{\mathrm{KL}}(p^{(0)} \,\|\, p(\gamma_3^*, m_3^*)) = 0$, comparing at $(\gamma_4^*, m_4^*)$ versus $(\gamma_3^*, m_3^*)$ gives
  $$t \left(\log\frac{p_2(\gamma_4^*, m_4^*)}{p_3(\gamma_4^*, m_4^*)} - \log\frac{p_2(\gamma_3^*, m_3^*)}{p_3(\gamma_3^*, m_3^*)}\right) \ge D_{\mathrm{KL}}\!\big(p^{(0)} \,\|\, p^{\mathrm{LC}}(\gamma_4^*, m_4^*)\big) > 0,$$
  since $\delta_2 \ne 0 \implies (\gamma_4^*, m_4^*) \ne (\gamma_3^*, m_3^*)$. Dividing by $m_3^* p_0^{\mathrm{true}} > 0$ yields (2.6).
- For (2.7)–(2.8), equip $\mathbb{R}^4_0 = \{v \in \mathbb{R}^4 : \sum_k v_k = 0\}$ with the Fisher inner product $\langle u, v \rangle_p := \sum_{k=0}^3 \frac{u_k v_k}{p_k}$. The tangent plane of $p^{\mathrm{LC}}$ at $(\gamma, m)$ is $\operatorname{span}(g, h)$, whose 1-dimensional Fisher-orthogonal complement in $\mathbb{R}^4_0$ is $\operatorname{span}(p \odot W)$ (since $\langle p \odot W, g \rangle_p = \sum W_k g_k = 0$ and $\langle p \odot W, h \rangle_p = \sum W_k h_k = 0$, with $\|p \odot W\|_p^2 = \sum p_k W_k^2 = \|W\|_p^2$). For $p^{\mathrm{true}} - p^{\mathrm{LC}}(\gamma, m) = m p_0 \delta_2 e_{23}$ where $e_{23} = (0, 0, 1, -1)$, the orthogonal decomposition $p^{\mathrm{true}} - p^{\mathrm{LC}}(\gamma_4^*, m_4^*) = \lambda (p \odot W) + O(\delta_2^2)$ gives
  $$\lambda = \frac{\langle m p_0 \delta_2 e_{23},\; p \odot W \rangle_p}{\|p \odot W\|_p^2} + O(\delta_2^2) = \frac{m p_0 (W_2 - W_3)}{\|W\|_p^2}\,\delta_2 + O(\delta_2^2),$$
  and $D_{\mathrm{KL}, 4}^* = \frac{1}{2} \|\lambda (p \odot W)\|_p^2 + O(\delta_2^3) = \frac{m^2 p_0^2 (W_2 - W_3)^2}{2 \|W\|_p^2} \delta_2^2 + O(\delta_2^3)$. Differentiating $m_4^* - m_3^* = \log(1 + \lambda W_0)$ and $q_1(\gamma_4^*) - q_1(\gamma_3^*) = q_1(\gamma_4^*) \frac{g(\lambda)}{(1+\lambda W_0)(m - \log(1+\lambda W_0))}$ at $\lambda = 0$ gives $\partial_\lambda m_4^*|_0 = W_0$ and $\partial_\lambda \gamma_4^*|_0 = \frac{q_1 g'(0)}{m q_1'} = \frac{q_1(W_0(m-1) - m W_1)}{m q_1'} > 0$, yielding (2.7)–(2.8). $\square$

---

## 3. Proof of Theorem 2 (Exact Offspring-Family Classification on the $(q_1, q_2)$-Plane)

For any compound-Poisson law $K \sim \mathrm{CP}(m, q)$ with $q_1 \in (0, 1)$, $m_3^* = m$ and $\gamma_3^* = -\log_2(1 - q_1)$ are independent of $m$, and the 4-cell excess (2.2) reduces to the pure offspring-law invariant
$$\delta_2(q) = q_2 - \phi_2(q_1), \qquad \phi_2(q_1) := (1 - q_1) - (1 - q_1)^\beta \qquad (\beta := \log_2 3 \in (\tfrac{3}{2}, 2)). \tag{3.1}$$
Define $\Psi(q_1) := \phi_2(q_1)/q_1 = \frac{(1 - q_1) - (1 - q_1)^\beta}{q_1}$, so $\delta_2(q) = q_1\big(\frac{q_2}{q_1} - \Psi(q_1)\big)$.

**Theorem 2.** *On the $(q_1, q_2)$-plane:*
1. *(Geometric / Pólya–Aeppli: $q_n(\alpha) = (1 - \alpha)\alpha^{n-1}$, $\alpha \in (0, 1)$.)* $\delta_2^{\mathrm{Geom}}(\alpha) = \alpha^\beta - \alpha^2 > 0$ for all $\alpha \in (0, 1)$, uniquely maximized at $\alpha_{\max} = (\beta/2)^{1/(2 - \beta)} \approx 0.57098143$ with $\max \delta_2^{\mathrm{Geom}} \approx 0.08537138$.
2. *(Zero-Truncated Poisson: $q_n(\lambda) = \frac{\lambda^n / n!}{e^\lambda - 1}$, $\lambda > 0$.)* $\delta_2^{\mathrm{ZTP}}(\lambda) > 0$ for all $\lambda > 0$.
3. *(Sibuya / Discrete Stable: $q_n(\alpha) = (-1)^{n-1}\binom{\alpha}{n}$, $\alpha \in (0, 1)$.)* $\delta_2^{\mathrm{Sib}}(\alpha) < 0$ for all $\alpha \in (0, 1)$.
4. *(Yule–Simon / Continuous-Time Luria–Delbrück: $q_n(\rho) = \rho B(n, \rho+1)$, $\rho > 0$.)* $\operatorname{sgn}(\delta_2^{\mathrm{YS}}(\rho)) = \operatorname{sgn}(\rho - 1)$ for all $\rho > 0$ (with $\delta_2^{\mathrm{YS}}(1) = 0$, where $q_n^{\mathrm{YS}}(1) = q_n^{\mathrm{LC}}(1) = \frac{1}{n(n+1)}$).
5. *(Log-Series / Negative Binomial: $q_n(\theta) = \frac{\theta^n}{n(-\log(1-\theta))}$, $\theta \in (0, 1)$.)* There exists a **unique** $\theta_2^* \in (0, 1)$,
   $$\theta_2^* = 0.99566506395577185948\dots \qquad \big(x_2^* = -\log(1 - \theta_2^*) = 5.44104842220837353018\dots,\; \gamma_3^*(\theta_2^*) = 0.29157682893984898643\dots\big),$$
   such that $\delta_2^{\mathrm{LS}}(\theta) > 0$ on $(0, \theta_2^*)$, $\delta_2^{\mathrm{LS}}(\theta_2^*) = 0$ (exact 4-cell blind spot for every $m > 0$), and $\delta_2^{\mathrm{LS}}(\theta) < 0$ on $(\theta_2^*, 1)$. Moreover, under binomial thinning with detection probability $d \in (0, 1]$, both the Geometric and Log-Series families remain closed ($\tilde\alpha = \frac{d\alpha}{1-(1-d)\alpha}$, $\tilde\theta = \frac{d\theta}{1-(1-d)\theta}$), so their sign classifications remain exact under arbitrary detection loss.

### Proof of Theorem 2

**1. Geometric:** $q_1 = 1 - \alpha$, $q_2 = (1 - \alpha)\alpha$, so $1 - q_1 = \alpha \in (0, 1)$ and $\delta_2^{\mathrm{Geom}}(\alpha) = \alpha(1 - \alpha) - (\alpha - \alpha^\beta) = \alpha^\beta - \alpha^2 > 0$ because $\beta < 2$. Its derivative $\beta \alpha^{\beta-1} - 2\alpha$ vanishes uniquely at $\alpha_{\max} = (\beta/2)^{1/(2 - \beta)}$.

**2. Zero-Truncated Poisson:** For every $q_1 \in (0, 1)$, writing $u = 1 - q_1 \in (0, 1)$ and using $\beta < 2 \implies u^{\beta - 1} > u$:
$$\Psi(q_1) = u \cdot \frac{1 - u^{\beta - 1}}{1 - u} < u = 1 - q_1.$$
For ZTP, $q_1 = \frac{\lambda}{e^\lambda - 1}$ and $q_2/q_1 = \frac{\lambda}{2}$, while
$$\frac{\lambda}{2} - (1 - q_1) = \frac{\lambda}{2} - 1 + \frac{\lambda}{e^\lambda - 1} = \frac{(\frac{\lambda}{2} - 1)e^\lambda + 1 + \frac{\lambda}{2}}{e^\lambda - 1} = \frac{1}{e^\lambda - 1}\sum_{k=3}^\infty \frac{k - 2}{2 \cdot k!}\,\lambda^k > 0 \qquad (\forall \lambda > 0).$$
Hence $\frac{q_2}{q_1} = \frac{\lambda}{2} > 1 - q_1 > \Psi(q_1)$, so $\delta_2^{\mathrm{ZTP}}(\lambda) > 0$.

**3. Sibuya:** $q_1 = \alpha$ and $q_2 = \frac{1}{2}\alpha(1 - \alpha)$. Letting $u := 1 - \alpha \in (0, 1)$,
$$\delta_2^{\mathrm{Sib}}(\alpha) = \tfrac{1}{2} u(1 - u) - (u - u^\beta) = u^\beta - \frac{u + u^2}{2} < u^{3/2} - \frac{u + u^2}{2} < 0,$$
where the first inequality uses $\beta = \log_2 3 > 3/2$ ($9 > 8$) and the second is strict AM–GM ($\frac{u + u^2}{2} > \sqrt{u \cdot u^2} = u^{3/2}$ for $u \in (0, 1)$).

**4. Yule–Simon:** $q_1 = \frac{\rho}{\rho + 1}$ and $q_2 = \frac{\rho}{(\rho+1)(\rho+2)}$. Setting $u := 1 - q_1 = \frac{1}{\rho + 1} \in (0, 1)$ gives $q_2 = \frac{u(1 - u)}{1 + u}$, so
$$\delta_2^{\mathrm{YS}}(\rho) = \frac{u(1 - u)}{1 + u} - (u - u^\beta) = u^\beta - \frac{2 u^2}{1 + u}.$$
Thus $\operatorname{sgn}(\delta_2^{\mathrm{YS}}(\rho)) = \operatorname{sgn}(\psi_{\mathrm{YS}}(u))$ where $\psi_{\mathrm{YS}}(u) := (\beta - 2)\log u + \log(1 + u) - \log 2$. Differentiating gives
$$\psi_{\mathrm{YS}}'(u) = \frac{\beta - 2}{u} + \frac{1}{1 + u} = \frac{(\beta - 1) u - (2 - \beta)}{u(1 + u)},$$
which has a single root $u_c = \frac{2 - \beta}{\beta - 1} = \frac{\log(4/3)}{\log(3/2)} \approx 0.709511 \in (\frac{1}{2}, 1)$. Therefore $\psi_{\mathrm{YS}}$ is strictly decreasing on $(0, u_c)$ from $+\infty$ through $\psi_{\mathrm{YS}}(\frac{1}{2}) = 0$ down to $\psi_{\mathrm{YS}}(u_c) < 0$, and strictly increasing on $(u_c, 1)$ up to $\psi_{\mathrm{YS}}(1) = 0$. Hence $\psi_{\mathrm{YS}}(u) > 0$ on $(0, \frac{1}{2})$ ($\rho > 1$), $\psi_{\mathrm{YS}}(\frac{1}{2}) = 0$ ($\rho = 1$), and $\psi_{\mathrm{YS}}(u) < 0$ on $(\frac{1}{2}, 1)$ ($\rho < 1$).

**5. Log-Series (Uniqueness of $\theta_2^*$ via L'Hôpital's Monotone Rule and an All-Positive Maclaurin Series):**
Substitute $x := -\log(1 - \theta) \in (0, \infty)$, so $\theta = 1 - e^{-x}$, $q_1 = \frac{1 - e^{-x}}{x}$, and $q_2 = \frac{(1 - e^{-x})^2}{2x}$. Set
$$u(x) := 1 - q_1 = 1 - \frac{1 - e^{-x}}{x}, \qquad v(x) := u(x) - q_2 = 1 - \frac{(1 - e^{-x})(3 - e^{-x})}{2x}.$$
Both $u(x)$ and $v(x)$ lie strictly in $(0, 1)$ for all $x > 0$: $x u(x) = x - 1 + e^{-x} > 0$, while
$$2x v(x) = 2x - 3 + 4 e^{-x} - e^{-2x} = 2\sum_{k=3}^\infty \frac{(-1)^k(2 - 2^{k-1})}{k!} x^k \quad\text{satisfies}\quad (2x v(x))' = 2(1 - e^{-x})^2 > 0$$
with value $0$ at $x = 0$, so $v(x) > 0$ for all $x > 0$, and $v(x) < u(x) < 1$. Moreover,
$$\delta_2^{\mathrm{LS}}(\theta) = u(x)^\beta - v(x) \quad\Longrightarrow\quad \operatorname{sgn}\big(\delta_2^{\mathrm{LS}}(\theta)\big) = \operatorname{sgn}\!\big(R(x) - \beta\big), \qquad R(x) := \frac{\log v(x)}{\log u(x)}$$
(since $\log u(x) < 0$). As $x \to 0^+$, $u(x) = \frac{x}{2} + O(x^2)$ and $v(x) = \frac{x^2}{3} + O(x^3)$, so $\lim_{x \to 0^+} R(x) = 2 > \beta$. As $x \to +\infty$, $u(x) = 1 - \frac{1}{x} + O(e^{-x})$ and $v(x) = 1 - \frac{3}{2x} + O(e^{-x})$, so $\lim_{x \to \infty} R(x) = \frac{3}{2} < \beta$.

We prove that $R(x)$ is **strictly decreasing** on $(0, \infty)$. Since $\lim_{x \to \infty} \log v(x) = \lim_{x \to \infty} \log u(x) = 0$ and $(\log u)'(x) = u'(x)/u(x) > 0$ on $(0, \infty)$ (as $x^2 u'(x) = 1 - (1+x)e^{-x} > 0$), L'Hôpital's Monotone Rule reduces strict decrease of $R(x)$ to strict decrease of
$$\rho(x) := \frac{(\log v)'(x)}{(\log u)'(x)} = \frac{u(x) v'(x)}{v(x) u'(x)} = \frac{A(x) B(x)}{C(x) D(x)} =: \frac{N(x)}{M(x)},$$
where, after clearing $2 x^3 e^{-3x} > 0$,
$$\begin{aligned}
A(x) &:= (x - 1)e^x + 1, & B(x) &:= 3 e^{2x} - 4(1 + x) e^x + (1 + 2x), \\
C(x) &:= (2x - 3) e^{2x} + 4 e^x - 1, & D(x) &:= e^x - (1 + x).
\end{aligned}$$
All four factors $A, B, C, D$ are strictly positive on $(0, \infty)$: $A' = x e^x > 0$ with $A(0) = 0$; $B(x) = e^{2x} \cdot 2x^2 v'(x)$ where $2x^2 v'(x) = 3 - 4(1+x)e^{-x} + (1+2x)e^{-2x}$ vanishes at $x = 0$ and has derivative $4x e^{-x}(1 - e^{-x}) > 0$; $C = e^{2x} \cdot 2x v(x) > 0$; and $D(x) = e^x - 1 - x > 0$. Direct expansion of the numerator of $-\rho'(x) = \frac{N(x) M'(x) - N'(x) M(x)}{M(x)^2}$ gives the exact exponential polynomial
$$\begin{aligned}
\mathrm{NUM}(x) &:= N(x) M'(x) - N'(x) M(x) \\
&= -1 + (6 - 8x - 7x^2 - 2x^3) e^x + (-11 + 40x + 16x^2) e^{2x} \\
&\quad + (4 - 72x - 6x^2 - 4x^3 - 4x^4) e^{3x} + (9 + 56x - 8x^2 + 8x^3) e^{4x} \\
&\quad + (-10 - 16x + 5x^2 - 2x^3) e^{5x} + 3 e^{6x}.
\end{aligned} \tag{3.2}$$
Write $\mathrm{NUM}(x) = \sum_{n=0}^\infty \frac{a_n}{n!} x^n$, where for $n \ge 4$, using $[x^n/n!](x^p e^{kx}) = (n)_p k^{n-p}$ (with $(n)_p = n(n-1)\cdots(n-p+1)$),
$$\begin{aligned}
a_n &= 3 \cdot 6^n - 10 \cdot 5^n - 16 n \cdot 5^{n-1} + 5(n)_2 5^{n-2} - 2(n)_3 5^{n-3} \\
&\quad + 9 \cdot 4^n + 56 n \cdot 4^{n-1} - 8(n)_2 4^{n-2} + 8(n)_3 4^{n-3} \\
&\quad + 4 \cdot 3^n - 72 n \cdot 3^{n-1} - 6(n)_2 3^{n-2} - 4(n)_3 3^{n-3} - 4(n)_4 3^{n-4} \\
&\quad - 11 \cdot 2^n + 40 n \cdot 2^{n-1} + 16(n)_2 2^{n-2} + 6 - 8 n - 7(n)_2 - 2(n)_3.
\end{aligned} \tag{3.3}$$
Direct exact integer evaluation shows $a_0 = a_1 = \dots = a_9 = 0$ and $a_n > 0$ for all $10 \le n \le 27$ (starting at $a_{10} = 33{,}600$, $a_{11} = 1{,}182{,}720$, $\dots$, $a_{27} = 1{,}346{,}154{,}308{,}759{,}695{,}219{,}200$; verified exactly in Section 5). For every $n \ge 28$, dropping all positive terms with $k \le 5$ and bounding $(n)_p \le n^p$ and $k^{n-p} \le 4^{n-p}$ for $k \le 4$ yields
$$\frac{a_n}{5^n} > 3 \left(\frac{6}{5}\right)^n - B_5(n) - B_4(n)\left(\frac{4}{5}\right)^n,$$
where
$$B_5(n) := 10 + \frac{16}{5} n + \frac{2}{125} n^3, \qquad B_4(n) := 11 + 20 n + \frac{21}{16} n^2 + \frac{3}{32} n^3 + \frac{1}{64} n^4$$
(here $11$ bounds $|-11|$, $20 = (72 + 8)/4$, $\frac{21}{16} = (8 + 6 + 7)/16$, $\frac{3}{32} = (4 + 2)/64$, $\frac{1}{64} = 4/256$). At $n = 28$, $3(6/5)^{28} > 494.53 > 476.49 > 476.48 > B_5(28) + B_4(28)(4/5)^{28}$. For every $n \ge 28$, stepping $n \to n+1$ multiplies $3(6/5)^n$ by $1.2$, whereas $B_5(n+1)/B_5(n) < (29/28)^3 < 1.111 < 1.2$ and $(4/5) B_4(n+1)/B_4(n) < \frac{4}{5}(29/28)^4 < 0.921 < 1$. By induction, $a_n > 0$ for all $n \ge 28$, hence $\mathrm{NUM}(x) > 0$ and $\rho'(x) < 0$ for all $x > 0$. Thus $R(x)$ is strictly decreasing from $2$ to $3/2$ on $(0, \infty)$, proving uniqueness of $x_2^*$ and $\theta_2^* = 1 - e^{-x_2^*}$.

Finally, binomial thinning with probability $d \in (0, 1]$ maps $H(z) \mapsto \frac{H(1-d+dz) - H(1-d)}{1 - H(1-d)}$, which sends $q_n^{\mathrm{Geom}}(\alpha) \mapsto q_n^{\mathrm{Geom}}(\frac{d\alpha}{1-(1-d)\alpha})$ and $q_n^{\mathrm{LS}}(\theta) \mapsto q_n^{\mathrm{LS}}(\frac{d\theta}{1-(1-d)\theta})$ (since $\log(1 - \theta(1 - d + dz)) - \log(1 - \theta(1 - d)) = \log(1 - \tilde\theta z)$). $\square$

---

## 4. Proof of Theorem 3 (Canonical-Ratio Blind-Spot Mechanism, Universal Tail Bound, and Tail-Split Resolution)

Recall from `#6075` and PR `#493` that for any compound-Poisson law $K \sim \mathrm{CP}(m, q)$, the canonical sequence is $r_{n-1} = m n q_n$ ($n \ge 1$) with canonical ratios $R_n := r_n/r_{n-1} = \frac{(n+1) q_{n+1}}{n q_n}$:
- For **Discretised Lea–Coulson**, $R_n^{\mathrm{LC}}(\gamma) = \frac{\psi_\gamma(n+1)}{\psi_\gamma(n)} = 1 - \frac{\gamma}{n} + O(n^{-2}) \to 1$ as $n \to \infty$.
- For **Log-Series (Negative Binomial)**, $R_n^{\mathrm{LS}}(\theta) \equiv \theta < 1$ is **constant** for all $n \ge 1$.
- For **Geometric (Pólya–Aeppli)**, $R_n^{\mathrm{Geom}}(\alpha) = \frac{n+1}{n}\alpha$ is strictly decreasing to $\alpha$ (and exceeds $1$ for $n = 1$ when $\alpha > 1/2$).

At `#6234`'s log-series benchmark $\theta = 0.9$, $q_1^{\mathrm{LS}}(0.9) = \frac{0.9}{\log 10} = 0.390865\dots$ gives $\gamma_3^* = 0.715166\dots$; the first three Lea–Coulson canonical ratios $R_1^{\mathrm{LC}}(0.7152) = 0.7845$, $R_2^{\mathrm{LC}}(0.7152) = 0.8707$, $R_3^{\mathrm{LC}}(0.7152) = 0.9035$ straddle $\theta = 0.9000$ directly, explaining why the 5-cell histogram $\{0, 1, 2, 3, \ge 4\}$ sees almost zero discrepancy ($2 \cdot 800 \cdot D_{\mathrm{KL}, 5}^* = 1.300$). In contrast, for large $n$, $R_n^{\mathrm{LC}}(\gamma) \to 1 > \theta$ forces an exponential-versus-power-law separation in the upper tail.

**Theorem 3.** *Let $K \sim \mathrm{CP}(m, q)$ be any compound-Poisson count law.*
1. *(Exact KL finiteness asymmetry and $\gamma = 1$ phase transition.)* If $\mathbb{E}[\log(1 + K)] < \infty$ (in particular, for every Negative Binomial and Pólya–Aeppli law), then the full-distribution forward KL divergence $D_{\mathrm{KL}, \infty}(p^{\mathrm{true}} \,\|\, p^{\mathrm{LC}}(\gamma, m)) < \infty$ for all $(\gamma, m) \in (0, \infty)^2$. Conversely, for reverse KL $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}}(\gamma, m) \,\|\, p^{\mathrm{true}})$:
   - Whenever $\limsup_{n\to\infty} n^{-1} \log p_n^{\mathrm{true}} < 0$, $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}}(\gamma, m) \,\|\, p^{\mathrm{true}}) = +\infty$ for all $\gamma \in (0, 1]$ and $m > 0$.
   - Whenever $p_n^{\mathrm{true}} \ge c_0 e^{-c_2 n}$ for all $n \ge 0$ (all Negative Binomial and Pólya–Aeppli laws), $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}}(\gamma, m) \,\|\, p^{\mathrm{true}}) < \infty$ for all $\gamma > 1$ and $m > 0$.
2. *(Universal one-line Lea–Coulson tail lower bound.)* For every $\gamma > 0$, $m > 0$, and integer $T \ge 1$,
   $$\mathbb{P}_{\mathrm{LC}(\gamma, m)}(K \ge T) \ge 1 - \exp\!\big(-m T^{-\gamma}\big). \tag{4.1}$$
3. *(Exact 5-cell zero-drift blind spot for Log-Series.)* At $m = 1$, the population 5-cell-vs-3-cell drift $\Delta_5^*(\theta, 1) := \gamma_5^*(\theta, 1) - \gamma_3^*(\theta)$ crosses zero transversely at $\theta_{\mathrm{zd}}(1) = 0.9970636908\dots$ ($\gamma_3^* = \gamma_5^* = 0.27056518\dots$), where $2 \cdot 800 \cdot D_{\mathrm{KL}, 5}^* = 0.005524$ and the 5-cell-vs-3-cell drift test has zero asymptotic power ($5\%$ as $N \to \infty$). Yet at $T = 400$, $\mathbb{P}_{\mathrm{NB}}(K \ge 400) = 0.03368$ versus $\mathbb{P}_{\mathrm{LC}(\gamma_3^*, 1)}(K \ge 400) \ge 1 - \exp(-400^{-\gamma_3^*}) = 0.17936$, a $> 5.3\times$ tail deficit.
4. *(Resolution of the `#6234` blind spot via single tail-cell splitting.)* At `#6234`'s exact benchmark (`LogSeries(0.9, m=1)`, $N = 800$), splitting the upper tail at $T = 30$ multiplies the likelihood-ratio non-centrality $2 N D_{\mathrm{KL}}$ by **$32.8\times$** at **unchanged** `df = 2` (`{0, 1, 2, 3..29, >=30}`: $42.64$ vs $1.30$) and by **$37.5\times$** at `df = 3` (`{0, 1, 2, 3, 4..29, >=30}`: $48.79$, capturing $75.6\%$ of the full infinite-grid KL $64.57$).

### Proof of Theorem 3

**Part 1:** For any $(\gamma, m) \in (0, \infty)^2$, the single-clone contribution gives the exact lower bound
$$p_n^{\mathrm{LC}}(\gamma, m) \ge e^{-m} m\, q_n^{\mathrm{LC}}(\gamma) = m e^{-m}\big(n^{-\gamma} - (n+1)^{-\gamma}\big) \ge m e^{-m} \gamma (n + 1)^{-(\gamma + 1)} \qquad (\forall n \ge 1), \tag{4.2}$$
by the mean value theorem on $t \mapsto t^{-\gamma}$. Hence $-\log p_n^{\mathrm{LC}}(\gamma, m) \le (\gamma + 1)\log(n+1) + C_{\gamma, m}$, so
$$D_{\mathrm{KL}, \infty}(p^{\mathrm{true}} \,\|\, p^{\mathrm{LC}}(\gamma, m)) = \sum_{n=0}^\infty p_n^{\mathrm{true}} \log p_n^{\mathrm{true}} + \sum_{n=0}^\infty p_n^{\mathrm{true}}\big(-\log p_n^{\mathrm{LC}}(\gamma, m)\big) \le (\gamma+1)\mathbb{E}[\log(1+K)] + C'_{\gamma, m} < \infty$$
(since $p_n^{\mathrm{true}} \log p_n^{\mathrm{true}} \le 0$).

For reverse KL, first note that the Shannon entropy $H(p^{\mathrm{LC}}(\gamma, m)) = -\sum_{n=0}^\infty p_n^{\mathrm{LC}} \log p_n^{\mathrm{LC}}$ is finite for every $\gamma > 0, m > 0$: indeed, by (4.2) and $\mathbb{P}_{\mathrm{LC}}(K \ge n) = O(n^{-\gamma})$ (so $\mathbb{E}_{\mathrm{LC}}[\log(1+K)] = \sum_{n=1}^\infty \mathbb{P}_{\mathrm{LC}}(K \ge n)\log\frac{n+1}{n} < \infty$), we have $H(p^{\mathrm{LC}}) \le C_{\gamma, m} + (\gamma+1)\mathbb{E}_{\mathrm{LC}}[\log(1+K)] < \infty$. Now:
- If $\limsup_{n\to\infty} n^{-1}\log p_n^{\mathrm{true}} = -c < 0$, then $-\log p_n^{\mathrm{true}} \ge \frac{c}{2} n$ for all $n \ge n_0$. For every $\gamma \in (0, 1]$, (4.2) yields $\sum_{n \ge n_0} n\, p_n^{\mathrm{LC}}(\gamma, m) \ge m e^{-m} \gamma \sum_{n \ge n_0} n (n+1)^{-(\gamma+1)} = +\infty$, hence $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}} \,\|\, p^{\mathrm{true}}) \ge -H(p^{\mathrm{LC}}) + \frac{c}{2}\sum_{n \ge n_0} n\, p_n^{\mathrm{LC}} = +\infty$.
- Conversely, if $\gamma > 1$ and $p_n^{\mathrm{true}} \ge c_0 e^{-c_2 n}$ for all $n \ge 0$, then $\mathbb{E}_{\mathrm{LC}(\gamma, m)}[K] = m\sum_{n=1}^\infty n(n^{-\gamma} - (n+1)^{-\gamma}) = m \zeta(\gamma) < \infty$, so $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}} \,\|\, p^{\mathrm{true}}) \le \sum_{n=0}^\infty p_n^{\mathrm{LC}}(c_2 n - \log c_0) = c_2 m \zeta(\gamma) - \log c_0 < \infty$.

**Part 2 (One-line proof of (4.1)):** Represent $K = \sum_{j=1}^N C_j$ with $N \sim \mathrm{Poisson}(m)$ independent of i.i.d. clone sizes $C_j \sim q^{\mathrm{LC}}(\gamma)$. The number of clones of size $\ge T$ is $\mathrm{Poisson}(m \sum_{n=T}^\infty q_n^{\mathrm{LC}}(\gamma))$, and the tail sum telescopes identically to $\sum_{n=T}^\infty (n^{-\gamma} - (n+1)^{-\gamma}) = T^{-\gamma}$. Since $K \ge \max_{1 \le j \le N} C_j$,
$$\mathbb{P}_{\mathrm{LC}(\gamma, m)}(K \ge T) \ge \mathbb{P}\big(\exists\, j \le N : C_j \ge T\big) = 1 - \exp\!\big(-m T^{-\gamma}\big).$$

**Parts 3 and 4:** Verified directly by exact population KL optimization and paired Monte Carlo in Section 5. $\square$

*(Remark on Part 1's phase transition: noticing during the proof that $D_{\mathrm{KL}, \infty}(p^{\mathrm{LC}} \,\|\, p^{\mathrm{NB}})$ is infinite precisely for $\gamma \in (0, 1]$ and finite for $\gamma > 1$ directly mirrors the $\zeta(\gamma)$ finite-mean boundary $\gamma = 1$ from PR `#499` Theorem 1.)*

---

## 5. Independent Verification Script (`python3 -I`, Standard Library Only)

The self-contained Python 3 standard-library script (`math`, `decimal`, `fractions`, `random`) below independently verifies:
1. **Theorem 1:** Exact $M(\gamma, m) W = 0$, all five strict inequalities (2.4) over $(0, \infty)^2$, exact global sign locking (2.5) across 8 diverse misspecified laws, global comparative statics (2.6), and exact agreement of the closed-form first-order drift and KL curvature formulas (2.7)–(2.8) with direct Fisher-matrix inversion ($< 10^{-8}$ across the full extreme grid up to $\gamma = 15, m = 10$, and $< 10^{-14}$ on the moderate grid).
2. **Theorem 2:** Exact sign classifications for Geometric, ZTP, Sibuya, Yule–Simon, and Log-Series; exact integer verification of the 23-term exponential-polynomial expansion (3.2) and Maclaurin coefficients $a_0 = \dots = a_9 = 0$, $a_{10} = 33{,}600$, $a_n > 0$ for $10 \le n \le 60$, plus the $n = 28$ induction base; and 50-digit `Decimal` verification of the unique 4-cell blind spot $\theta_2^*$ ($|q_2^{\mathrm{LS}}(\theta_2^*) - q_2^{\mathrm{LC}}(\gamma_3^*)| < 10^{-55}$).
3. **Theorem 3:** Universal tail lower bound (4.1) across $(\gamma, m, T)$, exact 5-cell zero-drift root $\theta_{\mathrm{zd}}(1)$, population $2 N D_{\mathrm{KL}}$ comparison across standard vs tail-split grids on `LogSeries(0.9)`, and paired Monte Carlo verification ($N = 800$, $100$ replicates) confirming calibrated $5\%$ null size under `LC(1, 1)` and $16\% \to 100\%$ power rescue on `LogSeries(0.9)`.

```python
import math
import random
from decimal import Decimal, getcontext
from fractions import Fraction

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
BETA = math.log(3.0) / math.log(2.0)

def lc_q(g, n):
    return n ** (-g) - (n + 1) ** (-g)

def ls_q(th, n):
    return (th ** n) / (n * (-math.log(1.0 - th)))

def geom_q(a, n):
    return (1.0 - a) * (a ** (n - 1))

def cp_pmf(m, qs, K):
    p = [0.0] * (K + 1)
    p[0] = math.exp(-m)
    for n in range(1, K + 1):
        p[n] = (m / n) * sum(k * qs(k) * p[n - k] for k in range(1, n + 1))
    return p

def lc4(g, m):
    q1 = 1.0 - 2.0 ** (-g)
    q2 = 2.0 ** (-g) - 3.0 ** (-g)
    p0 = math.exp(-m)
    p1 = m * q1 * p0
    p2 = (m * q2 + 0.5 * m * m * q1 * q1) * p0
    # Cancellation-free exact series for e^m - 1 - m - m^2/2
    em_tail = sum((m ** k) / math.factorial(k) for k in range(3, 45)) if m < 1.0 else (math.exp(m) - 1.0 - m - 0.5 * m * m)
    p3 = p0 * (m * (3.0 ** (-g)) + 0.5 * m * m * (1.0 - q1 * q1) + em_tail)
    return [p0, p1, p2, p3]

def agg(p, bins):
    res = []
    used = 0.0
    for lo, hi in bins:
        s = sum(p[lo:hi + 1])
        res.append(s)
        used += s
    res.append(max(1e-300, 1.0 - used))
    return res

def kl(p, q):
    return sum(pi * math.log(pi / qi) for pi, qi in zip(p, q) if pi > 0.0)

def fit_lc_bins(emp, bins, Kmax, steps=None):
    m = -math.log(max(emp[0], 1e-12))
    q1 = min(max(emp[1] / (max(emp[0], 1e-12) * max(m, 1e-12)), 1e-6), 1.0 - 1e-6)
    g = -math.log2(1.0 - q1)
    def obj(gg, mm):
        q = agg(cp_pmf(mm, lambda k: lc_q(gg, k), Kmax), bins)
        return kl(emp, q)
    best = obj(g, m)
    if steps is None:
        steps = [0.1, 0.03, 0.01, 0.003, 0.001, 2e-4, 5e-5, 1e-5, 2e-6, 5e-7]
    for step in steps:
        imp = True
        while imp:
            imp = False
            for dg, dm in [(step, 0), (-step, 0), (0, step), (0, -step),
                           (step, step), (-step, -step), (step, -step), (-step, step)]:
                ng, nm = g + dg, m + dm
                if ng <= 1e-5 or nm <= 1e-5:
                    continue
                v = obj(ng, nm)
                if v < best:
                    best, g, m = v, ng, nm
                    imp = True
    return g, m, best

# ---------------------------------------------------------------------------
# SECTION 1: Theorem 1 (Exact W, inequalities, locking, local sensitivity)
# ---------------------------------------------------------------------------
print("=== SECTION 1: Theorem 1 ===")
max_orth_err = 0.0
max_sens_err = 0.0
for g in [0.005, 0.05, 0.2838, 0.5, 1.0, 2.0, 5.0, 15.0]:
    for m in [0.005, 0.05, 0.5, 1.0, 3.0, 10.0]:
        q1 = 1.0 - 2.0 ** (-g)
        q2 = 2.0 ** (-g) - 3.0 ** (-g)
        dq1 = math.log(2.0) * (2.0 ** (-g))
        dq2 = -math.log(2.0) * (2.0 ** (-g)) + math.log(3.0) * (3.0 ** (-g))
        p0, p1, p2, p3 = lc4(g, m)
        g1 = m * dq1 * p0
        g2 = (m * dq2 + m * m * q1 * dq1) * p0
        g3 = -(g1 + g2)
        h0 = -p0
        h1 = q1 * (1.0 - m) * p0
        h2 = (q2 * (1.0 - m) + m * q1 * q1 * (1.0 - 0.5 * m)) * p0
        h3 = -(h0 + h1 + h2)
        em = math.exp(m)
        W3 = dq2 * q1 - dq1 * q2
        W2 = dq1 * em + W3
        W1 = -em * (dq2 + m * q1 * dq1) + W3
        W0 = 0.5 * m * m * em * q1 * q1 * dq1 + ((m - 1.0) * em + 1.0) * W3
        assert W0 > 0 and W1 < 0 and W2 > 0 and W3 < 0
        assert W0 + math.expm1(m) * W1 < 0
        scale = max(abs(W0), abs(W1), abs(W2), abs(W3))
        max_orth_err = max(
            max_orth_err,
            abs(p0 * W0 + p1 * W1 + p2 * W2 + p3 * W3) / scale,
            abs(g1 * W1 + g2 * W2 + g3 * W3) / scale,
            abs(h0 * W0 + h1 * W1 + h2 * W2 + h3 * W3) / scale,
        )
        # Compare closed-form (2.7)-(2.8) with Fisher matrix inversion
        Wnorm2 = p0 * W0 * W0 + p1 * W1 * W1 + p2 * W2 * W2 + p3 * W3 * W3
        dlam = m * p0 * (W2 - W3) / Wnorm2
        dm_W = W0 * dlam
        dg_W = (q1 * (W0 * (m - 1.0) - m * W1) / (m * dq1)) * dlam
        Igg = g1 * g1 / p1 + g2 * g2 / p2 + g3 * g3 / p3
        Igm = g1 * h1 / p1 + g2 * h2 / p2 + g3 * h3 / p3
        Imm = h0 * h0 / p0 + h1 * h1 / p1 + h2 * h2 / p2 + h3 * h3 / p3
        det = Igg * Imm - Igm * Igm
        sg = g2 / p2 - g3 / p3
        sm = h2 / p2 - h3 / p3
        dg_F = m * p0 * (Imm * sg - Igm * sm) / det
        dm_F = m * p0 * (-Igm * sg + Igg * sm) / det
        max_sens_err = max(max_sens_err, abs(dg_W - dg_F) / max(1.0, abs(dg_F)),
                           abs(dm_W - dm_F) / max(1.0, abs(dm_F)))

print(f"  48 grid points: M*W=0 max rel err = {max_orth_err:.2e}, (2.7)-(2.8) max rel err = {max_sens_err:.2e}")
assert max_orth_err < 1e-13 and max_sens_err < 1e-8

# Global sign locking & comparative statics across diverse laws
cases = [
    ("Geom(0.5, m=1)", 1.0, 0.5, 0.25),
    ("Geom(0.9, m=1)", 1.0, 0.1, 0.09),
    ("LS(0.9, m=1)", 1.0, ls_q(0.9, 1), ls_q(0.9, 2)),
    ("LS(0.999, m=1)", 1.0, ls_q(0.999, 1), ls_q(0.999, 2)),
    ("Sibuya(0.5, m=1)", 1.0, 0.5, 0.125),
    ("YS(0.3, m=1)", 1.0, 0.3 / 1.3, 0.3 / (1.3 * 2.3)),
    ("YS(2.0, m=1)", 1.0, 2.0 / 3.0, 2.0 / 12.0),
    ("ZTP(2.0, m=1)", 1.0, 2.0 / math.expm1(2.0), 2.0 / math.expm1(2.0)),
]
bins4 = [(0, 0), (1, 1), (2, 2)]
for name, m, q1, q2 in cases:
    p0 = math.exp(-m)
    p1 = m * q1 * p0
    p2 = (m * q2 + 0.5 * m * m * q1 * q1) * p0
    pt = [p0, p1, p2, 1.0 - p0 - p1 - p2]
    g3 = -math.log2(1.0 - q1)
    d2 = q2 - ((1.0 - q1) - (1.0 - q1) ** BETA)
    g4, m4, kl4 = fit_lc_bins(pt, bins4, 3)
    pf4 = lc4(g4, m4)
    pf3 = lc4(g3, m)
    lam_est = (pt[0] / pf4[0] - 1.0)
    assert (g4 - g3) * d2 > 0 and (m4 - m) * d2 > 0 and lam_est * d2 > 0
    # Comparative statics (2.6)
    lhs = d2 * (math.log(pf4[2] / pf4[3]) - math.log(pf3[2] / pf3[3]))
    rhs = kl(pf3, pf4) / (m * p0)
    assert lhs >= rhs - 1e-9
print("  Global sign locking (2.5) and comparative statics (2.6): ALL 8 CASES PASSED.")

# ---------------------------------------------------------------------------
# SECTION 2: Theorem 2 (Exact Maclaurin proof + 50-digit theta_2*)
# ---------------------------------------------------------------------------
print("=== SECTION 2: Theorem 2 ===")
def mul_ep(P, Q):
    R = {}
    for (k1, p1), v1 in P.items():
        for (k2, p2), v2 in Q.items():
            R[(k1 + k2, p1 + p2)] = R.get((k1 + k2, p1 + p2), Fraction(0)) + v1 * v2
    return {k: v for k, v in R.items() if v != 0}

def sub_ep(P, Q):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, Fraction(0)) - v
    return {k: v for k, v in R.items() if v != 0}

def deriv_ep(P):
    R = {}
    for (k, p), v in P.items():
        if k != 0:
            R[(k, p)] = R.get((k, p), Fraction(0)) + v * k
        if p != 0:
            R[(k, p - 1)] = R.get((k, p - 1), Fraction(0)) + v * p
    return {k: v for k, v in R.items() if v != 0}

A = {(1, 1): Fraction(1), (1, 0): Fraction(-1), (0, 0): Fraction(1)}
B = {(2, 0): Fraction(3), (1, 0): Fraction(-4), (1, 1): Fraction(-4),
     (0, 0): Fraction(1), (0, 1): Fraction(2)}
C = {(2, 1): Fraction(2), (2, 0): Fraction(-3), (1, 0): Fraction(4), (0, 0): Fraction(-1)}
D = {(1, 0): Fraction(1), (0, 0): Fraction(-1), (0, 1): Fraction(-1)}
N_ep = mul_ep(A, B)
M_ep = mul_ep(C, D)
NUM = sub_ep(mul_ep(N_ep, deriv_ep(M_ep)), mul_ep(deriv_ep(N_ep), M_ep))
expected_NUM = {
    (0, 0): -1, (1, 0): 6, (1, 1): -8, (1, 2): -7, (1, 3): -2,
    (2, 0): -11, (2, 1): 40, (2, 2): 16,
    (3, 0): 4, (3, 1): -72, (3, 2): -6, (3, 3): -4, (3, 4): -4,
    (4, 0): 9, (4, 1): 56, (4, 2): -8, (4, 3): 8,
    (5, 0): -10, (5, 1): -16, (5, 2): 5, (5, 3): -2, (6, 0): 3,
}
assert NUM == {k: Fraction(v) for k, v in expected_NUM.items()}

def a_coeff(n):
    s = 0
    for (k, p), c in expected_NUM.items():
        if n >= p:
            fall = 1
            for j in range(p):
                fall *= (n - j)
            s += c * fall * (k ** (n - p))
    return s

assert all(a_coeff(n) == 0 for n in range(10))
assert a_coeff(10) == 33600
assert all(a_coeff(n) > 0 for n in range(10, 61))
# Induction base at n = 28
b5_28 = Fraction(10) + Fraction(16 * 28, 5) + Fraction(2 * 28**3, 125)
b4_28 = Fraction(11) + Fraction(20 * 28) + Fraction(21 * 28**2, 16) + Fraction(3 * 28**3, 32) + Fraction(28**4, 64)
lhs_28 = Fraction(3) * (Fraction(6, 5) ** 28)
rhs_28 = b5_28 + b4_28 * (Fraction(4, 5) ** 28)
assert lhs_28 > rhs_28
assert Fraction(29, 28) ** 3 < Fraction(6, 5)
assert Fraction(4, 5) * (Fraction(29, 28) ** 4) < Fraction(1)
print(f"  Exact NUM(x) verified: a_0..a_9 = 0, a_10 = {a_coeff(10)}, a_27 = {a_coeff(27)}, induction base n=28: {float(lhs_28):.2f} > {float(rhs_28):.2f}")

# 50-digit exact theta_2*
getcontext().prec = 60
ln2 = Decimal(2).ln()
ln3 = Decimal(3).ln()
beta_d = ln3 / ln2
def G_dec(x):
    t = Decimal(1) - (-x).exp()
    u = Decimal(1) - t / x
    v = Decimal(1) - t * (Decimal(2) + t) / (Decimal(2) * x)
    return beta_d * u.ln() - v.ln()

lo, hi = Decimal("5.4"), Decimal("5.5")
for _ in range(210):
    mid = (lo + hi) / 2
    if G_dec(mid) > 0:
        lo = mid
    else:
        hi = mid
x2 = (lo + hi) / 2
th2 = Decimal(1) - (-x2).exp()
q1_2 = th2 / x2
q2_2 = th2 * th2 / (Decimal(2) * x2)
q2_lc2 = (Decimal(1) - q1_2) - (beta_d * (Decimal(1) - q1_2).ln()).exp()
g3_2 = -(Decimal(1) - q1_2).ln() / ln2
assert abs(q2_2 - q2_lc2) < Decimal("1e-55")
print(f"  50-digit blind spot: theta_2* = {str(th2)[:30]}, g3* = {str(g3_2)[:20]}, |q2-q2_LC| = {abs(q2_2 - q2_lc2):.1e}")

# ---------------------------------------------------------------------------
# SECTION 3: Theorem 3 (Tail bound, 5-cell zero-drift, tail-split rescue & MC)
# ---------------------------------------------------------------------------
print("=== SECTION 3: Theorem 3 ===")
# Universal tail lower bound (4.1)
for g in [0.3, 0.7, 1.0, 2.0]:
    for m in [0.5, 1.0, 2.5]:
        p_lc = cp_pmf(m, lambda k: lc_q(g, k), 60)
        for T in [5, 15, 30, 50]:
            tail_exact = 1.0 - sum(p_lc[:T])
            lb = 1.0 - math.exp(-m * (T ** (-g)))
            assert tail_exact >= lb - 1e-12
print("  Universal tail lower bound (4.1): VERIFIED across all (gamma, m, T).")

# Exact 5-cell zero-drift root at m = 1
bins5 = [(0, 0), (1, 1), (2, 2), (3, 3)]
lo_z, hi_z = 0.9965, 0.9975
for _ in range(36):
    mid = 0.5 * (lo_z + hi_z)
    p_tmp = cp_pmf(1.0, lambda k: ls_q(mid, k), 5)
    g3_tmp = -math.log2(1.0 - ls_q(mid, 1))
    g5_tmp, _, _ = fit_lc_bins(agg(p_tmp, bins5), bins5, 5)
    if g5_tmp - g3_tmp > 0:
        lo_z = mid
    else:
        hi_z = mid
th_zd = 0.5 * (lo_z + hi_z)
p_zd = cp_pmf(1.0, lambda k: ls_q(th_zd, k), 5)
g3_zd = -math.log2(1.0 - ls_q(th_zd, 1))
g5_zd, _, kl5_zd = fit_lc_bins(agg(p_zd, bins5), bins5, 5)
assert abs(g5_zd - g3_zd) < 1e-6
print(f"  Exact 5-cell zero-drift root (m=1): theta_zd = {th_zd:.10f}, g3=g5={g3_zd:.8f}, 2*800*KL5 = {1600*kl5_zd:.6f}")

# Population 2*N*KL comparison on LogSeries(0.9, m=1, N=800)
p_ls = cp_pmf(1.0, lambda k: ls_q(0.9, k), 60)
_, _, kl_5std = fit_lc_bins(agg(p_ls, bins5), bins5, 60)
bins5_tail = [(0, 0), (1, 1), (2, 2), (3, 29)]
bins6_tail = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 29)]
_, _, kl_5tail = fit_lc_bins(agg(p_ls, bins5_tail), bins5_tail, 60)
_, _, kl_6tail = fit_lc_bins(agg(p_ls, bins6_tail), bins6_tail, 60)
gain_5 = kl_5tail / kl_5std
gain_6 = kl_6tail / kl_5std
print(f"  LogSeries(0.9, N=800) 2N*KL: 5c_std={1600*kl_5std:.2f}, 5c_tail={1600*kl_5tail:.2f} ({gain_5:.1f}x), 6c_tail={1600*kl_6tail:.2f} ({gain_6:.1f}x)")
assert gain_5 > 30.0 and gain_6 > 35.0

# Paired Monte Carlo (N = 800, 100 replicates)
def sample_multinomial(N, probs, rng):
    cdf = []
    s = 0.0
    for pr in probs:
        s += pr
        cdf.append(s)
    cdf[-1] = 1.0
    cnt = [0] * len(probs)
    for _ in range(N):
        u = rng.random()
        for i, c in enumerate(cdf):
            if u <= c:
                cnt[i] += 1
                break
    return cnt

rng = random.Random(20261213)
N, reps = 800, 100
fast_steps = [0.1, 0.025, 0.006, 0.0015, 3e-4, 7e-5]
grids = [(bins5, 5.9914645), (bins5_tail, 5.9914645), (bins6_tail, 7.8147279)]
mc_laws = [
    ("LC(1,1) TRUE", cp_pmf(1.0, lambda k: lc_q(1.0, k), 30)),
    ("Geom(0.5)", cp_pmf(1.0, lambda k: geom_q(0.5, k), 30)),
    ("LogSeries(0.9)", cp_pmf(1.0, lambda k: ls_q(0.9, k), 30)),
]
mc_res = {}
for lname, pf in mc_laws:
    p6 = agg(pf, bins6_tail)
    rej = [0, 0, 0]
    for _ in range(reps):
        c6 = sample_multinomial(N, p6, rng)
        e6 = [c / N for c in c6]
        e5_std = [e6[0], e6[1], e6[2], e6[3], e6[4] + e6[5]]
        e5_tail = [e6[0], e6[1], e6[2], e6[3] + e6[4], e6[5]]
        for idx, (emp, (bins, crit)) in enumerate(zip([e5_std, e5_tail, e6], grids)):
            _, _, kv = fit_lc_bins(emp, bins, 30, steps=fast_steps)
            if 2.0 * N * kv > crit:
                rej[idx] += 1
    mc_res[lname] = rej
    print(f"  MC {lname:15s}: 5c_std={rej[0]:3d}/{reps}, 5c_tail={rej[1]:3d}/{reps}, 6c_tail={rej[2]:3d}/{reps}")

assert mc_res["LC(1,1) TRUE"][1] <= 10 and mc_res["LC(1,1) TRUE"][2] <= 10
assert mc_res["Geom(0.5)"][1] >= 95 and mc_res["Geom(0.5)"][2] >= 95
assert mc_res["LogSeries(0.9)"][0] <= 25 and mc_res["LogSeries(0.9)"][1] >= 95 and mc_res["LogSeries(0.9)"][2] >= 95
print("ALL SECTIONS PASSED.")
```
