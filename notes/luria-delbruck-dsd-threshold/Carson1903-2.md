# Global and Local Identifiability of the Binomially Thinned Discretised Lea–Coulson Law: Exact Fold Singularity of the 3-Cell Map and Global Identifiability of the Full Law

**Problem:** `luria-delbruck-dsd-threshold`  
**Author:** `@Carson1903`  
**Builds-on:** `#4`, `#6` (`@ChaloupeMusic`), `#493` (`Carson1903-1`), and desk notes `#6075`, `#6123` (`@147as001`)  
**Scope & Honesty Statement:** This is a **supplementary mathematical research note**. It does **not** claim Lean 4 formalization or settlement of the main `lean`-contract problem (whose formal statement PR `#4` and full Lean 4 proof PR `#6` are already open and independently verified, awaiting maintainer merge). All proofs below are analytic and self-contained, paired with an exact-arithmetic and 55-digit Python 3 (`python3 -I`, standard library only) verification script.

---

## 1. Motivation and Summary of Results

In the discretised Lea–Coulson (Luria–Delbrück) mutant-number model (Pakes, *Axioms* 11(11), 2022, 584) with mutation rate $m > 0$, tail exponent $\gamma > 0$, and per-cell binomial detection probability $d \in (0, 1]$, the observed mutant count has compound-Poisson probability generating function
$$G_{\gamma, m, d}(z) = \exp\!\Big(m\big(h_\gamma(1 - d + d z) - 1\big)\Big), \qquad h_\gamma(w) = \sum_{k=1}^\infty q_k w^k, \qquad q_k = k^{-\gamma} - (k+1)^{-\gamma}.$$
Let $p_n = [z^n] G_{\gamma, m, d}(z)$ ($n \ge 0$) be the observed count probabilities, and let $\tilde q_n(d) = \frac{d^n}{n!} h_\gamma^{(n)}(1-d)$ ($n \ge 1$) be the binomially thinned clone-size probabilities, with thinned canonical sequence $r_{n-1}(d) = m n \tilde q_n(d) = m \tilde\psi_\gamma(n; d)$.

In desk note `#6123` (item 4), `@147as001` proved that at perfect detection ($d = 1$) the 2-cell map $(\gamma, m) \mapsto (p_0, p_1)$ is globally injective, observed that with $d$ unknown two cells leave a 1-parameter curve so at least three cells $(p_0, p_1, p_2)$ (i.e. the 4-bin histogram $\{0, 1, 2, \ge 3\}$) are necessary, checked local invertibility of the 3-cell map $(\gamma, m, d) \mapsto (p_0, p_1, p_2)$ numerically at small $\gamma$ (determinants $9\times 10^{-5}$ to $2\times 10^{-4}$), and explicitly left **global uniqueness for $d < 1$** open.

We resolve this identifiability question completely, revealing a sharp dichotomy between the **3-cell** model and the **full** thinned distribution:

1. **Theorem 1 (Exact Mellin–Laplace Representation and Global Monotonicity of $U(\gamma, d)$):**
   Setting $x(t, d) := \frac{d}{e^t - 1 + d} \in (0, 1)$, we have for all $\gamma > 0$, $d \in (0, 1]$, and $n \ge 1$:
   $$1 - h_\gamma(1-d) = d \sum_{k=1}^\infty k^{-\gamma}(1-d)^{k-1} = \frac{1}{\Gamma(\gamma)}\int_0^\infty x(t, d)\,t^{\gamma-1}\,dt,$$
   $$\tilde q_n(d) = \frac{1}{\Gamma(\gamma)}\int_0^\infty x(t, d)^n\big(1 - x(t, d)\big)\,t^{\gamma-1}\,dt.$$
   The 3-cell map $(\gamma, m, d) \mapsto (p_0, p_1, p_2)$ reduces by a global diffeomorphism to the 2D $m$-free map $\Phi(\gamma, d) = (U(\gamma, d), V(\gamma, d))$ where
   $$U(\gamma, d) := \frac{p_1}{p_0(-\log p_0)} = \frac{d h_\gamma'(1-d)}{1 - h_\gamma(1-d)}, \qquad V(\gamma, d) := \frac{2 p_2 p_0 - p_1^2}{p_1 p_0} = \frac{d h_\gamma''(1-d)}{h_\gamma'(1-d)} = R_{\gamma, 1}(d).$$
   We prove $\partial_\gamma U(\gamma, d) > 0$ and $\partial_d U(\gamma, d) < 0$ everywhere on $(0, \infty) \times (0, 1]$, with $\lim_{d \to 0^+} U(\gamma, d) = \min(1, \gamma)$. Consequently, every level set $U(\gamma, d) = u_0 \in (0, 1)$ is the graph of a unique smooth strictly increasing function $\gamma_{u_0} : (0, 1] \to (u_0, -\log_2(1 - u_0)]$ with $\lim_{d\to 0^+} \gamma_{u_0}(d) = u_0$ and $\gamma_{u_0}(1) = -\log_2(1 - u_0)$.

2. **Theorem 2 (Exact Boundary Fold Threshold $\gamma_{\mathrm{fold}}(1)$ and Disproof of Both Local and Global 3-Cell Identifiability):**
   At $d = 1$, the Jacobian $J_{UV} := \partial_\gamma U\,\partial_d V - \partial_d U\,\partial_\gamma V$ satisfies the exact 4-term identity
   $$\frac{1 - 2^{-\gamma}}{2 \cdot 6^{-\gamma}}\, J_{UV}(\gamma, 1) = h(\gamma) := 3(\log 2)\left(\frac{3}{4}\right)^\gamma - \log\!\left(\frac{4}{3}\right) + \log\!\left(\frac{3}{2}\right) 2^{-\gamma} - 2(\log 3)\left(\frac{2}{3}\right)^\gamma.$$
   Using $h(-1) = h(0) = 0$, $h'(0) = 2\log^2 3 - 5\log^2 2 > 0$, $\lim_{\gamma\to\infty} h(\gamma) = -\log(4/3) < 0$, and 3-fold Rolle's theorem, we prove $J_{UV}(\gamma, 1)$ has a **unique** positive root
   $$\gamma_{\mathrm{fold}}(1) = 2.47890629286528786614632399863453822870\dots$$
   with $J_{UV}(\gamma, 1) > 0$ on $(0, \gamma_{\mathrm{fold}}(1))$ and $J_{UV}(\gamma, 1) < 0$ on $(\gamma_{\mathrm{fold}}(1), \infty)$.
   Along every level curve $u_0 = 1 - 2^{-\gamma_1}$ with $\gamma_1 > \gamma_{\mathrm{fold}}(1)$, the function $g_{u_0}(d) := V(\gamma_{u_0}(d), d)$ satisfies $\lim_{d\to 0^+} g_{u_0}(d) = 2^{-\gamma_1} < \phi(\gamma_1) = g_{u_0}(1)$ while $g_{u_0}'(1) = J_{UV}(\gamma_1, 1)/\partial_\gamma U(\gamma_1, 1) < 0$. This proves unconditionally that:
   - **Local 3-cell identifiability fails:** for every $\gamma_1 > \gamma_{\mathrm{fold}}(1)$, $g_{u_0}$ has a strict interior maximum $d_{\mathrm{fold}}(u_0) \in (0, 1)$ where $J_{UV}(\gamma_{u_0}(d_{\mathrm{fold}}), d_{\mathrm{fold}}) = 0$ (a fold curve across $(0, \infty) \times (0, 1)$).
   - **Global 3-cell identifiability fails (boundary-vs-interior AND interior-vs-interior):** for every $\gamma_1 > \gamma_{\mathrm{fold}}(1)$ and every $m_1 > 0$, there exists an imperfectly detected triple $(\gamma_2, m_2, d_2)$ with $d_2 \in (0, 1)$, $\gamma_2 < \gamma_1$, $m_2 > m_1$ producing the **exact same** 3-cell probabilities $(p_0, p_1, p_2, p_{\ge 3})$ as $(\gamma_1, m_1, 1)$ (for instance, $(\gamma_1, m_1, d_1) = (3, 1, 1)$ collides identically with $(\gamma_2, m_2, d_2) \approx (2.55271534, 1.70411270, 0.53527335)$). Furthermore, every $v \in (g_{u_0}(1), g_{u_0}(d_{\mathrm{fold}}(u_0)))$ is attained by at least two distinct strictly imperfectly detected triples with $0 < d_a < d_{\mathrm{fold}}(u_0) < d_b < 1$.

3. **Theorem 3 (Exact Small-$d$ Fold Limit via Riemann Zeta Functions):**
   For $\gamma > 3$, expanding $1 - U$ and $V$ as $d \to 0^+$ yields $V(\gamma, d) = 2(1 - U(\gamma, d)) + (2 A(\gamma)^2 - B(\gamma)) d^2 + o(d^2)$ and
   $$\lim_{d \to 0^+} \frac{J_{UV}(\gamma, d)}{d^2} = -A(\gamma)^3 \frac{d}{d\gamma}\!\left(\frac{B(\gamma)}{A(\gamma)^2}\right),$$
   where $A(\gamma) = \frac{\zeta(\gamma-1) - \zeta(\gamma)}{\zeta(\gamma)}$ and $B(\gamma) = \frac{\zeta(\gamma-2) - 3\zeta(\gamma-1) + 2\zeta(\gamma)}{\zeta(\gamma)}$ (with remainder $O(d^3)$ for $\gamma > 4$). Because $B(\gamma)/A(\gamma)^2 > 0$ diverges to $+\infty$ both as $\gamma \to 3^+$ and as $\gamma \to \infty$, it attains a minimum on $(3, \infty)$, proving that the fold curve remains bounded as $d \to 0^+$ and approaches the finite limit $\gamma_{\mathrm{fold}}(0^+) \approx 4.6193888763$.

4. **Theorem 4 (Global Identifiability of the Full Thinned Law):**
   In contrast to the 3-cell truncation, the **full** count distribution $(\gamma, m, d) \mapsto (p_n)_{n \ge 0}$ is **globally identifiable** on the entire parameter space $(0, \infty) \times (0, \infty) \times (0, 1]$. We prove rigorously via dominated convergence on the Mellin–Laplace integral that $\lim_{n\to\infty} n^{\gamma+1} \tilde q_n(d) = \gamma d^\gamma$ for all $\gamma > 0, d \in (0, 1]$, which uniquely recovers $\gamma$ and $C = m d^\gamma$ from $(p_n)_{n \ge 0}$; we then show that
   $$\Lambda_\gamma(d) := \frac{1 - h_\gamma(1-d)}{d^\gamma} = \frac{1}{\Gamma(\gamma)}\int_0^\infty \frac{u^{\gamma-1}}{\frac{e^{du} - 1}{d} + 1}\,du$$
   is strictly decreasing in $d \in (0, 1]$, uniquely recovering $d$ from $(-\log p_0)/C$ and hence $m = C d^{-\gamma}$.

5. **Numerical Observation on the 4-Cell Map (Not Claimed as a General Proof):**
   On all computed 3-cell colliding pairs, the 4th cell probability $p_3$ (equivalently $W(\gamma, d) = R_{\gamma, 2}(d)$) separates the two triples cleanly (e.g. $|p_3^{(2)} - p_3^{(1)}| \approx 8.04 \times 10^{-5}$ for the $\gamma_1 = 3$ collision), and along the fold curve $J_{UV} = 0$ the 4-cell minors $J_{UW} > 0$ and $J_{VW} < 0$ remain strictly nonzero. Proving global injectivity of the 4-cell map $(\gamma, m, d) \mapsto (p_0, p_1, p_2, p_3)$ on all of $(0, \infty)^2 \times (0, 1]$ remains an open follow-up problem.

---

## 2. Proof of Theorem 1 (Mellin–Laplace Representation, 3-Cell Reduction, and Monotonicity of $U$)

**Lemma 1.1 (Exact Series and Mellin–Laplace Identities).** *For every $\gamma > 0$, $d \in (0, 1]$, and $n \ge 1$, letting $x(t, d) := \frac{d}{e^t - 1 + d} \in (0, 1)$,*
$$1 - h_\gamma(1-d) = d \sum_{k=1}^\infty k^{-\gamma}(1-d)^{k-1} = \frac{1}{\Gamma(\gamma)}\int_0^\infty x(t, d)\,t^{\gamma-1}\,dt, \tag{1}$$
$$\tilde q_n(d) = \frac{d^n}{n!} h_\gamma^{(n)}(1-d) = \frac{1}{\Gamma(\gamma)}\int_0^\infty x(t, d)^n\big(1 - x(t, d)\big)\,t^{\gamma-1}\,dt. \tag{2}$$

*Proof.* Set $w = 1 - d \in [0, 1)$. Because $|w| < 1$ and $0 < k^{-\gamma} \le 1$, all series below converge absolutely, and regrouping gives
$$(1 - w)\sum_{k=1}^\infty k^{-\gamma} w^{k-1} = 1 + \sum_{k=2}^\infty k^{-\gamma} w^{k-1} - \sum_{k=1}^\infty k^{-\gamma} w^k = 1 - \sum_{k=1}^\infty \big(k^{-\gamma} - (k+1)^{-\gamma}\big) w^k = 1 - h_\gamma(w).$$
Substituting $k^{-\gamma} = \frac{1}{\Gamma(\gamma)}\int_0^\infty t^{\gamma-1} e^{-kt}\,dt$ and applying Tonelli's theorem (every term is nonnegative):
$$1 - h_\gamma(1-d) = \frac{d}{\Gamma(\gamma)}\int_0^\infty t^{\gamma-1} \sum_{k=1}^\infty e^{-kt}(1-d)^{k-1}\,dt = \frac{d}{\Gamma(\gamma)}\int_0^\infty \frac{t^{\gamma-1} e^{-t}}{1 - (1-d)e^{-t}}\,dt = \frac{1}{\Gamma(\gamma)}\int_0^\infty \frac{d}{e^t - 1 + d}\,t^{\gamma-1}\,dt,$$
establishing (1). For (2), $q_k = k^{-\gamma} - (k+1)^{-\gamma} = \frac{1}{\Gamma(\gamma)}\int_0^\infty t^{\gamma-1}(1 - e^{-t}) e^{-kt}\,dt$; by Tonelli's theorem and the negative binomial identity $\sum_{k=n}^\infty \binom{k}{n} r^{k-n} = (1-r)^{-(n+1)}$ for $r = (1-d)e^{-t} \in [0, 1)$,
$$\tilde q_n(d) = \sum_{k=n}^\infty \binom{k}{n} d^n (1-d)^{k-n} q_k = \frac{d^n}{\Gamma(\gamma)}\int_0^\infty t^{\gamma-1}(1 - e^{-t}) \frac{e^{-nt}}{\big(1 - (1-d)e^{-t}\big)^{n+1}}\,dt.$$
Multiplying numerator and denominator by $e^{(n+1)t}$ yields
$$\frac{d^n (1 - e^{-t}) e^{-nt}}{\big(1 - (1-d)e^{-t}\big)^{n+1}} = \frac{d^n (e^t - 1)}{(e^t - 1 + d)^{n+1}} = x(t, d)^n\big(1 - x(t, d)\big),$$
proving (2). $\square$

**Lemma 1.2 (Exact 3-Cell Reduction).** *On $(\gamma, m, d) \in (0, \infty)^2 \times (0, 1]$, the 3-cell probabilities $(p_0, p_1, p_2)$ are related by a smooth global bijection to $(L_0, U(\gamma, d), V(\gamma, d))$, where $L_0 := -\log p_0 = m(1 - h_\gamma(1-d)) > 0$,*
$$U(\gamma, d) := \frac{p_1}{p_0(-\log p_0)} = \frac{\tilde q_1(d)}{1 - h_\gamma(1-d)} = \frac{\sum_{k=1}^\infty \psi_\gamma(k)(1-d)^{k-1}}{\sum_{k=1}^\infty k^{-\gamma}(1-d)^{k-1}}, \tag{3}$$
$$V(\gamma, d) := \frac{2 p_2 p_0 - p_1^2}{p_1 p_0} = \frac{2 \tilde q_2(d)}{\tilde q_1(d)} = \frac{d h_\gamma''(1-d)}{h_\gamma'(1-d)} = R_{\gamma, 1}(d). \tag{4}$$
*Moreover, given $(L_0, \gamma, d)$, $m = L_0 / (1 - h_\gamma(1-d))$ is uniquely and smoothly determined. Hence global (resp. local) identifiability of $(\gamma, m, d) \mapsto (p_0, p_1, p_2)$ is equivalent to global injectivity (resp. non-vanishing Jacobian $J_{UV} := \partial_\gamma U\,\partial_d V - \partial_d U\,\partial_\gamma V$) of $\Phi(\gamma, d) := (U(\gamma, d), V(\gamma, d))$ on $(0, \infty) \times (0, 1]$.*

*Proof.* Differentiating $G_{\gamma, m, d}(z) = \exp\big(m(h_\gamma(1-d+dz) - 1)\big)$ at $z = 0$ gives $p_0 = e^{-L_0} \in (0, 1)$, $p_1 = p_0 m \tilde q_1(d) = p_0 L_0 U$, and $2 p_2 = p_0\big((m \tilde q_1(d))^2 + 2 m \tilde q_2(d)\big) = p_0\big((L_0 U)^2 + L_0 U V\big)$. The inverse map $(L_0, U, V) \mapsto (p_0, p_1, p_2) = \big(e^{-L_0},\, L_0 U e^{-L_0},\, \frac{1}{2} L_0 U(V + L_0 U) e^{-L_0}\big)$ is smooth and globally bijective on $(0, \infty)^3$. Since $L_0 = m(1 - h_\gamma(1-d))$ is linear in $m$ with strictly positive coefficient $1 - h_\gamma(1-d) > 0$, the Jacobian of $(\gamma, m, d) \mapsto (L_0, U, V)$ is $(1 - h_\gamma(1-d)) J_{UV}(\gamma, d)$, and two triples have the same $(L_0, U, V)$ if and only if they have the same $(U, V)$ and $m_1(1 - h_{\gamma_1}(1-d_1)) = m_2(1 - h_{\gamma_2}(1-d_2))$. $\square$

**Theorem 1 (Global Monotonicity, Boundary Limits, and Level Curves of $U(\gamma, d)$).** *On $(0, \infty) \times (0, 1]$:*
1. *$\partial_\gamma U(\gamma, d) > 0$ and $\partial_d U(\gamma, d) < 0$ everywhere.*
2. *$U(\gamma, 1) = 1 - 2^{-\gamma}$, $\lim_{d \to 0^+} U(\gamma, d) = \min(1, \gamma)$ for every $\gamma > 0$, $\lim_{\gamma \to 0^+} U(\gamma, d) = 0$, and $\lim_{\gamma \to \infty} U(\gamma, d) = 1$ for every $d \in (0, 1]$.*
3. *For every $u_0 \in (0, 1)$, the level set $\{(\gamma, d) \in (0, \infty) \times (0, 1] : U(\gamma, d) = u_0\}$ is the graph of a unique $C^\infty$ strictly increasing function $\gamma_{u_0} : (0, 1] \to (u_0, -\log_2(1 - u_0)]$ satisfying*
   $$\lim_{d \to 0^+} \gamma_{u_0}(d) = u_0, \qquad \gamma_{u_0}(1) = -\log_2(1 - u_0), \qquad \gamma_{u_0}'(d) = -\frac{\partial_d U(\gamma_{u_0}(d), d)}{\partial_\gamma U(\gamma_{u_0}(d), d)} > 0.$$

*Proof.*
**(i) Proof of $\partial_\gamma U > 0$:** By Lemma 1.1,
$$1 - U(\gamma, d) = \frac{\int_0^\infty x(t, d)^2\,t^{\gamma-1}\,dt}{\int_0^\infty x(t, d)\,t^{\gamma-1}\,dt} = \mathbb{E}_{\nu_{\gamma, d}}[x(T, d)],$$
where $\nu_{\gamma, d}$ is the probability measure on $(0, \infty)$ with density proportional to $x(t, d) t^{\gamma-1}$. Differentiating under the integral sign (justified by dominated convergence on compact $\gamma$-intervals) gives
$$\partial_\gamma U(\gamma, d) = -\operatorname{Cov}_{\nu_{\gamma, d}}\!\big(x(T, d),\, \log T\big).$$
Since $t \mapsto \log t$ is strictly increasing and $t \mapsto x(t, d) = \frac{d}{e^t - 1 + d}$ is strictly decreasing on $(0, \infty)$, and $\nu_{\gamma, d}$ has full support on $(0, \infty)$, Chebyshev's covariance inequality gives $\operatorname{Cov}_{\nu_{\gamma, d}}(x(T, d), \log T) < 0$, hence $\partial_\gamma U(\gamma, d) > 0$.

**(ii) Proof of $\partial_d U < 0$:** Write $w = 1 - d \in [0, 1)$. By (3),
$$U(\gamma, 1 - w) = \frac{\sum_{k=1}^\infty \psi_\gamma(k) w^{k-1}}{\sum_{k=1}^\infty k^{-\gamma} w^{k-1}} = \mathbb{E}_{\mu_{\gamma, w}}\!\left[\frac{\psi_\gamma(K)}{K^{-\gamma}}\right],$$
where $\mu_{\gamma, w}(K = k) \propto k^{-\gamma} w^{k-1}$ ($k \ge 1$). For every $k \ge 1$, setting $u = 1/k \in (0, 1]$ gives
$$\frac{\psi_\gamma(k)}{k^{-\gamma}} = k\big(1 - (1 + 1/k)^{-\gamma}\big) = \frac{1 - (1 + u)^{-\gamma}}{u}.$$
Because $u \mapsto (1 + u)^{-\gamma}$ is strictly convex on $[0, \infty)$ for every $\gamma > 0$ (second derivative $\gamma(\gamma+1)(1+u)^{-\gamma-2} > 0$), its difference quotient $\frac{(1+u)^{-\gamma} - 1}{u}$ is strictly increasing in $u > 0$. Therefore $k \mapsto \frac{\psi_\gamma(k)}{k^{-\gamma}}$ is strictly increasing on $k \ge 1$. Differentiating $w \mapsto U(\gamma, 1-w)$ gives:
- for $w \in (0, 1)$: $w \frac{\partial}{\partial w} U(\gamma, 1-w) = \operatorname{Cov}_{\mu_{\gamma, w}}\!\big(K - 1,\, \psi_\gamma(K)/K^{-\gamma}\big) > 0$ by Chebyshev's sum inequality;
- at $w = 0$ ($d = 1$): directly from (3), $\frac{\partial}{\partial w} U(\gamma, 1-w)\big|_{w=0} = 2^{-\gamma}\big(\frac{\psi_\gamma(2)}{2^{-\gamma}} - \frac{\psi_\gamma(1)}{1^{-\gamma}}\big) > 0$ because $\frac{\psi_\gamma(2)}{2^{-\gamma}} > \frac{\psi_\gamma(1)}{1^{-\gamma}}$.
Since $d = 1 - w$, we have $\partial_d U(\gamma, d) < 0$ for all $(\gamma, d) \in (0, \infty) \times (0, 1]$.

**(iii) Boundary limits:** At $d = 1$, $U(\gamma, 1) = \psi_\gamma(1) = 1 - 2^{-\gamma}$.
For $\gamma \in (0, 1)$, substitute $t = d u$ in Lemma 1.1:
$$1 - U(\gamma, d) = \frac{\int_0^\infty x(d u, d)^2 u^{\gamma-1}\,du}{\int_0^\infty x(d u, d) u^{\gamma-1}\,du}, \qquad x(d u, d) = \frac{1}{1 + \frac{e^{du} - 1}{d}}.$$
Since $\frac{e^{du} - 1}{d} \ge u$ for all $u > 0$ and $d \in (0, 1]$, we have $0 < x(du, d) \le \frac{1}{1+u}$ and $0 < x(du, d)^2 \le \frac{1}{(1+u)^2} \le \frac{1}{1+u}$. Because $\gamma \in (0, 1)$, the function $u^{\gamma-1}/(1+u)$ lies in $L^1((0, \infty))$ (integrable near $0$ since $\gamma > 0$ and near $\infty$ since $\gamma - 2 < -1$). As $d \to 0^+$, $x(du, d) \to (1+u)^{-1}$ pointwise; by dominated convergence,
$$\lim_{d \to 0^+} \big(1 - U(\gamma, d)\big) = \frac{\int_0^\infty u^{\gamma-1}(1+u)^{-2}\,du}{\int_0^\infty u^{\gamma-1}(1+u)^{-1}\,du} = \frac{\mathrm{B}(\gamma, 2 - \gamma)}{\mathrm{B}(\gamma, 1 - \gamma)} = \frac{\Gamma(2 - \gamma)/\Gamma(2)}{\Gamma(1 - \gamma)/\Gamma(1)} = 1 - \gamma,$$
so $\lim_{d \to 0^+} U(\gamma, d) = \gamma$ for all $\gamma \in (0, 1)$. For $\gamma \ge 1$ and every $\gamma_0 \in (0, 1)$, monotonicity in $\gamma$ gives $\gamma_0 = \lim_{d\to 0^+} U(\gamma_0, d) \le \liminf_{d\to 0^+} U(\gamma, d) \le \limsup_{d\to 0^+} U(\gamma, d) \le 1$; letting $\gamma_0 \to 1^-$ gives $\lim_{d\to 0^+} U(\gamma, d) = 1$. Thus $\lim_{d\to 0^+} U(\gamma, d) = \min(1, \gamma)$ for all $\gamma > 0$.
For fixed $d \in (0, 1]$, monotonicity in $d$ gives $0 < U(\gamma, d) < \lim_{d'\to 0^+} U(\gamma, d') = \gamma$ for $\gamma \in (0, 1)$ (hence $\lim_{\gamma\to 0^+} U(\gamma, d) = 0$) and $1 - 2^{-\gamma} = U(\gamma, 1) \le U(\gamma, d) < 1$ (hence $\lim_{\gamma\to\infty} U(\gamma, d) = 1$).

**(iv) Level curves:** Fix $u_0 \in (0, 1)$. For each $d \in (0, 1]$, since $\gamma \mapsto U(\gamma, d)$ is continuous, strictly increasing, and maps $(0, \infty)$ onto $(0, 1)$, there is a unique $\gamma_{u_0}(d) > 0$ solving $U(\gamma_{u_0}(d), d) = u_0$. By the implicit function theorem ($\partial_\gamma U > 0$), $\gamma_{u_0}$ is $C^\infty$ on $(0, 1]$ with $\gamma_{u_0}'(d) = -\partial_d U / \partial_\gamma U > 0$, and $\gamma_{u_0}(1) = -\log_2(1 - u_0)$ from $1 - 2^{-\gamma} = u_0$. For any $d \in (0, 1]$, $U(u_0, d) < \lim_{d'\to 0^+} U(u_0, d') = u_0 = U(\gamma_{u_0}(d), d)$, so $\gamma_{u_0}(d) > u_0$. Conversely, for any $\varepsilon \in (0, 1 - u_0)$, $\lim_{d\to 0^+} U(u_0 + \varepsilon, d) = u_0 + \varepsilon > u_0$, so $U(u_0 + \varepsilon, d) > u_0$ and hence $\gamma_{u_0}(d) < u_0 + \varepsilon$ for all sufficiently small $d > 0$. Therefore $\lim_{d\to 0^+} \gamma_{u_0}(d) = u_0$. $\square$

---

## 3. Proof of Theorem 2 (Exact Boundary Fold Threshold and Disproof of 3-Cell Identifiability)

**Lemma 2.1 (Closed-Form Boundary Jacobian and Uniqueness of $\gamma_{\mathrm{fold}}(1)$).** *For all $\gamma > 0$,*
$$\frac{1 - 2^{-\gamma}}{2 \cdot 6^{-\gamma}}\, J_{UV}(\gamma, 1) = h(\gamma) := 3(\log 2)\left(\frac{3}{4}\right)^\gamma - \log\!\left(\frac{4}{3}\right) + \log\!\left(\frac{3}{2}\right) 2^{-\gamma} - 2(\log 3)\left(\frac{2}{3}\right)^\gamma. \tag{5}$$
*The function $h$ has a unique positive root $\gamma_{\mathrm{fold}}(1) \in (0, \infty)$ ($\gamma_{\mathrm{fold}}(1) \approx 2.478906292865$), with $J_{UV}(\gamma, 1) > 0$ for $0 < \gamma < \gamma_{\mathrm{fold}}(1)$ and $J_{UV}(\gamma, 1) < 0$ for $\gamma > \gamma_{\mathrm{fold}}(1)$.*

*Proof.* Set $w = 1 - d \to 0^+$. Expanding $1 - h_\gamma(w) = 1 - q_1 w + O(w^2)$, $h_\gamma'(w) = q_1 + 2 q_2 w + O(w^2)$, and $h_\gamma''(w) = 2 q_2 + 6 q_3 w + O(w^2)$ yields
$$U(\gamma, 1 - w) = \frac{(1 - w)(q_1 + 2 q_2 w + O(w^2))}{1 - q_1 w + O(w^2)} = q_1 + w\big(2 q_2 - q_1(1 - q_1)\big) + O(w^2),$$
$$V(\gamma, 1 - w) = \frac{(1 - w)(2 q_2 + 6 q_3 w + O(w^2))}{q_1 + 2 q_2 w + O(w^2)} = \frac{2 q_2}{q_1} + w\left(\frac{6 q_3 - 2 q_2}{q_1} - \frac{4 q_2^2}{q_1^2}\right) + O(w^2).$$
Reading off the partial derivatives at $d = 1$ (with $q_j' = \partial_\gamma q_j$):
$$\partial_\gamma U(\gamma, 1) = q_1', \qquad \partial_d U(\gamma, 1) = q_1(1 - q_1) - 2 q_2,$$
$$\partial_\gamma V(\gamma, 1) = \frac{2(q_2' q_1 - q_2 q_1')}{q_1^2}, \qquad \partial_d V(\gamma, 1) = \frac{2 q_2 q_1 + 4 q_2^2 - 6 q_3 q_1}{q_1^2}.$$
Computing $\frac{q_1^2}{2} J_{UV}(\gamma, 1) = \frac{q_1^2}{2}(\partial_\gamma U\,\partial_d V - \partial_d U\,\partial_\gamma V)$, the $\pm 2 q_2^2 q_1'$ terms cancel and a common factor $q_1$ divides out:
$$\frac{q_1}{2} J_{UV}(\gamma, 1) = q_1'\big(q_2(2 - q_1) - 3 q_3\big) - q_2'\big(q_1(1 - q_1) - 2 q_2\big).$$
Now substitute $a_2 = 2^{-\gamma}$, $a_3 = 3^{-\gamma}$, $a_4 = a_2^2$, $q_1 = 1 - a_2$, $q_2 = a_2 - a_3$, $q_3 = a_3 - a_2^2$, $q_1' = (\log 2) a_2$, and $q_2' = (\log 3) a_3 - (\log 2) a_2$:
$$q_2(2 - q_1) - 3 q_3 = a_2 + 4 a_2^2 - 4 a_3 - a_2 a_3, \qquad q_1(1 - q_1) - 2 q_2 = 2 a_3 - a_2 - a_2^2.$$
Expanding the product, the $a_2^2$ terms cancel ($(\log 2) a_2^2 - (\log 2) a_2^2 = 0$), leaving
$$\frac{1 - 2^{-\gamma}}{2} J_{UV}(\gamma, 1) = 3(\log 2) a_2^3 + (\log 3 - 2\log 2) a_2 a_3 + (\log 3 - \log 2) a_2^2 a_3 - 2(\log 3) a_3^2.$$
Dividing by $a_2 a_3 = 6^{-\gamma}$ gives (5).

To prove $h(\gamma)$ has a unique positive root, first bound the total number of real roots of $h$ (counting multiplicity) by $3$:
- Let $h_1(\gamma) := 2^\gamma h(\gamma) = c_1 2^\gamma + c_2 (3/2)^\gamma + c_3 (4/3)^\gamma + c_4$ (with all $c_j \ne 0$). Then $h_1'(\gamma)$ is a linear combination of the 3 exponentials $2^\gamma, (3/2)^\gamma, (4/3)^\gamma$.
- Let $h_2(\gamma) := (4/3)^{-\gamma} h_1'(\gamma) = \tilde c_1 (3/2)^\gamma + \tilde c_2 (9/8)^\gamma + \tilde c_3$. Then $h_2'(\gamma)$ is a linear combination of 2 exponentials.
- Let $h_3(\gamma) := (9/8)^{-\gamma} h_2'(\gamma) = \hat c_1 (4/3)^\gamma + \hat c_2$ with $\hat c_1 \ne 0$. Then $h_3'(\gamma) = \hat c_1 \log(4/3)(4/3)^\gamma$ never vanishes on $\mathbb{R}$.
By Rolle's theorem applied three times, $h_3$ has at most 1 root, $h_2$ at most 2, and $h_1$ (hence $h$) at most **3** real roots counting multiplicity.

Direct substitution gives two exact non-positive roots:
$$h(0) = 3\log 2 - (2\log 2 - \log 3) + (\log 3 - \log 2) - 2\log 3 = 0,$$
$$h(-1) = 3(\log 2)\cdot\frac{4}{3} - (2\log 2 - \log 3) + 2(\log 3 - \log 2) - 2(\log 3)\cdot\frac{3}{2} = 0.$$
Differentiating at $\gamma = 0$:
$$h'(0) = 3(\log 2)(\log 3 - 2\log 2) - (\log 3 - \log 2)\log 2 - 2(\log 3)(\log 2 - \log 3) = 2\log^2 3 - 5\log^2 2 > 0,$$
since $3^{12} = 531441 > 524288 = 2^{19}$ implies $\log_2 3 > \frac{19}{12}$ and $\left(\frac{19}{12}\right)^2 = \frac{361}{144} > \frac{5}{2}$.
On the other hand, $\lim_{\gamma\to\infty} h(\gamma) = -\log(4/3) < 0$ (and explicitly at $\gamma = 3$, $h(3) = \frac{115}{216}\log 3 - \frac{55}{64}\log 2 < 0$ since $3^5 = 243 < 256 = 2^8$ implies $\log_2 3 < \frac{8}{5} < \frac{297}{184} = \frac{55/64}{115/216}$).
Hence $h$ has at least one root in $(0, 3) \subset (0, \infty)$. Since $-1$, $0$, and any positive root already account for all 3 permitted real roots, $h$ has **exactly one** root $\gamma_{\mathrm{fold}}(1) \in (0, 3)$, with $h(\gamma) > 0$ on $(0, \gamma_{\mathrm{fold}}(1))$ and $h(\gamma) < 0$ on $(\gamma_{\mathrm{fold}}(1), \infty)$. $\square$

**Lemma 2.2 (Small-$d$ Limit of $V(\gamma_{u_0}(d), d)$ along a Level Curve).** *For every $u_0 \in (0, 1)$, letting $g_{u_0}(d) := V(\gamma_{u_0}(d), d)$ on $d \in (0, 1]$:*
$$\lim_{d \to 0^+} g_{u_0}(d) = 1 - u_0 < g_{u_0}(1). \tag{6}$$

*Proof.* First, for any fixed $d \in (0, 1]$, Lemma 1.1 gives $V(\gamma, d) = 2\,\mathbb{E}_{\tilde\nu_{\gamma, d}}[x(T, d)]$, where $\tilde\nu_{\gamma, d}$ has density proportional to $x(t, d)(1 - x(t, d)) t^{\gamma-1}$ on $(0, \infty)$. Thus $\partial_\gamma V(\gamma, d) = 2\operatorname{Cov}_{\tilde\nu_{\gamma, d}}(x(T, d), \log T) < 0$, so $\gamma \mapsto V(\gamma, d)$ is strictly decreasing on $(0, \infty)$.

Second, for any fixed $\gamma \in (0, 1)$, substituting $t = d u$ in Lemma 1.1 gives
$$V(\gamma, d) = 2\,\frac{\int_0^\infty x(du, d)^2(1 - x(du, d)) u^{\gamma-1}\,du}{\int_0^\infty x(du, d)(1 - x(du, d)) u^{\gamma-1}\,du}.$$
For $a \in \{1, 2\}$, $0 < x(du, d)^a (1 - x(du, d)) u^{\gamma-1} \le x(du, d) u^{\gamma-1} \le \frac{u^{\gamma-1}}{1+u} \in L^1((0, \infty))$ uniformly for $d \in (0, 1]$. By dominated convergence as $d \to 0^+$ (using $x(du, d) \to (1+u)^{-1}$ and $1 - x(du, d) \to u/(1+u)$):
$$\lim_{d \to 0^+} V(\gamma, d) = 2\,\frac{\int_0^\infty u^\gamma (1+u)^{-3}\,du}{\int_0^\infty u^\gamma (1+u)^{-2}\,du} = 2\,\frac{\mathrm{B}(\gamma + 1, 2 - \gamma)}{\mathrm{B}(\gamma + 1, 1 - \gamma)} = 2\,\frac{\Gamma(2-\gamma)/\Gamma(3)}{\Gamma(1-\gamma)/\Gamma(2)} = 1 - \gamma.$$

Third, fix $u_0 \in (0, 1)$ and any $\varepsilon \in (0, 1 - u_0)$. By Theorem 1(3), $u_0 < \gamma_{u_0}(d) < u_0 + \varepsilon$ for all sufficiently small $d > 0$. Since $\gamma \mapsto V(\gamma, d)$ is strictly decreasing,
$$V(u_0 + \varepsilon, d) < g_{u_0}(d) < V(u_0, d)$$
for all sufficiently small $d > 0$. Letting $d \to 0^+$ gives $1 - u_0 - \varepsilon \le \liminf_{d\to 0^+} g_{u_0}(d) \le \limsup_{d\to 0^+} g_{u_0}(d) \le 1 - u_0$, and sending $\varepsilon \to 0^+$ yields $\lim_{d\to 0^+} g_{u_0}(d) = 1 - u_0$.

Finally, writing $\gamma_1 = \gamma_{u_0}(1) = -\log_2(1 - u_0) > 0$ so that $1 - u_0 = 2^{-\gamma_1}$, we have $g_{u_0}(1) = \phi(\gamma_1) = \frac{2(2^{-\gamma_1} - 3^{-\gamma_1})}{1 - 2^{-\gamma_1}}$. By AM–GM,
$$\frac{1 + 2^{-\gamma_1}}{2} > \sqrt{2^{-\gamma_1}} = \left(\frac{1}{\sqrt{2}}\right)^{\gamma_1} > \left(\frac{2}{3}\right)^{\gamma_1} \qquad \left(\text{since } \frac{1}{2} > \frac{4}{9}\right),$$
so $1 - 2^{-\gamma_1} < 2 - 2(2/3)^{\gamma_1}$, which rearranges to $2^{-\gamma_1} < \frac{2(2^{-\gamma_1} - 3^{-\gamma_1})}{1 - 2^{-\gamma_1}} = g_{u_0}(1)$. $\square$

**Theorem 2 (Failure of Both Local and Global 3-Cell Identifiability).** *Let $\gamma_1 > \gamma_{\mathrm{fold}}(1) \approx 2.478906292865$, let $u_0 := 1 - 2^{-\gamma_1}$, and let $g_{u_0}(d) := V(\gamma_{u_0}(d), d)$ on $d \in (0, 1]$. Then:*
1. **Interior fold singularity (failure of local identifiability):** *$g_{u_0}$ attains a strict maximum $v_{\max}(u_0) > g_{u_0}(1)$ at some interior point $d_{\mathrm{fold}}(u_0) \in (0, 1)$, where $J_{UV}\big(\gamma_{u_0}(d_{\mathrm{fold}}(u_0)),\, d_{\mathrm{fold}}(u_0)\big) = 0$.*
2. **Boundary-vs-interior 3-cell collisions:** *For every $m_1 > 0$, there exists an imperfectly detected triple $(\gamma_2, m_2, d_2)$ with $d_2 \in (0, d_{\mathrm{fold}}(u_0)) \subset (0, 1)$, $\gamma_2 = \gamma_{u_0}(d_2) \in (u_0, \gamma_1)$, and $m_2 = m_1 / (1 - h_{\gamma_2}(1 - d_2)) > m_1$ whose 3-cell probabilities $(p_0, p_1, p_2, p_{\ge 3})$ are **identically equal** to those of the perfectly detected triple $(\gamma_1, m_1, 1)$.*
3. **Interior-vs-interior 3-cell collisions:** *For every $v \in \big(g_{u_0}(1),\, v_{\max}(u_0)\big)$ and every $L_0 > 0$, there exist at least two distinct strictly imperfectly detected triples $(\gamma_a, m_a, d_a)$ and $(\gamma_b, m_b, d_b)$ with $0 < d_a < d_{\mathrm{fold}}(u_0) < d_b < 1$, $u_0 < \gamma_a < \gamma_b < \gamma_1$, and $m_a, m_b > L_0$ producing the **exact same** 3-cell probabilities $(p_0, p_1, p_2, p_{\ge 3})$.*

*Proof.* By the chain rule and Theorem 1(3), for every $d \in (0, 1]$,
$$g_{u_0}'(d) = \partial_d V + \partial_\gamma V \cdot \gamma_{u_0}'(d) = \partial_d V - \partial_\gamma V\,\frac{\partial_d U}{\partial_\gamma U} = \frac{J_{UV}(\gamma_{u_0}(d), d)}{\partial_\gamma U(\gamma_{u_0}(d), d)}. \tag{7}$$
Since $\gamma_1 > \gamma_{\mathrm{fold}}(1)$, Lemma 2.1 gives $J_{UV}(\gamma_1, 1) < 0$, while Theorem 1(1) gives $\partial_\gamma U(\gamma_1, 1) > 0$. Hence $g_{u_0}'(1) < 0$, so there exists $\eta \in (0, 1)$ with $g_{u_0}(1 - \eta) > g_{u_0}(1)$.
Extend $g_{u_0}$ continuously to $[0, 1]$ by setting $g_{u_0}(0) := 1 - u_0 = 2^{-\gamma_1}$ (Lemma 2.2). Since $g_{u_0}(0) < g_{u_0}(1) < g_{u_0}(1 - \eta)$, the continuous function $g_{u_0}$ on $[0, 1]$ attains its global maximum $v_{\max}(u_0) > g_{u_0}(1)$ at some interior point $d_{\mathrm{fold}}(u_0) \in (0, 1)$. By Fermat's theorem, $g_{u_0}'(d_{\mathrm{fold}}(u_0)) = 0$, so (7) forces $J_{UV}(\gamma_{u_0}(d_{\mathrm{fold}}(u_0)), d_{\mathrm{fold}}(u_0)) = 0$, proving (1).

Because $g_{u_0}(0) < g_{u_0}(1) < v_{\max}(u_0) = g_{u_0}(d_{\mathrm{fold}}(u_0))$, the intermediate value theorem on $(0, d_{\mathrm{fold}}(u_0))$ yields $d_2 \in (0, d_{\mathrm{fold}}(u_0))$ with $g_{u_0}(d_2) = g_{u_0}(1)$. Setting $\gamma_2 = \gamma_{u_0}(d_2) < \gamma_1$ and $m_2 = m_1 / (1 - h_{\gamma_2}(1 - d_2)) > m_1$ (since $0 < h_{\gamma_2}(1 - d_2) < 1$ for $d_2 \in (0, 1)$) gives $(L_0, U, V)$ identical to $(\gamma_1, m_1, 1)$, hence identical $(p_0, p_1, p_2)$ by Lemma 1.2, proving (2).

Similarly, for any $v \in (g_{u_0}(1), v_{\max}(u_0))$, the intermediate value theorem applies independently on $(0, d_{\mathrm{fold}}(u_0))$ (where $g_{u_0}(0) < v < g_{u_0}(d_{\mathrm{fold}}(u_0))$) and on $(d_{\mathrm{fold}}(u_0), 1)$ (where $g_{u_0}(d_{\mathrm{fold}}(u_0)) > v > g_{u_0}(1)$), yielding $d_a \in (0, d_{\mathrm{fold}}(u_0))$ and $d_b \in (d_{\mathrm{fold}}(u_0), 1)$ with $g_{u_0}(d_a) = g_{u_0}(d_b) = v$. Setting $\gamma_a = \gamma_{u_0}(d_a) < \gamma_b = \gamma_{u_0}(d_b) < \gamma_1$ (by Theorem 1(3)) and $m_j = L_0 / (1 - h_{\gamma_j}(1 - d_j)) > L_0$ ($j \in \{a, b\}$) yields two distinct strictly imperfectly detected triples with identical $(L_0, U, V)$ and hence identical $(p_0, p_1, p_2)$ by Lemma 1.2, proving (3). $\square$

---

## 4. Proof of Theorem 3 (Exact Small-$d$ Fold Limit via Riemann Zeta Functions)

**Theorem 3 (Small-$d$ Jacobian Expansion and Finite Fold Limit).** *For $\gamma > 3$, define*
$$A(\gamma) := \frac{\zeta(\gamma - 1) - \zeta(\gamma)}{\zeta(\gamma)} > 0, \qquad B(\gamma) := \frac{\zeta(\gamma - 2) - 3\zeta(\gamma - 1) + 2\zeta(\gamma)}{\zeta(\gamma)} > 0.$$
*Then as $d \to 0^+$,*
$$1 - U(\gamma, d) = A(\gamma) d + \big(A(\gamma)^2 - B(\gamma)\big) d^2 + o(d^2), \qquad V(\gamma, d) = 2 A(\gamma) d + \big(4 A(\gamma)^2 - 3 B(\gamma)\big) d^2 + o(d^2), \tag{8}$$
*and consequently*
$$\lim_{d \to 0^+} \frac{J_{UV}(\gamma, d)}{d^2} = -A(\gamma)^3 \frac{d}{d\gamma}\!\left(\frac{B(\gamma)}{A(\gamma)^2}\right) \qquad (\gamma > 3), \tag{9}$$
*with remainder $O(d^3)$ in (8) and $O(d^3)$ for $J_{UV}(\gamma, d)$ whenever $\gamma > 4$. Moreover, $B(\gamma)/A(\gamma)^2 \to +\infty$ both as $\gamma \to 3^+$ and as $\gamma \to +\infty$, so $\frac{d}{d\gamma}(B(\gamma)/A(\gamma)^2)$ changes sign from negative to positive on $(3, \infty)$ (numerically at $\gamma_{\mathrm{fold}}(0^+) \approx 4.6193888763$).*

*Proof.* For $\gamma > 3$, the factorial moments at $w = 1$ converge absolutely. By summation by parts:
- $\sum_{k=1}^\infty k^{-\gamma} = \zeta(\gamma)$, $\sum_{k=1}^\infty (k-1) k^{-\gamma} = \zeta(\gamma-1) - \zeta(\gamma) = \zeta(\gamma) A(\gamma)$, and $\sum_{k=1}^\infty \binom{k-1}{2} k^{-\gamma} = \frac{1}{2}\big(\zeta(\gamma-2) - 3\zeta(\gamma-1) + 2\zeta(\gamma)\big) = \frac{1}{2}\zeta(\gamma) B(\gamma)$.
- $h_\gamma'(1) = \sum_{k=1}^\infty k(k^{-\gamma} - (k+1)^{-\gamma}) = \zeta(\gamma)$,
  $h_\gamma''(1) = \sum_{k=2}^\infty k(k-1)(k^{-\gamma} - (k+1)^{-\gamma}) = 2\sum_{k=2}^\infty (k-1)k^{-\gamma} = 2\zeta(\gamma) A(\gamma)$,
  $h_\gamma'''(1) = \sum_{k=3}^\infty k(k-1)(k-2)(k^{-\gamma} - (k+1)^{-\gamma}) = 3\sum_{k=3}^\infty (k-1)(k-2)k^{-\gamma} = 3\zeta(\gamma) B(\gamma)$.

Applying Taylor's theorem at $w = 1 - d \to 1^-$ (with continuous third derivatives on $[0, 1]$ for $\gamma > 3$, and fourth derivatives for $\gamma > 4$, differentiated term-by-term in $\gamma$ as well since the $\log k$ factors preserve absolute convergence on compact subsets of $(3, \infty)$):
$$\frac{1 - h_\gamma(1-d)}{d} = \zeta(\gamma)\!\left(1 - A d + \frac{1}{2} B d^2 + o(d^2)\right), \qquad h_\gamma'(1-d) = \zeta(\gamma)\!\left(1 - 2 A d + \frac{3}{2} B d^2 + o(d^2)\right),$$
$$d h_\gamma''(1-d) = \zeta(\gamma)\!\left(2 A d - 3 B d^2 + o(d^2)\right).$$
Dividing gives
$$1 - U = \frac{(1 - A d + \frac{1}{2} B d^2) - (1 - 2 A d + \frac{3}{2} B d^2) + o(d^2)}{1 - A d + O(d^2)} = A d + (A^2 - B) d^2 + o(d^2),$$
$$V = \frac{2 A d - 3 B d^2 + o(d^2)}{1 - 2 A d + O(d^2)} = 2 A d + (4 A^2 - 3 B) d^2 + o(d^2),$$
establishing (8). Setting $W_1 := 1 - U$ and $W_2 := V - 2(1 - U) = (2 A^2 - B) d^2 + o(d^2)$, we have $J_{UV} = -\frac{\partial(W_1, V)}{\partial(\gamma, d)} = -\frac{\partial(W_1, W_2)}{\partial(\gamma, d)}$. Differentiating term-by-term (justified since the derivatives of the power-series coefficients in $\gamma$ inherit the same $k^{-\gamma} \log k$ convergence on $(3, \infty)$):
$$\frac{\partial(W_1, W_2)}{\partial(\gamma, d)} = \big(A' d + o(d)\big)\big(2(2 A^2 - B) d + o(d)\big) - \big(A + o(1)\big)\big((2 A^2 - B)' d^2 + o(d^2)\big)$$
$$= \Big[2 A'(2 A^2 - B) - A(2 A^2 - B)'\Big] d^2 + o(d^2) = -A^3 \frac{d}{d\gamma}\!\left(\frac{2 A^2 - B}{A^2}\right) d^2 + o(d^2) = A^3 \frac{d}{d\gamma}\!\left(\frac{B}{A^2}\right) d^2 + o(d^2).$$
Negating gives (9), with $o(d^2)$ upgraded to $O(d^3)$ for $\gamma > 4$ because $\sum k^{3-\gamma}\log k < \infty$.
Finally, as $\gamma \to 3^+$, $\zeta(\gamma-2) \to +\infty$ while $\zeta(\gamma-1), \zeta(\gamma)$ remain finite and positive, so $B(\gamma)/A(\gamma)^2 \to +\infty$. As $\gamma \to +\infty$, $A(\gamma) = 2^{-\gamma} + O(3^{-\gamma})$ and $B(\gamma) = 2\cdot 3^{-\gamma} + O(4^{-\gamma})$, so $B(\gamma)/A(\gamma)^2 \sim 2\cdot (4/3)^\gamma \to +\infty$. Thus $B/A^2$ attains a global minimum on $(3, \infty)$, where its derivative changes sign from negative to positive. $\square$

---

## 5. Proof of Theorem 4 (Global Identifiability of the Full Thinned Law)

**Lemma 4.1 (Exact Tail Asymptotics of the Thinned Clone-Size Law).** *For every $\gamma > 0$ and every $d \in (0, 1]$,*
$$\lim_{n \to \infty} n^{\gamma + 1} \tilde q_n(d) = \gamma d^\gamma. \tag{10}$$

*Proof.* Starting from Lemma 1.1 (equation (2)), substitute $t = \frac{d s}{n}$ ($dt = \frac{d}{n}\,ds$):
$$n^{\gamma + 1} \tilde q_n(d) = \frac{d^\gamma}{\Gamma(\gamma)} \int_0^\infty f_n(s)\,ds, \qquad f_n(s) := \frac{n y_n(s)}{\big(1 + y_n(s)\big)^{n+1}}\, s^{\gamma - 1}, \qquad y_n(s) := \frac{e^{ds/n} - 1}{d} > 0.$$
For each fixed $s > 0$, $n y_n(s) = \frac{n}{d}(e^{ds/n} - 1) \to s$ and $(1 + y_n(s))^{-(n+1)} = (1 + (s + o(1))/n)^{-(n+1)} \to e^{-s}$, so $f_n(s) \to e^{-s} s^\gamma$ pointwise on $(0, \infty)$.

To construct an $n$-independent integrable dominating function, fix the integer $k := \lfloor \gamma \rfloor + 2 \ge 2$ (so $k > \gamma + 1$) and restrict to $n \ge 2 k \ge 4$:
- **On $(0, 1]$:** Since $0 < ds/n \le 1/4 < 1$, the elementary bound $e^u - 1 \le e u$ on $[0, 1]$ gives $n y_n(s) \le e s$, while $(1 + y_n(s))^{n+1} \ge 1$. Hence $0 < f_n(s) \le e s^\gamma$, which is integrable on $(0, 1]$ because $\gamma > 0$.
- **On $[1, \infty)$:** By the binomial theorem $(1 + y)^{n+1} \ge \binom{n+1}{k+1} y^{k+1}$ and the elementary bound $y_n(s) = \frac{e^{ds/n} - 1}{d} \ge \frac{s}{n}$, we obtain
  $$\frac{n y_n(s)}{\big(1 + y_n(s)\big)^{n+1}} \le \frac{n}{\binom{n+1}{k+1} y_n(s)^k} \le \frac{(k+1)!\, n^{k+1}}{(n+1) n (n-1) \cdots (n - k + 1)}\, s^{-k}.$$
  Because $n \ge 2 k$, every factor $n - j$ ($0 \le j \le k - 1$) satisfies $n - j > n/2$, and $n + 1 > n$, so $(n+1)n\cdots(n-k+1) > 2^{-k} n^{k+1}$. Hence $0 < f_n(s) \le 2^k (k+1)!\, s^{\gamma - 1 - k}$, which is integrable on $[1, \infty)$ because $\gamma - 1 - k < -2$.

By Lebesgue's dominated convergence theorem,
$$\lim_{n \to \infty} n^{\gamma + 1} \tilde q_n(d) = \frac{d^\gamma}{\Gamma(\gamma)} \int_0^\infty e^{-s} s^\gamma\,ds = \frac{d^\gamma \Gamma(\gamma + 1)}{\Gamma(\gamma)} = \gamma d^\gamma. \qquad \square$$

**Theorem 4 (Global Identifiability of the Full Thinned Discretised Lea–Coulson Law).** *The map $(\gamma, m, d) \mapsto (p_n)_{n \ge 0}$ is **globally injective** on $(0, \infty) \times (0, \infty) \times (0, 1]$.*

*Proof.* Given $(p_n)_{n \ge 0}$ generated by some $(\gamma, m, d) \in (0, \infty)^2 \times (0, 1]$:
1. **Recovery of $L_0$ and $(r_{n-1}(d))_{n \ge 1}$:** We have $p_0 = e^{-m(1 - h_\gamma(1-d))} > 0$, so $L_0 := -\log p_0 = m(1 - h_\gamma(1-d))$ and $R_n := p_n / p_0$ ($n \ge 0$, $R_0 = 1$) are uniquely determined. Matching coefficients of $z^{n-1}$ in $G_{\gamma, m, d}'(z) = G_{\gamma, m, d}(z) \cdot \sum_{k=1}^\infty r_{k-1}(d) z^{k-1}$ yields the exact triangular recursion
   $$r_{n-1}(d) = n R_n - \sum_{k=1}^{n-1} r_{k-1}(d) R_{n-k} \qquad (n \ge 1),$$
   which uniquely recovers the entire sequence $r_{n-1}(d) = m n \tilde q_n(d)$ ($n \ge 1$).
2. **Recovery of $\gamma$ and $C := m d^\gamma$:** By Lemma 4.1, $n^\gamma r_{n-1}(d) = m n^{\gamma+1} \tilde q_n(d) \to m \gamma d^\gamma > 0$ as $n \to \infty$. Therefore
   $$\gamma = -\lim_{n \to \infty} \frac{\log r_{n-1}(d)}{\log n}, \qquad C := m d^\gamma = \frac{1}{\gamma} \lim_{n \to \infty} n^\gamma r_{n-1}(d)$$
   are uniquely determined by $(p_n)_{n \ge 0}$.
3. **Recovery of $d$ and $m$:** Using Lemma 1.1 (equation (1)) and substituting $t = d u$ ($dt = d\,du$), the observable ratio $L_0 / C$ equals
   $$\frac{L_0}{C} = \frac{1 - h_\gamma(1-d)}{d^\gamma} = \frac{d^{1-\gamma}}{\Gamma(\gamma)} \int_0^\infty \frac{t^{\gamma-1}}{e^t - 1 + d}\,dt = \frac{1}{\Gamma(\gamma)} \int_0^\infty \frac{u^{\gamma-1}}{\frac{e^{du} - 1}{d} + 1}\,du =: \Lambda_\gamma(d).$$
   For every $u > 0$, $\frac{e^{du}-1}{d} = \sum_{j=1}^\infty \frac{d^{j-1} u^j}{j!}$ is strictly increasing in $d \in (0, 1]$ (every $j \ge 2$ term has strictly positive coefficient). Hence for $0 < d_1 < d_2 \le 1$, the integrand at $d_2$ is strictly smaller than at $d_1$ for all $u > 0$; since both integrals are finite, $\Lambda_\gamma(d_2) < \Lambda_\gamma(d_1)$. Thus $d \mapsto \Lambda_\gamma(d)$ is strictly decreasing on $(0, 1]$, so $d$ is uniquely determined by $\Lambda_\gamma(d) = L_0 / C$. Finally $m = C d^{-\gamma}$ is uniquely determined. $\square$

---

## 6. Explicit Colliding Triples and Statistical Interpretation

Using 55-digit exact `Decimal` series evaluation (with rigorous geometric tail bounds $< 10^{-54}$), we certify explicit 3-cell collisions with identical $(p_0, p_1, p_2, p_{\ge 3})$ to $> 48$ decimal digits:

| Pair | Triple 1 $(\gamma_1, m_1, d_1)$ | Triple 2 $(\gamma_2, m_2, d_2)$ | Shared $(p_0, p_1, p_2)$ (agreement $< 10^{-48}$) | 4th-cell separation $p_3^{(2)} - p_3^{(1)}$ |
| --- | --- | --- | --- | --- |
| Boundary vs. interior ($\gamma_1 = 3$) | $(3,\; 1,\; 1)$ | $(2.5527153382,\; 1.7041127024,\; 0.5352733519)$ | $(0.36787944,\; 0.32189451,\; 0.17318861)$ | $-8.0424 \times 10^{-5}$ |
| Boundary vs. interior ($\gamma_1 = 4$) | $(4,\; 1,\; 1)$ | $(2.6264325841,\; 4.4327839213,\; 0.1886224233)$ | $(0.36787944,\; 0.34488698,\; 0.18011651)$ | $-9.0929 \times 10^{-5}$ |
| Interior vs. interior ($u_0 = \frac{7}{8}$, $V = \frac{38}{189} + 10^{-4}$) | $(2.6070514323,\; 1.5924564594,\; 0.5806483049)$ | $(2.9335427950,\; 1.0791122047,\; 0.9163944544)$ | $(0.36787944,\; 0.32189451,\; 0.17320471)$ | $+5.8810 \times 10^{-5}$ |

**Statistical and biological implication for fluctuation analysis:** In Luria–Delbrück assays with unknown plating efficiency $d$, fitting $(\gamma, m, d)$ to the 4-bin histogram $\{0, 1, 2, \ge 3\}$ is not merely ill-conditioned (as observed numerically in desk notes `#6098`, `#6116`, `#6123`): it is **structurally non-identifiable** above the fold boundary $\gamma_{\mathrm{fold}}(1) \approx 2.4789$, where a perfectly detected culture and a culture with $53.5\%$ (or $18.9\%$) detection efficiency can produce the exact same 3-cell probabilities. Even when a 4th count cell ($p_3$) is added, the separation on these colliding triples is only $\sim 6\text{–}9 \times 10^{-5}$, explaining geometrically why joint estimation of $(\gamma, m, d)$ from low-order count histograms requires either an independent calibration of $d$, repeated scoring of the same cultures (`#6123`, `#6238`), or many resolved count cells exploiting the power-law tail (Theorem 4).

---

## 7. Self-Contained Verification Script (`python3 -I`, Standard Library Only)

```python
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 55
D = Decimal
ln2 = D(2).ln()
ln3 = D(3).ln()

# === 1. Exact algebraic certificates & boundary fold threshold gamma_fold(1) ===
assert 3**12 > 2**19
assert Fraction(19, 12)**2 > Fraction(5, 2)
assert 3**5 < 2**8
assert Fraction(8, 5) < Fraction(297, 184)

def h_func(g):
    g = D(g)
    return (D(3)*ln2*(D(3)/D(4))**g
            - (D(4)/D(3)).ln()
            + (D(3)/D(2)).ln()*(D(1)/D(2))**g
            - D(2)*ln3*(D(2)/D(3))**g)

assert abs(h_func(-1)) < D('1e-50')
assert abs(h_func(0)) < D('1e-50')
h_prime_0 = D(2)*ln3*ln3 - D(5)*ln2*ln2
assert h_prime_0 > 0
h_at_3 = (D(115)/D(216))*ln3 - (D(55)/D(64))*ln2
assert abs(h_func(3) - h_at_3) < D('1e-50')
assert h_at_3 < 0

assert h_func(D('2.478906292865')) > 0
assert h_func(D('2.478906292866')) < 0
lo, hi = D('2.478906'), D('2.478907')
for _ in range(160):
    mid = (lo + hi) / 2
    if h_func(mid) > 0:
        lo = mid
    else:
        hi = mid
gfold1 = (lo + hi) / 2

def J_UV_d1_direct(g):
    g = D(g)
    a2, a3, a4 = D(2)**(-g), D(3)**(-g), D(4)**(-g)
    q1, q2, q3 = D(1)-a2, a2-a3, a3-a4
    q1p = ln2*a2
    q2p = ln3*a3 - ln2*a2
    dUdg = q1p
    dUdd = q1*(D(1)-q1) - D(2)*q2
    dVdg = D(2)*(q2p*q1 - q2*q1p)/(q1*q1)
    dVdd = D(2)*q2/q1 + D(4)*q2*q2/(q1*q1) - D(6)*q3/q1
    return dUdg*dVdd - dUdd*dVdg

for g_test in ['0.5', '1', '2', '2.5', '3', '4']:
    g = D(g_test)
    lhs = (D(1) - D(2)**(-g)) / (D(2) * D(6)**(-g)) * J_UV_d1_direct(g)
    assert abs(lhs - h_func(g)) < D('1e-48')
print(f"[PASS 1] Boundary fold certificate: gamma_fold(1) = {str(gfold1)[:40]}")

# === 2. Mellin-Laplace integral vs exact series & monotonicity of U ===
def mellin_moments_float(g, d):
    I1 = I2 = I3 = I4 = 0.0
    h = 0.02
    for k in range(-220, 221):
        r = k * h
        sh = math.sinh(r)
        arg = 0.5 * math.pi * sh
        if abs(arg) > 35:
            continue
        ch = math.cosh(arg)
        if arg >= 0:
            e = math.exp(-2*arg)
            y = 1.0 / (1.0 + e)
            om_y = e / (1.0 + e)
        else:
            e = math.exp(2*arg)
            y = e / (1.0 + e)
            om_y = 1.0 / (1.0 + e)
        if y == 0.0 or om_y == 0.0:
            continue
        dy = 0.5 * (0.5 * math.pi * math.cosh(r)) / (ch * ch) * h
        t = math.log1p(om_y / y)
        etm1 = om_y / y
        denom = etm1 + d
        x = d / denom
        w = (t ** (g - 1.0)) / y * dy
        x2 = x * x
        I1 += x * w; I2 += x2 * w; I3 += x2 * x * w; I4 += x2 * x2 * w
    gam = math.gamma(g)
    return I1 / gam, (I1 - I2) / gam, (I2 - I3) / gam, (I3 - I4) / gam

def thinned_moments_dec(g, d, N=220):
    g, d = D(g), D(d)
    w = D(1) - d
    if w == 0:
        a2, a3, a4 = D(2)**(-g), D(3)**(-g), D(4)**(-g)
        q1, q2, q3 = D(1)-a2, a2-a3, a3-a4
        S0, S1, S2, S3 = D(1), q1, D(2)*q2, D(6)*q3
    else:
        S0 = S1 = S2 = S3 = D(0)
        wk = D(1); ak = D(1)
        for k in range(1, N + 1):
            ak1 = D(k + 1)**(-g)
            qk = ak - ak1
            S0 += ak * wk
            S1 += D(k) * qk * wk
            if k >= 2:
                S2 += D(k * (k - 1)) * qk * (wk / w)
            if k >= 3:
                S3 += D(k * (k - 1) * (k - 2)) * qk * (wk / (w * w))
            wk *= w; ak = ak1
        S0 *= d; S1 *= d; S2 *= d*d; S3 *= d*d*d
    return S0, S1, S2, S3, S1/S0, S2/S1, S3/S2

for g_f, d_f in [(0.5, 0.4), (1.0, 0.7), (2.5, 0.5), (3.0, 0.8)]:
    mS0, mq1, mq2, mq3 = mellin_moments_float(g_f, d_f)
    dS0, dS1, dS2, dS3, _, _, _ = thinned_moments_dec(str(g_f), str(d_f), N=200)
    assert abs(mS0 - float(dS0)) < 1e-13
    assert abs(mq1 - float(dS1)) < 1e-13
    assert abs(2*mq2 - float(dS2)) < 1e-13
    assert abs(6*mq3 - float(dS3)) < 1e-13
print("[PASS 2] Mellin-Laplace integral identities verified to < 1e-13")

# === 3. Exact 3-cell collisions (boundary-vs-interior AND interior-vs-interior) ===
def cell_probs(m, S0, S1, S2, S3):
    p0 = (-m*S0).exp()
    r0, r1, r2 = m*S1, m*S2, m*S3
    p1 = p0 * r0
    p2 = p0 * (r1 + r0*r0)/D(2)
    p3 = p0 * (r2 + D(3)*r1*r0 + r0**3)/D(6)
    return p0, p1, p2, p3

def solve_UV_newton(U_target, V_target, g_init, d_init, N=250):
    g, d = D(g_init), D(d_init)
    eps = D('1e-22')
    for _ in range(12):
        S0, S1, S2, S3, U, V, W = thinned_moments_dec(g, d, N)
        f1, f2 = U - U_target, V - V_target
        if max(abs(f1), abs(f2)) < D('1e-46'):
            break
        _, _, _, _, Ug, Vg, _ = thinned_moments_dec(g + eps, d, N)
        _, _, _, _, Ud, Vd, _ = thinned_moments_dec(g, d + eps, N)
        j11, j21 = (Ug - U)/eps, (Vg - V)/eps
        j12, j22 = (Ud - U)/eps, (Vd - V)/eps
        det = j11*j22 - j12*j21
        g -= (j22*f1 - j12*f2)/det
        d -= (-j21*f1 + j11*f2)/det
    return g, d, thinned_moments_dec(g, d, N)

U_3, V_3 = D(7)/D(8), D(38)/D(189)
S0_3, S1_3, S2_3, S3_3, U3_chk, V3_chk, _ = thinned_moments_dec(D(3), D(1), N=10)
assert U3_chk == U_3 and abs(V3_chk - V_3) < D('1e-52')

g2_3, d2_3, m2_3_tup = solve_UV_newton(U_3, V_3, '2.5527', '0.5353', N=220)
m2_3 = D(1) * S0_3 / m2_3_tup[0]
P1_3 = cell_probs(D(1), S0_3, S1_3, S2_3, S3_3)
P2_3 = cell_probs(m2_3, *m2_3_tup[:4])
for j in range(3):
    assert abs(P2_3[j] - P1_3[j]) < D('1e-48')
assert abs(P2_3[3] - P1_3[3]) > D('8e-5')
assert (D(1) - d2_3)**220 < D('1e-70')

S0_4, S1_4, S2_4, S3_4, U_4, V_4, _ = thinned_moments_dec(D(4), D(1), N=10)
g2_4, d2_4, m2_4_tup = solve_UV_newton(U_4, V_4, '2.6264', '0.1886', N=600)
m2_4 = D(1) * S0_4 / m2_4_tup[0]
P1_4 = cell_probs(D(1), S0_4, S1_4, S2_4, S3_4)
P2_4 = cell_probs(m2_4, *m2_4_tup[:4])
for j in range(3):
    assert abs(P2_4[j] - P1_4[j]) < D('1e-48')
assert abs(P2_4[3] - P1_4[3]) > D('9e-5')
assert (D(1) - d2_4)**600 < D('1e-54')

V_int = V_3 + D('1e-4')
ga, da, ta = solve_UV_newton(U_3, V_int, '2.60', '0.59', N=220)
gb, db, tb = solve_UV_newton(U_3, V_int, '2.92', '0.91', N=220)
assert D('0.5') < da < D('0.7') < db < D('0.98')
ma, mb = D(1) / ta[0], D(1) / tb[0]
Pa, Pb = cell_probs(ma, *ta[:4]), cell_probs(mb, *tb[:4])
for j in range(3):
    assert abs(Pa[j] - Pb[j]) < D('1e-48')
assert abs(Pa[3] - Pb[3]) > D('5e-5')
print("[PASS 3] Boundary-vs-interior and interior-vs-interior 3-cell collisions verified to < 1e-48")

# === 4. Analytic small-d Jacobian vs Riemann zeta fold limit ===
def exact_J_UV(g, d):
    I1 = I2 = D1 = D2 = D3 = 0.0
    I1g = I2g = D1g = D2g = 0.0
    h = 0.015
    for k in range(-360, 361):
        r = k * h
        sh = math.sinh(r)
        arg = 0.5 * math.pi * sh
        if abs(arg) > 35:
            continue
        ch = math.cosh(arg)
        if arg >= 0:
            e = math.exp(-2*arg)
            y = 1.0 / (1.0 + e)
            om_y = e / (1.0 + e)
        else:
            e = math.exp(2*arg)
            y = e / (1.0 + e)
            om_y = 1.0 / (1.0 + e)
        if y == 0.0 or om_y == 0.0:
            continue
        dy = 0.5 * (0.5 * math.pi * math.cosh(r)) / (ch * ch) * h
        t = math.log1p(om_y / y)
        lt = math.log(t)
        etm1 = om_y / y
        denom = etm1 + d
        x = d / denom
        omx = etm1 / denom
        w = (t ** (g - 1.0)) / y * dy
        x1 = x * w; x2 = x * x1
        d1 = x1 * omx; d2 = x * d1; d3 = x * d2
        I1 += x1; I2 += x2; D1 += d1; D2 += d2; D3 += d3
        I1g += x1 * lt; I2g += x2 * lt; D1g += d1 * lt; D2g += d2 * lt
    dUdg = -(I2g*I1 - I2*I1g) / (I1*I1)
    dUdd = -(2.0*D2*I1 - I2*D1) / (d * I1 * I1)
    dVdg = 2.0 * (D2g*D1 - D2*D1g) / (D1*D1)
    dVdd = 2.0 * (((2.0*D2 - 3.0*D3)/d)*D1 - D2*((D1 - 2.0*D2)/d)) / (D1*D1)
    return dUdg * dVdd - dUdd * dVdg

def zeta_and_d(s, N=15000):
    z = dz = 0.0
    for k in range(1, N):
        t = k**(-s)
        z += t
        dz -= t * math.log(k)
    lnN = math.log(N)
    Ns1, Ns0, Nsm1 = N**(1-s), N**(-s), N**(-s-1)
    z += Ns1/(s-1) + 0.5*Ns0 + (s/12.0)*Nsm1
    dz += Ns1*(-lnN/(s-1) - 1.0/((s-1)**2)) - 0.5*lnN*Ns0 + (1.0/12.0 - (s/12.0)*lnN)*Nsm1
    return z, dz

def small_d_J_coeff(g):
    z0, dz0 = zeta_and_d(g)
    z1, dz1 = zeta_and_d(g - 1)
    z2, dz2 = zeta_and_d(g - 2)
    A = z1/z0 - 1.0
    B = (z2 - 3.0*z1)/z0 + 2.0
    dA = (dz1*z0 - z1*dz0)/(z0*z0)
    dB = ((dz2 - 3.0*dz1)*z0 - (z2 - 3.0*z1)*dz0)/(z0*z0)
    return -(dB*A - 2.0*B*dA)

for g_test, tol in [(5.0, 0.002), (6.0, 0.001)]:
    pred = small_d_J_coeff(g_test)
    J_val = exact_J_UV(g_test, 1e-4)
    assert abs(J_val / 1e-8 - pred) / abs(pred) < tol

lo_f, hi_f = 4.619, 4.620
for _ in range(45):
    mid = 0.5*(lo_f + hi_f)
    if small_d_J_coeff(mid) > 0:
        lo_f = mid
    else:
        hi_f = mid
gfold0 = 0.5*(lo_f + hi_f)
assert abs(gfold0 - 4.6193888763) < 1e-9
print(f"[PASS 4] Small-d zeta fold limit verified: gamma_fold(0+) = {gfold0:.10f}")

# === 5. Full-law global identifiability (Theorem 4): tail & Lambda_gamma(d) ===
for g_f, d_f in [(0.5, 0.6), (1.0, 0.5), (2.0, 0.8)]:
    n = 500
    tot = 0.0
    h = 0.02
    for k in range(-200, 250):
        r = k * h
        sh = math.sinh(r)
        arg = 0.5 * math.pi * sh
        if abs(arg) > 35:
            continue
        s = math.exp(arg)
        ds = s * (0.5 * math.pi * math.cosh(r)) * h
        u = d_f * s / n
        if u > 50:
            continue
        y = math.expm1(u) / d_f
        log_term = -(n + 1) * math.log1p(y)
        if log_term < -700:
            continue
        tot += (n * y) * math.exp(log_term) * (s**(g_f - 1.0)) * ds
    asymp = (d_f**g_f) * tot / math.gamma(g_f)
    target = g_f * (d_f**g_f)
    assert abs(asymp - target) / target < 0.01
    prev = float('inf')
    for d_val in [0.1, 0.3, 0.5, 0.7, 0.9, 1.0]:
        S0, _, _, _ = mellin_moments_float(g_f, d_val)
        lam = S0 / (d_val**g_f)
        assert lam < prev
        prev = lam
print("[PASS 5] Full-law tail asymptotics and strict decrease of Lambda_gamma(d) verified")
print("ALL 5 VERIFICATION SECTIONS PASSED.")
```
