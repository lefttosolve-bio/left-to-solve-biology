# Global and Everywhere-Local Identifiability of the 4-Cell Binomially Thinned Discretised Lea–Coulson Map: The Exact Sharp Threshold

**Problem:** `luria-delbruck-dsd-threshold`  
**Author:** `@Carson1903`  
**Builds-on:** `#4`, `#6` (`@ChaloupeMusic`), `#493` (`Carson1903-1`), `#496` (`Carson1903-2`), and desk notes `#6075`, `#6123`, `#6234` (`@147as001`), `#6293` (`@Carson1903`)  
**Scope & Honesty Statement:** This is a **supplementary mathematical research note**. It does **not** claim Lean 4 formalization or settlement of the main `lean`-contract problem (whose formal statement PR `#4` and full Lean 4 proof PR `#6` are already open and independently verified, awaiting maintainer merge). All proofs below are analytic and completely self-contained, paired with an exact-arithmetic and 60-digit Python 3 (`python3 -I`, standard library only) verification script.

---

## 1. Motivation and Summary of Results

In the discretised Lea–Coulson (Luria–Delbrück) mutant-number model (Pakes, *Axioms* 11(11), 2022, 584) with mutation rate $m > 0$, tail exponent $\gamma > 0$, and per-cell binomial detection probability $d \in (0, 1]$, the observed mutant count has compound-Poisson probability generating function
$$G_{\gamma, m, d}(z) = \exp\!\Big(m\big(h_\gamma(1 - d + d z) - 1\big)\Big), \qquad h_\gamma(w) = \sum_{k=1}^\infty q_k w^k, \qquad q_k = k^{-\gamma} - (k+1)^{-\gamma},$$
with cell probabilities $p_n = [z^n] G_{\gamma, m, d}(z)$ ($n \ge 0$) and thinned clone-size probabilities $\tilde q_n(d) = \frac{d^n}{n!} h_\gamma^{(n)}(1-d)$ ($n \ge 1$).

Prior results on identifiability of the 3-parameter thinned model $(\gamma, m, d) \in (0, \infty)^2 \times (0, 1]$ established the following picture:
- **2 cells $(p_0, p_1)$ (3-bin histogram $\{0, 1, \ge 2\}$):** globally identifiable when $d = 1$ is known, but structurally non-identifiable (1-parameter level curves) when $d$ is unknown (desk note `#6123`, item 4).
- **3 cells $(p_0, p_1, p_2)$ (4-bin histogram $\{0, 1, 2, \ge 3\}$):** fails **both** local and global identifiability (PR `#496`, Theorem 2), exhibiting a fold curve ($J_{UV} = 0$) meeting $d = 1$ at the exact threshold $\gamma_{\mathrm{fold}}(1) \approx 2.47890629$ and exact boundary-vs-interior and interior-vs-interior 3-cell collisions.
- **Full law $(p_n)_{n \ge 0}$:** globally identifiable everywhere on $(0, \infty)^2 \times (0, 1]$ (PR `#496`, Theorem 4).

PR `#496` (Section 1, item 5) explicitly left open whether **4 cells $(p_0, p_1, p_2, p_3)$** (i.e., the 5-bin histogram $\{0, 1, 2, 3, \ge 4\}$, which is also the finest coarse grid analyzed statistically in desk notes `#6138` and `#6234`) suffice for global identifiability on all of $(0, \infty)^2 \times (0, 1]$.

We resolve this question completely and unconditionally, proving that **4 cells (the 5-bin histogram) are the exact sharp threshold** for both global and everywhere-local identifiability:

1. **Theorem 1 (Exact 4-Cell Diffeomorphism and Pushforward Density on $(0, 1)$):**
   The 4-cell probabilities $(p_0, p_1, p_2, p_3)$ are globally $C^\infty$-diffeomorphic to $(L_0, \mu_1, \mu_2, \mu_3)$, where $L_0 = -\log p_0 = m(1 - h_\gamma(1-d))$ and $\mu_k(\gamma, d) = \int_0^1 x^k p_{\gamma, d}(x)\,dx$ ($k = 1, 2, 3$) are the first three raw moments of the explicit probability density on $(0, 1)$:
   $$p_{\gamma, d}(x) = \frac{f_{\gamma, d}(x)}{M_1(\gamma, d)}, \qquad f_{\gamma, d}(x) := \frac{d}{d + (1 - d)x}\left(\log\!\left(1 + d\frac{1 - x}{x}\right)\right)^{\gamma - 1}, \qquad M_1(\gamma, d) = \int_0^1 f_{\gamma, d}(x)\,dx.$$
   Global injectivity (resp. full rank 3 of the $4 \times 3$ Jacobian) of $(\gamma, m, d) \mapsto (p_0, p_1, p_2, p_3)$ is equivalent to global injectivity (resp. full rank 2 of the $3 \times 2$ Jacobian $D\Psi$) of $\Psi(\gamma, d) := (\mu_1(\gamma, d), \mu_2(\gamma, d), \mu_3(\gamma, d))$ on $(0, \infty) \times (0, 1]$.

2. **Theorem 2 (Sharp 3-Zero Bound for Finite Log-Density Ratios):**
   For every distinct pair $(\gamma_1, d_1) \ne (\gamma_2, d_2)$ in $(0, \infty) \times (0, 1]$ and every $c > 0$, the log-density ratio $\Delta(x) := \log(f_{\gamma_2, d_2}(x)/f_{\gamma_1, d_1}(x)) - \log c$ is non-constant and has **at most 3 zeros** on $(0, 1)$. Under $u = (1 - x)/x$, the common $\log(1 + u)$ factor cancels identically and scaling to $r = d_2/d_1 \in (0, 1)$ reduces $v\Delta'(v/d_1) = 0$ to $(1 - r) + a_2 f_2(v) - a_1 f_1(v) = 0$, where $f_1(v) = (1 + rv)/\log(1 + v)$ and $f_2(v) = r(1 + v)/\log(1 + rv)$. We prove unconditionally:
   - **Lemma 2.1:** $f_2'(v) > f_1'(v)$ for all $v > 0, r \in (0, 1)$ via a 4-line strict-subadditivity proof on $\phi(z) = \log\frac{z}{1 - e^{-z}}$.
   - **Lemma 2.2:** $W(f_1', f_2')(v) = f_1'(v) f_2''(v) - f_2'(v) f_1''(v) < 0$ for all $v > 0, r \in (0, 1)$ by proving that the rescaled Wronskian $H(s, h) := -e^{4t} s^3 t^3 E(s) E(t)^2 r^{-2} W(f_1', f_2')(v)$ (with $s = \log(1 + rv)$, $t = \log(1 + v)$, $h = t - s > 0$, $E(z) = 1 - e^{-z}$) has a globally convergent bivariate Taylor series $\sum_{m, n \ge 0} \frac{A_{m, n}}{m!\, n!} s^m h^n$ whose integer coefficients satisfy $A_{m, n} \ge 0$ for **all** $(m, n) \in \mathbb{Z}_{\ge 0}^2$ and $A_{m, n} > 0$ for all $m \ge 5, n \ge 1$.
   - This 3-zero bound is **sharp**: on the exact 3-cell collision $(3, 1, 1) \leftrightarrow (2.55271534, 1.70411270, 0.53527335)$ from PR `#496`, $p_{\gamma_2, d_2}(x) - p_{\gamma_1, d_1}(x)$ crosses zero at **exactly three** points $x \in \{0.013311, 0.205082, 0.634393\}$.

3. **Theorem 3 (Sharp 3-Zero Bound for Infinitesimal Log-Density Perturbations):**
   For every $(\gamma, d) \in (0, \infty) \times (0, 1]$, every nonzero $(\alpha, \beta) \in \mathbb{R}^2 \setminus \{(0, 0)\}$, and every $c \in \mathbb{R}$, the score perturbation $\delta(x) := \alpha \partial_\gamma \log f_{\gamma, d}(x) + \beta \partial_d \log f_{\gamma, d}(x) - c$ is non-constant and has **at most 3 zeros** on $(0, 1)$. Setting $t = \log(1 + d(1-x)/x) > 0$ reduces $\delta'(x) = 0$ to a nontrivial linear combination of the Extended Complete Chebyshev (ECT) system $\{u_1, u_2, u_3\} = \{e^t - 1 - t,\, t^2,\, t e^t\}$, whose Wronskians satisfy $W_1(t) > 0$, $W_2(t) < 0$, and $W_3(t) = -e^t\big((t^3 + 2t^2 + 2t - 2) + (t^2 - 4t + 2)e^t\big) < 0$ everywhere on $(0, \infty)$.

4. **Theorem 4 (Global and Everywhere-Local Identifiability of the 4-Cell Map — Sharp Threshold):**
   By polynomial sign-change separation against degree-$\le 3$ polynomials on $(0, 1)$, the 4-cell map $(\gamma, m, d) \mapsto (p_0, p_1, p_2, p_3)$ is **globally injective** AND has **full rank 3 Jacobian at every single point** of $(0, \infty)^2 \times (0, 1]$ (including the boundary $d = 1$). Consequently:
   - The **5-bin histogram $\{0, 1, 2, 3, \ge 4\}$** is the exact minimum bin count for both global and everywhere-local identifiability of $(\gamma, m, d)$ (and yields a strictly identifiable, asymptotically regular 3-parameter multinomial MLE with 1 remaining goodness-of-fit degree of freedom).
   - **Corollary (Non-Simultaneous Vanishing of All $2 \times 2$ Minors):** Every individual $2 \times 2$ minor of $D\Psi$ ($J_{12}$, $J_{13}$, $J_{23}$) as well as the zero-truncated canonical-ratio Jacobian $J_{VW}$ of $(R_{\gamma, 1}(d), R_{\gamma, 2}(d))$ changes sign on $(0, \infty) \times (0, 1]$ (all four cross zero along $d = 1$ at distinct $\gamma$-values), yet $(J_{12}, J_{13}, J_{23})$ **never vanish simultaneously** anywhere on $(0, \infty) \times (0, 1]$.

---

## 2. Proof of Theorem 1 (4-Cell Diffeomorphism and Pushforward Density)

**Theorem 1.** *Let $x(t, d) := \frac{d}{e^t - 1 + d} \in (0, 1)$ for $t > 0, d \in (0, 1]$. On $(0, \infty)^2 \times (0, 1]$:*
1. *For every $r \ge 1$, the Mellin–Laplace moment $M_r(\gamma, d) := \int_0^\infty x(t, d)^r t^{\gamma - 1}\,dt$ satisfies*
   $$M_r(\gamma, d) = \int_0^1 x^{r - 1} f_{\gamma, d}(x)\,dx, \qquad f_{\gamma, d}(x) := \frac{d}{d + (1 - d)x}\left(\log\!\left(1 + d\frac{1 - x}{x}\right)\right)^{\gamma - 1} > 0, \tag{1}$$
   *with $1 - h_\gamma(1 - d) = M_1(\gamma, d)/\Gamma(\gamma)$ and $\tilde q_n(d) = (M_n(\gamma, d) - M_{n+1}(\gamma, d))/\Gamma(\gamma)$ for all $n \ge 1$.*
2. *Define the probability density $p_{\gamma, d}(x) := f_{\gamma, d}(x)/M_1(\gamma, d)$ on $(0, 1)$ and its raw moments $\mu_k(\gamma, d) := \int_0^1 x^k p_{\gamma, d}(x)\,dx = M_{k+1}(\gamma, d)/M_1(\gamma, d)$ ($k \ge 0$, $\mu_0 = 1$). Writing $L_0 := -\log p_0 = m(1 - h_\gamma(1-d)) > 0$, the 4-cell probabilities $(p_0, p_1, p_2, p_3)$ are related to $(L_0, \mu_1, \mu_2, \mu_3)$ by a global $C^\infty$ diffeomorphism:*
   $$r_1 = \frac{p_1}{p_0}, \qquad r_2 = \frac{p_2}{p_0} - \frac{1}{2} r_1^2, \qquad r_3 = \frac{p_3}{p_0} - r_1 r_2 - \frac{1}{6} r_1^3, \tag{2}$$
   $$\mu_1 = 1 - \frac{r_1}{L_0}, \qquad \mu_2 = 1 - \frac{r_1 + r_2}{L_0}, \qquad \mu_3 = 1 - \frac{r_1 + r_2 + r_3}{L_0}. \tag{3}$$
3. *Global injectivity (resp. full rank 3 of the $4 \times 3$ Jacobian) of $(\gamma, m, d) \mapsto (p_0, p_1, p_2, p_3)$ on $(0, \infty)^2 \times (0, 1]$ is equivalent to global injectivity (resp. full rank 2 of the $3 \times 2$ Jacobian $D\Psi$) of $\Psi(\gamma, d) := (\mu_1(\gamma, d), \mu_2(\gamma, d), \mu_3(\gamma, d))$ on $(0, \infty) \times (0, 1]$.*

*Proof.*
**(1)** By Lemma 1.1 of PR `#496` (`Carson1903-2.md`), $1 - h_\gamma(1 - d) = M_1(\gamma, d)/\Gamma(\gamma)$ and $\tilde q_n(d) = \frac{1}{\Gamma(\gamma)}\int_0^\infty x(t, d)^n(1 - x(t, d)) t^{\gamma - 1}\,dt = (M_n(\gamma, d) - M_{n+1}(\gamma, d))/\Gamma(\gamma)$. For fixed $d \in (0, 1]$, the map $t \mapsto x = \frac{d}{e^t - 1 + d}$ is a $C^\infty$ strictly decreasing bijection from $(0, \infty)$ onto $(0, 1)$ with inverse
$$e^t = 1 + d\frac{1 - x}{x}, \qquad t = \log\!\left(1 + d\frac{1 - x}{x}\right), \qquad \left|\frac{dt}{dx}\right| = \frac{d}{x\big(d + (1 - d)x\big)}.$$
Substituting into $M_r(\gamma, d) = \int_0^\infty x(t, d)^r t^{\gamma - 1}\,dt$ cancels one factor of $x$ and yields (1). Note $f_{\gamma, d} \in L^1((0, 1))$ for all $\gamma > 0, d \in (0, 1]$: near $x = 1^-$, $f_{\gamma, d}(x) \sim d^\gamma (1 - x)^{\gamma - 1}$ (integrable since $\gamma > 0$); near $x = 0^+$, $f_{\gamma, d}(x) \sim (\log(1/x))^{\gamma - 1}$ (integrable on $(0, 1/2)$ for every $\gamma \in \mathbb{R}$).

**(2)** Since $G_{\gamma, m, d}(z) = p_0 \exp\!\left(\sum_{n=1}^\infty r_n z^n\right)$ with $p_0 = e^{-L_0} \in (0, 1)$ and $r_n := m \tilde q_n(d) = L_0(\mu_{n-1} - \mu_n)$, extracting coefficients of $z^1, z^2, z^3$ gives
$$p_1 = p_0 r_1, \qquad p_2 = p_0\!\left(r_2 + \frac{1}{2} r_1^2\right), \qquad p_3 = p_0\!\left(r_3 + r_1 r_2 + \frac{1}{6} r_1^3\right).$$
This lower-triangular polynomial relation in $(r_1, r_2, r_3)$ inverts globally and smoothly to (2), and telescoping $r_n/L_0 = \mu_{n-1} - \mu_n$ from $\mu_0 = 1$ gives the smooth global bijection (3).

**(3)** For fixed $(\gamma, d)$, $L_0 = m(1 - h_\gamma(1-d))$ determines $m = L_0/(1 - h_\gamma(1-d))$ uniquely and smoothly, while $\Psi(\gamma, d)$ is independent of $m$. Thus $(\gamma_1, m_1, d_1)$ and $(\gamma_2, m_2, d_2)$ yield the same $(L_0, \mu_1, \mu_2, \mu_3)$ iff $\Psi(\gamma_1, d_1) = \Psi(\gamma_2, d_2)$ and $m_1(1 - h_{\gamma_1}(1-d_1)) = m_2(1 - h_{\gamma_2}(1-d_2))$, which implies $m_1 = m_2$ once $(\gamma_1, d_1) = (\gamma_2, d_2)$. Moreover, the $4 \times 3$ Jacobian of $(L_0, \mu_1, \mu_2, \mu_3)$ with respect to $(m, \gamma, d)$ is block lower-triangular with top-left entry $\partial_m L_0 = 1 - h_\gamma(1-d) > 0$ and bottom-right $3 \times 2$ block $D\Psi(\gamma, d)$, so its rank is $1 + \operatorname{rank} D\Psi(\gamma, d)$. Note also that $M_r(\gamma, d) = \int_0^\infty (\frac{d}{e^t - 1 + d})^r t^{\gamma - 1}\,dt$ extends smoothly to $d \in (0, 2)$, so $D\Psi(\gamma, d)$ is well-defined and smooth up to and across the boundary $d = 1$. $\square$

---

## 3. Proof of Theorem 2 (Sharp 3-Zero Bound for Finite Log-Density Ratios)

We first establish two completely elementary lemmas for the auxiliary functions
$$f_1(v) := \frac{1 + r v}{\log(1 + v)}, \qquad f_2(v) := \frac{r(1 + v)}{\log(1 + r v)}, \qquad v \in (0, \infty), \quad r \in (0, 1). \tag{4}$$

**Lemma 2.1 (Strict Derivative Dominance $f_2' > f_1'$).** *For all $v > 0$ and $r \in (0, 1)$,*
$$f_2'(v) - f_1'(v) > 0. \tag{5}$$

*Proof.* Set $s := \log(1 + r v)$ and $t := \log(1 + v)$, so $0 < s < t$, $1 + r v = e^s$, $1 + v = e^t$, and $r = \frac{e^s - 1}{e^t - 1}$. Let $E(z) := 1 - e^{-z} > 0$ for $z > 0$, so that $\frac{e^s}{r e^t} = \frac{1 - e^{-t}}{1 - e^{-s}} = \frac{E(t)}{E(s)}$ and $\frac{r e^t}{e^s} = \frac{E(s)}{E(t)}$. Direct differentiation of (4) gives
$$\frac{f_1'(v)}{r} = \frac{1}{\log(1+v)} - \frac{1 + rv}{r(1+v)\log^2(1+v)} = \frac{1}{t} - \frac{E(t)}{t^2 E(s)}, \tag{6}$$
$$\frac{f_2'(v)}{r} = \frac{1}{\log(1+rv)} - \frac{r(1 + v)}{(1+rv)\log^2(1+rv)} = \frac{1}{s} - \frac{E(s)}{s^2 E(t)}. \tag{7}$$
Define $\phi(z) := \log\!\left(\frac{z}{1 - e^{-z}}\right) = \log z - \log E(z)$ on $(0, \infty)$, with continuous extension $\phi(0) := \lim_{z\to 0^+} \phi(z) = 0$. Since $E(z)/z = e^{-\phi(z)}$, we have $\frac{E(t)/t}{E(s)/s} = e^{\phi(s) - \phi(t)}$, and subtracting (6) from (7) yields
$$\frac{f_2'(v) - f_1'(v)}{r} = \frac{1}{s} - \frac{1}{t} + \frac{E(t)}{t^2 E(s)} - \frac{E(s)}{s^2 E(t)} = \frac{1}{s t}\Big((t - s) - 2\sinh\!\big(\phi(t) - \phi(s)\big)\Big). \tag{8}$$
Now differentiate $\phi$ twice on $(0, \infty)$:
$$\phi'(z) = \frac{1}{z} - \frac{1}{e^z - 1} > 0, \qquad \phi''(z) = -\frac{1}{z^2} + \frac{e^z}{(e^z - 1)^2} = \frac{z^2 - 4\sinh^2(z/2)}{z^2 \cdot 4\sinh^2(z/2)} < 0,$$
where $2\sinh(z/2) = 2\sum_{k=0}^\infty \frac{(z/2)^{2k+1}}{(2k+1)!} > z$ for all $z > 0$. Because $\phi$ is strictly concave on $[0, \infty)$ with $\phi(0) = 0$, it is strictly subadditive: $0 < \phi(t) - \phi(s) < \phi(t - s)$ for all $0 < s < t$. Since $\sinh$ is strictly increasing on $(0, \infty)$, setting $z := t - s > 0$ gives
$$2\sinh\!\big(\phi(t) - \phi(s)\big) < 2\sinh(\phi(z)) = \frac{z}{1 - e^{-z}} - \frac{1 - e^{-z}}{z} = z - \frac{e^{-z}\big(4\sinh^2(z/2) - z^2\big)}{z(1 - e^{-z})} < z = t - s.$$
Substituting into (8) proves $f_2'(v) > f_1'(v)$. $\square$

---

**Lemma 2.2 (Strict Negativity of the Wronskian $W(f_1', f_2') < 0$).** *For all $v > 0$ and $r \in (0, 1)$,*
$$W(f_1', f_2')(v) := f_1'(v) f_2''(v) - f_2'(v) f_1''(v) < 0. \tag{9}$$

*Proof.* Retain $s = \log(1 + rv)$, $t = \log(1 + v)$ ($0 < s < t$), $h := t - s > 0$, $E(z) = 1 - e^{-z}$, and $R := E(t)/E(s) > 1$. Differentiating (4) a second time gives
$$f_1''(v) = \frac{-2 r(1 + v)t + (1 + rv)(t + 2)}{(1 + v)^2 t^3} = \frac{r}{e^t}\left(-\frac{2}{t^2} + R\,\frac{t + 2}{t^3}\right),$$
$$f_2''(v) = \frac{r^2\big(-2(1 + rv)s + r(1 + v)(s + 2)\big)}{(1 + rv)^2 s^3} = \frac{r^2}{e^s}\left(-\frac{2}{s^2} + \frac{1}{R}\cdot\frac{s + 2}{s^3}\right) = \frac{r}{e^t R}\left(-\frac{2}{s^2} + \frac{1}{R}\cdot\frac{s + 2}{s^3}\right),$$
using $\frac{r}{e^s} = \frac{1}{e^t R}$. Writing $p_1 = f_1'/r = (t - R)/t^2$ and $p_2 = f_2'/r = (R s - 1)/(R s^2)$ from (6)–(7), we obtain the exact identity
$$R^2 s^3 t^3 \frac{e^t}{r^2} W(f_1', f_2')(v) = t(t - R)(s + 2 - 2 s R) - R s(R s - 1)\big((t + 2)R - 2 t\big) =: P(s, t; R),$$
where expanding in powers of $R$ gives
$$P(s, t; R) = -s^2(t + 2) R^3 + s(2 s t + 3 t + 2) R^2 - t(2 s t + 3 s + 2) R + t^2(s + 2).$$
Multiplying $-P(s, t; R)$ by the strictly positive factor $e^{3t} E(s)^3$ yields
$$H(s, h) := -e^{4t} s^3 t^3 E(s) E(t)^2 \frac{W(f_1', f_2')(v)}{r^2} = e^{3t}\Big[s^2(t+2)E(t)^3 - s(2st+3t+2)E(s)E(t)^2 + t(2st+3s+2)E(s)^2 E(t) - t^2(s+2)E(s)^3\Big]. \tag{10}$$
Thus (9) is equivalent to $H(s, h) > 0$ for all $s > 0, h > 0$.

Expanding $E(s) = 1 - e^{-s}$, $E(t) = 1 - e^{-s - h}$, and $t = s + h$ collects $H(s, h)$ into exactly **10** exponential-polynomial terms $\sum_{(p, q)} e^{p s + q h} \Pi_{p, q}(s, h)$ with $0 \le p \le q \le 3$:
$$\begin{aligned}
\Pi_{0, 0} &= -s^3 - s^2 h - 2 s^2, \\
\Pi_{0, 1} &= 2 s^3 + 2 s^2 h + 3 s^2 + 3 s h + 2 s, \\
\Pi_{0, 2} &= -2 s^3 - 4 s^2 h - 3 s^2 - 2 s h^2 - 3 s h - 2 s - 2 h, \\
\Pi_{0, 3} &= s^3 + 2 s^2 h + 2 s^2 + s h^2 + 4 s h + 2 h^2, \\
\Pi_{1, 1} &= s^3 + s^2 h + 3 s^2 - 3 s h - 2 s, \\
\Pi_{1, 2} &= 4 s^2 h + 4 s h^2 + 4 h, \\
\Pi_{1, 3} &= -s^3 - 2 s^2 h - 3 s^2 - s h^2 - 9 s h + 2 s - 6 h^2 + 2 h, \\
\Pi_{2, 2} &= -s^3 - 3 s^2 h - 3 s^2 - 2 s h^2 + 3 s h + 2 s - 2 h, \\
\Pi_{2, 3} &= s^3 + 3 s^2 - s h^2 + 9 s h - 2 s + 6 h^2 - 4 h, \\
\Pi_{3, 3} &= s^2 h + s h^2 - 4 s h - 2 h^2 + 2 h.
\end{aligned} \tag{11}$$
Since $H(s, h)$ is an entire function of $(s, h) \in \mathbb{C}^2$, its Maclaurin series $H(s, h) = \sum_{m=0}^\infty \sum_{n=0}^\infty \frac{A_{m, n}}{m!\, n!} s^m h^n$ converges everywhere, where $A_{m, n} = m!\, n!\, [s^m h^n] H(s, h) \in \mathbb{Z}$. Using $m!\, n!\, [s^m h^n](s^i h^j e^{p s + q h}) = m_{(i)} n_{(j)} p^{m - i} q^{n - j}$ (for $m \ge i, n \ge j$, with $0^0 = 1$ and $m_{(i)} = m(m-1)\cdots(m-i+1)$), we prove **$A_{m, n} \ge 0$ for all $m, n \ge 0$ and $A_{m, n} > 0$ for all $m \ge 5, n \ge 1$**, which immediately gives $H(s, h) > 0$ for all $s > 0, h > 0$.

Notice first that $q = 0$ appears only in $(p, q) = (0, 0)$, and $p = 0$ has $s$-degree at most $3$. Hence for **every** $m \ge 4$ and **every** $n \ge 0$, all $(0, q)$ terms vanish identically, leaving a single exact closed-form formula:
$$A_{m, n} = P_m(n)\, 3^n - Q_m(n)\, 2^n + R_m(n) \qquad (m \ge 4,\; n \ge 0), \tag{12}$$
where $P_m(n) = p_2(m) n^2 + p_1(m) n + p_0(m)$, $Q_m(n) = q_2(m) n^2 + q_1(m) n + q_0(m)$, and $R_m(n) = m(m - 4)n + m(m^2 - 3)$, with
$$\begin{aligned}
p_2(m) &= \frac{m - 6}{27}\, 3^m + \frac{12 - m}{18}\, 2^m - \frac{m + 6}{9}, & q_2(m) &= \frac{m}{4}\, 2^m - m, \\
p_1(m) &= \frac{m^2 - 14 m + 24}{27}\, 3^m + \frac{14 m - 18}{9}\, 2^m - \frac{6 m^2 + 20 m - 12}{9}, & q_1(m) &= \frac{3 m^2 - 11 m + 8}{8}\, 2^m - (2 m^2 - 3 m + 2), \\
p_0(m) &= \frac{m(m^2 + 3 m - 12)}{8}\, 2^m + (3 m - m^3), & q_0(m) &= \frac{m(m^2 + 3 m - 12)}{8}\, 2^m.
\end{aligned} \tag{13}$$
Observe that $A_{m, 0} = p_0(m) - q_0(m) + m(m^2 - 3) = 0$ identically (reflecting $H(s, 0) = 0$). We verify $A_{m, n} \ge 0$ in four exhaustive cases:

- **Case 1 ($m \in \{0, 1, 2, 3\}$):** Evaluating (11) at $m = 0, 1, 2, 3$ gives exact single-variable formulas:
  - $m = 0, 1$: $A_{0, n} = A_{1, n} = 0$ identically for all $n \ge 0$ (every $s^0$ and $s^1$ coefficient cancels across $\Pi_{p, q}$).
  - $m = 2$: $A_{2, n} = 0$ for $n \le 3$, and $A_{2, n} = (n - 4) 2^n + 8 > 0$ for all $n \ge 4$.
  - $m = 3$: $A_{3, n} = 0$ for $n \le 2$, and for $n \ge 3$, $A_{3, n} = (n + 6) 3^n - (3 n^2 - 9 n + 30) 2^n + (30 - 3 n)$. Directly, $A_{3, 3..7} = (24, 156, 768, 3384, 13848) > 0$. For $n \ge 8$, induction gives $(3/2)^n > 3 n$ (base: $(3/2)^8 = \frac{6561}{256} > 24$; step: $\frac{3}{2}(3n) = \frac{9}{2} n > 3(n + 1)$ for $n \ge 8$), hence $(n + 6)(3/2)^n > 3n^2 + 18n > 3n^2 - 9n + 30 + 3n/2^n$, so $A_{3, n} > 0$.

- **Case 2 ($m = 4$):** From (12)–(13), $A_{4, 0} = A_{4, 1} = 0$, and for $n \ge 2$, $A_{4, n} = (\frac{4}{3} n + 76) 3^n - (12 n^2 + 2 n + 128) 2^n + 52$. Directly, $A_{4, 2..11} = (40, 276, 1392, 6124, 24680, 93236, 335200, 1159740, 3894744, 12780484) > 0$. For $n \ge 12$, induction gives $(3/2)^n > 9 n$ (base: $(3/2)^{12} = \frac{531441}{4096} > 129 > 108$; step: $\frac{3}{2}(9n) > 9(n + 1)$ for $n \ge 12$), whence $(\frac{4}{3} n + 76)(3/2)^n > 12 n^2 + 684 n > 12 n^2 + 2 n + 128$, so $A_{4, n} > 0$.

- **Case 3 ($5 \le m \le 12$):** For each $m \in \{5, \dots, 12\}$ and all $n \ge 1$, $R_m(n) = m(m-4)n + m(m^2 - 3) > 0$. Choose the integer pair $(K_m, n_0(m))$ in the table below:
  | $m$ | $K_m$ | $n_0(m)$ | $A_m = K_m p_2 - q_2$ | $B_m = K_m p_1 - q_1$ | $C_m = K_m p_0 - q_0$ | $B_m^2 - 4 A_m C_m$ | $A_{m, n}$ for $1 \le n < n_0(m)$ |
  |---:|---:|---:|---:|---:|---:|---:|:---|
  | 5 | 23 | 8 | $145/9$ | $-7000/9$ | $9790$ | $< -2.6\times 10^4$ | $40, 300, 1540, 6840, 27940, 107580, 396260$ |
  | 6 | 10 | 6 | $110$ | $-7472/3$ | $16164$ | $< -9.0\times 10^5$ | $180, 1184, 5928, 26560, 111160$ |
  | 7 | 5 | 4 | $3227/9$ | $-52556/9$ | $24374$ | $< -8.5\times 10^5$ | $644, 4452, 23744$ |
  | 8 | 4 | 4 | $4984/3$ | $-49042/3$ | $56416$ | $< -1.0\times 10^8$ | $2520, 19128, 108252$ |
  | 9 | 3 | 3 | $5669$ | $-37304$ | $108486$ | $< -1.0\times 10^9$ | $11568, 91404$ |
  | 10 | 2 | 2 | $15170$ | $-202708/3$ | $149100$ | $< -4.4\times 10^9$ | $56700$ |
  | 11 | 2 | 2 | $541915/9$ | $-1081795/9$ | $397276$ | $< -8.1\times 10^{10}$ | $272668$ |
  | 12 | 2 | 2 | $223916$ | $-63454/3$ | $1028808$ | $< -9.2\times 10^{11}$ | $1248192$ |

  For every row, $A_m > 0$, $C_m > 0$, and $B_m^2 - 4 A_m C_m < 0$, so the quadratic $K_m P_m(n) - Q_m(n) > 0$ for all $n \in \mathbb{R}$, and in particular $P_m(n) > Q_m(n)/K_m > 0$ for all $n \ge 1$. Since $(3/2)^n \ge (3/2)^{n_0(m)} \ge K_m$ for all $n \ge n_0(m)$, we have $A_{m, n} > (K_m P_m(n) - Q_m(n)) 2^n > 0$ for all $n \ge n_0(m)$, while the remaining $23$ small values $1 \le n < n_0(m)$ are explicitly positive as listed.

- **Case 4 ($m \ge 13$, all $n \ge 1$):** Group (12) by powers of $n$: $A_{m, n} = T_2(m, n) + T_1(m, n) + T_0(m, n)$, where
  $$T_0(m, n) := \frac{m(m^2 + 3m - 12)}{8}\, 2^m(3^n - 2^n) - m(m^2 - 3)(3^n - 1),$$
  $$T_2(m, n) := n^2\big(p_2(m) 3^n - q_2(m) 2^n\big), \qquad T_1(m, n) := n\big(p_1(m) 3^n - q_1(m) 2^n + m(m - 4)\big).$$
  We prove each of $T_0, T_1, T_2$ is strictly positive individually for all $m \ge 13, n \ge 1$:
  - **$T_0 > 0$:** Since $m \ge 13 \ge 5$, we have $2^m/8 \ge 4$, $m^2 + 3m - 12 > m^2 - 3 > 0$, and $4(3^n - 2^n) \ge 4 \cdot \frac{1}{3} 3^n > 3^n - 1$ for all $n \ge 1$, giving $T_0(m, n) > 0$.
  - **$m = 13$:** Exact evaluation of (13) at $m = 13$ gives $p_2(13) = \frac{3715972}{9} > 0$, $3 p_2(13) - 2 q_2(13) = \frac{3556306}{3} > 0$, $p_1(13) = \frac{7188077}{9} > 0$, and $3 p_1(13) - 2 q_1(13) + 117 = \frac{4904666}{3} > 0$. Since $p_2(13) > 0$, $p_1(13) > 0$, and $(3/2)^n \ge 3/2$ for all $n \ge 1$, both $T_2(13, n) > 0$ and $T_1(13, n) > 0$ hold for all $n \ge 1$.
  - **$m \ge 14$ ($T_2 > 0$):** Using $\frac{m - 6}{m} \ge \frac{8}{14} = \frac{4}{7}$, $(3/2)^m \ge (3/2)^{14} > 291$, $\frac{m - 12}{18 m} < \frac{1}{18}$, and $\frac{m + 6}{9 m \cdot 2^m} \le \frac{20}{9 \cdot 14 \cdot 2^{14}} < 10^{-4}$,
    $$\frac{p_2(m)}{m \cdot 2^m} = \frac{m - 6}{27 m}\left(\frac{3}{2}\right)^m - \frac{m - 12}{18 m} - \frac{m + 6}{9 m \cdot 2^m} > \frac{4}{7 \cdot 27}\cdot 291 - \frac{1}{18} - 10^{-4} > 6 > 0.$$
    Hence for all $n \ge 1$ (since $(3/2)^n \ge 3/2$ and $q_2(m) < \frac{m}{4} 2^m$),
    $$\frac{T_2(m, n)}{n^2 m \cdot 2^m 2^n} > \frac{p_2(m)}{m \cdot 2^m}\cdot\frac{3}{2} - \frac{1}{4} > 9 - \frac{1}{4} > 0.$$
  - **$m \ge 14$ ($T_1 > 0$):** Dropping the positive terms $\frac{14 m - 18}{9} 2^m$ in $p_1(m)$, $-(2 m^2 - 3 m + 2)$ in $q_1(m)$, and $m(m - 4)$ in $T_1$, and noting $m^2 - 14 m + 24 = (m - 2)(m - 12) \ge \frac{12}{14}\cdot\frac{2}{14} m^2 = \frac{6}{49} m^2$ and $\frac{6 m^2 + 20 m}{9 m^2 \cdot 2^m} \le \frac{6 + 20/14}{9 \cdot 2^{14}} < 10^{-4}$,
    $$\frac{p_1(m)}{m^2 \cdot 2^m} > \frac{6}{49 \cdot 27}\left(\frac{3}{2}\right)^{14} - 10^{-4} > 1.31 - 10^{-4} > 1.3 > 0.$$
    Hence for all $n \ge 1$ (since $q_1(m) < \frac{3}{8} m^2 2^m$),
    $$\frac{T_1(m, n)}{n m^2 \cdot 2^m 2^n} > \frac{p_1(m)}{m^2 \cdot 2^m}\cdot\frac{3}{2} - \frac{3}{8} > 1.95 - 0.375 > 0.$$

Therefore $A_{m, n} \ge 0$ for all $(m, n) \in \mathbb{Z}_{\ge 0}^2$ and $A_{m, n} > 0$ for all $m \ge 5, n \ge 1$. Consequently $H(s, h) > 0$ for all $s > 0, h > 0$, proving $W(f_1', f_2')(v) < 0$ everywhere on $(0, \infty)$. $\square$

---

**Theorem 2 (Sharp 3-Zero Bound for Finite Log-Density Ratios).** *For every distinct pair $(\gamma_1, d_1) \ne (\gamma_2, d_2)$ in $(0, \infty) \times (0, 1]$ and every $c > 0$, the function*
$$\Delta(x) := \log\frac{f_{\gamma_2, d_2}(x)}{f_{\gamma_1, d_1}(x)} - \log c$$
*is not identically zero and has **at most 3 zeros** on $(0, 1)$.*

*Proof.* Change variable from $x \in (0, 1)$ to $u = \frac{1 - x}{x} \in (0, \infty)$ (a smooth strictly decreasing bijection). Because $d + (1 - d)x = \frac{1 + du}{1 + u}$, we have
$$\log f_{\gamma, d}(x) = \log d + \log(1 + u) - \log(1 + du) + (\gamma - 1)\log\log(1 + du). \tag{14}$$
The term $\log(1 + u)$ is independent of $(\gamma, d)$ and cancels identically in $\Delta$, giving
$$\widetilde\Delta(u) := \Delta\!\left(\frac{1}{1 + u}\right) = \log(1 + d_1 u) - \log(1 + d_2 u) + a_2 \log\log(1 + d_2 u) - a_1 \log\log(1 + d_1 u) - \tilde c, \tag{15}$$
where $a_j := \gamma_j - 1 \in (-1, \infty)$ and $\tilde c := \log(c d_1 / d_2)$.

- **If $d_1 = d_2$:** Then $\gamma_1 \ne \gamma_2$ (so $a_2 \ne a_1$) and $\widetilde\Delta(u) = (a_2 - a_1)\log\log(1 + d_1 u) - \tilde c$, which is strictly monotone on $(0, \infty)$, hence non-constant with at most 1 zero.
- **If $d_1 \ne d_2$:** By swapping $(1 \leftrightarrow 2)$ (which negates $\Delta$) if needed, assume $0 < d_2 < d_1 \le 1$, and set $r := d_2/d_1 \in (0, 1)$ and $v := d_1 u \in (0, \infty)$. Differentiating $\widehat\Delta(v) := \widetilde\Delta(v/d_1)$ yields
  $$v \widehat\Delta'(v) = \frac{v}{1 + v} - \frac{r v}{1 + r v} + a_2 \frac{r v}{(1 + r v)\log(1 + r v)} - a_1 \frac{v}{(1 + v)\log(1 + v)} = \frac{v}{(1 + v)(1 + r v)}\, g(v),$$
  where $g(v) := (1 - r) + a_2 f_2(v) - a_1 f_1(v)$ with $f_1, f_2$ as in (4).
  - If $a_1 = a_2 = 0$: $g(v) = 1 - r > 0$ everywhere, so $\widehat\Delta$ is strictly increasing and has at most 1 zero.
  - If $a_1 = a_2 \ne 0$: $g'(v) = a_2(f_2'(v) - f_1'(v))$ has constant nonzero sign on $(0, \infty)$ by Lemma 2.1, so $g$ has at most 1 zero and $\widehat\Delta$ has at most 2 zeros.
  - If $a_1 \ne a_2$: by Lemma 2.1, $f_2'(v) - f_1'(v) > 0$ on $(0, \infty)$, and we rewrite
    $$g'(v) = a_2 f_2'(v) - a_1 f_1'(v) = \big(f_2'(v) - f_1'(v)\big)\left(a_2 + (a_2 - a_1)\frac{f_1'(v)}{f_2'(v) - f_1'(v)}\right).$$
    By Lemma 2.2,
    $$\frac{d}{dv}\!\left(\frac{f_1'(v)}{f_2'(v) - f_1'(v)}\right) = \frac{f_1''(v)(f_2'(v) - f_1'(v)) - f_1'(v)(f_2''(v) - f_1''(v))}{\big(f_2'(v) - f_1'(v)\big)^2} = \frac{-W(f_1', f_2')(v)}{\big(f_2'(v) - f_1'(v)\big)^2} > 0 \quad \forall v > 0.$$
    Thus $v \mapsto f_1'(v)/(f_2'(v) - f_1'(v))$ is strictly increasing on $(0, \infty)$, so $g'(v)$ is non-constant and has **at most 1 zero** on $(0, \infty)$. Applying Rolle's theorem twice, $g$ (and hence $\widehat\Delta'$) is non-constant with at most 2 zeros, and $\widehat\Delta$ (hence $\Delta$) is non-constant with **at most 3 zeros** on $(0, 1)$. $\square$

---

## 4. Proof of Theorem 3 (Sharp 3-Zero Bound for Infinitesimal Perturbations)

**Theorem 3 (Infinitesimal 3-Zero Bound via ECT Wronskians).** *For every $(\gamma, d) \in (0, \infty) \times (0, 1]$, every $(\alpha, \beta) \in \mathbb{R}^2 \setminus \{(0, 0)\}$, and every $c \in \mathbb{R}$, the score perturbation*
$$\delta(x) := \alpha\,\partial_\gamma \log f_{\gamma, d}(x) + \beta\,\partial_d \log f_{\gamma, d}(x) - c$$
*is not identically zero and has **at most 3 zeros** on $(0, 1)$.*

*Proof.* Under $u = (1 - x)/x \in (0, \infty)$, differentiating (14) gives
$$\partial_\gamma \log f_{\gamma, d}(x) = \log\log(1 + du), \qquad \partial_d \log f_{\gamma, d}(x) = \frac{1}{d} - \frac{u}{1 + du} + (\gamma - 1)\frac{u}{(1 + du)\log(1 + du)}.$$
- **If $\beta = 0$:** Then $\alpha \ne 0$ and $\delta = \alpha \log\log(1 + du) - c$ is strictly monotone in $u > 0$, hence non-constant with at most 1 zero.
- **If $\beta \ne 0$:** Set $y := du \in (0, \infty)$, $\tilde\alpha := d\alpha/\beta \in \mathbb{R}$, and $\tilde c := (d c - \beta)/\beta$. Then
  $$\frac{d}{\beta}\,\delta\!\left(\frac{1}{1 + y/d}\right) = \tilde\alpha \log\log(1 + y) - \frac{y}{1 + y} + (\gamma - 1)\frac{y}{(1 + y)\log(1 + y)} - \tilde c.$$
  Differentiating with respect to $y$ and multiplying by $y(1 + y)^2 \log^2(1 + y) > 0$ gives
  $$y(1 + y)^2 \log^2(1 + y)\frac{d}{dy}\!\left(\frac{d}{\beta}\delta\right) = \tilde\alpha\, y(1 + y)\log(1 + y) - y\log^2(1 + y) + (\gamma - 1)\, y\big(\log(1 + y) - y\big).$$
  Dividing by $y > 0$ and substituting $t := \log(1 + y) \in (0, \infty)$ (a smooth strictly increasing bijection with $y = e^t - 1$, $1 + y = e^t$), the zeros of $\frac{d}{dy}\delta$ on $(0, \infty)$ correspond bijectively to the zeros on $(0, \infty)$ of
  $$g(t) := (1 - \gamma)\, u_1(t) - u_2(t) + \tilde\alpha\, u_3(t), \qquad u_1(t) := e^t - 1 - t, \quad u_2(t) := t^2, \quad u_3(t) := t e^t.$$

We prove that $(u_1, u_2, u_3)$ is an **Extended Complete Chebyshev (ECT) system** on $(0, \infty)$ by computing its three Wronskians explicitly:
1. $W_1(t) := u_1(t) = e^t - 1 - t = \sum_{n=2}^\infty \frac{t^n}{n!} > 0$ for all $t > 0$.
2. $W_2(t) := W(u_1, u_2)(t) = (e^t - 1 - t)(2t) - (e^t - 1)t^2 = -t\big((t - 2)e^t + (t + 2)\big) = -t \sum_{n=3}^\infty \frac{n - 2}{n!} t^n < 0$ for all $t > 0$.
3. Expanding the $3 \times 3$ determinant $W_3(t) := W(u_1, u_2, u_3)(t)$ by splitting its first column $(e^t - 1 - t,\, e^t - 1,\, e^t)^\top = e^t(1, 1, 1)^\top + (-1-t, -1, 0)^\top$ yields
   $$W_3(t) = e^{2t}(-t^2 + 4t - 2) + e^t(-t^3 - 2t^2 - 2t + 2) = -e^t k(t),$$
   where $k(t) := (t^3 + 2t^2 + 2t - 2) + (t^2 - 4t + 2)e^t$. Direct differentiation gives $k(0) = k'(0) = k''(0) = 0$ and
   $$k'''(t) = 6 + (t^2 + 2t - 4)e^t.$$
   We verify $k'''(t) > 0$ on $[0, \infty)$:
   - For $t \ge 1$: $t^2 + 2t - 4 \ge -1$, so if $t^2 + 2t - 4 \ge 0$ then $k'''(t) \ge 6 > 0$, while on $[1, \sqrt{5} - 1]$ we have $t < 1.24 < \log 6$ and $k'''(t) \ge 6 - e^t > 6 - 6 = 0$.
   - For $t \in [0, 1]$: $4 - 2t - t^2 > 0$ and $e^t \le 1 + t + t^2$ (since $\sum_{n=2}^\infty t^n/n! \le t^2(e - 2) < t^2$), whence
     $$(4 - 2t - t^2)e^t \le (4 - 2t - t^2)(1 + t + t^2) = 4 + t(1 - t)(2 + 3t + t^2) - t^3 \le 4 + \frac{1}{4}\cdot 6 = \frac{11}{2} < 6,$$
     giving $k'''(t) > \frac{1}{2} > 0$.
   Integrating three times from $0$ proves $k(t) > 0$ and therefore $W_3(t) < 0$ for all $t > 0$.

Now apply Pólya–Rolle reduction to $g(t) = c_1 u_1 + c_2 u_2 + c_3 u_3$ with $c_2 = -1 \ne 0$:
- Note $\left(\frac{g}{u_1}\right)' = \frac{W(u_1, g)}{u_1^2}$. If $c_3 = 0$, then $W(u_1, g) = c_2 W_2(t) = -W_2(t) > 0$ everywhere on $(0, \infty)$, so $g/u_1$ is strictly increasing and $g$ has at most 1 zero on $(0, \infty)$.
- If $c_3 \ne 0$, the exact Sylvester Wronskian identity (verified by expanding the numerator $(u_1 g'' - u_1'' g)(u_1 u_2' - u_1' u_2) - (u_1 g' - u_1' g)(u_1 u_2'' - u_1'' u_2)$ and cancelling $\pm u_1' u_1'' u_2 g$) gives
  $$\frac{d}{dt}\!\left(\frac{W(u_1, g)}{W_2}\right) = \frac{u_1\, W(u_1, u_2, g)}{W_2^2} = c_3\,\frac{u_1(t)\, W_3(t)}{W_2(t)^2}.$$
  Since $u_1 > 0$, $W_2 < 0$, $W_3 < 0$, and $c_3 \ne 0$, this derivative has constant nonzero sign on $(0, \infty)$. Thus $W(u_1, g)/W_2$ (hence $W(u_1, g) = u_1^2 (g/u_1)'$) is non-constant with at most 1 zero on $(0, \infty)$. By Rolle's theorem, $g/u_1$ (hence $g$) is non-constant with at most 2 zeros on $(0, \infty)$.

In every case $\delta'$ is non-constant with at most 2 zeros on $(0, 1)$, so by Rolle's theorem $\delta$ is non-constant with **at most 3 zeros** on $(0, 1)$. $\square$

---

## 5. Proof of Theorem 4 (Global and Everywhere-Local Identifiability of the 4-Cell Map)

**Theorem 4 (Sharp 4-Cell Identifiability Theorem).** *On the entire parameter space $(0, \infty)^2 \times (0, 1]$, the 4-cell probability map*
$$(\gamma, m, d) \longmapsto \big(p_0(\gamma, m, d),\, p_1(\gamma, m, d),\, p_2(\gamma, m, d),\, p_3(\gamma, m, d)\big)$$
*is:*
1. ***Globally injective*** *(no two distinct triples $(\gamma_1, m_1, d_1) \ne (\gamma_2, m_2, d_2)$ share the same 5-bin histogram $(p_0, p_1, p_2, p_3, p_{\ge 4})$); and*
2. ***Everywhere locally identifiable*** *(its $4 \times 3$ Jacobian has full rank 3 at every single point $(\gamma, m, d) \in (0, \infty)^2 \times (0, 1]$, including the boundary $d = 1$).*

*Proof.* By Theorem 1(3), it suffices to prove that $\Psi(\gamma, d) = (\mu_1(\gamma, d), \mu_2(\gamma, d), \mu_3(\gamma, d))$ is globally injective on $(0, \infty) \times (0, 1]$ and has $\operatorname{rank} D\Psi(\gamma, d) = 2$ everywhere.

We use the standard **Chebyshev sign-change lemma**: *if a continuous function $h \in L^1((0, 1))$ is not identically zero and has at most $3$ zeros in $(0, 1)$, then $\int_0^1 x^k h(x)\,dx$ ($k = 0, 1, 2, 3$) cannot all vanish.* Indeed, let $0 < x_1 < \dots < x_s < 1$ ($0 \le s \le 3$) be the distinct points in $(0, 1)$ at which $h$ changes sign, and define the polynomial $P(x) := \sigma \prod_{j=1}^s (x - x_j)$ of degree $s \le 3$, choosing $\sigma \in \{+1, -1\}$ so that $P(x) h(x) \ge 0$ for all $x \in (0, 1)$. Since $h$ is continuous, non-zero, and has at most $3$ zeros, $P(x) h(x)$ is strictly positive on $(0, 1) \setminus \{\text{at most 3 points}\}$, whence $\int_0^1 P(x) h(x)\,dx > 0$; therefore the four moments $\int_0^1 x^k h(x)\,dx$ ($k = 0, 1, 2, 3$) cannot all be zero.

**(1) Global injectivity:** Suppose $(\gamma_1, d_1) \ne (\gamma_2, d_2)$ in $(0, \infty) \times (0, 1]$ satisfy $\Psi(\gamma_1, d_1) = \Psi(\gamma_2, d_2)$. Set $h(x) := p_{\gamma_2, d_2}(x) - p_{\gamma_1, d_1}(x) \in L^1((0, 1))$. Then $\int_0^1 x^k h(x)\,dx = \mu_k(\gamma_2, d_2) - \mu_k(\gamma_1, d_1) = 0$ for $k = 0, 1, 2, 3$. On the other hand, $h(x)$ has the exact same sign and zeros on $(0, 1)$ as $\Delta(x) := \log(f_{\gamma_2, d_2}(x)/f_{\gamma_1, d_1}(x)) - \log(M_1(\gamma_2, d_2)/M_1(\gamma_1, d_1))$. By Theorem 2, $\Delta$ (hence $h$) is continuous, not identically zero, and has at most $3$ zeros on $(0, 1)$, contradicting the sign-change lemma.

**(2) Everywhere full rank:** Fix $(\gamma, d) \in (0, \infty) \times (0, 1]$ and any nonzero $(\alpha, \beta) \in \mathbb{R}^2 \setminus \{(0, 0)\}$. On any compact neighborhood of $(\gamma, d)$ in $(0, \infty) \times (0, 2)$, we have $|\partial_\gamma \log f_{\gamma, d}(x)| = |\log\log(1 + d\frac{1-x}{x})|$ and $|\partial_d \log f_{\gamma, d}(x)| \le \frac{1}{d} + \frac{1 + |\gamma - 1|}{d}$ (since $0 < \frac{y}{1 + y} < 1$ and $0 < \frac{y}{(1+y)\log(1+y)} < 1$ for all $y > 0$). Near $x = 1^-$, $f_{\gamma, d}(x) \lesssim (1 - x)^{\gamma_{\min} - 1}$ with $\gamma_{\min} > 0$, while near $x = 0^+$, $f_{\gamma, d}(x) \lesssim (\log(1/x))^{\gamma_{\max} - 1}$, so both $|\partial_\gamma \log f| f$ and $|\partial_d \log f| f$ are uniformly dominated by an $L^1((0, 1))$ envelope. Differentiating $\mu_k(\gamma, d) = \frac{\int_0^1 x^k f_{\gamma, d}(x)\,dx}{\int_0^1 f_{\gamma, d}(x)\,dx}$ under the integral sign therefore yields
$$D_{(\alpha, \beta)} \mu_k(\gamma, d) = \alpha\,\partial_\gamma \mu_k + \beta\,\partial_d \mu_k = \int_0^1 x^k\,\delta(x)\, p_{\gamma, d}(x)\,dx \qquad (k = 0, 1, 2, 3),$$
where $\delta(x) := \alpha\,\partial_\gamma \log f_{\gamma, d}(x) + \beta\,\partial_d \log f_{\gamma, d}(x) - c$ and $c := \int_0^1 (\alpha\partial_\gamma \log f + \beta\partial_d \log f) p_{\gamma, d}(x)\,dx$ ensures $D_{(\alpha, \beta)} \mu_0 = 0$. Setting $h(x) := \delta(x) p_{\gamma, d}(x) \in L^1((0, 1))$, $h$ has the exact same zeros and signs on $(0, 1)$ as $\delta$. By Theorem 3, $\delta$ (hence $h$) is continuous, not identically zero, and has at most $3$ zeros on $(0, 1)$. By the sign-change lemma, $(D_{(\alpha, \beta)} \mu_1, D_{(\alpha, \beta)} \mu_2, D_{(\alpha, \beta)} \mu_3) \ne (0, 0, 0)$. Since $(\alpha, \beta) \ne (0, 0)$ was arbitrary, $\operatorname{rank} D\Psi(\gamma, d) = 2$ everywhere on $(0, \infty) \times (0, 1]$. $\square$

---

### Corollary and Statistical Implications

1. **Exact Identifiability Hierarchy (Sharp Threshold):**
   Combining `#6123`, PR `#496`, and Theorem 4 yields the complete classification for unknown detection probability $d \in (0, 1]$:
   - **3 bins $\{0, 1, \ge 2\}$** ($p_0, p_1$): 1-parameter non-identifiable curves everywhere (`#6123`).
   - **4 bins $\{0, 1, 2, \ge 3\}$** ($p_0, p_1, p_2$): fails both local and global identifiability above $\gamma_{\mathrm{fold}}(1) \approx 2.4789$, with exact collisions (PR `#496`, Theorem 2).
   - **5 bins $\{0, 1, 2, 3, \ge 4\}$** ($p_0, p_1, p_2, p_3$): **both globally injective and everywhere locally identifiable (full rank 3)** on all of $(0, \infty)^2 \times (0, 1]$ (Theorem 4).

2. **Non-Simultaneous Vanishing of All $2 \times 2$ Minors:**
   Let $J_{ij} := \partial_\gamma \mu_i\,\partial_d \mu_j - \partial_d \mu_i\,\partial_\gamma \mu_j$ ($1 \le i < j \le 3$) be the three $2 \times 2$ minors of $D\Psi$, and let $J_{VW} := \partial_\gamma V\,\partial_d W - \partial_d V\,\partial_\gamma W$ be the Jacobian of the zero-truncated canonical ratios $(V, W) = (R_{\gamma, 1}(d), R_{\gamma, 2}(d))$. Numerical evaluation along $d = 1$ (verified in Section 5 of the script below) shows that **every single individual $2 \times 2$ minor changes sign**: $J_{VW}$ crosses zero in $\gamma \in (1, 2)$, $J_{12}$ crosses zero at $\gamma_{\mathrm{fold}}(1) \approx 2.4789$, $J_{13}$ crosses zero in $\gamma \in (2.5, 3.0)$, and $J_{23}$ crosses zero in $\gamma \in (3.0, 5.0)$. Yet Theorem 4 guarantees $J_{12}^2 + J_{13}^2 + J_{23}^2 > 0$ at **every** point of $(0, \infty) \times (0, 1]$: no two-ratio projection globally identifies $(\gamma, d)$, while all three moments $(\mu_1, \mu_2, \mu_3)$ together always do.

3. **Fluctuation-Analysis Consequence (`#6098`, `#6123`, `#6234`):**
   Under multinomial sampling on the 5-bin histogram $\{0, 1, 2, 3, \ge 4\}$, the 3-parameter thinned model has $5 - 1 - 3 = 1$ residual degree of freedom, is globally identifiable everywhere, and has nonsingular Fisher information $I_5(\theta) = J^\top \operatorname{diag}(p_0^{-1}, p_1^{-1}, p_2^{-1}, p_3^{-1}, p_{\ge 4}^{-1}) J \succ 0$ at every $(\gamma, m, d) \in (0, \infty)^2 \times (0, 1]$ (because $\operatorname{rank} J = 3$ everywhere). As emphasized in `#6116`/`#6123`, conditioning in finite samples still improves with finer binning ($K \ge 9$) or repeated scoring, but structurally **5 bins are both necessary and sufficient** to eliminate every fold singularity and global collision.

---

## 6. Independent Verification Script (`python3 -I`, Standard Library Only)

Save the block below as `verify_4cell.py` and run `python3 -I verify_4cell.py`. It verifies all five sections (4-cell diffeomorphism and pushforward density, Lemma 2.1, Lemma 2.2 exact rational 10-term expansion and all integer positivity certificates, Theorem 3 infinitesimal ECT Wronskians, and sharp 3-sign-change collision plus non-simultaneous minor zeros) in under 3 seconds.

```python
"""Exact-arithmetic and 60-digit verification for Carson1903-3.md:
Global and Local Identifiability of the 4-Cell Thinned Discretised Lea-Coulson Map.
Run with: python3 -I verify_4cell.py (standard library only).
"""
import math
from decimal import Decimal as D, getcontext
from fractions import Fraction as F

getcontext().prec = 60

# ==============================================================================
# Section 1: Exact 4-cell diffeomorphism & pushforward density on (0, 1)
# ==============================================================================
def thinned_series_dec(g, d, N=250):
    """Exact truncated power series for S0 = 1 - h_g(1-d) and tilde_q_1,2,3(d)."""
    w = D(1) - d
    S0 = D(0)
    q1 = D(0)
    q2 = D(0)
    q3 = D(0)
    pw = D(1)
    for k in range(1, N + 1):
        km = D(k) ** (-g)
        qk = km - (D(k + 1) ** (-g))
        S0 += d * km * pw
        q1 += d * D(k) * qk * pw
        if k >= 2:
            q2 += (d ** 2) * D(k * (k - 1) // 2) * qk * (D(1) if k == 2 else w ** (k - 2))
        if k >= 3:
            q3 += (d ** 3) * D(k * (k - 1) * (k - 2) // 6) * qk * (D(1) if k == 3 else w ** (k - 3))
        pw *= w
    return S0, q1, q2, q3

def probs_from_series(m, S0, q1, q2, q3):
    L0 = m * S0
    p0 = (-L0).exp()
    r1, r2, r3 = m * q1, m * q2, m * q3
    p1 = p0 * r1
    p2 = p0 * (r2 + r1 * r1 / D(2))
    p3 = p0 * (r3 + r1 * r2 + (r1 ** 3) / D(6))
    return p0, p1, p2, p3

def invert_4cell(p0, p1, p2, p3):
    L0 = -p0.ln()
    r1 = p1 / p0
    r2 = p2 / p0 - r1 * r1 / D(2)
    r3 = p3 / p0 - r1 * r2 - (r1 ** 3) / D(6)
    mu1 = D(1) - r1 / L0
    mu2 = mu1 - r2 / L0
    mu3 = mu2 - r3 / L0
    return L0, mu1, mu2, mu3

def pushforward_moments_float(g, d):
    """Tanh-sinh quadrature on x in (0, 1) for M_r = int_0^1 x^(r-1) f_{g,d}(x) dx."""
    M = [0.0] * 5
    h = 0.015
    for k in range(-320, 321):
        r = k * h
        sh = math.sinh(r)
        arg = 0.5 * math.pi * sh
        if abs(arg) > 35:
            continue
        ch = math.cosh(arg)
        if arg >= 0:
            e = math.exp(-2.0 * arg)
            x = 1.0 / (1.0 + e)
            omx = e / (1.0 + e)
        else:
            e = math.exp(2.0 * arg)
            x = e / (1.0 + e)
            omx = 1.0 / (1.0 + e)
        if x == 0.0 or omx == 0.0:
            continue
        dx = 0.5 * (0.5 * math.pi * math.cosh(r)) / (ch * ch) * h
        t = math.log1p(d * omx / x)
        f = (d / (d + (1.0 - d) * x)) * (t ** (g - 1.0))
        w = f * dx
        xp = 1.0
        for j in range(1, 5):
            M[j] += xp * w
            xp *= x
    return [M[j] / math.gamma(g) for j in range(1, 5)]

for g_s, m_s, d_s in [("0.7", "1.3", "0.6"), ("1.5", "0.8", "0.85"), ("3.0", "1.0", "1.0")]:
    g, m, d = D(g_s), D(m_s), D(d_s)
    S0, q1, q2, q3 = thinned_series_dec(g, d, N=260 if d < 1 else 10)
    p0, p1, p2, p3 = probs_from_series(m, S0, q1, q2, q3)
    L0, mu1, mu2, mu3 = invert_4cell(p0, p1, p2, p3)
    assert abs(L0 - m * S0) < D("1e-52")
    assert abs(mu1 - (D(1) - q1 / S0)) < D("1e-52")
    assert abs(mu2 - (D(1) - (q1 + q2) / S0)) < D("1e-52")
    assert abs(mu3 - (D(1) - (q1 + q2 + q3) / S0)) < D("1e-52")
    M1, M2, M3, M4 = pushforward_moments_float(float(g), float(d))
    assert abs(M1 - float(S0)) / float(S0) < 1e-12
    assert abs((M1 - M2) - float(q1)) / float(q1) < 1e-12
    assert abs((M2 - M3) - float(q2)) / float(q2) < 1e-12
    assert abs((M3 - M4) - float(q3)) / float(q3) < 1e-12
print("[PASS 1] 4-cell diffeomorphism (< 1e-52) and pushforward density (< 1e-12) verified")

# ==============================================================================
# Section 2: Lemma 2.1 (f2'(v) > f1'(v) via strict subadditivity of phi(z))
# ==============================================================================
def phi_dec(z):
    return (z / (D(1) - (-z).exp())).ln()

def sinh_dec(x):
    return (x.exp() - (-x).exp()) / D(2)

for r_s in ["0.001", "0.05", "0.3", "0.7", "0.99", "0.9999"]:
    r = D(r_s)
    for exp in [-5, -2, 0, 2, 5]:
        v = D(10) ** exp
        s = (D(1) + r * v).ln()
        t = (D(1) + v).ln()
        f1p = (r * (D(1) + v) * t - (D(1) + r * v)) / ((D(1) + v) * t * t)
        f2p = r * ((D(1) + r * v) * s - r * (D(1) + v)) / ((D(1) + r * v) * s * s)
        rhs = r * ((t - s) - D(2) * sinh_dec(phi_dec(t) - phi_dec(s))) / (s * t)
        assert abs((f2p - f1p) - rhs) < D("1e-40") * max(D(1), abs(rhs))
        assert f2p > f1p
        assert D(0) < phi_dec(t) - phi_dec(s) < phi_dec(t - s)
        assert D(2) * sinh_dec(phi_dec(t - s)) < t - s
print("[PASS 2] Lemma 2.1 exact identity and strict subadditivity verified to 60-digit precision")

# ==============================================================================
# Section 3: Lemma 2.2 (W(f1', f2')(v) < 0 via exact all-nonnegative Taylor series)
# ==============================================================================
def build_exps_A0_B3():
    """Exact symbolic expansion in (s, h) with t = s + h of H(s, h) in (10)-(11)."""
    exps = {}
    def add_st_poly(p_st, a_s, b_t):
        key = (a_s + b_t + 3, b_t + 3)
        d = exps.setdefault(key, {})
        for (ps, pt), c in p_st.items():
            for k in range(pt + 1):
                mon = (ps + pt - k, k)
                d[mon] = d.get(mon, F(0)) + c * math.comb(pt, k)
    for b, w in [(0, 1), (-1, -3), (-2, 3), (-3, -1)]:
        add_st_poly({(2, 1): F(w), (2, 0): F(2 * w)}, 0, b)
    for a, wa in [(0, 1), (-1, -1)]:
        for b, wb in [(0, 1), (-1, -2), (-2, 1)]:
            w = wa * wb
            add_st_poly({(2, 1): F(-2 * w), (1, 1): F(-3 * w), (1, 0): F(-2 * w)}, a, b)
    for a, wa in [(0, 1), (-1, -2), (-2, 1)]:
        for b, wb in [(0, 1), (-1, -1)]:
            w = wa * wb
            add_st_poly({(1, 2): F(2 * w), (1, 1): F(3 * w), (0, 1): F(2 * w)}, a, b)
    for a, w in [(0, 1), (-1, -3), (-2, 3), (-3, -1)]:
        add_st_poly({(1, 2): F(-w), (0, 2): F(-2 * w)}, a, 0)
    return {k: {m: v for m, v in d.items() if v != 0}
            for k, d in exps.items() if any(v != 0 for v in d.values())}

exps = build_exps_A0_B3()
assert len(exps) == 10

for r_s, v_s in [("0.1", "0.5"), ("0.3", "2.0"), ("0.7", "0.2"), ("0.9", "10.0")]:
    r, v = D(r_s), D(v_s)
    s = (D(1) + r * v).ln()
    t = (D(1) + v).ln()
    h = t - s
    Es = D(1) - (-s).exp()
    Et = D(1) - (-t).exp()
    f1p = (r * (D(1) + v) * t - (D(1) + r * v)) / ((D(1) + v) * t * t)
    f1pp = (-D(2) * r * (D(1) + v) * t + (D(1) + r * v) * (t + D(2))) / ((D(1) + v) ** 2 * t ** 3)
    f2p = r * ((D(1) + r * v) * s - r * (D(1) + v)) / ((D(1) + r * v) * s * s)
    f2pp = r * r * (-D(2) * (D(1) + r * v) * s + r * (D(1) + v) * (s + D(2))) / ((D(1) + r * v) ** 2 * s ** 3)
    W = f1p * f2pp - f2p * f1pp
    lhs = -(D(4) * t).exp() * (s ** 3) * (t ** 3) * Es * (Et ** 2) * W / (r * r)
    rhs = D(0)
    for (p, q), poly in exps.items():
        ep = (D(p) * s + D(q) * h).exp()
        pval = sum(D(c.numerator) / D(c.denominator) * (s ** i) * (h ** j) for (i, j), c in poly.items())
        rhs += ep * pval
    assert abs(lhs - rhs) < D("1e-45") * max(D(1), abs(rhs))
    assert W < 0

def A_exact(m, n):
    total = F(0)
    for (p, q), poly in exps.items():
        for (i, j), c in poly.items():
            if i <= m and j <= n:
                fm = 1
                for k in range(i): fm *= (m - k)
                fn = 1
                for k in range(j): fn *= (n - k)
                total += c * fm * fn * (F(p) ** (m - i)) * (F(q) ** (n - j))
    return total

def A_closed_m4(m, n):
    p2 = F(m - 6, 27) * F(3) ** m + F(12 - m, 18) * F(2) ** m - F(m + 6, 9)
    p1 = F(m * m - 14 * m + 24, 27) * F(3) ** m + F(14 * m - 18, 9) * F(2) ** m - F(6 * m * m + 20 * m - 12, 9)
    p0 = F(m ** 3 + 3 * m * m - 12 * m, 8) * F(2) ** m + (3 * m - m ** 3)
    q2 = F(m, 4) * F(2) ** m - m
    q1 = F(3 * m * m - 11 * m + 8, 8) * F(2) ** m - (2 * m * m - 3 * m + 2)
    q0 = F(m ** 3 + 3 * m * m - 12 * m, 8) * F(2) ** m
    r1 = m * (m - 4)
    r0 = m * (m * m - 3)
    return (p2 * n * n + p1 * n + p0) * F(3) ** n - (q2 * n * n + q1 * n + q0) * F(2) ** n + (r1 * n + r0)

for n in range(26):
    assert A_exact(0, n) == 0 and A_exact(1, n) == 0
    assert A_exact(2, n) == (0 if n <= 3 else (n - 4) * (2 ** n) + 8)
    assert A_exact(3, n) == (0 if n <= 2 else (n + 6) * (3 ** n) - (3 * n * n - 9 * n + 30) * (2 ** n) + (30 - 3 * n))
for m in range(4, 26):
    for n in range(26):
        val = A_exact(m, n)
        assert val == A_closed_m4(m, n)
        assert val >= 0
        if m >= 5 and n >= 1:
            assert val > 0

assert [int(A_exact(3, n)) for n in range(3, 8)] == [24, 156, 768, 3384, 13848]
assert F(3, 2) ** 8 > 3 * 8
assert all(A_exact(4, n) > 0 for n in range(2, 12))
assert F(3, 2) ** 12 > 9 * 12

certs = [(5, 23, 8), (6, 10, 6), (7, 5, 4), (8, 4, 4), (9, 3, 3), (10, 2, 2), (11, 2, 2), (12, 2, 2)]
for m, K, n0 in certs:
    p2 = F(m - 6, 27) * F(3) ** m + F(12 - m, 18) * F(2) ** m - F(m + 6, 9)
    p1 = F(m * m - 14 * m + 24, 27) * F(3) ** m + F(14 * m - 18, 9) * F(2) ** m - F(6 * m * m + 20 * m - 12, 9)
    p0 = F(m ** 3 + 3 * m * m - 12 * m, 8) * F(2) ** m + (3 * m - m ** 3)
    q2 = F(m, 4) * F(2) ** m - m
    q1 = F(3 * m * m - 11 * m + 8, 8) * F(2) ** m - (2 * m * m - 3 * m + 2)
    q0 = F(m ** 3 + 3 * m * m - 12 * m, 8) * F(2) ** m
    A_c, B_c, C_c = K * p2 - q2, K * p1 - q1, K * p0 - q0
    assert A_c > 0 and C_c > 0 and B_c * B_c - 4 * A_c * C_c < 0
    assert F(3, 2) ** n0 >= K
    assert all(A_exact(m, n) > 0 for n in range(1, n0))

m = 13
a2_13 = F(m - 6, 27) * F(3) ** m + F(12 - m, 18) * F(2) ** m - F(m + 6, 9)
b2_13 = -F(m, 4) * F(2) ** m + m
a1_13 = F(m * m - 14 * m + 24, 27) * F(3) ** m + F(14 * m - 18, 9) * F(2) ** m - F(6 * m * m + 20 * m - 12, 9)
b1_13 = -F(3 * m * m - 11 * m + 8, 8) * F(2) ** m + (2 * m * m - 3 * m + 2)
assert a2_13 == F(3715972, 9) and 3 * a2_13 + 2 * b2_13 == F(3556306, 3)
assert a1_13 == F(7188077, 9) and 3 * a1_13 + 2 * b1_13 + m * (m - 4) == F(4904666, 3)
assert F(4, 7 * 27) * (F(3, 2) ** 14) - F(1, 18) - F(20, 9 * 14 * (2 ** 14)) > 6
assert F(6, 49 * 27) * (F(3, 2) ** 14) - F(6 * 14 + 20, 9 * 14 * (2 ** 14)) > F(13, 10)
print("[PASS 3] Lemma 2.2 exact 10-term expansion, closed formula, and all-integer positivity certificates verified")

# ==============================================================================
# Section 4: Theorem 3 (Infinitesimal ECT system {e^t - 1 - t, t^2, t e^t})
# ==============================================================================
for t_s in ["0.001", "0.05", "0.45", "1.0", "2.0", "5.0", "15.0"]:
    t = D(t_s)
    e = t.exp()
    u1, u1p, u1pp = e - D(1) - t, e - D(1), e
    u2, u2p, u2pp = t * t, D(2) * t, D(2)
    u3, u3p, u3pp = t * e, (D(1) + t) * e, (D(2) + t) * e
    W1 = u1
    W2 = u1 * u2p - u1p * u2
    W3 = (u1 * (u2p * u3pp - u2pp * u3p)
          - u2 * (u1p * u3pp - u1pp * u3p)
          + u3 * (u1p * u2pp - u1pp * u2p))
    W2_exact = -t * ((t - D(2)) * e + (t + D(2)))
    k_t = (t ** 3 + D(2) * t * t + D(2) * t - D(2)) + (t * t - D(4) * t + D(2)) * e
    W3_exact = -e * k_t
    assert abs(W2 - W2_exact) < D("1e-45") * max(D(1), abs(W2_exact))
    assert abs(W3 - W3_exact) < D("1e-45") * max(D(1), abs(W3_exact))
    assert W1 > 0 and W2 < 0 and W3 < 0
    k3 = D(6) + (t * t + D(2) * t - D(4)) * e
    assert k3 > D("1.4")
print("[PASS 4] Theorem 3 infinitesimal ECT Wronskians W1 > 0, W2 < 0, W3 < 0 verified to 60-digit precision")

# ==============================================================================
# Section 5: Sharp 3 sign changes on PR #496 collision & non-simultaneous minor zeros
# ==============================================================================
g1_c, d1_c = 3.0, 1.0
g2_c, d2_c = 2.552715340220389, 0.5352733489029356
S0_1 = float(thinned_series_dec(D("3"), D("1"), N=10)[0])
S0_2 = float(thinned_series_dec(D("2.552715340220389"), D("0.5352733489029356"), N=220)[0])
M1_1, M1_2 = math.gamma(g1_c) * S0_1, math.gamma(g2_c) * S0_2

def p_diff(x):
    def p(g, d, M1):
        t = math.log1p(d * (1.0 - x) / x)
        return (d / (d + (1.0 - d) * x)) * (t ** (g - 1.0)) / M1
    return p(g2_c, d2_c, M1_2) - p(g1_c, d1_c, M1_1)

xs = [1e-4 + (1.0 - 2e-4) * i / 8000 for i in range(8001)]
sc_roots = []
for i in range(len(xs) - 1):
    if p_diff(xs[i]) * p_diff(xs[i + 1]) < 0:
        lo, hi = xs[i], xs[i + 1]
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if p_diff(lo) * p_diff(mid) <= 0: hi = mid
            else: lo = mid
        sc_roots.append(0.5 * (lo + hi))
assert len(sc_roots) == 3

def jacobian_minors(g, d):
    M = [0.0] * 5; Mg = [0.0] * 5; Md = [0.0] * 5
    h = 0.02
    for k in range(-280, 281):
        r = k * h
        arg = 0.5 * math.pi * math.sinh(r)
        if abs(arg) > 35: continue
        ch = math.cosh(arg)
        if arg >= 0:
            e = math.exp(-2.0 * arg)
            y = 1.0 / (1.0 + e); omy = e / (1.0 + e)
        else:
            e = math.exp(2.0 * arg)
            y = e / (1.0 + e); omy = 1.0 / (1.0 + e)
        if y == 0.0 or omy == 0.0: continue
        dy = 0.5 * (0.5 * math.pi * math.cosh(r)) / (ch * ch) * h
        t = math.log1p(omy / y)
        lt = math.log(t)
        etm1 = omy / y
        denom = etm1 + d
        x = d / denom; omx = etm1 / denom
        w = (t ** (g - 1.0)) / y * dy
        xp = x * w
        for j in range(1, 5):
            M[j] += xp; Mg[j] += xp * lt; Md[j] += j * xp * omx / d
            xp *= x
    mu = [M[k + 1] / M[1] for k in range(1, 4)]
    mug = [(Mg[k + 1] * M[1] - M[k + 1] * Mg[1]) / (M[1] * M[1]) for k in range(1, 4)]
    mud = [(Md[k + 1] * M[1] - M[k + 1] * Md[1]) / (M[1] * M[1]) for k in range(1, 4)]
    J12 = mug[0] * mud[1] - mud[0] * mug[1]
    J13 = mug[0] * mud[2] - mud[0] * mug[2]
    J23 = mug[1] * mud[2] - mud[1] * mug[2]
    q1, q2 = 1.0 - mu[0], mu[0] - mu[1]
    q1g, q2g, q3g = -mug[0], mug[0] - mug[1], mug[1] - mug[2]
    q1d, q2d, q3d = -mud[0], mud[0] - mud[1], mud[1] - mud[2]
    Vg = 2.0 * (q2g * q1 - q2 * q1g) / (q1 * q1)
    Vd = 2.0 * (q2d * q1 - q2 * q1d) / (q1 * q1)
    Wg = 1.5 * (q3g * q2 - (mu[1] - mu[2]) * q2g) / (q2 * q2)
    Wd = 1.5 * (q3d * q2 - (mu[1] - mu[2]) * q2d) / (q2 * q2)
    JVW = Vg * Wd - Vd * Wg
    return J12, J13, J23, JVW

m_g1 = jacobian_minors(1.0, 1.0)
m_g2 = jacobian_minors(2.0, 1.0)
m_g25 = jacobian_minors(2.5, 1.0)
m_g3 = jacobian_minors(3.0, 1.0)
m_g5 = jacobian_minors(5.0, 1.0)
assert m_g1[3] > 0 and m_g2[3] < 0       # J_VW changes sign in (1, 2)
assert m_g2[0] > 0 and m_g25[0] < 0      # J_12 changes sign at gamma_fold(1) ~ 2.4789
assert m_g25[1] > 0 and m_g3[1] < 0      # J_13 changes sign in (2.5, 3.0)
assert m_g3[2] > 0 and m_g5[2] < 0       # J_23 changes sign in (3.0, 5.0)
for g_t in [0.5, 1.0, 2.0, 2.47890629, 2.8, 3.0, 4.0, 5.0]:
    for d_t in [0.1, 0.5, 1.0]:
        j12, j13, j23, _ = jacobian_minors(g_t, d_t)
        assert j12 * j12 + j13 * j13 + j23 * j23 > 0.0
print(f"[PASS 5] Sharp 3 sign changes ({[round(r, 6) for r in sc_roots]}) and non-simultaneous minor zeros verified")
print("ALL 5 VERIFICATION SECTIONS PASSED.")
```
