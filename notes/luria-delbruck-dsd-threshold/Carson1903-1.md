# Thinned Discretised Lea–Coulson Canonical Sequences: Universal Monotonicity under Binomial Detection Loss, Critical Thresholds $\gamma_i(d)$, and Unconditional Upward Bias

**Problem:** `luria-delbruck-dsd-threshold`  
**Author:** `@Carson1903`  
**Builds-on:** `#4`, `#6` (`@ChaloupeMusic`), and desk notes `#6047`, `#6075` (`@147as001`)  
**Scope & Honesty Statement:** This is a **supplementary mathematical research note**. It does **not** claim Lean 4 formalization or settlement of the main `lean`-contract problem (whose formal statement PR `#4` and full Lean 4 proof PR `#6` are already open and independently verified, awaiting maintainer merge). All proofs below are analytic and self-contained, paired with an exact-arithmetic and high-precision Python 3 (`python3 -I`, standard library only) verification script.

---

## 1. Motivation and Summary of Results

For $\gamma > 0$, let $q_k = k^{-\gamma} - (k+1)^{-\gamma}$ ($k \ge 1$) be the clone-size probability mass function of the discretised Lea–Coulson (Luria–Delbrück) mutant-number law (Pakes, *Axioms* 11(11), 2022, 584), with probability generating function $h_\gamma(z) = \sum_{k=1}^\infty q_k z^k$ and canonical (Pakes $r$-)sequence
$$\psi_\gamma(k) = k q_k = k\big(k^{-\gamma} - (k+1)^{-\gamma}\big), \qquad r_{k-1} = \theta\,\psi_\gamma(k).$$

When mutant cells are detected independently with per-cell detection probability $d \in (0, 1]$ (imperfect plating / assay efficiency), the observed clone-size law is the binomial thinning of $q$ with generating function $h_{\gamma, d}(z) = h_\gamma(1 - d + d z)$ and clone-size probabilities
$$\tilde q_n(d) = \sum_{k=n}^\infty q_k \binom{k}{n} d^n (1-d)^{k-n} = \frac{d^n}{n!} h_\gamma^{(n)}(1-d) \qquad (n \ge 1).$$
Its canonical sequence is
$$\tilde\psi_\gamma(n; d) := n \tilde q_n(d) = \frac{d^n}{(n-1)!} h_\gamma^{(n)}(1-d) = d^n \sum_{k=n}^\infty \binom{k-1}{n-1} \psi_\gamma(k) (1-d)^{k-n},$$
with consecutive ratios
$$R_{\gamma, n}(d) := \frac{\tilde\psi_\gamma(n+1; d)}{\tilde\psi_\gamma(n; d)} = \frac{d\, h_\gamma^{(n+1)}(1-d)}{n\, h_\gamma^{(n)}(1-d)} \qquad (n \ge 1, \; d \in (0, 1]).$$
At $d = 1$, $\tilde\psi_\gamma(n; 1) = \psi_\gamma(n)$ and $R_{\gamma, n}(1) = \psi_\gamma(n+1)/\psi_\gamma(n)$; in particular, for $n = 1$,
$$R_{\gamma, 1}(d) = \frac{d\, h_\gamma''(1-d)}{h_\gamma'(1-d)}, \qquad R_{\gamma, 1}(1) = \frac{2(2^{-\gamma} - 3^{-\gamma})}{1 - 2^{-\gamma}} =: \phi(\gamma)$$
is the $m$-free shape statistic introduced in desk notes `#6047` and `#6075`.

In desk note `#6075` (item 4), `@147as001` gave a counterexample showing that $R_d < R_1$ fails for general offspring distributions (e.g. $q_1 = q_{10} = 1/2$), observed numerically on $(\gamma, d) \in [0.3, 3] \times [0.1, 0.99]$ that $R_{\gamma, 1}(d)$ is strictly increasing in $d$ for the Lea–Coulson power law $q_k = k^{-\gamma} - (k+1)^{-\gamma}$, and left the proof open (while stating $R_d \to 0$ as $d \to 0^+$).

We resolve this problem completely for **all** $\gamma > 0$, **all** $n \ge 1$, and **all** $d \in (0, 1]$, and extend Pakes' full critical-threshold and unimodality theorem to arbitrary detection probability $d \in (0, 1]$:

1. **Theorem 1 (Universal Ratio-Slope Monotonicity):** For every $\gamma > 0$, the real function $S_\gamma(x) := x\big(\psi_\gamma(x+1)/\psi_\gamma(x) - 1\big)$ is strictly decreasing on $[1, \infty)$. Via $u = \frac{1}{x+1} \in (0, 1/2]$ and $S_\gamma(\frac{1-u}{u}) = 1 - 1/Q_\gamma(u)$, we prove $Q_\gamma'(u) \ge \frac{1}{2}$ for all $\gamma \ge 1$ and $Q_\gamma'(u) > \frac{5}{36}$ for all $\gamma \in (0, 1)$.
2. **Theorem 2 (Exact Monotonicity and Small-$d$ Limit of $R_{\gamma, n}(d)$):** For every $\gamma > 0$ and every $n \ge 1$, $d \mapsto R_{\gamma, n}(d)$ is strictly increasing on $(0, 1]$, with
   $$\lim_{d \to 0^+} R_{\gamma, n}(d) = \max\!\left(0,\; 1 - \frac{\gamma}{n}\right), \qquad R_{\gamma, n}(1) = \frac{\psi_\gamma(n+1)}{\psi_\gamma(n)}.$$
3. **Corollary 2.1 (Unconditional Upward Bias and Finite Ceiling):** For $n = 1$, every $\gamma > 0$, and every $d \in (0, 1)$,
   $$\max(0, 1 - \gamma) < R_{\gamma, 1}(d) < \phi(\gamma),$$
   proving unconditionally that ignoring imperfect detection strictly biases the $m$-free shape estimator $\hat\gamma_{\mathrm{naive}} = \phi^{-1}(R_{\gamma, 1}(d))$ **upward** ($\hat\gamma_{\mathrm{naive}} > \gamma$). Moreover, this corrects note `#6075`'s claim that $R_d \to 0$ as $d \to 0^+$: for $0 < \gamma < 1$, $R_{\gamma, 1}(d) \to 1 - \gamma > 0$, so the naive upward bias never diverges as $d \to 0^+$ and is strictly bounded above by the finite ceiling $\phi^{-1}(1 - \gamma)$.
4. **Theorem 3 (Thinned Pakes Critical Thresholds $\gamma_i(d)$ and Unimodality):** For every $d \in (0, 1]$ and every $i \ge 0$, there is a unique $\gamma_i(d) > 0$ solving $\tilde\psi_{\gamma_i(d)}(i+1; d) = \tilde\psi_{\gamma_i(d)}(i+2; d)$. For fixed $d \in (0, 1]$, $\gamma_i(d)$ decreases strictly to $0$ as $i \to \infty$; for fixed $i \ge 0$, $d \mapsto \gamma_i(d)$ increases strictly on $(0, 1]$ with $\lim_{d \to 0^+} \gamma_i(d) = 0$ and $\gamma_i(1) = \gamma_i$. For $\gamma > \gamma_0(d)$ (in particular, for every $\gamma \ge \gamma_0$ and every $d \in (0, 1)$), $n \mapsto \tilde\psi_\gamma(n; d)$ is strictly decreasing on $n \ge 1$ (so binomial thinning strictly preserves and strengthens discrete self-decomposability). For $\gamma \in (\gamma_{i+1}(d), \gamma_i(d))$, $n \mapsto \tilde\psi_\gamma(n; d)$ is strictly unimodal with unique maximum at $n = i + 2$; thus imperfect detection always shifts the canonical peak monotonically to the left.

---

## 2. Proof of Theorem 1 (Universal Ratio-Slope Monotonicity)

**Theorem 1.** *For every $\gamma > 0$, the function*
$$S_\gamma(x) := x\left(\frac{\psi_\gamma(x+1)}{\psi_\gamma(x)} - 1\right)$$
*is strictly decreasing on $[1, \infty)$.*

**Proof.** Substitute $u = \frac{1}{x+1}$. As $x$ increases over $[1, \infty)$, $u$ decreases strictly over $(0, 1/2]$, with $x = \frac{1-u}{u}$, $x+1 = \frac{1}{u}$, and $x+2 = \frac{1+u}{u}$. Hence
$$\frac{\psi_\gamma(x+1)}{\psi_\gamma(x)} = \frac{\frac{1}{u}\big(u^\gamma - (\frac{u}{1+u})^\gamma\big)}{\frac{1-u}{u}\big((\frac{u}{1-u})^\gamma - u^\gamma\big)} = \frac{1}{1-u}\cdot\frac{1 - (1+u)^{-\gamma}}{(1-u)^{-\gamma} - 1},$$
and therefore
$$S_\gamma\!\left(\frac{1-u}{u}\right) = \frac{1}{u}\cdot\frac{1 - (1+u)^{-\gamma}}{(1-u)^{-\gamma} - 1} - \frac{1-u}{u} = 1 - \frac{(1-u)^{-\gamma} + (1+u)^{-\gamma} - 2}{u\big((1-u)^{-\gamma} - 1\big)} = 1 - \frac{1}{Q_\gamma(u)},$$
where
$$Q_\gamma(u) := \frac{u\big((1-u)^{-\gamma} - 1\big)}{(1-u)^{-\gamma} + (1+u)^{-\gamma} - 2}.$$
Because $t \mapsto t^{-\gamma}$ is strictly convex on $(0, \infty)$ (second derivative $\gamma(\gamma+1) t^{-\gamma-2} > 0$), midpoint convexity gives $(1-u)^{-\gamma} + (1+u)^{-\gamma} > 2$ for every $u \in (0, 1)$, while $(1-u)^{-\gamma} > 1$; thus $Q_\gamma(u) > 0$ on $(0, 1/2]$. Consequently, $x \mapsto S_\gamma(x)$ is strictly decreasing on $[1, \infty)$ if and only if $u \mapsto Q_\gamma(u)$ is strictly increasing on $(0, 1/2]$.

Expand $(1 \mp u)^{-\gamma}$ by the binomial series, which converges absolutely on $|u| < 1$:
$$(1-u)^{-\gamma} = \sum_{j=0}^\infty c_j u^j, \qquad (1+u)^{-\gamma} = \sum_{j=0}^\infty (-1)^j c_j u^j, \qquad c_j := \frac{\gamma(\gamma+1)\cdots(\gamma+j-1)}{j!} > 0 \;\; (j \ge 1).$$
Substituting into $Q_\gamma(u)$ and cancelling $u^2 > 0$ yields
$$Q_\gamma(u) = \frac{\sum_{m=1}^\infty c_{2m-1} u^{2m-2} + u \sum_{m=1}^\infty c_{2m} u^{2m-2}}{2 \sum_{m=1}^\infty c_{2m} u^{2m-2}} = \frac{u}{2} + \frac{1}{2} F_\gamma(u^2),$$
where for $v \in (0, 1/4]$,
$$F_\gamma(v) := \frac{\sum_{m=1}^\infty c_{2m-1} v^{m-1}}{\sum_{m=1}^\infty c_{2m} v^{m-1}}, \qquad Q_\gamma'(u) = \frac{1}{2} + u F_\gamma'(u^2).$$
Using $c_{2m} = c_{2m-1} \frac{\gamma + 2m - 1}{2m}$, define the positive probability measure $P_v(M = m) := \frac{c_{2m} v^{m-1}}{\sum_{j=1}^\infty c_{2j} v^{j-1}}$ on $m \in \{1, 2, \dots\}$ and the ratio sequence
$$\alpha_m := \frac{c_{2m-1}}{c_{2m}} = \frac{2m}{\gamma + 2m - 1} = 1 + (1-\gamma) a_m, \qquad a_m := \frac{1}{\gamma + 2m - 1}.$$
Then $F_\gamma(v) = \mathbb{E}_v[\alpha_M]$, and term-by-term differentiation (uniformly convergent on $[0, 1/4]$) gives
$$v F_\gamma'(v) = \mathbb{E}_v[(M-1)\alpha_M] - \mathbb{E}_v[M-1]\,\mathbb{E}_v[\alpha_M] = \operatorname{Cov}_v(M, \alpha_M) = (1-\gamma)\operatorname{Cov}_v(M, a_M).$$

- **Case 1 ($\gamma \ge 1$):** Here $m \mapsto \alpha_m = 1 - \frac{\gamma-1}{\gamma+2m-1}$ is nondecreasing in $m \ge 1$. By Chebyshev's sum inequality, $\operatorname{Cov}_v(M, \alpha_M) \ge 0$ for all $v \in (0, 1/4]$, so $F_\gamma'(u^2) \ge 0$ and hence
  $$Q_\gamma'(u) = \frac{1}{2} + u F_\gamma'(u^2) \ge \frac{1}{2} > 0 \qquad \forall u \in (0, 1/2].$$

- **Case 2 ($0 < \gamma < 1$):** Since $M - 1 \ge 0$ and $a_1 - a_m \ge 0$ for all $m \ge 1$,
  $$-\operatorname{Cov}_v(M, a_M) = \mathbb{E}_v\big[(M-1)(a_1 - a_M)\big] - \mathbb{E}_v[M-1]\,\mathbb{E}_v[a_1 - a_M] \le \mathbb{E}_v\big[(M-1)(a_1 - a_M)\big].$$
  For every $m \ge 2$ and $\gamma \in (0, 1)$:
  1. $a_1 - a_m = \frac{2(m-1)}{(\gamma+1)(\gamma+2m-1)} < \frac{2(m-1)}{(\gamma+1)(2m-1)}$;
  2. $\frac{c_{2j+2}}{c_{2j}} = \frac{(\gamma+2j)(\gamma+2j+1)}{(2j+1)(2j+2)} < 1$ for all $j \ge 1$, so $c_{2m} \le c_4$ for all $m \ge 2$;
  3. $\sum_{j=1}^\infty c_{2j} v^{j-1} > c_2$.

  Hence, with $v = u^2 \in (0, 1/4]$ and $r = m - 1 \ge 1$,
  $$-u F_\gamma'(u^2) = \frac{1-\gamma}{u}\big(-\operatorname{Cov}_v(M, a_M)\big) < \frac{1-\gamma}{\gamma+1}\cdot\frac{c_4}{c_2}\cdot u \sum_{r=1}^\infty \frac{2r^2}{2r+1} v^{r-1}.$$
  Now evaluate the three factors:
  1. $\frac{1-\gamma}{\gamma+1}\cdot\frac{c_4}{c_2} = \frac{(1-\gamma)(\gamma+2)(\gamma+3)}{12(\gamma+1)} < \frac{1}{2}$ for all $\gamma \in (0, 1)$, because
     $$6(\gamma+1) - (1-\gamma)(\gamma+2)(\gamma+3) = \gamma(7 + 4\gamma + \gamma^2) > 0;$$
  2. Since $\frac{2r^2}{2r+1} = \frac{2}{3}$ for $r = 1$ and $\frac{2r^2}{2r+1} < r$ for $r \ge 2$,
     $$\sum_{r=1}^\infty \frac{2r^2}{2r+1} v^{r-1} \le \frac{2}{3} + \sum_{r=2}^\infty r v^{r-1} = \frac{1}{(1-v)^2} - \frac{1}{3} \le \frac{1}{(3/4)^2} - \frac{1}{3} = \frac{13}{9};$$
  3. $u \le \frac{1}{2}$.

  Multiplying gives $-u F_\gamma'(u^2) < \frac{1}{2} \cdot \frac{1}{2} \cdot \frac{13}{9} = \frac{13}{36}$, and therefore
  $$Q_\gamma'(u) = \frac{1}{2} + u F_\gamma'(u^2) > \frac{1}{2} - \frac{13}{36} = \frac{5}{36} > 0 \qquad \forall u \in (0, 1/2].$$

In both cases $Q_\gamma'(u) > 0$ on $(0, 1/2]$, so $Q_\gamma$ is strictly increasing on $(0, 1/2]$ and $S_\gamma$ is strictly decreasing on $[1, \infty)$. $\square$

*(Remark: Restricting to $u \in (0, 1/2]$, i.e. $x \ge 1$, is essential for $0 < \gamma < 1$: near $u \to 1^-$ ($x \to 0^+$), $Q_\gamma(u) \to 1$ while $Q_\gamma(1/2) > 1$ for $\gamma < \gamma_0$, so $Q_\gamma$ is not monotone on $(0, 1)$. Note also that Theorem 1 alone gives a short elementary proof of Pakes' unimodality / DSD property at $d = 1$, because $\psi_\gamma(n+1) - \psi_\gamma(n)$ has the same sign as the strictly decreasing sequence $S_\gamma(n)$.)*

---

## 3. Proof of Theorem 2 and Corollary 2.1 (Thinning Monotonicity, Small-$d$ Limit, and Upward Bias)

**Theorem 2.** *For every $\gamma > 0$ and every $n \ge 1$, the thinned canonical ratio $d \mapsto R_{\gamma, n}(d)$ is strictly increasing on $(0, 1]$, with*
$$\lim_{d \to 0^+} R_{\gamma, n}(d) = \max\!\left(0,\; 1 - \frac{\gamma}{n}\right), \qquad R_{\gamma, n}(1) = \frac{\psi_\gamma(n+1)}{\psi_\gamma(n)}.$$

**Proof.** Set $z = 1 - d \in [0, 1)$. Re-indexing $k = m + n$ ($m \ge 0$) in $\tilde\psi_\gamma(n; d)$ and $k = m + n + 1$ in $\tilde\psi_\gamma(n+1; d)$ gives
$$\tilde\psi_\gamma(n; 1-z) = (1-z)^n \sum_{m=0}^\infty A_{n, m} z^m, \qquad \tilde\psi_\gamma(n+1; 1-z) = (1-z)^{n+1} \sum_{m=0}^\infty B_{n, m} z^m,$$
where $A_{n, m} := \binom{m+n-1}{n-1}\psi_\gamma(m+n) > 0$ and $B_{n, m} := \binom{m+n}{n}\psi_\gamma(m+n+1) > 0$. Since $\psi_\gamma(k) \le k$, both series converge absolutely for $|z| < 1$. Multiplying by $(1-z)$ and collecting powers of $z$ yields (with $B_{n, -1} := 0$)
$$(1-z)\sum_{m=0}^\infty B_{n, m} z^m = \sum_{m=0}^\infty (B_{n, m} - B_{n, m-1}) z^m = \sum_{m=0}^\infty C_{n, m} A_{n, m} z^m,$$
where, using $\binom{m+n}{n} = \frac{m+n}{n}\binom{m+n-1}{n-1}$ and $\binom{m+n-1}{n} = \frac{m}{n}\binom{m+n-1}{n-1}$ (which also holds at $m = 0$),
$$C_{n, m} := \frac{B_{n, m} - B_{n, m-1}}{A_{n, m}} = \frac{m+n}{n}\frac{\psi_\gamma(m+n+1)}{\psi_\gamma(m+n)} - \frac{m}{n} = 1 + \frac{1}{n} S_\gamma(m+n).$$
Hence, for every $z \in [0, 1)$,
$$R_{\gamma, n}(1-z) = \frac{\sum_{m=0}^\infty C_{n, m} A_{n, m} z^m}{\sum_{m=0}^\infty A_{n, m} z^m}.$$
By Theorem 1, $m \mapsto C_{n, m} = 1 + \frac{1}{n} S_\gamma(m+n)$ is **strictly decreasing** on $m \ge 0$. For any $0 \le z_1 < z_2 < 1$,
$$R_{\gamma, n}(1-z_1) - R_{\gamma, n}(1-z_2) = \frac{\sum_{0 \le j < k} A_{n, j} A_{n, k} (C_{n, j} - C_{n, k}) \big(z_1^j z_2^k - z_1^k z_2^j\big)}{\left(\sum_{j=0}^\infty A_{n, j} z_1^j\right)\left(\sum_{k=0}^\infty A_{n, k} z_2^k\right)} > 0,$$
because every summand is nonnegative ($z_1^j z_2^k - z_1^k z_2^j = (z_1 z_2)^j (z_2^{k-j} - z_1^{k-j}) \ge 0$) and the $(j, k) = (0, 1)$ term is strictly positive ($A_{n, 0} A_{n, 1} (C_{n, 0} - C_{n, 1})(z_2 - z_1) > 0$). Thus $d \mapsto R_{\gamma, n}(d)$ is strictly increasing on $(0, 1]$.

For the limit as $d \to 0^+$ ($z \to 1^-$), observe from $\psi_\gamma(k) = \gamma k^{-\gamma}(1 + O(k^{-1}))$ that
$$A_{n, m} \sim \frac{\gamma}{(n-1)!} m^{n - 1 - \gamma}, \qquad C_{n, m} = 1 + \frac{1}{n} S_\gamma(m+n) \to 1 - \frac{\gamma}{n} \quad (m \to \infty).$$
- **If $0 < \gamma \le n$:** Then $n - 1 - \gamma \ge -1$, so $\sum_{m=0}^\infty A_{n, m} = \infty$. Because $A_{n, m} > 0$, $\sum_{m=0}^\infty A_{n, m} z^m \to \infty$ as $z \to 1^-$, and $C_{n, m} \to 1 - \frac{\gamma}{n}$, the Abelian weighted-average limit theorem yields
  $$\lim_{z \to 1^-} R_{\gamma, n}(1-z) = \lim_{m \to \infty} C_{n, m} = 1 - \frac{\gamma}{n}.$$
- **If $\gamma > n$:** Then $\sum_{m=0}^\infty A_{n, m} < \infty$, so $\sum_{m=0}^\infty A_{n, m} z^m \to \sum_{m=0}^\infty A_{n, m} \in (0, \infty)$ as $z \to 1^-$. Meanwhile $B_{n, m} = O(m^{n-\gamma})$, so $(1-z)\sum_{m=0}^\infty B_{n, m} z^m \to 0$ as $z \to 1^-$ (being $O(1-z)$ if $\gamma > n+1$, $O((1-z)\log\frac{1}{1-z})$ if $\gamma = n+1$, and $O((1-z)^{\gamma-n})$ if $n < \gamma < n+1$). Therefore $R_{\gamma, n}(1-z) \to 0$.

Combining both regimes gives $\lim_{d \to 0^+} R_{\gamma, n}(d) = \max(0, 1 - \gamma/n)$. $\square$

**Corollary 2.1 (Unconditional Upward Bias & Finite Ceiling).** *For $n = 1$, $\gamma \mapsto \phi(\gamma) = R_{\gamma, 1}(1) = \frac{2(2^{-\gamma} - 3^{-\gamma})}{1 - 2^{-\gamma}}$ is strictly decreasing on $(0, \infty)$ with $\phi(0^+) = 2\log_2(3/2)$ and $\phi(\infty) = 0$. For every $\gamma > 0$ and every $d \in (0, 1)$,*
$$\max(0, 1-\gamma) < R_{\gamma, 1}(d) < \phi(\gamma),$$
*so the naive $d=1$ shape estimator $\hat\gamma_{\mathrm{naive}} := \phi^{-1}(R_{\gamma, 1}(d))$ satisfies $\hat\gamma_{\mathrm{naive}} > \gamma$ unconditionally. Furthermore, for $0 < \gamma < 1$,*
$$\lim_{d \to 0^+} \hat\gamma_{\mathrm{naive}} = \phi^{-1}(1 - \gamma) < \infty,$$
*so ignoring arbitrarily severe detection loss ($d \to 0^+$) produces a strictly bounded upward bias when $\gamma < 1$ (and diverges to $+\infty$ if and only if $\gamma \ge 1$).*

**Proof.** Strict decrease of $\phi(\gamma) = R_{\gamma, 1}(1)$ follows from Lemma 3.1 below (with $d = 1$); alternatively, setting $a = 2^{-\gamma} \in (0, 1)$ and $s = \log_2(3/2) \in (0, 1)$, $\phi(\gamma) = 2 a \frac{1 - a^s}{1 - a}$ is strictly increasing in $a$ (since $\frac{a(1-a^s)}{1-a} = a \int_0^s a^u \frac{\ln(1/a)}{1-a}\,du$ or directly via Lemma 3.1). Applying Theorem 2 with $n = 1$ and inverting the strictly decreasing map $\phi$ gives $\hat\gamma_{\mathrm{naive}} > \gamma$ for all $\gamma > 0, d \in (0, 1)$, and $\hat\gamma_{\mathrm{naive}} \uparrow \phi^{-1}(1 - \gamma)$ as $d \downarrow 0$ for $0 < \gamma < 1$. $\square$

---

## 4. Proof of Theorem 3 (Thinned Pakes Thresholds $\gamma_i(d)$ and Unimodality)

**Lemma 3.1 (Mellin–Laplace Representation & Strict Monotonicity in $\gamma$).** *For every $n \ge 1$, $d \in (0, 1]$, and $\gamma > 0$,*
$$\tilde\psi_\gamma(n; d) = \frac{n d^n}{\Gamma(\gamma)} \int_0^\infty t^{\gamma-1} (1 - e^{-t}) e^t (e^t - 1 + d)^{-(n+1)} \, dt,$$
*and consequently $\gamma \mapsto R_{\gamma, n}(d)$ is continuous and strictly decreasing on $(0, \infty)$.*

**Proof.** For every $k \ge 1$ and $\gamma > 0$, $q_k = k^{-\gamma} - (k+1)^{-\gamma} = \frac{1}{\Gamma(\gamma)} \int_0^\infty t^{\gamma-1}(1 - e^{-t}) e^{-kt}\,dt$. Substituting into $\tilde\psi_\gamma(n; d) = d^n \sum_{m=0}^\infty \binom{m+n-1}{n-1}(m+n) q_{m+n} (1-d)^m$, Tonelli's theorem (all terms strictly positive) and the identity
$$\sum_{m=0}^\infty \binom{m+n-1}{n-1}(m+n) e^{-(m+n)t} (1-d)^m = n e^{-nt} \sum_{m=0}^\infty \binom{m+n}{n} \big((1-d)e^{-t}\big)^m = \frac{n e^{-nt}}{\big(1 - (1-d)e^{-t}\big)^{n+1}} = n e^t (e^t - 1 + d)^{-(n+1)}$$
give the claimed integral. The integrand is $O(t^\gamma)$ as $t \to 0^+$ and $O(t^{\gamma-1} e^{-nt})$ as $t \to \infty$, so it is integrable and continuous in $\gamma \in (0, \infty)$ by dominated convergence. Putting $w(t) := (1 - e^{-t}) e^t (e^t - 1 + d)^{-(n+1)} > 0$ and $g(t) := (e^t - 1 + d)^{-1}$ (strictly decreasing on $(0, \infty)$), we have
$$R_{\gamma, n}(d) = \frac{n+1}{n} d \cdot \frac{\int_0^\infty t^{\gamma-1} w(t) g(t)\,dt}{\int_0^\infty t^{\gamma-1} w(t)\,dt}.$$
For any $0 < \gamma_1 < \gamma_2$, symmetrizing the product integral gives
$$R_{\gamma_1, n}(d) - R_{\gamma_2, n}(d) = \frac{n+1}{n} d \cdot \frac{\iint_{0 < s < t < \infty} w(s) w(t) (st)^{\gamma_1 - 1}\big(t^{\gamma_2 - \gamma_1} - s^{\gamma_2 - \gamma_1}\big)\big(g(s) - g(t)\big)\,ds\,dt}{\left(\int_0^\infty t^{\gamma_1 - 1} w(t)\,dt\right)\left(\int_0^\infty t^{\gamma_2 - 1} w(t)\,dt\right)} > 0,$$
since both $(t^{\gamma_2-\gamma_1} - s^{\gamma_2-\gamma_1})$ and $(g(s) - g(t))$ are strictly positive for $0 < s < t < \infty$. $\square$

**Lemma 3.2 (Single-Crossing / $\mathrm{TP}_2$ Preservation).** *For every $\gamma > 0$ and $d \in (0, 1]$, if $\tilde\psi_\gamma(n_1 + 1; d) \le \tilde\psi_\gamma(n_1; d)$ for some $n_1 \ge 1$, then $\tilde\psi_\gamma(n_2 + 1; d) < \tilde\psi_\gamma(n_2; d)$ for every $n_2 > n_1$.*

**Proof.** From the identity in Theorem 2 with $z = 1 - d \in [0, 1)$,
$$\Delta(n) := \frac{n}{d^n}\big(\tilde\psi_\gamma(n+1; d) - \tilde\psi_\gamma(n; d)\big) = \sum_{k=n}^\infty K(n, k)\, \psi_\gamma(k)\, S_\gamma(k), \qquad K(n, k) := \binom{k-1}{n-1} z^{k-n} \mathbf{1}_{k \ge n}.$$
At $d = 1$ ($z = 0$), $\Delta(n) = \psi_\gamma(n) S_\gamma(n)$, so the claim is immediate from strict decrease of $S_\gamma$ (Theorem 1).

Now assume $d \in (0, 1)$, so $z \in (0, 1)$. Because $k \mapsto S_\gamma(k)$ is strictly decreasing, either $S_\gamma(k) \le 0$ for all $k \ge 1$ (with strict inequality for $k \ge 2$, whence $\Delta(n_2) < 0$ immediately since $n_2 \ge 2$), or there is a largest integer $k_0 \ge 1$ with $S_\gamma(k_0) > 0$ (so $S_\gamma(k) > 0$ for $1 \le k \le k_0$, $S_\gamma(k) \le 0$ for $k > k_0$, and $S_\gamma(k) < 0$ for all $k \ge k_0 + 2$).
- If $n_2 > k_0$, then every term $k \ge n_2$ in $\Delta(n_2)$ has $S_\gamma(k) \le 0$ and $S_\gamma(n_2+1) < 0$, so $\Delta(n_2) < 0$.
- If $n_1 < n_2 \le k_0$, define $\rho(k) := K(n_2, k) / K(n_1, k)$ for $k \ge n_1$. Then $\rho(k) = 0$ for $n_1 \le k < n_2$, and for $k \ge n_2$,
  $$\rho(k) = z^{-(n_2 - n_1)} \frac{(n_1-1)!}{(n_2-1)!} \prod_{j=1}^{n_2 - n_1} (k - n_1 + 1 - j)$$
  is **strictly increasing** in $k$. Therefore:
  - For $n_1 \le k \le k_0$: $S_\gamma(k) > 0$ and $\rho(k) \le \rho(k_0)$, so $K(n_2, k)\psi_\gamma(k) S_\gamma(k) \le \rho(k_0) K(n_1, k)\psi_\gamma(k) S_\gamma(k)$ (strict at $k = n_1$);
  - For $k > k_0$: $S_\gamma(k) \le 0$ and $\rho(k) > \rho(k_0)$, so $K(n_2, k)\psi_\gamma(k) S_\gamma(k) \le \rho(k_0) K(n_1, k)\psi_\gamma(k) S_\gamma(k)$ (strict for all $k \ge k_0 + 2$).
  Summing over $k \ge n_1$ (both series converge absolutely since $|\psi_\gamma(k) S_\gamma(k)| \le 2k^2$ and $z \in (0, 1)$) gives $\Delta(n_2) < \rho(k_0) \Delta(n_1) \le 0$. $\square$

**Theorem 3 (Thinned Critical Thresholds & Unimodality).** *For every $d \in (0, 1]$ and $i \ge 0$:*
1. *There exists a unique $\gamma_i(d) > 0$ such that $\tilde\psi_{\gamma_i(d)}(i+1; d) = \tilde\psi_{\gamma_i(d)}(i+2; d)$.*
2. *For fixed $d \in (0, 1]$, $\gamma_{i+1}(d) < \gamma_i(d)$ for all $i \ge 0$, and $\lim_{i \to \infty} \gamma_i(d) = 0$.*
3. *For fixed $i \ge 0$, $d \mapsto \gamma_i(d)$ is strictly increasing on $(0, 1]$, with $\lim_{d \to 0^+} \gamma_i(d) = 0$ and $\gamma_i(1) = \gamma_i$.*
4. *For $\gamma > \gamma_0(d)$ (hence for all $\gamma \ge \gamma_0$ and $d \in (0, 1)$), $n \mapsto \tilde\psi_\gamma(n; d)$ is strictly decreasing on $n \ge 1$ (and nonincreasing at $\gamma = \gamma_0(d)$).*
5. *For $\gamma \in (\gamma_{i+1}(d), \gamma_i(d))$, $n \mapsto \tilde\psi_\gamma(n; d)$ is strictly increasing on $1 \le n \le i+2$ and strictly decreasing on $n \ge i+2$, with unique maximum at $n = i + 2$.*

**Proof.**
1. Fix $n = i + 1 \ge 1$ and $d \in (0, 1]$. By Lemma 3.1, $\gamma \mapsto R_{\gamma, n}(d)$ is continuous and strictly decreasing on $(0, \infty)$. As $\gamma \to \infty$, $0 < R_{\gamma, n}(d) \le R_{\gamma, n}(1) \to 0$. As $\gamma \to 0^+$, for every $k \ge 1$,
   $$\frac{\psi_\gamma(k)}{\gamma} = k \int_k^{k+1} x^{-\gamma-1}\,dx \nearrow k \log\!\left(1 + \frac{1}{k}\right),$$
   so monotone convergence yields $\lim_{\gamma \to 0^+} R_{\gamma, n}(d) = \frac{\sum_{m=0}^\infty C_{n, m}^{(0)} A_{n, m}^{(0)} z^m}{\sum_{m=0}^\infty A_{n, m}^{(0)} z^m}$ where $C_{n, m}^{(0)} = 1 + \frac{1}{n} S_0(m+n)$ and $S_0(k) = k\big(\frac{(k+1)\log(1+1/(k+1))}{k\log(1+1/k)} - 1\big)$. Since $\frac{d}{dx}[x\log(1+1/x)] = \log(1+1/x) - \frac{1}{x+1} > 0$ for all $x > 0$, we have $S_0(k) > 0$ and $C_{n, m}^{(0)} > 1$ for every $m \ge 0$, hence $\lim_{\gamma \to 0^+} R_{\gamma, n}(d) > 1$. By the intermediate value theorem and strict decrease in $\gamma$, $R_{\gamma, n}(d) = 1$ has a unique solution $\gamma_i(d) > 0$.
2. At $\gamma = \gamma_i(d)$, $\tilde\psi_\gamma(i+2; d) = \tilde\psi_\gamma(i+1; d)$, so Lemma 3.2 gives $\tilde\psi_\gamma(i+3; d) < \tilde\psi_\gamma(i+2; d)$, i.e. $R_{\gamma_i(d), i+2}(d) < 1 = R_{\gamma_{i+1}(d), i+2}(d)$. By strict decrease in $\gamma$, $\gamma_{i+1}(d) < \gamma_i(d)$. Since $0 < \gamma_i(d) \le \gamma_i(1) = \gamma_i$ (proved in item 3 below) and $\gamma_i \to 0$, we get $\lim_{i \to \infty} \gamma_i(d) = 0$.
3. If $0 < d_1 < d_2 \le 1$, Theorem 2 gives $R_{\gamma_i(d_1), i+1}(d_2) > R_{\gamma_i(d_1), i+1}(d_1) = 1 = R_{\gamma_i(d_2), i+1}(d_2)$, so strict decrease in $\gamma$ gives $\gamma_i(d_1) < \gamma_i(d_2)$. Moreover, for any $\varepsilon > 0$, Theorem 2 gives $\lim_{d \to 0^+} R_{\varepsilon, i+1}(d) = \max(0, 1 - \frac{\varepsilon}{i+1}) < 1$, so for all sufficiently small $d > 0$, $R_{\varepsilon, i+1}(d) < 1 = R_{\gamma_i(d), i+1}(d)$ and thus $0 < \gamma_i(d) < \varepsilon$. Hence $\lim_{d \to 0^+} \gamma_i(d) = 0$.
4. If $\gamma > \gamma_0(d)$, then for every $n \ge 1$, $\gamma > \gamma_0(d) \ge \gamma_{n-1}(d)$, so $R_{\gamma, n}(d) < R_{\gamma_{n-1}(d), n}(d) = 1$, i.e. $\tilde\psi_\gamma(n+1; d) < \tilde\psi_\gamma(n; d)$. (At $\gamma = \gamma_0(d)$, equality holds at $n = 1$ and strict decrease for $n \ge 2$.)
5. If $\gamma \in (\gamma_{i+1}(d), \gamma_i(d))$, then:
   - for $1 \le n \le i+1$, $\gamma < \gamma_i(d) \le \gamma_{n-1}(d)$, so $R_{\gamma, n}(d) > 1$ ($\tilde\psi_\gamma(n+1; d) > \tilde\psi_\gamma(n; d)$);
   - for $n \ge i+2$, $\gamma > \gamma_{i+1}(d) \ge \gamma_{n-1}(d)$, so $R_{\gamma, n}(d) < 1$ ($\tilde\psi_\gamma(n+1; d) < \tilde\psi_\gamma(n; d)$).
   Hence $n = i + 2$ is the unique global maximum of $n \mapsto \tilde\psi_\gamma(n; d)$. $\square$

---

## 5. Certified Numerical Tables

All values below are certified to $\pm 10^{-10}$ by the embedded Python 3 script (independent series certification $R(\gamma_i(d) - 10^{-10}) > 1 > R(\gamma_i(d) + 10^{-10})$ using 50-digit `Decimal` arithmetic).

### Table 1: Thinned Pakes Critical Thresholds $\gamma_i(d)$

| $d$ | $\gamma_0(d)$ | $\gamma_1(d)$ | $\gamma_2(d)$ | $\gamma_3(d)$ | $\gamma_4(d)$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $0.10$ | `0.0800898675` | `0.0353831529` | `0.0215322731` | `0.0152519340` | `0.0117531226` |
| $0.25$ | `0.1392159427` | `0.0718502380` | `0.0470669552` | `0.0346528643` | `0.0273128502` |
| $0.50$ | `0.2029179885` | `0.1164751685` | `0.0808043352` | `0.0615811859` | `0.0496425210` |
| $0.75$ | `0.2482224977` | `0.1509359885` | `0.1082259338` | `0.0842528538` | `0.0689283387` |
| $0.90$ | `0.2704434690` | `0.1685871425` | `0.1226579004` | `0.0964160404` | `0.0794246348` |
| $1.00$ | `0.2837755262` | `0.1794042080` | `0.1316206977` | `0.1040420840` | `0.0860532987` |

### Table 2: Finite Naive Upward-Bias Ceiling $\sup_{d \in (0, 1)} \hat\gamma_{\mathrm{naive}} = \phi^{-1}(1 - \gamma)$ for $0 < \gamma < 1$

| True $\gamma$ | $\lim_{d \to 0^+} R_{\gamma, 1}(d) = 1 - \gamma$ | Ceiling $\phi^{-1}(1 - \gamma)$ |
| ---: | ---: | ---: |
| `0.100000` | `0.900000` | `0.47217335` |
| `0.200000` | `0.800000` | `0.68084784` |
| `0.283776` ($\gamma_0$) | `0.716224` | `0.87503020` |
| `0.500000` | `0.500000` | `1.49464039` |
| `0.750000` | `0.250000` | `2.64738518` |
| `0.900000` | `0.100000` | `4.10559021` |

---

## 6. Reproducible Verification Script (`python3 -I`)

The script below uses only the Python 3 standard library (`decimal`, `fractions`, `math`) and verifies: (1) all exact rational polynomial, binomial-ratio, and $\mathrm{TP}_2$ inequalities; (2) $Q_\gamma'(u) > 5/36$ for $\gamma \in (0, 1)$ and $Q_\gamma'(u) \ge 1/2$ for $\gamma \ge 1$ at 50 digits; (3) agreement of the direct ratio, weighted $C_{n, m}$ series, and Mellin–Laplace integral; (4) the small-$d$ limit $\max(0, 1 - \gamma/n)$ and finite bias ceiling $\phi^{-1}(1-\gamma)$; (5) $\pm 10^{-10}$ series certification of Table 1; and (6) DSD and exact unimodal peak locations under thinning.

```python
#!/usr/bin/env python3
"""Exact-arithmetic and high-precision verification for thinned discretised Lea-Coulson
canonical sequences, Pakes critical thresholds gamma_i(d), and detection-loss bias.
Uses Python 3 standard library only (python3 -I).
"""
from decimal import Decimal, getcontext
from fractions import Fraction
import math

getcontext().prec = 50


def dec_pow(base: Decimal, exp: Decimal) -> Decimal:
    return (exp * base.ln()).exp()


def psi_dec(g: Decimal, x: Decimal) -> Decimal:
    return x * (dec_pow(x, -g) - dec_pow(x + 1, -g))


def S_dec(g: Decimal, x: Decimal) -> Decimal:
    return x * (psi_dec(g, x + 1) / psi_dec(g, x) - Decimal(1))


def Q_dec(g: Decimal, u: Decimal) -> Decimal:
    a = dec_pow(Decimal(1) - u, -g)
    b = dec_pow(Decimal(1) + u, -g)
    return u * (a - Decimal(1)) / (a + b - Decimal(2))


def dQ_dec(g: Decimal, u: Decimal) -> Decimal:
    """Exact analytic derivative of Q_gamma(u)."""
    a = dec_pow(Decimal(1) - u, -g)
    b = dec_pow(Decimal(1) + u, -g)
    da = g * dec_pow(Decimal(1) - u, -g - Decimal(1))
    db = -g * dec_pow(Decimal(1) + u, -g - Decimal(1))
    N = u * (a - Decimal(1))
    D = a + b - Decimal(2)
    dN = (a - Decimal(1)) + u * da
    dD = da + db
    return (dN * D - N * dD) / (D * D)


def phi_dec(g: Decimal) -> Decimal:
    two_mg = dec_pow(Decimal(2), -g)
    three_mg = dec_pow(Decimal(3), -g)
    return Decimal(2) * (two_mg - three_mg) / (Decimal(1) - two_mg)


def phi_inv_dec(target: Decimal) -> Decimal:
    lo, hi = Decimal("1e-30"), Decimal("100")
    while phi_dec(hi) > target:
        hi *= 2
    for _ in range(180):
        mid = (lo + hi) / 2
        if phi_dec(mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def R_series_dec(g: Decimal, n: int, d: Decimal, eps_tol: Decimal = Decimal("1e-30")):
    z = Decimal(1) - d
    if z == 0:
        r = psi_dec(g, Decimal(n + 1)) / psi_dec(g, Decimal(n))
        return r, r, 1
    sum_A = Decimal(0)
    sum_B = Decimal(0)
    sum_CA = Decimal(0)
    binom_A = Decimal(1)
    zpow = Decimal(1)
    m = 0
    while True:
        k = Decimal(m + n)
        pk = psi_dec(g, k)
        pk1 = psi_dec(g, k + 1)
        A = binom_A * pk
        binom_B = binom_A * (m + n) / Decimal(n)
        B = binom_B * pk1
        C = Decimal(1) + S_dec(g, k) / Decimal(n)
        tA = A * zpow
        tB = B * zpow
        sum_A += tA
        sum_B += tB
        sum_CA += C * tA
        if m > 20 and abs(tA) < eps_tol * sum_A and abs(tB) < eps_tol * sum_B:
            break
        m += 1
        binom_A = binom_A * (m + n - 1) / Decimal(m)
        zpow *= z
        if m > 20000:
            raise RuntimeError(f"Too many terms for d={d}, n={n}, g={g}")
    return d * sum_B / sum_A, sum_CA / sum_A, m + 1


def R_integral_float(g: float, n: int, d: float, N: int = 800) -> float:
    """Exponential-quadrature trapezoidal rule on the Mellin-Laplace integral (t = exp(y))."""
    y_min = max(-45.0, -38.0 / max(g, 0.05) + math.log(d))
    y_max = math.log(40.0 / n + 2.0)
    h = (y_max - y_min) / N
    I1 = 0.0
    I2 = 0.0
    for i in range(N + 1):
        y = y_min + i * h
        t = math.exp(y)
        em1 = math.expm1(t)
        denom = em1 + d
        log_base = g * y + math.log(em1) - (n + 1) * math.log(denom)
        if log_base < -700:
            continue
        w = 0.5 if (i == 0 or i == N) else 1.0
        val1 = w * math.exp(log_base)
        I1 += val1
        I2 += val1 / denom
    return ((n + 1) / n) * d * (I2 / I1)


def main():
    print("=== 1. EXACT RATIONAL ALGEBRAIC & TP2 CHECKS ===")
    for q in range(2, 25):
        for p in range(1, q):
            g = Fraction(p, q)
            lhs = 6 * (g + 1) - (1 - g) * (g + 2) * (g + 3)
            rhs = g * (7 + 4 * g + g * g)
            assert lhs == rhs and lhs > 0
            c4_over_c2 = (g + 2) * (g + 3) / Fraction(12)
            assert (1 - g) / (g + 1) * c4_over_c2 < Fraction(1, 2)
    series_bound = Fraction(1, 1) / (1 - Fraction(1, 4)) ** 2 - Fraction(1, 3)
    assert series_bound == Fraction(13, 9)
    assert Fraction(1, 2) - Fraction(1, 4) * series_bound == Fraction(5, 36)
    for g in [Fraction(1, 10), Fraction(1, 2), Fraction(9, 10), Fraction(1), Fraction(5, 2)]:
        c = [Fraction(1)]
        for j in range(1, 30):
            c.append(c[-1] * (g + j - 1) / j)
        for m in range(1, 15):
            assert c[2 * m - 1] / c[2 * m] == Fraction(2 * m) / (g + 2 * m - 1)
            if g < 1 and m < 14:
                assert c[2 * m + 2] < c[2 * m]
    for n1 in range(1, 12):
        for n2 in range(n1 + 1, 13):
            for k1 in range(n2, 15):
                for k2 in range(k1 + 1, 16):
                    det = math.comb(k1 - 1, n1 - 1) * math.comb(k2 - 1, n2 - 1) - math.comb(k1 - 1, n2 - 1) * math.comb(k2 - 1, n1 - 1)
                    assert det > 0
    print("  PASSED (margin = 5/36).")

    print("=== 2. 50-DIGIT CHECK OF Q_gamma'(u) AND S_gamma(k) ===")
    for g_str in ["0.0001", "0.01", "0.1", "0.2837755261699678", "0.5", "0.9", "1.0", "1.5", "2.0", "5.0"]:
        g = Decimal(g_str)
        for u_str in ["0.001", "0.01", "0.05", "0.1", "0.2", "0.3", "0.4", "0.5"]:
            dq = dQ_dec(g, Decimal(u_str))
            if g < 1:
                assert dq > Decimal(5) / Decimal(36)
            else:
                assert dq >= Decimal("0.5") - Decimal("1e-35")
        prev_S = S_dec(g, Decimal(1))
        for k in range(2, 51):
            cur_S = S_dec(g, Decimal(k))
            assert cur_S < prev_S
            prev_S = cur_S
    print("  PASSED.")

    print("=== 3. WEIGHTED-AVERAGE IDENTITY, MELLIN-LAPLACE INTEGRAL, & d-MONOTONICITY ===")
    for n in [1, 2, 3]:
        for g_str in ["0.1", "0.2837755261699678", "0.5", "1.0", "2.0"]:
            g = Decimal(g_str)
            prev_r = Decimal(-1)
            for d_str in ["0.1", "0.25", "0.5", "0.75", "0.9", "1.0"]:
                d = Decimal(d_str)
                r_dir, r_wt, _ = R_series_dec(g, n, d, eps_tol=Decimal("1e-30"))
                assert abs(r_dir - r_wt) < Decimal("1e-28")
                assert r_dir > prev_r
                assert abs(float(r_dir) - R_integral_float(float(g), n, float(d), N=800)) < 1e-10
                prev_r = r_dir
    print("  PASSED.")

    print("=== 4. SMALL-d LIMIT max(0, 1 - g/n) & FINITE BIAS CEILING ===")
    for n in [1, 2]:
        for g in [0.1, 0.2837755261699678, 0.5, 1.0, 1.5, 2.5]:
            assert R_integral_float(g, n, 1e-6, N=800) > max(0.0, 1.0 - g / n)
    for g_str, expected in [("0.1", "0.47217335"), ("0.5", "1.49464039"), ("0.9", "4.10559021")]:
        gmax = phi_inv_dec(Decimal(1) - Decimal(g_str))
        assert f"{gmax:.8f}" == expected
    print("  PASSED.")

    print("=== 5. +/-1e-10 SERIES CERTIFICATION OF THINNED THRESHOLDS gamma_i(d) ===")
    d_vals = [Decimal("0.1"), Decimal("0.25"), Decimal("0.5"), Decimal("0.75"), Decimal("0.9"), Decimal("1.0")]
    table = {}
    for d in d_vals:
        row = []
        for i in range(5):
            n = i + 1
            lo, hi = 1e-6, 0.5
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if R_integral_float(mid, n, float(d), N=600) > 1.0:
                    lo = mid
                else:
                    hi = mid
            root = Decimal(f"{0.5 * (lo + hi):.12f}")
            eps = Decimal("1e-10")
            r_lo, _, _ = R_series_dec(root - eps, n, d, eps_tol=Decimal("1e-16"))
            r_hi, _, _ = R_series_dec(root + eps, n, d, eps_tol=Decimal("1e-16"))
            assert r_lo > Decimal(1) > r_hi
            row.append(root)
        for i in range(4):
            assert row[i + 1] < row[i]
        table[d] = row
    for i in range(5):
        for j in range(len(d_vals) - 1):
            assert table[d_vals[j]][i] < table[d_vals[j + 1]][i]
    assert abs(table[Decimal("1.0")][0] - Decimal("0.283775526170")) < Decimal("1e-9")
    print("  PASSED.")

    print("=== 6. UNIMODALITY & DSD CHECK UNDER THINNING ===")
    for d in [Decimal("0.25"), Decimal("0.5"), Decimal("0.9")]:
        g_dsd = table[d][0] + Decimal("0.01")
        for n in range(1, 15):
            assert R_integral_float(float(g_dsd), n, float(d), N=500) < 1.0
        for i in range(4):
            g_mid = (table[d][i] + table[d][i + 1]) / 2
            for n in range(1, i + 2):
                assert R_integral_float(float(g_mid), n, float(d), N=500) > 1.0
            for n in range(i + 2, 15):
                assert R_integral_float(float(g_mid), n, float(d), N=500) < 1.0
    print("  PASSED. ALL CHECKS SUCCEEDED.")


if __name__ == "__main__":
    main()
```
