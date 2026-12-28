# Certified Global Attractivity Bound for Mackey–Glass ($n=20, p=2$)

## Result

We prove that the positive equilibrium $K = 1$ of the decreasing-feedback Mackey–Glass delay differential equation
$$x'(t) = -x(t) + \frac{2}{1 + x(t - \tau)^{20}}, \qquad x \ge 0$$
is a **global attractor of all non-negative solutions for every $\tau \in (0,\, 41/250] = (0,\, 0.164]$**.

Combined with the exact local asymptotic stability boundary $\tau_0 = \arccos(-1/10)/\sqrt{99} \approx 0.16793818 < 167939/1000000$, this certifies that the maximal global-attractivity threshold $\tau^\ast$ satisfies
$$\tau^\ast \in \left[\frac{41}{250},\ \frac{167939}{1000000}\right] = [0.164,\ 0.167939].$$

This improves the published Liz–Tkachenko–Trofimchuk (2003, Corollary 2.3) baseline $\tau_1 = -\ln(10\ln(110/101)) \approx 0.158294$ by $+0.005706$, closing **$59.2\%$** of the open gap $[\tau_1, \tau_0)$.

## Mathematical Proof Structure (Zero Discretization Error)

Shift $u(t) = x(t) - 1$, giving
$$u'(t) + u(t) + g(u(t - \tau)) = 0, \qquad g(y) := 1 - \frac{2}{1 + (1+y)^{20}} = \frac{(1+y)^{20} - 1}{(1+y)^{20} + 1}.$$

1. **Eventual bounds and non-oscillatory solutions:** For any non-negative initial history, $x'(t) + x(t) = f(x(t-\tau)) \in (0, 2]$ for $t \ge 0$, so $x(t) > 0$ for all $t > 0$ and eventually $x(t) \in (0, 2)$, i.e. $|u(t)| < 1$. Since $y g(y) > 0$ for $y \neq 0$, any eventually non-oscillatory solution satisfies $u'(t) \le -u(t) \le 0$ (if $u \ge 0$) or $u'(t) \ge -u(t) \ge 0$ (if $u \le 0$), hence $\lim_{t\to\infty} u(t) = 0$.

2. **Initial amplitude bound for oscillatory solutions ($R \le 1 - e^{-\tau} < \tau$) and small-$\tau$ closure $\tau \in (0, 9/100]$:** Let $R := \limsup_{t\to\infty} |u(t)| \le 1$. If $u$ is oscillatory and $R > 0$, take local extrema $t_k \to \infty$ with $|u(t_k)| \to R$ and $u'(t_k) = 0$. Then $u(t_k) = -g(u(t_k - \tau))$ has opposite sign to $u(t_k - \tau)$, so by IVT there exists $t_{k,0} \in (t_k - \tau, t_k)$ with $u(t_{k,0}) = 0$. Integrating $(e^s u(s))' = -e^s g(u(s-\tau))$ on $[t_{k,0}, t_k]$ yields
   $$|u(t_k)| \le (1 - e^{-\tau}) \sup_{s \in [t_k - 2\tau,\, t_k - \tau]} |g(u(s))| < \tau \sup |g(u(s))|.$$
   Since $|g(y)| < 1$ on $(-1, 1]$, passing $k \to \infty$ gives $R \le 1 - e^{-\tau} < \tau$. Moreover, writing
   $$\frac{g(y)}{y} = \frac{\sum_{k=0}^{19} (1+y)^k}{1 + (1+y)^{20}}$$
   (ratio of two strictly increasing positive functions of $x = 1+y \ge 0$), `run.py` encloses $g(y)/y \in [0.955948, 10.500835]$ on $[-1, 1]$ using 400 uniform subintervals. Hence for every $\tau \in (0, 9/100]$, $R \le 0.09 \times 10.500835 R = 0.945075 R$, forcing $R = 0$.

3. **Continuous-time piecewise-linear integration-by-parts multiplier for $\tau \in [9/100, 41/250]$:**
   We partition $[9/100, 41/250]$ into 7 contiguous rational subintervals $[\tau_{\text{lo}}, \tau_{\text{hi}}]$. For any $t_1$ sufficiently large, set $v(s) = u(t_1 + \tau s)$ on $[-K, 0]$, so $v'(s) + \tau v(s) + \tau g(v(s-1)) = 0$ on $[-(K-1), 0]$. For any continuous piecewise-linear test function $\psi : [-(K-1), 0] \to \mathbb{R}$ on the uniform grid $s_m = -(K-1) + m/N$ with $\psi(-(K-1)) = 0$ and $\psi(0) = 1$, exact integration by parts and the shift $s \mapsto s + 1$ give the exact identity
   $$u(t_1) = v(0) = \int_{-K}^0 \big[p(s;\tau)\, v(s) + q(s;\tau)\, g(v(s))\big]\, ds,$$
   where $p(s;\tau) = (\psi'(s) - \tau\psi(s))\mathbf{1}_{[-(K-1),0]}(s)$ and $q(s;\tau) = -\tau\psi(s+1)\mathbf{1}_{[-K,-1]}(s)$.
   Defining the convex functional $\Phi_r(p,q) := \max_{y \in [-r, r]} |p y + q g(y)|$:
   - On each grid cell $I_j = [-K + j/N, -K + (j+1)/N]$, $(p, q)$ is affine in both $s$ and $\tau$. By convexity of $\Phi_r$ in $(p, q)$ (trapezoid inequality in $s$ and endpoint maximum in $\tau$),
     $$R \le r \implies R \le \frac{1}{2N} \sum_{j=0}^{KN-1} \sum_{e \in \{0,1\}} \max_{\tau \in \{\tau_{\text{lo}}, \tau_{\text{hi}}\}} \Phi_r\big(p(s_{j,e};\tau),\, q(s_{j,e};\tau)\big).$$
   - **Nonlinear amplitude reduction:** Starting from $r_0 = \tau_{\text{hi}} > 1 - e^{-\tau_{\text{hi}}}$, `run.py` iterates a finite chain $r_0 > r_1 > \dots > r_L \le r_{\text{sec}}$. At each step, $[-r_k, r_k]$ is partitioned into $M_y = 32$ uniform subintervals of width $h = 2 r_k / 32$, and on each subinterval $[y_i, y_{i+1}]$ we bound $\max_{y \in [y_i, y_{i+1}]} |p y + q g(y)| \le \max(|p y_i + q g(y_i)|, |p y_{i+1} + q g(y_{i+1})|) + |q| \frac{h^2}{8} \max_{[y_i, y_{i+1}]} |g''(y)|$ using the exact monotone upper bound $|g''(y)| = 40 x^{18} |19 - 21 x^{20}| / (1 + x^{20})^3$.
   - **Small-amplitude sector contraction:** On $(0, r_{\text{sec}}]$, `run.py` encloses $g(y)/y \in [a_{\min}, a_{\max}]$ via 64 uniform subintervals of $[-r_{\text{sec}}, r_{\text{sec}}]$ and certifies $\Phi_R(p, q) \le R \max(|p + a_{\min} q|, |p + a_{\max} q|)$ yields $R \le \rho_{\text{sec}} R$ with $\rho_{\text{sec}} < 1$, forcing $R = 0$.

4. **Comparison bounds:** Using Leibniz alternating Taylor series in directed-rounding 40-digit `Decimal` interval arithmetic (with outward-adjusted `IV.sqrt`), `run.py` certifies $e^{-41/250} < 10\ln(110/101)$ (so $41/250 > \tau_1$) and $\cos(\sqrt{99}\cdot 41/250) > -1/10 > \cos(\sqrt{99}\cdot 167939/1000000)$ (so $41/250 < \tau_0 < 167939/1000000$).

## Implementation & Reproducibility

- Pure Python 3.12 stdlib only (`base64`, `decimal`, `fractions`, `json`, `math`, `time`, `zlib`); zero external libraries and zero floating-point arithmetic in any bound.
- Runtime: ~4 seconds on 1 CPU core.
- Run: `python3 run.py`
