# Certified Global Attractivity Threshold for the Decreasing-Feedback Mackey–Glass DDE (`n = 20, p = 2`)

## Result

For the normalized decreasing-feedback Mackey–Glass equation
$$x'(t) = -x(t) + f(x(t - \tau)), \qquad f(x) = \frac{2}{1 + x^{20}}, \qquad x \ge 0,$$
with unique positive equilibrium $K = 1$ ($f'(1) = -10$) and local asymptotic stability threshold
$$\tau_0 = \frac{\arccos(-1/10)}{\sqrt{99}} \in [0.167938175462,\, 0.167938175463],$$
let $\tau_{\mathrm{glob}} := \sup\{\tau > 0 : K = 1 \text{ attracts all non-negative solutions for every delay in } (0, \tau]\}$.

We certify the exact rational enclosure
$$\tau_{\mathrm{glob}} \in [0.16748928,\; 0.16793818],$$
proving that **$K = 1$ is globally attracting for every $\tau \in (0,\, 0.16748928]$** and linearly unstable for every $\tau \ge 0.16793818 > \tau_0$.

### Comparison with Published Criteria

| Criterion | Certified global attractivity range | Share of $\tau_0$ | Share of gap $[\tau_1, \tau_0)$ closed |
|---|---:|---:|---:|
| Liz–Röst (2010), Cor. 7(a) | $\tau \le \ln(10/9) \approx 0.105361$ | $62.74\%$ | — |
| Liz–Tkachenko–Trofimchuk (2003), Cor. 2.3 | $\tau < \tau_1 = -\ln(10\ln\tfrac{110}{101}) \approx 0.158294$ | $94.26\%$ | $0.00\%$ |
| Yorke $3/2$-type limit (small-$\delta$ ceiling of 1999–2005 1D-map criteria) | $\sim \frac{3/2}{\pi/2}\tau_0 \approx 0.160370$ | $95.49\%$ | $21.5\%$ |
| **This certificate (`run.py`)** | **$\tau \le 0.16748928$** | **$99.733\%$** | **$95.34\%$** |
| Local stability threshold $\tau_0$ | $\tau < 0.16793818$ | $100.00\%$ | $100.00\%$ |

As a companion diagnostic requested in the problem notes, `run.py` also certifies that the Hopf bifurcation at $\tau_0$ is **strictly supercritical**, with exact harmonic-balance bifurcation parameter
$$\mu = \frac{d\tau}{d\varepsilon^2}\Big|_{\tau=\tau_0} \in [17.960384,\, 17.960385] > 0$$
(no small-amplitude unstable periodic orbits bifurcate below $\tau_0$).

---

## Self-Contained Mathematical Proof

The proof requires **no** Poincaré–Bendixson, SOPS, or negative-Schwarzian machinery; it uses only elementary real analysis, Plancherel's theorem, and a one-shift Zames–Falb multiplier certified in exact 80-bit integer interval arithmetic.

### 1. Reduction to Full Bounded Solutions

Let $x: [-\tau, \infty) \to [0, \infty)$ be any continuous solution with $x(\theta) \ge 0$ on $[-\tau, 0]$. Since $0 < f(y) \le 2$ for all $y \ge 0$, variation of constants
$$x(t) = x(0) e^{-t} + \int_0^t e^{-(t-s)} f(x(s-\tau))\,ds$$
gives $x(t) > 0$ for $t > 0$, $\limsup_{t\to\infty} x(t) \le 2$, and then (since $f$ is decreasing) $\liminf_{t\to\infty} x(t) \ge f(2) = \frac{2}{1 + 2^{20}} > 0$. Moreover $|x'(t)| \le |x(t)| + 2$ is uniformly bounded. By Arzelà–Ascoli and a diagonal argument, every element of the $\omega$-limit set extends to a $C^1$ full bounded solution $x^*: \mathbb{R} \to [f(2), 2]$ of $x^{*\prime}(t) + x^*(t) = f(x^*(t-\tau))$. Hence showing $x^* \equiv 1$ for every full bounded solution in $[f(2), 2]$ proves $\lim_{t\to\infty} x(t) = 1$ for all non-negative initial data.

### 2. Exact Global Slope Bound

Set $u(t) := x^*(t) - 1 \in [f(2)-1, 1]$, $\phi(u) := 1 - f(1+u) = 1 - \frac{2}{1+(1+u)^{20}}$, and $v(t) := \phi(u(t))$. Then
$$u'(t) + u(t) = -v(t - \tau) \quad \forall t \in \mathbb{R}, \qquad u(t) = -\int_{-\infty}^t e^{-(t-s)} v(s-\tau)\,ds = -(k * v)(t),$$
where $k(r) := \mathbf{1}_{[\tau,\infty)}(r) e^{-(r-\tau)} \in L^1(\mathbb{R})$ has Fourier transform $\widehat{k}(\omega) = G(i\omega) := \frac{e^{-i\omega\tau}}{1 + i\omega}$.

For $x = 1 + u > 0$, $\phi'(u) = -f'(x) = \frac{40 x^{19}}{(1+x^{20})^2} > 0$, and
$$\frac{d}{dx}\phi'(x - 1) = 40 x^{18}\frac{19 - 21 x^{20}}{(1 + x^{20})^3},$$
so $\phi'(u)$ attains its unique global maximum on $(-1, \infty)$ at $x_* = (19/21)^{1/20}$ with exact value
$$S_* = \frac{19^{19/20}\cdot 21^{21/20}}{40} \approx 10.025041729261.$$
In `run.py`, the strict rational bound $S_* < S := \frac{1002504173}{100000000}$ is verified directly in exact integer arithmetic via $19^{19}\cdot 21^{21}\cdot 100000000^{20} < 40^{20}\cdot 1002504173^{20}$.

### 3. One-Shift Zames–Falb Inequality and Plancherel Contradiction

Define $\psi(u) := u - \frac{1}{S}\phi(u)$ and $H(u) := \int_0^u \phi(s)\psi'(s)\,ds$. Because $0 < \phi'(u) \le S$ on $(-1, \infty)$, both $\phi$ and $\psi$ are strictly/weakly increasing with $\phi(0) = \psi(0) = 0$.

**Lemma (Pointwise Monotone Shift Inequality).** For all $a, b > -1$,
$$\phi(a)\big(\psi(a) - \psi(b)\big) - \big(H(a) - H(b)\big) = \int_b^a \big(\phi(a) - \phi(s)\big)\psi'(s)\,ds \ge 0.$$
Indeed, the integrand is $\ge 0$ on $[b, a]$ if $a \ge b$, and reversing limits gives $\int_a^b (\phi(s) - \phi(a))\psi'(s)\,ds \ge 0$ if $a < b$.

Consequently, for any $w_1 \in [0, 1)$ and $h \ge 0$, using $\phi(u)\psi(u) \ge 0$:
$$v(t)\big(\psi(u(t)) - w_1 \psi(u(t-h))\big) \ge w_1\big(H(u(t)) - H(u(t-h))\big) \qquad \forall t \in \mathbb{R}.$$

**Theorem (Frequency-Domain Global Attractivity).** Suppose for a given $\tau > 0$ there exist $w_1 \in [0, 1)$, $h \ge 0$, and $\varepsilon > 0$ such that
$$P(\omega; \tau) := \operatorname{Re}\!\left[\big(1 - w_1 e^{-i\omega h}\big)\left(\frac{e^{-i\omega\tau}}{1 + i\omega} + \frac{1}{S}\right)\right] \ge \varepsilon \qquad \forall \omega \ge 0.$$
Then $u \equiv 0$ (hence $x^* \equiv 1$).

*Proof.* Note $P(-\omega; \tau) = P(\omega; \tau)$, so $P(\omega; \tau) \ge \varepsilon$ for all $\omega \in \mathbb{R}$.
1. **First pass ($v \in L^2(\mathbb{R})$):** For $T > 1$, let $v_T = \mathbf{1}_{[-T,T]} v \in L^2(\mathbb{R})$, $u_T = -k * v_T \in L^2(\mathbb{R})$, and $q_T = (u_T - \frac{1}{S} v_T) - w_1 S_h(u_T - \frac{1}{S} v_T) \in L^2(\mathbb{R})$, where $(S_h g)(t) = g(t-h)$. For $t \in [-T, T]$, $v_T(s-\tau) = v(s-\tau)$ for all $s \in [-T+\tau, t]$, so $|u(t) - u_T(t)| \le \|v\|_\infty e^{-(t + T - \tau)}$. Thus the difference between $I_T := \int_{\mathbb{R}} v_T q_T\,dt$ and $J_T := \int_{-T}^T v(t)[\psi(u(t)) - w_1 \psi(u(t-h))]\,dt$ is bounded by a constant $C$ independent of $T$. By the Lemma, $J_T \ge w_1(\int_{T-h}^T H(u) - \int_{-T-h}^{-T} H(u)) \ge -C'$ independent of $T$. Meanwhile $\widehat{q_T}(\omega) = -(1 - w_1 e^{-i\omega h})(G(i\omega) + 1/S)\widehat{v_T}(\omega)$, so Plancherel's theorem gives
   $$-(C + C') \le I_T = -\frac{1}{2\pi}\int_{-\infty}^\infty |\widehat{v_T}(\omega)|^2 P(\omega; \tau)\,d\omega \le -\varepsilon \int_{-T}^T v(t)^2\,dt.$$
   Letting $T \to \infty$ yields $v \in L^2(\mathbb{R})$.
2. **Decay and second pass ($v \equiv 0$):** Since $|v'(t)| = |\phi'(u(t)) u'(t)| \le 2S$ is uniformly bounded and $v \in L^2(\mathbb{R})$, we have $\lim_{|t|\to\infty} v(t) = 0$, hence $\lim_{|t|\to\infty} u(t) = 0$ (as $\phi$ is strictly increasing with $\phi(0) = 0$) and $\lim_{|t|\to\infty} H(u(t)) = 0$. Since $v \in L^2(\mathbb{R})$ and $k \in L^1(\mathbb{R})$, Young's inequality gives $u = -k * v \in L^2(\mathbb{R})$ and $q := (u - \frac{1}{S}v) - w_1 S_h(u - \frac{1}{S}v) \in L^2(\mathbb{R})$. Applying the Lemma on $[-T, T]$ and letting $T \to \infty$ gives $\int_{\mathbb{R}} v q\,dt \ge 0$, while Plancherel gives $\int_{\mathbb{R}} v q\,dt = -\frac{1}{2\pi}\int_{\mathbb{R}} |\widehat{v}(\omega)|^2 P(\omega; \tau)\,d\omega \le -\varepsilon \|v\|_{L^2(\mathbb{R})}^2$. Therefore $\|v\|_{L^2(\mathbb{R})} = 0$, so $v \equiv 0$, $u \equiv 0$, and $x^* \equiv 1$. $\square$

### 4. Exact High-Frequency Tail Bound

Writing $t = 1 - \cos(\omega h) \in [0, 2]$, we have $1 - w_1\cos(\omega h) = (1 - w_1) + w_1 t$ and $|1 - w_1 e^{-i\omega h}|^2 = (1 - w_1)^2 + 2 w_1 t$. The exact algebraic identity
$$\big((1 - w_1) + w_1 t\big)^2 - (1 - w_1^2)\big((1 - w_1)^2 + 2 w_1 t\big) = w_1^2\big(t - (1 - w_1)\big)^2 \ge 0$$
implies $|1 - w_1 e^{-i\omega h}| \le \frac{(1 - w_1) + w_1 t}{\sqrt{1 - w_1^2}}$. Therefore, for every $\omega \ge W_{\mathrm{tail}}$ with $(1 - w_1^2)(1 + W_{\mathrm{tail}}^2) > S^2$ and every $\tau \in \mathbb{R}$,
$$P(\omega; \tau) \ge (1 - w_1)\left(\frac{1}{S} - \frac{1}{\sqrt{(1 - w_1^2)(1 + W_{\mathrm{tail}}^2)}}\right) > 0.$$

### 5. Exact Integer Interval Arithmetic Verification

`run.py` uses **only the Python standard library** (`fractions`, `json`, `math.isqrt`, `sys`, `time`) with an exact 80-bit outward-rounded fixed-point integer interval kernel (`SCALE = 2^80`):
- $\pi$ is enclosed via Machin's formula with alternating-series remainder bounds;
- $\cos$ and $\sin$ are enclosed via certified range reduction, 40th/41st-degree Taylor polynomials in 104-bit guard precision with Lagrange remainders, and 2nd-order Taylor interval expansion;
- Five contiguous exact rational regimes cover $\tau \in (0,\, 0.16748928]$:
  1. $[0,\, 0.130]$: $w_1 = 0$, $h = 0$, $W_{\mathrm{tail}} = 10$;
  2. $[0.130,\, 0.155]$: $w_1 = 7/10$, $h = 1/5$, $W_{\mathrm{tail}} = 15$;
  3. $[0.155,\, 0.163]$: $w_1 = 9/10$, $h = 21/100$, $W_{\mathrm{tail}} = 23$;
  4. $[0.163,\, 0.1665]$: $w_1 = 24/25$, $h = 53/250$, $W_{\mathrm{tail}} = 36$;
  5. $[0.1665,\, 0.16748928]$: $w_1 = 247/250$, $h = 53/250$, $W_{\mathrm{tail}} = 65$.
- On each $[0, W_{\mathrm{tail}}] \times [\tau_{\mathrm{lo}}, \tau_{\mathrm{hi}}]$, exhaustive branch-and-bound verifies $P(\omega; \tau) > 0$ on every box in under $0.5\text{ s}$.
- Finally, `run.py` certifies $\sqrt{99} \cdot 0.16793818 \in (\pi/2, \pi)$ with $\cos(\sqrt{99} \cdot 0.16793818) < -1/10$, proving $\tau_0 < 0.16793818$, and certifies $\mu = d\tau/d\varepsilon^2 \in [17.9603, 17.9605] > 0$ at $\tau_0$.

## How to Run

```bash
python3 -I run.py
```
