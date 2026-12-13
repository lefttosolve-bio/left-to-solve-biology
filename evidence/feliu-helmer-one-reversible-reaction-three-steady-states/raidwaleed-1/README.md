# feliu-helmer-one-reversible-reaction-three-steady-states: Complete Proof of Feliu–Helmer Conjecture 4.1 (Exact Maximum = 3)

Problem: https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states

## Result

We prove **Feliu–Helmer Conjecture 4.1** (Feliu & Helmer 2018, arXiv:1807.02991) in **full generality** for every dimension $n \ge 1$, all nonnegative integer vectors $a, b \in \mathbb{Z}_{\ge 0}^n$ with $a_i \ne b_i$, and all positive rate constants $\ell_1, \ell_2, c_i, \kappa_i > 0$: the fully open mass-action network (30) has **at most 3 positive steady states (even counting multiplicity)**, and this bound is sharp (`claim.json`: `{"interval": ["3", "3"]}`).

## Complete Elementary Proof of the Universal Upper Bound ($\le 3$)

At any positive steady state $x \in \mathbb{R}_{>0}^n$, set the net reaction flux $y := \ell_1 x^a - \ell_2 x^b \in \mathbb{R}$. Then $x_i = (\kappa_i + (b_i - a_i)y)/c_i$ is uniquely determined by $y$. Partition $\{1,\dots,n\} = I_+ \sqcup I_-$ where $I_+ = \{i : b_i > a_i\}$ and $I_- = \{j : a_j > b_j\}$, and define $d_i := |b_i - a_i| \in \mathbb{Z}_{\ge 1}$ and $r_i := \kappa_i / d_i > 0$. Positivity $x \in \mathbb{R}_{>0}^n$ is equivalent to $y \in \Omega := (-\min_{I_+} r_i, \min_{I_-} r_j)$, where the system reduces to the single scalar equation
$$g_1(y) - g_2(y) = y, \qquad g_1(y) = L_1 \prod_{I_+}(r_i+y)^{a_i}\prod_{I_-}(r_j-y)^{a_j}, \quad g_2(y) = L_2 \prod_{I_+}(r_i+y)^{b_i}\prod_{I_-}(r_j-y)^{b_j},$$
with $L_1, L_2 > 0$.

1. **Reduction to $J = (0, y_0)$:** Let $u(y) := \ln(g_1(y)/g_2(y))$. Then $-u'(y) = g(y) := \sum_{I_+} d_i/(r_i+y) + \sum_{I_-} d_j/(r_j-y) > 0$, so $u$ is strictly decreasing on $\Omega$ with $\lim_{y \to \sup \Omega} u(y) = -\infty$. If $u(0) = 0$, then $g_1(y) - g_2(y)$ has the opposite sign of $y$ for $y \ne 0$, leaving $y = 0$ as the unique root. If $u(0) < 0$, replacing $(y, a, b, \ell_1, \ell_2) \mapsto (-y, b, a, \ell_2, \ell_1)$ yields $u(0) > 0$. Thus assume $u(0) > 0$, and let $y_0 \in \Omega \cap (0, \infty)$ be the unique zero of $u$. For $y \le 0$, $g_1 - g_2 > 0 \ge y$; for $y \ge y_0$, $g_1 - g_2 \le 0 < y$. Hence every root lies in $J := (0, y_0)$, where $u(y) > 0$.

2. **Logarithmic derivative:** On $J$, $g_1(y) - g_2(y) = y \iff \ln H(y) = 0$ where $H(y) := (g_1(y) - g_2(y))/y = \frac{g_1(y)}{y}(1 - e^{-u(y)}) > 0$. Differentiating gives
   $$\phi(y) := y \frac{d}{dy}\ln H(y) = \phi_1(y) - F(y),$$
   $$\phi_1(y) := -1 + \sum_{I_+}\frac{a_i y}{r_i+y} - \sum_{I_-}\frac{a_j y}{r_j-y}, \qquad F(y) := \frac{y g(y)}{e^{u(y)} - 1}.$$
   Clearly $\phi_1''(y) = -\sum_{I_+} 2 a_i r_i (r_i+y)^{-3} - \sum_{I_-} 2 a_j r_j (r_j-y)^{-3} \le 0$ on $J$.

3. **Strict convexity of $F(y)$ via absolute monotonicity:** Let $E := e^{u(y)} - 1 > 0$ and $R(y) := e^{-u(y)} = (L_2/L_1)\prod_{I_+}(r_i+y)^{d_i}\prod_{I_-}(r_j-y)^{-d_j}$. Direct differentiation yields the exact identity (symbolically certified in `run.py`):
   $$E^3 F''(y) = C_2 E^2 + C_1 E + C_0,$$
   with $C_0 = 2 y g^3 > 0$, $C_1 = 2 g^2 + 3 y g (g' + g^2)$, and $C_2 = 2(g' + g^2) + y(g'' + 3 g g' + g^3)$, where
   $$\frac{R'}{R} = g, \qquad \frac{R''}{R} = g' + g^2, \qquad \frac{R'''}{R} = g'' + 3 g g' + g^3.$$
   Because every $d_i, d_j \in \mathbb{Z}_{\ge 1}$, every factor $(r_i + y)^{d_i}$ has all derivatives $\ge 0$ on $J$ (vanishing above order $d_i$), and every factor $(r_j - y)^{-d_j}$ has all derivatives $> 0$ on $J$. By the general Leibniz product rule, $R^{(k)}(y) \ge 0$ for every $k \ge 0$ ($R$ is absolutely monotone on $J$). Hence $g' + g^2 = R''/R \ge 0$ and $g'' + 3gg' + g^3 = R'''/R \ge 0$, giving $C_1 > 0$, $C_2 \ge 0$, and $F''(y) \ge C_0 / E^3 > 0$ strictly on $J$.

4. **Conclusion:** Thus $\phi''(y) = \phi_1''(y) - F''(y) < 0$ strictly on $J$. Hence $\phi$ has at most 2 roots (counting multiplicity) on $J$, so by Rolle's theorem $\ln H$ (and hence network (30)) has **at most 3 positive steady states** for all $n, a, b$ and all positive rate constants.

## What `run.py` Certifies (Zero Floating-Point Arithmetic)
1. Symbolically verifies the master curvature identity $E^3 F''(y) = C_2 E^2 + C_1 E + C_0$ and the logarithmic derivative identities $R''/R = g' + g^2$ and $R'''/R = g'' + 3gg' + g^3$ in exact multivariate integer polynomial arithmetic over $\mathbb{Z}[y, E, g, g', g'']$, plus verifies the integrality conditions across all 12,100 $n = 2$ exponent pairs with $0 \le a_i, b_i \le 10, a_i \ne b_i$.
2. Certifies the sharp lower bound $\ge 3$ using the explicit $n = 2$ witness $a = (2, 0), b = (3, 1), c = (1, 1), \kappa = (1/10, 10), \ell_1 = 2, \ell_2 = 1/30$ via exact primitive Sturm root isolation (3 roots in $(-1/10, \infty)$) and 80-digit directed-rounding `Decimal` interval checks of positivity, zero ODE residuals, and strictly nonzero $2 \times 2$ Jacobian determinant at all 3 steady states.

## Runtime & Resources
Runs deterministically in < 0.1 seconds under Python 3.12 stdlib only, peak memory < 20 MB.
