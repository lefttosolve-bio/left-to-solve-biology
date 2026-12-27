# Certified Bounds for Kauffman's NK Model ($K=1$)

## 1. Main Target: Gaussian $K=1$ Growth Constant ($\lambda_2^{\text{AN}}$)
The transfer operator on $L^2(\mathbb{R}, \varphi(x)\,dx)$ is
$$(Tg)(x) = \int_{-\infty}^{\infty} \Phi\!\left(\frac{x+y}{\sqrt{2}}\right) g(y)\varphi(y)\,dy.$$
Because the kernel $\Phi((x+y)/\sqrt{2})$ is symmetric and bounded in $[0,1]$, $T$ is a self-adjoint Hilbert–Schmidt operator with
$$\|T\|_{\text{HS}}^2 = \mathbb{E}[\Phi(Z)^2] = \frac{1}{3}, \quad Z \sim \mathcal{N}(0,1).$$

### Truncation and Tail Bound
Let $T_L$ be the restriction of $T$ to $[-L, L]$ with $L = 7.7$. By positivity of the kernel, $\lambda_1(T_L) \le \lambda_1(T)$. By Weyl's inequality for self-adjoint operators,
$$\lambda_1(T) \le \lambda_1(T_L) + \|T - T_L\|_{\text{HS}}, \qquad \|T - T_L\|_{\text{HS}} \le \sqrt{2\,\operatorname{erfc}(L/\sqrt{2})} < 1.38 \times 10^{-7}.$$

### Spectral Enclosure via Temple's Inequality
We construct a positive Nyström-interpolated test function $h(x) = \sum_{j=1}^{28} c_j \Phi((x+x_j)/\sqrt{2})$ and evaluate the Rayleigh quotient $\mu = \langle h, T_L h\rangle_\varphi / \|h\|_\varphi^2$ and residual $r^2 = \|T_L h - \mu h\|_\varphi^2 / \|h\|_\varphi^2$ using composite Simpson quadrature ($N_q = 1200$ panels) in `mpmath.iv` interval arithmetic. Every quadrature remainder is bounded rigorously using the 15-term multinomial Leibniz rule on $|\Phi^{(k)}|$ and $|\varphi^{(k)}|$. Since $\lambda_1(T_L)^2 + \lambda_2(T_L)^2 \le \|T\|_{\text{HS}}^2 = 1/3$, we have $\lambda_2(T_L) \le \sqrt{1/3 - \mu^2} < \mu$, so Temple's inequality yields
$$\mu \le \lambda_1(T_L) \le \mu + \frac{r^2}{\mu - \sqrt{1/3 - \mu^2}}.$$
Combining both bounds gives an enclosing interval of width $< 7 \times 10^{-7} < 10^{-6}$, lying inside `["0.5707590", "0.5707598"]`.

## 2. Warm-up: Uniform $K=1$ Growth Constant ($\lambda_1$)
For the uniform $K=1$ operator $(Tg)(x) = \int_0^1 F_2(x+y)g(y)\,dy$, `run.py` also computes a degree-20 polynomial $h(x) > 0$ with exact `fractions.Fraction` coefficients and certifies $h(x) > 0$, $(Th)(x) - \ell h(x) > 0$, and $u h(x) - (Th)(x) > 0$ on $[0,1]$ via exact rational Bernstein-basis positivity, giving $\lambda_1 \in [0.57166775290498935357, 0.57166775290498935358]$ (width $10^{-20}$).
