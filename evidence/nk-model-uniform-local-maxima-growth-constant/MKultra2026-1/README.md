# Certified Enclosure for the Gaussian K=1 NK Local-Maxima Growth Constant

We certify the exponential growth constant $\lambda_1^{\text{Gaussian}}$ for the expected number of local maxima $(2\lambda_1^{\text{Gaussian}})^{N+o(N)}$ in the $K=1$ adjacent-neighborhood NK fitness landscape with i.i.d. standard normal fitness contributions:
$$\lambda_1^{\text{Gaussian}} \in \left[\frac{285379594237}{500000000000},\ \frac{142689797119}{250000000000}\right] = [0.570759188474,\ 0.570759188476],$$
of width $2 \times 10^{-12} \le 10^{-6}$, confirming and rigorously enclosing the numerical estimate $\approx 0.5707$ reported by Hwang, Schmiegelt, Ferretti, and Krug (arXiv:1708.06556).

## Method and Error Analysis

1. **Symmetric Transfer Operator:** Following Durrett and Limic (*Ann. Probab.* 2003, Eq. 1.4 & 2.6) and Hwang et al. (2018, Eq. 43–44 with $w=1/2$), $\lambda_1^{\text{Gaussian}}$ is the largest eigenvalue of the symmetric positive Hilbert–Schmidt operator $\overline{T}$ on $L^2(\mathbb{R}, dx)$ with kernel
   $$\overline{p}(x, y) = \frac{1}{\sqrt{2\pi}} e^{-(x^2 + y^2)/4} \, \Phi\!\left(\frac{x + y}{\sqrt{2}}\right), \qquad \Phi(z) = \frac{1}{2}\left(1 + \operatorname{erf}\!\left(\frac{z}{\sqrt{2}}\right)\right).$$
2. **Domain Truncation ($[-M, M]$ with $M = 11$):** Restricting $\overline{T}$ to $\overline{T}_M$ on $L^2([-M, M])$, the remainder $\overline{E}_M = \overline{T} - \overline{T}_M$ is supported on $\mathbb{R}^2 \setminus [-M, M]^2$ and satisfies
   $$\|\overline{E}_M\|_{\text{op}} \le \|\overline{E}_M\|_{\text{HS}} \le \sqrt{2 \operatorname{erfc}(M / \sqrt{2})} < 1.8 \times 10^{-14},$$
   bounded rigorously via $\operatorname{erfc}(z) \le e^{-z^2}/(z\sqrt{\pi})$.
3. **Composite 6-Point Gauss–Legendre Discretization ($K = 50$ panels, $N = 300$ nodes):** On each subinterval of length $H = 2M/K = 0.44$, we evaluate the symmetric Nyström matrix $A_{ij} = \sqrt{w_i w_j}\,\overline{p}(x_i, x_j)$ in 60-digit interval arithmetic (`mpmath.iv`, with $10^{-52}$ outward padding on every elementary function evaluation) and enclose $\lambda_{\max}(A)$ via Collatz–Wielandt ($\min_i (Av)_i/v_i \le \lambda_{\max}(A) \le \max_i (Av)_i/v_i$).
4. **Explicit Quadrature Remainder via Weyl's Theorem:** Applying Cauchy's integral estimate on the unit disk $|\zeta - z| \le 1$ in $\mathbb{C}$ yields $|\partial_z^{12}[\overline{p}(x,z)\overline{p}(z,y)]| \le 0.38 \cdot 12!$ uniformly on $\mathbb{R}^3$. The 6-point Gauss–Legendre Peano constant gives $|\overline{p}^{(2)}(x,y) - \sum_{k=1}^N w_k \overline{p}(x,x_k)\overline{p}(x_k,y)| \le \varepsilon_2 < 1.6 \times 10^{-14}$ uniformly on $[-M, M]^2$. Comparing $\overline{T}_M^2$ to the finite-rank quadrature operator $\mathcal{K}_N$ and its Gram matrix $B$ gives $|\lambda_1(\overline{T}_M)^2 - \lambda_{\max}(A)^2| \le 4M \varepsilon_2 < 7 \times 10^{-13}$.
