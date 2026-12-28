# Certified Global Asymptotic Stability of the SAIRS Endemic Equilibrium on an 8D Positive-Volume Parameter Box

## Summary of Result

We certify uniform global asymptotic stability (GAS) of the unique endemic equilibrium $x^\ast = (S^\ast, A^\ast, I^\ast, R^\ast)$ of the SAIRS epidemic model with vaccination (Ottaviano, Sensi & Sottile, *Nonlinear Anal. RWA* 65, 2022, Conjecture 15) on the explicit 8-dimensional positive-volume rational parameter box
$$\mathcal{B} = [2,3]_\mu \times [2,4]_\nu \times [8,12]_\gamma \times [2,3]_\alpha \times [1,2]_{\delta_A} \times [1,2]_{\delta_I} \times [4,6]_{\beta_A} \times [20,26]_{\beta_I},$$
which has exact 8D Lebesgue volume $\operatorname{Vol}(\mathcal{B}) = 96$, lies strictly inside the open conjecture region $\beta_A \ge \delta_I$ (in fact $\beta_A \ge 4 > 2 \ge \delta_I$, so $\beta_A \ge 2\delta_I$ everywhere), satisfies $\nu > 0$ and $\gamma > 0$ strictly (excluding the known $\nu=0$ and $\gamma=0$ sub-cases), and satisfies $R_0 \ge 15/14 > 1$ uniformly on $\mathcal{B}$.

## Mathematical Proof & Certificate

1. **Reduced 3D System and Compact Absorbing Set.** Eliminating $R = 1 - S - A - I$ on the invariant simplex $\Delta = \{S, A, I \ge 0,\ S+A+I \le 1\}$ yields
   $$S' = (\mu+\gamma) - (\beta_A A + \beta_I I)S - (\mu+\nu+\gamma)S - \gamma A - \gamma I, \qquad A' = (\beta_A A + \beta_I I)S - (\alpha+\delta_A+\mu)A, \qquad I' = \alpha A - (\delta_I+\mu)I.$$
   Since $S' \le (\mu+\gamma) - (\mu+\nu+\gamma)S$, every trajectory satisfies $\limsup_{t\to\infty} S(t) \le S_{\max}(p) = \frac{\mu+\gamma}{\mu+\nu+\gamma} \le \overline{S}_{\max} = \frac{3+12}{3+12+2} = \frac{15}{17}$ uniformly for all $p \in \mathcal{B}$. Thus the compact convex polytope
   $$\overline{\Omega} = \{(S,A,I) \in \Delta : S \le 15/17\}$$
   is positively invariant and globally attracting for every $p \in \mathcal{B}$. Its exact 6 extreme vertices are $(0,0,0)$, $(15/17,0,0)$, $(0,1,0)$, $(0,0,1)$, $(15/17, 2/17, 0)$, and $(15/17, 0, 2/17)$. Because $R_0 \ge 15/14 > 1$ uniformly on $\mathcal{B}$, Ottaviano–Sensi–Sottile (2022, Theorem 11) gives uniform persistence in $\operatorname{int}(\Delta)$, hence a compact absorbing set $K \subset \operatorname{int}(\overline{\Omega})$.

2. **Unique Endemic Equilibrium & Local Stability.** For $R_0 > 1$, the endemic equilibrium equations have the unique interior solution $S^\ast = S_{\max}/R_0$, $I^\ast = \frac{\alpha}{\delta_I+\mu} A^\ast$, $A^\ast = (1 - 1/R_0) / \bigl(1 + \frac{\alpha}{\delta_I+\mu} + \frac{\delta_A + \alpha\delta_I/(\delta_I+\mu)}{\gamma+\mu}\bigr)$, $R^\ast = 1 - S^\ast - A^\ast - I^\ast$. `run.py` computes exact rational interval enclosures proving $S^\ast, A^\ast, I^\ast, R^\ast \in (0,1)$ strictly throughout $\mathcal{B}$. Moreover, at $x^\ast$ the $(1,1)$ minor of $J(x^\ast)$ vanishes identically and $\det J(x^\ast) = -\lambda^\ast\bigl((\delta_I+\mu)(\beta_A S^\ast+\gamma) + \alpha(\beta_I S^\ast+\gamma)\bigr) < 0$.

3. **Li–Muldowney Compound-Matrix Bendixson Certificate (Exact Rational Bilinear Convexity).** Let $J^{[2]}(p; S, A, I)$ be the $3\times 3$ second additive compound of $J(p; S, A, I)$, and let the constant nonsingular matrix $P = \begin{pmatrix} 2 & 0 & 0 \\ 2 & 9 & 2 \\ 0 & 3 & 12 \end{pmatrix}$ ($\det P = 204$). Because $J^{[2]}(p; x)$ is linear in the 8 parameters $p \in \mathcal{B}$ for fixed $x$ and affine in $x = (S,A,I) \in \overline{\Omega}$ for fixed $p$, the symmetric matrix
   $$H(p, x) = -\varepsilon I - \tfrac{1}{2}\bigl(P J^{[2]}(p; x) P^{-1} + (P J^{[2]}(p; x) P^{-1})^T\bigr)$$
   is bilinearly convex in $(p, x) \in \mathcal{B} \times \overline{\Omega}$. Every $(p, x) \in \mathcal{B} \times \overline{\Omega}$ is a convex combination of the $2^8 \times 6 = 1536$ extreme pairs $(p_c, v)$ with $p_c \in \operatorname{ext}(\mathcal{B})$ and $v \in \operatorname{ext}(\overline{\Omega})$. `run.py` verifies $H(p_c, v) \succ 0$ with $\varepsilon = 2$ at all 1,536 extreme pairs in **100% exact rational arithmetic (`fractions.Fraction`)** via Sylvester's leading principal minor criterion (zero floating-point arithmetic is used in any verification step). By convexity of the SPD cone, $\mu_2(P J^{[2]}(p; x) P^{-1}) < -2 < 0$ uniformly on $\mathcal{B} \times \overline{\Omega}$. Since $P$ is constant ($P_f = 0$), $\bar q_2 \le -2 < 0$, so Theorem 3.5 of Li & Muldowney (*SIAM J. Math. Anal.* 27(4), 1996) proves global asymptotic stability of $x^\ast$ in $\operatorname{int}(\Delta)$ for every parameter vector in $\mathcal{B}$.

## Error Analysis & Verification

Every arithmetic operation in `run.py` uses Python's exact `fractions.Fraction`; there is zero floating-point rounding or discretization error. The script executes in under 1 second on 1 CPU using only the Python 3.12 standard library and outputs the exact certified 8D box volume `{"interval": ["96", "96"]}`.
