# Certified Enclosure of the $K = 2$ Uniform NK-Model Local Maxima Growth Constant ($\lambda_2$)

## Claim

For Kauffman's NK model with adjacent neighbourhoods of window size $K + 1 = 3$ ($K = 2$) and i.i.d. $\mathrm{Uniform}[0, 1]$ fitness contributions $\phi_i(x_i, x_{i+1}, x_{i+2})$, the exponential growth constant
$$\lambda_2 = \lim_{N \to \infty} P(0^N \text{ is a local maximum})^{1/N}$$
(so that the expected number of local fitness peaks grows as $(2\lambda_2)^{N + o(N)}$) lies in the certified rational interval
$$\lambda_2 \in [0.622436048,\; 0.622436058],$$
of width **$10^{-8}$** ($100\times$ tighter than the $10^{-6}$ main target for the $K = 2$ uniform constant).

Note: PR #488 (`mrcoven94-2`) certifies the Gaussian $K = 1$ half of the main target; this submission independently certifies the **$K = 2$ uniform** half of the main target.

---

## Mathematical Formulation

### 1. Transfer Operator on $[0, 1]^2$

Under periodic boundary conditions, flipping locus $i$ alters exactly three terms $\phi_{i-2}, \phi_{i-1}, \phi_i$. Hence $0^N$ is a local maximum if and only if for every $i \in \{1, \dots, N\}$,
$$\phi_{i-2}(0,0,0) + \phi_{i-1}(0,0,0) + \phi_i(0,0,0) \;\ge\; \phi_{i-2}(0,0,1) + \phi_{i-1}(0,1,0) + \phi_i(1,0,0).$$
Let $X_i = \phi_i(0,0,0) \stackrel{\text{i.i.d.}}{\sim} \mathrm{Uniform}[0, 1]$. The right-hand triples are mutually independent across all $i$ and independent of $(X_1, \dots, X_N)$, so conditioning on $(X_1, \dots, X_N)$ gives
$$P(0^N \text{ is a local maximum}) = \mathbb{E}\!\left[\prod_{i=1}^N F_3(X_{i-2} + X_{i-1} + X_i)\right] = \operatorname{Tr}(T_2^N),$$
where $F_3$ is the Irwin–Hall(3) CDF of the sum of three i.i.d. $\mathrm{Uniform}[0, 1]$ random variables:
$$F_3(s) = \begin{cases}
\dfrac{s^3}{6}, & 0 \le s \le 1, \\[6pt]
\dfrac{-2s^3 + 9s^2 - 9s + 3}{6}, & 1 \le s \le 2, \\[6pt]
1 - \dfrac{(3 - s)^3}{6}, & 2 \le s \le 3,
\end{cases}$$
and $T_2 : L^2([0, 1]^2) \to L^2([0, 1]^2)$ is the positive Hilbert–Schmidt integral operator
$$(T_2 h)(x, y) = \int_0^1 F_3(x + y + z)\, h(y, z)\, dz.$$

### 2. Collatz–Wielandt Enclosure

Since $T_2$ is a positive compact operator on $L^2([0, 1]^2)$ with $T_2^2$ having strictly positive continuous kernel on $(0, 1]^4$, Krein–Rutman / Perron–Frobenius theory implies that its spectral radius $\lambda_2 = \rho(T_2) = \lim_{N \to \infty} \operatorname{Tr}(T_2^N)^{1/N} = \lim_{N \to \infty} \|T_2^N \mathbf{1}\|_1^{1/N}$ satisfies the Collatz–Wielandt bounds: for any measurable function $h : [0, 1]^2 \to [c, C]$ with $0 < c \le C < \infty$, if
$$l \cdot h(x, y) \le (T_2 h)(x, y) \le u \cdot h(x, y) \qquad \text{for all } (x, y) \in [0, 1]^2,$$
then by positivity and induction $l^N h \le T_2^N h \le u^N h$ for all $N \ge 1$, whence $\frac{c}{C} l^N \le \|T_2^N \mathbf{1}\|_1 \le \frac{C}{c} u^N$ and therefore $l \le \lambda_2 \le u$.

### 3. Exact Piecewise-Polynomial Symbolic Action and Rational Bernstein Positivity

Partition $[0, 1]^2$ along the diagonal $x + y = 1$ into two triangles:
$$T_- = \{(x, y) \in [0, 1]^2 : x + y \le 1\}, \qquad T_+ = \{(x, y) \in [0, 1]^2 : x + y \ge 1\}.$$
We choose $h$ to be a degree-$10$ piecewise polynomial $(h_-, h_+)$ with exact rational coefficients (denominator $10^{10}$, $66$ monomials per triangle). Because the knot $z = 1 - y$ (where $(y, z)$ crosses $y + z = 1$) and the $F_3$ knots $z = 1 - x - y$ (on $T_-$) or $z = 2 - x - y$ (on $T_+$) satisfy $0 \le 1 - x - y \le 1 - y \le 1$ on $T_-$ and $0 \le 1 - y \le 2 - x - y \le 1$ on $T_+$, $(T_2 h)|_{T_-}$ and $(T_2 h)|_{T_+}$ are exact bivariate polynomials of total degree $14$.

`run.py` performs the entire verification in **exact rational arithmetic** (`fractions.Fraction`, `math`, `json` only — no floating-point arithmetic):
1. Computes the exact degree-$14$ polynomials $q_- = (T_2 h)|_{T_-}$ and $q_+ = (T_2 h)|_{T_+}$ symbolically.
2. Converts $h_-$ (on $T_-$) and $h_+$ (on $T_+$, reparametrized via $x = 1 - u, y = 1 - v$) to barycentric Bernstein form and verifies all Bernstein coefficients are strictly positive ($1$ leaf each), establishing $0 < c \le h \le C < \infty$.
3. Certifies $q_- - l h_- \ge 0$, $u h_- - q_- \ge 0$ on $T_-$ ($10$ sub-triangles each) and $q_+ - l h_+ \ge 0$, $u h_+ - q_+ \ge 0$ on $T_+$ ($4$ sub-triangles each) by exact midpoint subdivision and barycentric Bernstein nonnegativity for $l = 0.622436048$ and $u = 0.622436058$.

## Independent Numerical Confirmation

A 24-point Gauss–Legendre Nyström discretization of $T_2$ on $[0, 1]^2$ gives $\lambda_2 \approx 0.622436054430$, centered inside our certified interval $[0.622436048, 0.622436058]$.

## Reproduction

```bash
python3 evidence/nk-model-uniform-local-maxima-growth-constant/Faisven22-1/run.py
```

Completes in ~1 second in pure Python standard library with exit code 0.
