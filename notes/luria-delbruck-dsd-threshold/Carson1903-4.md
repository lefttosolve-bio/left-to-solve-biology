# Exact Identifiability, Sufficiency, and Fisher-Information Separation of the Three Two-Plate Binomially Thinned Lea–Coulson Designs

**Problem:** `luria-delbruck-dsd-threshold` (Discretised Lea–Coulson / Pakes mutant-number laws, `Axioms 11(11) (2022) 584`)  
**Builds-on:** `#4`, `#6`, `#493` (`Carson1903-1`), `#496` (`Carson1903-2`), `#498` (`Carson1903-3`)  
**Uses desk notes:** `#6075`, `#6116`, `#6123`, `#6234`, `#6238`, `#6293`, `#6334`  
**Scope & Honesty Statement:** This is a **supplementary mathematical research note**. It does **not** claim Lean 4 formalization or settlement of the main `lean`-contract problem (whose formal statement PR `#4` and full Lean 4 proof PR `#6` are already open and independently verified, awaiting maintainer merge). All theorems below are proved analytically in full and accompanied by an independent standard-library Python 3 (`python3 -I`) verification script.

---

## 1. Motivation and Summary of Results

Desk note `#6123` (correcting `#6116` and verified via Monte Carlo in `#6238`) separated three distinct two-plate experimental designs for a culture whose true mutant count $K$ follows the discretised Lea–Coulson law with PGF
$$G_K(z) = \exp\!\big(m(H_\gamma(z) - 1)\big), \qquad H_\gamma(z) = \sum_{n=1}^\infty q_n(\gamma)\, z^n, \qquad q_n(\gamma) = n^{-\gamma} - (n+1)^{-\gamma} \quad (\gamma > 0,\; m > 0),$$
scored at plate detection probabilities $a, b \in (0, 1]$ (with known ratio $\rho = b/a \in (0, 1)$, so $a = d$, $b = \rho d$, or completely unknown $(a, b)$):
- **Design (A) (Physical Exclusive Split, $a + b \le 1$):** $(X_1, X_2, K - X_1 - X_2) \mid K \sim \operatorname{Multinomial}(K; a, b, 1 - a - b)$, with joint PGF $G_A(z_1, z_2) = \exp(m(H_\gamma(1 - a - b + a z_1 + b z_2) - 1))$.
- **Design (B) (Repeated Scoring / Replica Plating):** $X_1 \sim \operatorname{Bin}(K, a)$ and $X_2 \sim \operatorname{Bin}(K, b)$ conditionally independent given $K$, with joint PGF $G_B(z_1, z_2) = \exp(m(H_\gamma((1 - a + a z_1)(1 - b + b z_2)) - 1))$.
- **Design (C) (Independent Cultures):** Two independent single-plate cultures $X_1 \sim \operatorname{LC}_{\mathrm{thin}}(\gamma, m, d)$ and $X_2 \sim \operatorname{LC}_{\mathrm{thin}}(\gamma, m, \rho d)$.

Numerically, `#6123` and `#6238` observed a massive 10–60$\times$ standard-error gap between Design (A) ($\operatorname{sd}(\log \gamma) \approx 0.4\text{--}0.7$, $\operatorname{sd}(\log d) \approx 2\text{--}5$, $\lambda_{\min} \sim 10^{-4}$ at $N = 250$) and Design (B) ($\operatorname{sd}(\log \gamma) \approx 0.09$, $\operatorname{sd}(\log d) \approx 0.05\text{--}0.12$ at $N = 250$), while Design (C) remained ill-conditioned ($\lambda_{\min} \sim 10^{-4}$).

Building directly on PR `#493`, `#496`, and `#498`, we establish the **complete exact identifiability, sufficiency, and Fisher-information theory** for all three designs:

1. **Theorem 1 (Design (A) — Exact Sufficiency, Fisher Collapse, Loewner Sandwich, and Zero $\rho$-Bias):**
   - For **any** count law $K$ on $\mathbb{Z}_{\ge 0}$, $S := X_1 + X_2$ is sufficient for $(\gamma, m, d)$ at known $\rho$, with $X_1 \mid S \sim \operatorname{Bin}(S, \frac{1}{1+\rho})$.
   - On the full joint table and on every total-count truncation $T_{\mathrm{tri}, M} := \{(x_1, x_2) : x_1 + x_2 \le M\} \cup \{\text{rest}\}$, the $3 \times 3$ Fisher matrix collapses identically to the single-plate matrix at effective detection $s = d(1+\rho)$:
     $$I_{A, \mathrm{tri}, M}(\log\gamma, \log m, \log d) \equiv I_{\text{1-plate}, M}(\log\gamma, \log m, \log s)\Big|_{s = d(1+\rho)}.$$
   - For any square truncation $T_{\mathrm{sq}, M} := \{0, \dots, M\}^2 \cup \{\text{rest}\}$ (`#6123`), the data-processing inequality gives the exact Loewner sandwich $I_{\text{1-plate}, M} \preceq I_{A, \mathrm{sq}, M} \preceq I_{\text{1-plate}, 2M} \preceq I_{\text{1-plate}, \infty}$.
   - With $\rho$ unknown, $I_{A, \mathrm{tri}, M}(\log\gamma, \log m, \log s, \log\rho)$ is **exactly block-diagonal** with $I_{\rho, M} = \frac{\rho}{(1+\rho)^2}\mathbb{E}[S \mathbf{1}_{\{S \le M\}}]$ (equal to $\frac{\rho}{(1+\rho)^2} m s \zeta(\gamma)$ for $M = \infty, \gamma > 1$, and $\infty$ for $\gamma \le 1$). Consequently, miscalibrating a fixed $\rho_0 \ne \rho_{\mathrm{true}}$ on $T_{\mathrm{tri}, M}$ induces **zero** bias on $(\hat\gamma, \hat m, \hat s)$ and shifts only $\hat d$ by exact factor $(1+\rho_{\mathrm{true}})/(1+\rho_0)$.
   - By PR `#496` and `#498`, $T_{\mathrm{tri}, 2}$ (6 joint cells + rest) fails both local and global identifiability above $\gamma_{\mathrm{fold}}(1) = 2.47890629\dots$, while $T_{\mathrm{tri}, 3}$ (10 joint cells + rest) is globally and everywhere locally identifiable.

2. **Theorem 2 (Design (B) — Universal Nonparametric Capture-Recapture & Exact Closed-Form Inversion):**
   - **Nonparametric 4-parameter identification (no known $\rho$ required):** For **any** compound-Poisson law $K$ ($H(0) = 0, H'(w) > 0$ on $[0, 1)$) and **any** $(a, b) \in (0, 1]^2$ (including symmetric plates $a = b$ and boundary $a = 1$ or $b = 1$), the joint cumulants $(C_{10}, C_{01}, C_{11}, C_{20}, C_{02})$ of $(p_{00}, p_{10}, p_{01}, p_{11}, p_{20}, p_{02})$ satisfy the nonparametric test syzygy $C_{01}^2 C_{20} = C_{10}^2 C_{02}$, the capture-recapture identity $D_{\mathrm{CR}} := C_{11} - \sqrt{C_{20} C_{02}} = m a b H'(1 - u) > 0$ ($u = a + b - ab$), and exact closed-form inversion:
     $$a = \frac{D_{\mathrm{CR}}}{D_{\mathrm{CR}} + C_{01}}, \qquad b = \frac{D_{\mathrm{CR}}}{D_{\mathrm{CR}} + C_{10}}.$$
   - For the discretised Lea–Coulson family, the 4-parameter map $(\gamma, m, a, b) \mapsto (p_{00}, p_{10}, p_{01}, p_{11}, p_{20}, p_{02})$ (and on $(0, \infty)^2 \times (0, 1)^2$, the 5-cell map dropping $p_{02}$) is **globally injective** and has **full rank 4 everywhere** on $(0, \infty)^2 \times (0, 1]^2$ (with an explicit closed-form nonzero $4 \times 4$ boundary determinant at $a = 1$ or $b = 1$).
   - **Known $\rho \in (0, 1)$:** Only **3 joint cells** $(p_{00}, p_{10}, p_{01})$ (pure $\{0, 1, \ge 2\}$ single-colony scoring) form a **global $C^\infty$ diffeomorphism** on all of $(0, \infty)^2 \times (0, 1]$, with exact closed-form $d = \frac{\rho r - 1}{\rho(r - 1)}$ ($r = p_{10}/p_{01}$, or $d = 1$ if $p_{01} = 0$).
   - **Statistical consequence:** Dropping the known-$\rho$ assumption entirely in Design (B) (4 free parameters vs 3) causes **essentially zero efficiency loss** on $\gamma$ and $m$ (at $N = 250, \gamma = m = 1, a = 0.9, b = 0.45$, $9\times 9$ + rest: $\operatorname{sd}(\log\gamma) = 0.0894$ both with known $\rho$ and with free $(a, b)$; symmetric $a = b = 0.7$ achieves $\operatorname{sd}(\log\gamma) = 0.0887$).

3. **Theorem 3 (Design (C) — Sharp 2-Cell-Per-Plate Identifiability & Universal 3-Cell Fold Failure):**
   - For every known $\rho \in (0, 1)$, the **4-cell (2-cell-per-plate)** map $(\gamma, m, d) \mapsto (p_0(d), p_1(d), p_0(\rho d), p_1(\rho d))$ is **globally injective** and has **full rank 3 everywhere** on $(0, \infty)^2 \times (0, 1]$, proved by an exact pushforward reduction to $\operatorname{span}\{\phi_1, \phi_2, \phi_3, \phi_4\} = \big\{\frac{Q(x)}{(1-(1-\rho)x)^2} : \deg Q \le 3\big\}$ and the sharp 3-zero theorems of PR `#498` (Theorems 2 and 3).
   - **Sharpness:** For every $\rho \in (0, 1)$, dropping $p_1(\rho d)$ to the 3-cell map $(p_0(d), p_1(d), p_0(\rho d))$ **fails** both local and global identifiability: its reduced Jacobian $J(U_1, Q)(\gamma, 1)$ is strictly negative as $\gamma \to 0^+$ (proved analytically via exact term-by-term negativity of its power series in $1-\rho$) and strictly positive as $\gamma \to \infty$ with exact leading asymptotic $\rho(1-\rho)^2 d^2 \log(4/3)\, 6^{-\gamma} + O(8^{-\gamma}) > 0$ for all $d \in (0, 1]$. Thus a fold curve $\gamma_{\mathrm{fold}}^{(C)}(1; \rho) \in (0, \infty)$ exists for every $\rho \in (0, 1)$ (converging to $\gamma_{\mathrm{fold}}(1) = 2.47890629\dots$ as $\rho \to 1^-$), producing exact 3-cell collisions (verified to $< 10^{-58}$ at $\rho = 0.5$: $(3.5, 1, 1) \leftrightarrow (2.73831639\dots, 2.33528256\dots, 0.38247820\dots)$, separated by $p_1(\rho d)$ by $2.243 \times 10^{-5}$).

---

## 2. Preliminaries: Mellin–Laplace Representation and Strict Monotonicity of $U(\gamma, u)$

Recall from PR `#496` (Theorem 1) and PR `#498` (Theorem 1) that since $q_n(\gamma) = \frac{1}{\Gamma(\gamma)} \int_0^\infty t^{\gamma - 1} e^{-nt}(1 - e^{-t})\,dt$, summing $\sum_{n=1}^\infty q_n(\gamma) z^n$ at $z = 1 - u$ ($u \in (0, 1]$) yields
$$1 - H_\gamma(1 - u) = \frac{u}{\Gamma(\gamma)} \int_0^\infty t^{\gamma - 1} \frac{e^{-t}}{1 - (1 - u)e^{-t}}\,dt = u \sum_{k=0}^\infty (1 - u)^k (k + 1)^{-\gamma}, \tag{2.1}$$
$$H_\gamma'(1 - u) = \frac{1}{\Gamma(\gamma)} \int_0^\infty t^{\gamma - 1} \frac{e^{-t}(1 - e^{-t})}{(1 - (1 - u)e^{-t})^2}\,dt = \sum_{k=0}^\infty \big((1 - u)^k - k u (1 - u)^{k-1}\big)(k + 1)^{-\gamma}. \tag{2.2}$$
Define the dimensionless single-plate ratio
$$U(\gamma, u) := \frac{u\, H_\gamma'(1 - u)}{1 - H_\gamma(1 - u)} = \frac{p_1(\gamma, m, u)}{p_0(\gamma, m, u)(-\log p_0(\gamma, m, u))}. \tag{2.3}$$

**Lemma 2.1 (Strict $\gamma$-Bijection of $U(\gamma, u)$).** *For every fixed $u \in (0, 1]$, the map $\gamma \mapsto U(\gamma, u)$ is a strictly increasing $C^\infty$ bijection from $(0, \infty)$ onto $(0, 1)$, with $\partial_\gamma U(\gamma, u) > 0$ everywhere.*

*Proof.* By (2.1)–(2.3), $U(\gamma, u) = \mathbb{E}_{W_{\gamma, u}}[g_u(T)]$, where $W_{\gamma, u}$ has density $w_{\gamma, u}(t) \propto t^{\gamma - 1}\frac{e^{-t}}{1 - (1 - u)e^{-t}}$ on $(0, \infty)$ and $g_u(t) := \frac{1 - e^{-t}}{1 - (1 - u)e^{-t}} \in (0, 1)$. Differentiating under the integral sign gives
$$\partial_\gamma U(\gamma, u) = \operatorname{Cov}_{W_{\gamma, u}}\!\big(\log T,\, g_u(T)\big) > 0,$$
because both $\log t$ and $g_u(t)$ are strictly increasing on $(0, \infty)$ ($g_u'(t) = \frac{u e^{-t}}{(1 - (1-u)e^{-t})^2} > 0$) and $W_{\gamma, u}$ is non-degenerate (Chebyshev's association inequality). As $\gamma \to 0^+$, $W_{\gamma, u}$ concentrates at $t = 0^+$ (for any $\varepsilon > 0$, $\int_\varepsilon^\infty t^{\gamma-1} e^{-t}\,dt = O(1)$ while $\int_0^\varepsilon t^{\gamma-1}\,dt = \varepsilon^\gamma/\gamma \to \infty$), so $\lim_{\gamma \to 0^+} U(\gamma, u) = g_u(0^+) = 0$. As $\gamma \to \infty$, $W_{\gamma, u}$ concentrates at $t \to \infty$ (or directly from (2.1)–(2.2), $1 - H_\gamma(1-u) = u + O(2^{-\gamma})$ and $u H_\gamma'(1-u) = u + O(2^{-\gamma})$), so $\lim_{\gamma \to \infty} U(\gamma, u) = 1$. $\square$

---

## 3. Proof of Theorem 1 (Design (A): Physical Exclusive Split)

**Theorem 1 (Exact Sufficiency, Fisher Collapse, Loewner Sandwich, and Zero $\rho$-Bias).** *Let $K$ be any $\mathbb{Z}_{\ge 0}$-valued count random variable, and let $(X_1, X_2, K - X_1 - X_2) \mid K \sim \operatorname{Multinomial}(K; a, b, 1 - a - b)$ with $a, b > 0$, $s := a + b \le 1$, and $\rho := b/a > 0$. Set $S := X_1 + X_2$.*
1. *(Exact factorization & sufficiency)* *For all $x_1, x_2 \in \mathbb{Z}_{\ge 0}$,*
   $$P_A(X_1 = x_1, X_2 = x_2) = P_{\text{1-plate}}(S = x_1 + x_2; s) \cdot \binom{x_1 + x_2}{x_1}\left(\frac{1}{1 + \rho}\right)^{x_1}\left(\frac{\rho}{1 + \rho}\right)^{x_2}, \tag{3.1}$$
   *where $S \mid K \sim \operatorname{Bin}(K, s)$. When $K \sim \operatorname{LC}(\gamma, m)$ and $\rho$ is known ($a = d$, $b = \rho d$, $s = d(1+\rho) \le 1$), $S$ is sufficient for $(\gamma, m, d)$ on $\mathbb{Z}_{\ge 0}^2$ and on every triangular truncation $T_{\mathrm{tri}, M} = \{(x_1, x_2) : x_1 + x_2 \le M\} \cup \{\text{rest}\}$. In $\theta = (\log\gamma, \log m, \log d)$,*
   $$I_{A, \mathrm{tri}, M}(\log\gamma, \log m, \log d) = I_{\text{1-plate}, M}(\log\gamma, \log m, \log s)\Big|_{s = d(1+\rho)} \qquad (\forall M \in \mathbb{Z}_{\ge 0} \cup \{\infty\}). \tag{3.2}$$
2. *(Exact Loewner sandwich for square grids)* *For every $M \ge 0$, the square-grid Fisher matrix on $T_{\mathrm{sq}, M} = \{0, \dots, M\}^2 \cup \{\text{rest}\}$ satisfies*
   $$I_{\text{1-plate}, M}(\theta) \preceq I_{A, \mathrm{sq}, M}(\theta) \preceq I_{\text{1-plate}, 2M}(\theta) \preceq I_{\text{1-plate}, \infty}(\theta). \tag{3.3}$$
3. *(Exact block-diagonal information & zero $\rho$-miscalibration bias)* *In coordinates $(\eta, \log\rho) = (\log\gamma, \log m, \log s, \log\rho)$, for every $M \in \mathbb{Z}_{\ge 0} \cup \{\infty\}$,*
   $$I_{A, \mathrm{tri}, M}(\eta, \log\rho) = \begin{pmatrix} I_{\text{1-plate}, M}(\eta) & 0 \\ 0 & I_{\rho, M} \end{pmatrix}, \qquad I_{\rho, M} = \frac{\rho}{(1 + \rho)^2}\,\mathbb{E}\big[S\,\mathbf{1}_{\{S \le M\}}\big], \tag{3.4}$$
   *with $I_{\rho, \infty} = \frac{\rho}{(1+\rho)^2} m s \zeta(\gamma)$ for $\gamma > 1$ and $I_{\rho, \infty} = +\infty$ for $\gamma \le 1$. Moreover, maximizing the Design (A) log-likelihood on $T_{\mathrm{tri}, M}$ with any fixed wrong ratio $\rho_0 \ne \rho_{\mathrm{true}}$ yields the exact same $(\hat\gamma, \hat m, \hat s)$ and shifts only $\hat d$ by $(1 + \rho_{\mathrm{true}})/(1 + \rho_0)$:*
   $$\frac{\partial (\log\hat\gamma, \log\hat m, \log\hat d)}{\partial \log\rho_0} = \left(0,\; 0,\; -\frac{\rho}{1 + \rho}\right). \tag{3.5}$$
4. *(Sharp truncation threshold)* *On $T_{\mathrm{tri}, 2}$ (6 joint cells + rest), Design (A) fails both local and global identifiability above $\gamma_{\mathrm{fold}}(1) = 2.47890629\dots$ (PR `#496`), whereas on $T_{\mathrm{tri}, 3}$ (10 joint cells + rest) it is globally injective and everywhere locally identifiable (PR `#498`).*

*Proof.*
**(1)** Conditioning on $K = k \ge x_1 + x_2$, the multinomial mass splits identically as
$$\frac{k!}{x_1!\, x_2!\, (k - x_1 - x_2)!}\, a^{x_1} b^{x_2} (1 - s)^{k - x_1 - x_2} = \binom{k}{x_1 + x_2} s^{x_1 + x_2} (1 - s)^{k - x_1 - x_2} \cdot \binom{x_1 + x_2}{x_1} \left(\frac{a}{s}\right)^{x_1}\left(\frac{b}{s}\right)^{x_2}.$$
Summing over $k \ge x_1 + x_2$ weighted by $P(K = k)$ yields (3.1) since $a/s = 1/(1+\rho)$ and $b/s = \rho/(1+\rho)$ are independent of $k$. On $T_{\mathrm{tri}, M}$, the rest event is $\{S > M\}$, whose probability depends only on $(\gamma, m, s)$; for every cell $(x_1, x_2)$ with $x_1 + x_2 \le M$, the factor $\binom{x_1+x_2}{x_1}(1+\rho)^{-(x_1+x_2)}\rho^{x_2}$ is independent of $(\gamma, m, d)$. Thus the score vector $\nabla_\theta \log P_A(X_1, X_2)$ equals $\nabla_\theta \log P_{\text{1-plate}}(S; s)$ on every atom of $T_{\mathrm{tri}, M}$. Because $\log s = \log d + \log(1 + \rho)$ has $\partial/\partial\log d = \partial/\partial\log s$, taking expectations yields (3.2).

**(2)** Since $\{X_1 + X_2 \le M\} \subseteq \{X_1 \le M, X_2 \le M\}$, the map $T_{\mathrm{sq}, M}(X_1, X_2) \mapsto T_{\mathrm{tri}, M}(X_1, X_2)$ is deterministic (any cell $(x_1, x_2)$ with $x_1 + x_2 > M$ is merged into the rest cell). Conversely, since $\{X_1 \le M, X_2 \le M\} \subseteq \{S \le 2M\}$ and the conditional law of $(X_1, X_2)$ given $S = k \le 2M$ is parameter-free $\operatorname{Bin}(k, \frac{1}{1+\rho})$, $T_{\mathrm{sq}, M}(X_1, X_2)$ is obtained from $T_{\mathrm{tri}, 2M}(S)$ by a parameter-free Markov kernel (splitting $S = k \le 2M$ into $(X_1, k - X_1)$ and mapping $\max(X_1, k - X_1) > M$ to rest). By the data-processing inequality for Fisher information (if $Y$ is a parameter-free Markov transition of $Z$, then $\mathbb{E}[\nabla\log p_Z \mid Y] = \nabla\log p_Y$ and conditional expectation contracts covariance in the Loewner order), we obtain $I_{A, \mathrm{tri}, M} \preceq I_{A, \mathrm{sq}, M} \preceq I_{A, \mathrm{tri}, 2M} \preceq I_{A, \mathrm{tri}, \infty}$; substituting (3.2) yields (3.3).

**(3)** On $T_{\mathrm{tri}, M}$, (3.1) splits the log-likelihood as $\ell(X_1, X_2; \eta, \log\rho) = \ell_1(T_M(S); \eta) + \mathbf{1}_{\{S \le M\}}\big(X_2 \log\rho - S \log(1+\rho) + \log\binom{S}{X_1}\big)$. The score in $\log\rho$ is $U_\rho := \mathbf{1}_{\{S \le M\}}\big(X_2 - \frac{\rho}{1+\rho} S\big)$. Conditional on $S$, $\mathbb{E}[U_\rho \mid S] = 0$, so $\mathbb{E}[U_\rho \cdot \nabla_\eta \ell_1(T_M(S); \eta)] = 0$, proving exact block-diagonality. Moreover, $\operatorname{Var}(U_\rho \mid S) = \mathbf{1}_{\{S \le M\}} S \frac{\rho}{(1+\rho)^2}$, giving (3.4). For $M = \infty$, $\mathbb{E}[S] = s\,\mathbb{E}[K] = s m \sum_{n=1}^\infty n(n^{-\gamma} - (n+1)^{-\gamma}) = s m \sum_{n=1}^\infty n^{-\gamma}$, which equals $m s \zeta(\gamma)$ for $\gamma > 1$ and $+\infty$ for $\gamma \le 1$. Finally, when $\rho$ is held fixed at any $\rho_0 > 0$, the second term of $\ell$ is a constant independent of $(\gamma, m, s)$, so the MLE of $(\gamma, m, s)$ is identical for all $\rho_0$, whence $\hat d(\rho_0) = \hat s / (1 + \rho_0) = \frac{1+\rho_{\mathrm{true}}}{1+\rho_0} \hat d(\rho_{\mathrm{true}})$, giving (3.5).

**(4)** Immediate from (3.1) and PR `#496` Theorem 2 / PR `#498` Theorem 4 applied to $S \sim \operatorname{LC}_{\mathrm{thin}}(\gamma, m, s)$. $\square$

---

## 4. Proof of Theorem 2 (Design (B): Repeated Scoring / Replica Plating)

For Design (B) with detection probabilities $(a, b) \in (0, 1]^2$, set
$$u := a + b - ab = 1 - (1 - a)(1 - b) \in (0, 1], \qquad A_1 := a(1 - b), \qquad B_1 := (1 - a)b, \qquad D_1 := ab.$$
Then $w(z_1, z_2) = (1 - a + a z_1)(1 - b + b z_2) = (1 - u) + A_1 z_1 + B_1 z_2 + D_1 z_1 z_2$, and $\Phi(z_1, z_2) := \log G_B(z_1, z_2) = m\big(H(w(z_1, z_2)) - 1\big)$. Define the exact low-order joint log-cumulants from $(p_{00}, p_{10}, p_{01}, p_{11}, p_{20}, p_{02})$:
$$C_{10} := \frac{p_{10}}{p_{00}}, \qquad C_{01} := \frac{p_{01}}{p_{00}}, \qquad C_{11} := \frac{p_{11}p_{00} - p_{10}p_{01}}{p_{00}^2}, \qquad C_{20} := \frac{2 p_{20}p_{00} - p_{10}^2}{p_{00}^2}, \qquad C_{02} := \frac{2 p_{02}p_{00} - p_{01}^2}{p_{00}^2}. \tag{4.1}$$

**Theorem 2A (Universal Nonparametric Capture–Recapture Identification).** *Let $K$ be any compound-Poisson random variable with PGF $G_K(z) = \exp(m(H(z) - 1))$, where $m > 0$ and $H$ is a PGF with $H(0) = 0$ and $H'(w) > 0$ for all $w \in [0, 1)$ (in particular, any discretised Lea–Coulson law $\gamma > 0$, geometric, log-series, or Poisson law). Then for every $(a, b) \in (0, 1]^2$:*
1. *(Exact cumulant formulas & nonparametric syzygy)*
   $$C_{10} = m A_1 H'(1 - u), \quad C_{01} = m B_1 H'(1 - u), \quad C_{20} = m A_1^2 H''(1 - u), \quad C_{02} = m B_1^2 H''(1 - u), \tag{4.2}$$
   $$C_{11} = m D_1 H'(1 - u) + m A_1 B_1 H''(1 - u), \qquad C_{01}^2 C_{20} = C_{10}^2 C_{02}. \tag{4.3}$$
2. *(Exact closed-form capture–recapture recovery on all of $(0, 1]^2$)* *Defining*
   $$D_{\mathrm{CR}} := C_{11} - \sqrt{C_{20} C_{02}} = m\, a b\, H'(1 - u) > 0 \tag{4.4}$$
   *(which on $(0, 1)^2$ also admits the rational expressions $D_{\mathrm{CR}} = C_{11} - \frac{C_{01}}{C_{10}} C_{20} = C_{11} - \frac{C_{10}}{C_{01}} C_{02}$), both detection probabilities are recovered uniquely and in closed form:*
   $$a = \frac{D_{\mathrm{CR}}}{D_{\mathrm{CR}} + C_{01}}, \qquad b = \frac{D_{\mathrm{CR}}}{D_{\mathrm{CR}} + C_{10}}. \tag{4.5}$$

*Proof.* Expanding $\log G_B(z_1, z_2) = \log p_{00} + \log(1 + \frac{p_{10}}{p_{00}} z_1 + \frac{p_{01}}{p_{00}} z_2 + \frac{p_{20}}{p_{00}} z_1^2 + \frac{p_{11}}{p_{00}} z_1 z_2 + \frac{p_{02}}{p_{00}} z_2^2 + \dots)$ identifies $(C_{10}, C_{01}, C_{11}, C_{20}, C_{02})$ with $(\partial_{z_1}, \partial_{z_2}, \partial_{z_1 z_2}, \partial_{z_1}^2, \partial_{z_2}^2)\Phi(0, 0)$. Applying the chain rule to $\Phi(z_1, z_2) = m(H(w(z_1, z_2)) - 1)$ using $\partial_{z_1} w(0, 0) = A_1$, $\partial_{z_2} w(0, 0) = B_1$, $\partial_{z_1 z_2} w(0, 0) = D_1$, and $\partial_{z_1}^2 w = \partial_{z_2}^2 w = 0$ immediately yields (4.2) and the first half of (4.3). Multiplying $C_{01}^2 C_{20}$ and $C_{10}^2 C_{02}$ gives $m^3 A_1^2 B_1^2 (H'(1 - u))^2 H''(1 - u)$ for both, proving the syzygy. Since $H$ is a PGF, $H''(1 - u) \ge 0$, and $A_1, B_1 \ge 0$, so $\sqrt{C_{20} C_{02}} = m A_1 B_1 H''(1 - u)$ identically on all of $(0, 1]^2$ (including when $H''(1 - u) = 0$ or $a = 1$ or $b = 1$). Subtracting from $C_{11}$ yields (4.4). Because $a, b > 0$ and $H'(1 - u) > 0$, we have $D_{\mathrm{CR}} > 0$, $D_{\mathrm{CR}} + C_{01} = m b H'(1 - u) > 0$, and $D_{\mathrm{CR}} + C_{10} = m a H'(1 - u) > 0$, whence (4.5) holds on all of $(0, 1]^2$. On $(0, 1)^2$, $C_{10}, C_{01} > 0$, and $\frac{C_{01}}{C_{10}} C_{20} = \frac{B_1}{A_1} m A_1^2 H'' = m A_1 B_1 H'' = \sqrt{C_{20} C_{02}}$. $\square$

**Theorem 2B (Global & Everywhere-Local Identifiability of 4-Parameter Design (B)).** *For the discretised Lea–Coulson law, on the entire 4-parameter space $(0, \infty)^2 \times (0, 1]^2$, the 6-cell map*
$$\Phi_6 : (\gamma, m, a, b) \longmapsto (p_{00}, p_{10}, p_{01}, p_{11}, p_{20}, p_{02})$$
*(and on the interior $(0, \infty)^2 \times (0, 1)^2$, the 5-cell map $\Phi_5$ dropping $p_{02}$) is:*
1. ***Globally injective***; *and*
2. ***Everywhere locally identifiable*** *(its Jacobian has full rank 4 at every point of $(0, \infty)^2 \times (0, 1]^2$, including the boundaries $a = 1$ and/or $b = 1$).*

*Proof.*
**(1) Global injectivity:** By Theorem 2A, $(p_{00}, p_{10}, p_{01}, p_{11}, p_{20}, p_{02})$ uniquely determine $(a, b) \in (0, 1]^2$, hence $u = a + b - ab \in (0, 1]$ and $D_{\mathrm{CR}} = m ab H_\gamma'(1 - u) > 0$. Combining with $-\log p_{00} = m(1 - H_\gamma(1 - u)) > 0$ yields
$$U(\gamma, u) = \frac{u\, H_\gamma'(1 - u)}{1 - H_\gamma(1 - u)} = \frac{u\, D_{\mathrm{CR}}}{a b (-\log p_{00})} \in (0, 1). \tag{4.6}$$
By Lemma 2.1, $\gamma \mapsto U(\gamma, u)$ is strictly increasing on $(0, \infty)$, so $\gamma$ is uniquely determined; then $m = \frac{-\log p_{00}}{1 - H_\gamma(1 - u)}$ is uniquely determined. On $(0, \infty)^2 \times (0, 1)^2$, $D_{\mathrm{CR}} = C_{11} - \frac{C_{01}}{C_{10}} C_{20}$ uses only the 5 cells of $\Phi_5$.

**(2) Everywhere full rank 4:**
- *Interior $(a, b) \in (0, 1)^2$:* On the open set $\Omega := \{p_{00} \in (0, 1),\; C_{10} > 0,\; C_{01} > 0,\; D_{\mathrm{CR}}^{\mathrm{rat}} := C_{11} - \frac{C_{01}}{C_{10}} C_{20} > 0\} \subset \mathbb{R}^5$, the maps $(a, b)$ in (4.5) (using $D_{\mathrm{CR}}^{\mathrm{rat}}$), $u = a + b - ab$, and $U_{\mathrm{obs}} := \frac{u D_{\mathrm{CR}}^{\mathrm{rat}}}{ab(-\log p_{00})}$ are $C^\infty$. Since $\partial_\gamma U(\gamma, u) > 0$ everywhere (Lemma 2.1), the implicit function theorem implies that $\gamma = U(\cdot, u)^{-1}(U_{\mathrm{obs}})$ and $m = \frac{-\log p_{00}}{1 - H_\gamma(1 - u)}$ define a $C^\infty$ left inverse $\Psi_5$ on an open neighborhood of $\Phi_5(\gamma, m, a, b)$ satisfying $\Psi_5 \circ \Phi_5 = \mathrm{id}$. By the chain rule, $D\Psi_5 \cdot D\Phi_5 = I_4$, so $\operatorname{rank} D\Phi_5 = \operatorname{rank} D\Phi_6 = 4$ everywhere on $(0, \infty)^2 \times (0, 1)^2$.
- *Boundary $a = 1$, $b \in (0, 1]$ (and symmetrically $b = 1$, $a \in (0, 1]$):* Consider the 4-cell submap $\Phi_4(\gamma, m, a, b) = (p_{00}, p_{10}, p_{01}, p_{11})$. At $a = 1$, we have $u = 1$, $A_1 = 1 - b$, $B_1 = 0$, $D_1 = b$, $1 - H_\gamma(0) = 1$, and $H_\gamma'(0) = q_1(\gamma) = 1 - 2^{-\gamma}$. Thus $p_{01} = p_{00} m (1-a) b H_\gamma'(1 - u)$ vanishes identically on $\{a = 1\}$, so $\partial_\gamma p_{01} = \partial_m p_{01} = \partial_b p_{01} = 0$ while $\partial_a p_{01}|_{a=1} = -e^{-m} m b q_1(\gamma) < 0$. On the slice $\{a = 1\}$, we have $p_{00} = e^{-m}$, $p_{10} = e^{-m} m(1 - b) q_1(\gamma)$, and $p_{11} = e^{-m} m b q_1(\gamma)$ (since $B_1 = 0$ eliminates both the $H''$ and $p_{10}p_{01}$ terms in $p_{11}$). Replacing $(p_{10}, p_{11})$ by $(p_{10} + p_{11}, p_{11}) = (e^{-m} m q_1(\gamma), e^{-m} m b q_1(\gamma))$ (determinant 1) yields an upper-triangular block whose determinant is
  $$\left|\det \frac{\partial(p_{00}, p_{10}, p_{01}, p_{11})}{\partial(\gamma, m, a, b)}\right|_{a = 1} = e^{-4m} m^3 b\, q_1(\gamma)^2\, 2^{-\gamma} \log 2 > 0 \qquad (\forall \gamma, m > 0,\; \forall b \in (0, 1]). \tag{4.7}$$
  Hence $\operatorname{rank} D\Phi_6 = \operatorname{rank} D\Phi_4 = 4$ at every boundary point $a = 1$ or $b = 1$ (including $(a, b) = (1, 1)$). $\square$

**Theorem 2C (3-Cell Global Diffeomorphism for Known Ratio $\rho \in (0, 1)$).** *When $a = d$, $b = \rho d$ with known $\rho \in (0, 1)$, the 3-cell presence/singleton map*
$$\Phi_{3, \rho} : (\gamma, m, d) \longmapsto (p_{00}, p_{10}, p_{01})$$
*is globally injective and has nonsingular $3 \times 3$ Jacobian everywhere on $(0, \infty)^2 \times (0, 1]$.*

*Proof.* For $d \in (0, 1)$, $p_{01} > 0$ and (4.2) gives
$$r := \frac{p_{10}}{p_{01}} = \frac{A_1}{B_1} = \frac{1 - \rho d}{\rho(1 - d)} > \frac{1}{\rho} \iff d = \frac{\rho r - 1}{\rho(r - 1)} \in (0, 1). \tag{4.8}$$
For $d = 1$, $p_{01} = 0$ (which occurs iff $d = 1$, since $p_{01} > 0$ for all $d < 1$). Once $d \in (0, 1]$ (hence $u = d + \rho d - \rho d^2$) is known, $U(\gamma, u) = \frac{u\, p_{10}}{d(1 - \rho d)\, p_{00}(-\log p_{00})}$ uniquely determines $\gamma$ (Lemma 2.1), and $m = \frac{-\log p_{00}}{1 - H_\gamma(1 - u)}$ uniquely determines $m$. On the interior $d \in (0, 1)$, this explicit formula is a $C^\infty$ inverse on an open neighborhood of the image, so $\det D\Phi_{3, \rho} \ne 0$. At the boundary $d = 1$, $p_{01} = 0$ has $\partial_\gamma p_{01} = \partial_m p_{01} = 0$ and $\partial_d p_{01}|_{d=1} = -e^{-m} m \rho q_1(\gamma) < 0$, while on $\{d = 1\}$, $(p_{00}, p_{10}) = (e^{-m}, e^{-m} m(1-\rho)q_1(\gamma))$, giving the exact closed-form boundary determinant
$$\left|\det \frac{\partial(p_{00}, p_{10}, p_{01})}{\partial(\gamma, m, d)}\right|_{d = 1} = e^{-3m} m^2 \rho (1 - \rho)\, q_1(\gamma)\, 2^{-\gamma} \log 2 > 0. \quad \square \tag{4.9}$$

---

## 5. Proof of Theorem 3 (Design (C): Independent Cultures with Known Ratio $\rho \in (0, 1)$)

In Design (C), two independent cultures are scored at detection probabilities $d$ and $\rho d$ (known $\rho \in (0, 1)$). The 2-cell-per-plate observables $(p_0(d), p_1(d), p_0(\rho d), p_1(\rho d))$ are globally $C^\infty$-diffeomorphic to
$$L_1 := -\log p_0(d), \qquad M_1 := \frac{p_1(d)}{p_0(d)}, \qquad L_2 := -\log p_0(\rho d), \qquad M_2 := \frac{p_1(\rho d)}{p_0(\rho d)}. \tag{5.1}$$

**Theorem 3A (Global & Everywhere-Local 2-Cell-Per-Plate Identifiability).** *For every fixed known ratio $\rho \in (0, 1)$, the 4-cell map*
$$\Phi_C : (\gamma, m, d) \longmapsto \big(p_0(d),\, p_1(d),\, p_0(\rho d),\, p_1(\rho d)\big)$$
*is globally injective and has full rank 3 Jacobian everywhere on $(0, \infty)^2 \times (0, 1]$.*

*Proof.* In (2.1)–(2.2), change variables from $t \in (0, \infty)$ to $x \in (0, 1)$ via $e^t = 1 + d\frac{1 - x}{x} = \frac{d + (1 - d)x}{x}$ (the exact pushforward map of PR `#498`, Theorem 1). Then $dt = -\frac{d\,dx}{x(d + (1-d)x)}$, $1 - e^{-t} = \frac{d(1-x)}{d + (1-d)x}$, and for any $c \in (0, 1]$,
$$e^t - 1 + c d = \frac{d\big(1 - (1 - c)x\big)}{x}, \qquad \frac{c d}{e^t - 1 + c d} = \frac{c x}{1 - (1 - c)x}, \qquad \frac{c d(e^t - 1)}{(e^t - 1 + c d)^2} = \frac{c x(1 - x)}{(1 - (1 - c)x)^2}.$$
Defining the strictly positive unnormalized density on $(0, 1)$ (identical up to scale to $f_{\gamma, d}(x)$ of PR `#498`),
$$\tilde g_{\gamma, m, d}(x) := \frac{m}{\Gamma(\gamma)}\, f_{\gamma, d}(x) := \frac{m}{\Gamma(\gamma)}\,\frac{d}{d + (1 - d)x}\left(\log\!\left(1 + d\frac{1 - x}{x}\right)\right)^{\gamma - 1}, \tag{5.2}$$
setting $c = 1$ and $c = \rho$ yields the exact integral representation
$$(L_1, M_1, L_2, M_2) = \int_0^1 \tilde g_{\gamma, m, d}(x)\,\big(\phi_1(x),\, \phi_2(x),\, \phi_3(x),\, \phi_4(x)\big)\, dx, \tag{5.3}$$
with $(\gamma, m, d)$-independent kernels
$$\phi_1(x) = 1, \qquad \phi_2(x) = 1 - x, \qquad \phi_3(x) = \frac{\rho}{1 - (1 - \rho)x}, \qquad \phi_4(x) = \frac{\rho(1 - x)}{(1 - (1 - \rho)x)^2}. \tag{5.4}$$
Let $W_\rho(x) := (1 - (1 - \rho)x)^2 > 0$ on $(0, 1)$. Multiplying by $W_\rho(x)$ yields four polynomials of degree $\le 3$:
$$\phi_4 W_\rho = \rho(1 - x), \quad \phi_3 W_\rho = \rho(1 - (1 - \rho)x), \quad \phi_1 W_\rho = (1 - (1 - \rho)x)^2, \quad \phi_2 W_\rho = (1 - x)(1 - (1 - \rho)x)^2.$$
Since $\rho \in (0, 1)$, $\phi_3 W_\rho$ and $\phi_4 W_\rho$ span $\mathbb{R}_1[x]$ (their determinant is $\rho^3 > 0$), while $\phi_1 W_\rho$ has exact degree $2$ (leading coefficient $(1-\rho)^2 > 0$) and $\phi_2 W_\rho$ has exact degree $3$ (leading coefficient $-(1-\rho)^2 < 0$). Therefore,
$$\operatorname{span}\{\phi_1, \phi_2, \phi_3, \phi_4\} = \left\{\frac{Q(x)}{(1 - (1 - \rho)x)^2} : Q \in \mathbb{R}[x],\; \deg Q \le 3\right\}. \tag{5.5}$$
We now apply the Chebyshev sign-change lemma together with the sharp 3-zero theorems proved in PR `#498`:
1. *Global injectivity:* Suppose $(\gamma_1, m_1, d_1) \ne (\gamma_2, m_2, d_2)$ give the same $(L_1, M_1, L_2, M_2)$. If $(\gamma_1, d_1) = (\gamma_2, d_2)$, then $m_1 \ne m_2$ gives $L_1^{(1)} \ne L_1^{(2)}$, impossible. Thus $(\gamma_1, d_1) \ne (\gamma_2, d_2)$, and $h(x) := \tilde g_{\gamma_2, m_2, d_2}(x) - \tilde g_{\gamma_1, m_1, d_1}(x) \in L^1((0, 1))$ satisfies $\int_0^1 \phi_j(x) h(x)\,dx = 0$ ($j = 1, 2, 3, 4$). On $(0, 1)$, $h(x)$ has the exact same zeros and signs as $\Delta(x) = \log(f_{\gamma_2, d_2}(x)/f_{\gamma_1, d_1}(x)) - \log\frac{m_1\Gamma(\gamma_2)}{m_2\Gamma(\gamma_1)}$. By PR `#498` Theorem 2, $\Delta$ is continuous, non-zero, and has at most $3$ zeros in $(0, 1)$. Letting $0 < x_1 < \dots < x_s < 1$ ($s \le 3$) be its sign-change points and $Q(x) = \sigma \prod_{j=1}^s (x - x_j)$ so that $Q(x) h(x) \ge 0$ everywhere and $> 0$ a.e., (5.5) gives $0 = \int_0^1 \frac{Q(x)}{W_\rho(x)} h(x)\,dx > 0$, a contradiction.
2. *Everywhere full rank 3:* Fix $(\gamma, m, d) \in (0, \infty)^2 \times (0, 1]$ and any $(\alpha, \mu, \beta) \ne (0, 0, 0)$. If $(\alpha, \beta) = (0, 0)$, then $D L_1 = (\mu/m) L_1 \ne 0$. If $(\alpha, \beta) \ne (0, 0)$, differentiating (5.3) under the integral sign (justified by the exact $L^1$ envelope in PR `#498`, Section 5) gives $D_{(\alpha, \mu, \beta)}(L_1, M_1, L_2, M_2) = \int_0^1 \delta(x)\,\tilde g_{\gamma, m, d}(x)\,(\phi_1, \phi_2, \phi_3, \phi_4)\,dx$, where $\delta(x) = \alpha\partial_\gamma \log f_{\gamma, d}(x) + \beta\partial_d \log f_{\gamma, d}(x) + (\frac{\mu}{m} - \alpha\psi(\gamma))$. By PR `#498` Theorem 3, $\delta$ is continuous, non-zero, and has at most $3$ zeros in $(0, 1)$. By the exact same sign-change separation with $\frac{Q(x)}{W_\rho(x)} \in \operatorname{span}\{\phi_1, \dots, \phi_4\}$, $D_{(\alpha, \mu, \beta)}(L_1, M_1, L_2, M_2) \ne 0$. Thus $\operatorname{rank} D\Phi_C = 3$ everywhere. $\square$

**Theorem 3B (Sharpness: Universal Failure of the 3-Cell Design (C) Map).** *For every fixed $\rho \in (0, 1)$, consider the 3-cell Design (C) map $(\gamma, m, d) \mapsto (p_0(d), p_1(d), p_0(\rho d))$, whose Jacobian reduces (after eliminating $m$ via $L_1 = -\log p_0(d)$) to the $2 \times 2$ Jacobian $J(U_1, Q) := \partial_\gamma U_1\,\partial_d Q - \partial_d U_1\,\partial_\gamma Q$ of $U_1(\gamma, d) = U(\gamma, d)$ and $Q(\gamma, d) := L_2/L_1 = \frac{1 - H_\gamma(1 - \rho d)}{1 - H_\gamma(1 - d)}$. Then:*
1. *(Exact small-$\gamma$ sign at $d = 1$)* *As $\gamma \to 0^+$,*
   $$J(U_1, Q)(\gamma, 1) = \gamma \sum_{n=2}^\infty c_n (1 - \rho)^n + O(\gamma^2) < 0, \qquad c_n := (\log 2)\big((n+1)a_{n+1} - n a_n\big) - \log\!\left(\frac{9}{8}\right) a_n < 0 \;\; (\forall n \ge 2), \tag{5.6}$$
   *where $a_n := \log(1 + 1/n)$ (and the $n = 1$ term vanishes identically: $c_1 = 0$).*
2. *(Exact large-$\gamma$ sign for all $d \in (0, 1]$)* *As $\gamma \to \infty$, uniformly on compact subsets of $d \in (0, 1]$,*
   $$J(U_1, Q)(\gamma, d) = \rho (1 - \rho)^2 d^2 \log\!\left(\frac{4}{3}\right)\, 6^{-\gamma} + O(8^{-\gamma}) > 0. \tag{5.7}$$
3. *(Universal fold singularity)* *For every $\rho \in (0, 1)$, there exists $\gamma_{\mathrm{fold}}^{(C)}(1; \rho) \in (0, \infty)$ where $J(U_1, Q)(\gamma_{\mathrm{fold}}^{(C)}(1; \rho), 1) = 0$; hence local (and global) 3-cell identifiability fails in Design (C) for every $\rho \in (0, 1)$.*

*Proof.*
**(1)** For $u \in (0, 1]$, as $\gamma \to 0^+$ we have $q_n(\gamma) = n^{-\gamma} - (n+1)^{-\gamma} = \gamma a_n + O(\gamma^2)$ with $a_n = \log(1 + 1/n)$ (dominated by $\gamma/n$), so $H_\gamma(1 - u) = \gamma c_1(u) + O(\gamma^2)$ where $c_1(u) = \sum_{n=1}^\infty a_n (1-u)^n$, and $u H_\gamma'(1 - u) = \gamma g_1(u) + O(\gamma^2)$ where $g_1(u) = u \sum_{n=1}^\infty n a_n (1-u)^{n-1}$. Writing $w := 1 - \rho \in (0, 1)$, we have $g_1(1 - w) = (1-w)\sum_{n=1}^\infty n a_n w^{n-1} = \log 2 + \sum_{n=1}^\infty ((n+1)a_{n+1} - n a_n) w^n$. At $d = 1$:
- $U_1(\gamma, 1) = 1 - 2^{-\gamma}$, so $\partial_\gamma U_1(\gamma, 1) = \log 2 + O(\gamma)$.
- From (2.1)–(2.2), $\partial_d U_1(\gamma, 1) = 2\cdot 3^{-\gamma} - 2^{-\gamma} - 4^{-\gamma} = -\gamma\log(9/8) + O(\gamma^2)$.
- $Q(\gamma, 1) = 1 - H_\gamma(1 - \rho) = 1 - \gamma c_1(\rho) + O(\gamma^2)$, so $\partial_\gamma Q(\gamma, 1) = -c_1(\rho) + O(\gamma)$.
- Since $\partial_d \log(1 - H_\gamma(1 - u)) = U(\gamma, u)/d$, we have $\partial_d Q(\gamma, 1) = Q(\gamma, 1)(U(\gamma, \rho) - U(\gamma, 1)) = \gamma(g_1(\rho) - \log 2) + O(\gamma^2)$.

Combining gives $J(U_1, Q)(\gamma, 1) = \gamma\big[(\log 2)(g_1(\rho) - \log 2) - \log(9/8)\,c_1(\rho)\big] + O(\gamma^2) = \gamma \sum_{n=1}^\infty c_n w^n + O(\gamma^2)$. For $n = 1$, $c_1 = (\log 2)(2\log(3/2) - \log 2) - \log(9/8)\log 2 = 0$. For $n \ge 2$, let $f(x) := x\log(1 + 1/x)$; since $f''(x) = -\frac{1}{x(x+1)^2} < 0$, the mean value theorem gives
$$(n+1)a_{n+1} - n a_n = f(n+1) - f(n) < f'(n) = \int_0^1 \frac{1 - t}{(n + t)(n + 1)}\,dt < \frac{1}{2 n(n+1)}.$$
Meanwhile, Jensen's inequality on convex $t \mapsto (n + t)^{-1}$ gives $a_n = \int_0^1 \frac{dt}{n+t} > \frac{2}{2n+1}$. Therefore,
$$\frac{(n+1)a_{n+1} - n a_n}{a_n} < \frac{2n + 1}{4 n(n+1)} \le \frac{7}{48} < \frac{1}{6} < \frac{\log(9/8)}{\log 2} \qquad (\forall n \ge 3),$$
where $\frac{1}{6} < \frac{\log(9/8)}{\log 2}$ is the exact integer inequality $2 \cdot 8^6 = 524{,}288 < 531{,}441 = 9^6$. For the single remaining index $n = 2$, $(3 a_3 - 2 a_2)/a_2 = \frac{\log(256/243)}{\log(3/2)} < \frac{1}{6} < \frac{\log(9/8)}{\log 2}$ is the exact integer inequality $2 \cdot 256^6 = 562{,}949{,}953{,}421{,}312 < 617{,}673{,}396{,}283{,}947 = 3 \cdot 243^6$. Hence $c_n < 0$ for every $n \ge 2$, proving (5.6).

**(2)** From (2.1)–(2.2), as $\gamma \to \infty$ (with error terms differentiating term-by-term in $\gamma$ and $d$),
$$U_1(\gamma, d) = 1 - d\, 2^{-\gamma} - A(d)\, 3^{-\gamma} + O(4^{-\gamma}), \qquad A(d) := 2 d(1 - d),$$
$$\frac{Q(\gamma, d)}{\rho} = 1 + (1 - \rho) d\, 2^{-\gamma} + B(d)\, 3^{-\gamma} + O(4^{-\gamma}), \qquad B(d) := (1 - \rho) d\big(2 - (1 + \rho)d\big).$$
In $J(U_1, Q/\rho)$, the $4^{-\gamma}$ terms cancel identically because the $2^{-\gamma}$ terms are constant multiples of $d\,2^{-\gamma}$. The leading surviving term is $6^{-\gamma}$, with coefficient
$$(\log 2)\big[d B'(d) - (1 - \rho) d A'(d)\big] + (\log 3)\big[(1 - \rho) A(d) - B(d)\big] = 2(1 - \rho)^2 d^2 \log 2 - (1 - \rho)^2 d^2 \log 3 = (1 - \rho)^2 d^2 \log\!\left(\frac{4}{3}\right),$$
while all remaining products ($2^{-\gamma}\cdot 4^{-\gamma}$, $3^{-\gamma}\cdot 3^{-\gamma}$, etc.) are $O(8^{-\gamma})$. Multiplying by $\rho$ yields (5.7).

**(3)** By (5.6), (5.7), and the Intermediate Value Theorem, $J(U_1, Q)(\cdot, 1)$ vanishes at some $\gamma_{\mathrm{fold}}^{(C)}(1; \rho) \in (0, \infty)$ for every $\rho \in (0, 1)$. $\square$

---

## 6. Independent Verification Script (`python3 -I`, Standard Library Only)

The script below uses only the Python 3 standard library (`math`, `decimal`) and independently verifies:
1. **Theorem 1 (Design (A)):** Exact triangular Fisher identity $\|I_{A, \mathrm{tri}, 8} - I_{\text{1-plate}, 8}\|_\infty < 10^{-11}$, exact Loewner sandwich $I_{\text{1-plate}, 8} \preceq I_{A, \mathrm{sq}, 8} \preceq I_{\text{1-plate}, 16}$ at the `#6123` parameters, and exact block-diagonality / scalar $I_{\rho, M}$.
2. **Theorem 2 (Design (B)):** Exact nonparametric capture–recapture recovery $(a, b)$ and syzygy $C_{01}^2 C_{20} = C_{10}^2 C_{02}$ (for both Lea–Coulson and non-LC geometric/Poisson laws, including symmetric $a = b$ and boundary $a = 1$), exact boundary determinants (4.7) and (4.9), and exact 3-param vs 4-param Fisher information comparison at `#6123`/`#6238` parameters.
3. **Theorem 3 (Design (C)):** Exact integer inequalities for $c_n < 0$, small-$\gamma$ and large-$\gamma$ asymptotics (5.6)–(5.7), strict interlacing of all three $2 \times 2$ minor zeros $g_{\mathrm{zero}}(U_1, Q) < g_{\mathrm{zero}}(U_1, U_2) < g_{\mathrm{zero}}(U_2, Q)$, and an explicit 55-digit exact boundary-vs-interior 3-cell collision at $\rho = 0.5$ separated by the 4th cell $p_1(\rho d)$.

```python
import math
from decimal import Decimal, getcontext

getcontext().prec = 65


def dec_pow(base, exp):
    return (exp * base.ln()).exp()


def tanh_sinh_nodes(N=120, h=0.04):
    nodes = []
    for k in range(-N, N + 1):
        kh = k * h
        sh = math.sinh(kh)
        ch = math.cosh(kh)
        s = 0.5 * math.pi * sh
        if abs(s) > 300:
            continue
        if s >= 0:
            e = math.exp(-2.0 * s)
            v = 1.0 / (1.0 + e)
            omv = e / (1.0 + e)
        else:
            e = math.exp(2.0 * s)
            v = e / (1.0 + e)
            omv = 1.0 / (1.0 + e)
        w = 0.5 * h * 0.5 * math.pi * ch / (math.cosh(s) ** 2)
        if w > 1e-300 and v > 0 and omv > 0:
            nodes.append((v, omv, w))
    return nodes


NODES = tanh_sinh_nodes(120, 0.04)


def mellin_H_moments(gamma, u):
    invG = 1.0 / math.gamma(gamma)
    s0 = s1 = s2 = 0.0
    omu = 1.0 - u
    for x, omx, w in NODES:
        t = -math.log1p(-omx) if omx < 0.5 else -math.log(x)
        if t == 0.0:
            continue
        tg = (t ** (gamma - 1.0)) * w
        den = 1.0 - omu * x
        s0 += tg / den
        s1 += tg * omx / (den * den)
        s2 += tg * x * omx / (den * den * den)
    return (u * s0 * invG, s1 * invG, 2.0 * s2 * invG)


def one_plate_pmf(gamma, m, s, M):
    invG = 1.0 / math.gamma(gamma)
    oms = 1.0 - s
    c = [0.0] * (M + 1)
    for x, omx, w in NODES:
        t = -math.log1p(-omx) if omx < 0.5 else -math.log(x)
        if t == 0.0:
            continue
        tg = (t ** (gamma - 1.0)) * w
        den = 1.0 - oms * x
        inv_den = 1.0 / den
        c[0] += tg * s * inv_den
        term = tg * omx * s * inv_den * inv_den
        ratio = s * x * inv_den
        for k in range(1, M + 1):
            c[k] += term
            term *= ratio
    c = [m * invG * v for v in c]
    p = [0.0] * (M + 2)
    p[0] = math.exp(-c[0])
    for n in range(1, M + 1):
        p[n] = sum(k * c[k] * p[n - k] for k in range(1, n + 1)) / n
    p[M + 1] = max(0.0, 1.0 - sum(p[:M + 1]))
    return p


def design_A_tri_pmf(gamma, m, d, rho, M):
    s = d * (1.0 + rho)
    pS = one_plate_pmf(gamma, m, s, M)
    p1 = 1.0 / (1.0 + rho)
    p2 = rho / (1.0 + rho)
    probs = []
    for n in range(M + 1):
        for i in range(n + 1):
            probs.append(pS[n] * math.comb(n, i) * (p1 ** i) * (p2 ** (n - i)))
    probs.append(pS[M + 1])
    return probs


def design_A_sq_pmf(gamma, m, d, rho, M):
    s = d * (1.0 + rho)
    pS = one_plate_pmf(gamma, m, s, 2 * M)
    p1 = 1.0 / (1.0 + rho)
    p2 = rho / (1.0 + rho)
    probs = []
    tot = 0.0
    for i in range(M + 1):
        for j in range(M + 1):
            n = i + j
            val = pS[n] * math.comb(n, i) * (p1 ** i) * (p2 ** j)
            probs.append(val)
            tot += val
    probs.append(max(0.0, 1.0 - tot))
    return probs


def design_B_sq_pmf(gamma, m, a, b, M):
    u = a + b - a * b
    A1 = a * (1.0 - b)
    B1 = (1.0 - a) * b
    D1 = a * b
    invG = 1.0 / math.gamma(gamma)
    omu = 1.0 - u
    Rmax = 2 * M
    hc = [0.0] * (Rmax + 1)
    for x, omx, w in NODES:
        t = -math.log1p(-omx) if omx < 0.5 else -math.log(x)
        if t == 0.0:
            continue
        tg = (t ** (gamma - 1.0)) * w
        den = 1.0 - omu * x
        inv_den = 1.0 / den
        hc[0] += tg * u * inv_den
        term = tg * omx * inv_den * inv_den
        ratio = x * inv_den
        for r in range(1, Rmax + 1):
            hc[r] += term
            term *= ratio
    hc = [m * invG * v for v in hc]
    L = [[0.0] * (M + 1) for _ in range(M + 1)]
    L[0][0] = -hc[0]
    Qpow = [[0.0] * (M + 1) for _ in range(M + 1)]
    Qpow[0][0] = 1.0
    for r in range(1, Rmax + 1):
        newQ = [[0.0] * (M + 1) for _ in range(M + 1)]
        for i in range(M + 1):
            for j in range(M + 1):
                v = Qpow[i][j]
                if v == 0.0:
                    continue
                if i + 1 <= M:
                    newQ[i + 1][j] += v * A1
                if j + 1 <= M:
                    newQ[i][j + 1] += v * B1
                if i + 1 <= M and j + 1 <= M:
                    newQ[i + 1][j + 1] += v * D1
        Qpow = newQ
        hr = hc[r]
        for i in range(M + 1):
            for j in range(M + 1):
                if Qpow[i][j] != 0.0:
                    L[i][j] += hr * Qpow[i][j]
    P = [[0.0] * (M + 1) for _ in range(M + 1)]
    P[0][0] = math.exp(L[0][0])
    for j in range(1, M + 1):
        P[0][j] = sum(q * L[0][q] * P[0][j - q] for q in range(1, j + 1)) / j
    for i in range(1, M + 1):
        for j in range(M + 1):
            P[i][j] = sum(
                p * L[p][q] * P[i - p][j - q]
                for p in range(1, i + 1)
                for q in range(0, j + 1)
            ) / i
    probs = [P[i][j] for i in range(M + 1) for j in range(M + 1)]
    probs.append(max(0.0, 1.0 - sum(probs)))
    return probs


def fisher_mat(pmf_fn, log_params, eps=1e-5):
    k = len(log_params)
    p0 = pmf_fn([math.exp(v) for v in log_params])
    dp = []
    for j in range(k):
        pp = list(log_params); pp[j] += eps
        pm = list(log_params); pm[j] -= eps
        fp = pmf_fn([math.exp(v) for v in pp])
        fm = pmf_fn([math.exp(v) for v in pm])
        dp.append([(fp[i] - fm[i]) / (2.0 * eps) for i in range(len(p0))])
    I = [[0.0] * k for _ in range(k)]
    for i, pi in enumerate(p0):
        if pi <= 1e-300:
            continue
        invp = 1.0 / pi
        for a in range(k):
            for b in range(k):
                I[a][b] += dp[a][i] * dp[b][i] * invp
    return I


def inv_mat(M):
    n = len(M)
    A = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(M)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[piv] = A[piv], A[i]
        div = A[i][i]
        A[i] = [v / div for v in A[i]]
        for r in range(n):
            if r != i:
                f = A[r][i]
                A[r] = [A[r][c] - f * A[i][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def min_eig3(M):
    a, b, c = M[0]
    d, e, f = M[1]
    g, h, i = M[2]
    tr = a + e + i
    q = tr / 3.0
    p2 = (a - q) ** 2 + (e - q) ** 2 + (i - q) ** 2 + 2.0 * (b * b + c * c + f * f)
    p = math.sqrt(p2 / 6.0)
    if p == 0.0:
        return q
    B = [[(M[r][s] - (q if r == s else 0.0)) / p for s in range(3)] for r in range(3)]
    detB = (
        B[0][0] * (B[1][1] * B[2][2] - B[1][2] * B[2][1])
        - B[0][1] * (B[1][0] * B[2][2] - B[1][2] * B[2][0])
        + B[0][2] * (B[1][0] * B[2][1] - B[1][1] * B[2][0])
    )
    r = max(-1.0, min(1.0, detB / 2.0))
    phi = math.acos(r) / 3.0
    e1 = q + 2.0 * p * math.cos(phi)
    e3 = q + 2.0 * p * math.cos(phi + 2.0 * math.pi / 3.0)
    e2 = tr - e1 - e3
    return min(e1, e2, e3)


def H_series_dec(gamma, u, K=500):
    one = Decimal(1)
    if u == one:
        return one, one - dec_pow(Decimal(2), -gamma)
    omu = one - u
    s0 = s1 = pw_prev = one
    for k in range(1, K + 1):
        pw = pw_prev * omu
        kp1_mg = dec_pow(Decimal(k + 1), -gamma)
        t0 = pw * kp1_mg
        t1 = (pw - Decimal(k) * u * pw_prev) * kp1_mg
        s0 += t0
        s1 += t1
        pw_prev = pw
        if abs(t0) < Decimal("1e-62") and abs(t1) < Decimal("1e-62"):
            break
    return u * s0, u * s1


# ==============================================================================
# Section 1: Theorem 1 — Design (A) exact sufficiency, sandwich, block-diagonal
# ==============================================================================
print("=== Section 1: Theorem 1 (Design A) ===")
d_a, rho_a = 0.6, 0.5
s_a = d_a * (1.0 + rho_a)
lp = [0.0, 0.0, math.log(d_a)]
IA_tri = fisher_mat(lambda v: design_A_tri_pmf(v[0], v[1], v[2], rho_a, 8), lp)
I1_8 = fisher_mat(lambda v: one_plate_pmf(v[0], v[1], v[2] * (1.0 + rho_a), 8), lp)
IA_sq = fisher_mat(lambda v: design_A_sq_pmf(v[0], v[1], v[2], rho_a, 8), lp)
I1_16 = fisher_mat(lambda v: one_plate_pmf(v[0], v[1], v[2] * (1.0 + rho_a), 16), lp)

max_tri_err = max(abs(IA_tri[r][c] - I1_8[r][c]) for r in range(3) for c in range(3))
assert max_tri_err < 1e-10
diff_lo = [[IA_sq[r][c] - I1_8[r][c] for c in range(3)] for r in range(3)]
diff_hi = [[I1_16[r][c] - IA_sq[r][c] for c in range(3)] for r in range(3)]
assert min_eig3(diff_lo) > 0.0 and min_eig3(diff_hi) > 0.0

# Verify exact 4x4 block-diagonality in (log gamma, log m, log s, log rho)
IA_4 = fisher_mat(
    lambda v: design_A_tri_pmf(v[0], v[1], v[2] / (1.0 + v[3]), v[3], 8),
    [0.0, 0.0, math.log(s_a), math.log(rho_a)],
)
max_off_block = max(abs(IA_4[r][3]) for r in range(3))
pS_8 = one_plate_pmf(1.0, 1.0, s_a, 8)
I_rho_exact = (rho_a / ((1.0 + rho_a) ** 2)) * sum(n * pS_8[n] for n in range(9))
assert max_off_block < 1e-10
assert abs(IA_4[3][3] - I_rho_exact) < 1e-9
print(
    f"PASS: |I_A_tri - I_1plate|={max_tri_err:.2e}, sandwich eigs=({min_eig3(diff_lo):.2e}, {min_eig3(diff_hi):.2e}), "
    f"off-block={max_off_block:.2e}, I_rho err={abs(IA_4[3][3] - I_rho_exact):.2e}"
)

# ==============================================================================
# Section 2: Theorem 2 — Design (B) capture-recapture & 3-param vs 4-param Fisher
# ==============================================================================
print("\n=== Section 2: Theorem 2 (Design B) ===")
# 2A: Test on Lea-Coulson (interior, symmetric, boundary) and non-LC geometric law H(z) = (1-q)z/(1-qz)
test_cases = [
    ("LC interior", lambda u: mellin_H_moments(0.5, u), 1.2, 0.9, 0.45),
    ("LC symmetric", lambda u: mellin_H_moments(1.0, u), 1.0, 0.7, 0.7),
    ("LC boundary a=1", lambda u: mellin_H_moments(2.3, u), 1.5, 1.0, 0.4),
    ("LC boundary a=b=1", lambda u: mellin_H_moments(1.5, u), 0.8, 1.0, 1.0),
    (
        "Geometric q=0.6",
        lambda u: (
            u / (0.4 + 0.6 * u),
            0.4 / ((0.4 + 0.6 * u) ** 2),
            2.0 * 0.4 * 0.6 / ((0.4 + 0.6 * u) ** 3),
        ),
        1.3,
        0.8,
        0.35,
    ),
    ("Pure Poisson H(z)=z", lambda u: (u, 1.0, 0.0), 2.0, 0.85, 0.55),
]
for name, Hfn, m, a, b in test_cases:
    u = a + b - a * b
    one_m_H, Hp, Hpp = Hfn(u)
    p00 = math.exp(-m * one_m_H)
    A1, B1, D1 = a * (1.0 - b), (1.0 - a) * b, a * b
    p10 = p00 * m * A1 * Hp
    p01 = p00 * m * B1 * Hp
    p11 = p00 * (m * D1 * Hp + m * A1 * B1 * Hpp + (m * A1 * Hp) * (m * B1 * Hp))
    p20 = p00 * (0.5 * m * A1 * A1 * Hpp + 0.5 * (m * A1 * Hp) ** 2)
    p02 = p00 * (0.5 * m * B1 * B1 * Hpp + 0.5 * (m * B1 * Hp) ** 2)
    C10, C01 = p10 / p00, p01 / p00
    C11 = (p11 * p00 - p10 * p01) / (p00 * p00)
    C20 = (2.0 * p20 * p00 - p10 * p10) / (p00 * p00)
    C02 = (2.0 * p02 * p00 - p01 * p01) / (p00 * p00)
    syz = abs(C01 * C01 * C20 - C10 * C10 * C02)
    Dcr = C11 - math.sqrt(max(0.0, C20 * C02))
    a_rec = Dcr / (Dcr + C01)
    b_rec = Dcr / (Dcr + C10)
    assert syz < 1e-14 and abs(a_rec - a) < 1e-14 and abs(b_rec - b) < 1e-14
    print(f"  {name:20s}: err_a={abs(a_rec-a):.2e}, err_b={abs(b_rec-b):.2e}, syzygy={syz:.2e}")

# 2A-boundary: Verify exact closed-form boundary determinants (4.7) and (4.9)
def det_mat(M):
    n = len(M)
    A = [row[:] for row in M]
    det = 1.0
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(A[r][i]))
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        det *= A[i][i]
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for c in range(i, n):
                A[r][c] -= f * A[i][c]
    return det

def phi4_B(g, m, a, b):
    u = a + b - a * b
    one_m_H, Hp, Hpp = mellin_H_moments(g, u)
    p00 = math.exp(-m * one_m_H)
    A1, B1, D1 = a * (1.0 - b), (1.0 - a) * b, a * b
    p10 = p00 * m * A1 * Hp
    p01 = p00 * m * B1 * Hp
    p11 = p00 * (m * D1 * Hp + m * A1 * B1 * Hpp + (m * A1 * Hp) * (m * B1 * Hp))
    return [p00, p10, p01, p11]

h_fd = 1e-6
g0, m0, b0 = 1.3, 1.1, 0.45
f0 = phi4_B(g0, m0, 1.0, b0)
J4 = [[0.0] * 4 for _ in range(4)]
fgp, fgm = phi4_B(g0 + h_fd, m0, 1.0, b0), phi4_B(g0 - h_fd, m0, 1.0, b0)
fmp, fmm = phi4_B(g0, m0 + h_fd, 1.0, b0), phi4_B(g0, m0 - h_fd, 1.0, b0)
fam = phi4_B(g0, m0, 1.0 - h_fd, b0)
fbp, fbm = phi4_B(g0, m0, 1.0, b0 + h_fd), phi4_B(g0, m0, 1.0, b0 - h_fd)
for r in range(4):
    J4[r][0] = (fgp[r] - fgm[r]) / (2.0 * h_fd)
    J4[r][1] = (fmp[r] - fmm[r]) / (2.0 * h_fd)
    J4[r][2] = (f0[r] - fam[r]) / h_fd
    J4[r][3] = (fbp[r] - fbm[r]) / (2.0 * h_fd)
q1_g0 = 1.0 - 2.0 ** (-g0)
det4_exact = math.exp(-4.0 * m0) * (m0 ** 3) * b0 * (q1_g0 ** 2) * (2.0 ** (-g0)) * math.log(2.0)
assert abs(abs(det_mat(J4)) - det4_exact) / det4_exact < 1e-5

rho0 = 0.45
f3_0 = phi4_B(g0, m0, 1.0, rho0)[:3]
J3 = [[0.0] * 3 for _ in range(3)]
f3gp, f3gm = phi4_B(g0 + h_fd, m0, 1.0, rho0)[:3], phi4_B(g0 - h_fd, m0, 1.0, rho0)[:3]
f3mp, f3mm = phi4_B(g0, m0 + h_fd, 1.0, rho0)[:3], phi4_B(g0, m0 - h_fd, 1.0, rho0)[:3]
f3dm = phi4_B(g0, m0, 1.0 - h_fd, rho0 * (1.0 - h_fd))[:3]
for r in range(3):
    J3[r][0] = (f3gp[r] - f3gm[r]) / (2.0 * h_fd)
    J3[r][1] = (f3mp[r] - f3mm[r]) / (2.0 * h_fd)
    J3[r][2] = (f3_0[r] - f3dm[r]) / h_fd
det3_exact = math.exp(-3.0 * m0) * (m0 ** 2) * rho0 * (1.0 - rho0) * q1_g0 * (2.0 ** (-g0)) * math.log(2.0)
assert abs(abs(det_mat(J3)) - det3_exact) / det3_exact < 1e-5
print(
    f"PASS Boundary dets: rel_err(4.7)={abs(abs(det_mat(J4))-det4_exact)/det4_exact:.2e}, "
    f"rel_err(4.9)={abs(abs(det_mat(J3))-det3_exact)/det3_exact:.2e}"
)

# 2B: Verify Fisher info with known rho vs completely free (a, b) at N = 250 (#6123/#6238)
N = 250
IB_3 = fisher_mat(
    lambda v: design_B_sq_pmf(v[0], v[1], v[2], 0.5 * v[2], 8),
    [0.0, 0.0, math.log(0.9)],
)
IB_4 = fisher_mat(
    lambda v: design_B_sq_pmf(v[0], v[1], v[2], v[3], 8),
    [0.0, 0.0, math.log(0.9), math.log(0.45)],
)
IB_sym = fisher_mat(
    lambda v: design_B_sq_pmf(v[0], v[1], v[2], v[3], 8),
    [0.0, 0.0, math.log(0.7), math.log(0.7)],
)
V3, V4, Vsym = inv_mat(IB_3), inv_mat(IB_4), inv_mat(IB_sym)
sd3 = [math.sqrt(V3[k][k] / N) for k in range(3)]
sd4 = [math.sqrt(V4[k][k] / N) for k in range(4)]
sdsym = [math.sqrt(Vsym[k][k] / N) for k in range(4)]
assert abs(sd3[0] - sd4[0]) < 1e-4 and abs(sd3[1] - sd4[1]) < 1e-4
print(
    f"PASS Fisher (N=250, 9x9+rest): known-rho sd(log g,m,d)=({sd3[0]:.4f},{sd3[1]:.4f},{sd3[2]:.4f}) | "
    f"free-(a,b) sd(log g,m,a,b)=({sd4[0]:.4f},{sd4[1]:.4f},{sd4[2]:.4f},{sd4[3]:.4f}) | "
    f"sym(0.7,0.7) sd(log g)={sdsym[0]:.4f}"
)

# ==============================================================================
# Section 3: Theorem 3 — Design (C) asymptotics, minor interlacing, 55-digit collision
# ==============================================================================
print("\n=== Section 3: Theorem 3 (Design C) ===")
# 3A: Exact integer inequalities for small-gamma proof
assert 2 * (8 ** 6) < 9 ** 6
assert 2 * (256 ** 6) < 3 * (243 ** 6)

# 3B: Small-gamma and large-gamma asymptotics of J(U1, Q)
def UQ_dec(g, d, rho):
    h1, hp1 = H_series_dec(g, d)
    h2, _ = H_series_dec(g, rho * d)
    return hp1 / h1, h2 / h1

eps_d = Decimal("1e-12")
for rho_s, d_s in [("0.5", "1"), ("0.2", "0.8")]:
    rho = Decimal(rho_s); d = Decimal(d_s); g = Decimal("25")
    U0, Q0 = UQ_dec(g, d, rho)
    Ug_p, Qg_p = UQ_dec(g + eps_d, d, rho)
    Ug_m, Qg_m = UQ_dec(g - eps_d, d, rho)
    Ud_m, Qd_m = UQ_dec(g, d - eps_d, rho)
    J = ((Ug_p - Ug_m) / (2 * eps_d)) * ((Q0 - Qd_m) / eps_d) - ((U0 - Ud_m) / eps_d) * ((Qg_p - Qg_m) / (2 * eps_d))
    asym = rho * ((1 - rho) ** 2) * (d ** 2) * (Decimal(4) / Decimal(3)).ln() * dec_pow(Decimal(6), -g)
    ratio = float(J / asym)
    assert abs(ratio - 1.0) < 0.01
    print(f"  Large-gamma (g=25, rho={rho_s}, d={d_s}): J/asym = {ratio:.6f}")

rho = Decimal("0.5"); g = Decimal("1e-4"); ep = Decimal("1e-9")
U0, Q0 = UQ_dec(g, Decimal(1), rho)
Ug_p, Qg_p = UQ_dec(g + ep, Decimal(1), rho)
Ug_m, Qg_m = UQ_dec(g - ep, Decimal(1), rho)
Ud_m, Qd_m = UQ_dec(g, Decimal(1) - ep, rho)
J_sm = ((Ug_p - Ug_m) / (2 * ep)) * ((Q0 - Qd_m) / ep) - ((U0 - Ud_m) / ep) * ((Qg_p - Qg_m) / (2 * ep))
ln2, ln98 = Decimal(2).ln(), (Decimal(9) / Decimal(8)).ln()
coeff = Decimal(0); pw = Decimal(1) - rho
for n in range(1, 300):
    an = (Decimal(n + 1) / Decimal(n)).ln()
    an1 = (Decimal(n + 2) / Decimal(n + 1)).ln()
    cn = ln2 * (Decimal(n + 1) * an1 - Decimal(n) * an) - ln98 * an
    if n == 1:
        assert abs(cn) < Decimal("1e-60")
    else:
        assert cn < 0
    coeff += cn * pw
    pw *= Decimal(1) - rho
assert abs(float(J_sm / (g * coeff)) - 1.0) < 1e-3
print(f"  Small-gamma (g=1e-4, rho=0.5, d=1): J/(g*coeff) = {float(J_sm / (g * coeff)):.6f}")

# 3B-interlace: Verify strict interlacing g_zero(U1, Q) < g_zero(U1, U2) < g_zero(U2, Q) at rho = 0.5, d = 1
def minors_C_d1(gv, rv):
    eg = gv * 1e-6; ed = 1e-6
    h1p, hp1p, _ = mellin_H_moments(gv + eg, 1.0)
    h1m, hp1m, _ = mellin_H_moments(gv - eg, 1.0)
    h2p, hp2p, _ = mellin_H_moments(gv + eg, rv)
    h2m, hp2m, _ = mellin_H_moments(gv - eg, rv)
    h10, hp10, _ = mellin_H_moments(gv, 1.0)
    h20, hp20, _ = mellin_H_moments(gv, rv)
    h1d, hp1d, _ = mellin_H_moments(gv, 1.0 - ed)
    h2d, hp2d, _ = mellin_H_moments(gv, rv * (1.0 - ed))
    U1g = (hp1p / h1p - hp1m / h1m) / (2.0 * eg)
    U2g = (rv * hp2p / h2p - rv * hp2m / h2m) / (2.0 * eg)
    Qg = (h2p / h1p - h2m / h1m) / (2.0 * eg)
    U1d = (hp10 / h10 - (1.0 - ed) * hp1d / h1d) / ed
    U2d = (rv * hp20 / h20 - rv * (1.0 - ed) * hp2d / h2d) / ed
    Qd = (h20 / h10 - h2d / h1d) / ed
    return U1g * Qd - U1d * Qg, U1g * U2d - U1d * U2g, U2g * Qd - U2d * Qg

def bisect_minor(idx, rv, lo=2.0, hi=4.0):
    flo = minors_C_d1(lo, rv)[idx]
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if flo * minors_C_d1(mid, rv)[idx] <= 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)

r_U1Q, r_U1U2, r_U2Q = bisect_minor(0, 0.5), bisect_minor(1, 0.5), bisect_minor(2, 0.5)
assert r_U1Q < r_U1U2 < r_U2Q
print(f"  Interlacing (rho=0.5, d=1): g(U1,Q)={r_U1Q:.6f} < g(U1,U2)={r_U1U2:.6f} < g(U2,Q)={r_U2Q:.6f}")

# 3C: Verify 55-digit exact boundary-vs-interior 3-cell Design (C) collision at rho = 0.5
g1 = Decimal("3.5"); m1 = Decimal("1"); rho = Decimal("0.5")
h1_t, hp1_t = H_series_dec(g1, Decimal(1))
h2_t, hp2_t = H_series_dec(g1, rho)
U1_t, Q_t = hp1_t / h1_t, h2_t / h1_t

g = Decimal("2.738316387667")
d = Decimal("0.382478203684")
eps_n = Decimal("1e-25")
for _ in range(8):
    h1, hp1 = H_series_dec(g, d)
    h2, _ = H_series_dec(g, rho * d)
    f1, f2 = hp1 / h1 - U1_t, h2 / h1 - Q_t
    if abs(f1) < Decimal("1e-58") and abs(f2) < Decimal("1e-58"):
        break
    h1g, hp1g = H_series_dec(g + eps_n, d)
    h2g, _ = H_series_dec(g + eps_n, rho * d)
    h1d, hp1d = H_series_dec(g, d + eps_n)
    h2d, _ = H_series_dec(g, rho * (d + eps_n))
    J11 = (hp1g / h1g - hp1 / h1) / eps_n
    J21 = (h2g / h1g - h2 / h1) / eps_n
    J12 = (hp1d / h1d - hp1 / h1) / eps_n
    J22 = (h2d / h1d - h2 / h1) / eps_n
    det = J11 * J22 - J12 * J21
    g -= (J22 * f1 - J12 * f2) / det
    d -= (-J21 * f1 + J11 * f2) / det

h1_2, hp1_2 = H_series_dec(g, d)
h2_2, hp2_2 = H_series_dec(g, rho * d)
m2 = m1 * h1_t / h1_2
p0_1_t, p1_1_t = (-m1 * h1_t).exp(), (-m1 * h1_t).exp() * m1 * hp1_t
p0_2_t, p1_2_t = (-m1 * h2_t).exp(), (-m1 * h2_t).exp() * m1 * hp2_t
p0_1_2, p1_1_2 = (-m2 * h1_2).exp(), (-m2 * h1_2).exp() * m2 * hp1_2
p0_2_2, p1_2_2 = (-m2 * h2_2).exp(), (-m2 * h2_2).exp() * m2 * hp2_2

e0, e1, e2 = abs(p0_1_t - p0_1_2), abs(p1_1_t - p1_1_2), abs(p0_2_t - p0_2_2)
sep = abs(p1_2_t - p1_2_2)
assert e0 < Decimal("1e-57") and e1 < Decimal("1e-57") and e2 < Decimal("1e-57")
assert sep > Decimal("2e-5")
print(
    f"PASS 55-digit Design (C) 3-cell collision: (3.5, 1, 1) <-> ({str(g)[:14]}, {str(m2)[:14]}, {str(d)[:14]}), "
    f"3-cell max err={max(e0, e1, e2):.2e}, 4th-cell separation |Delta p1(rho*d)|={sep:.4e}"
)
print("\nALL VERIFICATION CHECKS PASSED.")
```
