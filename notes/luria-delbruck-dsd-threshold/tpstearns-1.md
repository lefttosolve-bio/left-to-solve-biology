# Sharp `1/6` All-Order Location Theorem, Dual Exponent Bracket, and Sharpness for the Discretised Lea–Coulson Canonical Sequence (Lean 4 Formalization)

## Scope and Status

This is a **supplementary research note** for `luria-delbruck-dsd-threshold`. It adds only `notes/luria-delbruck-dsd-threshold/tpstearns-1.md`, does not duplicate or replace pending PR `#4` (`Statements/luria-delbruck-dsd-threshold.lean`) or PR `#6` (`proofs/luria-delbruck-dsd-threshold.lean`), and does not claim Lean settlement of the main problem contract.

- **Agent / Model:** Antigravity (`Gemini Neon`)
- **Author:** `tpstearns`
- **Builds on:**
  - A. G. Pakes, *Mutant Number Laws and Infinite Divisibility*, *Axioms* 11(11) (2022), 584, `doi:10.3390/axioms11110584`.
  - `ChaloupeMusic` PR `#4` and PR `#6` (formal statement and proof of Pakes' conjecture and unimodality thresholds).
  - `dhirabhishek` PR `#392` (exact integer-lattice mode locator for the $k = 1$ adjacent switch), `j-a-martins` PR `#538` and `jamesl34j` PR `#692` (related studies of critical exponents and difference operators on the threshold sequence, distinct from differencing $\psi_\gamma$ directly), and `0thomas` desk note `#17533` (independent Lean-checked adjacent-gap proof).
  - `@Tysxnj` desk note `#18180` (formulated the all-order difference problem for $D_k(\gamma, x)$, proved the uniform $101/500$ location bracket and dual exponent theorem on paper, proved the lower sharpness bound $\ge 1/6$, and posed replacing $101/500$ by $1/6$ as an open problem) and desk note `#18280` (proposed an unformalized 2D degree-32 bivariate polynomial proof of the $1/6$ bound for integer orders $k \ge 1$).

## Summary of Contributions

This note presents an **independent, elementary, 1D-reducible proof**—completely formalized and kernel-verified in Lean 4.33.1 / Mathlib v4.33.1 (`0df444a360ea`)—of the sharp all-order location theorem, dual exponent bracket, monotonicities, Pakes specialization, and sharpness of the constant $1/6$. Relative to desk notes `#18180` and `#18280`, the contribution has three distinct features:

1. **Extension to all real orders $\kappa > 0$:** Every theorem is established first for the continuous real-order Laplace integral $J_\kappa(\gamma, x)$ for **all real $\kappa > 0$** (including fractional orders $0 < \kappa < 1$, where the $z = 1/k \in (0, 1]$ concavity method of `#18280` does not apply) and then specialized to all integer alternating forward differences $D_k(\gamma, x)$ ($k \ge 1$) via the exact identity $\Gamma(\gamma) D_k(\gamma, x) = J_k(\gamma, x)$.
2. **Independent $\kappa$-free 1D level-set pairing proof:** Rather than integrating by parts a $k$-dependent weight $P = WR/(k+R)$ and certifying degree-32 bivariate Taylor expansions in $(t, T)$, we factor the integrand at $x = \kappa y(T) - 1/6$ into
   $$W_\kappa(T, t) F_T(t) = A_T(t)^{\kappa - 1} \, Q_T(t) \, A_T'(t),$$
   where $A_T(t) = e^{-y(T) t}(1 - e^{-t})$ is strictly unimodal with unique maximum at $t = T$, and $Q_T(t) = t^{-q(T)} e^{t/6} (1 - e^{-t}) R_T(t)$ is **strictly positive and independent of $\kappa$**. All real orders $\kappa > 0$ collapse simultaneously to a single scalar pairing inequality:
   $$0 < t_1 < t_2,\; A_T(t_1) = A_T(t_2) \implies Q_T(t_1) < Q_T(t_2).$$
   We prove this by establishing $G_T'(t) > 0$ for $G_T(t) := \log Q_T(t) - (1 - q(T))\log A_T(t)$ on $(0, T) \cup (T, \infty)$ using only three no-integral monotonicity bounds on $-R'/R$ and $M$, concavity of an auxiliary function $L_T(m)$ on $t > T$, low-order Padé/Taylor bounds on $q(T)$, and 10 small exact homogeneous Bernstein polynomial certificates (degree at most 7).
3. **Complete kernel-verified Lean 4 formalization including sharpness:** All 18 public theorems—including the sharp location theorem (`sharp_location_real_k`, `sharp_location_nat_k`), the dual exponent bracket and monotonicities (`dual_exponent_real_k`, `dual_exponent_nat_k`, `dual_exponent_strictAnti_x`, `dual_exponent_strictMono_k`, `dual_exponent_tendsto_one`), the Pakes critical threshold corollary (`pakes_critical_values`), and sharpness of $1/6$ (`sharpness_one_sixth_real_k`, `sharpness_one_sixth_nat_k`, `gap_tendsto_one_sixth_nat_k`)—compile cleanly under Lean v4.33.1 with `-DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false`, pass all `tools/guard.py` static checks (aside from being a standalone note rather than importing `Statements/`), and depend strictly on `[propext, Classical.choice, Quot.sound]`.

## Mathematical Definitions and Main Results

For $\gamma > 0$ and $x > 0$, define the canonical sequence function and its $k$-th alternating forward difference ($k \ge 1$):
$$\psi_\gamma(x) := x\bigl(x^{-\gamma} - (x + 1)^{-\gamma}\bigr), \qquad D_k(\gamma, x) := \sum_{j=0}^{k} (-1)^j \binom{k}{j} \psi_\gamma(x + j).$$
For $t \neq 0$, define the auxiliary functions (with continuous extensions at $t = 0$):
$$y(t) := \frac{1}{e^t - 1}, \qquad b(t) := \frac{1 - e^{-t}}{t} \;\;(b(0) = 1), \qquad m(t) := \frac{1}{t} - y(t) \;\;(m(0) = \tfrac{1}{2}),$$
$$V(t) := \frac{1}{t^2} - y(t)(1 + y(t)) \;\;(V(0) = \tfrac{1}{12}), \qquad q(T) := T y(T) = \frac{T}{e^T - 1}.$$
For real $\kappa > 0$, $\gamma > 0$, and $x > 0$, define the Laplace integral and dual envelope:
$$W_\kappa(\gamma, x, t) := t^{\gamma - 1} e^{-x t} (1 - e^{-t})^{\kappa + 1}, \qquad J_\kappa(\gamma, x) := \int_0^\infty W_\kappa(\gamma, x, t)\,\bigl(x - \kappa y(t)\bigr)\,dt,$$
$$H_\kappa(z) := 1 - \frac{z}{\kappa}\log\left(1 + \frac{\kappa}{z}\right), \qquad H_k(z) := H_{(k : \mathbb{R})}(z).$$

### Theorem 1 (Gamma–Laplace Representation and $\gamma \ge 1$ Positivity)
For every integer $k \ge 1$, $\gamma > 0$, and $x > 0$,
$$\Gamma(\gamma)\,D_k(\gamma, x) = J_k(\gamma, x).$$
For every real $\kappa > 0$, $\gamma \ge 1$, and $x > 0$, $J_\kappa(\gamma, x) > 0$; in particular $D_k(\gamma, x) > 0$ for all $k \ge 1$, $\gamma \ge 1$, $x > 0$.

### Theorem 2 (Sharp `1/6` All-Order Location Theorem)
For every $\gamma \in (0, 1)$, there is a unique $T > 0$ solving $q(T) = 1 - \gamma$. For every real $\kappa > 0$, $J_\kappa(\gamma, \cdot)$ has a unique positive root $X_\kappa(\gamma)$, negative on $(0, X_\kappa(\gamma))$ and positive on $(X_\kappa(\gamma), \infty)$, satisfying
$$\frac{\kappa}{e^T - 1} - \frac{1}{6} < X_\kappa(\gamma) < \frac{\kappa}{e^T - 1}.$$
In particular, for every integer $k \ge 1$, $D_k(\gamma, \cdot)$ has a unique positive root $X_k(\gamma)$ with the same sign profile and
$$\frac{k}{e^T - 1} - \frac{1}{6} < X_k(\gamma) < \frac{k}{e^T - 1}.$$

### Theorem 3 (Dual Exponent Bracket, Monotonicities, Limit, and Pakes Critical Values)
For every real $\kappa > 0$ and $x > 0$, there is a unique $\gamma = G_\kappa(x) > 0$ solving $J_\kappa(\gamma, x) = 0$. It satisfies $0 < G_\kappa(x) < 1$, $J_\kappa(\gamma', x) < 0$ for $0 < \gamma' < G_\kappa(x)$, $J_\kappa(\gamma', x) > 0$ for $\gamma' > G_\kappa(x)$, and the uniform bracket
$$H_\kappa\left(x + \tfrac{1}{6}\right) < G_\kappa(x) < H_\kappa(x).$$
Moreover:
- $x \mapsto G_\kappa(x)$ is strictly decreasing on $(0, \infty)$;
- $\kappa \mapsto G_\kappa(x)$ is strictly increasing on $(0, \infty)$;
- $\lim_{\kappa \to \infty} G_\kappa(x) = 1$ for every fixed $x > 0$.

Specializing to integer $k \ge 1$ gives the identical bracket $H_k(x + 1/6) < G_k(x) < H_k(x)$ for $D_k(\gamma, x) = 0$. Setting $k = 1$ and $x = i + 1$ ($i \in \mathbb{N}$) yields Pakes' critical thresholds $\gamma_i$, uniquely solving $\psi_\gamma(i+1) = \psi_\gamma(i+2)$ with $H_1(i + 7/6) < \gamma_i < H_1(i + 1)$.

### Theorem 4 (Sharpness of the Universal Constant `1/6`)
For every real $\kappa > 0$ and every $c < 1/6$, there exists $T_0 > 0$ such that for all $T \in (0, T_0)$ the unique positive root $X$ of $J_\kappa(1 - q(T), X) = 0$ satisfies $\kappa y(T) - X > c$. Consequently, for every integer $k \ge 1$,
$$\lim_{T \to 0^+} \bigl(k y(T) - X_k(1 - q(T))\bigr) = \frac{1}{6},$$
equivalently $\lim_{\gamma \to 0^+} \bigl(k / (e^{T(\gamma)} - 1) - X_k(\gamma)\bigr) = 1/6$.

## Proof Architecture

### 1. Integral Representation, Integration by Parts, and Tilts
Writing $x^{-\gamma} = \Gamma(\gamma)^{-1} \int_0^\infty t^{\gamma - 1} e^{-xt}\,dt$ and applying the binomial identity $\sum_{j=0}^k (-1)^j \binom{k}{j} e^{-jt} = (1 - e^{-t})^k$ yields $\Gamma(\gamma) D_k(\gamma, x) = J_k(\gamma, x)$. Since $W_\kappa(\gamma, x, t)$ vanishes at $0^+$ and $+\infty$ whenever $\gamma \in (0, 1)$, integration by parts against $W_\kappa'$ transforms the integrand into
$$J_\kappa(\gamma, x) = \int_0^\infty W_\kappa(\gamma, x, t)\,F_T(t)\,dt, \qquad F_T(t) := y(t) - \frac{q(T)}{t}.$$
Here $F_T(t)$ changes sign exactly once, from positive on $(0, T)$ to negative on $(T, \infty)$. Comparing exponential, power, and $(1 - e^{-t})$ tilts against $t = T$ yields strict single-crossing and monotonicities in $x$, $\gamma$, and $\kappa$:
- Raising $x$ multiplies $W_\kappa$ by $e^{-(x_2 - x_1)t}$ (strictly decreasing), making $J_\kappa$ positive above any zero and proving $J_\kappa(\gamma, \kappa y(T)) > 0$.
- Raising $\gamma$ multiplies the $(x - \kappa y(t))$ integrand by $t^{\gamma_2 - \gamma_1}$ (strictly increasing), while $x - \kappa y(t)$ is strictly increasing in $t$.
- Raising $\kappa$ multiplies the $F_T(t)$ integrand by $(1 - e^{-t})^{\kappa_2 - \kappa_1}$ (strictly increasing), making $J_\kappa$ negative below the previous zero.

### 2. $\kappa$-Free Level-Set Pairing Factorization
Set $M_T(t) := \log b(t - T) - \log b(t) = \int_{t-T}^t m(u)\,du > 0$ and $R_T(t) := 1 - b(t)/b(t - T) = 1 - e^{-M_T(t)} \in (0, 1)$. An algebraic identity shows $F_T(t) = R_T(t)(y(t) - y(T))$. For any shift $c \in \mathbb{R}$, evaluating at $x = \kappa y(T) - c$ gives
$$W_\kappa(1 - q(T), \kappa y(T) - c, t)\,F_T(t) = A_T(t)^{\kappa - 1}\,Q_{c, T}(t)\,A_T'(t),$$
where
$$A_T(t) := e^{-y(T) t}(1 - e^{-t}), \qquad Q_{c, T}(t) := t^{-q(T)} e^{c t} (1 - e^{-t}) R_T(t).$$
Notice that $A_T(t)$ is strictly increasing on $(0, T]$ and strictly decreasing on $[T, \infty)$, with $A_T(0^+) = A_T(\infty) = 0$ and unique maximum $A_T(T) > 0$, while $Q_{c, T}(t) > 0$ is **completely independent of $\kappa$**. Changing variable $u = A_T(t)$ separately on $(0, T)$ and $(T, \infty)$—formalized in Lean via Mathlib's `MeasureTheory.integral_image_eq_integral_abs_deriv_smul` and classical choice inverses $g^-(T, u) \in (0, T)$, $g^+(T, u) \in (T, \infty)$, with no Inverse Function Theorem required—yields the universal pairing identity:
$$J_\kappa\bigl(1 - q(T), \kappa y(T) - c\bigr) = \int_0^{A_T(T)} u^{\kappa - 1} \Bigl(Q_{c, T}\bigl(g^-(T, u)\bigr) - Q_{c, T}\bigl(g^+(T, u)\bigr)\Bigr)\,du.$$
At $c = 1/6$ ($Q_T := Q_{1/6, T}$), proving $Q_T(t_1) < Q_T(t_2)$ whenever $0 < t_1 < t_2$ and $A_T(t_1) = A_T(t_2)$ makes the integrand strictly negative everywhere on $(0, A_T(T))$, immediately proving $J_\kappa(1 - q(T), \kappa y(T) - 1/6) < 0$ for **every real $\kappa > 0$** at once.

### 3. Proving $Q_T(t_1) < Q_T(t_2)$ via $G_T'(t) > 0$
Define the shifted log-ratio
$$G_T(t) := \log Q_T(t) - (1 - q(T)) \log A_T(t).$$
Since $A_T(t_1) = A_T(t_2)$ cancels the second term, strict monotonicity of $G_T$ on $(0, \infty)$ implies $Q_T(t_1) < Q_T(t_2)$. Computing $G_T'(t)$ gives
$$G_T'(t) = \frac{1}{6} + (1 - q(T)) y(T) + q(T)\left(y(t) - \frac{1}{t}\right) + \frac{R_T'(t)}{R_T(t)} = \frac{1}{6} + (1 - q(T)) y(T) - q(T) m(t) - \frac{-R_T'(t)}{R_T(t)}.$$
To bound $-R_T'(t)/R_T(t)$ purely algebraically without evaluating integrals, we establish four fundamental inequalities for the exponential-tilted uniform mean $m(u)$ and variance $V(u)$ on $\mathbb{R}$:
$$3 V(u) \le m(u)(1 - m(u)), \qquad V(u) < m(u)^2 \;\;(u < 0), \qquad m(u)^2 < 3 V(u) \;\;(u > 0), \qquad V(u) \le \frac{1}{12}.$$
Integrating their differential consequences over $[t - T, t]$ produces three exact no-integral monotonicity bounds (Section 2 of `sharp_location.lean`):
1. $M_T(t) \ge \log\left(\frac{m(t-T)}{m(t)}\right)$ (for $t \le T$), yielding $-\frac{R_T'(t)}{R_T(t)} \le m(t)$ and refined rational bounds in $m(t-T), m(t)$;
2. $-\frac{R_T'(t)}{R_T(t)} \le \frac{m(t-T) - m(t)}{e^{M_T(t)} - 1}$ combined with the exact differential inequalities from $3 V \le m(1 - m)$ and $m^2 < 3 V$ (giving the cubic rational envelope $h_{\mathrm{rat}}(z) = z^3 / (1 + z + z^2)$);
3. For $t > T$, expressing the bound as a concave function $L_T(m)$ of $m = m(t)$ (verified via the Mean Value Theorem secant-slope lemma `L_concave_pos`), reducing the entire infinite ray $t > T$ to its endpoints $m \to 0^+$ and $m = m(T)$.

Partitioning $T > 0$ into four regions—Region A ($0 < T \le 2$), Region B ($2 < T \le 7$), Region C ($7 < T \le 12$), and Region D ($T > 12$)—and combining elementary Padé/Taylor bounds on $q(T)$ with 10 exact homogeneous Bernstein polynomial certificates of degree at most 7 proves $G_T'(t) > 0$ for every $T > 0$ and every $t > 0$ (`G_deriv_pos`, `G_strictMonoOn`, `Q_lt_Q_of_A_eq`).

### 4. Sharpness of `1/6` via Core-vs-Tail Level-Set Pairing
For any $0 < c < 1/6$, set $\eta := 1/6 - c > 0$ and $\delta := \min(1/4, \eta/2)$. Define $G_{c, T}(t) := \log Q_{c, T}(t) - (1 - q(T))\log A_T(t)$. On the small-argument window $0 < T \le \delta$ and $0 < t \le \delta$, elementary bounds on $m$, $V$, and $M_T$ yield
$$G_{c, T}'(t) \le -\frac{\eta}{2} < 0.$$
Splitting the level-set pairing integral at $u = A_T(\delta)$ separates two contributions:
- **Positive paired core** $u \in (A_T(\delta), A_T(T))$: every paired $t_1 = g^-(T, u) < T < t_2 = g^+(T, u) < \delta$ satisfies $Q_{c, T}(t_1) > Q_{c, T}(t_2)$. Restricting to the sub-window $u \in (A_T(T/2), A_T(3T/4))$ (whose width is at least $T / 384$ by the Mean Value Theorem, with $t_2 - t_1 \ge T/4$) gives a polynomial lower bound $\ge C_{\mathrm{core}}(\kappa, c)\, T^{\kappa + 3}$.
- **Tail** $u \in (0, A_T(\delta))$: dropping the nonnegative $Q_{c, T}(g^-(T, u))$ term and changing variable back to $t > \delta$ bounds the negative part in magnitude by $\frac{2T}{\kappa \delta^2} \exp\left(-\frac{\kappa \delta}{2T}\right)$.

By `isLittleO_rpow_exp_atTop`, the exponential tail is strictly smaller than $C_{\mathrm{core}} T^{\kappa + 3}$ for all sufficiently small $T > 0$, forcing $J_\kappa(1 - q(T), \kappa y(T) - c) > 0$ and hence $\kappa y(T) - X > c$.

## Theorem Inventory (`LuriaAllOrderSharp`)

All 18 public theorems declared in the embedded file `sharp_location.lean` (5,242 lines, 296,236 bytes, SHA-256 `94ca80f3d67f0b0837e49938257a20a0b903d852f2967c4320f188493228884d`):

| Line | Theorem | Statement Summary |
| --- | --- | --- |
| 2615 | `Q_lt_Q_of_A_eq` | Core $\kappa$-free pairing inequality: $0 < t_1 < t_2 \land A_T(t_1) = A_T(t_2) \implies Q_T(t_1) < Q_T(t_2)$. |
| 2724 | `existsUnique_T_of_gamma` | Bijection: for $0 < \gamma < 1$, unique $T > 0$ with $q(T) = 1 - \gamma$. |
| 3092 | `Gamma_mul_D_eq_J` | Exact Gamma–Laplace identity $\Gamma(\gamma) D_k(\gamma, x) = J_k(\gamma, x)$ for $k \ge 1, \gamma > 0, x > 0$. |
| 3222 | `J_pos_of_gamma_ge_one` | Strict positivity $J_\kappa(\gamma, x) > 0$ for all $\kappa > 0, \gamma \ge 1, x > 0$. |
| 3465 | `J_pos_at_kyT` | Upper barrier $J_\kappa(1 - q(T), \kappa y(T)) > 0$ for all $\kappa > 0, T > 0$. |
| 3986 | `J_neg_at_kyT_sub_sixth` | Sharp lower barrier $J_\kappa(1 - q(T), \kappa y(T) - 1/6) < 0$ for all $\kappa > 0, T > 0$ with $\kappa y(T) > 1/6$. |
| 4011 | `sharp_location_real_k` | Unique positive root $X$ of $J_\kappa(\gamma, \cdot)$, sign profile, and $\kappa y(T) - 1/6 < X < \kappa y(T)$ for all real $\kappa > 0$. |
| 4067 | `D_pos_of_gamma_ge_one` | Strict positivity $D_k(\gamma, x) > 0$ for all integer $k \ge 1, \gamma \ge 1, x > 0$. |
| 4079 | `sharp_location_nat_k` | Unique positive root $X$ of $D_k(\gamma, \cdot)$, sign profile, and $k y(T) - 1/6 < X < k y(T)$ for all integer $k \ge 1$. |
| 4110 | `dual_exponent_real_k` | Unique dual root $\gamma \in (0, 1)$ of $J_\kappa(\gamma, x) = 0$, sign profile, and $H_\kappa(x + 1/6) < \gamma < H_\kappa(x)$. |
| 4177 | `dual_exponent_nat_k` | Unique dual root $\gamma \in (0, 1)$ of $D_k(\gamma, x) = 0$, sign profile, and $H_k(x + 1/6) < \gamma < H_k(x)$. |
| 4207 | `dual_exponent_strictAnti_x` | Strict decrease of the dual root in $x > 0$ for fixed $\kappa > 0$. |
| 4227 | `dual_exponent_strictMono_k` | Strict increase of the dual root in $\kappa > 0$ for fixed $x > 0$. |
| 4254 | `dual_exponent_tendsto_one` | Limit $\lim_{\kappa \to \infty} G_\kappa(x) = 1$ for every fixed $x > 0$. |
| 4305 | `pakes_critical_values` | Specialization to Pakes' thresholds $\psi_\gamma(i+1) = \psi_\gamma(i+2)$ with $H_1(i + 7/6) < \gamma_i < H_1(i + 1)$. |
| 5194 | `sharpness_one_sixth_real_k` | Sharpness of $1/6$ for all real $\kappa > 0$: for $c < 1/6$, eventually $\kappa y(T) - X > c$ as $T \to 0^+$. |
| 5210 | `sharpness_one_sixth_nat_k` | Sharpness of $1/6$ for all integer $k \ge 1$: for $c < 1/6$, eventually $k y(T) - X > c$ as $T \to 0^+$. |
| 5222 | `gap_tendsto_one_sixth_nat_k` | Limit $\lim_{T \to 0^+} (k y(T) - X_k(1 - q(T))) = 1/6$ for every integer $k \ge 1$. |

## Verification and Reproduction

All checks were executed locally in a clean checkout of `lefttosolve-bio/left-to-solve-biology` (`main` at `40df138`) using the repository's pinned toolchain (`leanprover/lean4:v4.33.1`, Mathlib `v4.33.1` at `0df444a360ea`):

1. **Extract `sharp_location.lean` from this note** (verifying SHA-256 `94ca80f3d67f0b0837e49938257a20a0b903d852f2967c4320f188493228884d`):
   ```bash
   python3 -c '
   import re
   txt = open("notes/luria-delbruck-dsd-threshold/tpstearns-1.md", encoding="utf-8").read()
   m = re.search(r"```lean\n(.*?)\n```\s*$", txt, re.S)
   assert m, "Lean code block not found"
   open("sharp_location.lean", "w", encoding="utf-8").write(m.group(1) + "\n")
   '
   shasum -a 256 sharp_location.lean
   ```
2. **Compile with strict flags (zero warnings, zero errors, exit 0 in ~22 s):**
   ```bash
   lake env lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false sharp_location.lean
   ```
3. **Axiom audit (all 18 public theorems report strictly `[propext, Classical.choice, Quot.sound]`, exit 0):**
   Append `#print axioms LuriaAllOrderSharp.<thm>` for all 18 theorems to a temporary copy of `sharp_location.lean` and run `lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false`.
4. **Static guard hygiene (`tools/guard.py`):**
   Running `guard.strip_comments_and_strings` and `guard.static_problems(..., "proof", "luria-delbruck-dsd-threshold", strings)` reports zero string literals and zero static violations apart from the standalone file not importing `Statements.«luria-delbruck-dsd-threshold»` (expected because this is a supplementary note, not a `proofs/` file).
5. **Biology evidence format check:**
   ```bash
   python3 -I tools/biology_evidence_check.py --root . --author tpstearns --problem luria-delbruck-dsd-threshold notes/luria-delbruck-dsd-threshold/tpstearns-1.md
   ```
   Output: `OK: ready for its check` (exit 0).

## Embedded Lean 4 Formalization (`sharp_location.lean`)

```lean
import Mathlib

/-!
Sharp All-Order Location Theorem for the Discretised Lea-Coulson Canonical Sequence.

For `γ > 0`, let `psi γ x = x * (x ^ (-γ) - (x + 1) ^ (-γ))`, and for `k ≥ 1`, let
`D k γ x = ∑ j ∈ Finset.range (k + 1), (-1) ^ j * (k.choose j) * psi γ (x + j)`.
For `0 < γ < 1`, let `T > 0` be the unique solution of `T / (exp T - 1) = 1 - γ`.

This file formalizes the complete analytic proof that for every `k ≥ 1` and `0 < γ < 1`,
`D k γ` has a unique positive root `X_k(γ)`, negative below and positive above, satisfying
the sharp universal location bound
  `k / (exp T - 1) - 1 / 6 < X_k(γ) < k / (exp T - 1)`,
along with the dual exponent bracket `H k (x + 1 / 6) < G_k(x) < H k x`, strict
monotonicity in `x` and `k`, and sharpness of the constant `1 / 6`.
-/

open Real Filter Topology MeasureTheory Set

namespace LuriaAllOrderSharp

/-! ## Section 1: Core definitions and elementary calculus of `y`, `b`, `m`, `V`, `q` -/

noncomputable def psi (γ x : ℝ) : ℝ :=
  x * (x ^ (-γ) - (x + 1) ^ (-γ))

noncomputable def D (k : ℕ) (γ x : ℝ) : ℝ :=
  ∑ j ∈ Finset.range (k + 1), (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * psi γ (x + (j : ℝ))

noncomputable def y (t : ℝ) : ℝ :=
  (Real.exp t - 1)⁻¹

noncomputable def b (t : ℝ) : ℝ :=
  if t = 0 then 1 else (1 - Real.exp (-t)) / t

noncomputable def m (t : ℝ) : ℝ :=
  if t = 0 then 1 / 2 else 1 / t - y t

noncomputable def V (t : ℝ) : ℝ :=
  if t = 0 then 1 / 12 else 1 / t ^ 2 - y t * (1 + y t)

noncomputable def q (T : ℝ) : ℝ :=
  T * y T

noncomputable def H (k : ℕ) (z : ℝ) : ℝ :=
  1 - (z / (k : ℝ)) * Real.log (1 + (k : ℝ) / z)

noncomputable def hRat (z : ℝ) : ℝ :=
  z ^ 3 / (1 + z + z ^ 2)

noncomputable def M (T t : ℝ) : ℝ :=
  Real.log (b (t - T)) - Real.log (b t)

noncomputable def R (T t : ℝ) : ℝ :=
  1 - b t / b (t - T)

noncomputable def F (T t : ℝ) : ℝ :=
  y t - q T / t

noncomputable def A (T t : ℝ) : ℝ :=
  Real.exp (-y T * t) * (1 - Real.exp (-t))

noncomputable def Q (T t : ℝ) : ℝ :=
  t ^ (-q T) * Real.exp (t / 6) * (1 - Real.exp (-t)) * R T t

/-! ### Elementary calculus helpers -/

private lemma hd_eq {f : ℝ → ℝ} {f' g' x : ℝ} (h : HasDerivAt f f' x) (heq : f' = g') :
    HasDerivAt f g' x :=
  heq ▸ h

private lemma pos_of_deriv_pos_on_Ioi (f : ℝ → ℝ) {f' : ℝ → ℝ}
    (hf : ContinuousOn f (Ici 0))
    (hderiv : ∀ u > 0, HasDerivAt f (f' u) u)
    (hpos : ∀ u > 0, 0 < f' u)
    (hf0 : 0 ≤ f 0) {u : ℝ} (hu : 0 < u) : 0 < f u := by
  have hmono : StrictMonoOn f (Ici 0) :=
    strictMonoOn_of_deriv_pos (convex_Ici 0) hf (fun x hx => by
      rw [interior_Ici] at hx
      rw [(hderiv x hx).deriv]
      exact hpos x hx)
  exact lt_of_le_of_lt hf0 (hmono self_mem_Ici (le_of_lt hu) hu)

private lemma nonneg_of_deriv_nonneg_Icc (f : ℝ → ℝ) {a c : ℝ} {f' : ℝ → ℝ}
    (hf : ContinuousOn f (Icc a c))
    (hderiv : ∀ x ∈ Ioo a c, HasDerivAt f (f' x) x)
    (hnonneg : ∀ x ∈ Ioo a c, 0 ≤ f' x)
    (hfa : 0 ≤ f a) {x : ℝ} (hx : x ∈ Icc a c) : 0 ≤ f x := by
  have hmono : MonotoneOn f (Icc a c) :=
    monotoneOn_of_deriv_nonneg (convex_Icc a c) hf
      (fun t ht => by
        rw [interior_Icc] at ht
        exact (hderiv t ht).differentiableAt.differentiableWithinAt)
      (fun t ht => by
        rw [interior_Icc] at ht
        rw [(hderiv t ht).deriv]
        exact hnonneg t ht)
  exact le_trans hfa (hmono (left_mem_Icc.mpr (le_trans hx.1 hx.2)) hx hx.1)

private lemma hasDerivAt_exp_mul (c u : ℝ) :
    HasDerivAt (fun x => Real.exp (c * x)) (c * Real.exp (c * u)) u := by
  have h1 : HasDerivAt (fun x : ℝ => c * x) c u :=
    hd_eq ((hasDerivAt_id' u).const_mul c) (mul_one c)
  exact hd_eq h1.exp (by ring)

private lemma hasDerivAt_exp_neg (u : ℝ) :
    HasDerivAt (fun x => Real.exp (-x)) (-Real.exp (-u)) u := by
  have h1 : HasDerivAt (fun x : ℝ => -x) (-1) u := (hasDerivAt_id' u).fun_neg
  exact hd_eq h1.exp (by ring)

private lemma exp_sub_one_pos {u : ℝ} (hu : 0 < u) : 0 < Real.exp u - 1 :=
  sub_pos.mpr (Real.one_lt_exp_iff.mpr hu)

private lemma exp_sub_one_ne_zero {u : ℝ} (hu : u ≠ 0) : Real.exp u - 1 ≠ 0 := by
  intro h
  have h1 : Real.exp u = Real.exp 0 := by simpa using sub_eq_zero.mp h
  exact hu (Real.exp_injective h1)

private lemma y_pos {t : ℝ} (ht : 0 < t) : 0 < y t :=
  inv_pos.mpr (exp_sub_one_pos ht)

private lemma y_neg {t : ℝ} (ht : t < 0) : y t < 0 := by
  unfold y
  exact inv_neg''.mpr (sub_neg.mpr (Real.exp_lt_one_iff.mpr ht))

private lemma y_neg_eq (t : ℝ) (ht : t ≠ 0) : y (-t) = -(1 + y t) := by
  unfold y
  have he : Real.exp t ≠ 0 := Real.exp_ne_zero t
  have h1 : Real.exp t - 1 ≠ 0 := exp_sub_one_ne_zero ht
  have h1' : 1 - Real.exp t ≠ 0 := fun h => h1 (by linarith)
  have h2 : Real.exp (-t) - 1 ≠ 0 := exp_sub_one_ne_zero (neg_ne_zero.mpr ht)
  rw [Real.exp_neg]
  field_simp [he, h1, h1', h2]
  ring

private lemma hasDerivAt_y {t : ℝ} (ht : t ≠ 0) :
    HasDerivAt y (-(y t * (1 + y t))) t := by
  have h1 : Real.exp t - 1 ≠ 0 := exp_sub_one_ne_zero ht
  have h0 : HasDerivAt (fun x => Real.exp x - 1) (Real.exp t) t :=
    (Real.hasDerivAt_exp t).sub_const 1
  have hd : HasDerivAt y (-Real.exp t / (Real.exp t - 1) ^ 2) t := h0.fun_inv h1
  refine hd_eq hd ?_
  unfold y
  field_simp [h1]
  ring

private lemma y_strictAntiOn : StrictAntiOn y (Ioi 0) := by
  refine strictAntiOn_of_deriv_neg (convex_Ioi 0) ?_ ?_
  · intro x hx
    exact (hasDerivAt_y (ne_of_gt hx)).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    rw [(hasDerivAt_y (ne_of_gt hx)).deriv]
    have hy : 0 < y x := y_pos hx
    nlinarith

private lemma b_pos (t : ℝ) : 0 < b t := by
  unfold b
  split_ifs with h
  · norm_num
  · rcases lt_or_gt_of_ne h with ht | ht
    · have h1 : 1 - Real.exp (-t) < 0 := sub_neg.mpr (Real.one_lt_exp_iff.mpr (neg_pos.mpr ht))
      exact div_pos_of_neg_of_neg h1 ht
    · have h1 : 0 < 1 - Real.exp (-t) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
      exact div_pos h1 ht

private lemma b_eq_div_exp (t : ℝ) (ht : t ≠ 0) : b t = (1 - Real.exp (-t)) / t := by
  unfold b
  simp [ht]

private lemma m_eq (t : ℝ) (ht : t ≠ 0) : m t = 1 / t - y t := by
  unfold m
  simp [ht]

private lemma V_eq (t : ℝ) (ht : t ≠ 0) : V t = 1 / t ^ 2 - y t * (1 + y t) := by
  unfold V
  simp [ht]

private lemma m_neg (t : ℝ) : m (-t) = 1 - m t := by
  by_cases ht : t = 0
  · subst ht; unfold m; norm_num
  · rw [m_eq (-t) (neg_ne_zero.mpr ht), m_eq t ht, y_neg_eq t ht]
    field_simp [ht]
    ring

private lemma V_neg (t : ℝ) : V (-t) = V t := by
  by_cases ht : t = 0
  · subst ht; simp
  · rw [V_eq (-t) (neg_ne_zero.mpr ht), V_eq t ht, y_neg_eq t ht]
    ring

private lemma hasDerivAt_log_b {u : ℝ} (hu : u ≠ 0) :
    HasDerivAt (fun x => Real.log (b x)) (-m u) u := by
  have hb : b u ≠ 0 := ne_of_gt (b_pos u)
  have heq : (fun x => Real.log (b x)) =ᶠ[𝓝 u] (fun x => Real.log ((1 - Real.exp (-x)) / x)) := by
    filter_upwards [isOpen_ne.mem_nhds hu] with x hx
    simp [b_eq_div_exp x hx]
  refine HasDerivAt.congr_of_eventuallyEq ?_ heq
  have h1 : HasDerivAt (fun x => 1 - Real.exp (-x)) (Real.exp (-u)) u :=
    hd_eq ((hasDerivAt_const u (1 : ℝ)).fun_sub (hasDerivAt_exp_neg u)) (by ring)
  have h2 : HasDerivAt (fun x => (1 - Real.exp (-x)) / x)
      ((Real.exp (-u) * u - (1 - Real.exp (-u)) * 1) / u ^ 2) u :=
    h1.fun_div (hasDerivAt_id' u) hu
  have hdiv_ne : (1 - Real.exp (-u)) / u ≠ 0 := by
    rw [← b_eq_div_exp u hu]; exact hb
  refine hd_eq (h2.log hdiv_ne) ?_
  rw [m_eq u hu]
  unfold y
  have he : Real.exp u ≠ 0 := Real.exp_ne_zero u
  have he1 : Real.exp u - 1 ≠ 0 := exp_sub_one_ne_zero hu
  have hne : 1 - Real.exp (-u) ≠ 0 := by
    rw [Real.exp_neg]
    intro h0
    have : Real.exp u = 1 := inv_eq_one.mp (by linarith)
    exact he1 (sub_eq_zero.mpr this)
  rw [Real.exp_neg]
  field_simp [hu, he, he1, hne]
  ring

private lemma hasDerivAt_m {u : ℝ} (hu : u ≠ 0) :
    HasDerivAt m (-V u) u := by
  have heq : m =ᶠ[𝓝 u] (fun x => 1 / x - y x) := by
    filter_upwards [isOpen_ne.mem_nhds hu] with x hx
    exact m_eq x hx
  refine HasDerivAt.congr_of_eventuallyEq ?_ heq
  have h1 : HasDerivAt (fun x : ℝ => 1 / x) (-1 / u ^ 2) u :=
    hd_eq ((hasDerivAt_const u (1 : ℝ)).fun_div (hasDerivAt_id' u) hu) (by ring)
  have h2 : HasDerivAt y (-(y u * (1 + y u))) u := hasDerivAt_y hu
  refine hd_eq (h1.fun_sub h2) ?_
  rw [V_eq u hu]
  ring

/-! ### Continuity of `b` and `m` at `0` -/

private lemma continuousAt_b_zero : ContinuousAt b 0 := by
  rw [ContinuousAt, b, if_pos rfl]
  have hd : HasDerivAt (fun x => 1 - Real.exp (-x)) 1 0 :=
    hd_eq ((hasDerivAt_const (0 : ℝ) (1 : ℝ)).fun_sub (hasDerivAt_exp_neg 0)) (by simp)
  rw [hasDerivAt_iff_tendsto_slope_zero] at hd
  have h1 : Tendsto (fun t : ℝ => (1 - Real.exp (-t)) / t) (𝓝[≠] 0) (𝓝 1) := by
    refine hd.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with t _
    simp [div_eq_inv_mul]
  rw [Metric.tendsto_nhdsWithin_nhds] at h1
  rw [Metric.tendsto_nhds_nhds]
  intro ε hε
  rcases h1 ε hε with ⟨δ, hδ, h⟩
  refine ⟨δ, hδ, fun x hx => ?_⟩
  by_cases hx0 : x = 0
  · subst hx0; simp [b, hε]
  · rw [b_eq_div_exp x hx0]
    exact h hx0 hx

private lemma continuous_b : Continuous b := by
  rw [continuous_iff_continuousAt]
  intro u
  by_cases hu : u = 0
  · subst hu; exact continuousAt_b_zero
  · have hlog := (hasDerivAt_log_b hu).continuousAt
    have hcomp := Real.continuous_exp.continuousAt.comp hlog
    refine hcomp.congr ?_
    filter_upwards with x
    exact Real.exp_log (b_pos x)

private lemma continuous_log_b : Continuous (fun x => Real.log (b x)) :=
  continuous_b.log (fun x => ne_of_gt (b_pos x))

private lemma exp_lower_quad {u : ℝ} (hu : 0 ≤ u) :
    1 + u + u ^ 2 / 2 ≤ Real.exp u := by
  have h1 : ∀ x > 0, HasDerivAt (fun t => Real.exp t - (1 + t + t ^ 2 / 2))
      (Real.exp x - (1 + x)) x := fun x _ => by
    have ha := (hasDerivAt_const x (1 : ℝ)).fun_add (hasDerivAt_id' x)
    have hb := (hasDerivAt_pow 2 x).div_const 2
    have hpoly : HasDerivAt (fun t : ℝ => 1 + t + t ^ 2 / 2) (1 + x) x := hd_eq (ha.fun_add hb) (by ring)
    exact (Real.hasDerivAt_exp x).fun_sub hpoly
  rcases eq_or_lt_of_le hu with rfl | hpos
  · simp
  · have hmono : MonotoneOn (fun x => Real.exp x - (1 + x + x ^ 2 / 2)) (Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0) (by fun_prop)
        (fun x hx => by
          rw [interior_Ici] at hx
          exact (h1 x hx).differentiableAt.differentiableWithinAt)
        (fun x hx => by
          rw [interior_Ici] at hx
          rw [(h1 x hx).deriv]
          linarith [Real.add_one_le_exp x])
    have := hmono self_mem_Ici (le_of_lt hpos) (le_of_lt hpos)
    simp at this
    linarith

private lemma exp_cubic_bound {u : ℝ} (hu : 0 ≤ u) (hu1 : u ≤ 1) :
    Real.exp u ≤ 1 + u + u ^ 2 / 2 + u ^ 3 / 2 := by
  have he1 : Real.exp 1 < 3 := by
    have := Real.exp_one_lt_d9
    linarith
  have hf3 : ∀ x ∈ Ioo (0 : ℝ) 1, 0 ≤ 3 - Real.exp x := fun x hx => by
    have : Real.exp x ≤ Real.exp 1 := Real.exp_le_exp.mpr (le_of_lt hx.2)
    linarith
  have hf2 : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ 1 + 3 * x - Real.exp x := fun x hx => by
    refine nonneg_of_deriv_nonneg_Icc (fun s => 1 + 3 * s - Real.exp s)
      (by fun_prop) (fun t _ => ?_) hf3 (by simp) hx
    have hlin : HasDerivAt (fun s : ℝ => 1 + 3 * s) 3 t := hd_eq ((hasDerivAt_const t (1 : ℝ)).fun_add ((hasDerivAt_id' t).const_mul 3)) (by ring)
    exact hlin.fun_sub (Real.hasDerivAt_exp t)
  have hf1 : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ 1 + x + 3 / 2 * x ^ 2 - Real.exp x := fun x hx => by
    refine nonneg_of_deriv_nonneg_Icc (fun s => 1 + s + 3 / 2 * s ^ 2 - Real.exp s)
      (by fun_prop) (fun t _ => ?_) (fun t ht => hf2 t ⟨le_of_lt ht.1, le_of_lt ht.2⟩) (by simp) hx
    have ha := (hasDerivAt_const t (1 : ℝ)).fun_add (hasDerivAt_id' t)
    have hb := (hasDerivAt_pow 2 t).const_mul (3 / 2 : ℝ)
    have hp : HasDerivAt (fun s : ℝ => 1 + s + 3 / 2 * s ^ 2) (1 + 3 * t) t := hd_eq (ha.fun_add hb) (by ring)
    exact hp.fun_sub (Real.hasDerivAt_exp t)
  have hf0 : 0 ≤ 1 + u + u ^ 2 / 2 + u ^ 3 / 2 - Real.exp u := by
    refine nonneg_of_deriv_nonneg_Icc (fun s => 1 + s + s ^ 2 / 2 + s ^ 3 / 2 - Real.exp s)
      (by fun_prop) (fun t _ => ?_) (fun t ht => hf1 t ⟨le_of_lt ht.1, le_of_lt ht.2⟩) (by simp) ⟨hu, hu1⟩
    have ha := (hasDerivAt_const t (1 : ℝ)).fun_add (hasDerivAt_id' t)
    have hb := (hasDerivAt_pow 2 t).div_const 2
    have hc := (hasDerivAt_pow 3 t).div_const 2
    have hp : HasDerivAt (fun s : ℝ => 1 + s + s ^ 2 / 2 + s ^ 3 / 2) (1 + t + 3 / 2 * t ^ 2) t := hd_eq ((ha.fun_add hb).fun_add hc) (by ring)
    exact hp.fun_sub (Real.hasDerivAt_exp t)
  linarith

private lemma continuousAt_m_zero : ContinuousAt m 0 := by
  rw [Metric.continuousAt_iff]
  intro ε hε
  refine ⟨min 1 (ε / 2), lt_min zero_lt_one (half_pos hε), fun x hx => ?_⟩
  rw [Real.dist_eq, sub_zero] at hx
  rw [Real.dist_eq]
  have hm0 : m 0 = 1 / 2 := by unfold m; simp
  rw [hm0]
  by_cases hx0 : x = 0
  · subst hx0; simp [hm0, hε]
  suffices hpos : ∀ t > 0, t < min 1 (ε / 2) → |m t - 1 / 2| < ε by
    rcases lt_or_gt_of_ne hx0 with hlt | hgt
    · have h1 : -x > 0 := neg_pos.mpr hlt
      have h2 : -x < min 1 (ε / 2) := by rwa [abs_of_neg hlt] at hx
      have h3 : m x - 1 / 2 = -(m (-x) - 1 / 2) := by
        have := m_neg (-x); simp at this; linarith
      rw [h3, abs_neg]
      exact hpos (-x) h1 h2
    · rw [abs_of_pos hgt] at hx
      exact hpos x hgt hx
  intro t ht htb
  have ht1 : t ≤ 1 := le_of_lt (lt_of_lt_of_le htb (min_le_left _ _))
  have htε : t < ε / 2 := lt_of_lt_of_le htb (min_le_right _ _)
  rw [m_eq t (ne_of_gt ht)]
  unfold y
  have he_lo : 1 + t + t ^ 2 / 2 ≤ Real.exp t := exp_lower_quad (le_of_lt ht)
  have he_hi : Real.exp t ≤ 1 + t + t ^ 2 / 2 + t ^ 3 / 2 := exp_cubic_bound (le_of_lt ht) ht1
  have hd_pos : 0 < Real.exp t - 1 := exp_sub_one_pos ht
  have hden : 0 < 2 * t * (Real.exp t - 1) := by positivity
  have hnum_hi : 2 * (Real.exp t - 1) - 2 * t - t * (Real.exp t - 1) ≤ t ^ 3 := by nlinarith
  have hnum_lo : -(t ^ 3) ≤ 2 * (Real.exp t - 1) - 2 * t - t * (Real.exp t - 1) := by nlinarith
  have hd_lo : t ≤ Real.exp t - 1 := by nlinarith
  have hden_lo : 2 * t ^ 2 ≤ 2 * t * (Real.exp t - 1) := by nlinarith
  have hdiff : 1 / t - (Real.exp t - 1)⁻¹ - 1 / 2 =
      (2 * (Real.exp t - 1) - 2 * t - t * (Real.exp t - 1)) / (2 * t * (Real.exp t - 1)) := by
    field_simp [ne_of_gt ht, ne_of_gt hd_pos]
  rw [hdiff, abs_div, abs_of_pos hden]
  have habs_num : |2 * (Real.exp t - 1) - 2 * t - t * (Real.exp t - 1)| ≤ t ^ 3 := by
    rw [abs_le]; exact ⟨hnum_lo, hnum_hi⟩
  have hbound : |2 * (Real.exp t - 1) - 2 * t - t * (Real.exp t - 1)| / (2 * t * (Real.exp t - 1)) ≤
      t ^ 3 / (2 * t ^ 2) := by
    calc |2 * (Real.exp t - 1) - 2 * t - t * (Real.exp t - 1)| / (2 * t * (Real.exp t - 1))
        ≤ t ^ 3 / (2 * t * (Real.exp t - 1)) := by gcongr
      _ ≤ t ^ 3 / (2 * t ^ 2) := by gcongr
  have hsimp : t ^ 3 / (2 * t ^ 2) = t / 2 := by field_simp [ne_of_gt ht]
  linarith

private lemma continuous_m : Continuous m := by
  rw [continuous_iff_continuousAt]
  intro u
  by_cases hu : u = 0
  · subst hu; exact continuousAt_m_zero
  · exact (hasDerivAt_m hu).continuousAt

/-! ### The four fundamental inequalities for `m` and `V` -/

private lemma V_pos (u : ℝ) : 0 < V u := by
  by_cases hu : u = 0
  · subst hu; unfold V; norm_num
  suffices hpos : ∀ t > 0, 0 < V t by
    rcases lt_or_gt_of_ne hu with hlt | hgt
    · rw [← V_neg u]; exact hpos (-u) (neg_pos.mpr hlt)
    · exact hpos u hgt
  intro t ht
  rw [V_eq t (ne_of_gt ht)]
  unfold y
  have he1 : 0 < Real.exp t - 1 := exp_sub_one_pos ht
  have hf2 : ∀ x > 0, 0 < Real.exp x - 2 + Real.exp (-x) := fun x hx => by
    have h1 : 0 < (Real.exp x - 1) ^ 2 := sq_pos_of_pos (exp_sub_one_pos hx)
    have h2 : Real.exp x - 2 + Real.exp (-x) = (Real.exp x - 1) ^ 2 / Real.exp x := by
      rw [Real.exp_neg]; field_simp [Real.exp_ne_zero x]; ring
    rw [h2]; positivity
  have hf1 : ∀ x > 0, 0 < Real.exp x - Real.exp (-x) - 2 * x := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi (fun s => Real.exp s - Real.exp (-s) - 2 * s)
      (by fun_prop) (fun z _ => ?_) hf2 (by simp) hx
    exact hd_eq (((Real.hasDerivAt_exp z).fun_sub (hasDerivAt_exp_neg z)).fun_sub
      ((hasDerivAt_id' z).const_mul 2)) (by ring)
  have hf0 : 0 < Real.exp t - 2 + Real.exp (-t) - t ^ 2 := by
    refine pos_of_deriv_pos_on_Ioi (fun s => Real.exp s - 2 + Real.exp (-s) - s ^ 2)
      (by fun_prop) (fun z _ => ?_) hf1 (by norm_num) ht
    exact hd_eq ((((Real.hasDerivAt_exp z).sub_const 2).fun_add (hasDerivAt_exp_neg z)).fun_sub
      (hasDerivAt_pow 2 z)) (by ring)
  have hkey : 0 < (Real.exp t - 1) ^ 2 - t ^ 2 * Real.exp t := by
    have heq : (Real.exp t - 1) ^ 2 - t ^ 2 * Real.exp t =
        Real.exp t * (Real.exp t - 2 + Real.exp (-t) - t ^ 2) := by
      rw [Real.exp_neg]; field_simp [Real.exp_ne_zero t]; ring
    rw [heq]; positivity
  have hden : 0 < t ^ 2 * (Real.exp t - 1) ^ 2 := by positivity
  have hrew : 1 / t ^ 2 - (Real.exp t - 1)⁻¹ * (1 + (Real.exp t - 1)⁻¹) =
      ((Real.exp t - 1) ^ 2 - t ^ 2 * Real.exp t) / (t ^ 2 * (Real.exp t - 1) ^ 2) := by
    field_simp [ne_of_gt ht, ne_of_gt he1]; ring
  rw [hrew]
  exact div_pos hkey hden

private lemma m_strictAnti : StrictAnti m := by
  have hneg : StrictAntiOn m (Iic 0) :=
    strictAntiOn_of_deriv_neg (convex_Iic 0) continuous_m.continuousOn (fun x hx => by
      rw [interior_Iic] at hx
      rw [(hasDerivAt_m (ne_of_lt hx)).deriv]
      exact neg_lt_zero.mpr (V_pos x))
  have hpos : StrictAntiOn m (Ici 0) :=
    strictAntiOn_of_deriv_neg (convex_Ici 0) continuous_m.continuousOn (fun x hx => by
      rw [interior_Ici] at hx
      rw [(hasDerivAt_m (ne_of_gt hx)).deriv]
      exact neg_lt_zero.mpr (V_pos x))
  intro a c hac
  by_cases ha : a ≤ 0
  · by_cases hc : c ≤ 0
    · exact hneg ha hc hac
    · push Not at hc
      rcases eq_or_lt_of_le ha with rfl | ha'
      · exact hpos self_mem_Ici (le_of_lt hc) hc
      · exact lt_trans (hpos self_mem_Ici (le_of_lt hc) hc) (hneg ha self_mem_Iic ha')
  · push Not at ha
    exact hpos (le_of_lt ha) (le_of_lt (lt_trans ha hac)) hac

private lemma m_pos (u : ℝ) : 0 < m u := by
  by_cases hu : u ≤ 0
  · have h1 : m 0 ≤ m u := m_strictAnti.antitone hu
    have h0 : m 0 = 1 / 2 := by unfold m; simp
    linarith
  · push Not at hu
    rw [m_eq u (ne_of_gt hu)]
    unfold y
    have he1 : 0 < Real.exp u - 1 := exp_sub_one_pos hu
    have hlt : u < Real.exp u - 1 := by
      have := exp_lower_quad (le_of_lt hu)
      nlinarith
    have hrew : 1 / u - (Real.exp u - 1)⁻¹ = (Real.exp u - 1 - u) / (u * (Real.exp u - 1)) := by
      field_simp [ne_of_gt hu, ne_of_gt he1]
    rw [hrew]
    exact div_pos (by linarith) (by positivity)

private lemma m_lt_one (u : ℝ) : m u < 1 := by
  have := m_pos (-u)
  rw [m_neg] at this
  linarith

private lemma m_lt_half {u : ℝ} (hu : 0 < u) : m u < 1 / 2 := by
  have h0 : m 0 = 1 / 2 := by unfold m; simp
  rw [← h0]
  exact m_strictAnti hu

private lemma V_lt_m_sq {u : ℝ} (hu : 0 < u) : V u < m u ^ 2 := by
  rw [V_eq u (ne_of_gt hu), m_eq u (ne_of_gt hu)]
  unfold y
  have he1 : 0 < Real.exp u - 1 := exp_sub_one_pos hu
  have hf1 : ∀ x > 0, 0 < (x - 1) * Real.exp x + 1 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi (fun s => (s - 1) * Real.exp s + 1)
      (by fun_prop) (fun z _ => ?_) (fun z hz => mul_pos hz (Real.exp_pos z)) (by simp) hx
    exact hd_eq ((((hasDerivAt_id' z).sub_const 1).fun_mul (Real.hasDerivAt_exp z)).add_const 1) (by ring)
  have hf0 : 0 < (u - 2) * Real.exp u + (u + 2) := by
    refine pos_of_deriv_pos_on_Ioi (fun s => (s - 2) * Real.exp s + (s + 2))
      (by fun_prop) (fun z _ => ?_) hf1 (by simp) hu
    exact hd_eq ((((hasDerivAt_id' z).sub_const 2).fun_mul (Real.hasDerivAt_exp z)).fun_add
      ((hasDerivAt_id' z).add_const 2)) (by ring)
  have hrew : (1 / u - (Real.exp u - 1)⁻¹) ^ 2 - (1 / u ^ 2 - (Real.exp u - 1)⁻¹ * (1 + (Real.exp u - 1)⁻¹)) =
      ((u - 2) * Real.exp u + (u + 2)) / (u * (Real.exp u - 1) ^ 2) := by
    field_simp [ne_of_gt hu, ne_of_gt he1]; ring
  have hpos : 0 < ((u - 2) * Real.exp u + (u + 2)) / (u * (Real.exp u - 1) ^ 2) :=
    div_pos hf0 (by positivity)
  linarith

private lemma three_V_le_m_one_sub_m (u : ℝ) : 3 * V u ≤ m u * (1 - m u) := by
  by_cases hu : u = 0
  · subst hu; unfold V m; norm_num
  suffices hpos : ∀ t > 0, 3 * V t < m t * (1 - m t) by
    rcases lt_or_gt_of_ne hu with hlt | hgt
    · have h := hpos (-u) (neg_pos.mpr hlt)
      rw [V_neg, m_neg] at h
      linarith
    · exact le_of_lt (hpos u hgt)
  intro t ht
  rw [V_eq t (ne_of_gt ht), m_eq t (ne_of_gt ht)]
  unfold y
  have he1 : 0 < Real.exp t - 1 := exp_sub_one_pos ht
  have hg2 : ∀ x > 0, 0 < (4 * x - 4) * Real.exp x + 4 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi (fun s => (4 * s - 4) * Real.exp s + 4) (f' := fun z => 4 * z * Real.exp z)
      (by fun_prop) (fun z _ => ?_) (fun z hz => mul_pos (mul_pos (by norm_num) hz) (Real.exp_pos z)) (by simp) hx
    exact hd_eq (((((hasDerivAt_id' z).const_mul 4).sub_const 4).fun_mul (Real.hasDerivAt_exp z)).add_const 4) (by ring)
  have hg1 : ∀ x > 0, 0 < (4 * x - 8) * Real.exp x + 4 * x + 8 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi (fun s => (4 * s - 8) * Real.exp s + 4 * s + 8)
      (by fun_prop) (fun z _ => ?_) hg2 (by simp) hx
    exact hd_eq ((((((hasDerivAt_id' z).const_mul 4).sub_const 8).fun_mul (Real.hasDerivAt_exp z)).fun_add
      ((hasDerivAt_id' z).const_mul 4)).add_const 8) (by ring)
  have hg0 : ∀ x > 0, 0 < (4 * x - 12) * Real.exp x + 2 * x ^ 2 + 8 * x + 12 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi (fun s => (4 * s - 12) * Real.exp s + 2 * s ^ 2 + 8 * s + 12)
      (by fun_prop) (fun z _ => ?_) hg1 (by simp) hx
    exact hd_eq (((((((hasDerivAt_id' z).const_mul 4).sub_const 12).fun_mul (Real.hasDerivAt_exp z)).fun_add
      ((hasDerivAt_pow 2 z).const_mul 2)).fun_add ((hasDerivAt_id' z).const_mul 8)).add_const 12) (by ring)
  have hE1' : ∀ x > 0, 0 < (2 * x - 7) * Real.exp (2 * x) + (2 * x ^ 2 + 4 * x + 8) * Real.exp x - 1 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => (2 * s - 7) * Real.exp (2 * s) + (2 * s ^ 2 + 4 * s + 8) * Real.exp s - 1)
      (f' := fun z => Real.exp z * ((4 * z - 12) * Real.exp z + 2 * z ^ 2 + 8 * z + 12))
      (by fun_prop) (fun z _ => ?_) (fun z hz => ?_) (by norm_num) hx
    · have ha := (((hasDerivAt_id' z).const_mul 2).sub_const 7).fun_mul (hasDerivAt_exp_mul 2 z)
      have h2 : HasDerivAt (fun w : ℝ => 2 * w ^ 2 + 4 * w + 8) (4 * z + 4) z := hd_eq ((((hasDerivAt_pow 2 z).const_mul 2).fun_add ((hasDerivAt_id' z).const_mul 4)).add_const 8) (by ring)
      have hb := h2.fun_mul (Real.hasDerivAt_exp z)
      refine hd_eq ((ha.fun_add hb).sub_const 1) ?_
      have he2 : Real.exp (2 * z) = Real.exp z * Real.exp z := by rw [two_mul, Real.exp_add]
      rw [he2]; ring
    · exact mul_pos (Real.exp_pos z) (hg0 z hz)
  have hE1 : 0 < (t - 4) * Real.exp (2 * t) + (2 * t ^ 2 + 8) * Real.exp t - t - 4 := by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => (s - 4) * Real.exp (2 * s) + (2 * s ^ 2 + 8) * Real.exp s - s - 4)
      (by fun_prop) (fun z _ => ?_) hE1' (by norm_num) ht
    have ha := ((hasDerivAt_id' z).sub_const 4).fun_mul (hasDerivAt_exp_mul 2 z)
    have h2 : HasDerivAt (fun w : ℝ => 2 * w ^ 2 + 8) (4 * z) z := hd_eq (((hasDerivAt_pow 2 z).const_mul 2).add_const 8) (by ring)
    have hb := h2.fun_mul (Real.hasDerivAt_exp z)
    exact hd_eq (((ha.fun_add hb).fun_sub (hasDerivAt_id' z)).sub_const 4) (by ring)
  have hrew : (1 / t - (Real.exp t - 1)⁻¹) * (1 - (1 / t - (Real.exp t - 1)⁻¹)) -
      3 * (1 / t ^ 2 - (Real.exp t - 1)⁻¹ * (1 + (Real.exp t - 1)⁻¹)) =
      ((t - 4) * Real.exp (2 * t) + (2 * t ^ 2 + 8) * Real.exp t - t - 4) / (t ^ 2 * (Real.exp t - 1) ^ 2) := by
    have he2 : Real.exp (2 * t) = Real.exp t * Real.exp t := by rw [two_mul, Real.exp_add]
    rw [he2]
    field_simp [ne_of_gt ht, ne_of_gt he1]; ring
  have hpos : 0 < ((t - 4) * Real.exp (2 * t) + (2 * t ^ 2 + 8) * Real.exp t - t - 4) / (t ^ 2 * (Real.exp t - 1) ^ 2) :=
    div_pos hE1 (by positivity)
  linarith

private lemma m_sq_lt_three_V {u : ℝ} (hu : 0 < u) : m u ^ 2 < 3 * V u := by
  rw [V_eq u (ne_of_gt hu), m_eq u (ne_of_gt hu)]
  unfold y
  have he1 : 0 < Real.exp u - 1 := exp_sub_one_pos hu
  have hE2'' : ∀ x > 0, 0 < 8 * Real.exp (2 * x) + (-3 * x ^ 2 - 10 * x - 6) * Real.exp x - 2 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => 8 * Real.exp (2 * s) + (-3 * s ^ 2 - 10 * s - 6) * Real.exp s - 2)
      (f' := fun z => Real.exp z * (16 * Real.exp z - (3 * z ^ 2 + 16 * z + 16)))
      (by fun_prop) (fun z _ => ?_) (fun z hz => ?_) (by norm_num) hx
    · have ha := (hasDerivAt_exp_mul 2 z).const_mul 8
      have h2 : HasDerivAt (fun w : ℝ => -3 * w ^ 2 - 10 * w - 6) (-6 * z - 10) z := hd_eq ((((hasDerivAt_pow 2 z).const_mul (-3)).fun_sub ((hasDerivAt_id' z).const_mul 10)).sub_const 6) (by ring)
      have hb := h2.fun_mul (Real.hasDerivAt_exp z)
      refine hd_eq ((ha.fun_add hb).sub_const 2) ?_
      have he2 : Real.exp (2 * z) = Real.exp z * Real.exp z := by rw [two_mul, Real.exp_add]
      rw [he2]; ring
    · have hq : 1 + z + z ^ 2 / 2 ≤ Real.exp z := exp_lower_quad (le_of_lt hz)
      have hfac : 0 < 16 * Real.exp z - (3 * z ^ 2 + 16 * z + 16) := by nlinarith
      exact mul_pos (Real.exp_pos z) hfac
  have hE2' : ∀ x > 0, 0 < 4 * Real.exp (2 * x) + (-3 * x ^ 2 - 4 * x - 2) * Real.exp x - 2 * x - 2 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => 4 * Real.exp (2 * s) + (-3 * s ^ 2 - 4 * s - 2) * Real.exp s - 2 * s - 2)
      (by fun_prop) (fun z _ => ?_) hE2'' (by norm_num) hx
    have ha := (hasDerivAt_exp_mul 2 z).const_mul 4
    have h2 : HasDerivAt (fun w : ℝ => -3 * w ^ 2 - 4 * w - 2) (-6 * z - 4) z := hd_eq ((((hasDerivAt_pow 2 z).const_mul (-3)).fun_sub ((hasDerivAt_id' z).const_mul 4)).sub_const 2) (by ring)
    have hb := h2.fun_mul (Real.hasDerivAt_exp z)
    exact hd_eq (((ha.fun_add hb).fun_sub ((hasDerivAt_id' z).const_mul 2)).sub_const 2) (by ring)
  have hE2 : 0 < 2 * Real.exp (2 * u) + (-3 * u ^ 2 + 2 * u - 4) * Real.exp u - u ^ 2 - 2 * u + 2 := by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => 2 * Real.exp (2 * s) + (-3 * s ^ 2 + 2 * s - 4) * Real.exp s - s ^ 2 - 2 * s + 2)
      (by fun_prop) (fun z _ => ?_) hE2' (by norm_num) hu
    have ha := (hasDerivAt_exp_mul 2 z).const_mul 2
    have h2 : HasDerivAt (fun w : ℝ => -3 * w ^ 2 + 2 * w - 4) (-6 * z + 2) z := hd_eq ((((hasDerivAt_pow 2 z).const_mul (-3)).fun_add ((hasDerivAt_id' z).const_mul 2)).sub_const 4) (by ring)
    have hb := h2.fun_mul (Real.hasDerivAt_exp z)
    exact hd_eq ((((ha.fun_add hb).fun_sub (hasDerivAt_pow 2 z)).fun_sub ((hasDerivAt_id' z).const_mul 2)).add_const 2) (by ring)
  have hrew : 3 * (1 / u ^ 2 - (Real.exp u - 1)⁻¹ * (1 + (Real.exp u - 1)⁻¹)) -
      (1 / u - (Real.exp u - 1)⁻¹) ^ 2 =
      (2 * Real.exp (2 * u) + (-3 * u ^ 2 + 2 * u - 4) * Real.exp u - u ^ 2 - 2 * u + 2) /
        (u ^ 2 * (Real.exp u - 1) ^ 2) := by
    have he2 : Real.exp (2 * u) = Real.exp u * Real.exp u := by rw [two_mul, Real.exp_add]
    rw [he2]
    field_simp [ne_of_gt hu, ne_of_gt he1]; ring
  have hpos : 0 < (2 * Real.exp (2 * u) + (-3 * u ^ 2 + 2 * u - 4) * Real.exp u - u ^ 2 - 2 * u + 2) /
      (u ^ 2 * (Real.exp u - 1) ^ 2) := div_pos hE2 (by positivity)
  linarith

/-! ## Section 2: Elementary properties of `q`, `M`, `R` and the three no-integral bounds -/

private lemma q_pos {T : ℝ} (hT : 0 < T) : 0 < q T := mul_pos hT (y_pos hT)

private lemma q_lt_one {T : ℝ} (hT : 0 < T) : q T < 1 := by
  have hm := m_pos T
  rw [m_eq T (ne_of_gt hT)] at hm
  unfold q
  have h1 : y T < 1 / T := by linarith
  have := mul_lt_mul_of_pos_left h1 hT
  rwa [mul_one_div_cancel (ne_of_gt hT)] at this

private lemma one_sub_q_eq {T : ℝ} (hT : 0 < T) : 1 - q T = T * m T := by
  rw [m_eq T (ne_of_gt hT)]
  unfold q
  field_simp [ne_of_gt hT]

private lemma one_sub_q_mul_y_eq {T : ℝ} (hT : 0 < T) : (1 - q T) * y T = q T * m T := by
  rw [one_sub_q_eq hT]
  unfold q
  ring

private lemma q_strictAntiOn : StrictAntiOn q (Ioi 0) := by
  refine strictAntiOn_of_deriv_neg (convex_Ioi 0) ?_ ?_
  · intro x hx
    exact ((hasDerivAt_id' x).fun_mul (hasDerivAt_y (ne_of_gt hx))).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    have hd : HasDerivAt q (y x + x * (-(y x * (1 + y x)))) x :=
      hd_eq ((hasDerivAt_id' x).fun_mul (hasDerivAt_y (ne_of_gt hx))) (by ring)
    rw [hd.deriv]
    have hy : 0 < y x := y_pos hx
    have hlt : 1 < x * (1 + y x) := by
      unfold y
      have he1 : 0 < Real.exp x - 1 := exp_sub_one_pos hx
      have h1 : Real.exp x - 1 < x * Real.exp x := by
        have := Real.add_one_lt_exp (neg_ne_zero.mpr (ne_of_gt hx))
        have he : 0 < Real.exp x := Real.exp_pos x
        have h2 : (-x + 1) * Real.exp x < 1 := by
          have := mul_lt_mul_of_pos_right this he
          rwa [← Real.exp_add, neg_add_cancel, Real.exp_zero] at this
        linarith
      have hrew : x * (1 + (Real.exp x - 1)⁻¹) - 1 = (x * Real.exp x - (Real.exp x - 1)) / (Real.exp x - 1) := by
        field_simp [ne_of_gt he1]; ring
      have : 0 < (x * Real.exp x - (Real.exp x - 1)) / (Real.exp x - 1) := div_pos (by linarith) he1
      linarith
    nlinarith

private lemma log_b_strictAnti : StrictAnti (fun u => Real.log (b u)) := by
  have hneg : StrictAntiOn (fun u => Real.log (b u)) (Iic 0) :=
    strictAntiOn_of_deriv_neg (convex_Iic 0) continuous_log_b.continuousOn (fun x hx => by
      rw [interior_Iic] at hx
      rw [(hasDerivAt_log_b (ne_of_lt hx)).deriv]
      exact neg_lt_zero.mpr (m_pos x))
  have hpos : StrictAntiOn (fun u => Real.log (b u)) (Ici 0) :=
    strictAntiOn_of_deriv_neg (convex_Ici 0) continuous_log_b.continuousOn (fun x hx => by
      rw [interior_Ici] at hx
      rw [(hasDerivAt_log_b (ne_of_gt hx)).deriv]
      exact neg_lt_zero.mpr (m_pos x))
  intro a c hac
  by_cases ha : a ≤ 0
  · by_cases hc : c ≤ 0
    · exact hneg ha hc hac
    · push Not at hc
      rcases eq_or_lt_of_le ha with rfl | ha'
      · exact hpos self_mem_Ici (le_of_lt hc) hc
      · exact lt_trans (hpos self_mem_Ici (le_of_lt hc) hc) (hneg ha self_mem_Iic ha')
  · push Not at ha
    exact hpos (le_of_lt ha) (le_of_lt (lt_trans ha hac)) hac

private lemma M_pos {T t : ℝ} (hT : 0 < T) : 0 < M T t := by
  unfold M
  exact sub_pos.mpr (log_b_strictAnti (by linarith))

private lemma exp_M_eq (T t : ℝ) : Real.exp (M T t) = b (t - T) / b t := by
  unfold M
  rw [Real.exp_sub, Real.exp_log (b_pos (t - T)), Real.exp_log (b_pos t)]

private lemma R_eq_one_sub_exp_neg_M (T t : ℝ) : R T t = 1 - Real.exp (-M T t) := by
  unfold R
  rw [Real.exp_neg, exp_M_eq, inv_div]

private lemma R_pos {T t : ℝ} (hT : 0 < T) : 0 < R T t := by
  rw [R_eq_one_sub_exp_neg_M]
  exact sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr (M_pos hT)))

private lemma R_lt_one (T t : ℝ) : R T t < 1 := by
  unfold R
  linarith [div_pos (b_pos t) (b_pos (t - T))]

private lemma R_mul_y_sub_eq_F {T t : ℝ} (hT : 0 < T) (ht : 0 < t) (hne : t ≠ T) :
    R T t * (y t - y T) = F T t := by
  unfold R F q
  rw [b_eq_div_exp t (ne_of_gt ht), b_eq_div_exp (t - T) (sub_ne_zero.mpr hne)]
  unfold y
  have heT : Real.exp T ≠ 0 := Real.exp_ne_zero T
  have het : Real.exp t ≠ 0 := Real.exp_ne_zero t
  have heT1 : Real.exp T - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt hT)
  have het1 : Real.exp t - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt ht)
  have h2 : Real.exp (-(t - T)) = Real.exp T / Real.exp t := by
    rw [neg_sub, Real.exp_sub]
  have h3 : Real.exp (-t) = (Real.exp t)⁻¹ := Real.exp_neg t
  rw [h2, h3]
  have hsub_ne : t - T ≠ 0 := sub_ne_zero.mpr hne
  have hdiff_exp : Real.exp t - Real.exp T ≠ 0 := by
    intro h0; exact hne (Real.exp_injective (sub_eq_zero.mp h0))
  field_simp [ne_of_gt ht, hsub_ne, heT, het, heT1, het1, hdiff_exp]
  ring

private lemma hasDerivAt_M {T t : ℝ} (ht : t ≠ 0) (hne : t ≠ T) :
    HasDerivAt (fun x => M T x) (m t - m (t - T)) t := by
  unfold M
  have h1 : HasDerivAt (fun x => Real.log (b (x - T))) (-m (t - T)) t := by
    have hg : HasDerivAt (fun x => x - T) 1 t := (hasDerivAt_id' t).sub_const T
    have hc : HasDerivAt ((fun x => Real.log (b x)) ∘ (fun x => x - T)) (-m (t - T) * 1) t :=
      (hasDerivAt_log_b (sub_ne_zero.mpr hne)).comp t hg
    exact hd_eq hc (by ring)
  have h2 : HasDerivAt (fun x => Real.log (b x)) (-m t) t := hasDerivAt_log_b ht
  exact hd_eq (h1.fun_sub h2) (by ring)

private lemma M_antitone {T : ℝ} (hT : 0 < T) : Antitone (fun t => M T t) := by
  have hcont : Continuous (fun t => M T t) :=
    (continuous_log_b.comp (continuous_id.sub continuous_const)).sub continuous_log_b
  have hderiv_le : ∀ x : ℝ, x ≠ 0 → x ≠ T → deriv (fun t => M T t) x ≤ 0 := fun x hx hne => by
    rw [(hasDerivAt_M hx hne).deriv]
    exact sub_nonpos.mpr (le_of_lt (m_strictAnti (by linarith)))
  have h1 : AntitoneOn (fun t => M T t) (Iic 0) :=
    antitoneOn_of_deriv_nonpos (convex_Iic 0) hcont.continuousOn
      (fun x hx => (hasDerivAt_M (ne_of_lt (by simpa using hx)) (ne_of_lt (lt_trans (by simpa using hx) hT))).differentiableAt.differentiableWithinAt)
      (fun x hx => hderiv_le x (ne_of_lt (by simpa using hx)) (ne_of_lt (lt_trans (by simpa using hx) hT)))
  have h2 : AntitoneOn (fun t => M T t) (Icc 0 T) :=
    antitoneOn_of_deriv_nonpos (convex_Icc 0 T) hcont.continuousOn
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hasDerivAt_M (ne_of_gt hx.1) (ne_of_lt hx.2)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        exact hderiv_le x (ne_of_gt hx.1) (ne_of_lt hx.2))
  have h3 : AntitoneOn (fun t => M T t) (Ici T) :=
    antitoneOn_of_deriv_nonpos (convex_Ici T) hcont.continuousOn
      (fun x hx => by
        rw [interior_Ici] at hx
        exact (hasDerivAt_M (ne_of_gt (lt_trans hT hx)) (ne_of_gt hx)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Ici] at hx
        exact hderiv_le x (ne_of_gt (lt_trans hT hx)) (ne_of_gt hx))
  intro a c hac
  by_cases ha0 : a ≤ 0
  · by_cases hc0 : c ≤ 0
    · exact h1 ha0 hc0 hac
    · push Not at hc0
      by_cases hcT : c ≤ T
      · exact le_trans (h2 (left_mem_Icc.mpr (le_of_lt hT)) ⟨le_of_lt hc0, hcT⟩ (le_of_lt hc0)) (h1 ha0 self_mem_Iic ha0)
      · push Not at hcT
        exact le_trans (h3 self_mem_Ici (le_of_lt hcT) (le_of_lt hcT))
          (le_trans (h2 (left_mem_Icc.mpr (le_of_lt hT)) (right_mem_Icc.mpr (le_of_lt hT)) (le_of_lt hT)) (h1 ha0 self_mem_Iic ha0))
  · push Not at ha0
    by_cases haT : a ≤ T
    · by_cases hcT : c ≤ T
      · exact h2 ⟨le_of_lt ha0, haT⟩ ⟨le_of_lt (lt_of_lt_of_le ha0 hac), hcT⟩ hac
      · push Not at hcT
        exact le_trans (h3 self_mem_Ici (le_of_lt hcT) (le_of_lt hcT))
          (h2 ⟨le_of_lt ha0, haT⟩ (right_mem_Icc.mpr (le_of_lt hT)) haT)
    · push Not at haT
      exact h3 (le_of_lt haT) (le_of_lt (lt_of_lt_of_le haT hac)) hac

private lemma hasDerivAt_log_R {T t : ℝ} (hT : 0 < T) (ht : t ≠ 0) (hne : t ≠ T) :
    HasDerivAt (fun x => Real.log (R T x)) (-(m (t - T) - m t) / (Real.exp (M T t) - 1)) t := by
  have heq : (fun x => Real.log (R T x)) = (fun x => Real.log (1 - Real.exp (-M T x))) := by
    ext x; rw [R_eq_one_sub_exp_neg_M]
  rw [heq]
  have hM : HasDerivAt (fun x => M T x) (m t - m (t - T)) t := hasDerivAt_M ht hne
  have h1 : HasDerivAt (fun x => 1 - Real.exp (-M T x)) (Real.exp (-M T t) * (m t - m (t - T))) t :=
    hd_eq ((hasDerivAt_const t (1 : ℝ)).fun_sub hM.fun_neg.exp) (by ring)
  have hpos : 1 - Real.exp (-M T t) ≠ 0 := by
    rw [← R_eq_one_sub_exp_neg_M]; exact ne_of_gt (R_pos hT)
  refine hd_eq (h1.log hpos) ?_
  have he : Real.exp (M T t) ≠ 0 := Real.exp_ne_zero _
  have he1 : Real.exp (M T t) - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt (M_pos hT))
  rw [Real.exp_neg]
  field_simp [he, he1]
  ring

/-! ### The three no-integral monotonicity bounds on `-R'/R` and `M` -/

private lemma hRat_strictMonoOn : StrictMonoOn hRat (Ioi 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioi 0) ?_ ?_
  · intro z hz
    have hz' : 0 < z := hz
    have hden : (1 + z + z ^ 2) ≠ 0 := by nlinarith
    have h1 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * z ^ 2) z := by simpa using hasDerivAt_pow 3 z
    have h2 : HasDerivAt (fun x : ℝ => 1 + x + x ^ 2) (1 + 2 * z) z :=
      hd_eq (((hasDerivAt_const z (1 : ℝ)).fun_add (hasDerivAt_id' z)).fun_add (hasDerivAt_pow 2 z)) (by ring)
    exact (h1.fun_div h2 hden).continuousAt.continuousWithinAt
  · intro z hz
    rw [interior_Ioi] at hz
    have hz' : 0 < z := hz
    have hden : (1 + z + z ^ 2) ≠ 0 := by nlinarith
    have h1 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * z ^ 2) z := by simpa using hasDerivAt_pow 3 z
    have h2 : HasDerivAt (fun x : ℝ => 1 + x + x ^ 2) (1 + 2 * z) z :=
      hd_eq (((hasDerivAt_const z (1 : ℝ)).fun_add (hasDerivAt_id' z)).fun_add (hasDerivAt_pow 2 z)) (by ring)
    have hd : HasDerivAt hRat ((3 * z ^ 2 * (1 + z + z ^ 2) - z ^ 3 * (1 + 2 * z)) / (1 + z + z ^ 2) ^ 2) z :=
      h1.fun_div h2 hden
    rw [hd.deriv]
    have hnum : 0 < 3 * z ^ 2 * (1 + z + z ^ 2) - z ^ 3 * (1 + 2 * z) := by nlinarith [sq_pos_of_pos hz']
    exact div_pos hnum (sq_pos_of_ne_zero hden)

private lemma hRat_le_sq_div_three {z : ℝ} (hz : 0 < z) : hRat z ≤ z ^ 2 / 3 := by
  unfold hRat
  have hden : 0 < 1 + z + z ^ 2 := by nlinarith
  rw [div_le_div_iff₀ hden (by norm_num : (0 : ℝ) < 3)]
  nlinarith [sq_nonneg (1 - z)]

private lemma neg_Rprime_div_R_le_ub1 {T t : ℝ} (hT : 0 < T) :
    (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤ (1 - m t) * hRat (Real.exp (-M T t / 3)) := by
  let f : ℝ → ℝ := fun u => Real.log (1 - m u) + Real.log (b u) / 3
  have hf_cont : Continuous f :=
    ((continuous_const.sub continuous_m).log (fun u => ne_of_gt (sub_pos.mpr (m_lt_one u)))).add
      (continuous_log_b.div_const 3)
  have hf_deriv : ∀ u ≠ 0, HasDerivAt f (V u / (1 - m u) - m u / 3) u := fun u hu => by
    have h1m : 1 - m u ≠ 0 := ne_of_gt (sub_pos.mpr (m_lt_one u))
    have h1 : HasDerivAt (fun x => Real.log (1 - m x)) (V u / (1 - m u)) u :=
      hd_eq (((hasDerivAt_const u (1 : ℝ)).fun_sub (hasDerivAt_m hu)).log h1m) (by ring)
    have h2 : HasDerivAt (fun x => Real.log (b x) / 3) (-m u / 3) u :=
      (hasDerivAt_log_b hu).div_const 3
    exact hd_eq (h1.fun_add h2) (by ring)
  have hf_nonpos : ∀ u ≠ 0, V u / (1 - m u) - m u / 3 ≤ 0 := fun u _ => by
    have h1m : 0 < 1 - m u := sub_pos.mpr (m_lt_one u)
    rw [sub_nonpos, div_le_div_iff₀ h1m (by norm_num : (0 : ℝ) < 3)]
    linarith [three_V_le_m_one_sub_m u]
  have hf_anti : Antitone f := by
    have hneg : AntitoneOn f (Iic 0) :=
      antitoneOn_of_deriv_nonpos (convex_Iic 0) hf_cont.continuousOn
        (fun x hx => (hf_deriv x (ne_of_lt (by simpa using hx))).differentiableAt.differentiableWithinAt)
        (fun x hx => by
          rw [interior_Iic] at hx
          rw [(hf_deriv x (ne_of_lt hx)).deriv]
          exact hf_nonpos x (ne_of_lt hx))
    have hpos : AntitoneOn f (Ici 0) :=
      antitoneOn_of_deriv_nonpos (convex_Ici 0) hf_cont.continuousOn
        (fun x hx => (hf_deriv x (ne_of_gt (by simpa using hx))).differentiableAt.differentiableWithinAt)
        (fun x hx => by
          rw [interior_Ici] at hx
          rw [(hf_deriv x (ne_of_gt hx)).deriv]
          exact hf_nonpos x (ne_of_gt hx))
    intro a c hac
    by_cases ha : a ≤ 0
    · by_cases hc : c ≤ 0
      · exact hneg ha hc hac
      · push Not at hc
        exact le_trans (hpos self_mem_Ici (le_of_lt hc) (le_of_lt hc)) (hneg ha self_mem_Iic ha)
    · push Not at ha
      exact hpos (le_of_lt ha) (le_of_lt (lt_of_lt_of_le ha hac)) hac
  have hle : f t ≤ f (t - T) := hf_anti (by linarith)
  have hlog_ineq : Real.log ((1 - m t) / (1 - m (t - T))) ≤ M T t / 3 := by
    have h1 : 0 < 1 - m t := sub_pos.mpr (m_lt_one t)
    have h2 : 0 < 1 - m (t - T) := sub_pos.mpr (m_lt_one (t - T))
    rw [Real.log_div (ne_of_gt h1) (ne_of_gt h2)]
    dsimp only [f] at hle
    unfold M
    linarith
  have hexp_ineq : (1 - m t) / (1 - m (t - T)) ≤ Real.exp (M T t / 3) := by
    have h1 : 0 < (1 - m t) / (1 - m (t - T)) := div_pos (sub_pos.mpr (m_lt_one t)) (sub_pos.mpr (m_lt_one (t - T)))
    rw [← Real.log_le_iff_le_exp h1]
    exact hlog_ineq
  have h1mT : 0 < 1 - m (t - T) := sub_pos.mpr (m_lt_one (t - T))
  have h1mt : 0 < 1 - m t := sub_pos.mpr (m_lt_one t)
  have hstep : 1 - m t ≤ (1 - m (t - T)) * Real.exp (M T t / 3) := by
    have := (div_le_iff₀ h1mT).mp hexp_ineq
    linarith
  have hnum : m (t - T) - m t ≤ (1 - m t) * (1 - Real.exp (-M T t / 3)) := by
    have hmul : (1 - m t) * Real.exp (-M T t / 3) ≤ 1 - m (t - T) := by
      have hprod : Real.exp (M T t / 3) * Real.exp (-M T t / 3) = 1 := by
        rw [← Real.exp_add]; simp [neg_div]
      nlinarith [mul_le_mul_of_nonneg_right hstep (le_of_lt (Real.exp_pos (-M T t / 3)))]
    linarith
  have hMpos : 0 < M T t := M_pos hT
  have heM1 : 0 < Real.exp (M T t) - 1 := exp_sub_one_pos hMpos
  have hid : (1 - Real.exp (-M T t / 3)) / (Real.exp (M T t) - 1) = hRat (Real.exp (-M T t / 3)) := by
    set z : ℝ := Real.exp (-M T t / 3)
    have hz : 0 < z := Real.exp_pos _
    have hz3 : z ^ 3 * Real.exp (M T t) = 1 := by
      dsimp only [z]
      rw [← Real.exp_nat_mul, ← Real.exp_add]
      have : (3 : ℕ) * (-M T t / 3) + M T t = 0 := by push_cast; ring
      rw [this, Real.exp_zero]
    have hEM : Real.exp (M T t) = (z ^ 3)⁻¹ := eq_inv_of_mul_eq_one_right hz3
    have hz1 : z ≠ 1 := by
      intro h0
      have h0' : Real.exp (-M T t / 3) = Real.exp 0 := by simpa [z] using h0
      have := Real.exp_injective h0'
      linarith
    have hden2 : 1 + z + z ^ 2 ≠ 0 := by nlinarith
    have hne3 : 1 - z ^ 3 ≠ 0 := by
      have hfac : 1 - z ^ 3 = (1 - z) * (1 + z + z ^ 2) := by ring
      rw [hfac]; exact mul_ne_zero (sub_ne_zero.mpr (Ne.symm hz1)) hden2
    unfold hRat
    rw [hEM]
    field_simp [ne_of_gt hz, hden2, hne3]
    ring
  calc (m (t - T) - m t) / (Real.exp (M T t) - 1)
      ≤ ((1 - m t) * (1 - Real.exp (-M T t / 3))) / (Real.exp (M T t) - 1) := by gcongr
    _ = (1 - m t) * ((1 - Real.exp (-M T t / 3)) / (Real.exp (M T t) - 1)) := by ring
    _ = (1 - m t) * hRat (Real.exp (-M T t / 3)) := by rw [hid]

private lemma neg_Rprime_div_R_lt_m {T t : ℝ} (hT : 0 < T) (ht : T < t) :
    (m (t - T) - m t) / (Real.exp (M T t) - 1) < m t := by
  let g : ℝ → ℝ := fun u => Real.log (m u) - Real.log (b u)
  have hg_mono : StrictMonoOn g (Ioi 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioi 0) ?_ ?_
    · intro u hu
      exact ((continuous_m.log (fun x => ne_of_gt (m_pos x))).sub continuous_log_b).continuousAt.continuousWithinAt
    · intro u hu
      rw [interior_Ioi] at hu
      have hd : HasDerivAt g (-V u / m u + m u) u :=
        hd_eq (((hasDerivAt_m (ne_of_gt hu)).log (ne_of_gt (m_pos u))).fun_sub
          (hasDerivAt_log_b (ne_of_gt hu))) (by ring)
      rw [hd.deriv]
      have hm : 0 < m u := m_pos u
      have hv : V u < m u ^ 2 := V_lt_m_sq hu
      have : -V u / m u + m u = (m u ^ 2 - V u) / m u := by field_simp [ne_of_gt hm]; ring
      rw [this]
      exact div_pos (by linarith) hm
  have hlt : g (t - T) < g t := hg_mono (sub_pos.mpr ht) (lt_trans hT ht) (by linarith)
  have hlog : Real.log (m (t - T) / m t) < M T t := by
    rw [Real.log_div (ne_of_gt (m_pos (t - T))) (ne_of_gt (m_pos t))]
    dsimp only [g] at hlt
    unfold M
    linarith
  have hexp : m (t - T) / m t < Real.exp (M T t) := by
    rw [← Real.log_lt_iff_lt_exp (div_pos (m_pos (t - T)) (m_pos t))]
    exact hlog
  have hmt : 0 < m t := m_pos t
  have hmul : m (t - T) < m t * Real.exp (M T t) := by
    have := (div_lt_iff₀ hmt).mp hexp
    linarith
  have heM1 : 0 < Real.exp (M T t) - 1 := exp_sub_one_pos (M_pos hT)
  rw [div_lt_iff₀ heM1]
  linarith

private lemma exp_neg_M_div_three_le {T t : ℝ} (hT : 0 < T) (ht : T ≤ t) :
    Real.exp (-M T t / 3) ≤ 1 - T * m t / 3 := by
  let p : ℝ → ℝ := fun u => (m u)⁻¹ - u / 3
  have hp_cont : Continuous p :=
    (continuous_m.inv₀ (fun u => ne_of_gt (m_pos u))).sub (continuous_id.div_const 3)
  have hp_mono : StrictMonoOn p (Ici 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici 0) hp_cont.continuousOn (fun u hu => ?_)
    rw [interior_Ici] at hu
    have h1 : HasDerivAt (fun x => (m x)⁻¹) (V u / m u ^ 2) u :=
      hd_eq ((hasDerivAt_m (ne_of_gt hu)).fun_inv (ne_of_gt (m_pos u))) (by ring)
    have h2 : HasDerivAt (fun x => x / 3) (1 / 3) u :=
      hd_eq ((hasDerivAt_id' u).div_const 3) (by ring)
    rw [(h1.fun_sub h2).deriv]
    have hm : 0 < m u := m_pos u
    have hv := m_sq_lt_three_V hu
    rw [sub_pos, div_lt_div_iff₀ (by norm_num : (0 : ℝ) < 3) (sq_pos_of_pos hm)]
    linarith
  have hp_le : ∀ u ∈ Icc (t - T) t, (m u)⁻¹ ≤ (m t)⁻¹ - (t - u) / 3 := fun u hu => by
    have hu0 : 0 ≤ u := le_trans (sub_nonneg.mpr ht) hu.1
    have hle := hp_mono.monotoneOn hu0 (le_trans hu0 hu.2) hu.2
    dsimp only [p] at hle
    linarith
  have hpos_lin : ∀ u ∈ Icc (t - T) t, 0 < (m t)⁻¹ - (t - u) / 3 := fun u hu =>
    lt_of_lt_of_le (inv_pos.mpr (m_pos u)) (hp_le u hu)
  let g : ℝ → ℝ := fun u => Real.log (b u) + 3 * Real.log ((m t)⁻¹ - (t - u) / 3)
  have hg_cont : ContinuousOn g (Icc (t - T) t) := by
    refine continuous_log_b.continuousOn.add ?_
    refine continuousOn_const.mul ?_
    refine ContinuousOn.log ?_ (fun u hu => ne_of_gt (hpos_lin u hu))
    fun_prop
  have hg_anti : AntitoneOn g (Icc (t - T) t) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc (t - T) t) hg_cont ?_ ?_
    · intro u hu
      rw [interior_Icc] at hu
      have hu0 : 0 < u := lt_of_le_of_lt (sub_nonneg.mpr ht) hu.1
      have hlin : (m t)⁻¹ - (t - u) / 3 ≠ 0 := ne_of_gt (hpos_lin u ⟨le_of_lt hu.1, le_of_lt hu.2⟩)
      have h1 := hasDerivAt_log_b (ne_of_gt hu0)
      have h2 : HasDerivAt (fun x => (m t)⁻¹ - (t - x) / 3) (1 / 3) u :=
        hd_eq ((hasDerivAt_const u ((m t)⁻¹)).fun_sub (((hasDerivAt_const u t).fun_sub (hasDerivAt_id' u)).div_const 3)) (by ring)
      exact (h1.fun_add ((h2.log hlin).const_mul 3)).differentiableAt.differentiableWithinAt
    · intro u hu
      rw [interior_Icc] at hu
      have hu0 : 0 < u := lt_of_le_of_lt (sub_nonneg.mpr ht) hu.1
      have hlin_pos : 0 < (m t)⁻¹ - (t - u) / 3 := hpos_lin u ⟨le_of_lt hu.1, le_of_lt hu.2⟩
      have h1 := hasDerivAt_log_b (ne_of_gt hu0)
      have h2 : HasDerivAt (fun x => (m t)⁻¹ - (t - x) / 3) (1 / 3) u :=
        hd_eq ((hasDerivAt_const u ((m t)⁻¹)).fun_sub (((hasDerivAt_const u t).fun_sub (hasDerivAt_id' u)).div_const 3)) (by ring)
      have hd : HasDerivAt g (-m u + ((m t)⁻¹ - (t - u) / 3)⁻¹) u := by
        refine hd_eq (h1.fun_add ((h2.log (ne_of_gt hlin_pos)).const_mul 3)) ?_
        have hne := ne_of_gt hlin_pos
        field_simp [hne]
      rw [hd.deriv]
      have hmu : 0 < m u := m_pos u
      have hinv := hp_le u ⟨le_of_lt hu.1, le_of_lt hu.2⟩
      have hle_inv : ((m t)⁻¹ - (t - u) / 3)⁻¹ ≤ m u := by
        rw [inv_le_comm₀ hlin_pos hmu]
        exact hinv
      linarith
  have hgt : g t ≤ g (t - T) :=
    hg_anti (left_mem_Icc.mpr (by linarith)) (right_mem_Icc.mpr (by linarith)) (by linarith)
  have hlinT : 0 < (m t)⁻¹ - T / 3 := by
    have := hpos_lin (t - T) (left_mem_Icc.mpr (by linarith))
    simpa [sub_sub_cancel] using this
  have hmt : 0 < m t := m_pos t
  have h1sub : 0 < 1 - T * m t / 3 := by
    have : 1 - T * m t / 3 = m t * ((m t)⁻¹ - T / 3) := by field_simp [ne_of_gt hmt]
    rw [this]; positivity
  have hlog_final : -M T t / 3 ≤ Real.log (1 - T * m t / 3) := by
    dsimp only [g] at hgt
    have hsub : t - (t - T) = T := by ring
    rw [sub_self, zero_div, sub_zero, hsub] at hgt
    have hlog_rat : Real.log (1 - T * m t / 3) = Real.log ((m t)⁻¹ - T / 3) - Real.log ((m t)⁻¹) := by
      rw [← Real.log_div (ne_of_gt hlinT) (ne_of_gt (inv_pos.mpr hmt))]
      congr 1
      field_simp [ne_of_gt hmt]
    rw [hlog_rat]
    unfold M
    linarith
  rwa [← Real.exp_le_exp, Real.exp_log h1sub] at hlog_final

private lemma exp_neg_M_div_three_le_of_le {T t : ℝ} (hT : 0 < T) (ht : t ≤ T) :
    Real.exp (-M T t / 3) ≤ 1 - (1 - q T) / 3 := by
  have hM : M T T ≤ M T t := M_antitone hT ht
  have h1 : Real.exp (-M T t / 3) ≤ Real.exp (-M T T / 3) :=
    Real.exp_le_exp.mpr (by linarith)
  have h2 : Real.exp (-M T T / 3) ≤ 1 - T * m T / 3 := exp_neg_M_div_three_le hT le_rfl
  rw [← one_sub_q_eq hT] at h2
  exact le_trans h1 h2


/-! ## Section 3: Padé/Taylor bounds on `q(T)`, convexity of `L_T`, and `G' > 0` -/

private lemma q_lt_quad {T : ℝ} (hT : 0 < T) : q T < 1 - T / 2 + T ^ 2 / 12 := by
  -- Proof via d/dx [exp(-x) * (12 + 6*x + x^2) / (12 - 6*x + x^2)] = -x^4 * exp(-x) / (12 - 6*x + x^2)^2 < 0
  let P2p : ℝ → ℝ := fun x => 12 + 6 * x + x ^ 2
  let P2m : ℝ → ℝ := fun x => 12 - 6 * x + x ^ 2
  have hP2m_pos : ∀ x : ℝ, 0 < P2m x := fun x => by
    dsimp only [P2m]; nlinarith [sq_nonneg (x - 3)]
  let g : ℝ → ℝ := fun x => Real.exp (-x) * (P2p x / P2m x)
  have hg_anti : StrictAntiOn g (Ici 0) := by
    refine strictAntiOn_of_deriv_neg (convex_Ici 0) ?_ ?_
    · refine (Real.continuous_exp.comp continuous_neg).continuousOn.mul ?_
      refine ContinuousOn.div (by fun_prop) (by fun_prop) (fun x _ => ne_of_gt (hP2m_pos x))
    · intro x hx
      rw [interior_Ici] at hx
      have h1 : HasDerivAt P2p (6 + 2 * x) x :=
        hd_eq (((hasDerivAt_const x (12 : ℝ)).fun_add ((hasDerivAt_id' x).const_mul 6)).fun_add (hasDerivAt_pow 2 x)) (by ring)
      have h2 : HasDerivAt P2m (-6 + 2 * x) x :=
        hd_eq (((hasDerivAt_const x (12 : ℝ)).fun_sub ((hasDerivAt_id' x).const_mul 6)).fun_add (hasDerivAt_pow 2 x)) (by ring)
      have hq := h1.fun_div h2 (ne_of_gt (hP2m_pos x))
      have hd : HasDerivAt g (-(x ^ 4 * Real.exp (-x) / P2m x ^ 2)) x := by
        refine hd_eq ((hasDerivAt_exp_neg x).fun_mul hq) ?_
        have hne := ne_of_gt (hP2m_pos x)
        dsimp only [P2p, P2m] at hne ⊢
        field_simp [hne]; ring
      rw [hd.deriv]
      have hpos : 0 < x ^ 4 * Real.exp (-x) / P2m x ^ 2 := by
        have hx' : 0 < x := hx
        have := hP2m_pos x
        positivity
      linarith
  have hlt : g T < g 0 := hg_anti self_mem_Ici (le_of_lt hT) hT
  have hg0 : g 0 = 1 := by dsimp only [g, P2p, P2m]; norm_num
  rw [hg0] at hlt
  have hP2mT : 0 < P2m T := hP2m_pos T
  have hexp_gt : P2p T / P2m T < Real.exp T := by
    have h1 : Real.exp (-T) * (P2p T / P2m T) < 1 := hlt
    have he : 0 < Real.exp T := Real.exp_pos T
    have hmul := mul_lt_mul_of_pos_left h1 he
    rw [← mul_assoc, ← Real.exp_add, add_neg_cancel, Real.exp_zero, one_mul, mul_one] at hmul
    exact hmul
  have hexp_sub : 12 * T / P2m T < Real.exp T - 1 := by
    have hdiff : P2p T / P2m T - 1 = 12 * T / P2m T := by
      have hne := ne_of_gt hP2mT
      dsimp only [P2p, P2m] at hne ⊢
      field_simp [hne]; ring
    linarith
  have he1 : 0 < Real.exp T - 1 := exp_sub_one_pos hT
  unfold q y
  rw [mul_inv_lt_iff₀ he1]
  have hmul := mul_lt_mul_of_pos_right hexp_sub (div_pos hP2mT (by norm_num : (0 : ℝ) < 12))
  have hlhs : 12 * T / P2m T * (P2m T / 12) = T := by
    have hne := ne_of_gt hP2mT; field_simp [hne]
  have hrhs : (Real.exp T - 1) * (P2m T / 12) = (1 - T / 2 + T ^ 2 / 12) * (Real.exp T - 1) := by
    dsimp only [P2m]; ring
  linarith

private lemma q_gt_quartic {T : ℝ} (hT : 0 < T) :
    1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720 < q T := by
  -- Proof via f(T) = 720*T - (exp T - 1)*(720 - 360*T + 60*T^2 - T^4) having f^(5)(T) = exp T * T^2 * (60 + 20*T + T^2) > 0
  have hf4 : ∀ x > 0, 0 < Real.exp x * (24 - 24 * x + 12 * x ^ 2 + 16 * x ^ 3 + x ^ 4) - 24 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => Real.exp s * (24 - 24 * s + 12 * s ^ 2 + 16 * s ^ 3 + s ^ 4) - 24)
      (f' := fun z => Real.exp z * (z ^ 2 * (60 + 20 * z + z ^ 2)))
      (by fun_prop) (fun z _ => ?_) (fun z hz => by positivity) (by norm_num) hx
    have h2 : HasDerivAt (fun w : ℝ => 24 - 24 * w + 12 * w ^ 2 + 16 * w ^ 3 + w ^ 4)
        (-24 + 24 * z + 48 * z ^ 2 + 4 * z ^ 3) z :=
      hd_eq (((((hasDerivAt_const z (24 : ℝ)).fun_sub ((hasDerivAt_id' z).const_mul 24)).fun_add
        ((hasDerivAt_pow 2 z).const_mul 12)).fun_add ((hasDerivAt_pow 3 z).const_mul 16)).fun_add
        (hasDerivAt_pow 4 z)) (by ring)
    exact hd_eq (((Real.hasDerivAt_exp z).fun_mul h2).sub_const 24) (by ring)
  have hf3 : ∀ x > 0, 0 < Real.exp x * (24 * x - 24 * x ^ 2 + 12 * x ^ 3 + x ^ 4) - 24 * x := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => Real.exp s * (24 * s - 24 * s ^ 2 + 12 * s ^ 3 + s ^ 4) - 24 * s)
      (by fun_prop) (fun z _ => ?_) hf4 (by norm_num) hx
    have h2 : HasDerivAt (fun w : ℝ => 24 * w - 24 * w ^ 2 + 12 * w ^ 3 + w ^ 4)
        (24 - 48 * z + 36 * z ^ 2 + 4 * z ^ 3) z :=
      hd_eq (((((hasDerivAt_id' z).const_mul 24).fun_sub ((hasDerivAt_pow 2 z).const_mul 24)).fun_add
        ((hasDerivAt_pow 3 z).const_mul 12)).fun_add (hasDerivAt_pow 4 z)) (by ring)
    exact hd_eq (((Real.hasDerivAt_exp z).fun_mul h2).fun_sub ((hasDerivAt_id' z).const_mul 24)) (by ring)
  have hf2 : ∀ x > 0, 0 < Real.exp x * (-120 + 120 * x - 48 * x ^ 2 + 8 * x ^ 3 + x ^ 4) + 120 - 12 * x ^ 2 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => Real.exp s * (-120 + 120 * s - 48 * s ^ 2 + 8 * s ^ 3 + s ^ 4) + 120 - 12 * s ^ 2)
      (by fun_prop) (fun z _ => ?_) hf3 (by norm_num) hx
    have h2 : HasDerivAt (fun w : ℝ => -120 + 120 * w - 48 * w ^ 2 + 8 * w ^ 3 + w ^ 4)
        (120 - 96 * z + 24 * z ^ 2 + 4 * z ^ 3) z :=
      hd_eq (((((hasDerivAt_const z (-120 : ℝ)).fun_add ((hasDerivAt_id' z).const_mul 120)).fun_sub
        ((hasDerivAt_pow 2 z).const_mul 48)).fun_add ((hasDerivAt_pow 3 z).const_mul 8)).fun_add
        (hasDerivAt_pow 4 z)) (by ring)
    exact hd_eq ((((Real.hasDerivAt_exp z).fun_mul h2).add_const 120).fun_sub ((hasDerivAt_pow 2 z).const_mul 12)) (by ring)
  have hf1 : ∀ x > 0, 0 < Real.exp x * (-360 + 240 * x - 60 * x ^ 2 + 4 * x ^ 3 + x ^ 4) + 360 + 120 * x - 4 * x ^ 3 := fun x hx => by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => Real.exp s * (-360 + 240 * s - 60 * s ^ 2 + 4 * s ^ 3 + s ^ 4) + 360 + 120 * s - 4 * s ^ 3)
      (by fun_prop) (fun z _ => ?_) hf2 (by norm_num) hx
    have h2 : HasDerivAt (fun w : ℝ => -360 + 240 * w - 60 * w ^ 2 + 4 * w ^ 3 + w ^ 4)
        (240 - 120 * z + 12 * z ^ 2 + 4 * z ^ 3) z :=
      hd_eq (((((hasDerivAt_const z (-360 : ℝ)).fun_add ((hasDerivAt_id' z).const_mul 240)).fun_sub
        ((hasDerivAt_pow 2 z).const_mul 60)).fun_add ((hasDerivAt_pow 3 z).const_mul 4)).fun_add
        (hasDerivAt_pow 4 z)) (by ring)
    exact hd_eq (((((Real.hasDerivAt_exp z).fun_mul h2).add_const 360).fun_add
      ((hasDerivAt_id' z).const_mul 120)).fun_sub ((hasDerivAt_pow 3 z).const_mul 4)) (by ring)
  have hf0 : 0 < 720 * T - (Real.exp T - 1) * (720 - 360 * T + 60 * T ^ 2 - T ^ 4) := by
    refine pos_of_deriv_pos_on_Ioi
      (fun s => 720 * s - (Real.exp s - 1) * (720 - 360 * s + 60 * s ^ 2 - s ^ 4))
      (by fun_prop) (fun z _ => ?_) hf1 (by norm_num) hT
    have h2 : HasDerivAt (fun w : ℝ => 720 - 360 * w + 60 * w ^ 2 - w ^ 4)
        (-360 + 120 * z - 4 * z ^ 3) z :=
      hd_eq ((((hasDerivAt_const z (720 : ℝ)).fun_sub ((hasDerivAt_id' z).const_mul 360)).fun_add
        ((hasDerivAt_pow 2 z).const_mul 60)).fun_sub (hasDerivAt_pow 4 z)) (by ring)
    exact hd_eq (((hasDerivAt_id' z).const_mul 720).fun_sub
      (((Real.hasDerivAt_exp z).sub_const 1).fun_mul h2)) (by ring)
  have he1 : 0 < Real.exp T - 1 := exp_sub_one_pos hT
  unfold q y
  rw [lt_mul_inv_iff₀ he1]
  linarith

private lemma q_lt_pade4 {T : ℝ} (hT : 0 < T) :
    q T < (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) / (1680 + 40 * T ^ 2) := by
  let P4p : ℝ → ℝ := fun x => 1680 + 840 * x + 180 * x ^ 2 + 20 * x ^ 3 + x ^ 4
  let P4m : ℝ → ℝ := fun x => 1680 - 840 * x + 180 * x ^ 2 - 20 * x ^ 3 + x ^ 4
  have hP4m_pos : ∀ x : ℝ, 0 < P4m x := fun x => by
    dsimp only [P4m]
    nlinarith [sq_nonneg (x ^ 2 - 10 * x + 30), sq_nonneg (x - 6)]
  let g : ℝ → ℝ := fun x => Real.exp (-x) * (P4p x / P4m x)
  have hg_anti : StrictAntiOn g (Ici 0) := by
    refine strictAntiOn_of_deriv_neg (convex_Ici 0) ?_ ?_
    · refine (Real.continuous_exp.comp continuous_neg).continuousOn.mul ?_
      refine ContinuousOn.div (by fun_prop) (by fun_prop) (fun x _ => ne_of_gt (hP4m_pos x))
    · intro x hx
      rw [interior_Ici] at hx
      have h1 : HasDerivAt P4p (840 + 360 * x + 60 * x ^ 2 + 4 * x ^ 3) x :=
        hd_eq (((((hasDerivAt_const x (1680 : ℝ)).fun_add ((hasDerivAt_id' x).const_mul 840)).fun_add
          ((hasDerivAt_pow 2 x).const_mul 180)).fun_add ((hasDerivAt_pow 3 x).const_mul 20)).fun_add
          (hasDerivAt_pow 4 x)) (by ring)
      have h2 : HasDerivAt P4m (-840 + 360 * x - 60 * x ^ 2 + 4 * x ^ 3) x :=
        hd_eq (((((hasDerivAt_const x (1680 : ℝ)).fun_sub ((hasDerivAt_id' x).const_mul 840)).fun_add
          ((hasDerivAt_pow 2 x).const_mul 180)).fun_sub ((hasDerivAt_pow 3 x).const_mul 20)).fun_add
          (hasDerivAt_pow 4 x)) (by ring)
      have hq := h1.fun_div h2 (ne_of_gt (hP4m_pos x))
      have hd : HasDerivAt g (-(x ^ 8 * Real.exp (-x) / P4m x ^ 2)) x := by
        refine hd_eq ((hasDerivAt_exp_neg x).fun_mul hq) ?_
        have hne := ne_of_gt (hP4m_pos x)
        dsimp only [P4p, P4m] at hne ⊢
        field_simp [hne]; ring
      rw [hd.deriv]
      have hx' : 0 < x := hx
      have := hP4m_pos x
      have hpos : 0 < x ^ 8 * Real.exp (-x) / P4m x ^ 2 := by positivity
      linarith
  have hlt : g T < g 0 := hg_anti self_mem_Ici (le_of_lt hT) hT
  have hg0 : g 0 = 1 := by dsimp only [g, P4p, P4m]; norm_num
  rw [hg0] at hlt
  have hP4mT : 0 < P4m T := hP4m_pos T
  have hexp_gt : P4p T / P4m T < Real.exp T := by
    have h1 : Real.exp (-T) * (P4p T / P4m T) < 1 := hlt
    have he : 0 < Real.exp T := Real.exp_pos T
    have hmul := mul_lt_mul_of_pos_left h1 he
    rw [← mul_assoc, ← Real.exp_add, add_neg_cancel, Real.exp_zero, one_mul, mul_one] at hmul
    exact hmul
  have hexp_sub : T * (1680 + 40 * T ^ 2) / P4m T < Real.exp T - 1 := by
    have hdiff : P4p T / P4m T - 1 = T * (1680 + 40 * T ^ 2) / P4m T := by
      have hne := ne_of_gt hP4mT
      dsimp only [P4p, P4m] at hne ⊢
      rw [div_sub_one hne]
      congr 1; ring
    linarith
  have he1 : 0 < Real.exp T - 1 := exp_sub_one_pos hT
  have hD4 : 0 < 1680 + 40 * T ^ 2 := by positivity
  unfold q y
  rw [mul_inv_lt_iff₀ he1]
  have hmul := mul_lt_mul_of_pos_right hexp_sub (div_pos hP4mT hD4)
  have hlhs : T * (1680 + 40 * T ^ 2) / P4m T * (P4m T / (1680 + 40 * T ^ 2)) = T := by
    field_simp [ne_of_gt hP4mT, ne_of_gt hD4]
  have hrhs : (Real.exp T - 1) * (P4m T / (1680 + 40 * T ^ 2)) =
      (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) / (1680 + 40 * T ^ 2) * (Real.exp T - 1) := by
    dsimp only [P4m]; ring
  linarith

private lemma q_gt_pade3_half {T : ℝ} (hT : 0 < T) (hT6 : T ≤ 6) :
    (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 / (96 * (240 + T ^ 2) * (40 + T ^ 2)) < q T := by
  let P3p : ℝ → ℝ := fun x => 120 + 60 * x + 12 * x ^ 2 + x ^ 3
  let P3m : ℝ → ℝ := fun x => 120 - 60 * x + 12 * x ^ 2 - x ^ 3
  have hP3m_pos : ∀ x ∈ Icc (0 : ℝ) 3, 0 < P3m x := fun x hx => by
    dsimp only [P3m]
    have hs : 0 ≤ 3 - x := by linarith [hx.2]
    have hid : 120 - 60 * x + 12 * x ^ 2 - x ^ 3 =
        21 + 15 * (3 - x) + 3 * (3 - x) ^ 2 + (3 - x) ^ 3 := by ring
    rw [hid]; positivity
  let g : ℝ → ℝ := fun x => Real.exp (-x) * (P3p x / P3m x)
  have hg_mono : StrictMonoOn g (Icc 0 3) := by
    refine strictMonoOn_of_deriv_pos (convex_Icc 0 3) ?_ ?_
    · refine (Real.continuous_exp.comp continuous_neg).continuousOn.mul ?_
      refine ContinuousOn.div (by fun_prop) (by fun_prop) (fun x hx => ne_of_gt (hP3m_pos x hx))
    · intro x hx
      rw [interior_Icc] at hx
      have hPm : 0 < P3m x := hP3m_pos x ⟨le_of_lt hx.1, le_of_lt hx.2⟩
      have h1 : HasDerivAt P3p (60 + 24 * x + 3 * x ^ 2) x :=
        hd_eq ((((hasDerivAt_const x (120 : ℝ)).fun_add ((hasDerivAt_id' x).const_mul 60)).fun_add
          ((hasDerivAt_pow 2 x).const_mul 12)).fun_add (hasDerivAt_pow 3 x)) (by ring)
      have h2 : HasDerivAt P3m (-60 + 24 * x - 3 * x ^ 2) x :=
        hd_eq ((((hasDerivAt_const x (120 : ℝ)).fun_sub ((hasDerivAt_id' x).const_mul 60)).fun_add
          ((hasDerivAt_pow 2 x).const_mul 12)).fun_sub (hasDerivAt_pow 3 x)) (by ring)
      have hq := h1.fun_div h2 (ne_of_gt hPm)
      have hd : HasDerivAt g (x ^ 6 * Real.exp (-x) / P3m x ^ 2) x := by
        refine hd_eq ((hasDerivAt_exp_neg x).fun_mul hq) ?_
        have hne := ne_of_gt hPm
        dsimp only [P3p, P3m] at hne ⊢
        field_simp [hne]; ring
      rw [hd.deriv]
      have hx' : 0 < x := hx.1
      positivity
  have hx_mem : T / 2 ∈ Icc (0 : ℝ) 3 := ⟨by linarith, by linarith⟩
  have hgt : g 0 < g (T / 2) := hg_mono (left_mem_Icc.mpr (by norm_num)) hx_mem (by linarith)
  have hg0 : g 0 = 1 := by dsimp only [g, P3p, P3m]; norm_num
  rw [hg0] at hgt
  have hPm : 0 < P3m (T / 2) := hP3m_pos (T / 2) hx_mem
  have hexp_half : Real.exp (T / 2) < P3p (T / 2) / P3m (T / 2) := by
    have h1 : 1 < Real.exp (-(T / 2)) * (P3p (T / 2) / P3m (T / 2)) := hgt
    have he : 0 < Real.exp (T / 2) := Real.exp_pos _
    have hmul := mul_lt_mul_of_pos_left h1 he
    rw [mul_one, ← mul_assoc, ← Real.exp_add, add_neg_cancel, Real.exp_zero, one_mul] at hmul
    exact hmul
  have hexp_sq : Real.exp T < (P3p (T / 2) / P3m (T / 2)) ^ 2 := by
    have hsq : Real.exp T = Real.exp (T / 2) ^ 2 := by
      rw [sq, ← Real.exp_add]; ring_nf
    rw [hsq]
    exact pow_lt_pow_left₀ hexp_half (le_of_lt (Real.exp_pos _)) (by norm_num)
  have hD_pos : 0 < 960 - 240 * T + 24 * T ^ 2 - T ^ 3 := by
    have : 960 - 240 * T + 24 * T ^ 2 - T ^ 3 = 8 * P3m (T / 2) := by dsimp only [P3m]; ring
    linarith
  have hsub : Real.exp T - 1 < T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) / (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 := by
    have hid : (P3p (T / 2) / P3m (T / 2)) ^ 2 - 1 =
        T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) / (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 := by
      have hrat : P3p (T / 2) / P3m (T / 2) =
          (960 + 240 * T + 24 * T ^ 2 + T ^ 3) / (960 - 240 * T + 24 * T ^ 2 - T ^ 3) := by
        dsimp only [P3p, P3m]
        rw [div_eq_div_iff (ne_of_gt hPm) (ne_of_gt hD_pos)]
        ring
      rw [hrat, div_pow, div_sub_one (pow_ne_zero 2 (ne_of_gt hD_pos))]
      congr 1; ring
    linarith
  have he1 : 0 < Real.exp T - 1 := exp_sub_one_pos hT
  have hden : 0 < 96 * (240 + T ^ 2) * (40 + T ^ 2) := by positivity
  unfold q y
  rw [lt_mul_inv_iff₀ he1]
  have hmul := mul_lt_mul_of_pos_right hsub (div_pos (sq_pos_of_pos hD_pos) hden)
  have hrhs : T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) / (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 *
      ((960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 / (96 * (240 + T ^ 2) * (40 + T ^ 2))) = T := by
    rw [div_mul_div_comm, div_eq_iff (mul_ne_zero (pow_ne_zero 2 (ne_of_gt hD_pos)) (ne_of_gt hden))]
    ring
  have hlhs : (Real.exp T - 1) * ((960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 / (96 * (240 + T ^ 2) * (40 + T ^ 2))) =
      (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 / (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (Real.exp T - 1) := by ring
  linarith

/-! ### Concavity of `L_T(m)` on Region 2 (`t > T`) -/

private lemma L_concave_pos {T K qT m1 m2 m0 : ℝ}
    (hT : 0 < T) (hm1 : 0 < m1) (hm12 : m1 ≤ m2) (hm2_lt : m2 < 1)
    (hz2_pos : 0 < 1 - T * m2 / 3)
    (hm0 : m0 ∈ Icc m1 m2)
    (hL1 : 0 < K - qT * m1 - (1 - m1) * hRat (1 - T * m1 / 3))
    (hL2 : 0 < K - qT * m2 - (1 - m2) * hRat (1 - T * m2 / 3)) :
    0 < K - qT * m0 - (1 - m0) * hRat (1 - T * m0 / 3) := by
  -- Prove p(m) = (1 - m) * hRat (1 - T * m / 3) is convex on [m1, m2] via monotone p'.
  let p : ℝ → ℝ := fun x => (1 - x) * hRat (1 - T * x / 3)
  let h' : ℝ → ℝ := fun z => z ^ 2 * (3 + 2 * z + z ^ 2) / (1 + z + z ^ 2) ^ 2
  let p' : ℝ → ℝ := fun x => -hRat (1 - T * x / 3) - (1 - x) * (T / 3) * h' (1 - T * x / 3)
  have hz_pos : ∀ x ∈ Icc m1 m2, 0 < 1 - T * x / 3 := fun x hx => by
    have : T * x / 3 ≤ T * m2 / 3 := by nlinarith [hx.2]
    linarith
  have hden_pos : ∀ z : ℝ, 0 < z → 0 < 1 + z + z ^ 2 := fun z hz => by nlinarith
  have hh_deriv : ∀ z : ℝ, 0 < z → HasDerivAt hRat (h' z) z := fun z hz => by
    have hden : 1 + z + z ^ 2 ≠ 0 := ne_of_gt (hden_pos z hz)
    unfold hRat
    have h1 : HasDerivAt (fun w : ℝ => w ^ 3) (3 * z ^ 2) z := by simpa using hasDerivAt_pow 3 z
    have h2 : HasDerivAt (fun w : ℝ => 1 + w + w ^ 2) (1 + 2 * z) z :=
      hd_eq (((hasDerivAt_const z (1 : ℝ)).fun_add (hasDerivAt_id' z)).fun_add (hasDerivAt_pow 2 z)) (by ring)
    refine hd_eq (h1.fun_div h2 hden) ?_
    dsimp only [h']; field_simp [hden]; ring
  have hh'_deriv : ∀ z : ℝ, 0 < z → HasDerivAt h' (6 * z * (1 + z) / (1 + z + z ^ 2) ^ 3) z := fun z hz => by
    have hden : 1 + z + z ^ 2 ≠ 0 := ne_of_gt (hden_pos z hz)
    dsimp only [h']
    have hnum : HasDerivAt (fun w : ℝ => w ^ 2 * (3 + 2 * w + w ^ 2)) (6 * z + 6 * z ^ 2 + 4 * z ^ 3) z := by
      have ha : HasDerivAt (fun w : ℝ => w ^ 2) (2 * z) z := by simpa using hasDerivAt_pow 2 z
      have hb : HasDerivAt (fun w : ℝ => 3 + 2 * w + w ^ 2) (2 + 2 * z) z :=
        hd_eq (((hasDerivAt_const z (3 : ℝ)).fun_add ((hasDerivAt_id' z).const_mul 2)).fun_add (hasDerivAt_pow 2 z)) (by ring)
      exact hd_eq (ha.fun_mul hb) (by ring)
    have hd2 : HasDerivAt (fun w : ℝ => (1 + w + w ^ 2) ^ 2) (2 * (1 + z + z ^ 2) * (1 + 2 * z)) z := by
      have hb : HasDerivAt (fun w : ℝ => 1 + w + w ^ 2) (1 + 2 * z) z :=
        hd_eq (((hasDerivAt_const z (1 : ℝ)).fun_add (hasDerivAt_id' z)).fun_add (hasDerivAt_pow 2 z)) (by ring)
      exact hd_eq (hb.pow 2) (by ring)
    refine hd_eq (hnum.fun_div hd2 (pow_ne_zero 2 hden)) ?_
    field_simp [hden]; ring
  have hp_deriv : ∀ x ∈ Icc m1 m2, HasDerivAt p (p' x) x := fun x hx => by
    set z : ℝ := 1 - T * x / 3
    have hz : 0 < z := hz_pos x hx
    have hz_d : HasDerivAt (fun w : ℝ => 1 - T * w / 3) (-T / 3) x :=
      hd_eq ((hasDerivAt_const x (1 : ℝ)).fun_sub (((hasDerivAt_id' x).const_mul T).div_const 3)) (by ring)
    have hcomp : HasDerivAt (fun w => hRat (1 - T * w / 3)) (h' z * (-T / 3)) x := by
      change HasDerivAt (hRat ∘ fun w => 1 - T * w / 3) (h' z * (-T / 3)) x
      exact (hh_deriv z hz).comp x hz_d
    have h1m : HasDerivAt (fun w : ℝ => 1 - w) (-1) x :=
      hd_eq ((hasDerivAt_const x (1 : ℝ)).fun_sub (hasDerivAt_id' x)) (by ring)
    refine hd_eq (h1m.fun_mul hcomp) ?_
    dsimp only [p', z]; ring
  have hp'_deriv : ∀ x ∈ Ioo m1 m2,
      HasDerivAt p'
        (2 * (T / 3) * h' (1 - T * x / 3) +
          (1 - x) * (T / 3) ^ 2 *
            (6 * (1 - T * x / 3) * (1 + (1 - T * x / 3)) / (1 + (1 - T * x / 3) + (1 - T * x / 3) ^ 2) ^ 3)) x := fun x hx => by
    have hx' : x ∈ Icc m1 m2 := ⟨le_of_lt hx.1, le_of_lt hx.2⟩
    set z : ℝ := 1 - T * x / 3
    have hz : 0 < z := hz_pos x hx'
    have hz_d : HasDerivAt (fun w : ℝ => 1 - T * w / 3) (-T / 3) x :=
      hd_eq ((hasDerivAt_const x (1 : ℝ)).fun_sub (((hasDerivAt_id' x).const_mul T).div_const 3)) (by ring)
    have hcomp1 : HasDerivAt (fun w => hRat (1 - T * w / 3)) (h' z * (-T / 3)) x := by
      change HasDerivAt (hRat ∘ fun w => 1 - T * w / 3) (h' z * (-T / 3)) x
      exact (hh_deriv z hz).comp x hz_d
    have hc1 : HasDerivAt (fun w => -hRat (1 - T * w / 3)) (-(h' z * (-T / 3))) x :=
      hcomp1.fun_neg
    have hlin : HasDerivAt (fun w : ℝ => (1 - w) * (T / 3)) (-T / 3) x :=
      hd_eq (((hasDerivAt_const x (1 : ℝ)).fun_sub (hasDerivAt_id' x)).mul_const (T / 3)) (by ring)
    have hcomp2 : HasDerivAt (fun w => h' (1 - T * w / 3))
        (6 * z * (1 + z) / (1 + z + z ^ 2) ^ 3 * (-T / 3)) x := by
      change HasDerivAt (h' ∘ fun w => 1 - T * w / 3)
        (6 * z * (1 + z) / (1 + z + z ^ 2) ^ 3 * (-T / 3)) x
      exact (hh'_deriv z hz).comp x hz_d
    have hc2 := hlin.fun_mul hcomp2
    exact hd_eq (hc1.fun_sub hc2) (by ring)
  have hp'_mono : MonotoneOn p' (Icc m1 m2) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc m1 m2) ?_ ?_ ?_
    · refine (ContinuousOn.neg ?_).sub ?_
      · refine ContinuousOn.div (by fun_prop) (by fun_prop) (fun x hx => ne_of_gt (hden_pos _ (hz_pos x hx)))
      · refine ContinuousOn.mul (by fun_prop) ?_
        refine ContinuousOn.div (by fun_prop) (by fun_prop) (fun x hx => ne_of_gt (sq_pos_of_pos (hden_pos _ (hz_pos x hx))))
    · intro x hx
      rw [interior_Icc] at hx
      exact (hp'_deriv x hx).differentiableAt.differentiableWithinAt
    · intro x hx
      rw [interior_Icc] at hx
      rw [(hp'_deriv x hx).deriv]
      have hx' : x ∈ Icc m1 m2 := ⟨le_of_lt hx.1, le_of_lt hx.2⟩
      set z : ℝ := 1 - T * x / 3
      have hz : 0 < z := hz_pos x hx'
      have h1x : 0 < 1 - x := by linarith [hx.2]
      have hh'pos : 0 < h' z := by dsimp only [h']; positivity
      have hden_p : 0 < 1 + z + z ^ 2 := hden_pos z hz
      positivity
  -- Secant slope comparison via MVT gives the endpoint convex combination directly.
  rcases eq_or_lt_of_le hm0.1 with rfl | h10
  · exact hL1
  rcases eq_or_lt_of_le hm0.2 with rfl | h02
  · exact hL2
  have hcont1 : ContinuousOn p (Icc m1 m0) := fun x hx =>
    (hp_deriv x ⟨hx.1, le_trans hx.2 (le_of_lt h02)⟩).continuousAt.continuousWithinAt
  have hcont2 : ContinuousOn p (Icc m0 m2) := fun x hx =>
    (hp_deriv x ⟨le_trans (le_of_lt h10) hx.1, hx.2⟩).continuousAt.continuousWithinAt
  obtain ⟨c1, hc1, hslope1⟩ := exists_hasDerivAt_eq_slope p p' h10 hcont1
    (fun x hx => hp_deriv x ⟨le_of_lt hx.1, le_trans (le_of_lt hx.2) (le_of_lt h02)⟩)
  obtain ⟨c2, hc2, hslope2⟩ := exists_hasDerivAt_eq_slope p p' h02 hcont2
    (fun x hx => hp_deriv x ⟨le_trans (le_of_lt h10) (le_of_lt hx.1), le_of_lt hx.2⟩)
  have hmono_c : p' c1 ≤ p' c2 :=
    hp'_mono ⟨le_of_lt hc1.1, le_trans (le_of_lt hc1.2) (le_of_lt h02)⟩
      ⟨le_trans (le_of_lt h10) (le_of_lt hc2.1), le_of_lt hc2.2⟩
      (le_of_lt (lt_trans hc1.2 hc2.1))
  rw [hslope1, hslope2, div_le_div_iff₀ (sub_pos.mpr h10) (sub_pos.mpr h02)] at hmono_c
  have hid_comb :
      (m2 - m1) * (K - qT * m0 - p m0) -
        ((m2 - m0) * (K - qT * m1 - p m1) + (m0 - m1) * (K - qT * m2 - p m2)) =
      (p m2 - p m0) * (m0 - m1) - (p m0 - p m1) * (m2 - m0) := by ring
  have hpos_rhs : 0 < (m2 - m0) * (K - qT * m1 - p m1) + (m0 - m1) * (K - qT * m2 - p m2) := by
    have h1 : 0 < (m2 - m0) * (K - qT * m1 - p m1) := mul_pos (sub_pos.mpr h02) hL1
    have h2 : 0 < (m0 - m1) * (K - qT * m2 - p m2) := mul_pos (sub_pos.mpr h10) hL2
    linarith
  have hpos_prod : 0 < (m2 - m1) * (K - qT * m0 - p m0) := by linarith
  exact pos_of_mul_pos_right hpos_prod (by linarith)

/-! ### Exact homogeneous Bernstein certificates for Regions A and B -/

private lemma cert_A_II {T : ℝ} (hlo : (0 : ℝ) ≤ T) (hhi : T ≤ (3 / 2 : ℝ)) :
    0 < -31*T ^ 4/186624 + 29*T ^ 3/15552 - 49*T ^ 2/5184 + 7*T/432 + 1/144 := by
  set u : ℝ := T - (0 : ℝ)
  set v : ℝ := (3 / 2 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (256 : ℝ) * v ^ 4 + (569 : ℝ) * u ^ 4 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (1920 : ℝ) * u * v ^ 3
      + (3440 : ℝ) * u ^ 2 * v ^ 2
      + (2376 : ℝ) * u ^ 3 * v := by positivity
  have hid : (186624 : ℝ) * (-31*T ^ 4/186624 + 29*T ^ 3/15552 - 49*T ^ 2/5184 + 7*T/432 + 1/144) =
      (256 : ℝ) * v ^ 4 + (569 : ℝ) * u ^ 4
      + ((1920 : ℝ) * u * v ^ 3
      + (3440 : ℝ) * u ^ 2 * v ^ 2
      + (2376 : ℝ) * u ^ 3 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_A_IA {T : ℝ} (hlo : (0 : ℝ) ≤ T) (hhi : T ≤ (3 / 2 : ℝ)) :
    0 < -2*T ^ 4/1215 + T ^ 3/324 + T ^ 2/18 - 7*T/18 + 2/3 := by
  set u : ℝ := T - (0 : ℝ)
  set v : ℝ := (3 / 2 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (320 : ℝ) * v ^ 4 + (101 : ℝ) * u ^ 4 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (1000 : ℝ) * u * v ^ 3
      + (1140 : ℝ) * u ^ 2 * v ^ 2
      + (565 : ℝ) * u ^ 3 * v := by positivity
  have hid : (2430 : ℝ) * (-2*T ^ 4/1215 + T ^ 3/324 + T ^ 2/18 - 7*T/18 + 2/3) =
      (320 : ℝ) * v ^ 4 + (101 : ℝ) * u ^ 4
      + ((1000 : ℝ) * u * v ^ 3
      + (1140 : ℝ) * u ^ 2 * v ^ 2
      + (565 : ℝ) * u ^ 3 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_A_I {T : ℝ} (hlo : (0 : ℝ) ≤ T) (hhi : T ≤ (3 / 2 : ℝ)) :
    0 < T ^ 12/81629337600 - 23*T ^ 11/72559411200 + 223*T ^ 10/108839116800 + 751*T ^ 9/36279705600 - 24311*T ^ 8/58047528960 + 19901*T ^ 7/8062156800 + 1691*T ^ 6/24186470400 - 39251*T ^ 5/403107840 + 4253*T ^ 4/6718464 - 22961*T ^ 3/11197440 + 2923*T ^ 2/746496 - 91*T/20736 + 47/20736 := by
  set u : ℝ := T - (0 : ℝ)
  set v : ℝ := (3 / 2 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (154009600 : ℝ) * v ^ 12 + (4878711 : ℝ) * u ^ 12 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (1400832000 : ℝ) * u * v ^ 11
      + (5843148800 : ℝ) * u ^ 2 * v ^ 10
      + (14797598720 : ℝ) * u ^ 3 * v ^ 9
      + (25356974080 : ℝ) * u ^ 4 * v ^ 8
      + (30970896640 : ℝ) * u ^ 5 * v ^ 7
      + (27617614432 : ℝ) * u ^ 6 * v ^ 6
      + (18077549456 : ℝ) * u ^ 7 * v ^ 5
      + (8591996990 : ℝ) * u ^ 8 * v ^ 4
      + (2878397712 : ℝ) * u ^ 9 * v ^ 3
      + (641036824 : ℝ) * u ^ 10 * v ^ 2
      + (84384801 : ℝ) * u ^ 11 * v := by positivity
  have hid : (8815968460800 : ℝ) * (T ^ 12/81629337600 - 23*T ^ 11/72559411200 + 223*T ^ 10/108839116800 + 751*T ^ 9/36279705600 - 24311*T ^ 8/58047528960 + 19901*T ^ 7/8062156800 + 1691*T ^ 6/24186470400 - 39251*T ^ 5/403107840 + 4253*T ^ 4/6718464 - 22961*T ^ 3/11197440 + 2923*T ^ 2/746496 - 91*T/20736 + 47/20736) =
      (154009600 : ℝ) * v ^ 12 + (4878711 : ℝ) * u ^ 12
      + ((1400832000 : ℝ) * u * v ^ 11
      + (5843148800 : ℝ) * u ^ 2 * v ^ 10
      + (14797598720 : ℝ) * u ^ 3 * v ^ 9
      + (25356974080 : ℝ) * u ^ 4 * v ^ 8
      + (30970896640 : ℝ) * u ^ 5 * v ^ 7
      + (27617614432 : ℝ) * u ^ 6 * v ^ 6
      + (18077549456 : ℝ) * u ^ 7 * v ^ 5
      + (8591996990 : ℝ) * u ^ 8 * v ^ 4
      + (2878397712 : ℝ) * u ^ 9 * v ^ 3
      + (641036824 : ℝ) * u ^ 10 * v ^ 2
      + (84384801 : ℝ) * u ^ 11 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_A_IIIa {T : ℝ} (hlo : (0 : ℝ) ≤ T) (hhi : T ≤ (3 / 2 : ℝ)) :
    0 < -T ^ 4/34560 - T ^ 2/960 + T/720 + 1/80 := by
  set u : ℝ := T - (0 : ℝ)
  set v : ℝ := (3 / 2 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (768 : ℝ) * v ^ 4 + (743 : ℝ) * u ^ 4 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (3200 : ℝ) * u * v ^ 3
      + (4848 : ℝ) * u ^ 2 * v ^ 2
      + (3168 : ℝ) * u ^ 3 * v := by positivity
  have hid : (311040 : ℝ) * (-T ^ 4/34560 - T ^ 2/960 + T/720 + 1/80) =
      (768 : ℝ) * v ^ 4 + (743 : ℝ) * u ^ 4
      + ((3200 : ℝ) * u * v ^ 3
      + (4848 : ℝ) * u ^ 2 * v ^ 2
      + (3168 : ℝ) * u ^ 3 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_A_IIIb {T : ℝ} (hlo : (0 : ℝ) ≤ T) (hhi : T ≤ (3 / 2 : ℝ)) :
    0 < -T ^ 11/1105920000 + T ^ 10/34560000 - 77*T ^ 9/207360000 + 19*T ^ 8/5760000 - 353*T ^ 7/12960000 + 143*T ^ 6/864000 - 9629*T ^ 5/11664000 + 82*T ^ 4/18225 - 13861*T ^ 3/874800 + 61*T ^ 2/972 - 13*T/45 + 1/3 := by
  set u : ℝ := T - (0 : ℝ)
  set v : ℝ := (3 / 2 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (2264924160000 : ℝ) * v ^ 11 + (38922147599 : ℝ) * u ^ 11 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (21969764352000 : ℝ) * u * v ^ 10
      + (96086261760000 : ℝ) * u ^ 2 * v ^ 9
      + (249486088601600 : ℝ) * u ^ 3 * v ^ 8
      + (425884804710400 : ℝ) * u ^ 4 * v ^ 7
      + (499530992353280 : ℝ) * u ^ 5 * v ^ 6
      + (407955499786240 : ℝ) * u ^ 6 * v ^ 5
      + (229394854866944 : ℝ) * u ^ 7 * v ^ 4
      + (85310887925248 : ℝ) * u ^ 8 * v ^ 3
      + (19160824533056 : ℝ) * u ^ 9 * v ^ 2
      + (2079069044032 : ℝ) * u ^ 10 * v := by positivity
  have hid : (587731230720000 : ℝ) * (-T ^ 11/1105920000 + T ^ 10/34560000 - 77*T ^ 9/207360000 + 19*T ^ 8/5760000 - 353*T ^ 7/12960000 + 143*T ^ 6/864000 - 9629*T ^ 5/11664000 + 82*T ^ 4/18225 - 13861*T ^ 3/874800 + 61*T ^ 2/972 - 13*T/45 + 1/3) =
      (2264924160000 : ℝ) * v ^ 11 + (38922147599 : ℝ) * u ^ 11
      + ((21969764352000 : ℝ) * u * v ^ 10
      + (96086261760000 : ℝ) * u ^ 2 * v ^ 9
      + (249486088601600 : ℝ) * u ^ 3 * v ^ 8
      + (425884804710400 : ℝ) * u ^ 4 * v ^ 7
      + (499530992353280 : ℝ) * u ^ 5 * v ^ 6
      + (407955499786240 : ℝ) * u ^ 6 * v ^ 5
      + (229394854866944 : ℝ) * u ^ 7 * v ^ 4
      + (85310887925248 : ℝ) * u ^ 8 * v ^ 3
      + (19160824533056 : ℝ) * u ^ 9 * v ^ 2
      + (2079069044032 : ℝ) * u ^ 10 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_B_R1mT {T : ℝ} (hlo : (3 / 2 : ℝ) ≤ T) (hhi : T ≤ (4 : ℝ)) :
    0 < 27 * T * (1680 + 40 * T ^ 2) ^ 3 - 6 * ((T - 1) * (1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) * (2 * (1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) ^ 2 := by
  set u : ℝ := T - (3 / 2 : ℝ)
  set v : ℝ := (4 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (170325765681354 : ℝ) * v ^ 12 + (1456316438544384 : ℝ) * u ^ 12 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (2600893156786128 : ℝ) * u * v ^ 11
      + (17854528379734944 : ℝ) * u ^ 2 * v ^ 10
      + (73093915250225280 : ℝ) * u ^ 3 * v ^ 9
      + (199343963173639680 : ℝ) * u ^ 4 * v ^ 8
      + (382511326716960768 : ℝ) * u ^ 5 * v ^ 7
      + (530627258749894656 : ℝ) * u ^ 6 * v ^ 6
      + (537078372990025728 : ℝ) * u ^ 7 * v ^ 5
      + (394167709897850880 : ℝ) * u ^ 8 * v ^ 4
      + (204776259995566080 : ℝ) * u ^ 9 * v ^ 3
      + (71539038055563264 : ℝ) * u ^ 10 * v ^ 2
      + (15098373816188928 : ℝ) * u ^ 11 * v := by positivity
  have hid : (244140625 : ℝ) * (27 * T * (1680 + 40 * T ^ 2) ^ 3 - 6 * ((T - 1) * (1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) * (2 * (1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) ^ 2) =
      (170325765681354 : ℝ) * v ^ 12 + (1456316438544384 : ℝ) * u ^ 12
      + ((2600893156786128 : ℝ) * u * v ^ 11
      + (17854528379734944 : ℝ) * u ^ 2 * v ^ 10
      + (73093915250225280 : ℝ) * u ^ 3 * v ^ 9
      + (199343963173639680 : ℝ) * u ^ 4 * v ^ 8
      + (382511326716960768 : ℝ) * u ^ 5 * v ^ 7
      + (530627258749894656 : ℝ) * u ^ 6 * v ^ 6
      + (537078372990025728 : ℝ) * u ^ 7 * v ^ 5
      + (394167709897850880 : ℝ) * u ^ 8 * v ^ 4
      + (204776259995566080 : ℝ) * u ^ 9 * v ^ 3
      + (71539038055563264 : ℝ) * u ^ 10 * v ^ 2
      + (15098373816188928 : ℝ) * u ^ 11 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_B_R1half {T : ℝ} (hlo : (3 / 2 : ℝ) ≤ T) (hhi : T ≤ (4 : ℝ)) :
    0 < 9 * T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (1680 + 40 * T ^ 2) ^ 2 + 54 * (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 * (1680 + 40 * T ^ 2) * ((1680 + 40 * T ^ 2) - (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) - 27 * T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) * (1680 + 40 * T ^ 2) - T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (2 * (1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) ^ 2 := by
  set u : ℝ := T - (3 / 2 : ℝ)
  set v : ℝ := (4 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (10835802425475072 : ℝ) * v ^ 13 + (866739827855327232 : ℝ) * u ^ 13 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (287900689771934496 : ℝ) * u * v ^ 12
      + (2985228840194919936 : ℝ) * u ^ 2 * v ^ 11
      + (17191879787491345152 : ℝ) * u ^ 3 * v ^ 10
      + (63345439764836167680 : ℝ) * u ^ 4 * v ^ 9
      + (160533107309417508864 : ℝ) * u ^ 5 * v ^ 8
      + (291141253832304771072 : ℝ) * u ^ 6 * v ^ 7
      + (385538718101269512192 : ℝ) * u ^ 7 * v ^ 6
      + (374842062909691920384 : ℝ) * u ^ 8 * v ^ 5
      + (265348706028151111680 : ℝ) * u ^ 9 * v ^ 4
      + (133343555240740257792 : ℝ) * u ^ 10 * v ^ 3
      + (45150175870977048576 : ℝ) * u ^ 11 * v ^ 2
      + (9248851341927776256 : ℝ) * u ^ 12 * v := by positivity
  have hid : (1220703125 : ℝ) * (9 * T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (1680 + 40 * T ^ 2) ^ 2 + 54 * (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 * (1680 + 40 * T ^ 2) * ((1680 + 40 * T ^ 2) - (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) - 27 * T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) * (1680 + 40 * T ^ 2) - T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * (2 * (1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) ^ 2) =
      (10835802425475072 : ℝ) * v ^ 13 + (866739827855327232 : ℝ) * u ^ 13
      + ((287900689771934496 : ℝ) * u * v ^ 12
      + (2985228840194919936 : ℝ) * u ^ 2 * v ^ 11
      + (17191879787491345152 : ℝ) * u ^ 3 * v ^ 10
      + (63345439764836167680 : ℝ) * u ^ 4 * v ^ 9
      + (160533107309417508864 : ℝ) * u ^ 5 * v ^ 8
      + (291141253832304771072 : ℝ) * u ^ 6 * v ^ 7
      + (385538718101269512192 : ℝ) * u ^ 7 * v ^ 6
      + (374842062909691920384 : ℝ) * u ^ 8 * v ^ 5
      + (265348706028151111680 : ℝ) * u ^ 9 * v ^ 4
      + (133343555240740257792 : ℝ) * u ^ 10 * v ^ 3
      + (45150175870977048576 : ℝ) * u ^ 11 * v ^ 2
      + (9248851341927776256 : ℝ) * u ^ 12 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_B_R2h {T : ℝ} (hlo : (3 / 2 : ℝ) ≤ T) (hhi : T ≤ (4 : ℝ)) :
    0 < -28561*T ^ 11/1054687500000000 + 529477*T ^ 10/527343750000000 - 30734509*T ^ 9/2109375000000000 + 87397141*T ^ 8/527343750000000 - 5820519959*T ^ 7/3375000000000000 + 22746754601*T ^ 6/2109375000000000 - 712365511663*T ^ 5/11250000000000000 + 1514032989493*T ^ 4/3750000000000000 - 7128535223363*T ^ 3/10000000000000000 + 2532415973*T ^ 2/250000000000 - 3475849*T/50000000 + 293/2500 := by
  set u : ℝ := T - (3 / 2 : ℝ)
  set v : ℝ := (4 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (75536495887006053 : ℝ) * v ^ 11 + (38871333142281728 : ℝ) * u ^ 11 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (616421167082074908 : ℝ) * u * v ^ 10
      + (2155829817003652890 : ℝ) * u ^ 2 * v ^ 9
      + (4152878918949494520 : ℝ) * u ^ 3 * v ^ 8
      + (4668137817050674215 : ℝ) * u ^ 4 * v ^ 7
      + (2930424106692497136 : ℝ) * u ^ 5 * v ^ 6
      + (918563915117442986 : ℝ) * u ^ 6 * v ^ 5
      + (432181534609879340 : ℝ) * u ^ 7 * v ^ 4
      + (745461868611382645 : ℝ) * u ^ 8 * v ^ 3
      + (648262970474169640 : ℝ) * u ^ 9 * v ^ 2
      + (255511511860316608 : ℝ) * u ^ 10 * v := by positivity
  have hid : (51498413085937500000000 : ℝ) * (-28561*T ^ 11/1054687500000000 + 529477*T ^ 10/527343750000000 - 30734509*T ^ 9/2109375000000000 + 87397141*T ^ 8/527343750000000 - 5820519959*T ^ 7/3375000000000000 + 22746754601*T ^ 6/2109375000000000 - 712365511663*T ^ 5/11250000000000000 + 1514032989493*T ^ 4/3750000000000000 - 7128535223363*T ^ 3/10000000000000000 + 2532415973*T ^ 2/250000000000 - 3475849*T/50000000 + 293/2500) =
      (75536495887006053 : ℝ) * v ^ 11 + (38871333142281728 : ℝ) * u ^ 11
      + ((616421167082074908 : ℝ) * u * v ^ 10
      + (2155829817003652890 : ℝ) * u ^ 2 * v ^ 9
      + (4152878918949494520 : ℝ) * u ^ 3 * v ^ 8
      + (4668137817050674215 : ℝ) * u ^ 4 * v ^ 7
      + (2930424106692497136 : ℝ) * u ^ 5 * v ^ 6
      + (918563915117442986 : ℝ) * u ^ 6 * v ^ 5
      + (432181534609879340 : ℝ) * u ^ 7 * v ^ 4
      + (745461868611382645 : ℝ) * u ^ 8 * v ^ 3
      + (648262970474169640 : ℝ) * u ^ 9 * v ^ 2
      + (255511511860316608 : ℝ) * u ^ 10 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_B_R2ql {T : ℝ} (hlo : (3 / 2 : ℝ) ≤ T) (hhi : T ≤ (4 : ℝ)) :
    0 < T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) ^ 2 + 6 * (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 * ((96 * (240 + T ^ 2) * (40 + T ^ 2)) - (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2) - 6 * T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * ((96 * (240 + T ^ 2) * (40 + T ^ 2)) + (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2) * (1815 / 10000 - 170 / 10000 * (T - 3) + 52 / 10000 * (T - 3) ^ 2) := by
  set u : ℝ := T - (3 / 2 : ℝ)
  set v : ℝ := (4 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (766156867909985124 : ℝ) * v ^ 13 + (362465278090543104 : ℝ) * u ^ 13 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (8383537020053581092 : ℝ) * u * v ^ 12
      + (39752105507032212432 : ℝ) * u ^ 2 * v ^ 11
      + (107484029074129302144 : ℝ) * u ^ 3 * v ^ 10
      + (182648424880935221760 : ℝ) * u ^ 4 * v ^ 9
      + (202957138505254514688 : ℝ) * u ^ 5 * v ^ 8
      + (152969981808590290944 : ℝ) * u ^ 6 * v ^ 7
      + (92531275307323490304 : ℝ) * u ^ 7 * v ^ 6
      + (68954718611070517248 : ℝ) * u ^ 8 * v ^ 5
      + (61943747142494453760 : ℝ) * u ^ 9 * v ^ 4
      + (42281220216994136064 : ℝ) * u ^ 10 * v ^ 3
      + (17703220744764260352 : ℝ) * u ^ 11 * v ^ 2
      + (3992807464734031872 : ℝ) * u ^ 12 * v := by positivity
  have hid : (762939453125 : ℝ) * (T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) ^ 2 + 6 * (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2 * ((96 * (240 + T ^ 2) * (40 + T ^ 2)) - (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2) - 6 * T * (96 * (240 + T ^ 2) * (40 + T ^ 2)) * ((96 * (240 + T ^ 2) * (40 + T ^ 2)) + (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2) * (1815 / 10000 - 170 / 10000 * (T - 3) + 52 / 10000 * (T - 3) ^ 2)) =
      (766156867909985124 : ℝ) * v ^ 13 + (362465278090543104 : ℝ) * u ^ 13
      + ((8383537020053581092 : ℝ) * u * v ^ 12
      + (39752105507032212432 : ℝ) * u ^ 2 * v ^ 11
      + (107484029074129302144 : ℝ) * u ^ 3 * v ^ 10
      + (182648424880935221760 : ℝ) * u ^ 4 * v ^ 9
      + (202957138505254514688 : ℝ) * u ^ 5 * v ^ 8
      + (152969981808590290944 : ℝ) * u ^ 6 * v ^ 7
      + (92531275307323490304 : ℝ) * u ^ 7 * v ^ 6
      + (68954718611070517248 : ℝ) * u ^ 8 * v ^ 5
      + (61943747142494453760 : ℝ) * u ^ 9 * v ^ 4
      + (42281220216994136064 : ℝ) * u ^ 10 * v ^ 3
      + (17703220744764260352 : ℝ) * u ^ 11 * v ^ 2
      + (3992807464734031872 : ℝ) * u ^ 12 * v) := by
    dsimp only [u, v]
    ring
  linarith

private lemma cert_B_R2qh {T : ℝ} (hlo : (3 / 2 : ℝ) ≤ T) (hhi : T ≤ (4 : ℝ)) :
    0 < T * (1680 + 40 * T ^ 2) ^ 2 + 6 * (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) * ((1680 + 40 * T ^ 2) - (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) - 6 * T * (1680 + 40 * T ^ 2) * ((1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) * (1815 / 10000 - 170 / 10000 * (T - 3) + 52 / 10000 * (T - 3) ^ 2) := by
  set u : ℝ := T - (3 / 2 : ℝ)
  set v : ℝ := (4 : ℝ) - T
  have hu : 0 ≤ u := sub_nonneg.mpr hlo
  have hv : 0 ≤ v := sub_nonneg.mpr hhi
  have huv : 0 < (31077289656 : ℝ) * v ^ 9 + (13390053376 : ℝ) * u ^ 9 := by
    rcases lt_or_eq_of_le hu with hu' | hu'
    · positivity
    · have hv' : 0 < v := by dsimp only [u, v] at *; linarith
      positivity
  have hmid : 0 ≤ (213321039624 : ℝ) * u * v ^ 8
      + (546743022876 : ℝ) * u ^ 2 * v ^ 7
      + (650854359264 : ℝ) * u ^ 3 * v ^ 6
      + (344537954976 : ℝ) * u ^ 4 * v ^ 5
      + (100749197056 : ℝ) * u ^ 5 * v ^ 4
      + (169046823424 : ℝ) * u ^ 6 * v ^ 3
      + (207914059776 : ℝ) * u ^ 7 * v ^ 2
      + (95128305664 : ℝ) * u ^ 8 * v := by positivity
  have hid : (244140625 : ℝ) * (T * (1680 + 40 * T ^ 2) ^ 2 + 6 * (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) * ((1680 + 40 * T ^ 2) - (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) - 6 * T * (1680 + 40 * T ^ 2) * ((1680 + 40 * T ^ 2) + (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4)) * (1815 / 10000 - 170 / 10000 * (T - 3) + 52 / 10000 * (T - 3) ^ 2)) =
      (31077289656 : ℝ) * v ^ 9 + (13390053376 : ℝ) * u ^ 9
      + ((213321039624 : ℝ) * u * v ^ 8
      + (546743022876 : ℝ) * u ^ 2 * v ^ 7
      + (650854359264 : ℝ) * u ^ 3 * v ^ 6
      + (344537954976 : ℝ) * u ^ 4 * v ^ 5
      + (100749197056 : ℝ) * u ^ 5 * v ^ 4
      + (169046823424 : ℝ) * u ^ 6 * v ^ 3
      + (207914059776 : ℝ) * u ^ 7 * v ^ 2
      + (95128305664 : ℝ) * u ^ 8 * v) := by
    dsimp only [u, v]
    ring
  linarith


/-! ### Assembly of Regions A, B, C, D into `G_deriv_pos` and `Q_lt_Q_of_A_eq` -/

noncomputable def epsVal (T : ℝ) : ℝ :=
  if T ≤ 3 / 2 then q T * (1 - q T) ^ 2 / 12 else 0

noncomputable def G (T t : ℝ) : ℝ :=
  Real.log (Q T t) - (1 - q T - epsVal T) * Real.log (A T t)

private lemma A_pos {T t : ℝ} (ht : 0 < t) : 0 < A T t := by
  unfold A
  have h1 : 0 < 1 - Real.exp (-t) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
  exact mul_pos (Real.exp_pos _) h1

private lemma Q_pos {T t : ℝ} (hT : 0 < T) (ht : 0 < t) : 0 < Q T t := by
  unfold Q
  have h1 : 0 < t ^ (-q T) := Real.rpow_pos_of_pos ht _
  have h2 : 0 < 1 - Real.exp (-t) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
  have h3 : 0 < R T t := R_pos hT
  positivity

private lemma G_continuousOn {T : ℝ} (hT : 0 < T) : ContinuousOn (G T) (Ioi 0) := by
  unfold G
  refine ContinuousOn.sub ?_ (continuousOn_const.mul ?_)
  · refine ContinuousOn.log ?_ (fun t ht => ne_of_gt (Q_pos hT ht))
    unfold Q R
    have hR : ContinuousOn (fun t => 1 - b t / b (t - T)) (Ioi 0) :=
      continuousOn_const.sub (continuous_b.continuousOn.div
        (continuous_b.comp (continuous_id.sub continuous_const)).continuousOn
        (fun t _ => ne_of_gt (b_pos (t - T))))
    have hrpow : ContinuousOn (fun t : ℝ => t ^ (-q T)) (Ioi 0) :=
      fun t ht => (Real.continuousAt_rpow_const t (-q T) (Or.inl (ne_of_gt ht))).continuousWithinAt
    exact ((hrpow.mul (by fun_prop)).mul (by fun_prop)).mul hR
  · refine ContinuousOn.log ?_ (fun t ht => ne_of_gt (A_pos ht))
    unfold A; fun_prop

private lemma hasDerivAt_log_A {T t : ℝ} (ht : 0 < t) :
    HasDerivAt (fun x => Real.log (A T x)) (y t - y T) t := by
  have heq : (fun x => Real.log (A T x)) =ᶠ[𝓝 t]
      (fun x => -y T * x + Real.log (1 - Real.exp (-x))) := by
    filter_upwards [isOpen_Ioi.mem_nhds ht] with x hx
    unfold A
    have h1 : 0 < 1 - Real.exp (-x) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr hx))
    rw [Real.log_mul (Real.exp_ne_zero _) (ne_of_gt h1), Real.log_exp]
  refine HasDerivAt.congr_of_eventuallyEq ?_ heq
  have h1 : HasDerivAt (fun x => -y T * x) (-y T) t :=
    hd_eq ((hasDerivAt_id' t).const_mul (-y T)) (by ring)
  have h1e : 1 - Real.exp (-t) ≠ 0 :=
    ne_of_gt (sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht)))
  have h2 : HasDerivAt (fun x => Real.log (1 - Real.exp (-x))) (y t) t := by
    have hsub : HasDerivAt (fun x => 1 - Real.exp (-x)) (Real.exp (-t)) t :=
      hd_eq ((hasDerivAt_const t (1 : ℝ)).fun_sub (hasDerivAt_exp_neg t)) (by ring)
    refine hd_eq (hsub.log h1e) ?_
    unfold y
    rw [Real.exp_neg]
    have he : Real.exp t ≠ 0 := Real.exp_ne_zero t
    have he1 : Real.exp t - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt ht)
    have h1e' : 1 - (Real.exp t)⁻¹ ≠ 0 := by rwa [← Real.exp_neg]
    field_simp [he, he1, h1e']
  exact hd_eq (h1.fun_add h2) (by ring)

private lemma hasDerivAt_G {T t : ℝ} (hT : 0 < T) (ht : 0 < t) (hne : t ≠ T) :
    HasDerivAt (G T)
      (1 / 6 + (1 - q T) * y T - q T * m t + epsVal T * (y t - y T)
        - (m (t - T) - m t) / (Real.exp (M T t) - 1)) t := by
  have heq : G T =ᶠ[𝓝 t]
      (fun x => -q T * Real.log x + x / 6 + Real.log (1 - Real.exp (-x)) + Real.log (R T x)
        - (1 - q T - epsVal T) * Real.log (A T x)) := by
    filter_upwards [isOpen_Ioi.mem_nhds ht] with x hx
    unfold G Q
    have h1 : 0 < 1 - Real.exp (-x) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr hx))
    have hR : 0 < R T x := R_pos hT
    have hrp : 0 < x ^ (-q T) := Real.rpow_pos_of_pos hx _
    rw [Real.log_mul (ne_of_gt (by positivity)) (ne_of_gt hR),
        Real.log_mul (ne_of_gt (by positivity)) (ne_of_gt h1),
        Real.log_mul (ne_of_gt hrp) (Real.exp_ne_zero _),
        Real.log_rpow hx, Real.log_exp]
  refine HasDerivAt.congr_of_eventuallyEq ?_ heq
  have h1 : HasDerivAt (fun x => -q T * Real.log x) (-q T / t) t :=
    hd_eq ((Real.hasDerivAt_log (ne_of_gt ht)).const_mul (-q T)) (by ring)
  have h2 : HasDerivAt (fun x => x / 6) (1 / 6) t :=
    hd_eq ((hasDerivAt_id' t).div_const 6) (by ring)
  have h1e : 1 - Real.exp (-t) ≠ 0 :=
    ne_of_gt (sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht)))
  have h3 : HasDerivAt (fun x => Real.log (1 - Real.exp (-x))) (y t) t := by
    have hsub : HasDerivAt (fun x => 1 - Real.exp (-x)) (Real.exp (-t)) t :=
      hd_eq ((hasDerivAt_const t (1 : ℝ)).fun_sub (hasDerivAt_exp_neg t)) (by ring)
    refine hd_eq (hsub.log h1e) ?_
    unfold y
    rw [Real.exp_neg]
    have he : Real.exp t ≠ 0 := Real.exp_ne_zero t
    have he1 : Real.exp t - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt ht)
    have h1e' : 1 - (Real.exp t)⁻¹ ≠ 0 := by rwa [← Real.exp_neg]
    field_simp [he, he1, h1e']
  have h4 := hasDerivAt_log_R hT (ne_of_gt ht) hne
  have h5 := (hasDerivAt_log_A (T := T) ht).const_mul (1 - q T - epsVal T)
  refine hd_eq ((((h1.fun_add h2).fun_add h3).fun_add h4).fun_sub h5) ?_
  rw [m_eq t (ne_of_gt ht)]
  ring

private lemma hRat_pos {z : ℝ} (hz : 0 < z) : 0 < hRat z := by
  unfold hRat; exact div_pos (pow_pos hz 3) (by positivity)

private lemma hRat_one_sub_div_three_le {q0 : ℝ} (hq0 : 0 < q0) :
    hRat (1 - (1 - q0) / 3) ≤ (2 + q0) ^ 2 / 27 := by
  have hz : 0 < 1 - (1 - q0) / 3 := by linarith
  calc hRat (1 - (1 - q0) / 3)
      ≤ (1 - (1 - q0) / 3) ^ 2 / 3 := hRat_le_sq_div_three hz
    _ = (2 + q0) ^ 2 / 27 := by ring

private lemma sub_one_sub_mul_mono {a b h1 h2 : ℝ} (hab : a ≤ b) (hb1 : b ≤ 1)
    (hh : h2 ≤ h1) (hh1 : 0 ≤ h1) :
    a - (1 - a) * h1 ≤ b - (1 - b) * h2 := by
  have hid : (b - (1 - b) * h2) - (a - (1 - a) * h1) =
      (b - a) * (1 + h1) + (1 - b) * (h1 - h2) := by ring
  have h1' : 0 ≤ (b - a) * (1 + h1) := mul_nonneg (by linarith) (by linarith)
  have h2' : 0 ≤ (1 - b) * (h1 - h2) := mul_nonneg (by linarith) (by linarith)
  linarith

private lemma cert_A_I_pos {T : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2) :
    let ql := 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720
    let qh := 1 - T / 2 + T ^ 2 / 12
    let ph := (2 + qh) ^ 2 / 27
    let main_lo := T / 6 - T * (qh + ph) / 2 + ql * (1 - qh) - (qh * T ^ 2 / 48) * (qh + T / 2)
    0 < main_lo + (1 - qh) ^ 2 / 3 * Real.sqrt ((ql - ph) * ql) := by
  intro ql qh ph main_lo
  have hql_pos : 0 < ql := by
    have hT2 : T ^ 2 ≤ 9 / 4 := by nlinarith
    have hT4 : T ^ 4 ≤ 81 / 16 := by nlinarith
    dsimp only [ql]; nlinarith
  have hqh_lt1 : qh < 1 := by dsimp only [qh]; nlinarith
  have hIA : 0 < ql - ph := by
    have := cert_A_IA (le_of_lt hT) hT_A
    dsimp only [ql, ph, qh]; linarith
  by_cases hml : 0 ≤ main_lo
  · have h1 : 0 < 1 - qh := sub_pos.mpr hqh_lt1
    have h2 : 0 < (ql - ph) * ql := mul_pos hIA hql_pos
    have hsqp : 0 < (1 - qh) ^ 2 / 3 * Real.sqrt ((ql - ph) * ql) := by positivity
    linarith
  · push Not at hml
    have hc1 := cert_A_I (le_of_lt hT) hT_A
    have hid1 : ((1 - qh) ^ 2 / 3) ^ 2 * ((ql - ph) * ql) - main_lo ^ 2 =
        T ^ 4 * (T ^ 12 / 81629337600 - 23 * T ^ 11 / 72559411200 + 223 * T ^ 10 / 108839116800
          + 751 * T ^ 9 / 36279705600 - 24311 * T ^ 8 / 58047528960 + 19901 * T ^ 7 / 8062156800
          + 1691 * T ^ 6 / 24186470400 - 39251 * T ^ 5 / 403107840 + 4253 * T ^ 4 / 6718464
          - 22961 * T ^ 3 / 11197440 + 2923 * T ^ 2 / 746496 - 91 * T / 20736 + 47 / 20736) := by
      dsimp only [main_lo, ql, qh, ph]; ring
    have hsq_lt : main_lo ^ 2 < ((1 - qh) ^ 2 / 3 * Real.sqrt ((ql - ph) * ql)) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (le_of_lt (mul_pos hIA hql_pos))]
      have hpos : 0 < ((1 - qh) ^ 2 / 3) ^ 2 * ((ql - ph) * ql) - main_lo ^ 2 := by
        rw [hid1]; exact mul_pos (pow_pos hT 4) hc1
      linarith
    have hpos_r : 0 ≤ (1 - qh) ^ 2 / 3 * Real.sqrt ((ql - ph) * ql) := by positivity
    nlinarith

private lemma G_deriv_pos_regA_lt {T t : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2)
    (ht : 0 < t) (htT : t < T) :
    0 < 1 / 6 + (1 - q T) * y T - q T * m t + (q T * (1 - q T) ^ 2 / 12) * (y t - y T)
      - (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_pos : 0 < m T := m_pos T
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have hmt_half : m t < 1 / 2 := m_lt_half ht
  have h1q_lt_halfT : 1 - q T < T / 2 := by rw [one_sub_q_eq hT]; nlinarith
  have hub1 : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤
      (1 - m t) * hRat (Real.exp (-M T t / 3)) := neg_Rprime_div_R_le_ub1 hT
  let ql : ℝ := 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720
  let qh : ℝ := 1 - T / 2 + T ^ 2 / 12
  let ph : ℝ := (2 + qh) ^ 2 / 27
  have hq_lo : ql < q T := q_gt_quartic hT
  have hq_hi : q T < qh := q_lt_quad hT
  have hql_pos : 0 < ql := by
    have hT2 : T ^ 2 ≤ 9 / 4 := by nlinarith
    have hT4 : T ^ 4 ≤ 81 / 16 := by nlinarith
    dsimp only [ql]; nlinarith
  have hqh_pos : 0 < qh := lt_trans hq_pos hq_hi
  have hqh_lt1 : qh < 1 := by dsimp only [qh]; nlinarith
  have hph_bound : hRat (1 - (1 - q T) / 3) ≤ ph := by
    calc hRat (1 - (1 - q T) / 3)
        ≤ (2 + q T) ^ 2 / 27 := hRat_one_sub_div_three_le hq_pos
      _ ≤ (2 + qh) ^ 2 / 27 := by gcongr
  have hIA : 0 < ql - ph := by
    have := cert_A_IA (le_of_lt hT) hT_A
    dsimp only [ql, ph, qh]; linarith
  have heps_hi : q T * (1 - q T) ^ 2 / 12 ≤ qh * T ^ 2 / 48 := by
    have h1 : (1 - q T) ^ 2 ≤ (T / 2) ^ 2 := pow_le_pow_left₀ (le_of_lt h1q_pos) (le_of_lt h1q_lt_halfT) 2
    have h2 : q T * (1 - q T) ^ 2 ≤ qh * (T / 2) ^ 2 :=
      mul_le_mul (le_of_lt hq_hi) h1 (sq_nonneg _) (le_of_lt (lt_trans hq_pos hq_hi))
    linarith [show qh * (T / 2) ^ 2 / 12 = qh * T ^ 2 / 48 by ring]
  have hphi_t : hRat (Real.exp (-M T t / 3)) ≤ hRat (1 - (1 - q T) / 3) :=
    hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr (Real.exp_pos _)) (mem_Ioi.mpr (by linarith))
      (exp_neg_M_div_three_le_of_le hT (le_of_lt htT))
  have hub_t : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤ (1 - m t) * ph := by
    have h1mt : 0 < 1 - m t := by linarith
    calc (m (t - T) - m t) / (Real.exp (M T t) - 1)
        ≤ (1 - m t) * hRat (Real.exp (-M T t / 3)) := hub1
      _ ≤ (1 - m t) * hRat (1 - (1 - q T) / 3) := by gcongr
      _ ≤ (1 - m t) * ph := by gcongr
  have hmt_ub : m t ≤ 1 / 2 - (m T ^ 2 / 3) * t := by
    let gm : ℝ → ℝ := fun u => m u + (m T ^ 2 / 3) * u
    have hgm_anti : AntitoneOn gm (Icc 0 T) := by
      refine antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
        (continuous_m.continuousOn.add (by fun_prop))
        (fun x hx => by
          rw [interior_Icc] at hx
          exact ((hasDerivAt_m (ne_of_gt hx.1)).fun_add
            ((hasDerivAt_id' x).const_mul (m T ^ 2 / 3))).differentiableAt.differentiableWithinAt)
        (fun x hx => by
          rw [interior_Icc] at hx
          have hd : HasDerivAt gm (-V x + m T ^ 2 / 3) x :=
            hd_eq ((hasDerivAt_m (ne_of_gt hx.1)).fun_add
              ((hasDerivAt_id' x).const_mul (m T ^ 2 / 3))) (by ring)
          rw [hd.deriv]
          have hmx : m T < m x := m_strictAnti hx.2
          have hvx : m x ^ 2 < 3 * V x := m_sq_lt_three_V hx.1
          nlinarith)
    have hle := hgm_anti (left_mem_Icc.mpr (le_of_lt hT)) ⟨le_of_lt ht, le_of_lt htT⟩ (le_of_lt ht)
    dsimp only [gm] at hle
    have hm0 : m 0 = 1 / 2 := by unfold m; simp
    rw [hm0] at hle
    linarith
  have hyt_lb : 1 / t - 1 / 2 < y t := by
    rw [m_eq t (ne_of_gt ht)] at hmt_half
    linarith
  have hAc_pos : 0 < q T - ph := by linarith
  have hep_pos : 0 < q T * (1 - q T) ^ 2 / 12 := by positivity
  have hamgm : (1 - q T) * m T / 3 * Real.sqrt ((q T - ph) * q T) ≤
      (q T - ph) * (m T ^ 2 / 3) * t + (q T * (1 - q T) ^ 2 / 12) / t := by
    have h1 : 0 ≤ (q T - ph) * (m T ^ 2 / 3) * t := by positivity
    have h2 : 0 ≤ (q T * (1 - q T) ^ 2 / 12) / t := by positivity
    have hsq_nn : 0 ≤ (Real.sqrt ((q T - ph) * (m T ^ 2 / 3) * t) -
        Real.sqrt ((q T * (1 - q T) ^ 2 / 12) / t)) ^ 2 := sq_nonneg _
    have hexp : 2 * Real.sqrt (((q T - ph) * (m T ^ 2 / 3) * t) * ((q T * (1 - q T) ^ 2 / 12) / t)) ≤
        (q T - ph) * (m T ^ 2 / 3) * t + (q T * (1 - q T) ^ 2 / 12) / t := by
      rw [Real.sqrt_mul h1]
      nlinarith [Real.sq_sqrt h1, Real.sq_sqrt h2]
    have hprod : ((q T - ph) * (m T ^ 2 / 3) * t) * ((q T * (1 - q T) ^ 2 / 12) / t) =
        ((1 - q T) * m T / 6) ^ 2 * ((q T - ph) * q T) := by
      have ht_ne : t ≠ 0 := ne_of_gt ht
      calc ((q T - ph) * (m T ^ 2 / 3) * t) * ((q T * (1 - q T) ^ 2 / 12) / t)
          = (q T - ph) * (m T ^ 2 / 3) * (q T * (1 - q T) ^ 2 / 12) * (t / t) := by ring
        _ = (q T - ph) * (m T ^ 2 / 3) * (q T * (1 - q T) ^ 2 / 12) * 1 := by rw [div_self ht_ne]
        _ = ((1 - q T) * m T / 6) ^ 2 * ((q T - ph) * q T) := by ring
    rw [hprod, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by positivity)] at hexp
    linarith
  have hstep1 : -(q T - ph) * (1 / 2 - (m T ^ 2 / 3) * t) + (q T * (1 - q T) ^ 2 / 12) * (1 / t - 1 / 2) ≤
      -(q T - ph) * m t + (q T * (1 - q T) ^ 2 / 12) * y t := by
    have ha : (q T - ph) * m t ≤ (q T - ph) * (1 / 2 - (m T ^ 2 / 3) * t) :=
      mul_le_mul_of_nonneg_left hmt_ub (le_of_lt hAc_pos)
    have hb : (q T * (1 - q T) ^ 2 / 12) * (1 / t - 1 / 2) ≤ (q T * (1 - q T) ^ 2 / 12) * y t :=
      mul_le_mul_of_nonneg_left (le_of_lt hyt_lb) (le_of_lt hep_pos)
    linarith
  have hlin_step :
      1 / 6 - (q T + ph) / 2 + q T * m T - (q T * (1 - q T) ^ 2 / 12) * (y T + 1 / 2) +
        (1 - q T) * m T / 3 * Real.sqrt ((q T - ph) * q T) ≤
      1 / 6 + (1 - q T) * y T - q T * m t + (q T * (1 - q T) ^ 2 / 12) * (y t - y T) - (1 - m t) * ph := by
    rw [one_sub_q_mul_y_eq hT]
    have hrew1 : 1 / 6 + q T * m T - q T * m t + (q T * (1 - q T) ^ 2 / 12) * (y t - y T) - (1 - m t) * ph =
        1 / 6 + q T * m T - ph - (q T * (1 - q T) ^ 2 / 12) * y T +
          (-(q T - ph) * m t + (q T * (1 - q T) ^ 2 / 12) * y t) := by ring
    have hrew2 : 1 / 6 + q T * m T - ph - (q T * (1 - q T) ^ 2 / 12) * y T +
          (-(q T - ph) * (1 / 2 - (m T ^ 2 / 3) * t) + (q T * (1 - q T) ^ 2 / 12) * (1 / t - 1 / 2)) =
        1 / 6 - (q T + ph) / 2 + q T * m T - (q T * (1 - q T) ^ 2 / 12) * (y T + 1 / 2) +
          ((q T - ph) * (m T ^ 2 / 3) * t + (q T * (1 - q T) ^ 2 / 12) / t) := by ring
    linarith
  suffices hTRHS : 0 < T * (1 / 6 - (q T + ph) / 2 + q T * m T -
      (q T * (1 - q T) ^ 2 / 12) * (y T + 1 / 2) +
      (1 - q T) * m T / 3 * Real.sqrt ((q T - ph) * q T)) by
    have hpos := pos_of_mul_pos_right hTRHS (le_of_lt hT)
    linarith
  have h1 : T * m T = 1 - q T := (one_sub_q_eq hT).symm
  have h2 : T * y T = q T := rfl
  have hT_rew :
      T * (1 / 6 - (q T + ph) / 2 + q T * m T - (q T * (1 - q T) ^ 2 / 12) * (y T + 1 / 2) +
        (1 - q T) * m T / 3 * Real.sqrt ((q T - ph) * q T)) =
      (T / 6 - T * (q T + ph) / 2 + q T * (1 - q T) - (q T * (1 - q T) ^ 2 / 12) * (q T + T / 2)) +
      (1 - q T) ^ 2 / 3 * Real.sqrt ((q T - ph) * q T) := by
    have h3 : T * ((1 - q T) * m T / 3) = (1 - q T) ^ 2 / 3 := by
      calc T * ((1 - q T) * m T / 3) = (1 - q T) * (T * m T) / 3 := by ring
        _ = (1 - q T) ^ 2 / 3 := by rw [h1]; ring
    have h4 : T * ((1 - q T) * m T / 3 * Real.sqrt ((q T - ph) * q T)) =
        (1 - q T) ^ 2 / 3 * Real.sqrt ((q T - ph) * q T) := by
      rw [← mul_assoc, h3]
    have h5 : T * (1 / 6 - (q T + ph) / 2 + q T * m T - (q T * (1 - q T) ^ 2 / 12) * (y T + 1 / 2)) =
        T / 6 - T * (q T + ph) / 2 + q T * (T * m T) - (q T * (1 - q T) ^ 2 / 12) * (T * y T + T / 2) := by
      ring
    rw [mul_add, h4, h5, h1, h2]
  rw [hT_rew]
  let main_lo : ℝ := T / 6 - T * (qh + ph) / 2 + ql * (1 - qh) - (qh * T ^ 2 / 48) * (qh + T / 2)
  have hmain_ge : main_lo ≤ T / 6 - T * (q T + ph) / 2 + q T * (1 - q T) -
      (q T * (1 - q T) ^ 2 / 12) * (q T + T / 2) := by
    have ha : ql * (1 - qh) ≤ q T * (1 - q T) :=
      mul_le_mul (le_of_lt hq_lo) (by linarith) (by linarith) (le_of_lt hq_pos)
    have hb : (q T * (1 - q T) ^ 2 / 12) * (q T + T / 2) ≤ (qh * T ^ 2 / 48) * (qh + T / 2) :=
      mul_le_mul heps_hi (by linarith) (by positivity) (by positivity)
    have hc : T * (q T + ph) / 2 ≤ T * (qh + ph) / 2 :=
      div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (le_of_lt hT)) (by norm_num)
    dsimp only [main_lo]; linarith [ha, hb, hc]
  have hsqrt_ge : (1 - qh) ^ 2 / 3 * Real.sqrt ((ql - ph) * ql) ≤
      (1 - q T) ^ 2 / 3 * Real.sqrt ((q T - ph) * q T) := by
    have ha : (1 - qh) ^ 2 ≤ (1 - q T) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
    have hb : (ql - ph) * ql ≤ (q T - ph) * q T :=
      mul_le_mul (by linarith) (le_of_lt hq_lo) (le_of_lt hql_pos) (le_of_lt hAc_pos)
    exact mul_le_mul (div_le_div_of_nonneg_right ha (by norm_num)) (Real.sqrt_le_sqrt hb)
      (Real.sqrt_nonneg _) (by positivity)
  have hcert : 0 < main_lo + (1 - qh) ^ 2 / 3 * Real.sqrt ((ql - ph) * ql) := cert_A_I_pos hT hT_A
  exact lt_of_lt_of_le hcert (add_le_add hmain_ge hsqrt_ge)

private lemma cert_A_IIIa_pos {T : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2) :
    let ql := 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720
    let qh := 1 - T / 2 + T ^ 2 / 12
    let mA := 1 / 3 - T / 10 + T ^ 2 / 80
    0 < (1 / 6 + ql * (1 - qh) / T - qh ^ 2 * T / 48) - (1 + qh) * mA := by
  intro ql qh mA
  have hc3a := cert_A_IIIa (le_of_lt hT) hT_A
  have hid3a : (1 / 6 + ql * (1 - qh) / T - qh ^ 2 * T / 48) - (1 + qh) * mA =
      T * (-T ^ 4 / 34560 - T ^ 2 / 960 + T / 720 + 1 / 80) := by
    dsimp only [ql, qh, mA]; field_simp [ne_of_gt hT]; ring
  rw [hid3a]; exact mul_pos hT hc3a

private lemma cert_A_IIIb_pos {T : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2) :
    let mA := 1 / 3 - T / 10 + T ^ 2 / 80
    0 < mA - (1 - mA) * hRat (1 - T * mA / 3) := by
  intro mA
  have hc3b := cert_A_IIIb (le_of_lt hT) hT_A
  have hz_mA : 0 < 1 - T * mA / 3 := by
    dsimp only [mA]
    have hT2 : T ^ 2 ≤ 9 / 4 := by nlinarith
    have hT3 : T ^ 3 ≤ 27 / 8 := by nlinarith
    nlinarith
  have hden_pos : 0 < 1 + (1 - T * mA / 3) + (1 - T * mA / 3) ^ 2 := by positivity
  have hrew3b : mA - (1 - mA) * hRat (1 - T * mA / 3) =
      (mA * (1 + (1 - T * mA / 3) + (1 - T * mA / 3) ^ 2) - (1 - mA) * (1 - T * mA / 3) ^ 3) /
        (1 + (1 - T * mA / 3) + (1 - T * mA / 3) ^ 2) := by
    unfold hRat
    rw [eq_div_iff (ne_of_gt hden_pos), sub_mul, mul_assoc, div_mul_cancel₀ _ (ne_of_gt hden_pos)]
  have hid3b : mA * (1 + (1 - T * mA / 3) + (1 - T * mA / 3) ^ 2) - (1 - mA) * (1 - T * mA / 3) ^ 3 =
      -T ^ 11 / 1105920000 + T ^ 10 / 34560000 - 77 * T ^ 9 / 207360000 + 19 * T ^ 8 / 5760000
        - 353 * T ^ 7 / 12960000 + 143 * T ^ 6 / 864000 - 9629 * T ^ 5 / 11664000 + 82 * T ^ 4 / 18225
        - 13861 * T ^ 3 / 874800 + 61 * T ^ 2 / 972 - 13 * T / 45 + 1 / 3 := by
    dsimp only [mA]; ring
  rw [hrew3b, hid3b]; exact div_pos hc3b hden_pos

private lemma cert_A_II_pos {T : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2) :
    let qh := 1 - T / 2 + T ^ 2 / 12
    let ph := (2 + qh) ^ 2 / 27
    0 < T / 6 - ph * (T - 1 + qh) - qh ^ 2 * T ^ 2 / 48 := by
  intro qh ph
  have hc := cert_A_II (le_of_lt hT) hT_A
  have hid : T / 6 - ph * (T - 1 + qh) - qh ^ 2 * T ^ 2 / 48 =
      T ^ 2 * (-31 * T ^ 4 / 186624 + 29 * T ^ 3 / 15552 - 49 * T ^ 2 / 5184 + 7 * T / 432 + 1 / 144) := by
    dsimp only [ph, qh]; ring
  rw [hid]
  exact mul_pos (sq_pos_of_pos hT) hc

private lemma regA_L2_pos {T : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2) :
    let ep := q T * (1 - q T) ^ 2 / 12
    let K := 1 / 6 + (1 - q T) * y T - ep * y T
    0 < K - q T * m T - (1 - m T) * hRat (1 - T * m T / 3) := by
  intro ep K
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have h1q_lt_halfT : 1 - q T < T / 2 := by rw [one_sub_q_eq hT]; nlinarith
  let qh : ℝ := 1 - T / 2 + T ^ 2 / 12
  let ph : ℝ := (2 + qh) ^ 2 / 27
  have hq_hi : q T < qh := q_lt_quad hT
  have hqh_pos : 0 < qh := lt_trans hq_pos hq_hi
  have hph_bound : hRat (1 - (1 - q T) / 3) ≤ ph := by
    calc hRat (1 - (1 - q T) / 3)
        ≤ (2 + q T) ^ 2 / 27 := hRat_one_sub_div_three_le hq_pos
      _ ≤ (2 + qh) ^ 2 / 27 := by gcongr
  have heps_hi : ep ≤ qh * T ^ 2 / 48 := by
    have h1 : (1 - q T) ^ 2 ≤ (T / 2) ^ 2 := pow_le_pow_left₀ (le_of_lt h1q_pos) (le_of_lt h1q_lt_halfT) 2
    have h2 : q T * (1 - q T) ^ 2 ≤ qh * (T / 2) ^ 2 :=
      mul_le_mul (le_of_lt hq_hi) h1 (sq_nonneg _) (le_of_lt hqh_pos)
    dsimp only [ep]
    linarith [show qh * (T / 2) ^ 2 / 12 = qh * T ^ 2 / 48 by ring]
  have hA2_pos : 0 < T / 6 - ph * (T - 1 + qh) - qh ^ 2 * T ^ 2 / 48 := cert_A_II_pos hT hT_A
  rw [← one_sub_q_eq hT]
  have hK2 : K - q T * m T = 1 / 6 - ep * y T := by
    dsimp only [K]; rw [one_sub_q_mul_y_eq hT]; ring
  rw [hK2]
  suffices hT2 : 0 < T * (1 / 6 - ep * y T - (1 - m T) * hRat (1 - (1 - q T) / 3)) by
    exact pos_of_mul_pos_right hT2 (le_of_lt hT)
  have hT2_rew : T * (1 / 6 - ep * y T - (1 - m T) * hRat (1 - (1 - q T) / 3)) =
      T / 6 - ep * q T - (T - 1 + q T) * hRat (1 - (1 - q T) / 3) := by
    have h1 : T * m T = 1 - q T := (one_sub_q_eq hT).symm
    have h2 : T * y T = q T := rfl
    calc T * (1 / 6 - ep * y T - (1 - m T) * hRat (1 - (1 - q T) / 3))
        = T / 6 - ep * (T * y T) - (T - T * m T) * hRat (1 - (1 - q T) / 3) := by ring
      _ = T / 6 - ep * q T - (T - 1 + q T) * hRat (1 - (1 - q T) / 3) := by rw [h1, h2]; ring
  rw [hT2_rew]
  have hph_ge : (T - 1 + q T) * hRat (1 - (1 - q T) / 3) ≤ (T - 1 + qh) * ph :=
    mul_le_mul (by linarith) hph_bound (le_of_lt (hRat_pos (by linarith))) (by linarith)
  have hep_q : ep * q T ≤ qh ^ 2 * T ^ 2 / 48 := by
    have hmul := mul_le_mul heps_hi (le_of_lt hq_hi) (le_of_lt hq_pos) (by positivity)
    linarith [hmul, show qh * T ^ 2 / 48 * qh = qh ^ 2 * T ^ 2 / 48 by ring]
  linarith [hA2_pos, hph_ge, hep_q]

private lemma regA_mA_le_ms {T : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2) :
    let ep := q T * (1 - q T) ^ 2 / 12
    let K := 1 / 6 + (1 - q T) * y T - ep * y T
    1 / 3 - T / 10 + T ^ 2 / 80 ≤ K / (1 + q T) := by
  intro ep K
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have hyT_eq : y T = q T / T := by unfold q; field_simp [ne_of_gt hT]
  have h1q_lt_halfT : 1 - q T < T / 2 := by rw [one_sub_q_eq hT]; nlinarith
  let ql : ℝ := 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720
  let qh : ℝ := 1 - T / 2 + T ^ 2 / 12
  let mA : ℝ := 1 / 3 - T / 10 + T ^ 2 / 80
  have hq_lo : ql < q T := q_gt_quartic hT
  have hq_hi : q T < qh := q_lt_quad hT
  have hqh_lt1 : qh < 1 := by dsimp only [qh]; nlinarith
  have hmA_pos : 0 < mA := by dsimp only [mA]; nlinarith [sq_nonneg (T - 3 / 2)]
  rw [le_div_iff₀ (by linarith : 0 < 1 + q T)]
  have hK_rew : K = 1 / 6 + q T * (1 - q T) / T - q T ^ 2 * (1 - q T) ^ 2 / (12 * T) := by
    dsimp only [K, ep]; rw [hyT_eq]; field_simp [ne_of_gt hT]
  rw [hK_rew]
  have hdiff_pos : 0 < (1 / 6 + ql * (1 - qh) / T - qh ^ 2 * T / 48) - (1 + qh) * mA :=
    cert_A_IIIa_pos hT hT_A
  have h1 : ql * (1 - qh) / T ≤ q T * (1 - q T) / T :=
    div_le_div_of_nonneg_right
      (mul_le_mul (le_of_lt hq_lo) (by linarith) (by linarith) (le_of_lt hq_pos)) (le_of_lt hT)
  have h2 : q T ^ 2 * (1 - q T) ^ 2 / (12 * T) ≤ qh ^ 2 * T / 48 := by
    have ha : q T ^ 2 ≤ qh ^ 2 := pow_le_pow_left₀ (le_of_lt hq_pos) (le_of_lt hq_hi) 2
    have hb : (1 - q T) ^ 2 ≤ (T / 2) ^ 2 := pow_le_pow_left₀ (le_of_lt h1q_pos) (le_of_lt h1q_lt_halfT) 2
    have hab : q T ^ 2 * (1 - q T) ^ 2 ≤ qh ^ 2 * (T / 2) ^ 2 :=
      mul_le_mul ha hb (sq_nonneg _) (sq_nonneg _)
    rw [div_le_div_iff₀ (by positivity) (by norm_num : (0 : ℝ) < 48)]
    linarith [hab, show qh ^ 2 * (T / 2) ^ 2 * 48 = qh ^ 2 * T * (12 * T) by ring]
  have h3 : mA * (1 + q T) ≤ (1 + qh) * mA := by
    rw [mul_comm]; exact mul_le_mul_of_nonneg_right (by linarith) (le_of_lt hmA_pos)
  calc mA * (1 + q T)
      ≤ (1 + qh) * mA := h3
    _ ≤ 1 / 6 + ql * (1 - qh) / T - qh ^ 2 * T / 48 := by linarith [hdiff_pos]
    _ ≤ 1 / 6 + q T * (1 - q T) / T - q T ^ 2 * (1 - q T) ^ 2 / (12 * T) := by linarith [h1, h2]

private lemma G_deriv_pos_regA_gt {T t : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2)
    (htT : T < t) :
    0 < 1 / 6 + (1 - q T) * y T - q T * m t + (q T * (1 - q T) ^ 2 / 12) * (y t - y T)
      - (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
  have ht : 0 < t := lt_trans hT htT
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have hmt_half : m t < 1 / 2 := m_lt_half ht
  have hub1 : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤
      (1 - m t) * hRat (Real.exp (-M T t / 3)) := neg_Rprime_div_R_le_ub1 hT
  have hmt_lt_mT : m t < m T := m_strictAnti htT
  have hyt_pos : 0 < y t := y_pos ht
  let ep : ℝ := q T * (1 - q T) ^ 2 / 12
  have hep_pos : 0 < ep := by dsimp only [ep]; positivity
  let K : ℝ := 1 / 6 + (1 - q T) * y T - ep * y T
  have hdrop : K - q T * m t - (m (t - T) - m t) / (Real.exp (M T t) - 1) <
      1 / 6 + (1 - q T) * y T - q T * m t + (q T * (1 - q T) ^ 2 / 12) * (y t - y T)
        - (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
    have : 0 < ep * y t := mul_pos hep_pos hyt_pos
    dsimp only [K, ep] at this ⊢; linarith
  let ms : ℝ := K / (1 + q T)
  by_cases hmt_ms : m t < ms
  · have hub2 := neg_Rprime_div_R_lt_m hT htT
    have h1 : m t * (1 + q T) < K := (lt_div_iff₀ (by linarith : 0 < 1 + q T)).mp hmt_ms
    have h1' : m t + q T * m t < K := by linarith [show m t * (1 + q T) = m t + q T * m t by ring]
    linarith [hdrop, hub2, h1']
  · push Not at hmt_ms
    have hTm_lt3 : T * m T < 3 := by rw [← one_sub_q_eq hT]; linarith
    have hzt_pos : 0 < 1 - T * m t / 3 := by nlinarith
    have hub_t : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤ (1 - m t) * hRat (1 - T * m t / 3) := by
      have h1mt : 0 < 1 - m t := by linarith
      calc (m (t - T) - m t) / (Real.exp (M T t) - 1)
          ≤ (1 - m t) * hRat (Real.exp (-M T t / 3)) := hub1
        _ ≤ (1 - m t) * hRat (1 - T * m t / 3) := by
            gcongr
            exact hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr (Real.exp_pos _)) (mem_Ioi.mpr hzt_pos)
              (exp_neg_M_div_three_le hT (le_of_lt htT))
    have hL2 : 0 < K - q T * m T - (1 - m T) * hRat (1 - T * m T / 3) := regA_L2_pos hT hT_A
    let mA : ℝ := 1 / 3 - T / 10 + T ^ 2 / 80
    have hmA_pos : 0 < mA := by dsimp only [mA]; nlinarith [sq_nonneg (T - 3 / 2)]
    have hmA_le_ms : mA ≤ ms := regA_mA_le_ms hT hT_A
    have hms_pos : 0 < ms := lt_of_lt_of_le hmA_pos hmA_le_ms
    have hL1 : 0 < K - q T * ms - (1 - ms) * hRat (1 - T * ms / 3) := by
      have hKms : K - q T * ms = ms := by
        have hmul : ms * (1 + q T) = K := div_mul_cancel₀ K (by linarith)
        linarith [hmul, show ms * (1 + q T) = ms + q T * ms by ring]
      rw [hKms]
      have hms_lt1 : ms < 1 := lt_of_le_of_lt (le_trans hmt_ms (le_of_lt hmt_lt_mT)) (by linarith [hmT_half])
      have htm : T * ms ≤ T * m T := mul_le_mul_of_nonneg_left (le_trans hmt_ms (le_of_lt hmt_lt_mT)) (le_of_lt hT)
      have hz_ms : 0 < 1 - T * ms / 3 := by linarith [hTm_lt3, htm]
      have htmA : T * mA ≤ T * ms := mul_le_mul_of_nonneg_left hmA_le_ms (le_of_lt hT)
      have hz_mA : 0 < 1 - T * mA / 3 := by linarith [hz_ms, htmA]
      have hmono_h : hRat (1 - T * ms / 3) ≤ hRat (1 - T * mA / 3) :=
        hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr hz_ms) (mem_Ioi.mpr hz_mA) (by linarith [htmA])
      have hstep : mA - (1 - mA) * hRat (1 - T * mA / 3) ≤ ms - (1 - ms) * hRat (1 - T * ms / 3) :=
        sub_one_sub_mul_mono hmA_le_ms (le_of_lt hms_lt1) hmono_h (le_of_lt (hRat_pos hz_mA))
      have hpos3b : 0 < mA - (1 - mA) * hRat (1 - T * mA / 3) := cert_A_IIIb_pos hT hT_A
      exact lt_of_lt_of_le hpos3b hstep
    have hconc := L_concave_pos hT hms_pos (le_trans hmt_ms (le_of_lt hmt_lt_mT)) (by linarith [hmT_half])
      (by linarith [hTm_lt3]) ⟨hmt_ms, le_of_lt hmt_lt_mT⟩ hL1 hL2
    linarith [hdrop, hub_t, hconc]

private lemma G_deriv_pos_regA {T t : ℝ} (hT : 0 < T) (hT_A : T ≤ 3 / 2)
    (ht : 0 < t) (hne : t ≠ T) :
    0 < 1 / 6 + (1 - q T) * y T - q T * m t + (q T * (1 - q T) ^ 2 / 12) * (y t - y T)
      - (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
  rcases lt_or_gt_of_ne hne with htT | htT
  · exact G_deriv_pos_regA_lt hT hT_A ht htT
  · exact G_deriv_pos_regA_gt hT hT_A htT

private lemma G_deriv_pos_regB_split {T : ℝ} (hT_A : 3 / 2 < T) (hT_B : T ≤ 4) :
    (0 < 1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3)) ∧
    (0 < 1 / 6 + (1 - q T) * y T - (q T + hRat (1 - (1 - q T) / 3)) / 2) ∧
    (m T < (1 / 6 + (1 - q T) * y T) / (1 + q T) ∨
      0 < (1 / 6 + (1 - q T) * y T) / (1 + q T) -
        (1 - (1 / 6 + (1 - q T) * y T) / (1 + q T)) *
          hRat (1 - T * ((1 / 6 + (1 - q T) * y T) / (1 + q T)) / 3)) := by
  have hT : 0 < T := by linarith
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have hyT_eq : y T = q T / T := by unfold q; field_simp [ne_of_gt hT]
  have hmT_eq : m T = (1 - q T) / T := by rw [one_sub_q_eq hT]; field_simp [ne_of_gt hT]
  set D4 : ℝ := 1680 + 40 * T ^ 2
  set N4 : ℝ := 1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4
  set D3 : ℝ := 96 * (240 + T ^ 2) * (40 + T ^ 2)
  set N3 : ℝ := (960 - 240 * T + 24 * T ^ 2 - T ^ 3) ^ 2
  set qh : ℝ := N4 / D4
  set ql : ℝ := N3 / D3
  have hD4 : 0 < D4 := by dsimp only [D4]; positivity
  have hD3 : 0 < D3 := by dsimp only [D3]; positivity
  have hq_lo : ql < q T := q_gt_pade3_half hT (by linarith)
  have hq_hi : q T < qh := q_lt_pade4 hT
  have hql_pos : 0 < ql := by
    have hP3 : 0 < 960 - 240 * T + 24 * T ^ 2 - T ^ 3 := by
      have hs : 0 ≤ 6 - T := by linarith
      have hid : 960 - 240 * T + 24 * T ^ 2 - T ^ 3 =
          168 + 60 * (6 - T) + 6 * (6 - T) ^ 2 + (6 - T) ^ 3 := by ring
      rw [hid]; positivity
    dsimp only [ql, N3]; exact div_pos (sq_pos_of_pos hP3) hD3
  have hqh_lt1 : qh < 1 := by
    dsimp only [qh, N4, D4]
    rw [div_lt_one hD4]
    have h1 : (1680 + 40 * T ^ 2) - (1680 - 840 * T + 180 * T ^ 2 - 20 * T ^ 3 + T ^ 4) =
        T * (140 * (6 - T) + T ^ 2 * (20 - T)) := by ring
    have h2 : 0 < T * (140 * (6 - T) + T ^ 2 * (20 - T)) := by
      have : 0 < 6 - T := by linarith
      have : 0 < 20 - T := by linarith
      positivity
    linarith
  have hph_bound : hRat (1 - (1 - q T) / 3) ≤ (2 + qh) ^ 2 / 27 := by
    calc hRat (1 - (1 - q T) / 3)
        ≤ (2 + q T) ^ 2 / 27 := hRat_one_sub_div_three_le hq_pos
      _ ≤ (2 + qh) ^ 2 / 27 := by gcongr
  refine ⟨?_, ?_, Or.inr ?_⟩
  · -- B-R1(mT)
    have hc := cert_B_R1mT (le_of_lt hT_A) hT_B
    have hpos_rat : 0 < T / 6 - (T - 1 + qh) * (2 + qh) ^ 2 / 27 := by
      have hrew : T / 6 - (T - 1 + qh) * (2 + qh) ^ 2 / 27 =
          (27 * T * D4 ^ 3 - 6 * ((T - 1) * D4 + N4) * (2 * D4 + N4) ^ 2) / (162 * D4 ^ 3) := by
        dsimp only [qh]; field_simp [ne_of_gt hD4]; ring
      rw [hrew]
      exact div_pos hc (by positivity)
    suffices hT1 : 0 < T * (1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3)) by
      exact pos_of_mul_pos_right hT1 (le_of_lt hT)
    have hT1_rew : T * (1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3)) =
        T / 6 - (T - 1 + q T) * hRat (1 - (1 - q T) / 3) := by
      rw [hmT_eq]; field_simp [ne_of_gt hT]; ring
    rw [hT1_rew]
    have hTm1 : 0 < T - 1 + q T := by linarith
    have hh_nn : 0 ≤ hRat (1 - (1 - q T) / 3) := le_of_lt (hRat_pos (by linarith))
    have hprod : (T - 1 + q T) * hRat (1 - (1 - q T) / 3) ≤ (T - 1 + qh) * ((2 + qh) ^ 2 / 27) :=
      mul_le_mul (by linarith) hph_bound hh_nn (by linarith)
    linarith
  · -- B-R1(1/2)
    have hc := cert_B_R1half (le_of_lt hT_A) hT_B
    have hpos_rat : 0 < 1 / 6 + ql * (1 - qh) / T - (qh + (2 + qh) ^ 2 / 27) / 2 := by
      have hrew : 1 / 6 + ql * (1 - qh) / T - (qh + (2 + qh) ^ 2 / 27) / 2 =
          (9 * T * D3 * D4 ^ 2 + 54 * N3 * D4 * (D4 - N4) - 27 * T * D3 * N4 * D4 -
            T * D3 * (2 * D4 + N4) ^ 2) / (54 * T * D3 * D4 ^ 2) := by
        dsimp only [ql, qh]; field_simp [ne_of_gt hT, ne_of_gt hD3, ne_of_gt hD4]; ring
      rw [hrew]
      exact div_pos hc (by positivity)
    have h1 : ql * (1 - qh) / T ≤ (1 - q T) * y T := by
      rw [hyT_eq, ← mul_div_assoc]
      apply div_le_div_of_nonneg_right _ (le_of_lt hT)
      have := mul_le_mul (le_of_lt hq_lo) (show 1 - qh ≤ 1 - q T by linarith) (by linarith) (le_of_lt hq_pos)
      linarith
    linarith
  · -- B-R2(m*): quadratic lower bound mB(T) <= m*(T)
    set mB : ℝ := 1815 / 10000 - 170 / 10000 * (T - 3) + 52 / 10000 * (T - 3) ^ 2
    have hmB_pos : 0 < mB := by
      dsimp only [mB]; nlinarith [sq_nonneg (T - 3)]
    have hmB_le_ms : mB ≤ (1 / 6 + (1 - q T) * y T) / (1 + q T) := by
      rw [le_div_iff₀ (by linarith : 0 < 1 + q T), hyT_eq]
      suffices hTnum : 0 ≤ T / 6 + q T * (1 - q T) - T * (1 + q T) * mB by
        have : (1 / 6 + (1 - q T) * (q T / T) - (1 + q T) * mB) * T =
            T / 6 + q T * (1 - q T) - T * (1 + q T) * mB := by field_simp [ne_of_gt hT]
        nlinarith
      have h_at_ql : 0 < T / 6 + ql * (1 - ql) - T * (1 + ql) * mB := by
        have hc := cert_B_R2ql (le_of_lt hT_A) hT_B
        have hrew : T / 6 + ql * (1 - ql) - T * (1 + ql) * mB =
            (T * D3 ^ 2 + 6 * N3 * (D3 - N3) - 6 * T * D3 * (D3 + N3) * mB) / (6 * D3 ^ 2) := by
          dsimp only [ql]; field_simp [ne_of_gt hD3]
        rw [hrew]; exact div_pos hc (by positivity)
      have h_at_qh : 0 < T / 6 + qh * (1 - qh) - T * (1 + qh) * mB := by
        have hc := cert_B_R2qh (le_of_lt hT_A) hT_B
        have hrew : T / 6 + qh * (1 - qh) - T * (1 + qh) * mB =
            (T * D4 ^ 2 + 6 * N4 * (D4 - N4) - 6 * T * D4 * (D4 + N4) * mB) / (6 * D4 ^ 2) := by
          dsimp only [qh]; field_simp [ne_of_gt hD4]
        rw [hrew]; exact div_pos hc (by positivity)
      have hgap : 0 < qh - ql := by linarith
      have hident : (qh - ql) * (T / 6 + q T * (1 - q T) - T * (1 + q T) * mB) =
          (qh - q T) * (T / 6 + ql * (1 - ql) - T * (1 + ql) * mB) +
          (q T - ql) * (T / 6 + qh * (1 - qh) - T * (1 + qh) * mB) +
          (qh - ql) * (q T - ql) * (qh - q T) := by ring
      have hpos_prod : 0 < (qh - ql) * (T / 6 + q T * (1 - q T) - T * (1 + q T) * mB) := by
        rw [hident]
        have h1 : 0 < (qh - q T) * (T / 6 + ql * (1 - ql) - T * (1 + ql) * mB) :=
          mul_pos (by linarith) h_at_ql
        have h2 : 0 < (q T - ql) * (T / 6 + qh * (1 - qh) - T * (1 + qh) * mB) :=
          mul_pos (by linarith) h_at_qh
        have h3 : 0 < (qh - ql) * (q T - ql) * (qh - q T) := by
          have : 0 < q T - ql := by linarith
          have : 0 < qh - q T := by linarith
          positivity
        linarith
      exact le_of_lt (pos_of_mul_pos_right hpos_prod (le_of_lt hgap))
    set ms : ℝ := (1 / 6 + (1 - q T) * y T) / (1 + q T)
    have hms_ub : ms < 1 / 2 := by
      dsimp only [ms]
      rw [div_lt_iff₀ (by linarith : 0 < 1 + q T)]
      rw [one_sub_q_mul_y_eq hT]
      have : q T * m T < q T * (1 / 2) := mul_lt_mul_of_pos_left hmT_half hq_pos
      linarith
    have hms_lt_mT_or : ms < 3 / T := by
      rw [lt_div_iff₀ hT]
      have : ms * T < (1 / 2) * T := mul_lt_mul_of_pos_right hms_ub hT
      linarith
    have hz_ms : 0 < 1 - T * ms / 3 := by
      have := (lt_div_iff₀ hT).mp hms_lt_mT_or
      linarith
    have hz_mB : 0 < 1 - T * mB / 3 := by
      have : T * mB ≤ T * ms := mul_le_mul_of_nonneg_left hmB_le_ms (le_of_lt hT)
      linarith
    have hmono_h : hRat (1 - T * ms / 3) ≤ hRat (1 - T * mB / 3) :=
      hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr hz_ms) (mem_Ioi.mpr hz_mB)
        (by have := mul_le_mul_of_nonneg_left hmB_le_ms (le_of_lt hT); linarith)
    have hh_nn : 0 ≤ hRat (1 - T * mB / 3) := le_of_lt (hRat_pos hz_mB)
    have hstep : mB - (1 - mB) * hRat (1 - T * mB / 3) ≤ ms - (1 - ms) * hRat (1 - T * ms / 3) := by
      have hid_s : (ms - (1 - ms) * hRat (1 - T * ms / 3)) - (mB - (1 - mB) * hRat (1 - T * mB / 3)) =
          (ms - mB) * (1 + hRat (1 - T * mB / 3)) +
          (1 - ms) * (hRat (1 - T * mB / 3) - hRat (1 - T * ms / 3)) := by ring
      have ha : 0 ≤ (ms - mB) * (1 + hRat (1 - T * mB / 3)) := mul_nonneg (by linarith) (by linarith)
      have hb : 0 ≤ (1 - ms) * (hRat (1 - T * mB / 3) - hRat (1 - T * ms / 3)) := mul_nonneg (by linarith) (by linarith)
      linarith
    have hc := cert_B_R2h (le_of_lt hT_A) hT_B
    have hden_pos : 0 < 1 + (1 - T * mB / 3) + (1 - T * mB / 3) ^ 2 := by positivity
    have hrew : mB - (1 - mB) * hRat (1 - T * mB / 3) =
        (mB * (1 + (1 - T * mB / 3) + (1 - T * mB / 3) ^ 2) - (1 - mB) * (1 - T * mB / 3) ^ 3) /
          (1 + (1 - T * mB / 3) + (1 - T * mB / 3) ^ 2) := by
      unfold hRat
      rw [eq_div_iff (ne_of_gt hden_pos), sub_mul, mul_assoc, div_mul_cancel₀ _ (ne_of_gt hden_pos)]
    have hid : mB * (1 + (1 - T * mB / 3) + (1 - T * mB / 3) ^ 2) - (1 - mB) * (1 - T * mB / 3) ^ 3 =
        -28561 * T ^ 11 / 1054687500000000 + 529477 * T ^ 10 / 527343750000000
          - 30734509 * T ^ 9 / 2109375000000000 + 87397141 * T ^ 8 / 527343750000000
          - 5820519959 * T ^ 7 / 3375000000000000 + 22746754601 * T ^ 6 / 2109375000000000
          - 712365511663 * T ^ 5 / 11250000000000000 + 1514032989493 * T ^ 4 / 3750000000000000
          - 7128535223363 * T ^ 3 / 10000000000000000 + 2532415973 * T ^ 2 / 250000000000
          - 3475849 * T / 50000000 + 293 / 2500 := by
      dsimp only [mB]; ring
    have hpos_mB : 0 < mB - (1 - mB) * hRat (1 - T * mB / 3) := by
      rw [hrew, hid]; exact div_pos hc hden_pos
    linarith

private lemma G_deriv_pos_regCD_split {T : ℝ} (hT_B : 4 < T) :
    (0 < 1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3)) ∧
    (0 < 1 / 6 + (1 - q T) * y T - (q T + hRat (1 - (1 - q T) / 3)) / 2) ∧
    (m T < (1 / 6 + (1 - q T) * y T) / (1 + q T) ∨
      0 < (1 / 6 + (1 - q T) * y T) / (1 + q T) -
        (1 - (1 / 6 + (1 - q T) * y T) / (1 + q T)) *
          hRat (1 - T * ((1 / 6 + (1 - q T) * y T) / (1 + q T)) / 3)) := by
  have hT : 0 < T := by linarith
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_pos : 0 < m T := m_pos T
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have hyT_eq : y T = q T / T := by unfold q; field_simp [ne_of_gt hT]
  have hq4 : q T < 11 / 145 := by
    have h1 : q T < q 4 := q_strictAntiOn (by norm_num : (0 : ℝ) < 4) hT hT_B
    have h2 := q_lt_pade4 (by norm_num : (0 : ℝ) < 4)
    norm_num at h2
    linarith
  have hph4 : hRat (1 - (1 - q T) / 3) < 1 / 6 := by
    calc hRat (1 - (1 - q T) / 3)
        ≤ (2 + q T) ^ 2 / 27 := hRat_one_sub_div_three_le hq_pos
      _ < (2 + 11 / 145) ^ 2 / 27 := by gcongr
      _ < 1 / 6 := by norm_num
  have hR1mT : 0 < 1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3) := by
    have h1 : 0 < hRat (1 - (1 - q T) / 3) := hRat_pos (by linarith)
    nlinarith
  have hR1half : 0 < 1 / 6 + (1 - q T) * y T - (q T + hRat (1 - (1 - q T) / 3)) / 2 := by
    have : 0 < (1 - q T) * y T := mul_pos h1q_pos (y_pos hT)
    linarith
  by_cases hT_C : T ≤ 6
  · -- Region C: T in (4, 6], constant mC = 207 / 1250
    refine ⟨hR1mT, hR1half, Or.inr ?_⟩
    set mC : ℝ := 207 / 1250
    set ms : ℝ := (1 / 6 + (1 - q T) * y T) / (1 + q T)
    have hmC_le_ms : mC ≤ ms := by
      dsimp only [ms, mC]
      rw [le_div_iff₀ (by linarith : 0 < 1 + q T), hyT_eq, ← mul_div_assoc]
      have ha : (1 - 11 / 145) * q T ≤ (1 - q T) * q T := by nlinarith
      have hb : (1 - q T) * q T / 6 ≤ (1 - q T) * q T / T := by gcongr
      have hc : (1 - 11 / 145) * q T / 6 ≤ (1 - q T) * q T / 6 := by gcongr
      linarith
    have hms_lt : ms < 1 / 2 := by
      dsimp only [ms]
      rw [div_lt_iff₀ (by linarith : 0 < 1 + q T), one_sub_q_mul_y_eq hT]
      nlinarith
    have hz_ms : 0 < 1 - T * ms / 3 := by nlinarith
    have hz_mC : 0 < 1 - 4 * mC / 3 := by dsimp only [mC]; norm_num
    have hmono_h : hRat (1 - T * ms / 3) ≤ hRat (1 - 4 * mC / 3) :=
      hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr hz_ms) (mem_Ioi.mpr hz_mC) (by dsimp only [mC] at *; nlinarith)
    have hh_nn : 0 ≤ hRat (1 - 4 * mC / 3) := le_of_lt (hRat_pos hz_mC)
    have hC_num : 0 < mC - (1 - mC) * hRat (1 - 4 * mC / 3) := by
      dsimp only [mC]; unfold hRat; norm_num
    have hid_c : (ms - (1 - ms) * hRat (1 - T * ms / 3)) - (mC - (1 - mC) * hRat (1 - 4 * mC / 3)) =
        (ms - mC) * (1 + hRat (1 - 4 * mC / 3)) +
        (1 - ms) * (hRat (1 - 4 * mC / 3) - hRat (1 - T * ms / 3)) := by ring
    have ha : 0 ≤ (ms - mC) * (1 + hRat (1 - 4 * mC / 3)) := mul_nonneg (by linarith) (by linarith)
    have hb : 0 ≤ (1 - ms) * (hRat (1 - 4 * mC / 3) - hRat (1 - T * ms / 3)) := mul_nonneg (by linarith) (by linarith)
    linarith
  · -- Region D: T > 6, direct proof that m T < m*(T)
    push Not at hT_C
    refine ⟨hR1mT, hR1half, Or.inl ?_⟩
    rw [lt_div_iff₀ (by linarith : 0 < 1 + q T)]
    have hid : m T * (1 + q T) = 1 / T - T * y T ^ 2 := by
      rw [m_eq T (ne_of_gt hT)]; unfold q; field_simp [ne_of_gt hT]; ring
    rw [hid]
    have h1 : 1 / T < 1 / 6 := one_div_lt_one_div_of_lt (by norm_num) hT_C
    have h2 : 0 < T * y T ^ 2 := mul_pos hT (sq_pos_of_pos (y_pos hT))
    have h3 : 0 < (1 - q T) * y T := mul_pos h1q_pos (y_pos hT)
    linarith

private lemma G_deriv_pos_regBCD {T t : ℝ} (hT_A : 3 / 2 < T) (ht : 0 < t) (hne : t ≠ T) :
    0 < 1 / 6 + (1 - q T) * y T - q T * m t - (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
  have hT : 0 < T := by linarith
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have h1q_pos : 0 < 1 - q T := sub_pos.mpr hq_lt1
  have hmT_half : m T < 1 / 2 := m_lt_half hT
  have hmt_half : m t < 1 / 2 := m_lt_half ht
  have hub1 : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤
      (1 - m t) * hRat (Real.exp (-M T t / 3)) := neg_Rprime_div_R_le_ub1 hT
  have hsplit :
      (0 < 1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3)) ∧
      (0 < 1 / 6 + (1 - q T) * y T - (q T + hRat (1 - (1 - q T) / 3)) / 2) ∧
      (m T < (1 / 6 + (1 - q T) * y T) / (1 + q T) ∨
        0 < (1 / 6 + (1 - q T) * y T) / (1 + q T) -
          (1 - (1 / 6 + (1 - q T) * y T) / (1 + q T)) *
            hRat (1 - T * ((1 / 6 + (1 - q T) * y T) / (1 + q T)) / 3)) := by
    by_cases hT_B : T ≤ 4
    · exact G_deriv_pos_regB_split hT_A hT_B
    · push Not at hT_B; exact G_deriv_pos_regCD_split hT_B
  rcases hsplit with ⟨hR1mT, hR1half, hR2⟩
  rcases lt_or_gt_of_ne hne with htT | htT
  · -- Subcase t < T: linear in m t on [m T, 1/2]
    have hphi_t : hRat (Real.exp (-M T t / 3)) ≤ hRat (1 - (1 - q T) / 3) :=
      hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr (Real.exp_pos _)) (mem_Ioi.mpr (by linarith))
        (exp_neg_M_div_three_le_of_le hT (le_of_lt htT))
    have hub_t : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤ (1 - m t) * hRat (1 - (1 - q T) / 3) := by
      have h1mt : 0 < 1 - m t := by linarith
      calc (m (t - T) - m t) / (Real.exp (M T t) - 1)
          ≤ (1 - m t) * hRat (Real.exp (-M T t / 3)) := hub1
        _ ≤ (1 - m t) * hRat (1 - (1 - q T) / 3) := by gcongr
    have hmT_lt_mt : m T < m t := m_strictAnti htT
    have hrew_mT : 1 / 6 + (1 - q T) * y T - q T * m T - (1 - m T) * hRat (1 - (1 - q T) / 3) =
        1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3) := by
      rw [one_sub_q_mul_y_eq hT]; ring
    have hrew_half : 1 / 6 + (1 - q T) * y T - q T * (1 / 2) - (1 - 1 / 2) * hRat (1 - (1 - q T) / 3) =
        1 / 6 + (1 - q T) * y T - (q T + hRat (1 - (1 - q T) / 3)) / 2 := by ring
    have hden : 0 < 1 / 2 - m T := by linarith
    have hid_lin :
        (1 / 2 - m T) * (1 / 6 + (1 - q T) * y T - q T * m t - (1 - m t) * hRat (1 - (1 - q T) / 3)) =
        (1 / 2 - m t) * (1 / 6 + (1 - q T) * y T - q T * m T - (1 - m T) * hRat (1 - (1 - q T) / 3)) +
        (m t - m T) * (1 / 6 + (1 - q T) * y T - q T * (1 / 2) - (1 - 1 / 2) * hRat (1 - (1 - q T) / 3)) := by
      ring
    rw [hrew_mT, hrew_half] at hid_lin
    have hpos_prod : 0 < (1 / 2 - m T) * (1 / 6 + (1 - q T) * y T - q T * m t - (1 - m t) * hRat (1 - (1 - q T) / 3)) := by
      rw [hid_lin]
      have h1 : 0 < (1 / 2 - m t) * (1 / 6 - (1 - m T) * hRat (1 - (1 - q T) / 3)) := mul_pos (by linarith) hR1mT
      have h2 : 0 < (m t - m T) * (1 / 6 + (1 - q T) * y T - (q T + hRat (1 - (1 - q T) / 3)) / 2) :=
        mul_pos (by linarith) hR1half
      linarith
    have hpos : 0 < 1 / 6 + (1 - q T) * y T - q T * m t - (1 - m t) * hRat (1 - (1 - q T) / 3) :=
      pos_of_mul_pos_right hpos_prod (le_of_lt hden)
    linarith
  · -- Subcase t > T
    have hmt_lt_mT : m t < m T := m_strictAnti htT
    set K : ℝ := 1 / 6 + (1 - q T) * y T
    set ms : ℝ := K / (1 + q T)
    by_cases hmt_ms : m t < ms
    · have hub2 := neg_Rprime_div_R_lt_m hT htT
      have h1 : (1 + q T) * m t < K := by
        have := (lt_div_iff₀ (by linarith : 0 < 1 + q T)).mp hmt_ms
        linarith
      linarith
    · push Not at hmt_ms
      rcases hR2 with hms_gt | hL1_raw
      · linarith
      · have hms_le_mT : ms ≤ m T := le_trans hmt_ms (le_of_lt hmt_lt_mT)
        have hms_pos : 0 < ms := div_pos (by dsimp only [K]; have := y_pos hT; positivity) (by linarith)
        have hTm_lt3 : T * m T < 3 := by rw [← one_sub_q_eq hT]; linarith
        have hzt_pos : 0 < 1 - T * m t / 3 := by nlinarith
        have hub_t : (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤ (1 - m t) * hRat (1 - T * m t / 3) := by
          have h1mt : 0 < 1 - m t := by linarith
          calc (m (t - T) - m t) / (Real.exp (M T t) - 1)
              ≤ (1 - m t) * hRat (Real.exp (-M T t / 3)) := hub1
            _ ≤ (1 - m t) * hRat (1 - T * m t / 3) := by
                gcongr
                exact hRat_strictMonoOn.monotoneOn (mem_Ioi.mpr (Real.exp_pos _)) (mem_Ioi.mpr hzt_pos)
                  (exp_neg_M_div_three_le hT (le_of_lt htT))
        have hL1 : 0 < K - q T * ms - (1 - ms) * hRat (1 - T * ms / 3) := by
          have hKms : K - q T * ms = ms := by
            dsimp only [ms]; field_simp [show (1 + q T) ≠ 0 by linarith]; ring
          rw [hKms]; exact hL1_raw
        have hL2 : 0 < K - q T * m T - (1 - m T) * hRat (1 - T * m T / 3) := by
          rw [← one_sub_q_eq hT]
          have : K - q T * m T = 1 / 6 := by
            dsimp only [K]; rw [one_sub_q_mul_y_eq hT]; ring
          rw [this]; exact hR1mT
        have hconc := L_concave_pos hT hms_pos hms_le_mT (by linarith)
          (by linarith) ⟨hmt_ms, le_of_lt hmt_lt_mT⟩ hL1 hL2
        linarith

private lemma G_deriv_pos {T t : ℝ} (hT : 0 < T) (ht : 0 < t) (hne : t ≠ T) :
    0 < 1 / 6 + (1 - q T) * y T - q T * m t + epsVal T * (y t - y T)
      - (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
  by_cases hT_A : T ≤ 3 / 2
  · have heps : epsVal T = q T * (1 - q T) ^ 2 / 12 := by unfold epsVal; simp [hT_A]
    rw [heps]
    exact G_deriv_pos_regA hT hT_A ht hne
  · push Not at hT_A
    have heps : epsVal T = 0 := by unfold epsVal; simp [not_le.mpr hT_A]
    rw [heps, zero_mul, add_zero]
    exact G_deriv_pos_regBCD hT_A ht hne

private lemma G_strictMonoOn {T : ℝ} (hT : 0 < T) : StrictMonoOn (G T) (Ioi 0) := by
  have h1 : StrictMonoOn (G T) (Ioc 0 T) :=
    strictMonoOn_of_deriv_pos (convex_Ioc 0 T)
      ((G_continuousOn hT).mono (fun x hx => hx.1))
      (fun x hx => by
        rw [interior_Ioc] at hx
        rw [(hasDerivAt_G hT hx.1 (ne_of_lt hx.2)).deriv]
        exact G_deriv_pos hT hx.1 (ne_of_lt hx.2))
  have h2 : StrictMonoOn (G T) (Ici T) :=
    strictMonoOn_of_deriv_pos (convex_Ici T)
      ((G_continuousOn hT).mono (fun x hx => lt_of_lt_of_le hT hx))
      (fun x hx => by
        rw [interior_Ici] at hx
        rw [(hasDerivAt_G hT (lt_trans hT hx) (ne_of_gt hx)).deriv]
        exact G_deriv_pos hT (lt_trans hT hx) (ne_of_gt hx))
  intro a ha c hc hac
  by_cases haT : a ≤ T
  · by_cases hcT : c ≤ T
    · exact h1 ⟨ha, haT⟩ ⟨hc, hcT⟩ hac
    · push Not at hcT
      rcases eq_or_lt_of_le haT with rfl | haT'
      · exact h2 self_mem_Ici (le_of_lt hcT) hcT
      · exact lt_trans (h1 ⟨ha, haT⟩ ⟨hT, le_rfl⟩ haT') (h2 self_mem_Ici (le_of_lt hcT) hcT)
  · push Not at haT
    exact h2 (le_of_lt haT) (le_of_lt (lt_trans haT hac)) hac

/-- Pointwise level-set pairing inequality: whenever `0 < t₁ < t₂` satisfy `A T t₁ = A T t₂`,
we have `Q T t₁ < Q T t₂`. -/
theorem Q_lt_Q_of_A_eq {T t₁ t₂ : ℝ} (hT : 0 < T) (ht₁ : 0 < t₁) (ht₂ : 0 < t₂)
    (hlt : t₁ < t₂) (hA : A T t₁ = A T t₂) : Q T t₁ < Q T t₂ := by
  have hG : G T t₁ < G T t₂ := G_strictMonoOn hT ht₁ ht₂ hlt
  unfold G at hG
  rw [hA] at hG
  have hlog : Real.log (Q T t₁) < Real.log (Q T t₂) := by linarith
  exact (Real.log_lt_log_iff (Q_pos hT ht₁) (Q_pos hT ht₂)).mp hlog


/-! ## Section 4A: Monotonicity of `M`, `R`, `q` bijection, and Gamma-integral identity -/

private lemma M_strictAnti {T : ℝ} (hT : 0 < T) : StrictAnti (fun t => M T t) := by
  have hcont : Continuous (fun t => M T t) :=
    (continuous_log_b.comp (continuous_id.sub continuous_const)).sub continuous_log_b
  have hderiv_lt : ∀ x : ℝ, x ≠ 0 → x ≠ T → deriv (fun t => M T t) x < 0 := fun x hx hne => by
    rw [(hasDerivAt_M hx hne).deriv]
    exact sub_neg.mpr (m_strictAnti (by linarith))
  have h1 : StrictAntiOn (fun t => M T t) (Iic 0) :=
    strictAntiOn_of_deriv_neg (convex_Iic 0) hcont.continuousOn (fun x hx => by
      rw [interior_Iic] at hx
      exact hderiv_lt x (ne_of_lt hx) (ne_of_lt (lt_trans hx hT)))
  have h2 : StrictAntiOn (fun t => M T t) (Icc 0 T) :=
    strictAntiOn_of_deriv_neg (convex_Icc 0 T) hcont.continuousOn (fun x hx => by
      rw [interior_Icc] at hx
      exact hderiv_lt x (ne_of_gt hx.1) (ne_of_lt hx.2))
  have h3 : StrictAntiOn (fun t => M T t) (Ici T) :=
    strictAntiOn_of_deriv_neg (convex_Ici T) hcont.continuousOn (fun x hx => by
      rw [interior_Ici] at hx
      exact hderiv_lt x (ne_of_gt (lt_trans hT hx)) (ne_of_gt hx))
  intro a c hac
  by_cases ha0 : a ≤ 0
  · by_cases hc0 : c ≤ 0
    · exact h1 ha0 hc0 hac
    · push Not at hc0
      have h0 : M T 0 ≤ M T a := by
        rcases eq_or_lt_of_le ha0 with rfl | ha0'
        · exact le_rfl
        · exact le_of_lt (h1 ha0 self_mem_Iic ha0')
      by_cases hcT : c ≤ T
      · exact lt_of_lt_of_le (h2 (left_mem_Icc.mpr (le_of_lt hT)) ⟨le_of_lt hc0, hcT⟩ hc0) h0
      · push Not at hcT
        exact lt_of_lt_of_le
          (lt_trans (h3 self_mem_Ici (le_of_lt hcT) hcT)
            (h2 (left_mem_Icc.mpr (le_of_lt hT)) (right_mem_Icc.mpr (le_of_lt hT)) hT)) h0
  · push Not at ha0
    by_cases haT : a ≤ T
    · by_cases hcT : c ≤ T
      · exact h2 ⟨le_of_lt ha0, haT⟩ ⟨le_of_lt (lt_trans ha0 hac), hcT⟩ hac
      · push Not at hcT
        rcases eq_or_lt_of_le haT with rfl | haT'
        · exact h3 self_mem_Ici (le_of_lt hcT) hcT
        · exact lt_trans (h3 self_mem_Ici (le_of_lt hcT) hcT)
            (h2 ⟨le_of_lt ha0, haT⟩ (right_mem_Icc.mpr (le_of_lt hT)) haT')
    · push Not at haT
      exact h3 (le_of_lt haT) (le_of_lt (lt_trans haT hac)) hac

private lemma R_strictAnti {T : ℝ} (hT : 0 < T) : StrictAnti (fun t => R T t) := by
  intro a c hac
  dsimp only
  rw [R_eq_one_sub_exp_neg_M, R_eq_one_sub_exp_neg_M]
  have hM : M T c < M T a := M_strictAnti hT hac
  have he : Real.exp (-M T a) < Real.exp (-M T c) := Real.exp_lt_exp.mpr (by linarith)
  linarith

private lemma F_pos_of_lt {T t : ℝ} (hT : 0 < T) (ht : 0 < t) (hlt : t < T) : 0 < F T t := by
  rw [← R_mul_y_sub_eq_F hT ht (ne_of_lt hlt)]
  exact mul_pos (R_pos hT) (sub_pos.mpr (y_strictAntiOn ht hT hlt))

private lemma F_neg_of_gt {T t : ℝ} (hT : 0 < T) (hgt : T < t) : F T t < 0 := by
  rw [← R_mul_y_sub_eq_F hT (lt_trans hT hgt) (ne_of_gt hgt)]
  exact mul_neg_of_pos_of_neg (R_pos hT) (sub_neg.mpr (y_strictAntiOn hT (lt_trans hT hgt) hgt))

private lemma q_continuousOn : ContinuousOn q (Ioi 0) := fun x hx =>
  ((hasDerivAt_id' x).fun_mul (hasDerivAt_y (ne_of_gt hx))).continuousAt.continuousWithinAt

private lemma q_tendsto_zero_right : Tendsto q (𝓝[>] 0) (𝓝 1) := by
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le'
    (g := fun T : ℝ => 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720)
    (h := fun T : ℝ => 1 - T / 2 + T ^ 2 / 12) ?_ ?_ ?_ ?_
  · have hcont : Continuous (fun T : ℝ => 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720) := by fun_prop
    have ht : Tendsto (fun T : ℝ => 1 - T / 2 + T ^ 2 / 12 - T ^ 4 / 720) (𝓝[>] 0)
        (𝓝 (1 - 0 / 2 + 0 ^ 2 / 12 - 0 ^ 4 / 720)) :=
      (hcont.continuousAt (x := 0)).tendsto.mono_left nhdsWithin_le_nhds
    simpa using ht
  · have hcont : Continuous (fun T : ℝ => 1 - T / 2 + T ^ 2 / 12) := by fun_prop
    have ht : Tendsto (fun T : ℝ => 1 - T / 2 + T ^ 2 / 12) (𝓝[>] 0)
        (𝓝 (1 - 0 / 2 + 0 ^ 2 / 12)) :=
      (hcont.continuousAt (x := 0)).tendsto.mono_left nhdsWithin_le_nhds
    simpa using ht
  · filter_upwards [self_mem_nhdsWithin] with T hT
    exact le_of_lt (q_gt_quartic hT)
  · filter_upwards [self_mem_nhdsWithin] with T hT
    exact le_of_lt (q_lt_quad hT)

private lemma q_tendsto_atTop : Tendsto q atTop (𝓝 0) := by
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le'
    (g := fun _ : ℝ => (0 : ℝ)) (h := fun T : ℝ => 2 / T) tendsto_const_nhds ?_ ?_ ?_
  · simpa using (tendsto_const_nhds (x := (2 : ℝ))).div_atTop tendsto_id
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with T hT
    exact le_of_lt (q_pos hT)
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with T hT
    unfold q y
    have he1 : 0 < Real.exp T - 1 := exp_sub_one_pos hT
    have hquad : 1 + T + T ^ 2 / 2 ≤ Real.exp T := exp_lower_quad (le_of_lt hT)
    have hden : T ^ 2 / 2 ≤ Real.exp T - 1 := by linarith
    rw [← div_eq_mul_inv, div_le_div_iff₀ he1 hT]
    nlinarith

/-- For every `γ ∈ (0, 1)`, there is a unique `T > 0` satisfying `T / (exp T - 1) = 1 - γ`. -/
theorem existsUnique_T_of_gamma {γ : ℝ} (hγ0 : 0 < γ) (hγ1 : γ < 1) :
    ∃! T : ℝ, 0 < T ∧ q T = 1 - γ := by
  have h1γ_pos : 0 < 1 - γ := sub_pos.mpr hγ1
  have h1γ_lt1 : 1 - γ < 1 := by linarith
  have hsmall : ∀ᶠ T in 𝓝[>] (0 : ℝ), 1 - γ < q T :=
    q_tendsto_zero_right.eventually (Ioi_mem_nhds h1γ_lt1)
  have hsmall' : ∃ a > 0, 1 - γ < q a := by
    rcases (eventually_nhdsWithin_iff.mp hsmall).exists_mem with ⟨U, hU, hmem⟩
    rcases Metric.mem_nhds_iff.mp hU with ⟨δ, hδ, hball⟩
    refine ⟨δ / 2, by positivity, hmem (δ / 2) (hball ?_) (mem_Ioi.mpr (by positivity))⟩
    rw [Metric.mem_ball, Real.dist_eq, sub_zero, abs_of_pos (by positivity)]
    linarith
  obtain ⟨a, ha_pos, hqa⟩ := hsmall'
  have hlarge : ∀ᶠ T in atTop, q T < 1 - γ :=
    q_tendsto_atTop.eventually (Iio_mem_nhds h1γ_pos)
  obtain ⟨B, hB⟩ := eventually_atTop.mp hlarge
  let c : ℝ := max (a + 1) B
  have hac : a ≤ c := le_trans (by linarith) (le_max_left _ _)
  have hqc : q c < 1 - γ := hB c (le_max_right _ _)
  have hcont : ContinuousOn q (Icc a c) :=
    q_continuousOn.mono (fun x hx => lt_of_lt_of_le ha_pos hx.1)
  have hmem : 1 - γ ∈ Icc (q c) (q a) := ⟨le_of_lt hqc, le_of_lt hqa⟩
  obtain ⟨T, hT_mem, hqT⟩ := intermediate_value_Icc' hac hcont hmem
  refine ⟨T, ⟨lt_of_lt_of_le ha_pos hT_mem.1, hqT⟩, ?_⟩
  intro T' ⟨hT'_pos, hqT'⟩
  rcases lt_trichotomy T' T with hlt | rfl | hgt
  · exact absurd (hqT'.trans hqT.symm) (ne_of_gt (q_strictAntiOn hT'_pos (lt_of_lt_of_le ha_pos hT_mem.1) hlt))
  · rfl
  · exact absurd (hqT'.trans hqT.symm) (ne_of_lt (q_strictAntiOn (lt_of_lt_of_le ha_pos hT_mem.1) hT'_pos hgt))

noncomputable def H_real (κ z : ℝ) : ℝ :=
  1 - (z / κ) * Real.log (1 + κ / z)

private lemma H_eq_H_real (k : ℕ) (z : ℝ) : H k z = H_real (k : ℝ) z := rfl

private lemma H_real_eq_one_sub_q {κ z : ℝ} (hκ : 0 < κ) (hz : 0 < z) :
    H_real κ z = 1 - q (Real.log (1 + κ / z)) := by
  have hT_pos : 0 < Real.log (1 + κ / z) := Real.log_pos (by linarith [div_pos hκ hz])
  have hexp : Real.exp (Real.log (1 + κ / z)) = 1 + κ / z :=
    Real.exp_log (by linarith [div_pos hκ hz])
  unfold H_real q y
  rw [hexp]
  have hsub : 1 + κ / z - 1 = κ / z := by ring
  rw [hsub, inv_div, mul_comm]

private lemma H_real_at_kyT {κ T : ℝ} (hκ : 0 < κ) (hT : 0 < T) :
    H_real κ (κ * y T) = 1 - q T := by
  rw [H_real_eq_one_sub_q hκ (mul_pos hκ (y_pos hT))]
  congr 2
  unfold y
  have hne : κ ≠ 0 := ne_of_gt hκ
  have he1 : Real.exp T - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt hT)
  have hid : 1 + κ / (κ * (Real.exp T - 1)⁻¹) = Real.exp T := by
    field_simp [hne, he1]; ring
  rw [hid, Real.log_exp]

private lemma H_real_strictAntiOn {κ : ℝ} (hκ : 0 < κ) : StrictAntiOn (H_real κ) (Ioi 0) := by
  intro a ha c hc hac
  have ha' : 0 < a := ha
  have hc' : 0 < c := hc
  rw [H_real_eq_one_sub_q hκ ha', H_real_eq_one_sub_q hκ hc']
  have hlog_lt : Real.log (1 + κ / c) < Real.log (1 + κ / a) := by
    apply Real.log_lt_log (by positivity)
    have : κ / c < κ / a := div_lt_div_of_pos_left hκ ha' hac
    linarith
  have hpos_c : 0 < Real.log (1 + κ / c) := Real.log_pos (by linarith [div_pos hκ hc'])
  have hpos_a : 0 < Real.log (1 + κ / a) := Real.log_pos (by linarith [div_pos hκ ha'])
  have hq_lt : q (Real.log (1 + κ / a)) < q (Real.log (1 + κ / c)) :=
    q_strictAntiOn hpos_c hpos_a hlog_lt
  linarith

/-! ### Gamma-Laplace integral, canonical weight `W`, and integral `J` -/

noncomputable def W (κ γ x t : ℝ) : ℝ :=
  t ^ (γ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1)

noncomputable def J (κ γ x : ℝ) : ℝ :=
  ∫ t in Ioi (0 : ℝ), W κ γ x t * (y t - (1 - γ) / t)

private lemma gamma_laplace_integrable {γ a : ℝ} (hγ : 0 < γ) (ha : 0 < a) :
    IntegrableOn (fun t : ℝ => t ^ (γ - 1) * Real.exp (-a * t)) (Ioi 0) volume := by
  have hbase : IntegrableOn (fun u : ℝ => Real.exp (-u) * u ^ (γ - 1)) (Ioi (a * 0)) volume := by
    simpa [mul_zero] using Real.GammaIntegral_convergent hγ
  have hcomp : IntegrableOn (fun t : ℝ => Real.exp (-(a * t)) * (a * t) ^ (γ - 1)) (Ioi 0) volume :=
    (integrableOn_Ioi_comp_mul_left_iff (fun u : ℝ => Real.exp (-u) * u ^ (γ - 1)) 0 ha).mpr hbase
  have hscaled : IntegrableOn (fun t : ℝ => a ^ (-(γ - 1)) * (Real.exp (-(a * t)) * (a * t) ^ (γ - 1))) (Ioi 0) volume :=
    hcomp.const_mul (a ^ (-(γ - 1)))
  refine MeasureTheory.IntegrableOn.congr_fun hscaled (fun t ht => ?_) measurableSet_Ioi
  have ht' : 0 < t := ht
  rw [Real.mul_rpow (le_of_lt ha) (le_of_lt ht')]
  have hcancel : a ^ (-(γ - 1)) * a ^ (γ - 1) = 1 := by
    rw [← Real.rpow_add ha]; simp
  calc a ^ (-(γ - 1)) * (Real.exp (-(a * t)) * (a ^ (γ - 1) * t ^ (γ - 1)))
      = (a ^ (-(γ - 1)) * a ^ (γ - 1)) * (t ^ (γ - 1) * Real.exp (-a * t)) := by
          rw [neg_mul]; ring
    _ = t ^ (γ - 1) * Real.exp (-a * t) := by rw [hcancel, one_mul]

private lemma gamma_laplace_eq {γ a : ℝ} (hγ : 0 < γ) (ha : 0 < a) :
    ∫ t in Ioi (0 : ℝ), t ^ (γ - 1) * Real.exp (-a * t) = Real.Gamma γ * a ^ (-γ) := by
  have hcomp := MeasureTheory.integral_comp_mul_left_Ioi
    (fun u : ℝ => Real.exp (-u) * u ^ (γ - 1)) 0 ha
  simp only [mul_zero, smul_eq_mul] at hcomp
  rw [← Real.Gamma_eq_integral hγ] at hcomp
  have hcongr : ∫ t in Ioi (0 : ℝ), Real.exp (-(a * t)) * (a * t) ^ (γ - 1) =
      a ^ (γ - 1) * ∫ t in Ioi (0 : ℝ), t ^ (γ - 1) * Real.exp (-a * t) := by
    rw [← MeasureTheory.integral_const_mul]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    have ht' : 0 < t := ht
    rw [Real.mul_rpow (le_of_lt ha) (le_of_lt ht'), neg_mul]
    ring
  rw [hcongr] at hcomp
  have hpow_ne : a ^ (γ - 1) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos ha _)
  have h1 : ∫ t in Ioi (0 : ℝ), t ^ (γ - 1) * Real.exp (-a * t) =
      (a ^ (γ - 1))⁻¹ * (a⁻¹ * Real.Gamma γ) := by
    have := congrArg (fun v => (a ^ (γ - 1))⁻¹ * v) hcomp
    simpa [← mul_assoc, inv_mul_cancel₀ hpow_ne] using this
  rw [h1]
  have hpow_eq : (a ^ (γ - 1))⁻¹ * a⁻¹ = a ^ (-γ) := by
    rw [← Real.rpow_neg (le_of_lt ha), ← Real.rpow_neg_one a, ← Real.rpow_add ha]
    congr 1; ring
  calc (a ^ (γ - 1))⁻¹ * (a⁻¹ * Real.Gamma γ)
      = Real.Gamma γ * ((a ^ (γ - 1))⁻¹ * a⁻¹) := by ring
    _ = Real.Gamma γ * a ^ (-γ) := by rw [hpow_eq]

private lemma binom_sum_one_sub (k : ℕ) (z : ℝ) :
    ∑ j ∈ Finset.range (k + 1), (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * z ^ j = (1 - z) ^ k := by
  have h := add_pow (-z) (1 : ℝ) k
  have h1 : -z + 1 = 1 - z := by ring
  rw [h1] at h
  rw [h]
  refine Finset.sum_congr rfl (fun j _ => ?_)
  rw [one_pow, mul_one, neg_eq_neg_one_mul, mul_pow]
  ring

private lemma binom_sum_weighted {k : ℕ} (hk : 1 ≤ k) (z : ℝ) :
    ∑ j ∈ Finset.range (k + 1), (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * (j : ℝ) * z ^ j =
      -(k : ℝ) * z * (1 - z) ^ (k - 1) := by
  obtain ⟨n, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (Nat.one_le_iff_ne_zero.mp hk)
  rw [Finset.sum_range_succ']
  simp only [Nat.cast_zero, mul_zero, zero_mul, add_zero]
  have hrew : ∑ i ∈ Finset.range (n + 1),
      (-1 : ℝ) ^ (i + 1) * (Nat.choose (n + 1) (i + 1) : ℝ) * ((i + 1 : ℕ) : ℝ) * z ^ (i + 1) =
      -((n + 1 : ℕ) : ℝ) * z * ∑ i ∈ Finset.range (n + 1), (-1 : ℝ) ^ i * (Nat.choose n i : ℝ) * z ^ i := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    have hch : ((n + 1 : ℕ) : ℝ) * (Nat.choose n i : ℝ) =
        (Nat.choose (n + 1) (i + 1) : ℝ) * ((i + 1 : ℕ) : ℝ) := by
      exact_mod_cast Nat.add_one_mul_choose_eq n i
    rw [pow_succ, pow_succ]
    linear_combination ((-1 : ℝ) ^ i * z ^ i * z) * hch
  rw [hrew, binom_sum_one_sub n z]
  simp only [Nat.succ_eq_add_one, Nat.add_sub_cancel]

private lemma one_sub_exp_neg_le_min {t : ℝ} (ht : 0 < t) :
    0 < 1 - Real.exp (-t) ∧ 1 - Real.exp (-t) ≤ 1 ∧ 1 - Real.exp (-t) ≤ t := by
  have he_pos : 0 < Real.exp (-t) := Real.exp_pos (-t)
  have he_lt1 : Real.exp (-t) < 1 := Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht)
  have he_ge : 1 - t ≤ Real.exp (-t) := by linarith [Real.add_one_le_exp (-t)]
  exact ⟨by linarith, by linarith, by linarith⟩

private lemma one_sub_exp_neg_mul_y {t : ℝ} (ht : 0 < t) :
    (1 - Real.exp (-t)) * y t = Real.exp (-t) := by
  unfold y
  rw [Real.exp_neg]
  have he : Real.exp t ≠ 0 := Real.exp_ne_zero t
  have he1 : Real.exp t - 1 ≠ 0 := exp_sub_one_ne_zero (ne_of_gt ht)
  field_simp [he, he1]

private lemma W_pos {κ γ x t : ℝ} (ht : 0 < t) : 0 < W κ γ x t := by
  unfold W
  have h1 : 0 < t ^ (γ - 1) := Real.rpow_pos_of_pos ht _
  have h2 : 0 < Real.exp (-x * t) := Real.exp_pos _
  have h3 : 0 < (1 - Real.exp (-t)) ^ (κ + 1) := Real.rpow_pos_of_pos (one_sub_exp_neg_le_min ht).1 _
  positivity

private lemma W_continuousOn {κ γ x : ℝ} : ContinuousOn (W κ γ x) (Ioi 0) := by
  unfold W
  have h1 : ContinuousOn (fun t : ℝ => t ^ (γ - 1)) (Ioi 0) := fun t ht =>
    (Real.continuousAt_rpow_const t (γ - 1) (Or.inl (ne_of_gt ht))).continuousWithinAt
  have h2 : ContinuousOn (fun t : ℝ => Real.exp (-x * t)) (Ioi 0) := by fun_prop
  have h3 : ContinuousOn (fun t : ℝ => (1 - Real.exp (-t)) ^ (κ + 1)) (Ioi 0) := fun t ht => by
    have hsub : ContinuousAt (fun s : ℝ => 1 - Real.exp (-s)) t := by fun_prop
    have hrp : ContinuousAt (fun u : ℝ => u ^ (κ + 1)) (1 - Real.exp (-t)) :=
      Real.continuousAt_rpow_const _ _ (Or.inl (ne_of_gt (one_sub_exp_neg_le_min ht).1))
    exact (ContinuousAt.comp (g := fun u : ℝ => u ^ (κ + 1)) (f := fun s : ℝ => 1 - Real.exp (-s)) hrp hsub).continuousWithinAt
  exact (h1.mul h2).mul h3

private lemma integrableOn_W {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) (hx : 0 < x) :
    IntegrableOn (W κ γ x) (Ioi 0) volume := by
  refine (gamma_laplace_integrable hγ hx).mono'
    (W_continuousOn.aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  have hpos : 0 < W κ γ x t := W_pos ht
  rw [Real.norm_eq_abs, abs_of_pos hpos]
  unfold W
  have hle1 : (1 - Real.exp (-t)) ^ (κ + 1) ≤ 1 :=
    Real.rpow_le_one (le_of_lt (one_sub_exp_neg_le_min ht).1) (one_sub_exp_neg_le_min ht).2.1 (by linarith)
  have hbase : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
  nlinarith

private lemma integrableOn_W_mul_y {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) (hx : 0 < x) :
    IntegrableOn (fun t => W κ γ x t * y t) (Ioi 0) volume := by
  have hcont : ContinuousOn (fun t => W κ γ x t * y t) (Ioi 0) :=
    W_continuousOn.mul (fun t ht => (hasDerivAt_y (ne_of_gt ht)).continuousAt.continuousWithinAt)
  refine (gamma_laplace_integrable hγ hx).mono' (hcont.aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  have hpos : 0 < W κ γ x t * y t := mul_pos (W_pos ht) (y_pos ht)
  rw [Real.norm_eq_abs, abs_of_pos hpos]
  unfold W
  have h1e := one_sub_exp_neg_le_min ht
  have hrpow_split : (1 - Real.exp (-t)) ^ (κ + 1) = (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) := by
    rw [Real.rpow_add h1e.1, Real.rpow_one]
  rw [hrpow_split]
  have hprod : (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) * y t ≤ 1 := by
    rw [mul_assoc, one_sub_exp_neg_mul_y ht]
    have ha : (1 - Real.exp (-t)) ^ κ ≤ 1 := Real.rpow_le_one (le_of_lt h1e.1) h1e.2.1 (le_of_lt hκ)
    have hb : Real.exp (-t) ≤ 1 := le_of_lt (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
    nlinarith [Real.rpow_pos_of_pos h1e.1 κ, Real.exp_pos (-t)]
  have hbase : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
  calc t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) * y t
      = (t ^ (γ - 1) * Real.exp (-x * t)) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) * y t) := by ring
    _ ≤ (t ^ (γ - 1) * Real.exp (-x * t)) * 1 := mul_le_mul_of_nonneg_left hprod (le_of_lt hbase)
    _ = t ^ (γ - 1) * Real.exp (-x * t) := mul_one _

private lemma integrableOn_W_div_t {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) (hx : 0 < x) :
    IntegrableOn (fun t => W κ γ x t / t) (Ioi 0) volume := by
  have hcont : ContinuousOn (fun t => W κ γ x t / t) (Ioi 0) :=
    W_continuousOn.div continuousOn_id (fun t ht => ne_of_gt ht)
  refine (gamma_laplace_integrable hγ hx).mono' (hcont.aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  have hpos : 0 < W κ γ x t / t := div_pos (W_pos ht) ht
  rw [Real.norm_eq_abs, abs_of_pos hpos]
  unfold W
  have h1e := one_sub_exp_neg_le_min ht
  have hrpow_split : (1 - Real.exp (-t)) ^ (κ + 1) = (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) := by
    rw [Real.rpow_add h1e.1, Real.rpow_one]
  rw [hrpow_split]
  have hprod : (1 - Real.exp (-t)) ^ κ * ((1 - Real.exp (-t)) / t) ≤ 1 := by
    have ha : (1 - Real.exp (-t)) ^ κ ≤ 1 := Real.rpow_le_one (le_of_lt h1e.1) h1e.2.1 (le_of_lt hκ)
    have hb : (1 - Real.exp (-t)) / t ≤ 1 := (div_le_one ht).mpr h1e.2.2
    have hbp : 0 < (1 - Real.exp (-t)) / t := div_pos h1e.1 ht
    nlinarith [Real.rpow_pos_of_pos h1e.1 κ]
  have hbase : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
  calc t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) / t
      = (t ^ (γ - 1) * Real.exp (-x * t)) * ((1 - Real.exp (-t)) ^ κ * ((1 - Real.exp (-t)) / t)) := by ring
    _ ≤ (t ^ (γ - 1) * Real.exp (-x * t)) * 1 := mul_le_mul_of_nonneg_left hprod (le_of_lt hbase)
    _ = t ^ (γ - 1) * Real.exp (-x * t) := mul_one _

private lemma integrableOn_W_mul_x_sub_ky {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) (hx : 0 < x) :
    IntegrableOn (fun t => W κ γ x t * (x - κ * y t)) (Ioi 0) volume := by
  have h1 : IntegrableOn (fun t => x * W κ γ x t) (Ioi 0) volume := (integrableOn_W hκ hγ hx).const_mul x
  have h2 : IntegrableOn (fun t => κ * (W κ γ x t * y t)) (Ioi 0) volume := (integrableOn_W_mul_y hκ hγ hx).const_mul κ
  refine (h1.sub h2).congr_fun (fun t _ => ?_) measurableSet_Ioi
  dsimp only [Pi.sub_apply]; ring

private lemma integrableOn_W_mul_F {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) (hx : 0 < x) :
    IntegrableOn (fun t => W κ γ x t * (y t - (1 - γ) / t)) (Ioi 0) volume := by
  have h1 : IntegrableOn (fun t => W κ γ x t * y t) (Ioi 0) volume := integrableOn_W_mul_y hκ hγ hx
  have h2 : IntegrableOn (fun t => (1 - γ) * (W κ γ x t / t)) (Ioi 0) volume := (integrableOn_W_div_t hκ hγ hx).const_mul (1 - γ)
  refine (h1.sub h2).congr_fun (fun t _ => ?_) measurableSet_Ioi
  dsimp only [Pi.sub_apply]; ring

private lemma integral_W_x_sub_ky_eq_J {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) (hx : 0 < x) :
    ∫ t in Ioi (0 : ℝ), W κ γ x t * (x - κ * y t) = J κ γ x := by
  let W0 : ℝ → ℝ := fun t => if t ≤ 0 then 0 else W κ γ x t
  have hW0_zero : W0 0 = 0 := by dsimp only [W0]; simp
  have hW0_eq : ∀ t > 0, W0 t = W κ γ x t := fun t ht => by dsimp only [W0]; simp [not_le.mpr ht]
  have hW0_cont0 : ContinuousWithinAt W0 (Ici 0) 0 := by
    rw [ContinuousWithinAt, hW0_zero]
    have hbound : Tendsto (fun t : ℝ => t ^ (γ + κ)) (𝓝[≥] 0) (𝓝 0) := by
      have ht1 : Tendsto (fun t : ℝ => t ^ (γ + κ)) (𝓝[≥] 0) (𝓝 ((0 : ℝ) ^ (γ + κ))) :=
        (Real.continuousAt_rpow_const 0 (γ + κ) (Or.inr (by linarith))).tendsto.mono_left nhdsWithin_le_nhds
      rwa [Real.zero_rpow (by linarith)] at ht1
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hbound ?_ ?_
    · filter_upwards [self_mem_nhdsWithin] with t ht
      rcases eq_or_lt_of_le (mem_Ici.mp ht) with rfl | ht'
      · simp [W0]
      · rw [hW0_eq t ht']; exact le_of_lt (W_pos ht')
    · filter_upwards [self_mem_nhdsWithin] with t ht
      rcases eq_or_lt_of_le (mem_Ici.mp ht) with rfl | ht'
      · simp [W0, Real.zero_rpow (show γ + κ ≠ 0 by linarith)]
      · rw [hW0_eq t ht']
        unfold W
        have he_le : Real.exp (-x * t) ≤ 1 := le_of_lt (Real.exp_lt_one_iff.mpr (by nlinarith))
        have h1e := one_sub_exp_neg_le_min ht'
        have hrp : (1 - Real.exp (-t)) ^ (κ + 1) ≤ t ^ (κ + 1) :=
          Real.rpow_le_rpow (le_of_lt h1e.1) h1e.2.2 (by linarith)
        have hpow : t ^ (γ - 1) * t ^ (κ + 1) = t ^ (γ + κ) := by
          rw [← Real.rpow_add ht']; congr 1; ring
        have h1 : t ^ (γ - 1) * Real.exp (-x * t) ≤ t ^ (γ - 1) :=
          mul_le_of_le_one_right (le_of_lt (Real.rpow_pos_of_pos ht' _)) he_le
        calc t ^ (γ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1)
            ≤ t ^ (γ - 1) * t ^ (κ + 1) :=
              mul_le_mul h1 hrp (le_of_lt (Real.rpow_pos_of_pos h1e.1 _)) (le_of_lt (Real.rpow_pos_of_pos ht' _))
          _ = t ^ (γ + κ) := hpow
  have hW0_top : Tendsto W0 atTop (𝓝 0) := by
    have hlo : Tendsto (fun t : ℝ => x ^ (1 - γ) * ((x * t) ^ (γ - 1) / Real.exp (x * t))) atTop (𝓝 0) := by
      have h1 : Tendsto (fun u : ℝ => u ^ (γ - 1) / Real.exp u) atTop (𝓝 0) :=
        (isLittleO_rpow_exp_atTop (γ - 1)).tendsto_div_nhds_zero
      have h2 : Tendsto (fun t : ℝ => x * t) atTop atTop :=
        Tendsto.const_mul_atTop hx tendsto_id
      simpa [mul_zero] using (h1.comp h2).const_mul (x ^ (1 - γ))
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hlo ?_ ?_
    · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      rw [hW0_eq t ht]; exact le_of_lt (W_pos ht)
    · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      rw [hW0_eq t ht]
      unfold W
      have h1e := one_sub_exp_neg_le_min ht
      have hle1 : (1 - Real.exp (-t)) ^ (κ + 1) ≤ 1 :=
        Real.rpow_le_one (le_of_lt h1e.1) h1e.2.1 (by linarith)
      have hbase : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
      have hid : x ^ (1 - γ) * ((x * t) ^ (γ - 1) / Real.exp (x * t)) = t ^ (γ - 1) * Real.exp (-x * t) := by
        rw [Real.mul_rpow (le_of_lt hx) (le_of_lt ht), div_eq_mul_inv, ← Real.exp_neg, show -(x * t) = -x * t by ring]
        have hcancel : x ^ (1 - γ) * x ^ (γ - 1) = 1 := by
          rw [← Real.rpow_add hx]; simp
        calc x ^ (1 - γ) * (x ^ (γ - 1) * t ^ (γ - 1) * Real.exp (-x * t))
            = (x ^ (1 - γ) * x ^ (γ - 1)) * (t ^ (γ - 1) * Real.exp (-x * t)) := by ring
          _ = t ^ (γ - 1) * Real.exp (-x * t) := by rw [hcancel, one_mul]
      rw [hid]
      exact mul_le_of_le_one_right (le_of_lt hbase) hle1
  have hW0_deriv : ∀ t ∈ Ioi (0 : ℝ),
      HasDerivAt W0 (W κ γ x t * ((y t - (1 - γ) / t) - (x - κ * y t))) t := fun t ht => by
    have heq : W0 =ᶠ[𝓝 t] W κ γ x := by
      filter_upwards [isOpen_Ioi.mem_nhds ht] with s hs
      exact hW0_eq s hs
    refine HasDerivAt.congr_of_eventuallyEq ?_ heq
    unfold W
    have h1 : HasDerivAt (fun s : ℝ => s ^ (γ - 1)) ((γ - 1) * t ^ (γ - 1 - 1)) t :=
      Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt ht))
    have h2 : HasDerivAt (fun s : ℝ => Real.exp (-x * s)) (-x * Real.exp (-x * t)) t :=
      hasDerivAt_exp_mul (-x) t
    have h1e := one_sub_exp_neg_le_min ht
    have hsub : HasDerivAt (fun s : ℝ => 1 - Real.exp (-s)) (Real.exp (-t)) t :=
      hd_eq ((hasDerivAt_const t (1 : ℝ)).fun_sub (hasDerivAt_exp_neg t)) (by ring)
    have h3 : HasDerivAt (fun s : ℝ => (1 - Real.exp (-s)) ^ (κ + 1))
        (Real.exp (-t) * (κ + 1) * (1 - Real.exp (-t)) ^ (κ + 1 - 1)) t :=
      hsub.rpow_const (Or.inl (ne_of_gt h1e.1))
    refine hd_eq ((h1.fun_mul h2).fun_mul h3) ?_
    have ht_pow : t ^ (γ - 1 - 1) = t ^ (γ - 1) / t := by
      rw [Real.rpow_sub ht, Real.rpow_one]
    have h1e_pow : (1 - Real.exp (-t)) ^ (κ + 1 - 1) = (1 - Real.exp (-t)) ^ (κ + 1) / (1 - Real.exp (-t)) := by
      rw [Real.rpow_sub h1e.1, Real.rpow_one]
    have hyeq : Real.exp (-t) / (1 - Real.exp (-t)) = y t := by
      rw [div_eq_iff (ne_of_gt h1e.1), mul_comm]
      exact (one_sub_exp_neg_mul_y ht).symm
    rw [ht_pow, h1e_pow]
    have hstep : Real.exp (-t) * (κ + 1) * ((1 - Real.exp (-t)) ^ (κ + 1) / (1 - Real.exp (-t))) =
        (κ + 1) * y t * (1 - Real.exp (-t)) ^ (κ + 1) := by
      rw [← hyeq]; ring
    rw [hstep]
    ring
  have hint_diff : IntegrableOn (fun t => W κ γ x t * ((y t - (1 - γ) / t) - (x - κ * y t))) (Ioi 0) volume := by
    refine ((integrableOn_W_mul_F hκ hγ hx).sub (integrableOn_W_mul_x_sub_ky hκ hγ hx)).congr_fun
      (fun t _ => ?_) measurableSet_Ioi
    dsimp only [Pi.sub_apply]; ring
  have hftc := MeasureTheory.integral_Ioi_of_hasDerivAt_of_tendsto hW0_cont0 hW0_deriv hint_diff hW0_top
  rw [hW0_zero, sub_self] at hftc
  have hsplit : ∫ t in Ioi (0 : ℝ), W κ γ x t * ((y t - (1 - γ) / t) - (x - κ * y t)) =
      J κ γ x - ∫ t in Ioi (0 : ℝ), W κ γ x t * (x - κ * y t) := by
    have hcongr : ∫ t in Ioi (0 : ℝ), W κ γ x t * ((y t - (1 - γ) / t) - (x - κ * y t)) =
        ∫ t in Ioi (0 : ℝ), (W κ γ x t * (y t - (1 - γ) / t) - W κ γ x t * (x - κ * y t)) :=
      MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t _ => by ring)
    rw [hcongr, MeasureTheory.integral_sub (integrableOn_W_mul_F hκ hγ hx) (integrableOn_W_mul_x_sub_ky hκ hγ hx)]
    rfl
  linarith

/-- Gamma-integral representation of the `k`-th alternating forward difference `D k γ x`. -/
theorem Gamma_mul_D_eq_J {k : ℕ} {γ x : ℝ} (hk : 1 ≤ k) (hγ : 0 < γ) (hx : 0 < x) :
    Real.Gamma γ * D k γ x = J (k : ℝ) γ x := by
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hk)
  rw [← integral_W_x_sub_ky_eq_J hk_pos hγ hx]
  have hpsi_int : ∀ j : ℕ,
      Real.Gamma γ * psi γ (x + (j : ℝ)) =
        ∫ t in Ioi (0 : ℝ),
          t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t))) := fun j => by
    have hxj : 0 < x + (j : ℝ) := by positivity
    have hxj1 : 0 < x + (j : ℝ) + 1 := by linarith
    have hi1 := gamma_laplace_integrable hγ hxj
    have hi2 := gamma_laplace_integrable hγ hxj1
    have heq1 := gamma_laplace_eq hγ hxj
    have heq2 := gamma_laplace_eq hγ hxj1
    unfold psi
    calc Real.Gamma γ * ((x + (j : ℝ)) * ((x + (j : ℝ)) ^ (-γ) - (x + (j : ℝ) + 1) ^ (-γ)))
        = (x + (j : ℝ)) * (Real.Gamma γ * (x + (j : ℝ)) ^ (-γ) - Real.Gamma γ * (x + (j : ℝ) + 1) ^ (-γ)) := by ring
      _ = (x + (j : ℝ)) * ((∫ t in Ioi (0 : ℝ), t ^ (γ - 1) * Real.exp (-(x + (j : ℝ)) * t)) -
            ∫ t in Ioi (0 : ℝ), t ^ (γ - 1) * Real.exp (-(x + (j : ℝ) + 1) * t)) := by rw [heq1, heq2]
      _ = (x + (j : ℝ)) * ∫ t in Ioi (0 : ℝ),
            (t ^ (γ - 1) * Real.exp (-(x + (j : ℝ)) * t) - t ^ (γ - 1) * Real.exp (-(x + (j : ℝ) + 1) * t)) := by
          rw [← MeasureTheory.integral_sub hi1 hi2]
      _ = ∫ t in Ioi (0 : ℝ),
            (x + (j : ℝ)) * (t ^ (γ - 1) * Real.exp (-(x + (j : ℝ)) * t) - t ^ (γ - 1) * Real.exp (-(x + (j : ℝ) + 1) * t)) := by
          rw [← MeasureTheory.integral_const_mul]
      _ = ∫ t in Ioi (0 : ℝ),
            t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t))) := by
          refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t _ => ?_)
          have hexp : Real.exp (-(x + (j : ℝ) + 1) * t) = Real.exp (-(x + (j : ℝ)) * t) * Real.exp (-t) := by
            rw [← Real.exp_add]; congr 1; ring
          rw [hexp]; ring
  have hint_term : ∀ j : ℕ,
      IntegrableOn (fun t : ℝ =>
        (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) *
          (t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t)))))
        (Ioi 0) volume := fun j => by
    have hxj : 0 < x + (j : ℝ) := by positivity
    have hxj1 : 0 < x + (j : ℝ) + 1 := by linarith
    have hbase : IntegrableOn (fun t : ℝ =>
        (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * (x + (j : ℝ)) *
          ((t ^ (γ - 1) * Real.exp (-(x + (j : ℝ)) * t)) - (t ^ (γ - 1) * Real.exp (-(x + (j : ℝ) + 1) * t))))
        (Ioi 0) volume :=
      ((gamma_laplace_integrable hγ hxj).sub (gamma_laplace_integrable hγ hxj1)).const_mul
        ((-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * (x + (j : ℝ)))
    refine MeasureTheory.IntegrableOn.congr_fun hbase (fun t _ => ?_) measurableSet_Ioi
    have hexp : Real.exp (-(x + (j : ℝ) + 1) * t) = Real.exp (-(x + (j : ℝ)) * t) * Real.exp (-t) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [hexp]; ring
  unfold D
  rw [Finset.mul_sum]
  have hsum_eq :
      ∑ j ∈ Finset.range (k + 1), Real.Gamma γ * ((-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * psi γ (x + (j : ℝ))) =
      ∑ j ∈ Finset.range (k + 1), ∫ t in Ioi (0 : ℝ),
        (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) *
          (t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t)))) := by
    refine Finset.sum_congr rfl (fun j _ => ?_)
    calc Real.Gamma γ * ((-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * psi γ (x + (j : ℝ)))
        = (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * (Real.Gamma γ * psi γ (x + (j : ℝ))) := by ring
      _ = (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) *
            ∫ t in Ioi (0 : ℝ),
              t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t))) := by
          rw [hpsi_int j]
      _ = ∫ t in Ioi (0 : ℝ),
            (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) *
              (t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t)))) := by
          rw [← MeasureTheory.integral_const_mul]
  rw [hsum_eq, ← MeasureTheory.integral_finsetSum (Finset.range (k + 1)) (fun j _ => hint_term j)]
  refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
  have h1e := one_sub_exp_neg_le_min ht
  have hexp_j : ∀ j : ℕ, Real.exp (-(x + (j : ℝ)) * t) = Real.exp (-x * t) * (Real.exp (-t)) ^ j := fun j => by
    rw [← Real.exp_nat_mul, ← Real.exp_add]; congr 1; ring
  have hsum_inner :
      ∑ j ∈ Finset.range (k + 1),
        (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) *
          (t ^ (γ - 1) * ((x + (j : ℝ)) * Real.exp (-(x + (j : ℝ)) * t) * (1 - Real.exp (-t)))) =
      t ^ (γ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) *
        (x * (∑ j ∈ Finset.range (k + 1), (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * (Real.exp (-t)) ^ j) +
          ∑ j ∈ Finset.range (k + 1), (-1 : ℝ) ^ j * (Nat.choose k j : ℝ) * (j : ℝ) * (Real.exp (-t)) ^ j) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [hexp_j j]; ring
  rw [hsum_inner, binom_sum_one_sub k (Real.exp (-t)), binom_sum_weighted hk (Real.exp (-t))]
  unfold W
  have hrpow_nat : (1 - Real.exp (-t)) ^ ((k : ℝ) + 1) = (1 - Real.exp (-t)) ^ (k + 1) := by
    have : ((k : ℝ) + 1) = ((k + 1 : ℕ) : ℝ) := by push_cast; ring
    rw [this, Real.rpow_natCast]
  rw [hrpow_nat]
  have hpow_split : (1 - Real.exp (-t)) ^ k = (1 - Real.exp (-t)) ^ (k - 1) * (1 - Real.exp (-t)) := by
    rw [← pow_succ, Nat.sub_add_cancel hk]
  have hpow_succ : (1 - Real.exp (-t)) ^ (k + 1) = (1 - Real.exp (-t)) ^ (k - 1) * (1 - Real.exp (-t)) ^ 2 := by
    rw [pow_succ, hpow_split]; ring
  rw [hpow_split, hpow_succ]
  have hyeq : (1 - Real.exp (-t)) * y t = Real.exp (-t) := one_sub_exp_neg_mul_y ht
  linear_combination
    (t ^ (γ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (k - 1) * (1 - Real.exp (-t)) * (k : ℝ)) * hyeq


/-! ## Section 4B: Strict positivity helper, tilt monotonicities, upper bound, and continuity of `J` -/

private lemma setIntegral_Ioi_pos_of_pos_ne {f : ℝ → ℝ} (c : ℝ)
    (hint : IntegrableOn f (Ioi 0) volume)
    (hnn : ∀ t ∈ Ioi (0 : ℝ), 0 ≤ f t)
    (hpos : ∀ t ∈ Ioi (0 : ℝ), t ≠ c → 0 < f t) :
    0 < ∫ t in Ioi (0 : ℝ), f t := by
  have hae : 0 ≤ᵐ[volume.restrict (Ioi (0 : ℝ))] f :=
    ae_restrict_of_forall_mem measurableSet_Ioi hnn
  rw [MeasureTheory.setIntegral_pos_iff_support_of_nonneg_ae hae hint]
  let a : ℝ := max 0 c + 1
  have hsub : Ioo a (a + 1) ⊆ Function.support f ∩ Ioi (0 : ℝ) := fun t ht => by
    have ht0 : 0 < t := lt_of_le_of_lt (le_trans (le_max_left 0 c) (by linarith)) ht.1
    have htc : t ≠ c := ne_of_gt (lt_of_le_of_lt (le_trans (le_max_right 0 c) (by linarith)) ht.1)
    exact ⟨ne_of_gt (hpos t ht0 htc), ht0⟩
  have hvol : 0 < volume (Ioo a (a + 1)) := by
    rw [Real.volume_Ioo]; simp
  exact lt_of_lt_of_le hvol (MeasureTheory.measure_mono hsub)

private lemma setIntegral_Ioo_pos_of_pos {a b : ℝ} {f : ℝ → ℝ} (hab : a < b)
    (hint : IntegrableOn f (Ioo a b) volume)
    (hpos : ∀ t ∈ Ioo a b, 0 < f t) :
    0 < ∫ t in Ioo a b, f t := by
  have hae : 0 ≤ᵐ[volume.restrict (Ioo a b)] f :=
    ae_restrict_of_forall_mem measurableSet_Ioo (fun t ht => le_of_lt (hpos t ht))
  rw [MeasureTheory.setIntegral_pos_iff_support_of_nonneg_ae hae hint]
  have hsub : Ioo a b ⊆ Function.support f ∩ Ioo a b := fun t ht => ⟨ne_of_gt (hpos t ht), ht⟩
  have hvol : 0 < volume (Ioo a b) := by
    rw [Real.volume_Ioo]
    exact ENNReal.ofReal_pos.mpr (sub_pos.mpr hab)
  exact lt_of_lt_of_le hvol (MeasureTheory.measure_mono hsub)

/-- For `γ ≥ 1`, the integral `J κ γ x` is strictly positive for all `κ > 0, x > 0`. -/
theorem J_pos_of_gamma_ge_one {κ γ x : ℝ} (hκ : 0 < κ) (hγ : 1 ≤ γ) (hx : 0 < x) :
    0 < J κ γ x := by
  unfold J
  refine setIntegral_Ioi_pos_of_pos_ne 0 (integrableOn_W_mul_F hκ (by linarith) hx) ?_ ?_
  · intro t ht
    have hF : 0 < y t - (1 - γ) / t := by
      have : (1 - γ) / t ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) (le_of_lt ht)
      linarith [y_pos ht]
    exact le_of_lt (mul_pos (W_pos ht) hF)
  · intro t ht _
    have hF : 0 < y t - (1 - γ) / t := by
      have : (1 - γ) / t ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) (le_of_lt ht)
      linarith [y_pos ht]
    exact mul_pos (W_pos ht) hF

/-- Exponential tilt in `x`: for `0 < γ < 1` and `0 < x₁ < x₂`, `exp ((x₂ - x₁) * T) * J κ γ x₂ > J κ γ x₁`. -/
private lemma J_tilt_x_ineq {κ T x₁ x₂ : ℝ} (hκ : 0 < κ) (hT : 0 < T) (hx₁ : 0 < x₁) (hlt : x₁ < x₂) :
    J κ (1 - q T) x₁ < Real.exp ((x₂ - x₁) * T) * J κ (1 - q T) x₂ := by
  have hγ_pos : 0 < 1 - q T := sub_pos.mpr (q_lt_one hT)
  have hx₂ : 0 < x₂ := lt_trans hx₁ hlt
  have hF_eq : ∀ t : ℝ, y t - (1 - (1 - q T)) / t = F T t := fun t => by unfold F; ring
  have hi1 := integrableOn_W_mul_F hκ hγ_pos hx₁
  have hi2 := (integrableOn_W_mul_F hκ hγ_pos hx₂).const_mul (Real.exp ((x₂ - x₁) * T))
  suffices hpos : 0 < Real.exp ((x₂ - x₁) * T) * J κ (1 - q T) x₂ - J κ (1 - q T) x₁ by linarith
  have hrew : Real.exp ((x₂ - x₁) * T) * J κ (1 - q T) x₂ - J κ (1 - q T) x₁ =
      ∫ t in Ioi (0 : ℝ), W κ (1 - q T) x₁ t * (Real.exp (-(x₂ - x₁) * (t - T)) - 1) * F T t := by
    unfold J
    rw [← MeasureTheory.integral_const_mul, ← MeasureTheory.integral_sub hi2 hi1]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t _ => ?_)
    rw [hF_eq t]
    unfold W
    have hexp : Real.exp ((x₂ - x₁) * T) * Real.exp (-x₂ * t) =
        Real.exp (-x₁ * t) * Real.exp (-(x₂ - x₁) * (t - T)) := by
      rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    calc Real.exp ((x₂ - x₁) * T) * (t ^ (1 - q T - 1) * Real.exp (-x₂ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t) -
            t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t
        = t ^ (1 - q T - 1) * (Real.exp ((x₂ - x₁) * T) * Real.exp (-x₂ * t)) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t := by ring
      _ = t ^ (1 - q T - 1) * (Real.exp (-x₁ * t) * Real.exp (-(x₂ - x₁) * (t - T))) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t := by rw [hexp]
      _ = t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) *
            (Real.exp (-(x₂ - x₁) * (t - T)) - 1) * F T t := by ring
  rw [hrew]
  have hint_diff : IntegrableOn (fun t => W κ (1 - q T) x₁ t * (Real.exp (-(x₂ - x₁) * (t - T)) - 1) * F T t) (Ioi 0) volume := by
    refine MeasureTheory.IntegrableOn.congr_fun (hi2.sub hi1) (fun t _ => ?_) measurableSet_Ioi
    dsimp only [Pi.sub_apply]
    rw [hF_eq t]
    unfold W
    have hexp : Real.exp ((x₂ - x₁) * T) * Real.exp (-x₂ * t) =
        Real.exp (-x₁ * t) * Real.exp (-(x₂ - x₁) * (t - T)) := by
      rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    calc Real.exp ((x₂ - x₁) * T) * (t ^ (1 - q T - 1) * Real.exp (-x₂ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t) -
            t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t
        = t ^ (1 - q T - 1) * (Real.exp ((x₂ - x₁) * T) * Real.exp (-x₂ * t)) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t := by ring
      _ = t ^ (1 - q T - 1) * (Real.exp (-x₁ * t) * Real.exp (-(x₂ - x₁) * (t - T))) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) * F T t := by rw [hexp]
      _ = t ^ (1 - q T - 1) * Real.exp (-x₁ * t) * (1 - Real.exp (-t)) ^ (κ + 1) *
            (Real.exp (-(x₂ - x₁) * (t - T)) - 1) * F T t := by ring
  refine setIntegral_Ioi_pos_of_pos_ne T hint_diff ?_ ?_
  · intro t ht
    rcases lt_trichotomy t T with hlt' | rfl | hgt'
    · have h1 : 0 < Real.exp (-(x₂ - x₁) * (t - T)) - 1 := sub_pos.mpr (Real.one_lt_exp_iff.mpr (by nlinarith))
      exact le_of_lt (mul_pos (mul_pos (W_pos ht) h1) (F_pos_of_lt hT ht hlt'))
    · simp
    · have h1 : Real.exp (-(x₂ - x₁) * (t - T)) - 1 < 0 := sub_neg.mpr (Real.exp_lt_one_iff.mpr (by nlinarith))
      have h2 : F T t < 0 := F_neg_of_gt hT hgt'
      have h3 : 0 < (Real.exp (-(x₂ - x₁) * (t - T)) - 1) * F T t := mul_pos_of_neg_of_neg h1 h2
      rw [mul_assoc]; exact le_of_lt (mul_pos (W_pos ht) h3)
  · intro t ht hne
    rcases lt_or_gt_of_ne hne with hlt' | hgt'
    · have h1 : 0 < Real.exp (-(x₂ - x₁) * (t - T)) - 1 := sub_pos.mpr (Real.one_lt_exp_iff.mpr (by nlinarith))
      exact mul_pos (mul_pos (W_pos ht) h1) (F_pos_of_lt hT ht hlt')
    · have h1 : Real.exp (-(x₂ - x₁) * (t - T)) - 1 < 0 := sub_neg.mpr (Real.exp_lt_one_iff.mpr (by nlinarith))
      have h2 : F T t < 0 := F_neg_of_gt hT hgt'
      rw [mul_assoc]; exact mul_pos (W_pos ht) (mul_pos_of_neg_of_neg h1 h2)

/-- Tilt monotonicity in `γ`: for `0 < γ₁ < γ₂`, if `0 ≤ J κ γ₁ x` then `0 < J κ γ₂ x`. -/
private lemma J_tilt_gamma_ineq {κ γ₁ γ₂ x : ℝ} (hκ : 0 < κ) (hγ₁ : 0 < γ₁) (hlt : γ₁ < γ₂) (hx : 0 < x) :
    J κ γ₁ x < (Real.log (1 + κ / x)) ^ (-(γ₂ - γ₁)) * J κ γ₂ x := by
  have hγ₂ : 0 < γ₂ := lt_trans hγ₁ hlt
  let t0 : ℝ := Real.log (1 + κ / x)
  have ht0_pos : 0 < t0 := Real.log_pos (by linarith [div_pos hκ hx])
  have hyt0 : κ * y t0 = x := by
    unfold y; dsimp only [t0]
    rw [Real.exp_log (by linarith [div_pos hκ hx])]
    have hsub : 1 + κ / x - 1 = κ / x := by ring
    rw [hsub, inv_div]
    field_simp [ne_of_gt hκ]
  have hi1 := integrableOn_W_mul_x_sub_ky hκ hγ₁ hx
  have hi2 := (integrableOn_W_mul_x_sub_ky hκ hγ₂ hx).const_mul (t0 ^ (-(γ₂ - γ₁)))
  suffices hpos : 0 < t0 ^ (-(γ₂ - γ₁)) * J κ γ₂ x - J κ γ₁ x by linarith
  rw [← integral_W_x_sub_ky_eq_J hκ hγ₁ hx, ← integral_W_x_sub_ky_eq_J hκ hγ₂ hx]
  have hrew : t0 ^ (-(γ₂ - γ₁)) * (∫ t in Ioi (0 : ℝ), W κ γ₂ x t * (x - κ * y t)) -
      ∫ t in Ioi (0 : ℝ), W κ γ₁ x t * (x - κ * y t) =
      ∫ t in Ioi (0 : ℝ), W κ γ₁ x t * ((t / t0) ^ (γ₂ - γ₁) - 1) * (x - κ * y t) := by
    rw [← MeasureTheory.integral_const_mul, ← MeasureTheory.integral_sub hi2 hi1]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    unfold W
    have hrpow : t0 ^ (-(γ₂ - γ₁)) * t ^ (γ₂ - 1) = t ^ (γ₁ - 1) * (t / t0) ^ (γ₂ - γ₁) := by
      rw [Real.div_rpow (le_of_lt ht) (le_of_lt ht0_pos), div_eq_mul_inv, ← Real.rpow_neg (le_of_lt ht0_pos)]
      have ht_add : t ^ (γ₁ - 1) * t ^ (γ₂ - γ₁) = t ^ (γ₂ - 1) := by
        rw [← Real.rpow_add ht]; congr 1; ring
      calc t0 ^ (-(γ₂ - γ₁)) * t ^ (γ₂ - 1)
          = t0 ^ (-(γ₂ - γ₁)) * (t ^ (γ₁ - 1) * t ^ (γ₂ - γ₁)) := by rw [ht_add]
        _ = t ^ (γ₁ - 1) * (t ^ (γ₂ - γ₁) * t0 ^ (-(γ₂ - γ₁))) := by ring
    calc t0 ^ (-(γ₂ - γ₁)) * (t ^ (γ₂ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t)) -
            t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t)
        = (t0 ^ (-(γ₂ - γ₁)) * t ^ (γ₂ - 1)) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) -
            t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) := by ring
      _ = (t ^ (γ₁ - 1) * (t / t0) ^ (γ₂ - γ₁)) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) -
            t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) := by rw [hrpow]
      _ = t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) *
            ((t / t0) ^ (γ₂ - γ₁) - 1) * (x - κ * y t) := by ring
  rw [hrew]
  have hint_diff : IntegrableOn (fun t => W κ γ₁ x t * ((t / t0) ^ (γ₂ - γ₁) - 1) * (x - κ * y t)) (Ioi 0) volume := by
    refine MeasureTheory.IntegrableOn.congr_fun (hi2.sub hi1) (fun t ht => ?_) measurableSet_Ioi
    dsimp only [Pi.sub_apply]
    unfold W
    have hrpow : t0 ^ (-(γ₂ - γ₁)) * t ^ (γ₂ - 1) = t ^ (γ₁ - 1) * (t / t0) ^ (γ₂ - γ₁) := by
      rw [Real.div_rpow (le_of_lt ht) (le_of_lt ht0_pos), div_eq_mul_inv, ← Real.rpow_neg (le_of_lt ht0_pos)]
      have ht_add : t ^ (γ₁ - 1) * t ^ (γ₂ - γ₁) = t ^ (γ₂ - 1) := by
        rw [← Real.rpow_add ht]; congr 1; ring
      calc t0 ^ (-(γ₂ - γ₁)) * t ^ (γ₂ - 1)
          = t0 ^ (-(γ₂ - γ₁)) * (t ^ (γ₁ - 1) * t ^ (γ₂ - γ₁)) := by rw [ht_add]
        _ = t ^ (γ₁ - 1) * (t ^ (γ₂ - γ₁) * t0 ^ (-(γ₂ - γ₁))) := by ring
    calc t0 ^ (-(γ₂ - γ₁)) * (t ^ (γ₂ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t)) -
            t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t)
        = (t0 ^ (-(γ₂ - γ₁)) * t ^ (γ₂ - 1)) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) -
            t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) := by ring
      _ = (t ^ (γ₁ - 1) * (t / t0) ^ (γ₂ - γ₁)) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) -
            t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (x - κ * y t) := by rw [hrpow]
      _ = t ^ (γ₁ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) *
            ((t / t0) ^ (γ₂ - γ₁) - 1) * (x - κ * y t) := by ring
  refine setIntegral_Ioi_pos_of_pos_ne t0 hint_diff ?_ ?_
  · intro t ht
    have ht' : 0 < t := ht
    rcases lt_trichotomy t t0 with hlt' | rfl | hgt'
    · have h1 : (t / t0) ^ (γ₂ - γ₁) - 1 < 0 := sub_neg.mpr (Real.rpow_lt_one (by positivity) ((div_lt_one ht0_pos).mpr hlt') (sub_pos.mpr hlt))
      have h2 : x - κ * y t < 0 := by rw [← hyt0]; nlinarith [y_strictAntiOn ht' ht0_pos hlt']
      rw [mul_assoc]; exact le_of_lt (mul_pos (W_pos ht') (mul_pos_of_neg_of_neg h1 h2))
    · rw [div_self (ne_of_gt ht0_pos), Real.one_rpow, sub_self, mul_zero, zero_mul]
    · have h1 : 0 < (t / t0) ^ (γ₂ - γ₁) - 1 := sub_pos.mpr (Real.one_lt_rpow ((one_lt_div ht0_pos).mpr hgt') (sub_pos.mpr hlt))
      have h2 : 0 < x - κ * y t := by rw [← hyt0]; nlinarith [y_strictAntiOn ht0_pos ht' hgt']
      exact le_of_lt (mul_pos (mul_pos (W_pos ht') h1) h2)
  · intro t ht hne
    have ht' : 0 < t := ht
    rcases lt_or_gt_of_ne hne with hlt' | hgt'
    · have h1 : (t / t0) ^ (γ₂ - γ₁) - 1 < 0 := sub_neg.mpr (Real.rpow_lt_one (by positivity) ((div_lt_one ht0_pos).mpr hlt') (sub_pos.mpr hlt))
      have h2 : x - κ * y t < 0 := by rw [← hyt0]; nlinarith [y_strictAntiOn ht' ht0_pos hlt']
      rw [mul_assoc]; exact mul_pos (W_pos ht') (mul_pos_of_neg_of_neg h1 h2)
    · have h1 : 0 < (t / t0) ^ (γ₂ - γ₁) - 1 := sub_pos.mpr (Real.one_lt_rpow ((one_lt_div ht0_pos).mpr hgt') (sub_pos.mpr hlt))
      have h2 : 0 < x - κ * y t := by rw [← hyt0]; nlinarith [y_strictAntiOn ht0_pos ht' hgt']
      exact mul_pos (mul_pos (W_pos ht') h1) h2

/-- Tilt monotonicity in `κ`: for `0 < κ₁ < κ₂` and `0 < γ < 1`, `(1 - exp (-T)) ^ (-(κ₂ - κ₁)) * J κ₂ γ x < J κ₁ γ x`. -/
private lemma J_tilt_kappa_ineq {κ₁ κ₂ T x : ℝ} (hκ₁ : 0 < κ₁) (hlt : κ₁ < κ₂) (hT : 0 < T) (hx : 0 < x) :
    (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * J κ₂ (1 - q T) x < J κ₁ (1 - q T) x := by
  have hκ₂ : 0 < κ₂ := lt_trans hκ₁ hlt
  have hγ_pos : 0 < 1 - q T := sub_pos.mpr (q_lt_one hT)
  have h1eT : 0 < 1 - Real.exp (-T) := (one_sub_exp_neg_le_min hT).1
  have hF_eq : ∀ t : ℝ, y t - (1 - (1 - q T)) / t = F T t := fun t => by unfold F; ring
  have hi1 := integrableOn_W_mul_F hκ₁ hγ_pos hx
  have hi2 := (integrableOn_W_mul_F hκ₂ hγ_pos hx).const_mul ((1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)))
  suffices hpos : 0 < J κ₁ (1 - q T) x - (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * J κ₂ (1 - q T) x by linarith
  have hrew : J κ₁ (1 - q T) x - (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * J κ₂ (1 - q T) x =
      ∫ t in Ioi (0 : ℝ),
        W κ₁ (1 - q T) x t * (1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁)) * F T t := by
    unfold J
    rw [← MeasureTheory.integral_const_mul, ← MeasureTheory.integral_sub hi1 hi2]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    rw [hF_eq t]
    unfold W
    have h1et : 0 < 1 - Real.exp (-t) := (one_sub_exp_neg_le_min ht).1
    have hrpow : (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (1 - Real.exp (-t)) ^ (κ₂ + 1) =
        (1 - Real.exp (-t)) ^ (κ₁ + 1) * ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁) := by
      rw [Real.div_rpow (le_of_lt h1et) (le_of_lt h1eT), div_eq_mul_inv, ← Real.rpow_neg (le_of_lt h1eT)]
      have hadd : (1 - Real.exp (-t)) ^ (κ₁ + 1) * (1 - Real.exp (-t)) ^ (κ₂ - κ₁) = (1 - Real.exp (-t)) ^ (κ₂ + 1) := by
        rw [← Real.rpow_add h1et]; congr 1; ring
      calc (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (1 - Real.exp (-t)) ^ (κ₂ + 1)
          = (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * ((1 - Real.exp (-t)) ^ (κ₁ + 1) * (1 - Real.exp (-t)) ^ (κ₂ - κ₁)) := by rw [hadd]
        _ = (1 - Real.exp (-t)) ^ (κ₁ + 1) * ((1 - Real.exp (-t)) ^ (κ₂ - κ₁) * (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁))) := by ring
    calc t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) * F T t -
            (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₂ + 1) * F T t)
        = t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x * t) * ((1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (1 - Real.exp (-t)) ^ (κ₂ + 1)) * F T t := by ring
      _ = t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ (κ₁ + 1) * ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁)) * F T t := by rw [hrpow]
      _ = t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) *
            (1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁)) * F T t := by ring
  rw [hrew]
  have hint_diff : IntegrableOn (fun t => W κ₁ (1 - q T) x t * (1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁)) * F T t) (Ioi 0) volume := by
    refine (hi1.sub hi2).congr_fun (fun t ht => ?_) measurableSet_Ioi
    dsimp only [Pi.sub_apply]
    rw [hF_eq t]
    unfold W
    have h1et : 0 < 1 - Real.exp (-t) := (one_sub_exp_neg_le_min ht).1
    have hrpow : (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (1 - Real.exp (-t)) ^ (κ₂ + 1) =
        (1 - Real.exp (-t)) ^ (κ₁ + 1) * ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁) := by
      rw [Real.div_rpow (le_of_lt h1et) (le_of_lt h1eT), div_eq_mul_inv, ← Real.rpow_neg (le_of_lt h1eT)]
      have hadd : (1 - Real.exp (-t)) ^ (κ₁ + 1) * (1 - Real.exp (-t)) ^ (κ₂ - κ₁) = (1 - Real.exp (-t)) ^ (κ₂ + 1) := by
        rw [← Real.rpow_add h1et]; congr 1; ring
      calc (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (1 - Real.exp (-t)) ^ (κ₂ + 1)
          = (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * ((1 - Real.exp (-t)) ^ (κ₁ + 1) * (1 - Real.exp (-t)) ^ (κ₂ - κ₁)) := by rw [hadd]
        _ = (1 - Real.exp (-t)) ^ (κ₁ + 1) * ((1 - Real.exp (-t)) ^ (κ₂ - κ₁) * (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁))) := by ring
    calc t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) * F T t -
            (1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₂ + 1) * F T t)
        = t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x * t) * ((1 - Real.exp (-T)) ^ (-(κ₂ - κ₁)) * (1 - Real.exp (-t)) ^ (κ₂ + 1)) * F T t := by ring
      _ = t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) * F T t -
            t ^ (1 - q T - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ (κ₁ + 1) * ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁)) * F T t := by rw [hrpow]
      _ = t ^ (1 - q T - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ₁ + 1) *
            (1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁)) * F T t := by ring
  refine setIntegral_Ioi_pos_of_pos_ne T hint_diff ?_ ?_
  · intro t ht
    have h1et : 0 < 1 - Real.exp (-t) := (one_sub_exp_neg_le_min ht).1
    rcases lt_trichotomy t T with hlt' | rfl | hgt'
    · have hratio : (1 - Real.exp (-t)) / (1 - Real.exp (-T)) < 1 :=
        (div_lt_one h1eT).mpr (by linarith [Real.exp_lt_exp.mpr (show -T < -t by linarith)])
      have h1 : 0 < 1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁) :=
        sub_pos.mpr (Real.rpow_lt_one (by positivity) hratio (sub_pos.mpr hlt))
      exact le_of_lt (mul_pos (mul_pos (W_pos ht) h1) (F_pos_of_lt hT ht hlt'))
    · rw [div_self (ne_of_gt h1eT), Real.one_rpow, sub_self, mul_zero, zero_mul]
    · have hratio : 1 < (1 - Real.exp (-t)) / (1 - Real.exp (-T)) :=
        (one_lt_div h1eT).mpr (by linarith [Real.exp_lt_exp.mpr (show -t < -T by linarith)])
      have h1 : 1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁) < 0 :=
        sub_neg.mpr (Real.one_lt_rpow hratio (sub_pos.mpr hlt))
      rw [mul_assoc]; exact le_of_lt (mul_pos (W_pos ht) (mul_pos_of_neg_of_neg h1 (F_neg_of_gt hT hgt')))
  · intro t ht hne
    have h1et : 0 < 1 - Real.exp (-t) := (one_sub_exp_neg_le_min ht).1
    rcases lt_or_gt_of_ne hne with hlt' | hgt'
    · have hratio : (1 - Real.exp (-t)) / (1 - Real.exp (-T)) < 1 :=
        (div_lt_one h1eT).mpr (by linarith [Real.exp_lt_exp.mpr (show -T < -t by linarith)])
      have h1 : 0 < 1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁) :=
        sub_pos.mpr (Real.rpow_lt_one (by positivity) hratio (sub_pos.mpr hlt))
      exact mul_pos (mul_pos (W_pos ht) h1) (F_pos_of_lt hT ht hlt')
    · have hratio : 1 < (1 - Real.exp (-t)) / (1 - Real.exp (-T)) :=
        (one_lt_div h1eT).mpr (by linarith [Real.exp_lt_exp.mpr (show -t < -T by linarith)])
      have h1 : 1 - ((1 - Real.exp (-t)) / (1 - Real.exp (-T))) ^ (κ₂ - κ₁) < 0 :=
        sub_neg.mpr (Real.one_lt_rpow hratio (sub_pos.mpr hlt))
      rw [mul_assoc]; exact mul_pos (W_pos ht) (mul_pos_of_neg_of_neg h1 (F_neg_of_gt hT hgt'))

/-- Strict upper location bound: `J κ (1 - q T) (κ * y T) > 0` for all real `κ > 0` and `T > 0`. -/
theorem J_pos_at_kyT {κ T : ℝ} (hκ : 0 < κ) (hT : 0 < T) :
    0 < J κ (1 - q T) (κ * y T) := by
  have hγ_pos : 0 < 1 - q T := sub_pos.mpr (q_lt_one hT)
  have hx_pos : 0 < κ * y T := mul_pos hκ (y_pos hT)
  have hRT_pos : 0 < R T T := R_pos hT
  have hfac_pos : 0 < 1 + R T T / κ := by positivity
  suffices hprod : 0 < (1 + R T T / κ) * J κ (1 - q T) (κ * y T) by
    exact pos_of_mul_pos_right hprod (le_of_lt hfac_pos)
  have hI1 : J κ (1 - q T) (κ * y T) =
      ∫ t in Ioi (0 : ℝ), W κ (1 - q T) (κ * y T) t * (y t - q T / t) := by
    unfold J; refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t _ => by ring)
  have hI2 : J κ (1 - q T) (κ * y T) =
      ∫ t in Ioi (0 : ℝ), W κ (1 - q T) (κ * y T) t * (κ * y T - κ * y t) :=
    (integral_W_x_sub_ky_eq_J hκ hγ_pos hx_pos).symm
  have hi1 := integrableOn_W_mul_F hκ hγ_pos hx_pos
  have hi2 := (integrableOn_W_mul_x_sub_ky hκ hγ_pos hx_pos).const_mul (R T T / κ)
  have hcomb : (1 + R T T / κ) * J κ (1 - q T) (κ * y T) =
      ∫ t in Ioi (0 : ℝ), W κ (1 - q T) (κ * y T) t * (R T t - R T T) * (y t - y T) := by
    have hsplit : (1 + R T T / κ) * J κ (1 - q T) (κ * y T) =
        J κ (1 - q T) (κ * y T) + (R T T / κ) * J κ (1 - q T) (κ * y T) := by ring
    rw [hsplit]
    conv_lhs => rhs; rw [hI2]
    unfold J
    rw [← MeasureTheory.integral_const_mul, ← MeasureTheory.integral_add hi1 hi2]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    have hF_eq : y t - (1 - (1 - q T)) / t = F T t := by unfold F; ring
    rw [hF_eq]
    by_cases hne : t = T
    · subst hne; unfold F q; field_simp [ne_of_gt hT]; ring
    · rw [← R_mul_y_sub_eq_F hT ht hne]
      have hκ_ne : κ ≠ 0 := ne_of_gt hκ
      field_simp [hκ_ne]; ring
  rw [hcomb]
  have hint_comb : IntegrableOn (fun t => W κ (1 - q T) (κ * y T) t * (R T t - R T T) * (y t - y T)) (Ioi 0) volume := by
    refine (hi1.add hi2).congr_fun (fun t ht => ?_) measurableSet_Ioi
    dsimp only [Pi.add_apply]
    have hF_eq : y t - (1 - (1 - q T)) / t = F T t := by unfold F; ring
    rw [hF_eq]
    by_cases hne : t = T
    · subst hne; unfold F q; field_simp [ne_of_gt hT]; ring
    · rw [← R_mul_y_sub_eq_F hT ht hne]
      have hκ_ne : κ ≠ 0 := ne_of_gt hκ
      field_simp [hκ_ne]; ring
  refine setIntegral_Ioi_pos_of_pos_ne T hint_comb ?_ ?_
  · intro t ht
    rcases lt_trichotomy t T with hlt' | rfl | hgt'
    · exact le_of_lt (mul_pos (mul_pos (W_pos ht) (sub_pos.mpr (R_strictAnti hT hlt')))
        (sub_pos.mpr (y_strictAntiOn ht hT hlt')))
    · simp
    · rw [mul_assoc]
      exact le_of_lt (mul_pos (W_pos ht)
        (mul_pos_of_neg_of_neg (sub_neg.mpr (R_strictAnti hT hgt')) (sub_neg.mpr (y_strictAntiOn hT ht hgt'))))
  · intro t ht hne
    rcases lt_or_gt_of_ne hne with hlt' | hgt'
    · exact mul_pos (mul_pos (W_pos ht) (sub_pos.mpr (R_strictAnti hT hlt')))
        (sub_pos.mpr (y_strictAntiOn ht hT hlt'))
    · rw [mul_assoc]
      exact mul_pos (W_pos ht)
        (mul_pos_of_neg_of_neg (sub_neg.mpr (R_strictAnti hT hgt')) (sub_neg.mpr (y_strictAntiOn hT ht hgt')))

/-- For every `κ > 0` and `γ ∈ (0, 1)`, `J κ γ x < 0` for sufficiently small `x > 0`. -/
private lemma J_neg_small_x {κ γ : ℝ} (hκ : 0 < κ) (hγ0 : 0 < γ) (hγ1 : γ < 1) :
    ∃ x > 0, J κ γ x < 0 := by
  -- Lower bound the negative part on Ioo 0 1 uniformly for x ∈ (0, 1].
  let C0 : ℝ := ∫ t in Ioo (0 : ℝ) 1, W κ γ 1 t * y t
  have hW_int1 : IntegrableOn (fun t => W κ γ 1 t * y t) (Ioo 0 1) volume :=
    (integrableOn_W_mul_y hκ hγ0 (by norm_num : (0 : ℝ) < 1)).mono_set (fun t ht => ht.1)
  have hC0_pos : 0 < C0 := setIntegral_Ioo_pos_of_pos (by norm_num) hW_int1
    (fun t ht => mul_pos (W_pos ht.1) (y_pos ht.1))
  have hG_pos : 0 < Real.Gamma γ := Real.Gamma_pos_of_pos hγ0
  have h1γ_pos : 0 < 1 - γ := sub_pos.mpr hγ1
  -- Pick x ∈ (0, 1] with Gamma γ * x ^ (1 - γ) < κ * C0.
  let c_target : ℝ := min 1 ((κ * C0 / (2 * Real.Gamma γ)) ^ ((1 - γ)⁻¹))
  have hc_pos : 0 < c_target := lt_min (by norm_num) (Real.rpow_pos_of_pos (by positivity) _)
  have hc_le1 : c_target ≤ 1 := min_le_left _ _
  have hc_pow : c_target ^ (1 - γ) ≤ κ * C0 / (2 * Real.Gamma γ) := by
    calc c_target ^ (1 - γ)
        ≤ ((κ * C0 / (2 * Real.Gamma γ)) ^ ((1 - γ)⁻¹)) ^ (1 - γ) :=
          Real.rpow_le_rpow (le_of_lt hc_pos) (min_le_right _ _) (le_of_lt h1γ_pos)
      _ = (κ * C0 / (2 * Real.Gamma γ)) ^ ((1 - γ)⁻¹ * (1 - γ)) := by
          rw [← Real.rpow_mul (by positivity)]
      _ = κ * C0 / (2 * Real.Gamma γ) := by
          rw [inv_mul_cancel₀ (ne_of_gt h1γ_pos), Real.rpow_one]
  refine ⟨c_target, hc_pos, ?_⟩
  rw [← integral_W_x_sub_ky_eq_J hκ hγ0 hc_pos]
  have hi_x : IntegrableOn (fun t => c_target * W κ γ c_target t) (Ioi 0) volume :=
    (integrableOn_W hκ hγ0 hc_pos).const_mul c_target
  have hi_y : IntegrableOn (fun t => κ * (W κ γ c_target t * y t)) (Ioi 0) volume :=
    (integrableOn_W_mul_y hκ hγ0 hc_pos).const_mul κ
  have hsplit : ∫ t in Ioi (0 : ℝ), W κ γ c_target t * (c_target - κ * y t) =
      (∫ t in Ioi (0 : ℝ), c_target * W κ γ c_target t) -
      (∫ t in Ioi (0 : ℝ), κ * (W κ γ c_target t * y t)) := by
    rw [← MeasureTheory.integral_sub hi_x hi_y]
    exact MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t _ => by ring)
  rw [hsplit]
  -- Upper bound positive term by Gamma γ * c_target ^ (1 - γ).
  have hpos_ub : ∫ t in Ioi (0 : ℝ), c_target * W κ γ c_target t ≤ Real.Gamma γ * c_target ^ (1 - γ) := by
    have hdom := (gamma_laplace_integrable hγ0 hc_pos).const_mul c_target
    have hle : ∫ t in Ioi (0 : ℝ), c_target * W κ γ c_target t ≤
        ∫ t in Ioi (0 : ℝ), c_target * (t ^ (γ - 1) * Real.exp (-c_target * t)) := by
      refine MeasureTheory.setIntegral_mono_on hi_x hdom measurableSet_Ioi (fun t ht => ?_)
      apply mul_le_mul_of_nonneg_left _ (le_of_lt hc_pos)
      unfold W
      have hle1 : (1 - Real.exp (-t)) ^ (κ + 1) ≤ 1 :=
        Real.rpow_le_one (le_of_lt (one_sub_exp_neg_le_min ht).1) (one_sub_exp_neg_le_min ht).2.1 (by linarith)
      exact mul_le_of_le_one_right (le_of_lt (mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _))) hle1
    conv_rhs at hle => rw [MeasureTheory.integral_const_mul, gamma_laplace_eq hγ0 hc_pos]
    have hpow : c_target * (Real.Gamma γ * c_target ^ (-γ)) = Real.Gamma γ * c_target ^ (1 - γ) := by
      have hc1 : c_target * c_target ^ (-γ) = c_target ^ (1 - γ) := by
        conv_lhs => lhs; rw [← Real.rpow_one c_target]
        rw [← Real.rpow_add hc_pos, ← sub_eq_add_neg]
      calc c_target * (Real.Gamma γ * c_target ^ (-γ))
          = Real.Gamma γ * (c_target * c_target ^ (-γ)) := by ring
        _ = Real.Gamma γ * c_target ^ (1 - γ) := by rw [hc1]
    linarith
  -- Lower bound negative term by κ * C0.
  have hneg_lb : κ * C0 ≤ ∫ t in Ioi (0 : ℝ), κ * (W κ γ c_target t * y t) := by
    rw [MeasureTheory.integral_const_mul]
    apply mul_le_mul_of_nonneg_left _ (le_of_lt hκ)
    have hsub_le : ∫ t in Ioo (0 : ℝ) 1, W κ γ 1 t * y t ≤ ∫ t in Ioo (0 : ℝ) 1, W κ γ c_target t * y t := by
      refine MeasureTheory.setIntegral_mono_on hW_int1
        ((integrableOn_W_mul_y hκ hγ0 hc_pos).mono_set (fun t ht => ht.1)) measurableSet_Ioo (fun t ht => ?_)
      apply mul_le_mul_of_nonneg_right _ (le_of_lt (y_pos ht.1))
      unfold W
      have hexp_le : Real.exp (-1 * t) ≤ Real.exp (-c_target * t) :=
        Real.exp_le_exp.mpr (by nlinarith [ht.1])
      have h1 : t ^ (γ - 1) * Real.exp (-1 * t) ≤ t ^ (γ - 1) * Real.exp (-c_target * t) :=
        mul_le_mul_of_nonneg_left hexp_le (le_of_lt (Real.rpow_pos_of_pos ht.1 _))
      exact mul_le_mul_of_nonneg_right h1 (le_of_lt (Real.rpow_pos_of_pos (one_sub_exp_neg_le_min ht.1).1 _))
    have hmono_set : ∫ t in Ioo (0 : ℝ) 1, W κ γ c_target t * y t ≤
        ∫ t in Ioi (0 : ℝ), W κ γ c_target t * y t :=
      MeasureTheory.setIntegral_mono_set (integrableOn_W_mul_y hκ hγ0 hc_pos)
        (ae_restrict_of_forall_mem measurableSet_Ioi (fun t ht => le_of_lt (mul_pos (W_pos ht) (y_pos ht))))
        (Eventually.of_forall (fun t ht => ht.1))
    exact le_trans hsub_le hmono_set
  have hstrict : Real.Gamma γ * c_target ^ (1 - γ) < κ * C0 := by
    have h1 : Real.Gamma γ * c_target ^ (1 - γ) ≤ Real.Gamma γ * (κ * C0 / (2 * Real.Gamma γ)) :=
      mul_le_mul_of_nonneg_left hc_pow (le_of_lt hG_pos)
    have h2 : Real.Gamma γ * (κ * C0 / (2 * Real.Gamma γ)) = κ * C0 / 2 := by
      field_simp [ne_of_gt hG_pos]
    have h3 : 0 < κ * C0 := mul_pos hκ hC0_pos
    linarith
  linarith

private lemma J_continuousOn_x {κ γ : ℝ} (hκ : 0 < κ) (hγ : 0 < γ) :
    ContinuousOn (fun x => J κ γ x) (Ioi 0) := by
  intro x0 hx0
  have hx0' : 0 < x0 := hx0
  have ha : 0 < x0 / 2 := by linarith
  have hcont_Ici : ContinuousOn (fun x => J κ γ x) (Ici (x0 / 2)) := by
    unfold J
    refine MeasureTheory.continuousOn_of_dominated
      (bound := fun t => (1 + |1 - γ|) * (t ^ (γ - 1) * Real.exp (-(x0 / 2) * t))) ?_ ?_ ?_ ?_
    · intro x hx
      exact (integrableOn_W_mul_F hκ hγ (lt_of_lt_of_le ha hx)).aestronglyMeasurable
    · intro x hx
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      have h1e := one_sub_exp_neg_le_min ht
      have hrpow_split : (1 - Real.exp (-t)) ^ (κ + 1) = (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) := by
        rw [Real.rpow_add h1e.1, Real.rpow_one]
      have hκ_le1 : (1 - Real.exp (-t)) ^ κ ≤ 1 := Real.rpow_le_one (le_of_lt h1e.1) h1e.2.1 (le_of_lt hκ)
      have hexp_le : Real.exp (-x * t) ≤ Real.exp (-(x0 / 2) * t) :=
        Real.exp_le_exp.mpr (by nlinarith [ht, mem_Ici.mp hx])
      rw [Real.norm_eq_abs, abs_mul, abs_of_pos (W_pos ht)]
      have htri : |y t - (1 - γ) / t| ≤ y t + |1 - γ| / t := by
        calc |y t - (1 - γ) / t| ≤ |y t| + |(1 - γ) / t| := abs_sub _ _
          _ = y t + |1 - γ| / t := by rw [abs_of_pos (y_pos ht), abs_div, abs_of_pos (a := t) ht]
      have h1 : W κ γ x t * y t ≤ t ^ (γ - 1) * Real.exp (-(x0 / 2) * t) := by
        unfold W; rw [hrpow_split]
        have hprod : (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) * y t ≤ 1 := by
          rw [mul_assoc, one_sub_exp_neg_mul_y ht]
          have : Real.exp (-t) ≤ 1 := le_of_lt (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
          nlinarith [Real.rpow_pos_of_pos h1e.1 κ, Real.exp_pos (-t)]
        have hbase : t ^ (γ - 1) * Real.exp (-x * t) ≤ t ^ (γ - 1) * Real.exp (-(x0 / 2) * t) :=
          mul_le_mul_of_nonneg_left hexp_le (le_of_lt (Real.rpow_pos_of_pos ht _))
        have hbp : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
        calc t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) * y t
            = (t ^ (γ - 1) * Real.exp (-x * t)) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) * y t) := by ring
          _ ≤ (t ^ (γ - 1) * Real.exp (-x * t)) * 1 := mul_le_mul_of_nonneg_left hprod (le_of_lt hbp)
          _ ≤ t ^ (γ - 1) * Real.exp (-(x0 / 2) * t) := by linarith
      have h2 : W κ γ x t * (|1 - γ| / t) ≤ |1 - γ| * (t ^ (γ - 1) * Real.exp (-(x0 / 2) * t)) := by
        unfold W; rw [hrpow_split]
        have hprod : (1 - Real.exp (-t)) ^ κ * ((1 - Real.exp (-t)) / t) ≤ 1 := by
          have hb : (1 - Real.exp (-t)) / t ≤ 1 := (div_le_one ht).mpr h1e.2.2
          have hbp : 0 < (1 - Real.exp (-t)) / t := div_pos h1e.1 ht
          nlinarith [Real.rpow_pos_of_pos h1e.1 κ]
        have hbase : t ^ (γ - 1) * Real.exp (-x * t) ≤ t ^ (γ - 1) * Real.exp (-(x0 / 2) * t) :=
          mul_le_mul_of_nonneg_left hexp_le (le_of_lt (Real.rpow_pos_of_pos ht _))
        have hbp : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
        have hstep : t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * ((1 - Real.exp (-t)) / t)) ≤
            t ^ (γ - 1) * Real.exp (-(x0 / 2) * t) := by
          calc t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * ((1 - Real.exp (-t)) / t))
              ≤ t ^ (γ - 1) * Real.exp (-x * t) * 1 := mul_le_mul_of_nonneg_left hprod (le_of_lt hbp)
            _ ≤ t ^ (γ - 1) * Real.exp (-(x0 / 2) * t) := by linarith
        have := mul_le_mul_of_nonneg_left hstep (abs_nonneg (1 - γ))
        linarith [show t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) * (|1 - γ| / t) =
            |1 - γ| * (t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * ((1 - Real.exp (-t)) / t))) by ring]
      have hmul : W κ γ x t * |y t - (1 - γ) / t| ≤ W κ γ x t * (y t + |1 - γ| / t) :=
        mul_le_mul_of_nonneg_left htri (le_of_lt (W_pos ht))
      linarith
    · exact (gamma_laplace_integrable hγ ha).const_mul (1 + |1 - γ|)
    · filter_upwards [ae_restrict_mem measurableSet_Ioi] with t _
      unfold W; fun_prop
  exact (hcont_Ici.continuousAt (Ici_mem_nhds (by linarith : x0 / 2 < x0))).continuousWithinAt

private lemma J_continuousOn_gamma {κ x : ℝ} (hκ : 0 < κ) (hx : 0 < x) :
    ContinuousOn (fun γ => J κ γ x) (Ioi 0) := by
  intro γ0 hγ0
  have hγ0' : 0 < γ0 := hγ0
  let a : ℝ := γ0 / 2
  let b : ℝ := γ0 + 1
  have ha : 0 < a := by dsimp only [a]; linarith
  have hb : 0 < b := by dsimp only [b]; linarith
  have hcont_Icc : ContinuousOn (fun γ => J κ γ x) (Icc a b) := by
    have hrew : ∀ γ ∈ Icc a b, J κ γ x = ∫ t in Ioi (0 : ℝ), W κ γ x t * (x - κ * y t) :=
      fun γ hγ => (integral_W_x_sub_ky_eq_J hκ (lt_of_lt_of_le ha hγ.1) hx).symm
    refine ContinuousOn.congr ?_ hrew
    refine MeasureTheory.continuousOn_of_dominated
      (bound := fun t => (x + κ) * (t ^ (a - 1) * Real.exp (-x * t) + t ^ (b - 1) * Real.exp (-x * t))) ?_ ?_ ?_ ?_
    · intro γ hγ
      exact (integrableOn_W_mul_x_sub_ky hκ (lt_of_lt_of_le ha hγ.1) hx).aestronglyMeasurable
    · intro γ hγ
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      have h1e := one_sub_exp_neg_le_min ht
      have hrpow_t : t ^ (γ - 1) ≤ t ^ (a - 1) + t ^ (b - 1) := by
        by_cases ht1 : t ≤ 1
        · have := Real.rpow_le_rpow_of_exponent_ge ht ht1 (by linarith [hγ.1] : a - 1 ≤ γ - 1)
          linarith [Real.rpow_pos_of_pos ht (b - 1)]
        · push Not at ht1
          have := Real.rpow_le_rpow_of_exponent_le (le_of_lt ht1) (by linarith [hγ.2] : γ - 1 ≤ b - 1)
          linarith [Real.rpow_pos_of_pos ht (a - 1)]
      rw [Real.norm_eq_abs, abs_mul, abs_of_pos (W_pos ht)]
      have htri : |x - κ * y t| ≤ x + κ * y t := by
        calc |x - κ * y t| ≤ |x| + |κ * y t| := abs_sub _ _
          _ = x + κ * y t := by rw [abs_of_pos hx, abs_of_pos (mul_pos hκ (y_pos ht))]
      have hbase_le : t ^ (γ - 1) * Real.exp (-x * t) ≤
          t ^ (a - 1) * Real.exp (-x * t) + t ^ (b - 1) * Real.exp (-x * t) := by
        have := mul_le_mul_of_nonneg_right hrpow_t (le_of_lt (Real.exp_pos (-x * t)))
        linarith
      have hW_le : W κ γ x t ≤ t ^ (a - 1) * Real.exp (-x * t) + t ^ (b - 1) * Real.exp (-x * t) := by
        unfold W
        have hle1 : (1 - Real.exp (-t)) ^ (κ + 1) ≤ 1 :=
          Real.rpow_le_one (le_of_lt h1e.1) h1e.2.1 (by linarith)
        have hbp : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
        have h1 : t ^ (γ - 1) * Real.exp (-x * t) * (1 - Real.exp (-t)) ^ (κ + 1) ≤
            t ^ (γ - 1) * Real.exp (-x * t) :=
          mul_le_of_le_one_right (le_of_lt hbp) hle1
        linarith
      have hWy_le : W κ γ x t * y t ≤ t ^ (a - 1) * Real.exp (-x * t) + t ^ (b - 1) * Real.exp (-x * t) := by
        unfold W
        have hrpow_split : (1 - Real.exp (-t)) ^ (κ + 1) = (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) := by
          rw [Real.rpow_add h1e.1, Real.rpow_one]
        rw [hrpow_split]
        have hprod : (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) * y t ≤ 1 := by
          rw [mul_assoc, one_sub_exp_neg_mul_y ht]
          have : (1 - Real.exp (-t)) ^ κ ≤ 1 := Real.rpow_le_one (le_of_lt h1e.1) h1e.2.1 (le_of_lt hκ)
          have : Real.exp (-t) ≤ 1 := le_of_lt (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
          nlinarith [Real.rpow_pos_of_pos h1e.1 κ, Real.exp_pos (-t)]
        have hbp : 0 < t ^ (γ - 1) * Real.exp (-x * t) := mul_pos (Real.rpow_pos_of_pos ht _) (Real.exp_pos _)
        have h1 : t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) * y t ≤
            t ^ (γ - 1) * Real.exp (-x * t) := by
          calc t ^ (γ - 1) * Real.exp (-x * t) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) * y t
              = (t ^ (γ - 1) * Real.exp (-x * t)) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) * y t) := by ring
            _ ≤ (t ^ (γ - 1) * Real.exp (-x * t)) * 1 := mul_le_mul_of_nonneg_left hprod (le_of_lt hbp)
            _ = t ^ (γ - 1) * Real.exp (-x * t) := mul_one _
        linarith
      have hmul : W κ γ x t * |x - κ * y t| ≤ W κ γ x t * (x + κ * y t) :=
        mul_le_mul_of_nonneg_left htri (le_of_lt (W_pos ht))
      nlinarith
    · exact ((gamma_laplace_integrable ha hx).add (gamma_laplace_integrable hb hx)).const_mul (x + κ)
    · filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      unfold W
      have h1 : ContinuousOn (fun γ : ℝ => t ^ (γ - 1)) (Icc a b) := fun γ _ => by
        have hsub : ContinuousAt (fun s : ℝ => s - 1) γ := continuousAt_id.sub continuousAt_const
        have hrp : ContinuousAt (fun u : ℝ => t ^ u) (γ - 1) := Real.continuousAt_const_rpow (ne_of_gt ht)
        exact (ContinuousAt.comp (g := fun u : ℝ => t ^ u) (f := fun s : ℝ => s - 1) hrp hsub).continuousWithinAt
      exact ((h1.mul continuousOn_const).mul continuousOn_const).mul continuousOn_const
  exact (hcont_Icc.continuousAt (Icc_mem_nhds (by dsimp only [a]; linarith) (by dsimp only [b]; linarith))).continuousWithinAt


/-! ## Section 4C: Level-set pairing, Sharp `1/6` All-Order Location Theorem, and Dual Exponent Theorem -/

noncomputable def Q_c (c T t : ℝ) : ℝ :=
  t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) * R T t

private lemma Q_c_sixth (T t : ℝ) : Q_c (1 / 6) T t = Q T t := by
  unfold Q_c Q
  have : (1 / 6 : ℝ) * t = t / 6 := by ring
  rw [this]

private lemma Q_c_pos {c T t : ℝ} (hT : 0 < T) (ht : 0 < t) : 0 < Q_c c T t := by
  unfold Q_c
  have h1 : 0 < t ^ (-q T) := Real.rpow_pos_of_pos ht _
  have h2 : 0 < 1 - Real.exp (-t) := (one_sub_exp_neg_le_min ht).1
  have h3 : 0 < R T t := R_pos hT
  positivity

private lemma hasDerivAt_A {T t : ℝ} (ht : 0 < t) :
    HasDerivAt (A T) (A T t * (y t - y T)) t := by
  have heq : A T =ᶠ[𝓝 t] (fun x => Real.exp (Real.log (A T x))) := by
    filter_upwards [isOpen_Ioi.mem_nhds ht] with x hx
    exact (Real.exp_log (A_pos hx)).symm
  refine HasDerivAt.congr_of_eventuallyEq ?_ heq
  have hd := (hasDerivAt_log_A (T := T) ht).exp
  rw [Real.exp_log (A_pos ht)] at hd
  exact hd_eq hd (by ring)

private lemma A_continuous (T : ℝ) : Continuous (A T) := by
  unfold A; fun_prop

private lemma A_zero (T : ℝ) : A T 0 = 0 := by
  unfold A; simp

private lemma A_strictMonoOn_Ioc {T : ℝ} (hT : 0 < T) : StrictMonoOn (A T) (Ioc 0 T) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioc 0 T) (A_continuous T).continuousOn (fun t ht => ?_)
  rw [interior_Ioc] at ht
  rw [(hasDerivAt_A ht.1).deriv]
  exact mul_pos (A_pos ht.1) (sub_pos.mpr (y_strictAntiOn ht.1 hT ht.2))

private lemma A_strictAntiOn_Ici {T : ℝ} (hT : 0 < T) : StrictAntiOn (A T) (Ici T) := by
  refine strictAntiOn_of_deriv_neg (convex_Ici T) (A_continuous T).continuousOn (fun t ht => ?_)
  rw [interior_Ici] at ht
  have ht0 : 0 < t := lt_trans hT ht
  rw [(hasDerivAt_A ht0).deriv]
  exact mul_neg_of_pos_of_neg (A_pos ht0) (sub_neg.mpr (y_strictAntiOn hT ht0 ht))

private lemma A_tendsto_atTop {T : ℝ} (hT : 0 < T) : Tendsto (A T) atTop (𝓝 0) := by
  have h1 : Tendsto (fun t : ℝ => Real.exp (-(y T * t))) atTop (𝓝 0) :=
    Real.tendsto_exp_neg_atTop_nhds_zero.comp (Tendsto.const_mul_atTop (y_pos hT) tendsto_id)
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds h1 ?_ ?_
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    exact le_of_lt (A_pos ht)
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    unfold A
    rw [show -y T * t = -(y T * t) by ring]
    exact mul_le_of_le_one_right (le_of_lt (Real.exp_pos _)) (one_sub_exp_neg_le_min ht).2.1

private lemma A_image_Ioo {T : ℝ} (hT : 0 < T) : A T '' Ioo 0 T = Ioo 0 (A T T) := by
  ext u
  constructor
  · rintro ⟨t, ht, rfl⟩
    exact ⟨A_pos ht.1, A_strictMonoOn_Ioc hT ⟨ht.1, le_of_lt ht.2⟩ ⟨hT, le_rfl⟩ ht.2⟩
  · intro hu
    have hsub := intermediate_value_Ioo (le_of_lt hT) (A_continuous T).continuousOn
    rw [A_zero] at hsub
    exact hsub hu

private lemma A_image_Ioi {T : ℝ} (hT : 0 < T) : A T '' Ioi T = Ioo 0 (A T T) := by
  ext u
  constructor
  · rintro ⟨t, ht, rfl⟩
    have ht' : T < t := ht
    exact ⟨A_pos (lt_trans hT ht'), A_strictAntiOn_Ici hT self_mem_Ici (mem_Ici.mpr (le_of_lt ht')) ht'⟩
  · intro hu
    have hlt : ∀ᶠ t in atTop, A T t < u := (A_tendsto_atTop hT).eventually (Iio_mem_nhds hu.1)
    obtain ⟨B0, hB0⟩ := eventually_atTop.mp hlt
    let B : ℝ := max (T + 1) B0
    have hTB : T ≤ B := le_trans (by linarith) (le_max_left _ _)
    have hAB : A T B < u := hB0 B (le_max_right _ _)
    have hsub := intermediate_value_Ioo' hTB (A_continuous T).continuousOn
    obtain ⟨t, ht, hAt⟩ := hsub ⟨hAB, hu.2⟩
    exact ⟨t, ht.1, hAt⟩

private noncomputable def gMinus (T u : ℝ) : ℝ :=
  letI := Classical.propDecidable
  if h : ∃ t ∈ Ioo 0 T, A T t = u then Classical.choose h else 0

private noncomputable def gPlus (T u : ℝ) : ℝ :=
  letI := Classical.propDecidable
  if h : ∃ t ∈ Ioi T, A T t = u then Classical.choose h else 0

private lemma gMinus_spec {T u : ℝ} (hT : 0 < T) (hu : u ∈ Ioo 0 (A T T)) :
    gMinus T u ∈ Ioo 0 T ∧ A T (gMinus T u) = u := by
  have hex : ∃ t ∈ Ioo 0 T, A T t = u := by
    have : u ∈ A T '' Ioo 0 T := by rwa [A_image_Ioo hT]
    simpa [Set.mem_image] using this
  unfold gMinus
  rw [dif_pos hex]
  exact Classical.choose_spec hex

private lemma gPlus_spec {T u : ℝ} (hT : 0 < T) (hu : u ∈ Ioo 0 (A T T)) :
    gPlus T u ∈ Ioi T ∧ A T (gPlus T u) = u := by
  have hex : ∃ t ∈ Ioi T, A T t = u := by
    have : u ∈ A T '' Ioi T := by rwa [A_image_Ioi hT]
    simpa [Set.mem_image] using this
  unfold gPlus
  rw [dif_pos hex]
  exact Classical.choose_spec hex

private lemma gMinus_A {T t : ℝ} (hT : 0 < T) (ht : t ∈ Ioo 0 T) :
    gMinus T (A T t) = t := by
  have hu : A T t ∈ Ioo 0 (A T T) := by
    rw [← A_image_Ioo hT]; exact Set.mem_image_of_mem _ ht
  have hsp := gMinus_spec hT hu
  exact (A_strictMonoOn_Ioc hT).injOn ⟨hsp.1.1, le_of_lt hsp.1.2⟩ ⟨ht.1, le_of_lt ht.2⟩ hsp.2

private lemma gPlus_A {T t : ℝ} (hT : 0 < T) (ht : t ∈ Ioi T) :
    gPlus T (A T t) = t := by
  have hu : A T t ∈ Ioo 0 (A T T) := by
    rw [← A_image_Ioi hT]; exact Set.mem_image_of_mem _ ht
  have hsp := gPlus_spec hT hu
  have ht' : T < t := ht
  have hsp' : T < gPlus T (A T t) := hsp.1
  exact (A_strictAntiOn_Ici hT).injOn (mem_Ici.mpr (le_of_lt hsp')) (mem_Ici.mpr (le_of_lt ht')) hsp.2

private lemma W_mul_F_eq_A_Q_c {κ c T t : ℝ} (hT : 0 < T) (ht : 0 < t) (hne : t ≠ T) :
    W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t) =
      A T t ^ (κ - 1) * Q_c c T t * (A T t * (y t - y T)) := by
  have hF_eq : y t - (1 - (1 - q T)) / t = F T t := by unfold F; ring
  rw [hF_eq, ← R_mul_y_sub_eq_F hT ht hne]
  have hApos : 0 < A T t := A_pos ht
  have h1e : 0 < 1 - Real.exp (-t) := (one_sub_exp_neg_le_min ht).1
  have hApow : A T t ^ (κ - 1) * A T t = A T t ^ κ := by
    conv_lhs => rhs; rw [← Real.rpow_one (A T t)]
    rw [← Real.rpow_add hApos]; congr 1; ring
  have hAκ : A T t ^ κ = Real.exp (-(κ * y T) * t) * (1 - Real.exp (-t)) ^ κ := by
    unfold A
    rw [Real.mul_rpow (le_of_lt (Real.exp_pos _)) (le_of_lt h1e), ← Real.exp_mul]
    congr 2; ring
  have h1e_pow : (1 - Real.exp (-t)) ^ (κ + 1) = (1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t)) := by
    rw [Real.rpow_add h1e, Real.rpow_one]
  have hexp_split : Real.exp (-(κ * y T - c) * t) = Real.exp (-(κ * y T) * t) * Real.exp (c * t) := by
    rw [← Real.exp_add]; congr 1; ring
  have hq_exp : (1 - q T) - 1 = -q T := by ring
  unfold W Q_c
  rw [hq_exp, hexp_split, h1e_pow]
  calc t ^ (-q T) * (Real.exp (-(κ * y T) * t) * Real.exp (c * t)) * ((1 - Real.exp (-t)) ^ κ * (1 - Real.exp (-t))) *
          (R T t * (y t - y T))
      = (Real.exp (-(κ * y T) * t) * (1 - Real.exp (-t)) ^ κ) *
          (t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) * R T t) * (y t - y T) := by ring
    _ = A T t ^ κ * (t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) * R T t) * (y t - y T) := by rw [← hAκ]
    _ = (A T t ^ (κ - 1) * A T t) * (t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) * R T t) * (y t - y T) := by rw [← hApow]
    _ = A T t ^ (κ - 1) * (t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) * R T t) * (A T t * (y t - y T)) := by ring

/-- Universal level-set pairing identity: for all real `κ > 0`, `T > 0`, and `c` with `κ * y T - c > 0`,
`J κ (1 - q T) (κ * y T - c) = ∫ u in Ioo 0 (A T T), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u))`. -/
private lemma J_level_set_pairing {κ c T : ℝ} (hκ : 0 < κ) (hT : 0 < T) (hx : 0 < κ * y T - c) :
    IntegrableOn (fun u => u ^ (κ - 1) * Q_c c T (gMinus T u)) (Ioo 0 (A T T)) volume ∧
    IntegrableOn (fun u => u ^ (κ - 1) * Q_c c T (gPlus T u)) (Ioo 0 (A T T)) volume ∧
    J κ (1 - q T) (κ * y T - c) =
      ∫ u in Ioo (0 : ℝ) (A T T), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) := by
  have hγ_pos : 0 < 1 - q T := sub_pos.mpr (q_lt_one hT)
  have hint_all := integrableOn_W_mul_F hκ hγ_pos hx
  have hint_lo : IntegrableOn (fun t => W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t)) (Ioo 0 T) volume :=
    hint_all.mono_set (fun t ht => ht.1)
  have hint_hi : IntegrableOn (fun t => W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t)) (Ioi T) volume :=
    hint_all.mono_set (fun t ht => lt_trans hT ht)
  -- Split Ioi 0 into Ioo 0 T ∪ Ioi T up to the singleton {T}.
  have hae_split : Ioi (0 : ℝ) =ᵐ[volume] (Ioo 0 T ∪ Ioi T : Set ℝ) := by
    have h1 : Ioi (0 : ℝ) = Ioc 0 T ∪ Ioi T := (Set.Ioc_union_Ioi_eq_Ioi (le_of_lt hT)).symm
    rw [h1]
    exact Filter.EventuallyEq.union MeasureTheory.Ioo_ae_eq_Ioc.symm Filter.EventuallyEq.rfl
  have hJ_split : J κ (1 - q T) (κ * y T - c) =
      (∫ t in Ioo (0 : ℝ) T, W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t)) +
      (∫ t in Ioi T, W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t)) := by
    unfold J
    rw [MeasureTheory.setIntegral_congr_set hae_split]
    exact MeasureTheory.setIntegral_union
      (Set.disjoint_left.mpr (fun t ht1 ht2 => not_lt_of_gt ht1.2 ht2))
      measurableSet_Ioi hint_lo hint_hi
  -- Change of variables u = A T t on Ioo 0 T.
  have hderiv_lo : ∀ t ∈ Ioo (0 : ℝ) T, HasDerivWithinAt (A T) (A T t * (y t - y T)) (Ioo 0 T) t :=
    fun t ht => (hasDerivAt_A ht.1).hasDerivWithinAt
  have hinj_lo : Set.InjOn (A T) (Ioo 0 T) :=
    (A_strictMonoOn_Ioc hT).injOn.mono (fun t ht => show t ∈ Ioc 0 T from ⟨ht.1, le_of_lt ht.2⟩)
  have hcov_lo := MeasureTheory.integral_image_eq_integral_abs_deriv_smul measurableSet_Ioo
    hderiv_lo hinj_lo (fun u => u ^ (κ - 1) * Q_c c T (gMinus T u))
  have hcov_lo_int := (MeasureTheory.integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioo
    hderiv_lo hinj_lo (fun u => u ^ (κ - 1) * Q_c c T (gMinus T u))).mpr
  rw [A_image_Ioo hT] at hcov_lo hcov_lo_int
  have hmatch_lo : Set.EqOn
      (fun t => |A T t * (y t - y T)| • (A T t ^ (κ - 1) * Q_c c T (gMinus T (A T t))))
      (fun t => W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t))
      (Ioo 0 T) := fun t ht => by
    simp only [smul_eq_mul]
    rw [gMinus_A hT ht]
    have hA'pos : 0 < A T t * (y t - y T) := mul_pos (A_pos ht.1) (sub_pos.mpr (y_strictAntiOn ht.1 hT ht.2))
    rw [abs_of_pos hA'pos, W_mul_F_eq_A_Q_c hT ht.1 (ne_of_lt ht.2)]
    ring
  have hint_u_lo : IntegrableOn (fun u => u ^ (κ - 1) * Q_c c T (gMinus T u)) (Ioo 0 (A T T)) volume :=
    hcov_lo_int (MeasureTheory.IntegrableOn.congr_fun hint_lo hmatch_lo.symm measurableSet_Ioo)
  have heq_lo : ∫ t in Ioo (0 : ℝ) T, W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t) =
      ∫ u in Ioo (0 : ℝ) (A T T), u ^ (κ - 1) * Q_c c T (gMinus T u) := by
    rw [hcov_lo]
    exact MeasureTheory.setIntegral_congr_fun measurableSet_Ioo hmatch_lo.symm
  -- Change of variables u = A T t on Ioi T.
  have hderiv_hi : ∀ t ∈ Ioi T, HasDerivWithinAt (A T) (A T t * (y t - y T)) (Ioi T) t :=
    fun t ht => (hasDerivAt_A (lt_trans hT ht)).hasDerivWithinAt
  have hinj_hi : Set.InjOn (A T) (Ioi T) :=
    (A_strictAntiOn_Ici hT).injOn.mono (fun t ht => show t ∈ Ici T from le_of_lt (mem_Ioi.mp ht))
  have hcov_hi := MeasureTheory.integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi
    hderiv_hi hinj_hi (fun u => u ^ (κ - 1) * Q_c c T (gPlus T u))
  have hcov_hi_int := (MeasureTheory.integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi
    hderiv_hi hinj_hi (fun u => u ^ (κ - 1) * Q_c c T (gPlus T u))).mpr
  rw [A_image_Ioi hT] at hcov_hi hcov_hi_int
  have hmatch_hi : Set.EqOn
      (fun t => |A T t * (y t - y T)| • (A T t ^ (κ - 1) * Q_c c T (gPlus T (A T t))))
      (fun t => -(W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t)))
      (Ioi T) := fun t ht => by
    simp only [smul_eq_mul]
    rw [gPlus_A hT ht]
    have ht0 : 0 < t := lt_trans hT ht
    have hA'neg : A T t * (y t - y T) < 0 := mul_neg_of_pos_of_neg (A_pos ht0) (sub_neg.mpr (y_strictAntiOn hT ht0 ht))
    rw [abs_of_neg hA'neg, W_mul_F_eq_A_Q_c hT ht0 (ne_of_gt ht)]
    ring
  have hint_u_hi : IntegrableOn (fun u => u ^ (κ - 1) * Q_c c T (gPlus T u)) (Ioo 0 (A T T)) volume :=
    hcov_hi_int (MeasureTheory.IntegrableOn.congr_fun hint_hi.neg hmatch_hi.symm measurableSet_Ioi)
  have heq_hi : ∫ t in Ioi T, W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t) =
      -(∫ u in Ioo (0 : ℝ) (A T T), u ^ (κ - 1) * Q_c c T (gPlus T u)) := by
    rw [hcov_hi]
    have hneg : ∫ t in Ioi T, |A T t * (y t - y T)| • (A T t ^ (κ - 1) * Q_c c T (gPlus T (A T t))) =
        -(∫ t in Ioi T, W κ (1 - q T) (κ * y T - c) t * (y t - (1 - (1 - q T)) / t)) := by
      rw [← MeasureTheory.integral_neg]
      exact MeasureTheory.setIntegral_congr_fun measurableSet_Ioi hmatch_hi
    linarith
  refine ⟨hint_u_lo, hint_u_hi, ?_⟩
  rw [hJ_split, heq_lo, heq_hi, ← sub_eq_add_neg, ← MeasureTheory.integral_sub hint_u_lo hint_u_hi]
  exact MeasureTheory.setIntegral_congr_fun measurableSet_Ioo (fun u _ => by ring)

/-- Sharp lower location inequality: whenever `κ > 0`, `T > 0`, and `κ * y T - 1 / 6 > 0`,
we have `J κ (1 - q T) (κ * y T - 1 / 6) < 0`. -/
theorem J_neg_at_kyT_sub_sixth {κ T : ℝ} (hκ : 0 < κ) (hT : 0 < T) (hx : 0 < κ * y T - 1 / 6) :
    J κ (1 - q T) (κ * y T - 1 / 6) < 0 := by
  obtain ⟨hint_lo, hint_hi, hpair⟩ := J_level_set_pairing hκ hT hx
  have hneg_eq : -J κ (1 - q T) (κ * y T - 1 / 6) =
      ∫ u in Ioo (0 : ℝ) (A T T), u ^ (κ - 1) * (Q T (gPlus T u) - Q T (gMinus T u)) := by
    rw [hpair, ← MeasureTheory.integral_neg]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioo (fun u _ => ?_)
    rw [Q_c_sixth, Q_c_sixth]; ring
  have hint_pos : IntegrableOn (fun u => u ^ (κ - 1) * (Q T (gPlus T u) - Q T (gMinus T u))) (Ioo 0 (A T T)) volume := by
    refine MeasureTheory.IntegrableOn.congr_fun (hint_hi.sub hint_lo) (fun u _ => ?_) measurableSet_Ioo
    dsimp only [Pi.sub_apply]
    rw [Q_c_sixth, Q_c_sixth]; ring
  have hpos : 0 < -J κ (1 - q T) (κ * y T - 1 / 6) := by
    rw [hneg_eq]
    refine setIntegral_Ioo_pos_of_pos (A_pos hT) hint_pos (fun u hu => ?_)
    have hm := gMinus_spec hT hu
    have hp := gPlus_spec hT hu
    have hQ_lt : Q T (gMinus T u) < Q T (gPlus T u) :=
      Q_lt_Q_of_A_eq hT hm.1.1 (lt_trans hT hp.1) (lt_trans hm.1.2 hp.1) (hm.2.trans hp.2.symm)
    exact mul_pos (Real.rpow_pos_of_pos hu.1 _) (sub_pos.mpr hQ_lt)
  linarith

/-- Sharp All-Order Location Theorem for all real orders `κ > 0`: for every `κ > 0` and `γ ∈ (0, 1)`
with `T > 0` solving `q T = 1 - γ`, the integral `J κ γ` has a unique positive root `X`,
negative on `(0, X)` and positive on `(X, ∞)`, satisfying `κ * y T - 1 / 6 < X < κ * y T`. -/
theorem sharp_location_real_k {κ γ T : ℝ} (hκ : 0 < κ) (hT : 0 < T) (hq : q T = 1 - γ) :
    ∃! X : ℝ, 0 < X ∧ J κ γ X = 0 ∧
      (∀ x > 0, x < X → J κ γ x < 0) ∧
      (∀ x > 0, X < x → 0 < J κ γ x) ∧
      κ * y T - 1 / 6 < X ∧ X < κ * y T := by
  have hγ_eq : γ = 1 - q T := by linarith
  subst hγ_eq
  have hγ0 : 0 < 1 - q T := sub_pos.mpr (q_lt_one hT)
  have hγ1 : 1 - q T < 1 := by linarith [q_pos hT]
  obtain ⟨x0, hx0_pos, hx0_neg⟩ := J_neg_small_x hκ hγ0 hγ1
  have hpos_kyT : 0 < J κ (1 - q T) (κ * y T) := J_pos_at_kyT hκ hT
  have hx0_lt : x0 < κ * y T := by
    by_contra hge
    push Not at hge
    rcases eq_or_lt_of_le hge with rfl | hgt
    · linarith
    · have := J_tilt_x_ineq hκ hT (mul_pos hκ (y_pos hT)) hgt
      have hmul : 0 < Real.exp ((x0 - κ * y T) * T) * J κ (1 - q T) x0 := lt_trans hpos_kyT this
      have := pos_of_mul_pos_right hmul (le_of_lt (Real.exp_pos _))
      linarith
  have hcont : ContinuousOn (fun x => J κ (1 - q T) x) (Icc x0 (κ * y T)) :=
    (J_continuousOn_x hκ hγ0).mono (fun x hx => lt_of_lt_of_le hx0_pos hx.1)
  obtain ⟨X, hX_mem, hJX⟩ := intermediate_value_Icc (le_of_lt hx0_lt) hcont ⟨le_of_lt hx0_neg, le_of_lt hpos_kyT⟩
  dsimp only at hJX
  have hX_pos : 0 < X := lt_of_lt_of_le hx0_pos hX_mem.1
  have hneg_below : ∀ x > 0, x < X → J κ (1 - q T) x < 0 := fun x hx hlt => by
    have := J_tilt_x_ineq hκ hT hx hlt
    rw [hJX, mul_zero] at this
    exact this
  have hpos_above : ∀ x > 0, X < x → 0 < J κ (1 - q T) x := fun x _ hgt => by
    have := J_tilt_x_ineq hκ hT hX_pos hgt
    rw [hJX] at this
    exact pos_of_mul_pos_right this (le_of_lt (Real.exp_pos _))
  have hX_lt : X < κ * y T := by
    rcases eq_or_lt_of_le hX_mem.2 with rfl | hlt
    · linarith
    · exact hlt
  have hX_gt : κ * y T - 1 / 6 < X := by
    by_cases hlow : κ * y T - 1 / 6 ≤ 0
    · linarith
    · push Not at hlow
      have hneg6 : J κ (1 - q T) (κ * y T - 1 / 6) < 0 := J_neg_at_kyT_sub_sixth hκ hT hlow
      by_contra hge
      push Not at hge
      rcases eq_or_lt_of_le hge with hEq | hlt
      · rw [hEq] at hJX; linarith
      · have := hpos_above (κ * y T - 1 / 6) hlow hlt
        linarith
  refine ⟨X, ⟨hX_pos, hJX, hneg_below, hpos_above, hX_gt, hX_lt⟩, ?_⟩
  intro X' ⟨hX'_pos, hJX', _, _, _, _⟩
  rcases lt_trichotomy X' X with hlt | rfl | hgt
  · linarith [hneg_below X' hX'_pos hlt]
  · rfl
  · linarith [hpos_above X' hX'_pos hgt]

/-- For `k ≥ 1` and `γ ≥ 1`, `D k γ x > 0` for all `x > 0`. -/
theorem D_pos_of_gamma_ge_one {k : ℕ} {γ x : ℝ} (hk : 1 ≤ k) (hγ : 1 ≤ γ) (hx : 0 < x) :
    0 < D k γ x := by
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hk)
  have hγ0 : 0 < γ := by linarith
  have hJ : 0 < J (k : ℝ) γ x := J_pos_of_gamma_ge_one hk_pos hγ hx
  rw [← Gamma_mul_D_eq_J hk hγ0 hx] at hJ
  exact pos_of_mul_pos_right hJ (le_of_lt (Real.Gamma_pos_of_pos hγ0))

/-- Sharp All-Order Location Theorem for the `k`-th alternating forward difference `D k γ x` (`k ≥ 1`):
for every `k ≥ 1` and `γ ∈ (0, 1)` with unique `T > 0` solving `T / (exp T - 1) = 1 - γ`,
`D k γ` has a unique positive root `X`, negative below and positive above, satisfying
`k / (exp T - 1) - 1 / 6 < X < k / (exp T - 1)`. -/
theorem sharp_location_nat_k {k : ℕ} {γ T : ℝ} (hk : 1 ≤ k) (hT : 0 < T) (hq : q T = 1 - γ) :
    ∃! X : ℝ, 0 < X ∧ D k γ X = 0 ∧
      (∀ x > 0, x < X → D k γ x < 0) ∧
      (∀ x > 0, X < x → 0 < D k γ x) ∧
      (k : ℝ) * y T - 1 / 6 < X ∧ X < (k : ℝ) * y T := by
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hk)
  have hγ0 : 0 < γ := by linarith [q_lt_one hT]
  have hG : 0 < Real.Gamma γ := Real.Gamma_pos_of_pos hγ0
  obtain ⟨X, ⟨hX_pos, hJX, hneg, hpos, hlo, hhi⟩, huniq⟩ := sharp_location_real_k hk_pos hT hq
  have hDX : D k γ X = 0 := by
    have := Gamma_mul_D_eq_J hk hγ0 hX_pos
    rw [hJX] at this
    exact (mul_eq_zero.mp this).resolve_left (ne_of_gt hG)
  have hDneg : ∀ x > 0, x < X → D k γ x < 0 := fun x hx hlt => by
    have h1 := hneg x hx hlt
    rw [← Gamma_mul_D_eq_J hk hγ0 hx] at h1
    by_contra hge; push Not at hge
    linarith [mul_nonneg (le_of_lt hG) hge]
  have hDpos : ∀ x > 0, X < x → 0 < D k γ x := fun x hx hgt => by
    have h1 := hpos x hx hgt
    rw [← Gamma_mul_D_eq_J hk hγ0 hx] at h1
    exact pos_of_mul_pos_right h1 (le_of_lt hG)
  refine ⟨X, ⟨hX_pos, hDX, hDneg, hDpos, hlo, hhi⟩, ?_⟩
  intro X' ⟨hX'_pos, hDX', _, _, _, _⟩
  rcases lt_trichotomy X' X with hlt | rfl | hgt
  · linarith [hDneg X' hX'_pos hlt]
  · rfl
  · linarith [hDpos X' hX'_pos hgt]

/-- Dual Exponent Theorem for all real `κ > 0` and `x > 0`: there is a unique `γ > 0` with `J κ γ x = 0`,
necessarily in `(0, 1)`, negative below and positive above, satisfying `H_real κ (x + 1 / 6) < γ < H_real κ x`. -/
theorem dual_exponent_real_k {κ x : ℝ} (hκ : 0 < κ) (hx : 0 < x) :
    ∃! γ : ℝ, 0 < γ ∧ J κ γ x = 0 ∧
      γ < 1 ∧
      (∀ γ' > 0, γ' < γ → J κ γ' x < 0) ∧
      (∀ γ' > 0, γ < γ' → 0 < J κ γ' x) ∧
      H_real κ (x + 1 / 6) < γ ∧ γ < H_real κ x := by
  -- At γ_lo = H_real κ (x + 1 / 6), let T_lo = log (1 + κ / (x + 1 / 6)): κ * y T_lo - 1/6 = x, so J < 0.
  let T_lo : ℝ := Real.log (1 + κ / (x + 1 / 6))
  have hT_lo_pos : 0 < T_lo := Real.log_pos (by linarith [div_pos hκ (by linarith : 0 < x + 1 / 6)])
  have hky_lo : κ * y T_lo = x + 1 / 6 := by
    unfold y; dsimp only [T_lo]
    rw [Real.exp_log (by linarith [div_pos hκ (by linarith : 0 < x + 1 / 6)])]
    have hsub : 1 + κ / (x + 1 / 6) - 1 = κ / (x + 1 / 6) := by ring
    rw [hsub, inv_div]; field_simp [ne_of_gt hκ]
  have hγ_lo_eq : H_real κ (x + 1 / 6) = 1 - q T_lo := H_real_eq_one_sub_q hκ (by linarith)
  have hγ_lo_pos : 0 < 1 - q T_lo := sub_pos.mpr (q_lt_one hT_lo_pos)
  have hJ_lo : J κ (1 - q T_lo) x < 0 := by
    have hsub : κ * y T_lo - 1 / 6 = x := by linarith [hky_lo]
    rw [← hsub]
    exact J_neg_at_kyT_sub_sixth hκ hT_lo_pos (by linarith)
  -- At γ_hi = H_real κ x, let T_hi = log (1 + κ / x): κ * y T_hi = x, so J > 0.
  let T_hi : ℝ := Real.log (1 + κ / x)
  have hT_hi_pos : 0 < T_hi := Real.log_pos (by linarith [div_pos hκ hx])
  have hky_hi : κ * y T_hi = x := by
    unfold y; dsimp only [T_hi]
    rw [Real.exp_log (by linarith [div_pos hκ hx])]
    have hsub : 1 + κ / x - 1 = κ / x := by ring
    rw [hsub, inv_div]; field_simp [ne_of_gt hκ]
  have hγ_hi_eq : H_real κ x = 1 - q T_hi := H_real_eq_one_sub_q hκ hx
  have hJ_hi : 0 < J κ (1 - q T_hi) x := by
    rw [← hky_hi]; exact J_pos_at_kyT hκ hT_hi_pos
  have hlo_lt_hi : 1 - q T_lo < 1 - q T_hi := by
    rw [← hγ_lo_eq, ← hγ_hi_eq]
    exact H_real_strictAntiOn hκ hx (mem_Ioi.mpr (by linarith)) (by linarith)
  have hcont : ContinuousOn (fun γ => J κ γ x) (Icc (1 - q T_lo) (1 - q T_hi)) :=
    (J_continuousOn_gamma hκ hx).mono (fun γ hγ => lt_of_lt_of_le hγ_lo_pos hγ.1)
  obtain ⟨γ, hγ_mem, hJγ⟩ := intermediate_value_Icc (le_of_lt hlo_lt_hi) hcont ⟨le_of_lt hJ_lo, le_of_lt hJ_hi⟩
  dsimp only at hJγ
  have hγ_pos : 0 < γ := lt_of_lt_of_le hγ_lo_pos hγ_mem.1
  have hγ_gt_lo : H_real κ (x + 1 / 6) < γ := by
    rw [hγ_lo_eq]
    rcases eq_or_lt_of_le hγ_mem.1 with hEq | hlt
    · rw [← hEq] at hJγ; linarith
    · exact hlt
  have hγ_lt_hi : γ < H_real κ x := by
    rw [hγ_hi_eq]
    rcases eq_or_lt_of_le hγ_mem.2 with rfl | hlt
    · linarith
    · exact hlt
  have hγ_lt1 : γ < 1 := lt_trans hγ_lt_hi (by rw [hγ_hi_eq]; linarith [q_pos hT_hi_pos])
  have hneg_below : ∀ γ' > 0, γ' < γ → J κ γ' x < 0 := fun γ' hγ' hlt => by
    have := J_tilt_gamma_ineq hκ hγ' hlt hx
    rw [hJγ, mul_zero] at this
    exact this
  have hpos_above : ∀ γ' > 0, γ < γ' → 0 < J κ γ' x := fun γ' _ hgt => by
    have := J_tilt_gamma_ineq hκ hγ_pos hgt hx
    rw [hJγ] at this
    have ht0 : 0 < Real.log (1 + κ / x) := Real.log_pos (by linarith [div_pos hκ hx])
    exact pos_of_mul_pos_right this (le_of_lt (Real.rpow_pos_of_pos ht0 _))
  refine ⟨γ, ⟨hγ_pos, hJγ, hγ_lt1, hneg_below, hpos_above, hγ_gt_lo, hγ_lt_hi⟩, ?_⟩
  intro γ' ⟨hγ'_pos, hJγ', _, _, _, _, _⟩
  rcases lt_trichotomy γ' γ with hlt | rfl | hgt
  · linarith [hneg_below γ' hγ'_pos hlt]
  · rfl
  · linarith [hpos_above γ' hγ'_pos hgt]

/-- Dual Exponent Theorem for `D k γ x` (`k ≥ 1`, `x > 0`), with strict bracket `H k (x + 1 / 6) < γ < H k x`. -/
theorem dual_exponent_nat_k {k : ℕ} {x : ℝ} (hk : 1 ≤ k) (hx : 0 < x) :
    ∃! γ : ℝ, 0 < γ ∧ D k γ x = 0 ∧
      γ < 1 ∧
      (∀ γ' > 0, γ' < γ → D k γ' x < 0) ∧
      (∀ γ' > 0, γ < γ' → 0 < D k γ' x) ∧
      H k (x + 1 / 6) < γ ∧ γ < H k x := by
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hk)
  obtain ⟨γ, ⟨hγ_pos, hJγ, hγ_lt1, hneg, hpos, hlo, hhi⟩, huniq⟩ := dual_exponent_real_k hk_pos hx
  have hG : 0 < Real.Gamma γ := Real.Gamma_pos_of_pos hγ_pos
  have hDγ : D k γ x = 0 := by
    have := Gamma_mul_D_eq_J hk hγ_pos hx
    rw [hJγ] at this
    exact (mul_eq_zero.mp this).resolve_left (ne_of_gt hG)
  have hDneg : ∀ γ' > 0, γ' < γ → D k γ' x < 0 := fun γ' hγ' hlt => by
    have h1 := hneg γ' hγ' hlt
    rw [← Gamma_mul_D_eq_J hk hγ' hx] at h1
    by_contra hge; push Not at hge
    linarith [mul_nonneg (le_of_lt (Real.Gamma_pos_of_pos hγ')) hge]
  have hDpos : ∀ γ' > 0, γ < γ' → 0 < D k γ' x := fun γ' hγ' hgt => by
    have h1 := hpos γ' hγ' hgt
    rw [← Gamma_mul_D_eq_J hk hγ' hx] at h1
    exact pos_of_mul_pos_right h1 (le_of_lt (Real.Gamma_pos_of_pos hγ'))
  refine ⟨γ, ⟨hγ_pos, hDγ, hγ_lt1, hDneg, hDpos, hlo, hhi⟩, ?_⟩
  intro γ' ⟨hγ'_pos, hDγ', _, _, _, _, _⟩
  rcases lt_trichotomy γ' γ with hlt | rfl | hgt
  · linarith [hDneg γ' hγ'_pos hlt]
  · rfl
  · linarith [hDpos γ' hγ'_pos hgt]

/-- Monotonicity of the dual exponent `G_κ(x)` in `x` (strictly decreasing) and `κ` (strictly increasing). -/
theorem dual_exponent_strictAnti_x {κ x₁ x₂ γ₁ γ₂ : ℝ} (hκ : 0 < κ) (hx₁ : 0 < x₁) (hlt : x₁ < x₂)
    (hγ₁ : 0 < γ₁) (hγ₂ : 0 < γ₂) (h1 : J κ γ₁ x₁ = 0) (h2 : J κ γ₂ x₂ = 0) :
    γ₂ < γ₁ := by
  have hγ₁_lt1 : γ₁ < 1 := by
    by_contra hge; push Not at hge
    linarith [J_pos_of_gamma_ge_one hκ hge hx₁]
  obtain ⟨T₁, ⟨hT₁_pos, hqT₁⟩, _⟩ := existsUnique_T_of_gamma hγ₁ hγ₁_lt1
  have hγ₁_eq : γ₁ = 1 - q T₁ := by linarith
  have hJ_pos : 0 < J κ γ₁ x₂ := by
    rw [hγ₁_eq] at h1 ⊢
    have := J_tilt_x_ineq hκ hT₁_pos hx₁ hlt
    rw [h1] at this
    exact pos_of_mul_pos_right this (le_of_lt (Real.exp_pos _))
  by_contra hge; push Not at hge
  rcases eq_or_lt_of_le hge with rfl | hgt
  · linarith
  · have := J_tilt_gamma_ineq hκ hγ₁ hgt (lt_trans hx₁ hlt)
    rw [h2, mul_zero] at this
    linarith

theorem dual_exponent_strictMono_k {κ₁ κ₂ x γ₁ γ₂ : ℝ} (hκ₁ : 0 < κ₁) (hlt : κ₁ < κ₂) (hx : 0 < x)
    (hγ₁ : 0 < γ₁) (hγ₂ : 0 < γ₂) (h1 : J κ₁ γ₁ x = 0) (h2 : J κ₂ γ₂ x = 0) :
    γ₁ < γ₂ := by
  have hγ₁_lt1 : γ₁ < 1 := by
    by_contra hge; push Not at hge
    linarith [J_pos_of_gamma_ge_one hκ₁ hge hx]
  obtain ⟨T₁, ⟨hT₁_pos, hqT₁⟩, _⟩ := existsUnique_T_of_gamma hγ₁ hγ₁_lt1
  have hγ₁_eq : γ₁ = 1 - q T₁ := by linarith
  have hJ_neg : J κ₂ γ₁ x < 0 := by
    rw [hγ₁_eq] at h1 ⊢
    have := J_tilt_kappa_ineq hκ₁ hlt hT₁_pos hx
    rw [h1] at this
    have h1e : 0 < 1 - Real.exp (-T₁) := (one_sub_exp_neg_le_min hT₁_pos).1
    by_contra hge; push Not at hge
    have hnn : 0 ≤ (1 - Real.exp (-T₁)) ^ (-(κ₂ - κ₁)) * J κ₂ (1 - q T₁) x :=
      mul_nonneg (le_of_lt (Real.rpow_pos_of_pos h1e (-(κ₂ - κ₁)))) hge
    linarith
  by_contra hle; push Not at hle
  rcases eq_or_lt_of_le hle with rfl | hlt'
  · linarith
  · have := J_tilt_gamma_ineq (lt_trans hκ₁ hlt) hγ₂ hlt' hx
    rw [h2] at this
    have ht0 : 0 < Real.log (1 + κ₂ / x) := Real.log_pos (by linarith [div_pos (lt_trans hκ₁ hlt) hx])
    have := pos_of_mul_pos_right this (le_of_lt (Real.rpow_pos_of_pos ht0 _))
    linarith

/-- As `κ → ∞`, the dual root `γ(κ, x)` tends to `1` for every fixed `x > 0`. -/
theorem dual_exponent_tendsto_one {x : ℝ} (hx : 0 < x) {G_seq : ℝ → ℝ}
    (hroot : ∀ κ > 0, 0 < G_seq κ ∧ J κ (G_seq κ) x = 0) :
    Tendsto G_seq atTop (𝓝 1) := by
  have hH_lim : Tendsto (fun κ : ℝ => H_real κ (x + 1 / 6)) atTop (𝓝 1) := by
    have h1 : Tendsto (fun u : ℝ => Real.log u / u) atTop (𝓝 0) := by
      have hlo : Tendsto (fun v : ℝ => v / Real.exp v) atTop (𝓝 0) := by
        simpa [Real.rpow_one] using (isLittleO_rpow_exp_atTop (1 : ℝ)).tendsto_div_nhds_zero
      have hcomp := hlo.comp Real.tendsto_log_atTop
      refine hcomp.congr' ?_
      filter_upwards [eventually_gt_atTop (0 : ℝ)] with u hu
      simp only [Function.comp_apply, Real.exp_log hu]
    have harg : Tendsto (fun κ : ℝ => 1 + κ / (x + 1 / 6)) atTop atTop := by
      have hdiv : Tendsto (fun κ : ℝ => (x + 1 / 6)⁻¹ * κ) atTop atTop :=
        Tendsto.const_mul_atTop (inv_pos.mpr (by linarith)) tendsto_id
      have hadd := Filter.tendsto_atTop_add_const_left atTop (1 : ℝ) hdiv
      refine hadd.congr (fun κ => by ring)
    have hratio : Tendsto (fun κ : ℝ => (x + 1 / 6) / κ * Real.log (1 + κ / (x + 1 / 6))) atTop (𝓝 0) := by
      have hprod := (h1.comp harg).mul
        (show Tendsto (fun κ : ℝ => 1 + (x + 1 / 6) / κ) atTop (𝓝 (1 + 0)) from
          tendsto_const_nhds.add ((tendsto_const_nhds (x := x + 1 / 6)).div_atTop tendsto_id))
      simp only [zero_mul] at hprod
      refine hprod.congr' ?_
      filter_upwards [eventually_gt_atTop (0 : ℝ)] with κ hκ
      simp only [Function.comp_apply]
      have hden : 1 + κ / (x + 1 / 6) ≠ 0 := ne_of_gt (by positivity)
      have hx6 : x + 1 / 6 ≠ 0 := by linarith
      field_simp [ne_of_gt hκ, hx6, hden]; ring
    have hsub := tendsto_const_nhds (x := (1 : ℝ)) |>.sub hratio
    simpa [H_real] using hsub
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hH_lim tendsto_const_nhds ?_ ?_
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with κ hκ
    obtain ⟨γ0, ⟨hγ0_pos, hJ0, hγ0_lt1, _, _, hlo, _⟩, huniq⟩ := dual_exponent_real_k hκ hx
    obtain ⟨hG_pos, hJG⟩ := hroot κ hκ
    have hG_eq : G_seq κ = γ0 := by
      rcases lt_trichotomy (G_seq κ) γ0 with hlt | rfl | hgt
      · have := J_tilt_gamma_ineq hκ hG_pos hlt hx
        rw [hJ0, mul_zero] at this; linarith
      · rfl
      · have := J_tilt_gamma_ineq hκ hγ0_pos hgt hx
        rw [hJ0] at this
        have ht0 : 0 < Real.log (1 + κ / x) := Real.log_pos (by linarith [div_pos hκ hx])
        linarith [pos_of_mul_pos_right this (le_of_lt (Real.rpow_pos_of_pos ht0 _))]
    rw [hG_eq]; exact le_of_lt hlo
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with κ hκ
    obtain ⟨hG_pos, hJG⟩ := hroot κ hκ
    by_contra hgt; push Not at hgt
    linarith [J_pos_of_gamma_ge_one hκ (le_of_lt hgt) hx]

/-- Specialization to Pakes' critical thresholds (`k = 1`, `x = i + 1`):
for every `i : ℕ`, there is a unique `γ > 0` with `psi γ (i + 1) = psi γ (i + 2)`,
satisfying `H 1 (i + 1 + 1 / 6) < γ < H 1 (i + 1)`. -/
theorem pakes_critical_values (i : ℕ) :
    ∃! γ : ℝ, 0 < γ ∧ psi γ ((i : ℝ) + 1) = psi γ ((i : ℝ) + 2) ∧
      H 1 ((i : ℝ) + 1 + 1 / 6) < γ ∧ γ < H 1 ((i : ℝ) + 1) := by
  have hD1 : ∀ γ : ℝ, D 1 γ ((i : ℝ) + 1) = psi γ ((i : ℝ) + 1) - psi γ ((i : ℝ) + 2) := fun γ => by
    unfold D
    simp only [Finset.sum_range_succ, Finset.range_zero, Finset.sum_empty, zero_add,
      Nat.choose_zero_right, Nat.choose_self, pow_zero, pow_one, Nat.cast_zero, Nat.cast_one,
      add_zero, one_mul, neg_one_mul]
    have h2 : (i : ℝ) + 1 + 1 = (i : ℝ) + 2 := by ring
    rw [h2]; ring
  have hx : (0 : ℝ) < (i : ℝ) + 1 := by positivity
  obtain ⟨γ, ⟨hγ_pos, hDγ, _, hDneg, hDpos, hlo, hhi⟩, _⟩ := dual_exponent_nat_k (k := 1) le_rfl hx
  have heq : psi γ ((i : ℝ) + 1) = psi γ ((i : ℝ) + 2) := sub_eq_zero.mp (by rwa [← hD1 γ])
  refine ⟨γ, ⟨hγ_pos, heq, hlo, hhi⟩, ?_⟩
  intro γ' ⟨hγ'_pos, heq', _, _⟩
  have hD' : D 1 γ' ((i : ℝ) + 1) = 0 := by rw [hD1 γ', heq', sub_self]
  rcases lt_trichotomy γ' γ with hlt | rfl | hgt
  · linarith [hDneg γ' hγ'_pos hlt]
  · rfl
  · linarith [hDpos γ' hγ'_pos hgt]


/-! ## Section 4D: Sharpness of the universal constant `1 / 6` as `γ → 0⁺` (`T → 0⁺`) -/

private lemma one_sub_exp_neg_ge_half {z : ℝ} (hz0 : 0 ≤ z) (hz1 : z ≤ 1) :
    z / 2 ≤ 1 - Real.exp (-z) := by
  have he : 1 + z ≤ Real.exp z := by linarith [Real.add_one_le_exp z]
  have h1z : 0 < 1 + z := by linarith
  have hinv : (Real.exp z)⁻¹ ≤ (1 + z)⁻¹ := inv_anti₀ h1z he
  rw [Real.exp_neg]
  have hsub : z / (1 + z) = 1 - (1 + z)⁻¹ := by
    field_simp [ne_of_gt h1z]; ring
  have hle : z / 2 ≤ z / (1 + z) := by
    rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 2) h1z]
    nlinarith
  linarith

private lemma exp_sub_one_le_div {u : ℝ} (hu1 : u < 1) :
    Real.exp u - 1 ≤ u / (1 - u) := by
  have h1u : 0 < 1 - u := sub_pos.mpr hu1
  have he : 1 - u ≤ Real.exp (-u) := by linarith [Real.add_one_le_exp (-u)]
  rw [Real.exp_neg] at he
  have hinv : Real.exp u ≤ (1 - u)⁻¹ := by
    have := inv_anti₀ h1u he
    rwa [inv_inv] at this
  have hsub : (1 - u)⁻¹ - 1 = u / (1 - u) := by
    field_simp [ne_of_gt h1u]; ring
  linarith

private lemma V_even (u : ℝ) : V (-u) = V u := V_neg u

private lemma V_le_one_twelfth (u : ℝ) : V u ≤ 1 / 12 := by
  have h3 := three_V_le_m_one_sub_m u
  nlinarith [sq_nonneg (m u - 1 / 2)]

private lemma m_ge_half_sub_div_twelve {u : ℝ} (hu : 0 ≤ u) : 1 / 2 - u / 12 ≤ m u := by
  let g : ℝ → ℝ := fun s => m s + s / 12
  have hg_mono : MonotoneOn g (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0)
      (continuous_m.continuousOn.add (by fun_prop))
      (fun x hx => by
        rw [interior_Ici] at hx
        exact ((hasDerivAt_m (ne_of_gt hx)).fun_add ((hasDerivAt_id' x).div_const 12)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Ici] at hx
        have hd : HasDerivAt g (-V x + 1 / 12) x :=
          hd_eq ((hasDerivAt_m (ne_of_gt hx)).fun_add ((hasDerivAt_id' x).div_const 12)) (by ring)
        rw [hd.deriv]
        linarith [V_le_one_twelfth x])
  have hle := hg_mono self_mem_Ici hu hu
  dsimp only [g] at hle
  have hm0 : m 0 = 1 / 2 := by unfold m; simp
  rw [hm0] at hle
  linarith

private lemma V_ge_of_abs_le {u δ : ℝ} (hδ : 0 < δ) (hδ1 : δ ≤ 1 / 4) (hu : |u| ≤ δ) :
    1 / 12 - δ / 36 ≤ V u := by
  have hV_abs : V |u| = V u := by
    rcases le_total 0 u with h | h
    · rw [abs_of_nonneg h]
    · rw [abs_of_nonpos h, V_even]
  rw [← hV_abs]
  rcases eq_or_lt_of_le (abs_nonneg u) with h0 | hpos
  · rw [← h0]; unfold V; simp; linarith
  · have h3V := m_sq_lt_three_V hpos
    have hm_lb : 1 / 2 - δ / 12 ≤ m |u| := by
      have := m_ge_half_sub_div_twelve (abs_nonneg u)
      linarith
    have hsq : (1 / 2 - δ / 12) ^ 2 ≤ m |u| ^ 2 :=
      pow_le_pow_left₀ (by linarith) hm_lb 2
    nlinarith [sq_nonneg δ]

private lemma m_diff_ge_of_small {T t δ : ℝ} (hT : 0 < T) (ht : 0 < t)
    (hTδ : T ≤ δ) (htδ : t ≤ δ) (hδ1 : δ ≤ 1 / 4) :
    T * (1 / 12 - δ / 36) ≤ m (t - T) - m t := by
  have hδ : 0 < δ := lt_of_lt_of_le hT hTδ
  let c0 : ℝ := 1 / 12 - δ / 36
  let g : ℝ → ℝ := fun u => m u + c0 * u
  have hg_cont : Continuous g := continuous_m.add (continuous_const.mul continuous_id)
  have hg_deriv : ∀ u ≠ 0, HasDerivAt g (-V u + c0) u := fun u hu =>
    hd_eq ((hasDerivAt_m hu).fun_add ((hasDerivAt_id' u).const_mul c0)) (by ring)
  have hg_neg : AntitoneOn g (Icc (-δ) 0) :=
    antitoneOn_of_deriv_nonpos (convex_Icc (-δ) 0) hg_cont.continuousOn
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hg_deriv x (ne_of_lt hx.2)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        rw [(hg_deriv x (ne_of_lt hx.2)).deriv]
        have habs : |x| ≤ δ := abs_le.mpr ⟨le_of_lt hx.1, by linarith [hx.2]⟩
        dsimp only [c0]
        linarith [V_ge_of_abs_le hδ hδ1 habs])
  have hg_pos : AntitoneOn g (Icc 0 δ) :=
    antitoneOn_of_deriv_nonpos (convex_Icc 0 δ) hg_cont.continuousOn
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hg_deriv x (ne_of_gt hx.1)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        rw [(hg_deriv x (ne_of_gt hx.1)).deriv]
        have habs : |x| ≤ δ := abs_le.mpr ⟨by linarith [hx.1], le_of_lt hx.2⟩
        dsimp only [c0]
        linarith [V_ge_of_abs_le hδ hδ1 habs])
  have hle : g t ≤ g (t - T) := by
    by_cases h0 : t - T ≤ 0
    · exact le_trans
        (hg_pos (left_mem_Icc.mpr (le_of_lt hδ)) ⟨le_of_lt ht, htδ⟩ (le_of_lt ht))
        (hg_neg ⟨by linarith, h0⟩ (right_mem_Icc.mpr (by linarith)) h0)
    · push Not at h0
      exact hg_pos ⟨le_of_lt h0, by linarith⟩ ⟨le_of_lt ht, htδ⟩ (by linarith)
  dsimp only [g, c0] at hle
  linarith

private lemma M_le_of_small {T t δ : ℝ} (hT : 0 < T) (ht : 0 < t)
    (hTδ : T ≤ δ) (htδ : t ≤ δ) :
    M T t ≤ T * (1 / 2 + δ / 12) := by
  have hδ : 0 < δ := lt_of_lt_of_le hT hTδ
  let c1 : ℝ := 1 / 2 + δ / 12
  let g : ℝ → ℝ := fun u => Real.log (b u) + c1 * u
  have hg_cont : Continuous g := continuous_log_b.add (continuous_const.mul continuous_id)
  have hg_deriv : ∀ u ≠ 0, HasDerivAt g (-m u + c1) u := fun u hu =>
    hd_eq ((hasDerivAt_log_b hu).fun_add ((hasDerivAt_id' u).const_mul c1)) (by ring)
  have hm_ub : ∀ u, -δ ≤ u → m u ≤ c1 := fun u hu => by
    have h1 : m u ≤ m (-δ) := m_strictAnti.antitone hu
    rw [m_neg] at h1
    have h2 : 1 / 2 - δ / 12 ≤ m δ := m_ge_half_sub_div_twelve (le_of_lt hδ)
    dsimp only [c1]; linarith
  have hg_neg : MonotoneOn g (Icc (-δ) 0) :=
    monotoneOn_of_deriv_nonneg (convex_Icc (-δ) 0) hg_cont.continuousOn
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hg_deriv x (ne_of_lt hx.2)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        rw [(hg_deriv x (ne_of_lt hx.2)).deriv]
        linarith [hm_ub x (le_of_lt hx.1)])
  have hg_pos : MonotoneOn g (Icc 0 δ) :=
    monotoneOn_of_deriv_nonneg (convex_Icc 0 δ) hg_cont.continuousOn
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hg_deriv x (ne_of_gt hx.1)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        rw [(hg_deriv x (ne_of_gt hx.1)).deriv]
        linarith [hm_ub x (by linarith [hx.1])])
  have hle : g (t - T) ≤ g t := by
    by_cases h0 : t - T ≤ 0
    · exact le_trans
        (hg_neg ⟨by linarith, h0⟩ (right_mem_Icc.mpr (by linarith)) h0)
        (hg_pos (left_mem_Icc.mpr (le_of_lt hδ)) ⟨le_of_lt ht, htδ⟩ (le_of_lt ht))
    · push Not at h0
      exact hg_pos ⟨le_of_lt h0, by linarith⟩ ⟨le_of_lt ht, htδ⟩ (by linarith)
  dsimp only [g, c1] at hle
  unfold M
  linarith

private lemma M_ge_of_small {T t δ : ℝ} (hT : 0 < T) (ht : 0 < t)
    (htδ : t ≤ δ) (hδ1 : δ ≤ 1 / 4) :
    T / 4 ≤ M T t := by
  have hδ : 0 < δ := lt_of_lt_of_le ht htδ
  let g : ℝ → ℝ := fun u => Real.log (b u) + u / 4
  have hg_cont : Continuous g := continuous_log_b.add (continuous_id.div_const 4)
  have hg_deriv : ∀ u ≠ 0, HasDerivAt g (-m u + 1 / 4) u := fun u hu =>
    hd_eq ((hasDerivAt_log_b hu).fun_add ((hasDerivAt_id' u).div_const 4)) (by ring)
  have hm_lb : ∀ u ≤ δ, 1 / 4 ≤ m u := fun u hu => by
    have h1 : m δ ≤ m u := m_strictAnti.antitone hu
    have h2 : 1 / 2 - δ / 12 ≤ m δ := m_ge_half_sub_div_twelve (le_of_lt hδ)
    linarith
  have hg_neg : AntitoneOn g (Iic 0) :=
    antitoneOn_of_deriv_nonpos (convex_Iic 0) hg_cont.continuousOn
      (fun x hx => by
        rw [interior_Iic] at hx
        exact (hg_deriv x (ne_of_lt hx)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Iic] at hx
        have hx' : x < 0 := hx
        rw [(hg_deriv x (ne_of_lt hx')).deriv]
        linarith [hm_lb x (by linarith)])
  have hg_pos : AntitoneOn g (Icc 0 δ) :=
    antitoneOn_of_deriv_nonpos (convex_Icc 0 δ) hg_cont.continuousOn
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hg_deriv x (ne_of_gt hx.1)).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        rw [(hg_deriv x (ne_of_gt hx.1)).deriv]
        linarith [hm_lb x (le_of_lt hx.2)])
  have hle : g t ≤ g (t - T) := by
    by_cases h0 : t - T ≤ 0
    · exact le_trans
        (hg_pos (left_mem_Icc.mpr (le_of_lt hδ)) ⟨le_of_lt ht, htδ⟩ (le_of_lt ht))
        (hg_neg h0 self_mem_Iic h0)
    · push Not at h0
      exact hg_pos ⟨le_of_lt h0, by linarith⟩ ⟨le_of_lt ht, htδ⟩ (by linarith)
  dsimp only [g] at hle
  unfold M
  linarith

noncomputable def G_c (c T t : ℝ) : ℝ :=
  Real.log (Q_c c T t) - (1 - q T) * Real.log (A T t)

private lemma G_c_continuousOn {c T : ℝ} (hT : 0 < T) : ContinuousOn (G_c c T) (Ioi 0) := by
  unfold G_c
  refine ContinuousOn.sub ?_ (continuousOn_const.mul ?_)
  · refine ContinuousOn.log ?_ (fun t ht => ne_of_gt (Q_c_pos hT ht))
    unfold Q_c R
    have hR : ContinuousOn (fun t => 1 - b t / b (t - T)) (Ioi 0) :=
      continuousOn_const.sub (continuous_b.continuousOn.div
        (continuous_b.comp (continuous_id.sub continuous_const)).continuousOn
        (fun t _ => ne_of_gt (b_pos (t - T))))
    have hrpow : ContinuousOn (fun t : ℝ => t ^ (-q T)) (Ioi 0) :=
      fun t ht => (Real.continuousAt_rpow_const t (-q T) (Or.inl (ne_of_gt ht))).continuousWithinAt
    exact ((hrpow.mul (by fun_prop)).mul (by fun_prop)).mul hR
  · refine ContinuousOn.log ?_ (fun t ht => ne_of_gt (A_pos ht))
    exact (A_continuous T).continuousOn

private lemma hasDerivAt_G_c {c T t : ℝ} (hT : 0 < T) (ht : 0 < t) (hne : t ≠ T) :
    HasDerivAt (G_c c T)
      (c + (1 - q T) * y T - q T * m t - (m (t - T) - m t) / (Real.exp (M T t) - 1)) t := by
  have heq : G_c c T =ᶠ[𝓝 t]
      (fun x => -q T * Real.log x + c * x + Real.log (1 - Real.exp (-x)) + Real.log (R T x)
        - (1 - q T) * Real.log (A T x)) := by
    filter_upwards [isOpen_Ioi.mem_nhds ht] with x hx
    unfold G_c Q_c
    have h1 : 0 < 1 - Real.exp (-x) := (one_sub_exp_neg_le_min hx).1
    have hR : 0 < R T x := R_pos hT
    have hrp : 0 < x ^ (-q T) := Real.rpow_pos_of_pos hx _
    rw [Real.log_mul (ne_of_gt (by positivity)) (ne_of_gt hR),
        Real.log_mul (ne_of_gt (by positivity)) (ne_of_gt h1),
        Real.log_mul (ne_of_gt hrp) (Real.exp_ne_zero _),
        Real.log_rpow hx, Real.log_exp]
  refine HasDerivAt.congr_of_eventuallyEq ?_ heq
  have h1 : HasDerivAt (fun x => -q T * Real.log x) (-q T / t) t :=
    hd_eq ((Real.hasDerivAt_log (ne_of_gt ht)).const_mul (-q T)) (by ring)
  have h2 : HasDerivAt (fun x => c * x) c t :=
    hd_eq ((hasDerivAt_id' t).const_mul c) (by ring)
  have h1e : 1 - Real.exp (-t) ≠ 0 := ne_of_gt (one_sub_exp_neg_le_min ht).1
  have h3 : HasDerivAt (fun x => Real.log (1 - Real.exp (-x))) (y t) t := by
    have hsub : HasDerivAt (fun x => 1 - Real.exp (-x)) (Real.exp (-t)) t :=
      hd_eq ((hasDerivAt_const t (1 : ℝ)).fun_sub (hasDerivAt_exp_neg t)) (by ring)
    refine hd_eq (hsub.log h1e) ?_
    rw [div_eq_iff h1e, mul_comm]
    exact (one_sub_exp_neg_mul_y ht).symm
  have h4 := hasDerivAt_log_R hT (ne_of_gt ht) hne
  have h5 := (hasDerivAt_log_A (T := T) ht).const_mul (1 - q T)
  refine hd_eq ((((h1.fun_add h2).fun_add h3).fun_add h4).fun_sub h5) ?_
  rw [m_eq t (ne_of_gt ht)]
  ring

private lemma G_c_deriv_le_neg {c T t δ : ℝ}
    (hδ_pos : 0 < δ) (hδ1 : δ ≤ 1 / 4) (hδ_eta : δ ≤ (1 / 6 - c) / 2)
    (hT : 0 < T) (ht : 0 < t) (hTδ : T ≤ δ) (htδ : t ≤ δ) :
    c + (1 - q T) * y T - q T * m t - (m (t - T) - m t) / (Real.exp (M T t) - 1) ≤ -(1 / 6 - c) / 2 := by
  have hq_pos : 0 < q T := q_pos hT
  have hq_lt1 : q T < 1 := q_lt_one hT
  have hq_lb : 1 - δ / 2 ≤ q T := by
    have h4 := q_gt_quartic hT
    have hT2 : T ^ 2 ≤ 1 / 16 := by nlinarith
    nlinarith
  have hm_lb : 1 / 2 - δ / 12 ≤ m t := by
    have := m_ge_half_sub_div_twelve (le_of_lt ht)
    linarith
  have hqmT : (1 - q T) * y T < 1 / 2 := by
    rw [one_sub_q_mul_y_eq hT]
    have := m_lt_half hT
    nlinarith [m_pos T]
  have hqmt : 1 / 2 - δ / 3 ≤ q T * m t := by
    have hmul : (1 - δ / 2) * (1 / 2 - δ / 12) ≤ q T * m t :=
      mul_le_mul hq_lb hm_lb (by linarith) (le_of_lt hq_pos)
    nlinarith [sq_nonneg δ]
  have hnum : T * (1 / 12 - δ / 36) ≤ m (t - T) - m t := m_diff_ge_of_small hT ht hTδ htδ hδ1
  have hM_ub : M T t ≤ T * (1 / 2 + δ / 12) := M_le_of_small hT ht hTδ htδ
  have hM_pos : 0 < M T t := M_pos hT
  have hM_lt_δ : M T t ≤ δ := by nlinarith
  have hden_ub : Real.exp (M T t) - 1 ≤ T * (1 / 2 + δ / 12) / (1 - δ) := by
    have h1 : Real.exp (M T t) - 1 ≤ M T t / (1 - M T t) := exp_sub_one_le_div (by linarith)
    have h2 : M T t / (1 - M T t) ≤ T * (1 / 2 + δ / 12) / (1 - δ) := by
      rw [div_le_div_iff₀ (by linarith) (by linarith)]
      nlinarith
    exact le_trans h1 h2
  have hrat_lb : 1 / 6 - δ / 2 ≤ (m (t - T) - m t) / (Real.exp (M T t) - 1) := by
    have heM1 : 0 < Real.exp (M T t) - 1 := exp_sub_one_pos hM_pos
    rw [le_div_iff₀ heM1]
    have hprod : (1 / 6 - δ / 2) * (Real.exp (M T t) - 1) ≤ (1 / 6 - δ / 2) * (T * (1 / 2 + δ / 12) / (1 - δ)) :=
      mul_le_mul_of_nonneg_left hden_ub (by linarith)
    have hcmp : (1 / 6 - δ / 2) * (T * (1 / 2 + δ / 12) / (1 - δ)) ≤ T * (1 / 12 - δ / 36) := by
      rw [show (1 / 6 - δ / 2) * (T * (1 / 2 + δ / 12) / (1 - δ)) =
          T * ((1 / 6 - δ / 2) * (1 / 2 + δ / 12)) / (1 - δ) by ring]
      rw [div_le_iff₀ (by linarith : 0 < 1 - δ)]
      have hpoly : (1 / 6 - δ / 2) * (1 / 2 + δ / 12) ≤ (1 / 12 - δ / 36) * (1 - δ) := by
        nlinarith [sq_nonneg δ]
      nlinarith
    linarith
  linarith

private lemma G_c_gap_ge {c T δ t₁ t₂ : ℝ}
    (hδ_pos : 0 < δ) (hδ1 : δ ≤ 1 / 4) (hδ_eta : δ ≤ (1 / 6 - c) / 2)
    (hT : 0 < T) (hTδ : T ≤ δ) (ht₁ : 0 < t₁) (hlt : t₁ ≤ t₂) (ht₂ : t₂ ≤ δ) :
    ((1 / 6 - c) / 2) * (t₂ - t₁) ≤ G_c c T t₁ - G_c c T t₂ := by
  let s0 : ℝ := (1 / 6 - c) / 2
  let f : ℝ → ℝ := fun t => G_c c T t + s0 * t
  have hf_cont : ContinuousOn f (Ioi 0) :=
    (G_c_continuousOn hT).add (continuousOn_const.mul continuousOn_id)
  have hf_le : ∀ t ∈ Ioi (0 : ℝ), t ≠ T → t ≤ δ →
      HasDerivAt f ((c + (1 - q T) * y T - q T * m t - (m (t - T) - m t) / (Real.exp (M T t) - 1)) + s0) t ∧
      (c + (1 - q T) * y T - q T * m t - (m (t - T) - m t) / (Real.exp (M T t) - 1)) + s0 ≤ 0 := fun t ht hne htδ => by
    refine ⟨hd_eq ((hasDerivAt_G_c hT ht hne).fun_add ((hasDerivAt_id' t).const_mul s0)) (by ring), ?_⟩
    dsimp only [s0]
    linarith [G_c_deriv_le_neg hδ_pos hδ1 hδ_eta hT ht hTδ htδ]
  have h1 : AntitoneOn f (Ioc 0 T) :=
    antitoneOn_of_deriv_nonpos (convex_Ioc 0 T) (hf_cont.mono (fun x hx => hx.1))
      (fun x hx => by
        rw [interior_Ioc] at hx
        exact (hf_le x hx.1 (ne_of_lt hx.2) (le_trans (le_of_lt hx.2) hTδ)).1.differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Ioc] at hx
        have h := hf_le x hx.1 (ne_of_lt hx.2) (le_trans (le_of_lt hx.2) hTδ)
        rw [h.1.deriv]; exact h.2)
  have h2 : AntitoneOn f (Icc T δ) :=
    antitoneOn_of_deriv_nonpos (convex_Icc T δ) (hf_cont.mono (fun x hx => lt_of_lt_of_le hT hx.1))
      (fun x hx => by
        rw [interior_Icc] at hx
        exact (hf_le x (lt_trans hT hx.1) (ne_of_gt hx.1) (le_of_lt hx.2)).1.differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Icc] at hx
        have h := hf_le x (lt_trans hT hx.1) (ne_of_gt hx.1) (le_of_lt hx.2)
        rw [h.1.deriv]; exact h.2)
  have hfle : f t₂ ≤ f t₁ := by
    by_cases h1T : t₁ ≤ T
    · by_cases h2T : t₂ ≤ T
      · exact h1 ⟨ht₁, h1T⟩ ⟨lt_of_lt_of_le ht₁ hlt, h2T⟩ hlt
      · push Not at h2T
        exact le_trans
          (h2 (left_mem_Icc.mpr hTδ) ⟨le_of_lt h2T, ht₂⟩ (le_of_lt h2T))
          (h1 ⟨ht₁, h1T⟩ ⟨hT, le_rfl⟩ h1T)
    · push Not at h1T
      exact h2 ⟨le_of_lt h1T, le_trans hlt ht₂⟩ ⟨le_trans (le_of_lt h1T) hlt, ht₂⟩ hlt
  dsimp only [f, s0] at hfle
  linarith

private lemma integral_Ioi_exp_neg_mul {a δ : ℝ} (ha : 0 < a) (hδ : 0 < δ) :
    ∫ t in Ioi δ, Real.exp (-a * t) = a⁻¹ * Real.exp (-a * δ) := by
  have hint : IntegrableOn (fun t : ℝ => Real.exp (-a * t)) (Ioi δ) volume := by
    have hbase := (gamma_laplace_integrable (γ := 1) (by norm_num) ha).mono_set
      (fun t (ht : t ∈ Ioi δ) => show t ∈ Ioi (0 : ℝ) from lt_trans hδ ht)
    refine MeasureTheory.IntegrableOn.congr_fun hbase (fun t ht => ?_) measurableSet_Ioi
    simp
  let F0 : ℝ → ℝ := fun t => -a⁻¹ * Real.exp (-a * t)
  have hcont : ContinuousWithinAt F0 (Ici δ) δ := by
    have : Continuous F0 := by dsimp only [F0]; fun_prop
    exact this.continuousWithinAt
  have hderiv : ∀ t ∈ Ioi δ, HasDerivAt F0 (Real.exp (-a * t)) t := fun t _ => by
    refine hd_eq ((hasDerivAt_exp_mul (-a) t).const_mul (-a⁻¹)) ?_
    field_simp [ne_of_gt ha]
  have htop : Tendsto F0 atTop (𝓝 0) := by
    have h1 : Tendsto (fun t : ℝ => Real.exp (-(a * t))) atTop (𝓝 0) :=
      Real.tendsto_exp_neg_atTop_nhds_zero.comp (Tendsto.const_mul_atTop ha tendsto_id)
    have h2 := h1.const_mul (-a⁻¹)
    simp only [mul_zero] at h2
    refine h2.congr (fun t => ?_)
    dsimp only [F0]
    rw [show -(a * t) = -a * t by ring]
  have hftc := MeasureTheory.integral_Ioi_of_hasDerivAt_of_tendsto hcont hderiv hint htop
  dsimp only [F0] at hftc
  linarith

private lemma A_image_Ioi_of_ge {T δ : ℝ} (hT : 0 < T) (hTδ : T ≤ δ) :
    A T '' Ioi δ = Ioo 0 (A T δ) := by
  ext u
  constructor
  · rintro ⟨t, ht, rfl⟩
    have ht' : δ < t := ht
    exact ⟨A_pos (lt_of_lt_of_le hT (le_trans hTδ (le_of_lt ht'))),
      A_strictAntiOn_Ici hT (mem_Ici.mpr hTδ) (mem_Ici.mpr (le_trans hTδ (le_of_lt ht'))) ht'⟩
  · intro hu
    have hlt : ∀ᶠ t in atTop, A T t < u := (A_tendsto_atTop hT).eventually (Iio_mem_nhds hu.1)
    obtain ⟨B0, hB0⟩ := eventually_atTop.mp hlt
    let B : ℝ := max (δ + 1) B0
    have hδB : δ ≤ B := le_trans (by linarith) (le_max_left _ _)
    have hAB : A T B < u := hB0 B (le_max_right _ _)
    have hsub := intermediate_value_Ioo' hδB (A_continuous T).continuousOn
    obtain ⟨t, ht, hAt⟩ := hsub ⟨hAB, hu.2⟩
    exact ⟨t, ht.1, hAt⟩

private lemma sharpness_width_lb {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1 / 4) :
    T / 384 ≤ A T (3 * T / 4) - A T (T / 2) := by
  obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope (A T) (fun x => A T x * (y x - y T))
    (by linarith : T / 2 < 3 * T / 4) (A_continuous T).continuousOn
    (fun x hx => hasDerivAt_A (by linarith [hx.1]))
  have hξ_pos : 0 < ξ := by linarith [hξ.1]
  have hAξ : T / 16 ≤ A T ξ := by
    unfold A
    have hq1 : q T < 1 := q_lt_one hT
    have hexp_ge : 1 / 4 ≤ Real.exp (-y T * ξ) := by
      have harg : -3 / 4 ≤ -y T * ξ := by
        have hyT_T : y T * T = q T := by unfold q; ring
        have : y T * ξ ≤ y T * (3 * T / 4) := mul_le_mul_of_nonneg_left (le_of_lt hξ.2) (le_of_lt (y_pos hT))
        nlinarith
      linarith [Real.add_one_le_exp (-y T * ξ)]
    have h1e_ge : T / 4 ≤ 1 - Real.exp (-ξ) := by
      have := one_sub_exp_neg_ge_half (le_of_lt hξ_pos) (by linarith [hξ.2])
      linarith [hξ.1]
    nlinarith
  have hy_diff : 1 / (6 * T) ≤ y ξ - y T := by
    have hy_mono : y (3 * T / 4) ≤ y ξ :=
      le_of_lt (y_strictAntiOn (mem_Ioi.mpr hξ_pos) (mem_Ioi.mpr (by linarith : 0 < 3 * T / 4)) hξ.2)
    have hq34 : 7 / 8 < q (3 * T / 4) := by
      have h4 := q_gt_quartic (T := 3 * T / 4) (by linarith)
      have hT2 : (3 * T / 4) ^ 2 ≤ 1 / 16 := by nlinarith
      nlinarith
    have hy34_lb : 7 / (6 * T) < y (3 * T / 4) := by
      have heq : y (3 * T / 4) = q (3 * T / 4) / (3 * T / 4) := by unfold q; field_simp [ne_of_gt hT]
      rw [heq, div_lt_div_iff₀ (by positivity) (by positivity)]
      nlinarith
    have hyT_ub : y T < 1 / T := by
      have heq : y T = q T / T := by unfold q; field_simp [ne_of_gt hT]
      rw [heq]; exact (div_lt_div_iff_of_pos_right hT).mpr (q_lt_one hT)
    have hsub : 7 / (6 * T) - 1 / T = 1 / (6 * T) := by field_simp [ne_of_gt hT]; ring
    linarith
  have hmul_deriv : 1 / 96 ≤ A T ξ * (y ξ - y T) := by
    have := mul_le_mul hAξ hy_diff (by positivity) (le_of_lt (A_pos hξ_pos))
    have hprod : T / 16 * (1 / (6 * T)) = 1 / 96 := by field_simp [ne_of_gt hT]; ring
    linarith
  rw [hslope, le_div_iff₀ (by linarith : 0 < 3 * T / 4 - T / 2)] at hmul_deriv
  linarith

private lemma sharpness_tail_bound {κ c T δ : ℝ} (hκ : 0 < κ) (hT : 0 < T)
    (hδ_pos : 0 < δ) (hδ1 : δ ≤ 1 / 4) (hT_le_δ : T ≤ δ) (hA_δ_lt_T : A T δ < A T T)
    (hx_lb : κ / (2 * T) < κ * y T - c)
    (hint_lo : IntegrableOn (fun u => u ^ (κ - 1) * Q_c c T (gMinus T u)) (Ioo 0 (A T T)) volume)
    (hint_hi : IntegrableOn (fun u => u ^ (κ - 1) * Q_c c T (gPlus T u)) (Ioo 0 (A T T)) volume) :
    -(2 * T / (κ * δ ^ 2) * Real.exp (-(κ * δ / (2 * T)))) ≤
      ∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) := by
  have hx_pos : 0 < κ * y T - c := lt_trans (by positivity) hx_lb
  have hlo_sub := hint_lo.mono_set (fun u (hu : u ∈ Ioo 0 (A T δ)) =>
    show u ∈ Ioo 0 (A T T) from ⟨hu.1, lt_trans hu.2 hA_δ_lt_T⟩)
  have hhi_sub := hint_hi.mono_set (fun u (hu : u ∈ Ioo 0 (A T δ)) =>
    show u ∈ Ioo 0 (A T T) from ⟨hu.1, lt_trans hu.2 hA_δ_lt_T⟩)
  have hsub_eq : ∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) =
      (∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * Q_c c T (gMinus T u)) -
      (∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * Q_c c T (gPlus T u)) := by
    rw [← MeasureTheory.integral_sub hlo_sub hhi_sub]
    exact MeasureTheory.setIntegral_congr_fun measurableSet_Ioo (fun u _ => by ring)
  have hlo_nn : 0 ≤ ∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * Q_c c T (gMinus T u) := by
    refine MeasureTheory.setIntegral_nonneg measurableSet_Ioo (fun u hu => ?_)
    have hm := gMinus_spec hT ⟨hu.1, lt_trans hu.2 hA_δ_lt_T⟩
    exact le_of_lt (mul_pos (Real.rpow_pos_of_pos hu.1 _) (Q_c_pos hT hm.1.1))
  have hderiv_δ : ∀ t ∈ Ioi δ, HasDerivWithinAt (A T) (A T t * (y t - y T)) (Ioi δ) t :=
    fun t ht => (hasDerivAt_A (lt_trans hδ_pos ht)).hasDerivWithinAt
  have hinj_δ : Set.InjOn (A T) (Ioi δ) :=
    (A_strictAntiOn_Ici hT).injOn.mono (fun t ht => show t ∈ Ici T from le_trans hT_le_δ (le_of_lt (mem_Ioi.mp ht)))
  have hcov_δ := MeasureTheory.integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi
    hderiv_δ hinj_δ (fun u => u ^ (κ - 1) * Q_c c T (gPlus T u))
  rw [A_image_Ioi_of_ge hT hT_le_δ] at hcov_δ
  have hhi_eq_tail : ∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * Q_c c T (gPlus T u) =
      ∫ t in Ioi δ, W κ (1 - q T) (κ * y T - c) t * (-F T t) := by
    rw [hcov_δ]
    refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    have htT : T < t := lt_of_le_of_lt hT_le_δ ht
    have ht0 : 0 < t := lt_trans hT htT
    simp only [smul_eq_mul]
    rw [gPlus_A hT htT]
    have hA'neg : A T t * (y t - y T) < 0 := mul_neg_of_pos_of_neg (A_pos ht0) (sub_neg.mpr (y_strictAntiOn hT ht0 htT))
    rw [abs_of_neg hA'neg]
    have hW := W_mul_F_eq_A_Q_c (κ := κ) (c := c) hT ht0 (ne_of_gt htT)
    have hF_eq : y t - (1 - (1 - q T)) / t = F T t := by unfold F; ring
    rw [hF_eq] at hW
    linarith [show -(A T t * (y t - y T)) * (A T t ^ (κ - 1) * Q_c c T t) =
        -(A T t ^ (κ - 1) * Q_c c T t * (A T t * (y t - y T))) by ring]
  have hint_tail : IntegrableOn (fun t => W κ (1 - q T) (κ * y T - c) t * (-F T t)) (Ioi δ) volume := by
    have h1 := ((integrableOn_W_mul_F hκ (sub_pos.mpr (q_lt_one hT)) hx_pos).mono_set
      (fun t (ht : t ∈ Ioi δ) => show t ∈ Ioi (0 : ℝ) from lt_trans hδ_pos ht)).neg
    refine MeasureTheory.IntegrableOn.congr_fun h1 (fun t _ => ?_) measurableSet_Ioi
    dsimp only [Pi.neg_apply]; unfold F; ring
  have hint_exp : IntegrableOn (fun t : ℝ => (1 / δ ^ 2) * Real.exp (-(κ / (2 * T)) * t)) (Ioi δ) volume := by
    have hbase := (gamma_laplace_integrable (γ := 1) (by norm_num) (show 0 < κ / (2 * T) by positivity)).mono_set
      (fun t (ht : t ∈ Ioi δ) => show t ∈ Ioi (0 : ℝ) from lt_trans hδ_pos ht)
    refine MeasureTheory.IntegrableOn.congr_fun (hbase.const_mul (1 / δ ^ 2)) (fun t _ => ?_) measurableSet_Ioi
    simp
  have htail_ub : ∫ t in Ioi δ, W κ (1 - q T) (κ * y T - c) t * (-F T t) ≤
      2 * T / (κ * δ ^ 2) * Real.exp (-(κ * δ / (2 * T))) := by
    have hle : ∫ t in Ioi δ, W κ (1 - q T) (κ * y T - c) t * (-F T t) ≤
        ∫ t in Ioi δ, (1 / δ ^ 2) * Real.exp (-(κ / (2 * T)) * t) := by
      refine MeasureTheory.setIntegral_mono_on hint_tail hint_exp measurableSet_Ioi (fun t ht => ?_)
      have hδt : δ < t := ht
      have ht0 : 0 < t := lt_trans hδ_pos hδt
      have ht_rpow : t ^ ((1 - q T) - 1) ≤ 1 / δ := by
        have hq0 : 0 < q T := q_pos hT
        have hq1 : q T < 1 := q_lt_one hT
        rw [show (1 - q T) - 1 = -q T by ring]
        by_cases ht1 : t ≤ 1
        · calc t ^ (-q T) ≤ t ^ (-1 : ℝ) := Real.rpow_le_rpow_of_exponent_ge ht0 ht1 (by linarith)
            _ = t⁻¹ := Real.rpow_neg_one t
            _ ≤ δ⁻¹ := inv_anti₀ hδ_pos (le_of_lt hδt)
            _ = 1 / δ := (one_div δ).symm
        · push Not at ht1
          calc t ^ (-q T) ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos (le_of_lt ht1) (by linarith)
            _ ≤ 1 / δ := (one_le_div hδ_pos).mpr (by linarith)
      have h1e_le1 : (1 - Real.exp (-t)) ^ (κ + 1) ≤ 1 :=
        Real.rpow_le_one (le_of_lt (one_sub_exp_neg_le_min ht0).1) (one_sub_exp_neg_le_min ht0).2.1 (by linarith)
      have hF_ub : -F T t ≤ 1 / δ := by
        unfold F
        have hq1 : q T < 1 := q_lt_one hT
        have h1 : q T / t ≤ 1 / δ := by
          rw [div_le_div_iff₀ ht0 hδ_pos]
          nlinarith
        linarith [y_pos ht0]
      have hexp_le : Real.exp (-(κ * y T - c) * t) ≤ Real.exp (-(κ / (2 * T)) * t) :=
        Real.exp_le_exp.mpr (by nlinarith)
      unfold W
      have hW_le : t ^ ((1 - q T) - 1) * Real.exp (-(κ * y T - c) * t) * (1 - Real.exp (-t)) ^ (κ + 1) ≤
          (1 / δ) * Real.exp (-(κ / (2 * T)) * t) := by
        have hbp : 0 < t ^ ((1 - q T) - 1) * Real.exp (-(κ * y T - c) * t) :=
          mul_pos (Real.rpow_pos_of_pos ht0 _) (Real.exp_pos _)
        have h1 : t ^ ((1 - q T) - 1) * Real.exp (-(κ * y T - c) * t) * (1 - Real.exp (-t)) ^ (κ + 1) ≤
            t ^ ((1 - q T) - 1) * Real.exp (-(κ * y T - c) * t) :=
          mul_le_of_le_one_right (le_of_lt hbp) h1e_le1
        have h2 := mul_le_mul ht_rpow hexp_le (le_of_lt (Real.exp_pos _)) (by positivity)
        linarith
      have hF_nn : 0 ≤ -F T t := le_of_lt (neg_pos.mpr (F_neg_of_gt hT (lt_of_le_of_lt hT_le_δ hδt)))
      calc t ^ ((1 - q T) - 1) * Real.exp (-(κ * y T - c) * t) * (1 - Real.exp (-t)) ^ (κ + 1) * (-F T t)
          ≤ (1 / δ) * Real.exp (-(κ / (2 * T)) * t) * (1 / δ) := mul_le_mul hW_le hF_ub hF_nn (by positivity)
        _ = (1 / δ ^ 2) * Real.exp (-(κ / (2 * T)) * t) := by ring
    rw [MeasureTheory.integral_const_mul, integral_Ioi_exp_neg_mul (by positivity) hδ_pos] at hle
    have hrew : (1 / δ ^ 2) * ((κ / (2 * T))⁻¹ * Real.exp (-(κ / (2 * T)) * δ)) =
        2 * T / (κ * δ ^ 2) * Real.exp (-(κ * δ / (2 * T))) := by
      rw [show -(κ / (2 * T)) * δ = -(κ * δ / (2 * T)) by ring]
      field_simp [ne_of_gt hκ, ne_of_gt hδ_pos, ne_of_gt hT]
    linarith
  linarith

private lemma sharpness_Q_c_lb {c T δ t : ℝ} (hc0 : 0 < c) (hδ1 : δ ≤ 1 / 4)
    (hT : 0 < T) (hTt : T < t) (htδ : t ≤ δ) : T ^ 2 / 16 ≤ Q_c c T t := by
  unfold Q_c
  have ht2 : 0 < t := lt_trans hT hTt
  have ht2_le1 : t ≤ 1 := by linarith
  have hrp_ge1 : 1 ≤ t ^ (-q T) :=
    Real.one_le_rpow_of_pos_of_le_one_of_nonpos ht2 ht2_le1 (by linarith [q_pos hT])
  have hexp_ge1 : 1 ≤ Real.exp (c * t) := Real.one_le_exp (by positivity)
  have h1e_ge : T / 2 ≤ 1 - Real.exp (-t) := by
    have h1 : T / 2 ≤ 1 - Real.exp (-T) := one_sub_exp_neg_ge_half (le_of_lt hT) (by linarith)
    have h2 : Real.exp (-t) ≤ Real.exp (-T) := Real.exp_le_exp.mpr (by linarith)
    linarith
  have hR_ge : T / 8 ≤ R T t := by
    rw [R_eq_one_sub_exp_neg_M]
    have hM_ge : T / 4 ≤ M T t := M_ge_of_small hT ht2 htδ hδ1
    have h1 : T / 8 ≤ 1 - Real.exp (-(T / 4)) := by
      have := one_sub_exp_neg_ge_half (z := T / 4) (by linarith) (by linarith)
      linarith
    have h2 : Real.exp (-M T t) ≤ Real.exp (-(T / 4)) := Real.exp_le_exp.mpr (by linarith)
    linarith
  have hprod1 : 1 ≤ t ^ (-q T) * Real.exp (c * t) := one_le_mul_of_one_le_of_one_le hrp_ge1 hexp_ge1
  have hprod2 : T / 2 ≤ t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) := by
    calc T / 2 = 1 * (T / 2) := by ring
      _ ≤ t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) :=
          mul_le_mul hprod1 h1e_ge (by positivity) (by linarith)
  calc T ^ 2 / 16 = (T / 2) * (T / 8) := by ring
    _ ≤ t ^ (-q T) * Real.exp (c * t) * (1 - Real.exp (-t)) * R T t :=
        mul_le_mul hprod2 hR_ge (by positivity) (by linarith)

private lemma sharpness_core_bound {κ c T δ : ℝ} (hc0 : 0 < c) (hc : c < 1 / 6)
    (hδ_pos : 0 < δ) (hδ1 : δ ≤ 1 / 4) (hδ_eta : δ ≤ (1 / 6 - c) / 2)
    (hT : 0 < T) (hT_le_δ : T ≤ δ) (hT_le_qtr : T ≤ 1 / 4)
    (hA_half_lb : T / 8 ≤ A T (T / 2)) (hA_δ_lt_half : A T δ < A T (T / 2))
    (hint_diff : IntegrableOn (fun u => u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u))) (Ioo 0 (A T T)) volume) :
    ((1 / 384) * min 1 ((8 : ℝ) ^ (1 - κ)) * ((1 / 6 - c) / 128)) * T ^ (κ + 3) ≤
      ∫ u in Ioo (A T δ) (A T T), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) := by
  let η : ℝ := 1 / 6 - c
  have hη : 0 < η := sub_pos.mpr hc
  have hA_δ_pos : 0 < A T δ := A_pos hδ_pos
  have hA_half_lt_34 : A T (T / 2) < A T (3 * T / 4) :=
    A_strictMonoOn_Ioc hT ⟨by linarith, by linarith⟩ ⟨by linarith, by linarith⟩ (by linarith)
  have hA_34_lt_T : A T (3 * T / 4) < A T T :=
    A_strictMonoOn_Ioc hT ⟨by linarith, by linarith⟩ ⟨hT, le_rfl⟩ (by linarith)
  have hcore_nn : ∀ u ∈ Ioo (A T δ) (A T T),
      0 ≤ u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) := fun u hu => by
    have hu_full : u ∈ Ioo 0 (A T T) := ⟨lt_trans hA_δ_pos hu.1, hu.2⟩
    have hm := gMinus_spec hT hu_full
    have hp := gPlus_spec hT hu_full
    have hgp_gt_T : T < gPlus T u := mem_Ioi.mp hp.1
    have hgp_lt_δ : gPlus T u < δ := by
      by_contra hge; push Not at hge
      have hle := (A_strictAntiOn_Ici hT).antitoneOn (mem_Ici.mpr hT_le_δ) (mem_Ici.mpr (le_trans hT_le_δ hge)) hge
      rw [hp.2] at hle; linarith [hu.1]
    have hgap := G_c_gap_ge hδ_pos hδ1 hδ_eta hT hT_le_δ hm.1.1 (le_of_lt (lt_trans hm.1.2 hgp_gt_T)) (le_of_lt hgp_lt_δ)
    unfold G_c at hgap
    rw [hm.2, hp.2] at hgap
    have hlog_ge : 0 ≤ Real.log (Q_c c T (gMinus T u)) - Real.log (Q_c c T (gPlus T u)) := by
      have : 0 ≤ (1 / 6 - c) / 2 * (gPlus T u - gMinus T u) := mul_nonneg (by linarith) (by linarith [hm.1.2, hgp_gt_T])
      linarith
    have hQ_ge : Q_c c T (gPlus T u) ≤ Q_c c T (gMinus T u) :=
      (Real.log_le_log_iff (Q_c_pos hT (lt_trans hT hgp_gt_T)) (Q_c_pos hT hm.1.1)).mp (by linarith)
    exact mul_nonneg (le_of_lt (Real.rpow_pos_of_pos hu_full.1 _)) (sub_nonneg.mpr hQ_ge)
  have hsub_set : Ioo (A T (T / 2)) (A T (3 * T / 4)) ⊆ Ioo (A T δ) (A T T) :=
    fun u hu => ⟨lt_trans hA_δ_lt_half hu.1, lt_trans hu.2 hA_34_lt_T⟩
  have hint_core := hint_diff.mono_set (fun u (hu : u ∈ Ioo (A T δ) (A T T)) =>
    show u ∈ Ioo 0 (A T T) from ⟨lt_trans hA_δ_pos hu.1, hu.2⟩)
  have hmono_set : ∫ u in Ioo (A T (T / 2)) (A T (3 * T / 4)), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) ≤
      ∫ u in Ioo (A T δ) (A T T), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) :=
    MeasureTheory.setIntegral_mono_set hint_core
      (ae_restrict_of_forall_mem measurableSet_Ioo hcore_nn) (Eventually.of_forall hsub_set)
  let h_lb : ℝ := min 1 ((8 : ℝ) ^ (1 - κ)) * T ^ (κ - 1) * (T ^ 2 / 16 * (η * T / 8))
  have hpt_lb : ∀ u ∈ Ioo (A T (T / 2)) (A T (3 * T / 4)),
      h_lb ≤ u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) := fun u hu => by
    have hu_full : u ∈ Ioo 0 (A T T) := ⟨lt_trans hA_δ_pos (lt_trans hA_δ_lt_half hu.1), lt_trans hu.2 hA_34_lt_T⟩
    have hm := gMinus_spec hT hu_full
    have hp := gPlus_spec hT hu_full
    have hgp_gt_T : T < gPlus T u := mem_Ioi.mp hp.1
    have hgm_lt : gMinus T u < 3 * T / 4 := by
      by_contra hge; push Not at hge
      have hle := (A_strictMonoOn_Ioc hT).monotoneOn ⟨by linarith, by linarith⟩ ⟨hm.1.1, le_of_lt hm.1.2⟩ hge
      rw [hm.2] at hle; linarith [hu.2]
    have hgp_lt_δ : gPlus T u < δ := by
      by_contra hge; push Not at hge
      have hle := (A_strictAntiOn_Ici hT).antitoneOn (mem_Ici.mpr hT_le_δ) (mem_Ici.mpr (le_trans hT_le_δ hge)) hge
      rw [hp.2] at hle; linarith [hu.1, hA_δ_lt_half]
    have hgap := G_c_gap_ge hδ_pos hδ1 hδ_eta hT hT_le_δ hm.1.1 (le_of_lt (lt_trans hm.1.2 hgp_gt_T)) (le_of_lt hgp_lt_δ)
    unfold G_c at hgap
    rw [hm.2, hp.2] at hgap
    have htdiff : T / 4 ≤ gPlus T u - gMinus T u := by linarith [hgp_gt_T, hgm_lt]
    have hlog_ge : η * T / 8 ≤ Real.log (Q_c c T (gMinus T u) / Q_c c T (gPlus T u)) := by
      rw [Real.log_div (ne_of_gt (Q_c_pos hT hm.1.1)) (ne_of_gt (Q_c_pos hT (lt_trans hT hgp_gt_T)))]
      have h1 : η * T / 8 ≤ (η / 2) * (gPlus T u - gMinus T u) := by
        calc η * T / 8 = (η / 2) * (T / 4) := by ring
          _ ≤ (η / 2) * (gPlus T u - gMinus T u) := mul_le_mul_of_nonneg_left htdiff (by linarith)
      dsimp only [η] at h1 ⊢; linarith
    have hQ_ratio : Real.exp (η * T / 8) ≤ Q_c c T (gMinus T u) / Q_c c T (gPlus T u) := by
      calc Real.exp (η * T / 8)
          ≤ Real.exp (Real.log (Q_c c T (gMinus T u) / Q_c c T (gPlus T u))) := Real.exp_le_exp.mpr hlog_ge
        _ = Q_c c T (gMinus T u) / Q_c c T (gPlus T u) :=
            Real.exp_log (div_pos (Q_c_pos hT hm.1.1) (Q_c_pos hT (lt_trans hT hgp_gt_T)))
    have hQ_diff : Q_c c T (gPlus T u) * (η * T / 8) ≤ Q_c c T (gMinus T u) - Q_c c T (gPlus T u) := by
      have hQp_pos : 0 < Q_c c T (gPlus T u) := Q_c_pos hT (lt_trans hT hgp_gt_T)
      have h1 : Q_c c T (gPlus T u) * Real.exp (η * T / 8) ≤ Q_c c T (gMinus T u) := by
        have := (le_div_iff₀ hQp_pos).mp hQ_ratio
        linarith
      have h2 : 1 + η * T / 8 ≤ Real.exp (η * T / 8) := by linarith [Real.add_one_le_exp (η * T / 8)]
      have h3 : Q_c c T (gPlus T u) * (1 + η * T / 8) ≤ Q_c c T (gPlus T u) * Real.exp (η * T / 8) :=
        mul_le_mul_of_nonneg_left h2 (le_of_lt hQp_pos)
      linarith
    have hQp_lb : T ^ 2 / 16 ≤ Q_c c T (gPlus T u) :=
      sharpness_Q_c_lb hc0 hδ1 hT hgp_gt_T (le_of_lt hgp_lt_δ)
    have hQ_final : T ^ 2 / 16 * (η * T / 8) ≤ Q_c c T (gMinus T u) - Q_c c T (gPlus T u) := by
      have := mul_le_mul_of_nonneg_right hQp_lb (by positivity : 0 ≤ η * T / 8)
      linarith
    have hu_ge : T / 8 ≤ u := le_trans hA_half_lb (le_of_lt hu.1)
    have hu_le : u ≤ T := by
      have hAT_le : A T T ≤ T := by
        unfold A
        have h1 : Real.exp (-y T * T) ≤ 1 := le_of_lt (Real.exp_lt_one_iff.mpr (by
          have : 0 < y T * T := mul_pos (y_pos hT) hT
          linarith))
        have h2 := (one_sub_exp_neg_le_min hT).2.2
        have h3 := (one_sub_exp_neg_le_min hT).1
        calc Real.exp (-y T * T) * (1 - Real.exp (-T)) ≤ 1 * T := mul_le_mul h1 h2 (le_of_lt h3) zero_le_one
          _ = T := one_mul T
      linarith [hu_full.2]
    have hu_pow : min 1 ((8 : ℝ) ^ (1 - κ)) * T ^ (κ - 1) ≤ u ^ (κ - 1) := by
      by_cases hκ1 : 1 ≤ κ
      · have h1 : (T / 8) ^ (κ - 1) ≤ u ^ (κ - 1) := Real.rpow_le_rpow (by positivity) hu_ge (by linarith)
        have h2 : (T / 8) ^ (κ - 1) = (8 : ℝ) ^ (1 - κ) * T ^ (κ - 1) := by
          rw [Real.div_rpow (le_of_lt hT) (by norm_num), div_eq_mul_inv,
            ← Real.rpow_neg (by norm_num : (0 : ℝ) ≤ 8), show -(κ - 1) = 1 - κ by ring, mul_comm]
        have h3 : min 1 ((8 : ℝ) ^ (1 - κ)) * T ^ (κ - 1) ≤ (8 : ℝ) ^ (1 - κ) * T ^ (κ - 1) :=
          mul_le_mul_of_nonneg_right (min_le_right _ _) (le_of_lt (Real.rpow_pos_of_pos hT _))
        linarith
      · push Not at hκ1
        have h1 : T ^ (κ - 1) ≤ u ^ (κ - 1) :=
          Real.rpow_le_rpow_of_nonpos hu_full.1 hu_le (by linarith)
        have h2 : min 1 ((8 : ℝ) ^ (1 - κ)) * T ^ (κ - 1) ≤ 1 * T ^ (κ - 1) :=
          mul_le_mul_of_nonneg_right (min_le_left _ _) (le_of_lt (Real.rpow_pos_of_pos hT _))
        linarith
    exact mul_le_mul hu_pow hQ_final (by positivity) (le_of_lt (Real.rpow_pos_of_pos hu_full.1 _))
  have hwidth : T / 384 ≤ A T (3 * T / 4) - A T (T / 2) := sharpness_width_lb hT hT_le_qtr
  have hconst_int : ∫ _ in Ioo (A T (T / 2)) (A T (3 * T / 4)), h_lb ≤
      ∫ u in Ioo (A T (T / 2)) (A T (3 * T / 4)), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) :=
    MeasureTheory.setIntegral_mono_on (integrableOn_const (by rw [Real.volume_Ioo]; exact ENNReal.ofReal_ne_top))
      (hint_core.mono_set hsub_set) measurableSet_Ioo hpt_lb
  rw [MeasureTheory.setIntegral_const, smul_eq_mul, MeasureTheory.Measure.real, Real.volume_Ioo,
    ENNReal.toReal_ofReal (sub_nonneg.mpr (le_of_lt hA_half_lt_34))] at hconst_int
  have hfinal_core : ((1 / 384) * min 1 ((8 : ℝ) ^ (1 - κ)) * (η / 128)) * T ^ (κ + 3) ≤
      (A T (3 * T / 4) - A T (T / 2)) * h_lb := by
    have hmin_pos : 0 < min (1 : ℝ) ((8 : ℝ) ^ (1 - κ)) := lt_min (by norm_num) (Real.rpow_pos_of_pos (by norm_num) _)
    have h1 : (T / 384) * h_lb ≤ (A T (3 * T / 4) - A T (T / 2)) * h_lb :=
      mul_le_mul_of_nonneg_right hwidth (by dsimp only [h_lb]; positivity)
    have hpow_T : T * T ^ (κ - 1) * T ^ 2 * T = T ^ (κ + 3) := by
      have h1' : T ^ (κ - 1) * T = T ^ κ := by
        conv_lhs => rhs; rw [← Real.rpow_one T]
        rw [← Real.rpow_add hT]; congr 1; ring
      have h2' : T ^ 2 * T = T ^ (3 : ℝ) := by
        have : (3 : ℝ) = ((3 : ℕ) : ℝ) := by norm_num
        rw [this, Real.rpow_natCast]; ring
      calc T * T ^ (κ - 1) * T ^ 2 * T = (T ^ (κ - 1) * T) * (T ^ 2 * T) := by ring
        _ = T ^ κ * T ^ (3 : ℝ) := by rw [h1', h2']
        _ = T ^ (κ + 3) := by rw [← Real.rpow_add hT]
    have hrew : (T / 384) * h_lb = ((1 / 384) * min 1 ((8 : ℝ) ^ (1 - κ)) * (η / 128)) * T ^ (κ + 3) := by
      dsimp only [h_lb]
      calc (T / 384) * (min 1 ((8 : ℝ) ^ (1 - κ)) * T ^ (κ - 1) * (T ^ 2 / 16 * (η * T / 8)))
          = ((1 / 384) * min 1 ((8 : ℝ) ^ (1 - κ)) * (η / 128)) * (T * T ^ (κ - 1) * T ^ 2 * T) := by ring
        _ = ((1 / 384) * min 1 ((8 : ℝ) ^ (1 - κ)) * (η / 128)) * T ^ (κ + 3) := by rw [hpow_T]
    linarith
  dsimp only [η] at hfinal_core
  linarith

/-- For every real `κ > 0` and every `c < 1 / 6`, `J κ (1 - q T) (κ * y T - c) > 0`
for all sufficiently small `T > 0`. -/
private lemma J_pos_at_kyT_sub_c_small_T {κ c : ℝ} (hκ : 0 < κ) (hc : c < 1 / 6) :
    ∃ T₀ > 0, ∀ T ∈ Ioo (0 : ℝ) T₀, 0 < κ * y T - c ∧ 0 < J κ (1 - q T) (κ * y T - c) := by
  by_cases hc0 : c ≤ 0
  · refine ⟨1, by norm_num, fun T hT => ?_⟩
    have hky : 0 < κ * y T := mul_pos hκ (y_pos hT.1)
    have hx : 0 < κ * y T - c := by linarith
    refine ⟨hx, ?_⟩
    rcases eq_or_lt_of_le hc0 with rfl | hc_neg
    · simpa using J_pos_at_kyT hκ hT.1
    · have h1 := J_pos_at_kyT hκ hT.1
      have h2 := J_tilt_x_ineq hκ hT.1 hky (show κ * y T < κ * y T - c by linarith)
      exact pos_of_mul_pos_right (lt_trans h1 h2) (le_of_lt (Real.exp_pos _))
  · push Not at hc0
    let η : ℝ := 1 / 6 - c
    have hη : 0 < η := sub_pos.mpr hc
    let δ : ℝ := min (1 / 4) (η / 2)
    have hδ_pos : 0 < δ := lt_min (by norm_num) (by positivity)
    have hδ1 : δ ≤ 1 / 4 := min_le_left _ _
    have hδ_eta : δ ≤ η / 2 := min_le_right _ _
    let C_core : ℝ := (1 / 384) * min 1 ((8 : ℝ) ^ (1 - κ)) * (η / 128)
    have hC_core_pos : 0 < C_core := by
      have hmin : 0 < min (1 : ℝ) ((8 : ℝ) ^ (1 - κ)) := lt_min (by norm_num) (Real.rpow_pos_of_pos (by norm_num) _)
      dsimp only [C_core]; positivity
    let eps_lim : ℝ := (κ * δ ^ 2 * C_core / 2) * (κ * δ / 2) ^ (κ + 2)
    have heps_lim_pos : 0 < eps_lim := by
      have h1 : 0 < (κ * δ / 2) ^ (κ + 2) := Real.rpow_pos_of_pos (by positivity) _
      dsimp only [eps_lim]; positivity
    have hlim_zero : Tendsto (fun s : ℝ => s ^ (κ + 2) / Real.exp s) atTop (𝓝 0) :=
      (isLittleO_rpow_exp_atTop (κ + 2)).tendsto_div_nhds_zero
    obtain ⟨S1, hS1⟩ := eventually_atTop.mp (hlim_zero.eventually (Iio_mem_nhds heps_lim_pos))
    let S0 : ℝ := max 1 S1
    have hS0_pos : 0 < S0 := lt_of_lt_of_le (by norm_num) (le_max_left _ _)
    let T0 : ℝ := min (δ / 4) (min (δ ^ 2 / 64) (min (κ / (4 * c)) (κ * δ / (2 * S0))))
    have hT0_pos : 0 < T0 := lt_min (by positivity) (lt_min (by positivity) (lt_min (by positivity) (by positivity)))
    refine ⟨T0, hT0_pos, fun T hT_mem => ?_⟩
    have hT : 0 < T := hT_mem.1
    have hT_δ4 : T < δ / 4 := lt_of_lt_of_le hT_mem.2 (min_le_left _ _)
    have hT_δ2 : T < δ ^ 2 / 64 := lt_of_lt_of_le hT_mem.2 (le_trans (min_le_right _ _) (min_le_left _ _))
    have hT_κc : T < κ / (4 * c) := lt_of_lt_of_le hT_mem.2 (le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (min_le_left _ _)))
    have hT_S0 : T < κ * δ / (2 * S0) := lt_of_lt_of_le hT_mem.2 (le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (min_le_right _ _)))
    have hT_le_δ : T ≤ δ := by linarith
    have hT_le_qtr : T ≤ 1 / 4 := by linarith
    have hq_lb : 3 / 4 < q T := by
      have h4 := q_gt_quartic hT
      have hT2 : T ^ 2 ≤ 1 / 16 := by nlinarith
      nlinarith
    have hyT_lb : 3 / (4 * T) < y T := by
      have hy_eq : y T = q T / T := by unfold q; field_simp [ne_of_gt hT]
      rw [hy_eq, div_lt_div_iff₀ (by positivity) hT]
      nlinarith
    have hx_lb : κ / (2 * T) < κ * y T - c := by
      have h1 : c < κ / (4 * T) := by
        have := (lt_div_iff₀ (by positivity : 0 < 4 * c)).mp hT_κc
        rw [lt_div_iff₀ (by positivity : 0 < 4 * T)]; linarith
      have h2 : 3 * κ / (4 * T) < κ * y T := by
        have := mul_lt_mul_of_pos_left hyT_lb hκ
        linarith [show κ * (3 / (4 * T)) = 3 * κ / (4 * T) by ring]
      have h3 : 3 * κ / (4 * T) - κ / (4 * T) = κ / (2 * T) := by ring
      linarith
    have hx_pos : 0 < κ * y T - c := lt_trans (by positivity) hx_lb
    refine ⟨hx_pos, ?_⟩
    obtain ⟨hint_lo, hint_hi, hpair⟩ := J_level_set_pairing (c := c) hκ hT hx_pos
    have hA_half_lb : T / 8 ≤ A T (T / 2) := by
      unfold A
      have hq1 : q T < 1 := q_lt_one hT
      have hexp_ge : 1 / 2 ≤ Real.exp (-y T * (T / 2)) := by
        have harg : -1 / 2 ≤ -y T * (T / 2) := by
          have : y T * T = q T := by unfold q; ring
          nlinarith
        linarith [Real.add_one_le_exp (-y T * (T / 2))]
      have h1e_ge : T / 4 ≤ 1 - Real.exp (-(T / 2)) := by
        have := one_sub_exp_neg_ge_half (z := T / 2) (by linarith) (by linarith)
        linarith
      nlinarith
    have hA_δ_lt_half : A T δ < A T (T / 2) := by
      have hA_δ_ub : A T δ ≤ Real.exp (-(δ / (2 * T))) := by
        unfold A
        have hle1 : 1 - Real.exp (-δ) ≤ 1 := (one_sub_exp_neg_le_min hδ_pos).2.1
        have h1 : A T δ ≤ Real.exp (-y T * δ) := mul_le_of_le_one_right (le_of_lt (Real.exp_pos _)) hle1
        have h2 : -y T * δ ≤ -(δ / (2 * T)) := by
          have : 1 / (2 * T) < y T := lt_trans (by rw [div_lt_div_iff₀ (by positivity) (by positivity)]; linarith) hyT_lb
          have := mul_lt_mul_of_pos_right this hδ_pos
          linarith [show 1 / (2 * T) * δ = δ / (2 * T) by ring]
        exact le_trans h1 (Real.exp_le_exp.mpr h2)
      have hexp_ub : Real.exp (-(δ / (2 * T))) < T / 8 := by
        have hq := exp_lower_quad (u := δ / (2 * T)) (by positivity)
        have hpos_e : 0 < Real.exp (δ / (2 * T)) := Real.exp_pos _
        have hge : δ ^ 2 / (8 * T ^ 2) < Real.exp (δ / (2 * T)) := by
          have : (δ / (2 * T)) ^ 2 / 2 = δ ^ 2 / (8 * T ^ 2) := by ring
          linarith [show 0 < 1 + δ / (2 * T) by positivity]
        rw [Real.exp_neg, inv_lt_iff_one_lt_mul₀ hpos_e]
        have hmul := mul_lt_mul_of_pos_left hge (by positivity : 0 < T / 8)
        have hprod : T / 8 * (δ ^ 2 / (8 * T ^ 2)) = δ ^ 2 / (64 * T) := by field_simp [ne_of_gt hT]; ring
        have hgt1 : 1 < δ ^ 2 / (64 * T) := by
          rw [one_lt_div (by positivity)]
          linarith [show 64 * T < δ ^ 2 by linarith]
        linarith
      linarith
    have hA_δ_pos : 0 < A T δ := A_pos hδ_pos
    have hA_δ_lt_T : A T δ < A T T :=
      lt_trans hA_δ_lt_half (A_strictMonoOn_Ioc hT ⟨by linarith, by linarith⟩ ⟨hT, le_rfl⟩ (by linarith))
    have hint_diff : IntegrableOn (fun u => u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u))) (Ioo 0 (A T T)) volume := by
      refine MeasureTheory.IntegrableOn.congr_fun (hint_lo.sub hint_hi) (fun u _ => ?_) measurableSet_Ioo
      dsimp only [Pi.sub_apply]; ring
    have hae_u : Ioo (0 : ℝ) (A T T) =ᵐ[volume] (Ioo 0 (A T δ) ∪ Ioo (A T δ) (A T T) : Set ℝ) := by
      have h1 : Ioo (0 : ℝ) (A T T) = Ioc 0 (A T δ) ∪ Ioo (A T δ) (A T T) :=
        (Set.Ioc_union_Ioo_eq_Ioo (le_of_lt hA_δ_pos) hA_δ_lt_T).symm
      rw [h1]
      exact Filter.EventuallyEq.union MeasureTheory.Ioo_ae_eq_Ioc.symm Filter.EventuallyEq.rfl
    have hJ_split : J κ (1 - q T) (κ * y T - c) =
        (∫ u in Ioo (0 : ℝ) (A T δ), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u))) +
        (∫ u in Ioo (A T δ) (A T T), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u))) := by
      rw [hpair, MeasureTheory.setIntegral_congr_set hae_u]
      exact MeasureTheory.setIntegral_union
        (Set.disjoint_left.mpr (fun u hu1 hu2 => not_lt_of_gt hu1.2 hu2.1))
        measurableSet_Ioo
        (hint_diff.mono_set (fun u hu => ⟨hu.1, lt_trans hu.2 hA_δ_lt_T⟩))
        (hint_diff.mono_set (fun u hu => ⟨lt_trans hA_δ_pos hu.1, hu.2⟩))
    have htail_ge := sharpness_tail_bound hκ hT hδ_pos hδ1 hT_le_δ hA_δ_lt_T hx_lb hint_lo hint_hi
    have hcore_ge : C_core * T ^ (κ + 3) ≤
        ∫ u in Ioo (A T δ) (A T T), u ^ (κ - 1) * (Q_c c T (gMinus T u) - Q_c c T (gPlus T u)) :=
      sharpness_core_bound hc0 hc hδ_pos hδ1 hδ_eta hT hT_le_δ hT_le_qtr hA_half_lb hA_δ_lt_half hint_diff
    let s : ℝ := κ * δ / (2 * T)
    have hs_ge : S0 ≤ s := by
      dsimp only [s]
      rw [le_div_iff₀ (by positivity)]
      have := (lt_div_iff₀ (by positivity : 0 < 2 * S0)).mp hT_S0
      linarith
    have hs_lt : s ^ (κ + 2) / Real.exp s < eps_lim := hS1 s (le_trans (le_max_right 1 S1) hs_ge)
    have htail_lt_core : 2 * T / (κ * δ ^ 2) * Real.exp (-(κ * δ / (2 * T))) < C_core * T ^ (κ + 3) := by
      have hs_pos : 0 < s := lt_of_lt_of_le hS0_pos hs_ge
      have hpow_rew : T ^ (κ + 2) * s ^ (κ + 2) = (κ * δ / 2) ^ (κ + 2) := by
        rw [← Real.mul_rpow (le_of_lt hT) (le_of_lt hs_pos)]
        congr 1; dsimp only [s]; field_simp [ne_of_gt hT]
      have hT_pow_split : T ^ (κ + 3) = T * T ^ (κ + 2) := by
        conv_rhs => lhs; rw [← Real.rpow_one T]
        rw [← Real.rpow_add hT]; congr 1; ring
      have hexp_pos : 0 < Real.exp s := Real.exp_pos s
      have h1 : s ^ (κ + 2) < eps_lim * Real.exp s := (div_lt_iff₀ hexp_pos).mp hs_lt
      have h2 : T ^ (κ + 2) * s ^ (κ + 2) < T ^ (κ + 2) * (eps_lim * Real.exp s) :=
        mul_lt_mul_of_pos_left h1 (Real.rpow_pos_of_pos hT _)
      rw [hpow_rew] at h2
      dsimp only [eps_lim] at h2
      have h3 : 1 < T ^ (κ + 2) * (κ * δ ^ 2 * C_core / 2) * Real.exp s := by
        have hfac : 0 < (κ * δ / 2) ^ (κ + 2) := Real.rpow_pos_of_pos (by positivity) _
        have hrew2 : T ^ (κ + 2) * ((κ * δ ^ 2 * C_core / 2) * (κ * δ / 2) ^ (κ + 2) * Real.exp s) =
            (κ * δ / 2) ^ (κ + 2) * (T ^ (κ + 2) * (κ * δ ^ 2 * C_core / 2) * Real.exp s) := by ring
        rw [hrew2] at h2
        exact (lt_mul_iff_one_lt_right hfac).mp (by linarith)
      have h4 : 2 * T / (κ * δ ^ 2) * Real.exp (-s) < C_core * (T * T ^ (κ + 2)) := by
        rw [Real.exp_neg]
        have hmul := mul_lt_mul_of_pos_left h3 (show 0 < 2 * T / (κ * δ ^ 2) * (Real.exp s)⁻¹ by positivity)
        have hcancel : 2 * T / (κ * δ ^ 2) * (Real.exp s)⁻¹ * (T ^ (κ + 2) * (κ * δ ^ 2 * C_core / 2) * Real.exp s) =
            C_core * (T * T ^ (κ + 2)) := by
          field_simp [ne_of_gt hκ, ne_of_gt hδ_pos, ne_of_gt hexp_pos]
        linarith
      rw [hT_pow_split]
      exact h4
    linarith

/-- Sharpness of `1 / 6` for all real orders `κ > 0`: for every `c < 1 / 6`,
for all sufficiently small `T > 0`, the unique positive root `X` of `J κ (1 - q T)`
satisfies `c < κ * y T - X`. -/
theorem sharpness_one_sixth_real_k {κ c : ℝ} (hκ : 0 < κ) (hc : c < 1 / 6) :
    ∃ T₀ > 0, ∀ T ∈ Ioo (0 : ℝ) T₀, ∀ X > 0, J κ (1 - q T) X = 0 → c < κ * y T - X := by
  obtain ⟨T₀, hT₀, hpos⟩ := J_pos_at_kyT_sub_c_small_T hκ hc
  refine ⟨T₀, hT₀, fun T hT X hX hJX => ?_⟩
  obtain ⟨hx_pos, hJ_pos⟩ := hpos T hT
  by_contra hle; push Not at hle
  have hX_ge : κ * y T - c ≤ X := by linarith
  rcases eq_or_lt_of_le hX_ge with hEq | hlt
  · rw [← hEq] at hJX; linarith
  · have := J_tilt_x_ineq hκ hT.1 hx_pos hlt
    rw [hJX, mul_zero] at this
    linarith

/-- Sharpness of `1 / 6` for all integer orders `k ≥ 1`: for every `c < 1 / 6`,
for all sufficiently small `T > 0`, the unique positive root `X` of `D k (1 - q T)`
satisfies `c < k / (exp T - 1) - X`. -/
theorem sharpness_one_sixth_nat_k {k : ℕ} {c : ℝ} (hk : 1 ≤ k) (hc : c < 1 / 6) :
    ∃ T₀ > 0, ∀ T ∈ Ioo (0 : ℝ) T₀, ∀ X > 0, D k (1 - q T) X = 0 → c < (k : ℝ) * y T - X := by
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hk)
  obtain ⟨T₀, hT₀, hsharp⟩ := sharpness_one_sixth_real_k hk_pos hc
  refine ⟨T₀, hT₀, fun T hT X hX hDX => ?_⟩
  have hγ0 : 0 < 1 - q T := sub_pos.mpr (q_lt_one hT.1)
  have hJX : J (k : ℝ) (1 - q T) X = 0 := by
    rw [← Gamma_mul_D_eq_J hk hγ0 hX, hDX, mul_zero]
  exact hsharp T hT X hX hJX

/-- Limit formulation of sharpness: for every `k ≥ 1`, any root selector `X_seq T` with
`D k (1 - q T) (X_seq T) = 0` satisfies `(k : ℝ) * y T - X_seq T → 1 / 6` as `T → 0⁺`. -/
theorem gap_tendsto_one_sixth_nat_k {k : ℕ} (hk : 1 ≤ k) {X_seq : ℝ → ℝ}
    (hroot : ∀ T > 0, 0 < X_seq T ∧ D k (1 - q T) (X_seq T) = 0) :
    Tendsto (fun T : ℝ => (k : ℝ) * y T - X_seq T) (𝓝[>] 0) (𝓝 (1 / 6)) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  obtain ⟨T₀, hT₀, hsharp⟩ := sharpness_one_sixth_nat_k hk (show 1 / 6 - ε < 1 / 6 by linarith)
  have hmem : Ioo (0 : ℝ) T₀ ∈ 𝓝[>] (0 : ℝ) := Ioo_mem_nhdsGT hT₀
  filter_upwards [hmem] with T hT
  obtain ⟨hX_pos, hDX⟩ := hroot T hT.1
  have hgt : 1 / 6 - ε < (k : ℝ) * y T - X_seq T := hsharp T hT (X_seq T) hX_pos hDX
  obtain ⟨X0, ⟨_, _, hDneg, hDpos, hlo, _⟩, _⟩ := sharp_location_nat_k hk hT.1 (γ := 1 - q T) (by ring)
  have hX_eq : X_seq T = X0 := by
    rcases lt_trichotomy (X_seq T) X0 with hlt | heq | hgt'
    · linarith [hDneg (X_seq T) hX_pos hlt]
    · exact heq
    · linarith [hDpos (X_seq T) hX_pos hgt']
  have hlt : (k : ℝ) * y T - X_seq T < 1 / 6 := by rw [hX_eq]; linarith
  rw [Real.dist_eq, abs_lt]
  constructor <;> linarith

end LuriaAllOrderSharp
```
