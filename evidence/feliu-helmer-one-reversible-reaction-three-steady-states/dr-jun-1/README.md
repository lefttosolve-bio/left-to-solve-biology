# Feliu-Helmer Conjecture 4.1 (network (30)): complete sharp bound of 3 for ALL n = 2 networks (unbounded exponents) and ALL same-sign networks in every dimension n >= 1

Problem: https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states

**Claim (`claim.json` is `["3", "3"]`).** For **every** fully open network (30) with:
1. **$n = 2$ species and arbitrary nonnegative integer exponent vectors** $a = (a_1, a_2), b = (b_1, b_2) \in \mathbb{Z}_{\ge 0}^2$ with $a_1 \ne b_1, a_2 \ne b_2$ (no upper bound $M$ on the exponents), **or**
2. **any dimension $n \ge 1$ with same-sign stoichiometry** ($b_i > a_i$ for all $i = 1, \dots, n$, or symmetrically $a_i > b_i$ for all $i$),

and for **every** choice of positive rate constants $\ell_1, \ell_2, c_i, \kappa_i > 0$, network (30) has **at most 3 positive steady states** across the entire positive orthant $\mathbb{R}_{>0}^n$ (including both signs of the net reaction flux $R = \ell_1 x^a - \ell_2 x^b$). Moreover, **3 positive steady states are attained** in both the same-sign and mixed-sign subfamilies (certified by exact Sturm sequences and pairwise-disjoint positive rational brackets in `run.py`). Thus the sharp maximum over this entire infinite family is **exactly 3**.

This strictly extends open certified PR #182 (`Zjjj10-1`, which settled $n = 2$ with entries $\le 3$, i.e. 144 finite pairs, via rate-uniform Descartes bounds and one bespoke argument for $(2,2) \to (3,3)$, and checked $R \ge 0$ in `build_F`) to **all $n = 2$ pairs with unbounded exponents ($M = \infty$) and all same-sign networks in every dimension $n \ge 1$**, covering both $R > 0$ and $R < 0$ uniformly. (For completeness, we note the independent Lean 4 full-conjecture work by `@RossRichardson` in desk notes `#1169/#1185/#1195` and statement PR `#239` by `@darbybailey`, which targets the separate Lean route once the catalogue contract is updated; this contribution fulfills the operative `certified` contract directly with a completely elementary Descartes/Rolle + convexity proof.)

---

## 1. Exact Bijective Univariate Reduction (Full Positive Orthant $\mathbb{R}_{>0}^n$)

Let $d_i = b_i - a_i \ne 0$ for $i = 1, \dots, n$, and let $R = \ell_1 x^a - \ell_2 x^b \in \mathbb{R}$. The steady-state equations $(b_i - a_i)(\ell_1 x^a - \ell_2 x^b) - c_i x_i + \kappa_i = 0$ give
$$x_i = \frac{\kappa_i + d_i R}{c_i} = \frac{\kappa_i}{c_i}(1 + \alpha_i R), \qquad \alpha_i := \frac{d_i}{\kappa_i} \ne 0.$$
Thus $x \in \mathbb{R}_{>0}^n$ iff $R$ lies in the open admissible interval $I := \{R \in \mathbb{R} : 1 + \alpha_i R > 0 \text{ for all } i\}$, which always contains $0$. Setting $y_i(R) := 1 + \alpha_i R > 0$, $L_1 := \ell_1 \prod_i (\kappa_i / c_i)^{a_i} > 0$, and $L_2 := \ell_2 \prod_i (\kappa_i / c_i)^{b_i} > 0$, positive steady states correspond **bijectively** to roots $R \in I$ of
$$L_1 \prod_{i=1}^n y_i(R)^{a_i} - L_2 \prod_{i=1}^n y_i(R)^{b_i} = R.$$

---

## 2. Proof for ALL Same-Sign Networks in EVERY Dimension $n \ge 1$

By swapping $(a, \ell_1) \leftrightarrow (b, \ell_2)$ if needed, assume $d_i = b_i - a_i \ge 1$ for all $i = 1, \dots, n$. Then $\alpha_i > 0$ for all $i$, and $I = (R_{\min}, +\infty)$ where $R_{\min} = -\min_i (1/\alpha_i) < 0$. Dividing by $u(R) := \prod_{i=1}^n y_i(R)^{a_i} > 0$ on $I$ yields $H(R) = L_1$, where
$$H(R) := L_2 \prod_{i=1}^n (1 + \alpha_i R)^{d_i} + R \prod_{i=1}^n (1 + \alpha_i R)^{-a_i}.$$
Differentiating and multiplying by $u(R) > 0$ gives $g(R) := u(R) H'(R) = T_1(R) + 1 - \psi(R)$, where
$$T_1(R) := L_2 \sum_{j=1}^n d_j \alpha_j (1 + \alpha_j R)^{b_j - 1} \prod_{i \ne j} (1 + \alpha_i R)^{b_i}, \qquad \psi(R) := \sum_{i=1}^n \frac{a_i \alpha_i R}{1 + \alpha_i R}.$$
Since $u(R) > 0$ on $I$, $H'(R)$ and $g(R)$ have identical zeros on $I$:
- **On $(R_{\min}, 0]$:** Every $y_i > 0$, so $T_1(R) > 0$, while $R \le 0$ and $a_i \alpha_i \ge 0$ imply $\psi(R) \le 0$. Hence $g(R) > 1 > 0$, so $H'(R)$ has **no zeros** on $(R_{\min}, 0]$.
- **On $(0, +\infty)$:** If $a = 0$, then $\psi \equiv 0$, so $g(R) > 1 > 0$ on all of $I$ (at most 1 steady state). If $a \ne 0$, every $b_j - 1 \ge 0$ and $b_i \ge 1$ is a nonnegative integer and $\alpha_i > 0$, so $T_1(R)$ is a polynomial in $R$ with nonnegative coefficients, giving $T_1''(R) \ge 0$ for all $R > 0$. Meanwhile,
  $$\psi''(R) = -2 \sum_{i=1}^n \frac{a_i \alpha_i^2}{(1 + \alpha_i R)^3} < 0 \qquad \forall R > 0.$$
  Hence $g''(R) = T_1''(R) - \psi''(R) > 0$ strictly on $(0, +\infty)$. Being strictly convex on $(0, +\infty)$, $g$ has **at most 2 zeros** in $(0, +\infty)$.

Therefore $H'(R)$ has at most 2 zeros on the entire interval $I = (R_{\min}, +\infty)$. By Rolle's theorem, $H(R) = L_1$ has **at most 3 roots** in $I$.

---

## 3. Proof for ALL Mixed-Sign $n = 2$ Networks (Unbounded Exponents)

By swapping species if needed, assume $d_1 = b_1 - a_1 \ge 1$ and $e_2 = a_2 - b_2 = -d_2 \ge 1$ (so $b_1 \ge 1, a_2 \ge 1, a_1 \ge 0, b_2 \ge 0$). Let $\alpha_1 = d_1 / \kappa_1 > 0$, $\beta_2 = e_2 / \kappa_2 > 0$, $W = \alpha_1^{-1} + \beta_2^{-1} > 0$, and $s_0 = \alpha_1^{-1} / W \in (0, 1)$. The affine bijection $s = (R + \alpha_1^{-1}) / W$ maps $I = (-\alpha_1^{-1}, \beta_2^{-1})$ onto $(0, 1)$ with $y_1 = \alpha_1 W s$, $y_2 = \beta_2 W (1 - s)$, $R = W(s - s_0)$, and transforms the steady-state equation into
$$C_1 s^{a_1} (1 - s)^{a_2} - C_2 s^{b_1} (1 - s)^{b_2} = s - s_0, \qquad s \in (0, 1),$$
with $C_1, C_2 > 0$. Set $s_m := \frac{a_1}{a_1 + a_2} \in [0, 1)$ and $s_* := \frac{b_1}{b_1 + b_2} \in (0, 1]$. Note that $s_* - s_m = \frac{b_1 a_2 - a_1 b_2}{(a_1+a_2)(b_1+b_2)} = \frac{a_1 e_2 + d_1 b_2 + d_1 e_2}{(a_1+a_2)(b_1+b_2)} > 0$, so $0 \le s_m < s_* \le 1$.

Dividing by $s^{a_1}(1 - s)^{a_2} > 0$ gives $G(s) = C_1$, where
$$G(s) := C_2 \frac{s^{d_1}}{(1 - s)^{e_2}} + \frac{s - s_0}{s^{a_1}(1 - s)^{a_2}}, \qquad s^{a_1+1}(1-s)^{a_2+1} G'(s) = C_2 s^{b_1}(1-s)^{b_2}\big(d_1(1-s) + e_2 s\big) + Q_2(s),$$
and $Q_2(s) := s(1-s) - (s - s_0)(a_1(1-s) - a_2 s) = s(1-s) - (s - s_0)(a_1+a_2)(s_m - s)$. There are three exhaustive cases for $s_0 \in (0, 1)$:

### Case A: $s_m \le s_0 \le s_*$ (at most 1 positive steady state)
For any critical point $c \in (0, 1)$ of $G$, we have $Q_2(c) < 0$, which forces $(c - s_0)(s_m - c) > 0$, hence $c \in (s_m, s_0) \subseteq (s_m, s_*)$. Substituting $C_2 c^{b_1}(1-c)^{b_2} = -Q_2(c) / (d_1(1-c) + e_2 c)$ into $G(c)$ yields the exact identity (machine-verified in `run.py`):
$$G(c) = \frac{-c(1-c) + (c - s_0)\big(b_1(1-c) - b_2 c\big)}{c^{a_1}(1-c)^{a_2}\big(d_1(1-c) + e_2 c\big)}.$$
Since $c < s_0 \le s_*$, we have $c - s_0 < 0$ and $b_1(1-c) - b_2 c = (b_1+b_2)(s_* - c) > 0$, so **$G(c) < 0$ at every critical point $c \in (0, 1)$**. Meanwhile $\lim_{s \to 0^+} G(s) < 0$. If $0 < r_1 < r_2 < 1$ both satisfied $G(r_1) = G(r_2) = C_1 > 0$, then $G$ attains its maximum on $(0, r_2]$ at some $c \in (0, r_2]$ with $G(c) \ge C_1 > 0$; either $c < r_2$ (forcing $G'(c) = 0$) or $c = r_2$ (making $r_1$ a local maximum with $G'(r_1) = 0$), contradicting $G < 0$ at all critical points. Thus $G(s) = C_1$ has at most 1 root in $(0, 1)$.

### Case B: $0 < s_0 < s_m$ (at most 3 positive steady states via exact Descartes' rule)
Note $s_m > s_0 > 0$ forces $a_1 \ge 1$, hence $b_1 \ge 2$ and $K := b_1 + b_2 - 1 \ge 1$. Under the bijection $u = \frac{s}{1 - s} \in (0, +\infty)$, $G'(s) = 0$ is equivalent to $F_1(u) = 0$, where
$$F_1(u) := C_2 u^{b_1}(d_1 + e_2 u) + (1 + u)^K (q_0 + q_1 u + q_2 u^2),$$
with $q_0 = s_0 a_1 > 0$, $q_1 = 1 - (1 - s_0) a_1 - s_0 a_2$, and $q_2 = (1 - s_0) a_2 > 0$. Writing $(1+u)^K(q_0 + q_1 u + q_2 u^2) = \sum_{k=0}^{K+2} r_k u^k$, each coefficient satisfies the exact identity
$$r_k = \frac{K!}{k!(K+2-k)!} B(k), \qquad B(k) := (K+2-k)(K+1-k) q_0 + k(K+2-k) q_1 + k(k-1) q_2.$$
As a quadratic in $k$, $B(k)$ has strictly positive leading coefficient $q_0 - q_1 + q_2 = a_1 + a_2 - 1 \ge 1 > 0$, with $B(0) > 0$ and $B(K+2) > 0$. Hence the indices $k$ with $r_k < 0$ form a single contiguous interval (possibly empty), so $(r_0, \dots, r_{K+2})$ has **at most 2 sign changes**.

Moreover, $B(b_1)$ and $B(b_1 + 1)$ are affine in $s_0$. Writing $d_1 = 1 + \tilde{d}_1$ and $e_2 = 1 + \tilde{e}_2$ ($\tilde{d}_1, \tilde{e}_2 \in \mathbb{Z}_{\ge 0}$), exact multivariate expansion in `run.py` proves that all four endpoint polynomials
$$B(b_1)\big|_{s_0 = 0}, \quad B(b_1+1)\big|_{s_0 = 0}, \quad (a_1+a_2) B(b_1)\big|_{s_0 = s_m}, \quad (a_1+a_2) B(b_1+1)\big|_{s_0 = s_m}$$
have **every monomial coefficient strictly positive** in $(a_1, b_2, \tilde{d}_1, \tilde{e}_2) \in \mathbb{Z}_{\ge 0}^4$, with constant terms $1, 2, 1, 2$ respectively! By linearity in $s_0 \in (0, s_m)$, both $r_{b_1} > 0$ and $r_{b_1 + 1} > 0$ hold unconditionally. Because $B(k)$ is convex, the negative block of $(r_k)$ cannot straddle $\{b_1, b_1+1\}$. Adding the positive terms $C_2 d_1 u^{b_1} + C_2 e_2 u^{b_1+1}$ preserves the sign of every coefficient of $F_1(u)$, so $F_1(u)$ has **at most 2 sign changes**. By Descartes' rule of signs, $F_1$ has at most 2 positive roots, so $G'$ has at most 2 zeros in $(0, 1)$, and by Rolle's theorem $G(s) = C_1$ has **at most 3 roots** in $(0, 1)$.

### Case C: $s_* < s_0 < 1$ (reduces to Case B by reversibility)
The exact involution $(\tilde{s}, \tilde{s}_0, \tilde{a}_1, \tilde{a}_2, \tilde{b}_1, \tilde{b}_2, \tilde{C}_1, \tilde{C}_2) := (1 - s, 1 - s_0, b_2, b_1, a_2, a_1, C_2, C_1)$ preserves the equation and satisfies $\tilde{b}_1 - \tilde{a}_1 = e_2 \ge 1$, $\tilde{a}_2 - \tilde{b}_2 = d_1 \ge 1$, and $\tilde{s}_m = 1 - s_*$. Thus $s_* < s_0 < 1 \iff 0 < \tilde{s}_0 < \tilde{s}_m$, reducing immediately to Case B.

---

## 4. Exact Attainment Witnesses and What `run.py` Checks

`run.py` uses only the Python standard library and exact integer/rational arithmetic (zero floats, runtime `< 0.2 s`):
1. Verifies all exact multivariate integer polynomial identities of the mixed-sign $n = 2$ proof, including the strict positivity of all `15 + 17 + 28 + 31 = 91` monomial coefficients of $B(b_1), B(b_1+1)$ at $s_0 \in \{0, s_m\}$ (valid for all $a_1, b_2 \ge 0, d_1, e_2 \ge 1$) and the binomial-to-$B(k)$ identity for $K = 1, \dots, 20$.
2. Verifies the exact same-sign derivative identity $u(R) H'(R) = T_1(R) + 1 - \psi(R)$, positivity of $T_1$, and $\psi''(R) < 0$ across multi-species examples $n = 1, \dots, 4$.
3. Cross-checks all `12,100` ordered $n = 2$ exponent pairs with entries $\le 10$ directly.
4. Certifies **3 positive steady states** by exact rational Sturm counting over the **entire** admissible interval $I$ plus 3 pairwise-disjoint opposite-sign rational brackets (checked directly against the original coordinate equations of network (30)) for both:
   - **Same-sign** (`a=(0,2), b=(1,3)`, rates `(12,6,14,8,3,1)`, from PR #62 / #182), and
   - **Mixed-sign** (`a=(2,1), b=(3,0)`, rates `(326,20,100,100,10,90)`, new explicit integer-rate witness).

## 5. Scope & What Remains

This contribution proves the sharp bound `["3", "3"]` for every $n = 2$ network (unbounded exponents) and every same-sign network in all dimensions $n \ge 1$. Under the operative `certified` contract, mixed-sign networks in dimensions $n \ge 3$ are not covered by this elementary proof (a full-conjecture Lean 4 formalization is being pursued separately on the Lean route).
