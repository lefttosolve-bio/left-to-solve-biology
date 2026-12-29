# Birth–death reducer existence and complete classification of weighted 4-vertex paths $P_4$

## Summary

This contribution certifies the exact interval `["1", "1"]` for `bd-reducers-of-fixation-exist` (uniform single-mutant initialization under Birth–death updating) and proves a new sharp classification of all real-weighted 4-vertex paths $P_4$ as Birth–death reducers of fixation.

- **Part 1 (Certified existence witness, no priority claim):** Independently rebuilds the full $2^4 = 16$-state labelled Birth–death Markov chain for the 4-vertex integer-weighted complete graph $K_4$ with $w(A_0, A_1) = 3$, $w(B_0, B_1) = 25$, and $w(A_i, B_j) = 15$ (first exhibited in merged PR `#17`, `sobrien032-1`). Exact fraction-free Bareiss elimination over $\mathbb{Z}[r]$ recovers $\Phi_G(r) = A(r)/B(r)$ directly from the 14 transient equations, certifies the gap identity
  $$\Phi_0(r) - \Phi_G(r) = \frac{6r^3(r-1)^2(1+7r^2)}{(1+r^2)B(r)} > 0 \qquad (r > 0,\; r \ne 1)$$
  with every coefficient of $B(r)$ strictly positive, and cross-checks $\Phi_G(r)$ against independent exact `fractions.Fraction` solves at 25 positive rationals. Earlier existence and 4-vertex results include `#17` (`sobrien032-1`), `#164` (`mt211211`), `#284` (`green87945`), and `#1360` (`Alex-Bouchet`, which classified real-weighted 3-leaf stars $K_{1,3}$). This submission makes no priority claim for existence.

- **Part 2 (New theorem — sharp classification of weighted 4-vertex paths $P_4$):** Together with $K_{1,3}$, the path $P_4$ ($0 - 1 - 2 - 3$) is the other 4-vertex tree. Normalize its positive real edge weights $(a, b, c)$ to $(a, 1, c)$ by scale invariance, and set
  $$p = \frac{a}{a + 1} \in (0, 1), \qquad q = \frac{c}{c + 1} \in (0, 1).$$
  By path-reversal symmetry $(0, 1, 2, 3) \leftrightarrow (3, 2, 1, 0)$, assume without loss of generality that $0 < a \le c$, i.e., $0 < p \le q < 1$.

  **Theorem.** *Among all positively weighted 4-vertex paths $P_4$ with $0 < p \le q < 1$:*
  1. *(Symbolic gap factorization)* The full 14-transient-state Birth–death chain satisfies the exact rational-function identity
     $$\Phi_0(r) - \Phi_{P_4}(r) = \frac{r^3(r - 1)\bigl(A(p, q) + (r - 1)S(p, q, r)\bigr)}{4(r + 1)(r^2 + 1) D_1(p, q, r) D_2(p, q, r) D_3(p, q, r)},$$
     where $A(p, q) \in \mathbb{Z}[p, q]$ has bidegree $(6, 6)$, $S(p, q, r) = \sum_{j=0}^5 c_j(p, q) r^j \in \mathbb{Z}[p, q, r]$ has degree $5$ in $r$, and after substituting $p = a/(a+1), q = c/(c+1)$ and clearing $(a+1)^2(c+1)^2$, the three factors $-D_1$, $-D_2$, $D_3$ have $12, 12, 34$ strictly positive integer terms respectively. Hence the denominator is strictly positive for all $a, c, r > 0$.
  2. *(No symmetric $P_4$ reducer)* Along the diagonal $p = q$ ($a = c$),
     $$A(p, p) = 32 p^3 (p - 3)^2 (p - 1)^3 (p + 1) < 0 \qquad \forall\, p \in (0, 1),$$
     so no symmetric weighted $P_4$ is tangent to $\Phi_0$ at $r = 1$, and none is a Bd reducer.
  3. *(Unique tangency branch)* For every $p \in (0, 1)$, $A(p, p) < 0 < A(p, 1) = -2(p-3)(p-1)^2(3p+5)(3p^2+2p+3)$, and $\operatorname{Disc}_q(A) \in \mathbb{Z}[p]$ has no real roots in $(0, 1)$. Thus $A(p, q) = 0$ defines a unique real-analytic branch $q = q_+(p) \in (p, 1)$ with $\partial_q A(p, q_+(p)) > 0$ for all $p \in (0, 1)$.
  4. *(Sharp critical threshold)* There is a unique critical point $(p_*, q_*, r_*)$ satisfying $A(p_*, q_*) = S(p_*, q_*, r_*) = S_r(p_*, q_*, r_*) = 0$, certified to exact rational precision:
     $$p_* \in \left[\frac{26018199798}{10^{11}}, \frac{26018199801}{10^{11}}\right], \quad q_* \in \left[\frac{44317477078}{10^{11}}, \frac{44317477085}{10^{11}}\right], \quad r_* \in \left[\frac{18906181837}{10^{10}}, \frac{18906181841}{10^{10}}\right],$$
     corresponding to $a_* \approx 0.3516837888$, $c_* \approx 0.7958956376$, such that:
     - For $A(p, q) = 0$ and $0 < p < p_*$, $P_4$ is a **strict Bd reducer of fixation** ($\Phi_{P_4}(r) < \Phi_0(r)$ for all $r > 0, r \ne 1$).
     - At $(p_*, q_*)$, $P_4$ is a **weak Bd reducer** ($\Phi_{P_4}(r) \le \Phi_0(r)$ for all $r > 0$), tangent to $\Phi_0$ at both $r = 1$ and $r = r_* > 1$.
     - For $A(p, q) = 0$ and $p_* < p < 1$, $P_4$ is **not** a Bd reducer ($\Phi_{P_4}(r) > \Phi_0(r)$ on a nonempty open interval of $r > 0$).
     - By reversal symmetry, the reflected branch $q = q_-(p) \in (0, p)$ yields strict reducers iff $0 < q < p_*$.

  Existence of rational weights $(p, q) \in \mathbb{Q}^2 \cap (0, 1)^2$ on $A(p, q) = 0$ remains open (a separate search found none with $\operatorname{den}(p) \le 200$ and $\operatorname{den}(q) \le 5000$).

## Method and error analysis

`run.py` uses **only the Python 3.12 standard library** (`fractions`, `json`, `math`, `sys`, `time`). Every mathematical assertion is certified in **100% exact integer or rational (`fractions.Fraction`) arithmetic**; floating-point numbers are used strictly as unverified hints to locate brackets and witness points, and every resulting bound is independently certified by exact rational arithmetic before being accepted.

1. **Symbolic derivation (`Part 2.1`–`2.2`):** The 14-transient-state labelled Bd matrix $M(p, q, r)$ and right-hand side $b(p, q, r)$ are constructed directly over $\mathbb{Z}[p, q, r]$ and solved via exact fraction-free Bareiss Gauss–Jordan elimination (no interpolation). Exact polynomial division extracts $Q(p, q, r)$, $A(p, q) = Q(p, q, 1)$, and $S(p, q, r) = (Q - A)/(r - 1)$, cross-checked against independent `Fraction` solves at rational triples $(p, q, r)$. Substituting $p = a/(a+1)$, $q = c/(c+1)$ verifies that all coefficients of $-D_1$, $-D_2$, and $D_3$ are strictly positive integers.
2. **Branch uniqueness (`Part 2.3`):** Exact polynomial identities verify $A(p, p) < 0 < A(p, 1)$ on $(0, 1)$. The exact Sylvester resultant $\operatorname{Res}_q(A, \partial_q A) \in \mathbb{Z}[p]$ (degree 55, non-degenerate since $\operatorname{lc}_q(A) = 6p^2(p-4) \ne 0$ on $(0, 1)$) is computed by fraction-free Bareiss elimination over $\mathbb{Z}[p]$; an exact Sturm chain over $\mathbb{Q}$ proves 0 roots in $(0, 1)$, and a Sturm chain on $A(1/2, q)$ proves 1 root in $(1/2, 1)$.
3. **Boundary strip $(0, 1/20]$ (`Part 2.4`):** An exact Sturm chain certifies $A(p, 2p)/p^2 > 0$ on $(0, 1/20]$, so $q_+(p) = (1+u)p$ with $u \in (0, 1)$. Setting $p = v/20$ and converting each $c_j(p, (1+u)p)/p^2$ ($j = 0, \dots, 5$) into the exact 2D Bernstein basis on $[0, 1]^2$ verifies that every Bernstein coefficient is strictly positive (minimum $> 0.27$). Hence $S(p, q_+(p), r) > 0$ for all $r > 0$.
4. **Critical threshold and monotone collar (`Part 2.6`):** An exact rational Krawczyk operator on $F(p, q, r) = (A, S, S_r)$ certifies strict containment $K(B) \subset \operatorname{int}(B)$ on a box of width $3 \times 10^{-11}$, proving existence and uniqueness of $(p_*, q_*, r_*)$ in $B$. Across the enclosing collar $p \in [0.260181, 0.260183]$ and $r \in R_{\text{outer}} = [1.85, 1.93]$, exact rational interval arithmetic certifies $A_q > 0$, $S_{rr} > 0$, $S_r|_{1.85} < 0 < S_r|_{1.93}$, and the total derivative $S_p - S_q(A_p/A_q) < 0$, while exact Sturm chains certify $S_{\min}(r) > 0$ on $(0, 1.85] \cup [1.93, \infty)$. Thus $\min_{r>0} S(p, q_+(p), r)$ is strictly decreasing on the collar and crosses zero uniquely at $p = p_*$.
5. **Compact interior & upper tail (`Part 2.5`, `2.7`, `2.8`):** On $[1/20, 0.260181]$, adaptive exact rational interval enclosures of $q_+(p)$ and exact Sturm chains certify $S_{\min}(r) > 0$ for all $r > 0$ (121 boxes). On $[0.260183, 37/100]$, adaptive exact rational enclosures exhibit explicit rational witnesses $r_k > 1$ with $S_{\max}(r_k) < 0$ (86 boxes). On $[37/100, 1)$, the exact Sylvester resultant $\operatorname{Res}_q(A, c_5) \in \mathbb{Z}[p]$ (degree 48) has exactly 2 roots in $(37/100, 1)$ (certified by exact Sturm chain), isolated in $[0.5602, 0.5603]$ and $[0.8798, 0.8799]$; exact rational interval enclosures show $c_5(p, q_+(p)) < 0$ on both intervals and at $p = 1/2$, proving $c_5(p, q_+(p)) < 0$ on all of $[37/100, 1)$ and hence $\Phi_0(r) - \Phi_{P_4}(r) < 0$ for large $r$.

## Reproduction

Run in this folder:

```bash
python3 -I run.py
```

The program completes in ~20 seconds on one core using Python 3.12+ standard library only and prints `{"interval": ["1", "1"]}` on its last line.
