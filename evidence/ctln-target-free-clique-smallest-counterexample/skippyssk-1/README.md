# Complete Resolution of Both Parts of the CTLN Target-Free Clique Counterexample Problem

This submission rigorously resolves **both** parts of `ctln-target-free-clique-smallest-counterexample` in **100% exact integer/rational arithmetic** (`fractions.Fraction`, Python standard library only, ~11s runtime, zero floating-point decisions):

## 1. Part (a) — Minimal Neuron Count Is Exactly $n_{\min} = 6$ (`["6", "6"]`)
* **Exhaustive Non-Existence Proof for $n \le 5$:** Using the exact bijection between legal $(\varepsilon, \delta)$ ($\delta > 0, 0 < \varepsilon < \delta/(1+\delta)$) and $(u, v) \in (0, \infty)^2$ via $\beta = 2+u$ and $t = (1+v)/u$, `run.py` explicitly verifies that our 9,608 orbit representatives cover all $2^{20} = 1{,}048{,}576$ labelled 5-vertex digraphs (plus all 3, 16, and 218 orbits for $m = 2, 3, 4$).
* **Universal Degree-5 Identity:** `run.py` symbolically checks in $\mathbb{Z}[c_1,\dots,c_5]$ the identity
  $$4c_1^2 \Delta_4 + (2c_1(c_1 c_4 - c_5) - c_3 \Delta_2)^2 = (c_3^2 - 4c_1 c_5) \Delta_2^2,$$
  showing $c_1 > 0, \Delta_4 > 0 \implies c_3^2 - 4c_1 c_5 > 0$, which eliminates the final two tangency graphs. Every single one of the 9,607 non-clique 5-vertex orbits is ruled out either combinatorially (sink / $L=h$) or by at most 3 exact rational 1D Bernstein strips (7,036 strips total).
* **Upper Bound $n \le 6$:** Independently certifies Geneson's 6-neuron counterexample (arXiv:2607.21396) over $\mathbb{Q}$ at $(\varepsilon, \delta) = (1/100, 29/2500)$ with exact fixed point $x^* > 0$, Routh pivots, Hurwitz minors $\Delta_1, \dots, \Delta_6 > 0$, and all 63 principal minors nonzero.

## 2. Part (b) — Standard Parameters $(\varepsilon, \delta) = (1/4, 1/2)$: **YES** (Two Certified 10-Neuron Counterexamples)
* **Universal Nondegeneracy Lemma:** At $(\varepsilon, \delta) = (1/4, 1/2)$, $I_n - W = \frac{1}{4}(I_n + 3N + 3J_n)$, so every principal submatrix $K_\rho \equiv I_k \pmod 3$ satisfies $\det(K_\rho) \equiv 1 \pmod 3 \neq 0$ (and likewise with any column replaced by $\mathbf{1}_k$). Thus *every* CTLN at standard parameters is automatically nondegenerate.
* **Certified 10-Neuron Counterexamples (`N10` and `N10_b`):** Both are non-clique semicomplete digraphs (72 directed edges, 18 missing directed edges) with full support $\sigma = [10]$ and exact rational fixed point
  $$x^* = \frac{1}{625}(28, 28, 76, 28, 16, 100, 52, 28, 40, 328)^T > 0.$$
  `run.py` computes the exact characteristic polynomial of $-I + W$ independently via both Faddeev–LeVerrier and Newton interpolation, certifies all 11 Routh array pivots $> 0$ and all 10 Hurwitz minors $> 0$ over $\mathbb{Q}$ (degree-7 integer factor minors `[37, 769, 108975, 15128763, 14893803552, 257763845753, 161102403595625]`), and explicitly checks all $2^{10}-1 = 1{,}023$ principal minors and $5{,}120$ column-replacement determinants nonzero.
