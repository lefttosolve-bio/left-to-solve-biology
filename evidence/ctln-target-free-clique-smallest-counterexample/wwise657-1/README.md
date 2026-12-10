# CTLN Target-Free Clique Conjecture: Certified n_min = 6 and Universal-Vertex Standard-Parameter Witness

Problem: https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample

This contribution builds on `#5` (`thijsmissiaen-1`) and `#9` (`BilgehanDavarci-1`), providing:
1. An independent, pure-Python exact-rational certification of **$n_{\min} = 6$** (`["6", "6"]`) for question (a) across the entire legal parameter region $\mathcal{L} = \{\delta > 0,\; 0 < \varepsilon < \delta/(1+\delta)\}$.
2. A simpler, more stable **10-neuron, 18-non-edge** counterexample at the standard parameters $(\varepsilon, \delta) = (1/4, 1/2)$ for question (b), featuring an explicit **universal clique vertex** (`v8`, with zero incoming and zero outgoing non-edges) and a 7.6x wider Hurwitz stability margin ($\max \operatorname{Re}\lambda(-I+W) \approx -0.00471$ vs $-0.00062$ in `#9`).

This is a certified computation (exact `int` and `fractions.Fraction` arithmetic only, zero floating-point operations, Python 3.12 standard library only), not a Lean proof. It runs in ~24 seconds on one core.

## 1. Reduction to Full Support on Non-Complete Digraphs

Any stable fixed point with support $\sigma$ restricts to a full-support linearly stable fixed point on the induced subgraph $G|_\sigma$. If $G|_\sigma$ is a clique of size $m$ and an external vertex $k \notin \sigma$ receives edges from all of $\sigma$, then $x_i = \theta/(1 + (1-\varepsilon)(m-1))$ for $i \in \sigma$ gives net drive $\theta - (1-\varepsilon) m x_i = \theta \varepsilon / (1 + (1-\varepsilon)(m-1)) > 0$ at $k$, violating the off-support inequality. Thus every minimal counterexample has full support on a non-complete loopless digraph.

## 2. Exact Certification of $n_{\min} \ge 6$

### Completeness of Enumeration
For each $n \in \{2, 3, 4, 5\}$, `enumerate_canonical_digraphs(n)` constructs all isomorphism classes of loopless digraphs by iterative vertex extension, canonicalizing via degree-bucket `(in_deg, out_deg)` refinement, and asserts the exact Orbit-Stabilizer identity
$$\sum_G \frac{n!}{|\operatorname{Aut}(G)|} = 2^{n(n-1)}$$
covering all $2^2, 2^6, 2^{12}, 2^{20}$ labelled digraphs (yielding $2, 15, 217, 9607$ non-complete isomorphism classes, matching OEIS A000273 minus the complete graph).

### Exact Parameter-Space Bijection and Polynomial Conditions
Writing $N_{ij} = 1$ iff $i \ne j$ and $j \not\to i$, we have $I - W = \varepsilon K$ where $K = I + \beta N + \tau J$, $\beta = 1 + \delta/\varepsilon$, $\tau = (1-\varepsilon)/\varepsilon$. The legal region $\mathcal{L}$ maps bijectively onto $(w, r) \in (0, \infty)^2$ via
$$\beta = 2 + w, \qquad \tau = \frac{1 + r}{w}.$$
Every full-support stable fixed point requires:
1. $u_i(w) = (\operatorname{adj}(I + (2+w)N)\mathbf{1})_i > 0$ for all $i$ (since $\operatorname{adj}(K)\mathbf{1} = \operatorname{adj}(C)\mathbf{1}$ and $\det K > 0$).
2. Scaled characteristic polynomial coefficients $P_k(w, r) = w\,a_k(w, r) > 0$ ($k = 1, \dots, n$) of $\det(zI + K) = z^n + a_1 z^{n-1} + \dots + a_n$.
3. Scaled Hurwitz determinants $w^m D_m(w, r) > 0$ ($m = 2, \dots, n-1$).
4. For $n = 5$, the Hermite–Biehler discriminant $P_3^2 - 4 P_1 P_5 > 0$, which is algebraically implied by $a_1, a_5, D_4 > 0$ via $a_1 D_4 = -(a_5(a_1 a_2 - a_3)^2 - a_3(a_1 a_2 - a_3)(a_1 a_4 - a_5) + a_1(a_1 a_4 - a_5)^2)$.

### Error Analysis (Zero Rounding Error)
All polynomial coefficients are exact arbitrary-precision Python integers. Under the compactification $w = x/(1-x)$, $r = y/(1-y)$ onto $(0,1)^2$, each polynomial is converted to integer-scaled Bernstein basis coefficients. By the convex hull property of the Bernstein basis, if all Bernstein coefficients of at least one condition on a box are $\le 0$, that condition is $\le 0$ everywhere on the box, rigorously certifying emptiness of that box. Subdivision uses exact integer-scaled de Casteljau halving. Stage 1 runs 1D Bernstein exclusion on $\{u_i(w) > 0\}$ alone (eliminating 9,217 of 9,607 five-vertex graphs); Stage 2 runs 2D Bernstein exclusion on the remaining 390 graphs (at most 9 boxes per graph). No floating-point arithmetic, grid sampling, or tolerance heuristics are used anywhere.

## 3. Upper Bound $n_{\min} \le 6$ and Positive Control

Geneson's 6-neuron counterexample (`arXiv:2607.21396`) at $(\varepsilon, \delta) = (1/100, 29/2500)$ is verified in exact `Fraction` arithmetic: $(I - W)x = \mathbf{1}$ has $x > 0$ with zero residual, all 6 Hurwitz determinants of $\det(zI - (-I+W))$ are strictly positive, the graph is non-complete, and all $2^6 - 1 = 63$ principal minors of $I - W$ are non-singular. As a positive control, the same 1D/2D exclusion pipeline is run on this 6-neuron graph and verified not to exclude it.

## 4. Standard Parameters $(\varepsilon, \delta) = (1/4, 1/2)$

`STANDARD_10_UNIV` is a 10-neuron non-edge matrix with only 18 non-edges (compared to 21 in `#9`), found by decomposing the 8-vertex core of `#9`'s witness and exhaustively testing 2-sink attachments. Vertex `v8` is a universal clique vertex (connected bidirectionally to every other neuron, i.e., row 8 and column 8 of $N$ are identically zero); by Schur complement, adding a universal vertex replaces $\tau$ by $\tau_{\text{eff}}(z) = \tau(z+1)/(z+1+\tau)$, acting as a phase-lead compensator that stabilizes the complex-conjugate eigenvalue pair. Exact rational verification confirms $(I - W)x = \mathbf{1}$ with $x = (28, 76, 28, 100, 52, 16, 28, 28, 328, 80)/625 > 0$ and all 10 Hurwitz determinants strictly positive. Whether fewer than 10 neurons suffice at $(1/4, 1/2)$ remains open (homotopy + simulated annealing searches at $n = 9$ reached $\max \operatorname{Re}\lambda(-I+W) \approx +0.0059$ without crossing zero).

## References
- C. Curto & K. Morrison, *Graph rules for recurrent neural network dynamics*, arXiv:2301.12638.
- J. Geneson, *Counterexample to the target-free clique conjecture for CTLNs*, arXiv:2607.21396 (July 2026).
- Open PRs `#5` (`thijsmissiaen-1`) and `#9` (`BilgehanDavarci-1`) on `lefttosolve-bio/left-to-solve-biology`.
