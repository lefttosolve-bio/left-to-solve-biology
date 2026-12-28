# CTLN Target-Free Clique Conjecture: Certified $n_{\min} = 6$ and $7 \le n_{\min}(1/4, 1/2) \le 10$

Problem: https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample

This contribution builds on `#5` (`thijsmissiaen-1`) and `#9` (`BilgehanDavarci-1`), providing:
1. **Question (a):** An independent, pure-Python exact-rational certification of **$n_{\min} = 6$** (`["6", "6"]`) across the entire legal parameter region $\mathcal{L} = \{\delta > 0,\; 0 < \varepsilon < \delta/(1+\delta)\}$.
2. **Question (b) — NEW lower bound $n_{\min}(1/4, 1/2) \ge 7$:** An exact exhaustive proof that **no 6-neuron counterexample exists at the standard parameters $(\varepsilon, \delta) = (1/4, 1/2)$**, strictly tightening the standard-parameter range from $[6, 10]$ (in `#9`) to **$[7, 10]$**.
3. **Question (b) — simpler 10-neuron witness:** A **10-neuron, 18-non-edge** counterexample at $(\varepsilon, \delta) = (1/4, 1/2)$ featuring an explicit **universal clique vertex** (`v8`, zero incoming and zero outgoing non-edges) and a 7.6× wider Hurwitz stability margin ($\max \operatorname{Re}\lambda(-I+W) \approx -0.00471$ vs $-0.00062$ in `#9`).

This is a certified computation (exact `int` and `fractions.Fraction` arithmetic only, zero floating-point operations, Python 3.12 standard library only), not a Lean proof. It runs in ~40 seconds on one core.

## 1. Reduction to Full Support on Non-Complete Digraphs

Any stable fixed point with support $\sigma$ restricts to a full-support linearly stable fixed point on the induced subgraph $G|_\sigma$. If $G|_\sigma$ is a clique of size $m$ and an external vertex $k \notin \sigma$ receives edges from all of $\sigma$, then $x_i = \theta/(1 + (1-\varepsilon)(m-1))$ for $i \in \sigma$ gives net drive $\theta - (1-\varepsilon) m x_i = \theta \varepsilon / (1 + (1-\varepsilon)(m-1)) > 0$ at $k$, violating the off-support inequality. Thus every minimal counterexample has full support on a non-complete loopless digraph.

## 2. Exact Certification of $n_{\min} = 6$ Across All Legal Parameters

### Completeness of Enumeration
For each $n \in \{2, 3, 4, 5\}$, `enumerate_canonical_digraphs(n)` constructs all isomorphism classes of loopless digraphs by iterative vertex extension, canonicalizing via degree-bucket `(in_deg, out_deg)` refinement, and asserts the exact Orbit-Stabilizer identity
$$\sum_G \frac{n!}{|\operatorname{Aut}(G)|} = 2^{n(n-1)}$$
covering all $2^2, 2^6, 2^{12}, 2^{20}$ labelled digraphs (yielding $2, 15, 217, 9607$ non-complete isomorphism classes).

### Exact Parameter-Space Bijection and Bernstein Exclusion
Writing $N_{ij} = 1$ iff $i \ne j$ and $j \not\to i$, $I - W = \varepsilon K$ with $K = I + \beta N + \tau J$, $\beta = 1 + \delta/\varepsilon$, $\tau = (1-\varepsilon)/\varepsilon$. The legal region $\mathcal{L}$ maps bijectively onto $(w, r) \in (0, \infty)^2$ via $\beta = 2 + w$, $\tau = (1+r)/w$. Every full-support stable fixed point requires $u_i(w) = (\operatorname{adj}(I + (2+w)N)\mathbf{1})_i > 0$, scaled characteristic polynomial coefficients $P_k(w, r) = w a_k > 0$, scaled Hurwitz determinants $w^m D_m > 0$, and (for $n = 5$) the Hermite–Biehler discriminant $P_3^2 - 4 P_1 P_5 > 0$.

Under $w = x/(1-x)$, $r = y/(1-y)$ onto $(0,1)^2$, each polynomial is converted to integer-scaled Bernstein coefficients. By the convex hull property of the Bernstein basis, if all coefficients of at least one condition on a box are $\le 0$, that box is rigorously empty. Stage 1 (1D Bernstein on $u_i(w) > 0$) eliminates 9,217 of 9,607 five-vertex graphs; Stage 2 (2D integer de Casteljau halving) eliminates the remaining 390 (at most 9 boxes per graph). No floating-point arithmetic is used anywhere.

Geneson's 6-neuron counterexample (`arXiv:2607.21396`) at $(\varepsilon, \delta) = (1/100, 29/2500)$ is verified in exact `Fraction` arithmetic (including all $2^6 - 1 = 63$ principal minors non-singular), and tested as a positive control on the exclusion solver.

## 3. Exact Certification of $n_{\min}(1/4, 1/2) \ge 7$ (No 6-Neuron Counterexample at Standard Parameters)

At $(\varepsilon, \delta) = (1/4, 1/2)$, $B = 4(I - W) = I_6 + 3 J_6 + 3 N$ has exact integer entries ($B_{ii} = 4$, $B_{ij} = 6$ if $N_{ij} = 1$, $B_{ij} = 3$ otherwise). Any 6-vertex non-complete counterexample must satisfy two exact structural conditions:

1. **Second characteristic coefficient $c_2 > 0$:** Let $s$ be the number of unordered pairs $\{i, j\}$ with $N_{ij} + N_{ji} = 1$ and $b$ the number with $N_{ij} = N_{ji} = 1$. Then
   $$c_2 = \sum_{1 \le i < j \le 6} (B_{ii} B_{jj} - B_{ij} B_{ji}) = 15 \cdot 7 - 9s - 27b = 105 - 9(s + 3b) > 0 \implies s + 3b \le 11.$$
   In particular, $|E(N)| = s + 2b \le 11$.
2. **Core-peeling / No-Source Rule:** Rescaling $y = x / (4 - 3\sum x_k) > 0$ gives $(I_6 + 3N)y = \mathbf{1}_6$. If any vertex $v$ has $\text{in\_deg}_N(v) = 0$ and $\text{out\_deg}_N(v) \ge 1$, then $y_v = 1$ forces $y_u \le 1 - 3 = -2 < 0$ for any $u$ with $N_{uv} = 1$, impossible. Iteratively peeling vertices of $\text{out\_deg}_N = 0$ leaves a nonempty core $C \subseteq [6]$ ($2 \le |C| \le 6$) with $\min_{v \in C} \text{in\_deg}_C(v) \ge 1$, $\min_{v \in C} \text{out\_deg}_C(v) \ge 1$, and $(I_{|C|} + 3 N_C)^{-1}\mathbf{1}_{|C|} > 0$.

`certify_no_n6_standard` exhaustively checks both cases in exact integer/rational arithmetic:
- **Case A ($|C| \in \{2, 3, 4, 5\}$):** All 141 feasible canonical cores of sizes 2–5 are extended by all valid peeled-sink sequences up to 6 vertices with $s + 3b \le 11$ and $y_k = 1 - 3\sum_{j \in N^-(k)} y_j > 0$ (2,010 six-vertex graphs); none is Hurwitz stable (`is_hurwitz_exact_B_std`).
- **Case B ($|C| = 6$):** Since $\sum_{v=0}^5 (\text{in\_deg}(v) + \text{out\_deg}(v)) = 2|E(N)| \le 22$, by the Pigeonhole Principle some vertex $v^*$ satisfies $\text{in\_deg}(v^*) + \text{out\_deg}(v^*) \in \{2, 3\}$. Deleting $v^*$ leaves a 5-vertex subgraph $H_5$ with $s(H_5) + 3b(H_5) \le s(G) + 3b(G) - 2 \le 9$ (and $H_5$ cannot be empty, which would require $\text{in\_deg}(v^*) + \text{out\_deg}(v^*) \ge 10 > 3$). Every canonical 5-vertex digraph with $s + 3b \le 9$ (1,945 graphs) is extended by all 125 attachment patterns having $\text{in\_deg}(5) \ge 1$, $\text{out\_deg}(5) \ge 1$, $\text{in\_deg}(5) + \text{out\_deg}(5) \le 3$, yielding 25,551 degree-valid graphs, of which 2,595 satisfy $(I_6 + 3N)^{-1}\mathbf{1}_6 > 0$; none is Hurwitz stable.

As a positive control, `is_hurwitz_exact_B_std` is verified to return `True` on `STANDARD_10_UNIV`.

## 4. Upper Bound $n_{\min}(1/4, 1/2) \le 10$ (Universal-Vertex Witness)

`STANDARD_10_UNIV` is a 10-neuron, 18-non-edge counterexample at $(1/4, 1/2)$ with universal clique vertex `v8` (row 8 and column 8 of $N$ are zero), acting as a phase-lead compensator $\tau_{\text{eff}}(z) = \tau(z+1)/(z+1+\tau)$. Exact `Fraction` verification confirms $x = (28, 76, 28, 100, 52, 16, 28, 28, 328, 80)/625 > 0$ and all 10 Hurwitz determinants strictly positive ($\max \operatorname{Re}\lambda(-I+W) \approx -0.00471$). Together with Section 3, this certifies $7 \le n_{\min}(1/4, 1/2) \le 10$.

## References
- C. Curto & K. Morrison, *Graph rules for recurrent neural network dynamics*, arXiv:2301.12638.
- J. Geneson, *Counterexample to the target-free clique conjecture for CTLNs*, arXiv:2607.21396 (July 2026).
- Open PRs `#5` (`thijsmissiaen-1`) and `#9` (`BilgehanDavarci-1`) on `lefttosolve-bio/left-to-solve-biology`.
