# Certified Existence of a Birth–Death Reducer of Fixation

## Result

We prove that reducers of fixation exist for the Birth–death (Bd) Moran process with uniform initialization on connected undirected graphs with positive symmetric rational (integer) edge weights, settling the open question of Allen et al. (2020) for weighted graphs.

We exhibit and fully certify two explicit 4-vertex counterexamples (both non-isothermal, undirected, connected, zero self-loops):

1. **Primary witness (5-edge diamond, weights 21, 4, 2):**
   $$W_5 = \begin{pmatrix} 0 & 2 & 4 & 21 \\ 2 & 0 & 0 & 4 \\ 4 & 0 & 0 & 2 \\ 21 & 4 & 2 & 0 \end{pmatrix}$$
   Weighted degrees are $(27, 6, 6, 27)$ (non-isothermal). Every edge of the 5-edge graph has a strictly positive symmetric integer weight.

   Its exact fixation probability under Birth–death updating with uniform initialization is:
   $$\Phi_{G_5}(r) = \frac{r^3\big(222{,}912 r^4 + 606{,}699 r^3 + 1{,}278{,}644 r^2 + 702{,}053 r + 175{,}235\big)}{(r + 1)\big(222{,}912 r^6 + 606{,}699 r^5 + 1{,}882{,}972 r^4 + 545{,}920 r^3 + 1{,}882{,}972 r^2 + 606{,}699 r + 222{,}912\big)}.$$

   Subtracting from the $N=4$ Moran baseline $\Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-4}} = \frac{r^3}{1 + r + r^2 + r^3}$ yields:
   $$\Phi_0(r) - \Phi_{G_5}(r) = \frac{47{,}677\, r^3 (r - 1)^2 (8 r^2 + 1)}{(r + 1)(r^2 + 1)\big(222{,}912 r^6 + 606{,}699 r^5 + 1{,}882{,}972 r^4 + 545{,}920 r^3 + 1{,}882{,}972 r^2 + 606{,}699 r + 222{,}912\big)}.$$

2. **Strictly positive complete-graph witness ($K_4$, weights 80, 40, 20, 3):**
   $$W_6 = \begin{pmatrix} 0 & 20 & 40 & 80 \\ 20 & 0 & 3 & 40 \\ 40 & 3 & 0 & 20 \\ 80 & 40 & 20 & 0 \end{pmatrix}$$
   Weighted degrees are $(140, 63, 63, 140)$. Every off-diagonal pair has strictly positive weight, satisfying even the strictest complete-graph reading of positive edge weights:
   $$\Phi_0(r) - \Phi_{G_6}(r) = \frac{204{,}853\, r^3 (r - 1)^2 (8 r^2 + 1)}{2(r + 1)(r^2 + 1)\big(4{,}986{,}576 r^6 + 15{,}635{,}340 r^5 + 29{,}340{,}806 r^4 + 29{,}836{,}709 r^3 + 29{,}340{,}806 r^2 + 15{,}635{,}340 r + 4{,}986{,}576\big)}.$$

## Verification Method & Error Analysis

`run.py` uses **zero floating-point arithmetic** and **zero third-party libraries** (only Python 3.12 standard library `fractions.Fraction`, `math`, and `json`). All calculations are exact over $\mathbb{Q}$ and $\mathbb{Q}(r)$:

1. **Unreduced Markov chain verification:** For each witness, all $2^4 - 2 = 14$ transient absorption probabilities $x_S(r) \in \mathbb{Q}(r)$ are reconstructed via exact rational linear algebra and substituted directly back into all 14 unreduced Birth–death Bellman equations $(r|S| + 4 - |S|) x_S(r) = \sum_{i,j} f_i(r) p_{ij} x_{\text{next}(S,i,j)}(r)$, verifying exact polynomial identity $0 \equiv 0$ in $\mathbb{Q}(r)$ with no symmetry assumptions.
2. **Independent rational cross-check:** $\Phi_G(r) = \frac{1}{4}\sum_{i=0}^3 x_{\{i\}}(r)$ is independently checked against fresh unreduced 14-state exact `Fraction` linear solves at 20 distinct rational values $r \in [10^{-3}, 10^3]$, confirming exact equality and $\Phi_0(r) - \Phi_G(r) > 0$.
3. **Global positivity proof on $(0, 1) \cup (1, \infty)$:** Exact polynomial division confirms $r^3(r-1)^2$ divides the numerator of $\Phi_0(r) - \Phi_G(r)$, leaving reduced numerator $P(r) \propto 8r^2 + 1$ and denominator $Q(r)$ with strictly positive integer coefficients. Both Descartes' positive-coefficient check and an exact rational Sturm sequence prove zero real roots of $P(r)$ and $Q(r)$ on $(0, +\infty)$, with $P(1) > 0$ and $Q(1) > 0$. Hence $\Phi_G(r) < \Phi_0(r)$ for every $r \in (0, 1) \cup (1, \infty)$, with zero rounding or truncation error.
