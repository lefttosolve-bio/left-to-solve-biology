# Certified Record for `ell-graph-suppressors-moran-bd`: $N_{\max} = 12$

## Result

We rigorously certify that the $\ell$-graphs $\ell_6, \ell_8, \ell_{10}, \ell_{12}$ are all **suppressors of selection** for the Birth–death (Bd) Moran process for every mutant fitness $r > 1$:

$$\Phi_{\ell_{2n+2}}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-(2n+2)}} \quad \forall r > 1,\quad n \in \{2, 3, 4, 5\}.$$

This certifies $N_{\max} = 12$, strictly beating the previous record $N_{\max} = 10$ (Alcalde Cuesta, González Sequeiros & Lozano Rojo, *PLoS ONE* 2017).

## Method

1. **Exact symmetry reduction:** Quotienting the Bd Moran Markov chain on $\ell_{2n+2}$ by $S_n \times S_n$ and the swap $(A, a) \leftrightarrow (B, b)$ yields exact transient state counts $m = 19, 34, 53, 76$ for $n = 2, 3, 4, 5$.
2. **Exact rational-function reconstruction:** We evaluate $\det(A(r))$ and $\det(A(r)) \cdot (n x_A(r) + x_a(r))$ by modular Gaussian elimination at $m + 1$ points, Newton interpolation modulo $p$, and Chinese Remainder Theorem reconstruction over 31-bit primes ($5, 9, 14, 21$ primes for $n = 2, 3, 4, 5$, with $>40$-bit margin).
3. **Independent exact check:** For every $n \in \{2, 3, 4, 5\}$, `run.py` independently solves the chain at $r = 3/2$ in exact `fractions.Fraction` arithmetic and verifies exact agreement with the reconstructed rational function.
4. **Positivity certificate:** Substituting $r = 1 + t$ into $\Phi_0(r) - \Phi_{\ell_{2n+2}}(r)$ and cancelling the common factor $t$, **every coefficient** of both numerator and denominator polynomials in $t$ is strictly nonnegative and nonzero:
   - $\ell_6$: $\deg(\text{num}_t) = 22$, $\deg(\text{den}_t) = 24$, all coefficients $\ge 0$.
   - $\ell_8$: $\deg(\text{num}_t) = 39$, $\deg(\text{den}_t) = 41$, all coefficients $\ge 0$.
   - $\ell_{10}$: $\deg(\text{num}_t) = 60$, $\deg(\text{den}_t) = 62$, all coefficients $\ge 0$.
   - $\ell_{12}$: $\deg(\text{num}_t) = 85$, $\deg(\text{den}_t) = 87$, all coefficients $\ge 0$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error.**
- Uses **only the Python 3.12 standard library** (`fractions.Fraction`, `json`, `math.isqrt`).
- Runtime: ~43 seconds on a single core (well within the 10-minute sandbox limit).
- Last-line output: `{"interval": ["12", "12"]}`.
