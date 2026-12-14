# Exact Certification of ell-Graph Suppressors of Selection up to Order N_max = 14

## Result
This submission certifies by exact rational/polynomial algebra that every $\ell$-graph $\ell_6, \ell_8, \ell_{10}, \ell_{12}, \ell_{14}$ ($n \in \{2, 3, 4, 5, 6\}$, $N = 2n + 2$) is a strict suppressor of selection under the Birth–death (Bd) Moran process with uniform initialization for all $r > 1$:
$$\Phi_{\ell_N}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-N}} \quad \text{for all } r > 1.$$
This improves the published exact record $N_{\max} = 10$ (Alcalde Cuesta, González Sequeiros, and Lozano Rojo, *PLoS ONE* 2017) to $N_{\max} = 14$, providing exact algebraic proofs for both $\ell_{12}$ and $\ell_{14}$.

## Method
1. **Symmetry reduction**: Because $\ell_{2n+2} = (A \cup B \cup \{a, b\})$ is invariant under $S_n \times S_n$ permuting $A$ and $B$ independently, as well as the involution $(A, a) \leftrightarrow (B, b)$, the Bd Moran Markov chain lumps exactly onto canonical states $\min((i, j, \alpha, \beta), (j, i, \beta, \alpha))$ with $0 \le i, j \le n$ and $\alpha, \beta \in \{0, 1\}$. Removing the two absorbing states yields $M = 19, 34, 53, 76, 103$ non-absorbing states for $N = 6, 8, 10, 12, 14$, respectively. Ordering states by total mutant count $k = i + j + \alpha + \beta$ makes the exact absorption matrix $A(1+t)$ (with $r = 1 + t$) banded with bandwidth at most $16$.
2. **Exact polynomial solution**: Clearing the common degree denominator $2n(n+1)$ makes every entry of $A(1+t)$ and $b(1+t)$ a linear polynomial in $\mathbb{Z}[t]$. `run.py` solves $A(1+t) \phi(t) = b(1+t)$ via banded modular Gaussian elimination over 62-bit primes, Newton interpolation, and incremental CRT to obtain exact integer polynomials $P(t) \in \mathbb{Z}[t]^M$ and $D(t) \in \mathbb{Z}[t]$.
3. **Direct self-contained certification**: Rather than relying on CRT bounds, `run.py` directly verifies the exact polynomial identity
   $$A(1+t)\,P(t) \equiv D(t)\,b(1+t) \quad \text{in } \mathbb{Z}[t]^M$$
   coefficient-by-coefficient, and verifies that every coefficient of $D(t)$ is nonnegative (with strictly positive terms), guaranteeing $D(t) > 0$ and uniqueness of $\phi(1+t) = P(t)/D(t)$ for all $t > 0$.
4. **Positivity certificate**: For every $N \in \{6, 8, 10, 12, 14\}$, `run.py` forms the exact integer numerator polynomial of $\Phi_0(1+t) - \Phi_{\ell_N}(1+t)$ (with denominator $N ((1+t)^N - 1) D(t) > 0$ for all $t > 0$) and verifies that **every coefficient in $t$ is nonnegative** (with strictly positive terms), certifying $\Phi_{\ell_N}(1+t) < \Phi_0(1+t)$ for all $t > 0$ with zero approximation error.
5. **Full-chain cross-check**: For $\ell_6$, `run.py` independently solves the full unreduced $2^6 = 64$-state Bd Markov chain in exact `fractions.Fraction` arithmetic at $r = 2$ and $r = 3$ and verifies exact equality with the symmetry-reduced rational function.

## Verification and Error Analysis
All computations in `run.py` use Python's arbitrary-precision exact `int` and `fractions.Fraction` arithmetic with zero floating-point operations. Both the linear-system identity and the polynomial coefficient positivity are exact integer checks, so the certified result $N_{\max} = 14$ (`["14", "14"]`) has zero numerical error.
