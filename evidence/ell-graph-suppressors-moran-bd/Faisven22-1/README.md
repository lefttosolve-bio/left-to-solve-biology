# Certified Suppressor Proof for $\ell$-Graphs Through Order $N_{\max} = 68$

## Result

This contribution certifies in exact arbitrary-precision integer and rational arithmetic that every $\ell$-graph $\ell_N = \ell_{2n+2}$ of even order $6 \le N \le 68$ ($2 \le n \le 33$) is a strict suppressor of selection under the Birth–death (Bd) Moran process with uniform initialization:

$$\Phi_{\ell_N}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-N}} \quad \text{for all } r > 1$$

(and reverses to $\Phi_{\ell_N}(r) > \Phi_0(r)$ for all $0 < r < 1$). This certifies the interval `[68, 68]`, advancing the merged record `N = 24` (`brightburrow-1`, PR #7) and the open record `N = 66` (`woud420-2`, PR #344).

This work builds directly on the palindromic forward-substitution certification and symmetric-projection Krylov proposal of `woud420-2` (PR #344), focusing exclusively on the suppressor contract (omitting the auxiliary single-peakedness, peak-bracketing, cross-order monotonicity, and large-order asymptotic checks) and optimizing the proposal with zero-copy contiguous BLAS slice views, 27.4-bit centered primes, and a transposed contiguous `int64` two-step Berlekamp–Massey solver.

## Mathematical Method & Verification

### 1. Symmetry-Reduced Chain & Exact Structural Identities

The $\ell$-graph $\ell_{2n+2}$ has vertex set $A \cup B \cup \{a, b\}$ with $|A| = |B| = n$, $A \cup B \cong K_{2n}$, $a$ adjacent to $A \cup \{b\}$, and $b$ adjacent to $B \cup \{a\}$. Under permutations of $A$, permutations of $B$, and the involution $(A, a) \leftrightarrow (B, b)$, the $2^N$-state Birth–death Moran chain lumps exactly onto $M = (n+1)(2n+3) - 2$ canonical transient orbits $(i, j, \alpha, \beta)$ ordered by total mutant count $k = i + j + \alpha + \beta \in \{1, \dots, N-1\}$.

Scaling transition rates by $2n(n+1)$ and dividing each row by its row-gcd produces integer matrices $L, U$ and top-absorption vector $b_*$ such that the fixation probability vector $f(r)$ satisfies

$$(L + r U)\, f(r) = r\, b_*.$$

For every $n \in \{2, \dots, 33\}$, `run.py` explicitly asserts strict lower/upper triangularity of $L$ and $U$, row-sum identities $U \mathbf{1} = b_*$ and $L \mathbf{1} = C b_*$, and complementation symmetry $C L C = U$, where $C$ maps $(i, j, \alpha, \beta) \mapsto (n-i, n-j, 1-\alpha, 1-\beta)$.

### 2. Independent Full $2^N$-State Labeled-Graph Validation ($N \le 14$)

For every $N \in \{6, 8, 10, 12, 14\}$, `validate_labeled_graph` enumerates all $2^N - 2$ transient subsets of the raw labeled graph $\ell_N$ and verifies exact lumpability of every row of the raw $2^N$-state Bd generator onto the quotient chain. At $N = 6$, it additionally solves the raw $62 \times 62$ labeled system directly by exact `fractions.Fraction` Gaussian elimination at $r \in \{3/2, 2, 5\}$ and verifies exact equality with $\Phi_{\ell_6}(r) = P_6(r) / W_6(r)$.

### 3. Untrusted Proposal & 100% Exact Palindromic Certification

1. **Untrusted proposal:** `reconstruct_Q` uses `float64` BLAS DGEMM with 27.4-bit centered primes ($p < 1.85 \times 10^8$), symmetric projection $v + C v$, palindromic folding, transposed `int64` two-step Berlekamp–Massey, and CRT scaled by $\det(L)$ to propose a primitive palindromic integer polynomial $Q_N(r)$ of odd degree $D = M - n = 2n^2 + 4n + 1 = 2h + 1$.
2. **Exact certification (zero floating-point reliance):** `solve_and_certify` executes exact Python arbitrary-precision integer forward substitution
   $$L F_j = b_* Q_{j-1} - U F_{j-1} \qquad (1 \le j \le h),$$
   rescaling $(Q, F, a)$ by a common integer whenever a division has nonzero remainder, and defines $F_{D-j} = Q_j \mathbf{1} - C F_j$. By the verified structural identities $C L C = U$, $U \mathbf{1} = b_*$, and $L \mathbf{1} = C b_*$, all equations for $j \ge h + 2$ hold automatically; `solve_and_certify` explicitly verifies the single remaining middle equation $L F_{h+1} + U F_h = b_* Q_h$ in every row. This deterministically proves $(L + r U) F(r) = r b_* Q_N(r)$ identically in $\mathbb{Z}[r]$.
3. **Positivity certificate:** With $P_N(r) = n F_c(r) + F_t(r)$ and $W_N(r) = (n+1) Q_N(r)$, we have
   $$\Phi_0(r) - \Phi_{\ell_N}(r) = \frac{G_N(r)}{(1 + r + \dots + r^{N-1})\, W_N(r)}, \qquad G_N(r) = r^{N-1} W_N(r) - (1 + r + \dots + r^{N-1}) P_N(r).$$
   `run.py` asserts every coefficient of $W_N(r)$ is strictly positive, computes $H_k = -\sum_{j=0}^{k} G_j$ (the exact coefficients of $H_N(r) = G_N(r)/(r - 1)$), and asserts $H_k \ge 0$ for all $k$, $\max_k H_k > 0$, and $G_N(1) = 0$. Hence $\Phi_0(r) - \Phi_{\ell_N}(r) = (r - 1) H_N(r) / ((1 + \dots + r^{N-1}) W_N(r)) > 0$ for all $r > 1$.

## Error Analysis

Floating-point and modular arithmetic are used strictly to generate the candidate polynomial $Q_N(r)$. Every mathematical claim — the chain structure, full $2^N$-state lumpability for $N \le 14$, the polynomial identity $(L + r U) F = r b_* Q_N$, and the positivity of $W_N(r)$ and $G_N(r)/(r - 1)$ — is verified in **exact Python `int` / `Fraction` arithmetic** with zero rounding error.

## Credits & References

- Builds on `woud420-2` (PR #344, `N = 66`), `brightburrow-1` (PR #7, `N = 24`), and prior finite computations on `ell-graph-suppressors-moran-bd`.
- F. Alcalde Cuesta, P. González Sequeiros, Á. Lozano Rojo, *Suppressors of selection*, PLoS ONE 12(7) (2017), e0180549.
