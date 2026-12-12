# Exact rational-function suppressor certificates for ell-graphs up to order 46

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

**Claim (`claim.json` is `["46", "46"]`).** Under Birth-death Moran updating with uniform mutant initialization, every ell-graph $\ell_{2n+2}$ of even order $6 \le 2n + 2 \le 46$ ($2 \le n \le 22$) is a strict **suppressor of selection**: its exact rational fixation probability satisfies
$$\Phi_{\ell_{2n+2}}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-(2n+2)}} \qquad \text{for every real fitness } r > 1.$$
This extends the certified finite-order rational-function record from $N_{\max} = 42$ (PR #207, `Deldor14-1`) and $N_{\max} = 40$ (PR #162, `mt211211-1`) to **$N_{\max} = 46$**, certifying all 21 even orders $6, 8, \dots, 46$ (up to 1,079 symmetry-reduced transient states and degree-1,057 exact rational functions over $\mathbb{Z}[r]$).

(Note: independent all-orders proof routes exist in open PR #97 / #162; this contribution advances the explicit finite-order rational-function certificate record under the operative `certified` contract.)

---

## Method

1. **Exact symmetry-reduced Birth-death system.** Partition the $N = 2n + 2$ vertices of $\ell_{2n+2}$ into $(A, B, \{a\}, \{b\})$ of sizes $(n, n, 1, 1)$. Permuting vertices inside $A$ or inside $B$, and swapping $(A, a) \leftrightarrow (B, b)$, lumps the $2^N$-state Birth-death chain exactly onto the canonical transient states $(i, j, \alpha, \beta) \sim (j, i, \beta, \alpha)$ ordered by total mutant count $i + j + \alpha + \beta$. Clearing the common denominator $2n(n+1)$ from $1/\deg(v)$ yields an integer linear system
   $$(L + r U)\, F(r) = r\, b,$$
   where $L$ is strictly lower-triangular (mutants decrease by 1) with positive integer diagonal, $U$ is upper-triangular (mutants increase by 1), and $b$ is the integer vector of absorption-to-fixation rates. For every even order $6 \le N \le 14$, `run.py` exhaustively verifies every single one of the $2^N - 2$ labeled transient states and every graph edge directly against the lumped transition rows.

2. **Untrusted oracle proposal via multi-prime vectorized Krylov + CRT.** To obtain a candidate denominator polynomial $Q(r) \in \mathbb{Z}[r]$ quickly enough to reach $N = 46$ well within CI limits, `propose_denominator` computes the minimal polynomial of $L^{-1} U$ modulo $K$ distinct 29-bit primes simultaneously using preallocated vectorized `numpy` `int64` Krylov iteration (with layer-by-layer forward triangular solves), vectorized Berlekamp-Massey across all $K$ primes, and divide-and-conquer Chinese Remainder reconstruction. **No claim rests on this oracle**: it only proposes an integer polynomial $Q(r)$.

3. **Exact $\mathbb{Z}[r]$ certification of $\Phi_{\ell_N}(r)$.** `fixation_polynomials` directly certifies $(L + r U) F(r) = r b Q(r)$ degree by degree in arbitrary-precision Python `int` arithmetic (dynamically scaling $Q$ by the exact minimal integer factor if any diagonal division has a remainder) and asserts that the residual past $\deg(Q)$ is **identically zero**. Thus $\Phi_{\ell_N}(r) = N(r) / D(r)$ (with $D(r) = (n + 1) Q(r)$ and $N(r) = n F_{(1,0,0,0)}(r) + F_{(0,0,1,0)}(r)$) is an exact algebraic identity over $\mathbb{Q}(r)$.

4. **Exact positivity certificate for all $r > 1$.** Substituting $r = 1 + t$ via exact integer Horner accumulation (`shift_to_excess`):
   - `cleared(1 + t)` has strictly positive coefficients, so $D(r) > 0$ for all $r \ge 1$.
   - The exact numerator of $\Phi_0(r) - \Phi_{\ell_N}(r)$, namely $G(r) = r^{N-1} D(r) - (1 + r + \dots + r^{N-1}) N(r)$, shifted to $G(1 + t)$, satisfies `shifted[0] == 0`, `min(shifted) >= 0`, `max(shifted) > 0`, and `shifted[-2:] == [0, 0]`, proving $\Phi_0(r) - \Phi_{\ell_N}(r) > 0$ for every real $r > 1$.

5. **Exact closed-form cross-checks.** At every certified order $6 \le N \le 46$, `run.py` verifies in exact `Fraction` arithmetic both the weak-selection derivative at neutrality ($r = 1$)
   $$\left.\frac{d}{dr}\big(\Phi_0(r) - \Phi_{\ell_N}(r)\big)\right|_{r=1} = \frac{3(n-1)^2}{2(n+1)(3n^3 + 22n^2 + 51n + 20)}$$
   and the strong-selection leading coefficient as $r \to \infty$
   $$\lim_{r \to \infty} r^2 \big(\Phi_0(r) - \Phi_{\ell_N}(r)\big) = \frac{3(n-1)^3}{4n(n+1)^2(4n^2 + n - 1)}.$$

---

## Verification & Performance

- Pure exact integer/rational certification (`numpy` used only inside the untrusted multi-prime oracle, with single-threaded BLAS `OPENBLAS_NUM_THREADS=1`). Compatible with Python 3.9 through 3.13.
- Measured uncontended runtime for all 21 even orders $6, 8, \dots, 46$ under `/usr/bin/time -l python3 -I run.py` (Python 3.13, single-threaded): **`191.6 s` CPU** (`188.81 s` user + `2.76 s` sys; `256.89 s` wall), **`333.0 MiB` peak memory footprint** (`416.9 MiB` max RSS), well inside the 600 s / 2 GiB sandbox limits.
- Output verified by `tools/biology_evidence_check.py` (`OK`) and `tools/biology_claim.py` (`certified: [46, 46]`).
