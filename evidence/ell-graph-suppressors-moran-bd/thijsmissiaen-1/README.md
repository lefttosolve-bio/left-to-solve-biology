# Certified suppressor proof for $\ell_6$ through $\ell_{22}$ ($N_{\max} = 22$)

## Result

We prove by 100% exact, zero-floating-point arithmetic that every $\ell$-graph $\ell_{2n+2}$ of even order
$N \in \{6, 8, 10, 12, 14, 16, 18, 20, 22\}$ ($n = 2, \dots, 10$) is a strict suppressor of selection
under the Birth–death (Bd) Moran process with uniform initialization:

$$\Phi_{\ell_N}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-N}} \qquad \text{for all } r > 1.$$

This extends the previously proven record $N_{\max} = 10$ (Alcalde Cuesta, González Sequeiros, and Lozano Rojo,
*PLoS ONE* 2017) to $N_{\max} = 22$, certifying six new even orders ($\ell_{12}, \ell_{14}, \ell_{16}, \ell_{18}, \ell_{20}, \ell_{22}$).

## Method and self-certifying proof architecture

1. **Exact symmetry reduction.**
   For $\ell_{2n+2}$ on $V = A \cup B \cup \{a, b\}$ with $|A| = |B| = n$, $A \cup B \cong K_{2n}$,
   $\deg(v) = 2n$ for $v \in A \cup B$, and $\deg(a) = \deg(b) = n + 1$, the automorphism group
   $(S_n \times S_n) \rtimes \mathbb{Z}_2$ lumps the $2^N$-state Bd Markov chain exactly to the
   $4(n+1)^2$-state chain $(i, j, \alpha, \beta)$ and further, via $(A, a) \leftrightarrow (B, b)$, to
   $(n+1)(2n+3)$ canonical states ($M = 2n^2 + 5n + 1$ transient states). Scaling unnormalized transition
   rates by $2n(n+1)$ yields a block-tridiagonal linear system in total mutant count $m = 1, \dots, N-1$:
   $$(D_0 + r D_1 - L - r U)\,\vec{\phi}(r) = r\,\vec{b},$$
   with purely integer matrices $D_0, D_1, L, U$ and integer vector $\vec{b}$.

2. **Exact polynomial discovery (modular block-Thomas + CRT).**
   For each order $N$, we solve the block-tridiagonal system modulo 31-bit primes ($p < 2^{31}$, guaranteeing
   every intermediate product is $< 2^{62} < 2^{63}-1$ in `int64`) using a vectorized K-trailing-axis
   Gaussian elimination solver. Cauchy rational interpolation and Chinese Remainder Theorem (CRT) + rational
   reconstruction yield the candidate common denominator $Q_{\mathrm{full}}(r) \in \mathbb{Z}[r]$ (of degree
   $d = 2n^2 + 4n + 1$) and full polynomial numerator vector $\vec{N}(r) = Q_{\mathrm{full}}(r)\vec{\phi}(r) \in \mathbb{Z}[r]^M$.

3. **Zero-trust $\mathbb{Z}[r]^M$ algebraic certificate.**
   The modular discovery step is *not* trusted. Instead, `run.py` verifies the exact sparse polynomial identity
   $$(D_0 + r D_1 - L - r U)\,\vec{N}(r) \equiv r\,\vec{b}\,Q_{\mathrm{full}}(r) \qquad \text{in } \mathbb{Z}[r]^M$$
   coefficient-by-coefficient for every transient state and every degree $0 \le k \le d + 1$ in arbitrary-precision
   Python `int` arithmetic. Because the transient generator $D_0 + r D_1 - L - r U$ of an irreducible absorbing
   Markov chain is a nonsingular M-matrix for all $r > 0$, and because $Q_{\mathrm{full}}(1+t)$ is verified to
   have strictly positive coefficients (hence $Q_{\mathrm{full}}(r) > 0$ for all $r > 1$), this identity
   mathematically proves that $\vec{\phi}(r) = \vec{N}(r)/Q_{\mathrm{full}}(r)$ is the unique exact fixation
   probability vector for all $r > 0$.

4. **Exact positivity certificate on $(1, \infty)$.**
   Setting $P_N(r) = n\,N_{(0,1,0,0)}(r) + N_{(0,0,0,1)}(r)$ and $Q_N(r) = (n+1)\,Q_{\mathrm{full}}(r)$ gives
   $\Phi_{\ell_N}(r) = P_N(r)/Q_N(r)$. Performing the exact Taylor shift $r = 1 + t$ in $\mathbb{Z}[t]$ and
   forming the exact integer numerator
   $$G_N(t) = P_0(1+t)\,Q_N(1+t) - Q_0(1+t)\,P_N(1+t), \qquad P_0(1+t) = (1+t)^{N-1},\; Q_0(1+t) = \sum_{k=0}^{N-1}(1+t)^k,$$
   we verify for every $N \in \{6, 8, \dots, 22\}$ that:
   - every coefficient of $Q_N(1+t)$ is strictly positive ($> 0$),
   - every coefficient of $G_N(t)$ is non-negative ($\ge 0$) with strictly positive terms (an exact integer
     Sturm root-count fallback on $(0, \infty)$ is also included in `run.py`).

   Hence $G_N(t) > 0$ and $Q_0(1+t) Q_N(1+t) > 0$ for all $t > 0$, proving $\Phi_0(r) - \Phi_{\ell_N}(r) > 0$
   for all $r > 1$ with zero numerical error.

5. **Independent full $2^N$-state cross-checks.**
   `run.py` independently builds the unreduced $2^N$-state Bd Markov chain from the graph adjacency list and
   verifies exact equality against the certified rational functions $P_N(r)/Q_N(r)$:
   - $N = 6$ ($2^6 = 64$ states): exact `fractions.Fraction` equality at $r \in \{3/2, 2, 5/3\}$,
   - $N = 8$ ($2^8 = 256$ states): exact `fractions.Fraction` equality at $r = 3/2$,
   - $N = 10$ ($2^{10} = 1024$ states): exact modular equality across three 31-bit primes at $r \in \{3/2, 2, 5/3\}$.
