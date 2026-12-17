# Certified Suppressor Proof for $\ell$-Graphs of Orders $6 \le 2n+2 \le 20$

## Result
We certify that every $\ell$-graph $\ell_{2n+2}$ of even order $6, 8, 10, 12, 14, 16, 18, 20$ ($2 \le n \le 9$) is a suppressor of selection for the Birth–death Moran process for all $r > 1$, advancing the certified record from $N_{\max} = 10$ to $N_{\max} = 20$.

## Method
1. **Symmetry-Reduced Markov Chain**: Using the automorphism symmetry of $A$, $B$, and the swap $(A, a) \leftrightarrow (B, b)$, the state space reduces to equivalence classes $(i, j, \alpha, \beta)$ with $0 < i+j+\alpha+\beta < 2n+2$. Multiplying each row by $2n(n+1)$ yields an exact integer-coefficient linear system $A(r)\phi(r) = b(r)$ whose entries are affine-linear in $r$.
2. **Exact Rational Function via Hadamard-Bounded CRT**: For each $n \in \{2,\dots,9\}$ with $M$ non-absorbing states, $\det A(r)$ and $N(r) = (2n\phi_A(r) + 2\phi_a(r))\det A(r)$ are polynomials in $\mathbb{Z}[r]$ of degree at most $M$. We compute an explicit Hadamard upper bound on $|\det A(r_0)|$ and $|N(r_0)|$ for $r_0 \in \{1,\dots,M+1\}$, solve $A(r_0)\phi(r_0)=b(r_0)$ modulo sufficiently many 61-bit primes $p_t$ so $\prod p_t > 2H$, and reconstruct exact integer polynomials $D(r), N(r) \in \mathbb{Z}[r]$ via Chinese Remainder Theorem and exact integer Newton interpolation.
3. **Positivity Certificate on $(1, \infty)$**: Writing $\Phi_0(r) - \Phi_{\ell_{2n+2}}(r) = \frac{P_{\text{diff}}(r)}{N D(r) (1+r+\dots+r^{N-1})}$, we expand $D(1+u)$ and $P_{\text{diff}}(1+u)$ in powers of $u = r - 1$ and verify that every coefficient is non-negative and at least one is strictly positive, proving $D(r) > 0$ and $\Phi_0(r) > \Phi_{\ell_{2n+2}}(r)$ for all $r > 1$.
