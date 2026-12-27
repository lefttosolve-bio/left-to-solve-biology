# klarner-constant-lattice-animals: certified upper bound 452349923/100000000 = 4.52349923

Problem: https://lefttosolve.com/biology/p/klarner-constant-lattice-animals

## Result

This submission certifies in exact rational arithmetic (`fractions.Fraction`, zero floating-point operations in verification) that Klarner's growth constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ of fixed square-lattice polyominoes satisfies

$$\lambda \le \frac{452349923}{100000000} = 4.52349923,$$

giving the enclosure

$$\lambda \in \left[4.00253,\; \frac{452349923}{100000000}\right].$$

Only the **upper endpoint** is proved and certified here. The lower endpoint `4.00253` is the published twisted-cylinder theorem of Barequet, Rote, and Shalah (ESA 2015 / *Commun. ACM* 2016), quoted verbatim and not recomputed.

## Credit and comparison

This certificate pushes the exact 17-variable monotone corner-neighbourhood convolution system of **Vuong Bui** (*A convolutional approach to bounding the number of polyominoes*, arXiv:2511.00461v2, Section 4, Lemma `lem:full`) to within $2 \times 10^{-9}$ of its exact fold-bifurcation limit ($\lambda^* \approx 4.523499228435941$):

- **Bui (2026, arXiv:2511.00461v2):** `4.5238`
- **PR #70 (`rhadbangto-1`, same 17-variable system):** `4.523502`
- **PR #165 (`Zjjj10-1`, same 17-variable system):** `4.5235`
- **This submission (`andreasfp96-stack-1`):** `452349923/100000000 = 4.52349923`

Note that separate, larger strip-transfer-matrix upper bounds exist in the open PR queue (reaching around `4.152`); this submission specifically gives a tiny, instantaneous (`< 1 s`), zero-float refinement of Bui's published 17-variable algebraic system.

## Method and why verification is exact

Bui's Section 4 establishes 17 convolution inequalities relating generating functions $(C, D, E, F, G, H, P, Q, R, S, T, U, V, W, X, Y, Z)$ counting corner-neighbourhood occurrences over all $n$-cell polyominoes:

```text
C = z + z E,               D = z + z G,               E = z + z F,
F = G + P,                 G = E + Q,                 H = D + S,
P = E H + Q D + X R + V Y + U Y Z,
Q = z G + z G E + z^2 (U + T G + R U),
R = Y + W,
S = z G + z E^2 + z^2 T + z^2 X G + z^2 Y U,
T = X + V,
U = D H + S D + Y R + W Y + U Z^2,
V = z S + z^2 (G^2 + T E + R T),
W = z S + z^2 (E G + X E + Y T),
X = z D + z^2 (G + U),     Y = z C + z^2 (G + T),     Z = z C + z^2 (E + X).
```

Because every right-hand side is monotone (nonnegative polynomial in $z$ and the 17 variables), if there exists a strictly positive vector $v = (C, \dots, Z) > 0$ satisfying $F(v, z) \le v$ componentwise at $z = \zeta = 100000000 / 452349923$, then by induction the monotone sequence $v^{(0)} = 0$, $v^{(t+1)} = F(v^{(t)}, \zeta)$ satisfies $0 \le v^{(t)} \le v$ for all $t \ge 0$, so all 17 generating functions converge at $\zeta$ and hence $\lambda \le 1/\zeta = 452349923/100000000$.

`run.py` stores the 17 exact rational coordinates with denominator $10^{14}$ (found offline via 50-digit `decimal` Newton refinement plus a positive step along the dominant Jacobian eigenvector) and checks `v[k] > 0` and `v[k] - rhs[k] > 0` for all 17 variables in exact `fractions.Fraction` arithmetic. Every inequality passes with strict positive slack (`min_slack ≈ 2.15e-14`).

## Dependencies and runtime

- Pure Python 3.12 standard library (`json`, `fractions.Fraction`); zero floating-point operations, zero external files, zero network access.
- Expected runtime: under 1 second on a single CPU core.
