# Certified Solution for `bd-reducers-of-fixation-exist`: YES (`1`)

## Result

We rigorously prove that **Birth–death (Bd) reducers of fixation exist** (answering Allen et al., *PLoS Comput. Biol.* 2020 in the affirmative) by exhibiting a 4-vertex integer-weighted diamond graph:

$$W = \begin{pmatrix} 0 & 1 & 1 & 0 \\ 1 & 0 & 6 & 1 \\ 1 & 6 & 0 & 1 \\ 0 & 1 & 1 & 0 \end{pmatrix}$$

that satisfies $\Phi_G(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-4}}$ for **every** mutant fitness $r \in (0, 1) \cup (1, \infty)$.

## Exact Closed-Form Identity

$$\Phi_0(r) - \Phi_G(r) = \frac{459\, r^3 (r - 1)^2 (7 r^2 + 1)}{2 (r + 1)(r^2 + 1)\bigl(1232 r^6 + 3464 r^5 + 9557 r^4 + 4174 r^3 + 9557 r^2 + 3464 r + 1232\bigr)}.$$

For every $r > 0$ with $r \neq 1$:
- The numerator $459\, r^3 (r - 1)^2 (7 r^2 + 1)$ is **strictly positive**.
- Every coefficient of the denominator factors is **strictly positive**, so the denominator is **strictly positive**.

Therefore $\Phi_G(r) < \Phi_0(r)$ for all $r \in (0, 1) \cup (1, \infty)$!

## Verification & Dependencies

- **Zero floating-point arithmetic, zero rounding error, zero external dependencies** (Python 3.12 stdlib `fractions.Fraction` and `json` only).
- `run.py` independently:
  1. Solves the **full $2^4 = 16$-state Bd Moran linear system** in exact `fractions.Fraction` arithmetic at 20 distinct rational points ($r = 1/5, \dots, 11$) and confirms exact equality $\Phi_G(r) = P(r)/Q(r)$.
  2. Verifies the exact polynomial identity coefficient-by-coefficient in exact integer arithmetic.
  3. Verifies every coefficient of the denominator polynomials is strictly positive.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["1", "1"]}`.
