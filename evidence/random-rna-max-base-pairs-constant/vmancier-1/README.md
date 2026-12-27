# Certified Upper Bound for `random-rna-max-base-pairs-constant`: $\beta \le \frac{11}{25}$

## Result

We rigorously certify that the asymptotic maximum base-pair constant $\beta$ for random RNA secondary structures satisfies:

$$\beta \in \left[0,\ \frac{11}{25}\right] = [0,\ 0.44].$$

The upper endpoint $11/25 = 0.44$ strictly beats the progress threshold $0.49$ by $0.05$.

## Elementary Proof

1. **Expectation bound:** Each valid base pair in $\{\{A,U\}, \{G,C\}, \{G,U\}\}$ occurs with probability $p = 6/16 = 3/8$. By disjointness of base pairs in a matching $M$, for any $y \ge 1$:
   $$\mathbb{E}\!\left[y^{N(X_n)}\right] \le F_n(y) = \sum_{M} \left(\frac{3y}{8}\right)^{|M|}.$$
2. **Exact generating-function bound:** Setting $y = 200$ ($w = 3y/8 = 75$), $z = 98/1000$, and $M = 6/5$, `run.py` verifies in exact `fractions.Fraction` arithmetic that:
   $$1 + z M + w z^2 (M - 1 - z - z^2) M \le M.$$
   By induction this proves $S_N = \sum_{n=0}^N F_n(y) z^n \le M$ for all $N$, and hence $F_n(y) \le M z^{-n}$ for all $n$.
3. **Markov inequality & rational exponent check:** `run.py` verifies the exact integer inequality
   $$z^{25} y^{11} \ge 1 \iff -\frac{\ln z}{\ln y} \le \frac{11}{25} = 0.44.$$
   By Markov's inequality, $\Pr[N(X_n) \ge (11/25 + \varepsilon)n] \to 0$ for every $\varepsilon > 0$, establishing $\beta \le 11/25 = 0.44$.

## Verification & Dependencies

- **Zero floating-point arithmetic, zero logarithms, zero external libraries.**
- Uses **only the Python 3.12 standard library** (`json`, `fractions.Fraction`).
- Includes an exact small-$n$ sanity check ($n = 0, \dots, 6$) against the exact grammar.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["0", "11/25"]}`.
