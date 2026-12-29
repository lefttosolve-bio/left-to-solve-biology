# Certified Lower Bound for the Maximum Tanglegram Crossing Number ($\gamma(16) \ge 48$)

## Result

We exhibit an explicit size-16 tanglegram $T = (L, R, \pi)$ and prove rigorously in **100% exact integer arithmetic** that its exact tangle crossing number is $\mathrm{crt}(T) = 48$, yielding

$$48 \le \gamma(16) \le 56.$$

This improves on the published lower bound $\gamma(16) \ge 44$ (Czabarka, Liu and Székely, *Electron. J. Combin.* 31 (2024), P1.57) by $+4$.

## Explicit Construction

- Both $L$ and $R$ are the complete rooted binary tree on 16 leaves $\{0, \dots, 15\}$:
  $$\texttt{((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))));}$$
- The leaf matching $\pi : \{0, \dots, 15\} \to \{0, \dots, 15\}$ connects leaf $r$ of $R$ to leaf $\pi(r)$ of $L$, given by
  $$\pi = [1, 10, 14, 6, 3, 13, 8, 5, 15, 4, 2, 11, 12, 0, 9, 7].$$

## Exact Verification

For any fixed layout of $L$, two matching edges $(r_1, \pi(r_1))$ and $(r_2, \pi(r_2))$ cross depending solely on the orientation (flip) of their lowest common ancestor $v$ in $R$. Thus the optimal layout of $R$ chooses each internal node $v$'s orientation independently, giving
$$\mathrm{crt}(T) = \min_{\text{layout of } L} \sum_{v \in V_{\mathrm{int}}(R)} \min\big(x_v, \, a_v b_v - x_v\big),$$
where $a_v, b_v$ are the leaf counts of the two child subtrees of $v$, and $x_v$ is the number of pairs $(a \in \mathrm{left}(v), b \in \mathrm{right}(v))$ with $\mathrm{pos}_L(\pi(a)) < \mathrm{pos}_L(\pi(b))$. Reversing the entire layout of $L$ reverses every pair and leaves $\min(x_v, a_v b_v - x_v)$ invariant, so fixing the root flip of $L$ leaves $2^{14} = 16{,}384$ distinct layouts of $L$.

`run.py` evaluates all $16{,}384$ layouts of $L$ in exact integer arithmetic (`np.int16`), confirms $\mathrm{crt}(T) = 48$, and independently verifies a minimizing layout by directly counting all $\binom{16}{2} = 120$ edge-pair inversions.

The upper bound $\gamma(16) \le \frac{1}{2}\binom{16}{2} - \frac{16}{4} = 56$ is Theorem 1 of Czabarka, Liu and Székely (2024).

## Runtime and Resources

`run.py` runs in under 0.1 seconds on a single CPU core using < 20 MB RAM (Python 3.12 stdlib + NumPy).
