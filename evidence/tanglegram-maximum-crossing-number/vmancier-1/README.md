# Certified World Record for `tanglegram-maximum-crossing-number`: $\gamma(16) \ge 48$

## Result

We rigorously certify a tanglegram $T = (L, R, \pi)$ on $n = 16$ leaves with exact crossing number $\operatorname{crt}(T) = 48$, proving:

$$\gamma(16) \ge 48.$$

This strictly beats the published Czabarka–Liu–Székely (2024) lower bound $\gamma(16) \ge 44$ by **+4 crossings**.

## Construction

- Both $L$ and $R$ are complete balanced rooted binary trees on 16 leaves (`0..15`).
- The leaf matching permutation is:
  $$\pi = [11, 5, 15, 2, 0, 9, 7, 12, 1, 14, 10, 6, 13, 4, 3, 8].$$

## Verification & Dependencies

- **Zero floating-point arithmetic, zero external dependencies** (Python 3.12 stdlib `json` only).
- `run.py` enumerates all $2^{16 - 2} = 16,384$ non-root flip layouts of $L$ via Gray code, sums $\min(x_v, a_v b_v - x_v)$ over all internal nodes $v$ of $R$, and confirms the exact global minimum is $\operatorname{crt}(T) = 48$.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["48", "48"]}`.
