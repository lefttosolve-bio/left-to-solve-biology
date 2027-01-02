# Certified Lower Bound for Tanglegram Maximum Crossing Number: `gamma(16) >= 48`

## Result

We exhibit an explicit size-16 tanglegram $T = (L, R, \pi)$ with exact tangle crossing number

$$\mathrm{crt}(T) = 48$$

certifying the enclosure

$$\gamma(16) \in [48,\; 56].$$

- **Lower endpoint (`48`):** Proven by exact exhaustive enumeration of all $2^{14} = 16{,}384$ layouts of $L$ in `run.py`. This exceeds the published lower bound $\gamma(16) \ge 44$ (Czabarka–Liu–Székely 2024, arXiv:2307.04309) by **+4 crossings**.
- **Upper endpoint (`56`):** Published upper bound $\gamma(n) \le \frac{1}{2}\binom{n}{2} - \frac{n}{4}$ evaluated at $n = 16$: $60 - 4 = 56$ (Czabarka–Liu–Székely 2024).

## Construction

Both $L$ and $R$ are the complete rooted binary tree of height 4 on leaves $\{0, 1, \dots, 15\}$ (15 internal vertices each; leaves partitioned recursively as `((0..3),(4..7)), ((8..11),(12..15))` down to pairs `(2k, 2k+1)`).

The perfect matching $\pi : L \to R$ sends leaf $i$ of $L$ to leaf $\pi(i)$ of $R$:

```text
pi = [3, 9, 13, 4, 15, 1, 6, 11, 8, 5, 0, 14, 10, 2, 7, 12]
```

## Exact Verification and Error Analysis

`run.py` uses **pure Python standard-library integer arithmetic** (zero floating-point operations, zero external libraries, zero network):

1. Validates that $\pi$ is a bijection on $\{0, \dots, 15\}$.
2. Enumerates all $2^{n-2} = 16{,}384$ layouts of $L$ (fixing the root orientation of $L$, since reversing the entire layout of $L$ simultaneously reverses every pair order and leaves every internal vertex's optimal crossing count $\min(x_v, a_v b_v - x_v)$ invariant).
3. For each layout of $L$ and each internal vertex $v$ of $R$ with child leaf-sets $A_v, B_v$ mapped to $L$ via $\pi^{-1}$, computes the exact count
   $$x_v = |\{(u, w) \in A_v \times B_v : \mathrm{pos}_L(u) < \mathrm{pos}_L(w)\}|$$
   and sums $\min(x_v, |A_v||B_v| - x_v)$ over all 15 internal vertices of $R$. Because the flips at distinct internal vertices of $R$ act on disjoint pairs of matching edges (partitioned by lowest common ancestor in $R$), this sum is the exact minimum crossing number over all $2^{15}$ layouts of $R$.
4. Takes the exact minimum over all $16{,}384$ layouts of $L$, obtaining $\mathrm{crt}(T) = 48$.
5. Independently constructs an optimal layout pair $(L^*, R^*)$ and counts all $\binom{16}{2} = 120$ edge pairs explicitly, confirming `48` crossings.

There is no rounding or approximation error anywhere in `run.py`.

## References

- É. Czabarka, J. Liu, L. A. Székely, *On the maximum tanglegram crossing number*, Electron. J. Combin. 31(1) (2024) P1.57, arXiv:2307.04309.
- K. Anderson, É. Czabarka, L. A. Székely, *Tanglegrams with maximum crossing number*, arXiv:1709.08119.
