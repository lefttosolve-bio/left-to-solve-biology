# Certified Lower Bound gamma(16) >= 48 for Tanglegram Maximum Crossing Number

## Result
This submission exhibits an explicit size-$16$ tanglegram $T = (L, R, \pi)$ with exact tanglegram crossing number
$$\mathrm{crt}(T) = 48,$$
establishing $\gamma(16) \ge 48$ and improving the published lower bound $\gamma(16) \ge 44$ (and the target $\mathrm{crt} \ge 45$) by $+4$.

## Tanglegram Specification
- Both $L$ and $R$ are the complete binary tree on $n = 16$ leaves (internal nodes $0, \dots, 14$ with children $2u+1, 2u+2$; leaves $15, \dots, 30$ corresponding to leaf indices $0, \dots, 15$).
- The leaf matching $\pi : \{0,\dots,15\} \to \{0,\dots,15\}$ maps leaf $i$ of $L$ to leaf $\pi(i)$ of $R$:
  `PI = [2, 14, 5, 9, 10, 1, 6, 13, 3, 11, 4, 12, 0, 15, 7, 8]`.

## Method
We searched over matchings between complete binary trees of size $16$ using simulated annealing in C++ with an exact Gray-code evaluator over all $2^{14} = 16{,}384$ layouts of $L$.

## Verification and Error Analysis
`run.py` performs a completely self-contained, exact integer verification with zero floating-point arithmetic:
1. Validates that `PARENT_L` and `PARENT_R` define valid rooted binary trees on $16$ leaves and that `PI` is a bijection on $\{0,\dots,15\}$.
2. Enumerates all $2^{14} = 16{,}384$ layouts of $L$ (fixing the root flip bit to $0$ without loss of generality, since reversing both $L$ and $R$ preserves every crossing).
3. For each layout of $L$, computes the exact minimum crossing number over all layouts of $R$ via the independent-LCA formula $\sum_{v} \min(x_v, |A_v||B_v| - x_v)$, where $x_v$ is the exact count of leaf pairs $(a \in A_v, b \in B_v)$ ordered $a$ before $b$ on the $L$ side.
4. Takes the exact minimum over all $16{,}384$ layouts, certifying $\mathrm{crt}(T) = 48$ with zero approximation error.
