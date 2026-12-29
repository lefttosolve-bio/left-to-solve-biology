# Certified Optimal $(w, k) = (3, 4)$ DNA Forward Sampling Scheme ($d(f) = 439/1024$)

## Result

We exhibit an explicit $(w, k) = (3, 4)$-forward sampling scheme $f : \Sigma^6 \to \{0, 1, 2\}$ over the DNA alphabet $\Sigma = \{A, C, G, T\}$ ($\sigma = 4$) and prove in **100% exact integer arithmetic** that it attains the exact Kille et al. (2024) lower bound:

$$d(f) = g_4(3, 4) = \frac{7024}{16384} = \frac{439}{1024}.$$

This settles the smallest open $\sigma = 4$ case of Conjecture 1 of Kille, Groot Koerkamp, McAdams, Liu and Treangen (*Bioinformatics* 41(1) btae736, 2024), establishing that the exact optimal density for $(w, k) = (3, 4)$ on DNA is $439/1024$.

## Exact Verification

1. **Encoding:** `run.py` embeds the complete $4^6 = 4{,}096$-entry lookup table $f(u) \in \{0, 1, 2\}$ indexed by the base-4 integer encoding of $u \in \Sigma^6$ (6 characters of length $w + k - 1 = 6$).
2. **Forward Property:** `run.py` enumerates all $4^7 = 16{,}384$ contexts $S \in \Sigma^7$ with prefix $u = \lfloor S / 4 \rfloor$ and suffix $v = S \bmod 4096$, verifying $f(u) \le f(v) + 1$ for every $S$ (0 violations).
3. **Exact Charged Count and Lower Bound Match:** `run.py` counts all charged contexts $\{S \in \Sigma^7 : f(u) \ne f(v) + 1\}$ directly, obtaining exactly $7{,}024$, and verifies equality with the exact Kille et al. (2024) universal lower bound
   $$g_4(3, 4) = 4^{-7} \sum_{p \mid 7} M_4(p) \lceil p / 3 \rceil = 4^{-7} \left(4 \cdot 1 + \frac{4^7 - 4}{7} \cdot 3\right) = \frac{7024}{16384} = \frac{439}{1024}.$$

Since $d(f) \ge g_4(3, 4)$ holds for every $(3, 4)$-forward scheme and our explicit scheme achieves equality, the optimal density lies in the exact degenerate interval $[439/1024, \, 439/1024]$.

## Runtime and Resources

`run.py` uses only the Python 3.12 standard library (`json`, `fractions`) and completes in under 0.05 seconds on a single CPU core.
