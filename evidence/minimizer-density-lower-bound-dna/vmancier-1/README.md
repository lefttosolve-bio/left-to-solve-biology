# Certified Exact Optimal DNA Forward Sampling Scheme for $(w, k) = (3, 4)$

## Result

We exhibit an explicit forward sampling scheme $f : \{0, 1, 2, 3\}^6 \to \{0, 1, 2\}$ for DNA $k$-mers ($\sigma = 4$, $(w, k) = (3, 4)$) that achieves the exact Kille et al. (2024) universal density lower bound:

$$g_4(3, 4) = \frac{7024}{16384} = \frac{439}{1024}.$$

## Method

- The 4,096-entry lookup table was found using OR-Tools CP-SAT (`ortools 9.15.6755`, 8 workers) with exact necklace cutting planes and warm-start hints, proving optimality at `charged = 7024` out of $4^7 = 16,384$ contexts in 55.67 seconds.
- `run.py` embeds the complete 4,096-entry lookup table directly and verifies it independently with **no external dependencies**.

## Verification & Error Analysis

- **Zero floating-point arithmetic, zero rounding error.**
- Uses **only the Python 3.12 standard library** (`fractions.Fraction`, `json`, `math`).
- Enumerates all $4^7 = 16,384$ contexts $(u, v)$, checking:
  1. $f(u) \in \{0, 1, 2\}$ for every window $u \in \{0,1,2,3\}^6$,
  2. Forward condition $f(u) \le f(v) + 1$ for every context (0 violations),
  3. Exact charged count $= 7024 = M_4(1)\lceil 1/3 \rceil + M_4(7)\lceil 7/3 \rceil$,
  4. Exact density $= \text{Fraction}(7024, 16384) = \text{Fraction}(439, 1024)$.
- Runtime: `< 0.1` seconds on a single core.
- Last-line output: `{"interval": ["439/1024", "439/1024"]}`.
