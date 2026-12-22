# Certified upper bound `6726192557/10000000000` (`0.6726192557`) for the DNA Chvátal–Sankoff constant

For the [Left to Solve problem `chvatal-sankoff-dna-alphabet`](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet), let $X_n, Y_n$ be independent uniform strings of length $n$ over a 4-letter alphabet and $L_n = \mathrm{LCS}(X_n, Y_n)$. This standalone script certifies the exact rational enclosure:

$$
\frac{1}{4} \le \gamma_4 = \lim_{n\to\infty} \frac{\mathbb{E}[L_n]}{n} \le \frac{6726192557}{10000000000} = 0.6726192557.
$$

- **Improves [PR `#1238` (`tanaeem-moosa-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1238)** (`1681548681/2500000000 = 0.6726194724`) by **`-0.0000002167`**.
- **Improves [PR `#1171` (`mkahugu-4`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1171)** (`0.672766`) by **`-0.0001467`**.
- **Improves the problem benchmark** (`0.678861544257`) by **`-0.0062423`**.

## Attribution and exact changes

This submission builds directly on **`tanaeem-moosa-1` (PR `#1238`)**, **`darbybailey-3` (`#13171`)**, **`mkahugu-4` (PR `#1171`)**, **`Smart-turtle` (`#1083`)**, and **`mrcoven94` (`#634`, `#602`, `#516`, `#412`)**.

All combinatorial cover logic, local consistency checks (`local_checks`), third-symbol transport (`expand`), 2-context `(S, M)` tie-breaking (`PAIRS`, `Q6_S`, `Q6_M` at `1/10^6` resolution), exact integer polishing (`polish_sm`), and exact integer verification (`certify_sm`) remain **verbatim** from PR `#1238`, with **zero extra memory or runtime overhead**.

### Only change: Perron spectral-gradient retuning of `NEW` and `T_NUM`

Using the exact left/right Perron eigenvectors on the `13,088,530`-vertex lifted graph of PR `#1238`, we computed the exact sensitivity of $\gamma_4$ with respect to the 15 four-letter symbol prices `NEW` (up to `dγ/db ≈ +0.0030`) and the match tilt `T` (`dγ/dT ≈ +0.00057`), and took a step along the negative gradient:

- `T_NUM`: `3387599` → **`3381933`** (`T_DEN = 1000000`)
- `NEW`:
  `[19584496, 18734730, 17152500, 16652834, 16604103, 17228062, 16811206, 16632446, 17165451, 16548605, 16647610, 16407571, 15752838, 15799047, 15822544]`
- `HI`: `Fraction(6726192557, 10**10)`

We also tested splitting the single-deletion context `S` into unproved singles (`U`, `code < 15`) versus proved-tie singles (`P`, `15 <= code < 90`), and verified structurally on `part_0` that out of `21,396,313` proved-tie destinations, **exactly `0`** have an unproved-single outgoing edge (`21,360,296` have proved-tie edges), so `pU` drops out identically.

## Exact verification summary

Running `polish_sm` (44 steps) and `certify_sm` on the full `13,088,530`-vertex lifted graph certified:
- `row multiplier = 999000304`
- `minimum batch slack = 272` (`> 0`)
- `certified upper = 6726192557/10000000000 = 0.6726192557`
- Lower endpoint `1/4` (matching equal letters at identical positions).

Because the algorithm, graph size (`13,088,530` vertices), `uint32` transition table, and `int32` polishing are identical to PR `#1238`, peak memory and runtime match PR `#1238` (`~1.5 GiB` RAM, `< 10 min` single-core Python 3.12 + NumPy).
