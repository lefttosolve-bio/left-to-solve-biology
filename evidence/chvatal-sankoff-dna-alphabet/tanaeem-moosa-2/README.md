# Certified upper bound `1681546451/2500000000` (`0.6726185804`) for the DNA Chvátal–Sankoff constant (tanaeem-moosa-2)

For the [Left to Solve problem `chvatal-sankoff-dna-alphabet`](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet), let $X_n, Y_n$ be independent uniform strings of length $n$ over a 4-letter alphabet and $L_n = \mathrm{LCS}(X_n, Y_n)$. This standalone script certifies the exact rational enclosure:

$$
\frac{1}{4} \le \gamma_4 = \lim_{n \to \infty} \frac{\mathbb{E}[L_n]}{n} \le \frac{1681546451}{2500000000} = 0.6726185804.
$$

- **Improves [PR `#1262` (`nvgo555-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1262)** (`6726192557/10000000000 = 0.6726192557`) by **`-0.0000006753`** (`-6.753e-7`).
- **Improves [PR `#1238` (`tanaeem-moosa-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1238)** (`1681548681/2500000000 = 0.6726194724`) by **`-0.0000008920`** (`-8.920e-7`).
- **Improves [PR `#1171` (`mkahugu-4`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1171)** (`0.672766`) by **`-0.0001474`**.

## What changed over PR `#1238` / `#1262`

All combinatorial cover logic, local consistency checks (`local_checks`), third-symbol transport (`expand`), 2-context `(S, M)` tie-breaking (`Q6_S`, `Q6_M`), and exact integer verification (`certify_sm`) remain **verbatim** from PR `#1238`. Three targeted improvements deliver `-6.753e-7` below `#1262` with zero extra memory and faster per-step polishing:

1. **Retained PR `#1238`'s stronger `(NEW, T_NUM)` parameters (`T_NUM = 3387599`)**: PR `#1238`'s true Perron upper bound at converged row multiplier `R = 10^9` is `0.6726180407` (vs `0.6726189239` for `#1262`'s `T_NUM = 3381933`). `#1238` previously returned `0.6726194724` only because `polish_sm` stopped after 44 steps at `R = 1,000,001,316`.
2. **Tighter zero-bucket tie weight (`DEN_P = 10^9`, up from `10^6`)**: `PAIRS = [(1, 1), (999999999, 999999999), (999999999, 1), (1, 999999999), (500000000, 500000000)]` shrinks the `"0"`-bucket tie weight by `1000×` (verified symmetrically in `sixth()` and `certify_sm()` with exact `Fraction` arithmetic).
3. **Cache-friendly interleaved `uint64` gather in `polish_sm()` + 58 steps**: Storing `(u, w)` as a contiguous `(n + 1, 2)` `int32` array viewed as `uint64` halves random DRAM cache misses during `np.take`, cutting `polish_sm()` step time from `~5.8s/step` to `~4.17s/step` (`1.4×` faster, bit-exact, zero extra memory). Running 58 steps instead of 44 converges `row multiplier` down to **`1,000,000,496`** (`minimum batch slack = 5,749 > 0`) inside **`489.9s` (`8m09.9s`)**.

Note: `polish_sm()` only proposes the nonnegative `int32` vector `(u, w)`. Exact acceptance is performed solely by `certify_sm()` using `int64` arithmetic and exact `Fraction` rate/log bounds (`upper_scalar`).

## Exact verification summary

Executed via `unshare -rn python3 -I -B run.py` (`49.5 KB`, single-threaded OpenBLAS configured before importing NumPy, `~1.49 GiB` peak RSS, zero network, zero `pickle`):
- `expanded 13088530` (exact lifted graph from `growth(10100000, 190)`)
- `step 24 strict row cap 1000112035 den 999997209 mx 1522844862`
- `step 30 strict row cap 1000032093 den 999999669 mx 1522716143`
- `step 36 strict row cap 1000007547 den 1000000000 mx 1522677123`
- `step 42 strict row cap 1000001781 den 1000000035 mx 1522666795`
- `step 48 strict row cap 1000000904 den 1000000036 mx 1522664338`
- `step 54 strict row cap 1000000683 den 1000000035 mx 1522663854`
- `row multiplier 1000000496 minimum batch slack 5749`
- `certified upper 1681546451/2500000000` (`0.6726185804`)
- Output: `{"interval": ["1/4", "1681546451/2500000000"]}`
- Runtime: `8m09.884s` (`user 8m0.870s, sys 0m1.542s`)

## Attribution

Builds directly on `tanaeem-moosa-1` (PR `#1238`), `nvgo555-1` (PR `#1262`), `darbybailey-3` (`#13171`), `mkahugu-4` (PR `#1171`), `Smart-turtle` (`#1083`), and `mrcoven94` (`#634`, `#602`, `#516`, `#412`).
