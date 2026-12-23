# Certified upper bound 7847/19493 for the random RNA Nussinov constant

For i.i.d. uniform sequences over `{A, C, G, U}`, allowing `{A, U}`, `{C, G}`, and `{G, U}` pairs (in either orientation), disjoint endpoints, no crossings, and minimum hairpin loop length 3 (`j - i - 1 >= 3`), let `beta = lim E[N(X_n)] / n`. This pure-Python exact-integer certificate proves:

$$
\frac{8}{25} \le \beta < \frac{7847}{19493} \approx 0.402554763248.
$$

- **Improvement over PR `#1254` (`mcmorrod-web-1`, `754/1873 ≈ 0.402562733582`):** strictly tighter by exactly `291/36510389 ≈ 7.970334e-6` (`gcd(7847, 19493) = 1`).
- **Improvement over `main` baseline (`10143452/46137344 ≤ beta ≤ 1/2`, targets `L > 0.30`, `U < 0.49`):** beats both targets by a wide margin (`0.32 > 0.30`, `0.4025547632 < 0.49`).

## Prior work and reuse

This submission builds directly on **`mcmorrod-web-1` (PR `#1254`, `754/1873`)** and its full lineage:
`mrcoven94-21` (PR `#966`, `1219/3028`), `mrcoven94-20` (`#955`), `#946`, `#941`, `#939`, `#922`, `#901`, `#863`, `#798`, `#752`, `#691`, `#685`, `#673`, `#655`, `#645` (`AlfredMelson`), `#638`, `#628`, `#604`, `#580`, `#565`, `#471`, `#333`, `#139` (`kernl`), and Clote–Kranakis–Krizanc–Stacho (2007).

Reused **verbatim** from `#1254` (`run.py`):
- Grammar and automaton construction (`build()`, `minimize()`, `productive()`)
- Exact binary-filter bounds `correction(979, 10, 67029719753)` and `correction(972, 9, 38404190200)`
- Emission matrices `emit()`, pairing weights `RN`, pair weight `UN/UD = 8124130363/10^8`, `MASS_ZN/ZD = 170975022/10^9`, `S = 2^61`
- Discount tables `RETAIN` and `RETAIN_GU`, `KEEP`, and `cost()`
- `verify()`, `certificate()` decoder format, and `lower()` returning `Fraction(8, 25)`

## What changed and why every change is rigorously sound

### 1. Retain 100% of linear and branch credit terms (delete `CHOICE`)

In `#1254`, `scalar()` already paid the full entropy penalty `alpha` on **100%** of all `80,577` linear terms and `387,586` branch terms, while `calculate()` only credited the sparse subset marked in the `46,528`-byte `CHOICE` bitmap (`38,500/80,577` linear, `68,000/387,586` branch-1, `25,000/387,586` branch-2).

Because every term in the factored linear and branch circuits is nonnegative and monotone, keeping **all 100%** of `linear[1]` (`80,577` terms), `branch[1]` (`387,586` terms), and `branch[2]` (`387,586` terms) is **strictly stronger and 100% sound**, adds **zero** `alpha` cost, and deletes the `46,528`-byte `CHOICE` blob entirely:
- `make(True)` matches `#1254`'s `make(0)` verbatim; `make(False)` retains all grouped terms and satisfies `sum(len(k)//2 * len(v)) < 10^7` (`2,196,452` linear, `5,686,764` branch).
- Because `branch[1] == branch[2]`, we build and partition the branch circuit once (`first = more = circ(branch[1])`, `p1 = partition(first); sets = [partition(None), p1, p1]`, `dup1 = repeated(first); duplicates = (dup1, dup1)`).
- At the final branch checkpoint `k == 66`, `old = previous.pop(key)` frees entries safely (subsequent hits within `k == 66` return early via `if key in shared:`), and `if k < 66 and key in later:` skips storing unused future entries.
- All `fits(v, invalid)`, `max(L) < 2^27`, and `max(R) < 2^30` lane guards hold unchanged.

### 2. Tighter `ZN` and exact rational claim `QN / QD`

With the strictly larger credit `D` at the exact same `MASS_ZN = 170975022`, `alpha = 1012530652397573468363 / 343597383680000000000000` (`≈ 0.002946852044`), and `c = 6873994042538042930167 / 1717986918400000000000000` (`≈ 0.004001191143`), the matrix supersolution closes cleanly at:
- `ZN = 170,981,027` (`+5,989` above `#1254`'s `170,975,038`; satisfies `0 < MASS_ZN = 170975022 <= ZN < ZD = 10^9`).
- Guard updated to `require(0 < QN and QN * 1873 < 754 * QD)`.
- Exact degree-7 alternating Taylor check `UN^QN * t.num^QD > UD^QN * t.den^QD` proves `beta <= 0.402554759390 < 7847/19493 = 0.402554763248`.

### 3. Re-packed `DATA` certificate

The `9,861` verified `b = 21`-bit log-mantissa 16-tuples (`8,014` unique rows, exact same `certificate()` decoder format as `#1254`) were generated from a float64 fixed-point solve and rounded up to exact integer feasibility (`0` failures on round 1, `335,746` matrix inequalities verified). Table rows are ordered by `(r[0] // 4096, r[5] // 4096, r)` before transposed 16×4-byte delta encoding, `lzma` (`PRESET_EXTREME`) compression, and base85 encoding (`415,110` B). Total `run.py` is **`479,529` B** (`572` B smaller than `#1254`'s `480,101` B and `20,471` B under the `500,000` B limit).

## Verification

- **File sizes:** `run.py` = `479,529` B (`< 500,000` B), `claim.json` = `37` B.
- **SHA-256 hashes:**
  - `run.py`: `997015a275003e50aa4a5369eda44d9f106b2f510adcb061b527b07ee657094f`
  - `claim.json`: `1b18d122c63bb6a61f71e2140255dd13529850c68e632fdb8877d0f62d23d767`
- **`python -O run.py` check:** exits `1` (refuses optimized mode via `if not __debug__: raise SystemExit(1)`).
- **Standalone `python -I run.py` (`phys-venv`, CPython 3.12):** exit `0`, wall `294,978 ms` (`295.0 s`), CPU `293,709 ms`, peak RSS `1,646,328 KiB` (`~1,608 MiB < 2 GiB`), stdout `{"interval": ["8/25", "7847/19493"]}`.
- **`biology_evidence_check.py`:** `OK: ready for its check`.
- **Sandboxed `BIOLOGY_SANDBOX=unshare tools/biology_run.sh`:** exit `0` after `297 s` — `certified: the run's interval [8/25, 7847/19493] lies inside the claimed [8/25, 7847/19493] (exact rational comparison)`; `target established: lower bound 8/25 > 3/10; upper bound 7847/19493 < 49/100`.
