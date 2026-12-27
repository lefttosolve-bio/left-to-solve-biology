# Certified upper bound 3794/9425 for the random RNA Nussinov constant

For i.i.d. uniform sequences over `{A, C, G, U}`, allowing `{A, U}`, `{C, G}`, and `{G, U}` pairs (in either orientation), disjoint endpoints, no crossings, and minimum hairpin loop length 3 (`j - i - 1 >= 3`), let `beta = lim E[N(X_n)] / n`. This pure-Python exact-integer certificate proves:

$$
\frac{8}{25} \le \beta < \frac{3794}{9425} \approx 0.402546419098.
$$

- **Improvement over PR `#1276` (`tanaeem-moosa-1`, `7847/19493 ≈ 0.402554763248`):** strictly tighter by exactly `1533/183721525 ≈ 8.344150e-6` (`gcd(3794, 9425) = 1`), with less than half the denominator (`9425` vs `19493`).
- **Improvement over PR `#1254` (`mcmorrod-web-1`, `754/1873 ≈ 0.402562733582`):** strictly tighter by exactly `288/17653025 ≈ 1.631448e-5`.
- **Improvement over `main` baseline (`10143452/46137344 ≤ beta ≤ 1/2`, targets `L > 0.30`, `U < 0.49`):** beats both targets by a wide margin (`0.32 > 0.30`, `0.4025464191 < 0.49`).

## Prior work and reuse

This submission builds directly on **`tanaeem-moosa-1` (PR `#1276`, `7847/19493`)**, **`mcmorrod-web-1` (PR `#1254`, `754/1873`)**, and the full lineage:
`mrcoven94-21` (PR `#966`, `1219/3028`), `mrcoven94-20` (`#955`), `#946`, `#941`, `#939`, `#922`, `#901`, `#863`, `#798`, `#752`, `#691`, `#685`, `#673`, `#655`, `#645` (`AlfredMelson`), `#638`, `#628`, `#604`, `#580`, `#565`, `#471`, `#333`, `#139` (`kernl`), and Clote–Kranakis–Krizanc–Stacho (2007).

Reused from `#1276` (`run.py`):
- Grammar and automaton construction (`build()`, `minimize()`, `productive()`)
- Full 100%-credit factored linear and branch circuits (no `CHOICE` bitmap)
- Exact binary-filter bounds `correction(979, 10, 67029719753)` and `correction(972, 9, 38404190200)`
- Emission matrices `emit()`, pairing weights `RN`, pair weight `UN/UD = 8124130363/10^8`, `ZD = 10^9`, `S = 2^61`
- Discount tables `RETAIN` (67 extended WC rows) and `RETAIN_GU` (`{79: (9611, 8945), 80: (6980,)}`), `KEEP`, and `cost()`
- `verify()`, `certificate()` decoder format, and `lower()` returning `Fraction(8, 25)`

## What changed and why every change is rigorously sound

### 1. Self-consistent `MASS_ZN ≈ ZN` feedback amplification

In `#1276`, retaining 100% of the factored linear and branch credit terms increased the credit `D`, allowing `ZN` to rise from `170,975,038` to `170,981,027`, while `MASS_ZN` remained frozen at `#1254`'s value `170,975,022`. Because the credit map `D(MASS_ZN)` grows monotonically with `MASS_ZN` with fixed-point sensitivity `s_z ≈ 0.392`, converging `MASS_ZN` toward `ZN` triggers the feedback amplification factor `M = 1 / (1 - s_z) ≈ 1.644x`.

Updating to:
- `MASS_ZN = 170,986,951` (`+11,929` above `#1276`'s `170,975,022`)
- `ZN = 170,987,305` (`+6,278` above `#1276`'s `170,981,027`; satisfies `0 < MASS_ZN <= ZN < ZD = 10^9`)
- Exact entropy cost `alpha = 1012530652397573468363 / 343597383680000000000000` (`≈ 0.002946852044`) and total cost `c = 0.004001191143492494` (identical to `#1276`)
- Guard updated to `require(0 < QN and QN * 19493 < 7847 * QD)`
- Exact degree-7 alternating Taylor check `UN^QN * t.num^QD > UD^QN * t.den^QD` proves `beta <= 0.402546409762 < 3794/9425 = 0.402546419098`.

### 2. Re-packed `DATA` certificate (nearest-neighbor row ordering)

The `9,861` verified `b = 21`-bit log-mantissa 16-tuples (`7,991` unique rows, exact same `certificate()` decoder format) were initialized from a float64 fixed-point solve and rounded up to exact integer feasibility (`0` failures across all `335,746` matrix inequalities after 1 repair pass). Nearest-neighbor L1 ordering before transposed `16 x 4`-byte delta encoding, `lzma` (`PRESET_EXTREME`), and base85 encoding cuts `DATA` from `415,110` B to `370,330` B, reducing `run.py` to **`435,624` B** (`43,905` B smaller than `#1276`'s `479,529` B and `64,376` B under the `500,000` B limit).

### 3. Bit-exact pure-Python speedups in `calculate()`

To keep single-CPU exact verification comfortably inside the 10-minute sandbox budget with lower memory usage, `calculate()` applies five bit-exact optimizations (verified bit-for-bit identical on all `10,198` credit entries at `k = 1..8`):
- **Dedicated `mul(x, y)`** omitting `ZERO` unpacking/addition in the five `mac(ZERO, ...)` sites inside `calculate()` (`mac` remains unchanged for `verify()`).
- **2-level Strassen `convolution(x, y)`** (`49` big-integer multiplications per 4x4 packed polynomial product instead of `56`).
- **Exact-repeat dict `pref_cache`** replacing the thrashing `@lru_cache(768)` on `prefix()` (which had `10,847` unique `(l, i)` keys) and removing the unhit `@lru_cache(640)` decorators on `arm()` and `right()`.
- **Active-lane `mask29` truncation & zero-skipping** in `joint()` / `fork()`: since `GAP = 28` gives `w = 29` at all six junctions (`k = 8, 16, 25, 36, 49, 66`) and `fork()` shifts left by `g + 2 >= 2` lanes before masking to `w = 29` post-rise lanes, lanes `>= 29` of `next_left`, `next_right`, and `previous` can never enter any output lane. Full `fits(a, beyond_left)` and `fits(b, beyond_right)` guards remain enforced before masking.
- **Preserving `gc.disable()` state** around the `k = 1..80` loop (via `_gc_was = gc.isenabled()`).

## Verification

- **File sizes:** `run.py` = `435,624` B (`< 500,000` B), `claim.json` = `36` B.
- **SHA-256 hashes:**
  - `run.py`: `f119ca06d0f18614fb7ff37ced244d72c6ae641834279f2c483115af6c15f7a7`
  - `claim.json`: `c6969b360b44e49972f2b2463904b0247fcd186fec9835f67955983e9bbb701b`
- **`python -O run.py` (Docker):** exits `1` (refuses optimized mode via `if not __debug__: raise SystemExit(1)`).
- **`biology_evidence_check.py`:** `OK: ready for its check` (exit `0`).
- **Docker `tools/biology_run.sh` (`--network none --cpus 1 --memory 2g --read-only`, `lts-biology-run:ba0c7bb96b07`):** exit `0` after `480 s` (`120 s` headroom under `600 s`) — `certified: the run's interval [8/25, 3794/9425] lies inside the claimed [8/25, 3794/9425] (exact rational comparison)`; `target established: lower bound 8/25 > 3/10; upper bound 3794/9425 < 49/100`.
- **Peak RSS (during `calculate()`):** `1,497,056 KiB` (`~1,462 MiB < 2 GiB`).
