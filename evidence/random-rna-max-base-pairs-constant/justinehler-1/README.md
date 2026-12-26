# Certified upper bound 3492/8675 for the random RNA Nussinov constant

For i.i.d. uniform sequences over `{A, C, G, U}`, allowing `{A, U}`, `{C, G}`, and `{G, U}` pairs (in either orientation), disjoint endpoints, no crossings, and minimum hairpin loop length 3 (`j - i - 1 >= 3`), let `beta = lim E[N(X_n)] / n`. This pure-Python exact-integer certificate proves:

$$
\frac{8}{25} \le \beta < \frac{3492}{8675} \approx 0.402536023055.
$$

- **Improvement over PR `#1296` (`mcmorrod-web-2`, `3794/9425 ≈ 0.402546419098`):** strictly tighter by exactly `34/3270475 ≈ 1.039604e-05` (`gcd(3492, 8675) = 1`).
- **Improvement over PR `#1276` (`tanaeem-moosa-1`, `7847/19493 ≈ 0.402554763248`):** strictly tighter by `3169/169101775 ≈ 1.874019e-05`.
- **Improvement over PR `#1254` (`mcmorrod-web-1`, `754/1873 ≈ 0.402562733582`):** strictly tighter by `434/16248275 ≈ 2.671053e-05`.
- **Improvement over `main` baseline (`10143452/46137344 ≤ beta ≤ 1/2`, targets `L > 0.30`, `U < 49/100`):** beats both targets by a wide margin (`0.32 > 0.30`, `0.4025360231 < 0.49`).

## Prior work and reuse

This submission builds directly on **`mcmorrod-web-2` (PR `#1296`, `3794/9425`)**, **`tanaeem-moosa-1` (PR `#1276`, `7847/19493`)**, **`mcmorrod-web-1` (PR `#1254`, `754/1873`)**, and the full lineage:
`mrcoven94-21` (PR `#966`, `1219/3028`), `#955`, `#946`, `#941`, `#939`, `#922`, `#901`, `#863`, `#798`, `#752`, `#691`, `#685`, `#673`, `#655`, `#645` (`AlfredMelson`), `#638`, `#628`, `#604`, `#580`, `#565`, `#471`, `#333`, `#139` (`kernl`), and Clote–Kranakis–Krizanc–Stacho (2007).

Reused **verbatim** (20 of 23 top-level functions byte-for-byte identical to `#1296`):
- Grammar and automaton construction (`build()`, `KEEP`, `minimize()`, `productive()`, `graph()`, `factor_terms()`, `calculate()`)
- Exact binary-filter bounds `correction(979, 10, 67029719753)` and `correction(972, 9, 38404190200)`, `MD`, emission matrices `emit()`, pairing weights `RN`, pair weight `UN/UD = 8124130363/10^8`, `ZD = 10^9`, `S = 2^61`
- Packed arithmetic helpers (`mac()`, `mul()`, 2-level Strassen `convolution()`, `times()`, `plus()`) and all active-lane `mask29` / `fits()` guards in `charges()`
- `verify()`, `certificate()` decoder format, and `lower()` certifying `Fraction(8, 25)`
- Only three top-level functions differ from `#1296`: `cost()` (extended to `1 <= r <= 10000`), `charges()` (checkpoint constants generalized from `(8, 16, 25, 36, 49, 66)` to `CKPTS = (8, 16, 25, 36, 49, 66, 86)` and `min(rates) >= 1`), and `main()` (strict guard tightened to `QN * 9425 < 3794 * QD`).

## What changed and why every change is rigorously sound

### 1. Extended subtree credit horizon `KMAX = 110` with extra branch checkpoint `k = 86`

In `#1296`, `charges()` accumulated disjoint subtree stages up to `KMAX = 80` with branch checkpoints `(8, 16, 25, 36, 49, 66)`. Extending to `KMAX = 110` with checkpoints `CKPTS = (8, 16, 25, 36, 49, 66, 86)` preserves exact disjointness: every finite derivation tree in the factored grammar is assigned a unique stage `k >= 1` (leaf at `k = 1`, unary wrap `k - 1 -> k`, binary fork assigned to the first checkpoint `C_m > max(k_1, k_2)` via exact incremental `new - old` subtraction, accumulating `recent` only for `k < CKPT_LAST`). Both `scalar()` (unweighted upper bound on occurrence probabilities) and `charges()` (discounted lower bound on generating-function mass) run over `k = 1..110` with all `require()` lane-overflow guards enforced.

### 2. Exact `cost(r)` for all `1 <= r <= 10000` and self-consistent PF-adjoint re-optimization of `RETAIN` / `RETAIN_GU`

Previously `cost(r)` enforced `r >= 2000` so that $x = (10000 - r)/(10000 + r) \le 2/3$. Doubling `r` by powers of `2` into `(5000, 10000]` (`rr = 2^s r`) yields $x = (10000 - rr)/(10000 + rr) \in [0, 1/3)$ and uses $\log(10000/r) = s\log 2 + \log(10000/(2^s r))$, bounding both $\log 2$ (at $x_2 = 1/3$) and $\log(10000/(2^s r))$ from above by 35 odd terms of $2\sum x^i/i$ plus the exact geometric remainder $2 x^{71}/(71(1-x^2))$, ceiling-rounded at $10^{13}$. This gives a rigorous rational upper bound on $-\log(r/10000) \cdot 10^{13}$ for every integer `1 <= r <= 10000` (exhaustively cross-checked at 100-digit `Decimal` precision across all 10,000 integers: exact ceiling with slack in `[0, 10^-13)`).

Using the exact Perron-Frobenius left eigenvector and reverse-mode adjoint of `charges()` with self-consistent `MASS_ZN ≈ ZN` feedback, `RETAIN` (`k = 1..110`, min rate `982/10000`) and `RETAIN_GU` (`8` active layers, `k in [103, 104, 105, 106, 107, 108, 109, 110]`, min rate `3039/10000`) were re-optimized jointly. Every rate satisfies `1 <= r <= 10000`, `len(RETAIN[k][g]) <= w + 2`, and `len(RETAIN_GU[k]) <= w`, verified by `require()` in both `scalar()` and `charges()`.

### 3. Self-consistent `MASS_ZN <= ZN` and exact rational bound `3492/8675`

- `MASS_ZN = 170992489` and `ZN = 170992489` (`ZD = 1000000000`, satisfying `0 < MASS_ZN <= ZN < ZD`)
- Exact entropy cost `alpha = 1007219043567812853267/343597383680000000000000` (`≈ 0.002931393228`) and total cost `c = 0.003985732327`
- Guard `require(0 < QN and QN * 9425 < 3794 * QD)` and exact degree-7 alternating Taylor check `UN^QN * t.num^QD > UD^QN * t.den^QD` prove `beta <= 0.402535999941 < 3492/8675 = 0.402536023055`.

### 4. Exact re-packed `DATA` certificate

The `9,861` verified `b = 21`-bit log-mantissa 16-tuples (`7990` unique rows, `0` failures across all `335,746` matrix inequalities, exact same `certificate()` decoder format) are packed with nearest-neighbor L1 row ordering, transposed `16 x 4`-byte delta encoding, `lzma` (`PRESET_EXTREME`), and base85 encoding. Total `run.py` size is **`444,092` B** (`55,908` B under the `500,000` B single-file limit).

## Verification

- **File sizes:** `run.py` = `444,092` B (`< 500,000` B), `claim.json` = `36` B.
- **SHA-256 hashes:**
  - `run.py`: `d674e141244978b31ee867d3256159d662fce7c7f56f32205b35272ce816335a`
  - `claim.json`: `ad18c07934325810371152de12646282387cc18f19029b619da95a0143e588cc`
- **`python -O run.py` (Docker):** exits `1` (refuses optimized mode via `if not __debug__: raise SystemExit(1)`).
- **`tools/biology_evidence_check.py`:** `OK: ready for its check` (exit `0`).
- **Docker `tools/biology_run.sh` (`--network none --cpus 1 --memory 2g --read-only`, `lts-biology-run:ba0c7bb96b07`):** exit `0` after `433 s` (`167 s` headroom under `600 s`) — `certified: the run's interval [8/25, 3492/8675] lies inside the claimed [8/25, 3492/8675] (exact rational comparison)`; `target established: lower bound 8/25 > 3/10; upper bound 3492/8675 < 49/100`.
- **Peak RSS:** `1,390,344 KiB` (`~1357.8 MiB < 2 GiB`).
