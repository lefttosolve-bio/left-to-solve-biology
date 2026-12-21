# Certified upper bound 754/1873 for the random RNA Nussinov constant

For i.i.d. uniform sequences over `{A, C, G, U}`, allowing `{A, U}`, `{C, G}`, and `{G, U}` pairs (in either orientation), disjoint endpoints, no crossings, and minimum hairpin loop length 3 (`j - i - 1 >= 3`), let `beta = lim E[N(X_n)] / n`. This pure-Python exact-integer certificate proves:

$$
\frac{8}{25} \le \beta < \frac{754}{1873} \approx 0.402562733582.
$$

- **Improvement over PR `#966` (`mrcoven94-21`, `1219/3028 ≈ 0.402575957728`):** strictly tighter by exactly `75/5671444 ≈ 1.322415e-5`, with a smaller denominator (`1873 < 3028`).
- **Improvement over `main` baseline (`10143452/46137344 ≤ beta ≤ 1/2`, targets `L > 0.30`, `U < 0.49`):** beats both targets by a wide margin (`0.32 > 0.30`, `0.4025627336 < 0.49`).

## Prior work and reuse

This submission builds directly on **`mrcoven94-21` (PR `#966`, `1219/3028`)** and its full lineage:
`mrcoven94-20` (PR `#955`, `281/698`), `#946` (`mrcoven94-19`, `31/77`), `#941` (`mrcoven94-18`, `246/611`), `#939` (`mrcoven94-17`, `304/755`), `#922` (`mrcoven94-16`), `#901` (`mrcoven94-15`), `#863` (`mrcoven94-14`), `#798`, `#752`, `#691`, `#685`, `#673`, `#655`, `#645` (`AlfredMelson`), `#638`, `#628`, `#604`, `#580`, `#565`, `#471`, and `#333`, as well as earlier contributions including `#139` (`kernl`) and the literature (Clote–Kranakis–Krizanc–Stacho 2007).

Reused verbatim from `mrcoven94-21` (`run.py`):
- Canonical grammar and automaton construction (`build()`, `minimize()`, `productive()`)
- Factored circuit selection (`CHOICE`) and Strassen matrix convolution (`convolution()`, `mac()`, `plus()`, `times()`)
- Exact two-ended buffer lower bound (`lower()` returning `Fraction(8, 25)`)
- Core structure of `graph()`, `calculate()`, `verify()`, and `certificate()`

## What changed and why every change is rigorously sound

### 1. Extended bucket discounting (`RETAIN` and sparse `RETAIN_GU`)

In `mrcoven94-21`, discounting was restricted to Watson–Crick entries (`rise in {1, 2}`) and incoming gaps `b ∈ {0, 1, 2}`, leaving `b >= 3` and all wobble entries (`rise == 0`, `GU/UG`) undiscounted (`r = 10000`).

We extend the discount table to:
- **67 extended WC rows** in `RETAIN[k][rise - 1]` with `len(rates) > 3`, discounting active gaps `b >= 3` (up to `b - 2 < w`, where `w = min(29, 2*(80 - k) + 1)`).
- **Sparse `RETAIN_GU`** for wobble entries (`rise == 0`): `{79: (9611, 8945), 80: (6980,)}`, strictly obeying `len(rates) <= w`.

**Proof of exact integer conservation and zero cross-lane borrow.**
In `charges()`, gap lanes are packed every 90 bits with per-lane cap `(1 << 43) - 1`. At junction/index `k`:
1. For `rise in {1, 2}` (`WC`), `require(nr >= 3 and nr - 2 <= w and min(rates) >= 2000 and max(rates) <= 10000)`:
   - Lanes `0, 1, 2` use the exact `mrcoven94-21` collapse into output lane `0`, adding `floor(L/10000)` to `lost_v` and subtracting `ceil(L/10000)` from lane `0` of `v_out`.
   - For each extra active bucket `j >= 3` with `rates[j] < 10000`, `sh_in = 90 * j` and `sh_out = 90 * (j - 2)`. Since `j - 2 >= 1` and `j - 2 < w`, output lane `j - 2` initially holds exactly `c_j = (v[idx] >> sh_in) & cap` (completely disjoint from lane `0`). Setting `e_j = (10000 - r_j) * c_j`, we add `floor(e_j / 10000)` to `lost_v[idx]` (unpacked lane-0 Python integer) and subtract `ceil(e_j / 10000)` from lane `j - 2` of `v_out[idx]`. Because `2000 <= r_j <= 10000`, `0 <= ceil(e_j / 10000) <= c_j`, so **no borrow can ever cross into lane `j - 3`**, and the conservation invariant holds entrywise:
     `floor(e_j / 10000) + (c_j - ceil(e_j / 10000)) = c_j - (ceil(e_j / 10000) - floor(e_j / 10000)) <= c_j`.
2. For `rise == 0` (`GU/UG`) with `k in RETAIN_GU`, `require(len(rates) <= w and min(rates) >= 2000 and max(rates) <= 10000)`:
   - Lane `j` stays at shift `sh = 90 * j` (`j < w`). We extract `c_j = (v[idx] >> sh) & cap`, add `floor((10000 - r_j) * c_j / 10000)` to `lost_v[idx]`, and subtract `ceil((10000 - r_j) * c_j / 10000)` from lane `j` of `v_out[idx]`. Again `0 <= ceil(...) <= c_j`, so zero borrow occurs and `floor(loss) + retained <= c_j`.
3. In `scalar()`, every active bucket `j < len(rates)` with `rates[j] < 10000` (for both `rise > 0` and `rise == 0` when `k in RETAIN_GU`) adds `count * cost(rates[j])` with the exact same un-discounted subtree count and exact rational upper bound `cost(r) = ceil(10^13 * log(10000 / r))`, enforcing `len(rates) <= w + 2` (WC) and `len(rates) <= w` (GU).

Because the split into retained and lost parts is fixed per bucket and all matrix operations are monotone on nonnegative entries, the exact invariant `H_i <= Y_i` and `Phi_i(Y) <= Y_i + D_i` from `mrcoven94-21` carries over verbatim.

### 2. Re-optimized parameters and `MASS_ZN <= ZN` monotonicity

Using a coupled Perron–Frobenius adjoint (accounting for the feedback factor `M = 1 / (1 - s_z)` between `z` and `D(z)`), we jointly re-optimized `RETAIN`, `RETAIN_GU`, pair weight `U`, adjacent-letter weights `RN[0..7]`, and both binary filters `(r1, a1)` and `(r2, a2)`:

| Parameter | PR `#966` (`mrcoven94-21`) | This submission (`mcmorrod-web-1`) |
| --- | --- | --- |
| `UN / UD` | `8214130363 / 10^8` | `8124130363 / 10^8` |
| `RN[0..7] / RD` (`RD = 10^9`) | `[1856894873, 1582832644, 518779314, 518049577, 1932562405, 1922922311, 573667065, 593838761]` | `[1866949221, 1583878778, 519325260, 515294470, 1932183127, 1913829204, 575752405, 593558327]` |
| `RN[8] / RD` | `1` | `1` |
| Filter 1 `(r1, a1)` | `(985, 10)` | `(979, 10)` |
| Filter 2 `(r2, a2)` | `(980, 9)` | `(972, 9)` |
| `MASS_ZN / ZD` (`ZD = 10^9`) | `170283573 / 10^9` | `170975022 / 10^9` |
| `ZN / ZD` (`ZD = 10^9`) | `170285111 / 10^9` | `170975038 / 10^9` |
| `alpha` (exact rational) | `1077208384696141203289 / 343597383680000000000000` (`≈ 0.0031350890`) | `1012530652397573468363 / 343597383680000000000000` (`≈ 0.0029468520`) |
| `c` (total cost bound) | `≈ 0.0044511982` | `6873994042538042930167 / 1717986918400000000000000` (`≈ 0.0040011911`) |
| Upper claim `QN / QD` | `1219 / 3028 ≈ 0.4025759577` | `754 / 1873 ≈ 0.4025627336` |

All checker guards are preserved and verified at runtime:
- `UN > UD > 0`, `0 < MASS_ZN <= ZN < ZD`, `S = 2^61 > 0`
- `RN[8] == RD`, `min(RN) > 0`, `prod(RN[:8]) >= RD^8`
- `max(L) < 2^27`, `max(R) < 2^30`, all `fits(v, invalid)` lane checks in `charges()`
- `0 < QN` and `QN * 3028 < 1219 * QD`

### 3. Upgraded `correction(r, a, debt)` grid

`correction()` is upgraded from `N = 2048, L = 10^13` (10-term `log(1 + x)` series) to `N = 8192, L = 10^14` (12-term `log(1 + x)` series, up to 800 iterations):
- Checks `require(1 <= a <= 12)` and `require(L * a**13 < 13 * (100 - a) * 100**13)`, which proves the remainder satisfies `L * sum_{k>=13} (a/100)^k / k <= L * a^13 / (13 * (100 - a) * 100^12) < 100`.
- Python floor division (`//`) rounds each partial-sum term downward (`<= exact`), so subtracting `100` gives a strict integer lower bound on `L * log(1 + x)`.
- Verified debts: `correction(979, 10, 67029719753)` (391 iters) and `correction(972, 9, 38404190200)` (330 iters).

### 4. Degree-7 alternating Taylor lower bound on `exp(-c)`

For `0 < c < 1`, the alternating series truncated at the negative `c^7 / 7!` term satisfies:
`t = (ZN / ZD) * (1 - c + c^2/2 - c^3/6 + c^4/24 - c^5/120 + c^6/720 - c^7/5040) <= (ZN / ZD) * exp(-c)`.
The checker then verifies the exact integer inequality `UN^QN * t.numerator^QD > UD^QN * t.denominator^QD`.

### 5. Compact `DATA` packing

The 9,861 verified `b = 21`-bit log-mantissa 16-tuples (7,993 unique rows, exact same `certificate()` decoder format as `mrcoven94-21`) are ordered by greedy `L-infinity` nearest-neighbor ordering (`nn_linf`, reducing mean L1 delta to `66,851.3`) before transposed 16×4-byte delta encoding, `lzma.PRESET_EXTREME` compression (`295,144` B), and base85 encoding (`368,930` B).

## Verification

- **File sizes:** `run.py` = `480,101` B (`< 500,000` B limit), `claim.json` = `35` B.
- **SHA-256 hashes:**
  - `run.py`: `32d9c9bdfcc3badfc9442a31cbfe51663d389cacbc22c5463d2dfdb8cf228b3e`
  - `claim.json`: `6dff3e7f02eef8669c3b71a9e6e4247e1f5af59bbe6cd24e876a2dd794720fea`
- **`python3 -O run.py` check:** exits `1` (refuses optimized mode via `if not __debug__: raise SystemExit(1)`).
- **Local `python3 -I run.py`:** exit `0`, wall `283.5 s`, CPU `280.8 s`, peak RSS `553,912 KiB` (`~541 MiB`), stdout `{"interval": ["8/25", "754/1873"]}`.
- **Sandboxed Docker (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only`):**
  - `tools/biology_run.sh`: exit `0` after `287 s` — `certified: the run's interval [8/25, 754/1873] lies inside the claimed [8/25, 754/1873] (exact rational comparison)`; `target established: lower bound 8/25 > 3/10; upper bound 754/1873 < 49/100`.
  - Direct container `python -I run.py`: exit `0`, wall `275,711 ms` (`275.7 s`), CPU `273,111 ms` (`273.1 s`), peak RSS `556,080 KiB` (`~543 MiB`), stdout `{"interval": ["8/25", "754/1873"]}`.
  - Direct container `python -O run.py`: exit `1`.
