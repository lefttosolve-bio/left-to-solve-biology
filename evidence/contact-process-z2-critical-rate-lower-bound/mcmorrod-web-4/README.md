# Contact Process on $\mathbb{Z}^2$: Certified Lower Bound 19937/50000 (0.398740)

Certifies $\lambda_c(\mathbb{Z}^2) \ge 19937/50000 = 0.398740$:
- **`+1/500000 = +2.00e-6`** above PR `#1287` (`tanaeem-moosa-2`, `199369/500000 = 0.398738`), with a `10x` smaller denominator (`50,000` vs `500,000`).
- **`+43/1000000 = +4.30e-5`** above PR `#1260` (`mcmorrod-web-3`, `398697/1000000 = 0.398697`).
- **`+12/250000 = +4.80e-5`** above PR `#1236` (`tanaeem-moosa-1`, `99673/250000 = 0.398692`).

Uses the exact same window `[-1, 12]^2` (`3,214,445` nonempty rows) and exact 2-limb integer verification (`DEN = 2^18`, `H_SHIFT = 44`, `BASE_ADJ = 2^20`, zero extra hint bytes).

## Credits and prior work

Builds directly on:
- **`tanaeem-moosa-2` (PR `#1287`, `199369/500000`)** — exact 3-hit stationarity on `tri`, 1-hit stationarity on `v == 2` `mono`, `L2^2` `widen()`, 2/3-cell `mono -> tri` upgrades, `pick_four` + `build_four_st` (4-hit stationarity), and raw-LZMA1 packed hints
- **`mcmorrod-web-3` (PR `#1260`, `398697/1000000`)**
- **`tanaeem-moosa-1` (PR `#1236`, `99673/250000`)**
- **`mcmorrod-web-2` (PR `#1230`)**
- **`mcmorrod-web-1` (PR `#1227`)**
- **`CaseyRDolan-1` (PR `#1176`)**

## What changed vs PR `#1287` (zero extra hint bytes)

1. **Expanded `pick_four` + 4-hit stationarity to levels `k = 4..10` (`cap = 1500`).**
   PR `#1287` capped `pick_four` at `400` columns/level and restricted it to `k = 4..7` (`693` total `four` columns, `463` `four_st` cuts), leaving levels `k = 8..10` with zero 4-hit cuts. Raising the cap to `1500` and extending to `k = 4..10` (keeping the strict spread rule `min_l1 = 2` for `k <= 5`, `min_l1 = 3` for `k >= 6`) expands the active 4-hit basis to **`7,615` `four` columns** and **`18,490` exact 4-hit stationarity cuts** (`four_st`), raising `est_max_lam` from `0.39873933` to `0.39874041`.
2. **Converged 2-update BiCGSTAB schedule (`upd = (14, 26)`).**
   Replaces the 3-update schedule `(14, 24, 36)` (`norm < 1e-7`, `59` iters) with `upd = (14, 26)` (`four_mode = 1` at `14`, frozen `four_mode = 2` + freeing `FAMILY`/`MAPPING`/`lookup`/`fars`/`saved_four` at `26`, `iters = 54`, `norm < 1e-6`), converging in `48` iters (`hint 96`).
3. **Solver-only `multiply()` sparse scatter & chunk tuning (exact `verify()` untouched).**
   Inside the float64 BiCGSTAB solver `multiply()`, adds helper `_as(n, i, w)` (uses `np.add.at` when `len(i) < 8000` and tight `[lo:hi]` `np.bincount` otherwise, replacing `np.add.at` on `tri` and full-length `minlength=sk/lim` allocations) and tunes the `e0..e3` loop chunk size to `524,288`. Exact integer arithmetic in `verify()` (`np.add.at` on `int64`, 2-limb `adj_hi`/`adj_lo`, overflow bounds) is completely unchanged.
4. **Dead `extra_neg` branch removed (assertion preserved).**
   All 14 hint levels in PR `#1287`'s `PACKED` stream have `len(extra_neg) == 0`; `hints()` still reads `extra_neg` and `apply_policy()` enforces `assert not len(extra_neg)`. Total `run.py` is **`499,030` B** (`849` B smaller than `#1287`'s `499,879` B and `970` B under the `500,000` B limit).

## Exact certification summary

- **Window / rows:** `[-1, 12]^2`, `3,214,445` nonempty rows
- **Claimed interval:** `["19937/50000", "1"]` (`gcd(19937, 50000) = 1`)
- **Total cuts:** `25,544,508`
- **Groups (`mono`, `ext`, `tri`, `four`):** `50`, `17,635,955`, `138,335`, `7,615` (`tri_st = 282,010`, `mono_st = 7`, `four_st = 18,490`)
- **Overflow bound (`max bound`):** `19,067,627,034,542,720` (`484x` below `2^63`)
- **Mass:** `307,786,192,028,683`
- **Sign charge:** `1,003,143,616`
- **Upper value (`upper`):** `-6,422,305,216,569,402,196` (`< 0`, certified)
- **Normalized upper value (`U_norm`):** `-2.785231e-05` (`est_max_lam = 0.39874041`)

## Verification results

1. **`tools/biology_evidence_check.py`:** `OK: ready for its check` (exit `0`).
2. **Docker sandbox (`tools/biology_run.sh`, `--network none --cpus 1 --memory 2g --read-only`, `lts-biology-run:ba0c7bb96b07`):**
   - `run: exit 0 after 503 s (docker sandbox)` (`real 8m22.932s`, `97 s` under the `600 s` limit)
   - `certified: the run's interval [19937/50000, 1] lies inside the claimed [19937/50000, 1] (exact rational comparison)`
   - `target established: lower bound 19937/50000 > 181/500`
3. **Standalone run (`python3 -I run.py`):** exit `0`, wall `512.2 s` (`8m32.379s`), `built 186.3 s`, `hint 96` (`norm = 8.660e-7`) at `496.0 s`, peak RSS `1,769.2 MiB` after `build()`, `1,873.4 MiB` after `search()` and `verify()` (`174.6 MiB` under `2 GiB`), exact JSON `{"interval": ["19937/50000", "1"]}`.
4. **Positive control (`CLAIM` bumped `+3e-6` to `398743/1000000`):** exited `1` with `AssertionError` on `assert upper<0` (`charge 997627272`, `upper +815222637802574156475`, `U_norm +1.767732e-04`, `est_max_lam = 0.39874042`).
5. **`-O` rejection in Docker (`python -O run.py`):** exited `1` immediately (`if not __debug__: raise SystemExit(1)`).

## File digests (`sha256sum`)

- `run.py` (`499,030` B): `a930b1032ffd811f0461bc09454fc0371e5dd3d27ad094efc968c0005bb8fc47`
- `claim.json` (`35` B): `38a945da0d816c6a7a99f4b8a941ed8a9370f44191c6f588e5aafc0fc5744e4c`
