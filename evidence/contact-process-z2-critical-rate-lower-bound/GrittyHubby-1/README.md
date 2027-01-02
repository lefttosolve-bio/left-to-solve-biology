# Contact Process on Z^2: Exact Certified Lower Bound `39898673/100000000` (`0.39898673`)

This contribution certifies a new rigorous lower bound for the critical infection rate of the nearest-neighbor contact process on $\mathbb{Z}^2$ (unit recovery rate, infection rate $\lambda$ per occupied nearest neighbor):

$$\lambda_c(\mathbb{Z}^2) \ge \frac{39898673}{100000000} = 0.39898673$$

This strictly improves upon:
- Open PR `#1590` (`mcmorrod-web-5`, `3989867/10000000 = 0.39898670`) by **`+3/100000000` (`+0.00000003`)**
- Open PR `#1455` (`tedin7-1`, `797973/2000000 = 0.39898650`) by **`+23/100000000` (`+0.00000023`)**
- `main` (`AutoKadekuru-1`, `251/630 ≈ 0.39841270`) by **`+0.00057403`**
- Published literature baseline `0.362` (Cho 2025, arXiv:2505.13609) by **`+0.03698673`**

The upper endpoint `"1"` is conservative ($\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z})/2 \le 1$); the target of `problems/contact-process-z2-critical-rate-lower-bound.json` is the lower bound (`beat.lower = 0.362`).

## Provenance and Credits

`Builds-on: #1590, mcmorrod-web-5, #1455, tedin7-1, AutoKadekuru-1`

This certificate builds directly on `mcmorrod-web-5` (PR `#1590`), which in turn built on the `3,214,446`-shape `[-11, 22]^2` vacancy-weighted cylinder LP verifier of `tedin7-1` (PR `#1455`), and earlier work by `AutoKadekuru-1`, `PythonProgrammer77-1` (`#1454`), `leoderuelle-1` (`#1427`), `justinehler-1` (`#1314`), `mcmorrod-web-4` (`#1297`), `tanaeem-moosa-2` (`#1287`), `jbasdekis7-3` (`#20482`), and Cho (2025, Section 2.4, arXiv:2505.13609).

## Exact Mathematical Upgrades Over PR `#1590`

All upgrades strengthen the exact rational exterior-boundary comparison tables inside `table()` while leaving the exact two-limb arbitrary-precision integer LP verifier `verify()` (`DEN = 2^18`, `H_SHIFT = 50`, `BASE_ADJ = 2^20`, `assert upper < 0`) completely intact:

1. **Deeper multi-tier vacancy resolvent bounds (`_mtier`):**
   - Extended `_cvac_g` from tier `5` to tier `6` (`_mtier(..., 6, ...)` with fallback to `5`, `3`).
   - Extended `_rev_g_arr` from tier `4` to tier `5` (`_mtier(..., 5, ...)` with fallback to `4`).
   - Extended `SECOND_POT` / `SECOND_D12` in `table()` from tier `4` to tier `5` (`_mtier(..., 1, 5, 0, 0)` with fallback to `4`).
2. **Deeper coupled-tail recursion (`CoupledTail`):**
   - Extended `T_ct` in `singleton_flow()` from `(3, 2)` to `(4, 3, 2)`.
3. **Fourth boosted row (`BACKWARD_H3`) and `use_m12` on `BACKWARD_R3H1`:**
   - Added `BACKWARD_H3` for `(2, 3, 4, 22, lambda d: 4, True, True, False, 4, 3)` in `singleton_flow()` and wired `row == 4` (`hx = 3`) into `boosted_pair()` (`pair_gain_vac`, `BACKWARD_H3`, `B`/`S`/`S_save`/`C`, and `kappa1`).
   - Enabled `use_m12 = True` on `(3, 1, -2, 17, ..., BACKWARD_R3H1)`.
   - Cleared `BACKWARD_H3` with the other temporary dictionaries after `table()` completes, keeping peak RSS under `2,048 MiB`.
4. **Tightened exact certified claim:** `CLAIM = Fraction("39898673/100000000")` (`0.39898673`), verified from scratch in exact Python arbitrary-precision integer arithmetic (`assert upper < 0`).

## Verification

Verified via `BIOLOGY_SANDBOX=unshare tools/oma.sh check contact-process-z2-critical-rate-lower-bound` under the repository's certified contract (`run.py` size `498,941` bytes `<= 500,000` bytes, peak RSS `< 2,048 MiB`, runtime `< 600 s`, exact integer `assert upper < 0`).
