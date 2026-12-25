# Certified axial time-constant bounds for first-passage percolation on Z^2 (mcmorrod-web-2)

$$
0.401674066999 = \frac{401674066999}{1000000000000} \le \mu(e_1) \le \frac{10^{17}}{244708886786418781} \le 0.408648828873.
$$

This submission certifies a strictly narrower two-sided interval for `eden-fpp-time-constant-z2` in a single self-contained, `pickle`-free Python 3.12 + NumPy verifier (`python3 -I -B run.py`, assertions enabled, single-threaded BLAS, no network, no multiprocessing):

- **Lower bound (`401674066999/1000000000000 = 0.401674066999`)**:
  - **`+9.474621e-6`** (`+9474621/1000000000000`) above PR `#1285` (`tanaeem-moosa-2`: `200832296189/500000000000 = 0.401664592378`),
  - **`+1.364132e-5`** above PR `#1282` (`JustinFleenor-3`: `401660425677/1000000000000`),
  - **`+2.187235e-5`** above PR `#1277` (`tanaeem-moosa-1`: `40165219465025/100000000000000`).
- **Upper bound (`100000000000000000/244708886786418781 <= 0.408648828873`)**:
  - Retained verbatim from PR `#1285` / `#1277` (`-3.379783e-4` tighter than our earlier PR `#1229`, `mcmorrod-web-1`).
- **Interval width**: `0.006974761874`.

## 1. Mathematical Improvements (4-Mask Lower Bound)

Building directly on the exact 4-mask contact model, ownership closure `A(f)`, gap-support invariant `I_gap(y)`, front-mark invariant `I_12(x)`, and JSON+LZMA-packed integer tables `T` from PR `#1285` (`tanaeem-moosa-2`), this certificate tightens three exact rational parameters in the lower-bound proof without altering `LAM_DENOM = 6666`, `M_LOSS = 31`, `T["P"]`, `T["Y"]`, `T["Z"]`, or `T["G"]`:

1. **`BETA` tightened `17.6x` (`4/10^12 -> 227/10^15 = 2.27e-13`)**:
   - In `check_prices()`, across all `168,064` exact integer inequality checks, the minimum achievable `beta` compatible with the `gn = 0` entries of `T["G"]` is `2.262878e-13` (with `m = 0` locked near `2.1036e-13` by the exact flat-convolution check in `check_flat()`).
   - Setting `BETA = Q(227, 10**15)` and clamping `alpha[m][y + 12][t]` in `CERT_B64` to the exact integer budget `beta = (den * 227) // 10**15` tightens `400` entries of `alpha` while keeping every one of the `168,064` exact integer checks satisfied.
2. **`ETA` tightened (`575/10^8 -> 5741/10^9 = 5.741e-6`)**:
   - Tightened to match the exact maximum `5.7405536e-6` across all `136,448` exact integer boundary checks in `end_check()`.
3. **Crossing readout (`price()`) re-optimized**:
   - Tightened the Machin lower bound on pi to `pi0 = Q(31415926535897, 10**13)` (`16 * atan_trunc(5, 10) - 4 * atan_trunc(239, 4) > pi0`).
   - Calibrated `E_SLACK = 204` cleanly across all `257` reduced rectangles.
   - Re-optimized the macro-scale strip length (enabled by the `17.6x` smaller `6 * weight * BETA` drift penalty inside `eps`) from `LENGTH = 3,850,000,000` to `LENGTH = 18,750,000,000` (`offset = 3,966,463`, `Bx = 204,629`, `By = 204,651`, `inv_s = 96,743`), preserving `c = 1.609438`, `b0 = 16`, `X = 4*R - 41*inv_s`, `Y = 4*R`, `q = 2*(w + w^3/3 + w^5/5)`, and every exact rational assertion in `price()`.

## 2. Rigorous Verifier Speedups (Single-CPU Sandbox)

To complete both `upper_verified()` (all `2,601` sheets) and `solve()` (all `257` rectangles) comfortably inside the single-CPU `600s` Docker sandbox limit, `solve()` replaces three bottlenecks with provably conservative IEEE-754 arithmetic while keeping every structural check (`check_rows`, `check_flat`, `check_prices`, `check_edges`, `end_check`, `price`) in exact arbitrary-precision integers:

1. **5-limb (`5 x 20 = 100`-bit) exact interval upper-bound `raw()`**:
   - Because all profile weights `R >= 0` on both sides in `verify_rect()`, any exact entrywise upper bound `Z >= ceil(c_exact * A / (4 * D^6))` is strictly conservative.
   - Splits `F >> 256` (`_SF = 256`) and `W >> 75` (`_SW = 75`) into five 20-bit limbs so every `float64` BLAS product satisfies `P < 2^51 << 2^53` (asserted strictly exact, zero rounding error).
   - Cancels the opposite skew halves at `2^100` resolution before scaling by 2-chunk 62-bit ceiling/floor quotients `_Q_HI` / `_Q_LO` (`_S_Q_R = 190`), adds `+1` for the truncated tail, and explicitly asserts the exact integer remainder bound `((r1 + r2) * 2^256 * DEN + 2 * 284 * 2^(256 + 99 + 75)) * A < 4 * D^6`.
   - Checked against exact Kronecker-packed `push()` on representative cases (`Z_fast - Z_true_ceil in [0, 2]`, zero underestimates).
2. **Bit-exact 3-limb BLAS `credits()`**:
   - Evaluates `(matrix @ R.T) // K` via three 20-bit `float64` limbs with runtime assertion `< 2^51 << 2^53`, matching exact arbitrary-precision integer dot products bit for bit.
3. **Column-pruned Higham `gamma_96` (`binary32` screen + `binary64` confirmation + exact 20-bit singleton fallback) `verify_rect()`**:
   - For `binary64` (`u_64 = 2^-53`, `n <= 96`, `gamma_96^(64) < 1.07e-14`), `C1_ERR = 4.5e-14` ensures `fl64(Rf @ (y + C1_ERR*|y|)) + 4.0 >= ceil((R @ y) / K)` using a single GEMM.
   - For `binary32` pre-screening (`u_32 = 2^-24`, `n <= 96`, `gamma_96^(32) < 5.73e-6`), `C32_ERR = 1.2e-5` with `_RF_32_HI = fl32(Rf) * (1 + 2e-7)` and `+16.0` gives a strict upper bound for column-pruned active-row screening (`Rf >= 0`, row sums `<= 1.000001`) and Stage 2 group screening.
   - Every `binary32` hit in Stage 2 is re-confirmed in `binary64` before binary splitting (using center-out witness-hint ordering and coordinatewise witness back-projection).
   - Every tight singleton group falls back lazily to bit-exact 20-bit-limb `project_limbs()`.

## 3. Certified Upper Bound

Retained verbatim from PR `#1285` / `#1277` (`upper_verified()`): certifies `mu(e_1) <= 10^17 / 244708886786418781 <= 0.408648828873` across all `2,601` reduced sheets (`3,900,739,005,715` eligible pairs, `11,728,151,113,536` covered configurations).

## 4. Verification Summary

- **Static & contract check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **Single-CPU Docker sandbox (`bash tools/biology_run.sh evidence/eden-fpp-time-constant-z2/mcmorrod-web-2`, `--cpus 1 --memory 2g --network none --read-only`, image `lts-biology-run:ba0c7bb96b07`)**: `run: exit 0 after 327 s (docker sandbox)`; `certified: the run's interval [401674066999/1000000000000, 100000000000000000/244708886786418781] lies inside the claimed [401674066999/1000000000000, 100000000000000000/244708886786418781] (exact rational comparison)`.
- **Target check (`tools/biology_claim.py` against `problems/eden-fpp-time-constant-z2.json`)**: `target established: lower bound 401674066999/1000000000000 > 3/10; upper bound 100000000000000000/244708886786418781 < 503/1000` (exit `0`).
- **Standalone lower-bound `solve()`**: `196.95s` single-threaded, `totals = [146095, 145838, 276, 1532809552, 10022408]` (`146,095` groups, `276` exact 20-bit singleton fallbacks, all `257` rectangles verified).
- **`python -O` rejection in Docker**: exit `1` (`Assertions must be enabled`).
- **Positive control (`E_SLACK = 0` tamper test)**: exit `1` (`AssertionError: ('exact single-row failure', (0, 0, 0, 0), 73, 20966, 1)`).
- **Files & SHA-256 checksums**:
  - `run.py`: `295,411` bytes, `sha256: 762d2f8b385534e4524479ec7793e656f5d94455a072c8368c4ea52ebd65f848`
  - `claim.json`: `102` bytes, `sha256: db7498b79c6bd1ada94dd921668f350450d936ef29c297889201943d937d1a2b`

## 5. Credits & Provenance

- **Direct base (4-mask tables `T`, `I_gap(y)` proof, `upper_verified()`)**: PR `#1285` (`tanaeem-moosa-2`, `[0.401664592378, 0.408648828873]`).
- **Prior lineage**: PR `#1282` (`JustinFleenor-3`), PR `#1277` (`tanaeem-moosa-1`), `0thomas-5` (`#18391`), PR `#1252` / `#1248` (`mellon6767`), PR `#1229` (`mcmorrod-web-1`), PR `#1220` (Anton Standrik with Codex, `astandrik-14`, edition 6), PR `#1184` (`s-d-h-3`), `cornels-lab`, and `Tysxnj` (`#17461`).
