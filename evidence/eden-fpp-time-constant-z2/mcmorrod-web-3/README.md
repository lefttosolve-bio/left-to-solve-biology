# Certified axial time-constant bounds for first-passage percolation on $\mathbb{Z}^2$ (`mcmorrod-web-3`)

$$
0.4016817436737 = \frac{4016817436737}{10000000000000} \le \mu(e_1) \le \frac{10^{17}}{244708886786418781} \le 0.408648828873.
$$

This submission certifies a strictly narrower two-sided interval for `eden-fpp-time-constant-z2` in a single self-contained, `pickle`-free Python 3.12 + NumPy verifier (`python3 -I -B run.py`, assertions enabled, single-threaded BLAS, no network, no multiprocessing):

- **Lower bound (`4016817436737/10000000000000 = 0.4016817436737`)**:
  - **`+1.25741593e-6`** (`+125741593/100000000000000`) above PR `#1312` (`justinehler-1`: `40168048625777/100000000000000 = 0.40168048625777`),
  - **`+7.67667470e-6`** above PR `#1298` (`mcmorrod-web-2`: `401674066999/1000000000000 = 0.401674066999`),
  - **`+1.71512957e-5`** above PR `#1285` (`tanaeem-moosa-2`: `200832296189/500000000000 = 0.401664592378`).
- **Upper bound (`100000000000000000/244708886786418781 <= 0.408648828873`)**:
  - Retained verbatim from PR `#1312` / `#1298` / `#1285` / `#1277` (`upper_verified()`).

## Exact Mathematical Improvements Over PR `#1312`

Building directly on PR `#1312` (`justinehler-1`) and PR `#1298` (`mcmorrod-web-2`), all integer tables `T["P","Y","Z","G","I","J"]`, `V`, `LAM_DENOM = 6666`, signed-price propagation (`c(6) = -6e-9`, `c(7..12) = +15e-12`, 50-step `advance()`), zero-lost-mass 97-column profile extension `R97`, and `upper_verified()` are retained verbatim while eliminating the integer quantization floor in $\varepsilon = E_{\rm slack}/A$:

1. **Exact 4-limb `B_SHIFT = 10` (`SCALE_Z = 1024`, $A = 2^{71}$) contact-value grid**:
   - In PR `#1312`, `raw()` rounded every contact value up onto the grid $A = 2K = 2^{61}$ (with remainder headroom $> 2^{20}$ in the 5-limb computation). We extract 10 additional exact fractional bits (`B_SHIFT = 10`, $A = 2^{71}$) inside pure `int64` arithmetic as a 4-limb tuple `(z0, z1, z2, z3)` representing $z_0 + z_1 2^{20} + z_2 2^{40} + z_3 2^{60}$, while still satisfying the exact remainder bound `((r1 + r2) * 2^_SF * DEN + 2 * 284 * 2^(_SF+99+_SW)) * A < _DEN_Z` at runtime.
   - `credits()` scales via overflow-safe quotient-remainder arithmetic `q_c * SCALE_Z + (r_c * SCALE_Z) // CRED_DIV` (all entries stay strictly `< K = 2^60`), self-checked at runtime.
   - Stage 1a/1b/2 `float32`/`float64` screens widen the additive Higham rounding cushion to `+2.0` (`+2.5`/`+2.0` in `binary32`), and tight singletons fall back to bit-exact 4-limb 20-bit IEEE-754 `project_limbs4()` (using exact lexicographic 4-limb window maxima `_windows97_4limb()` and self-checked inside `initialize()` against arbitrary-precision Python `int` arithmetic).
2. **`E_SLACK = 12`, tightened `XI`, and re-optimized `LENGTH`**:
   - On the $1024\times$ finer grid, all `257` reduced rectangles verify cleanly at **`E_SLACK = 12`**, shrinking $\varepsilon = E_{\rm slack}/A = 12/2^{71} = 5.0822 \times 10^{-21}$ by **$426.7\times$** relative to PR `#1312` (`2.1684e-18`).
   - `XI` is tightened from `239/10^9` to the exact rational ceiling `47639/200000000000` (`2.38195e-7`, verified in `check_prices()`).
   - `LENGTH` in `price()` is re-optimized to `31,622,776,601,683`, certifying `4016817436737/10000000000000 = 0.4016817436737`.

## Verification Summary

- **Static & policy check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **Single-CPU Docker sandbox (`bash tools/biology_run.sh evidence/eden-fpp-time-constant-z2/mcmorrod-web-3 problems/eden-fpp-time-constant-z2.json`, image `lts-biology-run:ba0c7bb96b07`, `--cpus 1 --memory 2g --network none --read-only`)**:
  - `run: exit 0 after 312 s (docker sandbox)`
  - `certified: the run's interval [4016817436737/10000000000000, 100000000000000000/244708886786418781] lies inside the claimed [4016817436737/10000000000000, 100000000000000000/244708886786418781] (exact rational comparison)`
  - `target established: lower bound 4016817436737/10000000000000 > 3/10; upper bound 100000000000000000/244708886786418781 < 503/1000`
- **`python -O` rejection in Docker**: exit `1` (`Assertions must be enabled`).
- **Positive-control tamper test (`E_SLACK = 0` in Docker)**: exit `1` (`AssertionError: ('exact single-row failure', (0, 0, 0, 0), 77, 22231, 2)`).
- **Exact propagation & upper-bound checks**: `168,064` price-grid checks, `5,032,800` integer propagation tests (`peak/scale = 1.048725694293092e-25 <= 11/10^26`), `3,900,739,005,715` upper eligible pairs across `2,486` reduced sheets, self-checked 4-limb `project_limbs4()` against arbitrary-precision Python `int`, all `257` rectangles verified.
- **Files & SHA-256 checksums**:
  - `run.py` (`305,912` bytes): `a98183872575ccb966d7ee8dbbf95817843e70de7736c5b4d7c21eb5f976e87f`
  - `claim.json` (`104` bytes): `9f6599da9ead0c2e3b9272ef260a1b191f2a3a9bd28d3e1e35c64181e985e703`

## Credits & Provenance

- **Direct base**: PR `#1312` (`justinehler-1`, `[0.40168048625777, 0.408648828873]`), PR `#1298` (`mcmorrod-web-2`, `[0.401674066999, 0.408648828873]`), and PR `#1285` (`tanaeem-moosa-2`).
- **Prior lineage**: PR `#1282` (`JustinFleenor-3`), PR `#1277` (`tanaeem-moosa-1`, `0thomas-5` `#18391`), PR `#1252`/`#1248` (`mellon6767`), PR `#1229` (`mcmorrod-web-1`), PR `#1220` (Anton Standrik with Codex, `astandrik-14`), PR `#1184` (`s-d-h-3`), `cornels-lab` (`#17373`), and `Tysxnj` (`#17461`/`#17991`).
