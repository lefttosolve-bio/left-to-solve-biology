# Certified Lower Bound for the 2D Contact Process: `lambda_c(Z^2) >= 398697/1000000` (`0.398697`)

This submission establishes the rigorous lower bound

$$\lambda_c(\mathbb{Z}^2) \ge \frac{398697}{1000000} = 0.398697$$

for the critical infection rate of the nearest-neighbour contact process on $\mathbb{Z}^2$, improving by `+0.000005` over PR `#1236` (`tanaeem-moosa-1`, `99673/250000 = 0.398692`), by `+0.000067` over PR `#1230` (`mcmorrod-web-2`, `39863/100000 = 0.39863`), and by `+0.036697` over Cho's published baseline (`0.362`, arXiv:2505.13609).

## Prior work and credits

This submission builds directly on the community chain of invariant-measure linear-programming certificates for `contact-process-z2-critical-rate-lower-bound`:

- **PR `#1236` (`tanaeem-moosa-1`)** — `99673/250000 = 0.398692` (exact two-limb `adj_hi`/`adj_lo` accumulation, `BASE_ADJ = 2^20`, `DEN = 2^18`, two-hit cut pool).
- **PR `#1230` (`mcmorrod-web-2`)** — `39863/100000 = 0.39863`.
- **PR `#1227` (`mcmorrod-web-1`)** — `3189/8000 = 0.398625`.
- **PR `#1176` (`CaseyRDolan-1`)** — foundational dual-certificate construction.
- Earlier upstream PR chain: `#1093`, `#639`, `#603`, `#577`, `#474`, `#415`, `#408`, `#369`, `#3245`, `#330`, `#235`, `#108`.
- **Cho (2025)**, *Lower bounds for critical rates of contact processes* (`arXiv:2505.13609`), establishing the invariant-measure LP bootstrap framework on $\mathbb{Z}^2$.

## Key changes relative to PR `#1236`

1. **Full two-hit cut pool and refreshed top-5k negative hints:** Removed the `edges` cut filter (yielding `25,522,726` verified cuts across the `[-1, 12]^2` window and `3,214,445` nonempty rows) and refreshed the base-93 LZMA-packed policy hints (`465,010` B, `2,968` B smaller than `#1236`'s `467,978` B) to include the top `5,000` highest-magnitude negative far columns (`policy[7]`).
2. **Increased dual rounding precision (`H_SHIFT = 44`):** Raised the fixed-point dual scaling from `2^43` to `2^44` while keeping exact two-limb `int64` arithmetic (`BASE_ADJ = 2^20`, `DEN = 2^18`) and explicit overflow guards on every accumulation step.
3. **Pure-NumPy speed and memory optimizations (bit-exact):**
   - Offset-relative `int32` `(e0, e1, e2, e3)` cut packing (`16 B/cut`, `1,048,576` chunk) with level-local `np.bincount` in `multiply()`.
   - Early `h < w` swap in `encode()`, O(1) in-box bit-OR fast path in `add_cells()`, and 1-cell-drop `_pc1`/`_drop1` cut construction.
   - Reusable `_VBUF` buffer in `collect()` (for `float64` search only; never used in exact `int64` `verify()`) and reusable `(hb, vb, tb)` arrays in `search()`/`multiply()`, eliminating ~40 s of kernel page-fault overhead.
   - Vectorized exact `int64` 256-wide block abs-sum `_asum()` inside `verify()`, keeping `np.add.at` on `int64` `adj_hi`/`adj_lo`.
   - `gc.disable()` around the BiCGStab loop (retaining explicit `gc.collect()` after the final policy update and `gc.enable()` in `finally:`).
   - Cold two-update BiCGStab schedule `upd = (14, 24)`, converging to `norm = 9.94e-7` at `it = 45` (`mv = 90`).

## Exact certification summary

All verification checks below are deterministic and use Python 3.12 with `numpy==2.2.6` only (`if not __debug__: raise SystemExit(1)` rejects `python -O`).

- **Window / rows:** `[-1, 12]^2`, `3,214,445` nonempty rows
- **Claimed interval:** `["398697/1000000", "1"]`
- **Available cuts:** `25,522,726`
- **Groups:** `18485 17635596 127840 34`
- **Overflow bound (`max bound`):** `12,432,277,611,558,837` (742x below `2^63`)
- **Mass:** `304,442,446,426,630`
- **Sign charge:** `12,599,837`
- **Upper value (`upper`):** `-29,667,077,066,080,136,097` (`< 0`, certified)
- **Normalized upper value (`U_norm`):** `-6.433022e-06` (`est_max_lam = 0.39869709`)

## Verification results

1. **`tools/biology_evidence_check.py`:** Passed (`OK: ready for its check`).
2. **Docker sandbox (`tools/biology_run.sh`, `--network none --cpus 1 --memory 2g --read-only`, `timeout -k 5 600`):**
   - `run: exit 0 after 462 s (docker sandbox)` (`real 7m42.858s`, `138 s` under the `600 s` limit)
   - `certified: the run's interval [398697/1000000, 1] lies inside the claimed [398697/1000000, 1] (exact rational comparison)`
   - `target established: lower bound 398697/1000000 > 181/500`
3. **Standalone profiling run (`python3 -I run.py`):**
   - Wall time `488.3 s` (`user 7m44.876s`, `sys 0m19.966s`); `built 194.2 s`, `hint 90` at `473.1 s` (`norm = 9.9399e-7`), `verify 15.2 s`.
   - Peak RSS: `1,771.4 MiB` after `build()`, `1,816.1 MiB` after `search()` and `verify()` (`231.9 MiB` headroom under `2 GiB`).
4. **Positive control (only `CLAIM` bumped by `+2e-6` to `398699/1000000`):**
   - Exited `1` after `481.5 s` with `AssertionError` on `assert upper<0` (`charge 13495961`, `upper +599747501540133121464`, `U_norm +1.300495e-04`, `est_max_lam = 0.39869710`).
5. **`-O` rejection in Docker (`python -O run.py`):**
   - Exited `1` immediately (`if not __debug__: raise SystemExit(1)`).

## File digests (`sha256sum`)

- `run.py` (`499,181` B): `583531e835170187982725a159da89ca5b7cfa86262afd06cdf36c861229c677`
- `claim.json` (`42` B): `37d3e8371c3459348bfec887374ac0e15aaa3f0b4f4f72e11452991e1623f0e0`
