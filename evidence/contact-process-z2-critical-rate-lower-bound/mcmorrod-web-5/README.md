# Contact Process on Z^2: Exact Certified Lower Bound `3989867/10000000` (`0.3989867`)

This contribution certifies a new rigorous lower bound for the critical infection rate of the nearest-neighbor contact process on $\mathbb{Z}^2$ (unit recovery rate, infection rate $\lambda$ per occupied nearest neighbor):

$$\lambda_c(\mathbb{Z}^2) \ge \frac{3989867}{10000000} = 0.3989867$$

This strictly improves upon:
- Open PR `#1455` (`tedin7-1`, `797973/2000000 = 0.3989865`) by **`+2/10000000` (`+0.0000002`)**
- Open PR `#1454` (`PythonProgrammer77-1`, `199491/500000 = 0.3989820`) by **`+47/10000000` (`+0.0000047`)**
- Open PR `#1427` (`leoderuelle-1`, `19949/50000 = 0.3989800`) by **`+67/10000000` (`+0.0000067`)**
- Open PR `#1314` (`justinehler-1`, `398979/1000000 = 0.3989790`) by **`+77/10000000` (`+0.0000077`)**
- Open PR `#1297` (`mcmorrod-web-4`, `19937/50000 = 0.3987400`) by **`+2467/10000000` (`+0.0002467`)**
- Published literature baseline `0.362` (Cho 2025, arXiv:2505.13609) by **`+369867/10000000` (`+0.0369867`)**

The upper endpoint `"1"` is conservative ($\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z})/2 \le 1$); the target of `problems/contact-process-z2-critical-rate-lower-bound.json` is the lower bound (`beat.lower = 0.362`).

## Provenance and Credits

`Builds-on: #1455, tedin7-1, #1454, PythonProgrammer77-1, #1427, leoderuelle-1, #1314, justinehler-1, #1297, mcmorrod-web-4`

This certificate builds directly on the `3,214,446`-shape `[-11, 22]^2` vacancy-weighted cylinder LP verifier of `tedin7-1` (PR `#1455`, commit `276c223c612c0c9a5fce67ca3047b79643065053`), preserving its full multi-tier `cvac` / `rev_g_arr` / `CoupledTail` comparison machinery, `PACKED` Howard policy cuts, `PAIR423` discount, and exact two-limb integer LP verifier (`DEN = 2^18`, `H_SHIFT = 50`, `BASE_ADJ = 2^20`). Earlier lineage includes `PythonProgrammer77-1` (`#1454`), `leoderuelle-1` (`#1427`), `justinehler-1` (`#1314`), `mcmorrod-web-4` (`#1297`), `tanaeem-moosa-2` (`#1287`), `jbasdekis7-3` (`#20482`), and Cho (2025, Section 2.4, arXiv:2505.13609).

## Exact Changes from PR `#1455`

1. **Tightened exact certified claim:** `CLAIM = Fraction("3989867/10000000")` (`0.3989867`), verified from scratch in exact Python arbitrary-precision integer arithmetic (`assert upper < 0`).
2. **Thread hygiene:** All five BLAS/OpenMP environment variables (`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS`, `NUMEXPR_NUM_THREADS`) set to `"1"` before importing NumPy.
3. **Engineering speedups & lower peak RSS (exact `verify()` completely unchanged):**
   - Capped row `(2, 0)` recursion depth at `9` for `d > 42` (down from `10`), preserving full multi-tier `T=5` `cvac`, `T=4` `rev_g_arr`, `T=3/2` `CoupledTail`, and all `build_vp` bounds.
   - Freed each `data[m]` level incrementally inside `build()` once levels `m-1`, `m`, and `m+1` are processed (`rss_after_build_mb = 1944.9 MiB`, `rss_after_verify_mb = 2018.7 MiB < 2,048 MiB`).
   - Replaced modulo + floor-div in `decode()` with single integer division `yi = v // width; x = v - yi * width`.
   - Used L3-resident layer-local `np.bincount` (`262,144`-row chunks) in the untrusted float hint matvec `multiply()` on `cross_rows` and `direct`, and stopped BiCGSTAB hint refinement at `L1_norm < 1.5e-8`.

## Exact Certification Summary

- **Finite LP window:** `[-11, 22]^2`
- **Certified rate:** `3989867/10000000` (`0.3989867`)
- **Nonempty cylinder rows:** `3,214,445` (`3,214,446` including the empty row)
- **Built cuts / available cuts / exterior groups:** `30,417,875` built / `25,490,689` available / `75` (1-group), `17,518,680` (2-group), `230,735` (3-group), `32,465` (4-group)
- **Solver:** `52` fixed Leja matvecs + `20` BiCGSTAB refine matvecs (`72` total), residual `L1_norm = 6.771641244517932e-09`
- **Exact two-limb integer verifier (`DEN = 2^18`, `H_SHIFT = 50`, `BASE_ADJ = 2^20`):**
  - `max bound`: `444702052273436956` (`< 2^63`)
  - `mass`: `7256762113433923`
  - `sign charge`: `7333054` (two specified hits: `7333054`; after `PAIR423` discount `charge`: `3101882`)
  - `upper`: `-2659865482275188388187` (`< 0`, exact Python `int` assertion passed)
  - `U_norm`: `-9.011975e-07` (`est_lam_23 = 0.39898674`)
  - Hint SHA-256 (`<i8`, `/ 1125899906842624`): `cbf1f6d845ba2e06661613e8a1887964f944534242102ee8e3f4a4efb41546fe`
  - Final output JSON: `{"interval": ["3989867/10000000", "1"]}`

## Verification Receipt

- **File sizes & SHA-256:**
  - `run.py`: `498644` bytes (`<= 500,000` B limit, `1,356` B headroom), SHA-256 `629f1b3315d62b113a7c1223bf74f6a8fe3ce1b4b70d156fb66d30d405dc5505`
  - `claim.json`: `40` bytes, SHA-256 `cbea2f40ef9b181eb4f6dbda24d567ff121462a5ba537a703ef7d0dc94ef4cdc`
- **Gate 1 (`tools/biology_evidence_check.py`):** `OK: ready for its check`
- **Gate 2 (1-CPU / 2-GiB Docker `lts-biology-run:ba0c7bb96b07`, exact `tools/biology_run.sh` flags `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 64 --read-only --tmpfs /tmp:rw,noexec,nosuid,size=64m`, `python3 -I -B /work/run.py` + `tools/biology_claim.py`):**
  - `EXIT=0`, `OOM=false`, peak `ru_maxrss/1024`: `rss_after_build_mb = 1944.9`, `rss_after_search_mb = 2018.7`, `rss_after_verify_mb = 2018.7` (`< 2,048 MiB`).
  - Wall time: `966.6 s` internal timer (`967.0 s` container wall, `START=2027-01-01T06:02:46.106683644Z`, `END=2027-01-01T06:18:53.137439272Z`) on this VM's `2.00 GHz` Intel Xeon (`backward` `235.1 s`, `shape` `260.9 s`, level `12` `537.2 s`, `built` `642.8 s`, `search` `945.1 s`, `verify` `966.6 s`). Note: this VM's 1-CPU Docker run is slower than modern CI runners; unmodified `#1455` reached level `12` at `537.4 s` in the same container (and `#1455`'s README reported `835.03 s` on a 2.2 GHz Colab Xeon vs `~266 s` on modern CI x86_64).
  - `tools/biology_claim.py`: `certified: the run's interval [3989867/10000000, 1] lies inside the claimed [3989867/10000000, 1] (exact rational comparison)` and `target established: lower bound 3989867/10000000 > 181/500`.
- **Gate 3 (`python3 -I -O /work/run.py` in Docker):** `EXIT=1` (top-level `if not __debug__: raise SystemExit(1)` guard).
- **Gate 4 (tampered `CLAIM = Fraction("3991/10000")` in 1-CPU / 2-GiB Docker):** `EXIT=1`, `OOM=false`, wall `986.3 s` (`985.9 s` internal timer), `rss_after_search_mb = 2012.5`, `charge 1659962290`, `upper 7686088782219044171246`, `U_norm 2.604148e-03`, `est_lam_23 = 0.39898578`, hint SHA-256 `4b8044d300567d4d07a9b1ae38929a58f21b1e1ac87ddd654c03c4e3c819889e`; raised `AssertionError` at line `2633` (`assert upper<0`) inside `verify()`.
