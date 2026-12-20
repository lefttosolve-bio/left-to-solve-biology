# Tightened exact upper bound for the axial time constant of exponential FPP on $\mathbb{Z}^2$

For the [Left to Solve problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2) (rate-one exponential first-passage percolation / Eden–Richardson growth model on $\mathbb{Z}^2$), this submission strictly tightens the certified upper bound on $\mu(e_1)$ from [PR #1184 (`s-d-h-3`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184) while retaining PR #1184's exact lower-bound certificate unchanged:

$$
\frac{1863520664353252602576328142718996111826150}{4653660349536068961170561156021785991104881}
\;\le\; \mu(e_1) \;\le\;
\frac{20000000000000000}{48901332882605817}
$$

Numerically: **`0.400441915478 <= mu(e_1) <= 0.408986807129`** (interval width `0.008544891651`).

The upper endpoint **`20000000000000000/48901332882605817 ≈ 0.408986807128809`** strictly improves on PR #1184 (`s-d-h-3`, `100000000000000000/244506386786418781 ≈ 0.408987271516`) by **`-4.64387e-7`** (and on Alm & Parviainen 2002 `0.503` by `-0.094013`).

## Attribution and provenance

This submission builds directly on **`s-d-h-3` (PR #1184)** and the upstream chain credited there (`#584`, `s-d-h-1`, `#735`, `s-d-h-2`, `#1077`, `#1145`). The lower-bound payload (`LOWER_PAYLOAD_B85`), walk kernel `T`, site kernels `K_u`, bond fluxes `Y`, `Z`, `rim_raw`, `rim_PP`, and all `Parameters.lean` / cone / catalogue / Higham screening assertions are preserved verbatim from PR #1184.

## Exact changes over PR #1184

1. **Full `9×9` mask-bit symplectic bond-flux matrices (`ML`, `MR`) across all `dh ∈ {-2, -1, 0, 1, 2}`:**
   PR #1184 restricted the mask-bit corrections `ML`, `MR` to `5×5` scalar subblocks on `CORE_DHS = [-1, 0, 1]`. Expanding `CORE_DHS` to `[-2, -1, 0, 1, 2]` and storing full `9×9` integer matrices for `ML`, `MR` (updating only the two `range(nJ_sc)` accumulation loops in `verify_upper` to `range(len(ml))` / `range(len(mr))`) frees additional dual slack in the direct and outer jump terms (`T2`/`T3`).
2. **LP-optimized axial shift `A[0]` with `A[1..14]`, `rim_PP`, `Y`, `Z`, `rim_raw` fixed:**
   Using an exact-gradient cutting-plane HiGHS LP over the 33 binding blocks covering `d = 0..20` (centered in `dx = x - x0`, `1e-9` tolerances, margin `2e-10`), `A[0]` is raised by `+2.776266e-6 * S` (giving speed `2.445066644130`), rounded to exact integers, and verified across **all 2,486/2,486 blocks** in exact arbitrary-precision Python `int` arithmetic.
3. **Bytecode hardening:** Adds `if not __debug__: raise SystemExit(1)` at module load to reject `python -O`.

## Verification and measured results

### Local exact Python-`int` run (`verify_upper`)
- `[1/4] Exact Parameters.lean walk + 27,225 cone inequalities PASSED` (`speed = 2.445066644130`, `mu <= 0.408986807129`)
- `[4/4] ALL 2,486/2,486 blocks PASSED in 357.44s | exact_evals=130 | worst=+2.000e-10 | mu <= 0.408986807129`
- Exact fraction: `20000000000000000/48901332882605817 = 0.408986807128809`

### Official Docker sandbox check (`tools/biology_run.sh`)
Run in the pinned container (`--network none --cpus 1 --memory 2g --read-only`):
```
OK: ready for its check
run: exit 0 after 411 s (docker sandbox)
certified: the run's interval [1863520664353252602576328142718996111826150/4653660349536068961170561156021785991104881, 20000000000000000/48901332882605817] lies inside the claimed [1863520664353252602576328142718996111826150/4653660349536068961170561156021785991104881, 20000000000000000/48901332882605817] (exact rational comparison)
target established: lower bound 1863520664353252602576328142718996111826150/4653660349536068961170561156021785991104881 > 3/10; upper bound 20000000000000000/48901332882605817 < 503/1000
```

### Positive-control check
Raising `shifts[0]` upward by just `+1,000,000,000` (`+1e-8 * S`, shifting `mu` down by `1.67e-9`) in memory against the exact same verifier fails loudly on the first negative contact:
```
POSITIVE CONTROL (+1e-8 * S) REJECTED: FIRST VIOLATION ((0, 8, 8), 'NN', 1767, 1266): r_val=-5.746e-09
```
Running under `python3 -O` exits immediately with status `1`.

### File digests (SHA-256)
- `run.py` (`215,068` bytes): `2e4f5b531948e9138fcbb52e29e318896113f483f7f65d98313f50649728819f`
- `claim.json` (`144` bytes): `b4a373d4e317e53258e4f5d0c24dcaecde54ff795a30e1fbd6179809acd20b11`
