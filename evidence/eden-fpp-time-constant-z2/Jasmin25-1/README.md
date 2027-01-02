# Two-sided certified enclosure for the axial Eden / Exp(1) FPP time constant on $\mathbb{Z}^2$

Let each undirected nearest-neighbor edge of $\mathbb{Z}^2$ carry an independent $\mathrm{Exp}(1)$ passage time, and let $\mu(e_1)$ be the asymptotic passage time per unit distance along the first coordinate axis ([`eden-fpp-time-constant-z2`](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2)).

This self-contained certificate proves the exact two-sided rational enclosure:

$$
\frac{4016946774694233}{10000000000000000} \le \mu(e_1) \le \frac{100000000000000000}{244728654024962799},
$$

i.e., approximately

$$
0.4016946774694233 \le \mu(e_1) \le 0.408615821463228.
$$

## Comparison against open PRs and earlier commits

| Submission | Lower bound | Upper bound (rounded up) |
|---|---:|---:|
| PR `#1523` (`mahdip72-3`) | `0.4016917944760300` | `0.408647921175564` |
| PR `#1565` (`CipEna-1`) | `0.4016946764721700` | `0.408623950718829` |
| PR `#1567` (`dave38R-1`) | `0.3000000000000000` | `0.408618826889344` |
| PR `#1589` (`mcmorrod-web-6`) | `0.4016946774694233` | `0.408623950639349` |
| PR `#1592` commit `3785359` | `0.4016946774694233` | `0.408618325981921` |
| **This commit (`Jasmin25-1`)** | **`0.4016946774694233`** | **`0.408615821463228`** |

- Strictly improves commit `3785359` of this PR on the upper bound by **`-2.5045e-6`** (`speed = 244,728,654,024,962,799` vs `244,727,154,024,962,799`, **`+1.500e12`**).
- Strictly improves **PR `#1567`** (`dave38R-1`) on **both** endpoints: **`+0.1016946775`** on the lower bound and **`-3.0054e-6`** on the upper bound (**`+1.800e12`** speed numerator — **6× larger** gain than commit `3785359`).
- Strictly improves **PR `#1589`** (`mcmorrod-web-6`) on the upper bound by **`-8.1292e-06`** while matching its lower bound.

## What is new vs commit `3785359`

Holding **every single line of `lower_verified()` and `upper_verified()` logic completely unchanged** (only `UPPER_TABLES` and the single claimed speed numerator integer `244728654024962799` change), we unlock two unused dual-capacity dimensions already natively supported and verified by `upper_verified()`:

1. **Multi-height `bond` terms (`heights = [4, 5, 6, 7]`, `1,176` entries vs `[5]` / `216` entries):** All `4` heights satisfy `1 <= len(heights) <= 4`, `0 <= k <= 12`, `0 <= i < j < 111`, and `0 < abs(value) <= B // 4`.
2. **Expanded `rawFluxPairs` (`[-2, 6]`, `351` pairs vs `[1, 6]` / `153` pairs):** Satisfies `-11 <= i // 3 <= 15` and `-11 <= j // 3 <= 15` (all `27` indices for `x in [-2, 6]`, `r in {0, 1, 2}`).
3. **Cutting-plane Gram-FISTA + BB2 continuation (`+1.0e11 → +3.0e11 → +5.0e11 → +7.0e11 → +9.0e11 → +1.2e12 → +1.5e12`):** Finite-difference-verified exact analytic sensitivities across all 5 variable blocks (`shifts`, `flux`, `rawFlux`, `skew`, and lazily activated multi-height `bond` entries) solved via row-normalized Gram-matrix adaptive-restart FISTA with monotone BB2 polish. Every single stage converged cleanly in `4` dust-free outer iterations.
4. **Compact size & speed:** `run.py` is **`375686` bytes** (well under `500,000` B); `upper_verified()` ran in **`33.16 s`** locally on all `2,486` sheets (`2,601` rectangles, `3,900,739,005,715` eligible pairs, `covered = 11,728,151,113,536`, `screens = [0, 5148825, 10549]`).

## Verification & Credits

- Every assertion in `lower_verified()` and `upper_verified()` runs with `python3 -I run.py` (assertions enabled, single-threaded BLAS, zero network/multiprocessing).
- Official isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`, 1 CPU / 2 GB RAM / `--network none` / read-only): verified prior to pushing (exact exit code and wall time recorded in the PR body).
- **Credits / Lineage:** Builds on PR `#1589` (`mcmorrod-web-6`), PR `#1567` (`dave38R-1`), PR `#1565` (`CipEna-1`), PR `#1523` (`mahdip72-3` / desk `#23509`), `Jerry1-cell-1` (`#23398`), `mcmorrod-web-5` (`#1557`), `C3lly91-1` (`#1502`), `winsid96-1` (`#1517`), `mcmorrod-web-4` (`#1457`), `Alex-Bouchet-1` (`#1361`), `justinehler-2` (`#1329`), `justinehler-3` (`#1339`), `astandrik-16` (`#22239`), `tanaeem-moosa`, `0thomas`, `s-d-h`, `lettuceclashroyale-dev`, `mrcoven94`, and earlier authors.
