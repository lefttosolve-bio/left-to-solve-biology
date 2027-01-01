# Tighter certified enclosure for Klarner's constant: `[4.002531805479, 4.154410]`

Problem: https://lefttosolve.com/biology/p/klarner-constant-lattice-animals

## Claim (`claim.json`: `["4.002531805479", "4.154410"]`)

For Klarner's growth constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ of fixed square-lattice animals (polyominoes), this submission certifies:

$$4.002531805479 \le \lambda \le 4.154410.$$

This strictly improves **both** endpoints over PR #971 (`mrcoven94-17`, `[4.002531805478, 4.154440]`: `+1e-12` lower, `-0.000030` upper) and over merged PR #416 (`mrcoven94-1`, `[4.00253, 4.15876]`: `-0.00435` upper). Note that the separate lower-bound line (PR #1556 `mcmorrod-web-4` at `4.0025326103763`, board candidate `#23690` `CipEna-1` at `4.0025331`) achieves a stronger lower bound using the width-27 cylinder estimate `C = 4.00253176`; this contribution specifically advances the upper-bound line below PR #971's `4.154440` while keeping the fast standalone run under 120 seconds.

### Attribution (`Builds-on`)
- PR #971 (`mrcoven94-17`): segment-transfer/return-bound upper-bound code and proof, window/seam/forced-singleton framework, and lower-bound cylinder reduction (which itself builds on PR #961, #959, #951, #950, #947, #938, #920, #912, #895, #870, #825, #649, #608, #576, #478, #416, #503, #400, #397, #238, #206, #165, #70).
- PR #416 (`mrcoven94-1`, merged on `main`): 16-row packed transfer-matrix upper bound `4.15876`.
- PR #1381 (`andreasfp96-stack-1`, merged on `main`).
- PR #1556 (`mcmorrod-web-4`) and desk candidate `#23690` (`CipEna-1`) for the parallel stronger lower-bound track.

## Changes vs PR #971 (`mrcoven94-17`)

All geometry, transfer matrices, packed integer arithmetic, zero-float checks (`if not __debug__: raise SystemExit(1)`), and exact rational inequalities are unchanged from PR #971. Two sound tightenings are applied:

1. **Upper bound (`4.154440` -> `4.154410`, `-0.000030`):**
   - Tightened `Q` from `1.11012` to `1.109828` (`277457/250000`).
   - Added **two extra monotone fixed-point passes** of `update_prices()`, `update_raw()`, and `reflection_gain(12, 30, cache, rebate, raw, beta / Q, revised, avoided, beta)` **before** adding the two-run savings (`second` and `extra`) and before setting `avoided["last_pass"] = True`.
   - Soundness: `raw` is updated solely from **one-run** deductions (`gain`, never `second`/`extra`), `revised` is updated solely from valid single-piece discounted ratios `ratio(l, i, j, gain, adj, ext) / Q`, and all entries cached in `avoided` prior to `last_pass` are immutable geometric quantities independent of `raw`/`revised`.
   - Verified across all 882 rational inequalities (lengths `1..21` and common tail): maximum required `Q` (ceiled in `1e-10` units) is `11098239349` (`1.1098239349 <= 1.109828`) at length `2`, pair `(4, 0)`.
   - Exact strict final checks pass with `beta = 0.291154`, `p = 71`, `q = 45`, `s = 6180339/10^7`:
     `upper^(19q) * s^(12q + 13p) > 2^(7q + 6p)` and `upper^(4Dq) * J^(4q) > K^p`.

2. **Lower bound (`4.002531805478` -> `4.002531805479`, `+1e-12`):**
   - Refined the exact rational exponent from `10460/1000 = 10.46` to `209201/20000 = 10.46005` (`R^20000 * (501/500)^209201 < C^20000` and `(L/C)^20000 < (1 + 1/N)^209201` with `N = 920,570,933` and external width-27 cylinder input `C = 4.00253176`, Barequet–Rote–Shalah 2016).

## Verification

- Format check (`tools/biology_evidence_check.py`): `OK: ready for its check`.
- Direct container run (Python 3.12, `numpy==2.2.6`): `exit 0`, `99.95 s` wall, `845.8 MiB` peak RSS (`cpu_ms 99915`).
- Optimized mode (`python3 -O -I run.py`): exits `1` as required.
- Official isolated Docker sandbox (`tools/biology_run.sh`, 1 CPU / 2 GB RAM / `--network none` / read-only): verified separately before PR submission.
