# klarner-constant-lattice-animals: certified enclosure [4.002532610371, 452349923/100000000]

Problem: https://lefttosolve.com/biology/p/klarner-constant-lattice-animals

## Result

This submission certifies in pure exact integer and rational arithmetic (zero floating-point literals, names, calls, or operations anywhere in `run.py`) that Klarner's growth constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ of fixed square-lattice polyominoes satisfies

$$\lambda \in \left[4.002532610371,\; \frac{452349923}{100000000}\right] = \left[\frac{4002532610371}{1000000000000},\; 4.52349923\right],$$

strictly improving **both** catalog bounds (`4.00253` and `4.5238`).

Compared against the width-27 twisted-cylinder baseline $C = 4.00253176$ (Barequet, Rote, and Shalah 2016; Shalah thesis, Sec. 3.2.4), the certified positive lower gap $L - C$ reaches **$8.50371 \times 10^{-7}$**:

- **`+8.6410e-8` (`+11.31%` larger gap)** over PR `#1345` (`mcmorrod-web-2`, `4.002532523961`, gap `7.63961e-7`).
- **`+8.8671e-8` (`+11.64%` larger gap)** over PR `#1351` (`brownjasonlee-1`, `4.0025325217`, gap `7.617e-7`).
- **`+1.60756e-7` (`+23.31%` larger gap)** over PR `#1331` (`justinehler-3`, `4.002532449615`, gap `6.89615e-7`).

The upper endpoint `452349923/100000000` (`4.52349923`) independently re-verifies the exact 17-variable monotone corner-neighbourhood convolution certificate of Vuong Bui (2026) matching merged PR `#1381` (`andreasfp96-stack-1`), strictly improving `4.5238`.

## External Inputs and Attribution

- **Barequet, Rote, and Shalah (ESA 2015 / *Commun. ACM* 2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29-30)**: published width-27 twisted-cylinder lower bound $\limsup_{n \to \infty} c_n^{1/n} \ge C = 4.00253176$ (external input, not recomputed).
- **Vuong Bui (*A convolutional approach to bounding the number of polyominoes*, arXiv:2511.00461v2, Sec. 4, Lemma `lem:full`, 2026)**: 17-variable monotone corner-neighbourhood system certifying $\lambda \le 452349923/100000000$.
- **PR `#1381` (`andreasfp96-stack-1`, merged)**: exact rational 17-variable Bui certificate (`BUI_DEN = 10^14`, `U = 452349923/100000000`).
- **PR `#1351` (`brownjasonlee-1`)**: exact fractional-capacity prefix-tree replay certificate format (`prices` + sparse `edits` out of $2^{48}$), per-type conflict spacing DP (`br_debt`), exact exp/log charging (`br_charge`), and `scale = 10^8` segment-bound framing.
- **PR `#1345` (`mcmorrod-web-2`)** and **PR `#1334` (`mcmorrod-web-1`)**: author's prior lower-bound submissions (`4.002532523961` and `4.002531824191`), superseded on the lower endpoint by this entry.
- **PR `#1331` (`justinehler-3`)**: multi-point generalized collision-bridge fillings, canonical 95-type lens table, exact meet-in-the-middle `int64` DP, and observable-class adaptive decoding Tree-LP.
- **PR `#1323` (`n8butcher-debug-1`)**: $m = 0$ external-contact augmentation correction for the two-sided sparse segment bound and ancestry-filtered per-gap offset sets.
- **PR `#1318` (`Pirat91-1`)** and **PR `#1311` (`justinehler-1`)**: two-sided sparse row-transfer segment bound, canonical half-plane $H^+$ conflict normalization, and exact all-span window filtering.
- **PR `#971` (`mrcoven94-17`)**, **PR `#503` (`Nyovelt-1`)**, and **PR `#478` (`mrcoven94-2`)**: lifted-cylinder short-change segment transfer, lens descent, connected bridge fillings, and independent-set conflict framework.
- **PR `#400` (`TheBeems-2`)**: packed 4-bit frontier geometry representation in `geometry(H)`.
- **PR `#165` (`Zjjj10-1`)** and **PR `#70` (`rhadbangto-1`)**: earlier exact rational verifiers of Bui's 17-variable upper-bound system.

## Method and Certificate Parameters

1. **Disjoint 3-tree observable forest over all 95 lens types (`W14_5x3` gated stencil):**
   - **Tree A** (`S_A = (0, 3, 4)`): 3-cell stencil, `LVL_BITS_A = (0, 1, 3)`, `GATES_A = (0, 0, 0)`, `ROLL_A = 0`, `7` candidates, `nn = [3, 20]` (`34` dedup entries), `edits = 2`, `M_A <= 2,642,668`.
   - **Tree B** (`S_B = (1, 2, 5, 6)`): 5-cell stencil, `LVL_BITS_B = (0, 1, 2, 5)`, `GATES_B = (0, 0, 0, 0)`, `ROLL_B = 0`, `18` candidates, `nn = [3, 6, 94]` (`139` dedup entries), `edits = 7`, `M_B <= 5,842,564`.
   - **Tree C** (`S_C = 7..94`): 14-cell `5x3` stencil `W4 < W8 < W10 < W12 < W14`, `LVL_BITS_C = (0, 4, 8, 10, 12, 14)`, `GATES_C = (0, 0, 0, 12, 10, 8)`, `ROLL_C = 20`, `579` dual-endpoint mode `'2'` candidates, `nn = [58, 6411, 41711, 147786, 121272]` (`9,896,751` dedup entries out of `47,096,749` raw), `edits = 1,405`, `M_C <= 185,572,499`.
   - Exact level-by-level `D_gt`-stacked contraction with 50-bit pre-shifts, explicit `int64` overflow checks, and lossless parent roll-up preserving total candidate mass.
2. **Unified dual-endpoint filling mode (`'2'`):**
   - Both endpoints `(0, 0)` and `v` may duplicate whenever their projection is `<= f(u*)`; unique translation recovery follows from `{c - P_s} & {c - P_{s+fv}} = {tau}`.
3. **Exact fractional-capacity prefix-tree replay (`CertTree`):**
   - Compact certificates (`prices` + sparse `edits` out of $2^{48}$) generated offline via a hybrid box/in-out bundle and primal-dual expanded reduced-tree LP solver (with zero external solver dependency in `run.py`), replayed in exact integer arithmetic (`< 0.01 s` for Trees A/B, `~8.9 s` for Tree C).
4. **Tight segment bound, ancestry window pricing, and conflict spacing DP:**
   - `R = 98/25`, `SEG_SCALE = 10^8`, `SEG_RELAX = 20`: `Me_ceil = 1,962,895`, `Ml_ceil = 360,919`.
   - Deterministic `(E, F)` ancestry window pricing with per-type `K_LAST` tuned to the `W(ti, k)` knee (`K_LAST in [12, 488]`) and `P_WEIGHT` summing to `999,999,994` (`min = 11,051`, `max = 245,457,104`).
   - Cost base `A0 = 2001/2000`, `G_DEN = 4000`, `G_NUM = 166,725` (`R**4000 * A0**166725 < C**4000`).
   - Cell weight `2^25 / 8383297 = 4.00253408... >= L`, `S_SHIFT = 34`, `B_SHIFT = 40`.
   - **Certified lower-bound parameters:** `h in [41,316, 312,830]` (`h_sum = 15,570,968`), `M_ceil = 194,057,730`, `max_debt = 1,961,336` (`1.01%` of `M`), `N = 196,185,426`, checking `(L / C)**4000 < (1 + 1/N)**166725` in exact rational arithmetic.
5. **Exact 17-variable Bui (2026) upper-bound check:**
   - Checks strict positivity and `v[k] > rhs[k]` for all 17 variables at `z = 100000000/452349923` with denominator `10^14` in exact `fractions.Fraction`.

## Independent Self-Checks

Before running the main proof, `run.py` enforces `if not __debug__: raise SystemExit(1)`, pins all 5 BLAS/OpenMP thread environment variables to `"1"` before importing NumPy, and executes 6 exhaustive exact finite checks:
1. Brute-force verification of `conn_dp_mitm_arr`.
2. Brute-force verification of `eval_hcand_exact` across modes, all 3 stencils, gates, and lossless roll-up.
3. Exact `CertTree` replay antichain verification.
4. Brute-force verification of `win_tail`/`win_short`/`win_long`, `br_debt`, and `br_charge`.
5. Brute-force verification of the `W = 5` `scale`-adjusted `m = 0`-corrected segment bound.
6. End-to-end wrapped `W = 27` dual-endpoint cylinder observable-class decoding and translation recovery test.

## Reproducing

```bash
python3 -I tools/biology_evidence_check.py --author mcmorrod-web --problem klarner-constant-lattice-animals \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-3/run.py \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-3/claim.json \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-3/README.md

bash tools/biology_run.sh evidence/klarner-constant-lattice-animals/mcmorrod-web-3 \
  problems/klarner-constant-lattice-animals.json
```

## Verification Summary

- **Static & policy check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **AST & size audit on `run.py`**: `165,574` bytes (`< 500,000`), zero `float`/`complex` constants, zero `float`/`complex`/`math` names, zero forbidden imports, `__debug__` guard present, all 5 thread env vars pinned to `"1"` before `import numpy as np`.
- **Single-CPU Docker sandbox (`bash tools/biology_run.sh evidence/klarner-constant-lattice-animals/mcmorrod-web-3 problems/klarner-constant-lattice-animals.json`, image `lts-biology-run:ba0c7bb96b07`, `--cpus 1 --memory 2g --network none --read-only`)**:
  - `run: exit 0 after 412 s (docker sandbox)`
  - `certified: the run's interval [4002532610371/1000000000000, 452349923/100000000] lies inside the claimed [4002532610371/1000000000000, 452349923/100000000] (exact rational comparison)`
  - `target established: lower bound 4002532610371/1000000000000 > 400253/100000; upper bound 452349923/100000000 < 22619/5000`
- **Docker stage timings & peak RSS (measured in the full lower-tamper Docker run, same execution path through `certify_bounds()`)**:
  - `self_checks (6/6)`: `3.53 s`, `58,028 KiB`
  - `upper_certified`: `3.53 s`
  - `seg_bound`: `22.93 s`, `147,636 KiB`
  - `windows`: `35.31 s` (`h_min 41316`, `h_max 312830`, `h_sum 15570968`)
  - `tree_certified A`: `35.33 s` (`M_ceil 2,642,668`, `worst_t (1, -1)`, `edits 2`)
  - `tree_certified B`: `35.36 s` (`M_ceil 5,842,564`, `worst_t (0, 1)`, `edits 7`)
  - `eval C 579/579`: `377.40 s`, `745,580 KiB`
  - `tree_built C`: `393.19 s`, peak RSS `1,387,396 KiB` (`~1,355 MiB`, `~1.32 GiB`)
  - `tree_certified C`: `402.09 s` (`M_ceil 185,572,499`, `worst_t (2, 0)`, `edits 1405`)
- **`python -O -I run.py` rejection in Docker**: exit `1`.
- **Positive-control tamper test (upper bound, `U_NUM = 452349922` in Docker)**: exit `1` (`RuntimeError: Verification failed: Bui upper-bound inequality failed for C`).
- **Positive-control tamper test (lower bound, `L_TEXT = "4.002532610372"` in Docker)**: exit `1` (`RuntimeError: Verification failed: final lower-bound inequality failed`).
- **Files & SHA-256 checksums**:
  - `run.py` (`165,574` bytes): `c83fdd6cd1ce8dd45176fc1bfede15a8b0f7967c1821488a8f86d2e6069203b6`
  - `claim.json` (`56` bytes): `7ca7a5629f1bc99e51d419a258a874c980bac3c749e6bdd8dceaed492594c9f4`
