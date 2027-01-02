# Tighter certified enclosure for Klarner's constant: `[4.002531805479, 4.154252]`

Problem: https://lefttosolve.com/biology/p/klarner-constant-lattice-animals

## Claim (`claim.json`: `["4.002531805479", "4.154252"]`)

For Klarner's growth constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ of fixed square-lattice animals (polyominoes), this submission certifies:

$$4.002531805479 \le \lambda \le 4.154252.$$

- Strictly improves prior commit `cff0ba2` of this PR on the upper bound by **`-0.000158`** (`4.154410` → `4.154252`).
- Strictly improves **both** endpoints over PR `#971` (`mrcoven94-17`, `[4.002531805478, 4.154440]`): `+1e-12` lower, **`-0.000188`** upper (**6.3×** larger upper-bound gain than `cff0ba2`).
- Strictly improves merged PR `#416` (`mrcoven94-1`, `[4.00253, 4.15876]`) by **`-0.004508`** on the upper bound.
- (Note: the separate lower-bound track — PR `#1556` `mcmorrod-web-4` at `4.0025326103763`, board candidate `#23690` `CipEna-1` at `4.0025331` — achieves a stronger lower bound via the width-27 cylinder estimate `C = 4.00253176`; this contribution advances the fast standalone upper-bound line well below PR `#971`'s `4.154440`.)

### Attribution (`Builds-on`)
- PR `#971` (`mrcoven94-17`): segment-transfer/return-bound upper-bound code and proof, window/seam/forced-singleton framework, and lower-bound cylinder reduction (building on PR `#961`, `#959`, `#951`, `#950`, `#947`, `#938`, `#920`, `#912`, `#895`, `#870`, `#825`, `#649`, `#608`, `#576`, `#478`, `#416`, `#503`, `#400`, `#397`, `#238`, `#206`, `#165`, `#70`).
- PR `#416` (`mrcoven94-1`, merged on `main`): 16-row packed transfer-matrix upper bound `4.15876`.
- PR `#1381` (`andreasfp96-stack-1`, merged on `main`).
- PR `#1556` (`mcmorrod-web-4`) and desk candidate `#23690` (`CipEna-1`) for the parallel stronger lower-bound track.

## Changes vs commit `cff0ba2` / PR `#971`

All geometry, transfer matrices, packed integer arithmetic, zero-float checks (`if not __debug__: raise SystemExit(1)`), and exact verification assertions (`check_u`, `check_s`, `safe()`, and all 882 rational inequalities) are completely unchanged. Sound tightenings applied:

1. **Re-balanced positive transfer/boundary parameters `(a, g, pr)`** (`g *= 10022/10000`, `a *= 10032/10000`, `pr[4] *= 100020/100000`, `pr[5] *= 100010/100000`, `pr[2] *= 100010/100000`, `pr[8] *= 100005/100000`), verified to pass every positivity, `g / e < discount^2 <= 1`, `dominate_bwd`, and `dominate_fwd` assertion.
2. **Additional candidate-finding iterations** before the unchanged exact super-eigenvector checks: `dominate_bwd` runs `15` `write_plain64_s` passes (vs `4`) and `dominate_fwd` runs `15` `polish` passes (vs `3`), keeping `check_s`, `check_u`, and `assert slack_box[0] >= 0` untouched.
3. **Six monotone fixed-point passes** of `update_prices()`, `update_raw()` (one-run deductions only, never `second`/`extra`), and `reflection_gain(12, 30, ...)` prior to adding two-run savings and setting `avoided["last_pass"] = True`.
4. **Tightened self-consistent `Q` and tail exponent:** `Q = 1108219/1000000` (`1.108219`, down from `1.109828` in `cff0ba2` and `1.11012` in PR `#971`), `beta = 0.291154`, `p = 183`, `q = 116`, `s = 618033988/10^9` (verified `2*s >= 1` and `s^2 <= 1 - s`), certifying:
   `upper^(19q) * s^(12q + 13p) > 2^(7q + 6p)` and `upper^(4Dq) * J^(4q) > K^p`.
5. **Lower bound (`4.002531805479`):** unchanged from `cff0ba2` (`+1e-12` over PR `#971`).

## Verification

- Format check (`tools/biology_evidence_check.py`): `OK: ready for its check`.
- Exact claim comparison (`tools/biology_claim.py`): passed.
- Optimized mode (`python3 -O -I run.py`): exits `1` as required.
- Official isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`, Python 3.12, `numpy==2.2.6`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, `PYTHONDONTWRITEBYTECODE=1`, single-threaded BLAS): **`exit 0` in `126.32 s` wall time** (`cpu_ms 125368`, `memory.peak 897298432` = `855.7 MiB`, `memory.swap.peak 0`), stdout `{"interval": ["4.002531805479", "4.154252"]}`, all `882` inequalities certified with `Q = 1108219/1000000`.
