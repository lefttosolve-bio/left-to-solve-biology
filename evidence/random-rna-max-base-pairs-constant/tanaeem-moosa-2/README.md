# Random RNA Maximum Base Pairs: Certified Lower Bound 224/625 (0.3584)

For independent uniform letters in $\{A, C, G, U\}$, this certifies the enclosure
$[224/625, 1/2]$, where
$$224/625 = 1792/5000 = 0.3584,$$
improving the prior #1 lower bound `179/500 = 0.358` in **#1121 (mrcoven94-25)** by
`+1/2500 = +0.0004` (matching the jump from #1117 `447/1250 = 0.3576` to #1121 `179/500 = 0.358`),
in pure exact signed integer arithmetic (`int8`/`int16`/`int32`, zero floating-point literals,
zero `/` divisions, zero `pickle`, zero forbidden imports).

## Credits

Builds directly on the lower-bound lineage in:
- **#1121 (mrcoven94-25)** (`179/500 = 0.358`, live full $J[1..14]$ Strided-GS + two-shape `{(7,7),(8,6)}` operator)
- **#1117 (mrcoven94-24)** (`447/1250 = 0.3576`, $K=14$ XOR-half multiloop local engine)
- **#1084 (mrcoven94-23)**, **#1004 (mrcoven94-22)**, **#798 (mrcoven94-13)**, **#752 (mrcoven94-12)**
- **#645 (AlfredMelson)**, **#638 (mrcoven94-7)**, **#604 (mrcoven94-5)**, **#565 (mrcoven94-3)**, **#333 (mrcoven94-1)**, **#512 (147as001)**, **#243 (dr-jun)**, **#139 (kernl)**

## Upgrades over #1121

1. **Gap-side hairpin absorption (`ML2`) in `closed_gap_half_k14`** (both in-pass and cross-pass):
   for every $5 \le w \le \min(t, 8)$, folds contiguous `Y[:w]` directly into the gap via
   $B[w](Y[:w]) = D\cdot N[w](Y[:w]) - w\mu$, adding $Z[t-w](X, Y[w:])$ (in-pass, `0` extra reads,
   strictly decreasing $t$) and $F_{\mathrm{prev}}[c, t-w](X, Y[w:])$ (cross-pass, $\le f_{i-1}$ reads).
   Verified bit-for-bit in `audit_closed_gap_engine()`.

2. **Outer returning-gap `ML3` (`J_skip` with chained `ML2`), `skip` ($s=1,2$), and `ML2` ($w=5..7$)**
   in `build_gaps_outer_zm()` ($Q_7, Q_6$) and `build_G8_zm()` ($Q_8$):
   precomputes $J_{\mathrm{skip}}[r]$ (`prep_j_skip`), evaluates
   $\mathrm{after} = \max(U(X, R), Q(X[:-1], \text{""}, R) - \mu) + J_{\mathrm{skip}}[r_c](Y)$
   in tiled `int32` arithmetic with explicit `<= 32767` assertions and conservative `-32768` lower clamps,
   plus `skip` ($s=1,2$) and `ML2` ($w=5..7$) directly into `U` and `layers`.
   Verified bit-for-bit in `scalar_audit_2shape()` across all `8,192` states at $A=3$ plus random states at $A=5,6$.

3. **Unlocked built-in `CERT_CFG` knobs & Phase 1 schedule**:
   - `C6_req=6`, `r_max6_req=7` (`Outer ML1 N[6]` inside $Q_6$), `keep_BR7=(5, 7)`, `keep_B6=(5, 7, 8)`,
     `j_R7=(0..5)`, `j_L7=(1..4)`, `j_R6=(0..4)`, `j_L6=(1..4)`, `delL_max=6`, `delR_max=3`.
   - `LOCAL_SCHED`: `11` passes (`(15,13,64), (16,14,64), 9x(17,14,64)`), `W17_PAIRS=((14,2),(13,2),(12,2),(11,2),(10,2))`,
     `C_MAX_17=11`, `save_t_deep=3` (as passed in `main()`), with L2 cache tiling (`n_rblk16=8, n_rblk17=32`),
     vectorized `ML2` loops in `closed_gap_half_k14`, and trimmed `2+4+1` outer warm-start sweeps (`verify=True`
     read-only locked Jacobi unchanged).
   - Early read-only locked Jacobi trigger: certifies as soon as both GS minima are non-negative (or `sw >= 10`),
     preserving the exact `H0.flags.writeable = False`, `H1.flags.writeable = False` lock.

## Finite-Horizon & Overflow Safety

- Exact integer arithmetic with explicit `[-32768, 32767]` assertions on every packed addition/update
  and `if not __debug__: raise SystemExit(1)` guard against `-O`/`-OO`.
- Exact finite-horizon constants for `11` local passes:
  `b_11 = 11,371,224,649,624,590,232,653`,
  `R_step = 36 + 7 * b_11 = 79,598,572,547,372,131,628,607`,
  `C_guard = 40 + 7 * b_11 = 79,598,572,547,372,131,628,611`.

## Verification

- Offline `unshare -rn python3 -I -B run.py` (`178,146 B`, `<= 500,000 B`):
  - `controls`: passed (`N[0..14]`, `B_R[5]`, `delL/delR`, `ML1+ML3+skip`, `150` random `600`-letter paths)
  - `audit_closed_gap_engine`: passed bit-for-bit
  - `scalar_audit_2shape`: passed bit-for-bit (`A=3, 5, 6`)
  - Local `p 11`: `J4_sum = -725,940`, `max6 = +1028`
  - Certified read-only simultaneous two-shape Jacobi **sweep `10`**:
    - `vm0 = 0 >= 0`, `vs0 = +248,921,632` (`mean0 = +3.7088`), `range0 = (-18691, 10911)`
    - `vm1 = 0 >= 0`, `vs1 = +473,210,355` (`mean1 = +3.5257`), `range1 = (-18686, 10816)`
  - Peak RSS: `1,189,464 KiB` (`1161.6 MiB`, `886 MiB` below `2 GiB`)
  - Local APU wall/CPU: `1225.6s / 1216.4s` (down from `1333.1s` before L2 tiling & 11-pass optimization)
  - Sole stdout line: `{"interval": ["224/625", "1/2"]}` (exact match to `claim.json`)
