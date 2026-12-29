# Certified Lower Bound on the Four-Letter Chvatal-Sankoff Constant (`gamma_4 >= 626531/1000000`)

This standalone submission certifies

$$\gamma_4 \ge \frac{626531}{1000000} = 0.626531.$$

It improves the previous open lower bound `313187/500000 = 0.626374` (`#1291`, `semyonfox-1`) by **`+1.57e-4`** (`+6,280 / 40,000,000` in the exact final drift numerator) and `25036757/40000000 = 0.625918925` (`#1045`, `mrcoven94-19`) by **`+6.12e-4`** (`+24,483 / 40,000,000`). The upper endpoint is left at the trivial `1` because our separate upper-bound certificate `tanaeem-moosa-2` (`#1286`, `1681546451/2500000000 = 0.6726185804`) already holds the leading upper bound independently.

## Credits

This submission builds directly on:
- **`#1291` (`semyonfox-1`)** — larger dictionary, wider alternative thresholds, extended sweeps, and centering adjustments on the `mrcoven94-19` verifier.
- **`#1045` (`mrcoven94-19`)** — the underlying adaptive-reading arm invariant, joint canonicalisation, compact multiplicative-tag dictionary, alternative-destination pool, ignore-outcome policy, and exact signed `int64` drift verifier.

## What Changed vs `#1291` (`semyonfox-1`)

1. **Removed unused upper-bound `COVER` certificate** (`485,646 B -> 49,151 B`), reducing file size by 10x and freeing memory/time for the lower-bound verifier.
2. **27-bit state indexing (`n < 2^27`, `m < 2^24`)**:
   - `triple` (`uint32` × 3) + `last` (`uint16`) pack four 27-bit destinations in 14 B/row via a lossless `5 + 5 + 5 + 12` bit split for the fourth column.
   - `Compact` keeps `div=10` and stores bucket widths in a separate `uint8` array (`widths < 256`), avoiding any 5-bit width overflow risk while keeping `ptr` compact.
   - `extra` packs a 5-bit delta gap (`gaps >= 32` stored in `large`/`high`) plus a 27-bit destination index in each `uint32`.
   - Dictionary parameters raised to `lower_keys(13_500_000, 21, 30_600_000, 8_500_000)`, yielding **`74,163,566` states** (`14,925,049` balanced, `89,088,615` actions before freezing).
3. **Balanced-first alternative pool with same-arm 2nd-best legal omissions**:
   - `options()` now returns both the 1st and 2nd distinct legal zero-run omissions (`t1`, `t2`) per eligible arm and letter.
   - Balanced states are processed before unbalanced states so all close balanced cross-arm and same-arm alternatives are stored before the `60,000,000`-entry `Pool` cap can be reached.
   - Same-arm alternatives are filtered by `gap12` (the 5-step continuation score gap between the 1st and 2nd omission in `make_plans()`): `gap12 < 40` for balanced states, `gap12 < 2` (`level == 0` only) for unbalanced states. Cross-arm thresholds are `2560` (balanced) and `480 + 45 * (sizes - 13)` (unbalanced).
4. **Full-nibble `shorter()` fallback**: loops through all legal omission nibbles of `plan` before falling back to `small()` / `db.root`.
5. **High-precision `int32` policy freeze at sweep 28**:
   - Values are widened to `int32` (`unit = 10^7`, `2000x` finer than `int16`) at sweep 19 (after `extra` is freed at sweep 16) while retaining `triple`, `last`, and `proj` (with `g` as a 4-bit gain mask).
   - At sweep 28, ignore-outcome skipping, balanced read-order selection (`row1` vs `row2`), and unbalanced `shorter()` projection are all frozen in full `int32` precision (`684,691` ignored outcomes).
   - At sweep 29, `proj` is freed and `triple`/`last` expand in place into `windows` (`n x 4 int32`), followed by centering adjustments at sweeps `(40, 46, 51, 56, 60, 62, 63)` and exact signed `int64` final verification at sweep 64.

## Soundness

All changes affect only state-space size, packed index width (exact, lossless, unit-checked with `check(...)`), and policy search / tie-breaking before sweep 29:
- Every transition in `options()` (including the 2nd legal omission) deletes a letter strictly inside an oldest zero-drop run, preserving the arm invariant.
- Ignoring a zero-gain outcome retains the current state with gain 0, preserving the arm invariant.
- `final = (it == 64)` evaluates `Q(s) - 4 V(s)` in exact signed `int64` with fixed `V` and one frozen legal action per state over all `74,163,566` states, with no `float`, `pickle`, or forbidden imports, and exits `1` under `python -O` / `-OO`.

## Comparison

| Quantity | `#1045` (`mrcoven94-19`) | `#1291` (`semyonfox-1`) | This run (`tanaeem-moosa-3`) |
| --- | ---: | ---: | ---: |
| Lower bound | `25036757/40000000` (`0.625918925`) | `313187/500000` (`0.626374000`) | **`626531/1000000` (`0.626531000`)** |
| States | 45,817,597 | 65,704,891 | **74,163,566** |
| Balanced states | 9,246,636 | 13,180,001 | **14,925,049** |
| Actions before freezing | 55,064,233 | 78,884,892 | **89,088,615** |
| Stored alternatives | 16,106,579 | 52,799,982 | **60,000,000** |
| Ignored outcomes | 437,929 (`int16` sw 12) | 542,058 (`int16` sw 12) | **684,691 (`int32` sw 28)** |
| Final drift numerators / `40,000,000` | `25,036,757 .. 25,037,024` | `25,054,960 .. 25,055,248` | **`25,061,240 .. 25,061,282`** (gap `42`) |
| Peak RSS (Linux) | 1,047,980 KiB | 1,590,840 KiB | **1,908,136 KiB** (`1.820 GiB` / `1.954 GB`) |
| `run.py` size | ~485 KB | 485,646 B | **49,151 B** |

Verified locally under `unshare -rn python -I -B run.py` (`653.5s` wall on local host; estimated `~418s` in unloaded CI runner).
