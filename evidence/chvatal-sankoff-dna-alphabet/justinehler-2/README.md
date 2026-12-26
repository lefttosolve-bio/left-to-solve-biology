# Certified Lower Bound on the Four-Letter Chvatal-Sankoff Constant (`gamma_4 >= 783219/1250000`)

This standalone submission certifies

$$\gamma_4 \ge \frac{783219}{1250000} = \frac{25063008}{40000000} = 0.6265752.$$

It strictly improves every merged and open lower bound on `chvatal-sankoff-dna-alphabet`:
- **`+4.42e-5`** (`+1,768 / 40,000,000`) over the prior open frontier `626531/1000000 = 0.626531` (`#1294`, `tanaeem-moosa-3`),
- **`+2.012e-4`** (`+8,048 / 40,000,000`) over `313187/500000 = 0.626374` (`#1291`, `semyonfox-1`),
- **`+6.563e-4`** (`+26,251 / 40,000,000`) over `25036757/40000000 = 0.625918925` (`#1045`, `mrcoven94-19`), and
- **`+9.551e-4`** over the problem target threshold `0.625620068` (`problems/chvatal-sankoff-dna-alphabet.json`).

The upper endpoint is left at the trivial rigorous upper bound `1` so this submission remains strictly self-contained and orthogonal to our independent upper-bound certificate `justinehler-1` (`#1309`).

## Credits

This submission builds directly on:
- **`#1294` (`tanaeem-moosa-3`)** — 27-bit packed transition indexing (`triple` + `last`), balanced-first alternative pool with `gap12`-filtered same-arm 2nd legal omissions, full-nibble `shorter()` fallback, and `int32` policy freeze.
- **`#1291` (`semyonfox-1`)** — expanded dictionary parameters, wider alternative thresholds, extended sweeps, and midpoint charge centering.
- **`#1045` (`mrcoven94-19`)** — the adaptive-reading two-arm corner invariant, single joint alphabet canonicalisation, multiplicative-tag `Compact` dictionary, alternative-destination pool, ignore-outcome policy, and exact signed `int64` drift verifier.

## What Changed vs `#1294` (`tanaeem-moosa-3`)

1. **Lossless 4-bit gain packing inside `last` (`uint16`)**:
   - Each packed action row uses 108 bits (`4 x 27`-bit destination indices) across `triple` (`uint32` x 3) and the low 12 bits of `last` (`uint16`). Packing the 4-bit per-letter gain mask into the unused top 4 bits of `last` stores destinations and gains together in 14 B/row, eliminating the separate `g` array (~89 MB), `halves`, `read_gains`, and sweep-16 gain expansion.
2. **Full `int32` precision for alternative-destination resolution + unbiased policy freeze**:
   - Freeing `g` provides memory headroom to widen potentials `V` from `int16` (`unit = 5,000`) to `int32` (`unit = 10^7`, `2000x` finer) at sweep 11 *before* resolving stored alternatives (`extra`) in exact `int32` precision at sweeps 13 and 17 (with an initial `int16` warm-up pass at sweep 5), then freeing `extra` before freezing the policy at sweep 22.
   - At sweep 22 (`freeze_it`), after updating balanced states `0..m-1`, the negative half-step shift `d_bal = min(0, v[db_root] - previous_root)` compensates for the Gauss-Seidel time offset between updated balanced destinations and previous-sweep unbalanced states during `skip` and `shorter()` freeze comparisons.
3. **Rebalanced dictionary scoring (`bbon_last = 0`, `w_ones = 6`, `w_dones = 6`, `w_rep = 1`)**:
   - Removing the round-20 balance bonus (`bbon = 0` at `it == depth - 1`, `bbon = 3` earlier) and rebalancing drop/repetition penalties retains higher-value unbalanced states prior to final-round balanced-child expansion while lowering the balanced-state fraction (`19.25%` vs `20.12%`).
   - With `lower_keys(14_500_000, 21, 38_600_000, 8_700_000)`, this yields **`75,664,730` states** (`14,562,351` balanced, `90,227,081` actions before freezing) inside the 2 GiB Docker memory cap.
4. **Cache-friendly exact lookups and sweeps (`<= 600 s` on 1 CPU / 2 GiB Docker)**:
   - `Compact(div=4)` packs `(start | min(width, 31) << 27)` directly into `ptr` (with exact overflow fallback via `ptr[home + 1] & 0x7FFFFFF`), eliminating the separate `widths` array and second DRAM cache miss, and runs 16K cache-chunked binary search inside `find()`.
   - `edges()` evaluates the priority-preferred arm first and queries the second arm lazily only when the preferred arm misses or the pair qualifies for the alternative pool (`bal`: cross-arm `< 2800`, same-arm `gap12 < 52`; `unbal` level 0: cross-arm `< 360 + 34 * (sizes - 13)`, `extra_cap = 53,000,000`).
   - Unbalanced projections are stored in a flat 3-byte `uint8` table (`proj_u8`), removing bit-unpacking overhead on pre-freeze sweeps, and value-iteration sweeps use L1/L2-friendly 8K column-sum gathers (`batch = 8192`) both pre-freeze and post-freeze.

## Soundness

All pruning weights, deletion rankings, alternative filters, `d_bal` freeze compensation, and value-iteration schedules affect only policy search before sweep 23, never certification soundness:
- Every transition in `options_one()` omits a letter strictly inside an arm's oldest zero-drop run, preserving the adaptive two-arm corner invariant.
- Ignoring a zero-gain outcome retains the current state with gain `0`, preserving the invariant.
- Every packed 27-bit index and 4-bit gain mask is exact, lossless, and range-checked with `check(...)`.
- The final pass (`final = (it == 56)`) evaluates `Q(s) - 4 V(s)` in exact signed `int64` with fixed `V` and one frozen legal action per state over all `75,664,730` states, using zero floating-point arithmetic, zero forbidden imports, and exiting `1` immediately under `python -O` / `-OO`.

## Comparison

| Quantity | `#1045` (`mrcoven94-19`) | `#1291` (`semyonfox-1`) | `#1294` (`tanaeem-moosa-3`) | This run (`justinehler-2`) |
| --- | ---: | ---: | ---: | ---: |
| Lower bound | `25036757/40000000` (`0.625918925`) | `313187/500000` (`0.626374000`) | `626531/1000000` (`0.626531000`) | **`783219/1250000` (`0.626575200`)** |
| States | 45,817,597 | 65,704,891 | 74,163,566 | **75,664,730** |
| Balanced states | 9,246,636 | 13,180,001 | 14,925,049 | **14,562,351** |
| Actions before freezing | 55,064,233 | 78,884,892 | 89,088,615 | **90,227,081** |
| Stored alternatives | 16,106,579 | 52,799,982 | 60,000,000 | **53,000,000** |
| Ignored outcomes | 437,929 (`int16`) | 542,058 (`int16`) | 684,691 (`int32`) | **796,065 (`int32`)** |
| Final drift numerators / `40,000,000` | `25,036,757 .. 25,037,024` | `25,054,960 .. 25,055,248` | `25,061,240 .. 25,061,282` | **`25,063,008 .. 25,063,186`** (gap `178`) |
| Peak RSS (Linux, Docker 2 GiB) | 1,047,980 KiB | 1,590,840 KiB | 1,908,136 KiB | **2,009,776 KiB** (`1.917 GiB`) |
| `run.py` size | ~485 KB | 485,646 B | 49,151 B | **47,050 B** |

## Reproduction

```bash
python3 -I tools/biology_evidence_check.py --author justinehler --problem chvatal-sankoff-dna-alphabet \
  evidence/chvatal-sankoff-dna-alphabet/justinehler-2/run.py \
  evidence/chvatal-sankoff-dna-alphabet/justinehler-2/claim.json \
  evidence/chvatal-sankoff-dna-alphabet/justinehler-2/README.md

bash tools/biology_run.sh evidence/chvatal-sankoff-dna-alphabet/justinehler-2 problems/chvatal-sankoff-dna-alphabet.json
```
