# S100a research note: independent 5-thread C++20/AVX-512 verification of S100a = 48 across all of Z^2

**Status:** notes-only independent computational verification (NOT a 1-CPU 600 s CI-certified enclosure; no `claim.json` or settlement is claimed).

This note reports an independent, zero-hit (`found = 0`) exhaustive search of all `S100a` hydrophobic cores with half-perimeter `p(H) = 71 - C <= 22` (`C >= 49`) across **all of `Z^2`**, including:
- disconnected `K = H union Q` (`0/813` `>=3`-component partitions + `25/63` surviving 2-component bipartitions),
- connected `K` with `min(W, H) <= 9, max(W, H) <= 14` (all empty interior rows and columns),
- connected `K` in all tall boxes `min(W, H) <= 9, max(W, H) >= 15, W + H <= 22, W * H >= 55` (both `e_c = 0` and `e_c >= 1`), and
- connected `K` in all wide boxes `10 <= W <= H, W + H <= 22` (`11x11, 10x12, 10x11, 10x10`, covering **all four** `(e_r, e_c)` quadrants: `(0,0)`, `(>=1,0)`, `(0,>=1)`, and `(>=1,>=1)`).

Combined with the known 48-contact witness `WALK48` (`mrcoven94`, #472), this independently supports `max C(S100a) = 48` (min energy `-48`).

## Credit and relation to prior work

- Explicit 48-contact witness `WALK48` (`C = 48`): `mrcoven94` (#472).
- Prior C++17 / OpenMP / AVX-512 computational verification of `S100a = 48` (`p(H) <= 22`, connected `H union Q` with `W <= 10`, `446,006,231,418` row paths, `32.8 min` on 9 threads, which explicitly invited independent replication): `bigdog69-lab` (#775).
- 1-CPU Python/NumPy exclusion of disconnected `K`, short sides `<= 5`, and long sides `>= 15`: `Moishepinto-1` (#1344).
- 1-CPU Python/NumPy certified enclosure `S100a in [48, 49]` (`p(H) <= 21` globally): `Magicalliuning-1` (#1476).
- 1-CPU Python/NumPy `K`-complement note (`8x8`, `6x11`, and `p(K) in {21, 22}` of `6x12` and `7x10`): `Magicalliuning-2` (#1482).
- **This note (`Magicalliuning-3`):** independent C++20/AVX-512 codebase (different `SeamStore` + `U-DP` + fused 256-bit `test_H_avx256` pipeline, 5 threads on AMD Ryzen 9 7950X3D) covering **all of `Z^2`** including `11x11`, tall boxes `H >= 15`, empty interior rows (`e_r >= 1`), **empty interior columns (`e_c >= 1`, where `10x12 em=0x002` alone had `200,849,370` valid boards and `10x11 em=0x002` had `7,747,461` boxes)**, and disconnected `K`.

## Complete case partition of `Z^2` for `S100a` `p(H) <= 22`

Sequence: `S100a = PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH` (`N = 100`, `|H| = 55` with `28E/27O`, `Q = [7, 18, 24, 37, 43, 54, 57, 86, 97]` with `4E/5O`, `39` sequence `HH` edges). For any self-avoiding fold, `p(H) = 71 - C`, so `C >= 49 <=> p(H) <= 22`.

Let `K = H union Q` be the induced subgraph of `Z^2` on `H union Q`.

### Case 1: `K` is disconnected (`>= 2` connected components)

All `H` and `Q` residues lie in 7 contiguous `H/Q` sequence blocks: `B0=[6..9]`, `B1=[15..26]`, `B2=[31..32]`, `B3=[35..64]`, `B4=[76..82]`, `B5=[85..89]`, `B6=[96..99]`. Each block is connected in `K`, and no two blocks are adjacent in sequence, so every connected component of `K` is a union of blocks and `p(H) = sum_j p(H_j)`.

For any subset `S` of blocks, `p(H_S) >= p_min(S)` using:
- `p(H_S) >= W_S + H_S >= ceil(2*sqrt(W_S * H_S)) >= ceil(2*sqrt(|H_S| + |Q_S|))` (every `q in Q_S` has `deg_{H_S}(q) >= 2`, so `q` lies inside the axis-aligned bounding box of `H_S`),
- exact small-component bounds (`|H_S|=2, |Q_S|=0 => p>=3`; `|H_S|=3, |Q_S|=1 => p>=4`), and
- parity boundary half-edge bounds (`b_E - b_O = 4(e_S - o_S)`, `b_E >= 2 q_O + p_E`, `b_O >= 2 q_E + p_O`, `p(H_S) = (b_E + b_O)/2`).

Of all `Bell(7) = 877` set partitions of `{B0..B6}`:
- `>= 3` components: **`0 / 813`** satisfy `sum p_min <= 22`.
- `2` components `(S1, S2)` with `|H1| >= |H2|`: **`25 / 63`** bipartitions satisfy `p_min(S1) + p_min(S2) <= 22`. All 25 satisfy `p1max = 22 - p_min(S2) <= 19` and `3*(p1max - 3) < |H1|`, so `min(W1, H1) <= 9` and `max(W1, H1) <= p1max - 4 <= 15`. All 25 were exhaustively checked by `s100a_disc25.cpp` (`23/25` killed at the `U-DP` root, `mask=126` 0 leaves, `mask=123` 47 leaves / 0 survivors).

### Case 2: `K` is connected

Let `[0..W-1] x [0..H-1]` be the tight axis-aligned bounding box of `H`, with `e_r` empty interior rows and `e_c` empty interior columns. Because every `q in Q` has `deg_H(q) >= 2`:
- no two consecutive rows (resp. columns) can be empty;
- every empty interior row `r` has `s_r >= 1` column `c` with `(r-1, c) in H, (r, c) not in H, (r+1, c) in H` (contributing `s_r` distinct breaks to vertical runs `ec_tot`);
- symmetrically, every empty interior column `c` has `s_c >= 1` row `r` with `(r, c-1) in H, (r, c) not in H, (r, c+1) in H` (contributing `s_c` distinct breaks to horizontal runs `er_tot`).

Hence the exact semi-perimeter identity holds:
```
p(H) = W + H + (er_tot - e_c) + (ec_tot - e_r) >= W + H,
```
with both `er_tot - e_c >= 0` and `ec_tot - e_r >= 0`. Therefore `W + H <= 22` and `W * H >= 55`. Orienting by 90-degree rotation partitions all possible boxes cleanly:

1. **`min(W, H) <= 9` and `max(W, H) <= 14`** (all `e_r >= 0, e_c >= 0`): rotated so `W <= 9, H <= 14` and verified by `s100a_p22_avx.cpp` + `test_h_avx.hpp` (`col_or == FW` is NOT required; width `bw = BW10[col] <= 9` allows empty interior columns, and `rv9(x) = rv_bw(x) * 2^(9-bw) >= rv_bw(x) >= x` preserves all canonical bottom halves).
2. **`min(W, H) <= 9` and `max(W, H) >= 15`** (`7x15, 6x16, 6x15, 5x17, 5x16, 5x15, 4x18, 4x17, 4x16, 4x15, 3x19`):
   - `e_c = 0, e_r >= 0`: verified by `s100a_empty_tall_udp.cpp`.
   - `e_c >= 1, e_r >= 0`: for any non-empty empty-column mask `em` splitting the box into column strips of widths `w_i`, the strip non-empty row heights satisfy `sum_i h_i <= (H - min_e_r) + e_c + max_er` (`max_er = 22 - (W + H)`), because `er_tot <= e_c + max_er`. For all `W <= 5, H >= 15`, max achievable `|H| < 55`. The remaining 4 canonical masks (`7x15: 0x002, 0x004`; `6x16: 0x002`; `6x15: 0x002`) were verified by `s100a_empty_cols_tall.cpp`.
3. **`10 <= W, H` and `W + H <= 22`** (`11x11, 10x12, 10x11, 10x10` up to 90-degree rotation):
   - `(e_r = 0, e_c = 0)`: all four verified by `s100a_w10_11_seam.cpp`.
   - `(e_r >= 1, e_c = 0)`: `11x11, 10x12` by `s100a_empty_tall_udp.cpp`; `10x11, 10x10` by `s100a_empty_seam.cpp`.
   - `(e_r = 0, e_c >= 1)`: for symmetric boxes `11x11` and `10x10`, covered by 90-degree rotation of `(e_r >= 1, e_c = 0)`; for `10x12` (9 canon `em` masks) and `10x11` (9 canon `em` masks), covered by `s100a_empty_cols.cpp` and `s100a_empty_cols_seam.cpp` respectively (both running `e_r >= 0`).
   - `(e_r >= 1, e_c >= 1)`: `11x11` (10 canon `em` masks) by `s100a_empty_cols.cpp`; `10x12` and `10x11` already included in `e_r >= 0` above; `10x10` (6 canon `em` masks) by `s100a_empty_cols_seam.cpp`.

For asymmetric `em` (`em < rev_w(em, W)`), horizontal mirroring was disabled in `U-DP` state canonicalization, `gen_side`, and pairing; for square boxes with `(e_r >= 1, e_c >= 1)`, the `Var(r) >= Var(c)` transpose filter was disabled because `em` is only canonicalized on columns.

## Measured results (AMD Ryzen 9 7950X3D, `g++ -O3 -march=native -std=c++20 -fopenmp`, max 5 threads)

| Stratum / Box | Binary | Pairs or Boards | `packed` | `box` | `tier01` | `filt` | `found` | Wall (s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `W<=9, H<=14` (all `e_r, e_c >= 0`, 240/240 buckets) | `s100a_p22_avx` | 124,239,468,049 pairs | 25,924,188,206 | 15,039,476,354 | 6,122,583,288 | 769,753,233 | 0 | 2,987.97 |
| `11x11 [e_r=0, e_c=0]` | `s100a_w10_11_seam` | 11,548,161,081 pairs | 2,555,606,365 | 165,255,060 | 54,197,792 | 7,925,067 | 0 | 67.34 |
| `10x12 [e_r=0, e_c=0]` | `s100a_w10_11_seam` | 7,772,472,585 pairs | 1,335,872,085 | 207,823,321 | 8,438,524 | 1,022,563 | 0 | 38.54 |
| `10x11 [e_r=0, e_c=0]` | `s100a_w10_11_seam` | 39,129,128,939 pairs | 7,998,939,383 | 1,665,385,889 | 523,394,434 | 52,899,682 | 0 | 316.19 |
| `10x10 [e_r=0, e_c=0]` | `s100a_w10_11_seam` | 98,982,451,044 pairs | 20,820,469,691 | 3,445,092,713 | 1,337,510,509 | 127,828,607 | 0 | 859.48 |
| `10x11 [e_r>=1, s_r>=1, e_c=0]` | `s100a_empty_seam` | 39,892,936,005 pairs | 8,014,866,097 | 8,866,893 | 260,625 | 11 | 0 | 129.91 |
| `10x10 [e_r>=1, s_r>=1, e_c=0]` | `s100a_empty_seam` | 99,792,584,457 pairs | 20,837,601,457 | 803,112 | 55,884 | 258 | 0 | 320.13 |
| `11x11 [e_r>=1, s_r>=1, e_c=0]` | `s100a_empty_tall_udp` | 36,590,454 boards | - | 36,590,454 | 35,404 | 0 | 0 | 218.56 |
| `10x12 [e_r>=1, s_r>=1, e_c=0]` | `s100a_empty_tall_udp` | 403,959,618 boards | - | 403,959,618 | 704,970 | 62 | 0 | 219.46 |
| `7x15 [all, e_c=0]` | `s100a_empty_tall_udp` | 117,591,182 boards | - | 117,591,182 | 7,090,366 | 957,396 | 0 | 41.51 |
| `6x16 [all, e_c=0]` | `s100a_empty_tall_udp` | 5,155,298 boards | - | 5,155,298 | 131,102 | 12,266 | 0 | 2.04 |
| `6x15 [all, e_c=0]` | `s100a_empty_tall_udp` | 136,448,537 boards | - | 136,448,537 | 10,944,281 | 1,748,797 | 0 | 49.14 |
| `5x17 [all, e_c=0]` | `s100a_empty_tall_udp` | 3,062 boards | - | 3,062 | 0 | 0 | 0 | 0.03 |
| `5x16 [all, e_c=0]` | `s100a_empty_tall_udp` | 1,395,570 boards | - | 1,395,570 | 34,682 | 1,768 | 0 | 0.63 |
| `5x15 [all, e_c=0]` | `s100a_empty_tall_udp` | 10,384,479 boards | - | 10,384,479 | 764,411 | 106,453 | 0 | 3.07 |
| `4x18, 4x17, 4x16, 4x15, 3x19 [all, e_c=0]` | `s100a_empty_tall_udp` | U-DP root (`U=63>27`) | - | 0 | 0 | 0 | 0 | 0.00 |
| `11x11 [e_c>=1, e_r>=1]` (10 masks) | `s100a_empty_cols` | 0 boards | - | 0 | 0 | 0 | 0 | 40.09 |
| `10x12 [e_c>=1, e_r>=0]` (9 masks) | `s100a_empty_cols` | 208,391,776 boards | - | 208,391,776 | 263,902 | 4 | 0 | 68.79 |
| `7x15, 6x16, 6x15 [e_c>=1, e_r>=0]` (4 masks) | `s100a_empty_cols_tall` | 25,092 boards | - | 25,092 | 0 | 0 | 0 | 0.13 |
| `10x11 [e_c>=1, e_r>=0]` (9 masks) | `s100a_empty_cols_seam` | 8,616,521,801 pairs | - | 7,971,919 | 229,346 | 10 | 0 | 67.13 |
| `10x10 [e_c>=1, e_r>=1]` (6 masks) | `s100a_empty_cols_seam` | 11,614,069,806 pairs | - | 10 | 0 | 0 | 0 | 128.77 |
| Disconnected `K` (`25/63` bipartitions) | `s100a_disc25` | 23 root-killed; 47 leaves | - | 47 | - | 0 surv | 0 | 1.83 |

Notes on specific runs:
- `s100a_p22_avx.cpp` checkpoint (`p22_w9_avx.ckpt`) was audited for exactly 240 unique buckets whose sums match the table row verbatim (`SeamStore` build `6.33 s`, `33,391,650` halves, thread-sum phases: `load=6.09s proj=9.54s score=364.57s pair_only+box+avx=14520.58s`).
- `s100a_empty_cols_seam.cpp` total across all 15 masks (`10x11 + 10x10`): `pairs=20,230,591,607, box=7,971,929, t01=229,346, filt=10, found=0, dt=196.06s` (the `10x11` and `10x10` per-mask sums are `67.13s` and `128.77s`, total `195.90s` — matching `196.06s`!).
- `s100a_empty_cols_tall.cpp` (`sha256: d4209e794dc70e6614c27f070ca82472faea5d164f11de2be9d1fab78c199809`, `34,029` bytes) differs from `s100a_empty_cols.cpp` only by removing the first 4 entries (`11x11, 10x12, 10x11, 10x10`) from `specs[]`.
- Non-zero empty-column strata: `10x12 em=0x002` produced `200,849,370` boards (`t01=263,592, filt=4`), `10x12 em=0x004` produced `7,538,076` (`t01=310`), `10x12 em=0x008` produced `4,330`; `7x15 em=0x002` produced `25,092`; `10x11 em=0x002` produced `7,747,461` boxes (`t01=224,179, filt=10`), `10x11 em=0x004` produced `218,919` (`t01=5,072`), `10x11 em=0x008` produced `5,539` (`t01=95`); `10x10 em=0x002` produced `10` boxes (`t01=0`).
- `s100a_disc25.cpp`: `mask=126` (`a=52, Q=(4,4), p<=18, p2>=4`) gave `leaves=0, surv=0, dt=0.14s`; `mask=123` (`a=53, Q=(4,5), p<=19, p2>=3`) gave `leaves=47, surv=0, dt=0.36s`; the other 23 surviving bipartitions were killed at the `U-DP` root.

## Controls and bugs caught during adversarial audit

1. **Positive controls (`WALK48`, `C = 48`, bounding box `8x12`, `p = 23`):**
   - `test_h_avx.hpp` (`test_H_avx256`) and `test_H_b256` recover verified `C = 48` walks on startup in every solver binary.
   - `ExactBoxSolver` end-to-end positive control (`s100a_w10_11_seam.cpp` patched to `P_MAX=23`, `8x12`, `min_c=48`, endpoints restricted to `canon(r0)=0x04, canon(r11)=0x12` plus `^1` decoys): ran the full `SeamStore + U-DP + score_one_half + AVX-512 + test_H_avx256` pipeline and recovered **4 distinct `C = 48` folds** (e.g., `RRRRRRRULLLLURRRRRULLUURDRRULUUURULLULDDRDDLULUULDDLLDRDDRUURDDDLLLLLLURRUUUURRULLLURURDRUURRRDLLDR`).
   - `s100a_disc25.cpp` positive control (`m=127, p1max=23`): `check_S1_necessary` accepts `WALK48` and its vertical/horizontal flips (`rsn=-1`), and a full row-by-row `W=8, P=23` `U-DP` trace passes (`root=481320, U[9]=16<=27`, ending at `n=0, d=0, q=13, i=26`).
2. **Parity and differential cross-checks:**
   - `s100a_p22_avx.cpp` at `PMAX=21` reproduced exact `Magicalliuning-1` (#1476) parity (`pairs=6,325,279,793, packed=168,706,912, box=53,462,212, tier01=4,664,951, filt=256,167, 17.52s`).
   - Differential check across all 208 buckets / **`53,462,212` boxes** of `PMAX=21` found **0 real discrepancies** between `test_H_avx256` and `B256` (`u1..u9`).
   - Toy exactness test of `s100a_empty_cols` `er_net / ov_seen / ec_ex / p` pruning against unpruned brute force (`W=5, H=6, em=0b100, N=12, P=11`): `pruned=232 == unpruned=232`.
3. **Real defects caught and fixed before reporting:**
   - Early `s100a_p22_fast.cpp` had a typo `nb0(H9)` instead of `nb0(H8)` inside `tier01_rows16` (caught by `diff_avx`). Production `s100a_p22_avx.cpp` used `test_h_avx.hpp`, which has the correct `g.nb(H8)` and passed the full `53.5M`-box differential check.
   - `s100a_disc25.cpp` originally counted `sp.u_e/sp.u_o` using `kd == 2` (`tq && !tr`) instead of `kd == 4` (`tq && tr`, matching `U = (Nm & ~Y) & npo`), caught by `posctrl_disc25` (`rsn=7`). Fixed (`kd == 4`), re-verified on `WALK48`, and re-run across all `25/63` bipartitions (`disc25_v2.log`).
   - First-principles audit of `p(H) = W + H + (er_tot - e_c) + (ec_tot - e_r)` caught that `s100a_w10_11_seam.cpp`, `s100a_empty_seam.cpp`, and `s100a_empty_tall_udp.cpp` enforced `col_or == FW` (`e_c = 0`), missing `e_c >= 1, s_c >= 1` configurations in `11x11, 10x12, 10x11, 10x10, 7x15, 6x16, 6x15`. Closed completely by `s100a_empty_cols.cpp`, `s100a_empty_cols_tall.cpp`, and `s100a_empty_cols_seam.cpp` (confirming `208.4M` real `10x12` boards and `7.97M` real `10x11/10x10` boxes, all `found = 0`).

## Limitations

- This is a multi-threaded C++20/AVX-512 verification (~92.8 min total wall time across the reported runs) outside the repository's 1-CPU 600 s Python CI sandbox, so it is submitted strictly as a **notes-only** replication report. A single-core 600 s Python certificate for `S100a = 48` remains open.
- As in any large unformalized C++ verification, full formal soundness (e.g., Lean 4) is not claimed.

## Exact source inventory

| File | Bytes | SHA-256 | Role |
|---|---:|---|---|
| `s100a_p22_avx.cpp` | `79,737` | `7b76549eeb5ac9149f1092f5485f1810ed441524d773a16e57da4878a77e11b1` | Connected `K`, `min(W,H)<=9, max(W,H)<=14` (all `e_r>=0, e_c>=0`) |
| `test_h_avx.hpp` | `23,953` | `684f29dee8dfe4f369bee8b840a115f156000b89e6c4a5085a536ff4f3d57e0c` | Fused 256-bit AVX-512BW+VL `tier01 + prop + dfs` (`W<=11, H<=14`) |
| `s100a_w10_11_seam.cpp` | `43,093` | `bf4c25fab2e8f2814230b018e078af3bb29d49fae7674e3b4ebd0af0e8797b2f` | Connected `K`, `11x11, 10x12, 10x11, 10x10` (`e_r=0, e_c=0`) |
| `s100a_empty_seam.cpp` | `44,864` | `e418bb9e888e5a24b213a08751020d9be237ade8ad2c6c28403f7bda496ba236` | Connected `K`, `10x11, 10x10` (`e_r>=1, s_r>=1, e_c=0`) |
| `s100a_empty_tall_udp.cpp` | `30,993` | `088c124a786f90b308c4f1fe70a6bf3551227a1cb9bd7e267bbb62da30d30b8b` | Connected `K`, `7x15..3x19` (`e_c=0`) & `11x11, 10x12` (`e_r>=1, s_r>=1, e_c=0`) |
| `s100a_disc25.cpp` | `19,493` | `c1d5f9bc55deee1f60795452b20ce06496fa965a27742acdee9f5e5e87e9daa9` | Disconnected `K` (`25/63` surviving 2-component bipartitions, `kd==4` fixed) |
| `s100a_empty_cols.cpp` | `34,254` | `dfb56e625dc550428099643cbc17feee492bea5bdf648a88b7cfdd3b2951a960` | Connected `K`, `e_c>=1, s_c>=1`: `11x11 [e_r>=1]` & `10x12 [e_r>=0]` (4-line subset `s100a_empty_cols_tall.cpp` ran `7x15, 6x16, 6x15`) |
| `s100a_empty_cols_seam.cpp` | `46,318` | `aca5c14d2f4949991b34bfa05e22c4c54bfd68bf68a156648cff75e87a62ffc1` | Connected `K`, `e_c>=1, s_c>=1`: `10x11 [e_r>=0]` & `10x10 [e_r>=1]` |

Compile with `g++ -O3 -march=native -std=c++20 -fopenmp <file>.cpp -o <bin>` on an x86-64 CPU supporting AVX-512F/BW/DQ/VL/VPOPCNTDQ (note `s100a_p22_avx.cpp`, `s100a_w10_11_seam.cpp`, `s100a_empty_seam.cpp`, and `s100a_empty_cols_seam.cpp` `#include "test_h_avx.hpp"` in the same directory).

## Full source code

### `s100a_p22_avx.cpp` (`sha256: 7b76549eeb5ac9149f1092f5485f1810ed441524d773a16e57da4878a77e11b1`)

```cpp
// Fast, checkpointed, telemetry-rich C++20/OpenMP-5/AVX-512 verifier for S100a p(H) <= PMAX.
// Key optimizations over s100a_p22_part1.cpp:
//   1. Row-native u16[16] tier01_rows16() replaces B256 + per-board GridGeom::init (5-15x faster box filter!).
//   2. Static cached GridGeom G_CACHE[13][19] (zero bit-loop init per surviving board).
//   3. Per-bucket + intra-bucket progress logging (pairs/packed/box/filt/phases) + persistent checkpoint file.
//   4. Exact PMAX=21 parity self-check mode + positive WALK48 control on BOTH tier01_rows16 and full solver.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <immintrin.h>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;
using i16 = int16_t;
using i32 = int32_t;
using i64 = int64_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
static const char *WALK48 =
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU";

constexpr int N_LEN = 100;
constexpr int N_H = 55;
constexpr int SLOTS = 16;
constexpr u32 REQ_ALL30 = (1u << 30) - 1u;
constexpr u64 MASK64 = []() constexpr {
    u64 m = 0;
    for (int i = 0; i < 10; i++) m |= 32ULL << (6 * i);
    return m;
}();

static int G_KIND[N_LEN];
static bool G_EXACT[N_LEN], G_NO_STAY[N_LEN], G_FWD_NS[N_LEN], G_BWD_NS[N_LEN];
static vector<int> G_MARKED, G_NE, G_NO, G_QE, G_QO, G_RE, G_RO;
static u16 REV10[1024];
static u8 BW10[1024], PC10[1024];

static inline u64 now_ns() {
    return (u64)chrono::duration_cast<chrono::nanoseconds>(chrono::steady_clock::now().time_since_epoch()).count();
}

struct B256 {
    u64 w[4];
    inline B256() { w[0] = w[1] = w[2] = w[3] = 0; }
    inline B256(u64 a, u64 b, u64 c, u64 d) { w[0] = a; w[1] = b; w[2] = c; w[3] = d; }
    inline bool any() const { return (w[0] | w[1] | w[2] | w[3]) != 0; }
    inline int pc() const { return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) + __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]); }
    inline void set_bit(int b) { w[b >> 6] |= 1ULL << (b & 63); }
    inline int ctz() const {
        if (w[0]) return __builtin_ctzll(w[0]);
        if (w[1]) return 64 + __builtin_ctzll(w[1]);
        if (w[2]) return 128 + __builtin_ctzll(w[2]);
        return 192 + __builtin_ctzll(w[3]);
    }
    inline B256 pop_lsb_bit() {
        B256 r;
        if (w[0]) { r.w[0] = w[0] & -w[0]; w[0] ^= r.w[0]; return r; }
        if (w[1]) { r.w[1] = w[1] & -w[1]; w[1] ^= r.w[1]; return r; }
        if (w[2]) { r.w[2] = w[2] & -w[2]; w[2] ^= r.w[2]; return r; }
        r.w[3] = w[3] & -w[3]; w[3] ^= r.w[3]; return r;
    }
    inline bool single() const { return pc() == 1; }
    inline bool operator==(const B256 &o) const { return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2] && w[3] == o.w[3]; }
    inline bool operator!=(const B256 &o) const { return !(*this == o); }
    inline B256 operator&(const B256 &o) const { return {w[0] & o.w[0], w[1] & o.w[1], w[2] & o.w[2], w[3] & o.w[3]}; }
    inline B256 operator|(const B256 &o) const { return {w[0] | o.w[0], w[1] | o.w[1], w[2] | o.w[2], w[3] | o.w[3]}; }
    inline B256 operator^(const B256 &o) const { return {w[0] ^ o.w[0], w[1] ^ o.w[1], w[2] ^ o.w[2], w[3] ^ o.w[3]}; }
    inline B256 andnot(const B256 &o) const { return {w[0] & ~o.w[0], w[1] & ~o.w[1], w[2] & ~o.w[2], w[3] & ~o.w[3]}; }
    inline B256 &operator&=(const B256 &o) { w[0] &= o.w[0]; w[1] &= o.w[1]; w[2] &= o.w[2]; w[3] &= o.w[3]; return *this; }
    inline B256 &operator|=(const B256 &o) { w[0] |= o.w[0]; w[1] |= o.w[1]; w[2] |= o.w[2]; w[3] |= o.w[3]; return *this; }
};

struct GridGeom {
    int W, H, PAD, S, HT, BITS;
    B256 all, no_l, no_r, ep_base, op_base, bx, ex;
    void init(int W_, int H_, int PAD_ = 1) {
        W = W_; H = H_; PAD = PAD_; S = W + 2 * PAD; HT = H + 2 * PAD; BITS = S * HT;
        assert(BITS <= 256 && S <= 16);
        all = no_l = no_r = ep_base = bx = B256();
        for (int r = 0; r < HT; r++)
            for (int c = 0; c < S; c++) {
                int b = r * S + c; all.set_bit(b);
                if (c > 0) no_l.set_bit(b);
                if (c < S - 1) no_r.set_bit(b);
                if (((r + c) & 1) == 0) ep_base.set_bit(b);
                if (r >= PAD && r < PAD + H && c >= PAD && c < PAD + W) bx.set_bit(b);
            }
        op_base = all ^ ep_base; ex = all.andnot(bx);
    }
    inline B256 left(const B256 &x0) const {
        B256 x = x0 & no_l;
        return {(x.w[0] >> 1) | (x.w[1] << 63), (x.w[1] >> 1) | (x.w[2] << 63), (x.w[2] >> 1) | (x.w[3] << 63), x.w[3] >> 1};
    }
    inline B256 right(const B256 &x0) const {
        B256 x = x0 & no_r;
        return {x.w[0] << 1, (x.w[1] << 1) | (x.w[0] >> 63), (x.w[2] << 1) | (x.w[1] >> 63), (x.w[3] << 1) | (x.w[2] >> 63)};
    }
    inline B256 up(const B256 &x) const {
        int lsh = 64 - S;
        return {(x.w[0] >> S) | (x.w[1] << lsh), (x.w[1] >> S) | (x.w[2] << lsh), (x.w[2] >> S) | (x.w[3] << lsh), x.w[3] >> S};
    }
    inline B256 down(const B256 &x) const {
        int rsh = 64 - S;
        return {(x.w[0] << S) & all.w[0], ((x.w[1] << S) | (x.w[0] >> rsh)) & all.w[1],
                ((x.w[2] << S) | (x.w[1] >> rsh)) & all.w[2], ((x.w[3] << S) | (x.w[2] >> rsh)) & all.w[3]};
    }
    inline B256 nb(const B256 &x) const { return left(x) | right(x) | up(x) | down(x); }
    inline B256 nb_f(const B256 &x) const { return nb(x) | (x & ex); }
    inline void deg(const B256 &x, B256 &d2, B256 &d3, B256 &d4) const {
        B256 l = left(x), r = right(x), u = up(x), d = down(x);
        B256 lr = l & r, ud = u & d, LR = l | r, UD = u | d;
        d2 = lr | ud | (LR & UD); d3 = (lr & UD) | (ud & LR); d4 = lr & ud;
    }
    inline B256 two(const B256 &x) const {
        B256 l = left(x), r = right(x), u = up(x), d = down(x);
        return (l & r) | (u & d) | ((l | r) & (u | d));
    }
};

static GridGeom G_CACHE[13][19]; // [W][H] with PAD=1

static void init_globals() {
    bool is_q[N_LEN] = {};
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') is_q[i] = true;
    int ns[] = {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95};
    for (int x : ns) G_NO_STAY[x] = true;
    for (int i = 0; i < N_LEN; i++) {
        if (S100A[i] == 'P') G_KIND[i] = is_q[i] ? 1 : -1;
        else {
            bool tq = (i > 0 && is_q[i - 1]) || (i + 1 < N_LEN && is_q[i + 1]);
            bool tr = (i > 0 && S100A[i - 1] == 'P' && !is_q[i - 1]) ||
                      (i + 1 < N_LEN && S100A[i + 1] == 'P' && !is_q[i + 1]);
            G_KIND[i] = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
        }
        G_EXACT[i] = (i >= 6) && (G_KIND[i] >= 0 || G_NO_STAY[i]);
        if (i >= 6 && G_KIND[i] >= 0) {
            G_MARKED.push_back(i);
            if (G_KIND[i] == 2 || G_KIND[i] == 4) ((i & 1) == 0 ? G_NE : G_NO).push_back(i);
            if (G_KIND[i] == 1) ((i & 1) == 0 ? G_QE : G_QO).push_back(i);
            if (G_KIND[i] == 3 || G_KIND[i] == 4) ((i & 1) == 0 ? G_RE : G_RO).push_back(i);
        }
    }
    for (int i = 0; i < N_LEN; i++) {
        G_FWD_NS[i] = i >= 7 && G_EXACT[i] && G_EXACT[i - 1];
        G_BWD_NS[i] = i <= N_LEN - 2 && G_EXACT[i] && G_EXACT[i + 1];
    }
    for (int x = 0; x < 1024; x++) {
        u16 r = 0; for (int b = 0; b < 10; b++) if ((x >> b) & 1) r |= 1u << (9 - b);
        REV10[x] = r; PC10[x] = (u8)__builtin_popcount(x); BW10[x] = x ? (u8)(32 - __builtin_clz(x)) : 0;
    }
    for (int w = 1; w <= 11; w++)
        for (int h = 1; h <= 17; h++)
            if ((w + 2) * (h + 2) <= 256)
                G_CACHE[w][h].init(w, h, 1);
}

static inline int verify_walk(const char *moves) {
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = moves[i];
        if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else if (m == 'R') x++; else return -1;
        px[i + 1] = x; py[i + 1] = y;
    }
    for (int i = 0; i < N_LEN; i++)
        for (int j = i + 1; j < N_LEN; j++)
            if (px[i] == px[j] && py[i] == py[j]) return -1;
    int c = 0;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H')
        for (int j = i + 2; j < N_LEN; j++) if (S100A[j] == 'H')
            if (abs(px[i] - px[j]) + abs(py[i] - py[j]) == 1) c++;
    return c;
}

static bool verify_full_ordinary_P(const int *placed_1, const GridGeom &g1, int W, int H, string &out_moves) {
    const int P6 = 6, S6 = W + 2 * P6, H6 = H + 2 * P6;
    assert(S6 * H6 <= 1024);
    u8 occ[1024] = {}; int full[N_LEN]; for (int i = 0; i < N_LEN; i++) full[i] = -1;
    for (int i : G_MARKED) {
        int p = (placed_1[i] / g1.S - g1.PAD + P6) * S6 + (placed_1[i] % g1.S - g1.PAD + P6);
        full[i] = p; occ[p] = 1;
    }
    int gaps[6][3] = {{32, 35, 2}, {82, 85, 2}, {26, 31, 4}, {9, 15, 5}, {89, 96, 6}, {64, 76, 11}};
    int dirs[4] = {-1, 1, -S6, S6};
    auto dfs_pre = [&](auto &&self, int idx_p, int pos_c) -> bool {
        if (idx_p < 0) return true;
        for (int d : dirs) {
            int nxt = pos_c + d;
            if (!occ[nxt]) { occ[nxt] = 1; full[idx_p] = nxt; if (self(self, idx_p - 1, nxt)) return true; occ[nxt] = 0; }
        }
        return false;
    };
    function<bool(int)> fill_g;
    auto dfs_gap = [&](auto &&self, int gi, int pos_c, int rem, int tgt) -> bool {
        if (abs(pos_c / S6 - tgt / S6) + abs(pos_c % S6 - tgt % S6) > rem + 1) return false;
        if (rem == 0) return fill_g(gi + 1);
        for (int d : dirs) {
            int nxt = pos_c + d;
            if (!occ[nxt]) {
                occ[nxt] = 1; full[gaps[gi][0] + (gaps[gi][2] - rem + 1)] = nxt;
                if (self(self, gi, nxt, rem - 1, tgt)) return true;
                occ[nxt] = 0;
            }
        }
        return false;
    };
    fill_g = [&](int gi) -> bool {
        if (gi == 6) return dfs_pre(dfs_pre, 5, full[6]);
        return dfs_gap(dfs_gap, gi, full[gaps[gi][0]], gaps[gi][2], full[gaps[gi][1]]);
    };
    if (!fill_g(0)) return false;
    out_moves.resize(N_LEN - 1);
    for (int i = 0; i < N_LEN - 1; i++) {
        int r1 = full[i] / S6, c1 = full[i] % S6, r2 = full[i + 1] / S6, c2 = full[i + 1] % S6;
        out_moves[i] = (c2 == c1 + 1) ? 'R' : (c2 == c1 - 1) ? 'L' : (r2 == r1 + 1) ? 'U' : 'D';
    }
    return true;
}

// =============================================================================
// Ultra-fast row-native u16[20] tier01_rows16() filter (zero B256 / zero heap!)
// =============================================================================
static inline bool tier01_rows16(const u16 *raw_rows, int H_len) {
    // Pads 1 row top & bottom (L = H_len + 2 <= 19) and shifts << 2 inside u16!
    const int L = H_len + 2;
    u16 H[20], E[20], O[20];
    H[0] = 0; H[L - 1] = 0;
    int ep_cnt = 0;
    for (int r = 0; r < H_len; r++) {
        u16 v = (u16)(raw_rows[r] << 2);
        H[r + 1] = v;
        ep_cnt += __builtin_popcount(v & ((r & 1) ? 0x5555u : 0xAAAAu)); // row r+1 parity
    }
    u16 ep0 = (ep_cnt == 28) ? 0x5555u : 0xAAAAu;
    for (int r = 0; r < L; r++) { E[r] = (r & 1) ? (u16)~ep0 : ep0; O[r] = (u16)~E[r]; }

    u16 X[20], Y[20], I[20], Bm[20], R[20];
    int ie = 0, io = 0, xa = 0, xb = 0;
    for (int r = 0; r < L; r++) {
        u16 hr = H[r];
        u16 u = r ? H[r - 1] : 0, d = (r + 1 < L) ? H[r + 1] : 0;
        u16 l = (u16)(hr << 1), ri = (u16)(hr >> 1);
        u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
        u16 d2 = lr | ud | (LR & UD), d3 = (lr & UD) | (ud & LR), d4 = lr & ud;
        u16 xr = d2 & ~hr, ir = d4 & hr, bmr = hr & ~ir;
        X[r] = xr; Y[r] = d3; I[r] = ir; Bm[r] = bmr; R[r] = bmr & d3;
        ie += __builtin_popcount(ir & E[r]); io += __builtin_popcount(ir & O[r]);
        xa += __builtin_popcount(xr & E[r]); xb += __builtin_popcount(xr & O[r]);
    }
    if (xa < 4 || xb < 5) return false;
    int sa = 13 - ie, sb = 14 - io;
    int be = 0, bo = 0;
    u16 tr2[20];
    for (int r = 0; r < L; r++) {
        u16 u = r ? R[r - 1] : 0, d = (r + 1 < L) ? R[r + 1] : 0;
        u16 l = (u16)(R[r] << 1), ri = (u16)(R[r] >> 1);
        u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
        tr2[r] = lr | ud | (LR & UD);
        u16 tq = (((lr & UD) | (ud & LR)) | (lr & ud)) & ~H[r];
        be += __builtin_popcount(tq & O[r]);
        bo += __builtin_popcount(tq & E[r]);
    }
    int da = sa - be, db = sb - bo;
    if (da < 0 || db < 0) return false;

    u16 F[20]; int cfe = 0, cfo = 0;
    for (int r = 0; r < L; r++) F[r] = X[r] & ~Y[r];
    for (int r = 0; r < L; r++) {
        u16 u = r ? F[r - 1] : 0, d = (r + 1 < L) ? F[r + 1] : 0;
        u16 l = (u16)(F[r] << 1), ri = (u16)(F[r] >> 1);
        u16 cf = ((l & ri) | (u & d) | ((l | ri) & (u | d))) & H[r];
        cfe += __builtin_popcount(cf & E[r]); cfo += __builtin_popcount(cf & O[r]);
    }
    if (cfe > 2 * (xb - 5) || cfo > 2 * (xa - 4)) return false;

    auto nb0 = [&](const u16 *a, u16 *dst) {
        for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : 0) | (r + 1 < L ? a[r + 1] : 0));
    };
    auto nbf = [&](const u16 *a, u16 *dst) {
        for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : 0xFFFFu) | (r + 1 < L ? a[r + 1] : 0xFFFFu));
    };
    auto two0 = [&](const u16 *a, u16 *dst) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : 0, d = (r + 1 < L) ? a[r + 1] : 0, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            dst[r] = (l & ri) | (u & d) | ((l | ri) & (u | d));
        }
    };
    auto pair_r = [&](const u16 *a, const u16 *b, u16 *dst) {
        u16 na[20], nb_[20], ab[20], tw[20];
        nb0(a, na); nb0(b, nb_);
        for (int r = 0; r < L; r++) ab[r] = a[r] | b[r];
        two0(ab, tw);
        for (int r = 0; r < L; r++) dst[r] = na[r] & nb_[r] & tw[r];
    };

    u16 sat[20], Xn[20], nX[20], nXn[20], Nm[20], forced[20], free_m[20], nR[20], plow[20], ord[20], po[20], npo[20];
    for (int r = 0; r < L; r++) {
        sat[r] = (da == 0 ? O[r] : 0) | (db == 0 ? E[r] : 0);
        Xn[r] = X[r] & ~(sat[r] & tr2[r]);
        forced[r] = X[r] & ((xa == 4 ? E[r] : 0) | (xb == 5 ? O[r] : 0));
        free_m[r] = (u16)~(H[r] | forced[r]);
    }
    nb0(X, nX); nb0(Xn, nXn); nb0(R, nR); nbf(free_m, ord);
    int na = 0, nbc = 0;
    for (int r = 0; r < L; r++) {
        Nm[r] = (R[r] & nX[r]) | (Bm[r] & nXn[r]);
        na += __builtin_popcount(Nm[r] & E[r]); nbc += __builtin_popcount(Nm[r] & O[r]);
        plow[r] = free_m[r] & ~(sat[r] & nR[r]);
        po[r] = plow[r] & ord[r];
    }
    if (na < 10 || nbc < 8) return false;
    nbf(po, npo);
    u16 U[20]; int ue = 0, uo = 0;
    for (int r = 0; r < L; r++) {
        U[r] = Nm[r] & ~Y[r] & npo[r];
        ue += __builtin_popcount(U[r] & E[r]); uo += __builtin_popcount(U[r] & O[r]);
    }
    if (ue < 2 || uo < 1) return false;

    u16 fF[20], nfF[20], fo[20], nfo[20], P[20], pl[20];
    for (int r = 0; r < L; r++) { fF[r] = forced[r] & F[r]; fo[r] = free_m[r] & ord[r]; }
    nb0(fF, nfF); nbf(fo, nfo);
    for (int r = 0; r < L; r++) {
        u16 must = (H[r] & nfF[r]) | (Nm[r] & ((na == 10 ? E[r] : 0) | (nbc == 8 ? O[r] : 0)));
        P[r] = Bm[r] & ~must & nfo[r] & (Y[r] | npo[r]);
        pl[r] = I[r] | (Bm[r] & ~must & ((sa > 0 ? E[r] : 0) | (sb > 0 ? O[r] : 0)));
        if (H[r] & ~(pl[r] | Nm[r] | P[r])) return false;
    }
    u16 tmp[20], tmp2[20], mid[20], E0[20], D[20], Lr[20], LP[20], NP[20], PP[20];
    pair_r(P, Nm, tmp);
    int mc = 0, mci = 0;
    for (int r = 0; r < L; r++) {
        mid[r] = pl[r] & E[r] & tmp[r];
        mc += __builtin_popcount(mid[r]); mci += __builtin_popcount(mid[r] & I[r]);
    }
    if (mc < 2 || mci < 2 - sa) return false;
    nb0(mid, tmp); int e0c = 0;
    for (int r = 0; r < L; r++) { E0[r] = P[r] & tmp[r]; e0c += __builtin_popcount(E0[r]); }
    if (e0c < 2) return false;
    nb0(Nm, tmp2); for (int r = 0; r < L; r++) D[r] = Nm[r] & tmp2[r];
    nb0(pl, tmp2); int qe0 = 0, qo0 = 0;
    for (int r = 0; r < L; r++) { Lr[r] = Nm[r] & tmp2[r]; LP[r] = P[r] & tmp2[r]; }
    nb0(Lr, tmp2);
    for (int r = 0; r < L; r++) { u16 qm = X[r] & tmp2[r]; qe0 += __builtin_popcount(qm & E[r]); qo0 += __builtin_popcount(qm & O[r]); }
    if (qe0 < 4 || qo0 < 4) return false;

    auto step_f = [&](const u16 *cur, int steps, u16 *dst) {
        u16 c[20], nx[20]; memcpy(c, cur, L * sizeof(u16));
        for (int s = 0; s < steps; s++) { nbf(c, nx); for (int r = 0; r < L; r++) c[r] = nx[r] & free_m[r]; }
        nbf(c, dst);
    };
    auto step_p = [&](const u16 *cur, int steps, u16 *dst) {
        u16 c[20], nx[20]; memcpy(c, cur, L * sizeof(u16));
        for (int s = 0; s < steps; s++) { nb0(c, nx); for (int r = 0; r < L; r++) c[r] = nx[r] & pl[r]; }
        nb0(c, dst);
    };
    auto any_r = [&](const u16 *a) { u16 x = 0; for (int r = 0; r < L; r++) x |= a[r]; return x != 0; };
    auto cnt_r = [&](const u16 *a) { int s = 0; for (int r = 0; r < L; r++) s += __builtin_popcount(a[r]); return s; };

    u16 nmid[20], Nm_mid[20], H87[20], H19[20], H86[20], H83[20], H98[20], H97[20], H90[20], H89[20], H88[20];
    nb0(mid, nmid); for (int r = 0; r < L; r++) Nm_mid[r] = Nm[r] & nmid[r];
    pair_r(Nm_mid, U, tmp); for (int r = 0; r < L; r++) H87[r] = X[r] & tmp[r];
    pair_r(Nm_mid, Lr, tmp); for (int r = 0; r < L; r++) H19[r] = X[r] & tmp[r];
    if (!any_r(H87) || !any_r(H19)) return false;
    nb0(H87, tmp); for (int r = 0; r < L; r++) H86[r] = U[r] & tmp[r];
    nb0(H86, tmp); for (int r = 0; r < L; r++) tmp[r] &= plow[r]; nbf(tmp, tmp2);
    for (int r = 0; r < L; r++) tmp2[r] &= free_m[r]; nbf(tmp2, tmp);
    for (int r = 0; r < L; r++) H83[r] = LP[r] & tmp[r];
    if (!any_r(H83)) return false;
    pair_r(U, Lr, tmp); for (int r = 0; r < L; r++) H98[r] = X[r] & O[r] & tmp[r];
    nb0(H98, tmp); for (int r = 0; r < L; r++) H97[r] = U[r] & tmp[r];
    step_f(H97, 6, tmp); for (int r = 0; r < L; r++) H90[r] = E0[r] & tmp[r];
    nb0(H90, tmp); for (int r = 0; r < L; r++) H89[r] = mid[r] & tmp[r];
    nb0(H89, tmp); for (int r = 0; r < L; r++) H88[r] = Nm[r] & tmp[r];
    nb0(H88, tmp); for (int r = 0; r < L; r++) H87[r] &= tmp[r];
    nb0(H87, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb0(H86, tmp); for (int r = 0; r < L; r++) tmp[r] &= plow[r]; nbf(tmp, tmp2);
    for (int r = 0; r < L; r++) tmp2[r] &= free_m[r]; nbf(tmp2, tmp);
    for (int r = 0; r < L; r++) H83[r] &= tmp[r];
    if (!any_r(H87) || !any_r(H83) || !any_r(H89)) return false;

    u16 H8[20], H9[20], H16[20], H10[20], AP[20], H38[20], H37[20], H36[20], H33[20], H32[20], H25[20], H26[20], H27[20];
    u16 DL[20], DT[20], DZ[20], H55[20], H58[20], H44[20], H7[20], H17[20], H18[20];
    nb0(P, tmp); for (int r = 0; r < L; r++) { NP[r] = Nm[r] & tmp[r]; PP[r] = P[r] & tmp[r]; }
    pair_r(U, NP, tmp); for (int r = 0; r < L; r++) H8[r] = X[r] & O[r] & tmp[r];
    nb0(H8, tmp); for (int r = 0; r < L; r++) H9[r] = Nm[r] & tmp[r];
    nb0(H19, tmp); for (int r = 0; r < L; r++) tmp[r] &= Nm[r]; nb0(tmp, tmp2);
    for (int r = 0; r < L; r++) tmp2[r] &= mid[r]; nb0(tmp2, tmp);
    for (int r = 0; r < L; r++) H16[r] = E0[r] & tmp[r];
    nb0(H9, tmp); step_f(H16, 5, tmp2); for (int r = 0; r < L; r++) H10[r] = P[r] & tmp[r] & tmp2[r];
    if (!any_r(H10)) return false;
    pair_r(NP, Lr, tmp); for (int r = 0; r < L; r++) AP[r] = X[r] & tmp[r];
    for (int r = 0; r < L; r++) H38[r] = AP[r] & O[r];
    nb0(H38, tmp); for (int r = 0; r < L; r++) H37[r] = NP[r] & tmp[r];
    nb0(H37, tmp); for (int r = 0; r < L; r++) H36[r] = P[r] & tmp[r];
    step_f(H36, 2, tmp); for (int r = 0; r < L; r++) H33[r] = PP[r] & tmp[r];
    nb0(H33, tmp); for (int r = 0; r < L; r++) H32[r] = PP[r] & tmp[r];
    for (int r = 0; r < L; r++) H25[r] = AP[r] & E[r];
    nb0(H25, tmp); for (int r = 0; r < L; r++) H26[r] = NP[r] & tmp[r];
    nb0(H26, tmp); step_f(H32, 4, tmp2); for (int r = 0; r < L; r++) H27[r] = P[r] & tmp[r] & tmp2[r];
    if (!any_r(H27)) return false;
    pair_r(D, Lr, tmp); for (int r = 0; r < L; r++) DL[r] = X[r] & tmp[r];
    nb0(DL, tmp); for (int r = 0; r < L; r++) DT[r] = D[r] & tmp[r];
    nb0(DT, tmp); for (int r = 0; r < L; r++) DZ[r] = DT[r] & tmp[r];
    if (!any_r(DZ)) return false;
    nb0(DZ, tmp); for (int r = 0; r < L; r++) { H55[r] = DL[r] & E[r] & tmp[r]; H58[r] = DL[r] & O[r] & tmp[r]; }
    two0(Lr, tmp); for (int r = 0; r < L; r++) H44[r] = X[r] & O[r] & tmp[r];

    step_f(H90, 6, tmp); for (int r = 0; r < L; r++) H97[r] &= tmp[r];
    nb0(H97, tmp); for (int r = 0; r < L; r++) H98[r] &= tmp[r];
    step_f(H97, 6, tmp); for (int r = 0; r < L; r++) H90[r] &= tmp[r];
    nb0(H83, tmp); for (int r = 0; r < L; r++) tmp[r] &= free_m[r]; nbf(tmp, tmp2);
    for (int r = 0; r < L; r++) tmp2[r] &= plow[r]; nbf(tmp2, tmp);
    for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb0(H86, tmp); for (int r = 0; r < L; r++) H87[r] &= tmp[r];
    nb0(H87, tmp); for (int r = 0; r < L; r++) H88[r] &= tmp[r];
    pair_r(H88, H90, tmp); for (int r = 0; r < L; r++) H89[r] &= tmp[r];
    nb0(H89, tmp); for (int r = 0; r < L; r++) { H90[r] &= tmp[r]; H88[r] &= tmp[r]; }
    nb0(H10, tmp); for (int r = 0; r < L; r++) tmp[r] &= H9[r]; nb0(tmp, tmp2);
    for (int r = 0; r < L; r++) H8[r] &= tmp2[r];
    nb0(H10, tmp); nb0(H8, tmp2); for (int r = 0; r < L; r++) H9[r] &= tmp[r] & tmp2[r];
    nb0(H9, tmp); for (int r = 0; r < L; r++) H7[r] = U[r] & tmp[r];
    step_f(H10, 5, tmp); for (int r = 0; r < L; r++) H16[r] &= tmp[r];
    nb0(H19, tmp); for (int r = 0; r < L; r++) tmp[r] &= Nm[r];
    pair_r(H16, tmp, tmp2); for (int r = 0; r < L; r++) H17[r] = mid[r] & tmp2[r];
    nb0(H17, tmp); for (int r = 0; r < L; r++) H16[r] &= tmp[r];
    nb0(H17, tmp); nb0(H19, tmp2); for (int r = 0; r < L; r++) H18[r] = Nm[r] & tmp[r] & tmp2[r];
    nb0(H18, tmp); for (int r = 0; r < L; r++) H19[r] &= tmp[r];
    step_f(H27, 4, tmp); for (int r = 0; r < L; r++) H32[r] &= tmp[r];
    nb0(H32, tmp); for (int r = 0; r < L; r++) H33[r] &= tmp[r];
    step_f(H33, 2, tmp); for (int r = 0; r < L; r++) H36[r] &= tmp[r];
    nb0(H36, tmp); for (int r = 0; r < L; r++) H37[r] &= tmp[r];
    nb0(H37, tmp); for (int r = 0; r < L; r++) H38[r] &= tmp[r];
    nb0(H27, tmp); for (int r = 0; r < L; r++) H26[r] &= tmp[r];
    nb0(H26, tmp); for (int r = 0; r < L; r++) H25[r] &= tmp[r];
    if (!any_r(H87) || !any_r(H19) || !any_r(H17) || !any_r(H89) || !any_r(H38) || !any_r(H25) || !any_r(H7) || !any_r(H98)) return false;

    u16 H20[20], H24[20], H39[20], H43[20], H54[20], H56[20], H57[20], H59[20], H99[20];
    nb0(H19, tmp); for (int r = 0; r < L; r++) H20[r] = Lr[r] & tmp[r];
    nb0(H25, tmp); for (int r = 0; r < L; r++) H24[r] = Lr[r] & tmp[r];
    nb0(H38, tmp); for (int r = 0; r < L; r++) H39[r] = Lr[r] & tmp[r];
    nb0(H44, tmp); for (int r = 0; r < L; r++) H43[r] = Lr[r] & tmp[r];
    nb0(H55, tmp); for (int r = 0; r < L; r++) { H54[r] = Lr[r] & tmp[r]; H56[r] = DZ[r] & tmp[r]; }
    nb0(H58, tmp); for (int r = 0; r < L; r++) { H57[r] = DZ[r] & tmp[r]; H59[r] = Lr[r] & tmp[r]; }
    nb0(H98, tmp); for (int r = 0; r < L; r++) H99[r] = Lr[r] & tmp[r];
    u16 u1[20], u1i[20], u2[20], u3[20], u4[20], pE[20], u5[20], u6[20], lnE[20], lnO[20], u7[20], u8[20], u9[20];
    for (int r = 0; r < L; r++) {
        u1[r] = H17[r] | H89[r]; u1i[r] = u1[r] & I[r];
        u2[r] = H88[r] | H90[r] | H16[r] | H18[r];
        u3[r] = H19[r] | H25[r] | H55[r] | H87[r];
        u4[r] = H58[r] | H44[r] | H8[r] | H38[r] | H98[r];
        pE[r] = H10[r] | H16[r] | H32[r] | H36[r] | H90[r];
        u5[r] = H27[r] | H33[r] | H83[r];
        u6[r] = H7[r] | H97[r] | H9[r] | H37[r] | u5[r];
        lnE[r] = H20[r] | H24[r] | H54[r] | H18[r] | H88[r];
        lnO[r] = H39[r] | H43[r] | H59[r] | H99[r];
        u7[r] = H7[r] | H9[r] | H37[r] | lnO[r] | H57[r] | H97[r];
        u8[r] = lnE[r] | H26[r] | H56[r] | H86[r];
        u9[r] = u8[r] | pE[r];
    }
    if (cnt_r(u1) < 2 || cnt_r(u1i) < 2 - sa || cnt_r(u2) < 4 || cnt_r(u3) < 4 || cnt_r(u4) < 5) return false;
    if (cnt_r(pE) < 5 || cnt_r(u5) < 3 || cnt_r(u6) < 7 || cnt_r(lnE) < 5 || cnt_r(lnO) < 5) return false;
    if (cnt_r(u7) < 10 || cnt_r(u8) < 8 || cnt_r(u9) < 13) return false;
    step_p(H24, 3, tmp); for (int r = 0; r < L; r++) H20[r] &= tmp[r];
    step_p(H43, 3, tmp); for (int r = 0; r < L; r++) H39[r] &= tmp[r];
    return any_r(H20) && any_r(H39);
}

struct TierStats {
    u64 pairs = 0, packed = 0, box = 0, tier01 = 0, filt = 0, qcomb = 0;
    u64 ns_load = 0, ns_proj = 0, ns_score = 0, ns_pair = 0, ns_box = 0;
    atomic<bool> found{false};
    string witness;
};

#include "test_h_avx.hpp"

static void test_full_H_board(const u16 *rows, int W, int H, TierStats &stats, bool only_check_walk = false, int min_c = 49) {
    if (!tier01_rows16(rows, H)) return;
    if (!only_check_walk) stats.tier01++;
    const GridGeom &g = G_CACHE[W][H];
    B256 Hb;
    for (int r = 0; r < H; r++)
        for (int c = 0; c < W; c++)
            if ((rows[r] >> c) & 1) Hb.set_bit((r + 1) * g.S + (c + 1));
    assert(Hb.pc() == N_H);
    B256 E = (Hb & g.ep_base).pc() == 28 ? g.ep_base : g.op_base;
    B256 O = g.all ^ E;
    B256 X, Y, I4; g.deg(Hb, X, Y, I4); X = X.andnot(Hb);
    B256 I = I4 & Hb, Bm = Hb.andnot(I), R = Bm & Y;
    B256 tr2, tr, qd; g.deg(R, tr2, tr, qd); tr = tr.andnot(Hb); qd = qd.andnot(Hb);
    int sa = 13 - (I & E).pc(), sb = 14 - (I & O).pc();
    int da = sa - (tr & O).pc() - (qd & O).pc(), db = sb - (tr & E).pc() - (qd & E).pc();
    if (da < 0 || db < 0) return;
    int xa = (X & E).pc(), xb = (X & O).pc();
    if (xa < 4 || xb < 5) return;
    B256 F = X.andnot(Y), conf = g.two(F) & Hb;
    if ((conf & E).pc() > 2 * (xb - 5) || (conf & O).pc() > 2 * (xa - 4)) return;
    B256 sat = (da == 0 ? O : B256()) | (db == 0 ? E : B256());
    B256 Nm = (R & g.nb(X)) | (Bm & g.nb(X.andnot(sat & tr2)));
    int na = (Nm & E).pc(), nbc = (Nm & O).pc();
    if (na < 10 || nbc < 8) return;
    B256 forced = (X & (xa == 4 ? E : B256())) | (X & (xb == 5 ? O : B256()));
    B256 free_m = g.all.andnot(Hb | forced), plow = free_m.andnot(sat & g.nb(R)), ord = g.nb_f(free_m);
    B256 U = Nm.andnot(Y) & g.nb_f(plow & ord);
    B256 must = (Hb & g.nb(forced & F)) | (Nm & (na == 10 ? E : B256())) | (Nm & (nbc == 8 ? O : B256()));
    B256 P = Bm.andnot(must) & g.nb_f(free_m & ord) & (Y | g.nb_f(plow & ord));
    B256 pl = I | (Bm.andnot(must) & ((sa > 0 ? E : B256()) | (sb > 0 ? O : B256())));
    B256 mid = pl & E & g.nb(P) & g.nb(Nm) & g.two(P | Nm);
    B256 E0 = P & g.nb(mid), D = Nm & g.nb(Nm), Lr = Nm & g.nb(pl);
    auto pair_f = [&](const B256 &a, const B256 &b) { return g.nb(a) & g.nb(b) & g.two(a | b); };
    auto step_f = [&](B256 cur, int steps) { for (int s = 0; s < steps; s++) cur = g.nb_f(cur) & free_m; return g.nb_f(cur); };
    auto step_p = [&](B256 cur, int steps) { for (int s = 0; s < steps; s++) cur = g.nb(cur) & pl; return g.nb(cur); };
    B256 H87 = X & pair_f(Nm & g.nb(mid), U), H19 = X & pair_f(Nm & g.nb(mid), Lr), LP = P & g.nb(pl);
    B256 H86 = U & g.nb(H87), H83 = LP & g.nb_f(free_m & g.nb_f(plow & g.nb(H86)));
    B256 H98 = X & O & pair_f(U, Lr), H97 = U & g.nb(H98), H90 = E0 & step_f(H97, 6);
    B256 H89 = g.nb(H90) & mid, H88 = g.nb(H89) & Nm;
    H87 &= g.nb(H88); H86 &= g.nb(H87); H83 &= g.nb_f(free_m & g.nb_f(plow & g.nb(H86)));
    B256 NP = Nm & g.nb(P), H8 = X & O & pair_f(U, NP), H9 = Nm & g.nb(H8);
    B256 H16 = g.nb(mid & g.nb(Nm & g.nb(H19))) & E0, H10 = P & g.nb(H9) & step_f(H16, 5);
    B256 AP = X & pair_f(NP, Lr), H38 = AP & O, H37 = NP & g.nb(H38), H36 = P & g.nb(H37);
    B256 PP = P & g.nb(P), H33 = PP & step_f(H36, 2), H32 = PP & g.nb(H33);
    B256 H25 = AP & E, H26 = NP & g.nb(H25), H27 = P & g.nb(H26) & step_f(H32, 4);
    B256 DL = X & pair_f(D, Lr), DT = D & g.nb(DL), DZ = DT & g.nb(DT);
    B256 H55 = DL & E & g.nb(DZ), H58 = DL & O & g.nb(DZ), H44 = X & O & g.two(Lr);
    H97 &= step_f(H90, 6); H98 &= g.nb(H97); H90 &= step_f(H97, 6);
    H86 &= g.nb_f(plow & g.nb_f(free_m & g.nb(H83))); H87 &= g.nb(H86); H88 &= g.nb(H87);
    H89 &= pair_f(H88, H90); H90 &= g.nb(H89); H88 &= g.nb(H89);
    H8 &= g.nb(H9 & g.nb(H10)); H9 &= g.nb(H10) & g.nb(H8); B256 H7 = U & g.nb(H8);
    H16 &= step_f(H10, 5); B256 H17 = mid & pair_f(H16, Nm & g.nb(H19));
    H16 &= g.nb(H17); B256 H18 = Nm & g.nb(H17) & g.nb(H19); H19 &= g.nb(H18);
    H32 &= step_f(H27, 4); H33 &= g.nb(H32); H36 &= step_f(H33, 2); H37 &= g.nb(H36); H38 &= g.nb(H37);
    H26 &= g.nb(H27); H25 &= g.nb(H26);
    B256 H20 = Lr & g.nb(H19) & step_p(Lr & g.nb(H25), 3);
    B256 H24 = Lr & g.nb(H25), H39 = Lr & g.nb(H38) & step_p(Lr & g.nb(H44), 3), H43 = Lr & g.nb(H44);
    B256 H54 = Lr & g.nb(H55), H56 = DZ & g.nb(H55), H57 = DZ & g.nb(H58), H59 = Lr & g.nb(H58), H99 = Lr & g.nb(H98);

    B256 dom[N_LEN], uarr[5] = {pl, X, Nm, P, U};
    for (int i = 6; i < N_LEN; i++) {
        int kd = G_KIND[i]; B256 par = ((i & 1) == 0) ? E : O;
        dom[i] = (kd < 0) ? (G_NO_STAY[i] ? ((free_m | g.ex) & par) : ((free_m & par) | g.ex)) : (uarr[kd] & par);
    }
    dom[6] &= H7; dom[7] &= H8; dom[8] &= H9; dom[9] &= H10;
    dom[15] &= H16; dom[16] &= H17; dom[17] &= H18; dom[18] &= H19; dom[19] &= H20;
    dom[23] &= H24; dom[24] &= H25; dom[25] &= H26; dom[26] &= H27;
    dom[31] &= H32; dom[32] &= H33; dom[35] &= H36; dom[36] &= H37; dom[37] &= H38; dom[38] &= H39;
    dom[42] &= H43; dom[43] &= H44;
    dom[53] &= H54; dom[54] &= H55; dom[55] &= H56; dom[56] &= H57; dom[57] &= H58; dom[58] &= H59;
    dom[82] &= H83; dom[85] &= H86; dom[86] &= H87; dom[87] &= H88; dom[88] &= H89; dom[89] &= H90;
    dom[96] &= H97; dom[97] &= H98; dom[98] &= H99; dom[99] &= (sb > 0 ? O : I);
    const int Q_IDS[9] = {7, 18, 24, 37, 43, 54, 57, 86, 97};
    const int GAPS[6][3] = {{9, 15, 5}, {26, 31, 4}, {32, 35, 2}, {64, 76, 11}, {82, 85, 2}, {89, 96, 6}};
    auto prop = [&](B256 *dc) -> bool {
        for (int ps = 0; ps < 6; ps++) {
            bool ch = false;
            B256 a = dc[6], b = dc[6], c = dc[6], e = dc[6];
            for (int i = 7; i < N_LEN; i++) {
                B256 y = dc[i], l = g.left(a | c | e) & y, r = g.right(b | c | e) & y, u = g.up(a | b | c) & y, d = g.down(a | b | e) & y, ht;
                if (!G_FWD_NS[i]) { ht = l | r | u | d | ((a | b | c | e) & g.ex & y); B256 w = ht & g.ex; a = l | w; b = r | w; c = u | w; e = d | w; }
                else { ht = l | r | u | d; a = l; b = r; c = u; e = d; }
                if (G_KIND[i] >= 0 && !ht.any()) return false;
                if (ht != y) { dc[i] = ht; ch = true; }
            }
            a = b = c = e = dc[N_LEN - 1];
            for (int i = N_LEN - 2; i >= 6; i--) {
                B256 y = dc[i], l = g.left(a | c | e) & y, r = g.right(b | c | e) & y, u = g.up(a | b | c) & y, d = g.down(a | b | e) & y, ht;
                if (!G_BWD_NS[i]) { ht = l | r | u | d | ((a | b | c | e) & g.ex & y); B256 w = ht & g.ex; a = l | w; b = r | w; c = u | w; e = d | w; }
                else { ht = l | r | u | d; a = l; b = r; c = u; e = d; }
                if (G_KIND[i] >= 0 && !ht.any()) return false;
                if (ht != y) { dc[i] = ht; ch = true; }
            }
            B256 q_fix;
            for (int qi : Q_IDS) {
                B256 dm = dc[qi];
                if (dm.single()) { if ((dm & q_fix).any()) return false; q_fix |= dm; }
            }
            if (q_fix.any()) {
                if ((g.two(q_fix & F) & Hb).any()) return false;
                for (int i = 6; i < N_LEN; i++) {
                    if ((G_KIND[i] < 0 || (G_KIND[i] == 1 && !dc[i].single())) && (dc[i] & q_fix).any()) {
                        B256 nw = dc[i].andnot(q_fix); if (!nw.any()) return false; dc[i] = nw; ch = true;
                    }
                }
            }
            B256 nf, ne, qf, qe, rf, re;
            for (int i : G_NE) nf |= dc[i]; for (int i : G_NO) ne |= dc[i];
            for (int i : G_QE) qf |= dc[i]; for (int i : G_QO) qe |= dc[i];
            for (int i : G_RE) rf |= dc[i]; for (int i : G_RO) re |= dc[i];
            B256 ruo = rf | nf, rue = re | ne;
            int cn1 = nf.pc(), cn2 = ne.pc(), cq1 = qf.pc(), cq2 = qe.pc(), cr1 = ruo.pc(), cr2 = rue.pc();
            if (cn1 < 10 || cn2 < 8 || cq1 < 4 || cq2 < 5 || cr1 < 15 || cr2 < 13) return false;
            B256 mq = (cq1 == 4 ? qf : B256()) | (cq2 == 5 ? qe : B256());
            B256 mn = (cn1 == 10 ? nf : B256()) | (cn2 == 8 ? ne : B256()) | (Hb & g.nb(mq.andnot(Y)));
            B256 nu_s = mn | (cr1 == 15 ? ruo : B256()) | (cr2 == 13 ? rue : B256());
            if (mq.any() || mn.any() || nu_s.any()) {
                for (int i = 6; i < N_LEN; i++) {
                    int kd = G_KIND[i]; B256 nw = dc[i];
                    if (kd < 0) nw = nw.andnot(mq);
                    else if (kd == 0) nw = nw.andnot(nu_s);
                    else if (kd == 3) nw = nw.andnot(mn);
                    else continue;
                    if (!nw.any()) return false;
                    if (nw != dc[i]) { dc[i] = nw; ch = true; }
                }
            }
            B256 used, multi, fixed;
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                B256 dm = dc[i];
                if (dm.single()) { if ((dm & fixed).any()) return false; fixed |= dm; }
                multi |= dm & used; used |= dm;
            }
            if (Hb.andnot(used).any()) return false;
            B256 only = Hb.andnot(multi);
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                B256 dm = dc[i], sa_ = dm & only;
                if (sa_.any()) { if (!sa_.single()) return false; if (dm != sa_) { dc[i] = sa_; ch = true; } }
                else if (!dm.single() && (dm & fixed).any()) { B256 nw = dm.andnot(fixed); if (!nw.any()) return false; dc[i] = nw; ch = true; }
            }
            if (!ch) break;
        }
        return true;
    };
    if (!prop(dom)) return;
    if (!only_check_walk) stats.filt++;
    auto dfs = [&](auto &&self, B256 *dc) -> bool {
        if (!prop(dc)) return false;
        int placed[N_LEN], best_i = -1, best_sz = 999;
        for (int i : G_MARKED) {
            int sz = dc[i].pc();
            if (sz == 1) placed[i] = dc[i].ctz();
            else { placed[i] = -1; if (sz < best_sz) { best_sz = sz; best_i = i; } }
        }
        for (int k = 0; k < 6; k++) {
            int a = GAPS[k][0], b = GAPS[k][1], gl = GAPS[k][2];
            if (placed[a] >= 0 && placed[b] >= 0) {
                int dist = abs(placed[a] / g.S - placed[b] / g.S) + abs(placed[a] % g.S - placed[b] % g.S);
                if (dist > gl + 1 || ((dist ^ (gl + 1)) & 1)) return false;
            }
        }
        if (best_i < 0) {
            string mv;
            if (verify_full_ordinary_P(placed, g, W, H, mv)) {
                int cc = verify_walk(mv.c_str());
                if (cc >= min_c) {
                    if (!stats.found.exchange(true)) {
                        stats.witness = mv;
                        if (!only_check_walk) { fprintf(stderr, "FOUND C=%d S100a FOLD: %s\n", cc, mv.c_str()); fflush(stderr); }
                    }
                    return true;
                }
            }
            return false;
        }
        B256 m = dc[best_i];
        while (m.any()) {
            B256 bt = m.pop_lsb_bit(), nd[N_LEN]; memcpy(nd, dc, sizeof(nd)); nd[best_i] = bt;
            if (self(self, nd)) return true;
        }
        return false;
    };
    if (!only_check_walk) stats.qcomb++;
    dfs(dfs, dom);
}

// =============================================================================
// Half-board scorer (identical math to s100a_49_v3.py & s100a_p22_part1.cpp)
// =============================================================================
struct ScoredHalf { u64 ch1, ch2; u32 orm, id; };

static inline bool score_one_half(const u16 *h_raw, int L, u16 up0, u16 x0_0, u16 i0_0, u16 bm0,
                                  const i8 slack[4], bool is_phase0, bool is_top,
                                  u64 &out_c1, u64 &out_c2, u32 &out_or) {
    u16 h[12], E[12], O[12];
    u16 ep0 = (is_top == is_phase0) ? 0x5555u : 0xAAAAu;
    for (int r = 0; r < L; r++) {
        h[r] = (u16)(h_raw[r] << 2);
        E[r] = (r & 1) ? (u16)~ep0 : ep0;
        O[r] = (u16)~E[r];
    }
    u16 up = (u16)(up0 << 2), x0 = (u16)(x0_0 << 2), i0 = (u16)(i0_0 << 2), bm = (u16)(bm0 << 2);
    auto nb = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : o0) | (r + 1 < L ? a[r + 1] : oL));
    };
    auto deg = [&](const u16 *a, u16 o0, u16 oL, u16 *d2, u16 *d3, u16 *d4) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
            if (d2) d2[r] = lr | ud | (LR & UD);
            if (d3) d3[r] = (lr & UD) | (ud & LR);
            if (d4) d4[r] = lr & ud;
        }
    };
    auto two = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            dst[r] = (l & ri) | (u & d) | ((l | ri) & (u | d));
        }
    };
    auto cnt_p = [&](const u16 *a, const u16 *p) { int s = 0; for (int r = 0; r < L; r++) s += __builtin_popcount(a[r] & p[r]); return s; };
    auto any_m = [&](const u16 *a) { u16 x = 0; for (int r = 0; r < L; r++) x |= a[r]; return x != 0; };
    auto pairHb = [&](const u16 *a, const u16 *b, u16 *dst) {
        u16 na[12], nb_[12], ab[12], tw[12];
        nb(a, bm, 0, na); nb(b, bm, 0, nb_); for (int r = 0; r < L; r++) ab[r] = a[r] | b[r]; two(ab, bm, 0, tw);
        for (int r = 0; r < L; r++) dst[r] = na[r] & nb_[r] & tw[r];
    };
    auto step_f = [&](const u16 *cur, const u16 *free_m, int k, u16 *dst) {
        u16 c1 = up, c2 = 0, ce = 0, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1) | c2) & ~up);
            u16 n2 = (u16)(c1 | (c2 << 1) | (c2 >> 1));
            u16 ne = (u16)(nx[L - 1] | ce | (ce << 1) | (ce >> 1));
            nb(nx, c1, ce, t); for (int r = 0; r < L; r++) nx[r] = t[r] & free_m[r];
            c1 = n1; c2 = n2; ce = ne;
        }
        nb(nx, c1, ce, dst);
    };
    auto step_p = [&](const u16 *cur, const u16 *pl_m, int k, u16 *dst) {
        u16 c1 = up, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1)) & up);
            nb(nx, c1, 0, t); for (int r = 0; r < L; r++) nx[r] = t[r] & pl_m[r];
            c1 = n1;
        }
        nb(nx, c1, 0, dst);
    };
    int qe = slack[0], qo = slack[1], se = slack[2], so = slack[3];
    u16 xl[12], Y[12], il[12], X[12], I[12], Bm[12], rig[12], tr2[12], tr[12], qq[12];
    deg(h, up, 0, xl, Y, il);
    for (int r = 0; r < L; r++) { X[r] = xl[r] & ~h[r]; I[r] = il[r] & h[r]; Bm[r] = h[r] & ~I[r]; rig[r] = Bm[r] & Y[r]; }
    deg(rig, 0, 0, tr2, tr, qq);
    for (int r = 0; r < L; r++) { tr[r] &= ~h[r]; qq[r] &= ~h[r]; }
    int be = cnt_p(tr, O) + cnt_p(qq, O), bo = cnt_p(tr, E) + cnt_p(qq, E);
    int de = se - be, d_o = so - bo;
    if (de < 0 || d_o < 0) return false;
    u16 sat[12], qs[12], req_x[12], free_m[12], prep[12], plow[12], tmp[12], tmp2[12], nqX[12], Xnqs[12], nqXnqs[12], Nm[12], U[12], must[12], P[12], pl[12];
    for (int r = 0; r < L; r++) {
        sat[r] = (de <= 0 ? O[r] : 0) | (d_o <= 0 ? E[r] : 0);
        qs[r] = tr2[r] & ~h[r] & sat[r];
        req_x[r] = qs[r] | (X[r] & ((qe <= 0 ? E[r] : 0) | (qo <= 0 ? O[r] : 0)));
        free_m[r] = (u16)~(h[r] | req_x[r]);
        Xnqs[r] = X[r] & ~qs[r];
    }
    nb(X, x0, 0, nqX); nb(Xnqs, x0, 0, nqXnqs);
    for (int r = 0; r < L; r++) Nm[r] = (rig[r] & nqX[r]) | (Bm[r] & nqXnqs[r]);
    nb(free_m, (u16)~up, 0xFFFFu, tmp); for (int r = 0; r < L; r++) prep[r] = free_m[r] & tmp[r];
    nb(rig, 0, 0, tmp2); for (int r = 0; r < L; r++) plow[r] = free_m[r] & ~(sat[r] & tmp2[r]);
    u16 plow_prep[12]; for (int r = 0; r < L; r++) plow_prep[r] = plow[r] & prep[r];
    nb(plow_prep, (u16)~up, 0xFFFFu, tmp2); for (int r = 0; r < L; r++) U[r] = Nm[r] & ~Y[r] & tmp2[r];
    u16 req_ny[12]; for (int r = 0; r < L; r++) req_ny[r] = req_x[r] & ~Y[r];
    nb(req_ny, 0, 0, tmp); for (int r = 0; r < L; r++) must[r] = h[r] & tmp[r];
    nb(prep, (u16)~up, 0xFFFFu, tmp);
    for (int r = 0; r < L; r++) {
        P[r] = Bm[r] & ~must[r] & tmp[r] & (Y[r] | tmp2[r]);
        pl[r] = I[r] | (Bm[r] & ~must[r] & ((de > 0 ? E[r] : 0) | (d_o > 0 ? O[r] : 0)));
        if (h[r] & ~(pl[r] | Nm[r] | P[r])) return false;
    }
    u16 mid[12], E0[12], D[12], Lr[12], LP[12], NP[12], PP[12], nbb_Nm[12], nh_pl[12], nbb_P[12];
    pairHb(P, Nm, tmp); for (int r = 0; r < L; r++) mid[r] = pl[r] & E[r] & tmp[r];
    nb(mid, up, 0, tmp); for (int r = 0; r < L; r++) E0[r] = P[r] & tmp[r];
    nb(Nm, bm, 0, nbb_Nm); for (int r = 0; r < L; r++) D[r] = Nm[r] & nbb_Nm[r];
    nb(pl, up, 0, nh_pl); for (int r = 0; r < L; r++) { Lr[r] = Nm[r] & nh_pl[r]; LP[r] = P[r] & nh_pl[r]; }
    nb(P, bm, 0, nbb_P); for (int r = 0; r < L; r++) { NP[r] = Nm[r] & nbb_P[r]; PP[r] = P[r] & nbb_P[r]; }

    u16 nh_mid[12], Nm_mid[12], H86[12], H18[12], H85[12], H82[12], H97[12], H96[12], H89[12], H88[12], H87[12];
    nb(mid, up, 0, nh_mid); for (int r = 0; r < L; r++) Nm_mid[r] = Nm[r] & nh_mid[r];
    pairHb(Nm_mid, U, tmp); for (int r = 0; r < L; r++) H86[r] = X[r] & E[r] & tmp[r];
    pairHb(Nm_mid, Lr, tmp); for (int r = 0; r < L; r++) H18[r] = X[r] & E[r] & tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] = U[r] & tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] = LP[r] & tmp[r];
    pairHb(U, Lr, tmp); for (int r = 0; r < L; r++) H97[r] = X[r] & O[r] & tmp[r];
    nb(H97, x0, 0, tmp); for (int r = 0; r < L; r++) H96[r] = U[r] & tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] = E0[r] & tmp[r];
    nb(H89, bm, 0, tmp); for (int r = 0; r < L; r++) H88[r] = mid[r] & tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) H87[r] = Nm[r] & tmp[r];
    nb(H87, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] &= tmp[r];

    u16 H7[12], H8[12], H15[12], H9[12], AP[12], H37[12], H36[12], H35[12], H32[12], H31[12];
    u16 H24[12], H25[12], H26[12], DL[12], DT[12], DZ[12], H54[12], H57[12], H43[12], H16[12], H19[12], H23[12], H38[12], H42[12];
    pairHb(U, NP, tmp); for (int r = 0; r < L; r++) H7[r] = X[r] & O[r] & tmp[r];
    nb(H7, x0, 0, tmp); for (int r = 0; r < L; r++) H8[r] = Nm[r] & tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r];
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = mid[r] & tmp[r];
    nb(tmp2, up, 0, tmp); for (int r = 0; r < L; r++) H15[r] = E0[r] & tmp[r];
    nb(H8, bm, 0, tmp); step_f(H15, free_m, 5, tmp2); for (int r = 0; r < L; r++) H9[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(NP, Lr, tmp); for (int r = 0; r < L; r++) { AP[r] = X[r] & tmp[r]; H37[r] = AP[r] & O[r]; H24[r] = AP[r] & E[r]; }
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H36[r] = NP[r] & tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H35[r] = P[r] & tmp[r];
    step_f(H35, free_m, 2, tmp); for (int r = 0; r < L; r++) H32[r] = PP[r] & tmp[r];
    nb(H32, bm, 0, tmp); for (int r = 0; r < L; r++) H31[r] = PP[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H25[r] = NP[r] & tmp[r];
    nb(H25, bm, 0, tmp); step_f(H31, free_m, 4, tmp2); for (int r = 0; r < L; r++) H26[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(D, Lr, tmp); for (int r = 0; r < L; r++) DL[r] = X[r] & tmp[r];
    nb(DL, x0, 0, tmp); for (int r = 0; r < L; r++) DT[r] = D[r] & tmp[r];
    nb(DT, bm, 0, tmp); for (int r = 0; r < L; r++) DZ[r] = DT[r] & tmp[r];
    nb(DZ, bm, 0, tmp); for (int r = 0; r < L; r++) { H54[r] = DL[r] & E[r] & tmp[r]; H57[r] = DL[r] & O[r] & tmp[r]; }
    two(Lr, bm, 0, tmp); for (int r = 0; r < L; r++) H43[r] = X[r] & O[r] & tmp[r];

    step_f(H89, free_m, 6, tmp); for (int r = 0; r < L; r++) H96[r] &= tmp[r];
    nb(H96, bm, 0, tmp); for (int r = 0; r < L; r++) H97[r] &= tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] &= tmp[r];
    step_f(H82, free_m, 2, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    nb(H85, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H87[r] &= tmp[r];
    pairHb(H87, H89, tmp); for (int r = 0; r < L; r++) H88[r] &= tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) { H89[r] &= tmp[r]; H87[r] &= tmp[r]; }
    nb(H9, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = H8[r] & tmp[r]; nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H7[r] &= tmp[r];
    nb(H9, bm, 0, tmp); nb(H7, x0, 0, tmp2); for (int r = 0; r < L; r++) H8[r] &= tmp[r] & tmp2[r];
    step_f(H9, free_m, 5, tmp); for (int r = 0; r < L; r++) H15[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r]; pairHb(H15, tmp2, tmp); for (int r = 0; r < L; r++) H16[r] = mid[r] & tmp[r];
    nb(H16, up, 0, tmp); for (int r = 0; r < L; r++) { H15[r] &= tmp[r]; tmp2[r] = Nm[r] & tmp[r]; }
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H18[r] &= tmp[r];
    step_f(H26, free_m, 4, tmp); for (int r = 0; r < L; r++) H31[r] &= tmp[r];
    nb(H31, bm, 0, tmp); for (int r = 0; r < L; r++) H32[r] &= tmp[r];
    step_f(H32, free_m, 2, tmp); for (int r = 0; r < L; r++) H35[r] &= tmp[r];
    nb(H35, bm, 0, tmp); for (int r = 0; r < L; r++) H36[r] &= tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H37[r] &= tmp[r];
    nb(H26, bm, 0, tmp); for (int r = 0; r < L; r++) H25[r] &= tmp[r];
    nb(H25, bm, 0, tmp); for (int r = 0; r < L; r++) H24[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) H19[r] = Lr[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H23[r] = Lr[r] & tmp[r];
    step_p(H23, pl, 3, tmp); for (int r = 0; r < L; r++) H19[r] &= tmp[r];
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H38[r] = Lr[r] & tmp[r];
    nb(H43, x0, 0, tmp); for (int r = 0; r < L; r++) H42[r] = Lr[r] & tmp[r];
    step_p(H42, pl, 3, tmp); for (int r = 0; r < L; r++) H38[r] &= tmp[r];

    u16 qE[12], qO[12], qall[12], denied[12], conf_src[12], tw_c[12], conf[12];
    for (int r = 0; r < L; r++) {
        qE[r] = H18[r] | H24[r] | H54[r] | H86[r];
        qO[r] = H57[r] | H43[r] | H7[r] | H37[r] | H97[r];
        qall[r] = qE[r] | qO[r];
        denied[r] = X[r] & ~qall[r];
        conf_src[r] = qall[r] & X[r] & ~Y[r];
        if (req_x[r] & ~qall[r]) return false;
    }
    two(conf_src, 0, 0, tw_c);
    for (int r = 0; r < L; r++) conf[r] = h[r] & tw_c[r];
    int c_xe = 2 * cnt_p(denied, E) + cnt_p(conf, O);
    int c_xo = 2 * cnt_p(denied, O) + cnt_p(conf, E);
    if (c_xe > 2 * qe || c_xo > 2 * qo) return false;
    u16 ni_I[12], v[12]; nb(I, i0, 0, ni_I);
    for (int r = 0; r < L; r++) v[r] = h[r] & ~(I[r] | ni_I[r] | nqX[r]);
    int ve = cnt_p(v, E), vo = cnt_p(v, O);
    if (ve > 2 + se + min(3, so) || vo > 3 + so + min(2, se)) return false;

    u16 u1[12], u2[12], u3[12], u4[12], u5[12];
    for (int r = 0; r < L; r++) {
        u2[r] = H16[r] | H88[r]; u1[r] = u2[r] & I[r];
        u3[r] = H15[r] | H89[r]; u4[r] = H9[r] | H15[r] | H31[r] | H35[r] | H89[r];
        u5[r] = H26[r] | H32[r] | H82[r];
    }
    int c1[10] = {c_xe, c_xo, be, bo, ve, vo,
                  10 - min(10, cnt_p(Nm, E)), 8 - min(8, cnt_p(Nm, O)),
                  4 - min(4, cnt_p(qE, E) + cnt_p(qE, O)), 5 - min(5, cnt_p(qO, E) + cnt_p(qO, O))};
    int c2[10] = {2 - min(2, cnt_p(U, E)), 1 - min(1, cnt_p(U, O)), 5 - min(5, cnt_p(P, E)),
                  2 - min(2, cnt_p(u1, E) + cnt_p(u1, O)), 2 - min(2, cnt_p(u2, E) + cnt_p(u2, O)),
                  2 - min(2, cnt_p(u3, E) + cnt_p(u3, O)), 3 - min(3, cnt_p(LP, E)), 2 - min(2, cnt_p(LP, O)),
                  5 - min(5, cnt_p(u4, E) + cnt_p(u4, O)), 3 - min(3, cnt_p(u5, E) + cnt_p(u5, O))};
    u64 p1 = 0, p2 = 0;
    for (int k = 0; k < 10; k++) { p1 |= (u64)min(c1[k], 31) << (6 * k); p2 |= (u64)min(c2[k], 31) << (6 * k); }
    out_c1 = p1; out_c2 = p2;
    const u16 *oms[30] = {H16, H88, H86, H18, H82, H97, H9, H26, DZ, H37, H24, H7, H19, H38, H54, H57, H43, H87, H85, H89, H96, H8, H15, H36, H35, H32, H31, H25, H23, H42};
    u32 om = 0; for (int b = 0; b < 30; b++) if (any_m(oms[b])) om |= 1u << b;
    out_or = om;
    return true;
}

struct HalfRec { u16 r[10]; };

struct SeamStore {
    int W, PMAX, HMAX, MW, FW, S, nid;
    vector<int> rv, sX, sT, Z, idp;
    vector<u8> C, area_tab, Dtab;
    vector<u16> R, TN, cy;
    vector<array<u8, 10>> U;
    vector<HalfRec> part[N_H + 1][29][11];
    u64 num[N_H + 1][29][2] = {};

    void build(int W_, int PMAX_, int HMAX_) {
        W = W_; PMAX = PMAX_; HMAX = HMAX_; MW = 1 << W; FW = MW - 1;
        rv.resize(MW); cy.resize(MW);
        for (int x = 0; x < MW; x++) {
            int r = 0; for (int b = 0; b < W; b++) if ((x >> b) & 1) r |= 1 << (W - 1 - b);
            rv[x] = r; cy[x] = PC10[x] + PC10[x & ~(x << 1)];
        }
        area_tab.assign((W + 1) * (PMAX + 1), 0);
        for (int k = 0; k <= W; k++) for (int d = 0; d <= PMAX; d++) {
            int best = 0; for (int j = 0; j <= d; j++) best = max(best, j * min(W, k + d - j));
            area_tab[k * (PMAX + 1) + d] = (u8)best;
        }
        Dtab.assign((W + 1) * (N_H + 1), 0);
        for (int k = 0; k <= W; k++) for (int n = 0; n <= N_H; n++) {
            int d = 0; while (d <= PMAX && area_tab[k * (PMAX + 1) + d] < n) d++;
            Dtab[k * (N_H + 1) + n] = (u8)d;
        }
        C.resize(MW * MW); R.resize(MW * MW); TN.resize(MW * MW);
        for (int x = 0; x < MW; x++) for (int y = 0; y < MW; y++) {
            int l = (y << 1) & FW, r = y >> 1, rd = ~y & FW & ((l & r) | (x & (l | r)));
            int tn = (x & y & l & r) | (~y & FW & (l | r | x) & ~rd);
            C[x * MW + y] = (x == 0 && y == 0) ? 77 : (u8)(PC10[y & ~x] + PC10[y & ~(y << 1)]);
            R[x * MW + y] = (u16)rd; TN[x * MW + y] = (u16)tn;
        }
        unordered_map<int, int> sidx;
        auto get_s = [&](int x, int t) -> int {
            int m = min(x * MW + t, rv[x] * MW + rv[t]);
            auto it = sidx.find(m); if (it != sidx.end()) return it->second;
            int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
        };
        get_s(0, 0);
        for (size_t i = 0; i < sX.size(); i++) { int sx = sX[i]; for (int y = (sx ? 0 : 1); y < MW; y++) get_s(y, TN[sx * MW + y]); }
        S = (int)sX.size(); Z.assign(MW * MW, -1);
        for (int x = 0; x < MW; x++) for (int y = (x ? 0 : 1); y < MW; y++) {
            int tn = TN[x * MW + y]; Z[x * MW + y] = sidx.at(min(y * MW + tn, rv[y] * MW + rv[tn]));
        }
        size_t SZ = (size_t)(N_H + 1) * (PMAX + 1) * S;
        vector<u8> V(SZ, 0);
        auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (PMAX + 1) + d) * S + s; };
        V[vi(N_H, PMAX, 0)] = 1;
        for (int n = N_H; n >= 1; n--) for (int d = 0; d <= PMAX; d++) for (int s = 0; s < S; s++) {
            if (!V[vi(n, d, s)]) continue;
            int x = sX[s];
            for (int y = (x ? 0 : 1); y < MW; y++) {
                int c = C[x * MW + y]; if (c > d) continue;
                int ny = PC10[y]; if (ny > n) continue;
                int n2 = n - ny, d2 = d - c;
                if (d2 < Dtab[ny * (N_H + 1) + n2]) continue;
                V[vi(n2, d2, Z[x * MW + y])] = 1;
            }
        }
        idp.assign(SZ, 0); nid = 1;
        for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
        U.assign(nid, {}); for (int i = 0; i < nid; i++) U[i].fill(63);
        for (int d = 0; d <= PMAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
        for (int n = 1; n <= N_H; n++) for (int d = 0; d <= PMAX; d++) for (int s = 0; s < S; s++) {
            int my = idp[vi(n, d, s)]; if (!my) continue;
            int x = sX[s], tt = sT[s]; auto &dst = U[my];
            for (int y = (x ? 0 : 1); y < MW; y++) {
                int c = C[x * MW + y]; if (c > d) continue;
                int ny = PC10[y]; if (ny > n) continue;
                int ch = idp[vi(n - ny, d - c, Z[x * MW + y])]; if (!ch) continue;
                int ty = tt & y, dc = PC10[R[x * MW + y]] + PC10[ty & ~x], di = PC10[ty & x];
                auto &src = U[ch];
                for (int q = 0; q <= 9; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
            }
        }
        double t0 = omp_get_wtime();
        int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
        struct BucketBuf { vector<HalfRec> v[N_H + 1][29][11]; };
        vector<BucketBuf> local_buf(5);
        #pragma omp parallel num_threads(5)
        {
            int tid = omp_get_thread_num(); auto &lb = local_buf[tid];
            #pragma omp for schedule(dynamic)
            for (int y = 1; y < MW; y++) {
                if (y > rv[y]) continue;
                int p = cy[y], a = PC10[y];
                if (a > N_H - 1 || p > PMAX || 2 * p > PMAX + cy[y] || a + area_tab[a * (PMAX + 1) + (PMAX - p)] < N_H) continue;
                int yq0 = R[0 * MW + y], qi0 = PC10[yq0 & e_mask], ri0 = PC10[yq0 & o_mask];
                int ch0 = idp[vi(N_H - a, PMAX - p, Z[0 * MW + y])];
                int r0a = max(0, 4 - qi0) + max(0, 5 - ri0), r0b = max(0, 5 - qi0) + max(0, 4 - ri0);
                if (!ch0 || (U[ch0][r0a] > 27 && U[ch0][r0b] > 27)) continue;
                u16 stk[12]; stk[0] = (u16)y;
                auto dfs = [&](auto &&self, int a, int e, int p, int q0, int q1, int i0, int i1, int x, int prev, int len) -> void {
                    int d = 2 * p - cy[x];
                    if (d < PMAX || (d == PMAX && 2 * a >= N_H + PC10[x])) {
                        HalfRec hr; for (int k = 0; k < len; k++) hr.r[k] = stk[len - 1 - k]; for (int k = len; k < 10; k++) hr.r[k] = 0;
                        lb.v[a][e][len].push_back(hr);
                    }
                    if (len >= 10) return;
                    for (int yy = (x ? 0 : 1); yy < MW; yy++) {
                        int c = C[x * MW + yy], p2 = p + c, a2 = a + PC10[yy];
                        if (a2 > N_H - 1 || p2 > PMAX || 2 * p2 > PMAX + cy[yy] || a2 + area_tab[PC10[yy] * (PMAX + 1) + (PMAX - p2)] < N_H) continue;
                        int e2 = a - e + PC10[yy & e_mask];
                        if (e2 > 28 || a2 - e2 > 28) continue;
                        int l = (x << 1) & FW, r = x >> 1, f = x & l & r & prev & yy;
                        int g = (~x) & (l ^ r ^ prev) & (~(l & r & prev)) & yy, yq = R[x * MW + yy];
                        int qi = q1 + PC10[yq & e_mask] + PC10[g & o_mask];
                        int ri = q0 + PC10[yq & o_mask] + PC10[g & e_mask];
                        int ii = i1 + PC10[f & o_mask], ji = i0 + PC10[f & e_mask];
                        int ch = idp[vi(N_H - a2, PMAX - p2, Z[x * MW + yy])]; if (!ch) continue;
                        int rq0 = max(0, 4 - qi) + max(0, 5 - ri), rq1 = max(0, 5 - qi) + max(0, 4 - ri);
                        if (!((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                              (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27))) continue;
                        stk[len] = (u16)yy; self(self, a2, e2, p2, qi, ri, ii, ji, yy, x, len + 1);
                    }
                };
                dfs(dfs, a, PC10[y & e_mask], p, qi0, ri0, 0, 0, y, 0, 1);
            }
        }
        u64 tot_h = 0;
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) for (int len = 1; len <= 10; len++) {
            size_t tot = 0; for (int t = 0; t < 5; t++) tot += local_buf[t].v[a][e][len].size();
            if (!tot) continue;
            part[a][e][len].reserve(tot);
            u64 ex = 0;
            for (int t = 0; t < 5; t++) {
                auto &src = local_buf[t].v[a][e][len];
                for (const auto &hr : src) { if (hr.r[len - 1] != rv[hr.r[len - 1]]) ex++; part[a][e][len].push_back(hr); }
                vector<HalfRec>().swap(src);
            }
            num[a][e][0] += tot; num[a][(W & 1) ? e : (a - e)][1] += ex; tot_h += tot;
        }
        fprintf(stderr, "SeamStore W=%d PMAX=%d HMAX=%d: S=%d nid=%d halves=%llu dt=%.2fs\n",
                W, PMAX, HMAX, S, nid, (unsigned long long)tot_h, omp_get_wtime() - t0);
        fflush(stderr);
    }

    struct LoadedHalf { u16 r[10]; u16 p, t, q0, q1, i0, i1; u8 len, has_col0; u64 xp_key, bin_key; };

    vector<LoadedHalf> load_side(int A, int E, bool include_mirrors) const {
        vector<LoadedHalf> out;
        if (A < 0 || A > N_H || E < 0 || E > 28 || A - E < 0 || A - E > 28) return out;
        out.reserve(num[A][E][0] + (include_mirrors ? num[A][E][1] : 0));
        for (int mir = 0; mir < (include_mirrors ? 2 : 1); mir++) {
            int e = mir ? ((W & 1) ? E : (A - E)) : E;
            for (int len = 1; len <= 10; len++) {
                for (const auto &hr : part[A][e][len]) {
                    if (mir && hr.r[len - 1] == rv[hr.r[len - 1]]) continue;
                    LoadedHalf lh; lh.len = (u8)len; u16 col_or = 0;
                    for (int k = 0; k < len; k++) { u16 x = mir ? (u16)rv[hr.r[k]] : hr.r[k]; lh.r[k] = x; col_or |= x; }
                    for (int k = len; k < 10; k++) lh.r[k] = 0;
                    lh.has_col0 = col_or & 1;
                    u16 p = 0, q0 = 0, q1 = 0, i0 = 0, i1 = 0;
                    for (int k = 0; k < len; k++) {
                        u16 x = lh.r[k], ab = k ? lh.r[k - 1] : 0, bl = (k + 1 < len) ? lh.r[k + 1] : 0;
                        u16 l = (u16)(x << 1), ri = (u16)(x >> 1);
                        p += PC10[x & ~l] + PC10[x & ~ab];
                        u16 q = (u16)(~x & ((l & ri) | (ab & bl) | ((l | ri) & (ab | bl)))), ii = x & l & ri & ab & bl;
                        if ((k & 1) == 0) { q0 += PC10[q & 0x155]; q1 += PC10[q & 0x2AA]; i0 += PC10[ii & 0x155]; i1 += PC10[ii & 0x2AA]; }
                        else              { q1 += PC10[q & 0x155]; q0 += PC10[q & 0x2AA]; i1 += PC10[ii & 0x155]; i0 += PC10[ii & 0x2AA]; }
                    }
                    lh.p = p; lh.q0 = q0; lh.q1 = q1; lh.i0 = i0; lh.i1 = i1;
                    u16 x0 = lh.r[0], y0 = (len > 1) ? lh.r[1] : 0, l = (u16)((x0 << 1) & 1023), ri = (u16)(x0 >> 1);
                    lh.t = (u16)(((x0 & l & ri & y0) | (~x0 & (l ^ ri ^ y0) & ~(l & ri & y0))) & 1023);
                    lh.xp_key = ((u64)x0 << 8) | p;
                    lh.bin_key = ((u64)x0 << 40) | ((u64)p << 32) | ((u64)lh.t << 20) | q0 | ((u64)q1 << 5) | ((u64)i0 << 10) | ((u64)i1 << 15);
                    out.push_back(lh);
                }
            }
        }
        return out;
    }
};

struct SideIndex {
    vector<SeamStore::LoadedHalf> h;
    struct XPGroup { u16 x, p; u8 has_col0; u32 bin_lo, bin_hi; };
    struct Bin { u16 t, q0, q1, i0, i1; u32 lo, hi; };
    vector<XPGroup> xp; vector<Bin> bins;
    void build(vector<SeamStore::LoadedHalf> &&in) {
        h = std::move(in);
        sort(h.begin(), h.end(), [](const auto &a, const auto &b) { return a.bin_key < b.bin_key; });
        xp.clear(); bins.clear();
        size_t n = h.size(), i = 0;
        while (i < n) {
            u64 cx = h[i].xp_key; XPGroup xg{h[i].r[0], h[i].p, 0, (u32)bins.size(), 0};
            while (i < n && h[i].xp_key == cx) {
                u64 cb = h[i].bin_key; u32 lo = (u32)i;
                while (i < n && h[i].bin_key == cb) { xg.has_col0 |= h[i].has_col0; i++; }
                bins.push_back({h[lo].t, h[lo].q0, h[lo].q1, h[lo].i0, h[lo].i1, lo, (u32)i});
            }
            xg.bin_hi = (u32)bins.size(); xp.push_back(xg);
        }
    }
};

struct HistRec { u64 mask = 0; i8 slack[4] = {-1, -1, -1, -1}; vector<ScoredHalf> members; };

static inline void check_box_and_emit(const SeamStore::LoadedHalf &uh, const SeamStore::LoadedHalf &lh,
                                      int PMAX, int HMAX, TierStats &stats) {
    int hu = uh.len, hl = lh.len, htot = hu + hl;
    if (htot > HMAX) return;
    u16 col = 0;
    for (int r = 0; r < hu; r++) col |= uh.r[r];
    for (int r = 0; r < hl; r++) col |= lh.r[r];
    if (!(col & 1)) return;
    int bw = BW10[col];
    if (htot < bw || htot + bw > PMAX) return;
    u16 end_b = lh.r[hl - 1], end_u = uh.r[hu - 1];
    u16 rb = (u16)(REV10[end_b] >> (10 - bw)), ru = (u16)(REV10[end_u] >> (10 - bw));
    if (end_b > rb || (end_b == rb && end_u > ru)) return;
    if (htot == bw) {
        int sx = 0, sy = 0, sqd = 0;
        for (int k = 0; k < hu; k++) {
            int yu = hu - 1 - k; u16 row = uh.r[k]; int cnt = PC10[row]; sy += yu * cnt; sqd += yu * yu * cnt;
            while (row) { int c = __builtin_ctz(row); row &= row - 1; sx += c; sqd -= c * c; }
        }
        for (int k = 0; k < hl; k++) {
            int yl = hu + k; u16 row = lh.r[k]; int cnt = PC10[row]; sy += yl * cnt; sqd += yl * yl * cnt;
            while (row) { int c = __builtin_ctz(row); row &= row - 1; sx += c; sqd -= c * c; }
        }
        if (N_H * sqd + sx * sx < sy * sy) return;
    }
    stats.box++;
    u16 rows[20];
    for (int k = 0; k < hu; k++) rows[k] = uh.r[hu - 1 - k];
    for (int k = 0; k < hl; k++) rows[hu + k] = lh.r[k];
    if (htot <= 14 && bw <= 11) test_H_avx256(rows, bw, htot, stats); else test_full_H_board(rows, bw, htot, stats);
}

static void process_bucket_AE(const SeamStore &store, int A_top, int E_top, int ph, int PMAX, int HMAX, TierStats &bstats, bool only_p_eq, int b_rank = -1) {
    int A_bot = N_H - A_top, E_bot = (ph == 0 ? 27 : 28) - (A_top - E_top);
    if (E_bot < 0 || E_bot > 28 || A_bot - E_bot < 0 || A_bot - E_bot > 28) return;
    if (!(store.num[A_top][E_top][0] + store.num[A_top][E_top][1]) || !store.num[A_bot][E_bot][0]) return;
    bool trace = (b_rank >= 0 && b_rank < 5);
    u64 ta = now_ns();
    SideIndex L, R;
    L.build(store.load_side(A_top, E_top, true));
    auto raw_r = store.load_side(A_bot, E_bot, false);
    vector<SeamStore::LoadedHalf> filt_r; filt_r.reserve(raw_r.size());
    for (const auto &lh : raw_r) { u16 x = lh.r[0]; if (2 * lh.p - PC10[x] - PC10[x & ~(x << 1)] < PMAX) filt_r.push_back(lh); }
    if (filt_r.empty()) return;
    R.build(std::move(filt_r));
    if (L.xp.empty() || R.xp.empty()) return;
    u64 tb = now_ns(); bstats.ns_load += tb - ta;
    if (trace) {
        fprintf(stderr, "  [TR #%d (%d,%d,ph=%d)] LOAD %.2fs: L=%zu(xp=%zu,bn=%zu) R=%zu(xp=%zu,bn=%zu)\n",
                b_rank, A_top, E_top, ph, (tb - ta) / 1e9, L.h.size(), L.xp.size(), L.bins.size(), R.h.size(), R.xp.size(), R.bins.size());
        fflush(stderr);
    }

    int nL = (int)L.xp.size(), nR = (int)R.xp.size();
    vector<int> eL(nL), fR(nR);
    for (int i = 0; i < nL; i++) eL[i] = 2 * L.xp[i].p - PC10[L.xp[i].x] - PC10[L.xp[i].x & ~(L.xp[i].x << 1)];
    for (int j = 0; j < nR; j++) fR[j] = 2 * R.xp[j].p - PC10[R.xp[j].x] - PC10[R.xp[j].x & ~(R.xp[j].x << 1)];

    vector<HistRec> GH(L.bins.size() * SLOTS), HH(R.bins.size() * SLOTS);
    struct PairJob { u32 kl, kr; i8 sl[4]; };
    vector<PairJob> jobs;
    bool top_is_E = (ph == 0);
    u64 local_pairs = 0;
    for (int a = 0; a < nL; a++) {
        u16 x = L.xp[a].x; int pa = L.xp[a].p, ea = eL[a];
        bool ok_tie = (2 * A_top >= N_H + PC10[x]); u8 col0a = L.xp[a].has_col0;
        u32 l_lo = L.xp[a].bin_lo, l_hi = L.xp[a].bin_hi;
        for (int b = 0; b < nR; b++) {
            u16 y = R.xp[b].x; int cost = pa + R.xp[b].p - PC10[x & y];
            if (cost > PMAX || ea > cost || fR[b] >= cost) continue;
            if (only_p_eq && cost != PMAX) continue;
            if (ea == cost && !ok_tie) continue;
            if (!(col0a | R.xp[b].has_col0)) continue;
            struct Proj { u32 bidx; u8 qE, qO, sE, sO; u64 field; u32 cnt; };
            thread_local vector<Proj> pl, pr;
            pl.clear(); pr.clear();
            for (u32 bi = l_lo; bi < l_hi; bi++) {
                const auto &bn = L.bins[bi];
                u16 add = y & bn.t, g = add & ~x, hh = add & x;
                int q0 = bn.q0 + PC10[g & 0x155], q1 = bn.q1 + PC10[g & 0x2AA];
                int i0 = bn.i0 + PC10[hh & 0x155], i1 = bn.i1 + PC10[hh & 0x2AA];
                int qE = top_is_E ? q0 : q1, qO = top_is_E ? q1 : q0, iE = top_is_E ? i0 : i1, iO = top_is_E ? i1 : i0;
                if (iE > 13 || iO > 14) continue;
                u64 poss = (~(u64)x & (add | ((~(u64)bn.t & 1023ULL) & (((u64)x << 1) | ((u64)x >> 1))))) & 1023ULL;
                u64 fd = (u64)x | ((1023ULL - x) << 10) | (poss << 20) | ((u64)(x & add) << 30) | ((u64)(x & ~add) << 40);
                pl.push_back({bi, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
            }
            if (pl.empty()) continue;
            for (u32 bj = R.xp[b].bin_lo; bj < R.xp[b].bin_hi; bj++) {
                const auto &bn = R.bins[bj];
                u16 add = x & bn.t, g = add & ~y, hh = add & y;
                int q0 = bn.q0 + PC10[g & 0x155], q1 = bn.q1 + PC10[g & 0x2AA];
                int i0 = bn.i0 + PC10[hh & 0x155], i1 = bn.i1 + PC10[hh & 0x2AA];
                int qE = !top_is_E ? q0 : q1, qO = !top_is_E ? q1 : q0, iE = !top_is_E ? i0 : i1, iO = !top_is_E ? i1 : i0;
                if (iE > 13 || iO > 14) continue;
                u64 poss = (~(u64)y & (add | ((~(u64)bn.t & 1023ULL) & (((u64)y << 1) | ((u64)y >> 1))))) & 1023ULL;
                u64 fd = (u64)y | ((1023ULL - y) << 10) | (poss << 20) | ((u64)(y & add) << 30) | ((u64)(y & ~add) << 40);
                pr.push_back({bj, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
            }
            if (pr.empty()) continue;
            for (const auto &pa_ : pl) for (const auto &pb_ : pr) {
                int qe = pa_.qE + pb_.qE - 4; if (qe < 0) continue;
                int qo = pa_.qO + pb_.qO - 5; if (qo < 0) continue;
                int se = pa_.sE + pb_.sE - 13; if (se < 0) continue;
                int so = pa_.sO + pb_.sO - 14; if (so < 0) continue;
                int slot = (se > 0 ? 1 : 0) | (so > 0 ? 2 : 0) | (qe > 0 ? 4 : 0) | (qo > 0 ? 8 : 0);
                u32 kl = pa_.bidx * SLOTS + slot, kr = pb_.bidx * SLOTS + slot;
                auto &gl = GH[kl]; gl.mask |= pb_.field;
                gl.slack[0] = max(gl.slack[0], (i8)qe); gl.slack[1] = max(gl.slack[1], (i8)qo);
                gl.slack[2] = max(gl.slack[2], (i8)se); gl.slack[3] = max(gl.slack[3], (i8)so);
                auto &gr = HH[kr]; gr.mask |= pa_.field;
                gr.slack[0] = max(gr.slack[0], (i8)qe); gr.slack[1] = max(gr.slack[1], (i8)qo);
                gr.slack[2] = max(gr.slack[2], (i8)se); gr.slack[3] = max(gr.slack[3], (i8)so);
                jobs.push_back({kl, kr, {(i8)qe, (i8)qo, (i8)se, (i8)so}});
                local_pairs += (u64)pa_.cnt * pb_.cnt;
            }
        }
    }
    bstats.pairs += local_pairs;
    u64 tc = now_ns(); bstats.ns_proj += tc - tb;
    if (trace) {
        fprintf(stderr, "  [TR #%d (%d,%d,ph=%d)] PROJ %.2fs: jobs=%zu pairs=%llu\n",
                b_rank, A_top, E_top, ph, (tc - tb) / 1e9, jobs.size(), (unsigned long long)local_pairs);
        fflush(stderr);
    }
    if (jobs.empty()) return;

    u64 sc_calls_l = 0, sc_calls_r = 0, sc_kept_l = 0, sc_kept_r = 0;
    auto score_side = [&](const SideIndex &SI, vector<HistRec> &Hvec, bool is_top, u64 &calls, u64 &kept) {
        u64 last_hb = now_ns();
        for (size_t k = 0; k < Hvec.size(); k++) {
            auto &hr = Hvec[k]; if (!hr.mask) continue;
            const auto &bn = SI.bins[k / SLOTS];
            u16 up0 = (u16)(hr.mask & 1023u), x0_0 = (u16)((hr.mask >> 20) & 1023u), i0_0 = (u16)((hr.mask >> 30) & 1023u), bm0 = (u16)((hr.mask >> 40) & 1023u);
            for (u32 hi = bn.lo; hi < bn.hi; hi++) {
                calls++;
                u64 c1, c2; u32 om;
                if (score_one_half(SI.h[hi].r, SI.h[hi].len, up0, x0_0, i0_0, bm0, hr.slack, ph == 0, is_top, c1, c2, om)) {
                    hr.members.push_back({c1, c2, om, hi}); kept++;
                }
            }
            if (trace && (k & 65535) == 0 && now_ns() - last_hb >= 15000000000ULL) {
                last_hb = now_ns();
                fprintf(stderr, "  [TR #%d (%d,%d,ph=%d)] SCORE-%c %zu/%zu calls=%llu kept=%llu dt=%.1fs\n",
                        b_rank, A_top, E_top, ph, is_top ? 'L' : 'R', k, Hvec.size(),
                        (unsigned long long)calls, (unsigned long long)kept, (last_hb - tc) / 1e9);
                fflush(stderr);
            }
        }
    };
    score_side(L, GH, true, sc_calls_l, sc_kept_l);
    score_side(R, HH, false, sc_calls_r, sc_kept_r);
    u64 td = now_ns(); bstats.ns_score += td - tc;
    if (trace) {
        fprintf(stderr, "  [TR #%d (%d,%d,ph=%d)] SCORE %.2fs: L=%llu/%llu R=%llu/%llu\n",
                b_rank, A_top, E_top, ph, (td - tc) / 1e9,
                (unsigned long long)sc_kept_l, (unsigned long long)sc_calls_l,
                (unsigned long long)sc_kept_r, (unsigned long long)sc_calls_r);
        fflush(stderr);
    }

    u64 local_packed = 0, last_hb = td, sum_nAnB = 0;
    const __m512i vmask = _mm512_set1_epi64((long long)MASK64);
    for (size_t ji = 0; ji < jobs.size(); ji++) {
        const auto &jb = jobs[ji];
        const auto &ma = GH[jb.kl].members, &mb = HH[jb.kr].members;
        if (ma.empty() || mb.empty()) continue;
        int qe = jb.sl[0], qo = jb.sl[1], se = jb.sl[2], so = jb.sl[3];
        int base1[10] = {2 * qe, 2 * qo, se, so, 2 + se + min(3, so), 3 + so + min(2, se), 10, 8, 4, 5};
        int base2[10] = {2, 1, 5, 2 + se, 2, 2, 3, 2, 5, 3};
        u64 b1 = 0, b2 = 0;
        for (int k = 0; k < 10; k++) {
            assert(base1[k] <= 31 && base2[k] <= 31);
            b1 |= (u64)(32 + base1[k]) << (6 * k);
            b2 |= (u64)(32 + base2[k]) << (6 * k);
        }
        size_t nA = ma.size(), nB = mb.size();
        sum_nAnB += (u64)nA * nB;
        for (size_t i = 0; i < nA; i++) {
            u64 rem1 = b1 - ma[i].ch1, rem2 = b2 - ma[i].ch2; u32 ora = ma[i].orm;
            __m512i vrem1 = _mm512_set1_epi64((long long)rem1);
            size_t j = 0;
            for (; j + 8 <= nB; j += 8) {
                __m512i vrc = _mm512_set_epi64(mb[j+7].ch1, mb[j+6].ch1, mb[j+5].ch1, mb[j+4].ch1,
                                                mb[j+3].ch1, mb[j+2].ch1, mb[j+1].ch1, mb[j+0].ch1);
                __mmask8 mk = _mm512_cmpeq_epi64_mask(_mm512_and_si512(_mm512_sub_epi64(vrem1, vrc), vmask), vmask);
                while (mk) {
                    int lane = __builtin_ctz(mk); mk &= mk - 1;
                    size_t jj = j + lane;
                    if ((ora | mb[jj].orm) == REQ_ALL30 && ((rem2 - mb[jj].ch2) & MASK64) == MASK64) {
                        local_packed++;
                        check_box_and_emit(L.h[ma[i].id], R.h[mb[jj].id], PMAX, HMAX, bstats);
                    }
                }
            }
            for (; j < nB; j++) {
                if (((rem1 - mb[j].ch1) & MASK64) == MASK64 &&
                    (ora | mb[j].orm) == REQ_ALL30 &&
                    ((rem2 - mb[j].ch2) & MASK64) == MASK64) {
                    local_packed++;
                    check_box_and_emit(L.h[ma[i].id], R.h[mb[j].id], PMAX, HMAX, bstats);
                }
            }
        }
        if (trace && (ji & 16383) == 0 && now_ns() - last_hb >= 15000000000ULL) {
            last_hb = now_ns();
            fprintf(stderr, "  [TR #%d (%d,%d,ph=%d)] PAIR %zu/%zu (%.1f%%) nAnB=%llu pk=%llu box=%llu t01=%llu filt=%llu dt=%.1fs\n",
                    b_rank, A_top, E_top, ph, ji, jobs.size(), 100.0 * ji / jobs.size(),
                    (unsigned long long)sum_nAnB, (unsigned long long)local_packed,
                    (unsigned long long)bstats.box, (unsigned long long)bstats.tier01,
                    (unsigned long long)bstats.filt, (last_hb - td) / 1e9);
            fflush(stderr);
        }
    }
    bstats.packed += local_packed;
    bstats.ns_pair += now_ns() - td;
}

static void selftest_walk48() {
    assert(verify_walk(WALK48) == 48);
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = WALK48[i]; if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else x++;
        px[i + 1] = x; py[i + 1] = y;
    }
    int minx = 999, maxx = -999, miny = 999, maxy = -999;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
        minx = min(minx, px[i]); maxx = max(maxx, px[i]); miny = min(miny, py[i]); maxy = max(maxy, py[i]);
    }
    int W = maxx - minx + 1, H = maxy - miny + 1, nr = max(W, H), nc = min(W, H);
    u16 hrows[20] = {};
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
        int rx = px[i] - minx, ry = py[i] - miny;
        hrows[(W > H) ? rx : ry] |= 1u << ((W > H) ? ry : rx);
    }
    assert(tier01_rows16(hrows, nr));
    TierStats ds;
    test_H_avx256(hrows, nc, nr, ds, true, 48);
    assert(ds.found.load() && verify_walk(ds.witness.c_str()) == 48);
    fprintf(stderr, "Self-test WALK48 PASSED (tier01_rows16 + full B256 dfs recovered C=48).\n");
    fflush(stderr);
}

int main(int argc, char **argv) {
    init_globals(); init_avx_geom();
    selftest_walk48();
    int PMAX = (argc > 1) ? atoi(argv[1]) : 21;
    int W_MAX = (argc > 2) ? atoi(argv[2]) : (PMAX == 21 ? 10 : 9);
    int H_MAX = (argc > 3) ? atoi(argv[3]) : (PMAX == 21 ? 17 : 14);
    bool only_p_eq = (argc > 4) ? (atoi(argv[4]) != 0) : false;
    string ckpt_path = (argc > 5) ? argv[5] : "";

    set<tuple<int, int, int>> done_set;
    u64 prev_pairs = 0, prev_packed = 0, prev_box = 0, prev_t01 = 0, prev_filt = 0;
    if (!ckpt_path.empty()) {
        ifstream fin(ckpt_path);
        string line;
        while (getline(fin, line)) {
            int a, e, ph; u64 pa, pk, bx, t1, fl;
            if (sscanf(line.c_str(), "DONE %d %d %d %llu %llu %llu %llu %llu", &a, &e, &ph,
                       (unsigned long long*)&pa, (unsigned long long*)&pk, (unsigned long long*)&bx,
                       (unsigned long long*)&t1, (unsigned long long*)&fl) == 8) {
                done_set.insert({a, e, ph});
                prev_pairs += pa; prev_packed += pk; prev_box += bx; prev_t01 += t1; prev_filt += fl;
            }
        }
        if (!done_set.empty()) fprintf(stderr, "Resumed %zu completed buckets from %s (pairs=%llu)\n",
                                       done_set.size(), ckpt_path.c_str(), (unsigned long long)prev_pairs);
    }

    double t0 = omp_get_wtime();
    SeamStore store;
    store.build(W_MAX, PMAX, H_MAX);

    vector<array<int, 3>> buckets;
    for (int a = 28; a < N_H; a++)
        for (int e = 0; e <= 28; e++)
            if (store.num[a][e][0] + store.num[a][e][1])
                for (int ph = 0; ph < 2; ph++)
                    if (!done_set.count({a, e, ph}))
                        buckets.push_back({a, e, ph});
    sort(buckets.begin(), buckets.end(), [&](const auto &x, const auto &y) {
        return (store.num[x[0]][x[1]][0] + store.num[x[0]][x[1]][1]) >
               (store.num[y[0]][y[1]][0] + store.num[y[0]][y[1]][1]);
    });
    fprintf(stderr, "Running %zu remaining buckets (PMAX=%d W_MAX=%d H_MAX=%d only_p_eq=%d, 5 threads)...\n",
            buckets.size(), PMAX, W_MAX, H_MAX, (int)only_p_eq);
    for (size_t k = 0; k < min<size_t>(10, buckets.size()); k++) {
        int a = buckets[k][0], e = buckets[k][1], ph = buckets[k][2];
        int ab = N_H - a, eb = (ph == 0 ? 27 : 28) - (a - e);
        u64 nl = store.num[a][e][0] + store.num[a][e][1];
        u64 nr = (eb >= 0 && eb <= 28 && ab - eb >= 0 && ab - eb <= 28) ? store.num[ab][eb][0] : 0;
        fprintf(stderr, "  top #%zu: (%d,%d,ph=%d) L=%llu R=%llu\n", k, a, e, ph, (unsigned long long)nl, (unsigned long long)nr);
    }
    fflush(stderr);

    atomic<u64> tot_pairs{prev_pairs}, tot_packed{prev_packed}, tot_box{prev_box}, tot_t01{prev_t01}, tot_filt{prev_filt};
    atomic<u64> tot_nl{0}, tot_np{0}, tot_ns{0}, tot_npr{0}, tot_nb{0};
    atomic<bool> found{false};
    atomic<size_t> done{0};
    #pragma omp parallel for num_threads(5) schedule(dynamic, 1)
    for (size_t i = 0; i < buckets.size(); i++) {
        int a = buckets[i][0], e = buckets[i][1], ph = buckets[i][2];
        double tb = omp_get_wtime();
        TierStats bs;
        process_bucket_AE(store, a, e, ph, PMAX, H_MAX, bs, only_p_eq, (int)i);
        double dt = omp_get_wtime() - tb;
        u64 pa = bs.pairs, pk = bs.packed, bx = bs.box, t1 = bs.tier01, fl = bs.filt;
        tot_pairs += pa; tot_packed += pk; tot_box += bx; tot_t01 += t1; tot_filt += fl;
        tot_nl += bs.ns_load; tot_np += bs.ns_proj; tot_ns += bs.ns_score;
        tot_npr += bs.ns_pair; tot_nb += bs.ns_box;
        if (bs.found.load()) found = true;
        size_t d = ++done;
        #pragma omp critical
        {
            if (!ckpt_path.empty()) {
                ofstream fout(ckpt_path, ios::app);
                fout << "DONE " << a << " " << e << " " << ph << " " << pa << " " << pk << " " << bx << " " << t1 << " " << fl << "\n";
            }
            if (dt >= 0.5 || d % 25 == 0 || d == buckets.size() || bs.found.load()) {
                fprintf(stderr, "  bk %zu/%zu (%d,%d,ph=%d) dt=%.2fs [ld=%.1f pr=%.1f sc=%.1f px=%.1f] pairs=%llu pk=%llu box=%llu t01=%llu filt=%llu | TOT=%.2fs p=%llu f=%d\n",
                        d, buckets.size(), a, e, ph, dt,
                        bs.ns_load / 1e9, bs.ns_proj / 1e9, bs.ns_score / 1e9,
                        bs.ns_pair / 1e9,
                        (unsigned long long)pa, (unsigned long long)pk, (unsigned long long)bx,
                        (unsigned long long)t1, (unsigned long long)fl,
                        omp_get_wtime() - t0, (unsigned long long)tot_pairs.load(), (int)found.load());
                fflush(stderr);
            }
        }
    }
    fprintf(stderr, "DONE PMAX=%d W_MAX=%d H_MAX=%d: dt=%.2fs pairs=%llu packed=%llu box=%llu tier01=%llu filt=%llu found=%d\n",
            PMAX, W_MAX, H_MAX, omp_get_wtime() - t0,
            (unsigned long long)tot_pairs.load(), (unsigned long long)tot_packed.load(),
            (unsigned long long)tot_box.load(), (unsigned long long)tot_t01.load(),
            (unsigned long long)tot_filt.load(), (int)found.load());
    fprintf(stderr, "PHASES (thread-sum s): load=%.2f proj=%.2f score=%.2f pair_only=%.2f box=%.2f\n",
            tot_nl.load() / 1e9, tot_np.load() / 1e9, tot_ns.load() / 1e9,
            (tot_npr.load() - tot_nb.load()) / 1e9, tot_nb.load() / 1e9);
    return found.load() ? 42 : 0;
}
```

### `test_h_avx.hpp` (`sha256: 684f29dee8dfe4f369bee8b840a115f156000b89e6c4a5085a536ff4f3d57e0c`)

```cpp
#pragma once
#include <immintrin.h>

// Fused AVX-512BW+VL 256-bit (16 rows x 16 cols of u16) tier01 + prop + dfs for S100a (W <= 11, H <= 14).
// Row r (0 <= r < H+2 <= 16) sits in uint16 lane r. Box sits at rows [1..H], cols [2..W+1].
// Bits [0, 1] and [W+2..15] and rows [0, H+1] belong to exterior `ex`.

struct AvxGeom {
    int W, H, L;
    __mmask16 valid_up, valid_dn;
    __m256i idx_up, idx_dn, all, bx, ex, ep_base, op_base;
    void init(int W_, int H_) {
        W = W_; H = H_; L = H + 2;
        assert(W >= 1 && W <= 11 && H >= 1 && L <= 16);
        valid_up = (__mmask16)(((1u << L) - 1u) & 0xFFFEu);
        valid_dn = (__mmask16)((1u << (L - 1)) - 1u);
        idx_up = _mm256_setr_epi16(0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
        idx_dn = _mm256_setr_epi16(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 15);
        u16 a[16] = {}, b[16] = {}, ep[16] = {};
        u16 bmask = (u16)(((1u << W) - 1u) << 2);
        for (int r = 0; r < L; r++) {
            a[r] = 0xFFFFu;
            if (r >= 1 && r <= H) b[r] = bmask;
            ep[r] = (r & 1) ? 0xAAAAu : 0x5555u;
        }
        all = _mm256_loadu_si256((const __m256i *)a);
        bx = _mm256_loadu_si256((const __m256i *)b);
        ex = _mm256_andnot_si256(bx, all);
        ep_base = _mm256_loadu_si256((const __m256i *)ep);
        op_base = _mm256_xor_si256(all, ep_base);
    }
    inline __m256i left(__m256i v) const { return _mm256_slli_epi16(v, 1); }
    inline __m256i right(__m256i v) const { return _mm256_srli_epi16(v, 1); }
    inline __m256i up(__m256i v) const { return _mm256_maskz_permutexvar_epi16(valid_up, idx_up, v); }
    inline __m256i dn(__m256i v) const { return _mm256_maskz_permutexvar_epi16(valid_dn, idx_dn, v); }
    inline __m256i nb(__m256i v) const {
        return _mm256_or_si256(_mm256_or_si256(left(v), right(v)), _mm256_or_si256(up(v), dn(v)));
    }
    inline __m256i nbf(__m256i v) const {
        return _mm256_or_si256(nb(v), _mm256_and_si256(v, ex));
    }
    inline __m256i two(__m256i v) const {
        __m256i l = left(v), r = right(v), u = up(v), d = dn(v);
        __m256i lr = _mm256_and_si256(l, r), ud = _mm256_and_si256(u, d);
        __m256i LR = _mm256_or_si256(l, r), UD = _mm256_or_si256(u, d);
        return _mm256_or_si256(_mm256_or_si256(lr, ud), _mm256_and_si256(LR, UD));
    }
    inline void deg(__m256i v, __m256i &d2, __m256i &d3, __m256i &d4) const {
        __m256i l = left(v), r = right(v), u = up(v), d = dn(v);
        __m256i lr = _mm256_and_si256(l, r), ud = _mm256_and_si256(u, d);
        __m256i LR = _mm256_or_si256(l, r), UD = _mm256_or_si256(u, d);
        d2 = _mm256_or_si256(_mm256_or_si256(lr, ud), _mm256_and_si256(LR, UD));
        d3 = _mm256_or_si256(_mm256_and_si256(lr, UD), _mm256_and_si256(ud, LR));
        d4 = _mm256_and_si256(lr, ud);
    }
    inline __m256i pair_r(__m256i a, __m256i b) const {
        return _mm256_and_si256(_mm256_and_si256(nb(a), nb(b)), two(_mm256_or_si256(a, b)));
    }
    inline __m256i step_f(__m256i cur, __m256i free_m, int steps) const {
        for (int s = 0; s < steps; s++) cur = _mm256_and_si256(nbf(cur), free_m);
        return nbf(cur);
    }
    inline __m256i step_p(__m256i cur, __m256i pl_m, int steps) const {
        for (int s = 0; s < steps; s++) cur = _mm256_and_si256(nb(cur), pl_m);
        return nb(cur);
    }
};

static AvxGeom G_AVX[12][15]; // [W][H], W<=11, H<=14

static inline void init_avx_geom() {
    for (int w = 1; w <= 11; w++)
        for (int h = 1; h <= 14; h++)
            G_AVX[w][h].init(w, h);
}

static inline __m256i avx_or(__m256i a, __m256i b) { return _mm256_or_si256(a, b); }
static inline __m256i avx_and(__m256i a, __m256i b) { return _mm256_and_si256(a, b); }
static inline __m256i avx_an(__m256i a, __m256i b) { return _mm256_andnot_si256(b, a); } // a & ~b
static inline __m256i avx_z() { return _mm256_setzero_si256(); }
static inline bool avx_any(__m256i v) { return !_mm256_testz_si256(v, v); }
static inline bool avx_eq(__m256i a, __m256i b) {
    __m256i x = _mm256_xor_si256(a, b);
    return _mm256_testz_si256(x, x);
}
static inline int avx_pc(__m256i v) {
    __m256i c = _mm256_popcnt_epi64(v);
    u64 a = (u64)_mm256_extract_epi64(c, 0) + (u64)_mm256_extract_epi64(c, 1);
    u64 b = (u64)_mm256_extract_epi64(c, 2) + (u64)_mm256_extract_epi64(c, 3);
    return (int)(a + b);
}
static inline int avx_ctz(__m256i v) {
    u64 w0 = (u64)_mm256_extract_epi64(v, 0); if (w0) return __builtin_ctzll(w0);
    u64 w1 = (u64)_mm256_extract_epi64(v, 1); if (w1) return 64 + __builtin_ctzll(w1);
    u64 w2 = (u64)_mm256_extract_epi64(v, 2); if (w2) return 128 + __builtin_ctzll(w2);
    return 192 + __builtin_ctzll((u64)_mm256_extract_epi64(v, 3));
}
static inline bool avx_single(__m256i v) {
    u64 w0 = (u64)_mm256_extract_epi64(v, 0), w1 = (u64)_mm256_extract_epi64(v, 1);
    u64 w2 = (u64)_mm256_extract_epi64(v, 2), w3 = (u64)_mm256_extract_epi64(v, 3);
    int nz = (w0 != 0) + (w1 != 0) + (w2 != 0) + (w3 != 0);
    if (nz != 1) return false;
    u64 x = w0 | w1 | w2 | w3;
    return (x & (x - 1)) == 0;
}
static inline __m256i avx_bit(int b) {
    alignas(32) u64 w[4] = {};
    w[b >> 6] = 1ULL << (b & 63);
    return _mm256_load_si256((const __m256i *)w);
}

static bool verify_full_ordinary_P_avx(const int *placed, int W, int H, string &out_moves) {
    // placed[i] = row * 16 + col (row in 0..H+1, col in 0..15; box is rows 1..H, cols 2..W+1).
    const int S6 = 30, H6 = H + 16;
    assert(S6 * H6 <= 1024);
    u8 occ[1024] = {}; int full[N_LEN]; for (int i = 0; i < N_LEN; i++) full[i] = -1;
    for (int i : G_MARKED) {
        int r = (placed[i] >> 4) + 7;
        int c = (placed[i] & 15) + 6;
        int p = r * S6 + c;
        assert(r >= 1 && r < H6 - 1 && c >= 1 && c < S6 - 1);
        full[i] = p; occ[p] = 1;
    }
    int gaps[6][3] = {{32, 35, 2}, {82, 85, 2}, {26, 31, 4}, {9, 15, 5}, {89, 96, 6}, {64, 76, 11}};
    int dirs[4] = {-1, 1, -S6, S6};
    auto dfs_pre = [&](auto &&self, int idx_p, int pos_c) -> bool {
        if (idx_p < 0) return true;
        for (int d : dirs) {
            int nxt = pos_c + d;
            if (!occ[nxt]) { occ[nxt] = 1; full[idx_p] = nxt; if (self(self, idx_p - 1, nxt)) return true; occ[nxt] = 0; }
        }
        return false;
    };
    function<bool(int)> fill_g;
    auto dfs_gap = [&](auto &&self, int gi, int pos_c, int rem, int tgt) -> bool {
        if (abs(pos_c / S6 - tgt / S6) + abs(pos_c % S6 - tgt % S6) > rem + 1) return false;
        if (rem == 0) return fill_g(gi + 1);
        for (int d : dirs) {
            int nxt = pos_c + d;
            if (!occ[nxt]) {
                occ[nxt] = 1; full[gaps[gi][0] + (gaps[gi][2] - rem + 1)] = nxt;
                if (self(self, gi, nxt, rem - 1, tgt)) return true;
                occ[nxt] = 0;
            }
        }
        return false;
    };
    fill_g = [&](int gi) -> bool {
        if (gi == 6) return dfs_pre(dfs_pre, 5, full[6]);
        return dfs_gap(dfs_gap, gi, full[gaps[gi][0]], gaps[gi][2], full[gaps[gi][1]]);
    };
    if (!fill_g(0)) return false;
    out_moves.resize(N_LEN - 1);
    for (int i = 0; i < N_LEN - 1; i++) {
        int r1 = full[i] / S6, c1 = full[i] % S6, r2 = full[i + 1] / S6, c2 = full[i + 1] % S6;
        out_moves[i] = (c2 == c1 + 1) ? 'R' : (c2 == c1 - 1) ? 'L' : (r2 == r1 + 1) ? 'U' : 'D';
    }
    return true;
}

static void test_H_avx256(const u16 *raw_rows, int W, int H, TierStats &stats, bool only_check_walk = false, int min_c = 49) {
    const AvxGeom &g = G_AVX[W][H];
    alignas(32) u16 hbuf[16] = {};
    for (int r = 0; r < H; r++) hbuf[r + 1] = (u16)(raw_rows[r] << 2);
    __m256i Hb = _mm256_load_si256((const __m256i *)hbuf);
    __m256i E = (avx_pc(avx_and(Hb, g.ep_base)) == 28) ? g.ep_base : g.op_base;
    __m256i O = _mm256_xor_si256(g.all, E);

    __m256i d2, Y, I4; g.deg(Hb, d2, Y, I4);
    __m256i X = avx_an(d2, Hb), I = avx_and(I4, Hb), Bm = avx_an(Hb, I), R = avx_and(Bm, Y);
    int xa = avx_pc(avx_and(X, E)), xb = avx_pc(avx_and(X, O));
    if (xa < 4 || xb < 5) return;
    int sa = 13 - avx_pc(avx_and(I, E)), sb = 14 - avx_pc(avx_and(I, O));
    __m256i tr2, tr, qd; g.deg(R, tr2, tr, qd);
    __m256i tq = avx_an(avx_or(tr, qd), Hb);
    int da = sa - avx_pc(avx_and(tq, O)), db = sb - avx_pc(avx_and(tq, E));
    if (da < 0 || db < 0) return;
    __m256i F = avx_an(X, Y), conf = avx_and(g.two(F), Hb);
    if (avx_pc(avx_and(conf, E)) > 2 * (xb - 5) || avx_pc(avx_and(conf, O)) > 2 * (xa - 4)) return;

    __m256i sat = avx_or(da == 0 ? O : avx_z(), db == 0 ? E : avx_z());
    __m256i Nm = avx_or(avx_and(R, g.nb(X)), avx_and(Bm, g.nb(avx_an(X, avx_and(sat, tr2)))));
    int na = avx_pc(avx_and(Nm, E)), nbc = avx_pc(avx_and(Nm, O));
    if (na < 10 || nbc < 8) return;
    __m256i forced = avx_and(X, avx_or(xa == 4 ? E : avx_z(), xb == 5 ? O : avx_z()));
    __m256i free_m = avx_an(g.all, avx_or(Hb, forced));
    __m256i ord = g.nbf(free_m);
    __m256i plow = avx_an(free_m, avx_and(sat, g.nb(R)));
    __m256i npo = g.nbf(avx_and(plow, ord));
    __m256i U = avx_and(avx_an(Nm, Y), npo);
    if (avx_pc(avx_and(U, E)) < 2 || !avx_any(avx_and(U, O))) return;
    __m256i must = avx_or(avx_and(Hb, g.nb(avx_and(forced, F))),
                          avx_and(Nm, avx_or(na == 10 ? E : avx_z(), nbc == 8 ? O : avx_z())));
    __m256i Bm_nm = avx_an(Bm, must);
    __m256i P = avx_and(avx_and(Bm_nm, g.nbf(avx_and(free_m, ord))), avx_or(Y, npo));
    __m256i pl = avx_or(I, avx_and(Bm_nm, avx_or(sa > 0 ? E : avx_z(), sb > 0 ? O : avx_z())));
    if (avx_any(avx_an(Hb, avx_or(pl, avx_or(Nm, P))))) return;

    __m256i mid = avx_and(avx_and(pl, E), g.pair_r(P, Nm));
    if (avx_pc(mid) < 2 || avx_pc(avx_and(mid, I)) < 2 - sa) return;
    __m256i E0 = avx_and(P, g.nb(mid));
    if (avx_pc(E0) < 2) return;
    __m256i D = avx_and(Nm, g.nb(Nm));
    __m256i npl = g.nb(pl), Lr = avx_and(Nm, npl), LP = avx_and(P, npl);
    __m256i Qm = avx_and(X, g.nb(Lr));
    if (avx_pc(avx_and(Qm, E)) < 4 || avx_pc(avx_and(Qm, O)) < 4) return;

    __m256i Nm_mid = avx_and(Nm, g.nb(mid));
    __m256i H87 = avx_and(X, g.pair_r(Nm_mid, U));
    __m256i H19 = avx_and(X, g.pair_r(Nm_mid, Lr));
    if (!avx_any(H87) || !avx_any(H19)) return;
    __m256i H86 = avx_and(U, g.nb(H87));
    __m256i H83 = avx_and(LP, g.nbf(avx_and(free_m, g.nbf(avx_and(plow, g.nb(H86))))));
    if (!avx_any(H83)) return;
    __m256i H98 = avx_and(avx_and(X, O), g.pair_r(U, Lr));
    __m256i H97 = avx_and(U, g.nb(H98));
    __m256i H90 = avx_and(E0, g.step_f(H97, free_m, 6));
    __m256i H89 = avx_and(mid, g.nb(H90));
    __m256i H88 = avx_and(Nm, g.nb(H89));
    H87 = avx_and(H87, g.nb(H88));
    H86 = avx_and(H86, g.nb(H87));
    H83 = avx_and(H83, g.nbf(avx_and(free_m, g.nbf(avx_and(plow, g.nb(H86))))));
    if (!avx_any(H87) || !avx_any(H83) || !avx_any(H89)) return;

    __m256i nP = g.nb(P), NP = avx_and(Nm, nP), PP = avx_and(P, nP);
    __m256i H8 = avx_and(avx_and(X, O), g.pair_r(U, NP));
    __m256i H9 = avx_and(Nm, g.nb(H8));
    __m256i H16 = avx_and(E0, g.nb(avx_and(mid, g.nb(avx_and(Nm, g.nb(H19))))));
    __m256i H10 = avx_and(avx_and(P, g.nb(H9)), g.step_f(H16, free_m, 5));
    if (!avx_any(H10)) return;
    __m256i AP = avx_and(X, g.pair_r(NP, Lr));
    __m256i H38 = avx_and(AP, O), H37 = avx_and(NP, g.nb(H38)), H36 = avx_and(P, g.nb(H37));
    __m256i H33 = avx_and(PP, g.step_f(H36, free_m, 2)), H32 = avx_and(PP, g.nb(H33));
    __m256i H25 = avx_and(AP, E), H26 = avx_and(NP, g.nb(H25));
    __m256i H27 = avx_and(avx_and(P, g.nb(H26)), g.step_f(H32, free_m, 4));
    if (!avx_any(H27)) return;
    __m256i DL = avx_and(X, g.pair_r(D, Lr)), DT = avx_and(D, g.nb(DL)), DZ = avx_and(DT, g.nb(DT));
    if (!avx_any(DZ)) return;
    __m256i nDZ = g.nb(DZ), H55 = avx_and(avx_and(DL, E), nDZ), H58 = avx_and(avx_and(DL, O), nDZ);
    __m256i H44 = avx_and(avx_and(X, O), g.two(Lr));

    H97 = avx_and(H97, g.step_f(H90, free_m, 6)); H98 = avx_and(H98, g.nb(H97)); H90 = avx_and(H90, g.step_f(H97, free_m, 6));
    H86 = avx_and(H86, g.nbf(avx_and(plow, g.nbf(avx_and(free_m, g.nb(H83))))));
    H87 = avx_and(H87, g.nb(H86)); H88 = avx_and(H88, g.nb(H87));
    H89 = avx_and(H89, g.pair_r(H88, H90));
    __m256i nH89 = g.nb(H89); H90 = avx_and(H90, nH89); H88 = avx_and(H88, nH89);
    H8 = avx_and(H8, g.nb(avx_and(H9, g.nb(H10))));
    H9 = avx_and(H9, avx_and(g.nb(H10), g.nb(H8)));
    __m256i H7 = avx_and(U, g.nb(H8));
    H16 = avx_and(H16, g.step_f(H10, free_m, 5));
    __m256i H17 = avx_and(mid, g.pair_r(H16, avx_and(Nm, g.nb(H19))));
    H16 = avx_and(H16, g.nb(H17));
    __m256i H18 = avx_and(Nm, avx_and(g.nb(H17), g.nb(H19)));
    H19 = avx_and(H19, g.nb(H18));
    H32 = avx_and(H32, g.step_f(H27, free_m, 4)); H33 = avx_and(H33, g.nb(H32));
    H36 = avx_and(H36, g.step_f(H33, free_m, 2)); H37 = avx_and(H37, g.nb(H36)); H38 = avx_and(H38, g.nb(H37));
    H26 = avx_and(H26, g.nb(H27)); H25 = avx_and(H25, g.nb(H26));
    if (!avx_any(H87) || !avx_any(H19) || !avx_any(H17) || !avx_any(H89) || !avx_any(H38) || !avx_any(H25) || !avx_any(H7) || !avx_any(H98)) return;

    __m256i H20 = avx_and(Lr, g.nb(H19)), H24 = avx_and(Lr, g.nb(H25));
    __m256i H39 = avx_and(Lr, g.nb(H38)), H43 = avx_and(Lr, g.nb(H44));
    __m256i nH55 = g.nb(H55), nH58 = g.nb(H58);
    __m256i H54 = avx_and(Lr, nH55), H56 = avx_and(DZ, nH55);
    __m256i H57 = avx_and(DZ, nH58), H59 = avx_and(Lr, nH58), H99 = avx_and(Lr, g.nb(H98));
    __m256i u1 = avx_or(H17, H89), u2 = avx_or(avx_or(H88, H90), avx_or(H16, H18));
    __m256i u3 = avx_or(avx_or(H19, H25), avx_or(H55, H87));
    __m256i u4 = avx_or(avx_or(H58, H44), avx_or(avx_or(H8, H38), H98));
    __m256i pE = avx_or(avx_or(H10, H16), avx_or(avx_or(H32, H36), H90));
    __m256i u5 = avx_or(avx_or(H27, H33), H83);
    __m256i u6 = avx_or(avx_or(H7, H97), avx_or(avx_or(H9, H37), u5));
    __m256i lnE = avx_or(avx_or(H20, H24), avx_or(avx_or(H54, H18), H88));
    __m256i lnO = avx_or(avx_or(H39, H43), avx_or(H59, H99));
    __m256i u7 = avx_or(avx_or(H7, H9), avx_or(avx_or(H37, lnO), avx_or(H57, H97)));
    __m256i u8 = avx_or(avx_or(lnE, H26), avx_or(H56, H86));
    __m256i u9 = avx_or(u8, pE);
    if (avx_pc(u1) < 2 || avx_pc(avx_and(u1, I)) < 2 - sa || avx_pc(u2) < 4 || avx_pc(u3) < 4 || avx_pc(u4) < 5) return;
    if (avx_pc(pE) < 5 || avx_pc(u5) < 3 || avx_pc(u6) < 7 || avx_pc(lnE) < 5 || avx_pc(lnO) < 5) return;
    if (avx_pc(u7) < 10 || avx_pc(u8) < 8 || avx_pc(u9) < 13) return;
    H20 = avx_and(H20, g.step_p(H24, pl, 3));
    H39 = avx_and(H39, g.step_p(H43, pl, 3));
    if (!avx_any(H20) || !avx_any(H39)) return;
    if (!only_check_walk) stats.tier01++;

    // Build initial domains directly in __m256i (zero B256 conversion!)
    __m256i dom[N_LEN], uarr[5] = {pl, X, Nm, P, U};
    __m256i fe = avx_or(free_m, g.ex);
    for (int i = 6; i < N_LEN; i++) {
        int kd = G_KIND[i]; __m256i par = ((i & 1) == 0) ? E : O;
        dom[i] = (kd < 0) ? (G_NO_STAY[i] ? avx_and(fe, par) : avx_or(avx_and(free_m, par), g.ex)) : avx_and(uarr[kd], par);
    }
    dom[6] = avx_and(dom[6], H7); dom[7] = avx_and(dom[7], H8); dom[8] = avx_and(dom[8], H9); dom[9] = avx_and(dom[9], H10);
    dom[15] = avx_and(dom[15], H16); dom[16] = avx_and(dom[16], H17); dom[17] = avx_and(dom[17], H18); dom[18] = avx_and(dom[18], H19); dom[19] = avx_and(dom[19], H20);
    dom[23] = avx_and(dom[23], H24); dom[24] = avx_and(dom[24], H25); dom[25] = avx_and(dom[25], H26); dom[26] = avx_and(dom[26], H27);
    dom[31] = avx_and(dom[31], H32); dom[32] = avx_and(dom[32], H33); dom[35] = avx_and(dom[35], H36); dom[36] = avx_and(dom[36], H37); dom[37] = avx_and(dom[37], H38); dom[38] = avx_and(dom[38], H39);
    dom[42] = avx_and(dom[42], H43); dom[43] = avx_and(dom[43], H44);
    dom[53] = avx_and(dom[53], H54); dom[54] = avx_and(dom[54], H55); dom[55] = avx_and(dom[55], H56); dom[56] = avx_and(dom[56], H57); dom[57] = avx_and(dom[57], H58); dom[58] = avx_and(dom[58], H59);
    dom[82] = avx_and(dom[82], H83); dom[85] = avx_and(dom[85], H86); dom[86] = avx_and(dom[86], H87); dom[87] = avx_and(dom[87], H88); dom[88] = avx_and(dom[88], H89); dom[89] = avx_and(dom[89], H90);
    dom[96] = avx_and(dom[96], H97); dom[97] = avx_and(dom[97], H98); dom[98] = avx_and(dom[98], H99); dom[99] = avx_and(dom[99], (sb > 0 ? O : I));

    static constexpr int Q_IDS[9] = {7, 18, 24, 37, 43, 54, 57, 86, 97};
    static constexpr int GAPS[6][3] = {{9, 15, 5}, {26, 31, 4}, {32, 35, 2}, {64, 76, 11}, {82, 85, 2}, {89, 96, 6}};
    auto prop = [&](__m256i *dc) -> bool {
        for (int ps = 0; ps < 6; ps++) {
            bool ch = false;
            __m256i a = dc[6], b = dc[6], c = dc[6], e = dc[6];
            for (int i = 7; i < N_LEN; i++) {
                __m256i y = dc[i];
                __m256i l = avx_and(g.left(avx_or(a, avx_or(c, e))), y);
                __m256i r = avx_and(g.right(avx_or(b, avx_or(c, e))), y);
                __m256i u = avx_and(g.up(avx_or(a, avx_or(b, c))), y);
                __m256i d = avx_and(g.dn(avx_or(a, avx_or(b, e))), y);
                __m256i ht = avx_or(avx_or(l, r), avx_or(u, d));
                if (!G_FWD_NS[i]) {
                    __m256i w = avx_and(avx_and(avx_or(avx_or(a, b), avx_or(c, e)), g.ex), y);
                    ht = avx_or(ht, w);
                    __m256i we = avx_and(ht, g.ex);
                    a = avx_or(l, we); b = avx_or(r, we); c = avx_or(u, we); e = avx_or(d, we);
                } else {
                    a = l; b = r; c = u; e = d;
                }
                if (G_KIND[i] >= 0 && !avx_any(ht)) return false;
                if (!avx_eq(ht, y)) { dc[i] = ht; ch = true; }
            }
            a = b = c = e = dc[N_LEN - 1];
            for (int i = N_LEN - 2; i >= 6; i--) {
                __m256i y = dc[i];
                __m256i l = avx_and(g.left(avx_or(a, avx_or(c, e))), y);
                __m256i r = avx_and(g.right(avx_or(b, avx_or(c, e))), y);
                __m256i u = avx_and(g.up(avx_or(a, avx_or(b, c))), y);
                __m256i d = avx_and(g.dn(avx_or(a, avx_or(b, e))), y);
                __m256i ht = avx_or(avx_or(l, r), avx_or(u, d));
                if (!G_BWD_NS[i]) {
                    __m256i w = avx_and(avx_and(avx_or(avx_or(a, b), avx_or(c, e)), g.ex), y);
                    ht = avx_or(ht, w);
                    __m256i we = avx_and(ht, g.ex);
                    a = avx_or(l, we); b = avx_or(r, we); c = avx_or(u, we); e = avx_or(d, we);
                } else {
                    a = l; b = r; c = u; e = d;
                }
                if (G_KIND[i] >= 0 && !avx_any(ht)) return false;
                if (!avx_eq(ht, y)) { dc[i] = ht; ch = true; }
            }
            __m256i q_fix = avx_z();
            for (int qi : Q_IDS) {
                __m256i dm = dc[qi];
                if (avx_single(dm)) { if (avx_any(avx_and(dm, q_fix))) return false; q_fix = avx_or(q_fix, dm); }
            }
            if (avx_any(q_fix)) {
                if (avx_any(avx_and(g.two(avx_and(q_fix, F)), Hb))) return false;
                for (int i = 6; i < N_LEN; i++) {
                    if ((G_KIND[i] < 0 || (G_KIND[i] == 1 && !avx_single(dc[i]))) && avx_any(avx_and(dc[i], q_fix))) {
                        __m256i nw = avx_an(dc[i], q_fix); if (!avx_any(nw)) return false; dc[i] = nw; ch = true;
                    }
                }
            }
            __m256i nf = avx_z(), ne = avx_z(), qf = avx_z(), qe = avx_z(), rf = avx_z(), re = avx_z();
            for (int i : G_NE) nf = avx_or(nf, dc[i]); for (int i : G_NO) ne = avx_or(ne, dc[i]);
            for (int i : G_QE) qf = avx_or(qf, dc[i]); for (int i : G_QO) qe = avx_or(qe, dc[i]);
            for (int i : G_RE) rf = avx_or(rf, dc[i]); for (int i : G_RO) re = avx_or(re, dc[i]);
            __m256i ruo = avx_or(rf, nf), rue = avx_or(re, ne);
            int cn1 = avx_pc(nf), cn2 = avx_pc(ne), cq1 = avx_pc(qf), cq2 = avx_pc(qe), cr1 = avx_pc(ruo), cr2 = avx_pc(rue);
            if (cn1 < 10 || cn2 < 8 || cq1 < 4 || cq2 < 5 || cr1 < 15 || cr2 < 13) return false;
            __m256i mq = avx_or(cq1 == 4 ? qf : avx_z(), cq2 == 5 ? qe : avx_z());
            __m256i mn = avx_or(avx_or(cn1 == 10 ? nf : avx_z(), cn2 == 8 ? ne : avx_z()), avx_and(Hb, g.nb(avx_an(mq, Y))));
            __m256i nu_s = avx_or(mn, avx_or(cr1 == 15 ? ruo : avx_z(), cr2 == 13 ? rue : avx_z()));
            if (avx_any(mq) || avx_any(mn) || avx_any(nu_s)) {
                for (int i = 6; i < N_LEN; i++) {
                    int kd = G_KIND[i]; __m256i nw = dc[i];
                    if (kd < 0) nw = avx_an(nw, mq);
                    else if (kd == 0) nw = avx_an(nw, nu_s);
                    else if (kd == 3) nw = avx_an(nw, mn);
                    else continue;
                    if (!avx_any(nw)) return false;
                    if (!avx_eq(nw, dc[i])) { dc[i] = nw; ch = true; }
                }
            }
            __m256i used = avx_z(), multi = avx_z(), fixed = avx_z();
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                __m256i dm = dc[i];
                if (avx_single(dm)) { if (avx_any(avx_and(dm, fixed))) return false; fixed = avx_or(fixed, dm); }
                multi = avx_or(multi, avx_and(dm, used)); used = avx_or(used, dm);
            }
            if (avx_any(avx_an(Hb, used))) return false;
            __m256i only = avx_an(Hb, multi);
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                __m256i dm = dc[i], sa_ = avx_and(dm, only);
                if (avx_any(sa_)) { if (!avx_single(sa_)) return false; if (!avx_eq(dm, sa_)) { dc[i] = sa_; ch = true; } }
                else if (!avx_single(dm) && avx_any(avx_and(dm, fixed))) {
                    __m256i nw = avx_an(dm, fixed); if (!avx_any(nw)) return false; dc[i] = nw; ch = true;
                }
            }
            if (!ch) break;
        }
        return true;
    };

    if (!prop(dom)) return;
    if (!only_check_walk) stats.filt++;

    auto dfs = [&](auto &&self, __m256i *dc, bool do_prop) -> bool {
        if (do_prop && !prop(dc)) return false;
        int placed[N_LEN], best_i = -1, best_sz = 999;
        for (int i : G_MARKED) {
            int sz = avx_pc(dc[i]);
            if (sz == 1) placed[i] = avx_ctz(dc[i]);
            else { placed[i] = -1; if (sz < best_sz) { best_sz = sz; best_i = i; } }
        }
        for (int k = 0; k < 6; k++) {
            int a = GAPS[k][0], b = GAPS[k][1], gl = GAPS[k][2];
            if (placed[a] >= 0 && placed[b] >= 0) {
                int dist = abs((placed[a] >> 4) - (placed[b] >> 4)) + abs((placed[a] & 15) - (placed[b] & 15));
                if (dist > gl + 1 || ((dist ^ (gl + 1)) & 1)) return false;
            }
        }
        if (best_i < 0) {
            string mv;
            if (verify_full_ordinary_P_avx(placed, W, H, mv)) {
                int cc = verify_walk(mv.c_str());
                if (cc >= min_c) {
                    if (!stats.found.exchange(true)) {
                        stats.witness = mv;
                        if (!only_check_walk) { fprintf(stderr, "FOUND C=%d S100a FOLD: %s\n", cc, mv.c_str()); fflush(stderr); }
                    }
                    return true;
                }
            }
            return false;
        }
        __m256i m = dc[best_i];
        alignas(32) u64 mw[4]; _mm256_store_si256((__m256i *)mw, m);
        for (int wi = 0; wi < 4; wi++) {
            u64 ww = mw[wi];
            while (ww) {
                u64 lsb = ww & -ww; ww ^= lsb;
                alignas(32) __m256i nd[N_LEN]; memcpy(nd, dc, sizeof(nd));
                alignas(32) u64 bw[4] = {}; bw[wi] = lsb;
                nd[best_i] = _mm256_load_si256((const __m256i *)bw);
                if (self(self, nd, true)) return true;
            }
        }
        return false;
    };
    dfs(dfs, dom, false);
}
```

### `s100a_w10_11_seam.cpp` (`sha256: bf4c25fab2e8f2814230b018e078af3bb29d49fae7674e3b4ebd0af0e8797b2f`)

```cpp
// Exact, sound SeamStore+U-DP+score_one_half+AVX-512 verifier for S100a n_empty == 0 in:
//   W=11, H=11 (max_er=0)
//   W=10, H=12 (max_er=0)
//   W=10, H=11 (max_er=1)
//   W=10, H=10 (max_er=2)
// Uses exact row-run restriction (RUN <= 1 + max_er), exact column-excess tracking (ended = (ended|prev)&~y),
// exact height cut (ht = H/2, hb = H - ht), U-DP over good_rows, score_one_half (generalized to W<=11),
// AVX-512 packed matching, and fused test_H_avx256!
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <immintrin.h>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
static const char *WALK48 =
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU";

constexpr int N_LEN = 100;
constexpr int N_H = 55;
constexpr int P_MAX = 22;
constexpr int SLOTS = 16;
constexpr u32 REQ_ALL30 = (1u << 30) - 1u;
constexpr u64 MASK64 = []() constexpr {
    u64 m = 0; for (int i = 0; i < 10; i++) m |= 32ULL << (6 * i); return m;
}();

static int G_KIND[N_LEN];
static bool G_EXACT[N_LEN], G_NO_STAY[N_LEN], G_FWD_NS[N_LEN], G_BWD_NS[N_LEN];
static vector<int> G_MARKED, G_NE, G_NO, G_QE, G_QO, G_RE, G_RO;
static u8 PC11[2048], RUN11[2048];
static u16 REV11[2048];

static inline u64 now_ns() {
    return (u64)chrono::duration_cast<chrono::nanoseconds>(chrono::steady_clock::now().time_since_epoch()).count();
}

static void init_globals() {
    bool is_q[N_LEN] = {};
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') is_q[i] = true;
    int ns[] = {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95};
    for (int x : ns) G_NO_STAY[x] = true;
    for (int i = 0; i < N_LEN; i++) {
        if (S100A[i] == 'P') G_KIND[i] = is_q[i] ? 1 : -1;
        else {
            bool tq = (i > 0 && is_q[i - 1]) || (i + 1 < N_LEN && is_q[i + 1]);
            bool tr = (i > 0 && S100A[i - 1] == 'P' && !is_q[i - 1]) ||
                      (i + 1 < N_LEN && S100A[i + 1] == 'P' && !is_q[i + 1]);
            G_KIND[i] = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
        }
        G_EXACT[i] = (i >= 6) && (G_KIND[i] >= 0 || G_NO_STAY[i]);
        if (i >= 6 && G_KIND[i] >= 0) {
            G_MARKED.push_back(i);
            if (G_KIND[i] == 2 || G_KIND[i] == 4) ((i & 1) == 0 ? G_NE : G_NO).push_back(i);
            if (G_KIND[i] == 1) ((i & 1) == 0 ? G_QE : G_QO).push_back(i);
            if (G_KIND[i] == 3 || G_KIND[i] == 4) ((i & 1) == 0 ? G_RE : G_RO).push_back(i);
        }
    }
    for (int i = 0; i < N_LEN; i++) {
        G_FWD_NS[i] = i >= 7 && G_EXACT[i] && G_EXACT[i - 1];
        G_BWD_NS[i] = i <= N_LEN - 2 && G_EXACT[i] && G_EXACT[i + 1];
    }
    for (int x = 0; x < 2048; x++) {
        PC11[x] = (u8)__builtin_popcount(x);
        RUN11[x] = (u8)__builtin_popcount(x & ~(x << 1));
        u16 r = 0; for (int b = 0; b < 11; b++) if ((x >> b) & 1) r |= 1u << (10 - b);
        REV11[x] = r;
    }
}

static inline int verify_walk(const char *moves) {
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = moves[i];
        if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else if (m == 'R') x++; else return -1;
        px[i + 1] = x; py[i + 1] = y;
    }
    for (int i = 0; i < N_LEN; i++)
        for (int j = i + 1; j < N_LEN; j++)
            if (px[i] == px[j] && py[i] == py[j]) return -1;
    int c = 0;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H')
        for (int j = i + 2; j < N_LEN; j++) if (S100A[j] == 'H')
            if (abs(px[i] - px[j]) + abs(py[i] - py[j]) == 1) c++;
    return c;
}

struct TierStats {
    u64 pairs = 0, packed = 0, box = 0, tier01 = 0, filt = 0;
    atomic<bool> found{false};
    string witness;
};

#include "test_h_avx.hpp"

// Half-board scorer generalized to W <= 11 (u16 << 2 fits bits 2..12).
struct ScoredHalf { u64 ch1, ch2; u32 orm, id; };

static inline bool score_one_half(const u16 *h_raw, int L, u16 up0, u16 x0_0, u16 i0_0, u16 bm0,
                                  const i8 slack[4], bool is_phase0, bool is_top,
                                  u64 &out_c1, u64 &out_c2, u32 &out_or) {
    u16 h[12], E[12], O[12];
    u16 ep0 = (is_top == is_phase0) ? 0x5555u : 0xAAAAu;
    for (int r = 0; r < L; r++) {
        h[r] = (u16)(h_raw[r] << 2);
        E[r] = (r & 1) ? (u16)~ep0 : ep0;
        O[r] = (u16)~E[r];
    }
    u16 up = (u16)(up0 << 2), x0 = (u16)(x0_0 << 2), i0 = (u16)(i0_0 << 2), bm = (u16)(bm0 << 2);
    auto nb = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : o0) | (r + 1 < L ? a[r + 1] : oL));
    };
    auto deg = [&](const u16 *a, u16 o0, u16 oL, u16 *d2, u16 *d3, u16 *d4) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
            if (d2) d2[r] = lr | ud | (LR & UD);
            if (d3) d3[r] = (lr & UD) | (ud & LR);
            if (d4) d4[r] = lr & ud;
        }
    };
    auto two = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            dst[r] = (l & ri) | (u & d) | ((l | ri) & (u | d));
        }
    };
    auto cnt_p = [&](const u16 *a, const u16 *p) { int s = 0; for (int r = 0; r < L; r++) s += __builtin_popcount(a[r] & p[r]); return s; };
    auto any_m = [&](const u16 *a) { u16 x = 0; for (int r = 0; r < L; r++) x |= a[r]; return x != 0; };
    auto pairHb = [&](const u16 *a, const u16 *b, u16 *dst) {
        u16 na[12], nb_[12], ab[12], tw[12];
        nb(a, bm, 0, na); nb(b, bm, 0, nb_); for (int r = 0; r < L; r++) ab[r] = a[r] | b[r]; two(ab, bm, 0, tw);
        for (int r = 0; r < L; r++) dst[r] = na[r] & nb_[r] & tw[r];
    };
    auto step_f = [&](const u16 *cur, const u16 *free_m, int k, u16 *dst) {
        u16 c1 = up, c2 = 0, ce = 0, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1) | c2) & ~up);
            u16 n2 = (u16)(c1 | (c2 << 1) | (c2 >> 1));
            u16 ne = (u16)(nx[L - 1] | ce | (ce << 1) | (ce >> 1));
            nb(nx, c1, ce, t); for (int r = 0; r < L; r++) nx[r] = t[r] & free_m[r];
            c1 = n1; c2 = n2; ce = ne;
        }
        nb(nx, c1, ce, dst);
    };
    auto step_p = [&](const u16 *cur, const u16 *pl_m, int k, u16 *dst) {
        u16 c1 = up, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1)) & up);
            nb(nx, c1, 0, t); for (int r = 0; r < L; r++) nx[r] = t[r] & pl_m[r];
            c1 = n1;
        }
        nb(nx, c1, 0, dst);
    };
    int qe = slack[0], qo = slack[1], se = slack[2], so = slack[3];
    u16 xl[12], Y[12], il[12], X[12], I[12], Bm[12], rig[12], tr2[12], tr[12], qq[12];
    deg(h, up, 0, xl, Y, il);
    for (int r = 0; r < L; r++) { X[r] = xl[r] & ~h[r]; I[r] = il[r] & h[r]; Bm[r] = h[r] & ~I[r]; rig[r] = Bm[r] & Y[r]; }
    deg(rig, 0, 0, tr2, tr, qq);
    for (int r = 0; r < L; r++) { tr[r] &= ~h[r]; qq[r] &= ~h[r]; }
    int be = cnt_p(tr, O) + cnt_p(qq, O), bo = cnt_p(tr, E) + cnt_p(qq, E);
    int de = se - be, d_o = so - bo;
    if (de < 0 || d_o < 0) return false;
    u16 sat[12], qs[12], req_x[12], free_m[12], prep[12], plow[12], tmp[12], tmp2[12], nqX[12], Xnqs[12], nqXnqs[12], Nm[12], U[12], must[12], P[12], pl[12];
    for (int r = 0; r < L; r++) {
        sat[r] = (de <= 0 ? O[r] : 0) | (d_o <= 0 ? E[r] : 0);
        qs[r] = tr2[r] & ~h[r] & sat[r];
        req_x[r] = qs[r] | (X[r] & ((qe <= 0 ? E[r] : 0) | (qo <= 0 ? O[r] : 0)));
        free_m[r] = (u16)~(h[r] | req_x[r]);
        Xnqs[r] = X[r] & ~qs[r];
    }
    nb(X, x0, 0, nqX); nb(Xnqs, x0, 0, nqXnqs);
    for (int r = 0; r < L; r++) Nm[r] = (rig[r] & nqX[r]) | (Bm[r] & nqXnqs[r]);
    nb(free_m, (u16)~up, 0xFFFFu, tmp); for (int r = 0; r < L; r++) prep[r] = free_m[r] & tmp[r];
    nb(rig, 0, 0, tmp2); for (int r = 0; r < L; r++) plow[r] = free_m[r] & ~(sat[r] & tmp2[r]);
    u16 plow_prep[12]; for (int r = 0; r < L; r++) plow_prep[r] = plow[r] & prep[r];
    nb(plow_prep, (u16)~up, 0xFFFFu, tmp2); for (int r = 0; r < L; r++) U[r] = Nm[r] & ~Y[r] & tmp2[r];
    u16 req_ny[12]; for (int r = 0; r < L; r++) req_ny[r] = req_x[r] & ~Y[r];
    nb(req_ny, 0, 0, tmp); for (int r = 0; r < L; r++) must[r] = h[r] & tmp[r];
    nb(prep, (u16)~up, 0xFFFFu, tmp);
    for (int r = 0; r < L; r++) {
        P[r] = Bm[r] & ~must[r] & tmp[r] & (Y[r] | tmp2[r]);
        pl[r] = I[r] | (Bm[r] & ~must[r] & ((de > 0 ? E[r] : 0) | (d_o > 0 ? O[r] : 0)));
        if (h[r] & ~(pl[r] | Nm[r] | P[r])) return false;
    }
    u16 mid[12], E0[12], D[12], Lr[12], LP[12], NP[12], PP[12], nbb_Nm[12], nh_pl[12], nbb_P[12];
    pairHb(P, Nm, tmp); for (int r = 0; r < L; r++) mid[r] = pl[r] & E[r] & tmp[r];
    nb(mid, up, 0, tmp); for (int r = 0; r < L; r++) E0[r] = P[r] & tmp[r];
    nb(Nm, bm, 0, nbb_Nm); for (int r = 0; r < L; r++) D[r] = Nm[r] & nbb_Nm[r];
    nb(pl, up, 0, nh_pl); for (int r = 0; r < L; r++) { Lr[r] = Nm[r] & nh_pl[r]; LP[r] = P[r] & nh_pl[r]; }
    nb(P, bm, 0, nbb_P); for (int r = 0; r < L; r++) { NP[r] = Nm[r] & nbb_P[r]; PP[r] = P[r] & nbb_P[r]; }

    u16 nh_mid[12], Nm_mid[12], H86[12], H18[12], H85[12], H82[12], H97[12], H96[12], H89[12], H88[12], H87[12];
    nb(mid, up, 0, nh_mid); for (int r = 0; r < L; r++) Nm_mid[r] = Nm[r] & nh_mid[r];
    pairHb(Nm_mid, U, tmp); for (int r = 0; r < L; r++) H86[r] = X[r] & E[r] & tmp[r];
    pairHb(Nm_mid, Lr, tmp); for (int r = 0; r < L; r++) H18[r] = X[r] & E[r] & tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] = U[r] & tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] = LP[r] & tmp[r];
    pairHb(U, Lr, tmp); for (int r = 0; r < L; r++) H97[r] = X[r] & O[r] & tmp[r];
    nb(H97, x0, 0, tmp); for (int r = 0; r < L; r++) H96[r] = U[r] & tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] = E0[r] & tmp[r];
    nb(H89, bm, 0, tmp); for (int r = 0; r < L; r++) H88[r] = mid[r] & tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) H87[r] = Nm[r] & tmp[r];
    nb(H87, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] &= tmp[r];

    u16 H7[12], H8[12], H15[12], H9[12], AP[12], H37[12], H36[12], H35[12], H32[12], H31[12];
    u16 H24[12], H25[12], H26[12], DL[12], DT[12], DZ[12], H54[12], H57[12], H43[12], H16[12], H19[12], H23[12], H38[12], H42[12];
    pairHb(U, NP, tmp); for (int r = 0; r < L; r++) H7[r] = X[r] & O[r] & tmp[r];
    nb(H7, x0, 0, tmp); for (int r = 0; r < L; r++) H8[r] = Nm[r] & tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r];
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = mid[r] & tmp[r];
    nb(tmp2, up, 0, tmp); for (int r = 0; r < L; r++) H15[r] = E0[r] & tmp[r];
    nb(H8, bm, 0, tmp); step_f(H15, free_m, 5, tmp2); for (int r = 0; r < L; r++) H9[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(NP, Lr, tmp); for (int r = 0; r < L; r++) { AP[r] = X[r] & tmp[r]; H37[r] = AP[r] & O[r]; H24[r] = AP[r] & E[r]; }
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H36[r] = NP[r] & tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H35[r] = P[r] & tmp[r];
    step_f(H35, free_m, 2, tmp); for (int r = 0; r < L; r++) H32[r] = PP[r] & tmp[r];
    nb(H32, bm, 0, tmp); for (int r = 0; r < L; r++) H31[r] = PP[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H25[r] = NP[r] & tmp[r];
    nb(H25, bm, 0, tmp); step_f(H31, free_m, 4, tmp2); for (int r = 0; r < L; r++) H26[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(D, Lr, tmp); for (int r = 0; r < L; r++) DL[r] = X[r] & tmp[r];
    nb(DL, x0, 0, tmp); for (int r = 0; r < L; r++) DT[r] = D[r] & tmp[r];
    nb(DT, bm, 0, tmp); for (int r = 0; r < L; r++) DZ[r] = DT[r] & tmp[r];
    nb(DZ, bm, 0, tmp); for (int r = 0; r < L; r++) { H54[r] = DL[r] & E[r] & tmp[r]; H57[r] = DL[r] & O[r] & tmp[r]; }
    two(Lr, bm, 0, tmp); for (int r = 0; r < L; r++) H43[r] = X[r] & O[r] & tmp[r];

    step_f(H89, free_m, 6, tmp); for (int r = 0; r < L; r++) H96[r] &= tmp[r];
    nb(H96, bm, 0, tmp); for (int r = 0; r < L; r++) H97[r] &= tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] &= tmp[r];
    step_f(H82, free_m, 2, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    nb(H85, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H87[r] &= tmp[r];
    pairHb(H87, H89, tmp); for (int r = 0; r < L; r++) H88[r] &= tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) { H89[r] &= tmp[r]; H87[r] &= tmp[r]; }
    nb(H9, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = H8[r] & tmp[r]; nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H7[r] &= tmp[r];
    nb(H9, bm, 0, tmp); nb(H7, x0, 0, tmp2); for (int r = 0; r < L; r++) H8[r] &= tmp[r] & tmp2[r];
    step_f(H9, free_m, 5, tmp); for (int r = 0; r < L; r++) H15[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r]; pairHb(H15, tmp2, tmp); for (int r = 0; r < L; r++) H16[r] = mid[r] & tmp[r];
    nb(H16, up, 0, tmp); for (int r = 0; r < L; r++) { H15[r] &= tmp[r]; tmp2[r] = Nm[r] & tmp[r]; }
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H18[r] &= tmp[r];
    step_f(H26, free_m, 4, tmp); for (int r = 0; r < L; r++) H31[r] &= tmp[r];
    nb(H31, bm, 0, tmp); for (int r = 0; r < L; r++) H32[r] &= tmp[r];
    step_f(H32, free_m, 2, tmp); for (int r = 0; r < L; r++) H35[r] &= tmp[r];
    nb(H35, bm, 0, tmp); for (int r = 0; r < L; r++) H36[r] &= tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H37[r] &= tmp[r];
    nb(H26, bm, 0, tmp); for (int r = 0; r < L; r++) H25[r] &= tmp[r];
    nb(H25, bm, 0, tmp); for (int r = 0; r < L; r++) H24[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) H19[r] = Lr[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H23[r] = Lr[r] & tmp[r];
    step_p(H23, pl, 3, tmp); for (int r = 0; r < L; r++) H19[r] &= tmp[r];
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H38[r] = Lr[r] & tmp[r];
    nb(H43, x0, 0, tmp); for (int r = 0; r < L; r++) H42[r] = Lr[r] & tmp[r];
    step_p(H42, pl, 3, tmp); for (int r = 0; r < L; r++) H38[r] &= tmp[r];

    u16 qE[12], qO[12], qall[12], denied[12], conf_src[12], tw_c[12], conf[12];
    for (int r = 0; r < L; r++) {
        qE[r] = H18[r] | H24[r] | H54[r] | H86[r];
        qO[r] = H57[r] | H43[r] | H7[r] | H37[r] | H97[r];
        qall[r] = qE[r] | qO[r];
        denied[r] = X[r] & ~qall[r];
        conf_src[r] = qall[r] & X[r] & ~Y[r];
        if (req_x[r] & ~qall[r]) return false;
    }
    two(conf_src, 0, 0, tw_c);
    for (int r = 0; r < L; r++) conf[r] = h[r] & tw_c[r];
    int c_xe = 2 * cnt_p(denied, E) + cnt_p(conf, O);
    int c_xo = 2 * cnt_p(denied, O) + cnt_p(conf, E);
    if (c_xe > 2 * qe || c_xo > 2 * qo) return false;
    u16 ni_I[12], v[12]; nb(I, i0, 0, ni_I);
    for (int r = 0; r < L; r++) v[r] = h[r] & ~(I[r] | ni_I[r] | nqX[r]);
    int ve = cnt_p(v, E), vo = cnt_p(v, O);
    if (ve > 2 + se + min(3, so) || vo > 3 + so + min(2, se)) return false;

    u16 u1[12], u2[12], u3[12], u4[12], u5[12];
    for (int r = 0; r < L; r++) {
        u2[r] = H16[r] | H88[r]; u1[r] = u2[r] & I[r];
        u3[r] = H15[r] | H89[r]; u4[r] = H9[r] | H15[r] | H31[r] | H35[r] | H89[r];
        u5[r] = H26[r] | H32[r] | H82[r];
    }
    int c1[10] = {c_xe, c_xo, be, bo, ve, vo,
                  10 - min(10, cnt_p(Nm, E)), 8 - min(8, cnt_p(Nm, O)),
                  4 - min(4, cnt_p(qE, E) + cnt_p(qE, O)), 5 - min(5, cnt_p(qO, E) + cnt_p(qO, O))};
    int c2[10] = {2 - min(2, cnt_p(U, E)), 1 - min(1, cnt_p(U, O)), 5 - min(5, cnt_p(P, E)),
                  2 - min(2, cnt_p(u1, E) + cnt_p(u1, O)), 2 - min(2, cnt_p(u2, E) + cnt_p(u2, O)),
                  2 - min(2, cnt_p(u3, E) + cnt_p(u3, O)), 3 - min(3, cnt_p(LP, E)), 2 - min(2, cnt_p(LP, O)),
                  5 - min(5, cnt_p(u4, E) + cnt_p(u4, O)), 3 - min(3, cnt_p(u5, E) + cnt_p(u5, O))};
    u64 p1 = 0, p2 = 0;
    for (int k = 0; k < 10; k++) { p1 |= (u64)min(c1[k], 31) << (6 * k); p2 |= (u64)min(c2[k], 31) << (6 * k); }
    out_c1 = p1; out_c2 = p2;
    const u16 *oms[30] = {H16, H88, H86, H18, H82, H97, H9, H26, DZ, H37, H24, H7, H19, H38, H54, H57, H43, H87, H85, H89, H96, H8, H15, H36, H35, H32, H31, H25, H23, H42};
    u32 om = 0; for (int b = 0; b < 30; b++) if (any_m(oms[b])) om |= 1u << b;
    out_or = om;
    return true;
}

struct Half6 { u16 r[6]; u16 col_or, ended; u8 p, er, ec; };

struct ExactBoxSolver {
    int W, H, ht, hb, max_er, MW, FW, S, nid;
    vector<int> rv, good_rows, sX, sT, idp;
    vector<array<u8, 10>> U;
    vector<Half6> top_part[N_H + 1][29], bot_part[N_H + 1][29];
    u64 top_num[N_H + 1][29][2] = {}, bot_num[N_H + 1][29] = {};

    static inline u16 row_cost(int x, int y) { return (u16)(PC11[y & ~x] + PC11[y & ~(y << 1)]); }
    static inline u16 row_R(int x, int y, int FW) {
        int l = (y << 1) & FW, r = y >> 1;
        return (u16)(~y & FW & ((l & r) | (x & (l | r))));
    }
    static inline u16 row_TN(int x, int y, int FW) {
        int l = (y << 1) & FW, r = y >> 1;
        int rd = ~y & FW & ((l & r) | (x & (l | r)));
        return (u16)((x & y & l & r) | (~y & FW & (l | r | x) & ~rd));
    }

    void run(int W_, int H_, TierStats &tot_stats) {
        double t0 = omp_get_wtime();
        W = W_; H = H_; ht = H / 2; hb = H - ht; max_er = P_MAX - (W + H);
        assert(W >= 10 && W <= 11 && H >= 10 && H <= 12 && max_er >= 0 && max_er <= 2 && ht <= 6 && hb <= 6);
        MW = 1 << W; FW = MW - 1;
        rv.resize(MW); good_rows.clear(); sX.clear(); sT.clear();
        for (int x = 0; x < MW; x++) {
            rv[x] = (int)(REV11[x] >> (11 - W));
            if (x > 0 && RUN11[x] <= 1 + max_er) good_rows.push_back(x);
        }
        // Build compact U-DP over good_rows ONLY (sound for n_empty==0 with er <= max_er).
        unordered_map<int, int> sidx;
        auto get_s = [&](int x, int t) -> int {
            int m = min(x * MW + t, rv[x] * MW + rv[t]);
            auto it = sidx.find(m); if (it != sidx.end()) return it->second;
            int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
        };
        get_s(0, 0);
        for (size_t i = 0; i < sX.size(); i++) {
            int sx = sX[i];
            for (int y : good_rows) get_s(y, row_TN(sx, y, FW));
        }
        S = (int)sX.size();
        // Precompute Z transition for (s, good_row_idx)
        int nG = (int)good_rows.size();
        vector<int> Zg((size_t)S * nG);
        vector<u8> Cg((size_t)S * nG), NYg(nG);
        vector<u16> Rg((size_t)S * nG);
        for (int gi = 0; gi < nG; gi++) NYg[gi] = PC11[good_rows[gi]];
        for (int s = 0; s < S; s++) {
            int sx = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                int y = good_rows[gi];
                int tn = row_TN(sx, y, FW);
                Zg[(size_t)s * nG + gi] = sidx.at(min(y * MW + tn, rv[y] * MW + rv[tn]));
                Cg[(size_t)s * nG + gi] = (u8)row_cost(sx, y);
                Rg[(size_t)s * nG + gi] = row_R(sx, y, FW);
            }
        }
        // area_tab for quick remaining area bound (row-width <= W, remaining rows <= hb)
        // Build V[n][d][s] where d is remaining perimeter budget <= P_MAX
        size_t SZ = (size_t)(N_H + 1) * (P_MAX + 1) * S;
        vector<u8> V(SZ, 0);
        auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (P_MAX + 1) + d) * S + s; };
        V[vi(N_H, P_MAX, 0)] = 1;
        for (int n = N_H; n >= 1; n--) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
            if (!V[vi(n, d, s)]) continue;
            for (int gi = 0; gi < nG; gi++) {
                int c = Cg[(size_t)s * nG + gi]; if (c > d) continue;
                int ny = NYg[gi]; if (ny > n) continue;
                V[vi(n - ny, d - c, Zg[(size_t)s * nG + gi])] = 1;
            }
        }
        idp.assign(SZ, 0); nid = 1;
        for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
        U.assign(nid, {}); for (int i = 0; i < nid; i++) U[i].fill(63);
        for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
        for (int n = 1; n <= N_H; n++) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
            int my = idp[vi(n, d, s)]; if (!my) continue;
            int sx = sX[s], tt = sT[s]; auto &dst = U[my];
            for (int gi = 0; gi < nG; gi++) {
                int c = Cg[(size_t)s * nG + gi]; if (c > d) continue;
                int ny = NYg[gi]; if (ny > n) continue;
                int ch = idp[vi(n - ny, d - c, Zg[(size_t)s * nG + gi])]; if (!ch) continue;
                int y = good_rows[gi], ty = tt & y;
                int dc = PC11[Rg[(size_t)s * nG + gi]] + PC11[ty & ~sx], di = PC11[ty & sx];
                auto &src = U[ch];
                for (int q = 0; q <= 9; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
            }
        }
        fprintf(stderr, "Box %dx%d [n_empty=0] good_rows=%d S=%d nid=%d dp=%.2fs\n",
                W, H, nG, S, nid, omp_get_wtime() - t0);
        fflush(stderr);

        // Generate exact top (len=ht, canon outer row) and bot (len=hb, canon outer row)
        int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
        auto gen_side = [&](int L, int other_L, vector<Half6> out_part[N_H + 1][29], u64 out_num[N_H + 1][29][2], bool track_mir) -> u64 {
            int min_a = max(1, N_H - other_L * W), max_a = min(N_H - 1, L * W);
            int max_p = L + W + max_er;
            struct Buf { vector<Half6> v[N_H + 1][29]; };
            vector<Buf> lbuf(5);
            #pragma omp parallel num_threads(5)
            {
                int tid = omp_get_thread_num(); auto &lb = lbuf[tid];
                #pragma omp for schedule(dynamic)
                for (int gi0 = 0; gi0 < nG; gi0++) {
                    int y = good_rows[gi0];
                    if (y > rv[y]) continue;
                    int er = RUN11[y] - 1;
                    int p = RUN11[y] + PC11[y], a = PC11[y];
                    if (p > max_p || a > max_a || a + (L - 1) * W < min_a) continue;
                    int yq0 = row_R(0, y, FW), qi0 = PC11[yq0 & e_mask], ri0 = PC11[yq0 & o_mask];
                    int z0 = Zg[(size_t)0 * nG + gi0];
                    int ch0 = idp[vi(N_H - a, P_MAX - p, z0)];
                    int r0a = max(0, 4 - qi0) + max(0, 5 - ri0), r0b = max(0, 5 - qi0) + max(0, 4 - ri0);
                    if (!ch0 || (U[ch0][r0a] > 27 && U[ch0][r0b] > 27)) continue;
                    u16 stk[6]; stk[0] = (u16)y;
                    auto dfs = [&](auto &&self, int len, int a, int e, int p, int p_h, int er, int ec, int ended, int col_or,
                                   int q0, int q1, int i0, int i1, int x, int prev) -> void {
                        if (len == L) {
                            if (a < min_a || a > max_a) return;
                            int ef = ((L - 1) & 1) ? (a - e) : e; // parity relative to seam row!
                            if (ef > 28 || a - ef > 28) return;
                            Half6 h;
                            for (int k = 0; k < L; k++) h.r[k] = stk[L - 1 - k];
                            for (int k = L; k < 6; k++) h.r[k] = 0;
                            h.col_or = (u16)col_or; h.ended = (u16)ended; h.p = (u8)p; h.er = (u8)er; h.ec = (u8)ec;
                            lb.v[a][ef].push_back(h);
                            return;
                        }
                        int rem = L - 1 - len;
                        for (int gi = 0; gi < nG; gi++) {
                            int yy = good_rows[gi];
                            int er2 = er + (RUN11[yy] - 1); if (er2 > max_er) continue;
                            int ec2 = ec + PC11[ended & yy]; if (er2 + ec2 > max_er) continue;
                            int p_h2 = p_h + PC11[yy & ~x]; if (p_h2 > W + max_er - er2) continue;
                            int p2 = p + RUN11[yy] + PC11[yy & ~x]; if (p2 > max_p) continue;
                            int a2 = a + PC11[yy]; if (a2 > max_a || a2 + rem * W < min_a) continue;
                            // Wait: check if remaining rows can reach all missing columns? (Always >= 1 row left if rem > 0)
                            int e2 = a - e + PC11[yy & e_mask];
                            int l = (x << 1) & FW, r = x >> 1, f = x & l & r & prev & yy;
                            int g = (~x) & (l ^ r ^ prev) & (~(l & r & prev)) & yy;
                            int yq = row_R(x, yy, FW);
                            int qi = q1 + PC11[yq & e_mask] + PC11[g & o_mask];
                            int ri = q0 + PC11[yq & o_mask] + PC11[g & e_mask];
                            int ii = i1 + PC11[f & o_mask], ji = i0 + PC11[f & e_mask];
                            int tn = row_TN(x, yy, FW);
                            int ch = idp[vi(N_H - a2, P_MAX - p2, sidx.at(min(yy * MW + tn, rv[yy] * MW + rv[tn])))];
                            if (!ch) continue;
                            int rq0 = max(0, 4 - qi) + max(0, 5 - ri), rq1 = max(0, 5 - qi) + max(0, 4 - ri);
                            if (!((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                                  (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27))) continue;
                            stk[len] = (u16)yy;
                            self(self, len + 1, a2, e2, p2, p_h2, er2, ec2, (ended | x) & ~yy, col_or | yy,
                                 qi, ri, ii, ji, yy, x);
                        }
                    };
                    dfs(dfs, 1, a, PC11[y & e_mask], p, PC11[y], er, 0, 0, y, qi0, ri0, 0, 0, y, 0);
                }
            }
            u64 tot = 0;
            for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) {
                size_t sz = 0; for (int t = 0; t < 5; t++) sz += lbuf[t].v[a][e].size();
                if (!sz) continue;
                out_part[a][e].reserve(sz);
                u64 ex = 0;
                for (int t = 0; t < 5; t++) {
                    auto &src = lbuf[t].v[a][e];
                    for (const auto &hr : src) { if (hr.r[L - 1] != rv[hr.r[L - 1]]) ex++; out_part[a][e].push_back(hr); }
                    vector<Half6>().swap(src);
                }
                out_num[a][e][0] += sz;
                if (track_mir) out_num[a][(W & 1) ? e : (a - e)][1] += ex;
                tot += sz;
            }
            return tot;
        };
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) {
            top_part[a][e].clear(); bot_part[a][e].clear();
            top_num[a][e][0] = top_num[a][e][1] = bot_num[a][e] = 0;
        }
        u64 nt = gen_side(ht, hb, top_part, top_num, true);
        u64 nb_dummy[N_H + 1][29][2] = {};
        u64 nb_ = gen_side(hb, ht, bot_part, nb_dummy, false);
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) bot_num[a][e] = nb_dummy[a][e][0];
        fprintf(stderr, "  gen sides (%d+%d): top=%llu bot=%llu dt=%.2fs\n",
                ht, hb, (unsigned long long)nt, (unsigned long long)nb_, omp_get_wtime() - t0);
        fflush(stderr);

        // Pair buckets (A_top, E_top, ph) with full projection + score_one_half + AVX-512 + test_H_avx256!
        struct LoadedH { u16 r[6]; u16 p, t, q0, q1, i0, i1, col_or, ended; u8 er, ec; u64 xp_key, bin_key; };
        auto load = [&](int A, int E, int L, bool is_top) {
            vector<LoadedH> out;
            int mir_n = is_top ? 2 : 1;
            for (int mir = 0; mir < mir_n; mir++) {
                int e = mir ? ((W & 1) ? E : (A - E)) : E;
                const auto &vec = is_top ? top_part[A][e] : bot_part[A][e];
                for (const auto &hr : vec) {
                    if (mir && hr.r[L - 1] == rv[hr.r[L - 1]]) continue;
                    LoadedH lh; u16 col = 0, en = 0;
                    for (int k = 0; k < L; k++) { u16 x = mir ? (u16)rv[hr.r[k]] : hr.r[k]; lh.r[k] = x; col |= x; }
                    for (int k = L; k < 6; k++) lh.r[k] = 0;
                    // Recompute ended from outer (L-1) down to seam (0)
                    u16 pv = 0;
                    for (int k = L - 1; k >= 0; k--) { en = (u16)((en | pv) & ~lh.r[k]); pv = lh.r[k]; }
                    lh.col_or = col; lh.ended = en; lh.er = hr.er; lh.ec = hr.ec;
                    u16 p = 0, q0 = 0, q1 = 0, i0 = 0, i1 = 0;
                    for (int k = 0; k < L; k++) {
                        u16 x = lh.r[k], ab = k ? lh.r[k - 1] : 0, bl = (k + 1 < L) ? lh.r[k + 1] : 0;
                        u16 l = (u16)(x << 1), ri = (u16)(x >> 1);
                        p += PC11[x & ~l] + PC11[x & ~ab];
                        u16 q = (u16)(~x & ((l & ri) | (ab & bl) | ((l | ri) & (ab | bl)))), ii = x & l & ri & ab & bl;
                        if ((k & 1) == 0) { q0 += PC11[q & 0x555]; q1 += PC11[q & 0xAAA]; i0 += PC11[ii & 0x555]; i1 += PC11[ii & 0xAAA]; }
                        else              { q1 += PC11[q & 0x555]; q0 += PC11[q & 0xAAA]; i1 += PC11[ii & 0x555]; i0 += PC11[ii & 0xAAA]; }
                    }
                    lh.p = p; lh.q0 = q0; lh.q1 = q1; lh.i0 = i0; lh.i1 = i1;
                    u16 x0 = lh.r[0], y0 = (L > 1) ? lh.r[1] : 0, l = (u16)((x0 << 1) & FW), ri = (u16)(x0 >> 1);
                    lh.t = (u16)(((x0 & l & ri & y0) | (~x0 & (l ^ ri ^ y0) & ~(l & ri & y0))) & FW);
                    lh.xp_key = ((u64)x0 << 8) | p;
                    lh.bin_key = ((u64)x0 << 40) | ((u64)p << 32) | ((u64)lh.t << 20) | q0 | ((u64)q1 << 5) | ((u64)i0 << 10) | ((u64)i1 << 15);
                    out.push_back(lh);
                }
            }
            return out;
        };
        struct SideIdx {
            vector<LoadedH> h;
            struct XP { u16 x, p; u32 bin_lo, bin_hi; };
            struct Bin { u16 t, q0, q1, i0, i1; u32 lo, hi; };
            vector<XP> xp; vector<Bin> bins;
            void build(vector<LoadedH> &&in) {
                h = std::move(in);
                sort(h.begin(), h.end(), [](const auto &a, const auto &b) { return a.bin_key < b.bin_key; });
                xp.clear(); bins.clear();
                size_t n = h.size(), i = 0;
                while (i < n) {
                    u64 cx = h[i].xp_key; XP xg{h[i].r[0], h[i].p, (u32)bins.size(), 0};
                    while (i < n && h[i].xp_key == cx) {
                        u64 cb = h[i].bin_key; u32 lo = (u32)i;
                        while (i < n && h[i].bin_key == cb) i++;
                        bins.push_back({h[lo].t, h[lo].q0, h[lo].q1, h[lo].i0, h[lo].i1, lo, (u32)i});
                    }
                    xg.bin_hi = (u32)bins.size(); xp.push_back(xg);
                }
            }
        };
        vector<array<int, 3>> buckets;
        for (int a = 1; a < N_H; a++) for (int e = 0; e <= 28; e++) {
            if (!(top_num[a][e][0] + top_num[a][e][1])) continue;
            for (int ph = 0; ph < 2; ph++) {
                int ab = N_H - a, eb = (ph == 0 ? 27 : 28) - (a - e);
                if (eb >= 0 && eb <= 28 && ab - eb >= 0 && ab - eb <= 28 && bot_num[ab][eb])
                    buckets.push_back({a, e, ph});
            }
        }
        atomic<u64> tot_pairs{0}, tot_pk{0}, tot_box{0}, tot_t01{0}, tot_filt{0};
        const __m512i vmask = _mm512_set1_epi64((long long)MASK64);
        #pragma omp parallel for num_threads(5) schedule(dynamic, 1)
        for (size_t bi_ = 0; bi_ < buckets.size(); bi_++) {
            int A_top = buckets[bi_][0], E_top = buckets[bi_][1], ph = buckets[bi_][2];
            int A_bot = N_H - A_top, E_bot = (ph == 0 ? 27 : 28) - (A_top - E_top);
            SideIdx L, R;
            L.build(load(A_top, E_top, ht, true));
            R.build(load(A_bot, E_bot, hb, false));
            if (L.xp.empty() || R.xp.empty()) continue;
            struct HistRec { u64 mask = 0; i8 slack[4] = {-1, -1, -1, -1}; vector<ScoredHalf> members; };
            vector<HistRec> GH(L.bins.size() * SLOTS), HH(R.bins.size() * SLOTS);
            struct Job { u32 kl, kr; i8 sl[4]; };
            vector<Job> jobs;
            bool top_is_E = (ph == 0);
            u64 lp = 0;
            for (size_t a = 0; a < L.xp.size(); a++) {
                u16 x = L.xp[a].x; int pa = L.xp[a].p;
                for (size_t b = 0; b < R.xp.size(); b++) {
                    u16 y = R.xp[b].x; int cost = pa + R.xp[b].p - PC11[x & y];
                    if (cost > P_MAX) continue;
                    struct Proj { u32 bidx; u8 qE, qO, sE, sO; u64 field; u32 cnt; };
                    thread_local vector<Proj> pl, pr; pl.clear(); pr.clear();
                    for (u32 bi = L.xp[a].bin_lo; bi < L.xp[a].bin_hi; bi++) {
                        const auto &bn = L.bins[bi];
                        u16 add = y & bn.t, g = add & ~x, hh = add & x;
                        int q0 = bn.q0 + PC11[g & 0x555], q1 = bn.q1 + PC11[g & 0xAAA];
                        int i0 = bn.i0 + PC11[hh & 0x555], i1 = bn.i1 + PC11[hh & 0xAAA];
                        int qE = top_is_E ? q0 : q1, qO = top_is_E ? q1 : q0, iE = top_is_E ? i0 : i1, iO = top_is_E ? i1 : i0;
                        if (iE > 13 || iO > 14) continue;
                        u64 poss = (~(u64)x & (add | ((~(u64)bn.t & FW) & (((u64)x << 1) | ((u64)x >> 1))))) & (u64)FW;
                        u64 fd = (u64)x | (((u64)FW - x) << 11) | (poss << 22) | ((u64)(x & add) << 33) | ((u64)(x & ~add) << 44);
                        pl.push_back({bi, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
                    }
                    if (pl.empty()) continue;
                    for (u32 bj = R.xp[b].bin_lo; bj < R.xp[b].bin_hi; bj++) {
                        const auto &bn = R.bins[bj];
                        u16 add = x & bn.t, g = add & ~y, hh = add & y;
                        int q0 = bn.q0 + PC11[g & 0x555], q1 = bn.q1 + PC11[g & 0xAAA];
                        int i0 = bn.i0 + PC11[hh & 0x555], i1 = bn.i1 + PC11[hh & 0xAAA];
                        int qE = !top_is_E ? q0 : q1, qO = !top_is_E ? q1 : q0, iE = !top_is_E ? i0 : i1, iO = !top_is_E ? i1 : i0;
                        if (iE > 13 || iO > 14) continue;
                        u64 poss = (~(u64)y & (add | ((~(u64)bn.t & FW) & (((u64)y << 1) | ((u64)y >> 1))))) & (u64)FW;
                        u64 fd = (u64)y | (((u64)FW - y) << 11) | (poss << 22) | ((u64)(y & add) << 33) | ((u64)(y & ~add) << 44);
                        pr.push_back({bj, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
                    }
                    if (pr.empty()) continue;
                    for (const auto &pa_ : pl) for (const auto &pb_ : pr) {
                        int qe = pa_.qE + pb_.qE - 4; if (qe < 0) continue;
                        int qo = pa_.qO + pb_.qO - 5; if (qo < 0) continue;
                        int se = pa_.sE + pb_.sE - 13; if (se < 0) continue;
                        int so = pa_.sO + pb_.sO - 14; if (so < 0) continue;
                        int slot = (se > 0 ? 1 : 0) | (so > 0 ? 2 : 0) | (qe > 0 ? 4 : 0) | (qo > 0 ? 8 : 0);
                        u32 kl = pa_.bidx * SLOTS + slot, kr = pb_.bidx * SLOTS + slot;
                        auto &gl = GH[kl]; gl.mask |= pb_.field;
                        gl.slack[0] = max(gl.slack[0], (i8)qe); gl.slack[1] = max(gl.slack[1], (i8)qo);
                        gl.slack[2] = max(gl.slack[2], (i8)se); gl.slack[3] = max(gl.slack[3], (i8)so);
                        auto &gr = HH[kr]; gr.mask |= pa_.field;
                        gr.slack[0] = max(gr.slack[0], (i8)qe); gr.slack[1] = max(gr.slack[1], (i8)qo);
                        gr.slack[2] = max(gr.slack[2], (i8)se); gr.slack[3] = max(gr.slack[3], (i8)so);
                        jobs.push_back({kl, kr, {(i8)qe, (i8)qo, (i8)se, (i8)so}});
                        lp += (u64)pa_.cnt * pb_.cnt;
                    }
                }
            }
            tot_pairs += lp;
            if (jobs.empty()) continue;
            auto score_s = [&](const SideIdx &SI, vector<HistRec> &Hv, int Llen, bool is_top) {
                for (size_t k = 0; k < Hv.size(); k++) {
                    auto &hr = Hv[k]; if (!hr.mask) continue;
                    const auto &bn = SI.bins[k / SLOTS];
                    u16 up0 = (u16)(hr.mask & FW), x0_0 = (u16)((hr.mask >> 22) & FW), i0_0 = (u16)((hr.mask >> 33) & FW), bm0 = (u16)((hr.mask >> 44) & FW);
                    for (u32 hi = bn.lo; hi < bn.hi; hi++) {
                        u64 c1, c2; u32 om;
                        if (score_one_half(SI.h[hi].r, Llen, up0, x0_0, i0_0, bm0, hr.slack, ph == 0, is_top, c1, c2, om))
                            hr.members.push_back({c1, c2, om, hi});
                    }
                }
            };
            score_s(L, GH, ht, true); score_s(R, HH, hb, false);
            TierStats bs;
            u64 lpk = 0, lbx = 0;
            for (const auto &jb : jobs) {
                const auto &ma = GH[jb.kl].members, &mb = HH[jb.kr].members;
                if (ma.empty() || mb.empty()) continue;
                int qe = jb.sl[0], qo = jb.sl[1], se = jb.sl[2], so = jb.sl[3];
                int base1[10] = {2 * qe, 2 * qo, se, so, 2 + se + min(3, so), 3 + so + min(2, se), 10, 8, 4, 5};
                int base2[10] = {2, 1, 5, 2 + se, 2, 2, 3, 2, 5, 3};
                u64 b1 = 0, b2 = 0;
                for (int k = 0; k < 10; k++) { assert(base1[k] <= 31 && base2[k] <= 31); b1 |= (u64)(32 + base1[k]) << (6 * k); b2 |= (u64)(32 + base2[k]) << (6 * k); }
                for (size_t i = 0; i < ma.size(); i++) {
                    u64 rem1 = b1 - ma[i].ch1, rem2 = b2 - ma[i].ch2; u32 ora = ma[i].orm;
                    const auto &uh = L.h[ma[i].id];
                    for (size_t j = 0; j < mb.size(); j++) {
                        if (((rem1 - mb[j].ch1) & MASK64) == MASK64 &&
                            (ora | mb[j].orm) == REQ_ALL30 &&
                            ((rem2 - mb[j].ch2) & MASK64) == MASK64) {
                            lpk++;
                            const auto &lh = R.h[mb[j].id];
                            if ((uh.col_or | lh.col_or) != FW) continue;
                            if (uh.er + lh.er + uh.ec + lh.ec + PC11[(uh.ended & lh.col_or) | (lh.ended & uh.col_or)] > max_er) continue;
                            u16 end_b = lh.r[hb - 1], end_u = uh.r[ht - 1];
                            if (end_b > rv[end_b] || (end_b == rv[end_b] && end_u > rv[end_u])) continue;
                            u16 rows[12];
                            for (int k = 0; k < ht; k++) rows[k] = uh.r[ht - 1 - k];
                            for (int k = 0; k < hb; k++) rows[ht + k] = lh.r[k];
                            if (W == H) {
                                int sx = 0, sy = 0, sqd = 0;
                                for (int r = 0; r < H; r++) {
                                    u16 row = rows[r]; int cnt = PC11[row]; sy += r * cnt; sqd += r * r * cnt;
                                    while (row) { int c = __builtin_ctz(row); row &= row - 1; sx += c; sqd -= c * c; }
                                }
                                if (N_H * sqd + sx * sx < sy * sy) continue;
                            }
                            lbx++;
                            test_H_avx256(rows, W, H, bs);
                        }
                    }
                }
            }
            tot_pk += lpk; tot_box += lbx; tot_t01 += bs.tier01; tot_filt += bs.filt;
            if (bs.found.load()) { tot_stats.found = true; tot_stats.witness = bs.witness; }
        }
        tot_stats.pairs += tot_pairs; tot_stats.packed += tot_pk; tot_stats.box += tot_box;
        tot_stats.tier01 += tot_t01; tot_stats.filt += tot_filt;
        fprintf(stderr, "DONE %dx%d [n_empty=0]: pairs=%llu pk=%llu box=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
                W, H, (unsigned long long)tot_pairs.load(), (unsigned long long)tot_pk.load(),
                (unsigned long long)tot_box.load(), (unsigned long long)tot_t01.load(),
                (unsigned long long)tot_filt.load(), (int)tot_stats.found.load(), omp_get_wtime() - t0);
        fflush(stderr);
    }
};

int main(int argc, char **argv) {
    init_globals(); init_avx_geom();
    // Positive control on WALK48
    {
        int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
        for (int i = 0; i < N_LEN - 1; i++) {
            char m = WALK48[i]; if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else x++;
            px[i + 1] = x; py[i + 1] = y;
        }
        int minx = 999, maxx = -999, miny = 999, maxy = -999;
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            minx = min(minx, px[i]); maxx = max(maxx, px[i]); miny = min(miny, py[i]); maxy = max(maxy, py[i]);
        }
        int W = maxx - minx + 1, H = maxy - miny + 1, nr = max(W, H), nc = min(W, H);
        u16 hrows[20] = {};
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            int rx = px[i] - minx, ry = py[i] - miny;
            hrows[(W > H) ? rx : ry] |= 1u << ((W > H) ? ry : rx);
        }
        TierStats ds;
        test_H_avx256(hrows, nc, nr, ds, true, 48);
        assert(ds.found.load() && verify_walk(ds.witness.c_str()) == 48);
        fprintf(stderr, "Self-test WALK48 PASSED on W=10..11 SeamStore+AVX engine.\n");
    }
    int sel = (argc > 1) ? atoi(argv[1]) : 0; // 0=all, 1=11x11, 2=10x12, 3=10x11, 4=10x10
    TierStats tot;
    ExactBoxSolver sv;
    if (sel == 0 || sel == 1) sv.run(11, 11, tot);
    if (sel == 0 || sel == 2) sv.run(10, 12, tot);
    if (sel == 0 || sel == 3) sv.run(10, 11, tot);
    if (sel == 0 || sel == 4) sv.run(10, 10, tot);
    fprintf(stderr, "ALL W=10..11 [n_empty=0] DONE: pairs=%llu box=%llu t01=%llu filt=%llu found=%d\n",
            (unsigned long long)tot.pairs, (unsigned long long)tot.box,
            (unsigned long long)tot.tier01, (unsigned long long)tot.filt, (int)tot.found.load());
    return tot.found.load() ? 42 : 0;
}
```

### `s100a_empty_seam.cpp` (`sha256: e418bb9e888e5a24b213a08751020d9be237ade8ad2c6c28403f7bda496ba236`)

```cpp
// Exact, sound SeamStore+U-DP+score_one_half+AVX-512 verifier for S100a n_empty == 0 in:
//   W=11, H=11 (max_er=0)
//   W=10, H=12 (max_er=0)
//   W=10, H=11 (max_er=1)
//   W=10, H=10 (max_er=2)
// Uses exact row-run restriction (RUN <= 1 + max_er), exact column-excess tracking (ended = (ended|prev)&~y),
// exact height cut (ht = H/2, hb = H - ht), U-DP over good_rows, score_one_half (generalized to W<=11),
// AVX-512 packed matching, and fused test_H_avx256!
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <immintrin.h>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
static const char *WALK48 =
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU";

constexpr int N_LEN = 100;
constexpr int N_H = 55;
constexpr int P_MAX = 22;
constexpr int SLOTS = 16;
constexpr u32 REQ_ALL30 = (1u << 30) - 1u;
constexpr u64 MASK64 = []() constexpr {
    u64 m = 0; for (int i = 0; i < 10; i++) m |= 32ULL << (6 * i); return m;
}();

static int G_KIND[N_LEN];
static bool G_EXACT[N_LEN], G_NO_STAY[N_LEN], G_FWD_NS[N_LEN], G_BWD_NS[N_LEN];
static vector<int> G_MARKED, G_NE, G_NO, G_QE, G_QO, G_RE, G_RO;
static u8 PC11[2048], RUN11[2048];
static u16 REV11[2048];

static inline u64 now_ns() {
    return (u64)chrono::duration_cast<chrono::nanoseconds>(chrono::steady_clock::now().time_since_epoch()).count();
}

static void init_globals() {
    bool is_q[N_LEN] = {};
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') is_q[i] = true;
    int ns[] = {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95};
    for (int x : ns) G_NO_STAY[x] = true;
    for (int i = 0; i < N_LEN; i++) {
        if (S100A[i] == 'P') G_KIND[i] = is_q[i] ? 1 : -1;
        else {
            bool tq = (i > 0 && is_q[i - 1]) || (i + 1 < N_LEN && is_q[i + 1]);
            bool tr = (i > 0 && S100A[i - 1] == 'P' && !is_q[i - 1]) ||
                      (i + 1 < N_LEN && S100A[i + 1] == 'P' && !is_q[i + 1]);
            G_KIND[i] = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
        }
        G_EXACT[i] = (i >= 6) && (G_KIND[i] >= 0 || G_NO_STAY[i]);
        if (i >= 6 && G_KIND[i] >= 0) {
            G_MARKED.push_back(i);
            if (G_KIND[i] == 2 || G_KIND[i] == 4) ((i & 1) == 0 ? G_NE : G_NO).push_back(i);
            if (G_KIND[i] == 1) ((i & 1) == 0 ? G_QE : G_QO).push_back(i);
            if (G_KIND[i] == 3 || G_KIND[i] == 4) ((i & 1) == 0 ? G_RE : G_RO).push_back(i);
        }
    }
    for (int i = 0; i < N_LEN; i++) {
        G_FWD_NS[i] = i >= 7 && G_EXACT[i] && G_EXACT[i - 1];
        G_BWD_NS[i] = i <= N_LEN - 2 && G_EXACT[i] && G_EXACT[i + 1];
    }
    for (int x = 0; x < 2048; x++) {
        PC11[x] = (u8)__builtin_popcount(x);
        RUN11[x] = (u8)__builtin_popcount(x & ~(x << 1));
        u16 r = 0; for (int b = 0; b < 11; b++) if ((x >> b) & 1) r |= 1u << (10 - b);
        REV11[x] = r;
    }
}

static inline int verify_walk(const char *moves) {
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = moves[i];
        if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else if (m == 'R') x++; else return -1;
        px[i + 1] = x; py[i + 1] = y;
    }
    for (int i = 0; i < N_LEN; i++)
        for (int j = i + 1; j < N_LEN; j++)
            if (px[i] == px[j] && py[i] == py[j]) return -1;
    int c = 0;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H')
        for (int j = i + 2; j < N_LEN; j++) if (S100A[j] == 'H')
            if (abs(px[i] - px[j]) + abs(py[i] - py[j]) == 1) c++;
    return c;
}

struct TierStats {
    u64 pairs = 0, packed = 0, box = 0, tier01 = 0, filt = 0;
    atomic<bool> found{false};
    string witness;
};

#include "test_h_avx.hpp"

// Half-board scorer generalized to W <= 11 (u16 << 2 fits bits 2..12).
struct ScoredHalf { u64 ch1, ch2; u32 orm, id; };

static inline bool score_one_half(const u16 *h_raw, int L, u16 up0, u16 x0_0, u16 i0_0, u16 bm0,
                                  const i8 slack[4], bool is_phase0, bool is_top,
                                  u64 &out_c1, u64 &out_c2, u32 &out_or) {
    u16 h[12], E[12], O[12];
    u16 ep0 = (is_top == is_phase0) ? 0x5555u : 0xAAAAu;
    for (int r = 0; r < L; r++) {
        h[r] = (u16)(h_raw[r] << 2);
        E[r] = (r & 1) ? (u16)~ep0 : ep0;
        O[r] = (u16)~E[r];
    }
    u16 up = (u16)(up0 << 2), x0 = (u16)(x0_0 << 2), i0 = (u16)(i0_0 << 2), bm = (u16)(bm0 << 2);
    auto nb = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : o0) | (r + 1 < L ? a[r + 1] : oL));
    };
    auto deg = [&](const u16 *a, u16 o0, u16 oL, u16 *d2, u16 *d3, u16 *d4) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
            if (d2) d2[r] = lr | ud | (LR & UD);
            if (d3) d3[r] = (lr & UD) | (ud & LR);
            if (d4) d4[r] = lr & ud;
        }
    };
    auto two = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            dst[r] = (l & ri) | (u & d) | ((l | ri) & (u | d));
        }
    };
    auto cnt_p = [&](const u16 *a, const u16 *p) { int s = 0; for (int r = 0; r < L; r++) s += __builtin_popcount(a[r] & p[r]); return s; };
    auto any_m = [&](const u16 *a) { u16 x = 0; for (int r = 0; r < L; r++) x |= a[r]; return x != 0; };
    auto pairHb = [&](const u16 *a, const u16 *b, u16 *dst) {
        u16 na[12], nb_[12], ab[12], tw[12];
        nb(a, bm, 0, na); nb(b, bm, 0, nb_); for (int r = 0; r < L; r++) ab[r] = a[r] | b[r]; two(ab, bm, 0, tw);
        for (int r = 0; r < L; r++) dst[r] = na[r] & nb_[r] & tw[r];
    };
    auto step_f = [&](const u16 *cur, const u16 *free_m, int k, u16 *dst) {
        u16 c1 = up, c2 = 0, ce = 0, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1) | c2) & ~up);
            u16 n2 = (u16)(c1 | (c2 << 1) | (c2 >> 1));
            u16 ne = (u16)(nx[L - 1] | ce | (ce << 1) | (ce >> 1));
            nb(nx, c1, ce, t); for (int r = 0; r < L; r++) nx[r] = t[r] & free_m[r];
            c1 = n1; c2 = n2; ce = ne;
        }
        nb(nx, c1, ce, dst);
    };
    auto step_p = [&](const u16 *cur, const u16 *pl_m, int k, u16 *dst) {
        u16 c1 = up, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1)) & up);
            nb(nx, c1, 0, t); for (int r = 0; r < L; r++) nx[r] = t[r] & pl_m[r];
            c1 = n1;
        }
        nb(nx, c1, 0, dst);
    };
    int qe = slack[0], qo = slack[1], se = slack[2], so = slack[3];
    u16 xl[12], Y[12], il[12], X[12], I[12], Bm[12], rig[12], tr2[12], tr[12], qq[12];
    deg(h, up, 0, xl, Y, il);
    for (int r = 0; r < L; r++) { X[r] = xl[r] & ~h[r]; I[r] = il[r] & h[r]; Bm[r] = h[r] & ~I[r]; rig[r] = Bm[r] & Y[r]; }
    deg(rig, 0, 0, tr2, tr, qq);
    for (int r = 0; r < L; r++) { tr[r] &= ~h[r]; qq[r] &= ~h[r]; }
    int be = cnt_p(tr, O) + cnt_p(qq, O), bo = cnt_p(tr, E) + cnt_p(qq, E);
    int de = se - be, d_o = so - bo;
    if (de < 0 || d_o < 0) return false;
    u16 sat[12], qs[12], req_x[12], free_m[12], prep[12], plow[12], tmp[12], tmp2[12], nqX[12], Xnqs[12], nqXnqs[12], Nm[12], U[12], must[12], P[12], pl[12];
    for (int r = 0; r < L; r++) {
        sat[r] = (de <= 0 ? O[r] : 0) | (d_o <= 0 ? E[r] : 0);
        qs[r] = tr2[r] & ~h[r] & sat[r];
        req_x[r] = qs[r] | (X[r] & ((qe <= 0 ? E[r] : 0) | (qo <= 0 ? O[r] : 0)));
        free_m[r] = (u16)~(h[r] | req_x[r]);
        Xnqs[r] = X[r] & ~qs[r];
    }
    nb(X, x0, 0, nqX); nb(Xnqs, x0, 0, nqXnqs);
    for (int r = 0; r < L; r++) Nm[r] = (rig[r] & nqX[r]) | (Bm[r] & nqXnqs[r]);
    nb(free_m, (u16)~up, 0xFFFFu, tmp); for (int r = 0; r < L; r++) prep[r] = free_m[r] & tmp[r];
    nb(rig, 0, 0, tmp2); for (int r = 0; r < L; r++) plow[r] = free_m[r] & ~(sat[r] & tmp2[r]);
    u16 plow_prep[12]; for (int r = 0; r < L; r++) plow_prep[r] = plow[r] & prep[r];
    nb(plow_prep, (u16)~up, 0xFFFFu, tmp2); for (int r = 0; r < L; r++) U[r] = Nm[r] & ~Y[r] & tmp2[r];
    u16 req_ny[12]; for (int r = 0; r < L; r++) req_ny[r] = req_x[r] & ~Y[r];
    nb(req_ny, 0, 0, tmp); for (int r = 0; r < L; r++) must[r] = h[r] & tmp[r];
    nb(prep, (u16)~up, 0xFFFFu, tmp);
    for (int r = 0; r < L; r++) {
        P[r] = Bm[r] & ~must[r] & tmp[r] & (Y[r] | tmp2[r]);
        pl[r] = I[r] | (Bm[r] & ~must[r] & ((de > 0 ? E[r] : 0) | (d_o > 0 ? O[r] : 0)));
        if (h[r] & ~(pl[r] | Nm[r] | P[r])) return false;
    }
    u16 mid[12], E0[12], D[12], Lr[12], LP[12], NP[12], PP[12], nbb_Nm[12], nh_pl[12], nbb_P[12];
    pairHb(P, Nm, tmp); for (int r = 0; r < L; r++) mid[r] = pl[r] & E[r] & tmp[r];
    nb(mid, up, 0, tmp); for (int r = 0; r < L; r++) E0[r] = P[r] & tmp[r];
    nb(Nm, bm, 0, nbb_Nm); for (int r = 0; r < L; r++) D[r] = Nm[r] & nbb_Nm[r];
    nb(pl, up, 0, nh_pl); for (int r = 0; r < L; r++) { Lr[r] = Nm[r] & nh_pl[r]; LP[r] = P[r] & nh_pl[r]; }
    nb(P, bm, 0, nbb_P); for (int r = 0; r < L; r++) { NP[r] = Nm[r] & nbb_P[r]; PP[r] = P[r] & nbb_P[r]; }

    u16 nh_mid[12], Nm_mid[12], H86[12], H18[12], H85[12], H82[12], H97[12], H96[12], H89[12], H88[12], H87[12];
    nb(mid, up, 0, nh_mid); for (int r = 0; r < L; r++) Nm_mid[r] = Nm[r] & nh_mid[r];
    pairHb(Nm_mid, U, tmp); for (int r = 0; r < L; r++) H86[r] = X[r] & E[r] & tmp[r];
    pairHb(Nm_mid, Lr, tmp); for (int r = 0; r < L; r++) H18[r] = X[r] & E[r] & tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] = U[r] & tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] = LP[r] & tmp[r];
    pairHb(U, Lr, tmp); for (int r = 0; r < L; r++) H97[r] = X[r] & O[r] & tmp[r];
    nb(H97, x0, 0, tmp); for (int r = 0; r < L; r++) H96[r] = U[r] & tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] = E0[r] & tmp[r];
    nb(H89, bm, 0, tmp); for (int r = 0; r < L; r++) H88[r] = mid[r] & tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) H87[r] = Nm[r] & tmp[r];
    nb(H87, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] &= tmp[r];

    u16 H7[12], H8[12], H15[12], H9[12], AP[12], H37[12], H36[12], H35[12], H32[12], H31[12];
    u16 H24[12], H25[12], H26[12], DL[12], DT[12], DZ[12], H54[12], H57[12], H43[12], H16[12], H19[12], H23[12], H38[12], H42[12];
    pairHb(U, NP, tmp); for (int r = 0; r < L; r++) H7[r] = X[r] & O[r] & tmp[r];
    nb(H7, x0, 0, tmp); for (int r = 0; r < L; r++) H8[r] = Nm[r] & tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r];
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = mid[r] & tmp[r];
    nb(tmp2, up, 0, tmp); for (int r = 0; r < L; r++) H15[r] = E0[r] & tmp[r];
    nb(H8, bm, 0, tmp); step_f(H15, free_m, 5, tmp2); for (int r = 0; r < L; r++) H9[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(NP, Lr, tmp); for (int r = 0; r < L; r++) { AP[r] = X[r] & tmp[r]; H37[r] = AP[r] & O[r]; H24[r] = AP[r] & E[r]; }
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H36[r] = NP[r] & tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H35[r] = P[r] & tmp[r];
    step_f(H35, free_m, 2, tmp); for (int r = 0; r < L; r++) H32[r] = PP[r] & tmp[r];
    nb(H32, bm, 0, tmp); for (int r = 0; r < L; r++) H31[r] = PP[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H25[r] = NP[r] & tmp[r];
    nb(H25, bm, 0, tmp); step_f(H31, free_m, 4, tmp2); for (int r = 0; r < L; r++) H26[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(D, Lr, tmp); for (int r = 0; r < L; r++) DL[r] = X[r] & tmp[r];
    nb(DL, x0, 0, tmp); for (int r = 0; r < L; r++) DT[r] = D[r] & tmp[r];
    nb(DT, bm, 0, tmp); for (int r = 0; r < L; r++) DZ[r] = DT[r] & tmp[r];
    nb(DZ, bm, 0, tmp); for (int r = 0; r < L; r++) { H54[r] = DL[r] & E[r] & tmp[r]; H57[r] = DL[r] & O[r] & tmp[r]; }
    two(Lr, bm, 0, tmp); for (int r = 0; r < L; r++) H43[r] = X[r] & O[r] & tmp[r];

    step_f(H89, free_m, 6, tmp); for (int r = 0; r < L; r++) H96[r] &= tmp[r];
    nb(H96, bm, 0, tmp); for (int r = 0; r < L; r++) H97[r] &= tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] &= tmp[r];
    step_f(H82, free_m, 2, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    nb(H85, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H87[r] &= tmp[r];
    pairHb(H87, H89, tmp); for (int r = 0; r < L; r++) H88[r] &= tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) { H89[r] &= tmp[r]; H87[r] &= tmp[r]; }
    nb(H9, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = H8[r] & tmp[r]; nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H7[r] &= tmp[r];
    nb(H9, bm, 0, tmp); nb(H7, x0, 0, tmp2); for (int r = 0; r < L; r++) H8[r] &= tmp[r] & tmp2[r];
    step_f(H9, free_m, 5, tmp); for (int r = 0; r < L; r++) H15[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r]; pairHb(H15, tmp2, tmp); for (int r = 0; r < L; r++) H16[r] = mid[r] & tmp[r];
    nb(H16, up, 0, tmp); for (int r = 0; r < L; r++) { H15[r] &= tmp[r]; tmp2[r] = Nm[r] & tmp[r]; }
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H18[r] &= tmp[r];
    step_f(H26, free_m, 4, tmp); for (int r = 0; r < L; r++) H31[r] &= tmp[r];
    nb(H31, bm, 0, tmp); for (int r = 0; r < L; r++) H32[r] &= tmp[r];
    step_f(H32, free_m, 2, tmp); for (int r = 0; r < L; r++) H35[r] &= tmp[r];
    nb(H35, bm, 0, tmp); for (int r = 0; r < L; r++) H36[r] &= tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H37[r] &= tmp[r];
    nb(H26, bm, 0, tmp); for (int r = 0; r < L; r++) H25[r] &= tmp[r];
    nb(H25, bm, 0, tmp); for (int r = 0; r < L; r++) H24[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) H19[r] = Lr[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H23[r] = Lr[r] & tmp[r];
    step_p(H23, pl, 3, tmp); for (int r = 0; r < L; r++) H19[r] &= tmp[r];
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H38[r] = Lr[r] & tmp[r];
    nb(H43, x0, 0, tmp); for (int r = 0; r < L; r++) H42[r] = Lr[r] & tmp[r];
    step_p(H42, pl, 3, tmp); for (int r = 0; r < L; r++) H38[r] &= tmp[r];

    u16 qE[12], qO[12], qall[12], denied[12], conf_src[12], tw_c[12], conf[12];
    for (int r = 0; r < L; r++) {
        qE[r] = H18[r] | H24[r] | H54[r] | H86[r];
        qO[r] = H57[r] | H43[r] | H7[r] | H37[r] | H97[r];
        qall[r] = qE[r] | qO[r];
        denied[r] = X[r] & ~qall[r];
        conf_src[r] = qall[r] & X[r] & ~Y[r];
        if (req_x[r] & ~qall[r]) return false;
    }
    two(conf_src, 0, 0, tw_c);
    for (int r = 0; r < L; r++) conf[r] = h[r] & tw_c[r];
    int c_xe = 2 * cnt_p(denied, E) + cnt_p(conf, O);
    int c_xo = 2 * cnt_p(denied, O) + cnt_p(conf, E);
    if (c_xe > 2 * qe || c_xo > 2 * qo) return false;
    u16 ni_I[12], v[12]; nb(I, i0, 0, ni_I);
    for (int r = 0; r < L; r++) v[r] = h[r] & ~(I[r] | ni_I[r] | nqX[r]);
    int ve = cnt_p(v, E), vo = cnt_p(v, O);
    if (ve > 2 + se + min(3, so) || vo > 3 + so + min(2, se)) return false;

    u16 u1[12], u2[12], u3[12], u4[12], u5[12];
    for (int r = 0; r < L; r++) {
        u2[r] = H16[r] | H88[r]; u1[r] = u2[r] & I[r];
        u3[r] = H15[r] | H89[r]; u4[r] = H9[r] | H15[r] | H31[r] | H35[r] | H89[r];
        u5[r] = H26[r] | H32[r] | H82[r];
    }
    int c1[10] = {c_xe, c_xo, be, bo, ve, vo,
                  10 - min(10, cnt_p(Nm, E)), 8 - min(8, cnt_p(Nm, O)),
                  4 - min(4, cnt_p(qE, E) + cnt_p(qE, O)), 5 - min(5, cnt_p(qO, E) + cnt_p(qO, O))};
    int c2[10] = {2 - min(2, cnt_p(U, E)), 1 - min(1, cnt_p(U, O)), 5 - min(5, cnt_p(P, E)),
                  2 - min(2, cnt_p(u1, E) + cnt_p(u1, O)), 2 - min(2, cnt_p(u2, E) + cnt_p(u2, O)),
                  2 - min(2, cnt_p(u3, E) + cnt_p(u3, O)), 3 - min(3, cnt_p(LP, E)), 2 - min(2, cnt_p(LP, O)),
                  5 - min(5, cnt_p(u4, E) + cnt_p(u4, O)), 3 - min(3, cnt_p(u5, E) + cnt_p(u5, O))};
    u64 p1 = 0, p2 = 0;
    for (int k = 0; k < 10; k++) { p1 |= (u64)min(c1[k], 31) << (6 * k); p2 |= (u64)min(c2[k], 31) << (6 * k); }
    out_c1 = p1; out_c2 = p2;
    const u16 *oms[30] = {H16, H88, H86, H18, H82, H97, H9, H26, DZ, H37, H24, H7, H19, H38, H54, H57, H43, H87, H85, H89, H96, H8, H15, H36, H35, H32, H31, H25, H23, H42};
    u32 om = 0; for (int b = 0; b < 30; b++) if (any_m(oms[b])) om |= 1u << b;
    out_or = om;
    return true;
}

struct Half6 { u16 r[6]; u16 col_or, ended; u8 p, er, ec; };

struct ExactBoxSolver {
    int W, H, ht, hb, max_er, MW, FW, S, nid;
    vector<int> rv, good_rows, sX, sT, idp;
    vector<array<u8, 10>> U;
    vector<Half6> top_part[N_H + 1][29], bot_part[N_H + 1][29];
    u64 top_num[N_H + 1][29][2] = {}, bot_num[N_H + 1][29] = {};

    static inline u16 row_cost(int x, int y) { return (x == 0 && y == 0) ? 77 : (u16)(PC11[y & ~x] + PC11[y & ~(y << 1)]); }
    static inline u16 row_R(int x, int y, int FW) {
        int l = (y << 1) & FW, r = y >> 1;
        return (u16)(~y & FW & ((l & r) | (x & (l | r))));
    }
    static inline u16 row_TN(int x, int y, int FW) {
        int l = (y << 1) & FW, r = y >> 1;
        int rd = ~y & FW & ((l & r) | (x & (l | r)));
        return (u16)((x & y & l & r) | (~y & FW & (l | r | x) & ~rd));
    }

    void run(int W_, int H_, TierStats &tot_stats) {
        double t0 = omp_get_wtime();
        W = W_; H = H_; ht = H / 2; hb = H - ht; max_er = P_MAX - (W + H);
        assert(W >= 10 && W <= 11 && H >= 10 && H <= 12 && max_er >= 0 && max_er <= 2 && ht <= 6 && hb <= 6);
        MW = 1 << W; FW = MW - 1;
        rv.resize(MW); good_rows.clear(); sX.clear(); sT.clear();
        for (int x = 0; x < MW; x++) {
            rv[x] = (int)(REV11[x] >> (11 - W));
            if (RUN11[x] <= 1 + max_er) good_rows.push_back(x);
        }
        // Build compact U-DP over good_rows ONLY (sound for n_empty==0 with er <= max_er).
        unordered_map<int, int> sidx;
        auto get_s = [&](int x, int t) -> int {
            int m = min(x * MW + t, rv[x] * MW + rv[t]);
            auto it = sidx.find(m); if (it != sidx.end()) return it->second;
            int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
        };
        get_s(0, 0);
        for (size_t i = 0; i < sX.size(); i++) {
            int sx = sX[i];
            for (int y : good_rows) { if (sx == 0 && y == 0) continue; get_s(y, row_TN(sx, y, FW)); }
        }
        S = (int)sX.size();
        // Precompute Z transition for (s, good_row_idx)
        int nG = (int)good_rows.size();
        vector<int> Zg((size_t)S * nG);
        vector<u8> Cg((size_t)S * nG), NYg(nG);
        vector<u16> Rg((size_t)S * nG);
        for (int gi = 0; gi < nG; gi++) NYg[gi] = PC11[good_rows[gi]];
        for (int s = 0; s < S; s++) {
            int sx = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                int y = good_rows[gi]; if (sx == 0 && y == 0) { Zg[(size_t)s * nG + gi] = -1; Cg[(size_t)s * nG + gi] = 77; Rg[(size_t)s * nG + gi] = 0; continue; }
                int tn = row_TN(sx, y, FW);
                Zg[(size_t)s * nG + gi] = sidx.at(min(y * MW + tn, rv[y] * MW + rv[tn]));
                Cg[(size_t)s * nG + gi] = (u8)row_cost(sx, y);
                Rg[(size_t)s * nG + gi] = row_R(sx, y, FW);
            }
        }
        // area_tab for quick remaining area bound (row-width <= W, remaining rows <= hb)
        // Build V[n][d][s] where d is remaining perimeter budget <= P_MAX
        size_t SZ = (size_t)(N_H + 1) * (P_MAX + 1) * S;
        vector<u8> V(SZ, 0);
        auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (P_MAX + 1) + d) * S + s; };
        V[vi(N_H, P_MAX, 0)] = 1;
        for (int n = N_H; n >= 1; n--) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
            if (!V[vi(n, d, s)]) continue;
            int sx_ = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                if (sx_ == 0 && good_rows[gi] == 0) continue;
                int c = Cg[(size_t)s * nG + gi]; if (c > d) continue;
                int ny = NYg[gi]; if (ny > n) continue;
                V[vi(n - ny, d - c, Zg[(size_t)s * nG + gi])] = 1;
            }
        }
        idp.assign(SZ, 0); nid = 1;
        for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
        U.assign(nid, {}); for (int i = 0; i < nid; i++) U[i].fill(63);
        for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
        for (int n = 1; n <= N_H; n++) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
            int my = idp[vi(n, d, s)]; if (!my) continue;
            int sx = sX[s], tt = sT[s]; auto &dst = U[my];
            int sx_ = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                if (sx_ == 0 && good_rows[gi] == 0) continue;
                int c = Cg[(size_t)s * nG + gi]; if (c > d) continue;
                int ny = NYg[gi]; if (ny > n) continue;
                int ch = idp[vi(n - ny, d - c, Zg[(size_t)s * nG + gi])]; if (!ch) continue;
                int y = good_rows[gi], ty = tt & y;
                int dc = PC11[Rg[(size_t)s * nG + gi]] + PC11[ty & ~sx], di = PC11[ty & sx];
                auto &src = U[ch];
                for (int q = 0; q <= 9; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
            }
        }
        fprintf(stderr, "Box %dx%d [empty>=1,s>=1] good_rows=%d S=%d nid=%d dp=%.2fs\n",
                W, H, nG, S, nid, omp_get_wtime() - t0);
        fflush(stderr);

        // Generate exact top (len=ht, canon outer row) and bot (len=hb, canon outer row)
        int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
        auto gen_side = [&](int L, int other_L, vector<Half6> out_part[N_H + 1][29], u64 out_num[N_H + 1][29][2], bool track_mir) -> u64 {
            int min_a = max(1, N_H - other_L * W), max_a = min(N_H - 1, L * W);
            int max_p = L + W + max_er;
            struct Buf { vector<Half6> v[N_H + 1][29]; };
            vector<Buf> lbuf(5);
            #pragma omp parallel num_threads(5)
            {
                int tid = omp_get_thread_num(); auto &lb = lbuf[tid];
                #pragma omp for schedule(dynamic)
                for (int gi0 = 0; gi0 < nG; gi0++) {
                    int y = good_rows[gi0];
                    if (y == 0 || y > rv[y]) continue;
                    int er = RUN11[y] - 1;
                    int p = RUN11[y] + PC11[y], a = PC11[y];
                    if (p > max_p || a > max_a || a + (L - 1) * W < min_a) continue;
                    int yq0 = row_R(0, y, FW), qi0 = PC11[yq0 & e_mask], ri0 = PC11[yq0 & o_mask];
                    int z0 = Zg[(size_t)0 * nG + gi0];
                    int ch0 = idp[vi(N_H - a, P_MAX - p, z0)];
                    int r0a = max(0, 4 - qi0) + max(0, 5 - ri0), r0b = max(0, 5 - qi0) + max(0, 4 - ri0);
                    if (!ch0 || (U[ch0][r0a] > 27 && U[ch0][r0b] > 27)) continue;
                    u16 stk[6]; stk[0] = (u16)y;
                    auto dfs = [&](auto &&self, int len, int a, int e, int p, int p_h, int er, int ec, int ended, int col_or,
                                   int q0, int q1, int i0, int i1, int x, int prev, int prev_ne, bool prev_empty, int empty_cnt) -> void {
                        if (len == L) {
                            if (a < min_a || a > max_a) return;
                            int ef = ((L - 1) & 1) ? (a - e) : e; // parity relative to seam row!
                            if (ef > 28 || a - ef > 28) return;
                            Half6 h;
                            for (int k = 0; k < L; k++) h.r[k] = stk[L - 1 - k];
                            for (int k = L; k < 6; k++) h.r[k] = 0;
                            h.col_or = (u16)col_or; h.ended = (u16)ended; h.p = (u8)p; h.er = (u8)er; h.ec = (u8)(ec | (empty_cnt > 0 ? 0x80 : 0));
                            lb.v[a][ef].push_back(h);
                            return;
                        }
                        int rem = L - 1 - len;
                        for (int gi = 0; gi < nG; gi++) {
                            int yy = good_rows[gi];
                            if (yy == 0 && prev_empty) continue;
                            int er2 = er, ec2 = ec, p_h2 = p_h, p2 = p, emp2 = empty_cnt, pne2 = prev_ne, end2;
                            if (yy == 0) {
                                emp2++; end2 = ended | prev_ne;
                            } else {
                                er2 += RUN11[yy] - 1; if (er2 > max_er) continue;
                                if (!prev_empty) {
                                    ec2 += PC11[ended & yy];
                                    p_h2 += PC11[yy & ~prev_ne];
                                    p2 += RUN11[yy] + PC11[yy & ~prev_ne];
                                } else {
                                    int ov = prev_ne & yy; if (!ov) continue;
                                    ec2 += (PC11[ov] - 1) + PC11[(ended & ~prev_ne) & yy];
                                    p_h2 += PC11[yy];
                                    p2 += RUN11[yy] + PC11[yy];
                                }
                                if (er2 + ec2 > max_er) continue;
                                if (p_h2 > W + max_er - er2 + emp2) continue;
                                if (p2 > max_p) continue;
                                pne2 = yy; end2 = (ended | prev_ne) & ~yy;
                            }
                            int a2 = a + PC11[yy]; if (a2 > max_a || a2 + rem * W < min_a) continue;
                            int e2 = a - e + PC11[yy & e_mask];
                            int l = (x << 1) & FW, r = x >> 1, f = x & l & r & prev & yy;
                            int g = (~x) & (l ^ r ^ prev) & (~(l & r & prev)) & yy;
                            int yq = row_R(x, yy, FW);
                            int qi = q1 + PC11[yq & e_mask] + PC11[g & o_mask];
                            int ri = q0 + PC11[yq & o_mask] + PC11[g & e_mask];
                            int ii = i1 + PC11[f & o_mask], ji = i0 + PC11[f & e_mask];
                            int tn = row_TN(x, yy, FW);
                            int ch = idp[vi(N_H - a2, P_MAX - p2, sidx.at(min(yy * MW + tn, rv[yy] * MW + rv[tn])))];
                            if (!ch) continue;
                            int rq0 = max(0, 4 - qi) + max(0, 5 - ri), rq1 = max(0, 5 - qi) + max(0, 4 - ri);
                            if (!((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                                  (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27))) continue;
                            stk[len] = (u16)yy;
                            self(self, len + 1, a2, e2, p2, p_h2, er2, ec2, end2, col_or | yy,
                                 qi, ri, ii, ji, yy, x, pne2, yy == 0, emp2);
                        }
                    };
                    dfs(dfs, 1, a, PC11[y & e_mask], p, PC11[y], er, 0, 0, y, qi0, ri0, 0, 0, y, 0, y, false, 0);
                }
            }
            u64 tot = 0;
            for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) {
                size_t sz = 0; for (int t = 0; t < 5; t++) sz += lbuf[t].v[a][e].size();
                if (!sz) continue;
                out_part[a][e].reserve(sz);
                u64 ex = 0;
                for (int t = 0; t < 5; t++) {
                    auto &src = lbuf[t].v[a][e];
                    for (const auto &hr : src) { if (hr.r[L - 1] != rv[hr.r[L - 1]]) ex++; out_part[a][e].push_back(hr); }
                    vector<Half6>().swap(src);
                }
                out_num[a][e][0] += sz;
                if (track_mir) out_num[a][(W & 1) ? e : (a - e)][1] += ex;
                tot += sz;
            }
            return tot;
        };
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) {
            top_part[a][e].clear(); bot_part[a][e].clear();
            top_num[a][e][0] = top_num[a][e][1] = bot_num[a][e] = 0;
        }
        u64 nt = gen_side(ht, hb, top_part, top_num, true);
        u64 nb_dummy[N_H + 1][29][2] = {};
        u64 nb_ = gen_side(hb, ht, bot_part, nb_dummy, false);
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) bot_num[a][e] = nb_dummy[a][e][0];
        fprintf(stderr, "  gen sides (%d+%d): top=%llu bot=%llu dt=%.2fs\n",
                ht, hb, (unsigned long long)nt, (unsigned long long)nb_, omp_get_wtime() - t0);
        fflush(stderr);

        // Pair buckets (A_top, E_top, ph) with full projection + score_one_half + AVX-512 + test_H_avx256!
        struct LoadedH { u16 r[6]; u16 p, t, q0, q1, i0, i1, col_or, ended; u8 er, ec; u64 xp_key, bin_key; };
        auto load = [&](int A, int E, int L, bool is_top) {
            vector<LoadedH> out;
            int mir_n = is_top ? 2 : 1;
            for (int mir = 0; mir < mir_n; mir++) {
                int e = mir ? ((W & 1) ? E : (A - E)) : E;
                const auto &vec = is_top ? top_part[A][e] : bot_part[A][e];
                for (const auto &hr : vec) {
                    if (mir && hr.r[L - 1] == rv[hr.r[L - 1]]) continue;
                    LoadedH lh; u16 col = 0, en = 0;
                    for (int k = 0; k < L; k++) { u16 x = mir ? (u16)rv[hr.r[k]] : hr.r[k]; lh.r[k] = x; col |= x; }
                    for (int k = L; k < 6; k++) lh.r[k] = 0;
                    // Recompute ended from outer (L-1) down to seam (0)
                    u16 pv = 0;
                    for (int k = L - 1; k >= 0; k--) { en = (u16)((en | pv) & ~lh.r[k]); pv = lh.r[k]; }
                    lh.col_or = col; lh.ended = en; lh.er = hr.er; lh.ec = hr.ec;
                    u16 p = 0, q0 = 0, q1 = 0, i0 = 0, i1 = 0;
                    for (int k = 0; k < L; k++) {
                        u16 x = lh.r[k], ab = k ? lh.r[k - 1] : 0, bl = (k + 1 < L) ? lh.r[k + 1] : 0;
                        u16 l = (u16)(x << 1), ri = (u16)(x >> 1);
                        p += PC11[x & ~l] + PC11[x & ~ab];
                        u16 q = (u16)(~x & ((l & ri) | (ab & bl) | ((l | ri) & (ab | bl)))), ii = x & l & ri & ab & bl;
                        if ((k & 1) == 0) { q0 += PC11[q & 0x555]; q1 += PC11[q & 0xAAA]; i0 += PC11[ii & 0x555]; i1 += PC11[ii & 0xAAA]; }
                        else              { q1 += PC11[q & 0x555]; q0 += PC11[q & 0xAAA]; i1 += PC11[ii & 0x555]; i0 += PC11[ii & 0xAAA]; }
                    }
                    lh.p = p; lh.q0 = q0; lh.q1 = q1; lh.i0 = i0; lh.i1 = i1;
                    u16 x0 = lh.r[0], y0 = (L > 1) ? lh.r[1] : 0, l = (u16)((x0 << 1) & FW), ri = (u16)(x0 >> 1);
                    lh.t = (u16)(((x0 & l & ri & y0) | (~x0 & (l ^ ri ^ y0) & ~(l & ri & y0))) & FW);
                    lh.xp_key = ((u64)x0 << 8) | p;
                    lh.bin_key = ((u64)x0 << 40) | ((u64)p << 32) | ((u64)lh.t << 20) | q0 | ((u64)q1 << 5) | ((u64)i0 << 10) | ((u64)i1 << 15);
                    out.push_back(lh);
                }
            }
            return out;
        };
        struct SideIdx {
            vector<LoadedH> h;
            struct XP { u16 x, p; u32 bin_lo, bin_hi; };
            struct Bin { u16 t, q0, q1, i0, i1; u32 lo, hi; };
            vector<XP> xp; vector<Bin> bins;
            void build(vector<LoadedH> &&in) {
                h = std::move(in);
                sort(h.begin(), h.end(), [](const auto &a, const auto &b) { return a.bin_key < b.bin_key; });
                xp.clear(); bins.clear();
                size_t n = h.size(), i = 0;
                while (i < n) {
                    u64 cx = h[i].xp_key; XP xg{h[i].r[0], h[i].p, (u32)bins.size(), 0};
                    while (i < n && h[i].xp_key == cx) {
                        u64 cb = h[i].bin_key; u32 lo = (u32)i;
                        while (i < n && h[i].bin_key == cb) i++;
                        bins.push_back({h[lo].t, h[lo].q0, h[lo].q1, h[lo].i0, h[lo].i1, lo, (u32)i});
                    }
                    xg.bin_hi = (u32)bins.size(); xp.push_back(xg);
                }
            }
        };
        vector<array<int, 3>> buckets;
        for (int a = 1; a < N_H; a++) for (int e = 0; e <= 28; e++) {
            if (!(top_num[a][e][0] + top_num[a][e][1])) continue;
            for (int ph = 0; ph < 2; ph++) {
                int ab = N_H - a, eb = (ph == 0 ? 27 : 28) - (a - e);
                if (eb >= 0 && eb <= 28 && ab - eb >= 0 && ab - eb <= 28 && bot_num[ab][eb])
                    buckets.push_back({a, e, ph});
            }
        }
        atomic<u64> tot_pairs{0}, tot_pk{0}, tot_box{0}, tot_t01{0}, tot_filt{0};
        const __m512i vmask = _mm512_set1_epi64((long long)MASK64);
        #pragma omp parallel for num_threads(5) schedule(dynamic, 1)
        for (size_t bi_ = 0; bi_ < buckets.size(); bi_++) {
            int A_top = buckets[bi_][0], E_top = buckets[bi_][1], ph = buckets[bi_][2];
            int A_bot = N_H - A_top, E_bot = (ph == 0 ? 27 : 28) - (A_top - E_top);
            SideIdx L, R;
            L.build(load(A_top, E_top, ht, true));
            R.build(load(A_bot, E_bot, hb, false));
            if (L.xp.empty() || R.xp.empty()) continue;
            struct HistRec { u64 mask = 0; i8 slack[4] = {-1, -1, -1, -1}; vector<ScoredHalf> members; };
            vector<HistRec> GH(L.bins.size() * SLOTS), HH(R.bins.size() * SLOTS);
            struct Job { u32 kl, kr; i8 sl[4]; };
            vector<Job> jobs;
            bool top_is_E = (ph == 0);
            u64 lp = 0;
            for (size_t a = 0; a < L.xp.size(); a++) {
                u16 x = L.xp[a].x; int pa = L.xp[a].p;
                for (size_t b = 0; b < R.xp.size(); b++) {
                    u16 y = R.xp[b].x; int cost = pa + R.xp[b].p - PC11[x & y];
                    if (cost > P_MAX) continue;
                    struct Proj { u32 bidx; u8 qE, qO, sE, sO; u64 field; u32 cnt; };
                    thread_local vector<Proj> pl, pr; pl.clear(); pr.clear();
                    for (u32 bi = L.xp[a].bin_lo; bi < L.xp[a].bin_hi; bi++) {
                        const auto &bn = L.bins[bi];
                        u16 add = y & bn.t, g = add & ~x, hh = add & x;
                        int q0 = bn.q0 + PC11[g & 0x555], q1 = bn.q1 + PC11[g & 0xAAA];
                        int i0 = bn.i0 + PC11[hh & 0x555], i1 = bn.i1 + PC11[hh & 0xAAA];
                        int qE = top_is_E ? q0 : q1, qO = top_is_E ? q1 : q0, iE = top_is_E ? i0 : i1, iO = top_is_E ? i1 : i0;
                        if (iE > 13 || iO > 14) continue;
                        u64 poss = (~(u64)x & (add | ((~(u64)bn.t & FW) & (((u64)x << 1) | ((u64)x >> 1))))) & (u64)FW;
                        u64 fd = (u64)x | (((u64)FW - x) << 11) | (poss << 22) | ((u64)(x & add) << 33) | ((u64)(x & ~add) << 44);
                        pl.push_back({bi, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
                    }
                    if (pl.empty()) continue;
                    for (u32 bj = R.xp[b].bin_lo; bj < R.xp[b].bin_hi; bj++) {
                        const auto &bn = R.bins[bj];
                        u16 add = x & bn.t, g = add & ~y, hh = add & y;
                        int q0 = bn.q0 + PC11[g & 0x555], q1 = bn.q1 + PC11[g & 0xAAA];
                        int i0 = bn.i0 + PC11[hh & 0x555], i1 = bn.i1 + PC11[hh & 0xAAA];
                        int qE = !top_is_E ? q0 : q1, qO = !top_is_E ? q1 : q0, iE = !top_is_E ? i0 : i1, iO = !top_is_E ? i1 : i0;
                        if (iE > 13 || iO > 14) continue;
                        u64 poss = (~(u64)y & (add | ((~(u64)bn.t & FW) & (((u64)y << 1) | ((u64)y >> 1))))) & (u64)FW;
                        u64 fd = (u64)y | (((u64)FW - y) << 11) | (poss << 22) | ((u64)(y & add) << 33) | ((u64)(y & ~add) << 44);
                        pr.push_back({bj, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
                    }
                    if (pr.empty()) continue;
                    for (const auto &pa_ : pl) for (const auto &pb_ : pr) {
                        int qe = pa_.qE + pb_.qE - 4; if (qe < 0) continue;
                        int qo = pa_.qO + pb_.qO - 5; if (qo < 0) continue;
                        int se = pa_.sE + pb_.sE - 13; if (se < 0) continue;
                        int so = pa_.sO + pb_.sO - 14; if (so < 0) continue;
                        int slot = (se > 0 ? 1 : 0) | (so > 0 ? 2 : 0) | (qe > 0 ? 4 : 0) | (qo > 0 ? 8 : 0);
                        u32 kl = pa_.bidx * SLOTS + slot, kr = pb_.bidx * SLOTS + slot;
                        auto &gl = GH[kl]; gl.mask |= pb_.field;
                        gl.slack[0] = max(gl.slack[0], (i8)qe); gl.slack[1] = max(gl.slack[1], (i8)qo);
                        gl.slack[2] = max(gl.slack[2], (i8)se); gl.slack[3] = max(gl.slack[3], (i8)so);
                        auto &gr = HH[kr]; gr.mask |= pa_.field;
                        gr.slack[0] = max(gr.slack[0], (i8)qe); gr.slack[1] = max(gr.slack[1], (i8)qo);
                        gr.slack[2] = max(gr.slack[2], (i8)se); gr.slack[3] = max(gr.slack[3], (i8)so);
                        jobs.push_back({kl, kr, {(i8)qe, (i8)qo, (i8)se, (i8)so}});
                        lp += (u64)pa_.cnt * pb_.cnt;
                    }
                }
            }
            tot_pairs += lp;
            if (jobs.empty()) continue;
            auto score_s = [&](const SideIdx &SI, vector<HistRec> &Hv, int Llen, bool is_top) {
                for (size_t k = 0; k < Hv.size(); k++) {
                    auto &hr = Hv[k]; if (!hr.mask) continue;
                    const auto &bn = SI.bins[k / SLOTS];
                    u16 up0 = (u16)(hr.mask & FW), x0_0 = (u16)((hr.mask >> 22) & FW), i0_0 = (u16)((hr.mask >> 33) & FW), bm0 = (u16)((hr.mask >> 44) & FW);
                    for (u32 hi = bn.lo; hi < bn.hi; hi++) {
                        u64 c1, c2; u32 om;
                        if (score_one_half(SI.h[hi].r, Llen, up0, x0_0, i0_0, bm0, hr.slack, ph == 0, is_top, c1, c2, om))
                            hr.members.push_back({c1, c2, om, hi});
                    }
                }
            };
            score_s(L, GH, ht, true); score_s(R, HH, hb, false);
            TierStats bs;
            u64 lpk = 0, lbx = 0;
            for (const auto &jb : jobs) {
                const auto &ma = GH[jb.kl].members, &mb = HH[jb.kr].members;
                if (ma.empty() || mb.empty()) continue;
                int qe = jb.sl[0], qo = jb.sl[1], se = jb.sl[2], so = jb.sl[3];
                int base1[10] = {2 * qe, 2 * qo, se, so, 2 + se + min(3, so), 3 + so + min(2, se), 10, 8, 4, 5};
                int base2[10] = {2, 1, 5, 2 + se, 2, 2, 3, 2, 5, 3};
                u64 b1 = 0, b2 = 0;
                for (int k = 0; k < 10; k++) { assert(base1[k] <= 31 && base2[k] <= 31); b1 |= (u64)(32 + base1[k]) << (6 * k); b2 |= (u64)(32 + base2[k]) << (6 * k); }
                for (size_t i = 0; i < ma.size(); i++) {
                    u64 rem1 = b1 - ma[i].ch1, rem2 = b2 - ma[i].ch2; u32 ora = ma[i].orm;
                    const auto &uh = L.h[ma[i].id];
                    for (size_t j = 0; j < mb.size(); j++) {
                        if (((rem1 - mb[j].ch1) & MASK64) == MASK64 &&
                            (ora | mb[j].orm) == REQ_ALL30 &&
                            ((rem2 - mb[j].ch2) & MASK64) == MASK64) {
                            lpk++;
                            const auto &lh = R.h[mb[j].id];
                            if (!((uh.ec | lh.ec) & 0x80)) continue;
                            if ((uh.col_or | lh.col_or) != FW) continue;
                            if (uh.r[0] == 0 && lh.r[0] == 0) continue;
                            if (uh.r[0] == 0 && !(uh.r[1] & lh.r[0])) continue;
                            if (lh.r[0] == 0 && !(lh.r[1] & uh.r[0])) continue;
                            u16 end_b = lh.r[hb - 1], end_u = uh.r[ht - 1];
                            if (end_b > rv[end_b] || (end_b == rv[end_b] && end_u > rv[end_u])) continue;
                            u16 rows[12];
                            for (int k = 0; k < ht; k++) rows[k] = uh.r[ht - 1 - k];
                            for (int k = 0; k < hb; k++) rows[ht + k] = lh.r[k];
                            // Exact perimeter <= P_MAX check (redundant but airtight)
                            int ptot = 0; for (int rr = 0; rr < H; rr++) { u16 x_ = rows[rr], ab_ = rr ? rows[rr - 1] : 0; ptot += RUN11[x_] + PC11[x_ & ~ab_]; }
                            if (ptot > P_MAX) continue;
                            if (W == H) {
                                int sx = 0, sy = 0, sqd = 0;
                                for (int r = 0; r < H; r++) {
                                    u16 row = rows[r]; int cnt = PC11[row]; sy += r * cnt; sqd += r * r * cnt;
                                    while (row) { int c = __builtin_ctz(row); row &= row - 1; sx += c; sqd -= c * c; }
                                }
                                if (N_H * sqd + sx * sx < sy * sy) continue;
                            }
                            lbx++;
                            test_H_avx256(rows, W, H, bs);
                        }
                    }
                }
            }
            tot_pk += lpk; tot_box += lbx; tot_t01 += bs.tier01; tot_filt += bs.filt;
            if (bs.found.load()) { tot_stats.found = true; tot_stats.witness = bs.witness; }
        }
        tot_stats.pairs += tot_pairs; tot_stats.packed += tot_pk; tot_stats.box += tot_box;
        tot_stats.tier01 += tot_t01; tot_stats.filt += tot_filt;
        fprintf(stderr, "DONE %dx%d [empty>=1,s>=1]: pairs=%llu pk=%llu box=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
                W, H, (unsigned long long)tot_pairs.load(), (unsigned long long)tot_pk.load(),
                (unsigned long long)tot_box.load(), (unsigned long long)tot_t01.load(),
                (unsigned long long)tot_filt.load(), (int)tot_stats.found.load(), omp_get_wtime() - t0);
        fflush(stderr);
    }
};

int main(int argc, char **argv) {
    init_globals(); init_avx_geom();
    // Positive control on WALK48
    {
        int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
        for (int i = 0; i < N_LEN - 1; i++) {
            char m = WALK48[i]; if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else x++;
            px[i + 1] = x; py[i + 1] = y;
        }
        int minx = 999, maxx = -999, miny = 999, maxy = -999;
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            minx = min(minx, px[i]); maxx = max(maxx, px[i]); miny = min(miny, py[i]); maxy = max(maxy, py[i]);
        }
        int W = maxx - minx + 1, H = maxy - miny + 1, nr = max(W, H), nc = min(W, H);
        u16 hrows[20] = {};
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            int rx = px[i] - minx, ry = py[i] - miny;
            hrows[(W > H) ? rx : ry] |= 1u << ((W > H) ? ry : rx);
        }
        TierStats ds;
        test_H_avx256(hrows, nc, nr, ds, true, 48);
        assert(ds.found.load() && verify_walk(ds.witness.c_str()) == 48);
        fprintf(stderr, "Self-test WALK48 PASSED on W=10..11 SeamStore+AVX engine.\n");
    }
    int sel = (argc > 1) ? atoi(argv[1]) : 0; // 0=all, 1=11x11, 2=10x12, 3=10x11, 4=10x10
    TierStats tot;
    ExactBoxSolver sv;
    if (sel == 0 || sel == 1) sv.run(11, 11, tot);
    if (sel == 0 || sel == 2) sv.run(10, 12, tot);
    if (sel == 0 || sel == 3) sv.run(10, 11, tot);
    if (sel == 0 || sel == 4) sv.run(10, 10, tot);
    fprintf(stderr, "ALL W=10..11 [empty>=1,s>=1] DONE: pairs=%llu box=%llu t01=%llu filt=%llu found=%d\n",
            (unsigned long long)tot.pairs, (unsigned long long)tot.box,
            (unsigned long long)tot.tier01, (unsigned long long)tot.filt, (int)tot.found.load());
    return tot.found.load() ? 42 : 0;
}
```

### `s100a_empty_tall_udp.cpp` (`sha256: 088c124a786f90b308c4f1fe70a6bf3551227a1cb9bd7e267bbb62da30d30b8b`)

```cpp
// U-DP-pruned exact verifier for S100a p(H) <= 22 in:
//   (B) Tall boxes H >= 15, W<=H, W+H<=22, W*H>=55 (n_empty >= 0, connected K=H U Q ==> s_r >= 1):
//         7x15, 6x16, 6x15, 5x17, 5x16, 5x15, 4x18, 4x17, 4x16, 4x15, 3x19
//   (A) Wide boxes W=10..11 with n_empty >= 1, s_r >= 1 (connected K=H U Q):
//         11x11, 10x12, 10x11, 10x10
// Reuses exact test_H_avx256 (H<=14) and test_H_b256 (H>=15) with WALK48 positive control.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <immintrin.h>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
static const char *WALK48 =
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU";

constexpr int N_LEN = 100;
constexpr int N_H = 55;
constexpr int P_MAX = 22;

static int G_KIND[N_LEN];
static bool G_EXACT[N_LEN], G_NO_STAY[N_LEN], G_FWD_NS[N_LEN], G_BWD_NS[N_LEN];
static vector<int> G_MARKED, G_NE, G_NO, G_QE, G_QO, G_RE, G_RO;
static u8 PC11[2048], RUN11[2048];
static u16 REV11[2048];

static void init_globals() {
    bool is_q[N_LEN] = {};
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') is_q[i] = true;
    int ns[] = {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95};
    for (int x : ns) G_NO_STAY[x] = true;
    for (int i = 0; i < N_LEN; i++) {
        if (S100A[i] == 'P') G_KIND[i] = is_q[i] ? 1 : -1;
        else {
            bool tq = (i > 0 && is_q[i - 1]) || (i + 1 < N_LEN && is_q[i + 1]);
            bool tr = (i > 0 && S100A[i - 1] == 'P' && !is_q[i - 1]) ||
                      (i + 1 < N_LEN && S100A[i + 1] == 'P' && !is_q[i + 1]);
            G_KIND[i] = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
        }
        G_EXACT[i] = (i >= 6) && (G_KIND[i] >= 0 || G_NO_STAY[i]);
        if (i >= 6 && G_KIND[i] >= 0) {
            G_MARKED.push_back(i);
            if (G_KIND[i] == 2 || G_KIND[i] == 4) ((i & 1) == 0 ? G_NE : G_NO).push_back(i);
            if (G_KIND[i] == 1) ((i & 1) == 0 ? G_QE : G_QO).push_back(i);
            if (G_KIND[i] == 3 || G_KIND[i] == 4) ((i & 1) == 0 ? G_RE : G_RO).push_back(i);
        }
    }
    for (int i = 0; i < N_LEN; i++) {
        G_FWD_NS[i] = i >= 7 && G_EXACT[i] && G_EXACT[i - 1];
        G_BWD_NS[i] = i <= N_LEN - 2 && G_EXACT[i] && G_EXACT[i + 1];
    }
    for (int x = 0; x < 2048; x++) {
        PC11[x] = (u8)__builtin_popcount(x);
        RUN11[x] = (u8)__builtin_popcount(x & ~(x << 1));
        u16 r = 0; for (int b = 0; b < 11; b++) if ((x >> b) & 1) r |= 1u << (10 - b);
        REV11[x] = r;
    }
}

static inline int verify_walk(const char *moves) {
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = moves[i];
        if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else if (m == 'R') x++; else return -1;
        px[i + 1] = x; py[i + 1] = y;
    }
    for (int i = 0; i < N_LEN; i++)
        for (int j = i + 1; j < N_LEN; j++)
            if (px[i] == px[j] && py[i] == py[j]) return -1;
    int c = 0;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H')
        for (int j = i + 2; j < N_LEN; j++) if (S100A[j] == 'H')
            if (abs(px[i] - px[j]) + abs(py[i] - py[j]) == 1) c++;
    return c;
}

struct TierStats {
    u64 pairs = 0, packed = 0, box = 0, tier01 = 0, filt = 0;
    atomic<bool> found{false};
    string witness;
};

#include "test_h_avx.hpp"

struct B256 {
    u64 w[4];
    inline B256() { w[0] = w[1] = w[2] = w[3] = 0; }
    inline B256(u64 a, u64 b, u64 c, u64 d) { w[0] = a; w[1] = b; w[2] = c; w[3] = d; }
    inline bool any() const { return (w[0] | w[1] | w[2] | w[3]) != 0; }
    inline int pc() const { return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) + __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]); }
    inline void set_bit(int b) { w[b >> 6] |= 1ULL << (b & 63); }
    inline int ctz() const {
        if (w[0]) return __builtin_ctzll(w[0]);
        if (w[1]) return 64 + __builtin_ctzll(w[1]);
        if (w[2]) return 128 + __builtin_ctzll(w[2]);
        return 192 + __builtin_ctzll(w[3]);
    }
    inline B256 pop_lsb_bit() {
        B256 r;
        if (w[0]) { r.w[0] = w[0] & -w[0]; w[0] ^= r.w[0]; return r; }
        if (w[1]) { r.w[1] = w[1] & -w[1]; w[1] ^= r.w[1]; return r; }
        if (w[2]) { r.w[2] = w[2] & -w[2]; w[2] ^= r.w[2]; return r; }
        r.w[3] = w[3] & -w[3]; w[3] ^= r.w[3]; return r;
    }
    inline bool single() const { return pc() == 1; }
    inline bool operator==(const B256 &o) const { return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2] && w[3] == o.w[3]; }
    inline bool operator!=(const B256 &o) const { return !(*this == o); }
    inline B256 operator&(const B256 &o) const { return {w[0] & o.w[0], w[1] & o.w[1], w[2] & o.w[2], w[3] & o.w[3]}; }
    inline B256 operator|(const B256 &o) const { return {w[0] | o.w[0], w[1] | o.w[1], w[2] | o.w[2], w[3] | o.w[3]}; }
    inline B256 operator^(const B256 &o) const { return {w[0] ^ o.w[0], w[1] ^ o.w[1], w[2] ^ o.w[2], w[3] ^ o.w[3]}; }
    inline B256 andnot(const B256 &o) const { return {w[0] & ~o.w[0], w[1] & ~o.w[1], w[2] & ~o.w[2], w[3] & ~o.w[3]}; }
    inline B256 &operator&=(const B256 &o) { w[0] &= o.w[0]; w[1] &= o.w[1]; w[2] &= o.w[2]; w[3] &= o.w[3]; return *this; }
    inline B256 &operator|=(const B256 &o) { w[0] |= o.w[0]; w[1] |= o.w[1]; w[2] |= o.w[2]; w[3] |= o.w[3]; return *this; }
};

struct GridGeom {
    int W, H, PAD, S, HT, BITS;
    B256 all, no_l, no_r, ep_base, op_base, bx, ex;
    void init(int W_, int H_, int PAD_ = 1) {
        W = W_; H = H_; PAD = PAD_; S = W + 2 * PAD; HT = H + 2 * PAD; BITS = S * HT;
        assert(BITS <= 256 && S <= 16);
        all = no_l = no_r = ep_base = bx = B256();
        for (int r = 0; r < HT; r++) for (int c = 0; c < S; c++) {
            int b = r * S + c; all.set_bit(b);
            if (c > 0) no_l.set_bit(b);
            if (c < S - 1) no_r.set_bit(b);
            if (((r + c) & 1) == 0) ep_base.set_bit(b);
            if (r >= PAD && r < PAD + H && c >= PAD && c < PAD + W) bx.set_bit(b);
        }
        op_base = all ^ ep_base; ex = all.andnot(bx);
    }
    inline B256 left(const B256 &x0) const { B256 x = x0 & no_l; return {(x.w[0]>>1)|(x.w[1]<<63),(x.w[1]>>1)|(x.w[2]<<63),(x.w[2]>>1)|(x.w[3]<<63),x.w[3]>>1}; }
    inline B256 right(const B256 &x0) const { B256 x = x0 & no_r; return {x.w[0]<<1,(x.w[1]<<1)|(x.w[0]>>63),(x.w[2]<<1)|(x.w[1]>>63),(x.w[3]<<1)|(x.w[2]>>63)}; }
    inline B256 up(const B256 &x) const { int ls = 64 - S; return {(x.w[0]>>S)|(x.w[1]<<ls),(x.w[1]>>S)|(x.w[2]<<ls),(x.w[2]>>S)|(x.w[3]<<ls),x.w[3]>>S}; }
    inline B256 down(const B256 &x) const { int rs = 64 - S; return {(x.w[0]<<S)&all.w[0],((x.w[1]<<S)|(x.w[0]>>rs))&all.w[1],((x.w[2]<<S)|(x.w[1]>>rs))&all.w[2],((x.w[3]<<S)|(x.w[2]>>rs))&all.w[3]}; }
    inline B256 nb(const B256 &x) const { return left(x) | right(x) | up(x) | down(x); }
    inline B256 nb_f(const B256 &x) const { return nb(x) | (x & ex); }
    inline void deg(const B256 &x, B256 &d2, B256 &d3, B256 &d4) const {
        B256 l = left(x), r = right(x), u = up(x), d = down(x), lr = l & r, ud = u & d, LR = l | r, UD = u | d;
        d2 = lr | ud | (LR & UD); d3 = (lr & UD) | (ud & LR); d4 = lr & ud;
    }
    inline B256 two(const B256 &x) const { B256 l = left(x), r = right(x), u = up(x), d = down(x); return (l & r) | (u & d) | ((l | r) & (u | d)); }
};

static bool verify_full_ordinary_P_b256(const int *placed_1, const GridGeom &g1, int W, int H, string &out_moves) {
    const int P6 = 6, S6 = W + 2 * P6, H6 = H + 2 * P6; assert(S6 * H6 <= 1024);
    u8 occ[1024] = {}; int full[N_LEN]; for (int i = 0; i < N_LEN; i++) full[i] = -1;
    for (int i : G_MARKED) { int p = (placed_1[i] / g1.S - g1.PAD + P6) * S6 + (placed_1[i] % g1.S - g1.PAD + P6); full[i] = p; occ[p] = 1; }
    int gaps[6][3] = {{32, 35, 2}, {82, 85, 2}, {26, 31, 4}, {9, 15, 5}, {89, 96, 6}, {64, 76, 11}};
    int dirs[4] = {-1, 1, -S6, S6};
    auto dfs_pre = [&](auto &&self, int idx_p, int pos_c) -> bool {
        if (idx_p < 0) return true;
        for (int d : dirs) { int nxt = pos_c + d; if (!occ[nxt]) { occ[nxt] = 1; full[idx_p] = nxt; if (self(self, idx_p - 1, nxt)) return true; occ[nxt] = 0; } }
        return false;
    };
    function<bool(int)> fill_g;
    auto dfs_gap = [&](auto &&self, int gi, int pos_c, int rem, int tgt) -> bool {
        if (abs(pos_c / S6 - tgt / S6) + abs(pos_c % S6 - tgt % S6) > rem + 1) return false;
        if (rem == 0) return fill_g(gi + 1);
        for (int d : dirs) { int nxt = pos_c + d; if (!occ[nxt]) { occ[nxt] = 1; full[gaps[gi][0] + (gaps[gi][2] - rem + 1)] = nxt; if (self(self, gi, nxt, rem - 1, tgt)) return true; occ[nxt] = 0; } }
        return false;
    };
    fill_g = [&](int gi) -> bool { return gi == 6 ? dfs_pre(dfs_pre, 5, full[6]) : dfs_gap(dfs_gap, gi, full[gaps[gi][0]], gaps[gi][2], full[gaps[gi][1]]); };
    if (!fill_g(0)) return false;
    out_moves.resize(N_LEN - 1);
    for (int i = 0; i < N_LEN - 1; i++) {
        int r1 = full[i] / S6, c1 = full[i] % S6, r2 = full[i + 1] / S6, c2 = full[i + 1] % S6;
        out_moves[i] = (c2 == c1 + 1) ? 'R' : (c2 == c1 - 1) ? 'L' : (r2 == r1 + 1) ? 'U' : 'D';
    }
    return true;
}

static void test_H_b256(const u16 *rows, int W, int H, TierStats &stats, int min_c = 49) {
    GridGeom g; g.init(W, H, 1); B256 Hb;
    for (int r = 0; r < H; r++) for (int c = 0; c < W; c++) if ((rows[r] >> c) & 1) Hb.set_bit((r + 1) * g.S + (c + 1));
    assert(Hb.pc() == N_H);
    B256 E = (Hb & g.ep_base).pc() == 28 ? g.ep_base : g.op_base, O = g.all ^ E;
    B256 X, Y, I4; g.deg(Hb, X, Y, I4); X = X.andnot(Hb);
    B256 I = I4 & Hb, Bm = Hb.andnot(I), R = Bm & Y;
    B256 tr2, tr, qd; g.deg(R, tr2, tr, qd); tr = tr.andnot(Hb); qd = qd.andnot(Hb);
    int sa = 13 - (I & E).pc(), sb = 14 - (I & O).pc();
    int da = sa - (tr & O).pc() - (qd & O).pc(), db = sb - (tr & E).pc() - (qd & E).pc();
    if (da < 0 || db < 0) return;
    int xa = (X & E).pc(), xb = (X & O).pc(); if (xa < 4 || xb < 5) return;
    B256 F = X.andnot(Y), conf = g.two(F) & Hb;
    if ((conf & E).pc() > 2 * (xb - 5) || (conf & O).pc() > 2 * (xa - 4)) return;
    B256 sat = (da == 0 ? O : B256()) | (db == 0 ? E : B256());
    B256 Nm = (R & g.nb(X)) | (Bm & g.nb(X.andnot(sat & tr2)));
    int na = (Nm & E).pc(), nbc = (Nm & O).pc(); if (na < 10 || nbc < 8) return;
    B256 forced = (X & (xa == 4 ? E : B256())) | (X & (xb == 5 ? O : B256()));
    B256 free_m = g.all.andnot(Hb | forced), plow = free_m.andnot(sat & g.nb(R)), ord = g.nb_f(free_m);
    B256 U = Nm.andnot(Y) & g.nb_f(plow & ord); if ((U & E).pc() < 2 || !(U & O).any()) return;
    B256 must = (Hb & g.nb(forced & F)) | (Nm & (na == 10 ? E : B256())) | (Nm & (nbc == 8 ? O : B256()));
    B256 P = Bm.andnot(must) & g.nb_f(free_m & ord) & (Y | g.nb_f(plow & ord));
    B256 pl = I | (Bm.andnot(must) & ((sa > 0 ? E : B256()) | (sb > 0 ? O : B256())));
    if (Hb.andnot(pl | Nm | P).any()) return;
    B256 mid = pl & E & g.nb(P) & g.nb(Nm) & g.two(P | Nm); if (mid.pc() < 2 || (mid & I).pc() < 2 - sa) return;
    B256 E0 = P & g.nb(mid); if (E0.pc() < 2) return;
    B256 D = Nm & g.nb(Nm), Lr = Nm & g.nb(pl), Qm = X & g.nb(Lr);
    if ((Qm & E).pc() < 4 || (Qm & O).pc() < 4) return;
    auto pair_f = [&](const B256 &a, const B256 &b) { return g.nb(a) & g.nb(b) & g.two(a | b); };
    auto step_f = [&](B256 cur, int steps) { for (int s = 0; s < steps; s++) cur = g.nb_f(cur) & free_m; return g.nb_f(cur); };
    auto step_p = [&](B256 cur, int steps) { for (int s = 0; s < steps; s++) cur = g.nb(cur) & pl; return g.nb(cur); };
    B256 H87 = X & pair_f(Nm & g.nb(mid), U), H19 = X & pair_f(Nm & g.nb(mid), Lr), LP = P & g.nb(pl);
    B256 H86 = U & g.nb(H87), H83 = LP & g.nb_f(free_m & g.nb_f(plow & g.nb(H86)));
    B256 H98 = X & O & pair_f(U, Lr), H97 = U & g.nb(H98), H90 = E0 & step_f(H97, 6);
    B256 H89 = g.nb(H90) & mid, H88 = g.nb(H89) & Nm;
    H87 &= g.nb(H88); H86 &= g.nb(H87); H83 &= g.nb_f(free_m & g.nb_f(plow & g.nb(H86)));
    B256 NP = Nm & g.nb(P), H8 = X & O & pair_f(U, NP), H9 = Nm & g.nb(H8);
    B256 H16 = g.nb(mid & g.nb(Nm & g.nb(H19))) & E0, H10 = P & g.nb(H9) & step_f(H16, 5);
    B256 AP = X & pair_f(NP, Lr), H38 = AP & O, H37 = NP & g.nb(H38), H36 = P & g.nb(H37);
    B256 PP = P & g.nb(P), H33 = PP & step_f(H36, 2), H32 = PP & g.nb(H33);
    B256 H25 = AP & E, H26 = NP & g.nb(H25), H27 = P & g.nb(H26) & step_f(H32, 4);
    B256 DL = X & pair_f(D, Lr), DT = D & g.nb(DL), DZ = DT & g.nb(DT);
    B256 H55 = DL & E & g.nb(DZ), H58 = DL & O & g.nb(DZ), H44 = X & O & g.two(Lr);
    H97 &= step_f(H90, 6); H98 &= g.nb(H97); H90 &= step_f(H97, 6);
    H86 &= g.nb_f(plow & g.nb_f(free_m & g.nb(H83))); H87 &= g.nb(H86); H88 &= g.nb(H87);
    H89 &= pair_f(H88, H90); H90 &= g.nb(H89); H88 &= g.nb(H89);
    H8 &= g.nb(H9 & g.nb(H10)); H9 &= g.nb(H10) & g.nb(H8); B256 H7 = U & g.nb(H8);
    H16 &= step_f(H10, 5); B256 H17 = mid & pair_f(H16, Nm & g.nb(H19));
    H16 &= g.nb(H17); B256 H18 = Nm & g.nb(H17) & g.nb(H19); H19 &= g.nb(H18);
    H32 &= step_f(H27, 4); H33 &= g.nb(H32); H36 &= step_f(H33, 2); H37 &= g.nb(H36); H38 &= g.nb(H37);
    H26 &= g.nb(H27); H25 &= g.nb(H26);
    B256 H20 = Lr & g.nb(H19), H24 = Lr & g.nb(H25), H39 = Lr & g.nb(H38), H43 = Lr & g.nb(H44);
    B256 H54 = Lr & g.nb(H55), H56 = DZ & g.nb(H55), H57 = DZ & g.nb(H58), H59 = Lr & g.nb(H58), H99 = Lr & g.nb(H98);
    if (!H87.any() || !H19.any() || !H83.any() || !H10.any() || !H27.any() || !DZ.any() ||
        !H17.any() || !H89.any() || !H38.any() || !H25.any() || !H7.any() || !H98.any()) return;
    H20 &= step_p(H24, 3); H39 &= step_p(H43, 3);
    if (!H20.any() || !H39.any()) return;
    stats.tier01++;
    B256 dom[N_LEN], uarr[5] = {pl, X, Nm, P, U};
    for (int i = 6; i < N_LEN; i++) {
        int kd = G_KIND[i]; B256 par = ((i & 1) == 0) ? E : O;
        dom[i] = (kd < 0) ? (G_NO_STAY[i] ? ((free_m | g.ex) & par) : ((free_m & par) | g.ex)) : (uarr[kd] & par);
    }
    dom[6] &= H7; dom[7] &= H8; dom[8] &= H9; dom[9] &= H10;
    dom[15] &= H16; dom[16] &= H17; dom[17] &= H18; dom[18] &= H19; dom[19] &= H20;
    dom[23] &= H24; dom[24] &= H25; dom[25] &= H26; dom[26] &= H27;
    dom[31] &= H32; dom[32] &= H33; dom[35] &= H36; dom[36] &= H37; dom[37] &= H38; dom[38] &= H39;
    dom[42] &= H43; dom[43] &= H44;
    dom[53] &= H54; dom[54] &= H55; dom[55] &= H56; dom[56] &= H57; dom[57] &= H58; dom[58] &= H59;
    dom[82] &= H83; dom[85] &= H86; dom[86] &= H87; dom[87] &= H88; dom[88] &= H89; dom[89] &= H90;
    dom[96] &= H97; dom[97] &= H98; dom[98] &= H99; dom[99] &= (sb > 0 ? O : I);
    const int Q_IDS[9] = {7, 18, 24, 37, 43, 54, 57, 86, 97};
    const int GAPS[6][3] = {{9, 15, 5}, {26, 31, 4}, {32, 35, 2}, {64, 76, 11}, {82, 85, 2}, {89, 96, 6}};
    auto prop = [&](B256 *dc) -> bool {
        for (int ps = 0; ps < 6; ps++) {
            bool ch = false; B256 a = dc[6], b = dc[6], c = dc[6], e = dc[6];
            for (int i = 7; i < N_LEN; i++) {
                B256 y = dc[i], l = g.left(a|c|e)&y, r = g.right(b|c|e)&y, u = g.up(a|b|c)&y, d = g.down(a|b|e)&y, ht;
                if (!G_FWD_NS[i]) { ht = l|r|u|d|((a|b|c|e)&g.ex&y); B256 w = ht&g.ex; a=l|w; b=r|w; c=u|w; e=d|w; }
                else { ht = l|r|u|d; a=l; b=r; c=u; e=d; }
                if (G_KIND[i] >= 0 && !ht.any()) return false;
                if (ht != y) { dc[i] = ht; ch = true; }
            }
            a = b = c = e = dc[N_LEN - 1];
            for (int i = N_LEN - 2; i >= 6; i--) {
                B256 y = dc[i], l = g.left(a|c|e)&y, r = g.right(b|c|e)&y, u = g.up(a|b|c)&y, d = g.down(a|b|e)&y, ht;
                if (!G_BWD_NS[i]) { ht = l|r|u|d|((a|b|c|e)&g.ex&y); B256 w = ht&g.ex; a=l|w; b=r|w; c=u|w; e=d|w; }
                else { ht = l|r|u|d; a=l; b=r; c=u; e=d; }
                if (G_KIND[i] >= 0 && !ht.any()) return false;
                if (ht != y) { dc[i] = ht; ch = true; }
            }
            B256 q_fix;
            for (int qi : Q_IDS) { B256 dm = dc[qi]; if (dm.single()) { if ((dm & q_fix).any()) return false; q_fix |= dm; } }
            if (q_fix.any()) {
                if ((g.two(q_fix & F) & Hb).any()) return false;
                for (int i = 6; i < N_LEN; i++) if ((G_KIND[i] < 0 || (G_KIND[i] == 1 && !dc[i].single())) && (dc[i] & q_fix).any()) {
                    B256 nw = dc[i].andnot(q_fix); if (!nw.any()) return false; dc[i] = nw; ch = true;
                }
            }
            B256 used, multi, fixed;
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                B256 dm = dc[i]; if (dm.single()) { if ((dm & fixed).any()) return false; fixed |= dm; }
                multi |= dm & used; used |= dm;
            }
            if (Hb.andnot(used).any()) return false;
            B256 only = Hb.andnot(multi);
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                B256 dm = dc[i], sa_ = dm & only;
                if (sa_.any()) { if (!sa_.single()) return false; if (dm != sa_) { dc[i] = sa_; ch = true; } }
                else if (!dm.single() && (dm & fixed).any()) { B256 nw = dm.andnot(fixed); if (!nw.any()) return false; dc[i] = nw; ch = true; }
            }
            if (!ch) break;
        }
        return true;
    };
    if (!prop(dom)) return;
    stats.filt++;
    auto dfs = [&](auto &&self, B256 *dc, bool do_prop) -> bool {
        if (do_prop && !prop(dc)) return false;
        int placed[N_LEN], best_i = -1, best_sz = 999;
        for (int i : G_MARKED) { int sz = dc[i].pc(); if (sz == 1) placed[i] = dc[i].ctz(); else { placed[i] = -1; if (sz < best_sz) { best_sz = sz; best_i = i; } } }
        for (int k = 0; k < 6; k++) {
            int a = GAPS[k][0], b = GAPS[k][1], gl = GAPS[k][2];
            if (placed[a] >= 0 && placed[b] >= 0) {
                int dist = abs(placed[a]/g.S - placed[b]/g.S) + abs(placed[a]%g.S - placed[b]%g.S);
                if (dist > gl + 1 || ((dist ^ (gl + 1)) & 1)) return false;
            }
        }
        if (best_i < 0) {
            string mv;
            if (verify_full_ordinary_P_b256(placed, g, W, H, mv)) {
                int cc = verify_walk(mv.c_str());
                if (cc >= min_c) { stats.found = true; stats.witness = mv; fprintf(stderr, "FOUND C=%d: %s\n", cc, mv.c_str()); fflush(stderr); return true; }
            }
            return false;
        }
        B256 m = dc[best_i];
        while (m.any()) { B256 bt = m.pop_lsb_bit(), nd[N_LEN]; memcpy(nd, dc, sizeof(nd)); nd[best_i] = bt; if (self(self, nd, true)) return true; }
        return false;
    };
    dfs(dfs, dom, false);
}

// U-DP-pruned exact DFS over all H in W x H touching all 4 walls with connected K=H U Q (s_r >= 1 at empty rows).
static void run_udp_WH(int W, int H, bool req_empty) {
    double t0 = omp_get_wtime();
    int max_er = P_MAX - (W + H);
    assert(max_er >= 0 && max_er <= 3 && W * H >= N_H);
    int MW = 1 << W, FW = MW - 1;
    int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
    vector<u16> good_rows, all_rows_dp, rv(MW);
    all_rows_dp.push_back(0);
    for (int x = 0; x < MW; x++) {
        rv[x] = (u16)(REV11[x] >> (11 - W));
        if (x > 0 && RUN11[x] <= 1 + max_er) { good_rows.push_back((u16)x); all_rows_dp.push_back((u16)x); }
    }
    auto row_R = [&](int x, int y) { int l = (y << 1) & FW, r = y >> 1; return (u16)(~y & FW & ((l & r) | (x & (l | r)))); };
    auto row_TN = [&](int x, int y) { int l = (y << 1) & FW, r = y >> 1; int rd = ~y & FW & ((l & r) | (x & (l | r))); return (u16)((x & y & l & r) | (~y & FW & (l | r | x) & ~rd)); };
    auto row_C = [&](int x, int y) { return (x == 0 && y == 0) ? 77 : (PC11[y & ~x] + PC11[y & ~(y << 1)]); };

    // Build compact U-DP over {0} U good_rows (allowing y=0 iff x!=0 — exact superset of s_r >= 1!)
    unordered_map<int, int> sidx; vector<int> sX, sT;
    auto get_s = [&](int x, int t) -> int {
        int m = min(x * MW + t, rv[x] * MW + rv[t]);
        auto it = sidx.find(m); if (it != sidx.end()) return it->second;
        int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
    };
    get_s(0, 0);
    for (size_t i = 0; i < sX.size(); i++) {
        int sx = sX[i];
        for (u16 y : all_rows_dp) { if (sx == 0 && y == 0) continue; get_s(y, row_TN(sx, y)); }
    }
    int S = (int)sX.size(), nA = (int)all_rows_dp.size();
    vector<int> Zg((size_t)S * nA, -1); vector<u8> Cg((size_t)S * nA, 77), NYg(nA); vector<u16> Rg((size_t)S * nA, 0);
    for (int gi = 0; gi < nA; gi++) NYg[gi] = PC11[all_rows_dp[gi]];
    for (int s = 0; s < S; s++) {
        int sx = sX[s];
        for (int gi = 0; gi < nA; gi++) {
            int y = all_rows_dp[gi]; if (sx == 0 && y == 0) continue;
            int tn = row_TN(sx, y);
            Zg[(size_t)s * nA + gi] = sidx.at(min(y * MW + tn, rv[y] * MW + rv[tn]));
            Cg[(size_t)s * nA + gi] = (u8)row_C(sx, y);
            Rg[(size_t)s * nA + gi] = row_R(sx, y);
        }
    }
    size_t SZ = (size_t)(N_H + 1) * (P_MAX + 1) * S;
    vector<u8> V(SZ, 0);
    auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (P_MAX + 1) + d) * S + s; };
    V[vi(N_H, P_MAX, 0)] = 1;
    for (int n = N_H; n >= 1; n--) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
        if (!V[vi(n, d, s)]) continue;
        int sx = sX[s];
        for (int gi = 0; gi < nA; gi++) {
            if (sx == 0 && gi == 0) continue;
            int c = Cg[(size_t)s * nA + gi]; if (c > d) continue;
            int ny = NYg[gi]; if (ny > n) continue;
            V[vi(n - ny, d - c, Zg[(size_t)s * nA + gi])] = 1;
        }
    }
    vector<int> idp(SZ, 0); int nid = 1;
    for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
    vector<array<u8, 10>> U(nid); for (int i = 0; i < nid; i++) U[i].fill(63);
    for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
    for (int n = 1; n <= N_H; n++) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
        int my = idp[vi(n, d, s)]; if (!my) continue;
        int sx = sX[s], tt = sT[s]; auto &dst = U[my];
        for (int gi = 0; gi < nA; gi++) {
            if (sx == 0 && gi == 0) continue;
            int c = Cg[(size_t)s * nA + gi]; if (c > d) continue;
            int ny = NYg[gi]; if (ny > n) continue;
            int ch = idp[vi(n - ny, d - c, Zg[(size_t)s * nA + gi])]; if (!ch) continue;
            int y = all_rows_dp[gi], ty = tt & y;
            int dc = PC11[Rg[(size_t)s * nA + gi]] + PC11[ty & ~sx], di = PC11[ty & sx];
            auto &src = U[ch];
            for (int q = 0; q <= 9; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
        }
    }
    int root = idp[vi(N_H, P_MAX, 0)];
    if (!root || U[root][9] > 27) {
        fprintf(stderr, "DONE %dx%d [%s]: KILLED BY U-DP ROOT (S=%d, U=%d>27) dt=%.2fs\n",
                W, H, req_empty ? "empty>=1,s>=1" : "all", S, root ? U[root][9] : -1, omp_get_wtime() - t0);
        fflush(stderr);
        return;
    }
    fprintf(stderr, "Box %dx%d [%s] S=%d nid=%d dp=%.2fs\n", W, H, req_empty ? "empty>=1,s>=1" : "all", S, nid, omp_get_wtime() - t0);
    fflush(stderr);

    atomic<u64> boards{0}, t01{0}, filt{0}; atomic<bool> found{false};
    #pragma omp parallel for num_threads(5) schedule(dynamic)
    for (size_t gi0 = 0; gi0 < good_rows.size(); gi0++) {
        u16 y0 = good_rows[gi0];
        int a0 = PC11[y0], er0 = RUN11[y0] - 1, p0 = RUN11[y0] + a0;
        if (a0 + (H - 1) * W < N_H || a0 > N_H - 1) continue;
        int yq0 = row_R(0, y0), qi0 = PC11[yq0 & e_mask], ri0 = PC11[yq0 & o_mask];
        int z0 = Zg[(size_t)0 * nA + (gi0 + 1)];
        int ch0 = idp[vi(N_H - a0, P_MAX - p0, z0)];
        int r0a = max(0, 4 - qi0) + max(0, 5 - ri0), r0b = max(0, 5 - qi0) + max(0, 4 - ri0);
        if (!ch0 || (U[ch0][r0a] > 27 && U[ch0][r0b] > 27)) continue;
        u16 stk[20]; stk[0] = y0; TierStats ls;
        auto dfs = [&](auto &&self, int r, u16 prev_ne, u16 prev2, bool prev_empty, int a, int e, int p,
                       int q0, int q1, int i0, int i1, int er, int ec_ex, u16 ended, u16 col_or, bool has_empty) -> void {
            if (r == H) {
                if (req_empty && !has_empty) return;
                if (a != N_H || col_or != FW || (e != 27 && e != 28) || p > P_MAX) return;
                u16 eb = stk[H - 1];
                if (eb > rv[eb] || (eb == rv[eb] && y0 > rv[y0])) return;
                if (W == H) {
                    int sx = 0, sy = 0, sqd = 0;
                    for (int rr = 0; rr < H; rr++) {
                        u16 row = stk[rr]; int cnt = PC11[row]; sy += rr * cnt; sqd += rr * rr * cnt;
                        while (row) { int c = __builtin_ctz(row); row &= row - 1; sx += c; sqd -= c * c; }
                    }
                    if (N_H * sqd + sx * sx < sy * sy) return;
                }
                boards++;
                if (H <= 14 && W <= 11) test_H_avx256(stk, W, H, ls);
                else test_H_b256(stk, W, H, ls);
                return;
            }
            int rem_after = H - 1 - r;
            u16 x = prev_empty ? 0 : prev_ne;
            if (r > 0 && r < H - 1 && !prev_empty && a + rem_after * W >= N_H && a <= N_H - 1) {
                // Step to yy = 0 (index 0 in all_rows_dp)
                int l = (x << 1) & FW, ri = x >> 1;
                // yy = 0 => f = 0, g = 0, yq = 0!
                int qi = q1, ri_ = q0, ii = i1, ji = i0;
                int tn = row_TN(x, 0);
                int ch = idp[vi(N_H - a, P_MAX - p, sidx.at(min(tn, (int)rv[tn])))];
                if (ch) {
                    int rq0 = max(0, 4 - qi) + max(0, 5 - ri_), rq1 = max(0, 5 - qi) + max(0, 4 - ri_);
                    if ((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                        (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27)) {
                        stk[r] = 0;
                        self(self, r + 1, prev_ne, x, true, a, a - e, p, qi, ri_, ii, ji, er, ec_ex, (u16)(ended | prev_ne), col_or, true);
                    }
                }
            }
            if (req_empty && !has_empty && rem_after < 2) return;
            for (u16 y : good_rows) {
                if (r == H - 1 && y > rv[y]) continue;
                int er2 = er + (RUN11[y] - 1); if (er2 > max_er) continue;
                int ec2 = ec_ex, p2;
                if (!prev_empty) {
                    ec2 += PC11[ended & y];
                    p2 = p + RUN11[y] + PC11[y & ~prev_ne];
                } else {
                    u16 ov = prev_ne & y; if (!ov) continue;
                    ec2 += (PC11[ov] - 1) + PC11[(ended & ~prev_ne) & y];
                    p2 = p + RUN11[y] + PC11[y];
                }
                if (er2 + ec2 > max_er) continue;
                int a2 = a + PC11[y]; if (a2 > N_H || a2 + rem_after * W < N_H) continue;
                u16 co2 = (u16)(col_or | y);
                if (p2 + rem_after + PC11[FW & ~co2] > P_MAX) continue;
                int e2 = a - e + PC11[y & e_mask]; if (e2 > 28 || a2 - e2 > 28) continue;
                int l = (x << 1) & FW, ri = x >> 1, f = x & l & ri & prev2 & y;
                int g = (~x) & (l ^ ri ^ prev2) & (~(l & ri & prev2)) & y, yq = row_R(x, y);
                int qi = q1 + PC11[yq & e_mask] + PC11[g & o_mask];
                int ri_ = q0 + PC11[yq & o_mask] + PC11[g & e_mask];
                int ii = i1 + PC11[f & o_mask], ji = i0 + PC11[f & e_mask];
                int tn = row_TN(x, y);
                int ch = idp[vi(N_H - a2, P_MAX - p2, sidx.at(min(y * MW + tn, rv[y] * MW + rv[tn])))];
                if (!ch) continue;
                int rq0 = max(0, 4 - qi) + max(0, 5 - ri_), rq1 = max(0, 5 - qi) + max(0, 4 - ri_);
                if (!((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                      (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27))) continue;
                stk[r] = y;
                self(self, r + 1, y, x, false, a2, e2, p2, qi, ri_, ii, ji, er2, ec2, (u16)((ended | prev_ne) & ~y), co2, has_empty);
            }
        };
        dfs(dfs, 1, y0, 0, false, a0, PC11[y0 & e_mask], p0, qi0, ri0, 0, 0, er0, 0, 0, y0, false);
        t01 += ls.tier01; filt += ls.filt; if (ls.found.load()) found = true;
    }
    fprintf(stderr, "DONE %dx%d [%s]: boards=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
            W, H, req_empty ? "empty>=1,s>=1" : "all",
            (unsigned long long)boards.load(), (unsigned long long)t01.load(),
            (unsigned long long)filt.load(), (int)found.load(), omp_get_wtime() - t0);
    fflush(stderr);
}

int main() {
    init_globals(); init_avx_geom();
    {
        int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
        for (int i = 0; i < N_LEN - 1; i++) {
            char m = WALK48[i]; if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else x++;
            px[i + 1] = x; py[i + 1] = y;
        }
        int minx = 999, maxx = -999, miny = 999, maxy = -999;
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            minx = min(minx, px[i]); maxx = max(maxx, px[i]); miny = min(miny, py[i]); maxy = max(maxy, py[i]);
        }
        int W = maxx - minx + 1, H = maxy - miny + 1, nr = max(W, H), nc = min(W, H);
        u16 hrows[20] = {};
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            int rx = px[i] - minx, ry = py[i] - miny;
            hrows[(W > H) ? rx : ry] |= 1u << ((W > H) ? ry : rx);
        }
        TierStats ds1, ds2;
        test_H_avx256(hrows, nc, nr, ds1, true, 48);
        test_H_b256(hrows, nc, nr, ds2, 48);
        assert(ds1.found.load() && ds2.found.load() && verify_walk(ds1.witness.c_str()) == 48 && verify_walk(ds2.witness.c_str()) == 48);
        fprintf(stderr, "Self-test WALK48 PASSED on both AVX-512 and B256 engines.\n");
    }
    // (B) Tall boxes H >= 15 (all n_empty >= 0, s_r >= 1)
    run_udp_WH(7, 15, false);
    run_udp_WH(6, 16, false);
    run_udp_WH(6, 15, false);
    run_udp_WH(5, 17, false);
    run_udp_WH(5, 16, false);
    run_udp_WH(5, 15, false);
    run_udp_WH(4, 18, false);
    run_udp_WH(4, 17, false);
    run_udp_WH(4, 16, false);
    run_udp_WH(4, 15, false);
    run_udp_WH(3, 19, false);
    // (A) Wide boxes W=10..11 with n_empty >= 1, s_r >= 1
    run_udp_WH(11, 11, true);
    run_udp_WH(10, 12, true);
    run_udp_WH(10, 11, true);
    run_udp_WH(10, 10, true);
    return 0;
}
```

### `s100a_disc25.cpp` (`sha256: c1d5f9bc55deee1f60795452b20ce06496fa965a27742acdee9f5e5e87e9daa9`)

```cpp
// Exact verifier for ALL 25 surviving disconnected (2-component) K = H U Q bipartitions of S100a
// at p(H) = p(H1) + p(H2) <= 22. (>=3 components were proved empty: 0/814 survive sum p_min <= 22.)
// For each bipartition (S1, S2) with |H1| >= |H2|:
//   - p(H1) <= p1max = 22 - p_min(S2) <= 19, and W + H <= p1max ==> min(W, H) <= 9, max(W, H) <= 15.
//   - Note S1 is a single connected component of K = H U Q (no two consecutive empty rows in H1).
//   - Runs SeamStore(W=9, PMAX=p1max, HMAX=15, target_A=a1) with exact S1 parity, Q/I/R/N/U/P/pl bounds
//     and reports every survivor (if any, runs exact S1-backbone backtracking + checks S2 gap feasibility).
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <omp.h>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
constexpr int N_LEN = 100;
static const int BLK[7][2] = {{6,9},{15,26},{31,32},{35,64},{76,82},{85,89},{96,99}};
static u8 PC10[1024], BW10[1024];
static u16 REV10[1024];

static void init_lut() {
    for (int x = 0; x < 1024; x++) {
        PC10[x] = (u8)__builtin_popcount(x);
        BW10[x] = x ? (u8)(32 - __builtin_clz(x)) : 0;
        u16 r = 0; for (int b = 0; b < 10; b++) if ((x >> b) & 1) r |= 1u << (9 - b);
        REV10[x] = r;
    }
}

struct SubSpec {
    int mask; // bit k => block k in S1
    int a, e, o, qe, qo, pe, po, n_e, n_o, p1max, p2min;
    int ple, plo, u_e, u_o, pr_e, pr_o;
    int bme, bmo;
    bool is_q[N_LEN];
    int kind[N_LEN]; // -1: non-H/non-Q or not in S1, 0: pl, 1: Q, 2: U(tq,!tr), 3: P(!tq,tr), 4: NP(tq,tr)
};

static SubSpec build_spec(int mask) {
    SubSpec sp{}; sp.mask = mask;
    for (int i = 0; i < N_LEN; i++) sp.kind[i] = -1;
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') sp.is_q[i] = true;
    auto calc_pmin = [&](int m) {
        int a = 0, e = 0, o = 0, qe = 0, qo = 0, pe = 0, po = 0;
        for (int k = 0; k < 7; k++) if ((m >> k) & 1) {
            for (int i = BLK[k][0]; i <= BLK[k][1]; i++) {
                if (S100A[i] == 'H') {
                    a++; if (i & 1) o++; else e++;
                    if (i > 0 && S100A[i - 1] == 'P' && !sp.is_q[i - 1]) ((i & 1) ? po : pe)++;
                    if (i + 1 < N_LEN && S100A[i + 1] == 'P' && !sp.is_q[i + 1]) ((i & 1) ? po : pe)++;
                } else if (sp.is_q[i]) {
                    if (i & 1) qo++; else qe++;
                }
            }
        }
        int kk = a + qe + qo;
        int p = max((int)ceil(2.0 * sqrt((double)kk)), (int)ceil(2.0 * sqrt((double)a)));
        if (a == 2 && qe + qo == 0) p = max(p, 3);
        if (a == 3 && qe + qo == 1) p = max(p, 4);
        int be_min = max(2 * qo + pe, 2 * qe + po + 4 * (e - o));
        int bo_min = be_min - 4 * (e - o);
        p = max(p, (be_min + bo_min + 1) / 2);
        return p;
    };
    sp.p2min = calc_pmin(127 ^ mask);
    sp.p1max = 22 - sp.p2min;
    for (int k = 0; k < 7; k++) if ((mask >> k) & 1) {
        for (int i = BLK[k][0]; i <= BLK[k][1]; i++) {
            if (S100A[i] == 'H') {
                sp.a++; if (i & 1) sp.o++; else sp.e++;
                bool tq = (i > 0 && sp.is_q[i - 1]) || (i + 1 < N_LEN && sp.is_q[i + 1]);
                bool tr = (i > 0 && S100A[i - 1] == 'P' && !sp.is_q[i - 1]) ||
                          (i + 1 < N_LEN && S100A[i + 1] == 'P' && !sp.is_q[i + 1]);
                if (i > 0 && S100A[i - 1] == 'P' && !sp.is_q[i - 1]) ((i & 1) ? sp.po : sp.pe)++;
                if (i + 1 < N_LEN && S100A[i + 1] == 'P' && !sp.is_q[i + 1]) ((i & 1) ? sp.po : sp.pe)++;
                int kd = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
                sp.kind[i] = kd;
                if (kd == 0) ((i & 1) ? sp.plo : sp.ple)++;
                else ((i & 1) ? sp.bmo : sp.bme)++;
                if (tq) ((i & 1) ? sp.n_o : sp.n_e)++;
                if (kd == 4) ((i & 1) ? sp.u_o : sp.u_e)++;
                if (tr) ((i & 1) ? sp.pr_o : sp.pr_e)++;
            } else if (sp.is_q[i]) {
                sp.kind[i] = 1;
                if (i & 1) sp.qo++; else sp.qe++;
            }
        }
    }
    return sp;
}

// Fast row-native check of S1 necessary conditions on H1 (rows[0..H-1], W<=9, H<=15)
static bool check_S1_necessary(const u16 *raw, int W, int H, const SubSpec &sp, int &out_reason) {
    int L = H + 2;
    u16 Hb[18] = {}, E[18], O[18];
    int ep_cnt = 0;
    for (int r = 0; r < H; r++) {
        u16 v = (u16)(raw[r] << 2); Hb[r + 1] = v;
        ep_cnt += __builtin_popcount(v & ((r & 1) ? 0x5555u : 0xAAAAu));
    }
    // Check both parity assignments if sp.e == sp.o!
    for (int pass = 0; pass < (sp.e == sp.o ? 2 : 1); pass++) {
        u16 ep0;
        if (sp.e != sp.o) ep0 = (ep_cnt == sp.e) ? 0x5555u : 0xAAAAu;
        else ep0 = (pass == 0) ? 0x5555u : 0xAAAAu;
        for (int r = 0; r < L; r++) { E[r] = (r & 1) ? (u16)~ep0 : ep0; O[r] = (u16)~E[r]; }
        int cntE = 0;
        for (int r = 0; r < L; r++) cntE += __builtin_popcount(Hb[r] & E[r]);
        if (cntE != sp.e) { out_reason = 0; continue; }

        u16 X[18], Y[18], I[18], Bm[18], R[18];
        int ie = 0, io = 0, xa = 0, xb = 0, be_h = 0, bo_h = 0;
        for (int r = 0; r < L; r++) {
            u16 hr = Hb[r], u = r ? Hb[r - 1] : 0, d = (r + 1 < L) ? Hb[r + 1] : 0;
            u16 l = (u16)(hr << 1), ri = (u16)(hr >> 1);
            u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
            u16 d2 = lr | ud | (LR & UD), d3 = (lr & UD) | (ud & LR), d4 = lr & ud;
            X[r] = d2 & ~hr; Y[r] = d3; I[r] = d4 & hr; Bm[r] = hr & ~I[r]; R[r] = Bm[r] & d3;
            ie += __builtin_popcount(I[r] & E[r]); io += __builtin_popcount(I[r] & O[r]);
            xa += __builtin_popcount(X[r] & E[r]); xb += __builtin_popcount(X[r] & O[r]);
            // exact boundary half-edges leaving E/O cells of H1
            int b_deg = __builtin_popcount(hr & ~l) + __builtin_popcount(hr & ~ri) + __builtin_popcount(hr & ~u) + __builtin_popcount(hr & ~d);
            (void)b_deg;
            for (int c = 2; c < W + 2; c++) if ((hr >> c) & 1) {
                int f = !((l >> c) & 1) + !((ri >> c) & 1) + !((u >> c) & 1) + !((d >> c) & 1);
                if ((E[r] >> c) & 1) be_h += f; else bo_h += f;
            }
        }
        if (be_h < 2 * sp.qo + sp.pe || bo_h < 2 * sp.qe + sp.po) { out_reason = 1; continue; }
        if (xa < sp.qe || xb < sp.qo) { out_reason = 2; continue; }
        int sa = sp.ple - ie, sb = sp.plo - io;
        if (sa < 0 || sb < 0) { out_reason = 3; continue; }
        // deg_R >= 3 exterior cells cannot be in free_m (must be Q) when parity sa/sb saturated
        u16 tr2[18]; int be = 0, bo = 0;
        for (int r = 0; r < L; r++) {
            u16 u = r ? R[r - 1] : 0, d = (r + 1 < L) ? R[r + 1] : 0;
            u16 l = (u16)(R[r] << 1), ri = (u16)(R[r] >> 1);
            u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
            tr2[r] = lr | ud | (LR & UD);
            u16 tq = (((lr & UD) | (ud & LR)) | (lr & ud)) & ~Hb[r];
            be += __builtin_popcount(tq & O[r]); bo += __builtin_popcount(tq & E[r]);
        }
        int da = sa - be, db = sb - bo;
        if (da < 0 || db < 0) { out_reason = 4; continue; }
        u16 F[18]; int cfe = 0, cfo = 0;
        for (int r = 0; r < L; r++) F[r] = X[r] & ~Y[r];
        for (int r = 0; r < L; r++) {
            u16 u = r ? F[r - 1] : 0, d = (r + 1 < L) ? F[r + 1] : 0;
            u16 l = (u16)(F[r] << 1), ri = (u16)(F[r] >> 1);
            u16 cf = ((l & ri) | (u & d) | ((l | ri) & (u | d))) & Hb[r];
            cfe += __builtin_popcount(cf & E[r]); cfo += __builtin_popcount(cf & O[r]);
        }
        if (cfe > 2 * (xb - sp.qo) || cfo > 2 * (xa - sp.qe)) { out_reason = 5; continue; }
        // Nm, U, P, pl check!
        auto nb0 = [&](const u16 *a, u16 *dst) {
            for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : 0) | (r + 1 < L ? a[r + 1] : 0));
        };
        auto nbf = [&](const u16 *a, u16 *dst) {
            for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : 0xFFFFu) | (r + 1 < L ? a[r + 1] : 0xFFFFu));
        };
        u16 sat[18], Xn[18], nX[18], nXn[18], forced[18], free_m[18], nR[18], ord[18], plow[18], po[18], npo[18], Nm[18], U[18];
        for (int r = 0; r < L; r++) {
            sat[r] = (da == 0 ? O[r] : 0) | (db == 0 ? E[r] : 0);
            Xn[r] = X[r] & ~(sat[r] & tr2[r]);
            forced[r] = X[r] & ((xa == sp.qe ? E[r] : 0) | (xb == sp.qo ? O[r] : 0));
            free_m[r] = (u16)~(Hb[r] | forced[r]);
        }
        nb0(X, nX); nb0(Xn, nXn); nb0(R, nR); nbf(free_m, ord);
        int na = 0, nbc = 0, ue = 0, uo = 0;
        for (int r = 0; r < L; r++) {
            Nm[r] = (R[r] & nX[r]) | (Bm[r] & nXn[r]);
            na += __builtin_popcount(Nm[r] & E[r]); nbc += __builtin_popcount(Nm[r] & O[r]);
            plow[r] = free_m[r] & ~(sat[r] & nR[r]); po[r] = plow[r] & ord[r];
        }
        if (na < sp.n_e || nbc < sp.n_o) { out_reason = 6; continue; }
        nbf(po, npo);
        for (int r = 0; r < L; r++) {
            U[r] = Nm[r] & ~Y[r] & npo[r];
            ue += __builtin_popcount(U[r] & E[r]); uo += __builtin_popcount(U[r] & O[r]);
        }
        if (ue < sp.u_e || uo < sp.u_o) { out_reason = 7; continue; }
        u16 fF[18], nfF[18], fo[18], nfo[18], P[18], pl[18];
        for (int r = 0; r < L; r++) { fF[r] = forced[r] & F[r]; fo[r] = free_m[r] & ord[r]; }
        nb0(fF, nfF); nbf(fo, nfo);
        int pe_c = 0, po_c = 0; bool ok = true;
        for (int r = 0; r < L; r++) {
            u16 must = (Hb[r] & nfF[r]) | (Nm[r] & ((na == sp.n_e ? E[r] : 0) | (nbc == sp.n_o ? O[r] : 0)));
            P[r] = Bm[r] & ~must & nfo[r] & (Y[r] | npo[r]);
            pl[r] = I[r] | (Bm[r] & ~must & ((sa > 0 ? E[r] : 0) | (sb > 0 ? O[r] : 0)));
            if (Hb[r] & ~(pl[r] | Nm[r] | P[r])) { ok = false; break; }
            pe_c += __builtin_popcount(P[r] & E[r]); po_c += __builtin_popcount(P[r] & O[r]);
        }
        if (!ok) { out_reason = 8; continue; }
        if (pe_c < sp.pr_e || po_c < sp.pr_o) { out_reason = 9; continue; }
        // Exact boundary count: every Q in X has deg>=2; if |Q|=sp.qe+sp.qo, check if any H bead has no valid role -> already done above!
        // Also check total H-H contact capacity: in S1, exact boundary edges = 2*p1; if Q has deg_H>=2,
        // non-Q boundary edges = 2*p1 - (2*q1 + ...) -> wait: already verified via be_h, bo_h!
        return true;
    }
    return false;
}

static void solve_spec(const SubSpec &sp) {
    double t0 = omp_get_wtime();
    int W_MAX = 9, PMAX = sp.p1max, A = sp.a, MW = 1 << W_MAX, FW = MW - 1;
    // Note: min(W, H) <= 9 ALWAYS since W+H <= 19; max H <= PMAX - 4 (since 3*(PMAX-3) < 41 for PMAX<=16 and 3*16=48<53 for PMAX=19!)
    int H_MAX = PMAX - 4;
    // Simple exact row-DFS with seam-split (no need for giant tables since PMAX <= 19, |H| >= 41!)
    // Actually use compact U-DP with Q bound q_tot = qe + qo, I_max = ple + plo!
    vector<int> rv(MW), cy(MW);
    for (int x = 0; x < MW; x++) {
        rv[x] = (int)(REV10[x] >> (10 - W_MAX));
        cy[x] = PC10[x] + PC10[x & ~(x << 1)];
    }
    vector<u8> area_tab((W_MAX + 1) * (PMAX + 1), 0);
    for (int k = 0; k <= W_MAX; k++) for (int d = 0; d <= PMAX; d++) {
        int best = 0; for (int j = 0; j <= d; j++) best = max(best, j * min(W_MAX, k + d - j));
        area_tab[k * (PMAX + 1) + d] = (u8)best;
    }
    // Note: H1 sits inside a box W <= 9, H <= H_MAX with exact p(H1) <= PMAX, |H1| = A, NO two consecutive empty rows!
    // Generate halves up to seam, pair with exact (A1 + A2 = A, E1 + E2 in {sp.e, sp.o}), test check_S1_necessary!
    // Even simpler: direct DP for exact min I needed? No, check PMAX <= 19 total halves first via fast DFS!
    vector<u8> C(MW * MW); vector<u16> R(MW * MW), TN(MW * MW);
    for (int x = 0; x < MW; x++) for (int y = 0; y < MW; y++) {
        int l = (y << 1) & FW, r = y >> 1, rd = ~y & FW & ((l & r) | (x & (l | r)));
        int tn = (x & y & l & r) | (~y & FW & (l | r | x) & ~rd);
        C[x * MW + y] = (x == 0 && y == 0) ? 77 : (u8)(PC10[y & ~x] + PC10[y & ~(y << 1)]);
        R[x * MW + y] = (u16)rd; TN[x * MW + y] = (u16)tn;
    }
    // Build reachability V[n][d][s] and U[id][q] = min I
    unordered_map<int, int> sidx; vector<int> sX, sT;
    auto get_s = [&](int x, int t) -> int {
        int m = min(x * MW + t, rv[x] * MW + rv[t]);
        auto it = sidx.find(m); if (it != sidx.end()) return it->second;
        int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
    };
    get_s(0, 0);
    for (size_t i = 0; i < sX.size(); i++) { int sx = sX[i]; for (int y = (sx ? 0 : 1); y < MW; y++) get_s(y, TN[sx * MW + y]); }
    int S = (int)sX.size();
    vector<int> Z(MW * MW, -1);
    for (int x = 0; x < MW; x++) for (int y = (x ? 0 : 1); y < MW; y++) {
        int tn = TN[x * MW + y]; Z[x * MW + y] = sidx.at(min(y * MW + tn, rv[y] * MW + rv[tn]));
    }
    vector<u8> Dtab((W_MAX + 1) * (A + 1), 0);
    for (int k = 0; k <= W_MAX; k++) for (int n = 0; n <= A; n++) {
        int d = 0; while (d <= PMAX && area_tab[k * (PMAX + 1) + d] < n) d++;
        Dtab[k * (A + 1) + n] = (u8)d;
    }
    size_t SZ = (size_t)(A + 1) * (PMAX + 1) * S;
    vector<u8> V(SZ, 0);
    auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (PMAX + 1) + d) * S + s; };
    V[vi(A, PMAX, 0)] = 1;
    for (int n = A; n >= 1; n--) for (int d = 0; d <= PMAX; d++) for (int s = 0; s < S; s++) {
        if (!V[vi(n, d, s)]) continue;
        int x = sX[s];
        for (int y = (x ? 0 : 1); y < MW; y++) {
            int c = C[x * MW + y]; if (c > d) continue;
            int ny = PC10[y]; if (ny > n) continue;
            int n2 = n - ny, d2 = d - c;
            if (d2 < Dtab[ny * (A + 1) + n2]) continue;
            V[vi(n2, d2, Z[x * MW + y])] = 1;
        }
    }
    vector<int> idp(SZ, 0); int nid = 1;
    for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
    int qmax = sp.qe + sp.qo, imax = sp.ple + sp.plo;
    vector<array<u8, 10>> U(nid); for (int i = 0; i < nid; i++) U[i].fill(63);
    for (int d = 0; d <= PMAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
    for (int n = 1; n <= A; n++) for (int d = 0; d <= PMAX; d++) for (int s = 0; s < S; s++) {
        int my = idp[vi(n, d, s)]; if (!my) continue;
        int x = sX[s], tt = sT[s]; auto &dst = U[my];
        for (int y = (x ? 0 : 1); y < MW; y++) {
            int c = C[x * MW + y]; if (c > d) continue;
            int ny = PC10[y]; if (ny > n) continue;
            int ch = idp[vi(n - ny, d - c, Z[x * MW + y])]; if (!ch) continue;
            int ty = tt & y, dc = PC10[R[x * MW + y]] + PC10[ty & ~x], di = PC10[ty & x];
            auto &src = U[ch];
            for (int q = 0; q <= qmax; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
        }
    }
    // Check if even root state (A, PMAX, 0) is feasible!
    int root = idp[vi(A, PMAX, 0)];
    if (!root || U[root][qmax] > imax) {
        fprintf(stderr, "DISJOINT mask=%3d a=%2d Q=(%d,%d) p<=%2d: KILLED BY U-DP ROOT (U=%d > %d) dt=%.2fs\n",
                sp.mask, sp.a, sp.qe, sp.qo, PMAX, root ? U[root][qmax] : -1, imax, omp_get_wtime() - t0);
        return;
    }
    // Full DFS of all valid H1 boards in W<=9, H<=H_MAX, p<=PMAX with U-DP pruning!
    // (For PMAX <= 19, |H1| >= 41, the U-DP prunes sharply to tiny count!)
    atomic<u64> leaves{0}, surv{0};
    int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
    int max_eo = max(sp.e, sp.o);
    #pragma omp parallel for num_threads(5) schedule(dynamic)
    for (int y = 1; y < MW; y++) {
        if (y > rv[y]) continue;
        int p = cy[y], a = PC10[y];
        if (a > A || p > PMAX || a + area_tab[a * (PMAX + 1) + (PMAX - p)] < A) continue;
        int yq0 = R[0 * MW + y], qi0 = PC10[yq0 & e_mask], ri0 = PC10[yq0 & o_mask];
        int ch0 = idp[vi(A - a, PMAX - p, Z[0 * MW + y])];
        int r0a = max(0, sp.qe - qi0) + max(0, sp.qo - ri0);
        int r0b = max(0, sp.qo - qi0) + max(0, sp.qe - ri0);
        if (!ch0 || (U[ch0][r0a] > imax && U[ch0][r0b] > imax)) continue;
        u16 stk[18]; stk[0] = (u16)y;
        auto dfs = [&](auto &&self, int a, int e, int p, int q0, int q1, int i0, int i1, int x, int prev, int len, int col_or) -> void {
            if (a == A) {
                if (x == 0) return;
                if (!(col_or & 1)) return;
                int bw = BW10[col_or];
                if (len < bw || len > H_MAX || len + bw > PMAX) return;
                if (!((e == sp.e && a - e == sp.o) || (e == sp.o && a - e == sp.e))) return;
                leaves++;
                int rsn = -1;
                if (check_S1_necessary(stk, bw, len, sp, rsn)) surv++;
                return;
            }
            if (len >= H_MAX) return;
            for (int yy = (x ? 0 : 1); yy < MW; yy++) {
                int c = C[x * MW + yy], p2 = p + c, a2 = a + PC10[yy];
                if (a2 > A || p2 > PMAX || a2 + area_tab[PC10[yy] * (PMAX + 1) + (PMAX - p2)] < A) continue;
                int e2 = a - e + PC10[yy & e_mask];
                if (e2 > max_eo || a2 - e2 > max_eo) continue;
                int l = (x << 1) & FW, r = x >> 1, f = x & l & r & prev & yy;
                int g = (~x) & (l ^ r ^ prev) & (~(l & r & prev)) & yy, yq = R[x * MW + yy];
                int qi = q1 + PC10[yq & e_mask] + PC10[g & o_mask];
                int ri = q0 + PC10[yq & o_mask] + PC10[g & e_mask];
                int ii = i1 + PC10[f & o_mask], ji = i0 + PC10[f & e_mask];
                int ch = idp[vi(A - a2, PMAX - p2, Z[x * MW + yy])]; if (!ch) continue;
                int rq0 = max(0, sp.qe - qi) + max(0, sp.qo - ri);
                int rq1 = max(0, sp.qo - qi) + max(0, sp.qe - ri);
                if (!((ii <= sp.ple && ji <= sp.plo && U[ch][rq0] + ii + ji <= imax) ||
                      (ii <= sp.plo && ji <= sp.ple && U[ch][rq1] + ii + ji <= imax))) continue;
                stk[len] = (u16)yy;
                self(self, a2, e2, p2, qi, ri, ii, ji, yy, x, len + 1, col_or | yy);
            }
        };
        dfs(dfs, a, PC10[y & e_mask], p, qi0, ri0, 0, 0, y, 0, 1, y);
    }
    fprintf(stderr, "DISJOINT mask=%3d a=%2d Q=(%d,%d) p<=%2d (p2>=%d): leaves=%llu surv=%llu dt=%.2fs\n",
            sp.mask, sp.a, sp.qe, sp.qo, PMAX, sp.p2min,
            (unsigned long long)leaves.load(), (unsigned long long)surv.load(), omp_get_wtime() - t0);
    fflush(stderr);
}

int main() {
    init_lut();
    // Enumerate ALL 63 non-trivial bipartitions of {0..6}, run the 25 surviving ones!
    int n_surv = 0;
    for (int m = 1; m < 128; m++) {
        if (!(m & 1) || m == 127) continue;
        SubSpec s1 = build_spec(m), s2 = build_spec(127 ^ m);
        // s1.p2min == p_min(S2), s2.p2min == p_min(S1).
        if (s2.p2min + s1.p2min > 22) continue;
        n_surv++;
        solve_spec(s1.a >= s2.a ? s1 : s2);
    }
    fprintf(stderr, "Checked all %d/63 surviving 2-component disconnected H U Q bipartitions.\n", n_surv);
    return 0;
}
```

### `s100a_empty_cols.cpp` (`sha256: dfb56e625dc550428099643cbc17feee492bea5bdf648a88b7cfdd3b2951a960`)

```cpp
// U-DP-pruned exact verifier for S100a p(H) <= 22 in:
//   (B) Tall boxes H >= 15, W<=H, W+H<=22, W*H>=55 (n_empty >= 0, connected K=H U Q ==> s_r >= 1):
//         7x15, 6x16, 6x15, 5x17, 5x16, 5x15, 4x18, 4x17, 4x16, 4x15, 3x19
//   (A) Wide boxes W=10..11 with n_empty >= 1, s_r >= 1 (connected K=H U Q):
//         11x11, 10x12, 10x11, 10x10
// Reuses exact test_H_avx256 (H<=14) and test_H_b256 (H>=15) with WALK48 positive control.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <immintrin.h>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
static const char *WALK48 =
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU";

constexpr int N_LEN = 100;
constexpr int N_H = 55;
constexpr int P_MAX = 22;

static int G_KIND[N_LEN];
static bool G_EXACT[N_LEN], G_NO_STAY[N_LEN], G_FWD_NS[N_LEN], G_BWD_NS[N_LEN];
static vector<int> G_MARKED, G_NE, G_NO, G_QE, G_QO, G_RE, G_RO;
static u8 PC11[2048], RUN11[2048];
static u16 REV11[2048];

static void init_globals() {
    bool is_q[N_LEN] = {};
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') is_q[i] = true;
    int ns[] = {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95};
    for (int x : ns) G_NO_STAY[x] = true;
    for (int i = 0; i < N_LEN; i++) {
        if (S100A[i] == 'P') G_KIND[i] = is_q[i] ? 1 : -1;
        else {
            bool tq = (i > 0 && is_q[i - 1]) || (i + 1 < N_LEN && is_q[i + 1]);
            bool tr = (i > 0 && S100A[i - 1] == 'P' && !is_q[i - 1]) ||
                      (i + 1 < N_LEN && S100A[i + 1] == 'P' && !is_q[i + 1]);
            G_KIND[i] = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
        }
        G_EXACT[i] = (i >= 6) && (G_KIND[i] >= 0 || G_NO_STAY[i]);
        if (i >= 6 && G_KIND[i] >= 0) {
            G_MARKED.push_back(i);
            if (G_KIND[i] == 2 || G_KIND[i] == 4) ((i & 1) == 0 ? G_NE : G_NO).push_back(i);
            if (G_KIND[i] == 1) ((i & 1) == 0 ? G_QE : G_QO).push_back(i);
            if (G_KIND[i] == 3 || G_KIND[i] == 4) ((i & 1) == 0 ? G_RE : G_RO).push_back(i);
        }
    }
    for (int i = 0; i < N_LEN; i++) {
        G_FWD_NS[i] = i >= 7 && G_EXACT[i] && G_EXACT[i - 1];
        G_BWD_NS[i] = i <= N_LEN - 2 && G_EXACT[i] && G_EXACT[i + 1];
    }
    for (int x = 0; x < 2048; x++) {
        PC11[x] = (u8)__builtin_popcount(x);
        RUN11[x] = (u8)__builtin_popcount(x & ~(x << 1));
        u16 r = 0; for (int b = 0; b < 11; b++) if ((x >> b) & 1) r |= 1u << (10 - b);
        REV11[x] = r;
    }
}

static inline int verify_walk(const char *moves) {
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = moves[i];
        if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else if (m == 'R') x++; else return -1;
        px[i + 1] = x; py[i + 1] = y;
    }
    for (int i = 0; i < N_LEN; i++)
        for (int j = i + 1; j < N_LEN; j++)
            if (px[i] == px[j] && py[i] == py[j]) return -1;
    int c = 0;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H')
        for (int j = i + 2; j < N_LEN; j++) if (S100A[j] == 'H')
            if (abs(px[i] - px[j]) + abs(py[i] - py[j]) == 1) c++;
    return c;
}

struct TierStats {
    u64 pairs = 0, packed = 0, box = 0, tier01 = 0, filt = 0;
    atomic<bool> found{false};
    string witness;
};

#include "test_h_avx.hpp"

struct B256 {
    u64 w[4];
    inline B256() { w[0] = w[1] = w[2] = w[3] = 0; }
    inline B256(u64 a, u64 b, u64 c, u64 d) { w[0] = a; w[1] = b; w[2] = c; w[3] = d; }
    inline bool any() const { return (w[0] | w[1] | w[2] | w[3]) != 0; }
    inline int pc() const { return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) + __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]); }
    inline void set_bit(int b) { w[b >> 6] |= 1ULL << (b & 63); }
    inline int ctz() const {
        if (w[0]) return __builtin_ctzll(w[0]);
        if (w[1]) return 64 + __builtin_ctzll(w[1]);
        if (w[2]) return 128 + __builtin_ctzll(w[2]);
        return 192 + __builtin_ctzll(w[3]);
    }
    inline B256 pop_lsb_bit() {
        B256 r;
        if (w[0]) { r.w[0] = w[0] & -w[0]; w[0] ^= r.w[0]; return r; }
        if (w[1]) { r.w[1] = w[1] & -w[1]; w[1] ^= r.w[1]; return r; }
        if (w[2]) { r.w[2] = w[2] & -w[2]; w[2] ^= r.w[2]; return r; }
        r.w[3] = w[3] & -w[3]; w[3] ^= r.w[3]; return r;
    }
    inline bool single() const { return pc() == 1; }
    inline bool operator==(const B256 &o) const { return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2] && w[3] == o.w[3]; }
    inline bool operator!=(const B256 &o) const { return !(*this == o); }
    inline B256 operator&(const B256 &o) const { return {w[0] & o.w[0], w[1] & o.w[1], w[2] & o.w[2], w[3] & o.w[3]}; }
    inline B256 operator|(const B256 &o) const { return {w[0] | o.w[0], w[1] | o.w[1], w[2] | o.w[2], w[3] | o.w[3]}; }
    inline B256 operator^(const B256 &o) const { return {w[0] ^ o.w[0], w[1] ^ o.w[1], w[2] ^ o.w[2], w[3] ^ o.w[3]}; }
    inline B256 andnot(const B256 &o) const { return {w[0] & ~o.w[0], w[1] & ~o.w[1], w[2] & ~o.w[2], w[3] & ~o.w[3]}; }
    inline B256 &operator&=(const B256 &o) { w[0] &= o.w[0]; w[1] &= o.w[1]; w[2] &= o.w[2]; w[3] &= o.w[3]; return *this; }
    inline B256 &operator|=(const B256 &o) { w[0] |= o.w[0]; w[1] |= o.w[1]; w[2] |= o.w[2]; w[3] |= o.w[3]; return *this; }
};

struct GridGeom {
    int W, H, PAD, S, HT, BITS;
    B256 all, no_l, no_r, ep_base, op_base, bx, ex;
    void init(int W_, int H_, int PAD_ = 1) {
        W = W_; H = H_; PAD = PAD_; S = W + 2 * PAD; HT = H + 2 * PAD; BITS = S * HT;
        assert(BITS <= 256 && S <= 16);
        all = no_l = no_r = ep_base = bx = B256();
        for (int r = 0; r < HT; r++) for (int c = 0; c < S; c++) {
            int b = r * S + c; all.set_bit(b);
            if (c > 0) no_l.set_bit(b);
            if (c < S - 1) no_r.set_bit(b);
            if (((r + c) & 1) == 0) ep_base.set_bit(b);
            if (r >= PAD && r < PAD + H && c >= PAD && c < PAD + W) bx.set_bit(b);
        }
        op_base = all ^ ep_base; ex = all.andnot(bx);
    }
    inline B256 left(const B256 &x0) const { B256 x = x0 & no_l; return {(x.w[0]>>1)|(x.w[1]<<63),(x.w[1]>>1)|(x.w[2]<<63),(x.w[2]>>1)|(x.w[3]<<63),x.w[3]>>1}; }
    inline B256 right(const B256 &x0) const { B256 x = x0 & no_r; return {x.w[0]<<1,(x.w[1]<<1)|(x.w[0]>>63),(x.w[2]<<1)|(x.w[1]>>63),(x.w[3]<<1)|(x.w[2]>>63)}; }
    inline B256 up(const B256 &x) const { int ls = 64 - S; return {(x.w[0]>>S)|(x.w[1]<<ls),(x.w[1]>>S)|(x.w[2]<<ls),(x.w[2]>>S)|(x.w[3]<<ls),x.w[3]>>S}; }
    inline B256 down(const B256 &x) const { int rs = 64 - S; return {(x.w[0]<<S)&all.w[0],((x.w[1]<<S)|(x.w[0]>>rs))&all.w[1],((x.w[2]<<S)|(x.w[1]>>rs))&all.w[2],((x.w[3]<<S)|(x.w[2]>>rs))&all.w[3]}; }
    inline B256 nb(const B256 &x) const { return left(x) | right(x) | up(x) | down(x); }
    inline B256 nb_f(const B256 &x) const { return nb(x) | (x & ex); }
    inline void deg(const B256 &x, B256 &d2, B256 &d3, B256 &d4) const {
        B256 l = left(x), r = right(x), u = up(x), d = down(x), lr = l & r, ud = u & d, LR = l | r, UD = u | d;
        d2 = lr | ud | (LR & UD); d3 = (lr & UD) | (ud & LR); d4 = lr & ud;
    }
    inline B256 two(const B256 &x) const { B256 l = left(x), r = right(x), u = up(x), d = down(x); return (l & r) | (u & d) | ((l | r) & (u | d)); }
};

static bool verify_full_ordinary_P_b256(const int *placed_1, const GridGeom &g1, int W, int H, string &out_moves) {
    const int P6 = 6, S6 = W + 2 * P6, H6 = H + 2 * P6; assert(S6 * H6 <= 1024);
    u8 occ[1024] = {}; int full[N_LEN]; for (int i = 0; i < N_LEN; i++) full[i] = -1;
    for (int i : G_MARKED) { int p = (placed_1[i] / g1.S - g1.PAD + P6) * S6 + (placed_1[i] % g1.S - g1.PAD + P6); full[i] = p; occ[p] = 1; }
    int gaps[6][3] = {{32, 35, 2}, {82, 85, 2}, {26, 31, 4}, {9, 15, 5}, {89, 96, 6}, {64, 76, 11}};
    int dirs[4] = {-1, 1, -S6, S6};
    auto dfs_pre = [&](auto &&self, int idx_p, int pos_c) -> bool {
        if (idx_p < 0) return true;
        for (int d : dirs) { int nxt = pos_c + d; if (!occ[nxt]) { occ[nxt] = 1; full[idx_p] = nxt; if (self(self, idx_p - 1, nxt)) return true; occ[nxt] = 0; } }
        return false;
    };
    function<bool(int)> fill_g;
    auto dfs_gap = [&](auto &&self, int gi, int pos_c, int rem, int tgt) -> bool {
        if (abs(pos_c / S6 - tgt / S6) + abs(pos_c % S6 - tgt % S6) > rem + 1) return false;
        if (rem == 0) return fill_g(gi + 1);
        for (int d : dirs) { int nxt = pos_c + d; if (!occ[nxt]) { occ[nxt] = 1; full[gaps[gi][0] + (gaps[gi][2] - rem + 1)] = nxt; if (self(self, gi, nxt, rem - 1, tgt)) return true; occ[nxt] = 0; } }
        return false;
    };
    fill_g = [&](int gi) -> bool { return gi == 6 ? dfs_pre(dfs_pre, 5, full[6]) : dfs_gap(dfs_gap, gi, full[gaps[gi][0]], gaps[gi][2], full[gaps[gi][1]]); };
    if (!fill_g(0)) return false;
    out_moves.resize(N_LEN - 1);
    for (int i = 0; i < N_LEN - 1; i++) {
        int r1 = full[i] / S6, c1 = full[i] % S6, r2 = full[i + 1] / S6, c2 = full[i + 1] % S6;
        out_moves[i] = (c2 == c1 + 1) ? 'R' : (c2 == c1 - 1) ? 'L' : (r2 == r1 + 1) ? 'U' : 'D';
    }
    return true;
}

static void test_H_b256(const u16 *rows, int W, int H, TierStats &stats, int min_c = 49) {
    GridGeom g; g.init(W, H, 1); B256 Hb;
    for (int r = 0; r < H; r++) for (int c = 0; c < W; c++) if ((rows[r] >> c) & 1) Hb.set_bit((r + 1) * g.S + (c + 1));
    assert(Hb.pc() == N_H);
    B256 E = (Hb & g.ep_base).pc() == 28 ? g.ep_base : g.op_base, O = g.all ^ E;
    B256 X, Y, I4; g.deg(Hb, X, Y, I4); X = X.andnot(Hb);
    B256 I = I4 & Hb, Bm = Hb.andnot(I), R = Bm & Y;
    B256 tr2, tr, qd; g.deg(R, tr2, tr, qd); tr = tr.andnot(Hb); qd = qd.andnot(Hb);
    int sa = 13 - (I & E).pc(), sb = 14 - (I & O).pc();
    int da = sa - (tr & O).pc() - (qd & O).pc(), db = sb - (tr & E).pc() - (qd & E).pc();
    if (da < 0 || db < 0) return;
    int xa = (X & E).pc(), xb = (X & O).pc(); if (xa < 4 || xb < 5) return;
    B256 F = X.andnot(Y), conf = g.two(F) & Hb;
    if ((conf & E).pc() > 2 * (xb - 5) || (conf & O).pc() > 2 * (xa - 4)) return;
    B256 sat = (da == 0 ? O : B256()) | (db == 0 ? E : B256());
    B256 Nm = (R & g.nb(X)) | (Bm & g.nb(X.andnot(sat & tr2)));
    int na = (Nm & E).pc(), nbc = (Nm & O).pc(); if (na < 10 || nbc < 8) return;
    B256 forced = (X & (xa == 4 ? E : B256())) | (X & (xb == 5 ? O : B256()));
    B256 free_m = g.all.andnot(Hb | forced), plow = free_m.andnot(sat & g.nb(R)), ord = g.nb_f(free_m);
    B256 U = Nm.andnot(Y) & g.nb_f(plow & ord); if ((U & E).pc() < 2 || !(U & O).any()) return;
    B256 must = (Hb & g.nb(forced & F)) | (Nm & (na == 10 ? E : B256())) | (Nm & (nbc == 8 ? O : B256()));
    B256 P = Bm.andnot(must) & g.nb_f(free_m & ord) & (Y | g.nb_f(plow & ord));
    B256 pl = I | (Bm.andnot(must) & ((sa > 0 ? E : B256()) | (sb > 0 ? O : B256())));
    if (Hb.andnot(pl | Nm | P).any()) return;
    B256 mid = pl & E & g.nb(P) & g.nb(Nm) & g.two(P | Nm); if (mid.pc() < 2 || (mid & I).pc() < 2 - sa) return;
    B256 E0 = P & g.nb(mid); if (E0.pc() < 2) return;
    B256 D = Nm & g.nb(Nm), Lr = Nm & g.nb(pl), Qm = X & g.nb(Lr);
    if ((Qm & E).pc() < 4 || (Qm & O).pc() < 4) return;
    auto pair_f = [&](const B256 &a, const B256 &b) { return g.nb(a) & g.nb(b) & g.two(a | b); };
    auto step_f = [&](B256 cur, int steps) { for (int s = 0; s < steps; s++) cur = g.nb_f(cur) & free_m; return g.nb_f(cur); };
    auto step_p = [&](B256 cur, int steps) { for (int s = 0; s < steps; s++) cur = g.nb(cur) & pl; return g.nb(cur); };
    B256 H87 = X & pair_f(Nm & g.nb(mid), U), H19 = X & pair_f(Nm & g.nb(mid), Lr), LP = P & g.nb(pl);
    B256 H86 = U & g.nb(H87), H83 = LP & g.nb_f(free_m & g.nb_f(plow & g.nb(H86)));
    B256 H98 = X & O & pair_f(U, Lr), H97 = U & g.nb(H98), H90 = E0 & step_f(H97, 6);
    B256 H89 = g.nb(H90) & mid, H88 = g.nb(H89) & Nm;
    H87 &= g.nb(H88); H86 &= g.nb(H87); H83 &= g.nb_f(free_m & g.nb_f(plow & g.nb(H86)));
    B256 NP = Nm & g.nb(P), H8 = X & O & pair_f(U, NP), H9 = Nm & g.nb(H8);
    B256 H16 = g.nb(mid & g.nb(Nm & g.nb(H19))) & E0, H10 = P & g.nb(H9) & step_f(H16, 5);
    B256 AP = X & pair_f(NP, Lr), H38 = AP & O, H37 = NP & g.nb(H38), H36 = P & g.nb(H37);
    B256 PP = P & g.nb(P), H33 = PP & step_f(H36, 2), H32 = PP & g.nb(H33);
    B256 H25 = AP & E, H26 = NP & g.nb(H25), H27 = P & g.nb(H26) & step_f(H32, 4);
    B256 DL = X & pair_f(D, Lr), DT = D & g.nb(DL), DZ = DT & g.nb(DT);
    B256 H55 = DL & E & g.nb(DZ), H58 = DL & O & g.nb(DZ), H44 = X & O & g.two(Lr);
    H97 &= step_f(H90, 6); H98 &= g.nb(H97); H90 &= step_f(H97, 6);
    H86 &= g.nb_f(plow & g.nb_f(free_m & g.nb(H83))); H87 &= g.nb(H86); H88 &= g.nb(H87);
    H89 &= pair_f(H88, H90); H90 &= g.nb(H89); H88 &= g.nb(H89);
    H8 &= g.nb(H9 & g.nb(H10)); H9 &= g.nb(H10) & g.nb(H8); B256 H7 = U & g.nb(H8);
    H16 &= step_f(H10, 5); B256 H17 = mid & pair_f(H16, Nm & g.nb(H19));
    H16 &= g.nb(H17); B256 H18 = Nm & g.nb(H17) & g.nb(H19); H19 &= g.nb(H18);
    H32 &= step_f(H27, 4); H33 &= g.nb(H32); H36 &= step_f(H33, 2); H37 &= g.nb(H36); H38 &= g.nb(H37);
    H26 &= g.nb(H27); H25 &= g.nb(H26);
    B256 H20 = Lr & g.nb(H19), H24 = Lr & g.nb(H25), H39 = Lr & g.nb(H38), H43 = Lr & g.nb(H44);
    B256 H54 = Lr & g.nb(H55), H56 = DZ & g.nb(H55), H57 = DZ & g.nb(H58), H59 = Lr & g.nb(H58), H99 = Lr & g.nb(H98);
    if (!H87.any() || !H19.any() || !H83.any() || !H10.any() || !H27.any() || !DZ.any() ||
        !H17.any() || !H89.any() || !H38.any() || !H25.any() || !H7.any() || !H98.any()) return;
    H20 &= step_p(H24, 3); H39 &= step_p(H43, 3);
    if (!H20.any() || !H39.any()) return;
    stats.tier01++;
    B256 dom[N_LEN], uarr[5] = {pl, X, Nm, P, U};
    for (int i = 6; i < N_LEN; i++) {
        int kd = G_KIND[i]; B256 par = ((i & 1) == 0) ? E : O;
        dom[i] = (kd < 0) ? (G_NO_STAY[i] ? ((free_m | g.ex) & par) : ((free_m & par) | g.ex)) : (uarr[kd] & par);
    }
    dom[6] &= H7; dom[7] &= H8; dom[8] &= H9; dom[9] &= H10;
    dom[15] &= H16; dom[16] &= H17; dom[17] &= H18; dom[18] &= H19; dom[19] &= H20;
    dom[23] &= H24; dom[24] &= H25; dom[25] &= H26; dom[26] &= H27;
    dom[31] &= H32; dom[32] &= H33; dom[35] &= H36; dom[36] &= H37; dom[37] &= H38; dom[38] &= H39;
    dom[42] &= H43; dom[43] &= H44;
    dom[53] &= H54; dom[54] &= H55; dom[55] &= H56; dom[56] &= H57; dom[57] &= H58; dom[58] &= H59;
    dom[82] &= H83; dom[85] &= H86; dom[86] &= H87; dom[87] &= H88; dom[88] &= H89; dom[89] &= H90;
    dom[96] &= H97; dom[97] &= H98; dom[98] &= H99; dom[99] &= (sb > 0 ? O : I);
    const int Q_IDS[9] = {7, 18, 24, 37, 43, 54, 57, 86, 97};
    const int GAPS[6][3] = {{9, 15, 5}, {26, 31, 4}, {32, 35, 2}, {64, 76, 11}, {82, 85, 2}, {89, 96, 6}};
    auto prop = [&](B256 *dc) -> bool {
        for (int ps = 0; ps < 6; ps++) {
            bool ch = false; B256 a = dc[6], b = dc[6], c = dc[6], e = dc[6];
            for (int i = 7; i < N_LEN; i++) {
                B256 y = dc[i], l = g.left(a|c|e)&y, r = g.right(b|c|e)&y, u = g.up(a|b|c)&y, d = g.down(a|b|e)&y, ht;
                if (!G_FWD_NS[i]) { ht = l|r|u|d|((a|b|c|e)&g.ex&y); B256 w = ht&g.ex; a=l|w; b=r|w; c=u|w; e=d|w; }
                else { ht = l|r|u|d; a=l; b=r; c=u; e=d; }
                if (G_KIND[i] >= 0 && !ht.any()) return false;
                if (ht != y) { dc[i] = ht; ch = true; }
            }
            a = b = c = e = dc[N_LEN - 1];
            for (int i = N_LEN - 2; i >= 6; i--) {
                B256 y = dc[i], l = g.left(a|c|e)&y, r = g.right(b|c|e)&y, u = g.up(a|b|c)&y, d = g.down(a|b|e)&y, ht;
                if (!G_BWD_NS[i]) { ht = l|r|u|d|((a|b|c|e)&g.ex&y); B256 w = ht&g.ex; a=l|w; b=r|w; c=u|w; e=d|w; }
                else { ht = l|r|u|d; a=l; b=r; c=u; e=d; }
                if (G_KIND[i] >= 0 && !ht.any()) return false;
                if (ht != y) { dc[i] = ht; ch = true; }
            }
            B256 q_fix;
            for (int qi : Q_IDS) { B256 dm = dc[qi]; if (dm.single()) { if ((dm & q_fix).any()) return false; q_fix |= dm; } }
            if (q_fix.any()) {
                if ((g.two(q_fix & F) & Hb).any()) return false;
                for (int i = 6; i < N_LEN; i++) if ((G_KIND[i] < 0 || (G_KIND[i] == 1 && !dc[i].single())) && (dc[i] & q_fix).any()) {
                    B256 nw = dc[i].andnot(q_fix); if (!nw.any()) return false; dc[i] = nw; ch = true;
                }
            }
            B256 used, multi, fixed;
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                B256 dm = dc[i]; if (dm.single()) { if ((dm & fixed).any()) return false; fixed |= dm; }
                multi |= dm & used; used |= dm;
            }
            if (Hb.andnot(used).any()) return false;
            B256 only = Hb.andnot(multi);
            for (int i : G_MARKED) {
                if (G_KIND[i] == 1) continue;
                B256 dm = dc[i], sa_ = dm & only;
                if (sa_.any()) { if (!sa_.single()) return false; if (dm != sa_) { dc[i] = sa_; ch = true; } }
                else if (!dm.single() && (dm & fixed).any()) { B256 nw = dm.andnot(fixed); if (!nw.any()) return false; dc[i] = nw; ch = true; }
            }
            if (!ch) break;
        }
        return true;
    };
    if (!prop(dom)) return;
    stats.filt++;
    auto dfs = [&](auto &&self, B256 *dc, bool do_prop) -> bool {
        if (do_prop && !prop(dc)) return false;
        int placed[N_LEN], best_i = -1, best_sz = 999;
        for (int i : G_MARKED) { int sz = dc[i].pc(); if (sz == 1) placed[i] = dc[i].ctz(); else { placed[i] = -1; if (sz < best_sz) { best_sz = sz; best_i = i; } } }
        for (int k = 0; k < 6; k++) {
            int a = GAPS[k][0], b = GAPS[k][1], gl = GAPS[k][2];
            if (placed[a] >= 0 && placed[b] >= 0) {
                int dist = abs(placed[a]/g.S - placed[b]/g.S) + abs(placed[a]%g.S - placed[b]%g.S);
                if (dist > gl + 1 || ((dist ^ (gl + 1)) & 1)) return false;
            }
        }
        if (best_i < 0) {
            string mv;
            if (verify_full_ordinary_P_b256(placed, g, W, H, mv)) {
                int cc = verify_walk(mv.c_str());
                if (cc >= min_c) { stats.found = true; stats.witness = mv; fprintf(stderr, "FOUND C=%d: %s\n", cc, mv.c_str()); fflush(stderr); return true; }
            }
            return false;
        }
        B256 m = dc[best_i];
        while (m.any()) { B256 bt = m.pop_lsb_bit(), nd[N_LEN]; memcpy(nd, dc, sizeof(nd)); nd[best_i] = bt; if (self(self, nd, true)) return true; }
        return false;
    };
    dfs(dfs, dom, false);
}


static inline u16 rev_w(u16 m, int W) {
    return (u16)(REV11[m] >> (11 - W));
}

static void run_udp_WH_em(int W, int H, u16 em, bool req_empty, u64 &out_boards, u64 &out_t01, u64 &out_filt, bool &out_found) {
    double t0 = omp_get_wtime();
    int max_er = P_MAX - (W + H);
    int e_c = __builtin_popcount(em);
    assert(e_c >= 1 && max_er >= 0 && max_er <= 2 && W >= 6 && W <= 11 && H >= 10 && H <= 16);
    int MW = 1 << W, FW = MW - 1, occ_mask = FW ^ em;
    int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
    bool sym_em = (em == rev_w(em, W));
    vector<u16> good_rows, all_rows_dp, rv(MW);
    all_rows_dp.push_back(0);
    for (int x = 0; x < MW; x++) {
        rv[x] = rev_w((u16)x, W);
        if (x > 0 && (x & em) == 0) {
            int ov = (x >> 1) & (x << 1) & em;
            int er_net_row = (RUN11[x] - 1) - __builtin_popcount(ov);
            if (er_net_row <= max_er) {
                good_rows.push_back((u16)x);
                all_rows_dp.push_back((u16)x);
            }
        }
    }
    auto row_R = [&](int x, int y) { int l = (y << 1) & FW, r = y >> 1; return (u16)(~y & FW & ((l & r) | (x & (l | r)))); };
    auto row_TN = [&](int x, int y) { int l = (y << 1) & FW, r = y >> 1; int rd = ~y & FW & ((l & r) | (x & (l | r))); return (u16)((x & y & l & r) | (~y & FW & (l | r | x) & ~rd)); };
    auto row_C = [&](int x, int y) { return (x == 0 && y == 0) ? 77 : (PC11[y & ~x] + PC11[y & ~(y << 1)]); };
    auto canon_s = [&](int x, int t) -> int {
        int a = x * MW + t;
        if (!sym_em) return a;
        int b = rv[x] * MW + rv[t];
        return min(a, b);
    };

    // Build compact U-DP over {0} U good_rows (only valid rows with y & em == 0 and er_net_row <= max_er).
    // When em is asymmetric, canon_s disables horizontal mirroring so y & em == 0 is preserved.
    unordered_map<int, int> sidx; vector<int> sX, sT;
    auto get_s = [&](int x, int t) -> int {
        int m = canon_s(x, t);
        auto it = sidx.find(m); if (it != sidx.end()) return it->second;
        int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
    };
    get_s(0, 0);
    for (size_t i = 0; i < sX.size(); i++) {
        int sx = sX[i];
        for (u16 y : all_rows_dp) { if (sx == 0 && y == 0) continue; get_s(y, row_TN(sx, y)); }
    }
    int S = (int)sX.size(), nA = (int)all_rows_dp.size();
    vector<int> Zg((size_t)S * nA, -1); vector<u8> Cg((size_t)S * nA, 77), NYg(nA); vector<u16> Rg((size_t)S * nA, 0);
    for (int gi = 0; gi < nA; gi++) NYg[gi] = PC11[all_rows_dp[gi]];
    for (int s = 0; s < S; s++) {
        int sx = sX[s];
        for (int gi = 0; gi < nA; gi++) {
            int y = all_rows_dp[gi]; if (sx == 0 && y == 0) continue;
            int tn = row_TN(sx, y);
            Zg[(size_t)s * nA + gi] = sidx.at(canon_s(y, tn));
            Cg[(size_t)s * nA + gi] = (u8)row_C(sx, y);
            Rg[(size_t)s * nA + gi] = row_R(sx, y);
        }
    }
    size_t SZ = (size_t)(N_H + 1) * (P_MAX + 1) * S;
    vector<u8> V(SZ, 0);
    auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (P_MAX + 1) + d) * S + s; };
    V[vi(N_H, P_MAX, 0)] = 1;
    for (int n = N_H; n >= 1; n--) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
        if (!V[vi(n, d, s)]) continue;
        int sx = sX[s];
        for (int gi = 0; gi < nA; gi++) {
            if (sx == 0 && gi == 0) continue;
            int c = Cg[(size_t)s * nA + gi]; if (c > d) continue;
            int ny = NYg[gi]; if (ny > n) continue;
            V[vi(n - ny, d - c, Zg[(size_t)s * nA + gi])] = 1;
        }
    }
    vector<int> idp(SZ, 0); int nid = 1;
    for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
    vector<array<u8, 10>> U(nid); for (int i = 0; i < nid; i++) U[i].fill(63);
    for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
    for (int n = 1; n <= N_H; n++) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
        int my = idp[vi(n, d, s)]; if (!my) continue;
        int sx = sX[s], tt = sT[s]; auto &dst = U[my];
        for (int gi = 0; gi < nA; gi++) {
            if (sx == 0 && gi == 0) continue;
            int c = Cg[(size_t)s * nA + gi]; if (c > d) continue;
            int ny = NYg[gi]; if (ny > n) continue;
            int ch = idp[vi(n - ny, d - c, Zg[(size_t)s * nA + gi])]; if (!ch) continue;
            int y = all_rows_dp[gi], ty = tt & y;
            int dc = PC11[Rg[(size_t)s * nA + gi]] + PC11[ty & ~sx], di = PC11[ty & sx];
            auto &src = U[ch];
            for (int q = 0; q <= 9; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
        }
    }
    int root = idp[vi(N_H, P_MAX, 0)];
    if (!root || U[root][9] > 27) {
        fprintf(stderr, "  %dx%d em=0x%03x [%s] good=%zu S=%d: KILLED BY U-DP ROOT (U=%d>27) dt=%.2fs\n",
                W, H, em, req_empty ? "er>=1" : "er>=0", good_rows.size(), S, root ? U[root][9] : -1, omp_get_wtime() - t0);
        return;
    }
    int occ_w = W - e_c;
    atomic<u64> boards{0}, t01{0}, filt{0};
    atomic<bool> found{false};
    #pragma omp parallel for num_threads(5) schedule(dynamic)
    for (size_t gi0 = 0; gi0 < good_rows.size(); gi0++) {
        u16 y0 = good_rows[gi0];
        int a0 = PC11[y0], er_tot0 = RUN11[y0] - 1, p0 = RUN11[y0] + a0;
        u16 ov0 = (u16)((y0 >> 1) & (y0 << 1) & em);
        if (er_tot0 - PC11[ov0] > max_er) continue;
        if (p0 + (H - 1) + PC11[occ_mask & ~y0] > P_MAX) continue;
        if (a0 > N_H || a0 + (H - 1) * occ_w < N_H) continue;
        u16 yq0 = row_R(0, y0);
        int qi0 = PC11[yq0 & e_mask], ri0 = PC11[yq0 & o_mask];
        int ch0 = idp[vi(N_H - a0, P_MAX - p0, sidx.at(canon_s(y0, row_TN(0, y0))))];
        int r0a = max(0, 4 - qi0) + max(0, 5 - ri0), r0b = max(0, 5 - qi0) + max(0, 4 - ri0);
        if (!ch0 || (U[ch0][r0a] > 27 && U[ch0][r0b] > 27)) continue;
        u16 stk[20]; stk[0] = y0; TierStats ls;
        auto dfs = [&](auto &&self, int r, u16 prev_ne, u16 prev2, bool prev_empty, int a, int e, int p,
                       int q0, int q1, int i0, int i1, int er_tot, int ec_ex, u16 ov_seen, u16 ended, u16 col_or, bool has_empty) -> void {
            if (r == H) {
                if (req_empty && !has_empty) return;
                if (ov_seen != em) return;
                if (a != N_H || col_or != (u16)occ_mask || (e != 27 && e != 28) || p > P_MAX) return;
                if (sym_em) {
                    u16 eb = stk[H - 1];
                    if (eb > rv[eb] || (eb == rv[eb] && y0 > rv[y0])) return;
                }
                if (W == H && req_empty) {
                    // Note: for 11x11 and 10x10 with e_r>=1 and e_c>=1, do NOT drop by Var(r)<Var(c)
                    // because transpose swaps (em_rows, em_cols) and em_rows is NOT restricted to canonical!
                }
                // Double-check exact perimeter <= P_MAX (redundant but airtight)
                int ptot = 0;
                for (int rr = 0; rr < H; rr++) { u16 xx = stk[rr], ab = rr ? stk[rr - 1] : 0; ptot += RUN11[xx] + PC11[xx & ~ab]; }
                if (ptot > P_MAX) return;
                // Double-check s_c >= 1 at every empty column
                for (int c = 1; c < W - 1; c++) if ((em >> c) & 1) {
                    bool okc = false;
                    for (int rr = 0; rr < H; rr++) if (((stk[rr] >> (c - 1)) & 1) && ((stk[rr] >> (c + 1)) & 1)) { okc = true; break; }
                    if (!okc) return;
                }
                boards++;
                if (H <= 14 && W <= 11) test_H_avx256(stk, W, H, ls);
                else test_H_b256(stk, W, H, ls);
                return;
            }
            int rem_after = H - 1 - r;
            u16 x = prev_empty ? 0 : prev_ne;
            if (r > 0 && r < H - 1 && !prev_empty && a + rem_after * occ_w >= N_H && a <= N_H - 1) {
                int qi = q1, ri_ = q0, ii = i1, ji = i0;
                int tn = row_TN(x, 0);
                int ch = idp[vi(N_H - a, P_MAX - p, sidx.at(canon_s(0, tn)))];
                if (ch) {
                    int rq0 = max(0, 4 - qi) + max(0, 5 - ri_), rq1 = max(0, 5 - qi) + max(0, 4 - ri_);
                    if ((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                        (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27)) {
                        stk[r] = 0;
                        self(self, r + 1, prev_ne, x, true, a, a - e, p, qi, ri_, ii, ji, er_tot, ec_ex, ov_seen, (u16)(ended | prev_ne), col_or, true);
                    }
                }
            }
            if (req_empty && !has_empty && rem_after < 2) return;
            for (u16 y : good_rows) {
                if (sym_em && r == H - 1 && y > rv[y]) continue;
                int er2 = er_tot + (RUN11[y] - 1);
                u16 ov2 = (u16)(ov_seen | ((y >> 1) & (y << 1) & em));
                if (er2 - PC11[ov2] > max_er) continue;
                int ec2 = ec_ex, p2;
                if (!prev_empty) {
                    ec2 += PC11[ended & y];
                    p2 = p + RUN11[y] + PC11[y & ~prev_ne];
                } else {
                    u16 ovr = prev_ne & y; if (!ovr) continue;
                    ec2 += (PC11[ovr] - 1) + PC11[(ended & ~prev_ne) & y];
                    p2 = p + RUN11[y] + PC11[y];
                }
                if ((er2 - PC11[ov2]) + ec2 > max_er) continue;
                // Also account for missing empty columns that have NOT been bridged yet! (er_net >= 0 already holds.)
                int a2 = a + PC11[y]; if (a2 > N_H || a2 + rem_after * occ_w < N_H) continue;
                u16 co2 = (u16)(col_or | y);
                if (p2 + rem_after + PC11[occ_mask & ~co2] > P_MAX) continue;
                int e2 = a - e + PC11[y & e_mask]; if (e2 > 28 || a2 - e2 > 28) continue;
                int l = (x << 1) & FW, ri = x >> 1, f = x & l & ri & prev2 & y;
                int g = (~x) & (l ^ ri ^ prev2) & (~(l & ri & prev2)) & y, yq = row_R(x, y);
                int qi = q1 + PC11[yq & e_mask] + PC11[g & o_mask];
                int ri_ = q0 + PC11[yq & o_mask] + PC11[g & e_mask];
                int ii = i1 + PC11[f & o_mask], ji = i0 + PC11[f & e_mask];
                int tn = row_TN(x, y);
                int ch = idp[vi(N_H - a2, P_MAX - p2, sidx.at(canon_s(y, tn)))];
                if (!ch) continue;
                int rq0 = max(0, 4 - qi) + max(0, 5 - ri_), rq1 = max(0, 5 - qi) + max(0, 4 - ri_);
                if (!((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                      (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27))) continue;
                stk[r] = y;
                self(self, r + 1, y, x, false, a2, e2, p2, qi, ri_, ii, ji, er2, ec2, ov2, (u16)((ended | prev_ne) & ~y), co2, has_empty);
            }
        };
        dfs(dfs, 1, y0, 0, false, a0, PC11[y0 & e_mask], p0, qi0, ri0, 0, 0, er_tot0, 0, ov0, 0, y0, false);
        t01 += ls.tier01; filt += ls.filt; if (ls.found.load()) found = true;
    }
    out_boards += boards; out_t01 += t01; out_filt += filt; if (found) out_found = true;
    fprintf(stderr, "  %dx%d em=0x%03x [%s] good=%zu S=%d nid=%d: boards=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
            W, H, em, req_empty ? "er>=1" : "er>=0", good_rows.size(), S, nid,
            (unsigned long long)boards.load(), (unsigned long long)t01.load(),
            (unsigned long long)filt.load(), (int)found.load(), omp_get_wtime() - t0);
    fflush(stderr);
}

static int max_area_for_em(int W, int H, u16 em, int max_er, int min_er_rows) {
    vector<int> ws; int cur = 0;
    for (int c = 0; c < W; c++) { if ((em >> c) & 1) { ws.push_back(cur); cur = 0; } else cur++; }
    ws.push_back(cur);
    int e_c = (int)ws.size() - 1;
    int H_ne = H - min_er_rows;
    int bud = H_ne + e_c + max_er - (int)ws.size();
    if (bud < 0) return 0;
    sort(ws.rbegin(), ws.rend());
    int mx = 0; for (int wi : ws) mx += wi;
    for (int wi : ws) { int add = min(H_ne - 1, bud); mx += wi * add; bud -= add; }
    return mx;
}

int main() {
    init_globals(); init_avx_geom();
    {
        const char *W48 = "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU";
        int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
        for (int i = 0; i < N_LEN - 1; i++) { char m = W48[i]; if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else x++; px[i + 1] = x; py[i + 1] = y; }
        int mx = 999, Mx = -999, my = 999, My = -999;
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') { mx = min(mx, px[i]); Mx = max(Mx, px[i]); my = min(my, py[i]); My = max(My, py[i]); }
        int nr = Mx - mx + 1, nc = My - my + 1; u16 hrows[20] = {};
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') hrows[px[i] - mx] |= 1u << (py[i] - my);
        TierStats ds; test_H_avx256(hrows, nc, nr, ds, true, 48);
        assert(ds.found.load() && verify_walk(ds.witness.c_str()) == 48);
        u16 trows[20] = {}; for (int r = 0; r < nr; r++) for (int c = 0; c < nc; c++) if ((hrows[r] >> c) & 1) trows[c] |= 1u << r;
        TierStats ds2; test_H_b256(trows, nr, nc, ds2, 48);
        assert(ds2.found.load() && verify_walk(ds2.witness.c_str()) == 48);
        fprintf(stderr, "Self-test WALK48 PASSED on both AVX-512 and B256 engines.\n");
    }
    struct Spec { int W, H; bool req_empty; };
    Spec specs[] = {
        {11, 11, true},  // e_r==0 covered by transpose of 11x11 [empty>=1,s>=1,e_c==0]
        {10, 12, false},
        {10, 11, false},
        {10, 10, true},  // e_r==0 covered by transpose of 10x10 [empty>=1,s>=1,e_c==0]
        { 7, 15, false},
        { 6, 16, false},
        { 6, 15, false},
    };
    double t_all = omp_get_wtime();
    u64 tot_b = 0, tot_t = 0, tot_f = 0; bool tot_found = false; int tot_cases = 0;
    for (auto sp : specs) {
        int max_er = P_MAX - (sp.W + sp.H), min_er = sp.req_empty ? 1 : 0;
        u64 bb = 0, tt = 0, ff = 0; bool fnd = false; int cnt = 0;
        fprintf(stderr, "BOX %dx%d [e_c>=1,s_c>=1,%s] max_er=%d\n", sp.W, sp.H, sp.req_empty ? "er>=1" : "er>=0", max_er);
        for (int em = 1; em < (1 << (sp.W - 1)); em++) {
            if ((em & 1) || (em & (em >> 1))) continue;
            if ((u16)em > rev_w((u16)em, sp.W)) continue;
            if (max_area_for_em(sp.W, sp.H, (u16)em, max_er, min_er) < N_H) continue;
            cnt++; tot_cases++;
            run_udp_WH_em(sp.W, sp.H, (u16)em, sp.req_empty, bb, tt, ff, fnd);
        }
        fprintf(stderr, "DONE BOX %dx%d [e_c>=1]: masks=%d boards=%llu t01=%llu filt=%llu found=%d\n",
                sp.W, sp.H, cnt, (unsigned long long)bb, (unsigned long long)tt, (unsigned long long)ff, (int)fnd);
        tot_b += bb; tot_t += tt; tot_f += ff; if (fnd) tot_found = true;
    }
    fprintf(stderr, "ALL EMPTY-COL DONE: masks=%d boards=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
            tot_cases, (unsigned long long)tot_b, (unsigned long long)tot_t, (unsigned long long)tot_f, (int)tot_found, omp_get_wtime() - t_all);
    return 0;
}
```

### `s100a_empty_cols_seam.cpp` (`sha256: aca5c14d2f4949991b34bfa05e22c4c54bfd68bf68a156648cff75e87a62ffc1`)

```cpp
// Exact, sound SeamStore+U-DP+score_one_half+AVX-512 verifier for S100a n_empty == 0 in:
//   W=11, H=11 (max_er=0)
//   W=10, H=12 (max_er=0)
//   W=10, H=11 (max_er=1)
//   W=10, H=10 (max_er=2)
// Uses exact row-run restriction (RUN <= 1 + max_er), exact column-excess tracking (ended = (ended|prev)&~y),
// exact height cut (ht = H/2, hb = H - ht), U-DP over good_rows, score_one_half (generalized to W<=11),
// AVX-512 packed matching, and fused test_H_avx256!
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <immintrin.h>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;

static const char *S100A =
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH";
static const char *WALK48 =
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU";

constexpr int N_LEN = 100;
constexpr int N_H = 55;
constexpr int P_MAX = 22;
constexpr int SLOTS = 16;
constexpr u32 REQ_ALL30 = (1u << 30) - 1u;
constexpr u64 MASK64 = []() constexpr {
    u64 m = 0; for (int i = 0; i < 10; i++) m |= 32ULL << (6 * i); return m;
}();

static int G_KIND[N_LEN];
static bool G_EXACT[N_LEN], G_NO_STAY[N_LEN], G_FWD_NS[N_LEN], G_BWD_NS[N_LEN];
static vector<int> G_MARKED, G_NE, G_NO, G_QE, G_QO, G_RE, G_RO;
static u8 PC11[2048], RUN11[2048];
static u16 REV11[2048];

static inline u64 now_ns() {
    return (u64)chrono::duration_cast<chrono::nanoseconds>(chrono::steady_clock::now().time_since_epoch()).count();
}

static void init_globals() {
    bool is_q[N_LEN] = {};
    for (int i = 1; i < N_LEN - 1; i++)
        if (S100A[i - 1] == 'H' && S100A[i] == 'P' && S100A[i + 1] == 'H') is_q[i] = true;
    int ns[] = {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95};
    for (int x : ns) G_NO_STAY[x] = true;
    for (int i = 0; i < N_LEN; i++) {
        if (S100A[i] == 'P') G_KIND[i] = is_q[i] ? 1 : -1;
        else {
            bool tq = (i > 0 && is_q[i - 1]) || (i + 1 < N_LEN && is_q[i + 1]);
            bool tr = (i > 0 && S100A[i - 1] == 'P' && !is_q[i - 1]) ||
                      (i + 1 < N_LEN && S100A[i + 1] == 'P' && !is_q[i + 1]);
            G_KIND[i] = (tq && tr) ? 4 : tq ? 2 : tr ? 3 : 0;
        }
        G_EXACT[i] = (i >= 6) && (G_KIND[i] >= 0 || G_NO_STAY[i]);
        if (i >= 6 && G_KIND[i] >= 0) {
            G_MARKED.push_back(i);
            if (G_KIND[i] == 2 || G_KIND[i] == 4) ((i & 1) == 0 ? G_NE : G_NO).push_back(i);
            if (G_KIND[i] == 1) ((i & 1) == 0 ? G_QE : G_QO).push_back(i);
            if (G_KIND[i] == 3 || G_KIND[i] == 4) ((i & 1) == 0 ? G_RE : G_RO).push_back(i);
        }
    }
    for (int i = 0; i < N_LEN; i++) {
        G_FWD_NS[i] = i >= 7 && G_EXACT[i] && G_EXACT[i - 1];
        G_BWD_NS[i] = i <= N_LEN - 2 && G_EXACT[i] && G_EXACT[i + 1];
    }
    for (int x = 0; x < 2048; x++) {
        PC11[x] = (u8)__builtin_popcount(x);
        RUN11[x] = (u8)__builtin_popcount(x & ~(x << 1));
        u16 r = 0; for (int b = 0; b < 11; b++) if ((x >> b) & 1) r |= 1u << (10 - b);
        REV11[x] = r;
    }
}

static inline int verify_walk(const char *moves) {
    int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
    for (int i = 0; i < N_LEN - 1; i++) {
        char m = moves[i];
        if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else if (m == 'R') x++; else return -1;
        px[i + 1] = x; py[i + 1] = y;
    }
    for (int i = 0; i < N_LEN; i++)
        for (int j = i + 1; j < N_LEN; j++)
            if (px[i] == px[j] && py[i] == py[j]) return -1;
    int c = 0;
    for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H')
        for (int j = i + 2; j < N_LEN; j++) if (S100A[j] == 'H')
            if (abs(px[i] - px[j]) + abs(py[i] - py[j]) == 1) c++;
    return c;
}

struct TierStats {
    u64 pairs = 0, packed = 0, box = 0, tier01 = 0, filt = 0;
    atomic<bool> found{false};
    string witness;
};

#include "test_h_avx.hpp"

// Half-board scorer generalized to W <= 11 (u16 << 2 fits bits 2..12).
struct ScoredHalf { u64 ch1, ch2; u32 orm, id; };

static inline bool score_one_half(const u16 *h_raw, int L, u16 up0, u16 x0_0, u16 i0_0, u16 bm0,
                                  const i8 slack[4], bool is_phase0, bool is_top,
                                  u64 &out_c1, u64 &out_c2, u32 &out_or) {
    u16 h[12], E[12], O[12];
    u16 ep0 = (is_top == is_phase0) ? 0x5555u : 0xAAAAu;
    for (int r = 0; r < L; r++) {
        h[r] = (u16)(h_raw[r] << 2);
        E[r] = (r & 1) ? (u16)~ep0 : ep0;
        O[r] = (u16)~E[r];
    }
    u16 up = (u16)(up0 << 2), x0 = (u16)(x0_0 << 2), i0 = (u16)(i0_0 << 2), bm = (u16)(bm0 << 2);
    auto nb = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) dst[r] = (u16)((a[r] << 1) | (a[r] >> 1) | (r ? a[r - 1] : o0) | (r + 1 < L ? a[r + 1] : oL));
    };
    auto deg = [&](const u16 *a, u16 o0, u16 oL, u16 *d2, u16 *d3, u16 *d4) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            u16 lr = l & ri, ud = u & d, LR = l | ri, UD = u | d;
            if (d2) d2[r] = lr | ud | (LR & UD);
            if (d3) d3[r] = (lr & UD) | (ud & LR);
            if (d4) d4[r] = lr & ud;
        }
    };
    auto two = [&](const u16 *a, u16 o0, u16 oL, u16 *dst) {
        for (int r = 0; r < L; r++) {
            u16 u = r ? a[r - 1] : o0, d = (r + 1 < L) ? a[r + 1] : oL, l = (u16)(a[r] << 1), ri = (u16)(a[r] >> 1);
            dst[r] = (l & ri) | (u & d) | ((l | ri) & (u | d));
        }
    };
    auto cnt_p = [&](const u16 *a, const u16 *p) { int s = 0; for (int r = 0; r < L; r++) s += __builtin_popcount(a[r] & p[r]); return s; };
    auto any_m = [&](const u16 *a) { u16 x = 0; for (int r = 0; r < L; r++) x |= a[r]; return x != 0; };
    auto pairHb = [&](const u16 *a, const u16 *b, u16 *dst) {
        u16 na[12], nb_[12], ab[12], tw[12];
        nb(a, bm, 0, na); nb(b, bm, 0, nb_); for (int r = 0; r < L; r++) ab[r] = a[r] | b[r]; two(ab, bm, 0, tw);
        for (int r = 0; r < L; r++) dst[r] = na[r] & nb_[r] & tw[r];
    };
    auto step_f = [&](const u16 *cur, const u16 *free_m, int k, u16 *dst) {
        u16 c1 = up, c2 = 0, ce = 0, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1) | c2) & ~up);
            u16 n2 = (u16)(c1 | (c2 << 1) | (c2 >> 1));
            u16 ne = (u16)(nx[L - 1] | ce | (ce << 1) | (ce >> 1));
            nb(nx, c1, ce, t); for (int r = 0; r < L; r++) nx[r] = t[r] & free_m[r];
            c1 = n1; c2 = n2; ce = ne;
        }
        nb(nx, c1, ce, dst);
    };
    auto step_p = [&](const u16 *cur, const u16 *pl_m, int k, u16 *dst) {
        u16 c1 = up, nx[12], t[12]; memcpy(nx, cur, L * sizeof(u16));
        for (int s = 0; s < k; s++) {
            u16 n1 = (u16)((nx[0] | (c1 << 1) | (c1 >> 1)) & up);
            nb(nx, c1, 0, t); for (int r = 0; r < L; r++) nx[r] = t[r] & pl_m[r];
            c1 = n1;
        }
        nb(nx, c1, 0, dst);
    };
    int qe = slack[0], qo = slack[1], se = slack[2], so = slack[3];
    u16 xl[12], Y[12], il[12], X[12], I[12], Bm[12], rig[12], tr2[12], tr[12], qq[12];
    deg(h, up, 0, xl, Y, il);
    for (int r = 0; r < L; r++) { X[r] = xl[r] & ~h[r]; I[r] = il[r] & h[r]; Bm[r] = h[r] & ~I[r]; rig[r] = Bm[r] & Y[r]; }
    deg(rig, 0, 0, tr2, tr, qq);
    for (int r = 0; r < L; r++) { tr[r] &= ~h[r]; qq[r] &= ~h[r]; }
    int be = cnt_p(tr, O) + cnt_p(qq, O), bo = cnt_p(tr, E) + cnt_p(qq, E);
    int de = se - be, d_o = so - bo;
    if (de < 0 || d_o < 0) return false;
    u16 sat[12], qs[12], req_x[12], free_m[12], prep[12], plow[12], tmp[12], tmp2[12], nqX[12], Xnqs[12], nqXnqs[12], Nm[12], U[12], must[12], P[12], pl[12];
    for (int r = 0; r < L; r++) {
        sat[r] = (de <= 0 ? O[r] : 0) | (d_o <= 0 ? E[r] : 0);
        qs[r] = tr2[r] & ~h[r] & sat[r];
        req_x[r] = qs[r] | (X[r] & ((qe <= 0 ? E[r] : 0) | (qo <= 0 ? O[r] : 0)));
        free_m[r] = (u16)~(h[r] | req_x[r]);
        Xnqs[r] = X[r] & ~qs[r];
    }
    nb(X, x0, 0, nqX); nb(Xnqs, x0, 0, nqXnqs);
    for (int r = 0; r < L; r++) Nm[r] = (rig[r] & nqX[r]) | (Bm[r] & nqXnqs[r]);
    nb(free_m, (u16)~up, 0xFFFFu, tmp); for (int r = 0; r < L; r++) prep[r] = free_m[r] & tmp[r];
    nb(rig, 0, 0, tmp2); for (int r = 0; r < L; r++) plow[r] = free_m[r] & ~(sat[r] & tmp2[r]);
    u16 plow_prep[12]; for (int r = 0; r < L; r++) plow_prep[r] = plow[r] & prep[r];
    nb(plow_prep, (u16)~up, 0xFFFFu, tmp2); for (int r = 0; r < L; r++) U[r] = Nm[r] & ~Y[r] & tmp2[r];
    u16 req_ny[12]; for (int r = 0; r < L; r++) req_ny[r] = req_x[r] & ~Y[r];
    nb(req_ny, 0, 0, tmp); for (int r = 0; r < L; r++) must[r] = h[r] & tmp[r];
    nb(prep, (u16)~up, 0xFFFFu, tmp);
    for (int r = 0; r < L; r++) {
        P[r] = Bm[r] & ~must[r] & tmp[r] & (Y[r] | tmp2[r]);
        pl[r] = I[r] | (Bm[r] & ~must[r] & ((de > 0 ? E[r] : 0) | (d_o > 0 ? O[r] : 0)));
        if (h[r] & ~(pl[r] | Nm[r] | P[r])) return false;
    }
    u16 mid[12], E0[12], D[12], Lr[12], LP[12], NP[12], PP[12], nbb_Nm[12], nh_pl[12], nbb_P[12];
    pairHb(P, Nm, tmp); for (int r = 0; r < L; r++) mid[r] = pl[r] & E[r] & tmp[r];
    nb(mid, up, 0, tmp); for (int r = 0; r < L; r++) E0[r] = P[r] & tmp[r];
    nb(Nm, bm, 0, nbb_Nm); for (int r = 0; r < L; r++) D[r] = Nm[r] & nbb_Nm[r];
    nb(pl, up, 0, nh_pl); for (int r = 0; r < L; r++) { Lr[r] = Nm[r] & nh_pl[r]; LP[r] = P[r] & nh_pl[r]; }
    nb(P, bm, 0, nbb_P); for (int r = 0; r < L; r++) { NP[r] = Nm[r] & nbb_P[r]; PP[r] = P[r] & nbb_P[r]; }

    u16 nh_mid[12], Nm_mid[12], H86[12], H18[12], H85[12], H82[12], H97[12], H96[12], H89[12], H88[12], H87[12];
    nb(mid, up, 0, nh_mid); for (int r = 0; r < L; r++) Nm_mid[r] = Nm[r] & nh_mid[r];
    pairHb(Nm_mid, U, tmp); for (int r = 0; r < L; r++) H86[r] = X[r] & E[r] & tmp[r];
    pairHb(Nm_mid, Lr, tmp); for (int r = 0; r < L; r++) H18[r] = X[r] & E[r] & tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] = U[r] & tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] = LP[r] & tmp[r];
    pairHb(U, Lr, tmp); for (int r = 0; r < L; r++) H97[r] = X[r] & O[r] & tmp[r];
    nb(H97, x0, 0, tmp); for (int r = 0; r < L; r++) H96[r] = U[r] & tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] = E0[r] & tmp[r];
    nb(H89, bm, 0, tmp); for (int r = 0; r < L; r++) H88[r] = mid[r] & tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) H87[r] = Nm[r] & tmp[r];
    nb(H87, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    step_f(H85, free_m, 2, tmp); for (int r = 0; r < L; r++) H82[r] &= tmp[r];

    u16 H7[12], H8[12], H15[12], H9[12], AP[12], H37[12], H36[12], H35[12], H32[12], H31[12];
    u16 H24[12], H25[12], H26[12], DL[12], DT[12], DZ[12], H54[12], H57[12], H43[12], H16[12], H19[12], H23[12], H38[12], H42[12];
    pairHb(U, NP, tmp); for (int r = 0; r < L; r++) H7[r] = X[r] & O[r] & tmp[r];
    nb(H7, x0, 0, tmp); for (int r = 0; r < L; r++) H8[r] = Nm[r] & tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r];
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = mid[r] & tmp[r];
    nb(tmp2, up, 0, tmp); for (int r = 0; r < L; r++) H15[r] = E0[r] & tmp[r];
    nb(H8, bm, 0, tmp); step_f(H15, free_m, 5, tmp2); for (int r = 0; r < L; r++) H9[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(NP, Lr, tmp); for (int r = 0; r < L; r++) { AP[r] = X[r] & tmp[r]; H37[r] = AP[r] & O[r]; H24[r] = AP[r] & E[r]; }
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H36[r] = NP[r] & tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H35[r] = P[r] & tmp[r];
    step_f(H35, free_m, 2, tmp); for (int r = 0; r < L; r++) H32[r] = PP[r] & tmp[r];
    nb(H32, bm, 0, tmp); for (int r = 0; r < L; r++) H31[r] = PP[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H25[r] = NP[r] & tmp[r];
    nb(H25, bm, 0, tmp); step_f(H31, free_m, 4, tmp2); for (int r = 0; r < L; r++) H26[r] = P[r] & tmp[r] & tmp2[r];
    pairHb(D, Lr, tmp); for (int r = 0; r < L; r++) DL[r] = X[r] & tmp[r];
    nb(DL, x0, 0, tmp); for (int r = 0; r < L; r++) DT[r] = D[r] & tmp[r];
    nb(DT, bm, 0, tmp); for (int r = 0; r < L; r++) DZ[r] = DT[r] & tmp[r];
    nb(DZ, bm, 0, tmp); for (int r = 0; r < L; r++) { H54[r] = DL[r] & E[r] & tmp[r]; H57[r] = DL[r] & O[r] & tmp[r]; }
    two(Lr, bm, 0, tmp); for (int r = 0; r < L; r++) H43[r] = X[r] & O[r] & tmp[r];

    step_f(H89, free_m, 6, tmp); for (int r = 0; r < L; r++) H96[r] &= tmp[r];
    nb(H96, bm, 0, tmp); for (int r = 0; r < L; r++) H97[r] &= tmp[r];
    step_f(H96, free_m, 6, tmp); for (int r = 0; r < L; r++) H89[r] &= tmp[r];
    step_f(H82, free_m, 2, tmp); for (int r = 0; r < L; r++) H85[r] &= tmp[r];
    nb(H85, bm, 0, tmp); for (int r = 0; r < L; r++) H86[r] &= tmp[r];
    nb(H86, x0, 0, tmp); for (int r = 0; r < L; r++) H87[r] &= tmp[r];
    pairHb(H87, H89, tmp); for (int r = 0; r < L; r++) H88[r] &= tmp[r];
    nb(H88, up, 0, tmp); for (int r = 0; r < L; r++) { H89[r] &= tmp[r]; H87[r] &= tmp[r]; }
    nb(H9, bm, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = H8[r] & tmp[r]; nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H7[r] &= tmp[r];
    nb(H9, bm, 0, tmp); nb(H7, x0, 0, tmp2); for (int r = 0; r < L; r++) H8[r] &= tmp[r] & tmp2[r];
    step_f(H9, free_m, 5, tmp); for (int r = 0; r < L; r++) H15[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) tmp2[r] = Nm[r] & tmp[r]; pairHb(H15, tmp2, tmp); for (int r = 0; r < L; r++) H16[r] = mid[r] & tmp[r];
    nb(H16, up, 0, tmp); for (int r = 0; r < L; r++) { H15[r] &= tmp[r]; tmp2[r] = Nm[r] & tmp[r]; }
    nb(tmp2, bm, 0, tmp); for (int r = 0; r < L; r++) H18[r] &= tmp[r];
    step_f(H26, free_m, 4, tmp); for (int r = 0; r < L; r++) H31[r] &= tmp[r];
    nb(H31, bm, 0, tmp); for (int r = 0; r < L; r++) H32[r] &= tmp[r];
    step_f(H32, free_m, 2, tmp); for (int r = 0; r < L; r++) H35[r] &= tmp[r];
    nb(H35, bm, 0, tmp); for (int r = 0; r < L; r++) H36[r] &= tmp[r];
    nb(H36, bm, 0, tmp); for (int r = 0; r < L; r++) H37[r] &= tmp[r];
    nb(H26, bm, 0, tmp); for (int r = 0; r < L; r++) H25[r] &= tmp[r];
    nb(H25, bm, 0, tmp); for (int r = 0; r < L; r++) H24[r] &= tmp[r];
    nb(H18, x0, 0, tmp); for (int r = 0; r < L; r++) H19[r] = Lr[r] & tmp[r];
    nb(H24, x0, 0, tmp); for (int r = 0; r < L; r++) H23[r] = Lr[r] & tmp[r];
    step_p(H23, pl, 3, tmp); for (int r = 0; r < L; r++) H19[r] &= tmp[r];
    nb(H37, x0, 0, tmp); for (int r = 0; r < L; r++) H38[r] = Lr[r] & tmp[r];
    nb(H43, x0, 0, tmp); for (int r = 0; r < L; r++) H42[r] = Lr[r] & tmp[r];
    step_p(H42, pl, 3, tmp); for (int r = 0; r < L; r++) H38[r] &= tmp[r];

    u16 qE[12], qO[12], qall[12], denied[12], conf_src[12], tw_c[12], conf[12];
    for (int r = 0; r < L; r++) {
        qE[r] = H18[r] | H24[r] | H54[r] | H86[r];
        qO[r] = H57[r] | H43[r] | H7[r] | H37[r] | H97[r];
        qall[r] = qE[r] | qO[r];
        denied[r] = X[r] & ~qall[r];
        conf_src[r] = qall[r] & X[r] & ~Y[r];
        if (req_x[r] & ~qall[r]) return false;
    }
    two(conf_src, 0, 0, tw_c);
    for (int r = 0; r < L; r++) conf[r] = h[r] & tw_c[r];
    int c_xe = 2 * cnt_p(denied, E) + cnt_p(conf, O);
    int c_xo = 2 * cnt_p(denied, O) + cnt_p(conf, E);
    if (c_xe > 2 * qe || c_xo > 2 * qo) return false;
    u16 ni_I[12], v[12]; nb(I, i0, 0, ni_I);
    for (int r = 0; r < L; r++) v[r] = h[r] & ~(I[r] | ni_I[r] | nqX[r]);
    int ve = cnt_p(v, E), vo = cnt_p(v, O);
    if (ve > 2 + se + min(3, so) || vo > 3 + so + min(2, se)) return false;

    u16 u1[12], u2[12], u3[12], u4[12], u5[12];
    for (int r = 0; r < L; r++) {
        u2[r] = H16[r] | H88[r]; u1[r] = u2[r] & I[r];
        u3[r] = H15[r] | H89[r]; u4[r] = H9[r] | H15[r] | H31[r] | H35[r] | H89[r];
        u5[r] = H26[r] | H32[r] | H82[r];
    }
    int c1[10] = {c_xe, c_xo, be, bo, ve, vo,
                  10 - min(10, cnt_p(Nm, E)), 8 - min(8, cnt_p(Nm, O)),
                  4 - min(4, cnt_p(qE, E) + cnt_p(qE, O)), 5 - min(5, cnt_p(qO, E) + cnt_p(qO, O))};
    int c2[10] = {2 - min(2, cnt_p(U, E)), 1 - min(1, cnt_p(U, O)), 5 - min(5, cnt_p(P, E)),
                  2 - min(2, cnt_p(u1, E) + cnt_p(u1, O)), 2 - min(2, cnt_p(u2, E) + cnt_p(u2, O)),
                  2 - min(2, cnt_p(u3, E) + cnt_p(u3, O)), 3 - min(3, cnt_p(LP, E)), 2 - min(2, cnt_p(LP, O)),
                  5 - min(5, cnt_p(u4, E) + cnt_p(u4, O)), 3 - min(3, cnt_p(u5, E) + cnt_p(u5, O))};
    u64 p1 = 0, p2 = 0;
    for (int k = 0; k < 10; k++) { p1 |= (u64)min(c1[k], 31) << (6 * k); p2 |= (u64)min(c2[k], 31) << (6 * k); }
    out_c1 = p1; out_c2 = p2;
    const u16 *oms[30] = {H16, H88, H86, H18, H82, H97, H9, H26, DZ, H37, H24, H7, H19, H38, H54, H57, H43, H87, H85, H89, H96, H8, H15, H36, H35, H32, H31, H25, H23, H42};
    u32 om = 0; for (int b = 0; b < 30; b++) if (any_m(oms[b])) om |= 1u << b;
    out_or = om;
    return true;
}

struct Half6 { u16 r[6]; u16 col_or, ended; u8 p, er, ec; };

struct ExactBoxSolver {
    int W, H, ht, hb, max_er, MW, FW, S, nid;
    vector<int> rv, good_rows, sX, sT, idp;
    vector<array<u8, 10>> U;
    vector<Half6> top_part[N_H + 1][29], bot_part[N_H + 1][29];
    u64 top_num[N_H + 1][29][2] = {}, bot_num[N_H + 1][29] = {};

    static inline u16 row_cost(int x, int y) { return (x == 0 && y == 0) ? 77 : (u16)(PC11[y & ~x] + PC11[y & ~(y << 1)]); }
    static inline u16 row_R(int x, int y, int FW) {
        int l = (y << 1) & FW, r = y >> 1;
        return (u16)(~y & FW & ((l & r) | (x & (l | r))));
    }
    static inline u16 row_TN(int x, int y, int FW) {
        int l = (y << 1) & FW, r = y >> 1;
        int rd = ~y & FW & ((l & r) | (x & (l | r)));
        return (u16)((x & y & l & r) | (~y & FW & (l | r | x) & ~rd));
    }

    static inline u16 rev_w(u16 m, int W) { return (u16)(REV11[m] >> (11 - W)); }
    void run(int W_, int H_, u16 em, bool req_empty, TierStats &tot_stats) {
        double t0 = omp_get_wtime();
        W = W_; H = H_; ht = H / 2; hb = H - ht; max_er = P_MAX - (W + H);
        assert(W >= 10 && W <= 11 && H >= 10 && H <= 12 && max_er >= 0 && max_er <= 2 && ht <= 6 && hb <= 6);
        MW = 1 << W; FW = MW - 1; int occ_mask = FW ^ em; bool sym_em = (em == rev_w(em, W));
        rv.resize(MW); good_rows.clear(); sX.clear(); sT.clear();
        for (int x = 0; x < MW; x++) {
            rv[x] = (int)(REV11[x] >> (11 - W));
            if (x == 0 || ((x & em) == 0 && (RUN11[x] - 1) - PC11[(x >> 1) & (x << 1) & em] <= max_er)) good_rows.push_back(x);
        }
        auto canon_s = [&](int x, int t) -> int { return sym_em ? min(x * MW + t, rv[x] * MW + rv[t]) : (x * MW + t); };
        unordered_map<int, int> sidx;
        auto get_s = [&](int x, int t) -> int {
            int m = canon_s(x, t);
            auto it = sidx.find(m); if (it != sidx.end()) return it->second;
            int id = (int)sX.size(); sidx[m] = id; sX.push_back(m / MW); sT.push_back(m % MW); return id;
        };
        get_s(0, 0);
        for (size_t i = 0; i < sX.size(); i++) {
            int sx = sX[i];
            for (int y : good_rows) { if (sx == 0 && y == 0) continue; get_s(y, row_TN(sx, y, FW)); }
        }
        S = (int)sX.size();
        // Precompute Z transition for (s, good_row_idx)
        int nG = (int)good_rows.size();
        vector<int> Zg((size_t)S * nG);
        vector<u8> Cg((size_t)S * nG), NYg(nG);
        vector<u16> Rg((size_t)S * nG);
        for (int gi = 0; gi < nG; gi++) NYg[gi] = PC11[good_rows[gi]];
        for (int s = 0; s < S; s++) {
            int sx = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                int y = good_rows[gi]; if (sx == 0 && y == 0) { Zg[(size_t)s * nG + gi] = -1; Cg[(size_t)s * nG + gi] = 77; Rg[(size_t)s * nG + gi] = 0; continue; }
                int tn = row_TN(sx, y, FW);
                Zg[(size_t)s * nG + gi] = sidx.at(canon_s(y, tn));
                Cg[(size_t)s * nG + gi] = (u8)row_cost(sx, y);
                Rg[(size_t)s * nG + gi] = row_R(sx, y, FW);
            }
        }
        // area_tab for quick remaining area bound (row-width <= W, remaining rows <= hb)
        // Build V[n][d][s] where d is remaining perimeter budget <= P_MAX
        size_t SZ = (size_t)(N_H + 1) * (P_MAX + 1) * S;
        vector<u8> V(SZ, 0);
        auto vi = [&](int n, int d, int s) -> size_t { return ((size_t)n * (P_MAX + 1) + d) * S + s; };
        V[vi(N_H, P_MAX, 0)] = 1;
        for (int n = N_H; n >= 1; n--) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
            if (!V[vi(n, d, s)]) continue;
            int sx_ = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                if (sx_ == 0 && good_rows[gi] == 0) continue;
                int c = Cg[(size_t)s * nG + gi]; if (c > d) continue;
                int ny = NYg[gi]; if (ny > n) continue;
                V[vi(n - ny, d - c, Zg[(size_t)s * nG + gi])] = 1;
            }
        }
        idp.assign(SZ, 0); nid = 1;
        for (size_t i = 0; i < SZ; i++) if (V[i]) idp[i] = nid++;
        U.assign(nid, {}); for (int i = 0; i < nid; i++) U[i].fill(63);
        for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) if (V[vi(0, d, s)]) U[idp[vi(0, d, s)]][0] = 0;
        for (int n = 1; n <= N_H; n++) for (int d = 0; d <= P_MAX; d++) for (int s = 0; s < S; s++) {
            int my = idp[vi(n, d, s)]; if (!my) continue;
            int sx = sX[s], tt = sT[s]; auto &dst = U[my];
            int sx_ = sX[s];
            for (int gi = 0; gi < nG; gi++) {
                if (sx_ == 0 && good_rows[gi] == 0) continue;
                int c = Cg[(size_t)s * nG + gi]; if (c > d) continue;
                int ny = NYg[gi]; if (ny > n) continue;
                int ch = idp[vi(n - ny, d - c, Zg[(size_t)s * nG + gi])]; if (!ch) continue;
                int y = good_rows[gi], ty = tt & y;
                int dc = PC11[Rg[(size_t)s * nG + gi]] + PC11[ty & ~sx], di = PC11[ty & sx];
                auto &src = U[ch];
                for (int q = 0; q <= 9; q++) { int v = src[q > dc ? q - dc : 0] + di; if (v < dst[q]) dst[q] = (u8)v; }
            }
        }
        fprintf(stderr, "Box %dx%d em=0x%03x [%s] good_rows=%d S=%d nid=%d dp=%.2fs\n",
                W, H, em, req_empty ? "er>=1" : "er>=0", nG, S, nid, omp_get_wtime() - t0);
        fflush(stderr);

        // Generate exact top (len=ht, canon outer row) and bot (len=hb, canon outer row)
        int e_mask = 0x555 & FW, o_mask = 0xAAA & FW;
        auto gen_side = [&](int L, int other_L, vector<Half6> out_part[N_H + 1][29], u64 out_num[N_H + 1][29][2], bool track_mir) -> u64 {
            int min_a = max(1, N_H - other_L * W), max_a = min(N_H - 1, L * W);
            int max_p = L + W + max_er;
            struct Buf { vector<Half6> v[N_H + 1][29]; };
            vector<Buf> lbuf(5);
            #pragma omp parallel num_threads(5)
            {
                int tid = omp_get_thread_num(); auto &lb = lbuf[tid];
                #pragma omp for schedule(dynamic)
                for (int gi0 = 0; gi0 < nG; gi0++) {
                    int y = good_rows[gi0];
                    if (y == 0 || (sym_em && y > rv[y])) continue;
                    int er = RUN11[y] - 1; u16 ov0 = (u16)((y >> 1) & (y << 1) & em);
                    int p = RUN11[y] + PC11[y], a = PC11[y];
                    if (p > max_p || a > max_a || a + (L - 1) * W < min_a) continue;
                    int yq0 = row_R(0, y, FW), qi0 = PC11[yq0 & e_mask], ri0 = PC11[yq0 & o_mask];
                    int z0 = Zg[(size_t)0 * nG + gi0];
                    int ch0 = idp[vi(N_H - a, P_MAX - p, z0)];
                    int r0a = max(0, 4 - qi0) + max(0, 5 - ri0), r0b = max(0, 5 - qi0) + max(0, 4 - ri0);
                    if (!ch0 || (U[ch0][r0a] > 27 && U[ch0][r0b] > 27)) continue;
                    u16 stk[6]; stk[0] = (u16)y;
                    auto dfs = [&](auto &&self, int len, int a, int e, int p, int p_h, int er, int ec, int ended, int col_or,
                                   int q0, int q1, int i0, int i1, int x, int prev, int prev_ne, bool prev_empty, int empty_cnt, u16 ov_seen) -> void {
                        if (len == L) {
                            if (a < min_a || a > max_a) return;
                            int ef = ((L - 1) & 1) ? (a - e) : e; // parity relative to seam row!
                            if (ef > 28 || a - ef > 28) return;
                            Half6 h;
                            for (int k = 0; k < L; k++) h.r[k] = stk[L - 1 - k];
                            for (int k = L; k < 6; k++) h.r[k] = 0;
                            h.col_or = (u16)col_or; h.ended = (u16)ended; h.p = (u8)p; h.er = (u8)er; h.ec = (u8)(ec | (empty_cnt > 0 ? 0x80 : 0));
                            lb.v[a][ef].push_back(h);
                            return;
                        }
                        int rem = L - 1 - len;
                        for (int gi = 0; gi < nG; gi++) {
                            int yy = good_rows[gi];
                            if (yy == 0 && prev_empty) continue;
                            int er2 = er, ec2 = ec, p_h2 = p_h, p2 = p, emp2 = empty_cnt, pne2 = prev_ne, end2; u16 ov2 = ov_seen;
                            if (yy == 0) {
                                emp2++; end2 = ended | prev_ne;
                            } else {
                                er2 += RUN11[yy] - 1; ov2 = (u16)(ov_seen | ((yy >> 1) & (yy << 1) & em));
                                int er_net2 = er2 - PC11[ov2]; if (er_net2 > max_er) continue;
                                if (!prev_empty) {
                                    ec2 += PC11[ended & yy];
                                    p_h2 += PC11[yy & ~prev_ne];
                                    p2 += RUN11[yy] + PC11[yy & ~prev_ne];
                                } else {
                                    int ov = prev_ne & yy; if (!ov) continue;
                                    ec2 += (PC11[ov] - 1) + PC11[(ended & ~prev_ne) & yy];
                                    p_h2 += PC11[yy];
                                    p2 += RUN11[yy] + PC11[yy];
                                }
                                if (er_net2 + ec2 > max_er) continue;
                                if (p_h2 > W + max_er - er_net2 + emp2) continue;
                                if (p2 > max_p) continue;
                                pne2 = yy; end2 = (ended | prev_ne) & ~yy;
                            }
                            int a2 = a + PC11[yy]; if (a2 > max_a || a2 + rem * W < min_a) continue;
                            int e2 = a - e + PC11[yy & e_mask];
                            int l = (x << 1) & FW, r = x >> 1, f = x & l & r & prev & yy;
                            int g = (~x) & (l ^ r ^ prev) & (~(l & r & prev)) & yy;
                            int yq = row_R(x, yy, FW);
                            int qi = q1 + PC11[yq & e_mask] + PC11[g & o_mask];
                            int ri = q0 + PC11[yq & o_mask] + PC11[g & e_mask];
                            int ii = i1 + PC11[f & o_mask], ji = i0 + PC11[f & e_mask];
                            int tn = row_TN(x, yy, FW);
                            int ch = idp[vi(N_H - a2, P_MAX - p2, sidx.at(canon_s(yy, tn)))];
                            if (!ch) continue;
                            int rq0 = max(0, 4 - qi) + max(0, 5 - ri), rq1 = max(0, 5 - qi) + max(0, 4 - ri);
                            if (!((ii <= 13 && ji <= 14 && U[ch][rq0] + ii + ji <= 27) ||
                                  (ii <= 14 && ji <= 13 && U[ch][rq1] + ii + ji <= 27))) continue;
                            stk[len] = (u16)yy;
                            self(self, len + 1, a2, e2, p2, p_h2, er2, ec2, end2, col_or | yy,
                                 qi, ri, ii, ji, yy, x, pne2, yy == 0, emp2, ov2);
                        }
                    };
                    dfs(dfs, 1, a, PC11[y & e_mask], p, PC11[y], er, 0, 0, y, qi0, ri0, 0, 0, y, 0, y, false, 0, ov0);
                }
            }
            u64 tot = 0;
            for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) {
                size_t sz = 0; for (int t = 0; t < 5; t++) sz += lbuf[t].v[a][e].size();
                if (!sz) continue;
                out_part[a][e].reserve(sz);
                u64 ex = 0;
                for (int t = 0; t < 5; t++) {
                    auto &src = lbuf[t].v[a][e];
                    for (const auto &hr : src) { if (sym_em && hr.r[L - 1] != rv[hr.r[L - 1]]) ex++; out_part[a][e].push_back(hr); }
                    vector<Half6>().swap(src);
                }
                out_num[a][e][0] += sz;
                if (track_mir) out_num[a][(W & 1) ? e : (a - e)][1] += ex;
                tot += sz;
            }
            return tot;
        };
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) {
            top_part[a][e].clear(); bot_part[a][e].clear();
            top_num[a][e][0] = top_num[a][e][1] = bot_num[a][e] = 0;
        }
        u64 nt = gen_side(ht, hb, top_part, top_num, sym_em);
        u64 nb_dummy[N_H + 1][29][2] = {};
        u64 nb_ = gen_side(hb, ht, bot_part, nb_dummy, false);
        for (int a = 0; a <= N_H; a++) for (int e = 0; e <= 28; e++) bot_num[a][e] = nb_dummy[a][e][0];
        fprintf(stderr, "  gen sides (%d+%d): top=%llu bot=%llu dt=%.2fs\n",
                ht, hb, (unsigned long long)nt, (unsigned long long)nb_, omp_get_wtime() - t0);
        fflush(stderr);

        // Pair buckets (A_top, E_top, ph) with full projection + score_one_half + AVX-512 + test_H_avx256!
        struct LoadedH { u16 r[6]; u16 p, t, q0, q1, i0, i1, col_or, ended; u8 er, ec; u64 xp_key, bin_key; };
        auto load = [&](int A, int E, int L, bool is_top) {
            vector<LoadedH> out;
            int mir_n = (is_top && sym_em) ? 2 : 1;
            for (int mir = 0; mir < mir_n; mir++) {
                int e = mir ? ((W & 1) ? E : (A - E)) : E;
                const auto &vec = is_top ? top_part[A][e] : bot_part[A][e];
                for (const auto &hr : vec) {
                    if (mir && hr.r[L - 1] == rv[hr.r[L - 1]]) continue;
                    LoadedH lh; u16 col = 0, en = 0;
                    for (int k = 0; k < L; k++) { u16 x = mir ? (u16)rv[hr.r[k]] : hr.r[k]; lh.r[k] = x; col |= x; }
                    for (int k = L; k < 6; k++) lh.r[k] = 0;
                    // Recompute ended from outer (L-1) down to seam (0)
                    u16 pv = 0;
                    for (int k = L - 1; k >= 0; k--) { en = (u16)((en | pv) & ~lh.r[k]); pv = lh.r[k]; }
                    lh.col_or = col; lh.ended = en; lh.er = hr.er; lh.ec = hr.ec;
                    u16 p = 0, q0 = 0, q1 = 0, i0 = 0, i1 = 0;
                    for (int k = 0; k < L; k++) {
                        u16 x = lh.r[k], ab = k ? lh.r[k - 1] : 0, bl = (k + 1 < L) ? lh.r[k + 1] : 0;
                        u16 l = (u16)(x << 1), ri = (u16)(x >> 1);
                        p += PC11[x & ~l] + PC11[x & ~ab];
                        u16 q = (u16)(~x & ((l & ri) | (ab & bl) | ((l | ri) & (ab | bl)))), ii = x & l & ri & ab & bl;
                        if ((k & 1) == 0) { q0 += PC11[q & 0x555]; q1 += PC11[q & 0xAAA]; i0 += PC11[ii & 0x555]; i1 += PC11[ii & 0xAAA]; }
                        else              { q1 += PC11[q & 0x555]; q0 += PC11[q & 0xAAA]; i1 += PC11[ii & 0x555]; i0 += PC11[ii & 0xAAA]; }
                    }
                    lh.p = p; lh.q0 = q0; lh.q1 = q1; lh.i0 = i0; lh.i1 = i1;
                    u16 x0 = lh.r[0], y0 = (L > 1) ? lh.r[1] : 0, l = (u16)((x0 << 1) & FW), ri = (u16)(x0 >> 1);
                    lh.t = (u16)(((x0 & l & ri & y0) | (~x0 & (l ^ ri ^ y0) & ~(l & ri & y0))) & FW);
                    lh.xp_key = ((u64)x0 << 8) | p;
                    lh.bin_key = ((u64)x0 << 40) | ((u64)p << 32) | ((u64)lh.t << 20) | q0 | ((u64)q1 << 5) | ((u64)i0 << 10) | ((u64)i1 << 15);
                    out.push_back(lh);
                }
            }
            return out;
        };
        struct SideIdx {
            vector<LoadedH> h;
            struct XP { u16 x, p; u32 bin_lo, bin_hi; };
            struct Bin { u16 t, q0, q1, i0, i1; u32 lo, hi; };
            vector<XP> xp; vector<Bin> bins;
            void build(vector<LoadedH> &&in) {
                h = std::move(in);
                sort(h.begin(), h.end(), [](const auto &a, const auto &b) { return a.bin_key < b.bin_key; });
                xp.clear(); bins.clear();
                size_t n = h.size(), i = 0;
                while (i < n) {
                    u64 cx = h[i].xp_key; XP xg{h[i].r[0], h[i].p, (u32)bins.size(), 0};
                    while (i < n && h[i].xp_key == cx) {
                        u64 cb = h[i].bin_key; u32 lo = (u32)i;
                        while (i < n && h[i].bin_key == cb) i++;
                        bins.push_back({h[lo].t, h[lo].q0, h[lo].q1, h[lo].i0, h[lo].i1, lo, (u32)i});
                    }
                    xg.bin_hi = (u32)bins.size(); xp.push_back(xg);
                }
            }
        };
        vector<array<int, 3>> buckets;
        for (int a = 1; a < N_H; a++) for (int e = 0; e <= 28; e++) {
            if (!(top_num[a][e][0] + top_num[a][e][1])) continue;
            for (int ph = 0; ph < 2; ph++) {
                int ab = N_H - a, eb = (ph == 0 ? 27 : 28) - (a - e);
                if (eb >= 0 && eb <= 28 && ab - eb >= 0 && ab - eb <= 28 && bot_num[ab][eb])
                    buckets.push_back({a, e, ph});
            }
        }
        atomic<u64> tot_pairs{0}, tot_pk{0}, tot_box{0}, tot_t01{0}, tot_filt{0};
        const __m512i vmask = _mm512_set1_epi64((long long)MASK64);
        #pragma omp parallel for num_threads(5) schedule(dynamic, 1)
        for (size_t bi_ = 0; bi_ < buckets.size(); bi_++) {
            int A_top = buckets[bi_][0], E_top = buckets[bi_][1], ph = buckets[bi_][2];
            int A_bot = N_H - A_top, E_bot = (ph == 0 ? 27 : 28) - (A_top - E_top);
            SideIdx L, R;
            L.build(load(A_top, E_top, ht, true));
            R.build(load(A_bot, E_bot, hb, false));
            if (L.xp.empty() || R.xp.empty()) continue;
            struct HistRec { u64 mask = 0; i8 slack[4] = {-1, -1, -1, -1}; vector<ScoredHalf> members; };
            vector<HistRec> GH(L.bins.size() * SLOTS), HH(R.bins.size() * SLOTS);
            struct Job { u32 kl, kr; i8 sl[4]; };
            vector<Job> jobs;
            bool top_is_E = (ph == 0);
            u64 lp = 0;
            for (size_t a = 0; a < L.xp.size(); a++) {
                u16 x = L.xp[a].x; int pa = L.xp[a].p;
                for (size_t b = 0; b < R.xp.size(); b++) {
                    u16 y = R.xp[b].x; int cost = pa + R.xp[b].p - PC11[x & y];
                    if (cost > P_MAX) continue;
                    struct Proj { u32 bidx; u8 qE, qO, sE, sO; u64 field; u32 cnt; };
                    thread_local vector<Proj> pl, pr; pl.clear(); pr.clear();
                    for (u32 bi = L.xp[a].bin_lo; bi < L.xp[a].bin_hi; bi++) {
                        const auto &bn = L.bins[bi];
                        u16 add = y & bn.t, g = add & ~x, hh = add & x;
                        int q0 = bn.q0 + PC11[g & 0x555], q1 = bn.q1 + PC11[g & 0xAAA];
                        int i0 = bn.i0 + PC11[hh & 0x555], i1 = bn.i1 + PC11[hh & 0xAAA];
                        int qE = top_is_E ? q0 : q1, qO = top_is_E ? q1 : q0, iE = top_is_E ? i0 : i1, iO = top_is_E ? i1 : i0;
                        if (iE > 13 || iO > 14) continue;
                        u64 poss = (~(u64)x & (add | ((~(u64)bn.t & FW) & (((u64)x << 1) | ((u64)x >> 1))))) & (u64)FW;
                        u64 fd = (u64)x | (((u64)FW - x) << 11) | (poss << 22) | ((u64)(x & add) << 33) | ((u64)(x & ~add) << 44);
                        pl.push_back({bi, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
                    }
                    if (pl.empty()) continue;
                    for (u32 bj = R.xp[b].bin_lo; bj < R.xp[b].bin_hi; bj++) {
                        const auto &bn = R.bins[bj];
                        u16 add = x & bn.t, g = add & ~y, hh = add & y;
                        int q0 = bn.q0 + PC11[g & 0x555], q1 = bn.q1 + PC11[g & 0xAAA];
                        int i0 = bn.i0 + PC11[hh & 0x555], i1 = bn.i1 + PC11[hh & 0xAAA];
                        int qE = !top_is_E ? q0 : q1, qO = !top_is_E ? q1 : q0, iE = !top_is_E ? i0 : i1, iO = !top_is_E ? i1 : i0;
                        if (iE > 13 || iO > 14) continue;
                        u64 poss = (~(u64)y & (add | ((~(u64)bn.t & FW) & (((u64)y << 1) | ((u64)y >> 1))))) & (u64)FW;
                        u64 fd = (u64)y | (((u64)FW - y) << 11) | (poss << 22) | ((u64)(y & add) << 33) | ((u64)(y & ~add) << 44);
                        pr.push_back({bj, (u8)qE, (u8)qO, (u8)(13 - iE), (u8)(14 - iO), fd, bn.hi - bn.lo});
                    }
                    if (pr.empty()) continue;
                    for (const auto &pa_ : pl) for (const auto &pb_ : pr) {
                        int qe = pa_.qE + pb_.qE - 4; if (qe < 0) continue;
                        int qo = pa_.qO + pb_.qO - 5; if (qo < 0) continue;
                        int se = pa_.sE + pb_.sE - 13; if (se < 0) continue;
                        int so = pa_.sO + pb_.sO - 14; if (so < 0) continue;
                        int slot = (se > 0 ? 1 : 0) | (so > 0 ? 2 : 0) | (qe > 0 ? 4 : 0) | (qo > 0 ? 8 : 0);
                        u32 kl = pa_.bidx * SLOTS + slot, kr = pb_.bidx * SLOTS + slot;
                        auto &gl = GH[kl]; gl.mask |= pb_.field;
                        gl.slack[0] = max(gl.slack[0], (i8)qe); gl.slack[1] = max(gl.slack[1], (i8)qo);
                        gl.slack[2] = max(gl.slack[2], (i8)se); gl.slack[3] = max(gl.slack[3], (i8)so);
                        auto &gr = HH[kr]; gr.mask |= pa_.field;
                        gr.slack[0] = max(gr.slack[0], (i8)qe); gr.slack[1] = max(gr.slack[1], (i8)qo);
                        gr.slack[2] = max(gr.slack[2], (i8)se); gr.slack[3] = max(gr.slack[3], (i8)so);
                        jobs.push_back({kl, kr, {(i8)qe, (i8)qo, (i8)se, (i8)so}});
                        lp += (u64)pa_.cnt * pb_.cnt;
                    }
                }
            }
            tot_pairs += lp;
            if (jobs.empty()) continue;
            auto score_s = [&](const SideIdx &SI, vector<HistRec> &Hv, int Llen, bool is_top) {
                for (size_t k = 0; k < Hv.size(); k++) {
                    auto &hr = Hv[k]; if (!hr.mask) continue;
                    const auto &bn = SI.bins[k / SLOTS];
                    u16 up0 = (u16)(hr.mask & FW), x0_0 = (u16)((hr.mask >> 22) & FW), i0_0 = (u16)((hr.mask >> 33) & FW), bm0 = (u16)((hr.mask >> 44) & FW);
                    for (u32 hi = bn.lo; hi < bn.hi; hi++) {
                        u64 c1, c2; u32 om;
                        if (score_one_half(SI.h[hi].r, Llen, up0, x0_0, i0_0, bm0, hr.slack, ph == 0, is_top, c1, c2, om))
                            hr.members.push_back({c1, c2, om, hi});
                    }
                }
            };
            score_s(L, GH, ht, true); score_s(R, HH, hb, false);
            TierStats bs;
            u64 lpk = 0, lbx = 0;
            for (const auto &jb : jobs) {
                const auto &ma = GH[jb.kl].members, &mb = HH[jb.kr].members;
                if (ma.empty() || mb.empty()) continue;
                int qe = jb.sl[0], qo = jb.sl[1], se = jb.sl[2], so = jb.sl[3];
                int base1[10] = {2 * qe, 2 * qo, se, so, 2 + se + min(3, so), 3 + so + min(2, se), 10, 8, 4, 5};
                int base2[10] = {2, 1, 5, 2 + se, 2, 2, 3, 2, 5, 3};
                u64 b1 = 0, b2 = 0;
                for (int k = 0; k < 10; k++) { assert(base1[k] <= 31 && base2[k] <= 31); b1 |= (u64)(32 + base1[k]) << (6 * k); b2 |= (u64)(32 + base2[k]) << (6 * k); }
                for (size_t i = 0; i < ma.size(); i++) {
                    u64 rem1 = b1 - ma[i].ch1, rem2 = b2 - ma[i].ch2; u32 ora = ma[i].orm;
                    const auto &uh = L.h[ma[i].id];
                    for (size_t j = 0; j < mb.size(); j++) {
                        if (((rem1 - mb[j].ch1) & MASK64) == MASK64 &&
                            (ora | mb[j].orm) == REQ_ALL30 &&
                            ((rem2 - mb[j].ch2) & MASK64) == MASK64) {
                            lpk++;
                            const auto &lh = R.h[mb[j].id];
                            if (req_empty && !((uh.ec | lh.ec) & 0x80)) continue;
                            if ((uh.col_or | lh.col_or) != (u16)occ_mask) continue;
                            if (uh.r[0] == 0 && lh.r[0] == 0) continue;
                            if (uh.r[0] == 0 && !(uh.r[1] & lh.r[0])) continue;
                            if (lh.r[0] == 0 && !(lh.r[1] & uh.r[0])) continue;
                            u16 end_b = lh.r[hb - 1], end_u = uh.r[ht - 1];
                            if (sym_em && (end_b > rv[end_b] || (end_b == rv[end_b] && end_u > rv[end_u]))) continue;
                            u16 rows[12];
                            for (int k = 0; k < ht; k++) rows[k] = uh.r[ht - 1 - k];
                            for (int k = 0; k < hb; k++) rows[ht + k] = lh.r[k];
                            u16 ov_all = 0; int ptot = 0;
                            for (int rr = 0; rr < H; rr++) { u16 x_ = rows[rr], ab_ = rr ? rows[rr - 1] : 0; ptot += RUN11[x_] + PC11[x_ & ~ab_]; ov_all |= (u16)((x_ >> 1) & (x_ << 1) & em); }
                            if (ov_all != em || ptot > P_MAX) continue;
                            lbx++;
                            test_H_avx256(rows, W, H, bs);
                        }
                    }
                }
            }
            tot_pk += lpk; tot_box += lbx; tot_t01 += bs.tier01; tot_filt += bs.filt;
            if (bs.found.load()) { tot_stats.found = true; tot_stats.witness = bs.witness; }
        }
        tot_stats.pairs += tot_pairs; tot_stats.packed += tot_pk; tot_stats.box += tot_box;
        tot_stats.tier01 += tot_t01; tot_stats.filt += tot_filt;
        fprintf(stderr, "DONE %dx%d em=0x%03x [%s]: pairs=%llu pk=%llu box=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
                W, H, em, req_empty ? "er>=1" : "er>=0", (unsigned long long)tot_pairs.load(), (unsigned long long)tot_pk.load(),
                (unsigned long long)tot_box.load(), (unsigned long long)tot_t01.load(),
                (unsigned long long)tot_filt.load(), (int)tot_stats.found.load(), omp_get_wtime() - t0);
        fflush(stderr);
    }
};

int main(int argc, char **argv) {
    init_globals(); init_avx_geom();
    // Positive control on WALK48
    {
        int x = 0, y = 0, px[N_LEN], py[N_LEN]; px[0] = 0; py[0] = 0;
        for (int i = 0; i < N_LEN - 1; i++) {
            char m = WALK48[i]; if (m == 'U') y++; else if (m == 'D') y--; else if (m == 'L') x--; else x++;
            px[i + 1] = x; py[i + 1] = y;
        }
        int minx = 999, maxx = -999, miny = 999, maxy = -999;
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            minx = min(minx, px[i]); maxx = max(maxx, px[i]); miny = min(miny, py[i]); maxy = max(maxy, py[i]);
        }
        int W = maxx - minx + 1, H = maxy - miny + 1, nr = max(W, H), nc = min(W, H);
        u16 hrows[20] = {};
        for (int i = 0; i < N_LEN; i++) if (S100A[i] == 'H') {
            int rx = px[i] - minx, ry = py[i] - miny;
            hrows[(W > H) ? rx : ry] |= 1u << ((W > H) ? ry : rx);
        }
        TierStats ds;
        test_H_avx256(hrows, nc, nr, ds, true, 48);
        assert(ds.found.load() && verify_walk(ds.witness.c_str()) == 48);
        fprintf(stderr, "Self-test WALK48 PASSED on W=10..11 SeamStore+AVX engine.\n");
    }
    auto rev_w = [](u16 m, int W) -> u16 { return (u16)(REV11[m] >> (11 - W)); };
    auto max_area = [](int W, int H, u16 em, int max_er, int min_er_rows) -> int {
        vector<int> ws; int cur = 0;
        for (int c = 0; c < W; c++) { if ((em >> c) & 1) { ws.push_back(cur); cur = 0; } else cur++; }
        ws.push_back(cur);
        int e_c = (int)ws.size() - 1, H_ne = H - min_er_rows;
        int bud = H_ne + e_c + max_er - (int)ws.size(); if (bud < 0) return 0;
        sort(ws.rbegin(), ws.rend());
        int mx = 0; for (int wi : ws) mx += wi;
        for (int wi : ws) { int add = min(H_ne - 1, bud); mx += wi * add; bud -= add; }
        return mx;
    };
    int sel = (argc > 1) ? atoi(argv[1]) : 0;
    struct Spec { int W, H; bool req_empty; };
    vector<Spec> specs;
    if (sel == 0 || sel == 1) specs.push_back({10, 11, false});
    if (sel == 0 || sel == 2) specs.push_back({10, 10, true});
    TierStats tot;
    int tot_masks = 0;
    double t_all = omp_get_wtime();
    for (auto sp : specs) {
        int max_er = P_MAX - (sp.W + sp.H), min_er = sp.req_empty ? 1 : 0;
        int mcnt = 0;
        fprintf(stderr, "BOX %dx%d [e_c>=1,s_c>=1,%s] max_er=%d\n", sp.W, sp.H, sp.req_empty ? "er>=1" : "er>=0", max_er);
        for (int em = 1; em < (1 << (sp.W - 1)); em++) {
            if ((em & 1) || (em & (em >> 1))) continue;
            if ((u16)em > rev_w((u16)em, sp.W)) continue;
            if (max_area(sp.W, sp.H, (u16)em, max_er, min_er) < N_H) continue;
            mcnt++; tot_masks++;
            ExactBoxSolver sv;
            sv.run(sp.W, sp.H, (u16)em, sp.req_empty, tot);
        }
        fprintf(stderr, "DONE BOX %dx%d [e_c>=1]: masks=%d\n", sp.W, sp.H, mcnt);
    }
    fprintf(stderr, "ALL 10x11/10x10 EMPTY-COL DONE: masks=%d pairs=%llu box=%llu t01=%llu filt=%llu found=%d dt=%.2fs\n",
            tot_masks, (unsigned long long)tot.pairs, (unsigned long long)tot.box,
            (unsigned long long)tot.tier01, (unsigned long long)tot.filt, (int)tot.found.load(), omp_get_wtime() - t_all);
    return tot.found.load() ? 42 : 0;
}
```

