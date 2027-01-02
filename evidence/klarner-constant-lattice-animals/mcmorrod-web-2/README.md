# Certified Lower Bound for Klarner's Constant via Disjoint 3-Tree Observable Forest, `W14_5x3` Gated Stencil, and Exact Leveled Contraction

## Result

Let $A(n)$ be the number of fixed polyominoes (edge-connected sets of $n$ unit squares in $\mathbb{Z}^2$, up to translation), and let $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ be Klarner's constant. Using pure exact integer and rational arithmetic (`int`, `fractions.Fraction`, and exact `int64`/`uint64` NumPy integer kernels, with zero floating-point literals, names, calls, or operations anywhere in `run.py`), `run.py` certifies the strict lower bound

$$\lambda \ge L = 4.002532523961 = \frac{4002532523961}{1000000000000},$$

paired with the published upper bound $U = 4.5238$ (Vuong Bui, arXiv:2511.00461, 2026). The certified enclosure in `claim.json` is

$$\lambda \in \left[4.002532523961,\; 4.5238\right].$$

Compared against the width-27 twisted-cylinder baseline $C = 4.00253176$ (Barequet–Rote–Shalah 2016; Shalah thesis, Sec. 3.2.4), this increases the certified positive gap $L - C$ from $6.89615 \times 10^{-7}$ in PR `#1331` (`justinehler-3`, $L = 4.002532449615$) to **$7.63961 \times 10^{-7}$** — a **$+10.78\%$ improvement** (`+7.4346e-8`) over PR `#1331`, **$> 12.7\times$** the gap of PR `#1311` (`justinehler-1`, $L = 4.002531820075$), and a strict improvement over the catalog baseline (`4.00253`).

## Dependencies and Attribution

- **PR `#1331` (`justinehler-3`, $L = 4.002532449615$)**: direct base — multi-point generalized collision-bridge fillings, hierarchical observable-class adaptive decoding Tree-LP, exact meet-in-the-middle `int64` transfer DP, canonical 95-type lens table, and exact last-occurrence window pricing.
- **PR `#1323` (`n8butcher-debug-1`)**: $m = 0$ external-contact augmentation correction for the two-sided sparse segment bound and exact ancestry-filtered per-gap offset sets.
- **PR `#1318` (`Pirat91-1`)** and **PR `#1311` (`justinehler-1`)**: two-sided sparse row-transfer segment bound, canonical half-plane $H^+$ conflict normalization, and exact all-span window filtering.
- **PR `#971` (`mrcoven94-17`), PR `#503` (`Nyovelt-1`), PR `#478` (`mrcoven94-2`)**: lifted-cylinder short-change segment transfer, lens descent, connected bridge fillings, and independent-set conflict framework.
- **PR `#400` (`TheBeems-2`)**: packed 4-bit frontier geometry representation used in `geometry(H)`.
- **PR `#1334` (`mcmorrod-web-1`)**: author's prior lower-bound submission (`4.002531824191`), superseded by this entry.
- **Barequet, Rote, and Shalah (ESA 2015 / CACM 2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29–30)**: external width-27 twisted-cylinder lower bound $\limsup_{n \to \infty} c_n^{1/n} \ge C = 4.00253176$.
- **Vuong Bui (arXiv:2511.00461, 2026)**: published upper endpoint $U = 4.5238$.

## Improvements Over PR `#1331`

1. **Disjoint 3-tree observable forest covering all 95 lens types:**
   - Because the witness type is already encoded by the window prefix code, the 95 lens types are partitioned into three disjoint subsets (verified explicitly at runtime), each decoded on its own nested gated observable stencil. Their independent antichain LP certificates add directly: $M = M_A + M_B + M_C$ (zero un-decoded flat types).
   - **Tree A** (`S_A = (0, 3, 4)`): 3-cell stencil `((-1,0),(0,-1),(-1,-1))`, `LVL_BITS_A = (0,1,3)`, `10` candidates, `T_AVG_A = 800`, `BETA_A = 16`.
   - **Tree B** (`S_B = (1, 2, 5, 6)`): 5-cell stencil `((0,-1),(0,1),(-1,0),(-1,-1),(-1,1))`, `LVL_BITS_B = (0,1,2,5)`, `32` candidates, `T_AVG_B = 800`, `BETA_B = 16`.
   - **Tree C** (`S_C = 7..94`): 14-cell `5x3` stencil `W4 < W8 < W10 < W12 < W14` (`LVL_BITS_C = (0,4,8,10,12,14)`), `GATES_C = (0,0,0,12,10,8)`, `ROLL_C = 20`, `509` candidates (`368` base + `141` screened extras including high-weight $|D| > 58$ lenses), `nn_C = [58, 6400, 41526, 146888, 118244]`, `9,519,446` deduplicated entries, `T_AVG_C = 550`, `BETA_C = 14`.
2. **Exact level-by-level `D_gt`-stacked contraction & lossless parent roll-up:**
   - Replaces flat post-MITM matrix multiplication with exact per-level contraction where bits above `LVL_BITS[l]` outside `dgt_wmask` are summed freely and bits inside `dgt_wmask` are stacked for exact disjoint pairing, with 50-bit pre-shifts and explicit overflow checks (`< 2^56`, `N1.T @ N2 < 2^62`, key multiplicity `<= 2`).
   - Class masses $\le \text{tot} \gg 20$ are rolled up to their exact prefix-ancestor class instead of being discarded, with exact total-mass conservation verified for every candidate.
3. **Incremental compaction & parent-sorted `reduceat` integer antichain LP:**
   - Merges duplicate `(node, type)` entries by `max` both incrementally during tree construction (keeping peak RSS low) and before LP solving.
   - Reorders tree nodes top-down by parent so child sums use contiguous `np.add.reduceat`, packs local entry indices into `((wt_arr << 7) * ev + loc)` (guarded at `< 2^55`), and verifies the antichain leaf-sum $\le 1$ invariant on **every single iteration** (`CHECK_EVERY = 1`).
4. **Refined exact DP, cost quantization, and relaxed segment bound:**
   - Layer-by-layer column-branching meet-in-the-middle `int64` DP with downward-rounded cell weight $2^{25} / 8383297 = 4.002534087\dots \ge L$.
   - Finer cost base $a_0 = 2001/2000$ (`G_DEN = 4000`, `G_NUM = 166725`, `scale0 = 10^25`, `N_POWERS = 370000`) verifying $R^{4000} a_0^{166725} < C^{4000}$.
   - Relaxed exact integer supersolution for the $m = 0$-corrected segment bound at $R = 98/25$ (`SEG_RELAX = 25` additional verified monotone sweeps after convergence).
   - **Exact emitted certificate parameters:** `L_win = 890`, `h in [41364, 343473]`, `M_ceil = 213922913` (`53.481M` eq. at `G_DEN = 1000`), `rate = 4144`, `D_bud = 4031633`, `N = 218375460` (`54.594M` eq., down from `60.521M` in `#1331`), verifying $(L/C)^{4000} < (1 + 1/N)^{166725}$ and `L > 4.002532449615` in exact rational arithmetic.

## Independent Self-Checks and Verification

Before certifying the main bound, `run.py` enforces `if not __debug__: raise SystemExit(1)` and runs six independent exact finite checks:
1. Brute-force verification of `conn_dp_mitm_arr` across `obs_pts`, `P_pts`, and both `req_mode` settings.
2. Brute-force verification of `eval_hcand_exact` across all 4 modes (`v`, `0`, `2A`, `2B`), all 3 tree stencils, low test gates, and exact lossless roll-up vs a scalar reference.
3. Exact tree-antichain leaf-sum $\le 1$ invariant test on a 4-level tree.
4. Brute-force verification of `exact_filtered_tail_scaled` and `price_window_exact`.
5. Brute-force verification of the relaxed `W = 5` (`h = 3, K = 2`) $m = 0$-corrected segment bound through `n = 8`.
6. End-to-end wrapped `W = 27` cylinder animal observable-class adaptive decoding test using the `W14_5x3` stencil.

### Reproducing

```bash
python3 -I tools/biology_evidence_check.py --author mcmorrod-web --problem klarner-constant-lattice-animals \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-2/run.py \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-2/claim.json \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-2/README.md

bash tools/biology_run.sh evidence/klarner-constant-lattice-animals/mcmorrod-web-2 \
  problems/klarner-constant-lattice-animals.json
```

## Verification Summary

- **Static & policy check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **Single-CPU Docker sandbox (`bash tools/biology_run.sh evidence/klarner-constant-lattice-animals/mcmorrod-web-2 problems/klarner-constant-lattice-animals.json`, image `lts-biology-run:ba0c7bb96b07`, `--cpus 1 --memory 2g --network none --read-only`)**:
  - `run: exit 0 after 363 s (docker sandbox)` (peak RSS `861,944 KiB`, `~842 MiB`)
  - `certified: the run's interval [4002532523961/1000000000000, 22619/5000] lies inside the claimed [4002532523961/1000000000000, 22619/5000] (exact rational comparison)`
  - `target established: lower bound 4002532523961/1000000000000 > 400253/100000`
- **`python -O` rejection in Docker**: exit `1`.
- **Positive-control tamper test (`L_TEXT = "4.002532523962"` in Docker)**: exit `1` (`RuntimeError: Verification failed: final lower-bound inequality failed`).
- **Files & SHA-256 checksums**:
  - `run.py` (`116,337` bytes): `2d9b4bb6fa82b3d83ac0e7c51b8ad879919c046842ef497b8d12e0f04f1cd515`
  - `claim.json` (`43` bytes): `34d023fe139034b202773c9474554970c8234921e2a05aca7ef6880e4a06edd2`
