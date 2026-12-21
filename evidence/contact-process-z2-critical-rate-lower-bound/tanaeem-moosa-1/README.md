# Two-hit flow certificate for the square-lattice contact process (`99673/250000` = `0.398692`)

For the [Left to Solve problem `contact-process-z2-critical-rate-lower-bound`](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound), with site recovery rate $1$ and infection rate $\lambda$ per occupied nearest neighbor on $\mathbb{Z}^2$, this submission certifies the rigorous enclosure

$$
\boxed{\,\frac{99673}{250000} \le \lambda_c(\mathbb{Z}^2) \le 1\,}.
$$

The lower endpoint is **`0.398692`**, improving on:
- [PR #1230 (`mcmorrod-web-2`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1230): `39863/100000` (`0.39863`) by **`+0.000062`** (**12.4×** PR #1230's gain over PR #1227),
- [PR #1227 (`mcmorrod-web-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1227): `3189/8000` (`0.398625`) by **`+0.000067`**,
- [PR #1176 (`CaseyRDolan-1`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1176): `797169/2000000` (`0.3985845`) by **`+0.0001075`**,
- published baseline (Cho 2025, `arXiv:2505.13609`): `0.362` by **`+0.036692`**.

The upper endpoint `1` follows from the standard one-dimensional contact process upper bound.

## Attribution and provenance

This submission builds directly on **`mcmorrod-web-2` (PR #1230)**, **`mcmorrod-web-1` (PR #1227)**, and **`CaseyRDolan-1` (PR #1176)**, keeping the exact same `[-1, 12]^2` window, `3,214,445` nonempty canonical set family, verbatim `PACKED` LZMA deletion-hint table, BiCGStab proposal generator structure, and exact integer verification framework. Upstream geometry and hints trace to `Smart-turtle` #1093, `mrcoven94` #639/#603/#577/#474/#415, `mv2sa` #408, `TheBeems` #369, `ryouiki` #3245, `woud420` #330, #235, #108, and Cho (`arXiv:2505.13609`).

## Exact changes over PR #1230

All exact integer verification invariants are preserved (and strengthened with explicit extra checks):

1. **Exact 2-limb signed accumulation (`BASE_ADJ = 1 << 20`) and `DEN = 1 << 18` (`262144`):**
   - In PR #1230, increasing `DEN` beyond `8192` risked signed `int64` overflow in the adjustment accumulator `adj` (`4 * k * mass * DEN` approach to `2^63`).
   - Here `adj` is split into an exact signed two's-complement two-limb pair `(adj_hi, adj_lo)` with radix `BASE_ADJ = 1 << 20`, `MASK_ADJ = BASE_ADJ - 1`, and `wc = (wc >> 20) * BASE_ADJ + (wc & MASK_ADJ)`.
   - Every chunk of `262144` relaxations verifies `s_max * MASK_ADJ < 2^62`, `max(|w_hi_q|) * s_max < 2^62`, `bl < 2^63`, and `bh_tot = bh + (bl >> 20) + 1 < 2^63` strictly before updating `adj_hi`, `adj_lo`, and normalizing `carry = adj_lo >> 20; adj_hi += carry; adj_lo &= MASK_ADJ`.
   - At the final check, the exact Python integer value is reconstructed as `int(adj_hi[i]) * BASE_ADJ + int(adj_lo[i])`.
   - This eliminates `DEN` overflow completely and lets us raise `DEN` **32×** from `8192` to `262144` (`uint16` `scale`, max value `< 65536` asserted), keeping `h_shift = 43` unchanged (to avoid low-shift rounding bias).

2. **Exact two-hit relaxations on changed columns (`beyond_changed`) and wider pool (`edges >= k - 4`):**
   - For every changed two-group column not omitted by `mono`/`tri`/`four`, with `I_1 = {i}`, `I_2 = J` (arbitrary nonempty mask disjoint from `i`), and `W = X \ (I_1 ∪ I_2)`, every valid `w ∈ W` yields the exact relaxation `(p, X\{w}, W\{w}, X\({w}∪I_1), X\({w}∪I_2))`.
   - The verifier explicitly asserts `parts[2, p] == MAPPING[ids_w]` for every emitted changed cut (verifying `W = X \ (I_1 ∪ I_2)` identically), and uses `ok_base = ok.copy(); ok_base[changed] = False` to prevent duplicate emission.
   - Expanding the standard relaxation filter from `edges >= k - 2` to `edges >= k - 4` brings total available two-hit relaxations from `10,127,742` (PR #1230) to **`22,036,664`**.

3. **Memory- and speed-conscious packing for the 1-CPU / 2 GiB / 600 s sandbox:**
   - Each relaxation `(index, A, B, C, D, scale)` is packed losslessly into 128 bits (`lo, hi` `uint64` pair, `16 B/cut` instead of `22 B/cut`) directly inside `beyond()` (`pack_lh`), with non-overlapping bitfields `lo = A[0:22] | B[22:44] | idx_lo[44:64]` and `hi = C[0:22] | D[22:44] | scale[44:60] | idx_hi[60:64]`, asserting `A,B,C,D < 2^22`, `idx < 2^24`, and `scale < 2^16`. Scale is filled in-place (`hi_e |= sc.astype(U) << 44`) after `weights()`.
   - In the untrusted BiCGStab proposal generator only: `np.add.at` is replaced by chunked (`1048576`) `np.bincount`, a fourth policy-update pass is added (`it in (20, 32, 46, 58)`), and `FAMILY`/`MAPPING`/`lookup`/`fars` are freed immediately after the final `policy_update` at `it == 58` (when `"--dual"` is not passed). In `verify()`, `total_cuts` is computed before freeing `extra[k] = None` per level.

## Verification and measured results

### Official `unshare` sandbox check (`tools/biology_run.sh`)
Run with `BIOLOGY_TIMEOUT=600 BIOLOGY_SANDBOX=unshare` using CPython 3.12.16, `numpy==2.2.6`, 1 CPU:
```
run: exit 0 after 535 s (unshare sandbox)
certified: the run's interval [99673/250000, 1] lies inside the claimed [99673/250000, 1] (exact rational comparison)
target established: lower bound 99673/250000 > 181/500
```
*(Steam Deck Zen 2 1-core; comparable scripts run ~1.8×–2.7× faster in the GitHub Actions Docker runner, well inside the 600 s limit.)*

### Exact witness summary & peak RSS
- **Window / set family:** `[-1, 12]^2`, `3,214,445` nonempty rows, `30,417,875` deletions, `83,557,626` births, `17,781,955` exterior columns, **`22,036,664`** available two-hit relaxations.
- **Exact group counts (at `99673/250000`):** `18,823` single-group, `17,636,544` two-group, `126,554` three-group, `34` four-group (matched identically between `cp_v5_692.py` and packed `cp_v6_692.py`).
- **Exact dual check (`99673/250000 = 0.398692`):** `mass = 151,876,458,787,071`, `sign charge = 33,045`, `max bound = 12,706,417,723,732,970` (**725×** below `2^63`),
  $$
  U = -42{,}438{,}567{,}949{,}982{,}968{,}881 < 0 \qquad (U_{\text{norm}} = -7.361918\times 10^{-5}).
  $$
  This contradicts stationarity at $\lambda = 99673/250000$ with $\rho > 0$; hence $\lambda_c(\mathbb{Z}^2) \ge 99673/250000 = 0.398692$.
- **Peak RSS (measured on identical code path via `cp_v7_posctl.py`):** `rss_after_build_mb = 1662.6 MiB`, `rss_after_search_mb = 1781.4 MiB` (**266.6 MiB** headroom under the 2 GiB Docker sandbox cap).

### Positive control
Raising only `CLAIM` from `0.398692` to `0.398694` (`199347/500000`, `+2e-6`) with the identical code path fails loudly (`EXIT=1`, `AssertionError: assert upper < 0`):
- `sign charge = 32,136`, `upper = +73,266,638,049,083,709,251 > 0` (`U_norm = +6.354868e-5`, estimated threshold `~0.39869307`).

### File digests (SHA-256)
- `run.py` (`499,008` bytes): `0ac27531c0cef69a13a5c48eefe0bbd49d9f1a8698ef5a07df579d8aad8d29e1`
- `claim.json` (`36` bytes): `c209631dcd5b5468c0511d4c69bd3478f2f6d38470c4d509e520ef52856428ab`

*Note:* The docstring of the frozen `run.py` contains a harmless duplicated phrase (`"for the 2 GiB sandbox for the 2 GiB sandbox"`), left untouched to preserve the exact SHA-256 verified by `biology_run.sh` and audited independently.
