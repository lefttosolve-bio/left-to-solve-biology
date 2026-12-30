# Tighter certified upper bound for the uniform random RNA matching constant

Let $M_n$ be the maximum size of a noncrossing matching on an i.i.d. uniform word in $\{A, C, G, U\}$, with allowed base pairs $AU, CG, GU$ (in either order) and minimum hairpin loop length $3$. This certified computation proves:

$$
\frac{43}{125} \le \beta = \lim_{n \to \infty} \frac{\mathbb{E} M_n}{n} < \frac{6491}{16126} \approx 0.402517673323.
$$

This strictly improves the upper endpoint of:
- `arindale-1` (PR `#1433`, commit `684024b`, `7546/18747 ≈ 0.402517736171`) by
  $$\frac{7546}{18747} - \frac{6491}{16126} = \frac{19}{302314122} \approx 6.284854 \times 10^{-8}$$
  (3.650x `#1433`'s improvement over `#1424`), with a smaller denominator (`16126 < 18747`);
- `leoderuelle-1` (PR `#1424`, commit `cc92591`, `1247/3098 ≈ 0.402517753389`) by
  $$\frac{1247}{3098} - \frac{6491}{16126} = \frac{1}{12489587} \approx 8.006670 \times 10^{-8};$$
- `brownjasonlee-1` (PR `#1350`, commit `59f94bd3`, `2302/5719 ≈ 0.402517922714`) by
  $$\frac{2302}{5719} - \frac{6491}{16126} = \frac{23}{92224594} \approx 2.493912 \times 10^{-7}.$$

The lower endpoint `43/125 = 0.344` is inherited unchanged from `brownjasonlee-1` (`#1350`).

## Mathematical improvements (zero extra witness bytes)

All witness tables (`DATA`, `KEEP`, `RETAIN`, `RETAIN_GU`), grammar, automaton, matrix supersolution check, degree-7 Taylor lower bound, and lower-bound drift check are inherited directly from `arindale-1` (`#1433`) / `leoderuelle-1` (`#1424`). Two new strictly sound savings are added to the downward-rounded competing-chain credit:

1. **Extended `count(False)` horizon (`k = 1..109` vs `k = 1..100` in `#1433`).**
   Evaluating the inherited `both_last` / `bjl` overlap savings over child indices `k = 101..109` (still strictly within `KMAX = 110`, with `d <= 16` where `d > 16` contributes zero) adds:
   `+4,085,823,153,270,286,070,171,558`.

2. **`L2_new` earlier-left-dot family (482 bases) with exact product-language restriction.**
   In `#1433`, a both-sided-dot base `B = p D_L C D_R q` (`|D_L| >= 1`, `|D_R| >= 0`, `|D_L| + |D_R| <= 3`) is only eligible if the rightmost left dot `D_L[-1]` can pair with `q`. The new `L2_new` family collects exactly the 482 bases strictly excluded from `#1433` where:
   - `|D_L| >= 2` and `D_L[-1]` cannot pair with `q`;
   - `idx` is the rightmost earlier index in `D_L` such that `x = D_L[idx]` pairs with `q`;
   - writing `D_L = before + (x,) + mid_l`, the alternate chain starts at `A_0 = x mid_l C D_R q` (with `mid_l` non-empty, delaying `delayed = (p,) + before` letters), and `cA_r, tA` is the call destination of `zA` after reading `mid_l` from `starts[(x, q)]`;
   - every return bit in `mask` is accepted both by `tails[tA]` followed by `D_R` (`(mask & ~mA_ok) == 0`) and by `possible[cA_r]` (`(mask & ~possible[cA_r]) == 0`).

   **Soundness (disjointness and intersection restriction):**
   - **(1) Disjoint from `#1433` bases:** every `L2_new` base satisfies `not (P[D_L[-1]] >> q & 1)`, whereas every `#1433` base satisfies `P[D_L[-1]] >> q & 1`.
   - **(2) Pairwise disjoint among `L2_new` bases:** each base is keyed uniquely by `(v, phys_l, z, child, mask, phys_r)` (verified with `require(bkey not in seen_l2)`), conditioned on all `|D_L| + |D_R| + 2` outer letters (denominator `4^(|D_L| + |D_R| + 2)`). Pure-wrapper stripping recovers the unique base `B` for original chains, while descending to the unique actual child `C` recovers the unique parent `B` and depth for alternate chains, matching `#1433`/`#1424`/`#1350`.
   - **(3) Exact product-language restriction (`L(c, m) intersect L(cA_r, m)`):** unlike `#1433` (where `mid_l` is empty and `cA == starts[zA]`), `L2_new` has non-empty `mid_l`, so `cA_r != starts[zA]` in general and `L(c, m)` is not a subset of `L(cA_r, m)`. Rather than counting all parses of `C` in `L(c, m)`, `l2_saving()` runs an exact integer unary product DP over automaton state pairs `(c, cA_r)` for `k = 1..7` (138-bit gap lanes, scale `2^61`, overflow guards `not (v & cut)`, and downward integer shifts), counting only child parses `C` accepted by both `c` and `cA_r` for the same return bit `rb`. Whenever `B` is actual, `A_0 = x mid_l C D_R q` is therefore guaranteed to be accepted by the automaton. This adds:
     `+3,741,812,508,834,098,250,890,240`.

## Certified scalar quantities

- Gross price: `67572424207147681395209934906`
- Removed (savings): `1838875366374428516389627332`
  - `#1433` baseline (`k = 1..100`): `1831047730712324132068565534`
  - Extended `k = 101..109`: `+4085823153270286070171558`
  - `L2_new` (`k = 1..7`, product DP): `+3741812508834098250890240`
- Divisor: `23058430092136939520000000000000` (`2^61 * 10^13`)
- Subtree cost `alpha`: `32866774420386626439410153787/11529215046068469760000000000000`
- Cost bound `c`: `225112383151730921564467944999/57646075230342348800000000000000`
- Degree-7 Taylor lower bound: `t = z * sum_{j=0}^{7} (-c)^j / j!` with `z = 170992489/10^9`
- Strict integer certificate checked by cross-multiplication:
  `UN**6491 * t.numerator**16126 > UD**6491 * t.denominator**16126` (`U = 8124130363/100000000`)
- Matrix verification: `Checked 335746 matrix inequalities`
- Lower-bound drift check: `Uniform drift 25 minimum 17` (`43/125`)

## Bit-exact runtime engineering

`verify()` remains 100% pure-Python exact arbitrary-precision integer arithmetic with zero floating point. All optimizations are bit-exact with `arindale-1` (`#1433`):

- Single-thread BLAS environment defaults (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`) set before importing `numpy` to prevent thread spin-wait inside single-CPU sandboxes.
- Exact `O(1)` `max_cost`, `surround_all`, `alt_max`, `alt_all`, and `next_pairs` pruning in `saving_blocks()` (`delta >= max_cost` collapses to `surround_all`; `-delta >= alt_max` collapses to `alt_all`).
- Exact pure-NumPy 110-layer `Mass` engine (`uint64` native `(N, NL, 4, 4)` lanes, `NL = 29`, `NL_X = 31`, compacted circuit node IDs reducing `l_nn` from `64,586` to `30,049` with a single reused `_z_buf`, in-place loop-`out=` gather-combine, flat BLAS `dgemm` in `_mm_R_sh`, sorted `unique`/`reduceat` scatter, transpose-free chunked `prev_lo`/`prev_hi`, and `stack3` chunk-256 3-Karatsuba `float64` convolutions). Every `float64` intermediate is strictly below `2^53` (proven bounds and runtime `require` checks):
  - `_mm_L_sh` (`sh = 16`): `w < 2^43` (`22+21`), `L < 2^27` (`14+13`), max 4-term sum `< 2^38 << 2^53`;
  - `_mm_L_sh` (`sh = 44`, `prefix @ L[p]`): `w < 2^56` (`28+28`), `L < 2^27` (`14+13`), max 4-term sum `< 2^44 << 2^53`;
  - `_mm_R_sh`: `v < 2^56` (`28+28`), `R < 2^30` (`15+15`), max 4-term sum `< 2^45 << 2^53`;
  - 3-Karatsuba convolution: `a < 2^43` (`21+22`), `b < 2^39` (`21+18`), max 116-term sum `< 2^50.62 << 2^53` (runtime asserted `< 2^51`).
- Vectorized double-buffered `lower()` drift loop (bit-exact `Uniform drift 25 minimum 17`).

## Verification and reproduction

All checks run inside the repository sandbox image `lts-biology-run:ba0c7bb96b07` (Python 3.12, NumPy 2.2.6, 1 CPU, 2 GB RAM, no network):

```bash
python3 -I run.py
```

Expected final stdout line:

```json
{"interval": ["43/125", "6491/16126"]}
```

- `run.py`: `481,213` bytes, SHA-256 `1f68ee468d244cfda3f7c2af4f44943303740d26d64a0c89eab4944649966480`
- `claim.json`: `39` bytes, SHA-256 `671a99171d9dbd202c4157877e1ccf75e53b5b894cde7dfe69f603f4c4e4e071`
- Gate 1 (`tools/biology_evidence_check.py`): `OK: ready for its check`
- Gate 2 (`tools/biology_run.sh` in Docker `lts-biology-run:ba0c7bb96b07`): `exit 0 after 505 s`; `certified: the run's interval [43/125, 6491/16126] lies inside the claimed [43/125, 6491/16126] (exact rational comparison)`; `target established: lower bound 43/125 > 3/10; upper bound 6491/16126 < 49/100` (host peak RSS `1,509,292 KiB` = `1.439 GiB`, under the 2 GB limit; host wall time `541.2 s` before adding single-thread BLAS defaults).
- Gate 3 (`python3 -O -I /work/run.py` in Docker): `exit 1` (refuses `-O`).
- Gate 4 (tamper tests in Docker):
  - Upper certificate (`QN = 6490, QD = 16126` against exact Gate 2 `alpha`): `6491/16126` accepted, `6490/16126` rejected.
  - Lower drift (`m = 35000`): rejected with `ArithmeticError: Lower drift` (`Drift 40 -1062`).
  - Lower claim guard (`main()` `require(lo == Fraction(43, 125))` on `34401/100000`): rejected with `ArithmeticError`.

## Credits and references

- `arindale-1` (PR `#1433`, commit `684024b`) — tightened Farey upper certificate `7546/18747`, baseline grammar/witness/engine.
- `leoderuelle-1` (PR `#1424`, commit `cc92591`) — both-sided-dot base family and scalar computation.
- `brownjasonlee-1` (PR `#1350`, commit `59f94bd3`) — two-chain disjoint saving framework and standalone lower bound `43/125`.
- `Moishepinto-1` (PR `#1337`, commit `fb0bff9e`) and `justinehler-1` (PR `#1313`) — upstream grammar, tables, witness, and matrix engine.
- Prior `mcmorrod-web` PRs `#1296`, `#1276`, `#1254`; `mrcoven94-21` (`#966`); `kernl` (`#139`).
- Clote, Kranakis, Krizanc & Stacho (2007), *Discrete Appl. Math.* 155.
- Builds-on: `#1433`, `arindale-1`, `#1424`, `leoderuelle-1`, `#1350`, `brownjasonlee-1`, `#1337`, `Moishepinto-1`, `#1313`, `justinehler-1`.
