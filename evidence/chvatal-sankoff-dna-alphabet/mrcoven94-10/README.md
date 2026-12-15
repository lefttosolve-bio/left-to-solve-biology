# Two-stage on-the-fly reprojection and packed exact verification for the four-letter Chvátal–Sankoff constant

Let $X, Y$ be independent infinite streams of independent uniform symbols in $\{0, 1, 2, 3\}$, and write $L_n$ for the length of a longest common subsequence (LCS) of their first $n$ symbols. Concatenation across deterministic block boundaries makes $\mathbb{E}[L_n]$ superadditive and bounded above by $n$, so Fekete's lemma guarantees the existence of the four-letter Chvátal–Sankoff constant $\gamma_4 = \lim_{n \to \infty} \mathbb{E}[L_n]/n$.

The standalone verifier `run.py` proves, using strictly exact integer and rational (`fractions.Fraction`) arithmetic with zero floating-point operations and zero `/` division operators anywhere in its AST:

$$\frac{312677}{500000} \le \gamma_4 < \frac{61}{90},$$

reported as the closed JSON interval `{"interval": ["312677/500000", "61/90"]}` ($0.625354 \le \gamma_4 \le 0.677777\ldots$).

## Summary of improvements over `#723 (mrcoven94-9)`

The certified lower bound $312677/500000 = 0.625354$ advances the prior record `#723 (mrcoven94-9)` ($12500339/20000000 = 0.62501695$) by **$+0.00033705$** ($+6741/20000000$), achieved by expanding the finite controlled-corner state space by $+32.3\%$ (from $24{,}900{,}232$ to $32{,}944{,}760$ states) and broadening unbalanced reprojection to all legal interior omissions through offset $3$ (and two-candidate balanced projections through offset $2$), while simultaneously **reducing Linux peak RSS by $145.84\text{ MiB}$** (from $888.09\text{ MiB}$ to $742.25\text{ MiB}$, with Docker cgroup `memory.peak = 733.33 MiB` and `0` swap) via five exact storage and algorithmic redesigns:

1. **Zero-`extra`-pool two-stage on-the-fly reprojection (`r1` + `r2`):** Instead of materializing tens of millions of alternative transitions in a large side pool, `edges_fast` records only a 4-bit primary-miss nibble mask (`mmask`, $12.52\text{ MiB}$) per unbalanced state. Missed slots are upgraded in-place against the live 10-bit potential `v_10` at warm sweep `4` (`r1`: opposite-arm oldest-entry truncation `small`) and warm sweep `8` (`r2`: legal one-entry omissions at offsets $1, 2, 3$ on both arms satisfying $d_j + d_{j+1} \le 1$, reconstructed directly from `Compact.decode_range()` without re-normalizing the primary miss).
2. **13-byte packed transition rows (`pack13_write` / `eval13_sum`):** Since $n = 32{,}944{,}760 < 2^{25}$ and each action's four-symbol gain sum lies in $\{0, 1, 2, 3, 4\}$, four 25-bit target row indices plus the 3-bit gain sum fit into $103$ of $104$ bits (`uint64 + uint32 + uint8`), cutting transition storage from $17\text{ B/row}$ to $13\text{ B/row}$ ($-151\text{ MiB}$ across $39{,}632{,}262$ actions).
3. **10-bit packed warm-start potential (`v_10`) and direct widening:** Using `unit10 = 160` and `charge10 = 100` (exact $5/8 = 0.625$ drift ratio, maximum potential $< 1024$ with zero clipping) packs $v$ into $1.25\text{ B/state}$ ($39.27\text{ MiB}$, accelerated by a 4 KiB L1-resident lookup table `HI10_LUT`). Collapsing balanced states directly in `v_10` and `mremap`-shrinking `b_buf` by $83\text{ MiB}$ before widening `v_10 * 62500` directly to `int32` ($U = 160 \times 62{,}500 = 10{,}000{,}000$ exact) eliminates the 16-bit potential stage completely.
4. **In-place two-candidate balanced projection (`build_proj_inplace`):** Evaluates both oldest-entry truncation ($\text{off} = 1$) and legal second-oldest omission ($\text{off} = 2$) against `v_10`, writing the winning balanced index ($< m$) directly over `db.tags[m:n]` ($0\text{ MiB}$ peak overhead), then shifting in-place and `mremap`-shrinking `db.tags` into `proj` while freeing `db._arena`, `transform`, and `pcm`.
5. **Compact tables and zero-`brk` `mmap` arenas:** Storing `transform` as `uint16` (restoring length-8 bit 16 via `y & 0x10000`), `pm`/`pcm` as `uint8`, packing `db.{ptr, info, gstarts, mmask}` into one $> 32\text{ MiB}$ `mmap` arena (`div = 7`), sizing large dictionary buffers strictly above Linux `glibc`'s $32\text{ MiB}$ `M_MMAP_THRESHOLD` with `mremap` shrinking, keeping chunk temporaries L2-cache-sized, and running `compute()` prior to `local_checks()`, `extra_local_checks()`, and `upper()` keeps `[heap]` (`brk`) near $14\text{ MiB}$ throughout.

For reference only (never used inside the proof): the [problem statement](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet) cites the benchmark lower bound $0.625620068$ and strict upper threshold $0.678861544257$, while `#634 (mrcoven94-4)` supplies the tighter standalone upper bound $401/596$.

---

## Corner-score invariant and lower-bound process

Read the two independent infinite streams $X, Y$ adaptively: at each step, choose which stream to read before observing its next symbol, and append that symbol to the read prefix. Conditional on the entire past transcript and any past-determined relabeling of $\{0, 1, 2, 3\}$, the newly revealed symbol is uniform on $\{0, 1, 2, 3\}$. Write $F(i, j)$ for the true LCS score of the read prefixes of lengths $i$ and $j$. We maintain a guaranteed corner score $k \le F(i, j)$, starting at $(0, 0)$ with $k = 0$.

An arm for the first prefix stores letters $x_0, \dots, x_{a-1}$ at strictly decreasing physical positions $i \ge t_0 > \cdots > t_{a-1} \ge 1$ together with drop bits $d_0, \dots, d_{a-1} \in \{0, 1\}$. Setting $S_0 = k$ and $S_{r+1} = S_r - d_r$, the corner-score invariant is:

$$S_0 \le F(i, j), \qquad S_{r+1} \le F(t_r - 1, j) \quad (0 \le r < a),$$

with the transposed inequalities for the second arm. An empty arm imposes no condition beyond $k \le F(i, j)$. Retained positions need not be consecutive or include the newest read letter.

### Crossing update

Suppose the next symbol $c \in \{0, 1, 2, 3\}$ is read from the first stream. Cross the second arm (stored letters $x_r$, drops $d_r$, bounds $S_r$) with $c$ by setting $T_a = S_a$ and computing, from oldest ($r = a - 1$) to newest ($r = 0$):

$$T_r = \max\{S_r,\, T_{r+1},\, S_{r+1} + [c = x_r]\}.$$

By induction on $r$, $T_0 \le F(i+1, j)$ and $T_r \le F(i+1, t_{r-1}-1)$ for $r > 0$: each maximization branch corresponds to ignoring $c$, reusing a shorter opposite prefix, or appending a match at $t_r$ to a witness ending before $t_r$. Writing $g = T_{r+1} - S_{r+1} \in \{0, 1\}$ and $z = \max(d_r, g, [c = x_r]) \in \{0, 1\}$, both the updated drop $T_r - T_{r+1} = z - g$ and the outgoing gain $T_r - S_r = z - d_r$ remain bits. Thus the new corner score is $k + r_*$ with $r_* = T_0 - k \in \{0, 1\}$. We replace the second arm's drops by $T_r - T_{r+1}$ and prepend $(c, r_*)$ to the first arm (restoring the old corner bound $k = (k + r_*) - r_*$ immediately before the new symbol). Reading from the second stream exchanges the two roles.

### Encoding, normalization, and legal interior omissions

Each stored arm has length $a \le H = 8$. Its word code is $4^a + \sum_{r=0}^{a-1} x_r 4^r \in [1, 2 \cdot 4^8)$ (newest symbol in bits `0..1`), and its drop mask is $\sum_{r=0}^{a-1} d_r 2^r \in [0, 2^a)$. A 25-bit lane packs `(word << 8) | drops`; two lanes form an unsigned 64-bit state key (empty lane `256`).

Canonicalization (`key`) scans the first arm newest-to-oldest followed by the second arm, assigning alphabet labels `0, 1, 2, 3` in order of first appearance (completing unused symbols in increasing order) via `order`, `fuse`, and `transform`, and picks the lexicographically smaller 64-bit encoding across the two arm orderings. Because alphabet permutation preserves length, bit 16 of `transform[p, w]` always equals `w & 0x10000`, allowing exact `uint16` storage (`local_checks` verifies all $24 \times (2 \cdot 4^8 - 1)$ entries exhaustively, and `extra_local_checks` checks `key` against the un-swapped two-order reference across deterministic integer test vectors). Every canonicalization carries a single alphabet permutation and optional arm swap; fixing deterministic witnesses keeps the invariant valid in physical coordinates without altering the score.

The table `pm` (`uint8`) records match bitmasks of length $\le 8$, `cross` stores the 8-bit crossed drops and bit-8 gain across all $256^2$ pairs, and `tail` caps an arm at $H = 8$ and strips older-end `1`-drops (which impose only weaker bounds than surviving older entries or empty prefixes). `local_checks` independently rebuilds all $256^2$ crossings from signed DP recurrences and verifies `pm`, `prefix`, `length`, `transform`, `canonical`, `tail`, `upper_tail`, and `common` exhaustively.

**Soundness of legal one-entry omissions (`off = 1, 2, 3`):** Dropping the oldest entry (`off = 1`, `small`) simply truncates the arm and strips newly exposed older-end `1`-drops, strictly relaxing the invariant. Dropping an interior entry at index $j \in \{a - 2, a - 3\}$ (`off = 2, 3`) is permitted whenever $d_j + d_{j+1} \le 1$ (checked via `((dd >> j) & 3) != 3`): merging $d_j$ and $d_{j+1}$ into the bit $d_j + d_{j+1} \in \{0, 1\}$ at the surviving entry $j + 1$ preserves the cumulative drop sum $\sum_{r=0}^{s} d_r$ for every surviving position $s > j$, while leaving all positions $s < j$ untouched. Because merging preserves the total number of `1`-drops while reducing the arm length by $1$, and stripping older-end `1`-drops removes no `0`-drops, every legal omission removes **exactly one `0`-drop** from that arm and therefore deterministically flips the parity of the zero-count difference. Note also that when $d_j = d_{j+1} = 0$ and $x_j = x_{j+1}$, omitting position $j$ yields the exact same `(word, drop)` pair as omitting position $j + 1$, so `reproj_unbal` skips those exact duplicates cleanly.

### Dictionary construction and exact `Compact` lookup

Define the zero count of an arm as $z(x, d) = \operatorname{len}(x) - \operatorname{popcnt}(d)$. A state is **balanced** if both arms have equal zero counts, and **unbalanced** if their zero counts differ by $1$. Starting from the empty pair `((256 << 32) | 256)` with integer weight $2^{27}$, `lower_keys` runs $19$ rounds:

- Rounds $1$–$18$ grow the arm with fewer zeros (both arm orders at balance), accumulate 14-bit log-quantized exact integer weights, sort and compact in-place, and rank by exact integer penalty (`r16_take = 4,400,000` through round 16, `front = 6,800,000` at round 17, `r18_take = 12,900,000` at round 18, breaking cutoff ties by key via exact two-pass 16-bit radix selection `exact_kth_largest_u32`).
- Round $19$ retains all round-18 parents and expands only balanced states along one heuristically chosen arm, keeping all distinct candidates.
- Every state in the final dictionary is verified to satisfy $|z_1 - z_2| \le 1$ and to contain the empty pair. The resulting dictionary has **$n = 32{,}944{,}760$ states**, of which **$m = 6{,}687{,}502$ are balanced** (stored first, indices $[0, m)$, root at row `0`) and **$n_u = 26{,}257{,}258$ are unbalanced** (indices $[m, n)$).

`Compact` (`div = 7`) partitions all states by 18-bit group `(first_word | (parity << 17))` and stores within each group the invertible 32-bit multiplicative tag `((d_1 << 25) | lane_2) * 2654435761 mod 2^32` (valid because `d_1 < 128` after trailing-`1` stripping, verified by `check(d.max() < 128)`). Multiplying `tags[i:j]` by the modular inverse `INV = pow(2654435761, -1, 2^32)` together with `gstarts` reconstructs `(x, d, y, e)` exactly on demand (`decode_range`) without keeping the $251\text{ MiB}$ 64-bit `keys` array during graph construction. Each group of size $s$ uses $w = 1 + \lfloor s / 7 \rfloor$ buckets (`ptr` packs the 25-bit start and 7-bit width `< 128`), searched exactly by descending power-of-two steps (`8, 4, 2, 1`) with 8 sentinel tags (`0xFFFFFFFF`).

### Two-stage reprojection, action collapse, and exact drift certification

1. **Fast initial graph (`edges_fast`)**: For each unbalanced state ($i \in [m, n)$), we store the single action extending the fewer-zero arm into `u_buf` ($13\text{ B/row}$); for each balanced state ($i \in [0, m)$), we store both arm-extension actions into `b_buf` ($2m \times 13\text{ B}$). Primary hits are looked up first; misses fall back to `small` (plus heuristic second-oldest omission for balanced states) and, if still absent, iteratively shorten the heavier arm until hitting the dictionary (which always terminates because total length decreases strictly and the empty pair is present). For unbalanced rows, the 4-bit primary-miss mask is packed into `mmask` (`0.5 B/row`). Every row target is verified to lie in $[0, n)$ and every gain sum in $[0, 4]$.
2. **Warm `v_10` sweeps and on-the-fly reprojection (`r1`, `r2`)**: Initialize `v_10` with `estimate_raw * 25` (`unit10 = 160, charge10 = 100`). Run $4$ Gauss–Seidel sweeps in `v_10` (with on-the-fly `small` balanced projection on sweep `3`), then run `reproj_unbal(..., max_off=1, skip_s0_off1=True)` (`r1`) to upgrade missed unbalanced slots by comparing the opposite-arm `small` target under `v_10`. Run $4$ more `v_10` sweeps (on-the-fly projection on sweep `7`), then run `reproj_unbal(..., max_off=3, skip_s0_off1=False)` (`r2`) to compare all legal omissions at `off = 1, 2, 3` on both eligible arms under `v_10` and retain the highest-potential legal target. Every replacement is strictly a legal projection of the same post-crossing state, preserving the already-stored gain sum.
3. **In-place balanced projection and collapse**: `build_proj_inplace` compares `off = 1` (`small`) and legal `off = 2` deletions of the longer-zero arm for every unbalanced state against `v_10`, writing the winning balanced index $< m$ directly into `db.tags[m:n]`, frees `db._arena`, `transform`, and `pcm`, shifts `db.tags[m:n]` to `db.tags[0:nu]`, and shrinks it to `proj`. Four further `v_10` sweeps run with `proj` active; on sweep `3`, each balanced state keeps its higher-scoring read order and `b_buf` compacts and `mremap`-shrinks from $2m \times 13\text{ B}$ to $m \times 13\text{ B}$.
4. **High-precision `int32` refinement and frozen `int64` acceptance**: Widen `v_10 * 62500` directly into `int32` (`unit = U = 10,000,000`, `charge = 6,253,550`) and run $18$ sweeps (checking `|v| <= 300,000,000` at every step so all 4-term sums plus `2U * gains <= 8U` stay strictly within signed 32-bit range). On the final acceptance pass (`it == 18`), freeze the entire potential `v` completely, evaluate every action sum $Q(s, a) = 2U \sum_{c=0}^{3} r_c + \sum_{c=0}^{3} V(t_c)$ in **signed 64-bit integers**, record balanced action sums exactly in `fixed`, take `max(Q_unbal, fixed[proj])` for unbalanced rows, and verify by exact cross-multiplication:

$$\min_{s \in [0, n)} \bigl(\max_a Q(s, a) - 4 V(s)\bigr) \cdot q_{\mathrm{LO}} \ge 4 U \cdot p_{\mathrm{LO}}, \qquad \frac{p_{\mathrm{LO}}}{q_{\mathrm{LO}}} = \frac{312677}{500000}.$$

On the frozen pass, the exact drift numerator lies in **$[25{,}014{,}185,\; 25{,}014{,}671]$ over $4U = 40{,}000{,}000$** ($[0.625354625, 0.625366775]$), exceeding $4U \cdot 312677 / 500000 = 25{,}014{,}160$ with exact integer slack $+25$.

### From single-step drift to $\gamma_4 \ge 312677/500000$ (paired-block Fekete argument)

Because the maximizing action at each state (including whether to apply the preliminary balanced projection `proj` and which read order to take afterward) depends only on the present state before the next symbol is revealed, conditional uniformity of the next symbol yields $\mathbb{E}[2U r_* + V(s') - V(s) \mid \text{past}] \ge U \ell$ with $\ell = 312677/500000$. Running $t$ steps from the empty root yields read lengths $A + B = t$ and guaranteed corner score $M \le F(A, B)$ satisfying, by telescoping,

$$2\mathbb{E}[M] \ge t \ell - \frac{\max V - \min V}{U}.$$

Pairing each block with an independent role-reversed block (consuming unread uniform tails) gives mean read length $t$ on both streams and mean guaranteed score $2\mathbb{E}[M]$. Concatenating $b$ independent pairs inside prefix length $n = \lceil b(t + \varepsilon) \rceil$ and applying the law of large numbers (discarding score $\le 2bt$ on the vanishing-probability overrun event) yields $\gamma_4 \ge 2\mathbb{E}[M] / (t + \varepsilon)$; letting $\varepsilon \downarrow 0$ and $t \to \infty$ proves $\gamma_4 \ge \ell = 312677/500000$ without any stationarity assumption.

Note also that for the final retained action set alone, any replacement potential $W$ attains minimum drift at most the observed maximum drift $25{,}014{,}671 / 40{,}000{,}000 = 0.625366775$ (evaluating at a state maximizing $W(s) - V(s)$); further progress therefore requires larger state spaces or richer policies rather than more potential sweeps on this graph.

---

## Upper certificate by weighted backtracking (`gamma_4 < 61/90`)

After freeing the lower-bound arrays, `run.py` rebuilds the shared tables, executes `study()`, `local_checks()`, and `extra_local_checks()`, and runs `upper()` to independently verify $\gamma_4 < 61/90$ from the embedded 90,061-state symmetric cover `COVER` (XZ-compressed Base85 encoding strictly state-key differences and 807,406 position-selection masks — no row prices or executable code).

Prepending two `0`s to each word yields $F(n+2, n+2) = L_n + 2$. Backtracking from $(n+2, n+2)$ to the anchor $(2, 2)$ splits mass equally on ties where both single deletions preserve the score, discards trailing singles after the last forced match, and tracks lower-bound arms of lengths in $[2, 8]$ (preserving the two newest exact positions via `upper_tail`) with the same crossing recurrence and legal interior omissions (`select` verifies every mask retains bits `0..1`, respects word length, and keeps every merged drop $\le 1$). Using exact triple-shape prices $b = (18937073, 16731275, 16809111, 16731275, 15922344)/10^8$, $T = 339841/100000$, and $D = 10^9$, `certify` checks every quantized price $m_e = \lceil D w_e \rceil$ against exact `Fraction` values, verifies $R v_i - \sum_e m_e v_{t(e)} > 0$ across all 90,061 rows in signed 64-bit integer arithmetic (`row multiplier R = 1,004,540,208`, `minimum batch slack = 156,995`), sets $h = D/R$, $c_r = h b_r$, $A = T/h = T \cdot (R/D)$, checks $A > 1$ and $4 \max_r c_r \le 1$, and verifies by unbounded integer cross-multiplication:

$$A^{8p} \left(\prod_{r=0}^{4} (4 c_r)^{f_r}\right)^{q} > 1, \qquad f = (1, 3, 3, 3, 6),\quad \frac{p}{q} = \frac{61}{90},$$

which implies $8\gamma_4 \log A + \log P \le 0$ and hence $\gamma_4 < 61/90$.

---

## Sources and credit

This submission (`mrcoven94-10`) directly builds upon and credits the entire lineage of prior Left to Solve submissions on `chvatal-sankoff-dna-alphabet`:

- **`#723 (mrcoven94-9)`**, **`#706 (mrcoven94-8)`**, **`#700 (mrcoven94-7)`**, **`#694 (mrcoven94-6)`**, **`#658 (mrcoven94-5)`**, **`#634 (mrcoven94-4)`**, **`#602`**, **`#569`**, **`#556 (mrcoven94-3)`**, **`#514 (mrcoven94-2)`**, **`#424 (mrcoven94-1)`**, and **`#412 (mrcoven94-1)`** — providing the controlled-corner invariant, balanced final-round dictionary expansion, `Compact` hash-bucket layout, paired-block Fekete argument, symmetric 90,061-row weighted backtracking upper cover, shared tables, and exact acceptance structure.
- **`#573 (nerd27dk-1)`**, **`#516`**, **`#511`**, **`#431`**, **`#401`**, and **`#234`** — earlier community advances and certified bounds on this problem.
- **Foundational and modern literature:** Chvátal–Sankoff (1975), Dančík–Paterson (1995), Kiwi–Loebl–Matoušek (2005), Lueker (2009), Heineman et al. (2024), Frazier (2024/2026), and Kirschenman (2026).

---

## Offline verification

Run in the directory containing `{run.py, claim.json, README.md}` (mounting **only** `run.py` read-only):

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges -v "$PWD/run.py:/work/run.py:ro" \
  -w /work lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

Only `run.py` is mounted; Python 3.12 and NumPy in the image suffice, single-threaded BLAS/OpenMP variables are pinned before importing NumPy, and `-O` / `-OO` are rejected at module startup (`if not __debug__: raise SystemExit(1)`) with exit status `1` and `0` bytes of output. Diagnostics go to stderr; stdout contains exactly 41 bytes matching `claim.json` byte-for-byte:

```json
{"interval": ["312677/500000", "61/90"]}
```

## Offline replay measurements

Two independent full standalone offline Docker replays mounting only `run.py:ro` were executed on `lts-biology-run:ba0c7bb96b07`:

| Metric | Replay Run 1 | Replay Run 2 |
| --- | ---: | ---: |
| Exit status | `0` | `0` |
| Stdout bytes & match to `claim.json` | `41 B` (byte-identical) | `41 B` (byte-identical) |
| Stdout SHA-256 | `cea1dca4f23de44e7964b9c756d503d1680d74fc34f395c8d956faf1facce6df` | `cea1dca4f23de44e7964b9c756d503d1680d74fc34f395c8d956faf1facce6df` |
| Drift numerator over `40,000,000` | `[25,014,185, 25,014,671]` | `[25,014,185, 25,014,671]` |
| Upper row multiplier / min batch slack | `1,004,540,208` / `156,995` | `1,004,540,208` / `156,995` |
| Linux `ru_maxrss` peak | `760,068 KiB` (`742.25 MiB`) | `759,908 KiB` (`742.10 MiB`) |
| Docker cgroup `memory.peak` | `768,954,368 B` (`733.33 MiB`) | `768,729,088 B` (`733.12 MiB`) |
| Docker cgroup `memory.swap.peak` | `0 B` | `0 B` |
| In-container CPU time | `300.591 s` (host loadavg ~21; ~198 s uncontended) | `268.880 s` (host loadavg ~21→easing; ~198 s uncontended) |
| Container wall time | `546.698 s` (host ~55% CPU share) | `364.197 s` (host ~74% CPU share) |

- **Optimization flag checks:** `python -I -O run.py` and `python -I -OO run.py` in the same offline Docker container both exited with code `1` and `0` bytes on stdout and stderr.
- **Static AST audit:** `0` float or complex literals, `0` true-division (`ast.Div` `/`) operators, `0` references to `float`/`complex`/`ctypes`/`eval`/`exec`, imports strictly `['base64', 'fractions', 'gc', 'itertools', 'json', 'lzma', 'numpy', 'os', 'resource', 'sys', 'time']`.
