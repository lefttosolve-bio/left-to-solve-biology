# Tapered-growth H=10 persistent-arm four-context `(S0, S1, M0, M1)` upper certificate for the four-letter Chvátal–Sankoff constant

This contribution certifies a rigorous exact rational enclosure on the four-letter (DNA alphabet $\Sigma = \{A, C, G, T\}$, $\sigma = 4$) Chvátal–Sankoff constant $\gamma_4 = \lim_{n \to \infty} \mathbb{E}[\mathrm{LCS}(X_n, Y_n)] / n$:

$$\frac{1}{4} \le \gamma_4 \le \frac{33611663887763}{50000000000000} \quad (0.67223327775526), \qquad \text{claimed enclosure: } \left[\frac{1}{4},\, \frac{2689}{4000}\right] \quad (0.67225).$$

This strictly improves on the previous live frontier `#1332` (`mcmorrod-web-1`, `67245827429573/100000000000000 = 0.67245827429573`) by **`-2.249965e-04 (-225.00 ppm)`** (and by **`-2.082743e-04 (-208.27 ppm)`** at the claimed endpoint, which retains a `+16.72 ppm` cross-CPU floating-point cushion for CI reproducibility) and on `#1309` (`justinehler-1`, exact emitted `4202908646879/6250000000000 = 0.67246538350064`, claimed `0.67250`) by **`-2.321057e-04 (-232.11 ppm)`**.

## Attribution and lineage

This work builds directly on the community lineage on `lefttosolve-bio/left-to-solve-biology`:

- **`#1332` (`mcmorrod-web-1`)**: horizon `H = 10` (`F = 1024`) profile window, Fortran-column chunk layout (`to_f_parts`), and cache-interleaved `uSM64` potentials;
- **`Pirat91` (desk note `#21103`)**: independent ablation confirming smooth growth schedules and asymmetric projection tolerances (`TOL_OP` vs `TOL_EX`);
- **`#1309` (`justinehler-1`)**: persistent-arm 4-context `(S0, S1, M0, M1)` backward tie-breaking, disjoint `uint8` encoding for all 4 contexts + match swap parity, chunked escape collection, and damped Gauss-Seidel / SOR proposal polish;
- **`#1301` (`alejossn-1`)**: 3-context `(S0, S1, M)` backward tie-breaking and disjoint `uint8` code spaces for single vs match columns;
- **`#1264` (`dndieje-1`)**: separate strict rational row caps `(RS, RM)` and warm-started exact `int64`/`Fraction` certification;
- **`#1286` (`tanaeem-moosa-2`)**: `DEN_P = 10^9` tie resolution and packed `uint64` gather in untrusted proposal polish;
- **`#1238` (`tanaeem-moosa-1`) & `#1262` (`nvgo555-1`)**: 187 six-letter equality-class tie rules and offline Perron spectral-gradient parameter tuning;
- **`darbybailey-3` (desk candidate `#13171`)**: 3rd-symbol transport lift (`ACT`, `SETS`, `LEVEL`, `RANK`);
- **`#1171` (`mkahugu-4`)**: continuation-context splitting;
- **`#1083` (`Smart-turtle`)**: exchange-compatible tie probabilities;
- **`mrcoven94` (`#634`, `#602`, `#516`, `#412`)**: finite-state profile construction, local crossing/projection verifier, and rational `atanh` logarithm bounds (`upper_scalar`).

## New contributions

1. **Tapered frontier-peeling growth with warm-started `growpower` and 4-context-aligned `BIASES`.**
   Replacing the coarse `n // 4` final jump with a tapered frontier-peeling schedule (shrinking the final three growth ratios to `2.31x -> 1.74x -> 1.47x` up to `N_BASE = 10,000,000`), warm-starting both left and right vectors (`u, v`) in `growpower` via `1M`-chunk `np.bincount`, and aligning the heuristic 4-letter tie `BIASES` (`[304, 51, 52, 145]`) with the 4-context average substantially sharpens state selection across the cover.
2. **Wider projection search, top-2 runner-up `opts` pruning, two-arm simultaneous restriction, and 4-step `proj` chaining.**
   Using asymmetric projection tolerances (`TOL_OP = 22`, `TOL_EX = 160`), deeper `HINT_ITERS = 15` / `SOLVE_ITERS = 11`, keeping the two best distinct runners-up per `(row, col)` in `graph()` (cutting `opts` memory by `~42%` and `solve()` time by `~25%`), adding the sound two-arm simultaneous suffix-1 restriction `(tail[a-1, d], tail[b-1, e])` in `replay()`, and chaining `proj` to depth 4 in `solve()` yields sharper fallback transitions within `1.80 GiB` peak RSS.
3. **Factored L2-cache permutation tables, 2-pass `float32 enlarge()`, `mmap`-backed `SlabBuf`, and two-stage `f32`/`i64` SOR polish.**
   Factoring the 192 MiB `transform` array into 384 KiB of L2-cache-resident 5-letter split tables (`t_hi`, `t_lo`, `t_sm`, exhaustively verified in `local_checks()`), compacting `prefix`/`length`/`pm`/`cross`, running 2-pass `float32 enlarge()` after freeing `(d, c, u, v)`, using a 1-read `uint16` 3-bit Block Bloom filter, storing `opts` and `extra` in duplicate-free `>= 1 MiB` `mmap`-backed `SlabBuf` arrays (so `del opts, extra` immediately returns memory to the kernel via `munmap` before `expand_4ctx()`), keeping `d` packed in `solve()`, and running untrusted two-stage proposal polish (`24` `float32` Gauss-Seidel/SOR sweeps + `2` in-place exact `int64` Gauss-Seidel sweeps folding uniform `[1,1,1,1]` and `[0,0,0,0]` quads directly into dense weights and restoring `parts` bit-for-bit before `certify_4ctx()`) brings all four strict row caps `(rS0, rS1, rM0, rM1)` within `2.466 ppm` inside the 1-CPU / 2-GiB / 600-s Docker sandbox.
4. **Full-scale joint two-sided Perron spectral-gradient optimization of all 390 parameters `(NEW[0..14], T_NUM, Q_S_BITS[0..186], Q_M_BITS[0..186])`.**
   All 15 four-letter equality-shape prices `NEW[0..14]`, the match tilt `T_NUM = 3368399` (vs `#1332`'s `3358380`), and all 374 persistent-arm 4-context binary tie bits `(Q_S_BITS, Q_M_BITS)` (updating `19/374` tie rules relative to `#1332`: `7/187` in `Q_S_BITS` and `12/187` in `Q_M_BITS`, down to `0` improving single or batch flips) were jointly optimized offline via exact two-sided Perron eigenvectors directly on the target `H = 10` lifted automaton (`15,716,042` reachable states).

## Mathematical soundness and $\sigma = 4$ counting criterion derivation

Every run executes all proofs from scratch with assertions enabled (`python -O` exits immediately with code `1`):

1. **Local profile and transport verification (`local_checks`, `check_bias`, `transport`).**
   Verifies the $H = 10$ (`F = 1024`) Dančík–Paterson / Lueker crossing recurrence on all $1024 \times 1024$ pairs, suffix and interior projection monotonicity, factored permutation tables (`t_hi`, `t_lo`, `t_sm`) across all $24$ permutations in $S_4$, prefix/bitmask/length tables, and 3rd-symbol transport tables (`COMPOSE`, `ACT`, `SETS`, `LEVEL`, `RANK`).
2. **Persistent-arm 4-context backward-walk conservation (`sixth_4ctx`, `check_4ctx_backward_walk`).**
   For any padded pair $(X, Y)$ of strings over $\Sigma = \{A, C, G, T\}$ of lengths $(n, n)$ with LCS length $\ell = \mathrm{LCS}(X, Y)$, we assign weights to trimmed LCS alignments (ending at the final match) using a backward walk from $(i, j)$ tracking the four continuation contexts $\tau \in \{S_0, S_1, M_0, M_1\}$ (whether the immediately following backward step was a single step on arm 0, arm 1, or a match retaining persistent arm parity 0 or 1).
   - `sixth_4ctx()` verifies exhaustively on all $4^6 = 4096$ six-letter equality classes (`187` $S_4$-orbits) that `qS[si] + qSo[sj] == DEN_P`, `qSo[si] + qS[sj] == DEN_P`, `qM[si] + qMo[sj] == DEN_P`, `qMo[si] + qM[sj] == DEN_P`, `len(quads) <= 16`, and $S_4$-invariance under adjacent transpositions.
   - `check_4ctx_backward_walk()` verifies `same_arm == (op ^ sw)`, `COMPOSE` swap-parity homomorphism, single/match `ACT` consistency, and exact `fractions.Fraction` conservation `reach(len(X), len(Y), tau) == 1` for all $\tau \in \{0, 1, 2, 3\}$ (and the $(1/2, 1/2)$ mixture over $M_0, M_1$) on 60 deterministic DNA pairs.
3. **Independent zero-float exact integer/rational certification (`certify_4ctx`).**
   `polish_4ctx()` is purely untrusted proposal search and restores `parts` bit-for-bit before returning. `certify_4ctx()`, `upper_scalar()`, `_log_bounds()`, and `_log_piece()` contain zero floating-point operations (independently audited via AST inspection):
   - Verifies `uS0[m] = uS1[m] = uM0[m] = uM1[m] = 0`, `uS0, uS1 >= 0`, `uM0[:m], uM1[:m] >= 1`, and `uS0 + uS1 + uM0 + uM1 <= 2^31 - 1`;
   - Verifies exact rational ceiling equality for integer rate tables `(pS0, pS1, pM0, pM1, pMatch)` at scale $D = 10^9$ and `int64` overflow safety (`4 * pmax * cap < 2^63`, `cap * 10^9 < 2^63`);
   - Verifies every edge target in `[0, m]`, `(d == m) == (code == 255)`, valid code ranges, and exact zero-preservation (`totS0 == 0` wherever `uS0 == 0`, `totS1 == 0` wherever `uS1 == 0`);
   - Computes strict rational row caps $r_{S0}, r_{S1}, r_{M0}, r_{M1}$ strictly exceeding every row ratio by at least $10^{-9}$.
4. **From strict row caps to $\gamma_4$ ($\sigma = 4$ Dančík–Paterson / Lueker bound).**
   Set $R_S = \max(r_{S0}, r_{S1})$, $R_M = \max(r_{M0}, r_{M1})$, $h_S = D / R_S$, $h_M = D / R_M$, four-letter symbol weights $c_q = h_S b_q$ ($q \in \{0, \dots, 14\}$ with $b_q = \mathrm{NEW}[q] / 10^8$), and match fugacity $A = T \cdot h_M / h_S^2$ where $T = \mathrm{T\_NUM} / \mathrm{T\_DEN}$.
   - Because each strict row cap exceeds every exact row ratio and the integer tables round rational rates upward, there exists $\rho \in (0, 1)$ such that the four-context transfer operator satisfies $(A_{\text{op}} u)_\tau(s) \le \rho u_\tau(s)$ at every live state $s$ and $\tau \in \{S_0, S_1, M_0, M_1\}$.
   - Taking $K = 1 / (2(1 - \rho))$ and using $u_{M0}(s), u_{M1}(s) \ge 1$ bounds the total weighted mass of all trimmed histories of any length starting from the root by a constant $C_0 = K u_{\text{root}}$ independent of $n$ (by induction on remaining trimmed length $L \ge 0$).
   - Each character step on a pair $(X_n, Y_n) \in \Sigma^n \times \Sigma^n$ is priced by its 4-letter equality shape $c_{q(t)}$, and omitted post-last-match suffixes satisfy $\sum_{c \in \Sigma} c_{q} \le 4 \max_q c_q \le 1$, so summing over all omitted suffixes contributes a factor $\le 1$ per letter (hence $\le 1$ in total). Hence the unnormalized sum over all $4^{2n}$ pairs satisfies:
     $$\sum_{X_n, Y_n \in \Sigma^n} A^{\mathrm{LCS}(X_n, Y_n)} \prod_{t=1}^{2n} c_{q_t} \le C_0 \implies \mathbb{E}\!\left[A^{\mathrm{LCS}(X_n, Y_n)} \prod_{t=1}^{2n} (4 c_{q_t})\right] \le C_0$$
     under the uniform distribution on $\Sigma^n \times \Sigma^n$ ($\sigma = 4$).
   - Applying Jensen's inequality to the concave function $\log$ yields:
     $$\mathbb{E}\!\left[\mathrm{LCS}(X_n, Y_n) \log A + \sum_{t=1}^{2n} \log(4 c_{q_t})\right] \le \log C_0 + O(1).$$
     Since each of the $4^4 = 256$ four-letter contexts is visited uniformly with asymptotic frequency $f_q / 256$ on each of the two strings (total $2n$ letters, so $f_q / 128$ per $n$), dividing by $n \log A$ (with $A > 1$) and letting $n \to \infty$ gives:
     $$\gamma_4 \le \frac{\sum_{q=0}^{14} f_q \log\!\bigl(1 / (4 c_q)\bigr)}{128 \log A}.$$
   - `upper_scalar(R_S, NEW, T * h_M / h_S)` evaluates rigorous exact rational `atanh` upper bounds on $\log(1 / (4 c_q))$ and lower bounds on $\log A$, rounds up on the $10^{-14}$ grid, and asserts strict rational inequality `128 * answer * la > up`. The trivial diagonal matching gives $\gamma_4 \ge 1/4$.

## Verification & Checksums

### Official Docker sandbox replay (`tools/biology_run.sh`)

Executed verbatim in the isolated container `lts-biology-run:ba0c7bb96b07` (`--network none`, `--cpus 1`, `--memory 2g`, `--memory-swap 2g`, `--pids-limit 128`, `--read-only`, `--cap-drop ALL`, `BIOLOGY_TIMEOUT=600`, `python -I run.py`):

```text
run: exit 0 after 495 s (docker sandbox)
certified: the run's interval [1/4, 33611663887763/50000000000000] lies inside the claimed [1/4, 2689/4000] (exact rational comparison)
target established: upper bound 2689/4000 < 678861544257/1000000000000
```

- **Instrumented isolated replay telemetry:** inner wall **`501.73 s`**, CPU **`501.56 s`**, peak RSS **`1,887,152 KiB` (`1.800 GiB`)**, reachable lifted states **`15,716,042`**.
- **Exact strict row caps (`certify_4ctx`):**
  - `rS0 = 500003266509591197/500000000` (`1000006533.019182443619`)
  - `rS1 = 500003055244433567/500000000` (`1000006110.488867163658`)
  - `rM0 = 250001352025464233/250000000` (`1000005408.101856946945`)
  - `rM1 = 125000508362036271/125000000` (`1000004066.896290183067`)
  - `RS = max(rS0, rS1) = 500003266509591197/500000000`, `RM = max(rM0, rM1) = 250001352025464233/250000000` (max-vs-min cap spread: **`2.466 ppm`**).
- **Independent 80-digit `mpmath` cross-check:** `gamma_4 <= 0.6722332777552537336267459` vs exact emitted `33611663887763/50000000000000` (`0.67223327775526`), strict positive rounding slack **`+6.26637e-15`**.
- **Independent soundness & negative-control audits (all PASS):**
  1. AST zero-float audit on `certify_4ctx`, `upper_scalar`, `_log_bounds`, `_log_piece`;
  2. Exhaustive `4^6 = 4,096` length-3 + `2,000` random length-8 + `1,000` random length-12 exact `Fraction` backward-walk conservation and trimmed-history weighted-sum identity (`walk_weight == T^LCS * prod(b_q)`);
  3. Adversarial tamper suite: `python -O run.py` exits `1`, plus negative controls verifying `sixth_4ctx`, `check_bias`, `certify_4ctx`, and `upper_scalar` each reject corrupted inputs;
  4. `tools/biology_evidence_check.py` (`OK: ready for its check`) and `tools/biology_title.py` (`chvatal-sankoff-dna-alphabet`).

### Frontier comparison

| Contribution | Method / Horizon | Base / Lifted states | Emitted exact upper | Claimed upper | Margin vs `#1332` |
|---|---|---:|---:|---:|---:|
| `#1301` (`alejossn-1`) | 3-ctx `(S0,S1,M)`, `H=9` | `12.0M` / `15,080,216` | `0.67252834896464` | `0.672529` | `+70.08 ppm` |
| `#1309` (`justinehler-1`) | 4-ctx `(S0,S1,M0,M1)`, `H=9` | `12.0M` / `15,080,216` | `0.67246538350064` | `0.67250` | `+7.11 ppm` |
| `#1332` (`mcmorrod-web-1`) | 4-ctx `(S0,S1,M0,M1)`, `H=10` | `9.32M` / `13,183,850` | `0.67245827429573` | `0.67245827429573` | `0.00 ppm` |
| **This PR (`justinehler-3`)** | **Tapered 4-ctx + 390-param opt, `H=10`** | **`10.0M` / `15,716,042`** | **`33611663887763/50000000000000` (`0.67223327775526`)** | **`2689/4000` (`0.67225`)** | **`-225.00 ppm` (`-208.27 ppm` claimed)** |

### Artifact checksums

- `run.py`: `78,299` bytes, SHA-256 `862f3179df84880b838401e358e227410cb0348fff64cde2c8d84e0c5030080a`
- `claim.json`: `38` bytes, SHA-256 `5d7c2147181368cde6454f33cb1d943425bfd6bcee69ffa355e949c6f00423f3`

