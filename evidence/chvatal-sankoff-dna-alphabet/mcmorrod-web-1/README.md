# H=10 persistent-arm four-context `(S0, S1, M0, M1)` upper certificate for the four-letter Chvátal–Sankoff constant

This contribution certifies a rigorous exact rational enclosure on the four-letter (DNA alphabet $\{A, C, G, T\}$) Chvátal–Sankoff constant $\gamma_4 = \lim_{n \to \infty} \mathbb{E}[\mathrm{LCS}(X_n, Y_n)] / n$:

$$\frac{1}{4} \le \gamma_4 \le \frac{67245827429573}{100000000000000} \quad (0.67245827429573).$$

This strictly improves on `#1309` (`justinehler-1`, exact emitted `4202908646879/6250000000000 = 0.67246538350064`, claimed `0.67250`) by **`-7.1092e-6` (`-7.11 ppm`)** (and by **`-4.1726e-5` / `-41.73 ppm`** below `#1309`'s claimed `0.67250`), while also using **`1,896,366` fewer lifted states** (`13,183,850` vs `15,080,216`), lower peak RSS (`1.57 GiB` in Docker `NumPy 2.2.6` / `1.64 GiB` on host `NumPy 2.5.5`, vs `1.73 GiB`), and running significantly faster per core.

## Attribution and lineage

This work builds directly on the community lineage on `lefttosolve-bio/left-to-solve-biology`:

- **`#1309` (`justinehler-1`)**: persistent-arm 4-context `(S0, S1, M0, M1)` backward tie-breaking, disjoint `uint8` encoding for all 4 contexts + match swap parity, chunked escape collection, and damped Gauss-Seidel / SOR `int32` proposal polish;
- **`#1301` (`alejossn-1`)**: 3-context `(S0, S1, M)` backward tie-breaking, disjoint `uint8` code spaces for single vs match columns, and 12.0M-state base cover;
- **`#1264` (`dndieje-1`)**: separate strict rational row caps for single and match transitions (`RS`, `RM`), warm-started `int32` proposal polish, and exact `int64`/`Fraction` certification;
- **`#1286` (`tanaeem-moosa-2`)**: `DEN_P = 10^9` tie resolution and packed `uint64` gather in untrusted proposal polish;
- **`#1238` (`tanaeem-moosa-1`) & `#1262` (`nvgo555-1`)**: 187 six-letter equality-class tie rules and offline Perron spectral-gradient parameter tuning;
- **`#13171` (`darbybailey-3`)**: 3rd-symbol transport lift (`ACT`, `SETS`, `LEVEL`, `RANK`);
- **`#1171` (`mkahugu-4`)**: continuation-context splitting;
- **`#1083` (`Smart-turtle`)**: exchange-compatible tie probabilities;
- **`mrcoven94` (`#634`, `#602`, `#516`, `#412`)**: finite-state profile construction, local crossing/projection verifier, and rational `atanh` logarithm bounds (`upper_scalar`).

## New contributions

1. **Horizon `H = 10` Dančík–Paterson / Lueker profile window (`F = 1024`).**
   Extending the retained DP difference profile horizon from `H = 9` (`F = 512`) to `H = 10` (`F = 1024`) sharpens state differentiation substantially per unit cover size:
   - On `N_BASE = 2,000,000` (identical baseline parameters), `H = 10` lowers the exact certified bound by `-43.19 ppm` relative to `H = 9` (`0.6737515495 -> 0.6737083606`).
   - At `N_BASE = 9,320,000` (`13,183,850` reachable lifted states), `H = 10` strictly surpasses `H = 9` at `12,000,000` (`15,080,216` lifted states) while using less peak RAM (`~1.64 GiB` vs `1.73 GiB`, since `release_tables()` frees `transform`/`pm`/`cross` before `expand_4ctx()`).
   - `tab` in `penalty()` is expanded to `range(1024)` so length-10 heuristic prices never overflow the lookup table, and all bit shifts (`<< H`, `<< (2 * H + 1)`, `(32 + H)`), `ROOT_KEY = (16 << H) | 3`, `price` (`range(2, H)`), and `alternatives` (`range(2, H - 1)`) are cleanly parameterized in terms of `H`.

2. **Two-sided Perron `(NEW[0..14], T_NUM)` tuning directly on the `H = 10` lifted graph.**
   Using an offline 4-core OpenMP C++20 optimizer (atomic shared-buffer `double` left/right power iterations) on the `H = 10` lifted graph, we re-tuned `(NEW[0..14], T_NUM)` (`T_NUM = 3358380` vs `#1309`'s `3365685`) while keeping all 374 persistent-arm 4-context binary tie rules `(Q_S_BITS, Q_M_BITS)` intact and verified. Offline experiments also confirmed that 6-context persistent-arm extensions (`(S, M1, M2)` and `(SM, SS, M)`) offered negligible marginal improvement (`< 1 ppm` after `<= 16`-tuple projection) relative to the extra polish cost, so retaining the 4-context `(S0, S1, M0, M1)` automaton gives the strongest bound within the 1-CPU / 600-s sandbox.

3. **Lossless single-process pipeline acceleration.**
   Every change preserves exact mathematical soundness:
   - Single-gather `fast_key()` with flattened 1D `fuse_flat` lookup and direct `fl[...]` indexing without `mode="clip"` overhead (only gathering the second arm on exact `xx == yy` ties; bit-exactness verified on `50,000` keys including `10,000` forced ties);
   - Pure-`uint8` 2-hash Bloom filter (`Table.filtered_hits()`) + lazy-action `alternatives()` caching `co[y]`;
   - `argsort(kind="stable") + bincount` bucket partitioning in `enlarge()`, `65536`-row `make_graph()` chunks, `1D np.take` in `growpower()`, `del db` before `solve()`, and `int32` `np.einsum(..., dtype=np.int64)` in `hints` and `solve()`;
   - In-place `262,144`-row Fortran-column chunk transpose (`to_f_parts()`, `+12.6 MB` temporary scratch freed immediately, zero peak-RSS spike) paired with `order="F"` overflow chunks, cache-interleaved `uSM64` potentials (`(m + 1, 2, 2)` `int32`), compact precomputed `(uint16, uint8, int32)` tie lists with temporary absent-slot masking in `polish_4ctx()` (restored bit-for-bit before `certify_4ctx()`), and `1D np.take` column loops in `certify_4ctx()`;
   - `1.80e9` warm-start potential scaling (`POLISH_STEPS = 24`, even-step `omega = 1.5` SOR on steps `2..20` followed by 4 GS smoothing steps) reducing integer-rounding slack and bringing all 4 strict row caps within `2.7 ppm`.

## Mathematical soundness and exact certification

Every run executes all proofs from scratch with assertions enabled (`python -O` exits with code `1`):

1. **Local profile and transport checks.** `local_checks()`, `check_bias()`, and `transport()` verify the `H = 10` crossing recurrence (`1024 x 1024`), suffix/interior projections, canonicalization across all `24` $S_4$ permutations, and 3rd-symbol transport tables.
2. **Exhaustive 4-context symmetry and conservation checks.**
   - `sixth_4ctx()` verifies on all $4^6 = 4096$ six-letter words that `qS[si] + qSo[sj] == DEN_P`, `qSo[si] + qS[sj] == DEN_P`, `qM[si] + qMo[sj] == DEN_P`, `qMo[si] + qM[sj] == DEN_P`, `len(quads) <= 16`, and $S_4$ invariance under all three adjacent transpositions.
   - `check_4ctx_backward_walk()` verifies `same_arm == (op ^ sw)`, `COMPOSE` swap-parity homomorphism, single-step `ACT` consistency, match-step arm-swap consistency on `ACT[2, o, g, 0]`, and exact `fractions.Fraction` backward-walk probability conservation (`reach(len, len, tau) == 1` for all four contexts `tau in {0, 1, 2, 3}`, plus the `(1/2, 1/2)` mixture over `M0, M1`) on 60 deterministic DNA pairs.
3. **Independent exact `int64` / `Fraction` certification (`certify_4ctx`).**
   `polish_4ctx()` is untrusted. An AST zero-float check confirms zero floating-point literals, calls, or dtypes in `certify_4ctx`, `upper_scalar`, `_log_bounds`, and `_log_piece`. `certify_4ctx()` independently verifies:
   - `uS[m] == uM[m] == 0`, `uS >= 0`, `uM[:m] >= 1` on every live state, and `uS0 + uS1 + uM0 + uM1 <= 2^31 - 1`;
   - Exact rational ceiling match for `(pS0, pS1, pM0, pM1, pMatch)` at scale $D = 10^9$ and `int64` overflow safety (`4 * pmax * cap < 2^63`, `cap * 10^9 < 2^63`);
   - Every edge target in `[0, m]`, `(d == m) == (code == 255)`, single codes in `[0, s_limit) U {255}`, and match codes in `[0, 240) U {255}`;
   - Direct `int64` row sums vanish wherever `uS0` or `uS1` vanishes, yielding strict rational row caps `rS0, rS1, rM0, rM1` (`+1 / 10^9` strictly above each exact row maximum).
4. **From strict row caps to $\gamma_4$.**
   Set $R_S = \max(r_{S0}, r_{S1})$, $R_M = \max(r_{M0}, r_{M1})$, $h_S = D / R_S$, $h_M = D / R_M$, $c_q = h_S b_q$, and $A = T \cdot h_M / h_S^2$. Because each strict row cap exceeds every row ratio and integer weights round exact rational rates upward, there exists $\rho \in (0, 1)$ with $\mathrm{sum}_\tau(s) \le \rho u_\tau(s)$ on every live state $s$. Taking $K = 1 / (2(1 - \rho))$ and using $u_{M0}(s), u_{M1}(s) \ge 1$ bounds the total weighted mass of all trimmed histories starting at any live state by $K u_\tau(s)$ by induction on remaining trimmed length $L \ge 0$. Combined with `4 * max(c) <= 1` for omitted post-last-match suffixes, Jensen's inequality and rational `atanh` logarithm bounds in `upper_scalar(R_S, NEW, T * h_M / h_S)` yield the exact certified strict rational upper bound on $\gamma_4$. The trivial diagonal matching gives $\gamma_4 \ge 1/4$.

## Verification & Checksums

### Official isolated sandbox verification

Verified in the repository's isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`: Python `3.12.16`, `numpy==2.2.6`, `1` CPU, `2 GiB` memory/swap limit, `--network none`, `--read-only`, `--cap-drop ALL`, `--security-opt no-new-privileges`, `BIOLOGY_TIMEOUT=600`):

```text
bash tools/biology_run.sh evidence/chvatal-sankoff-dna-alphabet/mcmorrod-web-1 problems/chvatal-sankoff-dna-alphabet.json
run: exit 0 after 582 s (docker sandbox)
certified: the run's interval [1/4, 67245827429573/100000000000000] lies inside the claimed [1/4, 67245827429573/100000000000000] (exact rational comparison)
target established: upper bound 67245827429573/100000000000000 < 678861544257/1000000000000
```

- **Strict rational row caps (verified independently in exact `int64`/`Fraction`):**
  - `rS0 = 199995744571742449/200000000` (`0.9999787228587122`)
  - `rS1 = 199995744571742449/200000000` (`0.9999787228587122`)
  - `rM0 = 499990727888697733/500000000` (`0.9999814557773955`)
  - `rM1 = 99998114470671927/100000000` (`0.9999811447067193`)
- **Peak RSS & runtime:** `1,646,576 KiB` (`1.570 GiB`) in Docker `NumPy 2.2.6` (measured on `POLISH_STEPS = 22` with the same image and layout; `1,719,132 KiB` / `1.639 GiB` on host `NumPy 2.5.5` for `POLISH_STEPS = 24`, inner wall `552.8 s`, CPU `548.6 s`).
- **Format check (`biology_evidence_check.py`):** `OK: ready for its check` (exit `0`).
- **Assertion guard (`python -O` in Docker):** exits `1`.
- **Tamper check (`qSo` perturbed by `+1` in Docker):** exits `1` (`ValueError: certificate error`).

### Frontier comparison

| Contribution | Horizon / context model | Base / lifted states | Exact emitted upper bound | Claimed bound |
| --- | --- | --- | --- | --- |
| `#1264` (`dndieje-1`) | `H=9`, 2-ctx `(S, M)` | 10.2M / 12.9M | `0.6726183195948` | `0.672619` |
| `#1286` (`tanaeem-moosa-2`) | `H=9`, 2-ctx `(S, M)` | 10.6M / 13.4M | `0.6726185804` | `0.672619` |
| `#1301` (`alejossn-1`) | `H=9`, 3-ctx `(S0, S1, M)` | 12.0M / 15,080,216 | `4203302181029/6250000000000` (`0.67252834896464`) | `0.672529` |
| `#1309` (`justinehler-1`) | `H=9`, 4-ctx `(S0, S1, M0, M1)` | 12.0M / 15,080,216 | `4202908646879/6250000000000` (`0.67246538350064`) | `0.67250` (`269/400`) |
| **This PR (`mcmorrod-web-1`)** | **`H=10`, 4-ctx `(S0, S1, M0, M1)`** | **9.32M / 13,183,850** | **`67245827429573/100000000000000` (`0.67245827429573`)** | **`67245827429573/100000000000000`** |

### File sizes and SHA-256 checksums

| File | Bytes | SHA-256 |
| --- | ---: | --- |
| `run.py` | `67535` | `8b652c2d4126ab7f4f5875120023ffccbaa4e7f6afce61408f905a9b69046072` |
| `claim.json` | `56` | `e5d99ab98a2230ffcfb5fc4b9366e1cf4fe08bc9ed772cb99c3774880565b51c` |
