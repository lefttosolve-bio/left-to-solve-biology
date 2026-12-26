# Persistent-arm four-context `(S0, S1, M0, M1)` upper certificate for the four-letter Chvatal-Sankoff constant

This contribution certifies a rigorous rational upper bound on the four-letter (DNA alphabet $\{A, C, G, T\}$) Chvatal-Sankoff constant $\gamma_4 = \lim_{n \to \infty} \mathbb{E}[\mathrm{LCS}(X_n, Y_n)] / n$:

$$\frac{1}{4} \le \gamma_4 \le 0.67250 \quad \left(\frac{269}{400}\right).$$

The official isolated Docker replay of `run.py` certifies the tighter exact rational upper bound **`4202908646879/6250000000000` (`0.67246538350064`)**, improving on `#1301` (`alejossn-1`, exact emitted `4203302181029/6250000000000 = 0.67252834896464`, claimed `0.672529`) by **`-6.2965e-5` (`-62.97 ppm`)** on the identical 12,000,000-state base cover (`15,080,216` reachable lifted states) and identical `(NEW, T)` parameters — purely from upgrading 3-context `(S0, S1, M)` to persistent-arm 4-context `(S0, S1, M0, M1)` backward tie-breaking.

## Attribution and lineage

This work builds directly on the community lineage on `lefttosolve-bio/left-to-solve-biology`:

- **`#1301` (`alejossn-1`)**: 3-context `(S0, S1, M)` backward tie-breaking, disjoint `uint8` code spaces for single vs match columns, and 12.0M-state base cover;
- **`#1264` (`dndieje-1`)**: separate strict rational row caps for single and match transitions (`RS`, `RM`), warm-started `int32` proposal polish, and exact `int64`/`Fraction` certification;
- **`#1286` (`tanaeem-moosa-2`)**: `DEN_P = 10^9` tie resolution and packed `uint64` gather in untrusted proposal polish;
- **`#1238` (`tanaeem-moosa-1`) & `#1262` (`nvgo555-1`)**: 187 six-letter equality-class tie rules and offline Perron spectral-gradient parameter tuning;
- **`#13171` (`darbybailey-3`)**: 3rd-symbol transport lift (`ACT`, `SETS`, `LEVEL`, `RANK`);
- **`#1171` (`mkahugu-4`)**: continuation-context splitting;
- **`#1083` (`Smart-turtle`)**: exchange-compatible tie probabilities;
- **`mrcoven94` (`#634`, `#602`, `#516`, `#412`)**: finite-state profile construction, local crossing/projection verifier, and rational `atanh` logarithm bounds (`upper_scalar`).

## New contributions

1. **Persistent-arm four-context `(S0, S1, M0, M1)` backward tie-breaking.**
   In 3-context `(S0, S1, M)` (`#1301`), conditioning on the last backward move broke arm-swap symmetry in the single contexts (`S0`, `S1`), but every forced match reset the backward context to a single symmetric state `M`. As a result, arm-swap symmetry still forced `Q_M[s] + Q_M[flip(s)] = 1`, locking all 27 flip-symmetric 6-letter shapes under context `M` to `1/2` and losing track of which arm broke out of a run of consecutive matches.

   We instead maintain **four** backward contexts $\tau \in \{S_0, S_1, M_0, M_1\}$ that remember the arm of the most recent backward single deletion and **persist that arm bit across arbitrarily many consecutive forced matches**:
   - Stepping backward by an arm-0 single sets $\tau' \leftarrow S_0$;
   - Stepping backward by an arm-1 single sets $\tau' \leftarrow S_1$;
   - Stepping backward by a forced match maps $\{S_0, M_0\} \mapsto M_0$ and $\{S_1, M_1\} \mapsto M_1$.

   At the trimmed endpoint $(i^*, j^*)$ (the minimal-length cell attaining $\mathrm{LCS}(X, Y)$, right after the last match), we initialize the backward walk with $\tau_{\text{init}} = M_0$ with probability $1/2$ and $\tau_{\text{init}} = M_1$ with probability $1/2$. For every pair $(X, Y)$ and every initial $\tau \in \{S_0, S_1, M_0, M_1\}$, the backward walk reaches the root with exact probability $1$, so the $(1/2, 1/2)$ mixture also has exact total probability $1$.

   At any backward tie $(X, Y)$ with canonical 6-letter shapes $s_0 = \mathrm{shape}(\mathrm{last}_3(X) \| \mathrm{last}_3(Y))$ and $s_1 = \mathrm{flip}_6(s_0) = \mathrm{shape}(\mathrm{last}_3(Y) \| \mathrm{last}_3(X))$:
   - All 187 entries $Q_S[0..186] \in (0, 1)$ and all 187 entries $Q_M[0..186] \in (0, 1)$ are **completely independent** (no flip-symmetric `1/2` locks in either context);
   - Define $Q_{S,\text{other}}[s] = 1 - Q_S[\mathrm{flip}_6(s)]$ and $Q_{M,\text{other}}[s] = 1 - Q_M[\mathrm{flip}_6(s)]$;
   - Under $\tau = S_0$: $P(\mathrm{del}_X) = Q_S[s_0]$, $P(\mathrm{del}_Y) = Q_{S,\text{other}}[s_1] = 1 - Q_S[s_0]$ (sum $= 1$);
   - Under $\tau = S_1$: $P(\mathrm{del}_X) = Q_{S,\text{other}}[s_0] = 1 - Q_S[s_1]$, $P(\mathrm{del}_Y) = Q_S[s_1]$ (sum $= 1$);
   - Under $\tau = M_0$: $P(\mathrm{del}_X) = Q_M[s_0]$, $P(\mathrm{del}_Y) = Q_{M,\text{other}}[s_1] = 1 - Q_M[s_0]$ (sum $= 1$);
   - Under $\tau = M_1$: $P(\mathrm{del}_X) = Q_{M,\text{other}}[s_0] = 1 - Q_M[s_1]$, $P(\mathrm{del}_Y) = Q_M[s_1]$ (sum $= 1$).

   In the forward lifted automaton, across a canonicalizing symmetry $g = (\pi, \mathrm{sw}) \in S_4 \times \mathbb{Z}_2$ ($\mathrm{sw} = \lfloor g / 24 \rfloor \in \{0, 1\}$):
   - A single transition on arm $\mathrm{op} \in \{0, 1\}$ maps the extended physical arm to canonical arm $\mathrm{same\_arm} = \mathrm{op} \oplus \mathrm{sw}$ in the destination state $d$;
   - A match transition (`op == 2`) maps canonical arm $\alpha \in \{0, 1\}$ of $s$ to canonical arm $\alpha \oplus \mathrm{sw}$ of $d$, so $u_{M0}(s)$ sums $p_{\text{match}} \cdot (u_{S,\mathrm{sw}}(d) + u_{M,\mathrm{sw}}(d))$ and $u_{M1}(s)$ sums $p_{\text{match}} \cdot (u_{S,1\oplus\mathrm{sw}}(d) + u_{M,1\oplus\mathrm{sw}}(d))$.

2. **Zero-overhead disjoint `uint8` encoding for 4 contexts + match swap parity.**
   In the `(m, 12)` lifted transition array (`uint32`: 24-bit destination + 8-bit code):
   - Single columns (`col % 3 in {0, 1}`): codes `0..14` = non-tie quad prices, codes `15..15*(1+B)-1` (`<= 254`) = up to `B <= 16` distinct binary 4-tuples `(wS0, wS1, wM0, wM1)` across all 15 quads (`2^4 = 16`, `15 * 17 = 255` fits strictly inside `0..254`), `255` = absent.
   - Match columns (`col % 3 == 2`): codes `0..119` = `MCODE0[q1, q2]` with `sw == 0`, codes `120..239` = `120 + MCODE0[q1, q2]` with `sw == 1`, `255` = absent.

3. **Memory-efficient chunked escape collection and damped in-place Gauss-Seidel / SOR polish.**
   - Chunked escape buffering in `make_graph()` avoids preallocating `12 * n` escape slots, cutting peak growth memory substantially while reproducing the exact 12,000,000-state base cover (`15,080,216` reachable lifted states, identical to `#1301`'s verified replay for a direct apples-to-apples comparison).
   - `polish_4ctx()` proposes `int32` potentials `(uS, uM)` via damped in-place block Gauss-Seidel (every-step half-damped Rayleigh denominator `den = (den + ray) // 2` eliminating in-place feedback oscillation) with periodic `omega = 1.5` SOR extrapolation and direct column-wise tie accumulation (no duplicate potential buffers and no `np.add.at`), converging cleanly within the 1-CPU / 2-GiB / 600-s sandbox.
   - To keep the 4-context vs 3-context comparison apples-to-apples on the 12.0M lifted graph, we retain `#1301`'s 12.0M spectral-gradient tuned `(NEW[0..14], T_NUM)` (which also beat our 1.0M-to-2.5M log-extrapolated `(NEW, T)` by `8.3 ppm` on 2.5M) and optimize all 374 independent 4-context tie bits `(Q_S_BITS[0..186], Q_M_BITS[0..186])` offline via C++20 two-sided Perron spectral-gradient optimization.
   - Across the 187 six-letter equality shapes (27 flip-symmetric shapes + 80 non-symmetric flip pairs), 3-context `(S0, S1, M)` locked all 27 flip-symmetric shapes to `Q_M = 1/2` and coupled all 80 non-symmetric pairs by `Q_M[s] + Q_M[flip(s)] = 1`. Under persistent-arm 4-context `(S0, S1, M0, M1)`, all 27/27 flip-symmetric shapes unlock to `Q_M = 1/10^9`, 44/80 non-symmetric pairs break the 3-context anti-symmetry (`Q_M[s] == Q_M[flip(s)]`), and 26 entries of `Q_S` re-optimize jointly. On the identical 2.5M lifted graph (`4,112,255` states) with identical `(NEW, T)` from `#1301`, persistent-arm 4-context lowers the exact float64 Perron bound from `0.673570819` (3-context) to `0.673493577` (`-77.24 ppm`).

## Mathematical soundness and exact certification

Every run executes all proofs from scratch with assertions enabled (`python -O` exits with code `1`):

1. **Local profile and transport checks.** `local_checks()`, `check_bias()`, and `transport()` verify the crossing recurrence, suffix/interior projections, canonicalization, and 3rd-symbol transport.
2. **Exhaustive 4-context symmetry & conservation checks.**
   - `sixth_4ctx()` verifies on all $4^6 = 4096$ six-letter words that `Q_S[si] + qSo[sj] == DEN_P`, `qSo[si] + Q_S[sj] == DEN_P`, `Q_M[si] + qMo[sj] == DEN_P`, `qMo[si] + Q_M[sj] == DEN_P`, and $S_4$ invariance under all three adjacent transpositions.
   - `check_4ctx_backward_walk()` verifies `same_arm == (op ^ sw)`, `COMPOSE` swap-parity homomorphism, single-step `ACT` consistency, match-step arm-swap consistency on `ACT[2, o, g, 0]`, and exact `fractions.Fraction` backward-walk probability conservation (`reach(len, len, tau) == 1` for all four contexts `tau in {0, 1, 2, 3}`, plus the `(1/2, 1/2)` mixture over `M0, M1`) on 60 deterministic DNA pairs.
3. **Independent exact `int64` / `Fraction` certification (`certify_4ctx`).**
   `polish_4ctx()` is untrusted. `certify_4ctx()` independently verifies:
   - `uS[m] == uM[m] == 0`, `uS >= 0`, **`uM[:m] >= 1` on every live state**, and `uS0 + uS1 + uM0 + uM1 <= 2^31 - 1`;
   - Exact rational ceiling match for `(pS0, pS1, pM0, pM1, pMatch)` at scale $D = 10^9$ and `int64` overflow safety (`4 * pmax * cap < 2^63`, `cap * 10^9 < 2^63`);
   - Every edge target in `[0, m]`, `(d == m) == (code == 255)`, single codes in `[0, s_limit) U {255}`, and match codes in `[0, 240) U {255}`;
   - Direct `int64` row sums vanish wherever `uS0` or `uS1` vanishes, producing strict rational row caps `rS0, rS1, rM0, rM1` (`+1 / 10^9` strictly above each exact row maximum).
4. **From strict row caps to $\gamma_4$.**
   Set $R_S = \max(r_{S0}, r_{S1})$, $R_M = \max(r_{M0}, r_{M1})$, $h_S = D / R_S$, $h_M = D / R_M$, $c_q = h_S b_q$, and $A = T \cdot h_M / h_S^2$. Because each row cap strictly exceeds every row ratio and each integer weight rounds the exact rational rate upward, there exists $\rho \in (0, 1)$ such that all four real-priced row sums satisfy $\mathrm{sum}_\tau(s) \le \rho u_\tau(s)$ on every live state $s$.

   Set $K = 1 / (2(1 - \rho))$. Since $u_{M0}(s) \ge 1$ and $u_{M1}(s) \ge 1$ on every live state $s$, the empty trimmed continuation (weighted $1/2$ in each of $M_0, M_1$) satisfies $1/2 \le (1 - \rho) K u_{M\alpha}(s)$ for $\alpha \in \{0, 1\}$. By induction on remaining trimmed length $L \ge 0$, the total weighted mass $W^{(L)}_\tau(s)$ of retained histories starting at live state $s$ and arriving back at $s$ with backward context $\tau$ (including the empty continuation $+1/2$ in $M_0, M_1$) satisfies $W^{(L)}_\tau(s) \le K u_\tau(s)$ for all $\tau \in \{S_0, S_1, M_0, M_1\}$:
   - Single contexts ($\alpha \in \{0, 1\}$): $W^{(L+1)}_{S\alpha}(s) \le \rho K u_{S\alpha}(s) \le K u_{S\alpha}(s)$;
   - Match contexts ($\alpha \in \{0, 1\}$): $W^{(L+1)}_{M\alpha}(s) \le \frac{1}{2} + \rho K u_{M\alpha}(s) \le (1-\rho)K u_{M\alpha}(s) + \rho K u_{M\alpha}(s) = K u_{M\alpha}(s)$.

   Summing at the root bounds the total weighted mass of all trimmed word pairs across all lengths by $K(u_{S0} + u_{S1} + u_{M0} + u_{M1}) < \infty$. Combined with `4 * max(c) <= 1` for omitted post-last-match suffixes, $\mathbb{E}[A^{L_n} \prod (4 c)] = O(n + 1)$. Jensen's inequality and rational `atanh` logarithm bounds in `upper_scalar(R_S, NEW, T * h_M / h_S)` yield the certified strict rational upper bound on $\gamma_4$. The trivial diagonal matching gives $\gamma_4 \ge 1/4$.

## Verification & Checksums

### Official isolated sandbox verification

Executed from the clean repository root with the official sandbox scripts (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only`):

- **`tools/biology_evidence_check.py`**: `OK: ready for its check` (exit `0`)
- **`tools/biology_title.py --title "Biology result: chvatal-sankoff-dna-alphabet"`**: `chvatal-sankoff-dna-alphabet` (exit `0`)
- **`python3 -O run.py`**: exit `1` (assertions mandatory)
- **`tools/biology_run.sh evidence/chvatal-sankoff-dna-alphabet/justinehler-1 problems/chvatal-sankoff-dna-alphabet.json`**: **exit `0`** in **`458 s`** (`457.11 s` inner wall, `457.04 s` CPU, peak RSS **`1,812,696 KiB` = `1.729 GiB`**):
  - `certified: the run's interval [1/4, 4202908646879/6250000000000] lies inside the claimed [1/4, 269/400] (exact rational comparison)`
  - `target established: upper bound 269/400 < 678861544257/1000000000000`
- **Strict rational row caps emitted by `certify_4ctx`**:
  - `rS0 = 998677327769225439/1000000000` (`0.9986773277692254 * 10^9`)
  - `rS1 = 124834512068516601/125000000` (`0.9986760965481328 * 10^9`)
  - `rM0 = 124835026556024747/125000000` (`0.9986802124481980 * 10^9`)
  - `rM1 = 124835026556024747/125000000` (`0.9986802124481980 * 10^9`)
  - `RS = max(rS0, rS1) = 998677327769225439/1000000000`, `RM = max(rM0, rM1) = 124835026556024747/125000000` (all four caps within `4.1 ppm`).

### Independent soundness audits

1. **80-digit `mpmath` cross-check** of `upper_scalar(RS, NEW, T * hM / hS)` from the emitted strict row caps:
   - Exact 80-digit $\gamma$: `0.6724653835006390652377483...`
   - Emitted rational: `4202908646879/6250000000000` = `0.67246538350064` (strict safety slack `+9.35e-16 > 0`).
2. **AST zero-float audit** on `certify_4ctx`, `upper_scalar`, `_log_bounds`, and `_log_piece`: zero floating-point literals, calls, or dtypes.
3. **Exhaustive exact-integer / `Fraction` backward-walk & trimmed path-sum audits** directly on the final `run.py` constants:
   - All $4^8 = 65{,}536$ length-4 DNA pairs $\times 4$ contexts ($262{,}144$ walks): exact backward probability $= 1$ and exact trimmed `(1/2, 1/2)` forward-vs-backward `Fraction` identity $= T^{\mathrm{LCS}} \prod b_q$;
   - $25{,}000$ random length-8 pairs, $40{,}000$ random length-9 pairs, $25{,}000$ random length-12 pairs, and 8 adversarial extreme pairs (up to length 16): all pass exact conservation and trimmed identity;
   - End-to-end lifted-automaton audit on all $16{,}384$ $S_4$-canonical length-4 pairs (`53,336` paths, `234,476` lifted edges) plus $1{,}000$ length-8 pairs (`auto_total >= exact_w`);
   - Negative control breaking `Q_S` / `Q_M` conservation caught violations immediately (`239/1000` single, `509/1000` match).

### Frontier comparison

| Contribution | Context model | Base / lifted states | Exact emitted upper bound | Claimed bound | Docker time / peak RSS |
| --- | --- | --- | --- | --- | --- |
| `#1264` (`dndieje-1`) | 2-ctx `(S, M)` | 10.2M / 12.9M | `0.6726183195948` | `0.672619` | — |
| `#1286` (`tanaeem-moosa-2`) | 2-ctx `(S, M)` | 10.6M / 13.4M | `0.6726185804` | `0.672619` | — |
| `#1301` (`alejossn-1`) | 3-ctx `(S0, S1, M)` | 12.0M / 15,080,216 | `4203302181029/6250000000000` (`0.67252834896464`) | `0.672529` | `476 s` / `1.71 GiB` |
| **This PR (`justinehler-1`)** | **Persistent 4-ctx `(S0, S1, M0, M1)`** | **12.0M / 15,080,216** | **`4202908646879/6250000000000` (`0.67246538350064`)** | **`0.67250` (`269/400`)** | **`458 s` / `1.73 GiB`** |

### File sizes and SHA-256 checksums

- `run.py` (`60,551 B`): `9d0c1e84e7ee835ab2a848bbc6063bb689b4de2971ff29198591279e0eb26ffb`
- `claim.json` (`33 B`): `47f58298f54bece10052d60a9c3ddf86e0324cd3604c24074affcbc09719b77c`
