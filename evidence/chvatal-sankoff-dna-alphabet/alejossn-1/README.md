# Three-context `(S0, S1, M)` upper certificate for the four-letter Chvatal-Sankoff constant

This contribution certifies the rigorous rational interval

$$\frac{1}{4} \le \gamma_4 \le 0.672529 = \frac{672529}{1000000}$$

for the four-letter (DNA alphabet $\{A, C, G, T\}$) Chvatal-Sankoff constant $\gamma_4 = \lim_{n \to \infty} \mathbb{E}[\mathrm{LCS}(X_n, Y_n)] / n$.

In the isolated official Docker replay (`tools/biology_run.sh`: Python 3.12, NumPy 2.2.6, `--network none`, `--cpus 1`, `--memory 2g --memory-swap 2g`, `--read-only`), [`run.py`](run.py) completed in **476 s** (~1.71 GiB peak memory) and emitted the tighter exact rational upper bound

$$\frac{4203302181029}{6250000000000} = 0.67252834896464,$$

leaving a `+6.51e-7` safety margin inside `claim.json` (`0.672529`) for platform-independent proposal rounding.

## Comparison with prior upper bounds

| Source | Method / Graph Size | Claimed Upper Bound | Exact Emitted Endpoint | Delta vs `#1264` |
| --- | --- | --- | --- | --- |
| Published literature (`problems/chvatal-sankoff-dna-alphabet.json`) | Known bound | `0.708236` | — | — |
| Repository target (`beat.upper`) | Threshold | `0.678861544257` | — | — |
| `#1238` (`tanaeem-moosa-1`) | 2-context `(S, M)`, 10.1M base (`13.09M` lifted) | `0.6726195` | `0.6726194724` | `+1.15e-6` |
| `#1262` (`nvgo555-1`) | 2-context `(S, M)` retuned, 10.1M base | `0.6726193` | `0.6726192557` | `+9.36e-7` |
| `#1286` (`tanaeem-moosa-2`) | 2-context `(S, M)` at `1/10^9`, 10.1M base | `1681546451/2500000000` | `0.6726185804` | `+2.61e-7` |
| `#1264` (`dndieje-1`) | 2-context `(S, M)` separate `(RS, RM)` caps, 10.1M base | `0.6726184` | `0.6726183195948` | baseline |
| **`alejossn-1` (this PR)** | **3-context `(S0, S1, M)`, disjoint `uint8` codes, 12.0M base (`15.08M` lifted)** | **`0.672529`** | **`4203302181029/6250000000000` (`0.67252834896464`)** | **`-8.997e-5`** |

## Attribution and lineage

This work builds directly on the community lineage on `lefttosolve-bio/left-to-solve-biology`:

- **`#1264` (`dndieje-1`)**: separate strict rational row caps for single and match transitions (`RS`, `RM`), warm-started `int32` proposal polish, and exact `int64`/`Fraction` row-cap certification;
- **`#1286` (`tanaeem-moosa-2`)**: `DEN_P = 10^9` zero-bucket tie resolution and cache-friendly packed `uint64` gather in the untrusted proposal step;
- **`#1238` (`tanaeem-moosa-1`) & `#1262` (`nvgo555-1`)**: 187 six-letter equality-class tie rules and offline Perron spectral-gradient parameter tuning;
- **`#13171` (`darbybailey-3`)**: 3rd-symbol transport lift (`ACT`, `SETS`, `LEVEL`, `RANK`);
- **`#1171` (`mkahugu-4`)**: continuation-context splitting;
- **`#1083` (`Smart-turtle`)**: exchange-compatible tie probabilities;
- **`mrcoven94` (`#634`, `#602`, `#516`, `#412`)**: finite-state profile construction, local crossing/projection verifier, and rational logarithm bounds (`upper_scalar`).

## New contributions

1. **Three-context `(S0, S1, M)` backward tie-breaking.**
   Earlier certificates (`#1238`, `#1264`, `#1286`) conditioned backward tie-breaking only on whether the previous backward move was a single (`S`) or a match (`M`). Under 2-context `(S, M)`, arm-swap symmetry forces `Q6_S[s] + Q6_S[flip(s)] = 1`, locking all 23 flip-symmetric six-letter shapes to `1/2` and coupling every complementary pair `(s, flip(s))`.

   Conditioning instead on the exact previous backward move $\tau \in \{S_0, S_1, M\}$ (arm 0 single, arm 1 single, or match) splits the single context into **same-arm** ($Q_{\text{same}}$) vs **opposite-arm** ($Q_{\text{other}}$):
   - All 187 entries $Q_{\text{same}}[0..186] \in (0, 1)$ are completely independent;
   - Define $Q_{\text{other}}[s] = 1 - Q_{\text{same}}[\mathrm{flip}(s)]$, and keep $Q_M[s] + Q_M[\mathrm{flip}(s)] = 1$ (with $Q_M[s] = 1/2$ on the 23 flip-symmetric shapes).
   - At any backward tie $(X, Y)$ with canonical 6-letter shapes $s_0 = \mathrm{shape}(\mathrm{last}_3(X) \| \mathrm{last}_3(Y))$ and $s_1 = \mathrm{flip}(s_0) = \mathrm{shape}(\mathrm{last}_3(Y) \| \mathrm{last}_3(X))$:
     - If $\tau = S_0$: $P(\mathrm{del}_X) = Q_{\text{same}}[s_0]$ and $P(\mathrm{del}_Y) = Q_{\text{other}}[s_1] = 1 - Q_{\text{same}}[s_0]$ (sum $= 1$);
     - If $\tau = S_1$: $P(\mathrm{del}_X) = Q_{\text{other}}[s_0] = 1 - Q_{\text{same}}[s_1]$ and $P(\mathrm{del}_Y) = Q_{\text{same}}[s_1]$ (sum $= 1$);
     - If $\tau = M$: $P(\mathrm{del}_X) = Q_M[s_0]$ and $P(\mathrm{del}_Y) = Q_M[s_1]$ (sum $= 1$).

   In particular, even for the 23 flip-symmetric shapes ($s_0 = s_1$), $Q_{\text{same}}[s_0]$ is now free in $(0, 1)$ while $Q_{\text{other}}[s_0] = 1 - Q_{\text{same}}[s_0]$ preserves exact unit probability mass.

   When mapping a forward single transition from canonical state $s$ on arm $\mathrm{op} \in \{0, 1\}$ through canonicalizing symmetry $g \in S_4 \times \mathbb{Z}_2$ ($\mathrm{sw} = \lfloor g / 24 \rfloor \in \{0, 1\}$), the extended physical arm becomes canonical arm $\mathrm{same\_arm} = \mathrm{op} \oplus \mathrm{sw}$ in the destination state $d$. `expand_3ctx()` encodes this directly into each single edge's weight triple `(w0, w1, wM)`: `(Q_SAME, q_other, Q_M)` when `same_arm == 0` and `(q_other, Q_SAME, Q_M)` when `same_arm == 1`.

2. **Disjoint `uint8` code spaces for singles and matches (zero extra matrix RAM).**
   In the `(m, 12)` lifted transition array (`uint32`: 24-bit destination + 8-bit fee code), match edges occupy only columns `col % 3 == 2`, while single edges occupy only columns `col % 3 in {0, 1}`. Separating their code spaces frees the entire `0..254` range for each:
   - Matches (`op == 2`): codes `0..119` (`MCODE0[q1, q2]`), `255` = absent;
   - Singles (`op in {0, 1}`): codes `0..14` = non-tie quad prices, codes `15..15*(1+B)-1` = up to `B <= 16` distinct `(w0, w1, wM)` tie-weight triples across 15 quads, `255` = absent. With binary `Q_SAME` and ternary `Q_M` at `DEN_P = 10^9`, at most 10 triples occur (`s_limit <= 165 <= 255`).

3. **Expanded 12,000,000-state base cover (`15,080,212` reachable lifted states `< 2^24`).**
   Jointly tuning `(NEW[0..14], T_NUM, Q_SAME[0..186], Q_M[0..186])` via offline two-sided Perron spectral-gradient optimization (`N = 1.5M` -> `4.0M` -> log-scaled extrapolation to `12.0M`) and using over-relaxed 3-context proposal polish (`34` steps with factor-2 extrapolation every 3 steps from step 6 through step 28, using a single `total` gather plus sparse `uint64` `(u1, uM)` correction on unequal tie edges) fits cleanly within the 1-CPU / 2-GiB / 600-s sandbox.

## Mathematical soundness and exact certification

Every run executes all proofs from scratch with assertions enabled (`python -O` exits with code `1`):

1. **Local profile and transport checks.** `local_checks()`, `check_bias()`, and `transport()` verify the crossing recurrence, suffix/interior projections, canonicalization, and 3rd-symbol transport exactly as in prior certificates.
2. **Exhaustive 3-context symmetry & conservation checks.**
   - `sixth_3ctx()` verifies on all $4^6 = 4096$ six-letter words that `Q_SAME[si] + q_other[sj] == DEN_P`, `q_other[si] + Q_SAME[sj] == DEN_P`, `Q_M[si] + Q_M[sj] == DEN_P`, and exact $S_4$ invariance under all three adjacent transpositions `(1,0,2,3)`, `(0,2,1,3)`, `(0,1,3,2)`.
   - `check_3ctx_backward_walk()` verifies for all $g, g_2 \in \{0..47\}$ and $\mathrm{op} \in \{0, 1\}$ that `same_arm == (op ^ (g // 24))`, swap-parity homomorphism `(COMPOSE[g, g2] // 24) == ((g // 24) ^ (g2 // 24))`, and exact consistency between `ACT[op, o, g, 0]` and `ACT[2, o, g, 0]` across all $48 \times 2 \times 16 = 1536$ single-step transport cases. It also runs exact `fractions.Fraction` backward-walk DP over 40 deterministic DNA pairs and verifies unit total probability mass (`== 1`) for all three initial backward contexts $\tau \in \{0, 1, 2\}$.
3. **Independent exact `int64` / `Fraction` certification (`certify_3ctx`).**
   `polish_3ctx()` is completely untrusted and only proposes nonnegative `int32` potentials `(u0, u1, uM)`. `certify_3ctx()` independently verifies:
   - `u0[m] == u1[m] == uM[m] == 0`, `u0, u1, uM >= 0`, and `1 <= u0[s] + u1[s] + uM[s] <= 2^31 - 1` for every reachable state `0 <= s < m`;
   - Ceiling-rounded integer rate tables `(p0, p1, pM, pMatch)` at scale $D = 10^9$ match exact rational ceilings against `NEW / 10^8`, `T_NUM / T_DEN`, and `triples / DEN_P`;
   - Exact `int64` overflow safety: `4 * pmax * cap < 2^63` and `cap * 10^9 < 2^63`;
   - Every edge target lies in `[0, m]`, `(d == m) == (code == 255)`, single codes lie in `[0, s_limit) U {255}`, and match codes lie in `[0, 120) U {255}`;
   - Direct `int64` row sums `tot0`, `tot1`, `totM` vanish wherever the corresponding potential vanishes, and produce strict rational row caps `r0`, `r1`, `rm` (each adding `+1 / 10^9` strictly above the exact row maximum).
4. **From strict row caps to $\gamma_4$.**
   Set $R_S = \max(r_0, r_1)$, $h_S = D / R_S$, $h_M = D / r_M$, $c_q = h_S b_q$, and $A = T \cdot h_M / h_S^2$. Because each row cap is strictly greater than every row ratio and each integer weight rounds the exact rational rate upward, there exists $\rho \in (0, 1)$ such that the real-priced row sums satisfy $\mathrm{sum}_0(s) \le \rho u_0(s)$, $\mathrm{sum}_1(s) \le \rho u_1(s)$, and $\mathrm{sum}_M(s) \le \rho u_M(s)$ on every live state $s$.

   With $K = 1 / ((1 - \rho) \min_s (u_0(s) + u_1(s) + u_M(s)))$, we have $1 + \rho K(u_0 + u_1 + u_M) \le K(u_0 + u_1 + u_M)$ at every live state. By induction on remaining length of retained forward histories (trimmed after the last match, with the backward walk initialized at $\tau = M$ at the word endpoint so every trimmed backward suffix has probability $\le 1$), the total weighted mass of retained histories starting from state $s$ with first move $\tau \in \{0, 1, M\}$ is bounded by $\rho K u_\tau(s)$. At the root this bounds the total weight across all lengths by $K(u_0 + u_1 + u_M) < \infty$. Combined with `4 * max(c) <= 1` for omitted suffixes, summing over all uniform four-letter word pairs gives $\mathbb{E}[A^{L_n} \prod (4 c)] = O(n + 1)$. Jensen's inequality and rational `atanh` logarithm bounds in `upper_scalar(R_S, NEW, T * h_M / h_S)` yield the strict rational upper bound on $\gamma_4$. The trivial diagonal matching gives $\gamma_4 \ge 1/4$.

## Verification & Checksums

- **Format check:**
  ```bash
  python3 -I tools/biology_evidence_check.py \
    --author alejossn \
    --problem chvatal-sankoff-dna-alphabet \
    evidence/chvatal-sankoff-dna-alphabet/alejossn-1/run.py \
    evidence/chvatal-sankoff-dna-alphabet/alejossn-1/claim.json \
    evidence/chvatal-sankoff-dna-alphabet/alejossn-1/README.md
  ```
  Result: `OK: ready for its check` (exit `0`).
- **Assertions-disabled check (`python -O`):**
  `docker run --rm --network none -v "$PWD/evidence/chvatal-sankoff-dna-alphabet/alejossn-1/run.py:/work/run.py:ro" -w /work lts-biology-run:ba0c7bb96b07 python -O run.py` -> exit `1`.
- **Official Docker sandbox verification:**
  ```bash
  bash tools/biology_run.sh \
    evidence/chvatal-sankoff-dna-alphabet/alejossn-1 \
    problems/chvatal-sankoff-dna-alphabet.json
  ```
  Result:
  - `run: exit 0 after 476 s (docker sandbox)` (peak memory `1.71 GiB / 2.00 GiB`)
  - `certified: the run's interval [1/4, 4203302181029/6250000000000] lies inside the claimed [1/4, 672529/1000000] (exact rational comparison)`
  - `target established: upper bound 672529/1000000 < 678861544257/1000000000000`
- **Artifact sizes & SHA-256 checksums:**
  - `run.py` (`55,112` bytes): `6dae703ca2a68a72ffb8874d5aeadfbae77cdd9cef83bb879fd34cd75239dd6f`
  - `claim.json` (`34` bytes): `1a22f525d59751da31de4371579fe0968202be5c5beaa1381e7b28bad1d194e0`
