# Certified 524,287-Leaf Mersenne-Prime ($M_{19} = 2^{19} - 1$) Tanglegram with Exact Crossing Number 68,717,401,524 ($\gamma(524{,}287) \ge 68{,}717{,}401{,}524$, $99.99774\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the iconic seventh **Mersenne prime $n = M_{19} = 2^{19} - 1 = 524{,}287 = 512 \times 1{,}024 - 1$** (Cataldi 1588; leaves labelled $0, 1, \dots, 524{,}286$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram past half a million leaves ($> 524{,}000$)**, the **first certified prime tanglegram past $68.7$ BILLION crossings ($> 16.001\times$ $M_{17}$!)**, and the **first certified prime tanglegram strictly above $99.997\%$ of ALL THREE asymptotic benchmarks simultaneously**: **$99.997743\%$ of the exact universal ceiling $68{,}718{,}952{,}448$** (**$+510{,}644$ crossings above the integer $99.997\%$ threshold $68{,}716{,}890{,}880$**, leaving a gap of only $1{,}550{,}924$ crossings $= 0.002257\%$, $3.493\times$ tighter than $M_{17}$!), **$99.997362\%$ of $n^2 / 4 = 68{,}719{,}214{,}592.25$** (**$+248{,}508$ above $99.997\%$**), and **$99.997552\%$ of $\frac{1}{2}\binom{n}{2} = 68{,}719{,}083{,}520.5$** — certifying **all $2^{1{,}534} \approx 6.0258 \times 10^{461}$ (`462` decimal digits!)** top-sign pairs across **all** $2^{524{,}286} \times 2^{524{,}286} = 2^{1{,}048{,}572} \approx 4.2132 \times 10^{315{,}651}$ ordered layout pairs in **`53.30 s`–`53.51 s` container wall (`34.96 s` user CPU, `238.43 MiB` peak RSS)** via our **CSR Sparse Dual-Verified Block Engine**, **Exact Constant-Sign Dominance Theorem for 4-Level ($B$) / 5-Level ($C$) Hadamard–Cauchy Cascades**, and **Exact Bitmask-Accelerated $k$-Group Separable $\pm$-Paired Certification** (**$4.8074 \times 10^{301}\times$** exact 1-side evaluation reduction!) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 68{,}717{,}401{,}524.$$

Accordingly, `claim.json` records the point interval `["68717401524", "68717401524"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(524{,}287) \ge 68{,}717{,}401{,}524$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 524{,}287$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+68{,}717{,}399{,}158$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+68{,}717{,}398{,}730$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+68{,}717{,}397{,}445$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+68{,}717{,}396{,}091$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+68{,}717{,}394{,}845$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+68{,}717{,}393{,}637$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+68{,}717{,}389{,}468$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+68{,}717{,}387{,}647$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+68{,}717{,}383{,}627$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+68{,}717{,}369{,}929$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+68{,}717{,}354{,}122$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+68{,}717{,}339{,}159$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+68{,}717{,}321{,}054$ |
| Monotonicity from $n = 1{,}087$ (PR `#867`, `mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+68{,}717{,}108{,}141$ |
| Monotonicity from $n = 2{,}111$ (PR `#877`, `mrcoven94-28`, $44 \times 48$ single-hole 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+68{,}716{,}291{,}373$ |
| Monotonicity from $n = 3{,}583$ (PR `#885`, `mrcoven94-29`, $56 \times 64$ single-hole 3-Level Octet-Bridge grid) | Elementary monotonicity bound | $3{,}202{,}770$ | $+68{,}714{,}198{,}754$ |
| Monotonicity from $n = 6{,}143$ (PR `#892`, `mrcoven94-30`, $64 \times 96$ single-hole 4-Level Hexadecet-Bridge grid) | Elementary monotonicity bound | $9{,}421{,}872$ | $+68{,}707{,}979{,}652$ |
| Monotonicity from $n = 20{,}479$ (PR `#898`, `mrcoven94-31`, $128 \times 160$ single-hole 5-Level + 2L Hadamard–Cauchy grid) | Elementary monotonicity bound | $104{,}795{,}842$ | $+68{,}612{,}605{,}682$ |
| Monotonicity from $n = 131{,}071$ ($M_{17}$, `mrcoven94-32`, $256 \times 512$ single-hole 6L/7L + 3L/4L Hadamard–Cauchy grid) | Elementary monotonicity bound | $4{,}294{,}497{,}636$ | $+64{,}422{,}903{,}888$ |
| **This witness (`mrcoven94-33`)** | **Mersenne prime $M_{19} = 2^{19} - 1 = 524{,}287$ ($512 \times 1{,}024 - 1$, 7L/8L Bridge + 4L/5L Constant-Sign Hadamard–Cauchy Cascade + Bitmask $k$-Group $\pm$-Paired + Layer-Top HiGHS MILP, `99.99774%` of ceiling)** | **$68{,}717{,}401{,}524$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 524{,}287$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`#867`, `mrcoven94-27`), $2{,}111$ (`#877`, `mrcoven94-28`), $3{,}583$ (`#885`, `mrcoven94-29`), $6{,}143$ (`#892`, `mrcoven94-30`), $20{,}479$ (`#898`, `mrcoven94-31`), $131{,}071$ (`mrcoven94-32`), and **$524{,}287$ (`mrcoven94-33`)**). The unrestricted maximum $\gamma(524{,}287)$ remains open (this submission claims no upper bound on $\gamma(524{,}287)$; the universal bound $\gamma(524{,}287) \le \lfloor\binom{524{,}287}{2}/2 - 524{,}287/4\rfloor = \lfloor 68{,}718{,}952{,}448.75\rfloor = 68{,}718{,}952{,}448$ means this witness reaches **$68{,}717{,}401{,}524 / 68{,}718{,}952{,}448 = 99.997743\%$** of the universal ceiling, **$99.997362\%$ of $n^2/4 = 68{,}719{,}214{,}592.25$**, and **$99.997552\%$ of $\frac{1}{2}\binom{n}{2} = 68{,}719{,}083{,}520.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, CSR Sparse Dual-Verified $H$, and 9-Depth Constant-Sign Dominance Cascade

The 524,287-leaf pair decomposes as a **pure power-of-2 $\times$ power-of-2 single-hole $512 \times 1{,}024$ incomplete grid** ($2^9 \times 2^{10} - 1 = 2^{19} - 1 = 524{,}287$) with its unique vacant cell at `(row 511, col 1023)`:

- **Rows `0..510` (511 full rows):** each row $r$ holds all 1,024 leaves $1024r, 1024r + 1, \dots, 1024r + 1023$.
- **Row `511` (hole row):** holds 1,023 leaves `523264..524286`, with column `1023` vacant.
- **Columns `0..1022` (1,023 full columns):** each column $c$ holds 512 leaves $\{1024r + c : 0 \le r \le 511\}$.
- **Column `1023` (hole column):** holds 511 leaves $\{1024r + 1023 : 0 \le r \le 510\}$.

Five mathematical and algorithmic advances enabled certifying **$68{,}717{,}401{,}524$ (`99.99774%`)** over **$6.0258 \times 10^{461}$ ($2^{1{,}534}$)** top-sign pairs in **`53.30 s` container wall (`34.96 s` user CPU, `238.43 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact $O(n)$ Set-Theoretic Graft-Zero Proof (`274,072,077,825` Zeros) & Per-Frontier CSR Sparse Dual-Verified $A, B, C$ Engine:**
   The full $524{,}286 \times 524{,}286$ matrix $H$ has $274{,}875{,}809{,}796$ ($> 274.87$ billion!) entries, of which $274{,}072{,}077{,}825$ are graft–graft entries proven identically zero by the exact leaf-to-grid injection `seen[row_of[x] * 1024 + col_of[x]] == 1` (`|leaves(p) ∩ leaves(q)| <= |F_L[r] ∩ F_R[c]| <= 1`). The remaining $B$ (`511 × 523,263`, only **`2,424,864`** nonzeros) and $C^\mathsf{T}$ (`1,023 × 523,775`, only **`2,637,865`** nonzeros) are stored in compact flat CSR `array('i')` buffers (computing graft bitmasks one frontier clade at a time to keep transient mask RAM under `0.3 MiB`) and verified entry-for-entry across all `1,047,038` graft splits by **two completely independent exact algorithms**:
   - **Method 1 (Child-Partitioned Top-Down Bitmask Determinant):** Walks the top tree from root carrying exact child-restricted masks `(uc, ud)`, skipping any subtree where either side vanishes (mathematically proving $H_{w, q} = 0$ for every descendant $w$).
   - **Method 2 (Independent Zero-Bitmask Verification):** Direct pairwise top-tree LCA tallying for small splits ($|cq| + |dq| \le 16$), precomputed left/right ancestor-chain integer count-DP for $16 < |cq| + |dq| \le 64$, and branchless $k_T$-node bottom-up postorder integer count-DP for $|cq| + |dq| > 64$, asserting exact dictionary equality `d1 == d2` on every single one of all `1,047,038` graft rows!
   - **$A$ (`511 × 1,023 = 522,753` entries):** Verified via grid-occupancy accounting across all $522{,}753$ entries (`522,643` outside-support zeros explicitly asserted; `same_row + same_col + off_grid = 268,172,289 + 133,955,073 + 137,036,039,679 = 137,438,167,041 == C(524287, 2)`), plus all $10 \times 11 = 110$ active entries cross-checked directly via $O(n)$ `bytearray` $\to$ `int.from_bytes` full $524{,}287$-bit leaf-bitmask determinants!

2. **Exact Constant-Sign Dominance Theorem for 4-Level ($B$) and 5-Level ($C$) Hadamard–Cauchy Cascades:**
   Because $R = 512 = 16 \times 32$ (`16` 32-blocks = $6$ quad-swapped + $10$ normal) and $C = 1{,}024 = 16 \times 64$ (`16` 64-blocks = $6$ quint-swapped + $10$ normal), our **Two-Case Constant-Sign Dominance Theorem** for any zero-sum orthogonal $n_r \times m$ sign matrix $M$ ($M^\mathsf{T} M = n_r I_m$, verified via `nr`-bit XOR `bit_count()`) paired with $Q_{\mathrm{sw}}$ constant `$+4$` swapped splits ($4 Q_{\mathrm{sw}} > m$) certifies **all nine** lower depths in closed form using pure Sylvester Walsh–Hadamard submatrices ($H_{512}, H_{1024}, H_{2048}, H_{4096}, H_{8192}$):
   - **Case 1 ($4|Z| \ge m$, $|Z| \le Q_{\mathrm{sw}} - 2$):** Every full row $4Z + (Mx)_r$ keeps constant sign $\operatorname{sgn}(Z)$, so zero column sums give $F(x, Z) \le n_r \cdot 4|Z| + 1 + |b| \le n_r(4Q_{\mathrm{sw}} - 8) + 1 + |b| < n_r \cdot 4Q_{\mathrm{sw}} - 1 + |b|$.
   - **Case 2 ($4|Z| < m$):** Letting $Z_{\max}$ be the largest integer $\equiv Q_{\mathrm{sw}} \pmod 2$ with $4 Z_{\max} < m$, pure-integer Cauchy–Schwarz proves $F(x, Z) \le n_r \cdot 4 Z_{\max} + \lfloor \sqrt{n_r^2 m} \rfloor + 1 + |b| < n_r \cdot 4Q_{\mathrm{sw}} - 1 + |b|$ universally for every $b \in \mathbb{Z}$!
   - **$B$ (7-level bridge, `Q_br = (1,1,1,1,1,1,1)`, `264,569,253` cross-zeros proven):** D0 (`1024 × 160`, $Q_{\mathrm{sw}} = 48$, $Z_{\max} = 38$, $\mathrm{cs\_ub} = 12{,}952$, margin **`+28,006`**), D1 (`2048 × 80`, $Q_{\mathrm{sw}} = 24$, $Z_{\max} = 18$, margin **`+30,833`**), D2 (`4096 × 40`, $Q_{\mathrm{sw}} = 12$, $Z_{\max} = 8$, margin **`+39,629`**), D3 (`8192 × 20`, $Q_{\mathrm{sw}} = 6$, $Z_{\max} = 4$, margin **`+28,899`**) — collapsing $2^{390}$ vectors to `217,600` exact integer steps!
   - **$C$ (8-level bridge, `Q_br = (1,1,1,1,1,1,1,1)`, `532,790,673` cross-zeros proven):** D0 (`512 × 320`, $Q_{\mathrm{sw}} = 96$, $Z_{\max} = 78$, $\mathrm{cs\_ub} = 9{,}158$, margin **`+27,704`**), D1 (`1024 × 160`, margin **`+28,006`**), D2 (`2048 × 80`, margin **`+30,833`**), D3 (`4096 × 40`, margin **`+39,629`**), D4 (`8192 × 20`, margin **`+28,899`**) — collapsing $2^{806}$ vectors to `872,960` exact integer steps!

3. **Exact 64-Bit Bitmask-Accelerated $k$-Group Separable $\pm$-Paired Certification ($16$ Groups on $B$, $32$ Groups on $C$) & Complete Hypercubes:**
   - **$B$ Depth 4 (`m_z = 10`, $16$ decoupled groups of $m_a = 6$ cherries, $8\times$ repeated `64`-pair blocks)** and **$C$ Depth 5 (`m_z = 10`, $32$ decoupled groups of $m_a = 6$ cherries, $4\times$ repeated `64`-pair blocks):** Discovering exact $\pm$-pairs, collapsing identical weighted pairs (`64` weighted pairs/group + `1` bridge pair), and evaluating $\sum_r \max(|p_r|, |q_r|) = \sum_r \max(0, |p_r| - 6) + 2\sum_{t \in \{2, 4, 6\}} \operatorname{bit\_count}(M_p(t) \mid M_q(t))$ via three 64-bit bitwise ORs certifies all $2^{106}$ vectors on $B$ (`258,469` group checks) and all $2^{202}$ vectors on $C$ (`520,136` group checks) in under one second!
   - **Upper-Middle Depths (`B` D5/D6, `C` D6/D7):** Exact zero-variance complete hypercubes (`256 × 2^7 = 32,768` rows, constant `71,680`; `8,192 × 2^3 = 65,536` rows, constant `98,304`) evaluated via weight-collapsed reflected Gray code (`256 + 16 + 8 = 272` states on each side).
   - **Total Exact 1-Side Reduction:** Certifies all $2^{511} + 2^{1{,}023} \approx 8.9885 \times 10^{307}$ 1-side vectors in only `1,869,709` pure-integer evaluations (`2,393,997` including all `512 × 1,024 = 524,288` lossless rank-1 grouped active-top pairs) — an astonishing **$4.8074 \times 10^{301}\times$** exact 1-side reduction ($1.4074 \times 10^{148}\times$ on $B$, $6.4509 \times 10^{301}\times$ on $C$)!

4. **Symmetric `L4_cat × R4_cat` Top Trees (`10 × 11` Active Block) & Exact Global HiGHS MILP:**
   - **Left active weights (`L4_cat` on 4 128-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 128, 128)` ($\sum w_i = 511$, $\sum w_i^2 = 54{,}613$).
   - **Right active weights (`R4_cat` on 4 256-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 256, 256, 256)` ($\sum w_j = 1{,}023$, $\sum w_j^2 = 218{,}453$).
   - Rank-1 active top–top block $A_{\mathrm{act}} = -w_L w_R^\mathsf{T}$ (`10 × 11`, $\|A\|_F^2 = 54{,}613 \times 218{,}453 = 11{,}930{,}373{,}689$, $\max|x^\mathsf{T} A y| = 522{,}753$, $P_{\mathrm{off}} = 137{,}036{,}039{,}679$, $\mathbb{E}[\mathrm{off}] = 68{,}518{,}019{,}839.50$, $\min\mathrm{off} = 68{,}517{,}758{,}463$).
   - Fast C++20 $k$-group smooth-potential SA (`7.66M` moves on $B \to 3{,}366$, `7.57M` moves on $C \to 6{,}728$) + exact 32-variable global Layer-Top HiGHS MILP (`131,071` full 4-leaf + `1` hole 3-leaf trees on both sides, collapsing all $1{,}024 \times 2{,}048$ coupling constraints losslessly to $8 \times 8 = 64$ exact constraints) attained **`crt(T) = 68,717,401,524`** (`G = 3,363,993`).

5. **Extreme Tightness & Compact Cryptographically Pinned Witness:**
   Across all $2^{1{,}534} \approx 6.0258 \times 10^{461}$ top-sign pairs, only **`4.3374 × 10^{306}` (`307` digits; `7.1981 × 10^{-154}%`, one in `1.3893 × 10^{155}`)** attain `G = 3,363,993`, corresponding to an exact **`96,022`-digit** count (`1.0439 × 10^{96,021}`, SHA-256 `523b361dae333e4df03a75f262703f181b2d11940570fb7f40accf1cf2a15313`) of complete ordered layout pairs out of $2^{1{,}048{,}572}$. Because Sylvester Hadamard entries and complete hypercubes are formulaic, the entire 524,287-leaf tanglegram (`9.21 MB` of raw Newick strings!) is deterministically generated from a `~12.3 KB` exact hex + MILP multiplicity specification (`run.py` = `84,321 B`) and cryptographically pinned by streaming canonical Newick & layout SHA-256 digests:
   - `left_newick` (`4,607,471 B`): `2cb85c892b2acf7d294f74301bb3468ff32c3fe5000caf8fce2afd987cdcab42`
   - `right_newick` (`4,607,471 B`): `47e285b77c2cea07d02370218727c4ebef31fc6a854c4b59dd75f6ceffd186a0`
   - `attaining_pi_L`: `aa52a47889726b1104d3d95bc2796b7f400d7d26f346cacdcef14c00216e92d6`
   - `attaining_pi_R`: `1d6b77d2ef0a8199b29cbf54604425c5aafa70561f470c055978e91993d381fe`

---

## Exactness Proof, Built-In Self-Tests, and Independent Zero-Assumption C++20 Audit

`run.py` uses **only the Python 3.12 standard library (`array`, `hashlib`, `json`, `sys`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages; `-O`/`-OO` exits `1`). Before verifying $M_{19} = 524{,}287$, `run.py` executes six mandatory self-tests:
1. **6-leaf full double enumeration (`1,024` layouts, `crt = 3`):** Brute-force $O(n^2)$ inversions vs signed-agreement $H$ on every layout pair.
2. **Published 8-leaf control (`gamma(8) = 9`, Billey–Konvalinka–Matsen 2017):** Exact $H$-matrix enumeration (`G = 10`, `crt = 9`).
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control:** Cross-checks weight-collapsed `_gray_enum_bucket_weighted` + `_merge_buckets` bit-for-bit against direct $2^3$ enumeration.
4. **Constant-Sign Dominance Hadamard–Cauchy control on $H_{16}$ (`(m=8, Q_sw=3)` and `(m=6, Q_sw=4)`, exercising BOTH Case 1 and Case 2):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned brute force across all `22` `(b, sh)` queries.
5. **Bitmask-accelerated $k$-group separable $\pm$-paired control (`3` groups, repeated pairs, `t = 1` active pruning):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned non-paired brute force across all `14` `(b, sh)` queries.
6. **255-leaf ($16 \times 16 - 1$) CSR sparse dual-verified block vs full $254 \times 254$ $H$ and `inversions_fenwick` vs direct $O(n^2)$ inversions:** Exact entry-for-entry agreement across all $64{,}516$ matrix entries and all $32{,}385$ pairs.

After proving $G = 3{,}363{,}993$ and $\operatorname{crt}(T) = (137{,}438{,}167{,}041 - 3{,}363{,}993) / 2 = \mathbf{68{,}717{,}401{,}524}$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 3{,}363{,}993$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity on all $1{,}048{,}573$ clades of $L$ and $R$, and verifies `inversions_fenwick(pi_L, pi_R) == 68717401524`.

Separately offline, a zero-assumption C++20 auditor (`audit_m19.cpp`) parsed the **raw `4,607,471`-byte literal Newick strings `left_newick`, `right_newick` and raw permutations `pi_L`, `pi_R`** (after explicitly asserting all four SHA-256 digests matched Docker Run 1 stdout line 1 bit-for-bit!), verified all rooted binary tree axioms on `{0..524286}` and clade contiguity across all $1{,}048{,}573$ clades, verified `crt = 68,717,401,524` by **BOTH Fenwick tree AND independent Merge-Sort** (plus $O(n^2)$ 4,096-prefix cross-check), verified all $274{,}072{,}077{,}825$ graft–graft zeros + $10{,}000$ random full $524{,}288$-bit bitset checks, verified **ALL $511 \times 1{,}023 = 522{,}753$ entries of $A$ via full $524{,}288$-bit bitset determinants**, rebuilt $B$ and $C$ independently by **direct pairwise LCA tallying over ALL $402{,}127{,}362$ same-row and same-column leaf pairs**, evaluated upper levels via direct non-Gray dot products, evaluated **ALL $16$ groups of $B$ D4 and ALL $32$ groups of $C$ D5 EXHAUSTIVELY WITH ZERO PRUNING, NO $\pm$-PAIRING, NO BITMASK SHORTCUT, AND NO $-b$ SHORTCUT**, independently verified all $9$ Constant-Sign Dominance Hadamard–Cauchy closed-form depths and the full ungrouped $1{,}024 \times 2{,}048$ active top–top dot product with exact arbitrary-precision `ScaledBig` arithmetic, and cross-checked optimal + $500$ random unprojected full top-sign pairs directly against raw $A, B, C$ — matching every single field, all **307 digits** of `minimizing_top_sign_pairs`, and the exact SHA-256 of all **96,022 digits** of `minimizing_complete_layout_pairs` (`523b361dae333e4df03a75f262703f181b2d11940570fb7f40accf1cf2a15313`) bit-for-bit in `23.36 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** **`53.30 s`** / **`53.51 s`** across two consecutive standalone runs (inner `getrusage`: **49.26 s** wall, **34.96 s** user CPU, **0.27 s** sys CPU)
- **Peak RSS:** `244,148 KiB` (**238.43 MiB**)
- **Stdout:** `17,451 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["68717401524", "68717401524"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `hashlib`, `json`, `sys`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-32` ($M_{17} = 131{,}071 \to 4{,}294{,}497{,}636$), PR `#898` (`mrcoven94-31`, $n = 20{,}479 \to 104{,}795{,}842$), PR `#892` (`mrcoven94-30`, $n = 6{,}143 \to 9{,}421{,}872$), PR `#885` (`mrcoven94-29`, $n = 3{,}583 \to 3{,}202{,}770$), PR `#877` (`mrcoven94-28`, $n = 2{,}111 \to 1{,}110{,}151$), PR `#867` (`mrcoven94-27`, $n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
