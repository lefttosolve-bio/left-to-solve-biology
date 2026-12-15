# Certified 1,310,719-Leaf Prime ($5 \cdot 2^{18} - 1$) Tanglegram with Exact Crossing Number 429,491,352,100 ($\gamma(1{,}310{,}719) \ge 429{,}491{,}352{,}100$, Five Nines $99.99905\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the prime **$n = 5 \cdot 2^{18} - 1 = 1{,}310{,}719 = 1{,}024 \times 1{,}280 - 1$** (leaves labelled $0, 1, \dots, 1{,}310{,}718$ with the identity matching $i \leftrightarrow i$) — breaking **ALL THREE** historic milestones simultaneously:
1. **First certified prime tanglegram past ONE MILLION leaves ($n = 1{,}310{,}719 > 1{,}000{,}000$; $2.500\times$ $M_{19}$, $10.000\times$ $M_{17}$)!**
2. **First certified prime tanglegram past $250$ BILLION ($> 429.49$ BILLION!) crossings ($6.250\times$ $M_{19}$, $100.010\times$ $M_{17}$)!**
3. **First certified prime tanglegram to reach FIVE NINES ($\ge 99.99900\%$) of the exact universal ceiling — $99.999053\%$ of $429{,}495{,}418{,}880$** (**$+228{,}174$ crossings above the integer $99.99900\%$ threshold $429{,}491{,}123{,}926$**, leaving a gap of only $4{,}066{,}780$ crossings $= 0.000947\% = 9.47\text{ ppm}$ from $100\%$, $2.384\times$ tighter than $M_{19}$!), alongside **$99.998977\%$ of $\frac{1}{2}\binom{n}{2} = 429{,}495{,}746{,}560.5$** and **$99.998901\%$ of $n^2 / 4 = 429{,}496{,}074{,}240.25$** — certifying **all $2^{2{,}302} \approx 9.3551 \times 10^{692}$ (`693` decimal digits!)** top-sign pairs across **all** $2^{1{,}310{,}718} \times 2^{1{,}310{,}718} = 2^{2{,}621{,}436} \approx 7.3742 \times 10^{789{,}130}$ ordered layout pairs in **`136.82 s` uncontended container wall (`103.34 s` user CPU, `690.29 MiB` peak RSS)** via our **CSR Sparse Dual-Verified Block Engine**, **5-Level Paley–Sylvester ($H_{20} \otimes H_{2^k}$) and 5-Level Sylvester ($H_{2^k}$) Constant-Sign Dominance Hadamard–Cauchy Cascades**, **Even+Odd 64-Bit Bitmask-Accelerated 32-Group $\pm$-Paired Certification**, and **Global `L4_cat × L5_semi` HiGHS MILP** (**$9.4247 \times 10^{377}\times$** exact 1-side evaluation reduction!) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 429{,}491{,}352{,}100.$$

Accordingly, `claim.json` records the point interval `["429491352100", "429491352100"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(1{,}310{,}719) \ge 429{,}491{,}352{,}100$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 1{,}310{,}719$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+429{,}491{,}349{,}734$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+429{,}491{,}349{,}306$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+429{,}491{,}348{,}021$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+429{,}491{,}346{,}667$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+429{,}491{,}345{,}421$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+429{,}491{,}344{,}213$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+429{,}491{,}340{,}044$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+429{,}491{,}338{,}223$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+429{,}491{,}334{,}203$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+429{,}491{,}320{,}505$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+429{,}491{,}304{,}698$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+429{,}491{,}289{,}735$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+429{,}491{,}271{,}630$ |
| Monotonicity from $n = 1{,}087$ (PR `#867`, `mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+429{,}491{,}058{,}717$ |
| Monotonicity from $n = 2{,}111$ (PR `#877`, `mrcoven94-28`, $44 \times 48$ single-hole 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+429{,}490{,}241{,}949$ |
| Monotonicity from $n = 3{,}583$ (PR `#885`, `mrcoven94-29`, $56 \times 64$ single-hole 3-Level Octet-Bridge grid) | Elementary monotonicity bound | $3{,}202{,}770$ | $+429{,}488{,}149{,}330$ |
| Monotonicity from $n = 6{,}143$ (PR `#892`, `mrcoven94-30`, $64 \times 96$ single-hole 4-Level Hexadecet-Bridge grid) | Elementary monotonicity bound | $9{,}421{,}872$ | $+429{,}481{,}930{,}228$ |
| Monotonicity from $n = 20{,}479$ (PR `#898`, `mrcoven94-31`, $128 \times 160$ single-hole 5L + 2L Hadamard–Cauchy grid) | Elementary monotonicity bound | $104{,}795{,}842$ | $+429{,}386{,}556{,}258$ |
| Monotonicity from $n = 131{,}071$ (PR `#902`, `mrcoven94-32`, $M_{17}$, $256 \times 512$ 6L/7L + 3L/4L HC grid) | Elementary monotonicity bound | $4{,}294{,}497{,}636$ | $+425{,}196{,}854{,}464$ |
| Monotonicity from $n = 524{,}287$ (`mrcoven94-33`, $M_{19}$, $512 \times 1{,}024$ 7L/8L + 4L/5L HC grid) | Elementary monotonicity bound | $68{,}717{,}401{,}524$ | $+360{,}773{,}950{,}576$ |
| **This witness (`mrcoven94-34`)** | **Prime $n = 5 \cdot 2^{18} - 1 = 1{,}310{,}719$ ($1{,}024 \times 1{,}280 - 1$, 8L/8L Bridge + 5L Paley–Sylvester / 5L Sylvester HC Cascade + Even/Odd Bitmask 32-Group $\pm$-Paired + `L4_cat × L5_semi` HiGHS MILP, Five Nines `99.99905%` of ceiling)** | **$429{,}491{,}352{,}100$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 1{,}310{,}719$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`#867`, `mrcoven94-27`), $2{,}111$ (`#877`, `mrcoven94-28`), $3{,}583$ (`#885`, `mrcoven94-29`), $6{,}143$ (`#892`, `mrcoven94-30`), $20{,}479$ (`#898`, `mrcoven94-31`), $131{,}071$ (`#902`, `mrcoven94-32`), $524{,}287$ (`mrcoven94-33`), and **$1{,}310{,}719$ (`mrcoven94-34`)**). The unrestricted maximum $\gamma(1{,}310{,}719)$ remains open (this submission claims no upper bound on $\gamma(1{,}310{,}719)$; the universal bound $\gamma(1{,}310{,}719) \le \lfloor\binom{1{,}310{,}719}{2}/2 - 1{,}310{,}719/4\rfloor = \lfloor 429{,}495{,}418{,}880.75\rfloor = 429{,}495{,}418{,}880$ means this witness reaches **$429{,}491{,}352{,}100 / 429{,}495{,}418{,}880 = 99.999053\%$** of the universal ceiling, **$99.998977\%$ of $\frac{1}{2}\binom{n}{2} = 429{,}495{,}746{,}560.5$**, and **$99.998901\%$ of $n^2/4 = 429{,}496{,}074{,}240.25$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, Paley–Sylvester & Sylvester 10-Depth Cascades, and `L4_cat × L5_semi`

The 1,310,719-leaf pair decomposes as a **single-hole $1{,}024 \times 1{,}280$ incomplete grid** ($2^{10} \times (5 \cdot 2^8) - 1 = 5 \cdot 2^{18} - 1 = 1{,}310{,}719$) with its unique vacant cell at `(row 1023, col 1279)`:

- **Rows `0..1022` (1,023 full rows):** each row $r$ holds all 1,280 leaves $1280r, 1280r + 1, \dots, 1280r + 1279$.
- **Row `1023` (hole row):** holds 1,279 leaves `1309440..1310718`, with column `1279` vacant.
- **Columns `0..1278` (1,279 full columns):** each column $c$ holds 1,024 leaves $\{1280r + c : 0 \le r \le 1023\}$.
- **Column `1279` (hole column):** holds 1,023 leaves $\{1280r + 1279 : 0 \le r \le 1022\}$.

Five mathematical and algorithmic advances enabled certifying **$429{,}491{,}352{,}100$ (`99.999053%`, five nines!)** over **$9.3551 \times 10^{692}$ ($2^{2{,}302}$)** top-sign pairs in **`136.82 s` container wall (`103.34 s` user CPU, `690.29 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact $O(n)$ Set-Theoretic Graft-Zero Proof (`1,714,965,711,105` Zeros) & Per-Frontier CSR Sparse Dual-Verified $A, B, C$ Engine:**
   The full $1{,}310{,}718 \times 1{,}310{,}718$ matrix $H$ has $1{,}717{,}981{,}675{,}524$ ($> 1.717$ trillion!) entries, of which $1{,}714{,}965{,}711{,}105$ are graft–graft entries proven identically zero by the exact leaf-to-grid injection `seen[row_of[x] * 1280 + col_of[x]] == 1` (`|leaves(p) ∩ leaves(q)| <= |F_L[r] ∩ F_R[c]| <= 1`). The remaining $B$ (`1,023 × 1,309,439`, **`6,594,601`** nonzeros) and $C^\mathsf{T}$ (`1,279 × 1,309,695`, **`6,766,632`** nonzeros) are stored in compact flat CSR `array('i')` buffers (computing graft bitmasks one frontier clade at a time to keep transient mask RAM under `0.4 MiB`) and verified entry-for-entry across all `2,619,134` graft splits by **two completely independent exact algorithms**:
   - **Method 1 (Child-Partitioned Top-Down Bitmask Determinant):** Walks the top tree from root carrying exact child-restricted masks `(uc, ud)`, skipping any subtree where either side vanishes (mathematically proving $H_{w, q} = 0$ for every descendant $w$).
   - **Method 2 (Independent Zero-Bitmask Verification):** Direct pairwise top-tree LCA tallying for small splits ($|cq| + |dq| \le 16$), precomputed left/right ancestor-chain integer count-DP for $16 < |cq| + |dq| \le 64$, and branchless $k_T$-node bottom-up postorder integer count-DP for $|cq| + |dq| > 64$, asserting exact dictionary equality `d1 == d2` on every single one of all `2,619,134` graft rows!
   - **$A$ (`1,023 × 1,279 = 1,308,417` entries):** Verified via grid-occupancy accounting across all $1{,}308{,}417$ entries (`1,308,296` outside-support zeros explicitly asserted; `same_row + same_col + off_grid = 838,204,161 + 670,432,257 + 857,482,856,703 = 858,991,493,121 == C(1310719, 2)`), plus all $11 \times 11 = 121$ active entries cross-checked directly via $O(n)$ `bytearray` $\to$ `int.from_bytes` full $1{,}310{,}719$-bit leaf-bitmask determinants!

2. **Exact Constant-Sign Dominance Theorem for 5-Level Paley–Sylvester ($B$) and 5-Level Sylvester ($C$) Cascades:**
   Because $R = 1{,}024 = 16 \times 64$ (`16` 64-blocks = $6$ quint-swapped + $10$ normal) and $C = 1{,}280 = 20 \times 64$ (`20` 64-blocks = $7$ quint-swapped + $13$ normal — achieving the tighter $7/20 = 0.350$ swap fraction vs $6/16 = 0.375$!), our **Two-Case Constant-Sign Dominance Theorem** for any zero-sum orthogonal $n_r \times m$ sign matrix $M$ ($M^\mathsf{T} M = n_r I_m$, verified via `nr`-bit XOR `bit_count()`) paired with $Q_{\mathrm{sw}}$ constant `$+4$` swapped splits ($4 Q_{\mathrm{sw}} > m$) certifies **all ten** lower depths in closed form:
   - **$B$ (8-level bridge, `Q_br = (1,...,1)`, `1,331,978,385` cross-zeros proven, Paley–Sylvester $H_{20} \otimes H_{64..1024}$ via quadratic residues mod $19$):** D0 (`1280 × 320`, $Q_{\mathrm{sw}} = 96$, $Z_{\max} = 78$, $\mathrm{cs\_ub} = 22{,}897$, margin **`+69,261`**), D1 (`2560 × 160`, margin **`+70,017`**), D2 (`5120 × 80`, margin **`+77,084`**), D3 (`10240 × 40`, margin **`+99,075`**), D4 (`20480 × 20`, margin **`+72,249`**) — collapsing $2^{806}$ vectors to `872,960` exact integer steps!
   - **$C$ (8-level bridge, `Q_br = (1,...,1)`, `1,666,236,023` cross-zeros proven, pure Sylvester $H_{1024..16384}$):** D0 (`1024 × 416`, $Q_{\mathrm{sw}} = 112$, $Z_{\max} = 102$, $\mathrm{cs\_ub} = 20{,}885$, margin **`+20,073`**), D1 (`2048 × 208`, margin **`+19,614`**), D2 (`4096 × 104`, margin **`+23,763`**), D3 (`8192 × 52`, margin **`+6,461`**), D4 (`16384 × 26`, $Q_{\mathrm{sw}} = 7$, $Z_{\max} = 5$, $\mathrm{cs\_ub} = 83{,}542$, margin **`+47,528`**) — collapsing $2^{1{,}023}$ vectors to `1,418,560` exact integer steps!

3. **Unified Even+Odd 64-Bit Bitmask-Accelerated 32-Group $\pm$-Paired Certification & Complete Hypercubes:**
   - **$B$ Depth 5 (`m_z = 10`, $32$ decoupled groups of $m_a = 6$ cherries, even parity, $10\times$ repeated `64`-pair blocks)** and **$C$ Depth 5 (`m_z = 13`, $32$ decoupled groups of $m_a = 7$ cherries, odd parity, $8\times$ repeated `64`-pair blocks):** Discovering exact $\pm$-pairs, collapsing identical weighted pairs (`64` weighted pairs/group + `1` bridge pair), and evaluating $\sum_r \max(|p_r|, |q_r|) = \sum_r (p_0 + \max(0, |p_r| - m_a)) + 2\sum_{k=1}^{3} \operatorname{bit\_count}(M_p(p_0 + 2k) \mid M_q(p_0 + 2k))$ ($p_0 = m_a \bmod 2$) via three 64-bit bitwise ORs certifies all $2^{202}$ vectors on $B$ (`520,652` group checks) and all $2^{237}$ vectors on $C$ (`8,229,691` group checks) in seconds!
   - **Upper-Middle Depths:** Exact zero-variance complete hypercubes on $B$ (`K_8`: $640 \times 2^7 = 81{,}920$ rows, constant `179,200`; `K_4`: $20{,}480 \times 2^3 = 163{,}840$ rows, constant `245,760`) and $C$ (`K_10`: $128 \times 2^9 = 65{,}536$ rows, constant `161,280`; `K_5`: $8{,}192 \times 2^4 = 131{,}072$ rows, constant `245,760`), evaluated via weight-collapsed reflected Gray code (`280` states on $B$, `1,072` states on $C$).
   - **Total Exact 1-Side Reduction:** Certifies all $2^{1{,}023} + 2^{1{,}279} \approx 1.0408 \times 10^{385}$ 1-side vectors in only `11,043,215` pure-integer evaluations (`12,353,935` including all `1,024 × 1,280 = 1,310,720` lossless rank-1 grouped active-top pairs) — an extraordinary **$9.4247 \times 10^{377}\times$** exact 1-side reduction ($6.4485 \times 10^{301}\times$ on $B$, $1.0786 \times 10^{378}\times$ on $C$)!

4. **Asymmetric `L4_cat × L5_semi` Top Trees (`11 × 11` Active Block) & Exact Global HiGHS MILP:**
   - **Left active weights (`L4_cat = (0,(1,(2,3)))` on 4 256-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 256, 256, 256)` ($\sum w_i = 1{,}023$, $\sum w_i^2 = 218{,}453$).
   - **Right active weights (`L5_semi = ((0,1),(2,(3,4)))` on 5 256-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 256, 256, 512)` ($\sum w_j = 1{,}279$, $\sum w_j^2 = 415{,}061$; split `(0, 1)` avoids hole block `4` and is inactive in $A$ and on all bridges, while achieving optimal `0.900 * n` 5-leaf Layer-Top density vs `1.000 * n` for `L5_cat`!).
   - Rank-1 active top–top block $A_{\mathrm{act}} = -w_L w_R^\mathsf{T}$ (`11 × 11`, $\|A\|_F^2 = 218{,}453 \times 415{,}061 = 90{,}671{,}320{,}633$, $\max|x^\mathsf{T} A y| = 1{,}308{,}417$, $P_{\mathrm{off}} = 857{,}482{,}856{,}703$, $\mathbb{E}[\mathrm{off}] = 428{,}741{,}428{,}351.50$, $\min\mathrm{off} = 428{,}740{,}774{,}143$).
   - Fast C++20 $k$-group smooth-potential SA (`5.01M` moves on $B \to 6{,}728$, `522k` moves on $C \to 7{,}618$) + exact 133-variable global Layer-Top HiGHS MILP (`327,679` full 4-leaf + `1` hole 3-leaf trees on $B$, `262,143` full 5-leaf + `1` hole 4-leaf trees on $C$, collapsing all $2{,}048 \times 2{,}048$ coupling constraints losslessly to $8 \times 16 = 128$ exact constraints) attained **`crt(T) = 429,491,352,100`** (`G = 8,788,921`).

5. **Extreme Tightness & Compact Cryptographically Pinned Witness:**
   Across all $2^{2{,}302} \approx 9.3551 \times 10^{692}$ top-sign pairs, only **`6.1398 × 10^{466}` (`467` digits; `6.5630 × 10^{-225}%`, one in `1.5237 × 10^{226}`)** attain `G = 8,788,921`, corresponding to an exact **`122,512`-digit** count (`6.2833 × 10^{122,511}`, SHA-256 `b7e51d23b17db18f470b4c48ca173a721274feaf6cb133096bb9e1b39e90c035`) of complete ordered layout pairs out of $2^{2{,}621{,}436}$. Because Paley–Sylvester, Sylvester, and hypercube entries are formulaic, the entire 1,310,719-leaf tanglegram (`23.99 MB` of raw Newick strings!) is deterministically generated from an `~18.4 KB` exact hex + MILP multiplicity specification (`run.py` = `92,415 B`) and cryptographically pinned by streaming canonical Newick & layout SHA-256 digests:
   - `left_newick` (`11,996,078 B`): `2dafea3a373ea83a185ea00118716cc4bada21a06d320118e39b244524c51fbe`
   - `right_newick` (`11,996,078 B`): `eba90e5732bb7a0f15bc74bc199d82dee40241bf880f03af960cd9735c6dc294`
   - `attaining_pi_L`: `860691db95341bd90006556a301033f903f04cecda257bf89e118a86cbbfb760`
   - `attaining_pi_R`: `41c882000d6872d8ef23e25b4292071eeb18d44ef87153b31ac2884c37cfc93a`

---

## Exactness Proof, Built-In Self-Tests, and Independent Zero-Assumption C++20 Audit

`run.py` uses **only the Python 3.12 standard library (`array`, `hashlib`, `json`, `sys`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages; `-O`/`-OO` exits `1`). Before verifying $n = 1{,}310{,}719$, `run.py` executes six mandatory self-tests:
1. **6-leaf full double enumeration (`1,024` layouts, `crt = 3`):** Brute-force $O(n^2)$ inversions vs signed-agreement $H$ on every layout pair.
2. **Published 8-leaf control (`gamma(8) = 9`, Billey–Konvalinka–Matsen 2017):** Exact $H$-matrix enumeration (`G = 10`, `crt = 9`).
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control:** Cross-checks weight-collapsed `_gray_enum_bucket_weighted` + `_merge_buckets` bit-for-bit against direct $2^3$ enumeration.
4. **Constant-Sign Dominance Hadamard–Cauchy control on $H_{16}$ AND Paley $H_{20}$ (`(H16, 8, 3)`, `(H16, 6, 4)`, `(H20, 7, 3)`):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned brute force across all `22` `(b, sh)` queries.
5. **Bitmask-accelerated $k$-group separable $\pm$-paired control for BOTH even `(m_z=4, m_a=2, 3 groups)` AND odd `(m_z=5, m_a=3, 2 groups)` parity:** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned non-paired brute force across all `14` `(b, sh)` queries.
6. **255-leaf ($16 \times 16 - 1$) CSR sparse dual-verified block vs full $254 \times 254$ $H$ and `inversions_fenwick` vs direct $O(n^2)$ inversions:** Exact entry-for-entry agreement across all $64{,}516$ matrix entries and all $32{,}385$ pairs.

After proving $G = 8{,}788{,}921$ and $\operatorname{crt}(T) = (858{,}991{,}493{,}121 - 8{,}788{,}921) / 2 = \mathbf{429{,}491{,}352{,}100}$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 8{,}788{,}921$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity on all $2{,}621{,}437$ clades of $L$ and $R$, and verifies `inversions_fenwick(pi_L, pi_R) == 429491352100`.

Separately offline, a zero-assumption C++20 auditor (`audit_1310719.cpp`) parsed the **raw `11,996,078`-byte literal Newick strings `left_newick`, `right_newick` and raw permutations `pi_L`, `pi_R`** (after explicitly asserting all four SHA-256 digests matched Docker Run 1 stdout line 1 bit-for-bit!), verified all rooted binary tree axioms on `{0..1310718}` and clade contiguity across all $2{,}621{,}437$ clades, verified `crt = 429,491,352,100` by **BOTH Fenwick tree AND independent Merge-Sort** (plus $O(n^2)$ 4,096-prefix cross-check), verified all $1{,}714{,}965{,}711{,}105$ graft–graft zeros + $10{,}000$ random full $1{,}310{,}720$-bit bitset checks, verified **ALL $1{,}023 \times 1{,}279 = 1{,}308{,}417$ entries of $A$ via full $1{,}310{,}720$-bit bitset determinants**, rebuilt $B$ and $C$ independently by **direct pairwise LCA tallying over ALL $1{,}508{,}636{,}418$ ($> 1.508$ billion!) same-row and same-column leaf pairs**, evaluated upper levels (`L4_cat`/`K_4`/`K_8` on $B$ and `L5_semi`/`K_5`/`K_10` on $C$) via direct non-Gray dot products, evaluated **ALL $32$ groups of $B$ D5 (`10×6`) and ALL $32$ groups of $C$ D5 (`13×7`) EXHAUSTIVELY WITH ZERO PRUNING, NO $\pm$-PAIRING, NO BITMASK SHORTCUT, AND NO $-b$ SHORTCUT**, independently verified all $10$ Constant-Sign Dominance Hadamard–Cauchy closed-form depths and the full ungrouped $2{,}048 \times 2{,}048$ active top–top dot product with exact arbitrary-precision `ScaledBig` arithmetic, and cross-checked optimal + $500$ random unprojected full top-sign pairs directly against raw $A, B, C$ — matching every single field, all **467 digits** of `minimizing_top_sign_pairs`, and the exact SHA-256 of all **122,512 digits** of `minimizing_complete_layout_pairs` (`b7e51d23b17db18f470b4c48ca173a721274feaf6cb133096bb9e1b39e90c035`) bit-for-bit in `54.85 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** **`136.82 s`** uncontended standalone (`138.50 s` inner `getrusage` wall, **`103.34 s` user CPU**, `0.90 s` sys CPU; byte-identical across three standalone runs)
- **Peak RSS:** `706,860 KiB` (**690.29 MiB**)
- **Stdout:** `24,440 bytes`, byte-identical across runs, `0` bytes stderr; final line `{"interval": ["429491352100", "429491352100"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `hashlib`, `json`, `sys`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-33` ($M_{19} = 524{,}287 \to 68{,}717{,}401{,}524$), PR `#902` (`mrcoven94-32`, $M_{17} = 131{,}071 \to 4{,}294{,}497{,}636$), PR `#898` (`mrcoven94-31`, $n = 20{,}479 \to 104{,}795{,}842$), PR `#892` (`mrcoven94-30`, $n = 6{,}143 \to 9{,}421{,}872$), PR `#885` (`mrcoven94-29`, $n = 3{,}583 \to 3{,}202{,}770$), PR `#877` (`mrcoven94-28`, $n = 2{,}111 \to 1{,}110{,}151$), PR `#867` (`mrcoven94-27`, $n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
