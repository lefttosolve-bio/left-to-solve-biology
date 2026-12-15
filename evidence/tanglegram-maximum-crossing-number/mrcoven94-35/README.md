# Certified 2,367,487-Leaf Prime ($17^2 \cdot 2^{13} - 1$) Tanglegram with Exact Crossing Number 1,401,238,959,917 ($\gamma(2{,}367{,}487) \ge 1{,}401{,}238{,}959{,}917$, First $> 2\text{M}$ Leaves, First $> 1$ Trillion Crossings, Five Nines on ALL THREE Ceilings)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the prime **$n = 17^2 \cdot 2^{13} - 1 = 2{,}367{,}487 = 1{,}088 \times 2{,}176 - 1$** (leaves labelled $0, 1, \dots, 2{,}367{,}486$ with the identity matching $i \leftrightarrow i$) — shattering **ALL THREE** historic barriers simultaneously:
1. **First certified prime tanglegram past TWO MILLION leaves ($n = 2{,}367{,}487 > 2{,}000{,}000$; $1.806\times$ `mrcoven94-34`'s $1{,}310{,}719$, $4.516\times$ $M_{19}$, $18.063\times$ $M_{17}$)!**
2. **First certified tanglegram past ONE TRILLION crossings ($> 1.401$ TRILLION $= 1{,}401{,}238{,}959{,}917 > 10^{12}$; $3.263\times$ `mrcoven94-34`'s $429.49\text{B}$, $20.391\times$ $M_{19}$, $326.287\times$ $M_{17}$)!**
3. **First certified tanglegram achieving FIVE NINES ($\ge 99.99900\%$) on ALL THREE theoretical ceilings simultaneously:**
   - **$99.999391\%$ of the exact universal ceiling $1{,}401{,}247{,}490{,}048$** (**$+5{,}482{,}343$ crossings** above the integer $99.99900\%$ threshold $1{,}401{,}233{,}477{,}574$; gap only $8{,}530{,}131$ crossings $= 0.000609\% = 6.09\text{ ppm}$, $1.555\times$ tighter than `mrcoven94-34`!),
   - **$99.999349\%$ of $\frac{1}{2}\binom{n}{2} = 1{,}401{,}248{,}081{,}920.5$** (**$+4{,}890{,}477$ crossings** above the integer $99.99900\%$ threshold $1{,}401{,}234{,}069{,}440$), AND
   - **$99.999307\%$ of $n^2 / 4 = 1{,}401{,}248{,}673{,}792.25$** (**$+4{,}298{,}611$ crossings** above the integer $99.99900\%$ threshold $1{,}401{,}234{,}661{,}306$)!

Certifying **all $2^{3{,}262} \approx 9.1169 \times 10^{981}$ (`982` decimal digits!)** top-sign pairs across **all** $2^{2{,}367{,}486} \times 2^{2{,}367{,}486} = 2^{4{,}734{,}972} \approx 3.9868 \times 10^{1{,}425{,}368}$ ordered layout pairs in **`176.70 s` uncontended container wall (`171.63 s` user CPU, `690.17 MiB` peak RSS — LESS RAM than $1{,}310{,}719$!)** via our **Zero-Allocation DFS-Interval Dual-Verified CSR Block Engine**, **11-Depth Paley Type-I ($H_{68} \otimes H_{2^k}$) Constant-Sign Dominance Hadamard–Cauchy Cascades**, **Mixed-Parity `(11 odd, 6 even)` 5-OR Bitmask-Accelerated $k$-Group $\pm$-Paired Certification**, **Exact Scaled-Integer `(m, e)` Multiplicity Arithmetic**, and **Stratified `T_17` Cutting-Plane LP + Exact HiGHS MILP** (**$6.6060 \times 10^{647}\times$** exact 1-side evaluation reduction!) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 1{,}401{,}238{,}959{,}917.$$

Accordingly, `claim.json` records the point interval `["1401238959917", "1401238959917"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(2{,}367{,}487) \ge 1{,}401{,}238{,}959{,}917$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 2{,}367{,}487$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+1{,}401{,}238{,}957{,}551$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+1{,}401{,}238{,}957{,}123$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+1{,}401{,}238{,}955{,}838$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+1{,}401{,}238{,}954{,}484$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+1{,}401{,}238{,}953{,}238$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+1{,}401{,}238{,}952{,}030$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+1{,}401{,}238{,}947{,}861$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+1{,}401{,}238{,}946{,}040$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+1{,}401{,}238{,}942{,}020$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+1{,}401{,}238{,}928{,}322$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+1{,}401{,}238{,}912{,}515$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+1{,}401{,}238{,}897{,}552$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+1{,}401{,}238{,}879{,}447$ |
| Monotonicity from $n = 1{,}087$ (PR `#867`, `mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+1{,}401{,}238{,}666{,}534$ |
| Monotonicity from $n = 2{,}111$ (PR `#877`, `mrcoven94-28`, $44 \times 48$ 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+1{,}401{,}237{,}849{,}766$ |
| Monotonicity from $n = 3{,}583$ (PR `#885`, `mrcoven94-29`, $56 \times 64$ 3-Level Octet-Bridge grid) | Elementary monotonicity bound | $3{,}202{,}770$ | $+1{,}401{,}235{,}757{,}147$ |
| Monotonicity from $n = 6{,}143$ (PR `#892`, `mrcoven94-30`, $64 \times 96$ 4-Level Hexadecet-Bridge grid) | Elementary monotonicity bound | $9{,}421{,}872$ | $+1{,}401{,}229{,}538{,}045$ |
| Monotonicity from $n = 20{,}479$ (PR `#898`, `mrcoven94-31`, $128 \times 160$ 5L + 2L HC grid) | Elementary monotonicity bound | $104{,}795{,}842$ | $+1{,}401{,}134{,}164{,}075$ |
| Monotonicity from $n = 131{,}071$ (PR `#902`, `mrcoven94-32`, $M_{17}$, $256 \times 512$ 6L/7L + 3L/4L HC grid) | Elementary monotonicity bound | $4{,}294{,}497{,}636$ | $+1{,}396{,}944{,}462{,}281$ |
| Monotonicity from $n = 524{,}287$ (PR `#908`, `mrcoven94-33`, $M_{19}$, $512 \times 1{,}024$ 7L/8L + 4L/5L HC grid) | Elementary monotonicity bound | $68{,}717{,}401{,}524$ | $+1{,}332{,}521{,}558{,}393$ |
| Monotonicity from $n = 1{,}310{,}719$ (`mrcoven94-34`, $5 \cdot 2^{18} - 1$, $1{,}024 \times 1{,}280$ 8L/8L + 5L/5L HC grid) | Elementary monotonicity bound | $429{,}491{,}352{,}100$ | $+971{,}747{,}607{,}817$ |
| **This witness (`mrcoven94-35`)** | **Prime $n = 17^2 \cdot 2^{13} - 1 = 2{,}367{,}487$ ($1{,}088 \times 2{,}176 - 1$, 6L/7L Bridge + 5L/6L Paley $H_{68} \otimes H_{2^k}$ HC Cascade + Mixed-Parity `(11,6)` 5-OR Bitmask $k$-Group + Stratified `T_17` HiGHS MILP, Five Nines on ALL THREE Ceilings)** | **$1{,}401{,}238{,}959{,}917$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 2{,}367{,}487$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`#867`, `mrcoven94-27`), $2{,}111$ (`#877`, `mrcoven94-28`), $3{,}583$ (`#885`, `mrcoven94-29`), $6{,}143$ (`#892`, `mrcoven94-30`), $20{,}479$ (`#898`, `mrcoven94-31`), $131{,}071$ (`#902`, `mrcoven94-32`), $524{,}287$ (`#908`, `mrcoven94-33`), $1{,}310{,}719$ (`mrcoven94-34`), and **$2{,}367{,}487$ (`mrcoven94-35`)**). The unrestricted maximum $\gamma(2{,}367{,}487)$ remains open (this submission claims no upper bound on $\gamma(2{,}367{,}487)$; the universal bound $\gamma(2{,}367{,}487) \le \lfloor\binom{2{,}367{,}487}{2}/2 - 2{,}367{,}487/4\rfloor = \lfloor 1{,}401{,}247{,}490{,}048.75\rfloor = 1{,}401{,}247{,}490{,}048$ means this witness reaches **$99.999391\%$** of the universal ceiling, **$99.999349\%$** of $\frac{1}{2}\binom{n}{2} = 1{,}401{,}248{,}081{,}920.5$, and **$99.999307\%$** of $n^2/4 = 1{,}401{,}248{,}673{,}792.25$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, 11-Depth Paley $H_{68}$ Cascades, Mixed-Parity 5-OR Bitmasks, and Stratified `T_17`

The 2,367,487-leaf pair decomposes as a **single-hole $1{,}088 \times 2{,}176$ incomplete grid** ($(17 \cdot 2^6) \times (17 \cdot 2^7) - 1 = 17^2 \cdot 2^{13} - 1 = 2{,}367{,}487$) with its unique vacant cell at `(row 1087, col 2175)`:

- **Rows `0..1086` (1,087 full rows):** each row $r$ holds all 2,176 leaves $2176r, 2176r + 1, \dots, 2176r + 2175$.
- **Row `1087` (hole row):** holds 2,175 leaves `2365312..2367486`, with column `2175` vacant.
- **Columns `0..2174` (2,175 full columns):** each column $c$ holds 1,088 leaves $\{2176r + c : 0 \le r \le 1087\}$.
- **Column `2175` (hole column):** holds 1,087 leaves $\{2176r + 2175 : 0 \le r \le 1086\}$.

Six mathematical and algorithmic breakthroughs enabled certifying **$1{,}401{,}238{,}959{,}917$ (> 1.401 trillion crossings; five nines on ALL THREE ceilings!)** over **$9.1169 \times 10^{981}$ ($2^{3{,}262}$)** top-sign pairs in **`176.70 s` container wall (`171.63 s` user CPU, `690.17 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact $O(n)$ Set-Theoretic Graft-Zero Proof (`5,597,269,585,089` Zeros) & Zero-Allocation DFS-Interval Dual-Verified CSR $A, B, C$ Engine:**
   The full $2{,}367{,}486 \times 2{,}367{,}486$ matrix $H$ has $5{,}604{,}989{,}960{,}196$ ($> 5.604$ trillion!) entries, of which $5{,}597{,}269{,}585{,}089$ ($> 5.597$ trillion!) are graft–graft entries proven identically zero by the exact leaf-to-grid injection `seen[row_of[x] * 2176 + col_of[x]] == 1` (`|leaves(p) ∩ leaves(q)| <= |F_L[r] ∩ F_R[c]| <= 1`). The remaining $B$ (`1,087 × 2,365,311`, **`12,034,217`** nonzeros) and $C^\mathsf{T}$ (`2,175 × 2,366,399`, **`13,008,607`** nonzeros) are stored in compact flat CSR buffers (`array('h')` 16-bit column indices + `array('i')` values) and verified entry-for-entry across all `4,731,710` graft splits by **two completely independent exact algorithms**:
   - **Method 1 (Top-Down DFS-Interval & Bitmask Descent):** On every top split, contiguous preorder intervals `[t_lo, t_mid, t_hi]` are asserted bit-for-bit identical to `(t_lmask, t_rmask)`. For all $\le 17$-leaf subtrees (`94.2%` of all rows!), Method 1 descends using zero-allocation sorted index-slice partitioning (`a0..am..a1`, `b0..bm..b1`), and for $> 17$-leaf subtrees (`5.8%`), lazily materializes top bitmasks and performs child-partitioned top-down bitmask descent.
   - **Method 2 (Independent Zero-Descent Verification):** Precomputed pairwise top-tree LCA tallying (subtracting into a stamped zero-dict accumulator to assert `acc[idx] == 0` for all touched columns on every $\le 17$-leaf row!), ancestor-chain integer count-DP for intermediate splits, and branchless $k_T$-node bottom-up postorder integer count-DP for large splits!
   - **$A$ (`1,087 × 2,175 = 2,364,225` entries):** Verified via grid-occupancy accounting across all $2{,}364{,}225$ entries (`2,364,093` outside-support zeros explicitly asserted; `same_row + same_col + off_grid = 2,574,641,025 + 1,286,728,641 + 2,798,634,794,175 = 2,802,496,163,841 == C(2367487, 2)`), plus all $11 \times 12 = 132$ active entries cross-checked directly via $O(n)$ `bytearray` $\to$ `int.from_bytes` full $2{,}367{,}487$-bit leaf-bitmask determinants!

2. **Exact Constant-Sign Dominance Theorem for 11-Depth Paley Type-I ($H_{68} \otimes H_{2^k}$) Cascades on BOTH Sides:**
   Because $R = 1{,}088 = 17 \times 64$ and $C = 2{,}176 = 17 \times 128$ both share factor $17$ with $4 \cdot 17 = 68 = 67 + 1$ ($p = 67 \equiv 3 \pmod 4$ prime!), Paley Type-I Hadamard $H_{68}$ tensored with Sylvester $H_{2^k}$ supplies exact zero-sum orthogonal sign matrices of sizes $1{,}088$ through $34{,}816$ for **ALL ELEVEN** lower depths across **BOTH $B$ and $C$**, partitioning the $17$ top blocks into $6$ swapped + $11$ normal ($6/17 = 0.3529$ swap ratio, $4 Q_{\mathrm{sw}} = 24 \cdot 2^{D-1-d} > 11 \cdot 2^{D-d} = m$):
   - **$B$ (6-level bridge, `Q_br = (1,...,1)`, `2,529,383,394` cross-zeros proven, 5 Paley–Sylvester HC levels):** D0 (`2176 × 352`, $Q_{\mathrm{sw}} = 96$, $Z_{\max} = 86$, $\mathrm{cs\_ub} = 40{,}825$, margin **`+46,213`**), D1 (`4352 × 176`, margin **`+46,711`**), D2 (`8704 × 88`, margin **`+57,612`**), D3 (`17408 × 44`, margin **`+23,791`**), D4 (`34816 × 22`, $Q_{\mathrm{sw}} = 6$, $Z_{\max} = 4$, $\mathrm{cs\_ub} = 163{,}301$, margin **`+115,225`**) — collapsing $2^{868}$ vectors to `1,020,272` exact integer steps!
   - **$C$ (7-level bridge, `Q_br = (1,...,1)`, `5,104,233,292` cross-zeros proven, 6 Paley–Sylvester HC levels):** D0 (`1088 × 704`, $Q_{\mathrm{sw}} = 192$, $Z_{\max} = 174$, $\mathrm{cs\_ub} = 28{,}867$, margin **`+49,467`**), D1 (`2176 × 352`, margin **`+46,213`**), D2 (`4352 × 176`, margin **`+46,711`**), D3 (`8704 × 88`, margin **`+57,612`**), D4 (`17408 × 44`, margin **`+23,791`**), D5 (`34816 × 22`, margin **`+115,225`**) — collapsing $2^{1{,}764}$ vectors to `4,084,080` exact integer steps!

3. **New Exact Mixed-Parity `(11 odd, 6 even)` 5-OR Bitmask-Accelerated $k$-Group $\pm$-Paired Certification:**
   - **$B$ Depth 5 (`m_z = 11` odd, `32` decoupled groups of `m_a = 6` even cherries, `17×` repeated `64`-pair blocks)** and **$C$ Depth 6 (`m_z = 11` odd, `64` decoupled groups of `m_a = 6` even cherries, `17×` repeated `32`-pair blocks):**
   - For odd $|p_r| \in \{1,3,5,7,9,11\}$ and even $|q_r| \in \{0,2,4,6\}$, we prove the exact 5-OR bitmask identity
     $$\sum_r \max(|p_r|, |q_r|) = \sum_r \bigl(1 + \max(0, |p_r| - 6)\bigr) + \operatorname{bc}(P_3 \mid Q_2) + \operatorname{bc}(P_3 \mid Q_4) + \operatorname{bc}(P_5 \mid Q_4) + \operatorname{bc}(P_5 \mid Q_6) + \operatorname{bc}(P_7 \mid Q_6),$$
     where $P_t = [|p_r| \ge t]$ and $Q_t = [|q_r| \ge t]$, and observe $|p_r| \neq |q_r|$ identically on every full pair ($\implies z_c = 0$!). Storing `abs` rows as compact `bytes` ($38\times$ less RAM than `list[int]`), this certifies all $2^{203}$ vectors on $B$ (`1,036,640` group checks) and all $2^{395}$ vectors on $C$ (`2,051,416` group checks) in seconds!
   - **Total Exact 1-Side Reduction:** Certifies all $2^{1{,}087} + 2^{2{,}175} \approx 5.4985 \times 10^{654}$ 1-side vectors in only **`8,323,480`** pure-integer evaluations — a staggering **$6.6060 \times 10^{647}\times$** exact 1-side reduction ($7.8121 \times 10^{320}\times$ on $B$, $8.8670 \times 10^{647}\times$ on $C$)!

4. **Balanced `T_17 × T_17` Top Trees (`11 × 12` Active Block), Stratified Cutting-Plane LP + Exact Global HiGHS MILP, and Density-Sorted Sparse Incremental Gray Code:**
   - **Left active weights ($T_{17}$ on 17 64-blocks):** `(1, 2, 4, 8, 16, 32, 64, 64, 128, 256, 512)` ($\sum w_i = 1{,}087$, $\sum w_i^2 = 353{,}621$).
   - **Right active weights ($T_{17}$ on 17 128-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 128, 256, 512, 1024)` ($\sum w_j = 2{,}175$, $\sum w_j^2 = 1{,}414{,}485$).
   - Rank-1 active top–top block $A_{\mathrm{act}} = -w_L w_R^\mathsf{T}$ (`11 × 12`, $\|A\|_F^2 = 500{,}191{,}600{,}185$, $\max|x^\mathsf{T} A y| = 2{,}364{,}225$, $P_{\mathrm{off}} = 2{,}798{,}634{,}794{,}175$, $\mathbb{E}[\mathrm{off}] = 1{,}399{,}317{,}397{,}087.50$, $\min\mathrm{off} = 1{,}399{,}316{,}214{,}975$).
   - Fast C++20 $k$-group SA (`4.29M` moves on $B \to 7{,}083$, `4.20M` moves on $C \to 7{,}187$) + exact cutting-plane LP over `1,120` stratified quadrant-balanced 17-leaf mini-trees and `217` 16-leaf hole trees (cutting per-tree `T_17` cost from `33.18` down to **`27.78 / 27.74`**, `LP_G = 18,243,982.4` across all `65,536` states × 2 sides!) + exact global cutting-plane HiGHS MILP (`139,263` full 17-leaf + `1` hole 16-leaf trees on BOTH sides, `17` support trees on $B$, `18` on $C$, `max_viol = 0`) attained **`crt(T) = 1,401,238,959,917`** (`G = 18,244,007`, only `7.706 * n`!).
   - Inside `run.py`, all `2,228,223` `T_17` rows collapse exactly to just **`57`** unique canonical row patterns on $B$ and **`59`** on $C$; sorting the 16 splits of `T_17` by ascending pattern density allows our sparse incremental reflected Gray code to certify all `65,536` states on both sides in `< 1 s`!

5. **Exact Scaled-Integer `(m, e)` Multiplicity Arithmetic (`690.17 MiB` Peak RSS!):**
   Tracking exact layout-pair multiplicities as scaled pairs `(m, e)` representing $m \cdot 2^e$ throughout Gray enumeration, $k$-group certification, all 11 HC layers, and top-top combination avoids intermediate half-million-bit allocations and materializes the exact **`290,344`-digit** layout count (`8.4105 × 10^{290,343}`) once at the end — keeping Linux Peak RSS at `690.17 MiB` even at $n = 2{,}367{,}487$!

6. **Extreme Tightness & Compact Cryptographically Pinned Witness:**
   Across all $2^{3{,}262} \approx 9.1169 \times 10^{981}$ top-sign pairs, only **`4.6035 × 10^{663}` (`664` digits; `5.0494 × 10^{-317}%`, one in `1.9804 × 10^{318}`)** attain `G = 18,244,007`, corresponding to an exact **`290,344`-digit** count (`8.4105 × 10^{290,343}`, SHA-256 `e0392f042bd7d2e598498af8c4290eb7ac73c8adb181fcbbf6d0d0fefb1b8fa3`) of complete ordered layout pairs out of $2^{4{,}734{,}972}$. The entire 2,367,487-leaf tanglegram (**`45.13 MB`** of raw Newick strings!) is deterministically generated from a compact exact hex + MILP multiplicity specification (`run.py` = `105,221 B`) and cryptographically pinned by streaming canonical Newick & layout SHA-256 digests:
   - `left_newick` (`22,563,758 B`): `667f3fc4b66301eb6f779681006df11484026de6509476166a6abd5c42a793fe`
   - `right_newick` (`22,563,758 B`): `2e1a1f959981e27f3a4a6f60c8ad61db367c649d1b4b4bec39067b30bc794be3`
   - `attaining_pi_L`: `a680eb3514565a52e53aebb1259d060a8b325357389a417b5b70fc192720e2e9`
   - `attaining_pi_R`: `418c629947afab053a6df049a26c606713da11da081b258d02d1fd1afd01e6b8`

---

## Exactness Proof, Built-In Self-Tests, and Independent Zero-Assumption C++20 Audit

`run.py` uses **only the Python 3.12 standard library (`array`, `gc`, `hashlib`, `json`, `sys`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages; `-O`/`-OO` exits `1`). Before verifying $n = 2{,}367{,}487$, `run.py` executes six mandatory self-tests:
1. **6-leaf full double enumeration (`1,024` layouts, `crt = 3`):** Brute-force $O(n^2)$ inversions vs signed-agreement $H$ on every layout pair.
2. **Published 8-leaf control (`gamma(8) = 9`, Billey–Konvalinka–Matsen 2017):** Exact $H$-matrix enumeration (`G = 10`, `crt = 9`).
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control:** Cross-checks density-sorted sparse incremental `_gray_enum_bucket_weighted` + `_merge_buckets` bit-for-bit against direct $2^3$ enumeration.
4. **Constant-Sign Dominance Hadamard–Cauchy control on $H_{16}$ AND Paley $H_{68}$ (`(H16, 8, 3)`, `(H16, 6, 4)`, `(H68, 7, 3)`):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned brute force across all `18` `(b, sh)` queries.
5. **Bitmask-accelerated $k$-group separable $\pm$-paired control across ALL parity regimes — even `(4, 2, 3 groups)`, odd `(5, 3, 2 groups)`, AND mixed odd-even `(5, 4, 2 groups)` & 5-OR `(7, 6, 1 group)`:** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned non-paired brute force across all `14` `(b, sh)` queries.
6. **255-leaf ($16 \times 16 - 1$) CSR sparse dual-verified block vs full $254 \times 254$ $H$ and `inversions_fenwick` vs direct $O(n^2)$ inversions:** Exact entry-for-entry agreement across all $64{,}516$ matrix entries and all $32{,}385$ pairs.

After proving $G = 18{,}244{,}007$ and $\operatorname{crt}(T) = (2{,}802{,}496{,}163{,}841 - 18{,}244{,}007) / 2 = \mathbf{1{,}401{,}238{,}959{,}917}$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 18{,}244{,}007$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity on all $4{,}734{,}973$ clades of $L$ and $R$, and verifies `inversions_fenwick(pi_L, pi_R) == 1401238959917`.

Separately offline, a zero-assumption C++20 auditor (`audit_2367487.cpp`) parsed the **raw `80,785,090`-byte ASCII witness (`22,563,758`-byte literal Newick strings `left_newick`, `right_newick` and raw permutations `pi_L`, `pi_R`)** (after explicitly asserting all four SHA-256 digests matched Docker Run 1 stdout line 1 bit-for-bit!), verified all rooted binary tree axioms on `{0..2367486}` and clade contiguity across all $4{,}734{,}973$ clades, verified `crt = 1,401,238,959,917` by **BOTH Fenwick tree AND independent Merge-Sort** (plus $O(n^2)$ 4,096-prefix cross-check), verified all $5{,}597{,}269{,}585{,}089$ graft–graft zeros + $10{,}000$ random full $2{,}367{,}488$-bit bitset checks, verified **ALL $1{,}087 \times 2{,}175 = 2{,}364{,}225$ entries of $A$ via full $2{,}367{,}488$-bit ranged bitset determinants**, rebuilt $B$ and $C$ independently by **direct pairwise LCA tallying over ALL $3{,}861{,}369{,}666$ ($> 3.861$ billion!) same-row and same-column leaf pairs**, evaluated `T_17` over all $2^{16} = 65{,}536$ states directly from scratch without Gray code (plus cross-checked `100` random states directly against all `2,228,223` raw uncollapsed rows per side!), evaluated **ALL $32$ groups of $B$ D5 (`11×6`) and ALL $64$ groups of $C$ D6 (`11×6`) EXHAUSTIVELY WITH ZERO PRUNING, NO $\pm$-PAIRING, NO BITMASK SHORTCUT, AND NO $-b$ SHORTCUT**, independently verified all $11$ Paley $H_{68}$ Constant-Sign Dominance Hadamard–Cauchy closed-form depths and the full ungrouped $2{,}048 \times 4{,}096 = 8{,}388{,}608$ active top–top dot product with exact arbitrary-precision `ScaledBig` arithmetic, and cross-checked optimal + $500$ random unprojected full top-sign pairs directly against raw $A, B, C$ — matching every single field, all **664 digits** of `minimizing_top_sign_pairs`, and the exact SHA-256 of all **290,344 digits** of `minimizing_complete_layout_pairs` (`e0392f042bd7d2e598498af8c4290eb7ac73c8adb181fcbbf6d0d0fefb1b8fa3`) bit-for-bit in `66.42 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** **`176.70 s`** uncontended (`176.24 s` inner `getrusage` wall, **`171.63 s` user CPU**, `1.41 s` sys CPU; `206.24 s` standalone Run 2; byte-identical across all runs)
- **Peak RSS:** `706,732 KiB` (**690.17 MiB**)
- **Stdout:** `27,221 bytes`, byte-identical across runs, `0` bytes stderr; final line `{"interval": ["1401238959917", "1401238959917"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `gc`, `hashlib`, `json`, `sys`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-34` ($n = 1{,}310{,}719 \to 429{,}491{,}352{,}100$), PR `#908` (`mrcoven94-33`, $M_{19} = 524{,}287 \to 68{,}717{,}401{,}524$), PR `#902` (`mrcoven94-32`, $M_{17} = 131{,}071 \to 4{,}294{,}497{,}636$), PR `#898` (`mrcoven94-31`, $n = 20{,}479 \to 104{,}795{,}842$), PR `#892` (`mrcoven94-30`, $n = 6{,}143 \to 9{,}421{,}872$), PR `#885` (`mrcoven94-29`, $n = 3{,}583 \to 3{,}202{,}770$), PR `#877` (`mrcoven94-28`, $n = 2{,}111 \to 1{,}110{,}151$), PR `#867` (`mrcoven94-27`, $n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
