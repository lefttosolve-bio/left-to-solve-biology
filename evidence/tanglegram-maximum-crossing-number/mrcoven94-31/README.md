# Certified 20,479-Leaf Tanglegram with Exact Crossing Number 104,795,842 ($\gamma(20{,}479) \ge 104{,}795{,}842$, $99.961\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 20{,}479 = 128 \times 160 - 1 = 5 \times 2^{12} - 1$ (leaves labelled $0, 1, \dots, 20{,}478$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram above $n = 10{,}000$ and above $n = 20{,}000$ leaves**, the **first certified prime tanglegram past $100{,}000{,}000$ ($> 100$ million — $104.79$ million!) crossings**, the **first certified prime tanglegram strictly above $99.960\%$ of the exact universal ceiling** (reaching **$99.96063\%$**, **$+656$ crossings above the integer $99.960\%$ threshold $104{,}795{,}186$**, leaving a gap of only $41{,}278$ crossings $= 0.03937\%$), reaching **$99.95086\%$ of $n^2 / 4$** and **$99.95574\%$ of $\frac{1}{2}\binom{n}{2}$**, and certifying **all $2^{286} = 124{,}330{,}809{,}102{,}446{,}660{,}538{,}845{,}562{,}036{,}705{,}210{,}025{,}114{,}037{,}699{,}336{,}929{,}360{,}115{,}994{,}223{,}289{,}874{,}253{,}133{,}343{,}883{,}264$ ($> 1.2433 \times 10^{86}$)** top-sign pairs across **all** $2^{20{,}478} \times 2^{20{,}478} = 2^{40{,}956}$ ordered layout pairs in **`12.97 s`–`14.40 s` container wall (`11.644 s` user CPU, `66.52 MiB` peak RSS)** via our newly introduced **Exact Set-Theoretic Graft-Zero + Dual-Verified Block-Matrix Engine**, **Exact 5-Level 32-Block Bridge Factorization (`Q_br = (1, 1, 1, 1, 1)`)**, **Exact 2-Level Hadamard–Cauchy Cascade Closed-Form Certification** (at the exact theoretical-minimum swapped-octet counts $O_{\mathrm{sw}} = 6$ on $B$ and $O_{\mathrm{sw}} = 7$ on $C$), **Exact 4-Quadrant Separable $\pm$-Paired Additive Threshold Pruning** on Depth 2, and **Exact Zero-Variance Complete Hypercubes** on Depths 3–4 (**$6.4199 \times 10^{41}\times$ — $> 641$ duodecillion-fold** exact 1-side evaluation reduction) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 104{,}795{,}842.$$

Accordingly, `claim.json` records the point interval `["104795842", "104795842"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(20{,}479) \ge 104{,}795{,}842$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 20{,}479$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+104{,}793{,}476$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+104{,}793{,}048$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+104{,}791{,}763$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+104{,}790{,}409$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+104{,}789{,}163$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+104{,}787{,}955$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+104{,}783{,}786$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+104{,}781{,}965$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+104{,}777{,}945$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+104{,}764{,}247$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+104{,}748{,}440$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+104{,}733{,}477$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+104{,}715{,}372$ |
| Monotonicity from $n = 1{,}087$ (PR `#867`, `mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+104{,}502{,}459$ |
| Monotonicity from $n = 2{,}111$ (PR `#877`, `mrcoven94-28`, $44 \times 48$ single-hole 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+103{,}685{,}691$ |
| Monotonicity from $n = 3{,}583$ (PR `#885`, `mrcoven94-29`, $56 \times 64$ single-hole 3-Level Octet-Bridge grid) | Elementary monotonicity bound | $3{,}202{,}770$ | $+101{,}593{,}072$ |
| Monotonicity from $n = 6{,}143$ (`mrcoven94-30`, $64 \times 96$ single-hole 4-Level Hexadecet-Bridge + Hadamard–Cauchy grid) | Elementary monotonicity bound | $9{,}421{,}872$ | $+95{,}373{,}970$ |
| Wave-1 exact 5-Level 32-Block + 2-Level Hadamard–Cauchy + Layer-6 HiGHS MILP (`L4_cat` $\times$ `R5_32_64_h4`) | Wave-1 optimization | $104{,}795{,}820$ | $+22$ |
| **This witness (`mrcoven94-31`)** | **$128 \times 160$ single-hole 5-Level 32-Block + 2-Level Hadamard–Cauchy Cascade grid (`L4_cat` $\times$ `R5_32_64_h4`, `8 × 8` active, Wave-2 smooth-potential SA + exact Layer-6 HiGHS MILP, `99.961%` of ceiling)** | **$104{,}795{,}842$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 20{,}479$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`#867`, `mrcoven94-27`), $2{,}111$ (`#877`, `mrcoven94-28`), $3{,}583$ (`#885`, `mrcoven94-29`), $6{,}143$ (`mrcoven94-30`), and **$20{,}479$ (`mrcoven94-31`)**). The unrestricted maximum $\gamma(20{,}479)$ remains open (this submission claims no upper bound on $\gamma(20{,}479)$; the universal bound $\gamma(20{,}479) \le \lfloor\binom{20{,}479}{2}/2 - 20{,}479/4\rfloor = \lfloor 104{,}837{,}120.75\rfloor = 104{,}837{,}120$ means this witness reaches **$104{,}795{,}842 / 104{,}837{,}120 = 99.96063\%$** of the universal ceiling, **$99.95086\%$ of $n^2/4 = 104{,}847{,}360.25$**, and **$99.95574\%$ of $\frac{1}{2}\binom{n}{2} = 104{,}842{,}240.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, Exact Block-Factored $H$, and 2-Level Hadamard–Cauchy Cascade

The 20,479-leaf pair decomposes cleanly as a **multiple-of-32 $\times$ multiple-of-32 single-hole $128 \times 160$ incomplete grid** ($128 \times 160 - 1 = 20{,}479$, with $R = 32 \times 4 = 128$ rows and $C = 32 \times 5 = 160$ columns) with its unique vacant cell at `(row 127, col 159)`:

- **Rows `0..126` (127 full rows):** each row $r$ holds all 160 leaves $160r, 160r + 1, \dots, 160r + 159$.
- **Row `127` (hole row):** holds 159 leaves `20320..20478`, with column `159` vacant.
- **Columns `0..158` (159 full columns):** each column $c$ holds 128 leaves $\{160r + c : 0 \le r \le 127\}$.
- **Column `159` (hole column):** holds 127 leaves $\{160r + 159 : 0 \le r \le 126\}$.

Five structural and algorithmic breakthroughs enabled certifying **$104{,}795{,}842$ (`99.96063%`)** over **$1.2433 \times 10^{86}$ ($2^{286}$)** top-sign pairs in **`12.97 s`–`14.40 s` container wall (`11.644 s` user CPU, `66.52 MiB` peak RSS)** in pure Python 3.12 stdlib — over **$2\times$ faster** and **$4\times$ less RAM** than our prior $n = 6{,}143$ verifier despite $3.33\times$ more leaves and $11.1\times$ more leaf pairs:

1. **Exact Set-Theoretic Graft–Graft Zero Proof ($413{,}511{,}969$ Zeros in $O(n)$) & Dual-Verified Factored $A, B, C$ Construction:**
   Materializing a dense $20{,}478 \times 20{,}478$ matrix $H$ ($419{,}348{,}484$ entries) is completely unnecessary. Partitioning $L$ into $128$ row frontier clades $F_L[0..127]$ ($\mathrm{top}_L$: $127$ splits, $\mathrm{graft}_L$: $20{,}351$ splits) and $R$ into $160$ column frontier clades $F_R[0..159]$ ($\mathrm{top}_R$: $159$ splits, $\mathrm{graft}_R$: $20{,}319$ splits), `run.py` explicitly verifies that every leaf $x \in \{0, \dots, 20{,}478\}$ maps injectively to a distinct cell $(\mathrm{row}(x), \mathrm{col}(x)) \in [128] \times [160]$ (`seen[r*C + c] == 1` for all $20{,}479$ leaves, leaving only `(127, 159)` vacant). By pure set theory, every graft split $p \in \mathrm{graft}_L$ lies inside a single row clade $F_L[r]$ and every $q \in \mathrm{graft}_R$ inside a single column clade $F_R[c]$, so $|\mathrm{leaves}(p) \cap \mathrm{leaves}(q)| \le |F_L[r] \cap F_R[c]| \le 1$, proving **all $20{,}351 \times 20{,}319 = 413{,}511{,}969$ graft–graft entries $H_{p, q} = 0$ identically** in `0.02 s` and $O(n)$ memory! Every entry of the three remaining blocks is then verified by **two completely independent exact methods** (taking only `~2.1 s` total in pure Python!):
   - **$B$ (`127 × 20,319`):** (1) exact $128$-bit row-bitmask determinant $|A_u \cap C_q||B_u \cap D_q| - |A_u \cap D_q||B_u \cap C_q|$ vs (2) direct pairwise LCA tallying over **all $1{,}300{,}353$ same-column leaf pairs**;
   - **$C^\mathsf{T}$ (`159 × 20,351`):** (1) exact $160$-bit column-bitmask determinant vs (2) direct pairwise LCA tallying over **all $1{,}628{,}001$ same-row leaf pairs**;
   - **$A$ (`127 × 159`):** (1) exact full $20{,}479$-bit leaf-bitmask determinant vs (2) exact grid-occupancy block-pair accounting over **all $206{,}756{,}127$ off-grid leaf pairs**, asserting $1{,}628{,}001 + 1{,}300{,}353 + 206{,}756{,}127 = \binom{20{,}479}{2} = 209{,}684{,}481$.

2. **Exact 5-Level 32-Block Bridge Factorization (`Q_br = (1, 1, 1, 1, 1)`) + 2-Level Hadamard–Cauchy Cascade at Theoretical-Minimum Swap Counts (`O_sw = 6` on $B$, `O_sw = 7` on $C$):**
   Because both grid dimensions are multiples of $32$ ($R = 32 \times 4 = 128$, $C = 32 \times 5 = 160$), both top trees form exact 5-level 32-block hierarchies:
   - **On $B$ (`16` octets = $O_{\mathrm{sw}} = 6$ swapped + $O_{\mathrm{norm}} = 10$ normal — exact theoretical minimum $\lceil 16/3 \rceil = 6$!):** Levels $L_0..L_5$ have sizes `[52, 26, 34, 8, 4, 3]` and pure-level graft row counts `[159, 319, 639, 1279, 2559, 15359]`, leaving **only five single bridge rows** $q_{\mathrm{br}1}, \dots, q_{\mathrm{br}5}$ of hole column `159` (`2,487,018` cross-block zeros explicitly asserted in `run.py`).
   - **On $C$ (`20` octets = $O_{\mathrm{sw}} = 7$ swapped + $O_{\mathrm{norm}} = 13$ normal — exact theoretical minimum $\lceil 20/3 \rceil = 7$!):** Levels $L_0..L_5$ have sizes `[66, 33, 41, 10, 5, 4]` and pure-level graft row counts `[127, 255, 511, 1023, 2047, 16383]`, leaving **only five single bridge rows** $q_{\mathrm{br}1}, \dots, q_{\mathrm{br}5}$ of hole row `127` (`3,122,588` cross-block zeros explicitly asserted in `run.py`).

   For every swapped octet (disjoint from the hole), swapping Layers 0, 1, and 2 inside every graft tree lifts its two quartet splits to Depth 0 (constant $+4$ on all $n_{r0}$ rows), lifts its octet split to Depth 1 (constant $+4$ on all $n_{r1}$ rows), and pushes its four cherry splits into four **completely decoupled quadrants** ($C_{LL}, C_{LR}, C_{RL}, C_{RR}$) at Depth 2 — leaving every eighth-tree with exactly one leaf per octet, so Depths 3, 4, and 5 (`K_4, K_5, K_6`) remain 100% untouched! On all four Depth-0 and Depth-1 blocks, $4 Q_{\mathrm{sw}} > m_{\mathrm{norm}}$ holds **strictly**, eliminating every $|Z| \le Q_{\mathrm{sw}} - 2$ universally for **every $b \in \mathbb{Z}$** via the pure-integer Cauchy–Schwarz inequality $n_r(4Q_{\mathrm{sw}} - 8) + \lfloor \sqrt{n_r^2 m_{\mathrm{norm}}} \rfloor + 1 < n_r \cdot 4Q_{\mathrm{sw}} - 1$ (and guaranteeing **zero** full rows can ever vanish at $|Z| = Q_{\mathrm{sw}}$!):
   - **$B$ Depth 0 ($H_{160} = H_8 \otimes H_{20}$, $160 \times 40$, $Q_{\mathrm{sw}} = 12$, $48 > 40$):** $\|M x\|_1 \le 1{,}011$, strict Cauchy–Schwarz margin **`+267`**, certifies all $2^{52} = 4.50 \times 10^{15}$ vectors across `64` unique $b_1$ values in **`10,240`** exact integer steps!
   - **$B$ Depth 1 ($H_{320} = H_2 \otimes H_{160}$, $320 \times 20$, $O_{\mathrm{sw}} = 6$, $24 > 20$):** $\|M x\|_1 \le 1{,}431$, strict margin **`+1,127`**, certifies all $2^{26} = 6.71 \times 10^{7}$ vectors across `32` unique $b_2$ values in **`2,560`** exact integer steps!
   - **$C$ Depth 0 ($H_{128}$, $128 \times 52$, $Q_{\mathrm{sw}} = 14$, $56 > 52$):** $\|M x\|_1 \le 923$, strict margin **`+99`**, certifies all $2^{66} = 7.38 \times 10^{19}$ vectors across `80` unique $b_1$ values in **`16,640`** exact integer steps!
   - **$C$ Depth 1 ($H_{256}$, $256 \times 26$, $O_{\mathrm{sw}} = 7$, $28 > 26$):** $\|M x\|_1 \le 1{,}305$, strict margin **`+741`**, certifies all $2^{33} = 8.59 \times 10^{9}$ vectors across `40` unique $b_2$ values in **`4,160`** exact integer steps!

3. **Exact 4-Quadrant Separable $\pm$-Paired Pruning on Depth 2 & Zero-Variance Complete Hypercubes on Depths 3–4:**
   - **Depth 2:** Conditioned on $z \in \{\pm 1\}^{O_{\mathrm{norm}}}$, the four quadrants ($C_{LL}, C_{LR}, C_{RL}, C_{RR}$) **decouple completely**, and every quadrant is $\pm$-paired ($(P_r, +Q_r)$ and $(P_r, -Q_r)$, with $q_{\mathrm{br}3}$ partnered cleanly in quadrant 3). Exact separable $t = 2$ additive threshold pruning certifies all $2^{34} = 17.18\text{B}$ vectors on $B$ (`80` pairs/quad, $m_z = 10, m_a = 6$) in **`65,088`** quad evaluations, and all $2^{41} = 2.20\text{T}$ vectors on $C$ (`64` pairs/quad, $m_z = 13, m_a = 7$) in **`1,038,225`** quad evaluations!
   - **Depths 3 & 4:** Because every row count is an exact multiple of the canonical hypercube dimension, we instantiate **exact zero-variance complete hypercubes** achieving the **provable information-theoretic global minimum** on all four upper-middle layers: $B$ Depth 3 (`1,280 = 10 × 2^7`, exact constant `2,800`), $B$ Depth 4 (`2,560 = 320 × 2^3`, exact constant `3,840`), $C$ Depth 3 (`1,024 = 2 × 2^9`, exact constant `2,520`), and $C$ Depth 4 (`2,048 = 128 × 2^4`, exact constant `3,840`), evaluated via exact reflected Gray code (`256 + 16 + 8` on $B$; `1,024 + 32 + 16` on $C$).
   - **Combined Reduction:** Certifies all $2^{127} + 2^{159} \approx 7.3075 \times 10^{47}$ 1-side vectors in only $1{,}138{,}265$ pure-integer evaluations ($1{,}203{,}801$ including all $256 \times 256 = 65{,}536$ active-top pairs) — a **$6.4199 \times 10^{41}\times$ ($> 641$ duodecillion-fold!)** exact 1-side reduction ($2.1766 \times 10^{33}\times$ on $B$, $6.8932 \times 10^{41}\times$ on $C$)!

4. **Global Layer-6 Top-Tree Sweep & Exact HiGHS MILP (`L4_cat` $\times$ `R5_32_64_h4`, `8 × 8` Active Block):**
   Sweeping all $2 \times 6 = 12$ marked-hole `(L4, R5)` 32-block top-tree pairs via exact global Layer-6 HiGHS LP identified **`L4_cat = (0,(1,(2,3)))` $\times$ `R5_32_64_h4 = ((0,1),(2,(3,4)))`** as the decisive global winner (`+318` crossings ahead of #2 `L4_cat × R5_cat` and `+1,000` crossings ahead of `L4_bal × R5_32_64_h4`):
   - **Left active ancestor sibling weights (`8` rows):** `(1, 2, 4, 8, 16, 32, 32, 32)` ($\sum w_i = 127$, $\sum w_i^2 = 3{,}413$).
   - **Right active ancestor sibling weights (`8` cols):** `(1, 2, 4, 8, 16, 32, 32, 64)` ($\sum w_j = 159$, $\sum w_j^2 = 6{,}485$).
   - Rank-1 active top–top block $A_{\mathrm{act}}$ (`8 × 8`, with `20,129` of `20,193` entries of $A$ explicitly asserted zero):
     $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 8 \\ 16 \\ 32 \\ 32 \\ 32 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 8 & 16 & 32 & 32 & 64 \end{pmatrix}, \qquad \|A\|_F^2 = 3{,}413 \times 6{,}485 = 22{,}133{,}305,$$
     with within-row pairs $1{,}628{,}001$, within-column pairs $1{,}300{,}353$, off-grid pairs $P_{\mathrm{off}} = 206{,}756{,}127$, $\mathbb{E}[\mathrm{off}] = 103{,}378{,}063.50$, $\min\mathrm{off} = 103{,}367{,}967$, and $\max |x^\mathsf{T} A y| = 127 \times 159 = 20{,}193$.
   - Two waves of smooth-potential C++20 Depth-2 SA ($11\text{M}+$ exact iterations on $B$, $1\text{M}+$ on $C$) coupled with the exact all-integer global Layer-6 HiGHS MILP (`5,119` 4-leaf + `1` 3-leaf trees on $B$, `4,095` 5-leaf + `1` 4-leaf trees on $C$, collapsing all $256 \times 256$ exact constraints losslessly to $8 \times 8 = 64$ exact coupling constraints!) attained **`104,795,842`**.

5. **Extreme Tightness:**
   Across all $2^{286} \approx 1.2433 \times 10^{86}$ top-sign pairs, only **`288,244,660,422,587,328,042,721,741,132,468,918,551,641,295,788,441,600` pairs (`54` digits, $2.3184 \times 10^{-31}\%$; `144,122,330,211,293,664,021,360,870,566,234,459,275,820,647,894,220,800` modulo global sign reversal — one in $4.3134 \times 10^{32}$)** attain the minimum crossing count $104{,}795{,}842$, corresponding to an exact **`3,499`-digit** count ($\approx 5.9645 \times 10^{3{,}498}$, emitted in full in stdout line 1 as `minimizing_complete_layout_pairs`) of complete ordered layout pairs out of $2^{40{,}956}$.

Both full 20,479-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`, `152,720 B` each) in `run.py` and echoed in its JSON output. Discovery used offline C++20 Depth-2 SA and HiGHS MILP; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`array`, `json`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages, pure-integer `_isqrt` and `_comb`). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation and Six Built-In Self-Tests

With $N = \binom{20{,}479}{2} = 209{,}684{,}481$ unordered leaf pairs and $H_{u,v} = |A_u \cap C_v||B_u \cap D_v| - |A_u \cap D_v||B_u \cap C_v|$ on the $20{,}478 \times 20{,}478$ internal-node matrix, $\operatorname{crt}(T) = (N - G) / 2$ where $G = \max_{s, t \in \{\pm 1\}^{20{,}478}} s^\mathsf{T} H t$.

Before computing the $n = 20{,}479$ result, `run.py` executes six mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** Directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies brute-force $O(n^2)$ inversions and $H$-matrix signed agreement match identically on every layout pair.
2. **Published 8-leaf control (`crt = 9`):** Verifies exact agreement with $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017) via both $H$-matrix enumeration ($G = 10$) and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula.
3. **15-leaf $4 \times 4$ single-hole 1-level Cherry-Bridge control (`|Q_br| = 1`):** Cross-checks `_gray_enum_bucket` + `_merge_buckets` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against direct unpruned $2^3$ enumeration.
4. **Exact strict Hadamard–Cauchy closed-form control on $H_{16}$ (`(m=6, Q_sw=2)` and `(m=8, Q_sw=3)`):** Cross-checks `_exact_hadamard_cauchy_layer` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against full unpruned brute-force enumeration ($2^8$ and $2^{11}$ states) across all `22` `(b, sh)` queries.
5. **Exact 4-quadrant separable $\pm$-paired Depth-2 control (`t = 1` active pruning, `NP = 4, m_z = 4, m_a = 2`, $2^{12} = 4{,}096$ states):** Cross-checks `_exact_d2_4quad_paired` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against full unpruned non-paired brute-force enumeration over all $4{,}096$ vectors across all `14` `(b3, sh2)` queries.
6. **255-leaf ($16 \times 16 - 1$) dual-verified `A, B, C` vs full $254 \times 254$ $H$ and `inversions_fenwick` vs direct $O(n^2)$ inversions control:** Verifies `build_dual_verified_ABC` matches full $H$ entry-for-entry across all $64{,}516$ entries (including all graft–graft zeros) and `inversions_fenwick` matches quadratic inversion counting across all $\binom{255}{2} = 32{,}385$ pairs.

### 2. Constructive Attainment Check and Independent Zero-Assumption C++20 Audit

After proving $G = 92{,}797$ and $\operatorname{crt}(T) = (209{,}684{,}481 - 92{,}797) / 2 = \mathbf{104{,}795{,}842}$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 92{,}797$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity for all $40{,}957$ clades of $L$ and $R$, and verifies `inversions_fenwick(pi_L, pi_R) == 104795842`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..20478}`, verified clade contiguity for all $40{,}957$ clades, performed a **full direct $O(n^2)$ pairwise inversion recount over all $\binom{20{,}479}{2} = 209{,}684{,}481$ leaf pairs (`direct_O(n^2)_inv == 104795842`)**, verified the set-theoretic proof of all $413{,}511{,}969$ graft–graft zeros plus $10{,}000$ random full $20{,}480$-bit bitset graft–graft checks, cross-checked $A, B, C$ against full $20{,}480$-bit bitset determinants, evaluated $K_6, K_5, K_4$ via **direct non-Gray from-scratch dot products**, evaluated **ALL 4 quadrants of Depth 2 on BOTH $B$ and $C$ EXHAUSTIVELY WITH ZERO PRUNING, NO $\pm$-PAIRING, AND NO $-b_3$ SHORTCUT**, independently verified all four Hadamard–Cauchy orthogonality & closed-form depths with arbitrary-precision `BigUInt`, and cross-checked the optimal pair plus 500 random unprojected full top-sign pairs directly against raw $A, B, C$ — matching every single field, all **54 digits** of `minimizing_top_sign_pairs`, and all **3,499 digits** of `minimizing_complete_layout_pairs` bit-for-bit in `11.60 s` (`10.92 s` user CPU).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `14.40 s` / **`12.97 s`** across two consecutive standalone runs (inner `getrusage`: **17.307 s** wall, **11.644 s** user CPU, **0.078 s** sys CPU)
- **Peak RSS:** `68,120 KiB` (**66.52 MiB**)
- **Stdout:** `534,596 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["104795842", "104795842"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-30` ($n = 6{,}143 \to 9{,}421{,}872$), PR `#885` (`mrcoven94-29`, $n = 3{,}583 \to 3{,}202{,}770$), PR `#877` (`mrcoven94-28`, $n = 2{,}111 \to 1{,}110{,}151$), PR `#867` (`mrcoven94-27`, $n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
