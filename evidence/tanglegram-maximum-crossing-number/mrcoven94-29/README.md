# Certified 3,583-Leaf Tanglegram with Exact Crossing Number 3,202,770 ($\gamma(3{,}583) \ge 3{,}202{,}770$, $99.847\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 3{,}583 = 56 \times 64 - 1$ (leaves labelled $0, 1, \dots, 3{,}582$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram above $n = 3{,}000$ leaves**, the **first certified prime tanglegram past $3{,}200{,}000$ ($> 3.20$ million) crossings**, the **first certified prime tanglegram past $99.84\%$ of the exact universal ceiling** (reaching **$99.8469\%$**, $+222$ crossings above $99.84\%$, leaving a gap of only $4{,}910$ crossings $= 0.1531\%$), reaching **$99.7912\%$ of $n^2 / 4$** and **$99.8190\%$ of $\frac{1}{2}\binom{n}{2}$**, and certifying **all $2^{118} = 332{,}306{,}998{,}946{,}228{,}968{,}225{,}951{,}765{,}070{,}086{,}144$ ($> 332.3$ undecillion)** top-sign pairs across **all** $2^{3{,}582} \times 2^{3{,}582} = 2^{7{,}164}$ ordered layout pairs in **$10.65\text{ s}$ pure-Python wall time (`10.61 s` user CPU, `117.21 MiB` peak RSS)** via our newly introduced **Exact 3-Level Octet-Bridge Factorization** combined with **Exact $\pm$-Paired Additive Threshold Pruning** (**$24.94$ trillion-fold** exact 1-side evaluation reduction) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 3{,}202{,}770.$$

Accordingly, `claim.json` records the point interval `["3202770", "3202770"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(3{,}583) \ge 3{,}202{,}770$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 3{,}583$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+3{,}200{,}404$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+3{,}199{,}976$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+3{,}198{,}691$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+3{,}197{,}337$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+3{,}196{,}091$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+3{,}194{,}883$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+3{,}190{,}714$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+3{,}188{,}893$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+3{,}184{,}873$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+3{,}171{,}175$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+3{,}155{,}368$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+3{,}140{,}405$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+3{,}122{,}300$ |
| Monotonicity from $n = 1{,}087$ (`mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+2{,}909{,}387$ |
| Monotonicity from $n = 2{,}111$ (`mrcoven94-28`, $44 \times 48$ single-hole 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+2{,}092{,}619$ |
| Initial 3-level Octet-Bridge seed (`16_24_16` $\times$ `16_16_32`) | Pre-optimization seed | $3{,}201{,}668$ | $+1{,}102$ |
| Wave-1 exact 3-level Octet-Bridge SA (`16_8_32` $\times$ `16_16_32`, `7 × 7` active) | Exact 3-level Octet-Bridge SA | $3{,}202{,}630$ | $+140$ |
| Wave-1 exact 3-level Octet-Bridge SA (`16_24_16` $\times$ `16_16_32`, `6 × 7` active) | Exact 3-level Octet-Bridge SA | $3{,}202{,}674$ | $+96$ |
| Bridge-aligned L1–L3 + exact `32 × 64` HiGHS LP rounded seed (`24_32` $\times$ `16_16_32`) | Global Layer-4 LP rounding | $3{,}202{,}769$ | $+1$ |
| **This witness (`mrcoven94-29`)** | **$56 \times 64$ single-hole 3-Level Octet-Bridge grid (`24_32` $\times$ `16_16_32`, `6 × 7` active, exact Layer-4 HiGHS MILP, `99.847%` of ceiling)** | **$3{,}202{,}770$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 3{,}583$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`mrcoven94-27`), $2{,}111$ (`mrcoven94-28`), and **$3{,}583$ (`mrcoven94-29`)**). The unrestricted maximum $\gamma(3{,}583)$ remains open (this submission claims no upper bound on $\gamma(3{,}583)$; the universal bound $\gamma(3{,}583) \le \lfloor\binom{3{,}583}{2}/2 - 3{,}583/4\rfloor = \lfloor 3{,}207{,}680.75\rfloor = 3{,}207{,}680$ means this witness reaches **$3{,}202{,}770 / 3{,}207{,}680 = 99.8469\%$** of the universal ceiling, **$99.7912\%$ of $n^2/4 = 3{,}209{,}472.25$**, and **$99.8190\%$ of $\frac{1}{2}\binom{n}{2} = 3{,}208{,}576.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, 3-Level Octet-Bridge Factorization, and Exact $\pm$-Paired Pruning

The 3,583-leaf pair decomposes cleanly as a **multiple-of-8 $\times$ multiple-of-8 single-hole $56 \times 64$ incomplete grid** ($56 \times 64 - 1 = 3{,}583$, with $R = 8 \times 7 = 56$ rows and $C = 8 \times 8 = 64$ columns) with its unique vacant cell at `(row 55, col 63)`:

- **Rows `0..54` (55 full rows):** each row $r$ holds all 64 leaves $64r, 64r + 1, \dots, 64r + 63$.
- **Row `55` (hole row):** holds 63 leaves `3520..3582`, with column `63` vacant.
- **Columns `0..62` (63 full columns):** each column $c$ holds 56 leaves $\{64r + c : 0 \le r \le 55\}$.
- **Column `63` (hole column):** holds 55 leaves $\{64r + 63 : 0 \le r \le 54\}$.

Four structural and algorithmic breakthroughs enabled certifying **$3{,}202{,}770$ (`99.8469%`)** over **$332.3$ undecillion ($2^{118}$)** top-sign pairs in **$10.65\text{ s}$ inner wall (`10.61 s` user CPU, `117.21 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact 3-Level Octet-Bridge Factorization (`Q_br = (1, 1, 1)` on Both $B$ and $C$):**
   Because both grid dimensions are multiples of $8$ ($R = 8 o_L = 56$, $C = 8 o_R = 64$), every top tree is structured as a 3-level all-octet hierarchy:
   - **Level 1 ($K_1$):** $m_L = 28$ left cherries (on $B$) and $m_R = 32$ right cherries (on $C$);
   - **Level 2 ($K_2$):** $q_L = 14$ left quartet roots and $q_R = 16$ right quartet roots;
   - **Level 3 ($K_3$):** $o_L = 7$ left octet roots (each an 8-block complete binary tree) and $o_R = 8$ right octet roots;
   - **Level 4 ($K_4$):** $o_L - 1 = 6$ upper left splits (of the 7-leaf contracted octet tree $T_L^{(8)}$) and $o_R - 1 = 7$ upper right splits (of the 8-leaf contracted octet tree $T_R^{(8)}$).

   Inside every full graft tree $g$, **Layer 1** ($\operatorname{root}(g)$) splits every cherry $1+1$ into two balanced half-trees, **Layer 2** splits every quartet $1+1$ into four balanced quarter-trees, and **Layer 3** splits every octet $1+1$ into eight balanced eighth-trees (leaving at most one leaf per octet inside each eighth-tree). Consequently:
   - **On $B$ (`55 × 3,519`):** $Q_1$ (`63` full column roots) interacts ONLY with $K_1$ (`28` cherries); $Q_2$ (`127` full half-roots) interacts ONLY with $K_2$ (`14` quartets); $Q_3$ (`255` full quarter-roots) interacts ONLY with $K_3$ (`7` octets); $Q_4$ (`3,071` eighth-tree splits) interacts ONLY with $K_4$ (`6` upper splits); **ONLY THREE SINGLE BRIDGE ROWS** remain: $q_{\mathrm{br}1}$ (root of hole column `63`), $q_{\mathrm{br}2}$ (hole half-root of column `63`, zero on $K_1$), and $q_{\mathrm{br}3}$ (hole quarter-root of column `63`, zero on $K_1 \cup K_2$)! All **$169{,}697$** cross-block zeros are explicitly asserted in `run.py`.
   - **On $C$ (`3,527 × 63`):** $Q_1$ (`55` full row roots) interacts ONLY with $K_1$ (`32` cherries); $Q_2$ (`111` full half-roots) interacts ONLY with $K_2$ (`16` quartets); $Q_3$ (`223` full quarter-roots) interacts ONLY with $K_3$ (`8` octets); $Q_4$ (`3,135` eighth-tree splits) interacts ONLY with $K_4$ (`7` upper splits); **ONLY THREE SINGLE BRIDGE ROWS** remain ($q_{\mathrm{br}1}, q_{\mathrm{br}2}, q_{\mathrm{br}3}$ of hole row `55`)! All **$194{,}827$** cross-block zeros are explicitly asserted in `run.py`.
   - This immediately collapses the $2^{27}$ non-cherry left states to $2^{14} + 2^7 + 2^6 = 16{,}576$ states and the $2^{31}$ non-cherry right states to $2^{16} + 2^8 + 2^7 = 65{,}920$ states with **zero approximation**.

2. **Exact $\pm$-Paired Additive Threshold Pruning on Layer 1 ($K_1$):**
   On Layer 1 ($2N$ rows $\times 2m_h$ cherries, $m_h = 14$ on $B$, $m_h = 16$ on $C$), halving $K_1 = K_{1a} \sqcup K_{1b}$ (with the unique active hole cherry $u_{\mathrm{hole}} \in K_{1b}$) and pairing rows into exact sign-conjugate pairs $(+P_r, +Q_r)$ and $(+P_r, -Q_r)$ (with the final pair partnering row $2N - 2$ with the bridge row $q_{\mathrm{br}1}$, which vanishes on $u_{\mathrm{hole}}$) yields, for every $(x_1, x_2) \in \{\pm 1\}^{m_h} \times \{\pm 1\}^{m_h}$ with $u_r = P_r \cdot x_1$ and $v_r = Q_r \cdot x_2$:
   $$|u_r + v_r| + |u_r - v_r| = 2\max(|u_r|, |v_r|) \le 2t + 2(|u_r| - t)_+ + 2(|v_r| - t)_+,$$
   and on the bridge pair $(u_h, v_h, v'_h)$ with $|v_h - v'_h| = 1$:
   $$|u_h + v_h| + |b_1 + u_h - v'_h| \le 2\max(|u_h|, |v_h|) + |b_1| + 1.$$
   Sorting the $2^{m_h-1}$ canonical half-vectors $u$ and $v$ descending by $F_t(u) = \sum_{r=0}^{N-1} (|u_r| - t)_+$ ($t = 3$ on $B$, $t = 4$ on $C$) and breaking **strictly** below the current optimum in a single pass across all unique $|b_1|$ values (exploiting exact $(-x_1, -x_2)$ negation symmetry) certifies **all $2^{28} = 268{,}435{,}456$ vectors on $B$ in $160{,}055$ pair checks ($99.7615\%$ exact pruning out of $2^{26}$ canonical pairs)** and **all $2^{32} = 4{,}294{,}967{,}296$ vectors on $C$ in $128{,}782$ pair checks ($99.9880\%$ exact pruning out of $2^{30}$ canonical pairs)** — including **exact tie counts and exact $2^z$ complete-layout multiplicities**!
   - Combined with 3-level Octet-Bridge, this achieves a **$24{,}935{,}572{,}205{,}739\times$ ($24.94$ trillion-fold)** exact 1-side evaluation reduction ($203.98\text{B}\times$ on $B$, $47.37\text{T}\times$ on $C$) from $2^{55} + 2^{63} = 9.259 \times 10^{18}$ 1-side vectors down to $371{,}333$ pure-integer evaluations ($379{,}525$ including all $64 \times 128 = 8{,}192$ active-top pairs).

3. **Global Layer-4 Linear/Mixed-Integer Programming (`24_32` $\times$ `16_16_32`) + Bridge-Aligned L1–L3 Optimization:**
   Enumerating every unique crossing vector across all $10{,}395$ rooted 7-leaf trees ($6{,}541$–$8{,}568$ unique vectors) and all $135{,}135$ rooted 8-leaf trees ($71{,}091$–$109{,}950$ unique vectors) and solving the exact global Layer-4 HiGHS LP across $170+$ marked-hole octet top-tree pairs revealed **`24_32` $\times$ `16_16_32`** as the decisive global winner (`+94` crossings above `16_24_16` $\times$ `16_16_32` and `+159` above `16_8_32` $\times$ `16_16_32`):
   - **Left top tree (`24_32` on 56 row blocks, 28 cherries, 14 quartets, 7 octets):** contracted octet tree `(((0,1),2),((3,4),(5,6)))` — ancestor sibling weights `(1, 2, 4, 8, 16, 24)` ($\sum w_i^2 = 917$, `6` active rows, `4` Layer-4 buckets).
   - **Right top tree (`16_16_32` on 64 column blocks, 32 cherries, 16 quartets, 8 octets):** contracted octet tree `((0,1),((2,3),((4,5),(6,7))))` — ancestor sibling weights `(1, 2, 4, 8, 16, 16, 16)` ($\sum w_j^2 = 853$, `7` active columns, `8` Layer-4 buckets).
   - Rank-1 active top-top block $A_{\mathrm{act}}$ (`6 × 7`, with `3,423` of `3,465` entries of $A$ explicitly asserted zero):
     $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 8 \\ 16 \\ 24 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 8 & 16 & 16 & 16 \end{pmatrix}, \qquad \|A\|_F^2 = 917 \times 853 = 782{,}201,$$
     with within-row pairs $112{,}833$, within-column pairs $98{,}505$, off-grid pairs $P_{\mathrm{off}} = 6{,}205{,}815$, $\mathbb{E}[\mathrm{off}] = 3{,}102{,}607.50$, $\min\mathrm{off} = 3{,}101{,}175$, and $\max |x^\mathsf{T} A y| = 55 \times 63 = 3{,}465$.
   - Dedicated bridge-aligned L1–L3 optimization on `24_32` and `16_16_32` followed by exact un-averaged `32 × 64` HiGHS LP (`Z_LP = 3,202,772.09`) and reduced-cost HiGHS MILP (`447` 8-leaf + `1` 7-leaf row eighth-trees and `511` 7-leaf + `1` 6-leaf column eighth-trees) attained the exact integer optimum **`3,202,770`** (within `2.09` crossings of the continuous Layer-4 LP ceiling!).

4. **Extreme Tightness:**
   Across all $332{,}306{,}998{,}946{,}228{,}968{,}225{,}951{,}765{,}070{,}086{,}144$ ($2^{118}$) top-sign pairs, only **$6{,}796{,}462{,}464$ pairs ($2.0452 \times 10^{-24}\%$; $3{,}398{,}231{,}232$ modulo global sign reversal — one in $4.8894 \times 10^{25}$)** attain the minimum crossing count $3{,}202{,}770$.

Both full 3,583-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`, `23,969 B` each) in `run.py` and echoed in its JSON output. Discovery used offline C++20 L1–L3/4-layer search and HiGHS LP/MILP; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`array`, `json`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$.

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{3{,}583}{2} = 6{,}417{,}153$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Defining the $3{,}582 \times 3{,}582$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{3{,}582},\; t \in \{\pm 1\}^{3{,}582}} s^\mathsf{T} H t.$$

`run.py` builds $H$ (stored in compact 32-bit signed `array('i')`, with temporary `lca_L` in 16-bit signed `array('h')`) by **two independent methods** — (1) directly tallying all $6{,}417{,}153$ unordered leaf pairs at their unique LCAs in $L$ and $R$ (explicitly asserting uniqueness in both trees), and (2) verifying the intersection-cardinality determinant formula (using the exact bit identity that $|(A_u \cup B_u) \cap (C_v \cup D_v)| \le 1$, i.e., `ov & (ov - 1) == 0`, implies $H_{u,v} = 0$, and asserting `H[u][v] == 0` on every such entry) — confirming all $3{,}582 \times 3{,}582 = 12{,}830{,}724$ entries agree identically.

### 2. Verified Block-Zero, Active-Projection, 3-Level Octet-Bridge, and $\pm$-Paired Decomposition

`run.py` contracts $L$ into 56 row clades and $R$ into 64 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($55$ splits), $\mathrm{graft}_L$ ($3{,}527$ splits), $\mathrm{top}_R$ ($63$ splits), and $\mathrm{graft}_R$ ($3{,}519$ splits). It then:

1. **Explicitly asserts all $3{,}527 \times 3{,}519 = 12{,}411{,}513$ graft–graft zeros** $H_{p,q} = 0$, proving $\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1$.
2. **Explicitly asserts all $3{,}423$ outside-support zeros** of the $55 \times 63$ block $A$ outside its $6 \times 7$ active support $\mathrm{active}_L \times \mathrm{active}_R$.
3. **Structurally partitions $\mathrm{top}_L$ into $(K_{1,L}, K_{2,L}, K_{3,L}, K_{4,L}) = (28, 14, 7, 6)$ and $\mathrm{top}_R$ into $(K_{1,R}, K_{2,R}, K_{3,R}, K_{4,R}) = (32, 16, 8, 7)$, explicitly asserts all $169{,}697$ cross-block zeros on $B$ and all $194{,}827$ cross-block zeros on $C$**, confirming $Q_{\mathrm{br}} = (1, 1, 1)$ on both sides.
4. Exhaustively evaluates $K_4$, $K_3$, and $K_2$ via exact reflected Gray code (with bijection and from-scratch end-state checks), discovers and explicitly asserts every $\pm$-paired sign identity on $K_1 \times (Q_1 \cup \{q_{\mathrm{br}1}\})$, evaluates all $2^{28}$ ($B$) and $2^{32}$ ($C$) vectors of $K_1$ via exact 1-pass additive threshold pruning (with Gray end-state checks on both half-lists), and combines all $64 \times 128 = 8{,}192$ active $(x_{\mathrm{act}}, y_{\mathrm{act}})$ pairs, proving:

- **Maximum signed agreement:** $G = 11{,}613$ across all $2^{7{,}164}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (6{,}417{,}153 - 11{,}613) / 2 = \mathbf{3{,}202{,}770}$;
- **Tightness:** exactly $6{,}796{,}462{,}464$ of the $2^{118}$ top-sign pairs attain $G = 11{,}613$, corresponding to exactly **`176,816,406,948,263,841,111,734,232,376,235,126,436,713,896,718,602,297,078,067,717,497,624,878,122,639,111,038,906,829,207,048,676,317,107,116,192,754,300,208,645,516,834,207,224,584,437,337,338,626,113,726,125,205,805,337,842,732,101,785,651,836,897,146,289,113,502,550,838,958,774,780,879,540,860,982,901,782,260,870,229,299,542,589,476,496,370,381,893,022,615,021,080,525,490,691,662,869,691,534,615,381,683,753,598,487,962,568,511,295,098,907,563,890,508,228,050,880,087,498,246,280,835,044,094,630,050,627,522,278,411,422,467,983,653,077,379,542,752,577,792,927,907,710,564,926,663,090,071,847,699,130,275,311,539,565,923,430,731,995,741,816,119,019,943,708,720,913,166,901,563,081,936,669,773,483,336,046,199,457,231,068,880,041,570,711,585,236,047,109,917,223,063,363,544,202,221,168,401,758,565,207,869,939,947,249,519,004,669,966,521,729,024`** (`639` digits, $\approx 1.7681 \times 10^{638}$) attaining complete ordered layout pairs out of $2^{7{,}164}$.

### 3. Five Built-In Self-Tests, Constructive Attainment Check, and Independent Zero-Assumption C++20 Audit

Before computing the $n = 3{,}583$ result, `run.py` executes five mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** Directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies brute-force inversions, full $H$-matrix enumeration, and block-zero decomposition agree identically.
2. **Published 8-leaf control (`crt = 9`):** Verifies exact agreement with $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017) via both $H$-matrix enumeration and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula.
3. **15-leaf $4 \times 4$ single-hole 1-level Cherry-Bridge control (`|Q_br| = 1`):** Cross-checks `_bridge_bucket_l1` bit-for-bit against direct non-bridge $2^k$ enumeration (`_direct_bucket_l1`).
4. **63-leaf $8 \times 8$ single-hole 2-Level Quartet-Bridge + $\pm$-Paired Threshold Pruning control (`Q_br = (1, 1)` on both $B$ and $C$):** Cross-checks `exact_3level_bucket_l1` + `_paired_k1_solve` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against completely direct, unpruned, non-paired $2^7$ enumeration (`_direct_bucket_l1`), plus clade contiguity and direct $O(n^2)$ inversion recounting.
5. **255-leaf $16 \times 16$ single-hole 3-Level Octet-Bridge + $\pm$-Paired Threshold Pruning control (`Q_br = (1, 1, 1)` on both $B$ and $C$, active pruning with $t = 1$):** Cross-checks `exact_4level_bucket_l1` + `_paired_k1_solve` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against unpruned 1-level Cherry-Bridge (`_bridge_bucket_l1`) across all $2^{15}$ sign vectors on both sides, plus clade contiguity and direct $O(n^2)$ inversion recounting.

After proving $\operatorname{crt}(T) \ge 3{,}202{,}770$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 11{,}613$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity for all $7{,}165$ clades of $L$ and $R$, and directly recounts all $\binom{3{,}583}{2} = 6{,}417{,}153$ leaf pairs to assert `inversions(pi_L, pi_R) == 3202770`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..3582}`, rebuilt $H$ independently by both direct pair enumeration ($6{,}417{,}153$ pairs) and 3,584-bit bitset determinants ($12{,}830{,}724$ entries), confirmed all $12{,}411{,}513$ graft–graft zeros, all $3{,}423$ outside-support zeros of $A$, and all $169{,}697 + 194{,}827$ cross-block zeros, evaluated $K_4$, $K_3$, and $K_2$ via **direct non-Gray from-scratch dot products**, evaluated **ALL $2^{26} = 67{,}108{,}864$ canonical half-pairs on $B$ EXHAUSTIVELY WITH ZERO PRUNING and NO $-b_1$ shortcut** and evaluated $C$ with a **different pruning threshold $t = 3$ (vs `run.py`'s $t = 4$) and NO $-b_1$ shortcut** using independent from-scratch dot products (zero Gray code) and arbitrary-precision `BigUInt` layout counting, cross-checked the optimal pair plus 300 random unprojected full top-sign pairs directly against the full $3{,}582 \times 3{,}582$ matrix $H$, and verified clade contiguity and direct $O(n^2)$ inversion recounting — matching every single field and all **639 digits** of `total_min_layouts` bit-for-bit in `13.56 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `10.680 s` / `10.635 s` across two consecutive standalone runs (inner `getrusage`: **10.647 s** wall, **10.607 s** user CPU, **0.044 s** sys CPU)
- **Peak RSS:** `120,020 KiB` (**117.21 MiB**)
- **Stdout:** `87,133 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["3202770", "3202770"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-28` ($n = 2{,}111 \to 1{,}110{,}151$), `mrcoven94-27` ($n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
