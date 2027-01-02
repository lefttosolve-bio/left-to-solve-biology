# Certified 6,143-Leaf Tanglegram with Exact Crossing Number 9,421,872 ($\gamma(6{,}143) \ge 9{,}421{,}872$, $99.903\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 6{,}143 = 64 \times 96 - 1$ (leaves labelled $0, 1, \dots, 6{,}142$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram above $n = 6{,}000$ leaves**, the **first certified prime tanglegram past $9{,}420{,}000$ ($> 9.42$ million) crossings**, the **first certified prime tanglegram strictly above $99.900\%$ of the exact universal ceiling** (reaching **$99.90279\%$**, **$+263$ crossings above the integer $99.900\%$ threshold $9{,}421{,}609$** — $+263.04$ above $0.999 \times 9{,}431{,}040$ — leaving a gap of only $9{,}168$ crossings $= 0.09721\%$), reaching **$99.87026\%$ of $n^2 / 4$** and **$99.88652\%$ of $\frac{1}{2}\binom{n}{2}$**, and certifying **all $2^{158} = 365{,}375{,}409{,}332{,}725{,}729{,}550{,}921{,}208{,}179{,}070{,}754{,}913{,}983{,}135{,}744$ ($> 365.37$ quindecillion)** top-sign pairs across **all** $2^{6{,}142} \times 2^{6{,}142} = 2^{12{,}284}$ ordered layout pairs in **`22.32 s` warm container wall (`24.62 s` inner wall / `23.14 s` user CPU, `278.41 MiB` peak RSS)** via our newly introduced **Exact 4-Level Hexadecet-Bridge Factorization** combined with **Exact Hadamard–Cauchy Partial-Swap Closed-Form Certification** and **Exact $\pm$-Paired Additive Threshold Pruning** (**$157.26$ sextillion-fold**, $1.5726 \times 10^{23}\times$, exact 1-side evaluation reduction) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 9{,}421{,}872.$$

Accordingly, `claim.json` records the point interval `["9421872", "9421872"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(6{,}143) \ge 9{,}421{,}872$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 6{,}143$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+9{,}419{,}506$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+9{,}419{,}078$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+9{,}417{,}793$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+9{,}416{,}439$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+9{,}415{,}193$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+9{,}413{,}985$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+9{,}409{,}816$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+9{,}407{,}995$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+9{,}403{,}975$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+9{,}390{,}277$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+9{,}374{,}470$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+9{,}359{,}507$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+9{,}341{,}402$ |
| Monotonicity from $n = 1{,}087$ (`mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+9{,}128{,}489$ |
| Monotonicity from $n = 2{,}111$ (`mrcoven94-28`, $44 \times 48$ single-hole 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+8{,}311{,}721$ |
| Monotonicity from $n = 3{,}583$ (`mrcoven94-29`, $56 \times 64$ single-hole 3-Level Octet-Bridge grid) | Elementary monotonicity bound | $3{,}202{,}770$ | $+6{,}219{,}102$ |
| Wave-1 exact 4-level Hexadecet-Bridge + Hadamard–Cauchy + Layer-5 HiGHS MILP (`L4_cat` $\times$ `R6_32_64`) | Wave-1 optimization | $9{,}421{,}868$ | $+4$ |
| **This witness (`mrcoven94-30`)** | **$64 \times 96$ single-hole 4-Level Hexadecet-Bridge + Hadamard–Cauchy Partial-Swap grid (`L4_cat` $\times$ `R6_32_64`, `7 × 7` active, Wave-2 + exact Layer-5 HiGHS MILP, `99.903%` of ceiling)** | **$9{,}421{,}872$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 6{,}143$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`mrcoven94-27`), $2{,}111$ (`mrcoven94-28`), $3{,}583$ (`mrcoven94-29`), and **$6{,}143$ (`mrcoven94-30`)**). The unrestricted maximum $\gamma(6{,}143)$ remains open (this submission claims no upper bound on $\gamma(6{,}143)$; the universal bound $\gamma(6{,}143) \le \lfloor\binom{6{,}143}{2}/2 - 6{,}143/4\rfloor = \lfloor 9{,}431{,}040.75\rfloor = 9{,}431{,}040$ means this witness reaches **$9{,}421{,}872 / 9{,}431{,}040 = 99.90279\%$** of the universal ceiling, **$99.87026\%$ of $n^2/4 = 9{,}434{,}112.25$**, and **$99.88652\%$ of $\frac{1}{2}\binom{n}{2} = 9{,}432{,}576.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, 4-Level Hexadecet-Bridge, and Hadamard–Cauchy Partial-Swap Certification

The 6,143-leaf pair decomposes cleanly as a **multiple-of-16 $\times$ multiple-of-16 single-hole $64 \times 96$ incomplete grid** ($64 \times 96 - 1 = 6{,}143$, with $R = 16 \times 4 = 64$ rows and $C = 16 \times 6 = 96$ columns) with its unique vacant cell at `(row 63, col 95)`:

- **Rows `0..62` (63 full rows):** each row $r$ holds all 96 leaves $96r, 96r + 1, \dots, 96r + 95$.
- **Row `63` (hole row):** holds 95 leaves `6048..6142`, with column `95` vacant.
- **Columns `0..94` (95 full columns):** each column $c$ holds 64 leaves $\{96r + c : 0 \le r \le 63\}$.
- **Column `95` (hole column):** holds 63 leaves $\{96r + 95 : 0 \le r \le 62\}$.

Four structural and algorithmic breakthroughs enabled certifying **$9{,}421{,}872$ (`99.90279%`)** over **$365.37$ quindecillion ($2^{158}$)** top-sign pairs in **`22.32 s` warm container wall (`24.62 s` inner wall / `23.14 s` user CPU, `278.41 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact 4-Level Hexadecet-Bridge Factorization (`Q_br = (1, 1, 1, 1)` on Both $B$ and $C$):**
   Because both grid dimensions are multiples of $16$ ($R = 16 h_L = 64$, $C = 16 h_R = 96$), every top tree is structured as a 4-level all-hexadecet hierarchy:
   - **Left top tree ($63$ splits):** $K_{1,L}$ ($32$ cherries), $K_{2,L}$ ($16$ quartets), $K_{3,L}$ ($8$ octets), $K_{4,L}$ ($4$ hexadecets), and $K_{5,L}$ ($3$ upper splits of the 4-leaf contracted hexadecet caterpillar $T_L^{(16)} = (0,(1,(2,3)))$).
   - **Right top tree ($95$ splits):** $48$ cherries, $24$ quartets, $12$ octets ($K_{3,R}$), $6$ hexadecets ($K_{4,R}$), and $5$ upper splits ($K_{5,R}$) of the 6-leaf contracted hexadecet tree $T_R^{(16)} = ((0,1),((2,3),(4,5)))$.

   On $B$ (`63 × 6,047`), Layers 1–4 of every full column graft split every cherry, quartet, octet, and hexadecet $1+1$ into balanced 16th-trees (each containing at most one leaf per hexadecet): $Q_1$ (`95` full column roots) interacts ONLY with $K_{1,L}$ (`32`), $Q_2$ (`191` full half-roots) ONLY with $K_{2,L}$ (`16`), $Q_3$ (`383` full quarter-roots) ONLY with $K_{3,L}$ (`8`), $Q_4$ (`767` full eighth-roots) ONLY with $K_{4,L}$ (`4`), and $Q_5$ (`4,607` 16th-tree splits) ONLY with $K_{5,L}$ (`3`), leaving **ONLY FOUR SINGLE BRIDGE ROWS** ($q_{\mathrm{br}1}, q_{\mathrm{br}2}, q_{\mathrm{br}3}, q_{\mathrm{br}4}$ of hole column `95`)! All **$354{,}811$** cross-block zeros (all $354{,}796$ off-block and bridge zeros plus the $15$ non-hole $K_{2,L}$ zeros on $q_{\mathrm{br}1}$) are explicitly asserted in `run.py`.

2. **Exact Hadamard–Cauchy Partial-Swap Closed-Form Certification on $C$ Depth 0 ($2^{40} \to 6{,}144$ Steps) & Separable $\pm$-Paired Pruning on $C$ Depth 1 ($2^{32} \to 75{,}717$ Pairs):**
   On $C$ (`6,079 × 95`), a naive 48-cherry Layer-1 block would span $2^{48} = 2.81 \times 10^{14}$ states. Instead, we partition the $24$ column quartets into **$Q_{\mathrm{sw}} = 8$ swapped quartets** (columns `0..31`, disjoint from the hole) and **$Q_{\mathrm{norm}} = 16$ normal quartets** (columns `32..95`, containing hole column `95`), swapping Layers 0 and 1 inside every row graft strictly on the $8$ swapped quartets while keeping normal cherry-then-quartet splits on the $16$ normal quartets and keeping Layers 2–4 identical across all $12$ octets and $6$ hexadecets (`540,071` cross-block zeros explicitly asserted in `run.py`, leaving only the four single bridge rows $q_{\mathrm{br}1}, q_{\mathrm{br}2}, q_{\mathrm{br}3}, q_{\mathrm{br}4}$ of hole row `63`):
   - **Depth 0 ($63$ full row roots + $q_{\mathrm{br}1}$):** Interacts ONLY with the $32$ normal cherries $K_{1,\mathrm{norm}}$ (via the exact $64 \times 32$ sign matrix $M_{\mathrm{full}} = (+1, -1)^\mathsf{T} \otimes H_{32}$ after restoring the unique missing hole entry $h_{\mathrm{coef}} \in \{\pm 1\}$ at $(q_{\mathrm{br}1}, u_{\mathrm{hole}})$, explicitly verified to satisfy $M_{\mathrm{full}}^\mathsf{T} M_{\mathrm{full}} = 64 I_{32}$, zero column sums, and $64$ distinct rows) and the $8$ swapped quartet roots $Q_{\mathrm{sw}}$ (each identically $+4$ on all $64$ rows). Letting $Z = \sum_{u \in Q_{\mathrm{sw}}} y_u \in \{-8, -6, \dots, +8\}$:
     - For every $|Z| \le 6$, the pure-integer Cauchy–Schwarz bound $\|M_{\mathrm{full}} x\|_1^2 \le 64 \cdot \|M_{\mathrm{full}} x\|_2^2 = 64 \cdot 64 \cdot 32 = 131{,}072 < 363^2$ proves $\|M_{\mathrm{full}} x\|_1 \le 362$, bounding the entire Depth-0 contribution strictly above by $64 \cdot 4|Z| + 362 + 1 \le 1{,}899 < 2{,}047 = 64 \cdot 32 - 1$ (attained at $|Z| = 8$).
     - For $|Z| = 8$ ($y_u \equiv s_Z \in \{+1, -1\}$ uniformly across $Q_{\mathrm{sw}}$), every term $32 s_Z + (M_{\mathrm{full}} x)_r$ has constant sign $s_Z$, so zero column sums collapse the $63$-row sum to an exact closed form depending solely on the Hamming distance $k = |\{c < 31 : x_c = -M_{\mathrm{full}}[63, c]\}| \in \{0, \dots, 31\}$:
       $$\sum_{r=0}^{62} \big|32 s_Z + (M_{\mathrm{full}} x)_r\big| + |b_1 + 32 s_Z + s_L| = 63 \cdot 32 - s_Z(s_L + h) + |b_1 + 32 s_Z + s_L|, \qquad s_L = 31 - 2k.$$
       Exact binomial multiplicities $\binom{31}{k}$ (adjusted for the exact count of rows hitting $0$ when $x = \pm M_{\mathrm{full}}[r, \cdot]$) certify **all $2^{40} = 1{,}099{,}511{,}627{,}776$ ($> 1.099$ trillion) Depth-0 vectors across all `48` unique $b_1$ values in `6,144` exact integer steps** (`~14 ms` in pure Python!), including exact tie counts and exact $2^z$ layout multiplicities!
   - **Depth 1 ($127$ full half-roots + $q_{\mathrm{br}2}$):** Interacts ONLY with the $16$ normal quartets $Q_{\mathrm{norm}}$ ($\pm$-paired across all $64$ pairs) together with the $8$ left-half swapped cherries $A_{\mathrm{sw}}$ (on the $64$ left half-roots) and the $8$ right-half swapped cherries $B_{\mathrm{sw}}$ (on the $63$ right half-roots + $q_{\mathrm{br}2}$). Conditioned on $z \in \{\pm 1\}^{16}$, $A_{\mathrm{sw}}$ and $B_{\mathrm{sw}}$ **decouple completely**! Exact $t = 3$ separable additive threshold pruning inspects only **`3,873` of `32,768` canonical $z$ vectors (`88.18%` pruned)** and only **`75,717` of $2^{31} = 2{,}147{,}483{,}648$ canonical $(z, a, b)$ triples (`99.996474%` pruned)**!

3. **Exact $\pm$-Paired Additive Threshold Pruning on $B$ ($K_1$ and $K_2$) — $157.26$ Sextillion-Fold Reduction:**
   - On $B$, Layer 1 ($K_1$, $32$ cherries, $t = 4$) certifies all $2^{32} = 4{,}294{,}967{,}296$ vectors across `32` unique $b_1$ values in **`153,600` canonical pair checks (`99.98569%` pruned out of $2^{30}$)**; Layer 2 ($K_2$, $16$ quartets, $t = 2$) certifies all $2^{16} = 65{,}536$ vectors across `16` unique $b_2$ values in **`11,965` canonical pair checks (`26.9714%` pruned out of $2^{14}$)**; and $K_3, K_4, K_5$ (`8, 4, 3` splits) run exact reflected Gray code (`256 + 16 + 8` states).
   - On $C$, $K_3, K_4, K_5$ (`12, 6, 5` splits) run exact reflected Gray code (`4,096 + 64 + 32` states).
   - Combined, this achieves a **$1.5726 \times 10^{23}\times$ ($157.26$ sextillion-fold)** exact 1-side evaluation reduction ($55.61\text{T}\times$ on $B$, $460.35\text{ sextillion}\times$ on $C$) from $2^{63} + 2^{95} \approx 3.9614 \times 10^{28}$ 1-side vectors down to $251{,}898$ pure-integer evaluations ($268{,}282$ including all $128 \times 128 = 16{,}384$ active-top pairs)!

4. **Global Layer-5 Top-Tree Sweep & HiGHS MILP (`L4_cat` $\times$ `R6_32_64`, `7 × 7` Active Block) + Extreme Tightness:**
   Sweeping all `2 × 8 = 16` `(L4, R6)` hexadecet top-tree pairs via exact global Layer-5 HiGHS LP identified **`L4_cat = (0,(1,(2,3)))` $\times$ `R6_32_64 = ((0,1),((2,3),(4,5)))`** as the clear global winner (`13` unique 4-leaf / `3` hole vectors on $L$; `625` unique 6-leaf / `79` hole vectors on $R$):
   - **Left active ancestor sibling weights:** `(1, 2, 4, 8, 16, 16, 16)` ($\sum w_i = 63$, $\sum w_i^2 = 853$, `7` active rows).
   - **Right active ancestor sibling weights:** `(1, 2, 4, 8, 16, 32, 32)` ($\sum w_j = 95$, $\sum w_j^2 = 2{,}389$, `7` active columns).
   - Rank-1 active top–top block $A_{\mathrm{act}}$ (`7 × 7`, with `5,936` of `5,985` entries of $A$ explicitly asserted zero):
     $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 8 \\ 16 \\ 16 \\ 16 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 8 & 16 & 32 & 32 \end{pmatrix}, \qquad \|A\|_F^2 = 853 \times 2{,}389 = 2{,}037{,}817,$$
     with within-row pairs $291{,}745$, within-column pairs $193{,}473$, off-grid pairs $P_{\mathrm{off}} = 18{,}379{,}935$, $\mathbb{E}[\mathrm{off}] = 9{,}189{,}967.50$, $\min\mathrm{off} = 9{,}186{,}975$, and $\max |x^\mathsf{T} A y| = 63 \times 95 = 5{,}985$.
   - Two waves of parallel C++20 L1–L4 optimization coupled with exact global Layer-5 HiGHS MILP (`Wave 1 -> 9,421,868`, `Wave 2 -> 9,421,872`) achieved the exact certified optimum **`9,421,872`**.
   - **Extreme Tightness:** Across all $365{,}375{,}409{,}332{,}725{,}729{,}550{,}921{,}208{,}179{,}070{,}754{,}913{,}983{,}135{,}744$ ($2^{158}$) top-sign pairs, only **$370{,}157{,}461{,}438{,}464{,}000$ pairs ($1.0131 \times 10^{-28}\%$; $185{,}078{,}730{,}719{,}232{,}000$ modulo global sign reversal — one in $9.8708 \times 10^{29}$)** attain the minimum crossing count $9{,}421{,}872$.

Both full 6,143-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`, `41,889 B` each) in `run.py` and echoed in its JSON output. Discovery used offline C++20 L1–L4 search and HiGHS LP/MILP; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`array`, `json`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages, pure-integer `_isqrt` and `_comb`). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$.

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{6{,}143}{2} = 18{,}865{,}153$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Defining the $6{,}142 \times 6{,}142$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{6{,}142},\; t \in \{\pm 1\}^{6{,}142}} s^\mathsf{T} H t.$$

`run.py` builds $H$ (stored in compact 32-bit signed `array('i')`, with temporary `lca_L` in 16-bit signed `array('h')`) by **two independent methods** — (1) directly tallying all $18{,}865{,}153$ unordered leaf pairs at their unique LCAs in $L$ and $R$ (explicitly asserting uniqueness in both trees), and (2) verifying the intersection-cardinality determinant formula across all $6{,}142 \times 6{,}142 = 37{,}724{,}164$ entries (using exact clade-intersection monotonicity for graft–graft zeros and bit-intersection determinants on all remaining blocks, plus an offline full 6,144-bit bitset determinant check over all $37{,}724{,}164$ entries with zero frontier shortcut) — confirming identical agreement everywhere.

### 2. Verified Block-Zero, Active-Projection, 4-Level Hexadecet-Bridge, and Hadamard–Cauchy Decomposition

`run.py` contracts $L$ into 64 row clades and $R$ into 96 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($63$ splits), $\mathrm{graft}_L$ ($6{,}079$ splits), $\mathrm{top}_R$ ($95$ splits), and $\mathrm{graft}_R$ ($6{,}047$ splits). It then:

1. **Explicitly asserts all $6{,}079 \times 6{,}047 = 36{,}759{,}713$ graft–graft zeros** $H_{p,q} = 0$, proving $\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1$.
2. **Explicitly asserts all $5{,}936$ outside-support zeros** of the $63 \times 95$ block $A$ outside its $7 \times 7$ active support $\mathrm{active}_L \times \mathrm{active}_R$.
3. **Structurally partitions $\mathrm{top}_L$ into $(32, 16, 8, 4, 3)$ and $\mathrm{top}_R$ into $(D_0=(32, 8),\, D_1=(16, 8, 8),\, K_{3,4,5}=(12, 6, 5))$, explicitly asserts all $354{,}811$ cross-block zeros on $B$ and all $540{,}071$ cross-block zeros on $C$**, confirming $Q_{\mathrm{br}} = (1, 1, 1, 1)$ on both sides.
4. Evaluates $B$ via reflected Gray code on $K_5, K_4, K_3$ and exact $\pm$-paired threshold pruning on $K_2$ ($t = 2$) and $K_1$ ($t = 4$); evaluates $C$ via reflected Gray code on $K_5, K_4, K_3$, exact separable $\pm$-paired threshold pruning on Depth 1 ($t = 3$), and exact Hadamard–Cauchy orthogonality + Cauchy–Schwarz + binomial closed form on Depth 0; and combines all $128 \times 128 = 16{,}384$ active $(x_{\mathrm{act}}, y_{\mathrm{act}})$ pairs, proving:

- **Maximum signed agreement:** $G = 21{,}409$ across all $2^{12{,}284}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (18{,}865{,}153 - 21{,}409) / 2 = \mathbf{9{,}421{,}872}$;
- **Tightness:** exactly $370{,}157{,}461{,}438{,}464{,}000$ of the $2^{158}$ top-sign pairs attain $G = 21{,}409$, corresponding to an exact **`1,134`-digit** count ($\approx 6.4138 \times 10^{1{,}133}$, emitted in full in stdout line 1 as `minimizing_complete_layout_pairs`) of attaining complete ordered layout pairs out of $2^{12{,}284}$.

### 3. Seven Built-In Self-Tests, Constructive Attainment Check, and Independent Zero-Assumption C++20 Audit

Before computing the $n = 6{,}143$ result, `run.py` executes seven mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** Directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies brute-force inversions, full $H$-matrix enumeration, and block-zero decomposition agree identically.
2. **Published 8-leaf control (`crt = 9`):** Verifies exact agreement with $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017) via both $H$-matrix enumeration and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula.
3. **15-leaf $4 \times 4$ single-hole 1-level Cherry-Bridge control (`|Q_br| = 1`):** Cross-checks `_bridge_bucket_l1` bit-for-bit against direct non-bridge $2^k$ enumeration (`_direct_bucket_l1`).
4. **63-leaf $8 \times 8$ single-hole 2-Level Quartet-Bridge + $\pm$-Paired Threshold Pruning control (`Q_br = (1, 1)` on both $B$ and $C$):** Cross-checks `exact_3level_bucket_l1` + `_paired_layer_solve` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against completely direct, unpruned, non-paired $2^7$ enumeration (`_direct_bucket_l1`), plus clade contiguity and direct $O(n^2)$ inversion recounting.
5. **Exact Hadamard–Cauchy Depth-0 closed-form control on $H_{16}$ (`m_n = 8`, `q_sw = 2`, $2^{10} = 1{,}024$ states):** Cross-checks the exact Hadamard–Cauchy closed-form solver bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against full brute-force enumeration across all $32$ `(b1, sh)` queries.
6. **Exact $C$ Depth-1 separable $\pm$-paired threshold pruning control (`t = 1`):** Cross-checks the separable $(z, A_{\mathrm{sw}}, B_{\mathrm{sw}})$ pruned solver bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against full unpruned brute-force enumeration across all `(b2, sh2)` queries.
7. **255-leaf Fenwick vs direct $O(n^2)$ inversion control:** Verifies `inversions_fenwick` agrees identically with direct quadratic pairwise inversion recounting across all $\binom{255}{2} = 32{,}385$ pairs.

After proving $\operatorname{crt}(T) \ge 9{,}421{,}872$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 21{,}409$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity for all $12{,}285$ clades of $L$ and $R$, and verifies `inversions_fenwick(pi_L, pi_R) == 9421872`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..6142}`, verified clade contiguity for all $12{,}285$ clades, performed a **full direct $O(n^2)$ inversion recount over all $\binom{6{,}143}{2} = 18{,}865{,}153$ pairs (`direct_O(n^2)_inv == 9421872`)**, rebuilt $H$ independently by both direct pair enumeration ($18{,}865{,}153$ pairs) and **full 6,144-bit bitset determinants over ALL $37{,}724{,}164$ entries (zero frontier shortcut)**, confirmed all $36{,}759{,}713$ graft–graft zeros, all $5{,}936$ outside-support zeros of $A$, and all cross-block zeros, evaluated $K_5, K_4, K_3$ via **direct non-Gray from-scratch dot products**, evaluated **ALL $2^{16} = 65{,}536$ states of $B$'s $K_2$ EXHAUSTIVELY WITH ZERO PRUNING and NO pairing**, evaluated $B$'s $K_1$ with a **different pruning threshold $t = 3$ (vs `run.py`'s $t = 4$) and NO $-b_1$ shortcut**, evaluated $C$'s Depth 1 with a **different pruning threshold $t = 2$ (vs `run.py`'s $t = 3$) and NO $-b_2$ shortcut**, independently verified $C$'s Hadamard–Cauchy Depth-0 orthogonality and closed-form multiplicities using arbitrary-precision `BigUInt`, and cross-checked the optimal pair plus 300 random unprojected full top-sign pairs directly against the full $6{,}142 \times 6{,}142$ matrix $H$ — matching every single field and all **1,134 digits** of `minimizing_complete_layout_pairs` bit-for-bit in `11.86 s` (`8.70 s` user CPU).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `33.70 s` (cold) / **`22.32 s`** (warm) across two consecutive standalone runs (inner `getrusage`: **24.623 s** wall, **23.142 s** user CPU, **0.595 s** sys CPU)
- **Peak RSS:** `285,088 KiB` (**278.41 MiB**)
- **Stdout:** `151,839 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["9421872", "9421872"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-29` ($n = 3{,}583 \to 3{,}202{,}770$), `mrcoven94-28` ($n = 2{,}111 \to 1{,}110{,}151$), `mrcoven94-27` ($n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
