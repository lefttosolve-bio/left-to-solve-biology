# Certified 2,111-Leaf Tanglegram with Exact Crossing Number 1,110,151 ($\gamma(2{,}111) \ge 1{,}110{,}151$, $99.742\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 2{,}111 = 44 \times 48 - 1$ (leaves labelled $0, 1, \dots, 2{,}110$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram above $n = 2{,}000$ leaves**, the **first certified prime tanglegram past $1{,}100{,}000$ ($> 1.11$ million) crossings**, the **first certified prime tanglegram past $99.74\%$ of the exact universal ceiling** (reaching **$99.7419\%$**, $+20$ crossings above $99.74\%$, leaving a gap of only $2{,}873$ crossings $= 0.2581\%$), reaching **$99.6473\%$ of $n^2 / 4$** and **$99.6945\%$ of $\frac{1}{2}\binom{n}{2}$**, and certifying **all $2^{90} = 1{,}237{,}940{,}039{,}285{,}380{,}274{,}899{,}124{,}224$ ($> 1.2379$ octillion)** top-sign pairs across **all** $2^{2{,}110} \times 2^{2{,}110} = 2^{4{,}220}$ ordered layout pairs in **$8.23\text{ s}$ pure-Python wall time (`5.54 s` user CPU, `84.23 MiB` peak RSS)** via our newly introduced **Exact 2-Level Quartet-Bridge Factorization** combined with **Exact $\pm$-Paired Additive Threshold Pruning** (**$850.2$ million-fold** exact evaluation reduction) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 1{,}110{,}151.$$

Accordingly, `claim.json` records the point interval `["1110151", "1110151"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(2{,}111) \ge 1{,}110{,}151$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 2{,}111$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+1{,}107{,}785$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+1{,}107{,}357$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+1{,}106{,}072$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+1{,}104{,}718$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+1{,}103{,}472$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+1{,}102{,}264$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+1{,}098{,}095$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+1{,}096{,}274$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+1{,}092{,}254$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+1{,}078{,}556$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+1{,}062{,}749$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+1{,}047{,}786$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+1{,}029{,}681$ |
| Monotonicity from $n = 1{,}087$ (`mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+816{,}768$ |
| Initial 2-level Quartet-Bridge seed (`16_8_812` $\times$ `16_16_16`) | Pre-optimization seed | $1{,}109{,}409$ | $+742$ |
| Initial 2-level Quartet-Bridge seed (`16_12_16` $\times$ `16_16_16`) | Pre-optimization seed | $1{,}109{,}714$ | $+437$ |
| Wave-1 exact 2-level Quartet-Bridge SA (`16_12_16` $\times$ `16_16_16`, `6 × 6` active) | Exact 2-level Quartet-Bridge SA | $1{,}110{,}088$ | $+63$ |
| Wave-1 exact 2-level Quartet-Bridge SA (`16_8_812` $\times$ `16_16_16`, `6 × 6` active) | Exact 2-level Quartet-Bridge SA | $1{,}110{,}143$ | $+8$ |
| Wave-2 / Wave-3 exact joint 3-layer SA (`16_8_812` $\times$ `16_16_16`) | Exact 2-level Quartet-Bridge SA | $1{,}110{,}145$ / $1{,}110{,}149$ | $+6$ / $+2$ |
| **This witness (`mrcoven94-28`)** | **$44 \times 48$ single-hole 2-Level Quartet-Bridge grid (`16_8_812` $\times$ `16_16_16`, `6 × 6` active, `99.742%` of ceiling)** | **$1{,}110{,}151$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 2{,}111$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`mrcoven94-27`), and **$2{,}111$ (`mrcoven94-28`)**). The unrestricted maximum $\gamma(2{,}111)$ remains open (this submission claims no upper bound on $\gamma(2{,}111)$; the universal bound $\gamma(2{,}111) \le \lfloor\binom{2{,}111}{2}/2 - 2{,}111/4\rfloor = \lfloor 1{,}113{,}024.75\rfloor = 1{,}113{,}024$ means this witness reaches **$1{,}110{,}151 / 1{,}113{,}024 = 99.7419\%$** of the universal ceiling, **$99.6473\%$ of $n^2/4 = 1{,}114{,}080.25$**, and **$99.6945\%$ of $\frac{1}{2}\binom{n}{2} = 1{,}113{,}552.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, 2-Level Quartet-Bridge Factorization, and Exact $\pm$-Paired Pruning

The 2,111-leaf pair decomposes cleanly as a **multiple-of-4 $\times$ multiple-of-4 single-hole $44 \times 48$ incomplete grid** ($44 \times 48 - 1 = 2{,}111$, with $R = 4 \times 11 = 44$ rows and $C = 4 \times 12 = 48$ columns) with its unique vacant cell at `(row 43, col 47)`:

- **Rows `0..42` (43 full rows):** each row $r$ holds all 48 leaves $48r, 48r + 1, \dots, 48r + 47$.
- **Row `43` (hole row):** holds 47 leaves `2064..2110`, with column `47` vacant.
- **Columns `0..46` (47 full columns):** each column $c$ holds 44 leaves $\{48r + c : 0 \le r \le 43\}$.
- **Column `47` (hole column):** holds 43 leaves $\{48r + 47 : 0 \le r \le 42\}$.

Four structural and algorithmic breakthroughs enabled certifying **$1{,}110{,}151$ (`99.7419%`)** over **$1.2379$ octillion ($2^{90}$)** top-sign pairs in **$8.23\text{ s}$ inner wall (`5.54 s` user CPU, `84.23 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact 2-Level Quartet-Bridge Factorization (`Q_br = (1, 1)` on Both $B$ and $C$):**
   Because both grid dimensions are multiples of $4$ ($R = 4q_L = 44$, $C = 4q_R = 48$), every top tree is structured as a 2-level all-quartet hierarchy:
   - **Level 1 ($K_1$):** $m_L = 22$ left cherries (on $B$) and $m_R = 24$ right cherries (on $C$);
   - **Level 2 ($K_2$):** $q_L = 11$ left quartet roots `((4i,4i+1),(4i+2,4i+3))` and $q_R = 12$ right quartet roots;
   - **Level 3 ($K_3$):** $q_L - 1 = 10$ upper left splits (of the 11-leaf contracted quartet tree $T_L^{(4)}$) and $q_R - 1 = 11$ upper right splits (of the 12-leaf contracted quartet tree $T_R^{(4)}$).

   Inside every full graft tree $g$, **Layer 1** ($\operatorname{root}(g)$) splits every cherry $1+1$ into two balanced half-trees $g_L, g_R$, and **Layer 2** ($\operatorname{root}(g_L), \operatorname{root}(g_R)$) splits every quartet $1+1$ into four balanced quarter-trees $g_{LL}, g_{LR}, g_{RL}, g_{RR}$ (leaving at most one leaf per quartet inside each quarter-tree). Consequently:
   - **On $B$ (`43 × 2,063`):** $Q_1$ (`47` full column roots) interacts ONLY with $K_1$ (`22` cherries); $Q_2$ (`95` full half-roots) interacts ONLY with $K_2$ (`11` quartets); $Q_3$ (`1,919` quarter-tree splits) interacts ONLY with $K_3$ (`10` upper splits); **ONLY TWO SINGLE BRIDGE ROWS** remain: $q_{\mathrm{br}1}$ (root of hole column `47`) and $q_{\mathrm{br}2}$ (hole half-root of column `47`, zero on $K_1$)! All **$67{,}376$** cross-block zeros are explicitly asserted in `run.py`.
   - **On $C$ (`2,067 × 47`):** $Q_1$ (`43` full row roots) interacts ONLY with $K_1$ (`24` cherries); $Q_2$ (`87` full half-roots) interacts ONLY with $K_2$ (`12` quartets); $Q_3$ (`1,935` quarter-tree splits) interacts ONLY with $K_3$ (`11` upper splits); **ONLY TWO SINGLE BRIDGE ROWS** remain ($q_{\mathrm{br}1}$ and $q_{\mathrm{br}2}$ of hole row `43`)! All **$73{,}718$** cross-block zeros are explicitly asserted in `run.py`.
   - This immediately collapses the $2^{21}$ non-cherry left states to $2^{11} + 2^{10} = 3{,}072$ states and the $2^{23}$ non-cherry right states to $2^{12} + 2^{11} = 6{,}144$ states with **zero approximation**.

2. **Exact $\pm$-Paired Additive Threshold Pruning on Layer 1 ($K_1$):**
   On Layer 1 ($2N$ rows $\times 2m_h$ cherries, $m_h = 11$ on $B$, $m_h = 12$ on $C$), halving $K_1 = K_{1a} \sqcup K_{1b}$ (with the unique active hole cherry $u_{\mathrm{hole}} \in K_{1b}$) and pairing rows into exact sign-conjugate pairs $(+P_r, +Q_r)$ and $(+P_r, -Q_r)$ (with the final pair partnering row $2N - 2$ with the bridge row $q_{\mathrm{br}1}$, which vanishes on $u_{\mathrm{hole}}$) yields, for every $(x_1, x_2) \in \{\pm 1\}^{m_h} \times \{\pm 1\}^{m_h}$ with $u_r = P_r \cdot x_1$ and $v_r = Q_r \cdot x_2$:
   $$|u_r + v_r| + |u_r - v_r| = 2\max(|u_r|, |v_r|) \le 2t + 2(|u_r| - t)_+ + 2(|v_r| - t)_+,$$
   and on the bridge pair $(u_h, v_h, v'_h)$ with $|v_h - v'_h| = 1$:
   $$|u_h + v_h| + |b_1 + u_h - v'_h| \le 2\max(|u_h|, |v_h|) + |b_1| + 1.$$
   Sorting the $2^{m_h-1}$ canonical half-vectors $u$ and $v$ descending by $F_t(u) = \sum_{r=0}^{N-1} (|u_r| - t)_+$ ($t = 3$ on $B$, $t = 2$ on $C$) and breaking **strictly** below the current optimum in a single pass across all unique $|b_1|$ values (exploiting exact $(-x_1, -x_2)$ negation symmetry) certifies **all $2^{22} = 4{,}194{,}304$ vectors on $B$ in $55{,}958$ pair checks ($94.66\%$ exact pruning, $0.5\text{ s}$)** and **all $2^{24} = 16{,}777{,}216$ vectors on $C$ in $104{,}562$ pair checks ($97.51\%$ exact pruning, $2.5\text{ s}$)** — including **exact tie counts and exact $2^z$ complete-layout multiplicities**!
   - Combined with 2-level Quartet-Bridge, this achieves an **$850{,}202{,}305\times$ ($850.2$ million-fold)** exact evaluation reduction ($144.0\text{M}\times$ on $B$, $1.226\text{B}\times$ on $C$) from $2^{43} + 2^{47} = 149.53\text{ trillion}$ 1-side vectors down to $175{,}880$ pure-integer evaluations.

3. **All-Quartet Top-Tree Selection (`16_8_812` $\times$ `16_16_16`, Lowest $\|A\|_F^2$):**
   An exhaustive sweep of 6 candidate 11-leaf contracted left quartet trees ($2^9 = 512$ orderings) and 8 candidate 12-leaf contracted right quartet trees ($2^{10} = 1{,}024$ orderings) followed by 4 waves of joint 3-layer exact SA (`39,490,800` exact $2^{90}$-pair steps) established `16_8_812` $\times$ `16_16_16` (`1,110,151`, beating `16_12_16` $\times$ `16_16_16`'s `1,110,088` by $+63$ crossings):
   - **Left top tree (`16_8_812` on 44 row blocks, 22 cherries, 11 quartets):** `(((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15)))),((((16,17),(18,19)),((20,21),(22,23))),((((24,25),(26,27)),((28,29),(30,31))),((((32,33),(34,35)),((36,37),(38,39))),((40,41),(42,43))))))` — ancestor sibling weights `(1, 2, 8, 8, 8, 16)` ($\sum w_i^2 = 453$, `6` active rows).
   - **Right top tree (`16_16_16` on 48 column blocks, 24 cherries, 12 quartets):** `(((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15)))),(((((16,17),(18,19)),((20,21),(22,23))),(((24,25),(26,27)),((28,29),(30,31)))),((((32,33),(34,35)),((36,37),(38,39))),(((40,41),(42,43)),((44,45),(46,47))))))` — ancestor sibling weights `(1, 2, 4, 8, 16, 16)` ($\sum w_j^2 = 597$, `6` active columns).
   - Rank-1 active top-top block $A_{\mathrm{act}}$ (`6 × 6`, with `1,985` of `2,021` entries of $A$ explicitly asserted zero):
     $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 8 \\ 8 \\ 8 \\ 16 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 8 & 16 & 16 \end{pmatrix}, \qquad \|A\|_F^2 = 453 \times 597 = 270{,}441,$$
     with within-row pairs $49{,}585$, within-column pairs $45{,}365$, off-grid pairs $P_{\mathrm{off}} = 2{,}132{,}155$, $\mathbb{E}[\mathrm{off}] = 1{,}065{,}897.50$, $\min\mathrm{off} = 1{,}065{,}067$, and $\max |x^\mathsf{T} A y| = 43 \times 47 = 2{,}021$.

4. **Extreme Tightness:**
   Across all $1{,}237{,}940{,}039{,}285{,}380{,}274{,}899{,}124{,}224$ ($2^{90}$) top-sign pairs, only **$853{,}579{,}200$ pairs ($6.8952 \times 10^{-17}\%$; $426{,}789{,}600$ modulo global sign reversal — one in $1.4503 \times 10^{18}$)** attain the minimum crossing count $1{,}110{,}151$.

Both full 2,111-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`, `13,665 B` each) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact 2-level Quartet-Bridge optimizer running joint 3-layer SA (`39.49M` exact $2^{90}$-pair steps); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$.

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{2{,}111}{2} = 2{,}227{,}105$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Defining the $2{,}110 \times 2{,}110$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{2{,}110},\; t \in \{\pm 1\}^{2{,}110}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $2{,}227{,}105$ unordered leaf pairs at their unique LCAs in $L$ and $R$ (explicitly asserting uniqueness in both trees), and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $2{,}110 \times 2{,}110 = 4{,}452{,}100$ entries agree identically.

### 2. Verified Block-Zero, Active-Projection, 2-Level Quartet-Bridge, and $\pm$-Paired Decomposition

`run.py` contracts $L$ into 44 row clades and $R$ into 48 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($43$ splits), $\mathrm{graft}_L$ ($2{,}067$ splits), $\mathrm{top}_R$ ($47$ splits), and $\mathrm{graft}_R$ ($2{,}063$ splits). It then:

1. **Explicitly asserts all $2{,}067 \times 2{,}063 = 4{,}264{,}221$ graft–graft zeros** $H_{p,q} = 0$, proving $\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1$.
2. **Explicitly asserts all $1{,}985$ outside-support zeros** of the $43 \times 47$ block $A$ outside its $6 \times 6$ active support $\mathrm{active}_L \times \mathrm{active}_R$.
3. **Structurally partitions $\mathrm{top}_L$ into $(K_{1,L}, K_{2,L}, K_{3,L}) = (22, 11, 10)$ and $\mathrm{top}_R$ into $(K_{1,R}, K_{2,R}, K_{3,R}) = (24, 12, 11)$, explicitly asserts all $67{,}376$ cross-block zeros on $B$ and all $73{,}718$ cross-block zeros on $C$**, confirming $Q_{\mathrm{br}} = (1, 1)$ on both sides.
4. Exhaustively evaluates $K_3$ and $K_2$ via exact reflected Gray code (with bijection and from-scratch end-state checks), discovers and explicitly asserts every $\pm$-paired sign identity on $K_1 \times (Q_1 \cup \{q_{\mathrm{br}1}\})$, evaluates all $2^{22}$ ($B$) and $2^{24}$ ($C$) vectors of $K_1$ via exact 1-pass additive threshold pruning, and combines all $64 \times 64 = 4{,}096$ active $(x_{\mathrm{act}}, y_{\mathrm{act}})$ pairs, proving:

- **Maximum signed agreement:** $G = 6{,}803$ across all $2^{4{,}220}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (2{,}227{,}105 - 6{,}803) / 2 = \mathbf{1{,}110{,}151}$;
- **Tightness:** exactly $853{,}579{,}200$ of the $2^{90}$ top-sign pairs attain $G = 6{,}803$, corresponding to exactly **$6{,}744{,}860{,}151{,}787{,}897{,}754{,}980{,}546{,}684{,}884{,}589{,}672{,}795{,}530{,}608{,}150{,}097{,}499{,}845{,}801{,}201{,}274{,}545{,}910{,}317{,}843{,}788{,}131{,}491{,}440{,}143{,}629{,}429{,}137{,}088{,}851{,}138{,}151{,}506{,}717{,}052{,}233{,}793{,}589{,}185{,}149{,}733{,}468{,}777{,}668{,}121{,}018{,}413{,}554{,}951{,}143{,}599{,}790{,}460{,}189{,}270{,}184{,}577{,}032{,}832{,}824{,}147{,}829{,}934{,}838{,}466{,}880{,}152{,}766{,}567{,}551{,}366{,}550{,}448{,}664{,}457{,}211{,}115{,}344{,}076{,}998{,}810{,}293{,}291{,}000{,}484{,}117{,}500{,}629{,}924{,}934{,}272{,}958{,}514{,}709{,}002{,}523{,}167{,}301{,}255{,}450{,}971{,}058{,}881{,}837{,}672{,}041{,}018{,}354{,}279{,}769{,}484{,}926{,}626{,}160{,}124{,}828{,}815{,}578{,}575{,}295{,}953{,}764{,}352$** (`388` digits, $\approx 6.7448 \times 10^{387}$) attaining complete ordered layout pairs out of $2^{4{,}220}$.

### 3. Four Built-In Self-Tests, Constructive Attainment Check, and Independent Unpruned-$2^{22}/2^{24}$ C++20 Audit

Before computing the $n = 2{,}111$ result, `run.py` executes four mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** Directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies brute-force inversions, full $H$-matrix enumeration, and block-zero decomposition agree identically.
2. **Published 8-leaf control (`crt = 9`):** Verifies exact agreement with $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017) via both $H$-matrix enumeration and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula.
3. **15-leaf $4 \times 4$ single-hole 1-level Cherry-Bridge control (`|Q_br| = 1`):** Cross-checks `_bridge_bucket_l1` bit-for-bit against direct non-bridge $2^k$ enumeration (`_direct_bucket_l1`).
4. **63-leaf $8 \times 8$ single-hole 2-Level Quartet-Bridge + $\pm$-Paired Threshold Pruning control (`Q_br = (1, 1)` on BOTH $B$ and $C$):** Cross-checks `exact_3level_bucket_l1` + `_paired_k1_solve` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against completely direct, unpruned, non-paired $2^7$ enumeration (`_direct_bucket_l1`), plus clade contiguity and direct $O(n^2)$ inversion recounting.

After proving $\operatorname{crt}(T) \ge 1{,}110{,}151$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 6{,}803$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity for all $4{,}221$ clades of $L$ and $R$, and directly recounts all $\binom{2{,}111}{2} = 2{,}227{,}105$ leaf pairs to assert `inversions(pi_L, pi_R) == 1110151`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..2110}`, rebuilt $H$ independently by both direct pair enumeration ($2{,}227{,}105$ pairs) and 2,176-bit bitset determinants ($4{,}452{,}100$ entries), confirmed all $4{,}264{,}221$ graft–graft zeros, all $1{,}985$ outside-support zeros of $A$, and all $67{,}376 + 73{,}718$ cross-block zeros, evaluated $K_3$ and $K_2$ via **direct non-Gray from-scratch dot products**, evaluated **ALL $2^{22} = 4{,}194{,}304$ ($B$) and ALL $2^{24} = 16{,}777{,}216$ ($C$) vectors of $K_1$ EXHAUSTIVELY WITHOUT $\pm$-PAIRING AND WITHOUT THRESHOLD PRUNING** using arbitrary-precision `BigUInt` layout counting, cross-checked the optimal pair plus 200 random unprojected full top-sign pairs directly against the full $2{,}110 \times 2{,}110$ matrix $H$, and verified clade contiguity and direct $O(n^2)$ inversion recounting — matching every single field and all **388 digits** of `total_min_layouts` bit-for-bit in `2.75 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `9.860 s` / `8.808 s` across two consecutive standalone runs (inner `getrusage`: **8.225 s** wall, **5.537 s** user CPU, **0.211 s** sys CPU)
- **Peak RSS:** `86,252 KiB` (**84.23 MiB**)
- **Stdout:** `49,920 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["1110151", "1110151"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-27` ($n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
