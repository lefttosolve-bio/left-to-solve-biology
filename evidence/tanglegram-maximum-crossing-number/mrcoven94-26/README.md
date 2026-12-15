# Certified 571-Leaf Tanglegram with Exact Crossing Number 80,470 ($\gamma(571) \ge 80{,}470$, $99.072\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 571 = 22 \times 26 - 1$ (leaves labelled $0, 1, \dots, 570$ with the identity matching $i \leftrightarrow i$) — the **first certified tanglegram to break past $99.000\%$ of the exact universal ceiling** (reaching **$99.0717\%$**, $+58$ crossings above $99.000\%$), breaking past **$80{,}000$ crossings**, **$98.72\%$ of $n^2 / 4$**, and certifying **over $70.36$ trillion ($2^{46} = 70{,}368{,}744{,}177{,}664$)** top-sign pairs across **all** $2^{570} \times 2^{570} = 2^{1{,}140}$ ordered layout pairs in **$0.68\text{ s}$ pure-Python user CPU** via a new **Exact Cherry-Bridge Factorization** theorem — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 80{,}470.$$

Accordingly, `claim.json` records the point interval `["80470", "80470"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(571) \ge 80{,}470$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 571$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+78{,}104$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+77{,}676$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+76{,}391$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+75{,}037$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+73{,}791$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+72{,}583$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+68{,}414$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+66{,}593$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+62{,}573$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+48{,}875$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+33{,}068$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+18{,}105$ |
| Initial Cherry-Bridge seed (`8_6_8` $\times$ `8_8_442`) | Pre-joint-optimization seed | $80{,}272$ | $+198$ |
| Initial Cherry-Bridge seed (`8_6_8` $\times$ `8_8_46`) | Pre-joint-optimization seed | $80{,}306$ | $+164$ |
| Wave-1 frozen-cherry SA (both `8_6_8 × 8_8_46` & `8_6_8 × 8_8_442`) | Exact Cherry-Bridge SA | $80{,}464$ | $+6$ |
| Wave-2 joint cherry + subtree SA (`8_6_8` $\times$ `8_8_442`, `5 × 5` active) | Exact joint Cherry-Bridge SA | $80{,}465$ | $+5$ |
| **This witness (`mrcoven94-26`)** | **$22 \times 26$ single-hole Cherry-Bridge grid (`8_6_8` $\times$ `8_8_46`, `5 × 6` active, `99.072%` of ceiling)** | **$80{,}470$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 571$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), and **$571$ (`mrcoven94-26`)**). The unrestricted maximum $\gamma(571)$ remains open (this submission claims no upper bound on $\gamma(571)$; the universal bound $\gamma(571) \le \lfloor\binom{571}{2}/2 - 571/4\rfloor = \lfloor 81{,}224.75\rfloor = 81{,}224$ means this witness reaches **$80{,}470 / 81{,}224 = 99.0717\%$** of the universal ceiling, and **$98.724\%$ of $n^2/4 = 81{,}510.25$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure and Exact Cherry-Bridge Factorization

The 571-leaf pair decomposes cleanly as an **even $\times$ even single-hole $22 \times 26$ incomplete grid** ($22 \times 26 - 1 = 571$) with its unique vacant cell at `(row 21, col 25)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 25)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  26.. 51)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  52.. 77)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  78..103)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 104..129)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 130..155)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 156..181)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 182..207)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 208..233)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 234..259)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 260..285)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 286..311)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 312..337)
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 338..363)
Row 14: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 364..389)
Row 15: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 390..415)
Row 16: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 416..441)
Row 17: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 442..467)
Row 18: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 468..493)
Row 19: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 494..519)
Row 20: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 520..545)
Row 21: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 546..570; col 25 vacant)
```

Three structural and algorithmic breakthroughs enabled certifying **$80{,}470$ (`99.072%`)** over **$70.36$ trillion** top-sign pairs in **$0.68\text{ s}$ user CPU (`2.29 s` container wall)** in pure Python 3.12 stdlib:

1. **Exact Cherry-Bridge Factorization (`2,321×` Exact State Reduction — Breaking the Exponential Certification Barrier):**
   In an even $\times$ even grid ($R = 2m_L = 22$, $C = 2m_R = 26$) whose top trees are all-cherry ($m_L = 11$ left cherries, $m_R = 13$ right cherries), every full graft tree $g$ achieves its maximum crossing density when its root splits every top-tree cherry $(2c, 2c+1)$ one-on-left and one-on-right. For any such cherry-balanced graft tree:
   - Every **internal split below $\operatorname{root}(g)$** has at most one leaf from each cherry, so $H[\text{sub-root}(g), \text{cherry}] = 0$ identically;
   - Every **non-cherry top split** $v$ separates $a$ full cherries from $b$ full cherries, so both sides of $\operatorname{root}(g)$ contain exactly $a$ leaves on $v$'s left and $b$ leaves on $v$'s right, giving $H[\operatorname{root}(g), v] = ab - ab = 0$ identically!
   - Consequently, across all $545$ graft columns of $B$ (`21 × 545`), **all $25$ full column roots interact ONLY with the $11$ cherries ($|Q_1| = 25$), all $519$ sub-root splits interact ONLY with the $10$ non-cherries ($|Q_2| = 519$), and ONLY ONE SINGLE BRIDGE ROW ($|Q_{\mathrm{br}}| = 1$, the root of hole column `25`) couples them!**
   - Symmetrically, across all $549$ graft rows of $C$ (`549 × 25`), **$|Q_1| = 21$, $|Q_2| = 527$, and $|Q_{\mathrm{br}}| = 1$ (the root of hole row `21`)!**
   - Partitioning $v = (v_1, v_2) \in \{\pm 1\}^{|K_1|} \times \{\pm 1\}^{|K_2|}$ reduces exact exhaustive evaluation with **zero approximation and zero symmetry shortcuts** from $2^{21} + 2^{25} = 35{,}651{,}584$ states down to $(2^{11} + 2^{10}) + (2^{13} + 2^{12}) = 3{,}072 + 12{,}288 = \mathbf{15{,}360}$ **states** (**$682.7\times$ on $B$, $2{,}730.7\times$ on $C$, $2{,}321.1\times$ combined**) plus only $22 \times 16 = 352$ bridge-bucket pairs on $B$ and $26 \times 32 = 832$ bridge-bucket pairs on $C$!
2. **All-Cherry Top-Tree Selection (`8_6_8` $\times$ `8_8_46`, Highest First-Moment & Corner Ceilings):**
   An exact exhaustive sweep of 6 candidate 11-leaf contracted left top trees (over all $2^9 = 512$ orderings) and 9 candidate 13-leaf contracted right top trees (over all $2^{11} = 2{,}048$ orderings) identified our `#1` pair:
   - **Left top tree (`8_6_8` on 22 row blocks, all 11 cherries):** `((((0,1),(2,3)),((4,5),(6,7))),(((8,9),((10,11),(12,13))),(((14,15),(16,17)),((18,19),(20,21)))))` — ties the highest 22-leaf full donor mean (`101.178`) while achieving superior depth-5 hole tilt (`+4.59`/col vs `8_8_24`'s `+3.22`) at ancestor sibling weights `(1, 2, 4, 6, 8)` ($\sum w_i^2 = 121$, `5` active rows).
   - **Right top tree (`8_8_46` on 26 column blocks, all 13 cherries):** `((((0,1),(2,3)),((4,5),(6,7))),((((8,9),(10,11)),((12,13),(14,15))),(((16,17),(18,19)),((20,21),((22,23),(24,25))))))` — ties the highest 26-leaf full donor mean (`144.987`) while achieving `+6.05`/row corner tilt at depth-6 hole leaf `col 25` with ancestor sibling weights `(1, 2, 2, 4, 8, 8)` ($\sum w_j^2 = 153$, `6` active columns).
   - Rank-1 active top-top block $A_{\mathrm{act}}$ (`5 × 6`, with `495` of `525` entries of $A$ explicitly asserted zero):
     $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 6 \\ 8 \end{pmatrix}\begin{pmatrix} 1 & 2 & 2 & 4 & 8 & 8 \end{pmatrix}, \qquad \|A\|_F^2 = 121 \times 153 = 18{,}513,$$
     with $P_{\mathrm{off}} = 149{,}625$, $\mathbb{E}[\mathrm{off}] = 74{,}766.30$, $\min\mathrm{off} = 74{,}550$, and $\max |x^\mathsf{T} A y| = 21 \times 25 = 525$.
   - Joint Cherry-Matrix + Subtree exact SA on `8_6_8` $\times$ `8_8_46` reached **`80,470` (`99.0717%`)**, beating `8_6_8` $\times$ `8_8_442` (`80,465`) by $+5$ crossings and frozen-cherry Wave 1 (`80,464`) by $+6$ crossings.
3. **Extreme Tightness:**
   Across all $70{,}368{,}744{,}177{,}664$ top-sign pairs, only **$167{,}600$ pairs (`0.000000238%`; $83{,}800$ modulo global sign reversal — one in $419{,}861{,}242$)** attain the minimum crossing count $80{,}470$.

Both full 571-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact Cherry-Bridge optimizer running joint Cherry-Matrix sign-flip and contracted subtree SA (`> 3.6M` exact $70.37\text{T}$-pair steps); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{571}{2} = 162{,}735$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Defining the $570 \times 570$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{570},\; t \in \{\pm 1\}^{570}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $162{,}735$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $324{,}900$ entries agree identically.

### 2. Verified Block-Zero, Active-Projection, and Exact Cherry-Bridge Decomposition

`run.py` contracts $L$ into 22 row clades and $R$ into 26 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($21$ splits), $\mathrm{graft}_L$ ($549$ splits), $\mathrm{top}_R$ ($25$ splits), and $\mathrm{graft}_R$ ($545$ splits). It then:

1. **Explicitly asserts all $549 \times 545 = 299{,}205$ graft–graft zeros** $H_{p,q} = 0$, proving $\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1$.
2. **Explicitly asserts all $495$ outside-support zeros** of the $21 \times 25$ block $A$ outside its $5 \times 6$ active support $\mathrm{active}_L \times \mathrm{active}_R$.
3. **Structurally partitions $\mathrm{top}_L$ into $(K_{1,L}, K_{2,L})$ ($11$ cherries, $10$ non-cherries) and $\mathrm{top}_R$ into $(K_{1,R}, K_{2,R})$ ($13$ cherries, $12$ non-cherries), explicitly asserts all $5{,}959$ cross-block zeros in $B$ (`K2_L × Q1_B` and `K1_L × Q2_B`) and all $7{,}103$ cross-block zeros in $C$ (`K2_R × Q1_C` and `K1_R × Q2_C`)**, leaving only $|Q_{\mathrm{br}}(B)| = 1$ and $|Q_{\mathrm{br}}(C)| = 1$ bridge row on each side.
4. For each side $M \in \{B, C^\mathsf{T}\}$, because every $v = (v_1, v_2) \in \{\pm 1\}^{|K_1|} \times \{\pm 1\}^{|K_2|}$ satisfies the exact identity
   $$\|M^\mathsf{T} v\|_1 = \|M_{Q_1, K_1}^\mathsf{T} v_1\|_1 + \|M_{Q_2, K_2}^\mathsf{T} v_2\|_1 + \sum_{q \in Q_{\mathrm{br}}} \bigl|b_1(v_1)_q + b_2(v_2)_q\bigr|,$$
   `run.py` exhaustively evaluates ALL $2^{|K_1|}$ vectors $v_1$ and ALL $2^{|K_2|}$ vectors $v_2$ via exact reflected Gray code (with explicit state-count bijection, end-state Gray mask, and from-scratch recomputation checks), buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^z$ by $(\mathrm{proj}, b_{\mathrm{br}})$, combines all bridge-bucket pairs ($352$ on $B$, $832$ on $C$), and combines all $32 \times 64 = 2{,}048$ projected $(x_{\mathrm{act}}, y_{\mathrm{act}})$ pairs, proving:

- **Maximum signed agreement:** $G = 1{,}795$ across all $2^{1{,}140}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (162{,}735 - 1{,}795) / 2 = \mathbf{80{,}470}$;
- **Tightness:** exactly $167{,}600$ of the $70{,}368{,}744{,}177{,}664$ top-sign pairs ($0.000000238\%$; $83{,}800$ modulo global sign reversal) attain $G = 1{,}795$, corresponding to exactly **$27{,}889{,}559{,}782{,}846{,}085{,}514{,}180{,}522{,}689{,}683{,}607{,}717{,}131{,}906{,}864{,}670{,}828{,}964{,}109{,}068{,}898{,}171{,}378{,}276{,}626{,}871{,}658{,}373{,}283{,}738{,}011{,}303{,}936$** attaining complete ordered layout pairs out of $2^{1{,}140}$.

### 3. Three Self-Tests, Constructive Attainment Check, and Independent Non-Bridge C++20 Audit

Before computing the $n = 571$ result, `run.py` executes three mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** Directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies exact agreement with $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017) via both $H$-matrix enumeration and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula.
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control (`|Q_br| = 1` on both $B$ and $C$):** Directly cross-checks `_bridge_bucket_l1` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against direct non-bridge exhaustive $2^k$ enumeration and direct `O(n^2)` inversion recounting.

After proving $\operatorname{crt}(T) \ge 80{,}470$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 1{,}795$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity for every clade of $L$ and $R$, and directly recounts all $\binom{571}{2} = 162{,}735$ pairs to assert `inversions(pi_L, pi_R) == 80470`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..570}`, rebuilt $H$ by direct pair enumeration, confirmed all $299{,}205$ graft–graft zeros and all $495$ outside-support zeros of $A$, and independently evaluated **ALL $2^{21} = 2{,}097{,}152$ $x$ vectors and ALL $2^{25} = 33{,}554{,}432$ $y$ vectors WITHOUT Cherry-Bridge factorization and WITHOUT sign-reversal involution** using arbitrary-precision `BigUInt` layout counting, plus clade contiguity and direct $O(n^2)$ inversion recounting, matching every single field bit-for-bit (`maxG = 1795`, `exact_crt = 80470`, `top_ties = 167600`, the exact 101-digit `total_min_layouts`, and `direct_inv = 80470`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `2.29 s` / `2.35 s` across two consecutive standalone runs (inner `getrusage`: **1.107 s** wall, **0.682 s** user CPU, **0.085 s** sys CPU)
- **Peak RSS:** `69,280 KiB` (**67.66 MiB**)
- **Stdout:** `12,539 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["80470", "80470"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
