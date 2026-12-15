# Certified 1,087-Leaf Tanglegram with Exact Crossing Number 293,383 ($\gamma(1{,}087) \ge 293{,}383$, $99.503\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 1{,}087 = 32 \times 34 - 1$ (leaves labelled $0, 1, \dots, 1{,}086$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram above $n = 1{,}000$ leaves**, the **first certified prime tanglegram to break past $99.500\%$ of the exact universal ceiling** (reaching **$99.5031\%$**, $+9$ crossings above $99.500\%$ and $+156$ above $99.45\%$), breaking past **$99.319\%$ of $n^2 / 4$** ($+58$ above $99.3\%$), and certifying **all $2^{64} = 18{,}446{,}744{,}073{,}709{,}551{,}616$ ($> 18.44$ quintillion)** top-sign pairs across **all** $2^{1{,}086} \times 2^{1{,}086} = 2^{2{,}172}$ ordered layout pairs in **$2.97\text{ s}$ pure-Python wall time (`30.88 MiB` peak RSS)** via **Exact Cherry-Bridge Factorization** ($36{,}408.9\times$ exact state reduction) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 293{,}383.$$

Accordingly, `claim.json` records the point interval `["293383", "293383"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(1{,}087) \ge 293{,}383$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 1{,}087$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+291{,}017$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+290{,}589$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+289{,}304$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+287{,}950$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+286{,}704$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+285{,}496$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+281{,}327$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+279{,}506$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+275{,}486$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+261{,}788$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+245{,}981$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+231{,}018$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+212{,}913$ |
| Initial Cherry-Bridge seed (`8_8_16` $\times$ `12_12_10`) | Pre-optimization seed | $292{,}597$ | $+786$ |
| Initial Cherry-Bridge seed (`8_8_16` $\times$ `8_8_10_8`) | Pre-optimization seed | $292{,}767$ | $+616$ |
| Wave-1 exact joint Cherry-Bridge SA (`8_8_16` $\times$ `8_8_10_8`, `6 × 6` active) | Exact joint Cherry-Bridge SA | $293{,}337$ | $+46$ |
| Wave-1 exact joint Cherry-Bridge SA (`8_8_16` $\times$ `12_12_10`, `6 × 5` active) | Exact joint Cherry-Bridge SA | $293{,}372$ | $+11$ |
| Wave-2 exact joint Cherry-Bridge polish (`8_8_16` $\times$ `12_12_10`) | Exact joint Cherry-Bridge SA | $293{,}381$ | $+2$ |
| **This witness (`mrcoven94-27`)** | **$32 \times 34$ single-hole Cherry-Bridge grid (`8_8_16` $\times$ `12_12_10`, `6 × 5` active, `99.503%` of ceiling)** | **$293{,}383$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 1{,}087$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), and **$1{,}087$ (`mrcoven94-27`)**). The unrestricted maximum $\gamma(1{,}087)$ remains open (this submission claims no upper bound on $\gamma(1{,}087)$; the universal bound $\gamma(1{,}087) \le \lfloor\binom{1{,}087}{2}/2 - 1{,}087/4\rfloor = \lfloor 294{,}848.75\rfloor = 294{,}848$ means this witness reaches **$293{,}383 / 294{,}848 = 99.5031\%$** of the universal ceiling — leaving a gap of only $1{,}465$ crossings, or $0.4969\%$ — and **$99.3198\%$ of $n^2/4 = 295{,}392.25$**, and **$99.4113\%$ of $\frac{1}{2}\binom{n}{2} = 295{,}120.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure and Exact Cherry-Bridge Factorization

The 1,087-leaf pair decomposes cleanly as an **even $\times$ even single-hole $32 \times 34$ incomplete grid** ($32 \times 34 - 1 = 1{,}087$) with its unique vacant cell at `(row 31, col 33)`:

- **Rows `0..30` (31 full rows):** each row $r$ holds all 34 leaves $34r, 34r + 1, \dots, 34r + 33$ (`1111111111111111111111111111111111`).
- **Row `31` (hole row):** holds 33 leaves `1054..1086`, with column `33` vacant (`1111111111111111111111111111111110`).
- **Columns `0..32` (33 full columns):** each column $c$ holds 32 leaves $\{34r + c : 0 \le r \le 31\}$.
- **Column `33` (hole column):** holds 31 leaves $\{34r + 33 : 0 \le r \le 30\}$.

Three structural and algorithmic breakthroughs enabled certifying **$293{,}383$ (`99.5031%`)** over **$18.44$ quintillion** top-sign pairs in **$2.97\text{ s}$ wall time (`30.88 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact Cherry-Bridge Factorization (`36,408.9×` Exact State Reduction — Turning $2^{64}$ into $2.97\text{ s}$ Pure Python):**
   In an even $\times$ even grid ($R = 2m_L = 32$, $C = 2m_R = 34$) whose top trees are all-cherry ($m_L = 16$ left cherries, $m_R = 17$ right cherries), every full graft tree $g$ achieves its maximum crossing density when its root splits every top-tree cherry $(2c, 2c+1)$ one-on-left and one-on-right. For any such cherry-balanced graft tree:
   - Every **internal split below $\operatorname{root}(g)$** has at most one leaf from each cherry, so $H[\text{sub-root}(g), \text{cherry}] = 0$ identically;
   - Every **non-cherry top split** $v$ separates $a$ full cherries from $b$ full cherries, so both sides of $\operatorname{root}(g)$ contain exactly $a$ leaves on $v$'s left and $b$ leaves on $v$'s right, giving $H[\operatorname{root}(g), v] = ab - ab = 0$ identically!
   - Consequently, across all $1{,}053$ graft columns of $B$ (`31 × 1,053`), **all $33$ full column roots interact ONLY with the $16$ cherries ($|Q_1| = 33$), all $1{,}019$ sub-root splits interact ONLY with the $15$ non-cherries ($|Q_2| = 1{,}019$), and ONLY ONE SINGLE BRIDGE ROW ($|Q_{\mathrm{br}}| = 1$, the root of hole column `33`) couples them!**
   - Symmetrically, across all $1{,}055$ graft rows of $C$ (`1,055 × 33`), **$|Q_1| = 31$, $|Q_2| = 1{,}023$, and $|Q_{\mathrm{br}}| = 1$ (the root of hole row `31`)!**
   - Partitioning $v = (v_1, v_2) \in \{\pm 1\}^{|K_1|} \times \{\pm 1\}^{|K_2|}$ reduces exact exhaustive evaluation with **zero approximation and zero symmetry shortcuts** from $2^{31} + 2^{33} = 10{,}737{,}418{,}240$ states down to $(2^{16} + 2^{15}) + (2^{17} + 2^{16}) = 98{,}304 + 196{,}608 = \mathbf{294{,}912}$ **states** (**$21{,}845.3\times$ on $B$, $43{,}690.7\times$ on $C$, $36{,}408.9\times$ combined**) plus only $32 \times 32 = 1{,}024$ bridge-bucket pairs on $B$ and $34 \times 16 = 544$ bridge-bucket pairs on $C$!
2. **All-Cherry Top-Tree Selection (`8_8_16` $\times$ `12_12_10`, Highest Combined Ceiling):**
   A systematic sweep of 6 candidate 16-leaf contracted left top trees (32 row blocks) and 8 candidate 17-leaf contracted right top trees (34 column blocks) identified our `#1` pair:
   - **Left top tree (`8_8_16` on 32 row blocks, all 16 cherries):** `((((0,1),(2,3)),((4,5),(6,7))),((((8,9),(10,11)),((12,13),(14,15))),((((16,17),(18,19)),((20,21),(22,23))),(((24,25),(26,27)),((28,29),(30,31))))))` — depth-6 hole leaf `row 31` with strong corner tilt (`+5.64`/col vs `16_16`'s flat `+0.08`) and ancestor sibling weights `(1, 2, 4, 8, 8, 8)` ($\sum w_i^2 = 213$, `6` active rows).
   - **Right top tree (`12_12_10` on 34 column blocks, all 17 cherries):** `((((0,1),(2,3)),(((4,5),(6,7)),((8,9),(10,11)))),((((12,13),(14,15)),(((16,17),(18,19)),((20,21),(22,23)))),(((24,25),(26,27)),(((28,29),(30,31)),(32,33)))))` — depth-5 hole leaf `col 33` with ancestor sibling weights `(1, 4, 4, 12, 12)` ($\sum w_j^2 = 321$, `5` active columns).
   - Rank-1 active top-top block $A_{\mathrm{act}}$ (`6 × 5`, with `993` of `1,023` entries of $A$ explicitly asserted zero):
     $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 8 \\ 8 \\ 8 \end{pmatrix}\begin{pmatrix} 1 & 4 & 4 & 12 & 12 \end{pmatrix}, \qquad \|A\|_F^2 = 213 \times 321 = 68{,}373,$$
     with within-row pairs $17{,}919$, within-column pairs $16{,}833$, off-grid pairs $P_{\mathrm{off}} = 555{,}489$, $\mathbb{E}[\mathrm{off}] = 277{,}659.00$, $\min\mathrm{off} = 277{,}233$, and $\max |x^\mathsf{T} A y| = 31 \times 33 = 1{,}023$.
   - Joint Cherry-Matrix + Subtree exact SA with exact per-ordering lookup early rejection ran `> 14.89M` exact $2^{64}$-pair steps across 3 waves (`8_8_16` $\times$ `12_12_10` beat `8_8_16` $\times$ `8_8_10_8`'s `293,337` by $+46$ crossings), climbing from initial seed `292,597` to **`293,383` (`99.5031%`)**.
3. **Extreme Tightness:**
   Across all $18{,}446{,}744{,}073{,}709{,}551{,}616$ ($2^{64}$) top-sign pairs, only **$3{,}427{,}200$ pairs ($1.8579 \times 10^{-11}\%$; $1{,}713{,}600$ modulo global sign reversal — one in $5{,}382{,}453{,}336{,}166$)** attain the minimum crossing count $293{,}383$.

Both full 1,087-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`, `6,497 B` each) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact Cherry-Bridge optimizer running joint Cherry-Matrix sign-flip and contracted subtree SA; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{1{,}087}{2} = 590{,}241$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Defining the $1{,}086 \times 1{,}086$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{1{,}086},\; t \in \{\pm 1\}^{1{,}086}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $590{,}241$ unordered leaf pairs at their unique LCAs in $L$ and $R$ (explicitly asserting uniqueness in both trees via a compact flat $n \times n$ integer table freed before Method 2), and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $1{,}086 \times 1{,}086 = 1{,}179{,}396$ entries agree identically.

### 2. Verified Block-Zero, Active-Projection, and Exact Cherry-Bridge Decomposition

`run.py` contracts $L$ into 32 row clades and $R$ into 34 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($31$ splits), $\mathrm{graft}_L$ ($1{,}055$ splits), $\mathrm{top}_R$ ($33$ splits), and $\mathrm{graft}_R$ ($1{,}053$ splits). It then:

1. **Explicitly asserts all $1{,}055 \times 1{,}053 = 1{,}110{,}915$ graft–graft zeros** $H_{p,q} = 0$, proving $\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1$.
2. **Explicitly asserts all $993$ outside-support zeros** of the $31 \times 33$ block $A$ outside its $6 \times 5$ active support $\mathrm{active}_L \times \mathrm{active}_R$.
3. **Structurally partitions $\mathrm{top}_L$ into $(K_{1,L}, K_{2,L})$ ($16$ cherries, $15$ non-cherries) and $\mathrm{top}_R$ into $(K_{1,R}, K_{2,R})$ ($17$ cherries, $16$ non-cherries), explicitly asserts all $16{,}799$ cross-block zeros in $B$ (`K2_L × Q1_B` and `K1_L × Q2_B`) and all $17{,}887$ cross-block zeros in $C$ (`K2_R × Q1_C` and `K1_R × Q2_C`)**, leaving only $|Q_{\mathrm{br}}(B)| = 1$ and $|Q_{\mathrm{br}}(C)| = 1$ bridge row on each side.
4. For each side $M \in \{B, C^\mathsf{T}\}$, because every $v = (v_1, v_2) \in \{\pm 1\}^{|K_1|} \times \{\pm 1\}^{|K_2|}$ satisfies the exact identity
   $$\|M^\mathsf{T} v\|_1 = \|M_{Q_1, K_1}^\mathsf{T} v_1\|_1 + \|M_{Q_2, K_2}^\mathsf{T} v_2\|_1 + \sum_{q \in Q_{\mathrm{br}}} \bigl|b_1(v_1)_q + b_2(v_2)_q\bigr|,$$
   `run.py` exhaustively evaluates ALL $2^{|K_1|}$ vectors $v_1$ and ALL $2^{|K_2|}$ vectors $v_2$ via exact reflected Gray code (with explicit state-count bijection, end-state Gray mask, and from-scratch recomputation checks), buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^z$ by $(\mathrm{proj}, b_{\mathrm{br}})$, combines all bridge-bucket pairs ($1{,}024$ on $B$, $544$ on $C$), and combines all $64 \times 32 = 2{,}048$ projected $(x_{\mathrm{act}}, y_{\mathrm{act}})$ pairs, proving:

- **Maximum signed agreement:** $G = 3{,}475$ across all $2^{2{,}172}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (590{,}241 - 3{,}475) / 2 = \mathbf{293{,}383}$;
- **Tightness:** exactly $3{,}427{,}200$ of the $18{,}446{,}744{,}073{,}709{,}551{,}616$ ($2^{64}$) top-sign pairs ($1.8579 \times 10^{-11}\%$; $1{,}713{,}600$ modulo global sign reversal) attain $G = 3{,}475$, corresponding to exactly **$32{,}866{,}446{,}621{,}140{,}962{,}175{,}224{,}660{,}218{,}560{,}678{,}896{,}433{,}941{,}437{,}281{,}015{,}419{,}271{,}575{,}514{,}915{,}958{,}955{,}809{,}446{,}159{,}363{,}103{,}983{,}950{,}415{,}026{,}467{,}386{,}233{,}741{,}693{,}933{,}136{,}775{,}798{,}923{,}721{,}866{,}866{,}906{,}568{,}418{,}163{,}400{,}547{,}355{,}449{,}811{,}274{,}957{,}033{,}483{,}192{,}635{,}474{,}928{,}367{,}808{,}861{,}219{,}848{,}192$** (`209` digits, $\approx 3.2866 \times 10^{208}$) attaining complete ordered layout pairs out of $2^{2{,}172}$.

### 3. Three Self-Tests, Constructive Attainment Check, and Independent Non-Gray C++20 Audit

Before computing the $n = 1{,}087$ result, `run.py` executes three mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** Directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies exact agreement with $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017) via both $H$-matrix enumeration and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula.
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control (`|Q_br| = 1` on both $B$ and $C$):** Directly cross-checks `_bridge_bucket_l1` bit-for-bit (`max_v`, `cnt_v`, `mult_v`) against direct non-bridge exhaustive $2^k$ enumeration and direct $O(n^2)$ inversion recounting.

After proving $\operatorname{crt}(T) \ge 293{,}383$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 3{,}475$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity for every clade of $L$ and $R$, and directly recounts all $\binom{1{,}087}{2} = 590{,}241$ pairs to assert `inversions(pi_L, pi_R) == 293383`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..1086}`, rebuilt $H$ independently by both direct pair enumeration ($590{,}241$ pairs) and 1,152-bit bitset determinants ($1{,}179{,}396$ entries), confirmed all $1{,}110{,}915$ graft–graft zeros, all $993$ outside-support zeros of $A$, and all $16{,}799 + 17{,}887$ cross-block zeros ($|Q_{\mathrm{br}}| = (1, 1)$), independently evaluated **ALL $2^{16} + 2^{15} = 98{,}304$ (`B`) and ALL $2^{17} + 2^{16} = 196{,}608$ (`C`) half-vectors via direct from-scratch dot products (ZERO Gray code)** with arbitrary-precision `BigUInt` layout counting, cross-checked the optimal pair plus 200 random unprojected full top-sign pairs directly against the full $1{,}086 \times 1{,}086$ matrix $H$, and confirmed clade contiguity and direct $O(n^2)$ inversion recounting — matching every single field bit-for-bit (`maxG = 3475`, `exact_crt = 293383`, `top_ties = 3427200`, the exact 209-digit `total_min_layouts`, and `direct_inv = 293383`) in `1.08 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `3.116 s` / `3.662 s` across two consecutive standalone runs (inner `getrusage`: **2.972 s** wall, **2.954 s** user CPU, **0.013 s** sys CPU)
- **Peak RSS:** `31,616 KiB` (**30.88 MiB**)
- **Stdout:** `23,879 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["293383", "293383"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
