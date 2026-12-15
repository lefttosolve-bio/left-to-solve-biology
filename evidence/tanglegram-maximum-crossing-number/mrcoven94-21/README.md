# Certified 239-Leaf Tanglegram with Exact Crossing Number 13,877 ($\gamma(239) \ge 13{,}877$, $98.001\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 239 = 15 \times 16 - 1$ (leaves labelled $0, 1, \dots, 238$ with the identity matching $i \leftrightarrow i$) — the **first certified tanglegram in the prime-grid series to break the $98.00\%$ universal-ceiling barrier** — whose exact tanglegram crossing number over **all** $2^{238} \times 2^{238} = 2^{476}$ ordered layout pairs is

$$\operatorname{crt}(T) = 13{,}877.$$

Accordingly, `claim.json` records the point interval `["13877", "13877"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(239) \ge 13{,}877$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 239$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+11{,}511$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+11{,}083$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+9{,}798$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+8{,}444$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+7{,}198$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+5{,}990$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+1{,}821$ |
| Individual-graft warmed-up `4_4_34` $\times$ $T_4$ seed | Pre-joint-optimization seed | $13{,}778$ | $+99$ |
| Individual-graft warmed-up `(5,(5,5))` $\times$ $T_4$ seed | Pre-joint-optimization seed | $13{,}782$ | $+95$ |
| Polished power-of-two `4_4_34` $\times$ $T_4$ template | Active-factorized SA plateau | $13{,}862$ | $+15$ |
| Wave-3 `(5,(5,5))` depth-4 hole $\times$ $T_4$ (`4 × 4` active) | Active-factorized SA | $13{,}870$ | $+7$ |
| **This witness (`mrcoven94-21`)** | **$15 \times 16$ single-hole incomplete grid (`(5,(5,5))` depth-5 hole $\times$ $T_4$, `98.001%` of ceiling)** | **$13{,}877$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 239$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), and **$239$ (`mrcoven94-21`)**). The unrestricted maximum $\gamma(239)$ remains open (this submission claims no upper bound on $\gamma(239)$; the universal bound $\gamma(239) \le \lfloor\binom{239}{2}/2 - 239/4\rfloor = \lfloor 14{,}160.75\rfloor = 14{,}160$ means this witness reaches **$13{,}877 / 14{,}160 = 98.0014\%$** of the universal ceiling, and $97.18\%$ of $n^2/4 = 14{,}280.25$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 239-leaf pair decomposes cleanly as a **single-hole $15 \times 16$ incomplete grid** ($15 \times 16 - 1 = 239$) with its unique vacant cell at `(row 14, col 15)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 15)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  16.. 31)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  32.. 47)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  48.. 63)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  64.. 79)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  80.. 95)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  96..111)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 112..127)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 128..143)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 144..159)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 160..175)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 176..191)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 192..207)
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 208..223)
Row 14: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 224..238; col 15 vacant)
```

Three structural insights enabled breaking the **$98.00\%$** ceiling barrier:

1. **Sum-of-Means Ceiling Analysis and the Odd-Dimension `(5,(5,5))` $\times$ $T_4$ Breakthrough:**
   For any block-zero grid tanglegram, the exact crossing number satisfies the first-moment upper bound
   $$\operatorname{crt}(T) = \min_{x, y}\bigl(\mathrm{off}(x,y) + F_{\mathrm{row}}(y) + F_{\mathrm{col}}(x)\bigr) \le \mathbb{E}[\mathrm{off}] + \mathbb{E}[F_{\mathrm{row}}] + \mathbb{E}[F_{\mathrm{col}}].$$
   - On the even 16-leaf right top tree, the **complete height-4 binary tree $T_4$** (`((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))))`) dominates every alternative 16-leaf topology, supporting 16-leaf row grafts with mean $51.406$ (and 15-leaf row 14 up to $42.938$), for a row-graft ceiling $\mathbb{E}[F_{\mathrm{row}}] \le 762.62$ (vs $754.17$ for `4×4cat` and $736.61$ for `5_5_6`).
   - On the odd 15-leaf left top tree, however, extending the power-of-two `4_4_34` design from `#795` hit a hard wall at `13,862` (`97.90%`) because its 15-leaf column grafts cap at mean $42.785$ ($\mathbb{E}[F_{\mathrm{col}}] \le 678.18$, total sum-of-means ceiling $13{,}913.80$). Factoring $15 = 3 \times 5$ via the **balanced `(5,(5,5))` left top tree** with depth-5 hole leaf `row 14` inside a cherry,
     `(((0,1),((2,3),4)),(((5,6),((7,8),9)),((10,11),(12,(13,14)))))`,
     raises the 15-leaf column-graft mean by $+0.924$ per column to **$43.709$** (and single-graft minimum from $32$ to $39$), lifting $\mathbb{E}[F_{\mathrm{col}}]$ by $+14.18$ to $692.36$ and raising the sum-of-means ceiling by $+12.18$ to **$13{,}925.98$**! In our final witness, $\mathbb{E}[F_{\mathrm{row}}] = 759.441$ and $\mathbb{E}[F_{\mathrm{col}}] = 690.416$.
2. **Rank-1 `5 × 4` Active Top Support and Frobenius Balance:**
   Because the unique hole `(row 14, col 15)` perturbs only the $5$ ancestors of `row 14` in $\mathrm{top}_L$ (with sibling clade sizes $1, 1, 2, 5, 5$) and the $4$ ancestors of `col 15` in $\mathrm{top}_R$ (with sibling clade sizes $1, 2, 4, 8$), the $14 \times 15$ top-top matrix $A$ vanishes identically on $190$ of its $210$ entries and reduces on its **$5 \times 4$ active support** to the exact rank-1 outer product
   $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 1 \\ 2 \\ 5 \\ 5 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 8 \end{pmatrix}, \qquad \|A\|_F^2 = 56 \times 85 = 4{,}760,$$
   keeping $\max_{x,y} |x^\mathsf{T} A y| = 14 \times 15 = 210$ out of $P_{\mathrm{off}} = 24{,}990$ off-block pairs ($\mathbb{E}[\mathrm{off}] = 12{,}471.00$ vs $P_{\mathrm{off}}/2 = 12{,}495$) while collapsing exact pure-Python certification over all $2^{14} \times 2^{15} = 536{,}870{,}912$ top-sign pairs to under 4 seconds!
3. **Extreme Tightness:**
   Across all $536{,}870{,}912$ top-sign pairs, only **$1{,}008$ pairs (`0.000188%`; $504$ modulo global sign reversal — one in $532{,}610$)** attain the minimum crossing count $13{,}877$.

Both full 239-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery combined offline C++20 active-factorized SA, $\operatorname{Aut}(T_4)$ graft surgery to replace suboptimal-mean row grafts, and exact 1D lookup-table (`W_R`/`W_L`) active-set lower-bound pruning (`87.0%` exact zero-approximation candidate pruning at `~19,000` steps/sec plus exhaustive 1-step leaf-swap sweeps); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{239}{2} = 28{,}441$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $238 \times 238$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{238},\; t \in \{\pm 1\}^{238}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $28{,}441$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $56{,}644$ entries agree identically.

### 2. Verified Block-Zero and Exact Active-Projection Decomposition

`run.py` contracts $L$ into 15 row clades and $R$ into 16 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($14$ splits), $\mathrm{graft}_L$ ($224$ splits), $\mathrm{top}_R$ ($15$ splits), and $\mathrm{graft}_R$ ($223$ splits). It then **explicitly asserts that every single one of the $224 \times 223 = 49{,}952$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q),$$

so for every $(x, y) \in \{\pm 1\}^{14} \times \{\pm 1\}^{15}$,

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

Next, `run.py` identifies the exact non-zero row support $\mathrm{active}_L \subseteq \mathrm{top}_L$ ($|\mathrm{active}_L| = 5$) and non-zero column support $\mathrm{active}_R \subseteq \mathrm{top}_R$ ($|\mathrm{active}_R| = 4$) of the $14 \times 15$ block $A$, and **explicitly asserts that all $190$ entries of $A$ outside $\mathrm{active}_L \times \mathrm{active}_R$ equal zero**. Writing $x = (x_{\mathrm{act}}, x_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^9$ and $y = (y_{\mathrm{act}}, y_{\mathrm{zero}}) \in \{\pm 1\}^4 \times \{\pm 1\}^{11}$, the bilinear term $x^\mathsf{T} A y = x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}}$ is independent of $(x_{\mathrm{zero}}, y_{\mathrm{zero}})$. Hence maximizing over all $2^{14} \times 2^{15} = 536{,}870{,}912$ top-sign pairs $(x, y)$ factors **without any approximation or symmetry shortcut** as

$$G = \max_{x_{\mathrm{act}} \in \{\pm 1\}^5,\; y_{\mathrm{act}} \in \{\pm 1\}^4} \Bigl( x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}} + \max_{x_{\mathrm{zero}} \in \{\pm 1\}^9} \|x^\mathsf{T} B\|_1 + \max_{y_{\mathrm{zero}} \in \{\pm 1\}^{11}} \|C y\|_1 \Bigr).$$

`run.py` exhaustively evaluates $\|x^\mathsf{T} B\|_1$ over **all** $16{,}384$ left top-sign vectors $x$ and $\|C y\|_1$ over **all** $32{,}768$ right top-sign vectors $y$, buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^{z}$ by $(x_{\mathrm{act}}, y_{\mathrm{act}})$, and combines all $32 \times 16 = 512$ projected pairs, proving:

- **Maximum signed agreement:** $G = 687$ across all $2^{476}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (28{,}441 - 687) / 2 = \mathbf{13{,}877}$;
- **Tightness:** exactly $1{,}008$ of the $536{,}870{,}912$ top-sign pairs ($0.000188\%$; $504$ modulo global sign reversal) attain $G = 687$, corresponding to exactly **$745{,}218{,}383{,}556{,}855{,}234{,}984{,}795{,}650{,}479{,}937{,}151{,}827{,}968$** attaining complete ordered layout pairs out of $2^{476}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent 536.9M-Pair C++ Audit

Before computing the $n = 239$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the active-projection block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 13{,}877$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 687$, materializes the two 239-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{239}{2} = 28{,}441$ pairs to assert `inversions(pi_L, pi_R) == 13877`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..238}`, rebuilt $H$ by direct pair enumeration, confirmed all $49{,}952$ graft–graft zeros, **directly brute-forced all $536{,}870{,}912$ top-sign pairs $(x, y)$ with NO active-projection shortcut** (using verified bijective Gray-code traversal with per-row direct dot-product assertion + arbitrary-precision layout counting), verified clade contiguity, and directly recounted `inversions == 13877`, matching every output field bit-for-bit (`maxG = 687`, `exact_crt = 13877`, `top_ties = 1008`, `total_min_layouts = 745218383556855234984795650479937151827968`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `3.95 s` / `4.18 s` across two consecutive standalone runs under concurrent host load (inner `getrusage`: **3.916 s** wall, **1.924 s** user CPU, **0.013 s** sys CPU)
- **Peak RSS:** `22,892 KiB` (**22.36 MiB**)
- **Stdout:** `5,191 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["13877", "13877"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
