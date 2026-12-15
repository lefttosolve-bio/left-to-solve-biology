# Certified 359-Leaf Tanglegram with Exact Crossing Number 31,595 ($\gamma(359) \ge 31{,}595$, $98.611\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 359 = 18 \times 20 - 1$ (leaves labelled $0, 1, \dots, 358$ with the identity matching $i \leftrightarrow i$) — breaking past **$n > 300$**, **$98.60\%$** of the universal ceiling, **$98.00\%$ of $n^2 / 4$**, and **over $68.7$ billion ($2^{36} = 68{,}719{,}476{,}736$)** certified top-sign pairs across **all** $2^{358} \times 2^{358} = 2^{716}$ ordered layout pairs — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 31{,}595.$$

Accordingly, `claim.json` records the point interval `["31595", "31595"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(359) \ge 31{,}595$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 359$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+29{,}229$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+28{,}801$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+27{,}516$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+26{,}162$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+24{,}916$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+23{,}708$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+19{,}539$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+17{,}718$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+13{,}698$ |
| Optimal-mean untilted `6_6_6` $\times$ `4_4_4_44` seed | Pre-joint-optimization seed | $31{,}474$ | $+121$ |
| Optimal-mean untilted `6_6_6` $\times$ `8_4_44` seed | Pre-joint-optimization seed | $31{,}506$ | $+89$ |
| Wave-1 `6_6_6` $\times$ `4_4_4_44` template (`5 × 6` active) | Active-factorized SA | $31{,}586$ | $+9$ |
| **This witness (`mrcoven94-23`)** | **$18 \times 20$ single-hole incomplete grid (`6_6_6` $\times$ `8_4_44`, `5 × 5` active, `98.611%` of ceiling)** | **$31{,}595$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 359$ leaves (extending our prime-order certified record chain past $n = 300$ across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), and **$359$ (`mrcoven94-23`)**). The unrestricted maximum $\gamma(359)$ remains open (this submission claims no upper bound on $\gamma(359)$; the universal bound $\gamma(359) \le \lfloor\binom{359}{2}/2 - 359/4\rfloor = \lfloor 32{,}040.75\rfloor = 32{,}040$ means this witness reaches **$31{,}595 / 32{,}040 = 98.6111\%$** of the universal ceiling, and **$98.059\%$ of $n^2/4 = 32{,}220.25$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 359-leaf pair decomposes cleanly as a **single-hole $18 \times 20$ incomplete grid** ($18 \times 20 - 1 = 359$) with its unique vacant cell at `(row 17, col 19)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 19)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  20.. 39)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  40.. 59)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  60.. 79)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  80.. 99)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 100..119)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 120..139)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 140..159)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 160..179)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 180..199)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 200..219)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 220..239)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 240..259)
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 260..279)
Row 14: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 280..299)
Row 15: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 300..319)
Row 16: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 320..339)
Row 17: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 340..358; col 19 vacant)
```

Three structural and algorithmic breakthroughs enabled certifying **$31{,}595$ (`98.611%`)** over **$68.7$ billion** top-sign pairs in **$2.45\text{ s}$** pure-Python Docker:

1. **Dual-Criterion Top-Tree Selection (`6_6_6` $\times$ `8_4_44`, Highest Unconditional & Corner-Balanced Ceilings):**
   An unbiased sweep of 6 candidate 18-leaf left top trees and 5 candidate 20-leaf right top trees revealed:
   - **Left top tree (`6_6_6` on 18 row blocks):** `((((0,1),2),((3,4),5)),((((6,7),8),((9,10),11)),(((12,13),14),(15,(16,17)))))` — factoring $18 = 3 \times 6$ with $6 = (3,3)$ lifts the 18-leaf column-graft mean to **$66.11$** ($+1.35$/col over `4_4_4_24`'s $64.76$) while preserving corner tilt to $68.86$ (`+2.75`/col) at depth-5 hole leaf `row 17` (ancestor sibling weights $1, 1, 3, 6, 6$).
   - **Right top tree (`8_4_44` on 20 column blocks):** `((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),(((12,13),(14,15)),((16,17),(18,19)))))` — combining $T_3$ (`8`) with chained `(4,(4,4))` lifts the 20-leaf row-graft mean to **$83.19$** ($+1.16$/row over `4_4_4_44`'s $82.02$) while retaining depth-5 hole tilt to $85.98$ (`+2.80`/row) at hole leaf `col 19` (ancestor sibling weights $1, 2, 4, 4, 8$).
   - Together, `6_6_6` $\times$ `8_4_44` achieves both an overall first-moment ceiling of $31{,}676.7$ and a bucket-$(0,0)$ corner ceiling of $31{,}653.6$, outperforming `6_6_6` $\times$ `4_4_4_44` ($31{,}586$) by $+9$ crossings.
2. **Rank-1 `5 × 5` Active Support and Cherry-First Reflected Gray-Code Certification (`45×–53×` Exact Speedup):**
   Because the unique hole `(row 17, col 19)` perturbs only the $5$ ancestors of `row 17` in $\mathrm{top}_L$ and the $5$ ancestors of `col 19` in $\mathrm{top}_R$, the $17 \times 19$ top-top matrix $A$ vanishes identically on $298$ of its $323$ entries and reduces on its **$5 \times 5$ active support** to the exact rank-1 outer product
   $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 1 \\ 3 \\ 6 \\ 6 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 4 & 8 \end{pmatrix}, \qquad \|A\|_F^2 = 83 \times 101 = 8{,}383,$$
   with $P_{\mathrm{off}} = 57{,}817$, $\mathbb{E}[\mathrm{off}] = 28{,}876.62$, $\min\mathrm{off} = 28{,}747$, and $\max |x^\mathsf{T} A y| = 17 \times 19 = 323$.
   Crucially, to exhaustively evaluate **all** $2^{17} = 131{,}072$ left top-sign vectors $x$ and **all** $2^{19} = 524{,}288$ right top-sign vectors $y$ in pure Python stdlib without approximation or symmetry shortcuts, `run.py` sorts the Gray-code bit positions by ascending nonzero column/row count of $B$ and $C$ (putting the sparsest cherry splits at the least-significant Gray-code bits):
   - On $B$ (`17 × 339`, `886` total nonzeros), the 6 cherry splits touch only `19–20` entries each, dropping the exact weighted average updates per step across all $131{,}072$ vectors to **$19.77$** (**$44.8\times$ fewer operations** than full dot products).
   - On $C$ (`341 × 19`, `925` total nonzeros), the 10 cherry splits touch only `17–18` entries each, dropping the exact weighted average updates per step across all $524{,}288$ vectors to **$17.52$** (**$52.8\times$ fewer operations**).
   - Result: certifying all **$68{,}719{,}476{,}736$** top-sign pairs runs in **$2.41\text{ s}$** inner wall time in pure Python 3.12 stdlib!
3. **Extreme Tightness:**
   Across all $68{,}719{,}476{,}736$ top-sign pairs, only **$4{,}968$ pairs (`0.00000723%`; $2{,}484$ modulo global sign reversal — one in $13{,}832{,}423$)** attain the minimum crossing count $31{,}595$.

Both full 359-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery combined optimal-mean automorphism-packed initial seeds with an offline C++20 2-stage exact lower-bound-pruned SA engine (`90.0%` zero-approximation pruning over all $262{,}144$ right and $65{,}536$ left root-fixed orderings); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{359}{2} = 64{,}261$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $358 \times 358$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{358},\; t \in \{\pm 1\}^{358}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $64{,}261$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $128{,}164$ entries agree identically.

### 2. Verified Block-Zero and Exact Active-Projection Decomposition

`run.py` contracts $L$ into 18 row clades and $R$ into 20 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($17$ splits), $\mathrm{graft}_L$ ($341$ splits), $\mathrm{top}_R$ ($19$ splits), and $\mathrm{graft}_R$ ($339$ splits). It then **explicitly asserts that every single one of the $341 \times 339 = 115{,}599$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q),$$

so for every $(x, y) \in \{\pm 1\}^{17} \times \{\pm 1\}^{19}$,

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

Next, `run.py` identifies the exact non-zero row support $\mathrm{active}_L \subseteq \mathrm{top}_L$ ($|\mathrm{active}_L| = 5$) and non-zero column support $\mathrm{active}_R \subseteq \mathrm{top}_R$ ($|\mathrm{active}_R| = 5$) of the $17 \times 19$ block $A$, and **explicitly asserts that all $298$ entries of $A$ outside $\mathrm{active}_L \times \mathrm{active}_R$ equal zero**. Writing $x = (x_{\mathrm{act}}, x_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{12}$ and $y = (y_{\mathrm{act}}, y_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{14}$, the bilinear term $x^\mathsf{T} A y = x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}}$ is independent of $(x_{\mathrm{zero}}, y_{\mathrm{zero}})$. Hence maximizing over all $2^{17} \times 2^{19} = 68{,}719{,}476{,}736$ top-sign pairs $(x, y)$ factors **without any approximation or symmetry shortcut** as

$$G = \max_{x_{\mathrm{act}} \in \{\pm 1\}^5,\; y_{\mathrm{act}} \in \{\pm 1\}^5} \Bigl( x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}} + \max_{x_{\mathrm{zero}} \in \{\pm 1\}^{12}} \|x^\mathsf{T} B\|_1 + \max_{y_{\mathrm{zero}} \in \{\pm 1\}^{14}} \|C y\|_1 \Bigr).$$

`run.py` exhaustively evaluates $\|x^\mathsf{T} B\|_1$ over **all** $131{,}072$ left top-sign vectors $x$ and $\|C y\|_1$ over **all** $524{,}288$ right top-sign vectors $y$ via exact sparsity-ordered reflected Gray code (asserting exact state-count bijection, exact end-state Gray mask, and exact from-scratch vector recomputation at termination), buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^{z}$ by $(x_{\mathrm{act}}, y_{\mathrm{act}})$, and combines all $32 \times 32 = 1{,}024$ projected pairs, proving:

- **Maximum signed agreement:** $G = 1{,}071$ across all $2^{716}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (64{,}261 - 1{,}071) / 2 = \mathbf{31{,}595}$;
- **Tightness:** exactly $4{,}968$ of the $68{,}719{,}476{,}736$ top-sign pairs ($0.00000723\%$; $2{,}484$ modulo global sign reversal) attain $G = 1{,}071$, corresponding to exactly **$299{,}311{,}042{,}048{,}443{,}098{,}861{,}981{,}947{,}066{,}811{,}157{,}719{,}008{,}968{,}317{,}050{,}095{,}828{,}729{,}856$** attaining complete ordered layout pairs out of $2^{716}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++20 Audit

Before computing the $n = 359$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the cherry-first Gray-code active-projection block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 31{,}595$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 1{,}071$, materializes the two 359-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{359}{2} = 64{,}261$ pairs to assert `inversions(pi_L, pi_R) == 31595`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..358}`, rebuilt $H$ by direct pair enumeration, confirmed all $115{,}599$ graft–graft zeros and all $298$ outside-support zeros of $A$, independently evaluated all $131{,}072$ $x$ vectors and all $524{,}288$ $y$ vectors via **direct from-scratch dot products (no Gray code)** with arbitrary-precision `BigUInt` layout counting, directly cross-checked $32 \times 524{,}288 = 16{,}777{,}216$ unprojected `(x, y)` pairs (`bf_slice_maxG = 1071`), verified clade contiguity, and directly recounted `inversions == 31595`, matching every output field bit-for-bit (`maxG = 1071`, `exact_crt = 31595`, `top_ties = 4968`, and the exact 63-digit `total_min_layouts`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `2.45 s` / `2.50 s` across two consecutive standalone runs (inner `getrusage`: **2.410 s** wall, **2.394 s** user CPU, **0.037 s** sys CPU)
- **Peak RSS:** `35,952 KiB` (**35.11 MiB**)
- **Stdout:** `7,745 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["31595", "31595"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
