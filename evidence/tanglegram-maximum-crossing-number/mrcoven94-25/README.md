# Certified 503-Leaf Tanglegram with Exact Crossing Number 62,365 ($\gamma(503) \ge 62{,}365$, $98.992\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 503 = 21 \times 24 - 1$ (leaves labelled $0, 1, \dots, 502$ with the identity matching $i \leftrightarrow i$) — the **first certified tanglegram past $n > 500$**, reaching **$98.992\%$ ($\approx 99.0\%$)** of the universal ceiling, **$98.597\%$ of $n^2 / 4$**, and certifying **over $8.796$ trillion ($2^{43} = 8{,}796{,}093{,}022{,}208$)** top-sign pairs across **all** $2^{502} \times 2^{502} = 2^{1{,}004}$ ordered layout pairs — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 62{,}365.$$

Accordingly, `claim.json` records the point interval `["62365", "62365"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(503) \ge 62{,}365$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 503$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+59{,}999$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+59{,}571$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+58{,}286$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+56{,}932$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+55{,}686$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+54{,}478$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+50{,}309$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+48{,}488$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+44{,}468$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+30{,}770$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+14{,}963$ |
| Optimal-mean untilted `7_7_7` $\times$ `8_4_4_8` seed | Pre-joint-optimization seed | $62{,}172$ | $+193$ |
| Optimal-mean untilted `7_7_7` $\times$ `8_8_8` seed | Pre-joint-optimization seed | $62{,}210$ | $+155$ |
| Balanced-tilt `7_7_7` $\times$ `8_8_8` seed | Hole-fixed automorphism packing | $62{,}288$ | $+77$ |
| Wave-1 `7_7_7` $\times$ `8_4_4_8` template (`5 × 6` active) | Active-factorized SA | $62{,}337$ | $+28$ |
| Wave-1 `7_7_7` $\times$ `8_8_8` template (`5 × 5` active) | Active-factorized SA | $62{,}356$ | $+9$ |
| Wave-4 joint SA (`7_7_7` $\times$ `8_8_8`) | 3-stage exact-pruned joint SA | $62{,}361$ | $+4$ |
| Decoupled Round-1 L/R compression | Parallel water-filling compression | $62{,}364$ | $+1$ |
| **This witness (`mrcoven94-25`)** | **$21 \times 24$ single-hole incomplete grid (`7_7_7` $\times$ `8_8_8`, `5 × 5` active, `98.992%` of ceiling)** | **$62{,}365$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 503$ leaves (extending our prime-order certified record chain past $n = 500$ across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), and **$503$ (`mrcoven94-25`)**). The unrestricted maximum $\gamma(503)$ remains open (this submission claims no upper bound on $\gamma(503)$; the universal bound $\gamma(503) \le \lfloor\binom{503}{2}/2 - 503/4\rfloor = \lfloor 63{,}000.75\rfloor = 63{,}000$ means this witness reaches **$62{,}365 / 63{,}000 = 98.9921\%$** of the universal ceiling, and **$98.597\%$ of $n^2/4 = 63{,}252.25$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 503-leaf pair decomposes cleanly as a **single-hole $21 \times 24$ incomplete grid** ($21 \times 24 - 1 = 503$) with its unique vacant cell at `(row 20, col 23)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 23)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  24.. 47)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  48.. 71)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  72.. 95)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  96..119)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 120..143)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 144..167)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 168..191)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 192..215)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 216..239)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 240..263)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 264..287)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 288..311)
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 312..335)
Row 14: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 336..359)
Row 15: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 360..383)
Row 16: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 384..407)
Row 17: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 408..431)
Row 18: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 432..455)
Row 19: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 456..479)
Row 20: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 480..502; col 23 vacant)
```

Three structural and algorithmic breakthroughs enabled certifying **$62{,}365$ (`98.992%`)** over **$8.796$ trillion** top-sign pairs in **$41.2\text{ s}$** pure-Python Docker:

1. **Symmetric Triple-Block Top Trees (`7_7_7` $\times$ `8_8_8`, Highest First-Moment & Corner Ceilings):**
   An unbiased hill-climbed sweep of 8 candidate 21-leaf left top trees and 5 candidate 24-leaf right top trees revealed a decisive structural winner:
   - **Left top tree (`7_7_7` on 21 row blocks, 9 cherries):** `((((0,1),2),((3,4),(5,6))),((((7,8),9),((10,11),(12,13))),(((14,15),16),((17,18),(19,20)))))` — factoring $21 = 3 \times 7$ with $7 = (3, 4)$ lifts the 21-leaf column-graft mean to **`92.079`** ($+1.57$/col over the best `8_*` topology `8_5_8` at `90.506`, worth $\approx +38$ crossings across 24 columns) while keeping depth-5 hole leaf `row 20` at ancestor sibling weights `(1, 2, 3, 7, 7)` ($\sum w_i^2 = 112$, `5` active rows).
   - **Right top tree (`8_8_8` on 24 column blocks, all 12 cherries):** `((((0,1),(2,3)),((4,5),(6,7))),((((8,9),(10,11)),((12,13),(14,15))),(((16,17),(18,19)),((20,21),(22,23)))))` — factoring $24 = 3 \times 8$ into three complete binary trees $T_3$ achieves the highest 24-leaf row-graft mean (**`123.434`**, climbing to **`123.78`** in dedicated donor optimization, $+1.50$/row over `8_4_4_8` at `122.28`), retains all 12 cherries, and keeps depth-5 hole leaf `col 23` at ancestor sibling weights `(1, 2, 4, 8, 8)` ($\sum w_j^2 = 149$, `5` active columns).
   - Together, `7_7_7` $\times$ `8_8_8` topped the sweep (`overall = 62,468.1`, `corner = 62,441.2`) and beat `7_7_7` $\times$ `8_4_4_8` (`62,337`) by $+28$ crossings after decoupled water-filling variance compression (`62,361 -> 62,364 -> 62,365`).
2. **Rank-1 `5 × 5` Active Support, Cherry-First Gray Code, and Exact Algebraic Sign-Reversal Involution (`116×–123×` Exact Operation Reduction):**
   Because the unique hole `(row 20, col 23)` perturbs only the $5$ ancestors of `row 20` in $\mathrm{top}_L$ and the $5$ ancestors of `col 23` in $\mathrm{top}_R$, the $20 \times 23$ top-top matrix $A$ vanishes identically on $435$ of its $460$ entries and reduces on its **$5 \times 5$ active support** to the exact rank-1 outer product
   $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 3 \\ 7 \\ 7 \end{pmatrix}\begin{pmatrix} 1 & 2 & 4 & 8 & 8 \end{pmatrix}, \qquad \|A\|_F^2 = 112 \times 149 = 16{,}688,$$
   with $P_{\mathrm{off}} = 115{,}460$, $\mathbb{E}[\mathrm{off}] = 57{,}687.50$, $\min\mathrm{off} = 57{,}500$, and $\max |x^\mathsf{T} A y| = 20 \times 23 = 460$.
   To exhaustively certify **all** $2^{20} = 1{,}048{,}576$ left top-sign vectors $x$ and **all** $2^{23} = 8{,}388{,}608$ right top-sign vectors $y$ in pure Python stdlib with zero approximation, `run.py` combines:
   - the **exact algebraic sign-reversal involution** $v \leftrightarrow -v$ (since $M^\mathsf{T}(-v) = -(M^\mathsf{T} v)$ identically implies $\|M^\mathsf{T}(-v)\|_1 = \|M^\mathsf{T} v\|_1$, $z(-v) = z(v)$, and exact bit-complement active projection $\mathrm{proj}(-v) = \mathrm{proj}(v) \oplus (2^{k_{\mathrm{act}}} - 1)$, fixing the densest root coordinate to $+1$ partitions $\{\pm 1\}^k$ bijectively into two exact mirror halves), and
   - **cherry-first sparsity-ordered reflected Gray code** with exact $|\Delta| = 2$ unit-step fast paths over the remaining $2^{19} = 524{,}288$ left and $2^{22} = 4{,}194{,}304$ right states:
     - On $B$ (`20 × 479`, `1,362` nonzeros), the `9` cherry splits touch `23–24` entries each, reducing weighted updates per step to **`23.54`** over $2^{19}$ states (**$115.7\times$ fewer operations** than full dot products over $2^{20}$).
     - On $C$ (`482 × 23`, `1,265` nonzeros), all `12` cherry splits touch `20–21` entries each, reducing weighted updates per step to **`20.51`** over $2^{22}$ states (**$123.4\times$ fewer operations** than full dot products over $2^{23}$).
   - Result: certifying all **$8{,}796{,}093{,}022{,}208$ ($> 8.796$ trillion)** top-sign pairs runs in **$25.19\text{ s}$** user CPU (**$41.2\text{ s}$** container wall) in pure Python 3.12 stdlib!
3. **Record-Shattering Tightness (1 in 61 Billion):**
   Across all $8{,}796{,}093{,}022{,}208$ top-sign pairs, only **$144$ pairs (`0.00000000164%`; $72$ modulo global sign reversal — one in $61{,}083{,}979{,}321$)** attain the minimum crossing count $62{,}365$, concentrated at the corner bucket $(0, 0)$ while every other active bucket pair satisfies $\ge 62{,}366$.

Both full 503-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery combined optimal-mean automorphism-packed initial seeds, 3-stage exact-pruned joint SA, and parallel decoupled water-filling L/R variance compression (`> 35M` exact C++20 steps offline); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{503}{2} = 126{,}253$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $502 \times 502$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{502},\; t \in \{\pm 1\}^{502}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $126{,}253$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $252{,}004$ entries agree identically.

### 2. Verified Block-Zero and Exact Active-Projection Decomposition

`run.py` contracts $L$ into 21 row clades and $R$ into 24 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($20$ splits), $\mathrm{graft}_L$ ($482$ splits), $\mathrm{top}_R$ ($23$ splits), and $\mathrm{graft}_R$ ($479$ splits). It then **explicitly asserts that every single one of the $482 \times 479 = 230{,}878$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q),$$

so for every $(x, y) \in \{\pm 1\}^{20} \times \{\pm 1\}^{23}$,

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

Next, `run.py` identifies the exact non-zero row support $\mathrm{active}_L \subseteq \mathrm{top}_L$ ($|\mathrm{active}_L| = 5$) and non-zero column support $\mathrm{active}_R \subseteq \mathrm{top}_R$ ($|\mathrm{active}_R| = 5$) of the $20 \times 23$ block $A$, and **explicitly asserts that all $435$ entries of $A$ outside $\mathrm{active}_L \times \mathrm{active}_R$ equal zero**. Writing $x = (x_{\mathrm{act}}, x_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{15}$ and $y = (y_{\mathrm{act}}, y_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{18}$, the bilinear term $x^\mathsf{T} A y = x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}}$ is independent of $(x_{\mathrm{zero}}, y_{\mathrm{zero}})$. Hence maximizing over all $2^{20} \times 2^{23} = 8{,}796{,}093{,}022{,}208$ top-sign pairs $(x, y)$ factors **with zero approximation** as

$$G = \max_{x_{\mathrm{act}} \in \{\pm 1\}^5,\; y_{\mathrm{act}} \in \{\pm 1\}^5} \Bigl( x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}} + \max_{x_{\mathrm{zero}} \in \{\pm 1\}^{15}} \|x^\mathsf{T} B\|_1 + \max_{y_{\mathrm{zero}} \in \{\pm 1\}^{18}} \|C y\|_1 \Bigr).$$

`run.py` exhaustively evaluates $\|x^\mathsf{T} B\|_1$ over **all** $1{,}048{,}576$ left top-sign vectors $x$ and $\|C y\|_1$ over **all** $8{,}388{,}608$ right top-sign vectors $y$ via exact cherry-first reflected Gray code combined with the exact algebraic involution $v \leftrightarrow -v$ (asserting exact state-count bijection, exact end-state Gray mask, and exact from-scratch vector recomputation at termination), buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^{z}$ by $(x_{\mathrm{act}}, y_{\mathrm{act}})$, and combines all $32 \times 32 = 1{,}024$ projected pairs, proving:

- **Maximum signed agreement:** $G = 1{,}523$ across all $2^{1{,}004}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (126{,}253 - 1{,}523) / 2 = \mathbf{62{,}365}$;
- **Tightness:** exactly $144$ of the $8{,}796{,}093{,}022{,}208$ top-sign pairs ($0.00000000164\%$; $72$ modulo global sign reversal) attain $G = 1{,}523$, corresponding to exactly **$247{,}499{,}871{,}124{,}640{,}059{,}481{,}616{,}151{,}141{,}739{,}446{,}567{,}753{,}409{,}830{,}411{,}254{,}452{,}291{,}064{,}596{,}557{,}327{,}921{,}245{,}409{,}801{,}282{,}781{,}184$** attaining complete ordered layout pairs out of $2^{1{,}004}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++20 Audit

Before computing the $n = 503$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the cherry-first Gray-code involution block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 62{,}365$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 1{,}523$, materializes the two 503-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{503}{2} = 126{,}253$ pairs to assert `inversions(pi_L, pi_R) == 62365`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..502}`, rebuilt $H$ by direct pair enumeration, confirmed all $230{,}878$ graft–graft zeros and all $435$ outside-support zeros of $A$, independently evaluated **all** $1{,}048{,}576$ $x$ vectors and **all** $8{,}388{,}608$ $y$ vectors via **direct from-scratch dot products (no Gray code and no sign-reversal involution)** with arbitrary-precision `BigUInt` layout counting, directly cross-checked $32 \times 8{,}388{,}608 = 268{,}435{,}456$ unprojected `(x, y)` pairs (`bf_slice_maxG = 1,523`), verified clade contiguity, and directly recounted `inversions == 62365`, matching every output field bit-for-bit (`maxG = 1523`, `exact_crt = 62365`, `top_ties = 144`, and the exact 93-digit `total_min_layouts`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `41.56 s` / `41.22 s` across two consecutive standalone runs (inner `getrusage`: **41.412 s** wall, **25.190 s** user CPU, **0.488 s** sys CPU)
- **Peak RSS:** `58,832 KiB` (**57.45 MiB**)
- **Stdout:** `10,810 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["62365", "62365"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
