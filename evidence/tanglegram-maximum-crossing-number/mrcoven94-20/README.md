# Certified 223-Leaf Tanglegram with Exact Crossing Number 12,056 ($\gamma(223) \ge 12{,}056$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 223 = 14 \times 16 - 1$ — breaking past $n = 200$ and $\operatorname{crt}(T) = 12{,}000$ simultaneously (leaves labelled $0, 1, \dots, 222$ with the identity matching $i \leftrightarrow i$) — whose exact tanglegram crossing number over **all** $2^{222} \times 2^{222} = 2^{444}$ ordered layout pairs is

$$\operatorname{crt}(T) = 12{,}056.$$

Accordingly, `claim.json` records the point interval `["12056", "12056"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(223) \ge 12{,}056$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 223$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+9{,}690$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+9{,}262$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+7{,}977$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+6{,}623$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+5{,}377$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+4{,}169$ |
| Individual-graft warmed-up `4424` $\times$ $T_4$ seed | Pre-joint-optimization seed | $11{,}986$ | $+70$ |
| Polished $14 \times 16$ single-hole template (`4433` $\times$ $T_4$) | Active-factorized SA polish | $12{,}047$ | $+9$ |
| **This witness (`mrcoven94-20`)** | **$14 \times 16$ single-hole incomplete grid (`4424` $\times$ $T_4$, `97.86%` of universal ceiling)** | **$12{,}056$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 223$ leaves (extending our prime-order certified record chain past $n = 200$ across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), and **$223$ (`mrcoven94-20`)**). The unrestricted maximum $\gamma(223)$ remains open (this submission claims no upper bound on $\gamma(223)$; the universal bound $\gamma(223) \le \binom{223}{2}/2 - 223/4$ gives $\gamma(223) \le 12{,}320$, so this witness reaches **$97.86\%$** of the universal ceiling). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 223-leaf pair decomposes cleanly as a **single-hole $14 \times 16$ incomplete grid** ($14 \times 16 - 1 = 223$) with its unique vacant cell at `(row 13, col 15)`:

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
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 208..222; col 15 vacant)
```

Three structural choices drive the leap to **$97.86\%$** of the universal upper bound:

1. **Pure power-of-two `4424` $\times$ $T_4$ top trees:**
   - **Left top tree** (on the 14 row blocks): `(((0,1),(2,3)),(((4,5),(6,7)),((8,9),((10,11),(12,13)))))` — a pure power-of-two $4 + (4 + (2 + 4))$ split placing the unique 15-leaf row (`row 13`, leaves `208..222`) at maximum depth 5 inside `(12, 13)`.
   - **Right top tree** (on the 16 column blocks): `((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))))` — the **complete height-4 binary tree $T_4$** (all 16 columns at depth 4, with the unique 13-leaf column `col 15` holding leaves `{15, 31, 47, 63, 79, 95, 111, 127, 143, 159, 175, 191, 207}`).
2. **Globally optimal single-hole Frobenius balance (`||H_top||_F^2` minimization) and `5 × 4` active top support:**
   - Placing the single hole at `(row 13, col 15)` achieves the minimum $\|H_{\mathrm{top}}\|_F^2 = 3{,}485$ among power-of-two $14 \times 16$ templates (beating `4433` $\times T_4$ at $3{,}655$ and `2444` $\times T_4$ at $4{,}845$), keeping $\max_{x,y} |x^\mathsf{T} A y| = 195$ out of $P_{\mathrm{off}} = 21{,}645$ off-block pairs ($\mathrm{mean\_off} = 10{,}801.50$ vs theoretical ceiling $10{,}822.5$).
   - Crucially, because a single hole only perturbs the $5$ ancestors of `row 13` in $\mathrm{top}_L$ and the $4$ ancestors of `col 15` in $\mathrm{top}_R$, the $13 \times 15$ top-top matrix $A$ is supported on a tiny **$5 \times 4$ submatrix** (all other $175$ entries of $A$ vanish identically), collapsing exact certification over all $2^{13} \times 2^{15} = 268{,}435{,}456$ top-sign pairs to `1.21 s` in pure Python stdlib.
3. **Extreme tightness:** Across all $268{,}435{,}456$ top-sign pairs, only **$354$ pairs (`0.000132%`; $177$ modulo global sign reversal — one in $758{,}292$)** attain the minimum crossing count $12{,}056$.

Both full 223-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact active-support histogram-factorized simulated annealing optimizer (`~2,900` exact 268.4M-pair steps/sec) paired with exact 14-leaf global subset-DP column sweeps; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{223}{2} = 24{,}753$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $222 \times 222$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{222},\; t \in \{\pm 1\}^{222}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $24{,}753$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $49{,}284$ entries agree identically.

### 2. Verified Block-Zero and Exact Active-Projection Decomposition

`run.py` contracts $L$ into 14 row clades and $R$ into 16 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($13$ splits), $\mathrm{graft}_L$ ($209$ splits), $\mathrm{top}_R$ ($15$ splits), and $\mathrm{graft}_R$ ($207$ splits). It then **explicitly asserts that every single one of the $209 \times 207 = 43{,}263$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q),$$

so for every $(x, y) \in \{\pm 1\}^{13} \times \{\pm 1\}^{15}$,

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

Next, `run.py` identifies the exact non-zero row support $\mathrm{active}_L \subseteq \mathrm{top}_L$ ($|\mathrm{active}_L| = 5$) and non-zero column support $\mathrm{active}_R \subseteq \mathrm{top}_R$ ($|\mathrm{active}_R| = 4$) of the $13 \times 15$ block $A$, and **explicitly asserts that all $175$ entries of $A$ outside $\mathrm{active}_L \times \mathrm{active}_R$ equal zero**. Writing $x = (x_{\mathrm{act}}, x_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^8$ and $y = (y_{\mathrm{act}}, y_{\mathrm{zero}}) \in \{\pm 1\}^4 \times \{\pm 1\}^{11}$, the bilinear term $x^\mathsf{T} A y = x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}}$ is independent of $(x_{\mathrm{zero}}, y_{\mathrm{zero}})$. Hence maximizing over all $2^{13} \times 2^{15} = 268{,}435{,}456$ top-sign pairs $(x, y)$ factors **without any approximation or symmetry shortcut** as

$$G = \max_{x_{\mathrm{act}} \in \{\pm 1\}^5,\; y_{\mathrm{act}} \in \{\pm 1\}^4} \Bigl( x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}} + \max_{x_{\mathrm{zero}} \in \{\pm 1\}^8} \|x^\mathsf{T} B\|_1 + \max_{y_{\mathrm{zero}} \in \{\pm 1\}^{11}} \|C y\|_1 \Bigr).$$

`run.py` exhaustively evaluates $\|x^\mathsf{T} B\|_1$ over **all** $8{,}192$ left top-sign vectors $x$ and $\|C y\|_1$ over **all** $32{,}768$ right top-sign vectors $y$, buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^{z}$ by $(x_{\mathrm{act}}, y_{\mathrm{act}})$, and combines all $32 \times 16 = 512$ projected pairs, proving:

- **Maximum signed agreement:** $G = 641$ across all $2^{444}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (24{,}753 - 641) / 2 = \mathbf{12{,}056}$;
- **Tightness:** exactly $354$ of the $268{,}435{,}456$ top-sign pairs ($0.000132\%$; $177$ modulo global sign reversal) attain $G = 641$, corresponding to exactly **$980{,}046{,}032{,}048{,}448{,}714{,}885{,}131{,}182{,}140{,}293{,}120$** attaining complete ordered layout pairs out of $2^{444}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent 268.4M-Pair C++ Audit

Before computing the $n = 223$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the active-projection block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 12{,}056$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 641$, materializes the two 223-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{223}{2} = 24{,}753$ pairs to assert `inversions(pi_L, pi_R) == 12056`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..222}`, rebuilt $H$ by direct pair enumeration, confirmed all $43{,}263$ graft–graft zeros, **directly brute-forced all $268{,}435{,}456$ top-sign pairs $(x, y)$ with NO active-projection shortcut** (using verified bijective Gray-code traversal with per-row direct dot-product assertion + arbitrary-precision layout counting), verified clade contiguity, and directly recounted `inversions == 12056`, matching every output field bit-for-bit (`maxG = 641`, `exact_crt = 12056`, `top_ties = 354`, `total_min_layouts = 980046032048448714885131182140293120`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.47 s` / `1.43 s` across two consecutive standalone runs (inner `getrusage`: **1.212 s** wall, **1.199 s** user CPU, **0.005 s** sys CPU)
- **Peak RSS:** `20,520 KiB` (**20.04 MiB**)
- **Stdout:** `4,845 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["12056", "12056"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
