# Certified 439-Leaf Tanglegram with Exact Crossing Number 47,402 ($\gamma(439) \ge 47{,}402$, $98.837\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 439 = 20 \times 22 - 1$ (leaves labelled $0, 1, \dots, 438$ with the identity matching $i \leftrightarrow i$) — breaking past **$n > 400$**, **$98.83\%$** of the universal ceiling, **$98.38\%$ of $n^2 / 4$**, and **over $1.099$ trillion ($2^{40} = 1{,}099{,}511{,}627{,}776$)** certified top-sign pairs across **all** $2^{438} \times 2^{438} = 2^{876}$ ordered layout pairs — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 47{,}402.$$

Accordingly, `claim.json` records the point interval `["47402", "47402"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(439) \ge 47{,}402$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 439$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+45{,}036$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+44{,}608$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+43{,}323$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+41{,}969$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+40{,}723$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+39{,}515$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+35{,}346$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+33{,}525$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+29{,}505$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+15{,}807$ |
| Optimal-mean untilted `4_4_4_44` $\times$ `8_4_4_24` seed | Pre-joint-optimization seed | $47{,}280$ | $+122$ |
| Optimal-mean untilted `8_4_44` $\times$ `8_4_4_24` seed | Pre-joint-optimization seed | $47{,}301$ | $+101$ |
| Optimal-mean untilted `8_4_44` $\times$ `8_8_24` seed | Pre-joint-optimization seed | $47{,}317$ | $+85$ |
| Wave-3 `4_4_4_44` $\times$ `8_4_4_24` template (`6 × 6` active) | Active-factorized SA | $47{,}388$ | $+14$ |
| Wave-3 `8_4_44` $\times$ `8_4_4_24` template (`5 × 6` active) | Active-factorized SA | $47{,}401$ | $+1$ |
| **This witness (`mrcoven94-24`)** | **$20 \times 22$ single-hole incomplete grid (`8_4_44` $\times$ `8_8_24`, `5 × 5` active, `98.837%` of ceiling)** | **$47{,}402$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 439$ leaves (extending our prime-order certified record chain past $n = 400$ across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), and **$439$ (`mrcoven94-24`)**). The unrestricted maximum $\gamma(439)$ remains open (this submission claims no upper bound on $\gamma(439)$; the universal bound $\gamma(439) \le \lfloor\binom{439}{2}/2 - 439/4\rfloor = \lfloor 47{,}960.75\rfloor = 47{,}960$ means this witness reaches **$47{,}402 / 47{,}960 = 98.8365\%$** of the universal ceiling, and **$98.385\%$ of $n^2/4 = 48{,}180.25$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 439-leaf pair decomposes cleanly as a **single-hole $20 \times 22$ incomplete grid** ($20 \times 22 - 1 = 439$) with its unique vacant cell at `(row 19, col 21)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 21)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  22.. 43)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  44.. 65)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  66.. 87)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  88..109)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 110..131)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 132..153)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 154..175)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 176..197)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 198..219)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 220..241)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 242..263)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 264..285)
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 286..307)
Row 14: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 308..329)
Row 15: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 330..351)
Row 16: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 352..373)
Row 17: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 374..395)
Row 18: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 396..417)
Row 19: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 418..438; col 21 vacant)
```

Three structural and algorithmic breakthroughs enabled certifying **$47{,}402$ (`98.837%`)** over **$1.099$ trillion** top-sign pairs in **$12.4\text{ s}$** pure-Python Docker:

1. **All-Cherry Dual-Criterion Top-Tree Selection (`8_4_44` $\times$ `8_8_24`, All 21 Cherries):**
   An unbiased sweep of 7 candidate 22-leaf right top trees paired with our proven 20-leaf left top tree revealed:
   - **Left top tree (`8_4_44` on 20 row blocks, 10 cherries):** `((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),(((12,13),(14,15)),((16,17),(18,19)))))` — pairs complete $T_3$ (`8`) with chained `(4,(4,4))`, giving `10` cherries (every leaf in a cherry), depth-5 hole leaf `row 19` with ancestor sibling weights `(1, 2, 4, 4, 8)` ($\sum w_i^2 = 101$), and column-graft mean `82.91`.
   - **Right top tree (`8_8_24` on 22 column blocks, 11 cherries):** `((((0,1),(2,3)),((4,5),(6,7))),((((8,9),(10,11)),((12,13),(14,15))),((16,17),((18,19),(20,21)))))` — pairs two complete $T_3$ subtrees (`8` and `8`) with `(2,4)`, giving all `11` cherries, depth-5 hole leaf `col 21` with ancestor sibling weights `(1, 2, 2, 8, 8)` ($\sum w_j^2 = 137$), and the highest unconditional 22-leaf row-graft mean across all 7 tested topologies (**`101.411`**, ahead of `8_6_44` at `100.917`, `8_4_4_24` at `100.873`, `8_6_8m2` at `100.526`, `7_7_8` at `100.323`, `6_6_5_5` at `99.443`, and `6_8_44` at `99.083`).
   - Across joint SA optimization, `8_4_44` $\times$ `8_8_24` (`5 × 5` active) reached **`47,402`**, edging out `8_4_44` $\times$ `8_4_4_24` (`5 × 6` active, `47,401`) and `4_4_4_44` $\times$ `8_4_4_24` (`6 × 6` active, `47,388`).
2. **Rank-1 `5 × 5` Active Support and Cherry-First Reflected Gray-Code Certification (`52×–63×` Exact Speedup with Exact $\pm 2$ Unit-Step Fast Path):**
   Because the unique hole `(row 19, col 21)` perturbs only the $5$ ancestors of `row 19` in $\mathrm{top}_L$ and the $5$ ancestors of `col 21` in $\mathrm{top}_R$, the $19 \times 21$ top-top matrix $A$ vanishes identically on $374$ of its $399$ entries and reduces on its **$5 \times 5$ active support** to the exact rank-1 outer product
   $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 4 \\ 8 \end{pmatrix}\begin{pmatrix} 1 & 2 & 2 & 8 & 8 \end{pmatrix}, \qquad \|A\|_F^2 = 101 \times 137 = 13{,}837,$$
   with $P_{\mathrm{off}} = 87{,}381$, $\mathbb{E}[\mathrm{off}] = 43{,}651.19$, $\min\mathrm{off} = 43{,}491$, and $\max |x^\mathsf{T} A y| = 19 \times 21 = 399$.
   Crucially, to exhaustively evaluate **all** $2^{19} = 524{,}288$ left top-sign vectors $x$ and **all** $2^{21} = 2{,}097{,}152$ right top-sign vectors $y$ in pure Python stdlib without approximation or symmetry shortcuts, `run.py` sorts Gray-code bit positions by ascending nonzero count of $B$ and $C$ (putting all `10` left cherries and all `11` right cherries at the least-significant Gray-code bits) and separates dominant unit-entry $|\Delta| = 2$ updates from general deltas:
   - On $B$ (`19 × 417`, `1,125` total nonzeros), the `10` cherry splits touch only `21–22` entries each, dropping the exact weighted average updates per step across all $524{,}288$ vectors to **$21.52$** (**$52.3\times$ fewer operations** than full dot products).
   - On $C$ (`419 × 21`, `1,226` total nonzeros), the `11` cherry splits touch only `19–20` entries each, dropping the exact weighted average updates per step across all $2{,}097{,}152$ vectors to **$19.51$** (**$62.8\times$ fewer operations** than full dot products).
   - Result: certifying all **$1{,}099{,}511{,}627{,}776$ ($> 1.099$ trillion)** top-sign pairs runs in **$10.65\text{ s}$** inner wall time (**$7.17\text{ s}$** user CPU) in pure Python 3.12 stdlib!
3. **Extreme Tightness:**
   Across all $1{,}099{,}511{,}627{,}776$ top-sign pairs, only **$9{,}480$ pairs (`0.000000862%`; $4{,}740$ modulo global sign reversal — one in $115{,}982{,}239$)** attain the minimum crossing count $47{,}402$.

Both full 439-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery combined optimal-mean automorphism-packed initial seeds with an offline C++20 2-stage exact lower-bound-pruned SA engine (`95.9%` zero-approximation pruning over all $1{,}048{,}576$ right and $262{,}144$ left root-fixed orderings); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{439}{2} = 96{,}141$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $438 \times 438$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{438},\; t \in \{\pm 1\}^{438}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $96{,}141$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $191{,}844$ entries agree identically.

### 2. Verified Block-Zero and Exact Active-Projection Decomposition

`run.py` contracts $L$ into 20 row clades and $R$ into 22 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($19$ splits), $\mathrm{graft}_L$ ($419$ splits), $\mathrm{top}_R$ ($21$ splits), and $\mathrm{graft}_R$ ($417$ splits). It then **explicitly asserts that every single one of the $419 \times 417 = 174{,}723$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q),$$

so for every $(x, y) \in \{\pm 1\}^{19} \times \{\pm 1\}^{21}$,

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

Next, `run.py` identifies the exact non-zero row support $\mathrm{active}_L \subseteq \mathrm{top}_L$ ($|\mathrm{active}_L| = 5$) and non-zero column support $\mathrm{active}_R \subseteq \mathrm{top}_R$ ($|\mathrm{active}_R| = 5$) of the $19 \times 21$ block $A$, and **explicitly asserts that all $374$ entries of $A$ outside $\mathrm{active}_L \times \mathrm{active}_R$ equal zero**. Writing $x = (x_{\mathrm{act}}, x_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{14}$ and $y = (y_{\mathrm{act}}, y_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{16}$, the bilinear term $x^\mathsf{T} A y = x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}}$ is independent of $(x_{\mathrm{zero}}, y_{\mathrm{zero}})$. Hence maximizing over all $2^{19} \times 2^{21} = 1{,}099{,}511{,}627{,}776$ top-sign pairs $(x, y)$ factors **without any approximation or symmetry shortcut** as

$$G = \max_{x_{\mathrm{act}} \in \{\pm 1\}^5,\; y_{\mathrm{act}} \in \{\pm 1\}^5} \Bigl( x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}} + \max_{x_{\mathrm{zero}} \in \{\pm 1\}^{14}} \|x^\mathsf{T} B\|_1 + \max_{y_{\mathrm{zero}} \in \{\pm 1\}^{16}} \|C y\|_1 \Bigr).$$

`run.py` exhaustively evaluates $\|x^\mathsf{T} B\|_1$ over **all** $524{,}288$ left top-sign vectors $x$ and $\|C y\|_1$ over **all** $2{,}097{,}152$ right top-sign vectors $y$ via exact sparsity-ordered reflected Gray code (asserting exact state-count bijection, exact end-state Gray mask, and exact from-scratch vector recomputation at termination), buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^{z}$ by $(x_{\mathrm{act}}, y_{\mathrm{act}})$, and combines all $32 \times 32 = 1{,}024$ projected pairs, proving:

- **Maximum signed agreement:** $G = 1{,}337$ across all $2^{876}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (96{,}141 - 1{,}337) / 2 = \mathbf{47{,}402}$;
- **Tightness:** exactly $9{,}480$ of the $1{,}099{,}511{,}627{,}776$ top-sign pairs ($0.000000862\%$; $4{,}740$ modulo global sign reversal) attain $G = 1{,}337$, corresponding to exactly **$6{,}028{,}425{,}645{,}917{,}774{,}424{,}981{,}147{,}049{,}507{,}365{,}867{,}838{,}971{,}202{,}271{,}317{,}460{,}714{,}195{,}682{,}206{,}636{,}375{,}539{,}712$** attaining complete ordered layout pairs out of $2^{876}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++20 Audit

Before computing the $n = 439$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the cherry-first Gray-code active-projection block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 47{,}402$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 1{,}337$, materializes the two 439-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{439}{2} = 96{,}141$ pairs to assert `inversions(pi_L, pi_R) == 47402`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..438}`, rebuilt $H$ by direct pair enumeration, confirmed all $174{,}723$ graft–graft zeros and all $374$ outside-support zeros of $A$, independently evaluated all $524{,}288$ $x$ vectors and all $2{,}097{,}152$ $y$ vectors via **direct from-scratch dot products (no Gray code)** with arbitrary-precision `BigUInt` layout counting, directly cross-checked $32 \times 2{,}097{,}152 = 67{,}108{,}864$ unprojected `(x, y)` pairs (`bf_slice_maxG = 1,337`), verified clade contiguity, and directly recounted `inversions == 47402`, matching every output field bit-for-bit (`maxG = 1337`, `exact_crt = 47402`, `top_ties = 9480`, and the exact 79-digit `total_min_layouts`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `12.43 s` / `12.68 s` across two consecutive standalone runs (inner `getrusage`: **10.653 s** wall, **7.174 s** user CPU, **0.089 s** sys CPU)
- **Peak RSS:** `51,668 KiB` (**50.46 MiB**)
- **Stdout:** `9,449 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["47402", "47402"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
