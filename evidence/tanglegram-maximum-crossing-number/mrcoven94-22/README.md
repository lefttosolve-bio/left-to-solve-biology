# Certified 271-Leaf Tanglegram with Exact Crossing Number 17,897 ($\gamma(271) \ge 17{,}897$, $98.206\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched prime leaf count $n = 271 = 16 \times 17 - 1$ (leaves labelled $0, 1, \dots, 270$ with the identity matching $i \leftrightarrow i$) — pushing past **$98.20\%$** of the universal upper bound while exhaustively certifying **over $2.147$ billion ($2^{31} = 2{,}147{,}483{,}648$)** top-sign pairs across **all** $2^{270} \times 2^{270} = 2^{540}$ ordered layout pairs — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 17{,}897.$$

Accordingly, `claim.json` records the point interval `["17897", "17897"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(271) \ge 17{,}897$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 271$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+15{,}531$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+15{,}103$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+13{,}818$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+12{,}464$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+11{,}218$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+10{,}010$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+5{,}841$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+4{,}020$ |
| Optimal-mean untilted `4_4_44` $\times$ `4_4_45_d6` seed | Pre-joint-optimization seed | $17{,}816$ | $+81$ |
| Optimal-mean untilted $T_4 \times$ `6_6_5_d5` seed | Pre-joint-optimization seed | $17{,}839$ | $+58$ |
| Polished $T_4 \times$ `4_4_45_d6` template (`4 × 6` active) | Active-factorized SA (`T_4` corner ceiling) | $17{,}883$ | $+14$ |
| Polished $T_4 \times$ `6_6_5_d5` template (`4 × 5` active) | Active-factorized SA (`T_4` corner ceiling) | $17{,}886$ | $+11$ |
| Polished `4_4_44` $\times$ `6_6_5_d5` template (`5 × 5` active, $\|A\|_F^2 = 4{,}134$) | Double-tilt active-factorized SA | $17{,}896$ | $+1$ |
| **This witness (`mrcoven94-22`)** | **$16 \times 17$ single-hole incomplete grid (`4_4_44` $\times$ `4_4_45_d6`, `5 × 6` active, `98.206%` of ceiling)** | **$17{,}897$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 271$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), and **$271$ (`mrcoven94-22`)**). The unrestricted maximum $\gamma(271)$ remains open (this submission claims no upper bound on $\gamma(271)$; the universal bound $\gamma(271) \le \lfloor\binom{271}{2}/2 - 271/4\rfloor = \lfloor 18{,}224.75\rfloor = 18{,}224$ means this witness reaches **$17{,}897 / 18{,}224 = 98.2057\%$** of the universal ceiling, and $97.48\%$ of $n^2/4 = 18{,}360.25$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 271-leaf pair decomposes cleanly as a **single-hole $16 \times 17$ incomplete grid** ($16 \times 17 - 1 = 271$) with its unique vacant cell at `(row 15, col 16)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 16)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  17.. 33)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  34.. 50)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  51.. 67)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  68.. 84)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  85..101)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 102..118)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 119..135)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 136..152)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 153..169)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 170..186)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 187..203)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 204..220)
Row 13: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 221..237)
Row 14: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 238..254)
Row 15: 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 255..270; col 16 vacant)
```

Three structural discoveries drove the breakthrough past **$98.20\%$**:

1. **The Conditional Corner-Tilt Theorem — Why `(4,(4,(4,4)))` Beats $T_4$ on $16 \times 17$:**
   At the extreme active bucket $(p_L, p_R) = (0, 0)$ where the single-hole off-block term reaches its minimum $\mathrm{off}(0, 0) = (32{,}400 - 15 \times 16)/2 = 16{,}080$, any single-hole grid obeys the conditional first-moment upper bound
   $$\operatorname{crt}(T) \le 16{,}080 + \mathbb{E}[F_{\mathrm{col}} \mid p_L = 0] + \mathbb{E}[F_{\mathrm{row}} \mid p_R = 0].$$
   Counter-intuitively, although the complete binary tree $T_4$ maximizes the *unconditional* 16-leaf graft mean ($51.406$), its non-hole left subtree $\{0..7\}$ stays completely un-pinned inside bucket $p_L = 0$, hard-capping $\mathbb{E}[g \mid p_L = 0] \le 51.406$ ($\mathbb{E}[F_{\mathrm{col}} \mid p_L = 0] \le 866.0$) and stalling both $T_4 \times$ `4_4_45_d6` ($17{,}883$) and $T_4 \times$ `6_6_5_d5` ($17{,}886$) below $17{,}890$. Replacing $T_4$ with the depth-5 chained power-of-two left top tree **`4_4_44`**,
   `(((0,1),(2,3)),(((4,5),(6,7)),(((8,9),(10,11)),((12,13),(14,15)))))`,
   fixes the linear order of all four 4-clades $\{0..3\} < \{4..7\} < \{8..11\} < \{12,13\} < 14 < 15$ at $p_L = 0$, unlocking $\max \mathbb{E}[g \mid p_L = 0] = 53.906$ ($+40$ crossings of corner-tilt headroom on $F_{\mathrm{col}}$!) and jumping $+11$ crossings past every $T_4$ template.
2. **Lowest-Frobenius Double-Tilt Pairing (`4_4_44` $\times$ `4_4_45_d6`) and Rank-1 `5 × 6` Active Support:**
   Pairing `4_4_44` on the left (hole ancestor sibling weights $1, 2, 4, 4, 4$, $\sum w_L^2 = 53$) with the depth-6 right top tree **`4_4_45_d6`**,
   `(((0,1),(2,3)),(((4,5),(6,7)),(((8,9),(10,11)),((12,13),(14,(15,16))))))`
   (hole ancestor sibling weights $1, 1, 2, 4, 4, 4$, $\sum w_R^2 = 54$, $\max \mathbb{E}[g \mid p_R = 0] = 61.312$), makes the $15 \times 16$ top-top matrix $A$ vanish identically on $210$ of its $240$ entries and collapse on its **$5 \times 6$ active support** to the exact rank-1 outer product
   $$A_{\mathrm{act}} = -\begin{pmatrix} 1 \\ 2 \\ 4 \\ 4 \\ 4 \end{pmatrix}\begin{pmatrix} 1 & 1 & 2 & 4 & 4 & 4 \end{pmatrix}, \qquad \|A\|_F^2 = 53 \times 54 = 2{,}862$$
   (a $57\%$ Frobenius reduction vs $T_4 \times$ `6_6_5_d5`'s $6{,}630$!), elevating $\mathbb{E}[\mathrm{off}]$ to **$16{,}182.00$** out of $P_{\mathrm{off}}/2 = 16{,}200$ (final witness graft means $\mathbb{E}[F_{\mathrm{row}}] = 893.862$ and $\mathbb{E}[F_{\mathrm{col}}] = 849.195$) while keeping exact pure-Python certification over all $2^{31} = 2{,}147{,}483{,}648$ top-sign pairs under 5.4 seconds!
3. **Extreme Tightness:**
   Across all $2{,}147{,}483{,}648$ top-sign pairs, only **$3{,}036$ pairs (`0.000141%`; $1{,}518$ modulo global sign reversal — one in $707{,}340$)** attain the minimum crossing count $17{,}897$.

Both full 271-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery combined optimal-mean automorphism-packed initial seeds with offline C++20 exact 1D lookup-table (`W_R`/`W_L`) active-set lower-bound-pruned simulated annealing (`88.1%` exact zero-approximation pruning + exhaustive 1-step leaf-swap sweeps); none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{271}{2} = 36{,}585$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $270 \times 270$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{270},\; t \in \{\pm 1\}^{270}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $36{,}585$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $72{,}900$ entries agree identically.

### 2. Verified Block-Zero and Exact Active-Projection Decomposition

`run.py` contracts $L$ into 16 row clades and $R$ into 17 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($15$ splits), $\mathrm{graft}_L$ ($255$ splits), $\mathrm{top}_R$ ($16$ splits), and $\mathrm{graft}_R$ ($254$ splits). It then **explicitly asserts that every single one of the $255 \times 254 = 64{,}770$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q),$$

so for every $(x, y) \in \{\pm 1\}^{15} \times \{\pm 1\}^{16}$,

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

Next, `run.py` identifies the exact non-zero row support $\mathrm{active}_L \subseteq \mathrm{top}_L$ ($|\mathrm{active}_L| = 5$) and non-zero column support $\mathrm{active}_R \subseteq \mathrm{top}_R$ ($|\mathrm{active}_R| = 6$) of the $15 \times 16$ block $A$, and **explicitly asserts that all $210$ entries of $A$ outside $\mathrm{active}_L \times \mathrm{active}_R$ equal zero**. Writing $x = (x_{\mathrm{act}}, x_{\mathrm{zero}}) \in \{\pm 1\}^5 \times \{\pm 1\}^{10}$ and $y = (y_{\mathrm{act}}, y_{\mathrm{zero}}) \in \{\pm 1\}^6 \times \{\pm 1\}^{10}$, the bilinear term $x^\mathsf{T} A y = x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}}$ is independent of $(x_{\mathrm{zero}}, y_{\mathrm{zero}})$. Hence maximizing over all $2^{15} \times 2^{16} = 2{,}147{,}483{,}648$ top-sign pairs $(x, y)$ factors **without any approximation or symmetry shortcut** as

$$G = \max_{x_{\mathrm{act}} \in \{\pm 1\}^5,\; y_{\mathrm{act}} \in \{\pm 1\}^6} \Bigl( x_{\mathrm{act}}^\mathsf{T} A_{\mathrm{act}} y_{\mathrm{act}} + \max_{x_{\mathrm{zero}} \in \{\pm 1\}^{10}} \|x^\mathsf{T} B\|_1 + \max_{y_{\mathrm{zero}} \in \{\pm 1\}^{10}} \|C y\|_1 \Bigr).$$

`run.py` exhaustively evaluates $\|x^\mathsf{T} B\|_1$ over **all** $32{,}768$ left top-sign vectors $x$ and $\|C y\|_1$ over **all** $65{,}536$ right top-sign vectors $y$, buckets exact maxima, tie counts, and complete-layout multiplicities $\sum 2^{z}$ by $(x_{\mathrm{act}}, y_{\mathrm{act}})$, and combines all $32 \times 64 = 2{,}048$ projected pairs, proving:

- **Maximum signed agreement:** $G = 791$ across all $2^{540}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (36{,}585 - 791) / 2 = \mathbf{17{,}897}$;
- **Tightness:** exactly $3{,}036$ of the $2{,}147{,}483{,}648$ top-sign pairs ($0.000141\%$; $1{,}518$ modulo global sign reversal) attain $G = 791$, corresponding to exactly **$11{,}616{,}829{,}328{,}654{,}009{,}789{,}380{,}521{,}099{,}264$** attaining complete ordered layout pairs out of $2^{540}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent 2.15-Billion-Pair C++ Audit

Before computing the $n = 271$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the active-projection block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 17{,}897$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 791$, materializes the two 271-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{271}{2} = 36{,}585$ pairs to assert `inversions(pi_L, pi_R) == 17897`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..270}`, rebuilt $H$ by direct pair enumeration, confirmed all $64{,}770$ graft–graft zeros, **directly brute-forced all $2{,}147{,}483{,}648$ top-sign pairs $(x, y)$ with NO active-projection shortcut** (using verified bijective Gray-code traversal with per-row direct dot-product assertion + arbitrary-precision layout counting), verified clade contiguity, and directly recounted `inversions == 17897`, matching every output field bit-for-bit (`maxG = 791`, `exact_crt = 17897`, `top_ties = 3036`, `total_min_layouts = 11616829328654009789380521099264`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `5.36 s` / `5.18 s` across two consecutive standalone runs (inner `getrusage`: **4.256 s** wall, **4.235 s** user CPU, **0.014 s** sys CPU)
- **Peak RSS:** `24,824 KiB` (**24.24 MiB**)
- **Stdout:** `5,857 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["17897", "17897"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
