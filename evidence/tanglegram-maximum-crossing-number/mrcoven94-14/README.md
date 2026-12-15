# Certified 97-Leaf Tanglegram with Exact Crossing Number 2,199 ($\gamma(97) \ge 2{,}199$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched crown-jewel prime leaf count $n = 97$ (the largest two-digit prime; leaves labelled $0, 1, \dots, 96$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{96} \times 2^{96} = 2^{192}$ ordered layout pairs is

$$\operatorname{crt}(T) = 2{,}199.$$

Accordingly, `claim.json` records the point interval `["2199", "2199"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(97) \ge 2{,}199$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 97$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 80$ (`#665`, complete $8 \times 10$ grid) | Elementary monotonicity bound | $1{,}488$ | $+711$ |
| Monotonicity from $n = 89$ (PR `#743`, `mrcoven94-13`, $9 \times 10$ single-hole grid) | Elementary monotonicity bound | $1{,}841$ | $+358$ |
| Deletion from $n = 100$ (`#665`, $2{,}366 - \sum_{k=97}^{99} k$) | Elementary counting bound | $2{,}072$ | $+127$ |
| Balanced $5 + 5$ square $10 \times 10$ three-hole template (`TL#0`, `TR#0`) | Symmetric square baseline | $2{,}182$ | $+17$ |
| Rectangular $9 \times 11$ two-hole template (`TL#0`, `TR#1`) | Alternative rectangular grid | $2{,}182$ | $+17$ |
| **This witness (`mrcoven94-14`)** | **$10 \times 10$ three-hole incomplete grid (asymmetric top trees, exact LP $2{,}201.1372$)** | **$2{,}199$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 97$; this witness extends our prime-order record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), and **$97$ (`mrcoven94-14`)**. The unrestricted maximum $\gamma(97)$ remains open (this submission claims no upper bound on $\gamma(97)$; the universal bound $\gamma(97) \le \binom{97}{2}/2 - 97/4$ gives $\gamma(97) \le 2{,}303$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 97-leaf pair decomposes cleanly as a **three-hole $10 \times 10$ incomplete grid** with all three vacant cells concentrated in column 9 at `(row 1, col 9)`, `(row 5, col 9)`, and `(row 9, col 9)`:

```text
Row 0: 1 1 1 1 1 1 1 1 1 1   (leaves  0.. 9)
Row 1: 1 1 1 1 1 1 1 1 1 0   (leaves 10..18; col 9 vacant)
Row 2: 1 1 1 1 1 1 1 1 1 1   (leaves 19..28)
Row 3: 1 1 1 1 1 1 1 1 1 1   (leaves 29..38)
Row 4: 1 1 1 1 1 1 1 1 1 1   (leaves 39..48)
Row 5: 1 1 1 1 1 1 1 1 1 0   (leaves 49..57; col 9 vacant)
Row 6: 1 1 1 1 1 1 1 1 1 1   (leaves 58..67)
Row 7: 1 1 1 1 1 1 1 1 1 1   (leaves 68..77)
Row 8: 1 1 1 1 1 1 1 1 1 1   (leaves 78..87)
Row 9: 1 1 1 1 1 1 1 1 1 0   (leaves 88..96; col 9 vacant)
```

Breaking $+17$ crossings past both the symmetric $5 + 5$ $10 \times 10$ baseline ($2{,}182$) and the $9 \times 11$ two-hole grid ($2{,}182$) relies on **asymmetric top trees on both sides combined with balanced hole placement across the three major subtrees of $L$**:

- **Left top tree** (on the 10 row blocks): `(((0,1),(2,3)),((4,5),((6,7),(8,9))))` — an asymmetric $4 + 6$ split placing exactly one 9-leaf holed row in the 4-row half (`row 1`) and two 9-leaf holed rows in opposite subtrees of the 6-row half (`row 5` in `(4,5)` and `row 9` in `(8,9)`), minimizing local imbalance across every internal split.
- **Right top tree** (on the 10 column blocks): `((0,(1,2)),((3,(4,5)),(6,(7,(8,9)))))` — an asymmetric $3 + (3 + 4)$ golden-ratio split placing the unique 7-leaf holed column (`col 9`, containing leaves `{9, 28, 38, 48, 67, 77, 87}`) at maximum depth 5 inside `(6,(7,(8,9)))`, while leaving all 9 other columns completely full (10 leaves each).
- **Proximity to exact LP ceiling:** The exact column-generation LP relaxation over this $10 \times 10$ three-hole template is **$2{,}201.1372$** (highest among all 10 screened `10×10` and `9×11` configurations), placing our certified witness $\operatorname{crt}(T) = 2{,}199$ within **$2.14$** of the exact LP ceiling.

Both full 97-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{97}{2} = 4{,}656$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $96 \times 96$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{96},\; t \in \{\pm 1\}^{96}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $4{,}656$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $9{,}216$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 10 row clades and $R$ into 10 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($9$ splits), $\mathrm{graft}_L$ ($87$ splits), $\mathrm{top}_R$ ($9$ splits), and $\mathrm{graft}_R$ ($87$ splits). It then **explicitly asserts that every single one of the $87 \times 87 = 7{,}569$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^9 \times \{\pm 1\}^9$ the graft signs $p \in \{\pm 1\}^{87}$ and $q \in \{\pm 1\}^{87}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^9 \times 2^9 = 262{,}144$ top-sign pairs $(x, y)$ (without even dividing out global sign reversal), proving:

- **Maximum signed agreement:** $G = 258$ across all $2^{192}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (4{,}656 - 258) / 2 = \mathbf{2{,}199}$;
- **Tightness:** exactly $136$ of the $262{,}144$ top-sign pairs ($0.052\%$; $68$ modulo global sign reversal) attain $G = 258$, corresponding to exactly **$1{,}441{,}235{,}443{,}642{,}269{,}696$** attaining complete ordered layout pairs out of $2^{192}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++ Audit

Before computing the $n = 97$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 2{,}199$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 258$, materializes the two 97-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{97}{2} = 4{,}656$ pairs to assert `inversions(pi_L, pi_R) == 2199`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..96}`, rebuilt $H$ by direct pair enumeration, confirmed all $7{,}569$ graft–graft zeros, exhaustively evaluated all $262{,}144$ top-sign pairs, verified clade contiguity, and directly recounted `inversions == 2199`, matching every output field bit-for-bit (`maxG = 258`, `exact_crt = 2199`, `top_ties = 136`, `total_min_layouts = 1441235443642269696`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.62 s` / `1.25 s` across two consecutive standalone runs (inner `getrusage`: **0.441 s** wall, **0.323 s** user CPU, **0.004 s** sys CPU)
- **Peak RSS:** `12,228 KiB` (**11.94 MiB**)
- **Stdout:** `2,141 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["2199", "2199"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(80) \ge 1{,}488$ and $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#743` (`mrcoven94-13`) ($n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
