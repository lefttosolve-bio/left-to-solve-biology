# Certified 109-Leaf Tanglegram with Exact Crossing Number 2,794 ($\gamma(109) \ge 2{,}794$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched three-digit prime leaf count $n = 109$ (leaves labelled $0, 1, \dots, 108$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{108} \times 2^{108} = 2^{216}$ ordered layout pairs is

$$\operatorname{crt}(T) = 2{,}794.$$

Accordingly, `claim.json` records the point interval `["2794", "2794"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(109) \ge 2{,}794$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 109$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 89$ (`#743`, $9 \times 10$ single-hole grid) | Elementary monotonicity bound | $1{,}841$ | $+953$ |
| Monotonicity from $n = 97$ (PR `#748`, `mrcoven94-14`, $10 \times 10$ three-hole grid) | Elementary monotonicity bound | $2{,}199$ | $+595$ |
| Monotonicity from $n = 100$ (`#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+428$ |
| Baseline $10 \times 11$ single-hole template (`TL#1`, `TR#1`) | Suboptimal 11-leaf right top | $2{,}766$ | $+28$ |
| Baseline $10 \times 11$ single-hole template (`TL#1`, `TR#0`) | Balanced-right baseline | $2{,}779$ | $+15$ |
| **This witness (`mrcoven94-15`)** | **$10 \times 11$ single-hole incomplete grid (golden-ratio right top, `0.0042%` tight)** | **$2{,}794$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 109$ (this is the first certified prime-order witness beyond `#665`'s complete $10 \times 10$ grid at $n = 100$, extending our prime-order record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), and **$109$ (`mrcoven94-15`)**). The unrestricted maximum $\gamma(109)$ remains open (this submission claims no upper bound on $\gamma(109)$; the universal bound $\gamma(109) \le \binom{109}{2}/2 - 109/4$ gives $\gamma(109) \le 2{,}915$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 109-leaf pair decomposes cleanly as a **single-hole $10 \times 11$ incomplete grid** with its unique vacant cell at `(row 9, col 10)`:

```text
Row 0: 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 10)
Row 1: 1 1 1 1 1 1 1 1 1 1 1   (leaves  11.. 21)
Row 2: 1 1 1 1 1 1 1 1 1 1 1   (leaves  22.. 32)
Row 3: 1 1 1 1 1 1 1 1 1 1 1   (leaves  33.. 43)
Row 4: 1 1 1 1 1 1 1 1 1 1 1   (leaves  44.. 54)
Row 5: 1 1 1 1 1 1 1 1 1 1 1   (leaves  55.. 65)
Row 6: 1 1 1 1 1 1 1 1 1 1 1   (leaves  66.. 76)
Row 7: 1 1 1 1 1 1 1 1 1 1 1   (leaves  77.. 87)
Row 8: 1 1 1 1 1 1 1 1 1 1 1   (leaves  88.. 98)
Row 9: 1 1 1 1 1 1 1 1 1 1 0   (leaves  99..108; col 10 vacant)
```

Breaking $+15$ to $+28$ crossings past standard 11-leaf right top trees relies on **asymmetric top trees on both sides with the unique hole placed at maximum depth**:

- **Left top tree** (on the 10 row blocks): `(((0,1),(2,3)),((4,5),((6,7),(8,9))))` — an asymmetric $4 + 6$ split placing the unique 10-leaf row (`row 9`, leaves `99..108`) at depth 4 inside `(8, 9)`.
- **Right top tree** (on the 11 column blocks): `((0,(1,2)),((3,(4,5)),((6,7),(8,(9,10)))))` — an asymmetric $3 + (3 + (2 + 3))$ golden-ratio split placing the unique 9-leaf column (`col 10`, containing leaves `{10, 21, 32, 43, 54, 65, 76, 87, 98}`) at maximum depth 5 inside `(9, 10)`, while leaving all 10 other columns completely full (10 leaves each).
- **Extreme tightness:** Across all $2^9 \times 2^{10} = 524{,}288$ top-sign pairs, only **$22$ pairs (`0.0042%`; $11$ modulo global sign reversal)** attain the minimum crossing count $2{,}794$ (compared against the column-generation LP upper bound $2{,}809.13$).

Both full 109-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{109}{2} = 5{,}886$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $108 \times 108$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{108},\; t \in \{\pm 1\}^{108}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $5{,}886$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $11{,}664$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 10 row clades and $R$ into 11 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($9$ splits), $\mathrm{graft}_L$ ($99$ splits), $\mathrm{top}_R$ ($10$ splits), and $\mathrm{graft}_R$ ($98$ splits). It then **explicitly asserts that every single one of the $99 \times 98 = 9{,}702$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^9 \times \{\pm 1\}^{10}$ the graft signs $p \in \{\pm 1\}^{99}$ and $q \in \{\pm 1\}^{98}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^9 \times 2^{10} = 524{,}288$ top-sign pairs $(x, y)$ (without even dividing out global sign reversal), proving:

- **Maximum signed agreement:** $G = 298$ across all $2^{216}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (5{,}886 - 298) / 2 = \mathbf{2{,}794}$;
- **Tightness:** exactly $22$ of the $524{,}288$ top-sign pairs ($0.0042\%$; $11$ modulo global sign reversal) attain $G = 298$, corresponding to exactly **$2{,}197{,}756{,}618{,}156{,}802{,}048$** attaining complete ordered layout pairs out of $2^{216}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++ Audit

Before computing the $n = 109$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 2{,}794$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 298$, materializes the two 109-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{109}{2} = 5{,}886$ pairs to assert `inversions(pi_L, pi_R) == 2794`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..108}`, rebuilt $H$ by direct pair enumeration, confirmed all $9{,}702$ graft–graft zeros, exhaustively evaluated all $524{,}288$ top-sign pairs, verified clade contiguity, and directly recounted `inversions == 2794`, matching every output field bit-for-bit (`maxG = 298`, `exact_crt = 2794`, `top_ties = 22`, `total_min_layouts = 2197756618156802048`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `0.86 s` / `0.91 s` across two consecutive standalone runs (inner `getrusage`: **0.622 s** wall, **0.608 s** user CPU, **0.006 s** sys CPU)
- **Peak RSS:** `12,928 KiB` (**12.62 MiB**)
- **Stdout:** `2,380 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["2794", "2794"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#748` (`mrcoven94-14`) ($n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
