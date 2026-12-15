# Certified 151-Leaf Tanglegram with Exact Crossing Number 5,433 ($\gamma(151) \ge 5{,}433$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched three-digit prime leaf count $n = 151$ — the first prime beyond $150$ (leaves labelled $0, 1, \dots, 150$ with the identity matching $i \leftrightarrow i$) — whose exact tanglegram crossing number over **all** $2^{150} \times 2^{150} = 2^{300}$ ordered layout pairs is

$$\operatorname{crt}(T) = 5{,}433.$$

Accordingly, `claim.json` records the point interval `["5433", "5433"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(151) \ge 5{,}433$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 151$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+3{,}067$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+2{,}639$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+1{,}354$ |
| Baseline $12 \times 13$ five-hole template (`444` $\times$ `4333`) | Column-generation screen | $5{,}287$ | $+146$ |
| Initial `444` $\times$ `4423` column-generation seed | Pre-polish column generation | $5{,}321$ | $+112$ |
| Baseline $12 \times 13$ five-hole template (`3333` $\times$ `2344`) | Column-generation screen | $5{,}341$ | $+92$ |
| Baseline $12 \times 13$ five-hole template (`3333` $\times$ `3334`) | Column-generation screen | $5{,}342$ | $+91$ |
| Polished $12 \times 13$ five-hole template (`444` $\times$ `2344`) | Free-tree deficit-energy polish | $5{,}415$ | $+18$ |
| **This witness (`mrcoven94-17`)** | **$12 \times 13$ balanced five-hole incomplete grid (`444` $\times$ `4423`, `0.0040%` tight)** | **$5{,}433$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 151$ (extending our prime-order certified record chain past $150$ across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), and **$151$ (`mrcoven94-17`)**). The unrestricted maximum $\gamma(151)$ remains open (this submission claims no upper bound on $\gamma(151)$; the universal bound $\gamma(151) \le \binom{151}{2}/2 - 151/4$ gives $\gamma(151) \le 5{,}624$, so this witness achieves $96.60\%$ of the universal ceiling). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 151-leaf pair decomposes cleanly as a **balanced five-hole $12 \times 13$ incomplete grid** ($12 \times 13 - 5 = 151$) whose five vacant cells form a matching across distinct rows and distinct columns at `(0, 9)`, `(3, 12)`, `(4, 8)`, `(7, 10)`, and `(10, 11)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 0 1 1 1   (leaves   0.. 11; col  9 vacant)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  12.. 24)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  25.. 37)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 0   (leaves  38.. 49; col 12 vacant)
Row  4: 1 1 1 1 1 1 1 1 0 1 1 1 1   (leaves  50.. 61; col  8 vacant)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  62.. 74)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  75.. 87)
Row  7: 1 1 1 1 1 1 1 1 1 1 0 1 1   (leaves  88.. 99; col 10 vacant)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 100..112)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 113..125)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 0 1   (leaves 126..137; col 11 vacant)
Row 11: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 138..150)
```

Two structural principles drive the $+18$ to $+146$ margin over competing $12 \times 13$ five-hole templates and $+112$ polish climb from the initial column-generation seed:

1. **Power-of-two top trees on both sides:**
   - **Left top tree** (on the 12 row blocks): `(((0,1),(2,3)),(((4,5),(6,7)),((8,9),(10,11))))` — a balanced $4 + (4 + 4)$ split.
   - **Right top tree** (on the 13 column blocks): `(((0,1),(2,3)),(((4,5),(6,7)),((8,9),(10,(11,12)))))` — a $4 + (4 + (2 + 3))$ split isolating the odd fifth column inside the deepest subtree `{8, 9, 10, 11, 12}`.
2. **Frobenius-balanced five-hole placement (`||H_top||_F^2` minimization):**
   - For a complete grid, the top-top signed-agreement block $A = H_{\mathrm{top}}$ vanishes identically; punching 5 holes induces non-zero entries whose mean-square imbalance across uniform signs is $\mathbb{E}[(x^\mathsf{T} A y)^2] = \|A\|_F^2$.
   - Placing all five holes as a matching across the deepest right subtree `{col 8, col 9, col 10, col 11, col 12}` (reducing each of those five columns from 12 to 11 leaves so the three major column blocks hold `48, 48, 55` leaves instead of `48, 48, 60`) while distributing them `2, 2, 1` across the three left 4-blocks (`rows 0, 3` $\to 50$ leaves; `rows 4, 7` $\to 50$ leaves; `row 10` $\to 51$ leaves) shrinks $\max_{x,y} |x^\mathsf{T} A y|$ from $530$ (clustered corner block) down to **$178$** (lifting the mean off-block crossing count to $4{,}804.08$, only $18.92$ below the theoretical $P_{\mathrm{off}}/2 = 4{,}823$ ceiling).
3. **Extreme tightness:** Across all $2^{11} \times 2^{12} = 8{,}388{,}608$ top-sign pairs, only **$336$ pairs (`0.0040%`; $168$ modulo global sign reversal)** attain the minimum crossing count $5{,}433$ (against the column-generation LP reference $5{,}454.75$).

Both full 151-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 Frobenius hole optimizer, column-generation subset-DP pricer, and Apple-Silicon NEON exact-Metropolis free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{151}{2} = 11{,}325$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $150 \times 150$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{150},\; t \in \{\pm 1\}^{150}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $11{,}325$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $22{,}500$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 12 row clades and $R$ into 13 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($11$ splits), $\mathrm{graft}_L$ ($139$ splits), $\mathrm{top}_R$ ($12$ splits), and $\mathrm{graft}_R$ ($138$ splits). It then **explicitly asserts that every single one of the $139 \times 138 = 19{,}182$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^{11} \times \{\pm 1\}^{12}$ the graft signs $p \in \{\pm 1\}^{139}$ and $q \in \{\pm 1\}^{138}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^{11} \times 2^{12} = 8{,}388{,}608$ top-sign pairs $(x, y)$ (without dividing out global sign reversal), traversing all $2^{12} = 4{,}096$ right top-sign masks in a verified bijective Gray-code order (asserting single-bit transitions and cross-checking the incremental dot-product accumulator directly against $x^\mathsf{T} A y_{\text{last}}$ on every outer row $x$), proving:

- **Maximum signed agreement:** $G = 459$ across all $2^{300}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (11{,}325 - 459) / 2 = \mathbf{5{,}433}$;
- **Tightness:** exactly $336$ of the $8{,}388{,}608$ top-sign pairs ($0.0040\%$; $168$ modulo global sign reversal) attain $G = 459$, corresponding to exactly **$643{,}758{,}311{,}607{,}110{,}579{,}873{,}906{,}688$** attaining complete ordered layout pairs out of $2^{300}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++ Audit

Before computing the $n = 151$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 5{,}433$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 459$, materializes the two 151-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{151}{2} = 11{,}325$ pairs to assert `inversions(pi_L, pi_R) == 5433`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..150}`, rebuilt $H$ by direct pair enumeration, confirmed all $19{,}182$ graft–graft zeros, exhaustively evaluated all $8{,}388{,}608$ top-sign pairs via direct non-Gray sign products and arbitrary-precision integer accumulation, verified clade contiguity, and directly recounted `inversions == 5433`, matching every output field bit-for-bit (`maxG = 459`, `exact_crt = 5433`, `top_ties = 336`, `total_min_layouts = 643758311607110579873906688`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `2.75 s` / `2.55 s` across two consecutive standalone runs (inner `getrusage`: **2.435 s** wall, **1.488 s** user CPU, **0.062 s** sys CPU)
- **Peak RSS:** `15,364 KiB` (**15.00 MiB**)
- **Stdout:** `3,284 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["5433", "5433"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
