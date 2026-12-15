# Certified 131-Leaf Tanglegram with Exact Crossing Number 4,079 ($\gamma(131) \ge 4{,}079$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched three-digit crown-jewel prime leaf count $n = 131$ — the first prime beyond $2^7 = 128$ (leaves labelled $0, 1, \dots, 130$ with the identity matching $i \leftrightarrow i$) — whose exact tanglegram crossing number over **all** $2^{130} \times 2^{130} = 2^{260}$ ordered layout pairs is

$$\operatorname{crt}(T) = 4{,}079.$$

Accordingly, `claim.json` records the point interval `["4079", "4079"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(131) \ge 4{,}079$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 131$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 97$ (PR `#748`, `mrcoven94-14`, $10 \times 10$ three-hole grid) | Elementary monotonicity bound | $2{,}199$ | $+1{,}880$ |
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+1{,}713$ |
| Monotonicity from $n = 109$ (PR `#755` (`mrcoven94-15`), $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+1{,}285$ |
| Baseline $11 \times 12$ single-hole template (`3323` $\times$ `3324`) | Column-generation screen | $4{,}026$ | $+53$ |
| Baseline $11 \times 12$ single-hole template (`3323` $\times$ `4323`) | Column-generation screen | $4{,}040$ | $+39$ |
| Baseline $11 \times 12$ single-hole template (`344` $\times$ `444`) | Column-generation screen | $4{,}055$ | $+24$ |
| Polished $11 \times 12$ single-hole template (`434` $\times$ `444`) | Free-tree deficit-energy polish | $4{,}070$ | $+9$ |
| **This witness (`mrcoven94-16`)** | **$11 \times 12$ single-hole incomplete grid (golden-ratio `3323` left top $\times$ `444` right top, `0.0484%` tight)** | **$4{,}079$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 131$ (leaping past $n = 128 = 2^7$ and extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (PR `#755` (`mrcoven94-15`)), and **$131$ (`mrcoven94-16`)**). The unrestricted maximum $\gamma(131)$ remains open (this submission claims no upper bound on $\gamma(131)$; the universal bound $\gamma(131) \le \binom{131}{2}/2 - 131/4$ gives $\gamma(131) \le 4{,}224$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 131-leaf pair decomposes cleanly as a **single-hole $11 \times 12$ incomplete grid** ($11 \times 12 - 1 = 131$) with its unique vacant cell at `(row 10, col 11)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 11)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  12.. 23)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  24.. 35)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  36.. 47)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  48.. 59)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  60.. 71)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  72.. 83)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  84.. 95)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  96..107)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 108..119)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 0   (leaves 120..130; col 11 vacant)
```

Pushing $+9$ to $+53$ crossings past competing $11 \times 12$ single-hole templates relies on pairing a **golden-ratio 11-leaf left top tree** with a **balanced 12-leaf right top tree** and placing the unique hole at maximum depth on both sides:

- **Left top tree** (on the 11 row blocks): `((0,(1,2)),((3,(4,5)),((6,7),(8,(9,10)))))` — an asymmetric $3 + (3 + (2 + 3))$ golden-ratio split placing the unique 11-leaf row (`row 10`, leaves `120..130`) at maximum depth 5 inside `(9, 10)`, while keeping all 10 other rows full (12 leaves each).
- **Right top tree** (on the 12 column blocks): `(((0,1),(2,3)),(((4,5),(6,7)),((8,9),(10,11))))` — a $4 + (4 + 4)$ split placing the unique 10-leaf column (`col 11`, leaves `{11, 23, 35, 47, 59, 71, 83, 95, 107, 119}`) at maximum depth 4 inside `(10, 11)`, while keeping all 11 other columns full (11 leaves each).
- **Tightness:** Across all $2^{10} \times 2^{11} = 2{,}097{,}152$ top-sign pairs, only **$1{,}016$ pairs (`0.0484%`; $508$ modulo global sign reversal)** attain the minimum crossing count $4{,}079$ (against the column-generation LP upper bound $4{,}097.31$).

Both full 131-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{131}{2} = 8{,}515$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $130 \times 130$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{130},\; t \in \{\pm 1\}^{130}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $8{,}515$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $16{,}900$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 11 row clades and $R$ into 12 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($10$ splits), $\mathrm{graft}_L$ ($120$ splits), $\mathrm{top}_R$ ($11$ splits), and $\mathrm{graft}_R$ ($119$ splits). It then **explicitly asserts that every single one of the $120 \times 119 = 14{,}280$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^{10} \times \{\pm 1\}^{11}$ the graft signs $p \in \{\pm 1\}^{120}$ and $q \in \{\pm 1\}^{119}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^{10} \times 2^{11} = 2{,}097{,}152$ top-sign pairs $(x, y)$ (without dividing out global sign reversal), traversing all $2^{11} = 2{,}048$ right top-sign masks in a verified bijective Gray-code order (asserting single-bit transitions and cross-checking the incremental dot-product accumulator directly against $x^\mathsf{T} A y_{\text{last}}$ on every outer row $x$), proving:

- **Maximum signed agreement:** $G = 357$ across all $2^{260}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (8{,}515 - 357) / 2 = \mathbf{4{,}079}$;
- **Tightness:** exactly $1{,}016$ of the $2{,}097{,}152$ top-sign pairs ($0.0484\%$; $508$ modulo global sign reversal) attain $G = 357$, corresponding to exactly **$1{,}303{,}373{,}149{,}337{,}994{,}991{,}239{,}168$** attaining complete ordered layout pairs out of $2^{260}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++ Audit

Before computing the $n = 131$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 4{,}079$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 357$, materializes the two 131-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{131}{2} = 8{,}515$ pairs to assert `inversions(pi_L, pi_R) == 4079`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..130}`, rebuilt $H$ by direct pair enumeration, confirmed all $14{,}280$ graft–graft zeros, exhaustively evaluated all $2{,}097{,}152$ top-sign pairs via direct non-Gray sign products and arbitrary-precision integer accumulation, verified clade contiguity, and directly recounted `inversions == 4079`, matching every output field bit-for-bit (`maxG = 357`, `exact_crt = 4079`, `top_ties = 1016`, `total_min_layouts = 1303373149337994991239168`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.34 s` / `2.01 s` across two consecutive standalone runs (inner `getrusage`: **0.661 s** wall, **0.399 s** user CPU, **0.018 s** sys CPU)
- **Peak RSS:** `14,428 KiB` (**14.09 MiB**)
- **Stdout:** `2,855 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["4079", "4079"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#755` (`mrcoven94-15`) ($n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
