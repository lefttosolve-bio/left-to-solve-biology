# Certified 79-Leaf Tanglegram with Exact Crossing Number 1,439 ($\gamma(79) \ge 1{,}439$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on $n = 79$ leaves (labelled $0, 1, \dots, 78$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{78} \times 2^{78} = 2^{156}$ ordered layout pairs is

$$\operatorname{crt}(T) = 1{,}439.$$

Accordingly, `claim.json` records the point interval `["1439", "1439"]` for $\operatorname{crt}(T)$, establishing the first certified prime lower bound at $n = 79$:

$$\gamma(79) \ge 1{,}439$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Work at $n = 79$

No prior submission existed for $n = 79$ (the nearest records are our $n = 71$ witness `#708 (mrcoven94-9)` at $1{,}154$ and `#665`'s complete-grid $n = 80$ witness at $1{,}498$):

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 71$ (`mrcoven94-9`, $\gamma(79) \ge \gamma(71)$) | Elementary monotonicity bound | $1{,}154$ | $+285$ |
| Deletion from $n = 80$ (`#665`, `1,498` $- 79$) | Elementary 1-leaf counting bound | $1{,}419$ | $+20$ |
| Balanced $8 \times 10 - 1$ baseline (`TL#0 = (((0,1),(2,3)),((4,5),(6,7)))`) | Single-hole grid, balanced row top tree | $1{,}437$ | $+2$ |
| **This witness (`mrcoven94-10`)** | **$8 \times 10$ incomplete grid (1 hole, asymmetric row & column top trees)** | **$1{,}439$** | — |

The unrestricted maximum $\gamma(79)$ remains open (this submission claims no upper bound on $\gamma(79)$; the universal bound $\gamma(79) \le \binom{79}{2}/2 - 79/4$ gives $\gamma(79) \le 1{,}520$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 79-leaf pair decomposes cleanly as a **single-hole $8 \times 10$ incomplete grid** with its unique vacant cell at `(row 6, col 9)`:

```text
Row 0: 1 1 1 1 1 1 1 1 1 1   (leaves  0.. 9)
Row 1: 1 1 1 1 1 1 1 1 1 1   (leaves 10..19)
Row 2: 1 1 1 1 1 1 1 1 1 1   (leaves 20..29)
Row 3: 1 1 1 1 1 1 1 1 1 1   (leaves 30..39)
Row 4: 1 1 1 1 1 1 1 1 1 1   (leaves 40..49)
Row 5: 1 1 1 1 1 1 1 1 1 1   (leaves 50..59)
Row 6: 1 1 1 1 1 1 1 1 1 0   (leaves 60..68; col 9 vacant)
Row 7: 1 1 1 1 1 1 1 1 1 1   (leaves 69..78)
```

Just as at $n = 71$ (`mrcoven94-9`), breaking past balanced complete-grid deletions requires **asymmetric top trees on both sides**:

- **Left top tree** (on the 8 row blocks): `((0,1),((2,3),((4,5),(6,7))))` — an asymmetric caterpillar-of-cherries that places the single 9-leaf row (`row 6`) at depth 4 inside the deepest cherry, strictly outperforming the perfect balanced 8-leaf binary tree (`1,439` vs. `1,437`, $+2$).
- **Right top tree** (on the 10 column blocks): `(((0,1),(2,3)),((4,5),((6,7),(8,9))))` — an unbalanced $4 + 6$ split (rather than the symmetric $5 + 5$ complete-grid optimum), placing the single 7-leaf column (`col 9`, containing leaves `{9, 19, 29, 39, 49, 59, 78}`) at depth 4 inside the 6-column right subtree. Together, this pair attains exact column-generation LP relaxation $1{,}442.3125$, placing our certified witness $1{,}439$ within $3.32$ of the LP ceiling.

Both full 79-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{79}{2} = 3{,}081$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $78 \times 78$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{78},\; t \in \{\pm 1\}^{78}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $3{,}081$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $6{,}084$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 8 row clades and $R$ into 10 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($7$ splits), $\mathrm{graft}_L$ ($71$ splits), $\mathrm{top}_R$ ($9$ splits), and $\mathrm{graft}_R$ ($69$ splits). It then **explicitly asserts that every single one of the $71 \times 69 = 4{,}899$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^7 \times \{\pm 1\}^9$ the graft signs $p \in \{\pm 1\}^{71}$ and $q \in \{\pm 1\}^{69}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^7 \times 2^9 = 65{,}536$ top-sign pairs $(x, y)$ (without even dividing out global sign reversal), proving:

- **Maximum signed agreement:** $G = 203$ across all $2^{156}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (3{,}081 - 203) / 2 = \mathbf{1{,}439}$;
- **Tightness:** exactly $20$ of the $65{,}536$ top-sign pairs ($0.031\%$) attain $G = 203$, corresponding to exactly **$13{,}194{,}139{,}533{,}312$** attaining complete ordered layout pairs out of $2^{156}$.

### 3. Self-Tests and Constructive Attainment Check

Before computing the $n = 79$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 1{,}439$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 203$, materializes the two 79-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{79}{2} = 3{,}081$ pairs to assert `inversions(pi_L, pi_R) == 1439`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.11 s` (`1.74 s` cold run; inner Python wall: `0.360 s`, CPU: `0.175 s`)
- **Peak RSS:** `11,904 KiB` (`11.62 MiB`)
- **Stdout:** `1,819 bytes`, byte-identical across consecutive runs; final line `{"interval": ["1439", "1439"]}` matches `claim.json` exactly
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation); and É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number theory).
- **Grid-based and prime-frontier predecessors:** PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$), PR `#329` (`TheBeems-4`, incomplete prime grids for $n = 37..61$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#184` (`TheBeems`), PR `#211` and `#213` (`simondev-yt-bot`), PR `#233` (`TheBeems`), PR `#390` (`simondev-yt-bot`), PR `#394` (`TheBeems-6`), and PRs `#542`–`#549` (`sturdy4days`, partial-grid bounds and exact small-$n$ maxima).
- **Small-$n$ certified witnesses and exact proofs:** PR `#16` (`jeremyfo`), PR `#129` (`t-choudhury`), PR `#310` (`woud420`), PR `#456` (`theopavlove-2`), PR `#550` (`theopavlove-3`), and PR `#678` (`theopavlove-7`).
- **Our earlier tanglegram records:** `mrcoven94-9` ($n = 71 \to 1{,}154$ on an $8 \times 9$ single-hole grid), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$ on a $6 \times 9$ single-hole grid), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$ on a $7 \times 9$ incomplete grid), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
