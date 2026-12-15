# Certified 71-Leaf Tanglegram with Exact Crossing Number 1,154 ($\gamma(71) \ge 1{,}154$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on $n = 71$ leaves (labelled $0, 1, \dots, 70$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{70} \times 2^{70} = 2^{140}$ ordered layout pairs is

$$\operatorname{crt}(T) = 1{,}154.$$

Accordingly, `claim.json` records the point interval `["1154", "1154"]` for $\operatorname{crt}(T)$, establishing the first certified prime lower bound at $n = 71$:

$$\gamma(71) \ge 1{,}154$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Work at $n = 71$

Prior to this submission, no open submission existed anywhere in the 15-leaf interval $65 \le n \le 79$ between `#665`'s complete-grid records at $n = 64$ ($948$) and $n = 80$ ($1{,}498$):

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Deletion from $n = 80$ (`#665`, `1,498` $- \sum_{k=71}^{79} k$) | Elementary counting bound | $823$ | $+331$ |
| Monotonicity from $n = 64$ (`#665`, $\gamma(71) \ge \gamma(64)$) | Elementary monotonicity bound | $948$ | $+206$ |
| Balanced $8 \times 9 - 1$ baseline (`TL#0 = (((0,1),(2,3)),((4,5),(6,7)))`) | Single-hole grid, perfect balanced row top tree | $1{,}153$ | $+1$ |
| **This witness (`mrcoven94-9`)** | **$8 \times 9$ incomplete grid (1 hole, asymmetric caterpillar-of-cherries row top tree)** | **$1{,}154$** | — |

The unrestricted maximum $\gamma(71)$ remains open (this submission claims no upper bound on $\gamma(71)$; the universal bound $\gamma(71) \le \binom{71}{2}/2 - 71/4$ gives $\gamma(71) \le 1{,}224$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 71-leaf pair decomposes cleanly as a **single-hole $8 \times 9$ incomplete grid** with its unique vacant cell at `(row 6, col 5)`:

```text
Row 0: 1 1 1 1 1 1 1 1 1   (leaves  0.. 8)
Row 1: 1 1 1 1 1 1 1 1 1   (leaves  9..17)
Row 2: 1 1 1 1 1 1 1 1 1   (leaves 18..26)
Row 3: 1 1 1 1 1 1 1 1 1   (leaves 27..35)
Row 4: 1 1 1 1 1 1 1 1 1   (leaves 36..44)
Row 5: 1 1 1 1 1 1 1 1 1   (leaves 45..53)
Row 6: 1 1 1 1 1 0 1 1 1   (leaves 54..61; col 5 vacant)
Row 7: 1 1 1 1 1 1 1 1 1   (leaves 62..70)
```

A key structural discovery behind reaching $1{,}154$ is replacing the perfect balanced 8-leaf binary tree with an **asymmetric caterpillar-of-cherries row top tree**:

- **Left top tree** (on the 8 row blocks): `((0,1),((2,3),((4,5),(6,7))))` — notably *different* from the complete-grid-optimal balanced tree `(((0,1),(2,3)),((4,5),(6,7)))`. Placing the single 8-leaf row (`row 6`) at depth 4 inside the deepest cherry shrinks the rank-1 hole perturbation across top-tree splits, raising both the expected off-row/off-column crossings ($\mathbb{E}[\mathrm{off}] = 974.75$ vs. $973.00$) and the exact column-generation LP relaxation ceiling ($1{,}156.7552$ vs. $1{,}156.0688$), unlocking $\operatorname{crt}(T) = 1{,}154$ (within $2.76$ of the exact LP relaxation).
- **Right top tree** (on the 9 column blocks): `((0,(1,2)),((3,(4,5)),(6,(7,8))))`, placing the single 7-leaf column (`col 5`, containing leaves `{5, 14, 23, 32, 41, 50, 67}`) at depth 4 inside the 6-column right subtree.

Both full 71-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{71}{2} = 2{,}485$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $70 \times 70$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{70},\; t \in \{\pm 1\}^{70}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $2{,}485$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $4{,}900$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 8 row clades and $R$ into 9 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($7$ splits), $\mathrm{graft}_L$ ($63$ splits), $\mathrm{top}_R$ ($8$ splits), and $\mathrm{graft}_R$ ($62$ splits). It then **explicitly asserts that every single one of the $63 \times 62 = 3{,}906$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^7 \times \{\pm 1\}^8$ the graft signs $p \in \{\pm 1\}^{63}$ and $q \in \{\pm 1\}^{62}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^7 \times 2^8 = 32{,}768$ top-sign pairs $(x, y)$ (without even dividing out global sign reversal), proving:

- **Maximum signed agreement:** $G = 177$ across all $2^{140}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (2{,}485 - 177) / 2 = \mathbf{1{,}154}$;
- **Tightness:** exactly $80$ of the $32{,}768$ top-sign pairs ($0.24\%$) attain $G = 177$, corresponding to exactly **$6{,}602{,}472{,}194{,}048$** attaining complete ordered layout pairs out of $2^{140}$.

### 3. Self-Tests and Constructive Attainment Check

Before computing the $n = 71$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 1{,}154$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 177$, materializes the two 71-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{71}{2} = 2{,}485$ pairs to assert `inversions(pi_L, pi_R) == 1154`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.16 s` (`1.70 s` cold run; inner Python wall: `0.212 s`, CPU: `0.144 s`)
- **Peak RSS:** `11,648 KiB` (`11.38 MiB`)
- **Stdout:** `1,681 bytes`, byte-identical across consecutive runs; final line `{"interval": ["1154", "1154"]}` matches `claim.json` exactly
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation); and É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number theory).
- **Grid-based and prime-frontier predecessors:** PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$), PR `#329` (`TheBeems-4`, incomplete prime grids for $n = 37..61$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#184` (`TheBeems`), PR `#211` and `#213` (`simondev-yt-bot`), PR `#233` (`TheBeems`), PR `#390` (`simondev-yt-bot`), PR `#394` (`TheBeems-6`), and PRs `#542`–`#549` (`sturdy4days`, partial-grid bounds and exact small-$n$ maxima).
- **Small-$n$ certified witnesses and exact proofs:** PR `#16` (`jeremyfo`), PR `#129` (`t-choudhury`), PR `#310` (`woud420`), PR `#456` (`theopavlove-2`), PR `#550` (`theopavlove-3`), and PR `#678` (`theopavlove-7`).
- **Our earlier tanglegram records:** `#699 (mrcoven94-8)` ($n = 53 \to 625$ on a $6 \times 9$ single-hole grid), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$ on a $7 \times 9$ incomplete grid), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
