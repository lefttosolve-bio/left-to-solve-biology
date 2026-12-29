# Certified 61-Leaf Tanglegram with Exact Crossing Number 840 ($\gamma(61) \ge 840$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on $n = 61$ leaves (labelled $0, 1, \dots, 60$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{60} \times 2^{60} = 2^{120}$ ordered layout pairs is

$$\operatorname{crt}(T) = 840.$$

Accordingly, `claim.json` records the point interval `["840", "840"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(61) \ge 840$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Work at $n = 61$

| Source | Structure | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Deletion from $n = 64$ (`#665`, `948` $- 63 - 62 - 61$) | Elementary counting bound | $762$ | $+78$ |
| Deletion from $n = 63$ (`#665`, `907` $- 62 - 61$) | Elementary counting bound | $784$ | $+56$ |
| PR `#329` (`TheBeems-4`) | $7 \times 9$ incomplete grid (2 holes) | $836$ | $+4$ |
| PR `#374` (`lucasfreund2-cmd-1`) | $7 \times 9$ incomplete grid (2 holes) | $839$ | $+1$ |
| **This witness (`mrcoven94-7`)** | **$7 \times 9$ incomplete grid (2 holes, asymmetric top tree)** | **$840$** | — |

The unrestricted maximum $\gamma(61)$ remains open (this submission claims no upper bound on $\gamma(61)$; the universal bound $\gamma(61) \le \binom{61}{2}/2 - 61/4$ gives $\gamma(61) \le 899$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 61-leaf pair decomposes cleanly as an incomplete $7 \times 9$ grid with **two vacant cells in column 4** at `(row 1, col 4)` and `(row 5, col 4)`:

```text
Row 0: 1 1 1 1 1 1 1 1 1   (leaves  0.. 8)
Row 1: 1 1 1 1 0 1 1 1 1   (leaves  9..16)
Row 2: 1 1 1 1 1 1 1 1 1   (leaves 17..25)
Row 3: 1 1 1 1 1 1 1 1 1   (leaves 26..34)
Row 4: 1 1 1 1 1 1 1 1 1   (leaves 35..43)
Row 5: 1 1 1 1 0 1 1 1 1   (leaves 44..51)
Row 6: 1 1 1 1 1 1 1 1 1   (leaves 52..60)
```

A key structural discovery behind breaking past $839$ is the choice of **asymmetric depth-4 row top tree**:

- **Left top tree** (on the 7 row blocks): `((0,(1,2)),(3,(4,(5,6))))` — notably *different* from the complete-grid-optimal 7-leaf shape `((0,(1,2)),((3,4),(5,6)))`. Placing the two vacant cells at depth-3/depth-4 leaves `row 1` and `row 5` in opposite halves of the root split minimizes the off-row/off-column cut-imbalance variance across top orders (achieving $\mathbb{E}[\mathrm{off}] = 704.71875$ versus $704.0625$ for the complete-grid shape).
- **Right top tree** (on the 9 column blocks): `((0,(1,2)),((3,(4,5)),(6,(7,8))))`, placing the doubly-holed column `col 4` at depth 4 inside the 6-column right subtree.

Both full 61-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with quadratic deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{61}{2} = 1{,}830$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $60 \times 60$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{60},\; t \in \{\pm 1\}^{60}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $1{,}830$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $3{,}600$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` automatically finds the contraction of $L$ into 7 row clades and $R$ into 9 column clades such that every row clade and column clade share at most one leaf, partitioning internal nodes into $\mathrm{top}_L$ ($6$ splits), $\mathrm{graft}_L$ ($54$ splits), $\mathrm{top}_R$ ($8$ splits), and $\mathrm{graft}_R$ ($52$ splits). It then **explicitly asserts that every single one of the $54 \times 52 = 2{,}808$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^6 \times \{\pm 1\}^8$ the graft signs $p \in \{\pm 1\}^{54}$ and $q \in \{\pm 1\}^{52}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^6 \times 2^8 = 16{,}384$ top-sign pairs $(x, y)$ (without even dividing out global sign reversal), proving:

- **Maximum signed agreement:** $G = 150$ across all $2^{120}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (1{,}830 - 150) / 2 = \mathbf{840}$;
- **Tightness:** exactly $84$ of the $16{,}384$ top-sign pairs ($0.51\%$) attain $G = 150$, corresponding to exactly **$43{,}631{,}771{,}648$** attaining complete ordered layout pairs out of $2^{120}$.

### 3. Self-Tests and Constructive Attainment Check

Before computing the $n = 61$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 840$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 150$, materializes the two 61-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{61}{2} = 1{,}830$ pairs to assert `inversions(pi_L, pi_R) == 840`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.09 s` (inner Python wall: `0.285 s`, CPU: `0.131 s`)
- **Peak RSS:** `11,392 KiB` (`11.12 MiB`)
- **Stdout:** `1,503 bytes`, byte-identical across consecutive runs; final line `{"interval": ["840", "840"]}` matches `claim.json` exactly
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation); and É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number theory).
- **Direct $n = 61$ and prime-grid predecessors:** PR `#374` (`lucasfreund2-cmd-1`, prior $n = 61$ record $839$), PR `#329` (`TheBeems-4`, $n = 61$ record $836$ and incomplete prime grids), PR `#184` (`TheBeems`), PR `#211` (`simondev-yt-bot`), PR `#233` (`TheBeems`), PR `#394` (`TheBeems-6`), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$), and PRs `#542`–`#549` (`sturdy4days`, partial-grid bounds and exact small-$n$ maxima).
- **Small-$n$ certified witnesses and exact proofs:** PR `#16` (`jeremyfo`), PR `#129` (`t-choudhury`), PR `#310` (`woud420`), PR `#456` (`theopavlove-2`), PR `#550` (`theopavlove-3`), and PR `#678` (`theopavlove-7`).
- **Our earlier complete-binary tanglegram records:** PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
