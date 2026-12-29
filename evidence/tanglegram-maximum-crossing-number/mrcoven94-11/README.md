# Certified 43-Leaf Tanglegram with Exact Crossing Number 402 ($\gamma(43) \ge 402$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on $n = 43$ leaves (labelled $0, 1, \dots, 42$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{42} \times 2^{42} = 2^{84}$ ordered layout pairs is

$$\operatorname{crt}(T) = 402.$$

Accordingly, `claim.json` records the point interval `["402", "402"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(43) \ge 402$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Work at $n = 43$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Deletion from $n = 47$ (`#329`, `485` $- \sum_{k=43}^{46} k$) | Elementary counting bound | $307$ | $+95$ |
| Monotonicity from $n = 42$ (`#542`, $\gamma(42) = 388$) | Elementary monotonicity bound | $388$ | $+14$ |
| PR `#329` (`TheBeems-4`) | Incomplete-grid witness | $401$ | $+1$ |
| **This witness (`mrcoven94-11`)** | **$5 \times 9$ incomplete grid (2 holes in col 5, exact LP $403.34$)** | **$402$** | — |

The unrestricted maximum $\gamma(43)$ remains open (this submission claims no upper bound on $\gamma(43)$; the universal bound $\gamma(43) \le \binom{43}{2}/2 - 43/4$ gives $\gamma(43) \le 440$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 43-leaf pair decomposes cleanly as an incomplete $5 \times 9$ grid with **two vacant cells in column 5** at `(row 1, col 5)` and `(row 3, col 5)`:

```text
Row 0: 1 1 1 1 1 1 1 1 1   (leaves  0.. 8)
Row 1: 1 1 1 1 1 0 1 1 1   (leaves  9..16; col 5 vacant)
Row 2: 1 1 1 1 1 1 1 1 1   (leaves 17..25)
Row 3: 1 1 1 1 1 0 1 1 1   (leaves 26..33; col 5 vacant)
Row 4: 1 1 1 1 1 1 1 1 1   (leaves 34..42)
```

- **Left top tree** (on the 5 row blocks): `((0,1),(2,(3,4)))`, placing the two 8-leaf holed rows (`row 1` and `row 3`) in opposite halves of the root split so that root-split off-row imbalance cancels cleanly.
- **Right top tree** (on the 9 column blocks): `((0,(1,2)),((3,(4,5)),(6,(7,8))))`, placing the doubly-holed 3-leaf column (`col 5`, containing leaves `{5, 22, 39}`) at depth 4 inside the 6-column right subtree.
- **Proximity to LP ceiling:** The exact column-generation LP relaxation for this $5 \times 9$ two-hole template is $403.3358$, placing our certified witness $\operatorname{crt}(T) = 402$ within $1.34$ of the LP relaxation.

Both full 43-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exact column-generation subset-DP pricer coupled with free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{43}{2} = 903$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $42 \times 42$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{42},\; t \in \{\pm 1\}^{42}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $903$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $1{,}764$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 5 row clades and $R$ into 9 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($4$ splits), $\mathrm{graft}_L$ ($38$ splits), $\mathrm{top}_R$ ($8$ splits), and $\mathrm{graft}_R$ ($34$ splits). It then **explicitly asserts that every single one of the $38 \times 34 = 1{,}292$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^4 \times \{\pm 1\}^8$ the graft signs $p \in \{\pm 1\}^{38}$ and $q \in \{\pm 1\}^{34}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^4 \times 2^8 = 4{,}096$ top-sign pairs $(x, y)$ (without even dividing out global sign reversal), proving:

- **Maximum signed agreement:** $G = 99$ across all $2^{84}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (903 - 99) / 2 = \mathbf{402}$;
- **Tightness:** exactly $48$ of the $4{,}096$ top-sign pairs ($1.17\%$) attain $G = 99$, corresponding to exactly **$101{,}261{,}312$** attaining complete ordered layout pairs out of $2^{84}$.

### 3. Self-Tests and Constructive Attainment Check

Before computing the $n = 43$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 402$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 99$, materializes the two 43-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{43}{2} = 903$ pairs to assert `inversions(pi_L, pi_R) == 402`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `1.86 s` (`2.57 s` cold run; inner Python wall: `0.374 s`, CPU: `0.179 s`)
- **Peak RSS:** `11,136 KiB` (`10.88 MiB`)
- **Stdout:** `1,186 bytes`, byte-identical across consecutive runs; final line `{"interval": ["402", "402"]}` matches `claim.json` exactly
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation); and É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number theory).
- **Direct $n = 43$ and prime-grid predecessors:** PR `#329` (`TheBeems-4`, prior $n = 43$ record $401$ and incomplete prime grids), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$), PR `#184` (`TheBeems`), PR `#211` and `#213` (`simondev-yt-bot`), PR `#233` (`TheBeems`), PR `#390` (`simondev-yt-bot`), PR `#394` (`TheBeems-6`), and PRs `#542`–`#549` (`sturdy4days`, partial-grid bounds and exact small-$n$ maxima including $\gamma(42) = 388$).
- **Small-$n$ certified witnesses and exact proofs:** PR `#16` (`jeremyfo`), PR `#129` (`t-choudhury`), PR `#310` (`woud420`), PR `#456` (`theopavlove-2`), PR `#550` (`theopavlove-3`), and PR `#678` (`theopavlove-7`).
- **Our earlier tanglegram records:** `#710 (mrcoven94-10)` ($n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
