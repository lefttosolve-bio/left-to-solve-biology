# Certified 167-Leaf Tanglegram with Exact Crossing Number 6,679 ($\gamma(167) \ge 6{,}679$)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the untouched three-digit prime leaf count $n = 167 = 13^2 - 2$ (leaves labelled $0, 1, \dots, 166$ with the identity matching $i \leftrightarrow i$) whose exact tanglegram crossing number over **all** $2^{166} \times 2^{166} = 2^{332}$ ordered layout pairs is

$$\operatorname{crt}(T) = 6{,}679.$$

Accordingly, `claim.json` records the point interval `["6679", "6679"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(167) \ge 6{,}679$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 167$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+4{,}313$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+3{,}885$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+2{,}600$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+1{,}246$ |
| Baseline $13 \times 13$ two-hole template (`2344` $\times$ `4423`) | Column-generation screen | $6{,}610$ | $+69$ |
| Baseline $13 \times 13$ two-hole template (`3334` $\times$ `4423`) | Column-generation screen | $6{,}617$ | $+62$ |
| Initial `4423` $\times$ `4423` column-generation seed | Pre-polish column generation | $6{,}625$ | $+54$ |
| **This witness (`mrcoven94-18`)** | **Symmetric $13 \times 13$ two-hole incomplete square grid (`4423` $\times$ `4423`, `0.00126%` tight)** | **$6{,}679$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 167$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), and **$167$ (`mrcoven94-18`)**). The unrestricted maximum $\gamma(167)$ remains open (this submission claims no upper bound on $\gamma(167)$; the universal bound $\gamma(167) \le \binom{167}{2}/2 - 167/4$ gives $\gamma(167) \le 6{,}888$, so this witness reaches **$96.97\%$** of the universal ceiling). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure

The 167-leaf pair decomposes cleanly as a **two-hole $13 \times 13$ incomplete square grid** ($13^2 - 2 = 167$) with its unique two vacant cells at `(row 11, col 3)` and `(row 12, col 11)`:

```text
Row  0: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves   0.. 12)
Row  1: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  13.. 25)
Row  2: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  26.. 38)
Row  3: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  39.. 51)
Row  4: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  52.. 64)
Row  5: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  65.. 77)
Row  6: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  78.. 90)
Row  7: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves  91..103)
Row  8: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 104..116)
Row  9: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 117..129)
Row 10: 1 1 1 1 1 1 1 1 1 1 1 1 1   (leaves 130..142)
Row 11: 1 1 1 0 1 1 1 1 1 1 1 1 1   (leaves 143..154; col  3 vacant)
Row 12: 1 1 1 1 1 1 1 1 1 1 1 0 1   (leaves 155..166; col 11 vacant)
```

Three structural choices drive the $+54$ to $+69$ margin over competing $13 \times 13$ two-hole templates and push this witness to $96.97\%$ of the universal upper bound:

1. **Symmetric power-of-two `4423` top trees on both sides:**
   - **Left top tree** (on the 13 row blocks): `(((0,1),(2,3)),(((4,5),(6,7)),((8,9),(10,(11,12)))))` — a $4 + (4 + (2 + 3))$ split isolating the unique depth-5 cherry `(11, 12)`.
   - **Right top tree** (on the 13 column blocks): `(((0,1),(2,3)),(((4,5),(6,7)),((8,9),(10,(11,12)))))` — the exact same $4 + (4 + (2 + 3))$ topology on columns `0..12`.
2. **Exhaustively globally optimal two-hole Frobenius placement (`||H_top||_F^2` minimization):**
   - Exhaustively evaluating all $\binom{13}{2} \times 13 \times 12 = 12{,}168$ distinct-row/distinct-column two-hole matchings on `4423` $\times$ `4423` identifies `(11, 3)` and `(12, 11)` as the global minimum of $\|H_{\mathrm{top}}\|_F^2 = 2{,}095$ at maximum combined depth `18`: both holes sit in the unique depth-5 row cherry `(11, 12)` while splitting across the left column 4-block (`col 3`) and the deepest right column cherry (`col 11`), cancelling the root top-sign split so $\max_{x,y} |x^\mathsf{T} A y| = 183$ and the mean off-block crossing count reaches $5{,}923.80$ (within $16.70$ of the complete-grid theoretical ceiling $P_{\mathrm{off}}/2 = 5{,}940.5$).
3. **Extreme tightness:** Across all $2^{12} \times 2^{12} = 16{,}777{,}216$ top-sign pairs, only **$212$ pairs (`0.00126%`; $106$ modulo global sign reversal)** attain the minimum crossing count $6{,}679$.

Both full 167-leaf trees are embedded literally as Newick strings (`LEFT_NEWICK`, `RIGHT_NEWICK`) in `run.py` and echoed in its JSON output. Discovery used an offline C++20 exhaustive two-hole Frobenius ranker, column-generation subset-DP pricer, and Apple-Silicon NEON exact-Metropolis free-tree deficit-energy simulated annealing; none of that search code is needed for verification.

---

## Exactness Proof Implemented in `run.py`

`run.py` uses **only the Python 3.12 standard library (`json`) and exact arbitrary-precision integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages). Running with `-O` or `-OO` exits immediately with code `1` (`if not __debug__: raise SystemExit(1)`).

### 1. Signed-Agreement Formulation

Fix the reference child order of every internal node $u \in V_{\mathrm{int}}(L)$ (with reference child leaf sets $A_u, B_u$) and every internal node $v \in V_{\mathrm{int}}(R)$ (with reference child leaf sets $C_v, D_v$). Assign each internal node a flip sign $s_u \in \{+1, -1\}$ and $t_v \in \{+1, -1\}$ ($+1$ keeps reference order, $-1$ swaps children).

Every unordered pair of distinct leaves $\{a, b\}$ ($N = \binom{167}{2} = 13{,}861$ pairs total) has a unique lowest common ancestor $u = \operatorname{lca}_L(a, b)$ in $L$ and a unique lowest common ancestor $v = \operatorname{lca}_R(a, b)$ in $R$. Its relative order agrees on both sides ($+1$) or disagrees ($-1$) with sign $s_u t_v$ relative to the reference ordering. Defining the $166 \times 166$ integer matrix

$$H_{u, v} = |A_u \cap C_v|\,|B_u \cap D_v| - |A_u \cap D_v|\,|B_u \cap C_v|,$$

the crossing number of the layout pair $(s, t)$ is exactly $\frac{1}{2}(N - s^\mathsf{T} H t)$, so

$$\operatorname{crt}(T) = \frac{N - G}{2}, \qquad G = \max_{s \in \{\pm 1\}^{166},\; t \in \{\pm 1\}^{166}} s^\mathsf{T} H t.$$

`run.py` builds $H$ by **two independent methods** — (1) directly tallying all $13{,}861$ unordered leaf pairs at their unique LCAs, and (2) evaluating the intersection-cardinality determinant formula above — and asserts all $27{,}556$ entries agree identically.

### 2. Verified Block-Zero Decomposition (No Unchecked Assumptions)

`run.py` contracts $L$ into 13 row clades and $R$ into 13 column clades, asserts every row clade and column clade share at most one leaf, and partitions internal nodes into $\mathrm{top}_L$ ($12$ splits), $\mathrm{graft}_L$ ($154$ splits), $\mathrm{top}_R$ ($12$ splits), and $\mathrm{graft}_R$ ($154$ splits). It then **explicitly asserts that every single one of the $154 \times 154 = 23{,}716$ graft–graft entries $H_{p,q}$ ($p \in \mathrm{graft}_L$, $q \in \mathrm{graft}_R$) equals zero**:

$$H = \begin{pmatrix} A & B \\ C & 0 \end{pmatrix}, \qquad s = (x, p), \qquad t = (y, q).$$

Because the lower-right block vanishes identically, for any fixed top-sign pair $(x, y) \in \{\pm 1\}^{12} \times \{\pm 1\}^{12}$ the graft signs $p \in \{\pm 1\}^{154}$ and $q \in \{\pm 1\}^{154}$ decouple completely and optimize independently to

$$\max_{p, q} (x, p)^\mathsf{T} H (y, q) = x^\mathsf{T} A y + \|x^\mathsf{T} B\|_1 + \|C y\|_1.$$

`run.py` exhaustively evaluates **all** $2^{12} \times 2^{12} = 16{,}777{,}216$ top-sign pairs $(x, y)$ (without dividing out global sign reversal), traversing all $2^{12} = 4{,}096$ right top-sign masks in a verified bijective Gray-code order (asserting single-bit transitions and cross-checking the incremental dot-product accumulator directly against $x^\mathsf{T} A y_{\text{last}}$ on every outer row $x$), proving:

- **Maximum signed agreement:** $G = 503$ across all $2^{332}$ layout pairs;
- **Exact minimum crossing number:** $\operatorname{crt}(T) = (13{,}861 - 503) / 2 = \mathbf{6{,}679}$;
- **Tightness:** exactly $212$ of the $16{,}777{,}216$ top-sign pairs ($0.00126\%$; $106$ modulo global sign reversal) attain $G = 503$, corresponding to exactly **$71{,}955{,}264{,}783{,}462{,}826{,}060{,}168{,}560{,}640$** attaining complete ordered layout pairs out of $2^{332}$.

### 3. Self-Tests, Constructive Attainment Check, and Independent C++ Audit

Before computing the $n = 167$ result, `run.py` executes two mandatory self-tests:
1. **Definition-level 6-leaf double enumeration (`crt = 3`):** On a $2 \times 3$ 6-leaf tanglegram, directly enumerates all $2^5 \times 2^5 = 1{,}024$ ordered layout pairs and verifies exact agreement between brute-force inversion counting, full $H$-matrix enumeration, and the block-zero decomposition.
2. **Published 8-leaf control (`crt = 9`):** Verifies the exact $H$-matrix evaluator and the direct $\min_{\pi_L} \sum_{v \in R} \min(x_v, a_v b_v - x_v)$ formula over all $2^7 = 128$ left layouts reproduce $\gamma(8) = 9$ (Billey–Konvalinka–Matsen 2017).

After proving $\operatorname{crt}(T) \ge 6{,}679$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 503$, materializes the two 167-leaf linear leaf orders $(\pi_L, \pi_R)$, verifies every clade of $L$ and $R$ is a contiguous interval of $\pi_L$ and $\pi_R$, and directly recounts all $\binom{167}{2} = 13{,}861$ pairs to assert `inversions(pi_L, pi_R) == 6679`.

Separately offline, a zero-assumption C++20 auditor parsed `left_newick`, `right_newick`, `attaining_pi_L`, and `attaining_pi_R` directly from Docker stdout line 1, verified all rooted binary tree axioms on `{0..166}`, rebuilt $H$ by direct pair enumeration, confirmed all $23{,}716$ graft–graft zeros, exhaustively evaluated all $16{,}777{,}216$ top-sign pairs via direct non-Gray sign products and arbitrary-precision integer accumulation, verified clade contiguity, and directly recounted `inversions == 6679`, matching every output field bit-for-bit (`maxG = 503`, `exact_crt = 6679`, `top_ties = 212`, `total_min_layouts = 71955264783462826060168560640`).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `3.80 s` / `5.52 s` across two consecutive standalone runs (inner `getrusage`: **3.794 s** wall, **3.368 s** user CPU, **0.034 s** sys CPU)
- **Peak RSS:** `15,896 KiB` (**15.52 MiB**)
- **Stdout:** `3,623 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["6679", "6679"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`json`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
