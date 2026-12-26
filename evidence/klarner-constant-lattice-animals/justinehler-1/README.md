# Certified Lower Bound for Klarner's Constant via Sparse Two-Sided Segment Transfer and Canonical Half-Plane Lenses

## Result

Let $A(n)$ be the number of fixed polyominoes (edge-connected sets of $n$ unit squares in $\mathbb{Z}^2$, up to translation), and let $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ be Klarner's constant. Using pure exact integer and rational arithmetic (`int`, `fractions.Fraction`, and exact `int64`/`uint64` NumPy integer kernels, with zero floating-point operations anywhere in the certificate), `run.py` certifies the strict lower bound

$$\lambda \ge L = 4.002531820075 = \frac{160101272803}{40000000000},$$

paired with the published upper bound $U = 4.5238$ (Vuong Bui, arXiv:2511.00461, 2026). The certified enclosure in `claim.json` is

$$\lambda \in \left[4.002531820075,\; 4.5238\right].$$

Compared against the width-27 twisted-cylinder baseline $C = 4.00253176$ (Barequet–Rote–Shalah 2016; Shalah thesis, Sec. 3.2.4), this increases the certified positive gap $L - C$ from $4.5478 \times 10^{-8}$ in PR `#971` (`mrcoven94-17`, $L = 4.002531805478$) to **$6.0075 \times 10^{-8}$** — a **$+32.10\%$ improvement** over the tightest open lower-bound PR and a strict improvement over the catalog baseline ($4.00253$).

## Dependencies and Attribution

- **Barequet, Rote, and Shalah (2015/2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29–30)** for the external width-27 twisted-cylinder lower bound $\limsup_{n \to \infty} c_n^{1/n} \ge C = 4.00253176$.
- **Vuong Bui (2026, arXiv:2511.00461)** for the published upper endpoint $U = 4.5238$.
- **PR `#478` (`mrcoven94-2`), PR `#503` (`Nyovelt-1`), and PR `#971` (`mrcoven94-17`)** (and its predecessors `#961`, `#959`, `#951`, `#950`, `#947`, `#938`, `#920`) for the lifted-cylinder short-change segment transfer, lens descent, connected bridge fillings, and independent-set conflict framework.
- **PR `#400` (`TheBeems-2`)** for the packed 4-bit frontier geometry representation used in `geometry(H)`.

### New Contributions

1. **Two-sided sparse row-transfer segment bound with exact early-end / long-tail split (~380× smaller $B_0$):** Instead of bounding the first and last blocks of a multi-block segment externally by $T(37)^2 \cdot M_{\text{wired}}$ (giving $B_0 \approx 1.86 \times 10^{13}$ in `#971`), we:
   - sum over all $2^{14 - i - 1}$ sparse low-window occupancy patterns $S_{\text{low}}$ of the first block (each wired into a single component in `row_graph(14)`) with exact prefix sum $z_0^{|S_{\text{low}}|} (1 + z_0)^{r_g} / (1 - z_0)$, and
   - scan the first $14 - i$ sites of the last block inside `row_graph(14)` itself, splitting the stopping payment linearly into early ends (`left != 0` at $k > 0$, weight $1$, allowing remaining old components of the penultimate block to connect into the suffix after the segment) and long tails ($k = 0$, weight $(1 + z_0)^{r_d} / (1 - z_0)$).
   This produces an exact factorized segment bound $B_0(g, d) = E(g) \cdot B_{\text{out}}(d)$ with $B_{\text{out}}(1) \approx 4.89 \times 10^{10}$ (down $\sim 380\times$ from $1.86 \times 10^{13}$), certified via pure integer supersolution verification $T_{\text{up}}(x) \le x$ for both linear components (`M_e`, `M_l`).
2. **Canonical half-plane $H^+$ conflict normalization and general-column `bridges_general` DP:** Using the exact equivalence $(s, u) \text{ is a conflict} \iff (s + f(u), -u) \text{ is a conflict}$, every nonzero displacement is normalized into $H^+ = \{(x, y) : x > 0 \text{ or } (x = 0 \text{ and } y > 0)\}$. This merges the redundant $(0, \pm y)$ pairs into single canonical types $(0, y)$ and unlocks interior splits $u = (i, j)$ with $i < 0$ or $i > x$ whenever $\max x - \min x \le 26$ (preserving injectivity of $f(x, y) = x + 27y$). Vertical and diagonal lenses such as $(0, 4)$ expand from 1-column straight lines into full 2D lenses, evaluated exactly by `bridges_general(H=9)` with exact `_END` accumulation past column $x$.
3. **Per-gap offset propagation and exact all-span last-27-bit window filtering:** Tracking `offsets_by_d[v][d]` separately for each originating short gap $d \in \{1, \dots, 13\}$, we apply exact window-length shortening $b(r) = \max(\lfloor 0.3 n \rfloor, h'_v - r + 1)$ across *all* witness spans (removing `#971`'s $n \ge 84$ cutoff and $n/2$ cap) and evaluate the exact sum over outgoing gaps $g \in \{1, \dots, 27\}$ including forced-empty and forced-occupied sites inside the final 27 positions (`exact_filtered_tail_scaled`), using exact common-denominator integer tables.
4. **Refined lens table:** Adding $(11, 2)$ (cap $2$), removing $(8, 4)$, and tuning $(1, 3)$ to cap $21$ boosts $B_{(13, 0)}$ by $+41\%$ ($1.271 \times 10^{-4} \to 1.792 \times 10^{-4}$) and $B_{(12, \pm 1)}$ by $+53\%$ ($4.733 \times 10^{-4} \to 7.256 \times 10^{-4}$), cutting $T_*$ from $9.195 \times 10^8$ down to $6.958 \times 10^8$ and $N$ from $9.206 \times 10^8$ down to $6.969 \times 10^8$.

## Proof Summary

### 1. Lifted Cylinder Sets and Segments Without Short Changes

Project $\mathbb{Z}^2 \to \mathbb{Z}$ by $f(x, y) = x + 27y$. Every connected $n$-element subset $S \subset \mathbb{Z}$ (edges $\pm 1, \pm 27$, $\min S = 0$) lifts canonically via deterministic BFS from $0$ in step order $(-27, -1, +1, +27)$ to a connected plane animal $\tilde{S} \subset \mathbb{Z}^2$ with unique site $P_s$ over each $s \in S$ and $f(\tilde{S}) = S$.

A consecutive pair $(s, s + d)$ of occupied projections with $P_s$ and $P_{s+d}$ at different $y$-coordinates is a *change* ($1 \le d \le 27$), and a *short change* if $d \le 13$. A *segment* is a nonempty consecutive run of occupied projections containing no internal short change. Fix $R = 3.91975 = 15679/4000 < C$ and $z_0 = 1/R$.

Partition a segment into maximal blocks of equal lifted height. Consecutive blocks have gap $14 + i$ ($i \in \{0, \dots, 13\}$); since $28 > 27$, no vertical edge crosses two such gaps, so edges between consecutive blocks join equal formal columns $c = s - 27j$ of adjacent rows. Let $g, d \in \{1, \dots, 27\}$ be the incoming and outgoing gaps flanking the segment ($1$ if absent), $r_g = \max(0, 26 - g)$, $r_d = \max(0, 26 - d)$, and $E(g) = (1 + z_0)^{-\min(25, g - 1)} = (1 + z_0)^{r_g - 25}$.

- **Single-block segment $[p, q]$:** Any vacancy in $[p + 27 - g, q - 27 + d]$ would force a vertical edge with both endpoints in $[p, q]$ (equal height, contradiction). Hence at most $r_g + r_d$ interior bits are free, giving weight at most
  $$T(r_g + r_d) = \frac{z_0}{1 - z_0}(1 + z_0)^{r_g + r_d}.$$
- **Multi-block segment ($\ge 2$ blocks):**
  - *First block $[p, q]$ followed by gap $14 + i$:* Let $r = 13 - i$ and let $S_{\text{low}} \subseteq \{0, \dots, r\}$ ($0 \in S_{\text{low}}$) record occupancy on $[q - r, q]$. Any vertical edge into the second block originates in $[q - r, q]$. Contracting the prefix through the first block wires $S_{\text{low}}$ into a single component (`low_wired[i][S_low]`). If $p \in [q - r, q]$, the block weight is $z_0^{|S_{\text{low}}|}$. If $m = (q - r) - p \ge 1$, every position in $[p + 27 - g, q - r]$ is forced occupied, leaving at most $r_g$ free bits in $[p + 1, q - r - 1]$. Summing $m = 0$ and $m \ge 1$ gives the exact identity
    $$z_0^{|S_{\text{low}}|}\left(1 + \sum_{m=1}^{r_g+1} z_0 (1 + z_0)^{m - 1} + \sum_{m = r_g + 2}^{\infty} z_0 (1 + z_0)^{r_g} z_0^{m - 1 - r_g}\right) = z_0^{|S_{\text{low}}|} \frac{(1 + z_0)^{r_g}}{1 - z_0}.$$
  - *Intermediate and last blocks:* After skipping $i$ old positions of the previous row, `row_graph(14)` scans up to $14 - i$ positions of the last block $[p', q']$ from layer $k = 14 - i$ down to $k = 0$. During this scan, any old site dropped at step $k$ has its $+27$ neighbor at the current column and cannot reach strictly further right, so survival checks remain valid. If the last block ends early at $k > 0$, remaining old components could still connect into the suffix after the segment (starting at $q' + d$), so we permit an early end (weight $1$) on *every* state with `left != 0` (`left_pos`). If the last block reaches $k = 0$, all old sites of the penultimate block are exhausted; summing over $m \ge 0$ additional positions in $[p' + 14 - i, q']$ with forced-occupied interval $[p' + 14 - i, q' - 27 + d]$ gives tail weight at most $(1 + z_0)^{r_d} / (1 - z_0)$.

By linearity of the nonnegative affine transfer operator in `row_graph(14)`, certifying exact integer supersolutions $T_{\text{up}}(x) \le x$ separately for the early-end stopping vector (`M_e`) and the long-tail stopping vector (`M_l`) yields the exact factorized segment bound
$$B_0(g, d) \le E(g) \cdot B_{\text{out}}(d), \qquad B_{\text{out}}(d) = \frac{(1 + z_0)^{25}}{1 - z_0}\Big(M_e + (1 + z_0)^{r_d}(M_l + z_0)\Big).$$

### 2. Canonical Half-Plane Conflict Descent and Connected Fillings

A pair $(s, v)$ is a *conflict* if $s, s + f(v) \in S$ and $P_{s + f(v)} \ne P_s + v$. Since $P_{s + f(v)} \ne P_s + v \iff P_s \ne P_{s + f(v)} + (-v)$, every conflict has a unique canonical representative in $H^+ = \{(x, y) : x > 0 \text{ or } (x = 0, y > 0)\}$ via `canon(dx, dy)`.

Our lens table lists 56 positive pairs $(x, y)$ (representing $95$ reached canonical types $v \in H^+$) in a strict topological order `<` with budgets `cap`. For each $v$, the interior set $D(v)$ consists of points $u = (i, j) \in [-\text{pad}, x + \text{pad}] \times [-\lfloor(8-y)/2\rfloor, 8 - \lfloor(8-y)/2\rfloor] \setminus \{0, v\}$ ($\text{pad} = \min(6, \lfloor(26 - x)/2\rfloor)$, ensuring $x$-span $\le 26$ and explicit injectivity of $f$ on $D(v) \cup \{0, v\}$) whose canonical children `canon(u)` and `canon(v - u)` both precede $v$ and satisfy the `cap` inequalities.

Starting from any short change $(t, (d, 0))$ ($1 \le d \le 13$), repeatedly replacing $(s, v)$ by the first occupied split $u \in D(v)$ into its canonical child conflict terminates at a *witness* $(s, v)$ whose interior projections $s + f(D(v))$ are completely empty in $S$. Reverse-order propagation records the exact superset `offsets_by_d[v][d]` of possible offsets $r = t - s$ reachable from initial gap $d$.

For each canonical type $v = (x, y)$, `bridges_general(H=9)` computes an exact rational lower bound $B_v > 0$ on $\sum_F L^{-|F \setminus \{0\}|}$ over all connected plane subsets $F \subseteq D(v) \cup \{0, v\}$ containing $\{0, v\}$. At each column $i \le 0$, re-seeding the empty state $a[0] = S$ counts every leftmost starting column $i \in [\min_x, 0]$ once; past column $x$, `_END` transitions accumulate into `total_ended`; at column $\max_x$, all surviving single-component states are added. Every cell weight rounds down using $500000 / 2001266 \le 1 / L$.

### 3. Per-Gap Window Coding, Independent Fillings, and Divergence

Greedily select the first uncovered short change $t$ (gap $d$), descend to its witness $(s, v)$ with offset $r = t - s \in O_{v, d}$, and cover a window $[t, t + b - 1]$ of length $b \ge h'_v - r + 1$ (where $h'_v = \max O_v$), guaranteeing that no witness $(s, v)$ is selected twice. For each $(v, d)$, we scan offsets $r \in O_{v, d}$ in increasing order, choosing the minimum-weight split between individually coded offsets (filtering out contradictions with $D(v)$ and $\{0, f(v)\}$ and computing the exact outgoing-gap sum over all $g \in \{1, \dots, 27\}$ including the final 27 bits via `exact_filtered_tail_scaled`) and a shared tail window of length $b \ge \max(\lfloor 0.3 n_v \rfloor, h'_v - r + 1)$.

Charge $E(g)$ to the window emitting outgoing gap $g$, and $B_{\text{out}}(d)$ to the window receiving short gap $d$. An empty final segment after the last window incurs at most a single finite constant factor $C_{\text{last}} = \max_v W_{\text{end}}(v) / W_{\text{normal}}(v) \le 16$ over the entire animal, independent of $n$ and the number of windows. Setting $Z_B = \sum_v 1/B_v$, $q_v = 1/(Z_B B_v)$, $a_0 = 501/500$, and integer costs $h_v$ with $a_0^{h_v} \ge W_{\text{normal}}(v) / q_v$, the exact rational check $R^{1000} a_0^{10460} < C^{1000}$ proves that cylinder animals with total window cost $\sum h_v \ge 10.46\, n$ retain $\limsup (c_n^{\text{ret}})^{1/n} \ge C$.

Assign decoding weights $w_v = h_v / (T_* B_v)$ ($T_* = \sum_v h_v / B_v$, $\sum_v w_v = 1$). Two witnesses with $|s_1 - s_2| > \text{conflict\_dist} = 224$ have disjoint filling projection intervals, so simultaneous fillings produce pairwise disjoint cells and double precisely the projections $s + f(v)$ of the filled witnesses. Decoding in increasing order of doubled projection uniquely identifies each base cell over $s = t' - f(v)$ and removes $P_s + v$ and all cells projecting into $s + f(D(v))$, recovering $\tilde{S}$ uniquely for each fixed type sequence.

With `rate` $= \max_v \lceil h_v / \text{sep}_v \rceil = 1050$ and `budget` $= (\text{conflict\_dist} + 2\cdot \text{radius})\cdot \text{rate} + \max_v h_v = 1035918$, `run.py` verifies `budget * 670 < T_*` ($T_* \le 695771920$) and sets $N = 696900757$, proving $1/(N - \max h_v) < 669 / (670 T_*)$ so every inserted window multiplies the independent-set sum by at least $(1 + 1/N)^{h_v}$. Finally, `run.py` verifies in exact rational arithmetic
$$\left(\frac{L}{C}\right)^{1000} < \left(1 + \frac{1}{N}\right)^{10460},$$
so $\sum_{m=1}^{\infty} A(m) L^{-m} = \infty$ and hence $\lambda \ge L = 4.002531820075$.

## Independent Self-Checks and Verification

Before certifying the main bound, `run.py` executes four independent exact finite checks (all raising `RuntimeError` on failure; `python3 -O` is rejected at startup):
1. Brute-force verification of `bridges_general(H=9)` against exhaustive connected-subset enumeration on three grids containing negative-$x$, overshoot-$x$, and $x = 0$ columns.
2. Brute-force verification of `exact_filtered_tail_scaled` against exhaustive enumeration of all $2^{m-1}$ bitstrings on multiple $(m, E, O)$ instances.
3. Brute-force verification of the exact two-sided sparse `row_graph` bound (`M_e`, `M_l`, `left_pos` early ends) against all connected width-5 cylinder animals through size $n = 7$.
4. Explicit verification of canonical $H^+$ conflict equivalence and doubled-projection reconstruction on width-27 wrapped cylinder animals with both single and simultaneous non-conflicting witnesses using negative-$x$ filling cells.

### Reproducing

```bash
python3 -I tools/biology_evidence_check.py --author justinehler --problem klarner-constant-lattice-animals \
  evidence/klarner-constant-lattice-animals/justinehler-1/run.py \
  evidence/klarner-constant-lattice-animals/justinehler-1/claim.json \
  evidence/klarner-constant-lattice-animals/justinehler-1/README.md

tools/biology_run.sh evidence/klarner-constant-lattice-animals/justinehler-1 \
  problems/klarner-constant-lattice-animals.json
```

In the official isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`, 1 CPU, 2 GiB RAM, no network), `run.py` completes in ~13 seconds with peak memory ~132 MiB and prints `{"interval": ["4.002531820075", "4.5238"]}`.
