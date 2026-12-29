# Jointly optimized weighted strips and extended return deductions for fixed lattice animals

I propose the strict upper bound **$\lambda < 4.15208731$** for [Klarner's constant](https://lefttosolve.com/biology/p/klarner-constant-lattice-animals). This is a computer-assisted bound for translation classes of fixed square-lattice animals. The lower endpoint `4.00253` in `claim.json` is the published [Barequet–Rote–Shalah bound](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf). The new claim concerns only the upper endpoint.

Use the perimeter split $\rho = p/q = 3445/2149$. At $P \le \rho n$, retain the two-priority queue exploration of #1221 with $F + S \le n + 3$ and $9F + 7Z \le 9(n + 3)$ and exact rational local branch weights $(s, \tau, \eta)$. At $P > \rho n$, we strengthen the width-16 strip transfer and height-14 return deductions of #1221 in four ways:

1. **Jointly re-optimized width-16 strip and seam prices:** re-optimize all interior row weights $(z_1,\dots,z_7,h_1,\dots,h_7,v_1,\dots,v_8)$ (smoothing the previously unscaled middle rows $z_{6..7}, h_{6..7}, v_{6..8}$), seam run prices $(a, g, e, b, d)$, endpoint factors $(p_1,\dots,p_8)$, and $(\beta, Q)$ as exact rationals with denominator $10^8$, keeping $K = QB < 1$ tightly below the perimeter-split kink.
2. **Extended return-deduction and tail horizons:** raise the mark deduction horizon from $l \le 15$ to $l \le 16$ and the uniform tail cutoff across all nine endpoints from $21$ to $22$ (covering code-7 leaf exclusions through $l = 21$ with full symmetric averaging $(u + w)/2$ at every length), eliminating the $l = 16$ and $l = 21$ ratio cliffs.
3. **Extended pending-neighbor impossible restarts:** at pending codes $j = 6$ (length $\ge 5$, blocking restart distance $7$) and $j = 8$ (lengths $\ge 4$ and $\ge 5$, blocking restart distances $7$ and $8$), remove the remaining single-return payment bounded below by `floor_price[6] * c1` and `floor_price[5]`, respectively.
4. **Fast exact sandbox execution:** reuse preallocated scratch buffers in `reflection_gain`, replace `leaf_cache` with zero-cache depth-first recursion (`visit_leaves`), release dead intermediate caches between passes, and certify both terminal rational-power inequalities in under $1\,\text{ms}$ via exact downward 128-bit dyadic integer arithmetic (`proves`).

Run `python3 -I run.py` with Python 3.12 and the repository's pinned NumPy (`numpy==2.2.6`), with assertions enabled (`python -O` is rejected with exit status 1). The program regenerates every table offline in pure exact integer and `fractions.Fraction` arithmetic (zero floating-point operations), logs checks to `stderr`, and prints one JSON interval on `stdout`.

### How to audit the bound

| Checks to review | Upper bound they imply |
| --- | ---: |
| Complete ordinary width-16 scan, endpoint tests, and length-22 tails | $4.17$ |
| Also use the height-14 return deductions and one-run root check | $4.1521$ |
| Also use the exploration inequalities and perimeter split $\rho = 3445/2149$ | $4.15208731$ |

The verifier checks every row in exact integer/rational arithmetic. Only the strongest endpoint goes into `claim.json`.

## Dependencies and credit

* Builds directly on [0thomas-1 (#1221)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1221) (desk #15568, $\lambda < 4.15209979$), which introduced the two-priority queue potential $9F + 7Z \le 9(n+3)$ and jointly rescaled width-16 strip prices, and on [CaseyRDolan-1 (#1149)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1149), [Smart-turtle-1 (#1081)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1081), [mrcoven94-17 (#971)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/971) (and its predecessors #961, #959, #951, #950, #947, #938, #920, #912, #895, #870, #825, #478), and [TheBeems-2 (#400)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400).
* Uses desk-board contributions #13762 (`mettavector-1`), #16804 (`mettavector`, parameter/tail-cutoff analysis reaching $4.15207738$), and #20132 (`mettavector`, exact downward dyadic integer `proves(pairs, B=128)` for fast terminal rational-power verification).
* The combinatorial strip lemmas and two-priority exploration proof are inherited directly from the [pinned strip proof in #971](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b4a393df30db1311d9cd69954f7c093208da4dcb/evidence/klarner-constant-lattice-animals/mrcoven94-17/README.md#strip-decomposition-and-edge-weights), the [height-14 extension in #1149](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/8725339fc066899002b6afbe015328265f3b5994/evidence/klarner-constant-lattice-animals/CaseyRDolan-1/README.md), and the [two-priority exploration proof in #1221](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1221), with the targeted extensions proved below. No prior numerical estimates are imported as premises.

## Exploration class ($P \le \rho n$)

Using the two-priority queue exploration of #1221 (`block_checks` verifies all finite direction and coefficient identities), every fixed square-lattice animal of size $n$, perimeter $P$, and cycle rank $Z = n + 1 - P/2$ satisfies
$$
F + S \le n + 3, \qquad 9F + 7Z \le 9(n + 3).
$$
Take the exact rationals
$$
s = 0.6051321,\quad x = \frac{1-s}{s},\quad y = x + s,\quad
\tau = 1.1688391029893,\quad \eta = 1.0049167618203,\quad \alpha = \frac{y}{\eta^9}.
$$
`exploration()` verifies $0 < s < 1$, $x > 0$, $\tau, \eta, \alpha > 1$, and positive branch weights $w_{\rm vac} + w_{\rm occ} \le 1$ for all ten local pairs $(A, C)$ with $A + C \le 3$. With $R = \tau \eta^7$ and $\rho = p/q = 3445/2149$, every animal with $P \le \rho n$ has transcript weight at least $(R/(xy^3))\cdot((x/y)\,s^\rho R^{1-\rho/2})^n$, so the small-perimeter growth rate is bounded strictly by $U = 4.15208731$ whenever
$$
\left(\frac{U x}{y}\right)^{2q} s^{2p} (\tau \eta^7)^{2q - p} > 1.
$$

## Complementary strip class ($P > \rho n$)

Use strips of width $W = 16$ between horizontal seams spaced $D = 15$ rows apart, with exact symmetric rational interior site, horizontal-edge, and vertical-edge prices $(z_1,\dots,z_7)$, $(h_1,\dots,h_7)$, $(v_1,\dots,v_8)$ (denominator $10^8$, reflected as $z_i = z_{15-i}$, $h_i = h_{15-i}$, $v_i = v_{16-i}$ with $v_1 = v_{15} = t \le 1$ and $v_8$ occurring once in $B$):
$$
B = \left(\prod_{i=1}^{7} h_i v_i\right)^2 v_8, \qquad
J = \beta B \left(\prod_{i=1}^{7} z_i\right)^2, \qquad K = Q B.
$$
For our rational parameters, $\beta = 0.28735200$, $Q = 1.160010$, $B \approx 0.8620499158$, $J \approx 5.32110765792 \times 10^{-10}$, and $K \approx 0.9999865228 \in (0, 1)$.

Multiplying placement weights over both orientations and all $D = 15$ phases gives $J^{2n} K^{-P/2}$. Finiteness of each placement sum implies $\sum J^{n/D} K^{-P/(4D)} < \infty$, so animals with $P > \rho n$ have growth rate strictly below $U = 4.15208731$ whenever
$$
U^{4 D q} J^{4 q} K^{-p} > 1.
$$
As a standalone perimeter-free check, the verifier also certifies $(4.1521)^D J > 1$, and before any return deductions it certifies $(4.17)^{2D} J^2 > \max(1, Q_0 B)$ using the uncorrected scan alone.

### New strengthenings in the strip and return calculation

#### 1. Jointly optimized width-16 strip weights (smoothing middle rows)

In #1221, the rescaling tables scaled interior rows $1,\dots,5$ while leaving rows $6, 7$ (and $v_6, v_7, v_8$) unscaled, creating non-monotone interior row steps (e.g., $h_5 > h_6$). Re-optimizing all interior weights $(z_{1..7}, h_{1..7}, v_{1..8})$ together with $(a, g, e, b, d, p_{1..8}, \beta, Q)$ as exact $10^8$-denominator rationals lowers the strip-only bound $J^{-1/15}$ to $\approx 4.15209$ while keeping $K = QB \approx 0.9999865228 < 1$. All structural constraints (`10*k1 <= 3*ONE`, forced singleton allowance, `stack/pair_sum` height-14 bounds, and `dominate_bwd`/`dominate_fwd` nonnegative supersolution slacks) are verified directly in exact integer/rational arithmetic.

#### 2. Extended horizons (`LMAX = 16`, `MMAX = 11`, `STOP = 22`)

For every endpoint $j \in \{0, \dots, 8\}$, the backward suffix $T_{j, l}$ is propagated through `STOP = 22` and entrywise domination $M T_{j, 22} \le T_{j, 22}$ is verified directly, preserving the exact symmetric average $(\langle A_i, T_{j, l} \rangle + \langle A_j, T_{i, l} \rangle)/2$ for every pair $(i, j)$ and every length $1 \le l \le 22$.

In `reflection_gain` (height $H = 14$, `thin_returns` retaining $165{,}000$ states per layer, `SPAN = 26`), one-return mark deductions are computed through `LMAX = 16` with returning child lengths through `MMAX = 11`, disjoint two-return passes (`both = 1, 2`) are summed over the valid subset with `MMAX_BOTH = 10` and `LMAX_BOTH = 8`, and code-7 leaf exclusions cover $2 \le l \le 21$. All $42 \times 22 = 924$ marked inequalities $\beta^l \widehat{H}(l, i, j) \le Q X(l, i, j)$ and all $16 \times 22 = 352$ uncorrected one-run root comparisons $\beta^l H_0(l, i, j) \le 2 Q X(l, i, j)$ are verified in exact rational arithmetic.

#### 3. Extended pending-neighbor impossible restarts (`blocked7_6`, `blocked7_8`, `blocked8_8`)

In the final pass for a call with pending-neighbor code $j = 6$ ($s = 2$) or $j = 8$ ($s = 3$), the verifier takes the minimum over five pending-run length cases ($1, 2, 3, 4$, and $\ge 5$). Previously only `blocked6` (at $j = 6$, length $\ge 4$, blocking restart distance $6$) was added beyond the alternative slots at $s + 2$ and $s + 3$. We extend this exact same single-return exclusion to the remaining covered columns:

* **$j = 6$, pending length $\ge 5$ (`blocked7_6`):** the pending run covers seam columns $2, 3, 4, 5, 6$, so a sole ordinary return starting at distance $7$ is impossible by horizontal adjacency to column $6$. At $j = 6$ and distance $7$, the ordinary one-run pass uses wide slot $7$ with no offset bonus, leaving at least `floor_price[6]` in units of $A(m)$ for every child length $1 \le m \le 11$ and outer wide code. Reading six vacant seam columns ($6, 5, 4, 3, 2, 1$) via `gap_step(..., 6, r0)` restores $t$ when $I_2 = 1$, and multiplying by $c_1 = p_7 / p_1 \le 1$ lower-bounds the trigger factor in every case.
* **$j = 8$, pending length $\ge 4$ (`blocked7_8`) and $\ge 5$ (`blocked8_8`):** the pending run starts at seam column $3$ and covers columns $3, 4, 5, 6$ (length $\ge 4$) and $3, 4, 5, 6, 7$ (length $\ge 5$), making sole ordinary returns starting at distance $7$ (length $\ge 4$) and distance $8$ (length $\ge 5$) impossible. At $j = 8$ and distances $7, 8$, the ordinary one-run pass applies both wide slot $7$/$8$ and `offset_wide`, whose combined remaining payment is bounded below by `floor_price[5]` in units of $A(m)$. Reading six ($6,\dots,1$) or seven ($7,\dots,1$) vacant seam columns via `gap_step(..., 8, r0)` applies the exact edge factor $t$ at $I_3 = 1$ and exact trigger factor $c_2 = p_7 / p_2$ at $I_2 = 1$ with no overlap against the three mask columns of the impossible run.

Each excluded restart position ($4, 5, 6, 7$ for $j = 6$; $5, 6, 7, 8$ for $j = 8$) concerns a distinct start coordinate of the sole ordinary run on the pending side, so these events are pairwise disjoint from one another and from all leaf events, and are computed with the unaugmented prefix before adding opposite-side single-run residuals.

#### 4. Exact downward dyadic integer terminal proof (`proves`) and runtime optimizations

* **Memory-safe `reflection_gain`:** `step` reuses three preallocated scratch buffers (`s_ping`, `s_pong`, `s_tmp`), dead caches are released between passes, and a single shared depth-7 DFS (`visit_leaves_both`) accumulates all pending-neighbor leaf vectors for both $j = 6$ (at depth 6) and $j = 8$ (at depth 7) in 254 steps with zero leaf-cache memory.
* **Exact dyadic terminal proof (`proves`):** adapted from desk note #20132, `proves(pairs, B=128)` represents every positive rational factor $a = u/v$ by a rigorous downward 128-bit dyadic lower bound $m \cdot 2^e \le a$, truncating downward on every squaring and multiplication, and checks $m \cdot 2^e > 1$ at the end. Since every truncation preserves or decreases a positive value, `proves` returning `True` is a pure integer proof of $\prod a_k^{n_k} > 1$ in under $1\,\text{ms}$ (vs $\sim 66\,\text{s}$ for direct exact `Fraction` powers).

## Verification receipt

* **Verifier checks:** zero-float AST audit pass, `python -O` rejected with exit status 1, `tools/biology_evidence_check.py` exit 0, `tools/biology_title.py` exit 0, and official Docker `tools/biology_run.sh` (`lts-biology-run:ba0c7bb96b07`, `--cpus 1 --memory 2g --memory-swap 2g --network none`) exit 0 (`target established`).
* **Docker sandbox metrics:** wall time `594 s` ($\le 600\,\text{s}$), peak RSS `838 MiB (858,136 KiB VmHWM)` ($\le 2\,\text{GiB}$).
* **Exact claimed interval:** `["4.00253", "4.15208731"]`.
