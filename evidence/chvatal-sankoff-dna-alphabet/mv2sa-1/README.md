# Certified Upper Bound on the DNA Chvátal–Sankoff Constant: $\gamma_4 < 456/677 \approx 0.673560$

For two independent uniformly random length-$n$ words $X_n, Y_n \in \{A, C, G, T\}^n$, let $L_n = \mathrm{LCS}(X_n, Y_n)$. This certificate proves in exact integer and rational arithmetic that

$$\gamma_4 = \lim_{n \to \infty} \frac{\mathbb{E}[L_n]}{n} < \frac{456}{677} \approx 0.6735598227.$$

`run.py` outputs the closed rational interval `["0", "456/677"]` (the lower endpoint `0` is trivial; the strict upper bound follows from the exact rational Jensen inequality). This strictly improves the previously claimed upper bounds:
- $0.678861544257$ (Kirschenman 2026, 282.7M states),
- $28656/42217 \approx 0.678779$ (`mkahugu-1`, PR #234),
- $677/1000 = 0.6770$ (`evnsnclr-1`, candidate #1883),
- $6743/10000 = 0.6743$ (`woud420-1`, candidate #3025),
- $6737/10000 = 0.6737$ (`woud420-2`, candidate #3266, 8.2M states).

## Method & Improvements over `woud420-2` (#3266)

We build directly on the canonical backtracking, gapped drop-transfer lower-profile invariant, dead-prefix exclusion, and simultaneous $S_4$-relabeling proof framework of `woud420-2` (#3266), `woud420-1` (#3025), `evnsnclr-1` (#1883/#1899), `thatoneguy006` (#1762), and `mkahugu-1` (PR #234), introducing four refinements:

1. **Asymmetric 30-parameter four-letter pattern weights ($c^X_s \ne c^Y_s$).** Because canonical backtracking breaks symmetry between $X$ and $Y$ (preferring $Y$-deletions on score-preserving ties, so $X$-steps require a $1$-drop on $Y$ while $Y$-steps do not), assigning separate positive costs $c^X_0, \dots, c^X_{14}$ to $X$-letters and $c^Y_0, \dots, c^Y_{14}$ to $Y$-letters strictly sharpens the spectral bound. All $15 + 15 + 15^2 = 255$ edge weight categories fit in `uint8` codes `0..254` (with `255` reserved for absent edges), adding zero memory overhead.
2. **Post-omission stationary-mass pruning and regrowth.** After initially growing to $5.5\text{M}$ states, running a missed-edge one-omission pass reveals that roughly half of the states carry negligible stationary mass once drop-transfer omissions are active. Pruning to the highest-mass states and regrowing to $6.8\text{M}$ states packs significantly more effective states into the same memory footprint.
3. **Exact BFS reachability stripping.** After the two-stage drop-transfer projection (missed-edge `allow=1`, then full `allow=2`), `strip_unreachable` computes exact reachability from the anchor root and removes all unreachable states (typically ~30% of rows). `verify_cover` then checks the stripped automaton from scratch as a self-contained closed cover.
4. **Zero-materialization chunked power iteration and streamed enlargement.** Edge weights are looked up in L3-cache chunks rather than materializing an $(n, 12)$ float64 matrix, keeping peak RSS well under the 2 GiB sandbox limit.

## Mathematical Soundness

1. **Canonical path covering (Sections 1–2 of `woud420-2`).** Prepending `000` to both $X_n$ and $Y_n$ raises the LCS to $3 + L_n$. Backtracking from $(n+3, n+3)$ to $(3, 3)$ (preferring $Y$-deletion on score ties, then $X$-deletion, else diagonal match $M$) and truncating at the last $M$-step yields a canonical path with $L_n$ match steps in which every non-$M$ step precedes a future $M$-step. Each state stores up to $H = 9$ letters per arm with $K = 3$ mandatory newest contiguous physical letters and drop bits satisfying $k + D_r \le F(u_r, j)$. Crossing monotonicity, $X$-step drop gate (`q & 1 != 0`), dead-prefix exclusion (`occupied(X) | occupied(Y) != 15` on non-$M$ steps), and drop-transfer subsequence projections (`retained`, keeping cumulative drops unchanged with successive differences in $\{0, 1\}$ under one simultaneous $S_4$ renaming) preserve the invariant by induction.
2. **Asymmetric Jensen bound.** Let $A = 349/100 > 1$, and let $c^X_s, c^Y_s > 0$ satisfy $4 \max_s c^X_s \le 1$ and $4 \max_s c^Y_s \le 1$. Assign weight $c^X_u$ to an $X$-step of four-letter equality pattern $u$, $c^Y_v$ to a $Y$-step of pattern $v$, and $A c^X_u c^Y_v$ to an $M$-step of patterns $(u, v)$. Let $B$ be the resulting weighted transition matrix on the verified closed cover. If a strictly positive integer vector $v$ satisfies $B v < v$ entrywise, then the total weight of paths of any fixed length $\ell$ from the anchor root is at most $C = v_{\mathrm{root}} / \min_i v_i$.
   For every ordered pair $(X_n, Y_n) \in \{0,1,2,3\}^n \times \{0,1,2,3\}^n$, multiplying $4^{-2n} A^{L_n}$ by $\prod_{t=4}^{n+3} (4 c^X_{s(X,t)}) \prod_{t=4}^{n+3} (4 c^Y_{s(Y,t)})$ cancels $4^{-2n}$ and yields the path weight through the last $M$-step times the product of costs over the remaining $b$ suffix letters. Fixing the path fixes both prefixes, and summing the suffix product over all $4^b$ remaining suffixes gives at most $(4 \max(\max_s c^X_s, \max_s c^Y_s))^b \le 1$. Summing over path lengths $0 \le \ell \le 2n$ yields
   $$\mathbb{E}\!\left[A^{L_n} \prod_{t=4}^{n+3} (4 c^X_{s(X,t)}) \prod_{t=4}^{n+3} (4 c^Y_{s(Y,t)})\right] \le (2n+1) C.$$
   Except for the $6$ boundary positions ($t = 4, 5, 6$ in $X$ and $Y$), each $4$-letter window is uniformly distributed on $\{0,1,2,3\}^4$, with pattern $s$ occurring with probability $f_s / 256$. Applying Jensen's inequality ($\log \mathbb{E}[e^Z] \ge \mathbb{E}[Z]$), dividing by $n$, and letting $n \to \infty$ gives
   $$\gamma_4 \log A + \sum_{s=0}^{14} \frac{f_s}{256} \log(4 c^X_s) + \sum_{s=0}^{14} \frac{f_s}{256} \log(4 c^Y_s) \le 0.$$
   For $p/q = 456/677$, every $f_s$ is divisible by $4$, and `certify()` checks in exact arbitrary-precision `Fraction` arithmetic that
   $$A^{64p} \left(\prod_{s=0}^{14} (4 c^X_s)^{f_s/4} (4 c^Y_s)^{f_s/4}\right)^q > 1,$$
   which implies $\gamma_4 < 456/677$.

## Verification & Error Analysis

- `local_checks()` exhaustively checks all $512^2$ crossing recurrences, local backtracking/monotonicity rules, dead-prefix unions, free-prefix masks, two-omission drop-transfer tables, all $24$ $S_4$ permutations on stored words, and all $256$ four-letter pattern multiplicities.
- `verify_cover()` independently re-enumerates all $12$ outgoing transitions from every state in the stripped cover without using any search hash table, verifying exact gates, edge marks, anchor root, and `retained()` drop-transfer projections.
- `certify()` rounds every rational edge weight **upward** to a multiple of $10^{-9}$ (`ceil`), verifies no 64-bit integer overflow (`12 * max(ceil) * 2^31 < 2^63` and `2^31 * 10^9 < 2^63`), verifies $v_i \in [1, 2^{31}]$ and strictly positive integer slack $v_i \cdot 10^9 - \sum_j \lceil 10^9 w_{ij} \rceil v_j > 0$ at every row, and performs the final Jensen power comparison in exact integer arithmetic.

## Prior Work & Attribution

Builds directly on `woud420-2` (#3266), `woud420-1` (#3025), `evnsnclr-1` (#1883/#1899), `thatoneguy006` (#1762), and `mkahugu-1` (PR #234), in the lineage of Dančík–Paterson (1994), Lueker (JACM 2009), and Kirschenman (2026).
