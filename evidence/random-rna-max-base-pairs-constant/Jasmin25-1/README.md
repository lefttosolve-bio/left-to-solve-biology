# Competing noncrossing matchings with outside-closer leaves and a closed product DP

For a uniformly random word of length $n$ on four letters, let $M_n$ be the largest number of disjoint, noncrossing allowed pairs (AU, CG, GU in either order) with at least three interior letters. Superadditivity gives $\beta = \lim_n \mathbb{E}[M_n]/n$. This submission tightens the upper bound on $\beta$; the exact constant remains open.

## Result

The certified interval is
$$
\frac{43}{125} \le \beta < \frac{4025157955061}{10000000000000} = 0.4025157955061.
$$
This strictly improves on:

- **knewberg-1** (desk candidate `#23168`, commit `388a23ac27b5b676ca341be010127deb58bd5b2c`): $1006292436533/2500000000000 = 0.4025169746132$, by $11791071/10000000000000 \approx 1.179 \cdot 10^{-6}$ ($1.69\times$ knewberg-1's own improvement over `#1463`).
- **mcmorrod-web-3** (PR `#1463`, commit `504231fe8bd53a9086744158400910e4be0fd549`): $6491/16126 \approx 0.4025176733226$, by $151408343157/80630000000000000 \approx 1.878 \cdot 10^{-6}$.

All exact scalar amounts in the common denominator $2^{61} \cdot 10^{13} = 23058430092136939520000000000000$:

| Term | Numerator | Change vs knewberg-1 |
| --- | ---: | ---: |
| Gross price | 67572424207147681395209934906 | 0 |
| Interior opener (`bjl` + `both_last` all + partial-tail $k\le 24$) | 1844516924207926681362552980 | +6515282386922189493225094 |
| Earlier interior opener (`L2_new`) | 0 (removed) | -3814711222710788088937984 |
| Outside closers (`slides` all $k=1\dots 109$ + partial-tail $k\le 24$) | 160849787629875498062419404 | +98657935009561381268485384 |
| Outside openers (`L=(), |R|=3`, $k\le 24$) | 453533163106488233768948 | +453533163106488233768948 |
| Shorter leaves (`orig_xq`, `levels=11`) | 4214561822796641183203328 | +121496984847294398464 |
| Outside-closer leaves (`leaf_outR`, $n=3,4,5$) | 17746573032019427430760448 | +17746573032019427430760448 |
| **Total deductions** | **2027781379855724736272705108** | **+119558733865883545631700354** |

The residual subtree cost is $\alpha = 32772321413645978329468614899 / 11529215046068469760000000000000$ and the combined cost bound is $c = 224640118118027681014760250559 / 57646075230342348800000000000000$. The exterior matrix witness (`335,746` inequalities), grammar, retention tables, and auxiliary lower bound $43/125$ (drift 25, minimum 17) are unchanged from `#1463` and `#23168`.

## What changed relative to knewberg-1 (`#23168`)

1. **Removed `L2_new` so outside closers cover all $k = 1 \dots 109$.** In `#23168`, `slide_credit` restricted outside closers to child index $k \ge 8$ solely to avoid colliding with `L2_new` alternative cores (which only paid for $k \le 7$). Removing `L2_new` (saving $3.815 \cdot 10^{24}$) frees outside closers on $k = 1 \dots 7$ as well ($+4.550 \cdot 10^{25}$ from the `all`-tail cases alone, a net gain $> +4.16 \cdot 10^{25}$).
2. **Closed 3,861-pair inductive product DP ($k \le 24$).** Instead of restricting `both_last` and `slides` to cases where all return states of `tails[tA]` accept the competing suffix, `graph()` also collects the `1,168` partial-tail `both_last` cases, the `2,160` partial-tail `slides` cases, and `2,272` `L=(), |R|=3` outside-opener cases (`w` immediately left of `p` pairing with `R[0]` and not `R[2]`, using `alt = w p C R[0]`). All three share a single closed 3,861-pair finite automaton (max depth 8, `p_rise` verified consistent on every pair). `build_product_dp()` counts only child parses with identical return reports $r_1 = r_2$ at every node—exact for $k = 1 \dots 7$ and a valid nonnegative linear-only lower bound for $k = 8 \dots 24$. Partial-tail `both_last` and `slides` blocks are merged into `saving_blocks` and `slide_credit` directly; outside openers use `make_saving_fns(lag=1, mirror=True)` in `wr0_credit` (with denominator $4^{|\text{held}|+4} = 4^7$ for the 7 fixed/fresh letters outside $C$).
3. **Outside-closer leaves (`leaf_outR_credit`, $n \in \{3, 4, 5\}$).** For accepted leaves $B = p\,d_0\dots d_{n-1}\,q$ with no interior dot pairing with $q$ at distance $\ge 3$ and a fresh $y$ immediately right of $q$ compatible with $d_0$, compete against $d_0\,d_1\dots d_{n-1}\,q\,y$ (also required to have no interior dot pairing with $y$ at distance $\ge 3$). Let $u$ be immediately left of $p$ (and $u_2$ immediately left of $u$ for $n = 3$). We require $\neg(P[u] \gg d_{n-1})$, and for $n \le 4$ that $(u, p, d_0\dots d_{n-1}, q)$ is not an accepted `orig_xq` leaf (plus explicitly looping over valid $u_2$ at step $k = 3$ for $n = 3$ so $(u_2, u, p, d_0, d_1, d_2, q)$ is not an accepted `orig_xq` leaf). All 290 $(n=4,5)$ groups and 408 $(n=3)$ groups are verified by walking exact dot transitions.
4. **Deeper shorter-leaf chains and memory cleanup.** `leaf_credit` runs at `levels = 11` (up from `9`). `make_saving_fns` guards `j > KMAX` cleanly and supports `mirror=True` without code duplication. `build_product_dp` clears `p_dots`, `p_end_cnt`, `row_dot`, and `row_call` immediately, `count(False)` runs before `count(True)`, and `p_lin`/`p_rb`/`prod_data` are freed at $k = k_{\text{prod}} + 1$ with `gc.collect()` before `count(True)` and the matrix verification.
5. **Tighter `endpoint` guard.** `endpoint(c)` asserts `bound < rounded < Fraction(1006292436533, 2500000000000)`.

## Pairwise disjointness across all five families

Every family counts non-pure original bases $B$ and their pure-wrapper chains $T_B$ (when $B$ is absent) or competing core `alt` and its pure-wrapper chains $S_B$ (when $B$ is actual):

1. `bjl` + `both_last` (`all` + partial-tail $k \le 24$): unary, $|L| \ge 1$, $|L|+|R| \le 3$, $\exists h \in L$ pairing with $q$, $x = L[-1]$ pairs with $q$; `alt = x C R q` ($L_{\text{alt}} = \emptyset$).
2. `slides` (`all` $k=1\dots 109$ + partial-tail $k \le 24$): unary, $|L| \ge 1$, $|L|+|R| \le 3$, no $h \in L$ pairs with $q$, $x = L[-1]$ pairs with $y$ immediately right of $q$; `alt = x C R q y` ($L_{\text{alt}} = \emptyset$).
3. `w_R0` ($k \le 24$): unary, $L = \emptyset$, $|R| = 3$, $w$ immediately left of $p$ pairs with $R[0]$ and not $R[2]$; `alt = w p C R[0]` ($L_{\text{alt}} = (p,), R_{\text{alt}} = \emptyset$).
4. `leaf_credit` (`orig_xq`): leaf, $n \in \{4,5\}$, rightmost $i < n-3$ with $d_i$ pairing with $q$; `alt = d_i d_{i+1}\dots q$.
5. `leaf_outR`: leaf, $n \in \{3,4,5\}$, no $i < n-3$ with $d_i$ pairing with $q$, $d_0$ pairs with $y$ immediately right of $q$; `alt = d_0\dots q y`.

- **Originals vs. originals:** (1) and (2) differ on $\exists h\in L: P[h]\gg q$; (3) has $|L|=0$; (4) and (5) have 0 children and differ on $\exists i<n-3: P[d_i]\gg q$. Within (1) and (2), `all` and partial-tail cases partition by `ok_m == full`; $y$ and $w$ are fixed by word position; `groups(child, t)` partitions return reports into disjoint masks.
- **Originals vs. alternatives:** Unary and leaf families differ in child count. For (1) and (2) originals ($|L|\ge 1$), (1) and (2) alternatives have $L_{\text{alt}}=\emptyset$; (3) alternatives have $L_{\text{alt}}=(p,)$ followed by $R[1]$, and the grammar check `require(not any((P[p] >> ch) & 1 for ch in R))` guarantees $p$ pairs with neither $R[0]$ (blocking (1)) nor $R[1]$ (blocking (2)). For (3) originals ($L=\emptyset, |R|=3$), (1) alternatives cannot have $|R|=3$ since $|L'|+|R'|\le 3$ with $|L'|\ge 1$; (2) alternatives would require $|L'|=1, p'=w$ pairing with $q'=R[2]$, blocked by $\neg(P[w]\gg R[2])$; (3) alternatives have $|L_{\text{alt}}|=1$. For leaves, (5) alternatives satisfy no $d_i$ pairing with $y$ at distance $\ge 3$ (blocking (4) originals); (5) originals exclude `orig_xq` ancestors at $u$ ($n\le 4$) and $u_2$ ($n=3$) (blocking (4) alternatives) and satisfy $\neg(P[u]\gg d_{n-1})$ (blocking (5) alternatives, whose preceding letter $p'$ pairs with $q'=d_{n-1}$).
- **Alternatives vs. alternatives:** Within unary families (1)–(3), stripping pure wrappers from $S_B$ reaches the first actual child $C$, whose unique actual parent in $A$ is $B$. Since all originals $B$ across (1)–(3) are pairwise disjoint, all $S_B$ are disjoint. Within leaves, (4) alternatives uniquely identify the actual parent ending at $q$ (with rightmost $i$); (5) alternatives uniquely identify $B = (p, q)$ via the letters immediately left of $d_0$ and $y$; a (4) and (5) alternative cannot coincide because $p' < p < d_0 < q < y$ contradicts $B'=(p',y)$ being a leaf.

## Replay and credits

Run `python3 -I run.py` offline with Python 3.12 and NumPy 2.2.6 (no external data files required). Verified with `tools/biology_evidence_check.py` and in the official isolated Docker sandbox `tools/biology_run.sh` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only`, 600 s limit): `exit 0` after `372 s`, `target established`, exact match on `[43/125, 4025157955061/10000000000000]`.

Modified by Jasmin25 with Antigravity (Gemini Helium (XHigh)) from knewberg-1 (`#23168`, commit `388a23ac27b5b676ca341be010127deb58bd5b2c`) and the Apache-2.0 implementation in [mcmorrod-web #1463](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1463). Earlier contributions include arindale `#1433`, leoderuelle `#1424`, brownjasonlee `#1350`, Moishepinto `#1337`, justinehler `#1313`, mcmorrod-web `#1296`, tanaeem-moosa `#1276` and `#1288`, mrcoven94 `#966` and `#1121`, tomduenas `#1039`, and kernl `#139`.
