# Transversal Design $\mathrm{TD}(4, 35)$ Asymptotic Certificate for the Maximum ESS Problem

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell = 1.497514351726,\qquad M = 35,\qquad N = 4M = 140,\qquad B = M^2 = 1225,\qquad K = 64,
$$

$$
n = 28KB = 2195200,\qquad m_* = 1 + \lfloor \ell^{1792} \rfloor,\qquad N_* = m_*^B.
$$

The explicit symmetric integer partnership matrix defined in `run.py` has at least $N_*$ distinct strict local maxima (evolutionarily stable strategies) on the simplex $\Delta_{n-1}$. Thus

$$
1.497514351726 < N_*^{1/n} \le \gamma \le 2.
$$

This strictly improves the certified asymptotic lower bound by **$+0.000000131026$ ($+131.026\text{ ppb}$)** over the #1 record `#736 (mrcoven94-10)` (`1.497514220700`), by **$+0.000000337926$ ($+337.926\text{ ppb}$)** over `#693 (mrcoven94-9)` (`1.497514013800`), and by **$+0.000000847226$ ($+847.226\text{ ppb}$)** over [#637 (`mrcoven94-8`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637) (`1.497513504500`).

## Credits and Lineage

This submission builds directly upon the full lineage of prior records on `max-number-of-ess`: `#736 (mrcoven94-10)`, `#693 (mrcoven94-9)`, [#637 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#627 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#613 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#605 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#592 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), and [#454](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), alongside [#684 (darbybailey-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684), [#445 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445), [#420 (TheBeems-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), `#380` and `#350` by TheBeems, [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272), [#53 (jaykobdetar-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), and `woud420`. The twelve-cell double-adjustment face construction draws on `@brownjasonlee` (desk `#7250` and `#7258`).

Foundational mathematical credit goes to Haigh (1988, 1989), Vickers–Cannings (1988), Bomze (1992), Broom–Cannings–Vickers (1993), and Bomze–Schachinger–Ullrich (2016, 2018) for the maximum ESS problem and partnership-game framework; Kirchhoff (1847) for the Matrix-Tree and Transfer-Current theorems; Austin (1960) and Lewis (1999) for exact complete-multipartite spanning-tree enumeration; and Efron (1965) / Hoggar (1974) for log-concavity preservation and conditional monotonicity.

## Structural Breakthrough: Replacing $S(2, 4, 109)$ with Transversal Design $\mathrm{TD}(4, 35)$

All prior records in the $K=64$ lineage relied on the Steiner system $S(2, 4, 109)$ ($N = 109$, $B = 981$, $R = 108$). We break past the $S(2, 4, 109)$ barrier by moving to the **Transversal Design $\mathrm{TD}(4, 35)$** ($M = 35$, $N = 140$, $B = 1225$, $R = 139$, $K = 64$, `PARTS = 2`, `K_MAX = 20`, `S_MAX = 41`, `J_MAX = 96`), whose underlying pair graph is the complete $4$-partite graph $K_{35,35,35,35}$:

- **Higher global leverage ($B = 1225$ vs. $981$)**: Raising $B/N$ from $9$ to $8.75$ while scaling $B$ by $1.25\times$ increases the net baseline center contribution ($\mathrm{cent\_val} \approx 2.6305$), lowers the fractional auxiliary overhead (`aux_den = 562` vs. `450`), and increases `picks * signs` ($\approx 7.8804$).
- **Exact multipartite Laplacian & Gaussian weights**: The Laplacian $L(K_{35,35,35,35})$ has exact spectrum $0^1, 105^{136}, 140^3$ (spanning-tree count $\tau = 140^2 \cdot 105^{136}$), yielding exact isotropic line-flow variance $X_2 = \tfrac{139}{3675} T_2$ (`DEN_W = 5779200`, `IW = (3675, 139, 139, 139, 139)`) and exact Gaussian baseline $\mathrm{lower\_mass} = \bigl((\mathrm{UP}\cdot C)^{69}\sqrt{\mathrm{UP}\cdot C}\cdot 140 \cdot 105^{68}\bigr)^{-1}$.

Because $K_{35,35,35,35}$ lacks intra-part edges, every analytic, probabilistic, and combinatorial pillar of `#736` must be generalized cleanly without a single floating-point operation:

1. **Exact Real-$\Phi_E$ Decay & Weighted-Matching Peeling (`tails()`, `extra_balance()`)**:
   - On plain lines ($a = 0$), `tails()` proves the exact involution $(z, \operatorname{cyc}(u)) \leftrightarrow (-z, \operatorname{cyc}(-u))$ on all $103{,}680$ $E$-grids, showing $e^{-it}\Phi_E(t, \theta) = \mathbb{E}[\cos(tz)\cos(\langle \theta, u_p \rangle)]$ is real and strictly positive on $|t| \le 0.14$, $\|\theta_g\|_2^2 \le \tfrac{3}{2} D_2$ ($D_2 = \tfrac{53}{10000}$), certifying $c_E = 8.1$ (`c_plain = c(0) + 8.1`) via the universal inequality $\cos X \le 1 - X^2/2 + X^4/24$ and a 2-endpoint convexity check on $[0, \text{cap}]$.
   - For far-pair peeling on $K_{35,35,35,35}$, cross-part pairs $(x \in P_a, y \in P_b)$ extract not only the direct edge ($+1$) and $70$ length-$2$ paths ($+35$), but also $1156$ length-$3$ paths across the $34$ cyclic matchings partitioning $(P_a\setminus\{x\})\times(P_b\setminus\{y\})$, borrowing $\varepsilon_b = c_f/34$ ($c_f = 3$) uniformly from block $(P_a\setminus\{x\}, P_b\setminus\{y\})$ to gain $+\tfrac{34 c_f}{2c_f + 1} D_2$ while pricing the remaining weighted $4$-partite graph exactly via `tau4_weighted(st, W)` (3-line Matrix-Tree cofactor formula on the $4$-vertex quotient Laplacian).
   - `extra_balance()` certifies the 2D mixed rational/integer auxiliary balance (`DIV = 5000`, $b = 177$, $\mathrm{cut} = 0.0046$, $\mathrm{cap} = 350.80\,KB$, $n_0 = 613$, $n_1 = 612$, $\ge 470$ plain lines/part, $\lambda_{\min}(V) \ge 940{,}000$, retention $> 0.99949$ per part, $G^B/10^{384}$ tilted tails).

2. **Four Pure-Integer $\mathrm{TD}(4, 35)$ Forest Lemmas (`certify_td35_lemmas()`)**:
   - **Lemma 1 (Exact 5-State Local CLT Ratios $R_{\mathrm{lo}}[k][k_1][\mathrm{st}]$ and $R_{\mathrm{hi}}[k][\mathrm{st}]$)**: For any component partition of $140$ vertices into a giant $G$ ($|G| \ge 44$) and $k \le 20$ non-giant components, the probability that independent Austin-distributed part-count vectors sum to $(35, 35, 35, 35)$ is bounded below and above relative to $P_{140} = \binom{140}{35,35,35,35}/(27\cdot 4^{137})$ via:
     - exact $1$D Austin convolutions and exact Moon variances $\sigma^2(L)$ for $L = 1..140$;
     - $1$D global cosine decay ($c_{\mathrm{far}} = 0.137$) and 4-tier near Re/Im saddlepoint bounds for $L \ge 14$;
     - exact $S_4$-invariant degree-$5$ cancellation on $H_3 = \{\sum u_a = 0\}$ for $L = 1..13$ (where $e_3$ and $e_5$ share the same sign and $|e_5| r_0^2 \le 60|e_3|$, cancelling the $r^5$ phase term identically) coupled with the Cauchy–Schwarz $8$th-moment bound $\mathbb{E}[\langle \hat u, Y \rangle^8] \le \mathbb{E}[\|Y\|_2^8]$ and 4th-order alternating Taylor slab verification on $[0, r_0^2]$ ($r_0 = 0.88$);
     - Voronoi/Bessel-$I_0$ 3D shell integration over $27$ radial shells on $[0, 2.20]$ plus far tail ($r \ge 2.20$, $|\varphi_1|^2 \le 1 - r^2/4 + r^4/36$), tracked across $5$ hybrid component-size states (`st=0`: $\max L < 10$, `st=1`: $\max L < 14$, `st=2`: $\le 1$ comp $\ge 14$, `st=3`: $\le 2$ comps $\ge 14$, `st=4`: arbitrary).
   - **Lemma 2 (Exact Integer Austin MGF Tail Boxes $\Delta_i, \Delta_{4,i}$)**: Exact $1$D MGF convolutions at $\lambda \in \{\tfrac{1}{2}, 1, \tfrac{3}{2}, 2\}$ combined with certified single-component and forest Bayes factors $\mathrm{bf}_{\mathrm{single}}[m], \mathrm{bf}_{\mathrm{sum}}[m]$ give exact Chernoff boxes $\Delta_i, \mathrm{tail}_{B,i}$ and $\Delta_{4,i}, \mathrm{tail}_{B4,i}$.
   - **Lemma 3 (Efron Log-Concavity + 6-Term Attachment Bounds + AM–GM 2-Peel)**: Step 1 directly verifies log-concavity $A_L[x]^2 \ge A_L[x-1]A_L[x+1]$ for every $L = 2..140$, yielding an exact concave upper envelope $a_{15}[L]$ on $\mathbb{E}[\|X_L - \bar L\|_2^2 \mid \sum X = \mathbf{35}]$ via Efron's theorem. All six $\mathrm{TD}(4, 35)$ attachment factors (`3RR`, `4RRR`, `3CR`, `4CRR`, `4CCR`, `3RD`, `4RRD`) are lower-bounded in pure integer $10^{12}$-scale arithmetic, and 2-peel products $\mathbb{E}[h_1 Z_2]$ are certified via the 3-line AM–GM/Minkowski decomposition $(c_1 - h_1)_+ \le A + B$ (with exact deterministic $\|\eta\|_2 = \sqrt{3/4}$ at $L = 1$ and dedicated single-giant 4th moments).
   - **Lemma 4 (Zero-Fraction Grounded Kirchhoff + $S_{35}^4$ Intra-Part Invariance)**: A single-pass pure-integer $3\times 3$ grounded quotient-Laplacian Kirchhoff solver exhaustively checks:
     - all $72{,}804$ sorted giant part-splits ($44 \le i \le 140$) for uniform global bounds $E_{\mathrm{giant}}[i]$ and $R_{\max}[i]$;
     - all $31{,}400$ $B_4$-box part-splits ($64 \le i \le 140$) for exact $\mathrm{TD}(4, 35)$ pairwise line-intersection mean $\mu_{\mathrm{lo}}[i]$, variance $\mathrm{var}_{\mathrm{hi}}[i]$, and $c_1[i]$ (`eq = 1225`, `inter1_by_part = [41650]*4`, `disj = 1332800` verified directly from `LINES`);
     - all $41{,}855$ sorted non-giant part-splits ($3 \le L \le 70$), proving $\mathbb{E}_{T_s}[\#\text{cross-part incident edge pairs in } T_s] \le L - 1$ uniformly over every $4$-partite component $K_{s_0,s_1,s_2,s_3}$. By $S_{35}^4$ intra-part permutation invariance of uniform balanced forests on $K_{35,35,35,35}$, this certifies $\mathbb{E}[N_{FF} \mid S] \le (\mathrm{left}/35 + \binom{\mathrm{left}}{2}/1225)/\mathrm{survive\_for\_pen}$ with **zero Bayes factor**.

## Matrix Construction and Witnesses

Partition the $N = 140$ points into four parts $P_p = \{35p, \dots, 35p + 34\}$ ($p \in \{0,1,2,3\}$). For $(a, b) \in (\mathbb{Z}/35\mathbb{Z})^2$, define the $B = 1225$ sorted lines

$$
L_{a,b} = \bigl(a,\; 35 + b,\; 70 + (a + b) \bmod 35,\; 105 + (a + 2b) \bmod 35\bigr).
$$

Since $1, 2 \in (\mathbb{Z}/35\mathbb{Z})^\times$, every cross-part pair of points appears in a unique line ($7350$ pairs), no same-part pair appears in any line, and every point lies on exactly $35$ lines. Group $g \in \{0, \dots, 1224\}$ holds $K = 64$ slots of $4\times 7$ grids ($n = 28KB = 2{,}195{,}200$, $L = 112KB = 8{,}780{,}800$, `LOCAL = 784,000`, `RANK = 785,368`), with the same $4\times 7$ reward $Q$, $2$-part mixed rational/integer auxiliary constraints (`PARTS = 2`, $n_0 = 613$, $n_1 = 612$), and `uniform_certificate()` bounds (`HBOUND = 1000000 * RANK**2 * 24**20`, `T = 1 + HBOUND**2 * QBOUND + 43 * (44 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L`).

`run.py` exercises the lazy support generator `first = next(supports(cats))` (verifying `RANK = 785,368` active cells) and verifies all four explicit full-rank witnesses in `check_witnesses()` (`F2`, simultaneous `PJ_43`+`PJ_ODD` on Part 0, a cross-part `SPECIAL` 2-cycle with $\det([[1,-1],[1,1]]) = 2 \neq 0$, and a non-collinear full-slope `3-E` triple).

## Execution and Offline Docker Verification

Run `python3 -I run.py` under Python 3.12 (pure stdlib only: `collections`, `fractions`, `itertools`, `math`, `operator`; **zero** floating-point literals or calls). The script rejects `-O`/`-OO` (`if not __debug__: raise SystemExit(1)` with `0 B` output) and prints:

```json
{"interval": ["1.497514351726", "2"]}
```

Verified in the official offline container (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):
- **AST purity audit**: `290,634 B`, stdlib-only imports (`collections`, `fractions`, `itertools`, `math`, `operator`), `0` float/complex literals, `0` `float()` calls.
- **Independent zero-assumption mathematical audit**: independently verified $\mathrm{TD}(4,35)$ axioms, $140\times 140$ Laplacian spectrum and $X_2 = \tfrac{139}{3675} T_2$, `tau4_weighted` vs. brute-force determinants, depth-$1$ matching-peel quadratic inequality, $100$-digit `Decimal` verification of all elementary rational bounds, exact 3D FFT verification of $R_{\mathrm{lo}} \le R_{\mathrm{exact}} \le R_{\mathrm{hi}}$ across all $5$ states, and independent numpy Kirchhoff checks.
- **`-O` / `-OO` inside Docker**: both exit `1` with `0 B` stdout/stderr.
- **Two bare standalone Docker runs**:
  - Run #1: exit `0`, **`81.03 s`** wall, `0 B` stderr, `38 B` stdout byte-identical to `claim.json`.
  - Run #2: exit `0`, **`73.49 s`** wall, `0 B` stderr, `38 B` stdout byte-identical to Run #1 and `claim.json`.
- **Inner `getrusage` profile inside Docker**: **`61.27 s` user**, **`0.42 s` sys** (**`61.68 s` total CPU**), **`234,404 KiB` (`228.91 MiB`) peak RSS** (well within the `120 s` / `350 MiB` limits).
