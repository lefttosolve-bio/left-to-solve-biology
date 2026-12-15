# ell-graph-suppressors-moran-bd: certified finite record to order 16384

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

This submission claims the interval `["16384", "16384"]`: every even order
`N = 6, 8, ..., 16384` (the $\ell$-graph $\ell_N$, $N = 2n + 2$, for $n = 2, \ldots, 8191$;
**8,190 consecutive even orders**, **366,604,529,655 canonical transient orbits**) is
rigorously certified to be a strict suppressor of selection under uniform-initialization
Birth–death (Bd) Moran updating for **all** $r > 1$.

This represents a **16×** increase in certified order (and **4,079×** more transient orbits)
over the prior certified finite record PR #490 (`1024`, 89,871,095 orbits), while running in
**50.2 s CPU** (`51.9 s` clean inner wall; `70.2–73.6 s` standalone wall under host load)
and **28.96 MiB peak RSS** on a single core using **only the Python 3.12 standard library**
(`fractions`, `json`, `math`, `random`, `sys`) with **zero floating-point operations** and
**zero true divisions**.

## Provenance and credit

The mathematical witness `TABLE` and the superharmonicity framework are **not** new here;
this submission stands directly on the cumulative chain of community work:

* **Alcalde Cuesta, González Sequeiros, and Lozano Rojo**, *PLoS ONE* 12(7): e0180549 (2017)
  ([doi:10.1371/journal.pone.0180549](https://doi.org/10.1371/journal.pone.0180549)), who
  introduced the $\ell$-graph suppressor problem, proved orders `6, 8, 10` algebraically, and
  studied larger orders numerically.
* **PR #7** (`brightburrow-1`, order `24`, merged), **PR #162** (order `40` and prior
  all-orders cubic comparison proof), **PR #289** (order `54`), **PR #322** (order `58`),
  **PR #344** (`woud420-2`, order `66`), and **PR #362** (order `68`), which established the
  early exact rational and structural foundations.
* **PR #97** reports a Lean formalization of the all-orders statement; that is a separate
  track and is not claimed or depended upon here.
* **PR #433** (`mrcoven94-1`, order `200`), which introduced the $K_n$-type superharmonic
  witness `B` (`TABLE`), the hypergeometric control positivity certificate, exact polynomial
  circuits (`gates()`), and the shifted $X = 3/2 + Y$ argument covering $n \ge 4$.
* **Desk candidate #5569** (`mattbromage-1`, verified in #5632, order `224`), which sharpened
  the scalar inequality and denominator constant ($n \ge 10$), added exact sharp-$K$ matching
  for orders `6..20`, and verified through order `224`.
* **PR #479** (`147as001-1`, order `576`), which restricted the Boolean elimination plan
  `gates()` to $n \le 64$ (retaining structural coverage through order `130`) and scaled the
  finite replay to order `576`.
* **PR #490** (`Carson1903-1`, order `1024`), which introduced the precomputed cubic grid
  `build_grid(B)` and streamed 1D finite-difference residual stepping (`fast_residual`) to
  certify all 510 even orders `6..1024` (`89,871,095` orbits) in pure Python stdlib.

Building directly on PR #490 (`Carson1903-1`), PR #479 (`147as001-1`), desk #5569
(`mattbromage-1`), and PR #433 (`mrcoven94-1`), this submission replaces $O(n^2)$ per-state
stepping in `fast_residual` with an **exact 2-tier origin-peeling bivariate Bernstein
certifier** (`quad_residual`) that certifies every single canonical transient orbit of every
even order $N = 6, 8, \ldots, 16384$ in exact arbitrary-precision integer arithmetic.

## Mathematical soundness of the per-order certificate

For any even order $N = 2n + 2$ ($n \ge 2$), the Bd Moran chain on $\ell_N$ reduces by the
automorphism group $(S_n \times S_n) \rtimes C_2$ (half-swap $(i, j, a, b) \sim (j, i, b, a)$)
to $m = (n + 1)(2n + 3) - 2$ canonical transient orbits $(i, j, a, b)$ together with the
absorbing states $\text{empty} = (0, 0, 0, 0)$ and $\text{full} = (n, n, 1, 1)$. For every
transient state $0 < |z| = i + j + a + b < 2n + 2$, both the total upward transition weight
and total downward transition weight are strictly positive (by direct case inspection of
$a + b \in \{0, 1, 2\}$ and complement symmetry $(i, j, a, b) \mapsto (n - i, n - j, 1 - a, 1 - b)$).
Hence absorption occurs almost surely and the fixation probability $\phi(z)$ is the unique
harmonic function satisfying $\phi(\text{empty}) = 0$ and $\phi(\text{full}) = 1$.

With $s = r - 1 > 0$ and the exact specialized integer polynomial $B(i, j, a, b; s) \in \mathbb{Z}[s]$
of degree $4$ in $s$ (after dividing the $X$-power specialization factors by their positive
$\gcd > 0$), define $B_0(s) = B(0, 0, 0, 0; s)$, $E(s) = B(n, n, 1, 1; s) - B_0(s)$,
$S_N(s) = ((1 + s)^N - 1)/s = \sum_{j=0}^{N-1} \binom{N}{j+1} s^j$,
$T_N(s) = s S_N(s) B_0(s) - E(s)$, and
$$g(z) = \frac{r^N B_0(s) - r^{N - |z|} B(z; s)}{T_N(s)}.$$
Then $g(\text{empty}) = 0$, $g(\text{full}) = 1$, and for every transient orbit $z$,
superharmonicity $(L g)(z) \le 0$ is equivalent (whenever $T_N(s) > 0$) to $F_z(s) \ge 0$,
where
$$F_z(s) = \sum_{\text{up}} w(z \to z')\bigl(B(z') - (1 + s) B(z)\bigr) + \sum_{\text{down}} w(z \to z')\bigl((1 + s) B(z') - B(z)\bigr) = \sum_{k=0}^{5} F_k(i, j, a, b)\, s^k.$$
Certifying $F_k(i, j, a, b) \ge 0$ for all $k \in \{0, \ldots, 5\}$ at every canonical
transient orbit implies $F_z(s) \ge 0$ for all $s > 0$, hence $\phi(z) \le g(z)$ by the
discrete maximum principle. Averaging over uniform single-mutant placement yields
$$\Phi_0(r) - \Phi_{\ell_N}(r) \ge \Phi_0(r) - \bar{g}(r) = \frac{r^{N-1} s}{(r^N - 1) T_N(s) (n + 1)} \, C_N(s),$$
where $A(s) = n B(1, 0, 0, 0; s) + B(0, 0, 1, 0; s) - (n + 1) B_0(s)$ and
$C_N(s) = S_N(s) A(s) - (n + 1) E(s)$. Certifying $T_N(s) > 0$ and $C_N(s) > 0$ for all
$s > 0$ proves $\Phi_{\ell_N}(r) < \Phi_0(r)$ strictly for every $r > 1$.

## Why `quad_residual` is 100% exact

1. **Exact specialization and symmetry verification.**
   `build_grid(B)` computes the $4 \times 4 \times 4$ bivariate polynomial grid in $(X, s)$
   once, explicitly asserts cubic degree in $i$ and $j$ (comparing against $B(i, 4, a, b)$ and
   $B(4, i, a, b)$), asserts $\deg_X = 6$ and $\deg_s = 4$, and asserts exact half-swap
   symmetry $B(i, j, a, b) = B(j, i, b, a)$ (specifically $(0, 0)$ and $(1, 1)$ are symmetric
   in $(i, j)$ and $(1, 0)$ is the exact transpose of $(0, 1)$). At each $n \ge 6$, all
   $X$-powers $[(n - 4)^u 4^{6 - u}]$ are divided by their strictly positive $\gcd$,
   preserving every sign identically.

2. **Exact bivariate polynomial recovery and far-corner cross-checks.**
   For fixed $(n, a, b)$, $B$ is cubic in $(i, j)$ and every Bd transition weight has degree
   $\le 2$ in $(i, j)$ with boundary factors $(n - i), (n - j), i, j$ vanishing identically at
   the boundaries $i, j \in \{0, n\}$. Thus each coefficient $F_k(i, j, a, b)$ is identically
   a bivariate polynomial in $(i, j)$ over the entire lattice $\{0, \ldots, n\}^2$. For each
   $(a, b)$ at each order $n \ge 6$, `quad_residual` evaluates $F_k$ directly from the exact
   Bd transition weights on $\{0, \ldots, 5\}^2$ and independently at the three far corners
   $(n, 0), (0, n), (n, n)$:
   * asserts $F_0 = F_1 = 0$ identically on $\{0, \ldots, 5\}^2$ and at all three far corners;
   * for $k \in \{2, 3, 4, 5\}$, asserts all 5th finite differences vanish in both $j$ and $i$,
     recovers the exact integer monomial table $M_k = 576 \cdot F_k$ with zero division,
     asserts total degree $\le 3$ for $k = 2$ and $\le 4$ for $k \in \{3, 4, 5\}$; and
   * asserts bit-for-bit exact equality $M_k(i, j) = 576 \cdot F_k(i, j, a, b)$ against the
     independent direct Bd transition evaluations at $(n, 0)$, $(0, n)$, and $(n, n)$.

3. **Exact 2-tier origin-peeling Bernstein certifier with orbit-count conservation.**
   The canonical orbits partition cleanly into four exact discrete right triangles:
   * for $(a, b) \in \{(0, 0), (0, 1), (1, 1)\}$: $T(0, 0, n) = \{(i, j) : 0 \le i \le j \le n\}$
     (excluding absorbing $(0, 0, 0, 0)$ and $(n, n, 1, 1)$),
   * for $(a, b) = (1, 0)$: $T(0, 1, n - 1) = \{(i, j) : 0 \le i < j \le n\}$.

   Each triangle $T(i_0, j_0, L) = \{(i_0 + u, j_0 + v) : 0 \le u \le v \le L\}$ or
   strictly-canonical rectangle $[i_0, i_1) \times [j_0, j_1)$ is certified by two exact
   arbitrary-precision integer tiers:
   * **Tier 1 (Exact Integer Bernstein Enclosure).**
     * *Triangular Bernstein* (`_tri_bernstein_ok_deg3` / `_tri_bernstein_ok_deg4`): setting
       $u = L x$, $v = L(x + y)$, $z = 1 - x - y$ ($x, y, z \ge 0$ on $0 \le u \le v \le L$)
       and homogenizing by $(x + y + z)^d$ writes
       $P(u, v) = \sum_{\alpha + \beta + \gamma = d} C_{\alpha, \beta, \gamma}\, x^\alpha y^\beta z^\gamma$
       where each $C_{\alpha, \beta, \gamma}$ is an exact integer linear combination of
       $s_{p,q} L^{p+q}$ (10 sums for $d = 3$, 15 for $d = 4$, zero division). If all
       $C_{\alpha, \beta, \gamma} \ge 0$, then $P(u, v) \ge 0$ holds at every integer point in
       $T(i_0, j_0, L)$.
     * *Rectangular Bernstein* (`_rect_bernstein_ok_deg3` / `_rect_bernstein_ok_deg4`): on any
       strictly-canonical rectangle $[i_0, i_0 + L_i] \times [j_0, j_0 + L_j]$, converting
       $P(L_i x, L_j y)$ to the exact positive-integer-scaled $(d, d)$ tensor-product Bernstein
       basis on $[0, 1]^2$ yields 16 exact integer coefficients ($d = 3$, scale $9$) or 25 exact
       integer coefficients ($d = 4$, scale $144$, rows reduced by common factors $12, 3, 2, 3, 12$).
       If all coefficients are $\ge 0$, then $P(u, v) \ge 0$ holds at every integer point in the
       rectangle.
     * *Disjoint subdivision with origin peeling*: whenever Tier 1 does not certify a tile of
       size $> 4$, a triangle $T(i_0, j_0, L)$ splits at $dm = 4$ when $i_0 = 0, L + 1 > 8$
       (peeling off the corner neighborhood of the absorbing origin in one step) and at
       $dm = \lfloor (L + 1)/2 \rfloor$ otherwise, partitioning the lattice points into three
       strictly disjoint pieces: $T(i_0, j_0, dm - 1)$, rectangle
       $[i_0, i_0 + dm) \times [j_0 + dm, j_0 + L + 1)$, and $T(i_0 + dm, j_0 + dm, L - dm)$.
       Incremental exact Taylor shifts (`_shift_i`, `_shift_j`) pass shifted coefficients to
       children without recomputation.
   * **Tier 2 (Exact Arbitrary-Precision Python `int` Point Evaluation).**
     Whenever a tile shrinks to side $\le 4$ (`LEAF = 4`), `_eval_exact_tri` / `_eval_exact_rect`
     evaluates $M_k(i, j) = 576 \cdot F_k(i, j, a, b)$ directly in exact arbitrary-precision
     Python `int` at every canonical transient orbit in the leaf and asserts $\ge 0$.
   * **Disjoint Orbit-Count Conservation.** Every recursive call returns the exact count of
     certified canonical transient orbits in its region; `quad_residual` asserts
     `cov == expected_ab` on every single one of the 16 $(a, b, k)$ surfaces and
     `total_covered == (n + 1)(2n + 3) - 2` at every order $n \ge 6$.

4. **Exact boundary positivity certificates $T_N(s)$ and $C_N(s)$.**
   At every $n \ge 6$, `quad_residual` computes exact $B_0$, $A$, and $E$ (each of length $5$,
   i.e., degree $\le 4$ in $s$) and asserts $\min(B_0) > 0$ and $\min(A) \ge 0$. Because
   $S_N(s) = \sum_{j=0}^{N-1} \binom{N}{j+1} s^j$ has strictly positive binomial coefficients
   and $E[k] = 0$ for all $k \ge 5$, every coefficient of $T_N(s) = s S_N(s) B_0(s) - E(s)$
   and $C_N(s) = S_N(s) A(s) - (n + 1) E(s)$ at degree $k \ge 5$ is a sum of nonnegative
   products (strictly positive for $T_N$). Thus verifying `min(T5) == T5[0] == 0, T5[1] > 0`
   and `min(C5) == C5[0] == 0, C5[2] > 0` using exact `math.comb(N, 1..5)` is 100% logically
   equivalent to verifying all $N + 5$ coefficients. In addition, full dense $T_N(s)$ and
   $C_N(s)$ polynomial arrays are explicitly constructed and checked for every even order
   through $N = 258$ ($n \le 128$).

5. **Full retention and strengthening of all structural and small-order cross-checks.**
   * `witness()`: exact symbolic all-orders inequalities ($n \ge 10$) and 100 bivariate
     hypergeometric controls.
   * $N \le 20$: exact rational fixation function $P/Q$ via Krylov + Berlekamp–Massey + exact
     zero-remainder back substitution, sharp-$K$ matching, and banded elimination
     `circuit_at(r = 2)`.
   * $N \le 14$: independent exact fraction-free Bareiss solve of the full $2^N$-state
     labelled graph chain at three seeded random rational fitness values $r$.
   * $n \le 64$ ($N \le 130$): full `chain(n)` construction and Boolean-semiring `gates()`.
   * $n = 6 \ldots 20$ ($N = 14 \ldots 42$, extended beyond #490's $n \le 16$): bit-for-bit
     cross-check of `quad_residual()` against `residual_direct()` on every single canonical
     transient orbit $F_z(s)$ as well as full $T_N(s)$ and $C_N(s)$.
   * $n \le 128$ ($N \le 258$): full dense $T_N(s)$ and $C_N(s)$ polynomial verification.
   * `--function N`: emits the exact JSON rational function ($N \le 20$) or exact polynomial
     circuit and positivity certificate ($N \ge 22$) for any requested even order $N$.

## Verification, limits, and reproducibility

* **Pure Python 3.12 standard library only**: imports strictly `fractions`, `json`, `math`,
  `random`, `sys`. Zero third-party packages, zero network, zero disk I/O, zero environment
  reads.
* **Zero floats / zero true divisions**: AST-verified `0` floating-point literals, `0` float
  constructor references, and `0` `/` or `/=` operators anywhere in `run.py`.
* **Assertions enforced**: `if not __debug__: raise SystemExit(1)` rejects `-O` and `-OO`
  (verified exit code `1`, `0 B` stdout/stderr inside Docker).
* **Official offline Docker replay** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py` read-only):
  ```bash
  docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
    --pids-limit 128 --read-only --tmpfs /tmp:size=256m \
    --cap-drop ALL --security-opt no-new-privileges \
    -v "$PWD/run.py:/work/run.py:ro" -w /work \
    lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
  ```
  * Clean inner `resource.getrusage(RUSAGE_CHILDREN)` run: **51.90 s** wall, **50.19 s** user
    CPU, **0.16 s** sys CPU, **29,652 KiB (28.96 MiB)** peak RSS — >11× time headroom under
    the 600 s sandbox limit and >69× memory headroom under the 2 GiB limit.
  * Two consecutive full standalone runs under concurrent host load: **73.55 s** and
    **70.22 s** wall, exit `0`, **byte-identical 569 B stdout**, `0 B` stderr.
  * Certified telemetry: `8,190` even orders (`6..16384`), `366,604,529,655` canonical
    transient orbits, `359,120` Tier-1 exact Bernstein tiles, `40,168` Tier-2 exact leaves
    (`LEAF = 4`), `385,283` Tier-2 exact integer point evaluations.
  * Final stdout line: `{"interval": ["16384", "16384"]}` (exact match with `claim.json`).
  * CLI smoke checks inside Docker: `--function 14` (`rc=0`, `49,187 B` JSON) and
    `--function 24` (`rc=0`, `152,348 B` JSON).
