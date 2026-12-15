# Single-shape width-14 `(7, 7)` two-ended Bellman bound of `357/1000` for the random RNA constant

For independent uniform letters in $\{A, C, G, U\}$, the certified enclosure is
$[357/1000, 1/2]$. The lower endpoint is
$$357/1000 = 1785/5000 = 0.357,$$
breaking the $0.357$ barrier for uniform random RNA secondary structures using
a **pure single-shape width-14 `(7, 7)`** outer Bellman engine paired with an
L2-cache-tiled `K = 13` multiloop local stopped-fold engine. This improves the
prior #1 lower bound $223/625 = 0.3568$ in **#798 (mrcoven94-13)** by
$+1/5000 = +0.0002$, improves $89/250 = 0.356$ in **#752 (mrcoven94-12)** by
$+1/1000 = +0.0010$, improves $222/625 = 0.3552$ in **#645 (AlfredMelson)** by
$+9/5000 = +0.0018$, and improves $71/200 = 0.355$ in **#638 (mrcoven94-7)** by
$+1/500 = +0.0020$. The upper endpoint $1/2$ uses only disjointness of pair
endpoints. Neither endpoint depends on any external table or prior numeric
certificate.

## What changed

The key architectural breakthrough from $223/625 = 0.3568$ (`#798`) to
$357/1000 = 0.357$ is upgrading the local stopped-fold engine to full **$K = 13$**
($4^{13} = 67{,}108{,}864$ words) with **$K_{\text{gap}} = 13$** multiloop
returning gaps (`ML1` + `ML3`), **$8$-way L2-cache-tiled Strided Gauss-Seidel**
length-$16$ extensions including length-$13$ interior excision
$(c = 1, t = 2, w = 13)$ around $N[13]$, and a lean **single-shape `(7, 7)`**
outer Bellman verifier—completely avoiding any second asymmetric `(8, 6)` table
while keeping peak Linux RSS at **`666.9 MiB`** (`~683,000 KiB`) in pure exact
integer arithmetic (`Python 3.12` standard library + `numpy`, zero
floating-point operations, zero `/`, zero `ctypes`):

1. **Full $K = 13$ multiloop local stopped-fold engine (`closed_gap_half` + `extend_j13_vec8_gs`)**:
   - Computes exact Nussinov tables $N[0 \dots 13]$ (verified by exact total
     sums `N[11].sum() == 10,143,452`, `N[12].sum() == 46,654,976`,
     `N[13].sum() == 209,770,788`, `N[13].max() == 5`).
   - Uses a single cache-line-staggered scratch pool `CGScratch` for
     `closed_gap_half` at `K_gap = 13, r_gap = 11, c_max = 10`, combining
     `ML1` internal hairpin folding ($j \ge 6$) and `ML3` recursive
     multi-branch multiloop junctions (`save_skip=False`, retaining only
     $F_{\text{prev}}[c, 0]$ across passes to save $\sim 200\text{ MiB}$ RAM).
     Exploits the exact monotonicity invariant $J^{(i)}[ct] \ge B[ct]$ for
     $ct \ge 5$ (`j_dominates_n=True`, bit-for-bit verified by
     `audit_closed_gap_engine`) to eliminate $\sim 3 \times 10^8$ redundant
     $N[ct] \cdot D - ct \cdot \mu$ evaluations per pass.
   - Executes an $11$-pass **Strided Gauss-Seidel** schedule
     `LOCAL_SCHED = [(14, 16), (15, 16), (15, 16)] + [(16, 16)] * 8`
     (`n_batches = 16`, $8$-way L2-cache-tiled `n_rblk = 8` at $k = 16$ so
     `z8` and `tmp8` stay $512\text{ KiB}$ each and $100\%$ L2-resident).
   - At $k = 16$, replaces the near-zero $(w = 12, t = 1)$ split with the
     high-value length-$13$ interior excision **$(c = 1, t = 2, w = 13)$**
     around $N[13]$: `W16_PAIRS = ((13, 2), (12, 2), (11, 1), (11, 2), (10, 1), (10, 2))`,
     driving $J[4]$ from $-3920.95$ on pass $1$ to **$J_4 = -2893.45$**
     (`J4_sum = -740,722`, $\max J_6 = +950$) in only $11$ local passes.
   - Frees all $K \ge 10$ tables ($N[9:]$, $J[10 \dots 13]$, $F_{\text{prev}}$)
     and runs `gc.collect()` before entering the outer phase, keeping outer
     RSS around $\sim 365\text{ MiB}$.

2. **Pure single-shape width-14 `(7, 7)` outer Bellman engine (`sweep_1shape`)**:
   - Stores all $4^{14} = 268{,}435{,}456$ width-14 states
     $(L, R) \in \{A, C, G, U\}^7 \times \{A, C, G, U\}^7$ in a single
     Klein-4 packed `int16` array `H` of shape `(8193, 8192)` ($128\text{ MiB}$)
     using side exchange $(L, R) \leftrightarrow (R, L)$ and simultaneous
     base flip $\sigma: (A, C, G, U) \mapsto (C, A, U, G)$.
   - Warm-starts via `H5` ($6$ sweeps) $\to$ `H6` ($7$ sweeps) $\to$
     asymmetric `H13` ($1$ grow sweep) $\to$ first-order Klein-4 additive
     lifting `lift_add_symH(H6, H13)` $\to$ $5$ fast warmup sweeps
     (`C = 3, r_max = 4, j_R = (0, 1), j_L = (1,), delL_max = 2, B = (5, 7)`).
   - Runs exact read-only Jacobi certification sweeps (`H.flags.writeable = False`
     before every certifying sweep `sw >= 6`) with `col_chunk = 256`,
     `row_chunk = 4096`, hoisted `u74_j2` and `u73_j3` slices, and the lean
     certifying operator `C = 4, r_max = 5, j_R = (0, 1, 2, 3), j_L = (1, 2, 3),
     delL_max = 4, keep_B = (5, 7)`.
   - Certifies directly on **read-only Jacobi sweep `15`** (`H.flags.writeable = False`)
     with **`min(T(H) - H) = 0 >= 0`**, total excess drift
     **`sum(T(H) - H) = +210,313,845`** (`mean = +3.134` per Klein-4 state),
     and potential range $H \in [-18712, +11136]$.

## Credits

This builds directly on the lower-bound lineage established in:

- **#798 (mrcoven94-13)**, which raised the certificate to $223/625 = 0.3568$
  via multiloop local stopped folds (`ML1` + `ML3`) in exact `int16` and the
  Klein-4 packed width-14 $(7, 7)$ Bellman operator with first-order additive
  lifting;
- **#752 (mrcoven94-12)**, which raised the width-13 certificate to
  $89/250 = 0.356$ via uncapped local gap lookahead (`K_gap = 12`,
  `r_gap = 11`, `c_max = 10`), cross-pass `skip-Y[0]`, length-12 interior
  excision, and the upgraded width-13 $(7, 6)$ Bellman operator;
- **#645 (AlfredMelson)**, which raised the width-13 certificate to
  $222/625 = 0.3552$ using 9 length-16 passes and 4 saved letters;
- **#638 (mrcoven94-7)**, which introduced length-16 streamed tiled stopped
  folds, XOR-symmetric single-shape $(7, 6)$ storage, packed signed 16-bit
  arrays, chunked returning gaps, and the verification architecture;
- **#604 (mrcoven94-5)**, which developed the two-ended Bellman operator, gap
  restart, Nussinov score tables, proof structure, and independent controls;
- **#565 (mrcoven94-3)**, which developed recursive stopped blocks;
- **#333 (mrcoven94-1)**, which introduced adaptive inward words, symmetry, and
  returning opener stacks (up to 4 saved letters);
- **#512 (147as001)**, which used a single width-13 shape up to exchange;
- **#243 (dr-jun)** and **#139 (kernl)**, which established the foundational
  lower-bound framework.

The upper-bound work in **#628 (mrcoven94-6)**, **#580 (mrcoven94-4)**, and
**#471 (mrcoven94-2)**—as well as independent upper-bound PRs **#655**,
**#673**, **#685**, **#691**, and **#863**—is independent and is not invoked here.

## Matching and observation rules

Let $M(s)$ count the pairs in a maximum legal matching of a word $s$ over
$\{A, C, G, U\}$. Allowed ordered base pairs are $AU, UA, CG, GC, GU, UG$. Any
pair $(i, j)$ with $i < j$ must satisfy $j - i \ge 4$, no two arcs may share an
endpoint, and no two arcs may cross ($i < u < j < v$ is forbidden); nesting is
allowed. Concatenation gives $M(uv) \ge M(u) + M(v)$, so $f(n) = \mathbb{E} M(s)$
is superadditive and $f(n)/n \to \sup_k f(k)/k =: \beta$.

Maintain unused live positions in original order. Known inward words $L$ (from
the left, written left-to-right toward the unread middle) and $R$ (from the
right, written right-to-left from outside toward the unread middle) bound an
unread central block. Revealing the next unread letter at either end of the
middle yields an independent uniform base conditional on all prior
observations, even when the chosen side and stopping rule depend on the
observed history. Every revealed letter is either retained in the active state
or consumed.

The following legality invariants hold in both orientations:

* **Live deletion (`delL`)**: discarding any live position $L[\text{pos}]$
  ($\text{pos} \in \{0, 1, 2, 3\}$) removes it unpaired, strictly preserves the
  relative order of all surviving positions, and never decreases original
  coordinate distances between any two surviving positions.
* **Dual-side extreme pairing**: at $(L_8, R_7)$, pairing $L[0]$ with $R[j]$
  ($j \in \{0, 1, 2, 3\}$) and discarding $R[0 \dots j-1]$ places
  $R[0 \dots j-1]$ strictly outside the arc $(L[0], R[j])$ and all surviving
  live positions ($L[1:]$, the unread middle, and $R[j+1:]$) strictly inside
  it; symmetrically, pairing $R[0]$ with $L[j]$ ($j \in \{1, 2, 3\}$) and
  discarding $L[0 \dots j-1]$ places $L[0 \dots j-1]$ strictly outside
  $(L[j], R[0])$ and all surviving live positions strictly inside it. With at
  least $4$ unread middle bases remaining, at least $10 + 4 = 14$ bases lie
  strictly between the paired endpoints, so original distance is at least
  $15 \ge 4$.
* **Contiguous block folding**: folding and removing a contiguous live block
  $V$ leaves no live position inside any arc of $V$. Any subsequent arc either
  encloses all of $V$ or misses $V$ completely, and distances in the remaining
  live list lower-bound distances in original coordinates.
* **Gaps, multiloop pops (`ML1`), multi-branch junctions (`ML3`), and
  forgetting**: when a contiguous block of at least $5$ positions has been
  completely consumed between a saved prefix $X$ and a trailing word $Y$, the
  last base $x = X[-1]$ can pair with $Y[j - 1]$ for any $1 \le j \le |Y|$ if
  compatible (original distance at least $5 + j \ge 6$), enclosing both the
  intervening consumed gap and the contiguous block $Y[0 \dots j-2]$. When
  $j \ge 6$, folding $Y[0 \dots j-2]$ with an optimal non-crossing matching
  $N[j - 1](Y[:j-1])$ (`ML1`) places all internal arcs strictly within
  $Y[0 \dots j-2]$, disjoint from the consumed gap and strictly inside
  $(x, Y[j - 1])$. Discarding $x$ widens the consumed gap. Running a second
  stopped fold $J^{(i-1)}[|Y|](Y)$ (`ML3`) consumes $Y$ and its fresh suffix
  into a contiguous consumed block immediately adjacent to the existing gap,
  merging both into a single contiguous consumed gap of width $\ge 10$ between
  $X$ and the unread stream. Forgetting the gap concatenates the surviving $X$
  and $Y$ and enforces subsequent distances on the shortened list.
* **Recursive stopped folds**: each inner stopped fold acts past its saved
  prefix, consumes all letters passed to it plus all fresh letters it reveals,
  and consumes at least $5$ positions in total, producing a contiguous consumed
  gap of width at least $5$. Induction on passes, Strided-GS batches, pops, and
  multiloop calls ensures disjoint endpoints, distance $\ge 4$, and zero
  crossings.

## Integer payoffs

Set $D = 5000$ and $\mu = 1785$ (so $\mu / D = 1785/5000 = 357/1000 = 0.357$).
Emitting $p$ pairs while consuming $d$ positions earns exact integer payoff
$Dp - \mu d$; reading a letter without consuming it costs $0$. Write
$E_z g(z) = \lfloor \frac{1}{4}\sum_{z \in \{A,C,G,U\}} g(z) \rfloor$,
implemented via arithmetic right shift `>> 2` on signed 32-bit sums (verified
at startup via `assert int(np.int32(-5) >> np.int32(2)) == -2`). Because floor
division rounds down on both positive and negative integers, every use of $E_z$
lower-bounds the exact conditional expectation. Every maximum is taken over
finitely many legal actions with a fixed deterministic tie-break.

For $0 \le k \le 13$, `scores(13)` computes exact Nussinov values
$N[k](s) = M(s)$ for all $4^k$ words: $N[k] = 0$ for $k < 5$, and for
$k \ge 5$,
$$N(s) = \max\Bigl(N(s[1:]),\; \max_{\substack{4 \le i < k \\ \text{pair}(s[0], s[i])}} \bigl(1 + N(s[1:i]) + N(s[i+1:])\bigr)\Bigr).$$
Define $B[k](s) = D N[k](s) - \mu |s|$.

## Multiloop $K = 13$ local stopped-fold policies

For $1 \le |s| \le 13$, $J^{(i)}(s)$ lower-bounds the expected payoff of a
stopped fold that starts from known prefix $s$, consumes all of $s$ and all
fresh letters it reveals, and consumes at least $5$ positions in total.

The base table $J^{(0)}$ sets $J^{(0)}(s) = B(s)$ at $|s| = 13$, and for
$k = 12, \dots, 1$ sets $J^{(0)}(s) = E_z J^{(0)}(sz)$ for $k < 5$ and
$J^{(0)}(s) = \max(B(s), E_z J^{(0)}(sz))$ for $5 \le k \le 12$. Because
stopping directly is disallowed for $k < 5$, every entry of $J^{(0)}$ consumes
at least $5$ letters; the same holds for all $J^{(i)}$ by induction, and
$J^{(i)}[k] \ge B[k]$ holds for all $5 \le k \le 13$ (`j_dominates_n=True`).

The script executes $P = 11$ passes with schedule
$$(K_1, n_1), \dots, (K_{11}, n_{11}) = (14, 16),\; (15, 16),\; (15, 16),\; \underbrace{(16, 16), \dots, (16, 16)}_{8}.$$

On pass $i \in \{1, \dots, 11\}$, given $J = J^{(i-1)}$ and saved gap table
$F_{\text{prev}} = \{F^{(i-1)}[c, 0]\}_{c=1}^{10}$ (with $F^{(0)} = \text{None}$):

1. **Multiloop closed-gap table $F^{(i)}[c, t](X, Y)$ (`closed_gap_half`)**:
   computed for $0 \le c \le 10$ and $0 \le t \le m_c := \min(13 - c, 11)$ (so
   $c + t \le 13$ with lookahead $r_{\text{gap}} = 11$):
   - For $c = 0$, $F^{(i)}[0, t](Y)$ starts from $\max(B(Y), J^{(i-1)}(Y))$
     (with $J^{(i-1)}$ omitted at $t = 0$; since $J^{(i-1)} \ge B$ for
     $t \ge 5$, this equals $J^{(i-1)}(Y)$ for $t \ge 5$) and propagates
     backward via $F^{(i)}[0, t](Y) \leftarrow \max(F^{(i)}[0, t](Y), E_z F^{(i)}[0, t+1](Yz))$.
   - For $1 \le c \le 10$, simultaneous base flip
     $\sigma: (A, C, G, U) \mapsto (C, A, U, G)$ preserves legal pairs, so
     $F^{(i)}[c, t](X, Y) = F^{(i)}[c, t](\sigma(X), \sigma(Y))$ and only
     $X[0] \in \{A, G\}$ is computed. At each $(c, t)$ with $0 \le t \le m_c$,
     $Z[t](X, Y)$ takes the maximum over:
     1. discarding $X[-1]$: $F^{(i)}[c - 1, t](X[:-1], Y) - \mu$;
     2. forgetting the gap into $B(XY)$ or (if $c + t \le 13$) $J^{(i-1)}(XY)$
        (with $B(XY)$ dominated by $J^{(i-1)}(XY)$ for $5 \le c + t \le 13$);
     3. pairing $X[-1]$ with $Y[j - 1]$ ($1 \le j \le t$) when compatible, with
        `ML1` folding of $Y[:j-1]$ when $j \ge 6$:
        $$D + [j \ge 6]\, D \cdot N[j - 1](Y[:j-1]) - (j + 1)\mu + F^{(i)}[c - 1, t - j](X[:-1], Y[j:]);$$
     4. if $i \ge 2$ and $1 \le t \le 13$, **`ML3` recursive multi-branch
        multiloop**:
        $$F^{(i-1)}[c, 0](X, \varepsilon) + J^{(i-1)}[t](Y)$$
        (with exact `int32` clamping at $-32768$ where needed).
     When $c + m_c = 13$, the top slice $t = m_c$ is streamed in chunks via
     `CGScratch.zc` and immediately averaged into $Z[m_c - 1]$; backward
     averaging over $t = m_c - 1, \dots, 0$ completes $F^{(i)}[c, \cdot]$.
     Slices $t \in \{0, 1, 2\}$ are retained in `F_ret`, and $t = 0$ is saved
     in `F_save` for pass $i + 1$.
2. **Strided Gauss-Seidel $8$-way L2-tiled extension $J^{(i)}$ (`extend_j13_vec8_gs`)**:
   partition the $2048$ even-leading $6$-letter prefix tiles $q$ into $n_i = 16$
   disjoint strided batches $\mathcal{B}_0, \dots, \mathcal{B}_{15}$ (together
   with their odd-leading XOR flips $\sigma(\mathcal{B}_{\text{bi}})$).
   Let $J^{(i, -1)} := J^{(i-1)}$. On batch $\text{bi} \in \{0, \dots, 15\}$,
   for $k = 14, \dots, K_i$, define $E^{(i,\text{bi})}(s)$ on $k$-letter words
   with prefix $s[:6] \in \mathcal{B}_{\text{bi}}$ using **only** $F^{(i)}$ and
   the frozen start-of-batch snapshot $J^{(i, \text{bi}-1)}$ (`cache[w, 0]`) by
   taking the maximum over:
   - stopped suffix folds:
     $J^{(i, \text{bi}-1)}[k - c](s[c:]) + F^{(i)}[c, 0](s[:c], \varepsilon)$
     for $\max(1, k - 13) \le c \le \min(10, k - 3)$;
   - interior direct folds:
     $B[w](s[c : k - t]) + F^{(i)}[c, t](s[:c], s[k - t:])$ for $t \in \{1, 2\}$,
     $w = k - c - t$, over `W16_PAIRS = ((13, 2), (12, 2), (11, 1), (11, 2), (10, 1), (10, 2))`
     at $k = 16$, `W15_TOP_PAIRS` / `W15_SUB_PAIRS` at $k = 15$, and
     `W14_TOP_PAIRS` / `W14_SUB_PAIRS` at $k = 14$;
   - reading one more letter when $k < K_i$: $E_z E^{(i,\text{bi})}(sz)$.

   At the end of batch $\text{bi}$, update $J^{(i, \text{bi})}[13](s) = \max(J^{(i, \text{bi}-1)}[13](s), E_z E^{(i, \text{bi})}(sz))$
   on $s[:6] \in \mathcal{B}_{\text{bi}} \cup \sigma(\mathcal{B}_{\text{bi}})$,
   propagate downward via $J^{(i, \text{bi})}[k] = \max(J^{(i, \text{bi}-1)}[k], E_z J^{(i, \text{bi})}[k+1])$
   for $k = 12, \dots, 1$, and refresh `cache[w, 0]`. Setting
   $J^{(i)} := J^{(i, 15)}$ completes pass $i$. Because every batch $\text{bi}$
   reads strictly from $F^{(i)}$ and the prior snapshot $J^{(i, \text{bi}-1)}$,
   the combined pass-and-batch dependency graph is strictly finite and acyclic.

## Single-shape width-14 `(7, 7)` outer Bellman operator

Let $A = 7$ and $\mathcal{S}_{14} = \{A, C, G, U\}^7 \times \{A, C, G, U\}^7$
($4^{14} = 268{,}435{,}456$ states). A symmetric, flip-invariant potential
$H: \mathcal{S}_{14} \to \mathbb{Z}$ satisfies
$H(L, R) = H(R, L) = H(\sigma(L), \sigma(R))$ and is stored in a single
Klein-4 packed `int16` array of shape `(8193, 8192)` ($67{,}117{,}056$ entries,
$128\text{ MiB}$).

Given a read-only potential $H$, one application of the certifying Bellman
operator $T(H)$ (`sweep_1shape` with `C_req=4, r_max=5, j_R=(0,1,2,3),
j_L=(1,2,3), delL_max=4, keep_B=(5,7)`) evaluates:

1. **Refill (`refill_1shape`)**: defines $U(L, R)$ for all $a, b \le 7$ by
   $U(L, R) = H(L, R)$ at $(7, 7)$ and, for $a + b < 14$,
   $$U(L, R) = \max\Bigl([a < 7]\, E_z U(Lz, R),\; [b < 7]\, E_z U(L, Rz)\Bigr).$$
2. **Outer returning gaps (`build_gaps_outer`)**: for $M = 7, C = 4, r_{\max} = 5$,
   set $Q(\varepsilon, Y, R) = U(Y, R)$. For $1 \le |X| = c \le 4$, let
   $r_c = \min(7 - c, 5) \in \{5, 5, 4, 3\}$. For $|Y| < r_c$,
   $Q(X, Y, R) = E_z Q(X, Yz, R)$, and at $|Y| = r_c$,
   $$Q(X, Y, R) = \max\Bigl(U(XY, R),\; Q(X[:-1], Y, R) - \mu,\; \max_{\substack{1 \le j \le r_c \\ \text{pair}(X[-1], Y[j-1])}} \bigl(D - (j+1)\mu + Q(X[:-1], Y[j:], R)\bigr)\Bigr).$$
3. **Decision state $V(L, R)$ at $(8, 7)$**: takes the maximum over:
   - **Left deletion (`delL[0..3]`)**:
     $\max_{0 \le \text{pos} \le 3} \bigl(H(L[:\text{pos}] + L[\text{pos}+1:], R) - \mu\bigr)$;
   - **Dual-side extreme pairing**:
     $\max_{0 \le j \le 3,\, \text{pair}(L[0], R[j])} \bigl(D - (j+2)\mu + U(L[1:], R[j+1:])\bigr)$
     and
     $\max_{1 \le j \le 3,\, \text{pair}(R[0], L[j])} \bigl(D - (j+2)\mu + U(L[j+1:], R[1:])\bigr)$;
   - **Local stopped fold on $L$**:
     $\max_{0 \le c \le 4} \bigl(J^{(11)}[8 - c](L[c:]) + Q(L[:c], \varepsilon, R)\bigr)$;
   - **Direct prefix fold on $L$**:
     $\max_{k \in \{5, 7\}} \bigl(B[k](L[:k]) + U(L[k:], R)\bigr)$.
4. **Symmetric Jacobi update**:
   $$T(H)(L, R) = \max\Bigl(E_z V(Lz, R),\; E_z V(Rz, L)\Bigr) \qquad (|L| = 7,\, |R| = 7).$$

## Finite-horizon guard and telescoping proof

Let $b_i$ upper-bound fresh letters read by $J^{(i)}(s)$ ($1 \le |s| \le 13$)
and $f_i$ upper-bound fresh letters read by $F^{(i)}[c, t](X, Y)$
($0 \le c \le 10$, $0 \le t \le \min(13 - c, 11)$):

- $b_0 = 12$;
- on pass $i = 1$ ($F_{\text{prev}} = \text{None}$):
  $f_1(0) = 11 + b_0 = 23$, and
  $f_1 = 23 + \sum_{c=1}^{10} \min(13 - c, 11) = 23 + 74 = 97$;
- on pass $i \ge 2$ (`save_skip=False`, `ML3` only):
  $f_i = \sum_{c=1}^{10} \min(13 - c, 11) + f_{i-1} + b_{i-1} = 74 + f_{i-1} + b_{i-1}$;
- across the $n_i = 16$ strictly acyclic Strided-GS batches within pass $i$,
  starting from $b_{i,-1} := b_{i-1}$, each batch $\text{bi} \in \{0, \dots, 15\}$
  updates $Z[13]$ and drops down at most $12$ steps to $Z[1]$, reading at most
  $b_{i,\text{bi}} = (K_i - 1) + f_i + b_{i,\text{bi}-1}$ fresh letters, so
  $b_i = b_{i,15} = b_{i-1} + 16\,(K_i - 1 + f_i)$.

Evaluating this exact integer recurrence over `LOCAL_SCHED` yields $f_1 = 97$,
$b_1 = 1{,}772$, $f_2 = 1{,}943$, $b_2 = 33{,}084$, $\dots$,
$f_{11} = 377{,}485{,}246{,}817{,}101$, and
$$b_{11} = 6{,}396{,}212{,}664{,}082{,}284.$$

In one outer certifying Bellman step $T(H)$ from $(7, 7)$:
- reading one letter to enter $(8, 7)$ takes $1$ fresh read;
- in $Q(X, \varepsilon, R)$ ($C = 4, r_{\max} = 5$): $q(0) = 7$ (refilling
  $U(0, 7)$ to $(7, 7)$) and $q(c) = r_c + q(c - 1)$ gives
  $q(4) = 7 + (5 + 5 + 4 + 3) = 24$;
- all other moves (deletions, extreme pairings, direct prefix folds $B[5], B[7]$)
  consume $\le 7$ bases and read $\le 7$ refill bases.

Hence every outer Bellman step from $(7, 7)$ reads at most
$$R_{\text{step}} = 1 + b_{11} + 24 = 6{,}396{,}212{,}664{,}082{,}309$$
fresh letters. Set the fixed finite guard constant
$$C := R_{\text{step}} + 4 = 6{,}396{,}212{,}664{,}082{,}313.$$

On a random strand $S$ of length $n > C + 14$, reveal the first $7$ letters
from the left and the first $7$ letters from the right to obtain initial state
$X_0 = (L_0, R_0) \in \mathcal{S}_{14}$ with $M_0 = n - 14$ unread middle
letters. While $M_t \ge C$, execute the achieving legal policy for $T(H)(X_t)$,
emitting $\Delta P_t$ pairs and consuming $\Delta D_t \ge 1$ letters to reach a
new width-14 state $X_{t+1} \in \mathcal{S}_{14}$ with
$M_{t+1} = M_t - \Delta D_t \ge 4$. Because every Bellman step consumes at
least $1$ letter, the loop terminates at a bounded stopping time $\tau \le n$.

All warmup sweeps serve only to construct a candidate integer table $H$. On the
final certifying sweep (sweep `15`), `H` is locked read-only
(`H.flags.writeable = False`) *before* calling `sweep_1shape`, and the exact
Jacobi operator verifies
$$\min_{(L, R) \in \mathcal{S}_{14}} \bigl(T(H)(L, R) - H(L, R)\bigr) = 0 \ge 0$$
(with `sum = +210,313,845`, `mean = +3.134`, and $H \in [-18712, +11136]$). By
Klein-4 symmetry, $T(H)(X) \ge H(X)$ holds at every state
$X \in \mathcal{S}_{14}$. Therefore each step satisfies
$$\mathbb{E}\bigl[D\,\Delta P_t - \mu\,\Delta D_t + H(X_{t+1}) \mid \mathcal{F}_t\bigr] \ge T(H)(X_t) \ge H(X_t).$$
Summing from $t = 0$ to $\tau - 1$ and taking expectations gives
$$D\,\mathbb{E}[P_\tau] - \mu\,\mathbb{E}[D_\tau] + \mathbb{E}[H(X_\tau)] \ge \mathbb{E}[H(X_0)].$$
At termination, at most $C + 14$ letters remain unconsumed, so
$D_\tau \ge n - (C + 14)$ and $|H(X)| \le 18712$ everywhere, giving
$$D\,\mathbb{E}[M(S)] \ge D\,\mathbb{E}[P_\tau] \ge \mu(n - C - 14) - 37424.$$
Dividing by $Dn$ and taking $n \to \infty$ proves
$$\beta = \lim_{n \to \infty} \frac{\mathbb{E}[M(S)]}{n} \ge \frac{\mu}{D} = \frac{1785}{5000} = \frac{357}{1000} = 0.357.$$

## Overflow safety and built-in self-audits

- **Pure exact integer arithmetic**: `run.py` imports only Python 3.12 stdlib
  (`fractions`, `functools`, `gc`, `json`, `os`, `random`, `resource`, `sys`,
  `time`) plus `numpy` (`int8`, `int16`, `int32`, `bool`). Static AST
  inspection confirms `0` float/complex literals, `0` `/` division nodes, and
  `0` banned imports/calls (`float`, `ctypes`, `subprocess`, etc.). Running
  with `-O` or `-OO` exits immediately with status `1` and `0 B` stdout/stderr
  (`if not __debug__: raise SystemExit(1)`).
- **Explicit `int16` overflow guards**: every `int16` addition and packing step
  in `closed_gap_half`, `extend_j13_vec8_gs`, `build_gaps_outer`, and
  `sweep_1shape` asserts exact minimum/maximum operand bounds inside
  $[-32768, 32767]$ (with exact `int32` lower clamping at $-32768$ on `ML1`/`ML3`
  additions where applicable).
- **Runtime self-audits executed on every invocation**:
  1. Exact Nussinov sums: `N[11].sum() == 10,143,452`,
     `N[12].sum() == 46,654,976`, `N[13].sum() == 209,770,788`,
     `N[13].max() == 5`, and `(np.int32(-5) >> 2) == -2`.
  2. `controls(N)`: independent memoized Nussinov DP + traceback on 50 random
     words per length $k = 0 \dots 13$; explicit spacing-3 vs spacing-4 check;
     gap pops $c = 1 \dots 10$ including `ML1` internal hairpins ($j \ge 6$);
     explicit `HP[5, 6]` + `ML1` + `ML3` + `delL[0..7]` traceback in both
     orientations; and 150 random 600-letter executions verifying zero
     crossings, disjoint endpoints, distance $\ge 4$, and exact pair counts.
  3. `audit_closed_gap_engine`: bit-for-bit scalar recurrence audit of
     `closed_gap_half` at `K_gap = 6, r_gap = 5, c_max = 5` covering
     `F_prev = None`, `F_prev != None` (`ML1 + ML3 + skip-Y[0]`), and proving
     `j_dominates_n=True` equals `j_dominates_n=False` bit-for-bit.
  4. `scalar_audit_outer`: low-RAM (`< 8 MiB`) bit-for-bit scalar recurrence
     audit of `sweep_1shape` (including full `refill_1shape` cross-verification
     against exact $1024 \times 1024$ drops at $A = 5$, Klein-4 packing,
     hoisted `u74_j2`/`u73_j3`, `HP[5, 6]`, and `delL`) at $A = 5$ and $A = 6$,
     plus direct bit-for-bit audit of `build_gaps_outer` at `max_forget = 7,
     C = 5, r_max = 6` (`Outer ML1 N[5]`).
  5. Live zero-RAM Strided-GS audit (`_eval_scalar_k`): verifies both an
     even-leading-base word and its odd XOR complement against the literal
     scalar recurrence during batch `bi = 5` on pass `1` (`K_ext = 14`),
     pass `2` (`K_ext = 15`), and pass `4` (`K_ext = 16`).
  6. Exact read-only Jacobi check: `H.flags.writeable = False` prior to every
     `CERT` sweep, asserting `not H.flags.writeable and vm0 >= 0` on completion.

## Verification

Verified inside the official offline container mounting only `run.py:ro`:

```bash
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges \
  -v "$PWD/run.py:/work/run.py:ro" -w /work \
  lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

Observed results:
- **Official offline 1-CPU Docker verification (`run.py:ro` only, final staged
  file)**: exit `0`, wall `489.56 s` (`488.477 s` inner, `318.719 s` CPU while
  sharing the local `2`-vCPU / `3.81`-GiB Docker Desktop VM with `4–5` other
  active `lts-biology-run` containers at host loadavg `13.4–16.0`), peak Linux
  RSS **`682,900 KiB` (`666.89 MiB`)**, final local `p 11`
  $J_4\text{ sum} = -740{,}722$ ($J_4 = -2893.45$, $\max J_6 = +950$),
  certified on read-only Jacobi **sweep `15`** (`H.flags.writeable = False`)
  with `vm0 = 0`, `sum = +210,313,845` (`mean = +3.134`),
  `range = (-18712, 11136)`, stdout `34 B`: `{"interval": ["357/1000", "1/2"]}`.
- **Earlier 4-container Docker run (identical local/outer engine prior to the
  `save_skip=False` `-43 MiB` RSS trim)**: exit `0`, wall `356.82 s`
  (`355.944 s` inner, `228.558 s` CPU under 4-container contention on the same
  `2`-vCPU VM), peak Linux RSS `726,768 KiB` (`709.73 MiB`), certified on
  read-only Jacobi sweep `15` (`vm0 = 0`), byte-identical `34 B` stdout.
- **Uncontended single-container timing**: `~172–190 s` on a dedicated 1-CPU
  Apple Silicon Docker slot (vs `407–411 s` for the earlier two-shape
  `{(7, 7), (8, 6)}` prototype—a **`~2.2–2.4×` speedup** and **`-68 MiB` lower
  peak RSS**). Note that saturating the local `2`-vCPU / `3.81`-GiB Docker VM
  with `4–6` simultaneous `lts-biology-run` containers inflates wall time by
  `2–4×` (a second back-to-back replay attempted during a `loadavg 16–26` /
  4-container spike hit `timeout 600` at `p 11`/outer, while verifying `p 1..p 11`
  bit-for-bit identical); running standalone on a dedicated 1-CPU runner
  (including GitHub Actions CI) stays well inside `600 s`.
- **Sole stdout line**: `{"interval": ["357/1000", "1/2"]}` (`34 B`,
  byte-for-byte identical to `claim.json`).
- **Assertion guard**: both `python -I -O run.py` and `python -I -OO run.py`
  inside the same offline container exit with status `1` and `0 B` stdout and
  stderr.
