# $K = 14 / K_{\text{ext}} = 17$ XOR-half multiloop local + two-shape width-14 `{(7, 7), (8, 6)}` Bellman bound of `447/1250` for the random RNA constant

For independent uniform letters in $\{A, C, G, U\}$, the certified enclosure is
$[447/1250, 1/2]$. The lower endpoint is
$$447/1250 = 1788/5000 = 0.3576,$$
strictly improving the prior #1 lower bound $893/2500 = 0.3572$ in **#1084 (mrcoven94-23)** by
$+1/2500 = +0.0004$, improving $357/1000 = 0.357$ in **#1004 (mrcoven94-22)** by
$+3/5000 = +0.0006$, improving $223/625 = 0.3568$ in **#798 (mrcoven94-13)** by
$+1/1250 = +0.0008$, improving $89/250 = 0.356$ in **#752 (mrcoven94-12)** by
$+1/625 = +0.0016$, improving $222/625 = 0.3552$ in **#645 (AlfredMelson)** by
$+3/1250 = +0.0024$, and improving $71/200 = 0.355$ in **#638 (mrcoven94-7)** by
$+13/5000 = +0.0026$. The upper endpoint $1/2$ uses only disjointness of pair
endpoints. Neither endpoint depends on any external table or prior numeric
certificate.

## What changed

While **#1084 (mrcoven94-23)** reached $893/2500 = 0.3572$ by pairing the
$K = 13 / K_{\text{ext}} = 16$ local stopped-fold engine with the zero-mmap
two-shape `{(7, 7), (8, 6)}` outer Bellman operator, pure $K = 13$ local tables
stall below $0.3575$ even against full two-shape `{(7, 7), (8, 6)}`. Breaking
past both $0.3575$ and $0.3576$ in a single step to **$447/1250 = 0.3576$**
inside the official offline 1-CPU `2 GiB` container in **`212.4 s` wall
(`211.2 s` CPU)** and **`1,164.33 MiB`** peak Linux RSS upgrades Phase 1 to a
**$K = 14$ XOR-half multiloop local stopped-fold engine with $K_{\text{gap}} = 14$
gap lookahead (`ML1 + ML3 + skip`) and $K_{\text{ext}} = 17$ L2-tiled zero-mmap
Strided Gauss-Seidel passes**, coupled to the audited zero-mmap two-shape
`{(7, 7), (8, 6)}` outer Bellman verifier, in pure exact integer arithmetic
(`Python 3.12` standard library + `numpy`, zero floating-point operations,
zero `/`, zero `ctypes`):

1. **Exact XOR-half length-14 Nussinov & stopped-fold tables (`scores_half_14`, `init_J14`)**:
   - Exploits simultaneous base-flip invariance
     $\sigma: (A, C, G, U) \mapsto (C, A, U, G)$ to compute and store exact
     length-14 Nussinov scores $N[14]_{\text{half}}$ (`s[0] in {A, G}`, shape
     `(2, P[13])`, `int8`, `128 MiB`, verified exact half-sum
     `N14_h.sum() == 468,301,331`, full sum `936,602,662`, `max == 5`) and
     stopped-fold table $J^{(i)}[14]_{\text{half}}$ (`(2, P[13])`, `int16`,
     `256 MiB`) in half the memory and compute of a full length-14 table.
2. **$K_{\text{gap}} = 14$ multiloop closed-gap engine with `ML1 + ML3 + skip` (`closed_gap_half_k14`)**:
   - Extends `closed_gap_half` directly to $K_{\text{gap}} = 14$ with
     $r_{\text{gap}} = 11$ and $c_{\max} = 11$ ($c_{\max} = 10$ on pass `1` at
     $K_{\text{gap}} = 13$), reading $J^{(i-1)}[14]_{\text{half}}$ directly at
     $c + t = 14$ without materializing any $P[12]$-sized layer.
   - Combines `ML1` internal hairpin folding ($j \ge 6$), `ML3` recursive
     multi-branch junctions ($F^{(i-1)}[c, 0] + J^{(i-1)}[t]$), and
     trailing-letter `skip` (`save_t_max = 2`, discarding $Y[0]$ into
     $F^{(i-1)}[c, t - 1] - \mu$ for $t \in \{1, 2\}$), using a single
     reusable scratch pool `CGScratch14`.
3. **L2-tiled zero-mmap $K_{\text{ext}} = 17$ Strided-GS extension (`extend_j14_vec8_gs`, `nb = 64`, `n_rblk17 = 8`)**:
   - Evaluates direct $k = 14$ splits (`store_16 = True`) plus length-$15, 16, 17$
     extensions over the $8$-pass schedule
     `LOCAL_SCHED = [(15, 13, 64)] + [(16, 14, 64)] * 3 + [(17, 14, 64)] * 4`,
     with `C_MAX_17 = 10`, top-level interior excision
     `W17_PAIRS = ((14, 2), (13, 2), (12, 2))`, and trimmed $t = 2$-only
     sublevels (`W16_PAIRS`, `W15_SUB_PAIRS`, `W14_SUB_PAIRS`).
   - Uses a `4 MiB` acyclic batch commit buffer `j14_upd` into `J14_h` with
     live propagation into `J[13]` and `cache[13, 0]`, pre-allocated zero-mmap
     slice buffers (`buf_j14_d3/d4/d5`, `buf_n14_t2`, `buf_n13_t2`,
     `buf_n12_t2`, `buf_n13_d5`, `buf_n12_d4`) in `get_aslice`, and L2-cache
     tiling `n_rblk17 = 8` (`2 MiB + 2 MiB` working set).
   - Lifts local quality to **$J_4 = -2947.79$** (`J4_sum = -754,634`,
     $\max J_6 = +848$) in **`115.5 s` CPU** (`19.3–21.2 s` per length-$17$
     pass inside Docker), then frees all $K \ge 10$ tables (`Fp`, `N14_h`,
     `J14_h`, `N[9:]`, `J[10..13]`) via `gc.collect()` before Phase 2 so peak
     Linux RSS stays at **`1,164.33 MiB`** (`1,192,276 KiB`, $> 880\text{ MiB}$
     below the `2 GiB` cap).
4. **Zero-mmap two-shape `{(7, 7), (8, 6)}` outer Bellman verifier (`sweep_2shape_zm`)**:
   - Retains the exact audited `CERT_CFG` operator from **#1084 (mrcoven94-23)**
     (`C7 = 5`, `C6 = 5`, `C8 = 3`, `r_max7 = 6` with `Outer ML1 N[5]`,
     `r_max6 = 5`, `delL[0..2]`, `delR[0]`, `B_L[5, 7]`, `B_R[5]`,
     `j_R7 = (0, 1, 2, 3)`, `j_L7 = (1, 2)`, `j_R6 = (0, 1)`, `j_L6 = (1,)`),
     warmed up via `H5` ($6$ sweeps) $\to$ `H6` ($7$ sweeps) $\to$ `H13` grow
     $\to$ `lift_add_symH` $\to$ $9$ fast single-shape sweeps $\to$ $1$
     `extract_H1` sweep $\to$ $9$ two-shape Gauss-Seidel sweeps.
   - Certifies directly on **sweep `10`** with **both `H0` and `H1` locked
     read-only** (`H0.flags.writeable = False`, `H1.flags.writeable = False`)
     under exact simultaneous Jacobi evaluation:
     - **`vm0 = 0 >= 0`**, total excess drift `vs0 = +169,843,636`
       (`mean0 = +2.531` per Klein-4 state), $H_0 \in [-19012, +10895]$;
     - **`vm1 = 0 >= 0`**, total excess drift `vs1 = +322,839,844`
       (`mean1 = +2.405` per XOR-half state), $H_1 \in [-19005, +10786]$.

## Credits

This builds directly on the lower-bound lineage established in:

- **#1084 (mrcoven94-23)**, which reached $893/2500 = 0.3572$ by introducing
  the zero-mmap cache-tuned two-shape `{(7, 7), (8, 6)}` outer Bellman engine
  with right-side direct prefix folding `B_R[5]`, `C8 = 3` right-side returning
  gaps, and outer `ML1` hairpin folding `N[5]`;
- **#1004 (mrcoven94-22)**, which broke $0.357$ ($357/1000$) via the full
  $K = 13$ multiloop local stopped-fold engine (`ML1` + `ML3`, `W16_PAIRS`
  with length-$13$ interior excision, $8$-way L2-tiled Strided Gauss-Seidel)
  paired with a single-shape `(7, 7)` outer verifier;
- **#798 (mrcoven94-13)**, which raised the certificate to $223/625 = 0.3568$
  via multiloop local stopped folds (`ML1` + `ML3`) in exact `int16` and the
  Klein-4 packed width-14 $(7, 7)$ Bellman operator with first-order additive
  lifting;
- **#752 (mrcoven94-12)**, which raised the width-13 certificate to
  $89/250 = 0.356$ via uncapped local gap lookahead (`K_gap = 12`,
  `r_gap = 11`, `c_max = 10`), length-12 interior excision, and the upgraded
  width-13 $(7, 6)$ Bellman operator;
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

The upper-bound work in **#966 (mrcoven94-21)**, **#863 (mrcoven94-14)**,
**#628 (mrcoven94-6)**, **#580 (mrcoven94-4)**, and **#471 (mrcoven94-2)**—as
well as independent upper-bound PRs **#655**, **#673**, **#685**, and
**#691**—is independent and is not invoked here.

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

* **Live deletion (`delL`, `delR`)**: discarding any live position
  $L[\text{pos}]$ ($\text{pos} \in \{0, 1, 2\}$) or $R[0]$ (at $(8, 7)$)
  removes it unpaired, strictly preserves the relative order of all surviving
  positions, and never decreases original coordinate distances between any two
  surviving positions.
* **Dual-side extreme pairing**: at $(L_8, R_7)$ or $(L_9, R_6)$, pairing
  $L[0]$ with $R[j]$ ($j \in \{0, 1, 2, 3\}$ at $(8, 7)$ and
  $j \in \{0, 1\}$ at $(9, 6)$) and discarding $R[0 \dots j-1]$ places
  $R[0 \dots j-1]$ strictly outside the arc $(L[0], R[j])$ and all surviving
  live positions strictly inside it; symmetrically, pairing $R[0]$ with $L[j]$
  ($j \in \{1, 2\}$ at $(8, 7)$ and $j = 1$ at $(9, 6)$) and discarding
  $L[0 \dots j-1]$ places $L[0 \dots j-1]$ strictly outside $(L[j], R[0])$ and
  all surviving live positions strictly inside it. With at least $4$ unread
  middle bases remaining, at least $10 + 4 = 14$ bases lie strictly between the
  paired endpoints, so original distance is at least $15 \ge 4$.
* **Contiguous block folding (`B_L`, `B_R`)**: folding and removing a
  contiguous live block $V$ from either the left end ($L[:k]$ for
  $k \in \{5, 7\}$) or the right end ($R[:5]$ at $(8, 7)$) leaves no live
  position inside any arc of $V$. Any subsequent arc either encloses all of $V$
  or misses $V$ completely, and distances in the remaining live list
  lower-bound distances in original coordinates.
* **Gaps, multiloop pops (`ML1`), trailing-letter skips (`skip`), multi-branch
  junctions (`ML3`), and forgetting**: when a contiguous block of at least $5$
  positions has been completely consumed between a saved prefix $X$ and a
  trailing word $Y$, the last base $x = X[-1]$ can pair with $Y[j - 1]$ for any
  $1 \le j \le |Y|$ if compatible (original distance at least $5 + j \ge 6$),
  enclosing both the intervening consumed gap and the contiguous block
  $Y[0 \dots j-2]$. When $j \ge 6$, folding $Y[0 \dots j-2]$ with an optimal
  non-crossing matching $N[j - 1](Y[:j-1])$ (`ML1`, used in both
  `closed_gap_half_k14` and outer `G7`/`G8`) places all internal arcs strictly
  within $Y[0 \dots j-2]$, disjoint from the consumed gap and strictly inside
  $(x, Y[j - 1])$. Discarding $x$ widens the consumed gap on the left;
  discarding $Y[0]$ (`skip`, moving from $(X, Y)$ to $(X, Y[1:])$ at pass
  $i - 1$ for $|Y| \in \{1, 2\}$) widens the contiguous consumed gap on the
  right by $1$ base without altering $X$ or the remaining live suffix $Y[1:]$.
  Running a second stopped fold $J^{(i-1)}[|Y|](Y)$ (`ML3`) consumes $Y$ and
  its fresh suffix into a contiguous consumed block immediately adjacent to the
  existing gap, merging both into a single contiguous consumed gap of width
  $\ge 10$ between $X$ and the unread stream. Forgetting the gap concatenates
  the surviving $X$ and $Y$ and enforces subsequent distances on the shortened
  list.
* **Recursive stopped folds**: each inner stopped fold acts past its saved
  prefix, consumes all letters passed to it plus all fresh letters it reveals,
  and consumes at least $5$ positions in total, producing a contiguous consumed
  gap of width at least $5$. Induction on passes, Strided-GS batches, pops,
  skips, and multiloop calls ensures disjoint endpoints, distance $\ge 4$, and
  zero crossings.

## Integer payoffs

Set $D = 5000$ and $\mu = 1788$ (so $\mu / D = 1788/5000 = 447/1250 = 0.3576$).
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
By flip invariance $N[14](s) = N[14](\sigma(s))$, `scores_half_14(N)` evaluates
the exact length-14 Nussinov recurrence on the $2 \cdot 4^{13} = 134{,}217{,}728$
words with leading base $s[0] \in \{A, G\}$ (verified by exact half-sum
`N14_h.sum() == 468,301,331` and `N14_h.max() == 5`). Define
$B[k](s) = D N[k](s) - \mu |s|$ for $0 \le k \le 14$.

## Multiloop $K = 14 / K_{\text{ext}} = 17$ local stopped-fold policies (`nb = 64` Strided-GS)

For $1 \le |s| \le 14$, $J^{(i)}(s)$ lower-bounds the expected payoff of a
stopped fold that starts from known prefix $s$, consumes all of $s$ and all
fresh letters it reveals, and consumes at least $5$ positions in total, with
$J^{(i)}[14]$ stored in XOR-half form `J14_h` of shape `(2, P[13])`.

The base table $J^{(0)}$ (`init_J14`) sets $J^{(0)}[14](s) = B[14](s)$ on
$s[0] \in \{A, G\}$, propagates to $J^{(0)}[13]$ via
$\max(B[13](s), E_z J^{(0)}[14](sz))$ (restoring odd-leading words via flip
symmetry), and for $k = 12, \dots, 1$ sets $J^{(0)}(s) = E_z J^{(0)}(sz)$ for
$k < 5$ and $J^{(0)}(s) = \max(B(s), E_z J^{(0)}(sz))$ for $5 \le k \le 12$.
Because stopping directly is disallowed for $k < 5$, every entry of $J^{(0)}$
consumes at least $5$ letters; the same holds for all $J^{(i)}$ by induction,
and $J^{(i)}[k] \ge B[k]$ holds for all $5 \le k \le 14$ (`j_dominates_n=True`).

The script executes $P = 8$ passes with schedule
$$(K_1, K_{\text{gap},1}, n_1), \dots, (K_8, K_{\text{gap},8}, n_8) = (15, 13, 64),\; \underbrace{(16, 14, 64), \dots, (16, 14, 64)}_{3},\; \underbrace{(17, 14, 64), \dots, (17, 14, 64)}_{4}.$$

On pass $i \in \{1, \dots, 8\}$, given $J = J^{(i-1)}$ (with $J^{(i-1)}[14]_{\text{half}}$
supplied when $K_{\text{gap},i} = 14$) and saved gap slices
$F_{\text{prev}} = \{F^{(i-1)}[c, 0..1]\}_{c=1}^{c_{\max, i-1}}$ (with
$F^{(0)} = \text{None}$), let $c_{\max, i} = 10$ if $K_{\text{gap},i} = 13$ and
$c_{\max, i} = 11$ if $K_{\text{gap},i} = 14$:

1. **Multiloop closed-gap table $F^{(i)}[c, t](X, Y)$ (`closed_gap_half_k14`)**:
   computed for $0 \le c \le c_{\max, i}$ and
   $0 \le t \le m_c := \min(K_{\text{gap}, i} - c, 11)$ (lookahead
   $r_{\text{gap}} = 11$):
   - For $c = 0$, $F^{(i)}[0, t](Y)$ starts from $\max(B(Y), J^{(i-1)}(Y))$
     (omitting $J^{(i-1)}$ at $t = 0$) and propagates backward via
     $F^{(i)}[0, t](Y) \leftarrow \max(F^{(i)}[0, t](Y), E_z F^{(i)}[0, t+1](Yz))$.
   - For $1 \le c \le c_{\max, i}$, by flip symmetry
     $F^{(i)}[c, t](X, Y) = F^{(i)}[c, t](\sigma(X), \sigma(Y))$ only
     $X[0] \in \{A, G\}$ is computed. At each $(c, t)$ with $0 \le t \le m_c$
     (streaming the top layer $c + t = K_{\text{gap}, i}$ directly into
     $Z[m_c - 1]$ without storing a full $P[m_c]$ slice), $Z[t](X, Y)$ takes
     the maximum over:
     1. discarding $X[-1]$: $F^{(i)}[c - 1, t](X[:-1], Y) - \mu$;
     2. forgetting the gap into $B(XY)$ or (if $c + t \le K_{\text{gap}, i}$)
        $J^{(i-1)}(XY)$ (reading `J14_h` directly at $c + t = 14$);
     3. pairing $X[-1]$ with $Y[j - 1]$ ($1 \le j \le t$) when compatible, with
        `ML1` folding of $Y[:j-1]$ when $j \ge 6$:
        $$D + [j \ge 6]\, D \cdot N[j - 1](Y[:j-1]) - (j + 1)\mu + F^{(i)}[c - 1, t - j](X[:-1], Y[j:]);$$
     4. if $i \ge 2$, $c < \text{len}(F_{\text{prev}})$, and $t \in \{1, 2\}$,
        **trailing-letter `skip`**:
        $$F^{(i-1)}[c, t - 1](X, Y[1:]) - \mu;$$
     5. if $i \ge 2$, $c < \text{len}(F_{\text{prev}})$, and $1 \le t \le 13$,
        **`ML3` recursive multi-branch multiloop**:
        $$F^{(i-1)}[c, 0](X, \varepsilon) + J^{(i-1)}[t](Y)$$
        (with exact `int32` lower clamping at $-32768$ where needed).
     Slices $t \in \{0, 1, 2\}$ are retained in `F_ret`, and $t \in \{0, 1\}$
     are saved in `F_save` (`save_t_max = 2`) for pass $i + 1$.
2. **Strided Gauss-Seidel $8$-way L2-tiled extension $J^{(i)}$ (`extend_j14_vec8_gs`, `n_rblk16 = 2`, `n_rblk17 = 8`)**:
   partition the $2048$ even-leading $6$-letter prefix tiles $q$ into $n_i = 64$
   disjoint strided batches $\mathcal{B}_0, \dots, \mathcal{B}_{63}$.
   Let $J^{(i, -1)} := J^{(i-1)}$. On batch $\text{bi} \in \{0, \dots, 63\}$,
   for $k = 14, \dots, K_i$ (with $c \le 10$ at $k = 17$ via `C_MAX_17 = 10` and
   $c \le c_{\max, i}$ for $k \le 16$), define $E^{(i,\text{bi})}(s)$ on
   $k$-letter words with prefix $s[:6] \in \mathcal{B}_{\text{bi}}$ using
   **only** $F^{(i)}$ and the frozen start-of-batch snapshot
   $J^{(i, \text{bi}-1)}$ (`J14_h`, `cache[w, 0]`) by taking the maximum over:
   - stopped suffix folds:
     $J^{(i, \text{bi}-1)}[k - c](s[c:]) + F^{(i)}[c, 0](s[:c], \varepsilon)$
     for $\max(1, k - 14) \le c \le \min(c_{\max, k}, k - 3)$;
   - interior direct folds:
     $B[w](s[c : k - t]) + F^{(i)}[c, t](s[:c], s[k - t:])$ for $t \in \{1, 2\}$,
     $w = k - c - t$, over `W17_PAIRS = ((14, 2), (13, 2), (12, 2))` at $k = 17$,
     `W16_PAIRS = ((13, 2), (12, 2), (11, 2), (10, 2))` at $k = 16$,
     `W15_TOP_PAIRS` / `W15_SUB_PAIRS` at $k = 15$, and
     `W14_TOP_PAIRS` / `W14_SUB_PAIRS` at $k = 14$;
   - reading one more letter when $k < K_i$: $E_z E^{(i,\text{bi})}(sz)$.

   Every batch writes its length-14 candidate outputs into the `4 MiB` staging
   buffer `j14_upd` before committing at batch end via
   $J^{(i, \text{bi})}[14](s) = \max(J^{(i, \text{bi}-1)}[14](s), E^{(i, \text{bi})}(s))$
   on $s[:6] \in \mathcal{B}_{\text{bi}}$, propagates immediately into
   $J^{(i, \text{bi})}[13]$ (for both $\mathcal{B}_{\text{bi}}$ and its XOR
   flip $\sigma(\mathcal{B}_{\text{bi}})$) and `cache[13, 0]`, and after all
   $64$ batches propagates downward $J^{(i)}[k] = \max(J^{(i-1)}[k], E_z J^{(i)}[k+1])$
   for $k = 12, \dots, 1$. Because every batch $\text{bi}$ reads strictly from
   $F^{(i)}$ and the prior snapshot $J^{(i, \text{bi}-1)}$, the combined
   pass-and-batch dependency graph is strictly finite and acyclic.

## Two-shape width-14 `{(7, 7), (8, 6)}` outer Bellman operator

Let $A = 7$ and define the two-shape width-14 state space
$$\mathcal{S}_{14} = \bigl(\{A, C, G, U\}^7 \times \{A, C, G, U\}^7\bigr) \;\sqcup\; \bigl(\{A, C, G, U\}^8 \times \{A, C, G, U\}^6\bigr) \;\sqcup\; \bigl(\{A, C, G, U\}^6 \times \{A, C, G, U\}^8\bigr).$$
A symmetric, flip-invariant potential $(H_0, H_1)$ satisfies
$H_0(L, R) = H_0(R, L) = H_0(\sigma(L), \sigma(R))$ on $(7, 7)$ and
$H_1(L, R) = H_1(\sigma(L), \sigma(R))$ on $(8, 6)$ (with $(6, 8)$ identified
with $(8, 6)$ by reversing sides: $U(L_6, R_8) = H_1(R_8, L_6)$). `H0` is
stored in a Klein-4 packed `int16` array of shape `(8193, 8192)` ($128\text{ MiB}$)
and `H1` in an XOR-half packed `int16` array of shape `(32768, 4096)`
($256\text{ MiB}$).

Given read-only potentials $(H_0, H_1)$, one application of the certifying
two-shape Bellman operator $T(H_0, H_1) = (T_0(H_0, H_1), T_1(H_0, H_1))$
(`sweep_2shape_zm` with `CERT_CFG`) evaluates:

1. **Refill (`refill_2shape_zm`)**: defines $U(L, R)$ for all $(a, b)$ with
   $a + b \le 14$, $\max(a, b) \le 8$:
   - $U(L, R) = H_0(L, R)$ at $(7, 7)$, $U(L, R) = H_1(L, R)$ at $(8, 6)$, and
     $U(L, R) = H_1(R, L)$ at $(6, 8)$;
   - for $a + b < 14$,
     $$U(L, R) = \max\Bigl([a < 8]\, E_z U(Lz, R),\; [b < 8]\, E_z U(L, Rz)\Bigr),$$
     enforcing $U(L, R) = U(R, L)$ on diagonals $a = b$.
2. **Outer returning gaps (`build_gaps_outer_zm`, `build_G8_zm`)**: for each
   gap family $(M, C, r_{\max})$:
   - $Q_7(X, Y, R)$ on $(L, R)$ at $|R| = 7$: $M = 7, C_7 = 5, r_{\max, 7} = 6$
     (including `Outer ML1` folding $N[5]$ at $j = 6$ when $c = 1, r_1 = 6$);
   - $Q_8(X, Y, L)$ acting on $R$ at $|L| = 8$: $M = 6, C_8 = 3, r_{\max, 8} = 6$;
   - $Q_6(X, Y, R)$ on $(L, R)$ at $|R| = 6$: $M = 8, C_6 = 5, r_{\max, 6} = 5$.

   In each family, $Q(\varepsilon, Y, W) = U(Y, W)$ (or $U(W, Y)$ for $Q_8$).
   For $1 \le |X| = c \le C$, let $r_c = \min(M - c, r_{\max})$. For
   $|Y| < r_c$, $Q(X, Y, W) = E_z Q(X, Yz, W)$, and at $|Y| = r_c$,
   $$Q(X, Y, W) = \max\Bigl(U(XY, W),\; Q(X[:-1], Y, W) - \mu,\; \max_{\substack{1 \le j \le r_c \\ \text{pair}(X[-1], Y[j-1])}} \bigl(D + [j \ge 6]\, D \cdot N[j - 1](Y[:j-1]) - (j+1)\mu + Q(X[:-1], Y[j:], W)\bigr)\Bigr).$$
3. **Phase A — Decision state $V_{8,7}(L, R)$ at $(8, 7)$**: takes the maximum over:
   - **Left deletion (`delL[0..2]`)**:
     $\max_{0 \le \text{pos} \le 2} \bigl(H_0(L[:\text{pos}] + L[\text{pos}+1:], R) - \mu\bigr)$;
   - **Right deletion (`delR[0]`)**:
     $H_1(L, R[1:]) - \mu$;
   - **Dual-side extreme pairing**:
     $\max_{0 \le j \le 3,\, \text{pair}(L[0], R[j])} \bigl(D - (j+2)\mu + U(L[1:], R[j+1:])\bigr)$
     and
     $\max_{1 \le j \le 2,\, \text{pair}(R[0], L[j])} \bigl(D - (j+2)\mu + U(L[j+1:], R[1:])\bigr)$;
   - **Local stopped fold on $L$**:
     $\max_{0 \le c \le 5} \bigl(J^{(8)}[8 - c](L[c:]) + Q_7(L[:c], \varepsilon, R)\bigr)$;
   - **Local stopped fold on $R$ (`G8`)**:
     $\max_{0 \le c \le 3} \bigl(J^{(8)}[7 - c](R[c:]) + Q_8(R[:c], \varepsilon, L)\bigr)$;
   - **Direct prefix fold on $L$ (`B_L`)**:
     $\max_{k \in \{5, 7\}} \bigl(B[k](L[:k]) + U(L[k:], R)\bigr)$;
   - **Direct prefix fold on $R$ (`B_R`)**:
     $B[5](R[:5]) + U(L, R[5:])$.
4. **Phase B — Decision state $V_{9,6}(L, R)$ at $(9, 6)$**: takes the maximum over:
   - **Left deletion (`delL[0..2]`)**:
     $\max_{0 \le \text{pos} \le 2} \bigl(H_1(L[:\text{pos}] + L[\text{pos}+1:], R) - \mu\bigr)$;
   - **Dual-side extreme pairing**:
     $\max_{0 \le j \le 1,\, \text{pair}(L[0], R[j])} \bigl(D - (j+2)\mu + U(L[1:], R[j+1:])\bigr)$
     and
     $[\text{pair}(R[0], L[1])]\bigl(D - 3\mu + U(L[2:], R[1:])\bigr)$;
   - **Local stopped fold on $L$**:
     $\max_{0 \le c \le 5} \bigl(J^{(8)}[9 - c](L[c:]) + Q_6(L[:c], \varepsilon, R)\bigr)$;
   - **Direct prefix fold on $L$ (`B_L`)**:
     $\max_{k \in \{5, 7\}} \bigl(B[k](L[:k]) + U(L[k:], R)\bigr)$.
5. **Simultaneous two-shape Jacobi update**:
   $$T_0(H_0, H_1)(L, R) = \max\Bigl(E_z V_{8,7}(Lz, R),\; E_z V_{8,7}(Rz, L)\Bigr) \qquad (|L| = 7,\, |R| = 7),$$
   $$T_1(H_0, H_1)(L, R) = \max\Bigl(E_z V_{8,7}(L, Rz),\; E_z V_{9,6}(Lz, R)\Bigr) \qquad (|L| = 8,\, |R| = 6).$$

## Finite-horizon guard and telescoping proof

Let $b_i$ upper-bound fresh letters read by $J^{(i)}(s)$ ($1 \le |s| \le 14$)
and $f_i$ upper-bound fresh letters read by $F^{(i)}[c, t](X, Y)$
($0 \le c \le c_{\max, i}$, $0 \le t \le m_c = \min(K_{\text{gap}, i} - c, 11)$):

- $b_0 = 13$ (starting from $|s| = 14$ and propagating down to $|s| = 1$);
- on pass $i = 1$ ($K_{\text{gap}, 1} = 13, c_{\max, 1} = 10, F_{\text{prev}} = \text{None}$):
  $f_1 = (11 + b_0) + \sum_{c=1}^{10} \min(13 - c, 11) = 24 + 74 = 98$;
- on pass $i \ge 2$ ($K_{\text{gap}, i} = 14, c_{\max, i} = 11$, covering both
  `skip` into $F^{(i-1)}[c, t - 1]$ and `ML3` into $F^{(i-1)}[c, 0] + J^{(i-1)}[t]$,
  since $f_i(0) = 11 + b_{i-1} \le f_{i-1} + b_{i-1}$ and
  $\sum_{c=1}^{11} \min(14 - c, 11) = 85$):
  $$f_i = 85 + f_{i-1} + b_{i-1};$$
- across the $n_i = 64$ strictly acyclic Strided-GS batches within pass $i$,
  starting from $b_{i,-1} := b_{i-1}$, each batch $\text{bi} \in \{0, \dots, 63\}$
  reads at most $(K_i - 1) + f_i + b_{i,\text{bi}-1}$ fresh letters
  (conservatively counting all drops down to $|s| = 1$ on every batch), so
  $$b_i = b_{i-1} + 64\,(K_i - 1 + f_i).$$

Evaluating this exact integer recurrence over `LOCAL_SCHED` yields $f_1 = 98$,
$b_1 = 7{,}181$, $f_2 = 7{,}364$, $b_2 = 479{,}437$, $\dots$,
$f_8 = 609{,}062{,}233{,}761{,}232$, and
$$b_8 = 39{,}579{,}814{,}859{,}337{,}933.$$

In one outer certifying Bellman step $T(H_0, H_1)$ from $(7, 7)$ or $(8, 6)$:
- reading one letter to enter $(8, 7)$ or $(9, 6)$ takes $1$ fresh read;
- refilling $U(a, b)$ to $\mathcal{S}_{14}$ takes at most $14 - a - b$ fresh
  reads ($7$ from $(0, 7)$, $6$ from $(8, 0)$, $8$ from $(0, 6)$);
- in $Q_7$ ($C_7 = 5, r_{\max, 7} = 6$):
  $q_7(5) = 7 + (6 + 5 + 4 + 3 + 2) = 27$;
- in $Q_8$ ($C_8 = 3, r_{\max, 8} = 6$):
  $q_8(3) = 6 + (5 + 4 + 3) = 18$;
- in $Q_6$ ($C_6 = 5, r_{\max, 6} = 5$):
  $q_6(5) = 8 + (5 + 5 + 5 + 4 + 3) = 30$;
- all other moves (deletions `delL`/`delR`, extreme pairings, direct prefix
  folds $B_L[5, 7]$ and $B_R[5]$) consume $\le 7$ bases and read $\le 7$
  refill bases.

Hence every outer Bellman step from $\mathcal{S}_{14}$ reads at most
$$R_{\text{step}} = 1 + b_8 + 30 = 39{,}579{,}814{,}859{,}337{,}964$$
fresh letters. Set the fixed finite guard constant
$$C := R_{\text{step}} + 4 = 39{,}579{,}814{,}859{,}337{,}968.$$

On a random strand $S$ of length $n > C + 14$, reveal the first $7$ letters
from the left and the first $7$ letters from the right to obtain initial state
$X_0 = (L_0, R_0) \in \mathcal{S}_{14}$ with $M_0 = n - 14$ unread middle
letters. While $M_t \ge C$, execute the achieving legal policy for
$T(H_0, H_1)(X_t)$, emitting $\Delta P_t$ pairs and consuming $\Delta D_t \ge 1$
letters to reach a new width-14 state $X_{t+1} \in \mathcal{S}_{14}$ with
$M_{t+1} = M_t - \Delta D_t \ge 4$. Because every Bellman step consumes at
least $1$ letter, the loop terminates at a bounded stopping time $\tau \le n$.

All warmup and Gauss-Seidel sweeps (`sw = 1..9`) serve only to construct
candidate integer tables $(H_0, H_1)$. On the final certifying sweep
(**sweep `10`**), **both** `H0` and `H1` are locked read-only
(`H0.flags.writeable = False`, `H1.flags.writeable = False`) *before* calling
`sweep_2shape_zm(..., verify=True)`, remain locked on return, and the exact
simultaneous Jacobi operator verifies
$$\min_{(L, R) \in (7, 7)} \bigl(T_0(H_0, H_1)(L, R) - H_0(L, R)\bigr) = 0 \ge 0,$$
$$\min_{(L, R) \in (8, 6)} \bigl(T_1(H_0, H_1)(L, R) - H_1(L, R)\bigr) = 0 \ge 0$$
(with `vs0 = +169,843,636`, `mean0 = +2.531`, `vs1 = +322,839,844`,
`mean1 = +2.405`, $H_0 \in [-19012, +10895]$, and $H_1 \in [-19005, +10786]$).
By Klein-4 and XOR-flip symmetry, $T(H)(X) \ge H(X)$ holds at every state
$X \in \mathcal{S}_{14}$. Therefore each step satisfies
$$\mathbb{E}\bigl[D\,\Delta P_t - \mu\,\Delta D_t + H(X_{t+1}) \mid \mathcal{F}_t\bigr] \ge T(H)(X_t) \ge H(X_t).$$
Summing from $t = 0$ to $\tau - 1$ and taking expectations gives
$$D\,\mathbb{E}[P_\tau] - \mu\,\mathbb{E}[D_\tau] + \mathbb{E}[H(X_\tau)] \ge \mathbb{E}[H(X_0)].$$
At termination, at most $C + 14$ letters remain unconsumed, so
$D_\tau \ge n - (C + 14)$ and $|H(X)| \le 19012$ everywhere, giving
$$D\,\mathbb{E}[M(S)] \ge D\,\mathbb{E}[P_\tau] \ge \mu(n - C - 14) - 38024.$$
Dividing by $Dn$ and taking $n \to \infty$ proves
$$\beta = \lim_{n \to \infty} \frac{\mathbb{E}[M(S)]}{n} \ge \frac{\mu}{D} = \frac{1788}{5000} = \frac{447}{1250} = 0.3576.$$

## Overflow safety and built-in self-audits

- **Pure exact integer arithmetic**: `run.py` imports only Python 3.12 stdlib
  (`fractions`, `functools`, `gc`, `itertools`, `json`, `os`, `random`,
  `resource`, `sys`, `time`) plus `numpy` (`int8`, `int16`, `int32`, `bool`).
  Static AST inspection confirms `0` float/complex literals, `0` `/` division
  nodes, and `0` banned imports/calls (`float`, `ctypes`, `subprocess`, etc.).
  Running with `-O` or `-OO` exits immediately before imports with status `1`
  and `0 B` stdout and stderr (`if not __debug__: raise SystemExit(1)`).
- **Explicit `int16` overflow guards**: every `int16` addition and packing step
  in `closed_gap_half_k14`, `extend_j14_vec8_gs`, `build_gaps_outer_zm`,
  `build_G8_zm`, and `sweep_2shape_zm` asserts exact minimum/maximum operand
  bounds inside $[-32768, 32767]$ (with exact `int32` lower clamping at
  $-32768$ on `ML1`/`ML3` additions where applicable).
- **Runtime self-audits executed on every invocation**:
  1. Exact Nussinov sums: `N[11].sum() == 10,143,452`,
     `N[12].sum() == 46,654,976`, `N[13].sum() == 209,770,788`,
     `N[13].max() == 5`, `N14_h.sum() == 468,301,331`, `N14_h.max() == 5`, and
     `(np.int32(-5) >> 2) == -2`.
  2. `controls(N, N14_h)`: independent memoized Nussinov DP + traceback on 50
     random words per length $k = 0 \dots 14$ (including XOR-half lookup for
     $k = 14$); explicit spacing-3 vs spacing-4 check; gap pops
     $c = 1 \dots 11$ including `ML1` internal hairpins ($j \ge 6$); explicit
     `delL`, `delR`, `B_L[5]`, `B_R[5]`, `ML1`, `ML3`, and `skip` traceback in
     both orientations; and 150 random 600-letter executions verifying zero
     crossings, disjoint endpoints, distance $\ge 4$, and exact pair counts.
  3. `audit_closed_gap_engine`: bit-for-bit scalar recurrence audit of
     `closed_gap_half_k14` at `K_gap = 6, r_gap = 5, c_max = 5` covering
     `F_prev = None`, `F_prev != None` (`ML1 + ML3 + skip`), `J_top_h` XOR-half
     forgetting, and proving `j_dominates_n=True` equals `j_dominates_n=False`
     bit-for-bit.
  4. `scalar_audit_2shape`: independent bit-for-bit scalar recurrence audit of
     `sweep_2shape_zm` (with exact `CERT_CFG`) across **all** $4^6 + 4^6 = 8{,}192$
     states at $A = 3$, plus $6 + 6$ random states at $A = 5$ and $2 + 2$
     random states at $A = 6$ (exercising `Outer ML1 N[5]`, `C8 = 3`,
     `B_R[5]`, `B_L[5, 7]`, `delL`, and `delR`), AND verifying that streamed
     read-only `verify=True, return_T1=False` matches `return_T1=True`
     bit-for-bit while keeping `H0` and `H1` locked read-only.
  5. Live zero-RAM Strided-GS audit (`_eval_scalar_k14`): verifies an exact
     length-14 word against the literal scalar recurrence during batch `bi = 5`
     on pass `1` (`K_ext = 15`), pass `2` (`K_ext = 16`), and pass `5`
     (`K_ext = 17`).
  6. Exact read-only simultaneous Jacobi lock: `H0.flags.writeable = False` and
     `H1.flags.writeable = False` prior to sweep `10`, asserting
     `not H0.flags.writeable and not H1.flags.writeable and vm0 >= 0 and vm1 >= 0`.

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
  file)**: exit `0`, outer Docker wall **`212.407 s`** (`3m32s`, inner wall
  `212.173 s`), process CPU **`211.232 s`** (`2.824 s` pre-Phase-1 `N[0..14]`
  and audits + `115.462 s` Phase 1 local `8` passes + `23.443 s` Phase 2
  warmup + `69.503 s` Phase 2 two-shape `10` sweeps at `6.4–8.3 s/sweep`; solo
  Colima host loadavg `2.73 -> 3.70`), peak Linux RSS **`1,192,276 KiB`
  (`1,164.33 MiB`)**, final local `p 8` $J_4\text{ sum} = -754{,}634$
  ($J_4 = -2947.79$, $\max J_6 = +848$), certified on read-only simultaneous
  two-shape Jacobi **sweep `10`** (`H0.flags.writeable = False`,
  `H1.flags.writeable = False`) with **`vm0 = 0`**, `vs0 = +169,843,636`
  (`mean0 = +2.531`), **`vm1 = 0`**, `vs1 = +322,839,844` (`mean1 = +2.405`),
  `range0 = (-19012, 10895)`, `range1 = (-19005, 10786)`, stdout `34 B`:
  `{"interval": ["447/1250", "1/2"]}`.
- **Sole stdout line**: `{"interval": ["447/1250", "1/2"]}` (`34 B`,
  byte-for-byte identical to `claim.json`).
- **Assertion guard**: both `python -I -O run.py` and `python -I -OO run.py`
  inside the same offline container exit with status `1` and `0 B` stdout and
  stderr.
