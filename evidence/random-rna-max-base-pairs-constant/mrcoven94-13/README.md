# Multiloop stopped folds and a Klein-4 packed width-14 Bellman bound of 223/625 for the random RNA constant

For independent uniform letters in $\{A, C, G, U\}$, the certified enclosure is
$[223/625, 1/2]$. The lower endpoint is $223/625 = 1784/5000 = 0.3568$,
improving the prior #1 lower bound $89/250 = 0.356$ in #752 by
$+1/1250 = +0.0008$ ($4/5000$), improving $222/625 = 0.3552$ in #645 by
$+1/625 = +0.0016$ ($8/5000$, eight times the gain of #645), and improving
$71/200 = 0.355$ in #638 by $+9/5000 = +0.0018$. The upper endpoint $1/2$ uses
only disjointness of pair endpoints. Neither endpoint depends on any external
table or prior numeric certificate.

## What changed

Two structural upgrades—one adding genuine RNA multiloop junctions to the
exact `int16` local stopped-fold engine, and one lifting the outer two-ended
Bellman operator from width $13$ $(7, 6)$ to full **width $14$ $(7, 7)$** via
Klein-4 canonical packing—drive the $+0.0008$ jump from $89/250$ to $223/625$
while keeping peak Linux RSS at `437.75 MiB` (`448,256 KiB`):

1. **Multiloop local stopped folds (`ML1` + `ML3`) in exact `int16`
   `closed_gap_half` (`K_gap = 12`, `r_gap = 11`, `c_max = 10`)**:
   - **Internal hairpin folding inside gap pops (`ML1`)**: when closing an arc
     between the stack top $X[-1]$ and a trailing letter $Y[j - 1]$ for
     $j \ge 6$, the $j - 1 \ge 5$ contiguous bases $Y[0 \dots j-2]$ sit
     strictly inside $(X[-1], Y[j - 1])$ and strictly to the right of the
     already-consumed gap. Folding $Y[0 \dots j-2]$ via exact Nussinov
     $N[j - 1](Y[:j-1])$ adds $+D \cdot N[j - 1](Y[:j-1])$ with zero crossings
     and zero extra reads.
   - **Recursive multi-branch multiloop junctions (`ML3`)**: on pass $i \ge 2$,
     when facing $(X, [\text{gap}_1], Y)$ with $|Y| = t \ge 1$, the policy may
     execute a second stopped fold $J^{(i-1)}[t](Y)$ (consuming $Y$ plus fresh
     letters into an adjacent contiguous consumed block $[\text{gap}_2]$) and
     then resume closing $X$ across the merged gap $[\text{gap}_1 + \text{gap}_2]$
     via $F^{(i-1)}[c, 0](X, \varepsilon)$. Across $P = 19$ passes, this
     acyclic transition generates multi-branch RNA multiloop trees (3-way,
     4-way, and deeper junctions) while using $< 0.6\text{ MiB}$ for
     $F_{\text{prev}}[c][0]$.
   - **Exact signed 16-bit gap computation with explicit overflow guards**:
     computing `closed_gap_half` in verified `int16` (with chunked exact
     `int32` clamping on `ML3` sums whenever $F_{\text{prev}}[c][0] + J[t]$ can
     dip below $-32768$, noting $\max(z, v) = \max(z, \max(v, -32768))$ for all
     $z \ge -32768$) cuts gap-pass time by $> 3\times$ and enables a 19-pass
     schedule `[13]*1 + [14]*2 + [15]*3 + [16]*13` (reaching $J_4 = -2947$,
     $\max J_6 = +859$ at `238 MiB` local RSS, trimming $k = 16$ interior
     direct folds to $w \in \{11, 12\}$ and reusing `J[12]` in place for
     `Z[12]`).
   - Every feature of `closed_gap_half` (including `ML1`, `ML3`, and
     `skip-Y[0]`) is verified bit-for-bit against a literal recursive word
     implementation (`audit_closed_gap` at `K_gap = 7`), and every extension
     pass is verified bit-for-bit by `audit_extension`.
2. **Klein-4 packed width-14 $(7, 7)$ two-ended Bellman operator
   (`sweep_even_ultralite`)**:
   - **Klein-4 canonical table ($128\text{ MiB}$)**: stores all
     $4^{14} = 268{,}435{,}456$ symmetric width-14 states $(L, R) \in \{A,C,G,U\}^7 \times \{A,C,G,U\}^7$
     in a single `int16` array $H$ of shape $(8193, 8192)$ ($67{,}117{,}056$
     entries) using both side-exchange symmetry $(L, R) \leftrightarrow (R, L)$
     and simultaneous base-flip symmetry $(A \leftrightarrow C,\, G \leftrightarrow U)$.
     Upper triangle $H[i, j]$ ($0 \le i \le j < 8192$) stores same-parity
     first-letter pairs $(L[0], R[0]) \in \{A, G\}^2$, and shifted lower
     triangle $H[i + 1, j]$ ($0 \le j \le i < 8192$) stores opposite-parity
     pairs $(L[0] \in \{A, G\},\, R[0] \in \{C, U\})$ after flipping $R$.
   - **First-order Klein-4 additive warm-start (`lift_add_symH`)**: lifts
     converged width-12 $H_6$ and one-step grown width-13 $H_{13}$ via
     $H_7(L, R) = \operatorname{clip}\bigl(H_{13}(L, R[:6]) + H_{13}(R, L[:6]) - H_6(L[:6], R[:6])\bigr)$,
     bringing the width-14 iteration to certification in just **13 sweeps**
     (`minimum = 0`, `mean = +4`).
   - **Full width-14 decision moves at $(8, 7)$**:
     - arbitrary interior deletion `delV` of any $L[\text{pos}]$ ($0 \le \text{pos} \le 7$),
     - dual-side deep extreme pairing: both $L[0]$ paired with $R[0 \dots 3]$
       and $R[0]$ paired with $L[1 \dots 3]$,
     - local stopped folds $J^{(19)}[8 - c](L[c:]) + Q(L[:c], \varepsilon, R)$
       for $0 \le c \le 5$,
     - direct prefix folds $B[k](L[:k]) + U[8 - k, 7](L[k:], R)$ for $k \in \{5, 6, 7\}$,
     - interior direct folds $B[k](L[c : c + k]) + Q(L[:c], L[c + k:], R)$ for
       $(c, |Y|) \in \{(1, 1), (1, 2), (2, 1)\}$,
     - **Upgraded `int16` XOR-half returning gaps (`gaps_even_top_half`)** with
       $C = 5$, $r_{\max} = 6$, forgetting directly into $H[7, 7]$ at
       $c + r_c = 7$, **Outer `ML1`** ($N[5](Y[:5])$ folding when $c = 1$ pairs
       $X[0]$ with $Y[5]$), and **1-pass acyclic trailing-base skip**
       $Q(x, y, r) = \max\bigl(Q_0(x, y, r),\, Q_0(x, y[1:], r) - m\bigr)$
       inside the single-sweep operator $H \mapsto T(H)$.
   - `scalar_audit_even` verifies `sweep_even_ultralite` (including Klein-4
     packing, `refill_even`, `gaps_even_top_half`, Outer `ML1`, `Q0`/`Q`
     trailing-base skip, `delV`, dual-side deep pairing, and all direct folds)
     bit-for-bit against a literal string recurrence on all $4^6 = 4{,}096$
     states at $A = 3$ and $64$ random states at $A = 5$.

## Credits

This builds directly on the lower-bound lineage established in:

- **#752 (mrcoven94-12)**, which raised the width-13 certificate to
  $89/250 = 0.356$ via uncapped local gap lookahead (`K_gap = 12`,
  `r_gap = 11`, `c_max = 10`), cross-pass `skip-Y[0]`, length-12 interior
  excision, and the upgraded width-13 $(7, 6)$ Bellman operator (`delV`,
  dual-side deep pairing, full-width prefix/interior direct folds);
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
**#673**, **#685**, and **#691**—is independent and is not invoked here.

## Matching and observation rules

Let $M(s)$ count the pairs in a maximum legal matching of a word $s$ over
$\{A, C, G, U\}$. Allowed ordered base pairs are $AU, UA, CG, GC, GU, UG$. Any
pair $(i, j)$ with $i < j$ must satisfy $j - i \ge 4$, no two arcs may share an
endpoint, and no two arcs may cross ($i < u < j < v$ is forbidden); nesting is
allowed. Concatenation gives $M(uv) \ge M(u) + M(v)$, so $f(n) = \mathbb{E} M(s)$
is superadditive and $f(n)/n \to \sup_k f(k)/k =: \beta$.

Maintain unused live positions in original order. Known inward words $L$ (from
the left) and $R$ (from the right, written from outside toward the unread
middle) bound an unread central block. Revealing the next unread letter at
either end of the middle yields an independent uniform base conditional on all
prior observations, even when the chosen side and stopping rule depend on the
observed history. Every revealed letter is either retained in the active state
or consumed.

The following legality invariants hold in both orientations:

* **Arbitrary live deletion**: discarding any live position (extreme or
  interior) removes it unpaired, strictly preserves the relative order of all
  surviving positions, and never decreases original coordinate distances between
  any two surviving positions.
* **Dual-side deep extreme pairing**: at $(L[0 \dots 7], R[0 \dots 6])$,
  pairing $L[0]$ with $R[j]$ ($0 \le j \le 3$) and discarding
  $R[0 \dots j-1]$ places $R[0 \dots j-1]$ strictly outside the arc
  $(L[0], R[j])$ and all surviving live positions ($L[1:]$, the unread middle,
  and $R[j+1:]$) strictly inside it; symmetrically, pairing $R[0]$ with $L[j]$
  ($1 \le j \le 3$) and discarding $L[0 \dots j-1]$ places $L[0 \dots j-1]$
  strictly outside $(L[j], R[0])$ and all surviving live positions strictly
  inside it. In both cases at least $7 + 3 = 10$ known bases plus the unread
  middle lie strictly between the paired endpoints, so original distance is at
  least $11 \ge 4$.
* **Contiguous block folding**: folding and removing a contiguous live block
  $V$ leaves no live position inside any arc of $V$. Any subsequent arc either
  encloses all of $V$ or misses $V$ completely, and distances in the remaining
  live list lower-bound distances in original coordinates.
* **Gaps, multiloop pops (`ML1`), trailing skips, multi-branch junctions
  (`ML3`), and forgetting**: when a contiguous block of at least $5$ positions
  has been completely consumed between a saved prefix $X$ and a trailing word
  $Y$, the last base $x = X[-1]$ can pair with $Y[j - 1]$ for any
  $1 \le j \le |Y|$ if compatible (original distance at least $5 + j \ge 6$),
  enclosing both the intervening consumed gap and the contiguous block
  $Y[0 \dots j-2]$. When $j \ge 6$, folding $Y[0 \dots j-2]$ with an optimal
  non-crossing matching $N[j - 1](Y[:j-1])$ (`ML1`) places all internal arcs
  strictly within $Y[0 \dots j-2]$, disjoint from the consumed gap and strictly
  inside $(x, Y[j - 1])$. Discarding $x$ or discarding $Y[0]$ only widens the
  consumed gap. Running a second stopped fold $J^{(i-1)}[|Y|](Y)$ (`ML3`)
  consumes $Y$ and its fresh suffix into a contiguous consumed block
  immediately adjacent to the existing gap, merging both into a single
  contiguous consumed gap of width $\ge 10$ between $X$ and the unread stream.
  Forgetting the gap concatenates the surviving $X$ and $Y$ and enforces
  subsequent distances on the shortened list.
* **Recursive stopped folds**: each inner stopped fold acts past its saved
  prefix, consumes all letters passed to it plus all fresh letters it reveals,
  and consumes at least $5$ positions in total, producing a contiguous consumed
  gap of width at least $5$. Induction on passes, pops, and multiloop calls
  ensures disjoint endpoints, distance $\ge 4$, and zero crossings.

## Integer payoffs

Set $D = 5000$ and $m = 1784$ (so $m/D = 1784/5000 = 223/625$). Emitting $p$
pairs while consuming $d$ positions earns exact integer payoff $Dp - md$;
reading a letter without consuming it costs $0$. Write
$E_z g(z) = \lfloor \frac{1}{4}\sum_{z \in \{A,C,G,U\}} g(z) \rfloor$,
implemented via arithmetic right shift `>> 2` on signed 32-bit sums (verified
via `assert (np.int32(-5) >> 2) == -2`). Because floor division rounds down on
both positive and negative integers, every use of $E_z$ lower-bounds the exact
conditional expectation. Every maximum is taken over finitely many legal
actions with a fixed deterministic tie-break.

For $0 \le k \le 12$, `scores(12)` computes exact Nussinov values
$N[k](s) = M(s)$ for all $4^k$ words: $N[k] = 0$ for $k < 5$, and for
$k \ge 5$,
$N(s) = \max\bigl(N(s[1:]),\, \max_{4 \le i < k,\, \text{pair}(s[0], s[i])} (1 + N(s[1:i]) + N(s[i+1:]))\bigr)$.
Define $B(s) = D N(s) - m|s|$.

## Multiloop local stopped-fold policies

For $1 \le |s| \le 12$, $J^{(i)}(s)$ lower-bounds the expected payoff of a
stopped fold that starts from known prefix $s$, consumes all of $s$ and all
fresh letters it reveals, and consumes at least $5$ positions in total.

The base table $J^{(0)}$ sets $J^{(0)}(s) = B(s)$ at $|s| = 12$, and for
$k = 11, \dots, 1$ sets $J^{(0)}(s) = E_z J^{(0)}(sz)$ for $k < 5$ and
$J^{(0)}(s) = \max(B(s), E_z J^{(0)}(sz))$ for $5 \le k \le 11$. Because
stopping directly is disallowed for $k < 5$, every entry of $J^{(0)}$ consumes
at least $5$ letters; the same holds for all $J^{(i)}$ by induction.

The script executes $P = 19$ passes with schedule
$$K_1, \dots, K_{19} = \underbrace{13}_{1},\; \underbrace{14, 14}_{2},\; \underbrace{15, 15, 15}_{3},\; \underbrace{16, \dots, 16}_{13}.$$

On pass $i \in \{1, \dots, 19\}$, given $J = J^{(i-1)}$ and the saved gap table
$F_{\text{prev}} = F^{(i-1)}$ (with $F^{(0)} = \text{None}$):

1. **Multiloop closed-gap table $F^{(i)}[c, t](X, Y)$ (`closed_gap_half`)**:
   computed for $0 \le c \le 10$ and $0 \le t \le m_c := \min(12 - c, 11)$ (so
   $c + t \le 12$ with uncapped lookahead $r_{\text{gap}} = 11$):
   - For $c = 0$, $F^{(i)}[0, t](Y)$ starts from $\max(B(Y), J^{(i-1)}(Y))$
     (with $J^{(i-1)}$ omitted at $t = 0$) and propagates backward via
     $F^{(i)}[0, t](Y) \leftarrow \max(F^{(i)}[0, t](Y), E_z F^{(i)}[0, t+1](Yz))$.
   - For $1 \le c \le 10$, simultaneous base flip
     $\sigma: (A, C, G, U) \mapsto (C, A, U, G)$ preserves legal pairs, so
     $F^{(i)}[c, t](X, Y) = F^{(i)}[c, t](\sigma(X), \sigma(Y))$ and only
     $X[0] \in \{A, G\}$ is computed. At each $(c, t)$ with $0 \le t \le m_c$,
     $Z[t](X, Y)$ takes the maximum over:
     1. discarding $X[-1]$: $F^{(i)}[c - 1, t](X[:-1], Y) - m$;
     2. forgetting the gap into $B(XY)$ or (if $c + t \le 12$) $J^{(i-1)}(XY)$;
     3. pairing $X[-1]$ with $Y[j - 1]$ ($1 \le j \le t$) when compatible, with
        `ML1` folding of $Y[:j-1]$ when $j \ge 6$:
        $$D + D \cdot N[j - 1](Y[:j-1]) - (j + 1)m + F^{(i)}[c - 1, t - j](X[:-1], Y[j:]);$$
     4. if $i \ge 2$, $t \ge 1$, and $c + (t - 1) \le 10$, **skip-$Y[0]$**:
        $F^{(i-1)}[c, t - 1](X, Y[1:]) - m$;
     5. if $i \ge 2$ and $1 \le t \le 12$, **`ML3` recursive multi-branch
        multiloop**:
        $$F^{(i-1)}[c, 0](X, \varepsilon) + J^{(i-1)}[t](Y).$$
     When $c + m_c = 12$, the top slice $t = m_c$ is streamed in two halves and
     immediately averaged into $Z[m_c - 1]$; backward averaging over
     $t = m_c - 1, \dots, 0$ completes $F^{(i)}[c, \cdot]$. Slices
     $t \in \{0, 1, 2\}$ are retained in `F_ret`, and slices with
     $c + t \le 10$ (always including $t = 0$ for `ML3`) are saved in
     `F_save` for pass $i + 1$.
   - Every transition in $F^{(i)}$ either stays at $i$ while strictly
     decreasing $c$ or drops strictly from pass $i$ to pass $i - 1$, so the
     policy tree is finite and acyclic.
2. **Streamed tiled extension $J^{(i)}$ (`extend_j12`)**:
   for $k = 13, \dots, K_i$, define $E(s)$ on $k$-letter words by taking the
   maximum over:
   - stopped suffix folds: $J^{(i-1)}(s[c:]) + F^{(i)}[c, 0](s[:c], \varepsilon)$
     for $\max(1, k - 12) \le c \le \min(10, k - 3)$;
   - interior direct folds: $B(s[c : k - t]) + F^{(i)}[c, t](s[:c], s[k - t:])$
     for $1 \le c \le 10$, $t \in \{1, 2\}$, where $w = k - c - t$ satisfies
     $5 \le w \le 12$ at $k = 13$, $w \in \{7, 9, 11, 12\}$ at
     $k \in \{14, 15\}$, and $w \in \{11, 12\}$ at $k = 16$;
   - reading one more letter when $k < K_i$: $E_z E(sz)$.

   Then $J^{(i)}[12](s) = \max\bigl(J^{(i-1)}[12](s),\, E_z E(sz)\bigr)$,
   computed in $4$-letter-prefix tiles of width $b = K_i - 10$ using
   simultaneous flip symmetry (filling both $q$ and $\sigma(q)$ per tile,
   reusing `J[12]` in place for `Z[12]`, and computing `B[12]` slices on the
   fly with per-`q_low` memoization). Lower lengths $k = 11, \dots, 1$ update
   by $J^{(i)}[k](s) = \max\bigl(J^{(i-1)}[k](s),\, E_z J^{(i)}[k+1](sz)\bigr)$.

## Klein-4 packed width-14 $(7, 7)$ outer Bellman operator

Let $A = 7$ and $a = A + 1 = 8$. Any symmetric, flip-invariant value table
$H: \{A, C, G, U\}^7 \times \{A, C, G, U\}^7 \to \mathbb{Z}$ satisfies
$$H(L, R) = H(R, L) = H(\sigma(L), \sigma(R)) = H(\sigma(R), \sigma(L)).$$
These four transformations form the Klein four-group $V_4$. Map every
$7$-letter word $w$ with $w[0] \in \{A, G\}$ bijectively to an index
$i(w) \in \{0, \dots, 8191\}$ (with $i(w) \in [0, 4095]$ for $w[0] = A$ and
$[4096, 8191]$ for $w[0] = G$). Every pair $(L, R)$ reduces uniquely under
$V_4$ to an entry of an `(8193, 8192)` `int16` array $M$:

- If $L[0] \in \{C, U\}$, replace $(L, R) \leftarrow (\sigma(L), \sigma(R))$
  so $L[0] \in \{A, G\}$.
- If $R[0] \in \{A, G\}$, store at upper-triangle entry
  $M\bigl[\min(i(L), i(R)),\; \max(i(L), i(R))\bigr]$.
- If $R[0] \in \{C, U\}$, replace $R \leftarrow \sigma(R)$ (now
  $R[0] \in \{A, G\}$) and store at shifted lower-triangle entry
  $M\bigl[\max(i(L), i(R)) + 1,\; \min(i(L), i(R))\bigr]$.

The helper `extract_block` reconstructs contiguous `col_chunk`-column strips of
full $H$ from $M$, and `offer_block` folds left-decision averages
$E_z V(L + z, R)$ into both $(L, R)$ and $(R, L)$ orbits in $T$ so that
$$T(L, R) = \max\Bigl(E_z V(L + z, R),\; E_z V(R + z, L)\Bigr)$$
holds at all $4^{14} = 268{,}435{,}456$ states.

Given $H$, one sweep `T = sweep_even_ultralite(H, 7, mu, D, N, J, C_req=5, r_max=6, j_cap=4)`
evaluates:

1. **Refill (`refill_even`)**: defines $U(L, R)$ for $|L| \le 7, |R| \le 7$ by
   $U(L, R) = H(L, R)$ at $(7, 7)$ and
   $$U(L, R) = \max\Bigl([|L| < 7]\, E_z U(Lz, R),\; [|R| < 7]\, E_z U(L, Rz)\Bigr),$$
   streaming `U[7, 6]` on the fly and storing `U[7, 5]` and `U[7, 4]` in
   XOR-half form (`75_half`, `74_half`) to keep peak memory small.
2. **Outer returning gaps with `ML1` and 1-pass `skip-y[0]` (`gaps_even_top_half`)**:
   for $c = 0, \dots, 5$, let $r_c = 7 - c$ ($r_1 = 6, \dots, r_5 = 2$). Define
   $Q(\varepsilon, Y, R) = U(Y, R)$, and for $1 \le |X| = c \le 5$ define
   $Q_0(X, Y, R)$ and $Q(X, Y, R)$ acyclically on $|Y| \le r_c$:
   - If $|Y| < r_c$, $Q_0(X, Y, R) = E_z Q_0(X, Yz, R)$ and
     $Q(X, Y, R) = E_z Q(X, Yz, R)$.
   - At $|Y| = r_c$,
     $$Q_0(X, Y, R) = \max\Bigl(U(XY, R),\; Q(X[:-1], Y, R) - m,\; \max_{\substack{1 \le j \le r_c \\ \text{pair}(X[-1], Y[j-1])}} \bigl(D + [j \ge 6]\, D N[j-1](Y[:j-1]) - (j+1)m + Q(X[:-1], Y[j:], R)\bigr)\Bigr),$$
     and
     $$Q(X, Y, R) = \max\bigl(Q_0(X, Y, R),\; Q_0(X, Y[1:], R) - m\bigr).$$
   Here $Q$ at stack depth $c$ calls only $Q_0$ at depth $c$, and $Q_0$ at
   depth $c$ calls only $U$ (directly into $H[7, 7]$ since $|XY| = c + r_c = 7$)
   and $Q$ at depth $c - 1$, so the returning-gap policy is strictly finite and
   acyclic within a single sweep $H \mapsto T(H)$.
3. **Decision state $V(L, R)$ at $(8, 7)$**: takes the maximum over:
   - **Arbitrary interior deletion**:
     $\max_{0 \le \text{pos} < 8} \bigl(H(L[:\text{pos}] + L[\text{pos}+1:], R) - m\bigr)$;
   - **Dual-side deep extreme pairing**:
     $\max_{0 \le j \le 3,\, \text{pair}(L[0], R[j])} \bigl(D - (j+2)m + U(L[1:], R[j+1:])\bigr)$
     and
     $\max_{1 \le j \le 3,\, \text{pair}(R[0], L[j])} \bigl(D - (j+2)m + U(L[j+1:], R[1:])\bigr)$;
   - **Local stopped fold on $L$**:
     $\max_{0 \le c \le 5} \bigl(J^{(19)}[8 - c](L[c:]) + Q(L[:c], \varepsilon, R)\bigr)$;
   - **Direct prefix fold on $L$**:
     $\max_{5 \le k \le 7} \bigl(B(L[:k]) + U(L[k:], R)\bigr)$;
   - **Interior direct fold on $L$**:
     $\max_{(c, t) \in \{(1,1), (1,2), (2,1)\}} \bigl(B(L[c : 8 - t]) + Q(L[:c], L[8 - t:], R)\bigr)$.

## Finite-horizon guard and telescoping proof

Let $b_i$ upper-bound the number of fresh letters read by $J^{(i)}(s)$
($1 \le |s| \le 12$) and $f_i$ upper-bound the number of fresh letters read by
$F^{(i)}[c, t](X, Y)$ ($0 \le c \le 10$, $0 \le t \le \min(11, 12 - c)$).
Then:
- $b_0 = 11$;
- on pass $i = 1$ ($F_{\text{prev}} = \text{None}$):
  $f_1(0) = 11 + b_0 = 22$, and for $c = 1, \dots, 10$,
  $f_1(c) = (12 - c) + f_1(c - 1)$, giving
  $f_1 = 22 + \sum_{c=1}^{10} (12 - c) = 22 + 65 = 87$;
- on pass $i \ge 2$: for $c = 1$, reading up to $11$ letters and invoking
  either `ML3` ($b_{i-1} + f_{i-1}$ reads), `skip-Y[0]` ($f_{i-1}$ reads),
  forgetting ($b_{i-1}$ reads), or $c = 0$ ($11 + b_{i-1} \le b_{i-1} + f_{i-1}$
  reads since $f_{i-1} \ge 87$) yields $f_i(1) = 11 + b_{i-1} + f_{i-1}$, and
  by induction on $c = 2, \dots, 10$,
  $$f_i = \sum_{c=1}^{10}(12 - c) + b_{i-1} + f_{i-1} = 65 + b_{i-1} + f_{i-1};$$
- on every pass $i \in \{1, \dots, 19\}$,
  $$b_i = (K_i - 1) + b_{i-1} + f_i.$$

Evaluating this exact integer recurrence over `SCHEDULE = [13]*1 + [14]*2 + [15]*3 + [16]*13`
gives $b_1 = 110$, $b_2 = 385$, $b_3 = 1{,}110$, $\dots$,
$f_{19} = 3{,}536{,}979{,}379$, and
$$b_{19} = 5{,}722{,}952{,}812.$$

In one outer width-14 Bellman step $T(H)$ from $(7, 7)$:
- reading one letter to $(8, 7)$ takes $1$ fresh read;
- in $Q(X, Y, R)$ ($|X| = c \le 5$), $q(0) = 7$ (refilling $U(Y, R)$ to
  $(7, 7)$) and for $1 \le c \le 5$, reading up to $r_c = 7 - c$ letters plus
  at most $1$ extra read after `skip-y[0]` before transitioning to $c - 1$ (or
  forgetting into $H[7, 7]$ with $0$ further reads) gives
  $q(c) = (8 - c) + q(c - 1)$, so $q(5) = 7 + 7 + 6 + 5 + 4 + 3 = 32$.

Hence one outer Bellman step reads at most
$$R_{\text{step}} = 1 + b_{19} + q(5) = b_{19} + 33 = 5{,}722{,}952{,}845$$
fresh letters. Set the fixed finite guard constant
$$C := R_{\text{step}} + 4 = 5{,}722{,}952{,}849.$$

On a random strand $S$ of length $n > C + 14$, reveal the first $7$ letters
from the left and the first $7$ letters from the right to obtain initial state
$X_0 = (L_0, R_0)$ with $M_0 = n - 14$ unread middle letters. While
$M_t \ge C$, execute the achieving legal policy for $T(H)(X_t)$, emitting
$\Delta P_t$ pairs and consuming $\Delta D_t \ge 1$ letters to reach a new
$(7, 7)$ state $X_{t+1}$ with $M_{t+1} = M_t - \Delta D_t \ge 4$. Because
every Bellman step consumes at least $1$ letter, the loop terminates at a
bounded stopping time $\tau \le n$.

Because the verified final table $H$ satisfies $T(H) \ge H$ pointwise (on
sweep 13, $\min(T - H) = 0 \ge 0$, mean $+4$, table range $[-19319, 10615]$),
each step satisfies
$$\mathbb{E}\bigl[D\,\Delta P_t - m\,\Delta D_t + H(X_{t+1}) \mid \mathcal{F}_t\bigr] \ge T(H)(X_t) \ge H(X_t).$$
Summing from $t = 0$ to $\tau - 1$ and taking expectations gives
$$D\,\mathbb{E}[P_\tau] - m\,\mathbb{E}[D_\tau] + \mathbb{E}[H(X_\tau)] \ge \mathbb{E}[H(X_0)].$$
At termination, at most $C + 14$ letters remain unconsumed, so
$D_\tau \ge n - (C + 14)$ and $H$ is bounded ($|H| \le 22000$), giving
$$D\,\mathbb{E}[M(S)] \ge D\,\mathbb{E}[P_\tau] \ge m(n - C - 14) - 44000.$$
Dividing by $Dn$ and taking $n \to \infty$ proves
$$\beta = \lim_{n \to \infty} \frac{\mathbb{E}[M(S)]}{n} \ge \frac{m}{D} = \frac{1784}{5000} = \frac{223}{625} = 0.3568.$$

## Overflow safety and self-checks

- **Exact integer arithmetic**: `run.py` uses only Python 3.12 standard library
  modules plus `numpy` (`int8`, `int16`, `int32`, `bool`). AST inspection
  confirms `0` floating-point or complex literals, `0` references to `float`,
  and `0` `/` true-division operators. Running with `-O` or `-OO` exits with
  status `1` and empty stdout (`if not __debug__: raise SystemExit(1)`).
- **Explicit `int16` overflow guards**: every `int16` addition and packing step
  in `closed_gap_half`, `extend_j12`, `gaps_even_top_half`, and
  `sweep_even_ultralite` is guarded by explicit range assertions checking exact
  minimum and maximum sums against $[-32768, 32767]$ (and `ML3` uses chunked
  exact `int32` lower-clamping at $-32768$ with explicit upper bound
  $\le 32767$).
- **Built-in runtime audits executed on every run**:
  1. Exact Nussinov sums: `N[11].sum() == 10,143,452` and
     `N[12].sum() == 46,654,976`.
  2. Signed right-shift floor check: `(np.int32(-5) >> 2) == -2`.
  3. `controls(N)`: independent memoized Nussinov traceback on 80 random words
     per length $k = 0 \dots 12$; explicit spacing-3 vs spacing-4 check; all
     gap pops $c = 1 \dots 10$ including `ML1` internal hairpins ($j \ge 6$);
     explicit 3-way `ML3` multiloop + dual-side deep pairing + interior
     deletion in both orientations; and 150 random 600-letter paths verifying
     zero crossings, disjoint endpoints, distance $\ge 4$, and exact pair
     counts.
  4. `audit_closed_gap`: bit-for-bit check of `closed_gap_half` (including
     `ML1`, `ML3`, and `skip-Y[0]`) against a literal recursive word
     implementation at `K_gap = 7` on both `F_prev = None` and
     `F_prev != None`.
  5. `audit_extension`: bit-for-bit check of `extend_j12` against a literal
     word recurrence on every single one of the 19 local passes.
  6. `scalar_audit_even`: bit-for-bit check of `sweep_even_ultralite` against
     a literal string recurrence on all $4^6 = 4{,}096$ states at $A = 3$ and
     $64$ random states at $A = 5$.

## Verification

Replayed inside the official offline container mounting only `run.py:ro`:

```bash
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges \
  -v "$PWD/run.py:/work/run.py:ro" -w /work \
  lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

Observed results:
- **Ordinary `python -I run.py`**: exit `0`, container wall `401.46 s`
  (`401.01 s` inner under concurrent host load; `~165 s` uncontended), peak
  Linux RSS `448,256 KiB` (`437.75 MiB`), final local metrics $J_4 = -2947$,
  $\max J_6 = +859$, width-14 accepted at **sweep 13** with `minimum = 0`,
  `mean = +4`, table range `(-19319, 10615)`.
- **Sole stdout line**: `{"interval": ["223/625", "1/2"]}` (`33 B`, byte-for-byte
  identical to `claim.json`).
- **Assertion guard**: both `python -I -O run.py` and `python -I -OO run.py`
  inside the same offline container exit with status `1` and `0 B` stdout.
