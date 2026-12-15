# Uncapped-lookahead stopped folds and an upgraded width-13 Bellman bound of 89/250 for the random RNA constant

For independent uniform letters in $\{A, C, G, U\}$, the certified enclosure is
$[89/250, 1/2]$. The lower endpoint is $89/250 = 1780/5000 = 0.356$, improving
the prior #1 lower bound $222/625 = 0.3552$ in #645 by $+1/1250 = +0.0008$
($4/5000$, four times the gain of #645) and improving $71/200 = 0.355$ in #638
by $+1/1000 = +0.001$. The upper endpoint $1/2$ uses only disjointness of pair
endpoints. Neither endpoint depends on any external table or prior numeric
certificate.

## What changed

Two structural upgrades—one in the local stopped-fold policy and one in the
single-shape width-13 two-ended Bellman operator—drive the jump to $89/250$
while using **fewer** local passes (`16` total passes vs `27` in #638 and `33`
in #645) and **fewer** width-13 sweeps (`11` sweeps vs `15` in #638 and `14` in
#645):

1. **Uncapped local gap lookahead (`K_gap = 12`, `r_gap = 11`, `c_max = 10`),
   cross-pass trailing-base skipping (`F_prev`), and direct length-12 interior
   excision (`w = 12`)**:
   - In #638 and #645, `closed_gap` capped the post-gap lookahead at
     $r_c = \min(5, 11 - c)$ with $c \le 9$. Uncapping to $K_{\text{gap}} = 12$,
     $r_{\text{gap}} = 11$ ($c + t \le 12$), and $c_{\max} = 10$ lets small
     opener stacks $c \in \{1, \dots, 5\}$ reach the full $N[12]$ and $J[12]$
     tables and pop across gaps of distance up to $12 - c$.
   - Passing the preceding pass's gap table `F_prev` into `closed_gap_half`
     allows discarding the first letter $Y[0]$ immediately after a consumed gap
     (paying $-m$, widening the gap by one, and transitioning acyclically from
     pass $i$ to pass $i - 1$).
   - Exploiting simultaneous XOR symmetry ($A \leftrightarrow C$,
     $G \leftrightarrow U$) inside `closed_gap_half` (`X[0] in {0, 2}`) and
     streaming the top $c + t = 12$ slice in two halves keeps peak memory low.
   - Inside `extend_j12`, interior direct excisions $B(V) + F(X, Y)$
     ($|Y| \in \{1, 2\}$) now include length $w = 12$ (whose average pair density
     $46{,}654{,}976 / (12 \cdot 4^{12}) \approx 0.23174$ exceeds $w = 11$'s
     $10{,}143{,}452 / (11 \cdot 4^{11}) \approx 0.21985$), using
     $w \in \{5, \dots, 12\}$ at $k = 13$ and $w \in \{7, 9, 11, 12\}$ at
     $k \ge 14$, with on-the-fly `B[12]` tile reuse across `q_low` groups.
2. **Upgraded single-shape width-13 $(7, 6)$ outer Bellman operator
   (`sweep_ultralite`)**:
   - **Dual-side arbitrary interior deletion (`delV`)**: at decision shape
     $(a, b)$, any known letter $L[\text{pos}]$ ($0 \le \text{pos} < a$) may be
     discarded for $-m + H(L[:\text{pos}] + L[\text{pos}+1:], R)$, and at
     $(7, 7)$ any $R[\text{pos}]$ ($0 \le \text{pos} < b$) may likewise be
     discarded.
   - **Dual-side deep extreme pairing ($j \in \{0, 1, 2, 3\}$)**: pairing $L[0]$
     with $R[j]$ discards $R[0 \dots j-1]$ outside the enclosing arc
     ($D - (j + 2)m + U(L[1:], R[j+1:])$), and at $(7, 7)$ symmetrically pairs
     $R[0]$ with $L[j]$ for $1 \le j \le 3$.
   - **Full-width direct prefix folds (even and odd $5 \le k < a$)**: allows all
     prefix lengths $k \in \{5, \dots, a - 1\}$ (and $k \in \{5, \dots, b - 1\}$
     on $R$ at $(7, 7)$).
   - **Interior direct folds ($B(V) + Q(X, Y, R)$)**: excises an interior block
     $V = L[c : c + k]$ ($k \ge 5$, $c \ge 1$, $|Y| \in \{1, 2\}$,
     $c + k + |Y| = a$) and resumes via the returning-gap table
     $Q(L[:c], L[c+k:], R)$ (and symmetrically on $R$ at $(7, 7)$).
   - **Expanded XOR-half returning gaps ($C_{\text{req}} = 5$, $r_{\max} = 5$,
     forgetting directly into $H$ at $c + r_c = a - 1$)**: saves up to $5$
     openers at $(8, 6)$ (up to $4$ at $(7, 7)$) and allows forgetting the gap
     directly into $H$ at total acting length $a - 1$, reading $H$ slices on the
     fly via `h_cols` without materializing full expanded $H$.

## Credits

This builds directly on the lower-bound lineage established in:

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
**#471 (mrcoven94-2)** (as well as subsequent upper-bound PRs #655, #673, #685, and #691) is
independent and is not invoked here.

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
* **Deep extreme pairing**: pairing $L[0]$ with $R[j]$ ($0 \le j \le 3$) and
  discarding $R[0 \dots j-1]$ places $R[0 \dots j-1]$ strictly outside the arc
  $(L[0], R[j])$ and all surviving live positions ($L[1:]$, the unread middle,
  and $R[j+1:]$) strictly inside it. The finite-horizon guard $C$ below ensures
  at least $4$ positions lie strictly between $L[0]$ and $R[j]$.
* **Contiguous block folding**: folding and removing a contiguous live block
  $V$ leaves no live position inside any arc of $V$. Any subsequent arc either
  encloses all of $V$ or misses $V$ completely, and distances in the remaining
  live list lower-bound distances in original coordinates.
* **Gaps, pops, trailing skips, and forgetting**: when a contiguous block of at
  least $5$ positions has been completely consumed between a saved prefix $X$
  and a trailing word $Y$, the last base $x$ of $X$ can pair with $Y[j - 1]$
  for any $1 \le j \le |Y|$ if compatible (original distance at least
  $5 + j \ge 6$), discarding $Y[0 \dots j-2]$ and enclosing the intervening
  consumed block. Discarding $x$ or discarding $Y[0]$ (immediately adjacent to
  the gap) only widens the consumed gap. Forgetting the gap concatenates the
  surviving $X$ and $Y$ and tests subsequent distances on the shortened list.
* **Recursive stopped folds**: each inner stopped fold acts past its saved
  prefix, consumes all letters passed to it plus all fresh letters it reveals,
  and consumes at least $5$ positions in total, producing a contiguous consumed
  gap of width at least $5$. Induction on calls and pops ensures disjoint
  endpoints, distance $\ge 4$, and zero crossings.

## Integer payoffs

Set $D = 5000$ and $m = 1780$. Emitting $p$ pairs while consuming $d$ positions
earns exact integer payoff $Dp - md$; reading a letter without consuming it
costs $0$. Write $E_z g(z) = \lfloor \frac{1}{4}\sum_{z \in \{A,C,G,U\}} g(z) \rfloor$,
implemented via arithmetic right shift `>> 2` on signed 32-bit sums (verified
via `assert (np.int32(-5) >> 2) == -2`). Because floor division rounds down on
both positive and negative integers, every use of $E_z$ lower-bounds the exact
conditional expectation. Every maximum is taken over finitely many legal
actions with a fixed deterministic tie-break.

For $0 \le k \le 12$, `scores(12)` computes exact Nussinov values $N[k](s) = M(s)$
for all $4^k$ words: $N[k] = 0$ for $k < 5$, and for $k \ge 5$,
$N(s) = \max\bigl(N(s[1:]), \max_{4 \le i < k,\, \text{pair}(s[0], s[i])} (1 + N(s[1:i]) + N(s[i+1:]))\bigr)$.
Define $B(s) = D N(s) - m|s|$.

## Local stopped-fold policies

For $1 \le |s| \le 12$, $J^{(i)}(s)$ lower-bounds the expected payoff of a
stopped fold that starts from known prefix $s$, consumes all of $s$ and all
fresh letters it reveals, and consumes at least $5$ positions in total.

The base table $J^{(0)}$ sets $J^{(0)}(s) = B(s)$ at $|s| = 12$, and for
$k = 11, \dots, 1$ sets $J^{(0)}(s) = E_z J^{(0)}(sz)$ for $k < 5$ and
$J^{(0)}(s) = \max(B(s), E_z J^{(0)}(sz))$ for $5 \le k \le 11$. Because
stopping directly is disallowed for $k < 5$, every entry of $J^{(0)}$ consumes
at least $5$ letters; the same holds for all $J^{(i)}$ by induction.

The script executes $P = 16$ passes with schedule
$$
\text{SCHEDULE} = [13, 13,\; 14, 14, 14, 14,\; 15 \times 7,\; 16 \times 3].
$$

### Finishing a local gap (`closed_gap_half`)

At pass $i \ge 1$, given $J = J^{(i-1)}$ and the previous pass's gap table
$F_{\text{prev}} = F^{(i-1)}$ (or `None` for $i = 1$), define $F^{(i)}(X, Y)$
for $c = |X| \le c_{\max} = 10$ and $0 \le t = |Y| \le m_c = \min(12 - c, 11)$:

* For $c = 0$: for $0 \le t \le 11$, initialize
  $F^{(i)}(\varnothing, Y) = \max(B(Y), J(Y))$ (with $J(Y)$ included for
  $t \ge 1$), then back up $F^{(i)}(\varnothing, Y) \leftarrow \max(F^{(i)}(\varnothing, Y), E_z F^{(i)}(\varnothing, Yz))$
  for $t = 10, \dots, 0$.
* For $c = 1, \dots, 10$: for each $0 \le t \le 12 - c$ and $X = X'x$, maximize:
  1. $-m + F^{(i)}(X', Y)$ (discard opener $x$),
  2. $B(XY)$ and $J(XY)$ (forget the gap, valid since $c + t \le 12$),
  3. $D - (j + 1)m + F^{(i)}(X', Y[j:])$ for $1 \le j \le t$ with $x, Y[j - 1]$
     compatible (pop $x$ across the gap),
  4. if $i \ge 2$ and $t \ge 1$: $-m + F^{(i-1)}(X, Y[1:])$ (discard $Y[0]$
     adjacent to the gap, transitioning strictly to pass $i - 1$).
  Then back up $F^{(i)}(X, Y) \leftarrow \max(F^{(i)}(X, Y), E_z F^{(i)}(X, Yz))$
  for $t = m_c - 1, \dots, 0$.

By simultaneous XOR symmetry ($x \mapsto x \oplus 1$ on every digit), only
prefixes with $X[0] \in \{0, 2\}$ are computed for $c \ge 1$. At the top layer
$c + t = 12$, the table is evaluated in two halves along $X$ and immediately
averaged down into $t = m_c - 1$, bounding transient memory to at most $16$ MiB.
Only $t \in \{0, 1, 2\}$ are retained in `F_ret` for extension; `F_save[c]` is
freed immediately after pass $i + 1$ consumes layer $c$.

### Streamed tiled extension (`extend_j12`)

At capacity $K_{\text{ext}} \in \{13, 14, 15, 16\}$, compute $W(s)$ for
$k = K_{\text{ext}}, \dots, 13$ by maximizing:

* $F^{(i)}(X, \varnothing) + J^{(i-1)}(V)$ for $s = XV$ with
  $\max(1, k - 12) \le |X| \le \min(10, k - 3)$ (so $3 \le |V| \le 12$; the
  inner stopped fold $J^{(i-1)}(V)$ consumes $\ge 5$ positions and leaves fresh
  unread letters past the gap for $F^{(i)}$),
* $F^{(i)}(X, Y) + B(V)$ for $s = XVY$ with $1 \le |X| \le 10$,
  $|Y| \in \{1, 2\}$, $|V| = k - |X| - |Y|$ satisfying $5 \le |V| \le 12$ for
  $k = 13$ and $|V| \in \{7, 9, 11, 12\}$ for $k \ge 14$ (direct interior
  excision of $V$),
* $E_z W(sz)$ for $k < K_{\text{ext}}$.

At length $12$, set $J^{(i)}(s) = \max(J^{(i-1)}(s), E_z W(sz))$; for
$k = 11, \dots, 1$, set $J^{(i)}(s) = \max(J^{(i-1)}(s), E_z J^{(i)}(sz))$.

Streaming uses prefix length $b = K_{\text{ext}} - 10$ (so each tile holds at
most $4^{10}$ `int16` entries) with the final two digits rotated to the front
exactly as in #638, processing only prefixes $q$ with even first digit and
reflecting the completed length-12 block via `flip(12 - b)`. Outer iteration
groups $q$ by $q \bmod 64$ so on-the-fly `B[12]` tiles (`512 KiB` each) are
reused across $q$ values without keeping a full `32 MiB` `B[12]` array live;
`J[12]` is popped into `cache[12, 0]` before allocation.

## Outer Bellman inequality

The outer state is a pair $(L, R)$ of inward words of lengths $(7, 6)$ up to
reversal and simultaneous XOR reflection, giving $4^{13}/2 = 33{,}554{,}432$
canonical representatives stored in `H[7, 6]` of shape `(8192, 4096)` (`int16`).

### Refill (`refill_w13`) and returning gaps (`gaps_top_half`)

For shorter shapes $(a, b)$ with $a + b < w$ and $\max(a, b) \le A$, `refill_w13`
computes $U(L, R)$ by backward induction on $a + b$, starting from $H$ on total
length $w$ and taking $U(L, R) = \max(E_z U(Lz, R), E_z U(L, Rz))$ over legal
single-base reveals (with both orientations competing when $a = b$).

At a decision shape $(a, b)$ with $a + b = w + 1$ ($a \in \{7, 8\}$ for $w = 13$,
$A = 7$), suppose $c$ outside letters $X$ on the acting side ($1 \le c \le \min(a - 3, C_{\text{req}})$,
$C_{\text{req}} = 5$) are saved before a local fold, leaving opposite word $R$
of length $b$. Define $Q(X, Y, R)$ recursively:

* $Q(\varnothing, Y, R) = U(Y, R)$ (or $H(Y, R)$ if $|Y| = a - 1$, where
  $|Y| + b = w$).
* For $c \ge 1$, set $r_c = \min(a - 1 - c, r_{\max})$ with $r_{\max} = 5$.
  - For $|Y| < r_c$: $Q(X, Y, R) = E_z Q(X, Yz, R)$.
  - For $|Y| = r_c$ and $X = X'x$: maximize
    1. $U(XY, R)$ (or $H(XY, R)$ directly when $c + r_c = a - 1$, forgetting the
       gap),
    2. $-m + Q(X', Y, R)$ (discard opener $x$),
    3. $D - (j + 1)m + Q(X', Y[j:], R)$ for $1 \le j \le r_c$ with $x, Y[j - 1]$
       compatible (pop $x$ across the gap).

Note that every surviving length satisfies $c + |Y| \le a - 1$, so $U(XY, R)$
(or $H(XY, R)$ when $c + |Y| = a - 1$, fetched on the fly by `h_cols` without
expanding $H$) is always defined. Write $G(X, R) = Q(X, \varnothing, R)$, and
retain $Q(X, Y, R)$ for $|Y| \in \{1, 2\}$ whenever $c + |Y| + 5 \le a$ to
support interior direct folds.

### Decision turn (`sweep_ultralite`)

Starting from $(L, R)$ of shape $(7, 6)$, the player first chooses which side
to extend by one fresh letter, reaching shape $(8, 6)$ or $(7, 7)$. At $(8, 6)$
the length-8 side acts; at $(7, 7)$ either side may act. For an acting side $L$
of length $a$ opposite $R$ of length $b$, let $S(L, R)$ be the maximum of:

1. **Arbitrary base deletion**: $-m + H(L[:\text{pos}] + L[\text{pos}+1:], R)$
   for every $0 \le \text{pos} < a$.
2. **Deep extreme pairing**: $D - (j + 2)m + U(L[1:], R[j+1:])$ for every
   $0 \le j \le \min(3, b - 1)$ with $L[0], R[j]$ compatible.
3. **Local stopped fold with returning gap**:
   $J^{(16)}(L[c:]) + G(L[:c], R)$ for $0 \le c \le \min(a - 3, 5)$.
4. **Direct prefix fold**: $B(L[:k]) + U(L[k:], R)$ for every $5 \le k < a$.
5. **Interior direct fold**:
   $B(L[c : c + k]) + Q(L[:c], L[c+k:], R)$ for every $1 \le c \le \min(a - 3, 5)$,
   $t \in \{1, 2\}$ with $k = a - c - t \ge 5$ and $t \le \min(a - 1 - c, 5)$.

Set $V(L, R) = S(L, R)$ at $(8, 6)$ and $V(L, R) = \max(S(L, R), S(R, L))$ at
$(7, 7)$. The checked Bellman operator on canonical $(7, 6)$ representatives is
$$
(TH)(L, R) = \max\bigl\{E_z V(Lz, R),\; E_z V(L, Rz)\bigr\}.
$$
Coverage of all $4^{13}/2$ canonical representatives follows the exact block
scheme of #638: averaging $(7, 7)$ over the final right digit fills the
right-reveal option on all blocks with $L[0] \in \{0, 2\}$ (with blocks
$(2, 0)$ and $(2, 1)$ populated by transposing and reflecting the left-digit
averages of $(0, 2)$ and $(0, 3)$), and averaging $(8, 6)$ over the final left
digit competes against every representative.

## From the finite check to the asymptotic limit

Let $b_i$ bound the fresh reads of a local stopped fold from pass $i$, and let
$f_i$ bound the fresh reads of `closed_gap_half` at pass $i$.

* Base pass $i = 0$: $b_0 = 12$ (and set $f_0 = 0$).
* For `closed_gap_half` at pass $i \ge 1$: let
  $S_c = 11 + \sum_{u=1}^{c}(12 - u)$ for $0 \le c \le 10$, so
  $S_{10} = 11 + (11 + 10 + \dots + 2) = 76$. By induction on $c = 0, \dots, 10$,
  layer $c$ reads at most $12 - c$ letters (at most $11$ for $c = 0$) before
  either calling $J^{(i-1)}$ ($\le b_{i-1}$ reads), moving to layer $c - 1$
  ($\le S_{c-1} + \max(b_{i-1}, f_{i-1})$ reads), or skipping $Y[0]$ into
  $F^{(i-1)}$ ($\le f_{i-1}$ reads). Hence
  $f_i \le 76 + \max(b_{i-1}, f_{i-1})$.
* For `extend_j12` at pass $i \ge 1$: reading up to $K_{\text{ext}} \le 16$
  letters followed by at most one $J^{(i-1)}$ call and one $F^{(i)}$ call gives
  $b_i = 16 + b_{i-1} + f_i$.

Since $f_1 = 76 + 12 = 88 \le b_1 = 116$, induction yields $f_i < b_i$ for all
$i \ge 1$, so $\max(b_{i-1}, f_{i-1}) = b_{i-1}$ and
$$
b_0 = 12, \qquad b_i = 92 + 2 b_{i-1} \quad (1 \le i \le 16).
$$
Evaluating through $P = 16$ passes yields
$b_{16} = 104 \cdot 2^{16} - 92 = 6{,}815{,}652$. Take the finite-horizon guard
$$
C = b_{16} + 100 = 6{,}815{,}752.
$$
The extra $100$ positions cover the $13$ initial known letters, $1$ decision
read, up to $5$ returning-gap opener layers reading at most $5$ letters each
($\le 25$ reads), up to $13$ refill reads, and the spacing guard ($\ge 4$
positions between extreme bases even after skipping $j \le 3$ bases).

For any word length $n \ge C$, reveal the initial $7$ left and $6$ right
letters, and follow the deterministic maximizing policy of $T$ while at least
$C$ live positions remain; then stop and leave all remaining positions unpaired.
Every active turn consumes at least one position. Freezing the state with zero
reward and zero consumption after stopping, backward induction and the verified
inequality $\min(TH - H) \ge 0$ give on every turn $i$:
$$
\mathbb{E}\bigl[D p_i - m d_i + H(S_{i+1}) \mid \mathcal{F}_i\bigr]
\ge (TH)(S_i) \ge H(S_i).
$$
Summing over $n$ turns and taking expectations yields
$$
5000\, f(n) \ge 5000\,\mathbb{E}\sum_{i=0}^{n-1} p_i
\ge 1780\,(n - C + 1) - (\max H - \min H).
$$
Because $C$ and $\max H - \min H$ are constants independent of $n$, dividing by
$5000n$ and letting $n \to \infty$ proves $\beta \ge 1780/5000 = 89/250 = 0.356$.

## Computation, arithmetic safety, and self-checks

The outer search starts from zeros on $(6, 5)$, runs $18$ width-11 sweeps
($C_{\text{req}} = 4, r_{\max} = 4$), grows through $(6, 6), (7, 5)$ into
$(7, 6)$ via two growth sweeps ($C_{\text{req}} = 5, r_{\max} = 5$), and then
iterates $H \leftarrow TH$ at width $13$ until $\min(TH - H) \ge 0$ over all
$33{,}554{,}432$ canonical representatives. No convergence or mixing assumption
is required: only the final verified inequality $TH \ge H$ enters the proof.

* **Zero floating-point arithmetic**: AST inspection confirms zero float/complex
  literals, zero `float` calls/attributes, and zero true-division `/` operators
  anywhere in `run.py`. Assertions are enforced via `if not __debug__: raise SystemExit(1)`.
* **Overflow safety**:
  - $N[k] \le 4$ for $k \le 12$ fits in `int8` (and $N[i-1] + N[k-i-1] + 1 \le 5$).
  - `closed_gap_half` computes all gap operations in signed 32-bit integers and
    asserts `[-32768, 32767]` inside `pack()` before narrowing to `int16`.
  - `extend_j12` asserts extrema bounds `[-32768, 32767]` on every summand pair
    before each `int16` addition.
  - `sweep_ultralite` asserts input $H \in [-20000, 18000]$ (so deletions
    $-1780$ and deep-pair bonuses $+1440, -340, -2120, -3900$ stay strictly
    within $[-23900, 19440] \subset [-32768, 32767]$), computes `gaps_top_half`
    in signed 32-bit integers with `pack()` checks, and explicitly asserts
    `[-32768, 32767]` on every `G + J`, `B + Qt`, and `B + U` sum pair before
    `int16` addition.
  - Every four-way average (`drop_i16`, `av4_i32`) widens to `int32` before
    addition and shifts right by 2. Final slack `T - H` widens to `int32` before
    subtraction.
* **Independent self-checks executed on every run**:
  - `scores(12)` sums verified against exact constants
    $\sum N[11] = 10{,}143{,}452$ and $\sum N[12] = 46{,}654{,}976$.
  - `controls(N)`: independent end-splitting Nussinov traceback on $80$ random
    words per length $0 \le k \le 12$; all $6$ pair types and XOR invariance;
    spacing-3 vs spacing-4 hairpin tests; explicit gap-pop verification for
    $1 \le c \le 10$; explicit both-orientation tests and $150$ random
    600-letter paths exercising interior deletions, deep extreme pairs
    ($j \le 3$), interior folds, trailing-base skips, and pops, checking
    reconstructed arcs in original coordinates for disjointness, legal types,
    distance $\ge 4$, exact cardinality, and zero crossings.
  - `audit_extension`: runs on **all 16 local passes**, comparing the tiled
    vectorized `extend_j12` bit-for-bit against a literal recursive word
    implementation on $16$ random 12-letter words ($8$ for $K_{\text{ext}} = 16$).
  - `scalar_sweep_ultralite`: checks `sweep_ultralite` bit-for-bit against an
    independent literal-string `@lru_cache` recurrence for $U, Q, S, V, T$ on a
    nonconstant test potential across all $8{,}192$ canonical $(4, 3)$ states,
    $256$ XOR-reflected $(4, 3)$ states, $128$ reversed $(3, 4)$ states, and
    $32$ random $(5, 4)$ states at width $9$.

## Offline replay

From the directory containing `run.py`, `claim.json`, and `README.md`, the
official isolated offline replay command is:

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges -v "$PWD/run.py:/work/run.py:ro" \
  -w /work lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

Observed results on Linux ARM64 (`lts-biology-run:ba0c7bb96b07`, Python 3.12,
NumPy, mounting only `run.py:ro`):

- **Certification**: accepted on width-13 sweep `11` with strictly positive
  minimum integer slack `+1` (mean slack `+4`, $H$ range `[-17584, 9927]`) over
  all `33,554,432` canonical representatives.
- **Runtime & memory**: under heavy concurrent host load (macOS host load
  average `27.4`), the verifier clock recorded `344091 ms` (`344 s` wall; `293536 ms`
  on an earlier replay of the same `2+4+7+3` schedule at load `19.5`, and
  `203883 ms` on the closely related `2+4+5+3` schedule at load `18.2`), with
  Linux peak resident set `342744 KiB` (`334.71 MiB`; `325532 KiB` / `317.90 MiB`
  on the earlier replay). Runtime depends strongly on host CPU load and core
  scheduling; the `16`-pass local schedule (`[13]*2 + [14]*4 + [15]*7 + [16]*3`)
  and `11` width-13 sweeps execute substantially fewer operations than #638
  (`27` passes, `15` sweeps, `134 s` idle) and #645 (`33` passes, `14` sweeps,
  `222 s` idle), corresponding to ~`125–155 s` on an uncontended runner.
- **Exit status & output**: ordinary `python -I run.py` exited `0` with sole
  stdout line `{"interval": ["89/250", "1/2"]}` (`32` bytes), matching
  `claim.json` byte-for-byte. Both `python -I -O run.py` and
  `python -I -OO run.py` exited with status `1` and `0` bytes of stdout.
