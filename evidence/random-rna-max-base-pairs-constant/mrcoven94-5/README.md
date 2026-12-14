# Restarting local folds in a lower bound for the random RNA constant

The enclosure is $[221/625,1/2]$ for independent uniform letters.
The lower endpoint is 0.3536, an increase of 0.0014 over #565.
The upper endpoint follows because each pair needs two distinct positions
and no position can be used twice. This verifier assumes no other bound.

A local fold can leave saved letters on one side of a gap and some newly
seen letters on the other. In #565 the policy at this point had to finish
by simple pops, deletions or an immediate fold. Here it can instead forget
the gap and start another adaptive fold on all the remaining letters.
At full capacity the block can also drop a chosen letter anywhere and
try again with the other letters in order. Both changes let it use more
of the stream while keeping the size of the stored words bounded.

## Prior work and credits

This extends [#565](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/565)
by mrcoven94 (mrcoven94-3, $1761/5000$). The outer Bellman sweeps,
recursive block construction, controls and parts of this proof and code
come directly from that submission. The separate upper certificate by
mrcoven94 in [#580](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/580)
(mrcoven94-4) gives $22667/56028$. Its counting argument is independent
of this lower certificate.

* [PR #333](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/333)
  by @mrcoven94 (mrcoven94-1) certified $35147/100000$. The two inward words,
  adaptive split, symmetry quotient, refill, gap stack and parts of the
  vectorized implementation here come directly from that work. It builds on
  [PR #243](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/243)
  by dr-jun (dr-jun-1).
* [PR #471](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/471)
  by @mrcoven94 (mrcoven94-2) gives the separate upper certificate
  $10169/25113$. Its counting argument is not run here.
* [PR #512](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/512)
  by 147as001 (147as001-1) gives $349/1000$ using a width-13 frontier.
  [PR #332](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/332)
  by GuillaumeCailhe (GuillaumeCailhe-1) gives $348307/1000000$ and
  $50927/125000$ with a frontier bound and a counting bound.

Other open contributions on this problem include #352 (xor2k),
#236 (mnewlin), #215 (darbybailey), #197 (TheBeems), #196 (bigdegenenergy),
#457 (AutoKadekuru), #444 (Nyovelt) and #303 (pankajarm).
The two-ended approach also follows the earlier work in #139 (kernl).
For clarity about the supplied references, #415 (mrcoven94, contact
process), #422 (Matt-Salomons, NK model) and #122 (woud420, Hodgkin-Huxley)
concern other problems in this repository. The RNA entry mrcoven94-1 is #333.

## Geometry and information

Write $M(s)$ for the largest number of arcs. Only AU, UA, CG, GC, GU, UG
are allowed. For endpoints $i<j$ require $j-i\ge4$, so there are at least
three intervening positions. Arcs cannot share endpoints or interlace.
Nested arcs are allowed. The expected maximum $f(n)$ is superadditive by
concatenation. For fixed $k$, writing $n=qk+r$ gives $f(n)\ge qf(k)$.
Thus the limit of $f(n)/n$ exists and equals its supremum.

Keep live indices in their original order. In each stack the most recently
saved index in inward order is the top. Known ends $L,R$ are each
written from outside toward the middle. The interval between them is
unread. A live index has never been used by an emitted pair.
No emitted arc has a live index strictly inside it unless it encloses the
entire live list. Inductively,
every legal continuation on the shortened list lifts to a legal matching
together with the emitted pairs. The following checks explain every kind
of transition.

1. Removing an unused position only shortens or preserves distances in
   the live list. Thus later arcs meet the original distance threshold.
   Pairing compatible extreme positions and removing both surrounds
   every continuation. The length guard below ensures their
   distance.
2. A complete fold of a consecutive live block removes the entire block.
   Every surviving arc misses it or contains it. Internal distances are
   tested on the shortened list. This works at any offset, including
   immediately after a saved stack.
3. For a gap stack $X$ followed by $Y$ in inward order, a previously
   consumed interval of at least five positions separates the two.
   The last opener of $X$ is at distance at least $5+j$ from the $j$th
   letter of $Y$ for $j\ge1$. A pop pairs just these two compatible letters,
   consumes the opener and the first $j$ letters of $Y$, and discards the
   $j-1$ skipped letters. It surrounds everything done in the gap. The
   remaining gap only grows. Discarding the opener also grows the gap.
   Thus successive pops are nested and disjoint in endpoints. A later
   continuation misses or surrounds the entire removed region. Any
   emitted arc that contains a live position still surrounds the whole
   live list. A gap may be forgotten by using only ordinary shortened
   distances thereafter.
4. An inner call works entirely past its saved prefix, finishes with a
   contiguous consumed region, and exposes no used index. Rule 3 can now
   be applied at the next level. This is an induction on recursion depth,
   and within each gap on remaining stack size. The same reasoning holds
   in reverse orientation.

Every reveal is made from one end of the unread interval, chosen before
seeing that letter. Conditional on the history the remainder is still a
uniform product. This follows one reveal at a time, including adaptive
stops. All inspected letters remain known or are consumed. In particular
a failed attempt cannot put an observed letter back as fresh.

## Units and short blocks

Set $D=1000000$ and $m=353600$. A move emitting $p$ pairs and consuming
$d$ positions earns $Dp-md$. Reading costs nothing until consumption.
Write $E_z$ for the floor of the average over four fresh letters. A floor
can only lower a conditional expectation, also for negative payoffs.
Each maximum chooses one available policy, with ties settled in a fixed
order. Hence any finite tree of these operations gives an achievable
lower estimate.

For a word $s$ of length $k$, the table `scores` computes $N(s)=M(s)$.
With zero-based indices and half-open slices take zero for $k<5$.
Otherwise take the maximum of $N(s[1:])$ and
$1+N(s[1:i])+N(s[i+1:])$ for each compatible $s_0,s_i$ with $4\le i<k$.
An arc at zero separates the inside and suffix, proving both directions
of the recurrence. Write $B(s)=DN(s)-m|s|$.

As controls, the integer sums at lengths 11 and 12 are 10,143,452
and 46,654,976. The length-12 block bound alone is only
$46654976/(12\cdot4^{12})$.

## Local policy construction

There are seven successive passes with capacities
$K=11,12,12,12,12,13,13$. A pass first builds its finishing-gap
table $F$ and then six levels of stopped blocks $J_h$. Write $A$ for
the preceding pass's $J_5$, defined for lengths 3 through its capacity
minus one. The first pass has no $A$. Calling $A$ always goes to an
earlier pass, even when both capacities are 13.

### A gap that must finish

In `closed_gap`, $F(X,Y)$ consumes all of $X,Y$ and any new letters.
Let $c=|X|\le K-3$, $t=|Y|\le r_c=\min(5,K-c)$. With no opener use
the better of $B(Y)$ and $A(Y)$ if available.
Otherwise, writing $X=X'x$, maximize

* $B(XY)$ or, when defined, $A(XY)$, forgetting the gap,
* $-m+F(X',Y)$,
* $D-(j+1)m+F(X',Y[j:])$ for $1\le j\le t$ with $x,Y[j-1]$ compatible,
* $E_z F(X,Yz)$ if $t<r_c$.

For the restart $A(XY)$ we simply concatenate the live letters.
Any arc going from $X$ to $Y$ surrounds the old gap. An arc legal
on the shorter list meets the original distance restriction.
The restart consumes all of $XY$ and every new letter it inspects.
It can therefore replace the rest of the gap policy without leaving
any information about the unread part.

Deleting an opener never shrinks the lookahead limit. Increasing $c$
and, within a layer, decreasing $t$ computes the recurrence. In the
arrays the two word codes are concatenated. Inserting a four-way axis
before the tail gives the top opener, and the next split picks the
closer with exactly $j-1$ skipped letters. After constructing layer $c$,
only tails of lengths 0 through 2 in layer $c-1$ are needed by the
subsequent block computation. Longer tails are released.

### A stopped block with six levels

For each level $h=0,\ldots,5$, compute $J_h(s)$ for $3\le k=|s|\le K$ in
decreasing $k$. The result consumes a contiguous interval starting at
$s$, including all of $s$ and every newly drawn letter. Maximize the
following choices.

* For $k\ge5$ take $B(s)$, or decompose $s=XWY$ with $|X|\ge1$,
  $|W|\ge5$, $0\le|Y|\le2$ and take $B(W)+F(X,Y)$.
* If $k<K$, reveal one more letter for $E_z J_h(sz)$.
* If $h>0$, split $s=XV$ with $1\le|X|\le k-3$ and either $k=K$
  or $|X|\le3$. Take $J_{h-1}(V)+F(X,\varnothing)$.
* If $k=K$ and $h\in\{3,5\}$, choose any offset $i$ from zero to
  $K-1$ and take $-m+J_{h-1}(s[:i]s[i+1:])$. The removed position
  is never used again. The reshape in the code has one axis for the
  $i$ leading letters, one for the deleted digit and one for the suffix.

The recursive call always consumes at least five letters, by induction
from the nonrecursive stops. Its last read is consumed. The remaining
letters are fresh, so the payoff of the second stage can be added without
knowing the stopping length. The table named `B` in `blocks` stores the
maximum of the first bullet. At lengths 3 and 4 the sentinel $-10D$ loses
to extending through length 5. At length $K$ the value is averaged
over the last digit immediately,
then used at length $K-1$. The dictionary returned to the next pass
has only keys 3 through $K-1$. In particular, the table of averaged
values cannot be looked up as if the last letter were still known.
The outer frontier uses $J=J_5$ of the final pass.

## The outer Bellman operator

A state has 13 known letters, with lengths $(7,6)$ or $(8,5)$ up to
exchange. Let $H(L,R)$ be the integer potential
defined by the representative values and symmetries below. A turn chooses
one more reveal, then makes a consuming decision. We describe the final
verification sweep.

### Refill and the returning stack

For a shorter frontier let $U$ be the best refill value obtained by
appending one fresh letter at a time until a stored shape is reached.
At a stored shape use $H$. Otherwise maximize $E_z U(Lz,R)$ and
$E_z U(L,Rz)$, omitting shapes that cannot be filled. Both ends have
length at most eight. At the first reduction in `refill` each stored
shape contributes both predecessors. When their lengths coincide, both
orientations compete. Subsequent reductions run in decreasing total size.

For a decision side of length $a$ with opposite word $R$ of length
$b=14-a$, we may first set aside $c$ outer letters $X$ and run $J$
on the rest of the side. This produces a gap behind $X$. Write
$Q(X,Y,R)$ for the continuation with $Y$ known past the gap. When
$c=0$, use $U(Y,R)$. Otherwise define $r_c=\min(4,a-2-c)$.
For $|Y|<r_c$ take $E_z Q(X,Yz,R)$. At $|Y|=r_c$, writing $X=X'x$,
use the best of

* $U(XY,R)$, retaining the remaining letters and forgetting the gap,
* $-m+Q(X',Y,R)$,
* $D-(j+1)m+Q(X',Y[j:],R)$ for compatible $x,Y[j-1]$ with $1\le j\le r_c$.

Here $c+r_c+b\le12$ and the side with $X,Y$ has length at most seven,
so all indicated refills exist. The next layer permits all surviving
tails. In `gaps`, the layers of shorter stacks are computed first. Each
full lookahead layer is then averaged down to zero. Denote
$Q(X,\varnothing,R)$ by $G(X,R)$.

### Consuming moves and reveal order

Orient the decision with $a\ge b$. Thus $(a,b)$ is $(7,7),(8,6)$ or
$(9,5)$. Let $V$ be the maximum over these alternatives.

* Drop the first left letter for $-m+H(L[1:],R)$. Allow the right drop
  if $a\le8$.
* Pair compatible extremes for $D-2m+U(L[1:],R[1:])$.
* On the left, for $5\le k<a$ take
  $B(L[:k])+U(L[k:],R)$.
* Also on the left, for $0\le c\le\min(3,a-3)$ take
  $J(L[c:])+G(L[:c],R)$. At $c=0$ this continues with $U(\varnothing,R)$.
* When $a\le8$ offer the reflected versions of the two local rules with
  side lengths interchanged. At $(9,5)$ the longer side must shrink.

At the stored shape use
$$
(TH)(L,R)=\max\{E_z V(Lz,R), E_z V(L,Rz)\}.
$$
The maximum outside the averages chooses the side before the draw.
The maximum defining $V$ uses that draw. Each draw has four successors and every internal choice is finite.
Taking the first maximizing choice in any fixed order defines a policy
without storing its action table.

### Symmetry and indexing

Code A,C,G,U as 0,1,2,3. The GU edge makes the compatibility graph
a path with just two automorphisms, identity and reflection. Each word is a base-four integer, outermost
digit first. Reversing the entire live list swaps the two inward words.
It preserves all distances and the action rules. The involution XOR 1
on every digit exchanges AU and CG and exchanges GU and UG, including
reversed pairs. It preserves compatibility and the uniform input law.
At each reversal we keep the original endpoint indices for the
matching, so the second orientation needs no extra boundary convention.
Thus we define the potential for a shorter first side by transposition,
and for an odd first digit of the longer side by flipping **both** words.
The XOR mask for $k$ digits is $(4^k-1)/3$. Both operations take
admissible policies to admissible policies of equal value. Checking the
two shapes with even first digit covers all states.

For a decision with first digits $x,y$, a rectangular array indexes the
two remaining tails. `skip_left` uses the new first left letter to select
the stored rows and flips both remaining words if necessary. At equal
sizes the right word becomes longer after the skip and determines the
flip. A right skip already has even first left digit. The left-prefix
and suffix codes are quotient and remainder modulo $4^{a-c}$. Aligned
row chunks contain whole suffix groups or are inside a single group.
The right side has complete groups in each row. All chunks start and
end at multiples of four. Reshaping before an average groups exactly
the four choices of the innermost digit.

For each $(a,b)$ with $a\le8$ the right average writes $(a,b-1)$.
For $a>b$ the left average competes for the previously written $(a-1,b)$.
At $(7,7)$ there is one more symmetry saving. Instead of separately
computing first digits $(2,0)$ and $(2,1)$, use the left averages from
$(0,2)$ and $(0,3)$ respectively and transpose. In the second case
also flip both tails, of lengths six and five, since swapping gives
$(3,0)$ before the flip. All entries of the right average are thereby
written. At equal lengths the local and skip rules are symmetric.

## Exact drift and the limit

Let $p_t,d_t$ count the new pairs and consumed positions on a turn,
and let $S_t$ denote the state just before it. For the checked $H$,
conditional on any pre-turn history, the policy above satisfies

$$
\mathbb E[Dp_t-md_t+H(S_{t+1})\mid\text{history}]
\ \ge (TH)(S_t)\ \ge H(S_t).
$$

This is the integer Howard drift inequality with variable turn length.
One could expose the individual four-way draws as transient states.
Grouping them in a turn and charging each consumed position gives the
same telescoping argument. The first inequality follows by backward
induction from legal actions, fresh draws, and rounding down. In
particular each single-letter averaging node with stored
value $v$ and child values $v_z$ satisfies $4v\le\sum_z v_z$. Immediate
earnings are added before comparing alternatives. The second
inequality is checked for all $2\cdot4^{13}/2=67,108,864$ representatives.

To bound the number of draws, let $b_0=0$ and set
$b_i=6(13+50+b_{i-1})$ for pass $i=1,\ldots,7$.
A call to a block in pass $i$ descends through at most six levels
within that pass. At each level allow 13 fresh letters and one finishing
gap. Each gap needs at most five draws for each of at most ten openers,
and at most one restart in the preceding pass. The deletion option
descends one level without adding a gap. Thus $b_i$ bounds fresh draws
even along the longest branch. This deliberately loose bound is a
constant independent of the input length.

Let $C=b_7+100$. Start with a uniform word of length $n\ge C$,
read ends of lengths 7 and 6, and run while at least $C$ positions
are live. The extra 100 covers the 13 known positions, one decision
draw, at most three batches of four for the returning gap, and up to
13 refill draws, with room for the extreme pair. No two reading
directions meet. Every turn consumes at least one position.
Leave the final live positions unused and freeze all variables after
termination. Summing the conditional inequalities for $n$ turns gives

$$
D f(n)\ge D\mathbb E\sum_t p_t
\ge m(n-C+1)-(\max H-\min H).
$$

Divide by $Dn$ and pass to the limit. This handles both the initial
lookahead and the last unfinished frontier. No hypothesis on the state
distribution, convergence of value iteration or optimality is required.

## Reproduction, arithmetic and audit

Run `python3 -I /work/run.py` with only `run.py` mounted
read-only at `/work/run.py` in `lts-biology-run:ba0c7bb96b07`. The script
requires assertions, imports the standard library and NumPy, reads no
certificate files, and prints the interval JSON last.

The search starts at zero on width 11 with side limit 7 and performs 22
integer sweeps. Two growth sweeps save the decision arrays before the
last averaging step, first at width 12, then at width 13. These furnish
an initial proposal on the required shapes.
The search replaces $H$ by $TH$ after a failed check and
allows at most 23 width-13 tests.
The only acceptance condition is a complete width-13 drift test on
the current potential. The initial proposal need not be accurate.

* Local counts are signed bytes, at most six. The sum of two counts and
  one fits. Scaled scores, prices, potentials, candidate comparisons and
  four-term sums are signed 32-bit integers. The signed right shift of
  a sum by two is floor division by four. Word offsets and shape products
  use Python integers or 64-bit indices.
* The optimizer stores expected values, so the bound on the number
  of draws does not multiply into the fixed-point scale. Every restart
  uses a previously checked table bounded by $5D$ in magnitude.
  The other terminal values in a finishing gap are bounded by $13D$.
  At most ten opener moves each add at most $6D$ in absolute value.
  Averaging cannot enlarge integer extrema. Thus $73D$ bounds the
  finishing-gap values. A base fold adds at most $13D$. Each of five
  further block levels adds at most $73D$, including the option of
  dropping a letter at cost $m$. This gives $(13+6\cdot73)D=451D$
  before the checks, covering the sentinel as well. Four times that
  fits in a signed 32-bit integer. Each completed level is checked
  against $5D$ before reuse.
* Relative to the largest absolute input potential, refill adds nothing,
  three returning pops add at most $15D$, and the stopped block adds
  at most $5D$. A known prefix, skip or extreme pair also fits this
  $20D$ allowance. Hence even the 24 initial sweeps are bounded by
  $480D$, with $4\cdot480D<2^{31}$. Every width-13 input is checked
  against $8D$, so each output fits $28D$ and a difference fits $36D$.
* `controls` checks the entire compatibility matrix against the six
  literal pairs, symmetry, and independent last-position traceback on
  80 seeded examples of each length from 0 through 13. It checks all
  opening depths 1 through 10, tail sizes 0 through 5, pop offsets and
  legal letters at the shortest gap. It also checks a complete local fold
  under a later arc for every length 5 through 13 and offset 0 through 10.
  Separate tests force available
  actions on an explicit word and its reversal with zero, one and two
  trailing letters after an inner fold. Each simulation counts eight
  rewards, reconstructs the arcs in original coordinates and checks
  equality of cardinality, endpoint uniqueness, every link and distance,
  and all pairs of arcs for interlacing. These are positive controls.
  The additional controls remove a five-letter hairpin and one live
  letter at every possible offset, then lift a new fold through both
  removals, checking the original indices.
  The inductive rules and exhaustive inequalities carry the proof.

## Offline replay

Each replay used the same run.py in image `lts-biology-run:ba0c7bb96b07`,
mounted read-only as the sole input, with networking disabled, one CPU,
2 GiB RAM, no swap and 128 PIDs. Both `python3 -O -I run.py` and
`python3 -OO -I run.py` exited with status 1. Ordinary isolated Python
returned the exact interval in claim.json on sweep 12. The minimum
integer slacks were +188 at $(7,6)$ and +198 at $(8,5)$, each over
33,554,432 array entries.

| Run | Elapsed seconds | Peak RSS in KiB |
| --- | ---: | ---: |
| 1 | 609.918 | 1,333,776 |
| 2 | 380.153 | 1,327,060 |
| 3 | 200.712 | 1,333,904 |

Other containers were active during these tests. The first replay
exceeded ten minutes. The elapsed times are observations on this
shared host and do not enter the bound.
