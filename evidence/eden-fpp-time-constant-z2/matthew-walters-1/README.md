# Faster growth in the comparison process with two adjacent leaders

For independent rate-one exponential edge times on the square lattice, I obtain
the following upper bound on the axial first-passage time constant.

$$
\mu(e_1) \le \frac{437772015660}{10^{12}} = 0.437772015660.
$$

This improves the proposed upper bound $0.437944643863$ in [PR #342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342).
The lower endpoint $0.30$ comes from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266)
and is also reported by [Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4).
Only the upper endpoint is computed here.

## Why a pair of leaders matters

Suppose the rightmost recorded column is $X$. Write the lag of a site at
column $x$ as $X-x$. A row leading at lag zero is *backed* if it also
has a site at lag one. Consider four consecutive rows with smallest lags
$(3,0,0,3)$. If both leaders are backed, the earlier process discards
both lag-two sites behind them. Yet each of those sites, when present,
can advance its outside neighbor to lag two by a single vertical step.

The new process keeps these sites independently. Whenever exactly two
adjacent rows lead, a backed leader can retain lag two if the neighbor
on its other side is empty or at lag three. A clock can also fill this
lag-two site while the condition holds. This matters even when just one
of the leaders is backed. The other leader still uses the earlier rule
for unbacked rows. The change adds 1,704,192 states at width twelve.

## From the plane to a finite process

Put independent unit-rate Poisson clocks on directed nearest-neighbor edges.
An arrow from a reached site reaches its target. Each edge crossing the
boundary has exactly one outward direction, with a fresh exponential waiting
time. This gives the undirected exponential first-passage law. With $k$ reached
vertices the total discovery rate is at most $4k$, so the process does not
explode.

Record one reached representative for each retained (column, row modulo
12) pair. The actual neighbor of that representative supplies the target
of a selected arrow, including across the cyclic boundary. It may already
be reached. Distinct source and direction pairs use distinct clocks, and
at each stopping time their future increments are fresh by the strong Markov
property. The process can forget sites, ignore clocks, and translate or
reflect the row labels while preserving the existence of representatives.
Thus the actual infection reaches each vertical line no later than the
recorded process.

Start with four successive eastward arrows along the axis from the origin.
This costs four units in expectation and gives one row at lags zero through
four. A step east from a leader increases $X$ by one and increases every
old lag by one. All other selected steps are internal.

Each row stores its minimum lag up to a phase-dependent cutoff, or is empty.
The table describes what else to store before restoration. A neighbor beyond
a stated lag includes an empty row.

| Phase | Leaders | Cutoff | Additional sites |
|---|---|---:|---|
| G | One, no other row at lag one | 4 | Leader lags one and two. Keep lag three if available when one neighbor starts at two and the other is beyond three. |
| O | One, another row at lag one | 3 | Leader lag one. Keep its lag two if available when one neighbor starts at one and the other is beyond two. Rows starting at one keep lag two if available and some neighbor is beyond two. |
| T | Two | 3 | Each leader keeps lag one if available. An unbacked leader keeps lag two if available. A backed leader keeps lag two if available when adjacent to the other leader with its outside neighbor beyond two. |
| M | At least three | 2 | Each leader keeps lag one if available. |

For a nonempty row with minimum $m$, put $h$ equal to the smaller of the
neighboring minima, counting empty rows at the cutoff. If $m<h$, restore
all lags from $m$ to $h$ inclusive. Call the resulting records $R(s)$.
This rule has a finite induction check. The initial G address zero is
present and its restored records are exactly the five initial sites.
For each selected target, add it to $R(s)$, shifting and rotating on
advances, to form $Y$. Encode the successor $t$. Before any symmetry lookup
the program checks $R(t)\subseteq Y$ for **every** such transition, including
changes of phase. This proves that the program never acquires a restored
site without a representative.

The selected internal arrows improve a row minimum or fill an allowed
extra site. Two horizontal shifts and two adjacent rows count the distinct
sources into each target. The advance rate is the number of leaders, hence
at least one.

## Enumeration and exact arithmetic

Row zero is a backed leader. The program enumerates digit words and identifies
rotations to any eligible anchor and reflections. In T the first four digits
denote empty, lag three, lag two and lag one. The four leader digits denote
$\{0\},\{0,2\},\{0,1\},\{0,1,2\}$ in order. Each T address has ten base-four
digits for the ordinary rows, moving the last digit into the second leader's
slot when necessary. The high digit has nine values for separated leaders,
both backed, and sixteen for adjacent leaders (two sides, two anchor records,
four other leader records). The new fourth record is admitted only at a
trailing outside neighbor. The T weights give a gain of two for an ordinary
row moving from three to two, so discarding an extra leader bit there still
increases total weight.

G and M use eleven ordinary digits of base four and five respectively,
with one additional leader bit in G. O uses eleven base-five digits, with
eight further blocks of nine base-five digits for the optional leader site
and the possible pairs of neighbors. Admission filters reduce enumeration.
Every successor must decode exactly from its address and have a valid table
entry. The program processes M, T, O, G in that order, with descending total
weight in each phase. Every internal edge must point strictly before its
batch. Advances from M and T point into O, and advances from O and G point
into G. A saved copy of G makes all advance reads use old values.

The graph has 18,398,356 states, 343,623,491 target entries and 469,805,779
arrows. The maximum rate is 46. To save memory the program stores one byte
per state for the number of target entries and rebuilds offsets in each batch.

## Why a single sweep certifies the bound

Take $S=10^{12}$ and any bounded integer table $V$. For each state let
$I(s)$ and $A(s)$ be the multisets of internal and advancing destinations,
and put $d=|I(s)|+|A(s)|$. In the order above compute

$$
W(s)=\left\lceil
\frac{S+\sum_{t\in I(s)}W(t)+\sum_{t\in A(s)}V(t)}{d}
\right\rceil,\qquad B=\max_s\bigl(W(s)-V(s)\bigr).
$$

The time to the next selected arrow has mean $1/d$, with each arrow
equally likely. Internal paths terminate because indices decrease.
Induction in batch order therefore bounds the expected time to the next
advance plus the expected value of $V/S$ at that advance by $W(s)/S$.
Subtract $V(s)/S$ and sum conditional expectations until column $n\ge4$.
The potential terms telescope, giving the expected time bound

$$
4+(n-4)B/S+(\max V-\min V)/S.
$$

The plane reaches the line by then. For undirected exponential passage times,
the time from the origin to the vertical line at $n$, divided by $n$,
converges in $L^1$ to $\mu(e_1)$ [as stated by Alm and Deijfen, p. 5](https://arxiv.org/pdf/1412.5924#page=5).
Dividing by $n$ and taking the limit gives $\mu(e_1)\le B/S$.
The program uses 54 centered sweeps to choose $V$ and reports the bound
from sweep 55. The proof works for any input table, regardless of convergence.

The lag masks fit in signed eight bits even after a shift. The largest raw
table has $5^{11}+8\cdot5^9$ addresses, within signed 32 bits. A packed
entry is four times an index below $2^{28}$ plus a multiplicity minus one
from zero through three. The rate cap of 96 bounds both the byte counts
and the 32-bit offsets for batches of at most 80,000 states. Starting from
zero, the program checks centered inputs against $10S$ in magnitude and
each computed batch against $411S$. Hence $96\cdot411S+S+96$ bounds the
absolute value of even an undivided sum, below $2^{63}-1$. The same bound
covers differences and centering. Ceiling division is exact for either sign.

## Reproduction and credit

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6, with assertions enabled.
The last line gives the exact interval. Developed by @matthew-walters
with Codex (gpt-6). Code adapted under Apache-2.0 from
[@ururk's ururk-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342)
at fc125b9ae3160b3a6576169d7d7dd0aa0a3fc4ff (desk #3450, #3458, #3496),
building on [@vick33's vick33-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334)
(#3243), @rajsqr (#2575), and [@green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279).
