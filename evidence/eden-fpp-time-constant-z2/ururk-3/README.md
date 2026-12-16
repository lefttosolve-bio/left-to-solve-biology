# An upper bound from two additional sites in a twelve-row growth process

For independent mean-one exponential edge times on the square lattice the certificate gives
$$
\mu(e_1)\ \le\ \frac{437944643863}{10^{12}} = 0.437944643863.
$$
This improves the upper endpoint of 0.4380343194 in [@vick33's PR 334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334). The lower endpoint 0.30 is the published Alm–Parviainen bound, also stated in the [review by Alm and Deijfen](https://arxiv.org/pdf/1412.5924#page=4). The checker computes only the upper endpoint. More recent lower-bound candidates are separate.

## What changed

Index each row relative to the current leading column $X$. The site in column $X-j$ has lag $j$. In the earlier process a leader might lose a site that could still generate a useful arrow. I retain two kinds of information.

* When there are exactly two leaders, the one missing its lag-1 site, if any, may still have lag 2. That site can contribute an eastward arrow into the gap, or a lateral arrow to a trailing row. The two leaders must then be adjacent. Three possible nonempty leader records are $\{0\},\{0,2\},\{0,1\}$. Reaching lag 1 permits dropping the record at 2.
* With just one leader and no other row at lag 1, retain the leader's lag 3 when one neighbor starts at 2 and the other at 4 or is empty. Lag 3 can reach the slow neighbor. While the condition holds a previously absent lag 3 can also be reached and recorded.

The two changes apply in different phases. I also use shorter addresses for the phases with one close follower or two leaders, and check the encoding on every accepted transition.

## Coupling and finite state space

Use independent unit-rate Poisson clocks on directed edges. The reached set grows by an arrow from a reached vertex. At each boundary edge only the outward direction matters, with a fresh exponential waiting time, giving the ordinary undirected exponential first-passage law. The rate of discoveries after $k$ discoveries is at most $4(k+1)$, which rules out explosion.

A record at column $x$ and row residue modulo 12 certifies one actual reached representative with that column and residue. Use the actual neighbor of a representative for the target of its clock, including across the cyclic seam. Distinct source and direction pairs are distinct directed edges. Even when the target was already reached in the plane, it is available for a new record. At stopping times the selected clocks have fresh independent future increments. Deleting records or ignoring clocks can only delay the comparison with first reach of a column. Row translations and reflection permute the residues and directions and can be applied to the labels.

First wait for four successive eastward arrows on the axis from the origin. This takes expected time 4 and supplies a row with lags 0 through 4, all other rows empty. An eastward arrow from a leader advances $X$ by one, increasing all old lags by one. The remaining selected moves are internal.

Keep the smallest lag of each row, or the empty record if the row trails the cutoff. The following table specifies additional records before restoration.

| Phase | Leading rows | Cutoff | Additional records |
|---|---|---:|---|
| G | One, with no other row starting at 1 | 4 | Leader lags 1 and 2, plus lag 3 if available under the condition above |
| O | One, with a row starting at 1 | 3 | Leader lag 1. Also retain leader lag 2 when present if one neighbor starts at 1 and the other starts at 3 or is empty. A row starting at 1 retains lag 2 if available and some neighbor starts beyond 2 or is empty. |
| T | Two | 3 | Lag 1 at a leader if present, otherwise lag 2 if present |
| M | Three or more | 2 | Lag 1 at a leader if present |

For a nonempty row whose smallest lag is $m$, let $h$ be the smaller of the two neighboring minima, counting empty neighbors as at the cutoff. When $m<h$ include every lag from $m$ through $h$ in the restored set $R(s)$. Availability is an induction. The initial state has every required site. For each effective arrow into a site, form $Y$ by adding the site to $R(s)$, shifting and rotating when advancing. The code encodes the next state $t$ and explicitly checks $R(t)\subseteq Y$ **before** the lookup modulo symmetry. Thus any forced sites really have representatives, even after a change of phase.

Accept arrows that advance, improve a row minimum, or add an allowed extra site. The horizontal shifts and the two neighboring masks enumerate all sources for each target. Multiplicity counts the distinct directed clocks, at most four per target. Ignoring all other arrows preserves the guarantee. There is always an advance clock.

## Encoding and enumeration

An anchor is a leader carrying lag 1. Put it at row zero. G and O have a unique leader. In T an unbacked leader has to be next to its backed partner. In M each cyclic run of leaders contains a backed leader. The initial configuration satisfies the restrictions. The transition checks require the new word to be exactly recovered from its raw address and to have a valid lookup. Thus the enumerated set is closed for this construction. The least address over valid orientations indexes a state, and each orientation is checked for agreement when stored.

The digit masks in `run.py` list lags as bits. In G the eleven ordinary digits have base 4 and the high digit is the conditional leader bit. M uses eleven base-5 digits. In O the ordinary address block has size $5^{11}$. When the leader carries the optional lag 2, there are only eight ordered neighbor digit pairs, from $\{3,4\}\times\{0,1\}$ and reversals. Each pair indexes a block of $5^9$ ordinary interior words. In T remove the second leader digit, moving the last ordinary digit to its place if needed. The ten ordinary digits have base 4. There are eleven choices for a second backed leader and four more for a secondary leader without lag 1, given its side and lag-2 bit. This uses $15\cdot4^{10}$ addresses.

The graph has 16,694,164 states, 309,854,957 destination entries and 423,956,851 arrows. The phases are processed M, T, O, G with decreasing total digit weight within each phase. Every internal successor has index strictly below the current batch, checked explicitly. Advances from M and T use old O values. Advances from O use old G values. The only advances into a phase being overwritten are G to G, for which the program keeps a separate copy.

## Expected time per column

Let $S=10^{12}$. Given any bounded integer input table $V$, compute in batch order
$$
W(s)=\left\lceil\frac{S+\sum_{t\in I(s)}W(t)+\sum_{t\in A(s)}V(t)}{d(s)}\right\rceil,\qquad
B=\max_s(W(s)-V(s)).
$$
Here $I,A$ are multisets of internal and advancing destinations and $d$ counts all selected arrows with multiplicity. The next selected clock has mean waiting time $1/d$, with each arrow equally likely. Induction over the decreasing internal indices bounds the expected time to the next advance plus the expected terminal value $V/S$ by $W(s)/S$. Internal paths are finite. Subtracting $V(s)/S$ and summing conditional expectations telescopes, giving the bound
$$
4+(n-4)B/S+(\max V-\min V)/S
$$
on expected time until column $n\ge4$ in the recorded process. The plane reaches the vertical line at $n$ no later. The mean time to this line divided by $n$ tends to the axial constant by the $L^1$ result on [page 5 of Alm and Deijfen](https://arxiv.org/pdf/1412.5924#page=5). Hence $\mu(e_1)\le B/S$ for every input table. Repeated sweeps and centering only select a good input table. No convergence assumption is needed.

Each packed entry is four times an index less than $2^{28}$ plus a multiplicity minus one in 0 through 3. Addresses fit in signed 32 bits. Masks, shifts and the maximum effective degree 46 fit in signed 8 bits. The checked cap of 96 and batches of at most 80,000 give 32-bit offsets. The initial values are zero. Input magnitudes are checked against $10S$, computed batches against $411S$. Thus even $96\cdot411 S+S+96$ fits signed 64 bits before division. Centering and differences also fit. All comparisons used in the bound are integer operations.

## Reproduction and credit

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. The last line gives the exact interval. Developed by @ururk with OpenAI Codex (gpt-6). Adapted under Apache-2.0 from [vick33-1](https://github.com/vick33/left-to-solve-biology/tree/7a2bbfada31b3ea3cbcc9e49dba309c46f140aa6/evidence/eden-fpp-time-constant-z2/vick33-1) by @vick33 (desk #3243, my replay #3306), building on @rajsqr (#2575, my replay #3160) and @green87945 ([PR 279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279)).
