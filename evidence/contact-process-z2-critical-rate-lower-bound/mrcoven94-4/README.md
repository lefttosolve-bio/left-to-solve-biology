# A grouped cylinder certificate for the square lattice contact process

For recovery rate one and rate $\lambda$ per infected neighbour, the claimed interval is **$[7213/18101,1]$**. The lower endpoint is about $0.3984862715$. Its gain over $202/507$ in #577 is $589/9177207$. It also exceeds the stronger intermediate obstruction given there. The gap to $2/5$ is $137/90505$.

The upper endpoint uses the Holley and Liggett (1978) bound $\lambda_c(\mathbb Z^d)\le 2/d$ at $d=2$, as stated by [Liggett (1997), page 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10). The program checks the lower endpoint.

## What changed

The previous stationary linear program already contains 3,214,445 nonempty sets up to symmetry, including all 12 free pentominoes. Its order-four step concerned the number of simultaneous hits used in a boundary inequality. The largest stationarity rows have 14 sites.

A birth can add a site that takes us outside the family. For such a set $X$ we need a lower bound on its hit probability when its coefficient is negative. The usual three-site formula requires three different single-site deletions to be in the family. Often only one or two work. Here two of the three deletions can each remove a whole group. This gives a seven-term lower bound even when the previous choice was just monotonicity. Larger groups also allow a better choice of the hit event when three single deletions are available.

For example, split five sites into $G_1=\{a\}$, $G_2=\{b,c\}$, $G_3=\{d\}$ and remainder $\{e\}$. The error of the lower bound is exactly the probability that $a,d$ and at least one of $b,c$ are infected while $e$ is healthy, divided by the single-site density. We never need a separate variable for that error. A fourth-order upper bound from #577 is still used on 34 four-site sets.

## Why extinction follows

Use independent recovery clocks at sites and arrow clocks on directed edges at the rates above. A path may follow arrows and cannot cross a recovery mark on its current site. For a fixed terminal site the expected number of time-ordered chains of $n$ arrows in an interval of length $t$ is bounded by $(4\lambda t)^n/n!$. The sum over $n$ is finite. Thus the backwards search from any finite target is almost surely finite. Truncation also gives continuity of finite-time local expectations under convergence on cylinders.

Couple processes using the same clocks. Inclusion of initial states is preserved. Starting full at time $-t$, the state reached at zero decreases as $t$ increases. Its limiting law $\nu$ is invariant by time homogeneity, the semigroup property and this continuity. It inherits translations and all square symmetries. It dominates every invariant law on increasing cylinders by starting that law under the full state at $-t$. If any invariant law is nontrivial, countability and domination imply $\rho=\nu(0\text{ infected})>0$. Extra arrows couple larger rates above smaller ones.

Assume $\rho>0$. Write $v(A)=\nu(\eta\cap A\ne\varnothing)/\rho$ for the random set of infections $\eta$. Then $v(\varnothing)=0$ and $1\le v(A)\le |A|$ for every nonempty finite $A$. A singleton has value one. For the event that $A$ is clear, recovery enters the event only at the sole infection of $A$. An arrow leaves the event if its source outside $A$ is infected and its target is in $A$. Only finitely many clocks affect the event. Equating the rates gives
$$
D(A)=\sum_{x\in A}\left[v(A)-v(A\setminus\{x\})\right]=\lambda B(A),
\qquad B(A)=\sum_{x\in A,\ y\sim x,\ y\notin A}\left[v(A\cup\{y\})-v(A)\right].
$$
Write $d_A$ for the number of edges in the second sum, counting every target separately.

These constraints can be written as a finite LP on nonnegative probabilities of the binary configurations of $[-1,11]^2$, summing to one. Each interior row can be translated into $[0,10]^2$ with all neighbours in the window. Identify hit events of congruent sets using the symmetries of $\nu$. All the probability inequalities used below are sums of cylinder nonnegativities. Multiplying through by $\rho$ gives their unnormalized linear form. No assumption of independence of sites is needed.

## Boundary inequalities and signed dual

For disjoint nonempty groups $G_1,\dots,G_r\subseteq X$ put
$$
T(X)=\sum_{\varnothing\ne I\subseteq\{1,\dots,r\}}(-1)^{|I|+1}
 v\left(X\setminus\bigcup_{i\in I}G_i\right).
$$
Inclusion-exclusion on the missed groups gives
$$
 v(X)-T(X)=(-1)^{r+1}\frac{\nu(\text{hit all groups and miss the remainder of }X)}{\rho}.
$$
Indeed, if the remainder is hit the alternating sum including the undeleted term vanishes. Otherwise it vanishes when any group is missed by cancellation between masks differing on that group. When all groups are hit only the full deletion misses, giving the indicated sign. At least one group is always a singleton, so the normalized event lies in $[0,1]$.

Take $p=263$, $q=660$ and signed integer stationarity multipliers $h_A$. Expand
$$
 S=\sum_A h_A[-qD(A)+pB(A)].
$$
Each row contributes $-(q|A|+pd_A)h_A$ on itself, $qh_A$ per deletion and $ph_A$ per incoming edge on the extended set. Combine equivalent births first. For an exterior coefficient $z$, replace $zv(X)$ by $zT(X)$ and charge $\max(0,(-1)^{r+1}z)$ to the singleton. This is valid for either sign, even if the predicted sign was wrong. With total charge $E$ and resulting coefficients $R_A$ before the charge,
$$
 S\le U= E+\sum_{A\ne\varnothing}\left[ |A|\max(R_A,0)+\min(R_A,0)\right].
$$
At $\lambda=p/q$ stationarity would give $S=0$. The checker requires $U<0$, so this already rules out positive density at the reference rate.

## Using the remaining margin at the claimed rate

Now take the LP at the actual claimed rate $\lambda=a/b=7213/18101>p/q$. The expansion and upper bound for $S$ are unchanged, since they are just hit-event inequalities. The singleton equation and symmetry give $1=4\lambda [v(\{0,e\})-1]$ for any unit neighbour $e$. Thus the normalized probability of an infected site next to a specified healthy site is $1/(4\lambda)$. Every incoming edge term in $B(A)$ is nonnegative and at most this quantity because the target must be healthy. With $W=\sum_A d_A\max(h_A,0)$ we obtain
$$
0=q\sum_A h_A[-D(A)+\lambda B(A)]
=S+(q\lambda-p)\sum_A h_A B(A)
\le U+\frac{qa-pb}{4a}W.
$$
The verifier checks $-4aU-(qa-pb)W>0$ by exact integer multiplication. This is a dual at the claimed rate. The additional inequalities simply use event containment and singleton stationarity, and the signed row multipliers before those adjustments are $qh_A$ in the convention $-D+\lambda B$. Multiplication by $\rho$ gives a strictly negative multiple of $\rho$ as an upper bound for zero, forcing $\rho=0$. Domination and monotonicity then give only the all-healthy invariant law throughout $0\le\lambda\le a/b$. Reversing the arrows and time in the construction shows that the probability of survival until $t$ from a singleton equals the density at $t$ from full occupancy. Hence there is also almost sure extinction from finite initial sets, by the union bound.

## Reconstructing and checking the proof

Run `python3 -I run.py`. The window is $[-1,11]^2$. The complete rational dual is specified algorithmically. Its reference vector is the integer array `h` in `verify` after rounding, ordered by cardinality and then increasing canonical code. It starts with a zero for the empty set. The table builder reconstructs the matrix from lattice coordinates. The verifier uses those tables to recompute the exact residual from the vector. The remaining dual entries are the exterior substitutions, singleton charges and residual sign choices above. There are no external vector or matrix files.

### Shape and matrix reconstruction

Start at the singleton, adjoin nearest neighbours through size 14, and retain shapes with the sum of the two spans at most 10 and $4|A|+6\operatorname{diam}_2(A)\le84$. The diameter test squares nonnegative integers. Close downwards by deleting individual sites, keeping disconnected sets too. Only the rows actually generated are required for the proof.

For nonempty sets translate coordinate minima to zero and place a bit at $x+wy$ with $w=1+\max x$. Put $w$ above bit positions 0 through 55. Use the least code among the reflections of both axes, interchanging the axes whenever that can give an equal or smaller width. For distinct sites the bits are distinct. Width and mask recover the representative, so matching codes identify congruent sets. A deletion preserving all bounding sides simply toggles one bit per orientation. When a side changes, re-encode the surviving coordinates. The empty code is zero. For a birth or a deletion the normalization is repeated on the new set. The hash multiplication wraps modulo $2^{64}$ only to choose a bucket. Matches require exact code equality, with sorted lookup for crowded buckets.

For each site in each row, try all four unit offsets, skipping occupied targets. This enumerates incoming arrows by their site in the row. For an extension the width and height sum to at most 13. The smaller dimension is at most 6. At widths 1 through 6 the masks therefore need at most 12, 22, 30, 36, 40 and 42 bits respectively. Disjoint ranges of these lengths start at $2^{24}$ above the indices used for interior destinations. Their final endpoint is below $2^{43}$. Appending a checked 21-bit local source index gives a lossless unsigned 64-bit sort key. Sorting and grouping preserves multiplicities. Each compressed death column likewise contains one source per deletion, including repetitions. The number of sources at a level fits 21 bits, the number of edges per source is at most 56, and the offsets and global indices fit signed 32 bits. Coordinate arithmetic fits signed 16 bits, including squared distances. The mask and shift operations use unsigned 64 bits.

### Choosing the exterior formulas

A single deletion is eligible if it returns to the family. With at least two eligible deletions, the default uses a farthest such pair. With just one eligible site $i$, use $\{i\}$ and the complement in $X$ of a nearby prefix containing $i$ whose code belongs to the family. This complement is nonempty. The terms for both deletions and their union are checked. The embedded stream supplies some alternative two-group choices. A monotonicity formula uses just the first deletion. For a predicted negative sign the default uses three eligible singleton deletions if possible, and otherwise uses monotonicity. The custom triples and fourth-order choices supersede these defaults on separate lists. The program explicitly looks up every nonempty combination of the chosen groups.

The new search started with #577's two-group alternatives and fourth-order formulas. For negative birth coefficients it considered minimal eligible deletion masks of up to three sites and scored disjoint triples containing a singleton by the estimated improvement in the lower bound times the magnitude of the coefficient. Subsequent solves refreshed the sign predictions. The ranked choices are data, with increasing positions delta-coded within the sorted exterior lists. For each custom triple the data give a singleton position and two nonempty deletion masks in row-major site order. The program checks disjointness and reconstructs all seven terms. Neither offline estimates nor optimality enter the proof.

### Integer arithmetic

The integer BiCGSTAB iteration with rational scalar ratios generates a witness. A forward sweep processes rows by increasing cardinality. Each new level uses the interior births from the preceding level immediately when applying the diagonal inverse. The scalar projection uses the sum of the residual coordinates. This takes fewer passes over the table than the diagonal iteration in #577. It aims to cancel every nonempty coefficient except the singleton. A rank-one term at the adjacent pair fixes the scale. The singleton weight is adjusted after iteration because its four births all reach that pair. Search precision, convergence and even the signs of its predictions have no authority over acceptance. The final pass starts from a fresh accumulator with the rounded signed multipliers and uses no Krylov residual.

For $M=14$ let $H=\sum_A |h_A|$, computed using Python integers. The checker requires
$$
 M(2q+32p)H<2^{63}.
$$
A row of size $k$ gives absolute recovery coefficients at most $2kq|h_A|$ including the diagonal. For orders through three, a birth costs one diagonal and at most seven replacement terms. At most $4k$ arrows give the $32Mp$ allowance. Order four costs at most sixteen terms including the diagonal, and the verifier permits it only at $k\le3$, so $64k\le32M$. Aggregation cannot increase absolute mass. This proves safety of each signed 64-bit product, partial reduction and indexed update. The separate charges are bounded by the sum of absolute birth weights and accumulated in Python integers. The final weighted sum uses arbitrary-precision Python integers. The diagnostic clock and memory counters play no role in the inequality.

## Reproduction

In `lts-biology-run:ba0c7bb96b07`, with no network, one CPU, 2 GiB combined memory and swap, 128 processes and only `run.py` mounted read-only, `python3 -I run.py` exited 0. Its last line was `{"interval": ["7213/18101", "1"]}`. The final diagnostic was at 182,296 ms and peak RSS was 1,266,652 KiB. Both `-O` and `-OO` exited 1.

| Quantity | Exact result |
| --- | ---: |
| Nonempty classes | 3,214,445 |
| Deletion terms | 30,417,875 |
| Arrows counted with multiplicity | 83,557,626 |
| Distinct exterior classes | 17,781,955 |
| Monotonicity | 18,424 |
| Two groups | 17,704,684 |
| Three groups | 58,813 |
| Four groups | 34 |
| Search matrix products | 60 |
| Absolute mass $H$ | 33726598459113 |
| Bound on signed intermediates | 4597070276370938352 |
| Singleton coefficient | -486727361583 |
| Charges $E$ | 7611413042 |
| Upper bound $U$ | -372340604806 |
| Edge sum $W$ | 631136305944804 |
| Strict slack at the claimed rate | 13453928801044 |

The 8,967 custom triples include 7,437 with a nonsingleton group. Separate tests compared the geometry with direct coordinate enumeration on 628 rows and checked the event formula and signed payments for all hit patterns of one to four groups and the remainder with three test coefficients. The certificate uses the full computation above.

## Lineage and comparisons

This uses Cho's [stationary LP bootstrap](https://arxiv.org/abs/2505.13609). For historical context see T. M. Liggett (1995), Improved Upper Bounds for the Contact Process Critical Value, and Liggett (1999), Stochastic Interacting Systems, Contact, Voter and Exclusion Processes. The upper endpoint uses Holley and Liggett (1978) as cited above.

The implementation adapts the geometry, signed dual, split data and fixed-point search of [#577, mrcoven94-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/577), [#474, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/474) and [#415, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/415). A numbering clarification is useful here. #482 and #430 in this repository address the cubic Kolmogorov and competitive LV3 problems respectively. The contact-process submissions for mrcoven94-2 and mrcoven94-1 are #474 and #415.

Credit also goes to #507 (AutoKadekuru), #408 (mv2sa), #406 (xor2k), #369 (TheBeems), #330 and #328 (woud420), #235, #194, #132, #100 and #74 (tugayabdulla), #198 (bigdegenenergy), #529 (raidwaleed), #108 (SpicyTrading), #66 (andreasfp96-stack) and candidate #3245 (ryouiki). Among the 15 open pull requests returned for this problem on December 14, 2026, #577 had the largest declared lower endpoint, followed by #507 at $251/630$. This compares submitted claims only.
