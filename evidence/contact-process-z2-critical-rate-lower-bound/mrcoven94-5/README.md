# A lower bound for the contact process on the square lattice

With recovery rate one and infection rate $\lambda$ per infected neighbour, this certificate gives **$\lambda_c(\mathbb Z^2)\in[373/936,1]$**. The lower endpoint is approximately $0.3985042735$. The exact increase over $7213/18101$ in #603 is $305/16942536$. The remaining distance to $2/5$ is $7/4680$.

The upper endpoint uses the Holley and Liggett (1978) bound $\lambda_c(\mathbb Z^d)\le 2/d$ at $d=2$, as stated by [Liggett (1997), page 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10). The program checks the lower endpoint.

## What changed

I kept the 3,214,445 stationarity rows of #603 and searched for stronger lower bounds on exterior hit probabilities with negative coefficients. When only one or two individual deletions return to the family, I searched minimal deletion groups of up to nine sites. For other exterior sets I searched groups of up to five sites on selected rows. The resulting certificate uses 25,523 custom triples, up from 8,967. Of these, 17,120 use a nonsingleton group. In 146 of the triples at least one group has four or five sites.

The checker works directly at $373/936$. It bounds the size of integer updates separately for each cardinality, allowing a more precise integer vector. The source indices for recoveries and arrows use three bytes each. Building the largest levels first reduces the memory used for temporary sorting arrays.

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

Take $p=373$, $q=936$ and signed integer stationarity multipliers $h_A$. Expand
$$
 S=\sum_A h_A[-qD(A)+pB(A)].
$$
Each row contributes $-(q|A|+pd_A)h_A$ on itself, $qh_A$ per deletion and $ph_A$ per incoming edge on the extended set. Combine equivalent births first. For an exterior coefficient $z$, replace $zv(X)$ by $zT(X)$ and charge $\max(0,(-1)^{r+1}z)$ to the singleton. This is valid for either sign, even if the predicted sign was wrong. With total charge $E$ and resulting coefficients $R_A$ before the charge,
$$
 S\le U= E+\sum_{A\ne\varnothing}\left[ |A|\max(R_A,0)+\min(R_A,0)\right].
$$
At $\lambda=p/q$ stationarity would give $S=0$. The checker requires $U<0$, contradicting positive density. This argument uses no FKG or independence assumption on the sites of a stationary configuration. The cylinder inequalities are pointwise before integration.

Domination and monotonicity now rule out nontrivial invariant laws at every rate up to and including $p/q$. Reversal of time and arrows identifies the probability of survival to time $t$ from a singleton with the density at time $t$ from full occupancy. The latter tends to zero. A union bound gives extinction from every finite initial set.

### A twelve-site example from the certificate

Consider the zero-based exterior position 294601 for births from eleven-site sets. The rows below run from $y=0$ to $y=6$, with $x$ increasing to the right. Dots lie outside $X$. Letters A, B and C are the three deletion groups, and R is the remainder.

```text
..CC
...B
R..B
R..B
R.BB
R...
A...
```

Only A can be deleted individually to return to the family. Deleting the whole five-site B or the two-site C also returns to the family. The aggregated coefficient is $-4523749222$, so a lower bound is needed. Monotonicity alone would replace $v(X)$ by $v(X\setminus \mathrm{A})$. The three-group formula adds the normalized probability that A is infected, R is clear and at least one of B or C is entirely clear. This extra term is nonnegative. The checker calculates the formula from all seven proper subsets obtained by deleting groups.

## Reconstructing the dual

Run `python -I run.py`. The vector is specified algorithmically in the single script. The stationarity multipliers are the integers in `verify` after the shift by one bit, in order of cardinality and then increasing canonical code. Entry zero corresponds to the empty set. The other dual coefficients follow from the boundary choices, mismatch charges and signs of the final residuals. The computation reconstructs the table from coordinates and requires no external files.

### Shape and matrix reconstruction

Start at the singleton, adjoin nearest neighbours through size 14, and retain shapes with the sum of the two spans at most 10 and $4|A|+6\operatorname{diam}_2(A)\le84$. The diameter test squares nonnegative integers. Close downwards by deleting individual sites, keeping disconnected sets too. Only the rows actually generated are required for the proof.

For nonempty sets translate coordinate minima to zero and place a bit at $x+wy$ with $w=1+\max x$. Put $w$ above bit positions 0 through 55. Use the least code among the reflections of both axes, interchanging the axes whenever that can give an equal or smaller width. For distinct sites the bits are distinct. Width and mask recover the representative, so matching codes identify congruent sets. A deletion preserving all bounding sides simply toggles one bit per orientation. When a side changes, re-encode the surviving coordinates. The empty code is zero. For a birth or a deletion the normalization is repeated on the new set. The hash multiplication wraps modulo $2^{64}$ only to choose a bucket. Matches require exact code equality, with sorted lookup for crowded buckets.

For each site in each row, try all four unit offsets, skipping offsets that stay in the set. This enumerates incoming arrows by their site in the row. For an extension the width and height sum to at most 13. The smaller dimension is at most 6. At widths 1 through 6 the masks therefore need at most 12, 22, 30, 36, 40 and 42 bits respectively. Disjoint ranges of these lengths start at $2^{24}$ above the indices used for interior destinations. Their final endpoint is below $2^{43}$. Appending a checked 21-bit local source index gives a lossless unsigned 64-bit sort key. Sorting and grouping preserve multiplicities. Each compressed death column likewise contains one source per deletion, including repetitions. The number of sources at a level fits 21 bits, the number of edges per source is at most 56, and the offsets and global indices fit signed 32 bits. Coordinate arithmetic fits signed 16 bits, including squared distances. The lattice masks and the packed arrow sort keys use unsigned 64 bits.

### Choosing the exterior formulas

A single-site deletion is eligible if it returns to the family. With at least two eligible deletions, the default uses a farthest such pair. With just one eligible site $i$, use $\{i\}$ and the complement in $X$ of a nearby prefix containing $i$ whose code belongs to the family. This complement is nonempty. The terms for both deletions and their union are checked. The embedded stream supplies some alternative two-group choices. A monotonicity formula uses just the first deletion. For a predicted negative sign the default uses three eligible singleton deletions if possible, and otherwise uses monotonicity. The custom triples and fourth-order choices supersede these defaults on separate lists. The program explicitly looks up every nonempty combination of the chosen groups.

The tables keep each source index $i$ as a low unsigned 16-bit word and a high unsigned byte. The bound $0\le i<2^{24}$ is checked when storing them. The inverse operation shifts the high byte left by 16 in signed 32-bit arithmetic and adds the low word. Slices end at group boundaries, so each reduction includes all occurrences of its destination. Interior birth destinations within a level are distinct after grouping. For a replacement column the same destination can occur many times, so these updates use `numpy.add.at`.

### Search data and verification

I retained most two-group alternatives and all 34 fourth-order choices of #603. In the offline search, approximate union values ranked disjoint triples with one singleton. The score was the improvement over the default lower bound times the magnitude of the estimated exterior coefficient. The search considered inclusion-minimal eligible deletions and then updated the sign predictions with new dual solves. The search estimates, including any floating-point work used offline to rank the masks, are unnecessary for replay. All constants and operations in the mathematical computation in `run.py` use integers or fractions.

The embedded data are hints. Blocks of 490 base-93 digits recover 400 bytes each in little-endian order. Truncate the last block to the encoded length and decompress with LZMA. The alphabet is printable ASCII from space to tilde excluding apostrophe and backslash. Within each cardinality, sorted lists of exterior positions are stored as successive positive differences starting at position $-1$. Variable-length integers use seven data bits per byte with the low bits first. The pair tags encode a singleton index and a second deletion mask. The other lists specify negative predictions, four-singleton masks and custom triples. Every chosen triple must have three nonempty disjoint masks in range, one of them a singleton. For each of its seven deletion masks the verifier checks membership and recovers the corresponding index.

An integer BiCGSTAB iteration generates a candidate. In a forward sweep, the diagonal solve for one cardinality uses the interior births from the previous one. A rank-one term at the adjacent pair fixes the scale, and the singleton weight is adjusted at the end. The two dot products used for the stabilization step are summed in blocks of at most 4096 entries with factors of absolute value at most $2^{25}$, then combined as Python integers. Rounding, sign prediction, the stopping test and convergence have no role in the validity of the certificate. The verifier starts a separate calculation from the integer weights and the geometry tables.

### Bounds for the integer verifier

Let $H=\sum_A |h_A|$, evaluated with arbitrary-precision integers. The diagonal coefficients are safe because the checker first requires
$$
 (14q+56p)\max_A |h_A|<2^{63}.
$$
At cardinality $k$ let $H_k=\sum_{|A|=k}|h_A|$ and $J_k=\sum_{|A|=k}d_A|h_A|$. Both fit in signed 64 bits by the check $4kH<2^{63}$. Write $N$ for the current coefficient array, initially just the diagonal. Before updating this level, the program computes with Python integers
$$
 L_k=\max_A|N_A|+kqH_k+c_k p J_k,\qquad
 c_k=\begin{cases}15 & k\le 3,\\7 & k>3.\end{cases}
$$
It requires $L_k<2^{63}$. Each recovery contributes once per deleted site. Each arrow contributes to one interior term or to at most $c_k$ replacements. The program checks that four-site formulas occur only for $k\le3$. The bound applies even before cancellation and covers the full absolute sum of the updates at that level, including repeated indices. It therefore also bounds the intermediate reductions and products. Each charge reduction is bounded by $pJ_k$, and the cumulative charge and final sum use Python integers. Clock and resource diagnostics are separate from the proof.

## Reproduction

In the offline image `lts-biology-run:ba0c7bb96b07`, with one CPU, a 2 GiB memory limit, no swap allowance, 128 processes, a read-only filesystem and only `run.py` mounted, `python -I run.py` exited 0. The last stdout line was `{"interval": ["373/936", "1"]}`. The final diagnostic recorded 175,321 ms and 1,077,776 KiB peak RSS. Both `-O` and `-OO` exited 1.

| Quantity | Exact result |
| --- | ---: |
| Nonempty classes | 3,214,445 |
| Deletion terms | 30,417,875 |
| Arrows with multiplicity | 83,557,626 |
| Distinct exterior classes | 17,781,955 |
| Monotonicity | 9,559 |
| Two groups | 17,704,047 |
| Three groups | 68,315 |
| Four groups | 34 |
| Search matrix products | 58 |
| Absolute mass $H$ | 539853082647011 |
| Largest $L_k$ | 6297949497045262036 |
| Singleton coefficient before charges | -921489766099 |
| Charges $E$ | 1043281 |
| Upper sum $U$ | -498034168404 |

As a separate cross-check I used a second implementation in C++ with the same integer weights and hints. It regenerated the shapes and directed-edge multiplicities from coordinates, rebuilt the substitutions, and matched the counts, mass, singleton coefficient, charges and final upper sum using 128-bit accumulation. Exhaustive checks over binary group-hit patterns covered 180 signed inequalities. On five small sets, 5,664 configurations also gave the same generator by direct site flips as by the hit-event formula.

## Lineage and comparisons

This uses Cho's [stationary LP bootstrap](https://arxiv.org/abs/2505.13609). For historical context see T. M. Liggett (1995), Improved Upper Bounds for the Contact Process Critical Value, and Liggett (1999), Stochastic Interacting Systems, Contact, Voter and Exclusion Processes. The upper endpoint uses Holley and Liggett (1978) as cited above.

The direct predecessor is [#603 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/603). It supplied the geometry, grouped cylinder argument, starting split data and integer search. I also credit [#577 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/577), [#474 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/474) and [#415 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/415). The references supplied for these three contributions were #563 (mrcoven94-3), #467 (mrcoven94-2) and #416 (mrcoven94-1). Those numbers in the upstream repository refer to the SAIRS, unknotting-number and Klarner-constant problems, respectively. The links above point to the contact-process submissions.

Credit also goes to #507 (AutoKadekuru), #408 (mv2sa), #406 (xor2k), #369 (TheBeems), #330 and #328 (woud420), #235, #194, #132, #100 and #74 (tugayabdulla), #198 (bigdegenenergy), #529 (raidwaleed), #108 (SpicyTrading), #66 (andreasfp96-stack) and candidate #3245 (ryouiki). The 16 open PRs returned for this problem on December 14, 2026 had a highest declared lower endpoint of $7213/18101$ in #603. This comparison uses submitted claims.
