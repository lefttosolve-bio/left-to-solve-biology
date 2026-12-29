# A fourth-order cylinder certificate for the square lattice contact process

The interval is $[202/507,1]$ for recovery rate one and infection rate $\lambda$ per infected neighbour. The new lower endpoint is about $0.3984220907$. It exceeds the endpoint $199189/500000$ in #474 and also exceeds the stronger intermediate fraction reported there. It falls short of $0.3995$.

The upper endpoint follows from Holley and Liggett (1978), $\lambda_c(\mathbb Z^d)\le 2/d$, at $d=2$. See [Liggett, Stochastic models of interacting systems (1997), p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10). The program certifies the lower endpoint.

## Why a finite LP suffices

Place rate-one recovery clocks at sites and independent rate-$\lambda$ arrows on directed nearest-neighbour edges. An infection travels forward on paths that follow arrows and avoid recovery marks. For a fixed terminal site and a time interval of length $t$, the expected number of time-ordered chains of $n$ arrows ending there is at most $(4\lambda t)^n/n!$. Summability makes the backward search from any finite set almost surely finite. Truncating that search gives continuity of finite-time cylinder expectations under convergence on cylinders.

Under common clocks the process preserves inclusion. The configuration at time zero reached from the fully infected lattice at time $-t$ decreases as $t$ increases. Its limiting law $\nu$ is invariant by the semigroup property and the continuity just described. It has translation and square symmetries, and dominates every invariant law on increasing cylinder events by starting that law at $-t$ under the full configuration. Any nontrivial invariant law therefore implies $\rho=\nu(0\text{ infected})>0$ by countability. Adding arrows couples increasing rates.

Assume $\rho>0$ and put $v(A)=\nu(\eta\cap A\ne\varnothing)/\rho$ for finite site sets, where $\eta$ is the set of infections. We have $v(\varnothing)=0$ and $1\le v(A)\le |A|$ for nonempty $A$ by inclusion and the union bound. In particular, singletons have value one. Work modulo translations, rotations and reflections. The LP can equivalently use unnormalized probabilities of binary configurations in $[-1,11]^2$. All cylinders and their single-step extensions used below fit there up to translation. Symmetry equates probabilities of congruent events that fit in the window. Multiplying the inequalities by $\rho$ recovers the unnormalized form.

Stationarity for the event that $A$ is clear gives
$$
D(A)=\sum_{x\in A}\big[v(A)-v(A\setminus\{x\})\big]
=\lambda B(A),\qquad
B(A)=\sum_{x\in A,\ y\sim x,\ y\notin A}
\big[v(A\cup\{y\})-v(A)\big].
$$
Recovery enters that event exactly at a sole infection in $A$. An incoming arrow exits it when its source is infected. Only finitely many clocks affect the event. The second sum counts every edge, including distinct edges from the same source. Write $d_A$ for their number.

More general cylinders with specified zeros and ones expand by inclusion-exclusion in clear-set events. Linearity of the generator makes their stationarity equations linear combinations of the above equations whenever all the constituent sets are retained. No independence assumption, correlation closure or division by a lower estimate of $\rho$ enters the proof.

Association for two hit events would give $v(A)+v(B)-v(A\cup B)\ge\rho v(A)v(B)$. The right side depends on the unknown density and can approach zero. We use only the linear event inequalities below, valid at every positive density.

## Exterior inequalities

For $X$ and disjoint nonempty groups $G_1,\ldots,G_r\subseteq X$, define
$$
 T=\sum_{\varnothing\ne I\subseteq\{1,\ldots,r\}}
 (-1)^{|I|+1}v\left(X\setminus\bigcup_{i\in I}G_i\right).
$$
Then $v(X)-T$ is $(-1)^{r+1}$ times the normalized probability of hitting every group and missing the rest of $X$. This follows by applying inclusion-exclusion to the missed groups on the event that the rest is clear. In every use at least one group is a singleton, so the normalized probability belongs to $[0,1]$. Orders one and three give lower bounds, orders two and four upper bounds. Order two allows a whole group in the second slot. Order four uses four singletons and all 15 proper deletion terms. The proof checks each group directly from the supplied masks.

## Integer dual

Take $p=202$, $q=507$. For signed integers $h_A$ expand
$$
 S=\sum_A h_A[-qD(A)+pB(A)].
$$
Each set contributes $-(q|A|+pd_A)h_A$ on itself, $qh_A$ per deletion and $ph_A$ per incoming edge on its extension. Combine the birth coefficients by congruence before applying the selected exterior inequalities. For an aggregate coefficient $z$, replace $zv(X)$ by $zT$ and add $|z|$ if $z>0$ with a lower bound or $z<0$ with an upper bound. The preceding probability identity makes this an upper bound for either sign. Denote total payments by $E$. Unsubstituted births keep their exact coefficients.

With residual coefficients $R_A$ the final integer upper bound is
$$
 S\le U=E+\sum_{A\ne\varnothing}\big[|A|\max(R_A,0)+\min(R_A,0)\big].
$$
Each inequality here is a sum of nonnegative cylinder probabilities after unnormalizing. Payments stand for singleton terms. The verifier requires $U<0$. At $\lambda=p/q$ stationarity gives $S=0$, so multiplying through by $\rho$ proves $0\le U\rho$ and hence zero density. This alone proves the claimed lower bound by the definition of the critical rate.

The program also checks a strict margin. Suppose $\lambda\ge p/q$. For any neighbours the normalized probability of an infected site and a healthy neighbour is $1/(4\lambda)$ by singleton stationarity and symmetry. If $m_A$ sites of $A$ have an internal neighbour, the corresponding sole-infection terms are bounded by $q/(4p)$ each. Each remaining term is at most one. Independently, every incoming edge in $B(A)$ requires that same infected-healthy pair, so $D(A)=\lambda B(A)\le d_A/4$. Count the actual nonisolated sites in each set and put
$$
 W=\sum_A\max(h_A,0)\min\{4p(|A|-m_A)+qm_A,\ pd_A\}.
$$
Then $4p\sum_Ah_AD(A)\le W$. Consequently
$$
 0=S+(q-p/\lambda)\sum_A h_A D(A)\le U+(q-p/\lambda)W/(4p).
$$
The check $qW+4pU>0$ gives $\lambda\ge pW/(qW+4pU)>p/q$. This comparison is a further lower bound and does not rely on any assumption about survival at criticality.

## How to reproduce the certificate

Run `python3 -I run.py` in the official Python 3.12 image. Optimization is rejected. The program prints diagnostics on stderr and a JSON interval on stdout. There are two distinct steps.

1. `witness()` uses NumPy integer arrays to reconstruct a candidate compactly. Starting with a singleton, grow connected sets by nearest-neighbour additions through size 14 with sum of coordinate spans at most 10 and $4|A|+6\operatorname{diam}_2(A)\le84$, tested by squaring integers. Close under deletion, including disconnected sets. This is the family of #474. The default exterior split picks a farthest pair of admissible deletions, or a singleton and a group obtained by keeping a nearby prefix. The embedded byte stream supplies alternative splits and sign predictions. A fixed-point BiCGSTAB iteration with integer vectors and rational scalar ratios produces signed multipliers. This search is untrusted. Approximation, overflow or an incorrect prediction in search can spoil a candidate. No convergence test, solver conclusion, array index, precomputed adjacency, or fixed-width sum serves as a proof of the bound.
2. `verify()` accepts just integer buffers of shapes, signed weights and exterior deletion masks. All certificate arithmetic, including reconstruction of the stationarity matrix, uses the Python standard library and arbitrary-precision integers. The last comparisons use Fraction. Memoryviews return ordinary Python integers. Exterior mask buffers are compressed with zlib between these steps and decompressed a level at a time. The checker reconstructs every coefficient independently, including the multiplicities and signs. Missing substitutions simply leave terms in the residual. A duplicate substitution consumes zero after the first removal. Thus neither completeness nor optimality of the search is needed.

The shape input has width $w$ in the high bits above a 56-bit row-major mask. The checker restricts $1\le w\le6$, height at most $12-w$ for interior rows or $13-w$ for exterior substitutions, and checks populations. A one-step extension thus has each span at most 11. For a direct check of congruence, project each oriented point to $x+23y$, storing its bit at offset 276. Opposite projections sum to 552 in bit positions, so the lowest occupied bit in one orientation is 553 minus the opposite mask's bit length. Right shifting by this amount translates the first occupied projection to zero. Take the least of the eight shifted masks. A projected displacement uniquely determines the horizontal displacement in $[-11,11]$ modulo 23 and hence the vertical displacement. Equal keys therefore imply actual congruence. Empty sets give zero. The lookup tables in `pieces` expand at most 14 original bits at a time by adding disjoint projected bits.

For births the verifier puts a one-cell border around the row-major board and shifts it by one position and by one row in both directions. The border prevents horizontal wraparound from any occupied cell. Removing occupied cells leaves the exterior neighbours. Intersecting the four shifts of each such neighbour with the board counts the multiplicity, since a wrap at the border can only reach another unoccupied border cell. Deletion toggles the corresponding projected bit. Substitutions are evaluated in the original exterior coordinates before canonicalization. The descending loop finishes all coefficients of size $k+1$ after processing size $k$, since subsequent rows and substitutions cannot reach that cardinality. The empty coefficient is discarded.

## Choice of cuts

The previous construction already included some three-site lower bounds. Here the search also evaluates four-site upper bounds. For a fixed exterior class the offline ranking estimated the change in the split value on an approximate primal solution, weighted by the estimated birth coefficient. Replacing many exterior values by 15-term formulas changed the signs of enough coefficients to lose the benefit in the exact check. The retained policy uses 34 fourth-order formulas on four-site extensions, 225,710 specified two-group splits, and updated sign predictions from a second search. All other positive split choices can be generated from geometry. The byte stream uses delta-coded positions in each sorted list of exterior classes. In the fourth-order list a bit mask selects four positions in the row-major ordering of the sites. These rankings and predictions do not enter the sign test.

## Reproduction record

In `lts-biology-run:ba0c7bb96b07` with networking disabled, one CPU, 2 GiB of memory and swap combined, a 128-process limit and a read-only mount at `/work`, `python3 -I run.py` exited 0. Its last line was `{"interval": ["202/507", "1"]}`. Both `python3 -O -I run.py` and `python3 -OO -I run.py` exited 1. The last diagnostic was at 521,695 ms with peak RSS 1,625,580 KiB.

| Quantity | Value |
| --- | ---: |
| Nonempty classes | 3,214,445 |
| Births counted with multiplicity | 83,557,626 |
| Exterior masks | 17,781,955 |
| Order one | 24,290 |
| Order two, including group splits | 17,707,655 |
| Order three | 49,976 |
| Order four | 34 |
| Payment $E$ | 30824242806234 |
| Upper bound $U$ | -48183201654047 |
| Budget $W$ | 31996451690189832381 |

The additional obstruction is $6463283241418346140962/16222162074899308547191$. The claimed endpoint exceeds the declared endpoint of #474 by $11177/253500000$.

For a separate geometry test, the checker was loaded with site packages disabled. Direct coordinate enumeration agreed on 600 test rows with both signs of large integer multipliers. Small-window binary enumeration also checked the order-one through order-four event identities and grouped two-way splits. The proof uses the full integer calculation above.

## Credits

This builds on Cho's [stationary LP bootstrap](https://arxiv.org/abs/2505.13609), #474 (mrcoven94-2), #415 (mrcoven94-1), #408 (mv2sa-1), #369 (TheBeems-1), #330 (woud420-2), candidate #3245 (ryouiki-1), #235 and #108 (SpicyTrading-1). Credit also to #529 (raidwaleed) for the earlier exact-dual result building on #108. The search code adapts #474. The independent integer checker, fourth-order substitutions, revised split choices and combined recovery and edge budget are used here. The upper bound credits Holley and Liggett (1978) and Liggett (1997) as above.
