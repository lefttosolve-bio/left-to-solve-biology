# A finite integer certificate for the square lattice contact process

With recovery rate 1 and rate $\lambda$ per infected neighbour, the enclosed interval is $[19909/50000,1]$. The lower endpoint is strictly below the rational obstruction computed by the program. The upper endpoint uses the published Holley and Liggett (1978) theorem $\lambda_c(\mathbb Z^d)\le 2/d$, stated with this convention in [Liggett, Stochastic models of interacting systems, Annals of Probability 25 (1997), p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10), with $d=2$. Only the lower endpoint requires computation.

## Reduction to invariant laws

Use the usual graphical construction. Put independent rate-one recovery marks at sites and independent rate-$\lambda$ arrows on each directed nearest-neighbour edge. Infected sites at the final time are those reached from the initial infection along forward paths that follow arrows and do not cross recovery marks. Tracing backwards from finitely many sites over a bounded time requires almost surely finitely many marks. The expected number of time-ordered chains of $n$ arrows ending at a specified site over time $t$ is bounded by $(4\lambda t)^n/n!$, summable in $n$. This also gives continuity of finite-time local expectations under convergence on cylinders by truncating the backward search.

Using the same marks preserves inclusion. Starting fully infected at time $-t$, the sets reached at zero decrease with $t$ and converge to a law $\nu$. Time homogeneity, the semigroup property and the continuity just proved give invariance. The construction is translation and square-symmetry invariant. Coupling any stationary initial law under the full configuration at $-t$ gives domination by $\nu$ on all increasing cylinder events. Thus any nontrivial invariant law would imply $\rho=\nu(\eta_0=1)>0$ by countability and translation invariance. Adding independent arrows couples increasing rates. In particular, as in the problem, every rate strictly above the critical rate has positive upper density.

Assume positive upper density and write $v(A)=\nu(\eta\cap A\ne\varnothing)/\rho$ for a finite set $A$, identifying a configuration with its infected sites. Then $v(\varnothing)=0$, $v(\{x\})=1$, and $1\le v(A)\le |A|$ for nonempty $A$, by inclusion and the union bound. These depend only on the translation and dihedral class. One can multiply the entire argument by $\rho$ to work with unnormalized finite cylinder probabilities.

## Equations and signs

Apply stationarity to the event that $A$ is empty of infections. A recovery enters this event precisely when its site is the sole infection in $A$. An arrow from $y$ to $x\in A$ leaves it when $A$ is clear and $y$ is infected. Only finitely many clocks affect the event, so the inflow and outflow per unit time agree. Dividing by $\rho$ gives
$$
 D(A)=\sum_{x\in A}(v(A)-v(A\setminus\{x\}))=\lambda B(A),\qquad
 B(A)=\sum_{x\in A,\ y\sim x,\ y\notin A}(v(A\cup\{y\})-v(A)).
$$
The sum counts edges with multiplicity. Denote their number by $d_A$.

For any sets $a,b$ with $X=a\cup b$ and $c=a\cap b$, monotonicity and submodularity give
$$ v(a)\le v(X)\le v(a)+v(b)-v(c). $$
Indeed, the right side minus $v(X)$ counts, in units of $\rho$, configurations missing $c$ and meeting both $a\setminus b$ and $b\setminus a$. This covers a deletion of a whole group of sites.

For distinct $i,j,l\in X$ set $X_I=X\setminus I$, abbreviating index lists as sets. We also use
$$
 v(X)\ge v(X_i)+v(X_j)+v(X_l)+v(X_{ijl})-v(X_{ij})-v(X_{il})-v(X_{jl}).
$$
On a configuration hitting $X_{ijl}$ the alternating difference vanishes. Otherwise it equals the product of the three infection indicators by inclusion-exclusion. Thus the difference is the normalized probability of those three infections and no others in $X$. In particular this gives a lower bound for use with a negative coefficient.

## Finite window and exterior choices

Grow connected sets from a singleton by adding one edge neighbour at a time, through size 16. For a coordinate function $u$, let $s(u)=\max_A u-\min_A u$. Define
$$
 w=s(x)+s(y),\quad d=s(x+y)+s(x-y).
$$
Keep sets with $w\le10$ and $3|A|+3w+2d\le90$. These tests are hereditary. Every connected set passing them can be grown along a spanning tree. Close the resulting levels downwards by all single deletions, including the empty set. The two projection sums charge horizontal, vertical and diagonal spread together. This changes which stationarity equations are retained compared with separate size-dependent caps.

The result has 4,059,699 nonempty classes. All stationarity rows, their one-step extensions and the positivity comparisons fit after translation in $[-1,11]^2$. The finite LP can be read as probabilities on binary configurations of this window subject to normalization, nonnegativity, the indicated equalities between translated or reflected or rotated events, and the indicated stationarity equations. The inequalities above are sums of cylinder nonnegativities.

For every exterior birth $X$, the originating set supplies at least one admissible deletion. With two or more, the default uses the most distant eligible pair by squared distance. With just one, say $i$, take $a=X_i$, and take $b$ from prefixes of the list ordered by distance from $i$, longest proper prefix first. Every prefix includes $i$, so $a\cup b=X$. The code checks both $b$ and its intersection with $a$. The singleton prefix always works.

The embedded data choose replacements, including splits $a=X_i$, $b=X_J$ with a nonempty group $J$ disjoint from $\{i\}$. These were ranked offline using the estimated exterior coefficient times the reduction in the split value on an approximate primal vector. The data also predict some negative signs. For a predicted negative with three admissible deletions the program builds the seven subsets above. All choices are reconstructed on decoded coordinates, including the intersection $X_{J\cup\{i\}}$ and every term of each triple. The verifier checks the actual integer sign and uses the upper split for positive coefficients, a triple lower bound for an available negative, and monotonicity for other negatives. Predictions have no authority over signs.

## Signed integer dual and transport

At reference rate $p/q=350/879$, let $h$ be the integer vector constructed in memory. There is no sign restriction on stationarity multipliers. Expand
$$ S=\sum_A h_A(-qD(A)+pB(A)). $$
Thus a row contributes $-(q|A|+pd_A)h_A$ on itself, $qh_A$ per deletion and $ph_A$ per birth. Sum coefficients for equivalent exterior sets before making any substitution. Apply the sign rules just proved to each resulting coefficient $z$, using $z$ times the chosen bound. In particular, when $z<0$, multiplying a lower bound reverses the inequality. The resulting integer coefficients $R_A$ on the family satisfy
$$ S\le\sum_{A\ne\varnothing}R_Av(A)\le U=\sum_A\big[|A|\max(R_A,0)+\min(R_A,0)\big]. $$
Drop the empty coefficient before evaluating $U$.

Here is a rate comparison using the recovery side, so each site contributes at most once. Suppose $\lambda\ge p/q$. Singleton stationarity and rotation symmetry give $1=4\lambda(v(\{x,y\})-1)$ for neighbours. In $D(A)$ a summand counts a sole infection at $x$ in $A$ and is at most one. If $x$ has any internal neighbour $y$, it is at most the normalized probability that $x$ is infected and $y$ healthy, namely $1/(4\lambda)\le q/(4p)<1$. There are $4|A|-d_A$ internal directed edges, at most four per source, so at least $m_A=\lceil(4|A|-d_A)/4\rceil$ such sites. Put
$$ W=\sum_A\max(h_A,0)\big[4p(|A|-m_A)+q m_A\big]. $$
Then $4p\sum_A h_AD(A)\le W$. Since $B=D/\lambda$,
$$
 0=S+(q-p/\lambda)\sum_A h_AD(A)
 \le U+(q-p/\lambda) W/(4p).
$$
The final checks give $U<0$, $qW+4pU>0$ and
$$ \lambda\ge \frac{pW}{qW+4pU}>19909/50000\ge p/q. $$
The last strict comparison is made by integer cross multiplication. If $\lambda_c$ were below this rational obstruction, a rate strictly between $\max(\lambda_c,p/q)$ and the obstruction would have positive density, a contradiction. This also proves zero density for every invariant law at the claimed endpoint by domination.

## Reproduction and arithmetic

Run with Python 3.12 and NumPy 2.2.6, assertions enabled. The code prints the exact interval last. Diagnostics go to standard error.

* Geometry uses translated, tight rectangles. The least code over all eight orientations stores the width above a row-major bit mask. For a fixed orientation the mask and width reconstruct all sites, so ties preserve the class. Taking the smaller width first permits skipping the swapped orientation when its width is larger. All widths and heights sum to at most 13 including an exterior step. The area is at most 42. Coordinates, distances and shape tests are safely within signed 16 bits. Distinct cells mean bit sums cannot carry. Each decode checks the population and canonical round trip. The index uses unsigned multiplication modulo $2^{64}$ only for bucket selection. Both probes compare the full key, and overflow buckets use sorted search. All required subset memberships are checked.
* The batched deletion routine uses the same canonicalization. In a decoded representative width is at most height. If a removed point is not the unique witness for any of the four bounding sides, every oriented bit position stays fixed. XOR of each reflected mask with the removed bit gives the exact deletion mask. Take the least of four reflections, also considering the exchanged axes for squares. If any side moves, re-encode all remaining coordinates from scratch. The self-tests compare this shortcut with explicit deletion and re-encoding.
* For sorting births the smaller width is at most 6. Widths 1 through 6 have mask lengths at most 12, 22, 30, 36, 40 and 42 bits respectively. Disjoint consecutive ranges of these capacities start at $2^{24}$ above the interior indices and end below $2^{43}$. Appending a checked 21-bit local source gives a lossless unsigned 64-bit record. Sorting preserves repeated arrows. Boundary offsets are obtained from changes in the high 43 bits. Separately grouped death records retain all single deletions. Global indices and per-level edge counts are checked below $2^{31}$ before using signed 32-bit indices and offsets. A row has at most 64 births. Hint positions are strictly increasing and range checked. The low four tag bits for a replacement give the omitted site and the remaining bits its disjoint group mask after expansion.
* A floating-point BiCGSTAB solve supplies hints only. In the search, fix the singleton weight to 1 and project away the empty and singleton coordinates. The only remaining source is $4(p/q)$ at the adjacent pair. Subtract $0.15\sum_{|A|\ge2}h_A$ at that coordinate to stabilize the scale near criticality. This rank-one modification can be absorbed by changing the singleton weight to $1-0.15\sum_{|A|\ge2}h_A/(4p/q)$. A frozen prediction of exterior signs permits one linear solve. Approximation error, a wrong prediction or platform-dependent rounding can only affect whether a certificate is found. The checker starts afresh from the rounded signed integers, regenerates coefficients and uses actual signs. The hash identifies one run's vector, with no hash matching needed.
* For $H=\sum |h_A|$ computed in Python integers the verifier requires $(2q+32p)16H<2^{63}$. Absolute contributions from diagonal and off-diagonal recovery terms total at most $2q\cdot16H$. Each of at most $4\cdot16$ birth arrows per row pays one diagonal and at most seven redistributed terms, totaling at most $32p\cdot16H$. Grouping cannot increase absolute mass. This also bounds every individual product, reduction and intermediate signed accumulator, including subtraction of the negative part to clear a triple coefficient. Final sums and rational comparisons use Python integers and Fraction. Self-tests enumerate all binary states on five sites and test the event identities, plus checks of canonical symmetries, translations, edge multiplicity and lookup.

## Observed sandbox run

The repository command `tools/oma.sh check contact-process-z2-critical-rate-lower-bound` returned exit 0 and certified the interval in **347 s** in Docker with one CPU and a 2 GiB limit. Peak Linux process RSS reported by `getrusage` was **1,430,292 KiB** (1.364 GiB). The separate `biology_claim.py` comparison against the problem JSON and the captured last line returned exit 0 and established the target. Runtime depends on the host.

| Quantity | Observed value |
| --- | ---: |
| Nonempty classes | 4,059,699 |
| Deletions with multiplicity | 39,619,549 |
| Births with multiplicity | 106,494,534 |
| Distinct exterior classes | 21,209,445 |
| Replacement splits | 227,998 |
| Replacements deleting a group of two or more | 22,369 |
| Positive coefficients using submodularity | 21,198,375 |
| Negative coefficients using triples | 6,400 |
| Negative coefficients using monotonicity | 4,669 |
| Search matrix products | 84 |
| $H$ | 22243430788343 |
| $U$ | -658711477498 |
| $W$ | 196214464006228843 |
| Transport obstruction | 9810723200311442150/24638798809343807971 |
| Positive cross-product slack using the unreduced obstruction | 16201642423642237527 |

The obstruction is approximately 0.398181878761. The claimed rational leaves some margin for variation in the search. This run's full integer vector in cardinality and increasing code order, starting at the empty set, had SHA-256 `f993fb74328dde6a66abb30cd8064bfc800c6d12c3d4bd48f47d6fa5a9ea537c` as signed little-endian 64-bit words.

## Lineage

The geometric encoding, deletion closure, sparse grouping and Krylov search adapt code from mv2sa-1 (#408). This builds on TheBeems-1 (#369), ryouiki-1 (candidate #3245), woud420-2 (#330), #235 and #108, following Cho's finite stationary LP approach. The changes here combine a joint projection constraint, optimized group deletions, signed triple bounds, recovery-side transport, packed edge sorting and a rank-one normalization with predicted signs.
