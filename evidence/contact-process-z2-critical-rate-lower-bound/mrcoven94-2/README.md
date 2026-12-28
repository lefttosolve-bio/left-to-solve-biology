# A finite integer certificate for the square lattice contact process

With recovery rate 1 and rate $\lambda$ per infected neighbour, the enclosed interval is $[199189/500000,1]$. The lower endpoint is strictly below the rational obstruction computed by the program. The upper endpoint uses the published Holley and Liggett (1978) theorem $\lambda_c(\mathbb Z^d)\le 2/d$, stated with this convention in [Liggett, Stochastic models of interacting systems, Annals of Probability 25 (1997), p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10), with $d=2$. Only the lower endpoint requires computation.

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

Let $D$ be Euclidean diameter, $w$ the sum of the horizontal and vertical coordinate spans, and $k$ cardinality. Grow connected sets by successive adjacent additions from a singleton through size 14, requiring
$$
w\le 10,\qquad 4k+6D\le 84 .
$$
Compute the second test as $84-4k\ge0$ and $36D^2\le(84-4k)^2$. Both tests pass to subsets. Every connected set passing them can be grown along a spanning tree, and all single deletions are then taken recursively, including the empty set. In particular, deaths can disconnect the set and remain fully represented. Neither the shape test nor the choice of splits presupposes that widely separated infections are independent.

The diameter cutoff was chosen by comparing finite systems at fixed rates. It keeps more compact sets with a given number of sites and removes some long thin sets from the projection-based family of #415. We need no limiting assertion about these systems. For an invariant law on the infinite lattice, each retained cylinder balance must hold, irrespective of what happens on any larger set.

The result has 3,214,445 nonempty classes. All stationarity rows, their one-step extensions and the positivity comparisons fit after translation in $[-1,11]^2$. The finite LP can be read as probabilities on binary configurations of this window subject to normalization, nonnegativity, the indicated equalities between translated or reflected or rotated events, and the indicated stationarity equations. The inequalities above are sums of cylinder nonnegativities.

For every exterior birth $X$, the originating set supplies at least one admissible deletion. With two or more, the default uses the most distant eligible pair by squared distance. With just one, say $i$, take $a=X_i$, and take $b$ from prefixes of the list ordered by distance from $i$, longest possible prefix first (length $|X|-2$, since a second legal single deletion has already been ruled out). Every prefix includes $i$, so $a\cup b=X$. The code checks both $b$ and its intersection with $a$. The singleton prefix always works.

The embedded data choose replacements, including splits $a=X_i$, $b=X_J$ with a nonempty group $J$ disjoint from $\{i\}$. These were ranked offline using the estimated exterior coefficient times the reduction in the split value on an approximate primal vector. The data also predict some negative signs. For a predicted negative with three admissible deletions the program builds the seven subsets above. All choices are reconstructed on decoded coordinates, including the intersection $X_{J\cup\{i\}}$ and every term of each triple. The program assigns a fixed formula to each exterior set. Even if its coefficient has the wrong sign, the formula differs from the true value by at most one. For the upper split, the difference counts an event requiring infection at the single omitted site $i$. For the triple, it requires infection at each of three specified sites. For the monotonicity bound it requires infection at the one deleted site. Each event has probability at most $\rho$.

## Signed integer dual and transport

At reference rate $p/q=49/123$, let $h$ be the integer vector constructed in memory. There is no sign restriction on stationarity multipliers. Expand
$$ S=\sum_A h_A(-qD(A)+pB(A)). $$
Thus a row contributes $-(q|A|+pd_A)h_A$ on itself, $qh_A$ per deletion and $ph_A$ per birth. Sum coefficients for equivalent exterior sets before making any substitution. Let $T_X$ be the selected expression for an exterior value, upper or lower as established above. Pay $|z|$ when $z<0$ with an upper expression or $z>0$ with a lower expression. Pay zero otherwise. In all four cases $zv(X)\le zT_X+\text{payment}$. Let $E$ be the total of these payments and $R_A$ the coefficients after substitution. Then
$$
 S\le E+\sum_{A\ne\varnothing}R_Av(A)\le U=E+\sum_A\big[|A|\max(R_A,0)+\min(R_A,0)\big].
$$
Each payment can equivalently be added to the singleton coefficient. This is a rational dual consisting of linear combinations of stationarity equalities plus inequalities obtained by summing nonnegative cylinder probabilities.
Drop the empty coefficient before evaluating $U$.

Here is a rate comparison using the recovery side, so each site contributes at most once. Suppose $\lambda\ge p/q$. Singleton stationarity and rotation symmetry give $1=4\lambda(v(\{x,y\})-1)$ for neighbours. In $D(A)$ a summand counts a sole infection at $x$ in $A$ and is at most one. If $x$ has any internal neighbour $y$, it is at most the normalized probability that $x$ is infected and $y$ healthy, namely $1/(4\lambda)\le q/(4p)<1$. Let $e=(4|A|-d_A)/2$ be the internal undirected edge count. Delete all isolated sites, leaving $m$ sites in $r$ rows and $c$ columns. There are at most $m-r$ horizontal edges and $m-c$ vertical ones. Thus $e\le 2m-r-c\le 2m-2\sqrt{m}$ since $rc\ge m$. Take $m_A$ to be the least nonnegative integer satisfying $2m_A\ge e$ and $(2m_A-e)^2\ge4m_A$. This lower bound on $m$ is valid for disconnected sets too. Put
$$ W=\sum_A\max(h_A,0)\big[4p(|A|-m_A)+q m_A\big]. $$
Then $4p\sum_A h_AD(A)\le W$. Since $B=D/\lambda$,
$$
 0=S+(q-p/\lambda)\sum_A h_AD(A)
 \le U+(q-p/\lambda) W/(4p).
$$
The final checks give $U<0$, $qW+4pU>0$ and
$$ \lambda\ge \frac{pW}{qW+4pU}>199189/500000>p/q. $$
The last strict comparison is made by integer cross multiplication. If $\lambda_c$ were below this rational obstruction, a rate strictly between $\max(\lambda_c,p/q)$ and the obstruction would have positive density, a contradiction. This also proves zero density for every invariant law at the claimed endpoint by domination.

## Reproduction and arithmetic

Run with Python 3.12 and NumPy 2.2.6, assertions enabled. The code prints the exact interval last. Diagnostics go to standard error.

* Geometry uses translated, tight rectangles. The least code over all eight orientations stores the width above a row-major bit mask. For a fixed orientation the mask and width reconstruct all sites, so ties preserve the class. Taking the smaller width first permits skipping the swapped orientation when its width is larger. All widths and heights sum to at most 13 including an exterior step. The area is at most 42. Coordinates, distances and shape tests are safely within signed 16 bits. Distinct cells mean bit sums cannot carry. Each decode checks the population. Its width and mask come from the encoder or the disjoint width ranges described below. The index uses unsigned multiplication modulo $2^{64}$ only for bucket selection. Both probes compare the full key, and overflow buckets use sorted search. All required subset memberships are checked.
* The batched deletion routine uses the same canonicalization. In a decoded representative width is at most height. If a removed point is not the unique witness for any of the four bounding sides, every oriented bit position stays fixed. XOR of each reflected mask with the removed bit gives the exact deletion mask. Take the least of four reflections, also considering the exchanged axes for squares. If any side moves, re-encode all remaining coordinates from scratch. The self-tests compare this shortcut with explicit deletion and re-encoding.
* For sorting births the smaller width is at most 6. Widths 1 through 6 have mask lengths at most 12, 22, 30, 36, 40 and 42 bits respectively. Disjoint consecutive ranges of these capacities start at $2^{24}$ above the interior indices and end below $2^{43}$. Appending a checked 21-bit local source gives a lossless unsigned 64-bit record. Sorting preserves repeated arrows. Boundary offsets are obtained from changes in the high 43 bits. Separately grouped death records retain all single deletions. Global indices and per-level edge counts are checked below $2^{31}$ before using signed 32-bit indices and offsets. A row has at most 56 births. Hint positions are strictly increasing and range checked. The low four tag bits for a replacement give the omitted site and the remaining bits its disjoint group mask after expansion.
* The data encode split choices and predicted signs. The program constructs the entire signed integer vector in memory using fixed-point BiCGSTAB. This step is only a search. Vectors use a common scale of $2^{51}$, scalar ratios use Python fractions, and the solution is rescaled with bit shifts. The rank-one term at the adjacent pair fixes the near-singular scale by subtracting a multiple of the total nonsingleton weight from the singleton weight. Approximation errors in this step could cause failure to find a witness. The certification step accepts arbitrary signed integer weights, recomputes every coefficient from those integers and uses actual exterior signs. No residual norm or predicted sign is used as a proof.
* For $H=\sum |h_A|$ computed in Python integers the verifier requires $(2q+32p)14H<2^{63}$. Absolute contributions from diagonal and off-diagonal recovery terms total at most $2q\cdot14H$. Each of at most $4\cdot14$ birth arrows per row pays one diagonal and at most seven redistributed terms, totaling at most $32p\cdot14H$. Grouping cannot increase absolute mass. This also bounds every individual product, reduction and intermediate signed accumulator, with the mismatch payments accumulated separately in Python integers. Final sums and rational comparisons use Python integers and Fraction. Self-tests enumerate all binary states on five sites and test the event identities, plus checks of canonical symmetries, translations, edge multiplicity and lookup.

## Reproduction record

Run `python3 -I /work/run.py` with the three files mounted read-only at `/work`. The last line on standard output is the claim. The program reports its signed-vector digest, mismatch payment, integer bounds, rational obstruction and strict cross-product slack to standard error.

The read-only run in `lts-biology-run:ba0c7bb96b07` with networking disabled, one CPU, 2 GiB of memory and a limit of 256 processes exited 0. It printed `{"interval": ["199189/500000", "1"]}`. Elapsed time inside the program was 468.885 seconds, including 199.940 seconds to build the tables. Process CPU time was 299.630 seconds and peak process RSS was 1,221,584 KiB, within the 600-second / 2 GiB sandbox contract.

| Quantity | Integer |
| --- | ---: |
| Nonempty classes | 3,214,445 |
| Deletions with multiplicity | 30,417,875 |
| Births with multiplicity | 83,557,626 |
| Distinct exterior classes | 17,781,955 |
| Replaced upper splits | 110,000 |
| Triple formulas | 48,922 |
| Monotonicity formulas | 23,329 |
| Matrix applications in search | 80 |
| $H$ | 135729552007097 |
| Singleton coefficient before payments | -1711855054053 |
| $E$ | 93762778508 |
| $U$ | -1576698717427 |
| $W$ | 149242680184225996 |
| $500000pW-199189(qW+4pU)$ | 24693021996307252776 |

The exact obstruction from these integers is
$$
\frac{1828222832256768451}{4589135157427795454}
\approx 0.3983806903785952.
$$
The declared endpoint leaves a small margin below this fraction. The run improves on $19909/50000$ by $99/500000$ at the declared endpoint. It does not establish $2/5$.

The reconstructed vector in cardinality order, then ascending canonical code, including the empty coordinate, had SHA-256 `19e62e2a0f2bb01b3de066075a50375cf05aced45371d27e1aa8603a746c67ed` as little-endian signed 64-bit words. The hash identifies the vector and plays no role in the proof.

## Credits

The stationary LP follows Cho's approach. This uses the signed dual, comparison of rates and split machinery of mrcoven94-1 (#415), adapting code from mv2sa-1 (#408) and building on TheBeems-1 (#369), woud420-2 (#330), ryouiki-1 (candidate #3245), #235 and #108. The new search uses a joint Euclidean diameter and cardinality cutoff, reoptimized group and pair deletions, and integer fixed-point reconstruction of the witness.
