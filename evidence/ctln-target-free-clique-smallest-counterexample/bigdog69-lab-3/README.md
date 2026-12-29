# Strict exponential growth of stable CTLN supports

**Contract.** The interval $[1,1]$ means yes to part (b), existence at the standard weights. The standard example here is M22 from [woud420-30](https://github.com/woud420/left-to-solve-biology/tree/e61ae83d35a25f09bb9a921ae0a125dd096e09e5/evidence/ctln-target-free-clique-smallest-counterexample/woud420-30) and [PR #343](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343). Smaller examples are known, including [#54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The minimum over all legal weights is covered by [#5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/5).

**Extension.** Fix positive drive and any legal weights. Let $S(n)$ be the maximum number of distinct strictly stable fixed-point supports in a single CTLN on $n$ vertices with those parameters. We obtain

$$
\liminf_{n\to\infty} S(n)^{1/n}>3^{1/3}.
$$

The right side is the growth rate of the maximum number $M(n)$ of target-free cliques in an $n$-vertex digraph. For $p=\lceil n/3\rceil$ and $n\ge 2$, $M(n)=2^{3p-n}3^{n-2p}$ by [Curto, Geneson and Morrison, Theorem 1.10](https://arxiv.org/pdf/1909.02947). The previous construction in [#268](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/268) gave a fixed-factor improvement near standard weights. Here the ratio grows exponentially for each fixed legal pair. The guaranteed gain can be very small. The optimal growth rate remains open in this work.

| Weight range within the legal region | Result for an explicit graph, for each integer $k\ge1$ | Verification |
|---|---|---|
| $\delta/\varepsilon\le 23/10$, including the standard weights | At least $(3^{22}+3^6)^k$ stable supports on $66k$ neurons | Lean proof of the lower bound and strict asymptotic gain |
| $\delta/\varepsilon=2$ | Exactly $(3^{22}+3^6)^k$ for the same graph | Exhaustive local enumeration and a proof for all joins |
| $\delta/\varepsilon\le 101/100$ | Exactly $(3^9+3^4)^k$ on $27k$ neurons | Different nonuniform graph, polynomial certificates and proof |
| Every legal pair | At least $(3^b+2^m3^c)^k$ on $3bk$ neurons with explicit $m,b,c$ below | Analytic argument with finite tests |

All counts above use strict inactive inequalities and strict linear stability on the active coordinates, as in the question. The exact counts concern the specified constructions. The maximum over all networks is bounded below by these counts. At standard weights all principal and uniform-input Cramer determinants are nonzero modulo 3 after scaling. For general weights the result concerns the displayed equilibria. Global nondegeneracy elsewhere is unnecessary and can fail. For instance at $\varepsilon=1/5,\delta=9/20$, the scaled M22 principal determinant on positions 0, 1, 2 equals $1+4(3-13/4)=0$.

## Standard witness and proof of the lower bound

Use the zero-diagonal matrix $N$ of missing arcs, with bit $j$ in row $i$ marking the absence of $j\to i$. M22 has the following rows, indexed from zero.

~~~text
528568, 74520, 593993, 397616, 2187904, 1081670, 593416, 547872, 1149956, 533668, 563224,
3227653, 41794, 459812, 921633, 393798, 1200672, 789538, 2097861, 1155330, 135708, 544929
~~~

Each row has six bits. For $J$ all ones, $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$, the scaled negative active Jacobian is $A=(I-W)/\varepsilon=I+tN+sJ$ on the selected positions. At the standard weights $t=s=3$, drive one and full support, Cramer's rule gives $x_i=4/85$ for every neuron. There are no inactive neurons. The graph has missing arcs. The program checks all 22 leading Hurwitz determinants of $\det(zI+A)$ and the exact equilibrium directly.

M22 also has the target-free clique $C=\{4,5,11,12,18,19\}$. The numbers of missing inputs from it are $(4,1,2,4,0,0,2)$ repeated three times, then 3. On the full set $F$ we have

$$
\det(zI+N)=(z+6)f(z)^3,\qquad
f(z)=z^7-2z^6+8z^5-10z^4+14z^3-9z^2+5z-1.
$$

The checker verifies the identity by exact determinants at 23 distinct points. It checks the corresponding shifted seventh-degree factors for $I+3N$ and $10I+33N$ by interpolation and positive Hurwitz minors. Thus every eigenvalue of $I+tN$ has positive real part for $0<t\le33/10$, by affine rescaling toward the identity. On $C$ this matrix is simply the identity.

Join $k$ copies by putting both arcs between every pair in different copies. Extra singleton blocks may be included. Select either $F$ or $C$ independently in each copy and select every singleton. Write $m_i$ for the selected size of block $i$, $d_i$ for its missing-input row count on the selection, and $B_i=I+tN_i$. Choose the common activity in block $i$ to be

$$
 x_i=\frac{q}{1+td_i},\qquad
 q=\frac{\theta/\varepsilon}{1+s\sum_i m_i/(1+td_i)}>0 .
$$

This solves the active equations. Every omitted vertex misses a selected input of size $q$ in a clique block, so the inactive drive divided by $\varepsilon$ is at most $q-tq<0$. To check stability, for $\Re z\ge0$ the matrices $zI+B_i$ are invertible and send the constant vector to $(z+1+td_i)\mathbf1$. The determinant lemma gives

$$
\det(zI+\operatorname{diag}(B_i)+sJ)=
\prod_i\det(zI+B_i)\left(1+s\sum_i\frac{m_i}{z+1+td_i}\right).
$$

The parenthesis has positive real part. This proves strict stability in every combination, including mixtures of different block types.

Replace each base position by a group of three with no internal arcs. Copy every base arc to all corresponding pairs. Each active position permits one independently chosen representative. The unused clones have input $-\delta x_i<0$. Active matrices are unchanged. There are $3^{22}$ choices from $F$ and $3^6$ from $C$ per block. For arbitrary $n\ge66$ use $\lfloor n/66\rfloor$ such blocks and pad with isolated vertices. A positive active coordinate $x_i$ satisfies $\theta \le (1+\delta)\sum_j x_j-\delta x_i$, so every isolated vertex is strictly inactive. Taking $n$th roots gives

$$
\liminf S(n)^{1/n}\ge(3^{22}+3^6)^{1/66}>3^{1/3}.
$$

This is also proved in [the standalone Lean source](https://github.com/bigdog69-lab/left-to-solve-biology/blob/9dd613993782c5b1e714251c2ac7abd9d097c293/ctln-growth/CTLNGrowth.lean). The final theorems are `CTLN.capacity` and `CTLN.growth`. The code uses coordinate equations for this specific graph and the unscaled active eigenmode condition. Lean Web with Mathlib 4.33.0 accepted the combined file with only the three standard axioms. The [review packet](https://github.com/bigdog69-lab/left-to-solve-biology/tree/9dd613993782c5b1e714251c2ac7abd9d097c293/ctln-growth) includes a separate proposed statement and matching proof for maintainers. Independent replay in the project's pinned environment is pending.

For a stronger finite count use $p=\lceil n/3\rceil$ positions, with $k=\lfloor p/22\rfloor$ blocks and $p-22k$ joined singleton positions. Put $3p-n$ pairs outside $C$ in the first block, triples elsewhere. With $a=3^{-16}$, the constructed count is at least $M(n)(1+a)^k$ for $n\ge64$. Keeping only choices with some full block gives at least $M(n)((1+a)^k-a^k)$ by expanding the product and omitting only the all-clique term. Thus **for every $n\ge130$ the nonclique supports alone exceed $M(n)$** in this weight range.

## Reproduction and scope

Run `python3 -I run.py` with assertions enabled. All finite computations use unbounded integers and rational arithmetic without rounding. The program checks the standard witness, its polynomial, all 31 feasible M22 masks after exact pruning, the nine-vertex family and the finite universal examples for $8\le m\le12$. The finite examples exercise the general construction. The proof for unbounded sizes and ratios is given below. The JSON interval answers only the catalogue's separate yes/no question.

The work builds on [Geneson](https://arxiv.org/abs/2607.21396), [Liu](https://arxiv.org/abs/2612.00072), the M22 source and the contributions cited above and below. No priority claim is made.

## Exact counts at the standard ratio

For the 22-vertex graph M22 of [woud420, PR #343](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343), take the full set $F$ and the clique $C=\{4,5,11,12,18,19\}$ in zero-based order. At every legal pair with $\delta=2\varepsilon$, including the standard pair, the fully joined construction using $k$ copies of M22 and any number of singleton positions has **exactly** the independent choices $F$ or $C$ in each copy for a strictly stable support. The singleton positions are always selected. This implies an exact count after replacing each position by an independent group of neurons.

### Local support test

Put $t=1+\delta/\varepsilon=3$, $s=1/\varepsilon-1$ and let $N$ be the missing-arc matrix with zero diagonal. Work first before replacing positions by groups. For active support $L$ the fixed-point equations are

$$
(I+3N_{LL})x_L=q\mathbf 1,\qquad
q=\theta/\varepsilon-s\sum_{j\in L} x_j .
$$

The positive drive rules out an empty support. The left side has positive coordinates, so $q>0$. Missing arcs occur only within each copy. No component can be empty since each of its inactive inputs would then be $\varepsilon q>0$. A local selection $S$ in any component must satisfy

$$
B_S=I+3N_{SS},\qquad y_S=B_S^{-1}\mathbf 1>0,\qquad
3N_{iS}y_S>1 \quad(i\text{ inactive in this component}).
$$

All such matrices are the identity modulo 3 and invertible. Conversely, collect any feasible local choices into $y$ and put $q=(\theta/\varepsilon)/(1+s\sum_j y_j)$. Then $x=qy$ on the support, with all inactive inputs strictly negative.

Here are the details behind the exact enumeration in `verify22all()`.

* Nonempty masks encode every possible $S$. For each active $j$ and distinct $i$, if $i$ is inactive then some active source missed by $i$ must reach $j$ or be $j$ itself. Otherwise $3N_{iS}y_S\le 3N_{jS}y_S=1-y_j<1$. If $i$ is active and $j$ misses $i$, the same requirement holds. Indeed, if all sources missed by $i$ are also missed by $j$, the latter row includes the additional term $3y_i$, giving $3N_{jS}y_S\ge 1+2y_i$. The bitset filter in `candidates` checks this requirement, equivalently that $S$ meet the difference of the two missing-input sets, whenever applicable.
* There are 379,695 remaining masks. The program checks that rotating the first 21 labels by seven positions and fixing vertex 21 is a graph automorphism. The 126,619 representatives are the least masks in their orbits under this rotation.
* Fraction-free Gaussian elimination on $[B_S\mid\mathbf 1]$ solves each representative. Bareiss elimination divides by the preceding leading principal determinant. The divisions are exact by the determinant identity for bordered minors and every pivot determinant is 1 modulo 3. Back substitution solves for $\det(B_S)y_S$, an integer vector by Cramer's rule. Exact sign tests and expansion of the surviving orbits give 31 feasible masks.

### Why the global coupling cannot stabilize any additional local choice

For each feasible $S$, define

$$
P(z)=\det(zI+B_S),\qquad
Q(z)=\det(zI+B_S+J)-P(z),\qquad J=\mathbf 1\mathbf 1^T .
$$

The program checks for all 31 masks that

$$
R(w^2)=\operatorname{Re}\big(P(-iw)Q(iw)\big)>0
\qquad(w\in\mathbb R).
$$

It computes both characteristic polynomials by Newton identities, multiplies the real coefficients with the signs from powers of $i$, and takes the even terms. For $d=|S|-1$, the Bernstein coefficients of $(1-u)^d R(u/(1-u))$ are $[x^j]R(x)/\binom dj$. A positive common scaling clears denominators. Midpoint de Casteljau subdivision yields strictly positive coefficients on 207 closed subintervals in total. This covers $u\in[0,1]$ and thus all finite $w$. In particular $P(iw)\ne0$. The determinant lemma now gives

$$
h_S(iw)=\mathbf 1^T(iwI+B_S)^{-1}\mathbf 1
=Q(iw)/P(iw),\qquad
\operatorname{Re}h_S(iw)=R(w^2)/|P(iw)|^2>0.
$$

A singleton has $h(iw)=1/(1+iw)$ and the same real-part sign. For the block diagonal matrix $D$ of the selected $B_S$, apply the determinant lemma again,

$$
\det(iwI+D+aJ)=
\left(\prod_S P_S(iw)\right)
\left(1+a\sum_S h_S(iw)\right)\ne0
\quad(0\le a\le s),
$$

where each component contributes once, including repetitions. The second factor has real part at least 1. As $a$ moves from 0 to $s$, continuity of polynomial roots preserves the number of eigenvalues in each open half-plane. The active Jacobian $-\varepsilon(D+sJ)$ is therefore strictly stable exactly when every selected $B_S$ has all eigenvalues in the open right half-plane. Routh–Hurwitz on $P$ tests this by positivity of every leading Hurwitz determinant. The only passing M22 masks are 792624 and 4194303, the clique and the full set.

### Exact multiplication

Two active neurons in the same group give a difference eigenvector with Jacobian eigenvalue $\delta>0$. Each selected group must therefore have exactly one active representative. All such choices work since an unused member has input $-\delta x_j<0$ when the representative has activity $x_j$, and unrepresented groups retain the base inactive inequalities. The activity values and the active Jacobian are unchanged.

For all triples and $k\ge1$, the exact total is $(3^{22}+3^6)^k$ on $66k$ neurons. Exactly $3^{6k}$ of these supports are cliques because any full selection includes missing arcs. More generally, use $m=\lceil n/3\rceil=22k+r$ with $k\ge1$ and $0\le r<22$. Put $b=3m-n$ pairs outside $C$ in the first copy, use triples elsewhere, and include the $r$ remaining singleton positions before group replacement. The exact total and the number of clique supports in this particular graph are

$$
3^r(2^b3^{22-b}+3^6)(3^{22}+3^6)^{k-1},
\qquad 3^{r+6k},
$$

respectively. At the standard pair, the scaled matrix on every principal set is also the identity modulo 3, and replacing any one column by ones gives determinant 1 modulo 3. This gives global nondegeneracy there. The argument along the rest of the ratio line uses the local strict stability definition.

## Exact counts from a nonuniform nine-vertex block

Fix any legal CTLN weights with $1<\delta/\varepsilon\le 101/100$ and any drive $\theta>0$. In particular $\varepsilon=1/199$, $\delta=101/19900$ work. There is a single graph on $27k$ vertices for every $k\ge1$ whose number of strictly stable fixed-point supports is exactly

$$
(3^9+3^4)^k=19764^k.
$$

The target-free cliques account for precisely $3^{4k}$ of these supports. The ratio of the total to the Moon–Moser maximum of $3^{9k}$ target-free cliques at this order is $(1+3^{-5})^k$. This gives a lower bound on the maximum number of stable supports. The parameter range here is separate from the standard pair.

Use $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $J=\mathbf1\mathbf1^\top$. An off-diagonal one in $N_{ij}$ denotes a missing arc $j\to i$. Then $(I-W)/\varepsilon=I+tN+sJ$. For the nine-vertex graph let bit $j$ of row $i$ indicate $N_{ij}=1$ with indices starting at zero. Its row masks are

$$
(16,40,33,33,14,65,15,16,32).
$$

A search for small matrices with positive stable $I+tN$ found the first seven rows. The last two rows were chosen to control a scalar rational function under joins. Only the displayed masks enter the proof.

### All feasible supports

Join $k$ copies by putting both arcs between vertices in different copies. Any number of additional singleton blocks may be joined in the same way. Missing arcs occur only within blocks. For a fixed point $x$, put $q=\theta/\varepsilon-s\sum_j x_j$. Some vertex must be active, so $q=x_i+t(Nx)_i>0$ at any such vertex. Hence $y=x/q$ obeys the independent block equations

$$
 y_i=\max(0,1-t(Ny)_i).
$$

At omitted vertices strict inactivity requires $t(Ny)_i>1$. Conversely any choice satisfying these conditions reconstructs the fixed point by $q=(\theta/\varepsilon)/(1+s\sum_i y_i)$. Every singleton block is active with $y_i=1$.

Columns 7 and 8 are zero in $N$. Thus we can solve on vertices 0 through 6 first. The core is nonempty in each block. Vertices 2 and 3 have identical rows, so there are $2^6-1=63$ possible nonempty core supports. The following finite sign test establishes the complete list uniformly for $2<t\le201/100$.

Write $a=100+100u$, $b=200+201u$ and $t=b/a$, including $u=\infty$ for the right endpoint. On each candidate core support $S$ of size $d$, form $D=\det(aI+bN_{SS})$ and the determinants $P_j$ obtained by replacing column $j$ by ones. The checker verifies that all $d+1$ coefficients of $D$ have the same strict sign $e$. The active values are $aP_j/D$. The required positive signs are those of

$$
 e P_j \quad(j\in S),\qquad
 e\left(b\sum_{j\in S}N_{ij}P_j-D\right)\quad(i\notin S\text{ in the core}).
$$

The checker rejects 45 supports by a nonpositive active test and 15 more by a nonpositive inactive test. A rejection uses coefficients all nonpositive. Every remaining test has all coefficients strictly positive through degree $d-1$ for $P_j$ and $d$ for the margins. These signs include the endpoint by taking leading coefficients at those degrees. Exact interpolation from $0,\ldots,d$ suffices by determinant multilinearity.

The three surviving masks are $3,51,127$. Vertices 0 and 1 are always active. Since row 7 equals row 0 and row 8 is a subset of row 1, both final vertices are active. The full list of block choices is therefore

$$
 C=\{0,1,7,8\},\qquad U=\{0,1,4,5,7,8\},\qquad F=\{0,1,\ldots,8\}.
$$

### Why stability separates under joins

The block $C$ is a clique with $N_{CC}=0$. On $U$ the missing rows read vertices $4,5,1,0,4,5$ respectively. Each row sums to one and the first four rows form a directed four-cycle. Thus $N_{UU}$ has eigenvalue $-1$, which survives on the quotient by the constant vectors. Project the entire active vector onto this block modulo its constants. This surjective map intertwines $I+tN+sJ$ on the active set with the quotient action of $I+tN_{UU}$ since $J$ contributes only constants. The eigenvalue $1-t<0$ makes any support containing a $U$ choice unstable.

For $F$, define $B_t=I+tN$ and $H_t(z)=\mathbf1^\top(zI+B_t)^{-1}\mathbf1$. We claim $B_t$ has eigenvalues of positive real part and $\Re H_t(z)>0$ throughout $\Re z\ge0$. To certify both facts put $B=100I+201N$ and

$$
 P(z)=\det(zI+B),\qquad Q(z)=\det(zI+B+J)-P(z).
$$

The nine leading Hurwitz determinants of the monic polynomial $P$ are positive. The determinant lemma gives $H(z)=\mathbf1^\top(zI+B)^{-1}\mathbf1=Q(z)/P(z)$ with no pole in the closed right half-plane. To verify $\Re H(iw)>0$, the checker forms $R(w^2)=\Re(Q(iw)P(-iw))$. This has degree at most eight in $w^2$. Use consecutive endpoints in

$$
0,\ 32768,\ 65536,\ 73728,\ 77824,\ 81920.
$$

For each interval $[a,b]$ all coefficients of $(1+u)^8 R((a+bu)/(1+u))$ are strictly positive. The same holds for $R(81920+u)$. Thus $R(x)>0$ for every $x\ge0$. All polynomial coefficients come from exact forward differences at consecutive integers through the degree bound. The determinant checks use rational elimination.

Since $H$ tends uniformly to zero at infinity, the harmonic minimum principle on increasingly large half-disks gives $\Re H\ge0$ in the right half-plane. Strict positivity follows by the strong minimum principle and the boundary values. Now $B_t=\alpha B+\beta I$ with $\alpha=t/201>0$ and $\beta=1-100t/201\ge0$. Hence $H_t(z)=H((z+\beta)/\alpha)/\alpha$, proving the claim.

For any mixture of $F$, $C$ and singleton choices let $D_0$ be the direct sum of the selected $I+tN$ blocks. For $\Re z\ge0$, the determinant of $zI+D_0+sJ$ is

$$
 \det(zI+D_0)\left(1+s\sum_L H_L(z)\right).
$$

Here a full block contributes $H_t$, a clique contributes $4/(z+1)$, and a singleton contributes $1/(z+1)$. All summands have positive real part. Thus this determinant never vanishes there. The active Jacobian $-\varepsilon(D_0+sJ)$ is strictly stable. This proves that precisely the independent $F$ and $C$ choices survive.

### Counting after replacing vertices

Replace each vertex by three vertices with no arcs among them. Copy each directed base arc to all pairs of representatives. Two active representatives of one group give a difference eigenvector of the active Jacobian with eigenvalue $\delta>0$. A stable support therefore takes at most one representative per group. The active equations, Jacobian and inputs of unrepresented groups are inherited from the selected base support. In a represented group, each unused vertex has input $-\delta x_i<0$ where $x_i$ is the selected activity. Thus there are exactly $3^9$ full choices and $3^4$ clique choices per block. Every selection containing $F$ is a nonclique and every all-$C$ selection is a target-free clique. Conversely a target-free clique always gives a stable support since its scaled active matrix is $I+sJ$ and every outside vertex misses at least one clique input.

For arbitrary $n\ge25$ set $m=\lceil n/3\rceil$, $b=3m-n$ and $m=9k+r$ with $0\le r<9$. Join $k$ blocks with $r$ singleton positions, and use pairs instead of triples at $b$ positions outside $C$ in the first block. The exact count becomes

$$
3^r(2^b3^{9-b}+3^4)(3^9+3^4)^{k-1}.
$$

It is at least $2^b3^{m-b}(1+3^{-5})^k$. In particular the growth rate lower bound is $19764^{1/27}$ throughout this weight range. Strict inequalities here refer to the chosen equilibria, as in the problem statement.


At the displayed pair $\varepsilon=1/199$ and $\delta=101/19900$, even global nondegeneracy holds. Here $s=198$ and $t=201/100$ are zero modulo 3, with denominators invertible modulo 3. Every principal submatrix of $I+tN+sJ$ reduces to the identity, so its determinant and each determinant with one column replaced by ones are 1 modulo 3. Positive rescaling by the drive and $\varepsilon$ preserves nonvanishing.

## Appendix. A strict growth advantage at every legal pair of weights

Fix any legal pair and write $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$. Choose any integer $m\ge 8$ with $5t\le 2m$. Define

$$
b=8m^2,\qquad c=2m\lceil m/2\rceil,\qquad L=2^m.
$$

There is a loopless graph on $b$ vertices with a strictly stable full-support nonclique equilibrium and at least $L$ different target-free cliques of size $c$. Each selected support has a constant missing-input count on the active rows, and $I+tN$ on those rows has all eigenvalues in the open right half-plane. Thus the join and group replacement argument applies. For example, at $n=3bk$ neurons this gives at least

$$
(3^b+L3^c)^k
$$

stable supports. The improvement factor over the clique maximum is at least $(1+L3^{c-b})^k$. For fixed weights this grows exponentially, though the guaranteed exponent can be very small. The weight dependence is explicit. The same block works simultaneously at every legal pair with $t\le 2m/5$.

The construction uses the path estimate of [woud420-20, desk #2549](https://github.com/woud420/left-to-solve-biology/tree/35ebced287a40f110a4f90611c74c5a9cfbafd75/evidence/ctln-target-free-clique-smallest-counterexample/woud420-20) and the Walecki arrangement of [woud420-21, desk #2605](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21). We use a two-coordinate quotient, a triangular modification of its signed matrix and a choice of the identical rows in the remaining blocks to realize many cliques alongside full support. We give the details because the coexistence of these options drives the counting argument.

### Sites and their paths

Labels are residues modulo $2m$, represented by $0,\ldots,2m-1$. The sites are pairs $(j,v)$ with $0\le j<m$ and $v$ a label. At fixed $j$ order the labels along the path

$$
W_j=(j,j-1,j+1,j-2,j+2,\ldots,j-(m-1),j+(m-1),j-m).
$$

Let $B_{j,v}$ be the two neighbors of $v$ along this path, using $v$ itself in place of a missing neighbor at either endpoint. At an interior position the two neighbors have consecutive labels modulo $2m$ by the displayed formula.

For fixed $v$ the $m$ pairs $B_{j,v}$ partition all labels. Indeed, consecutive path terms have alternating sums $2j-1$ and $2j$ modulo $2m$. Each path uses all $m$ unordered pairs of its odd sum and all $m-1$ unequal unordered pairs of its even sum. The two endpoints account for the remaining equal pairs, and each label is an endpoint exactly once.

Define $T_{(j,v),(k,w)}=1$ when $w\in B_{j,v}$ and zero otherwise. Its row sum is $2m$ and $T^2=2J$, where $J$ has every entry one. For each of the two possible intermediate labels the final label determines a unique intermediate path by the partition property. On the quotient by the uniform line $T$ therefore has square zero.

Split each path into two disjoint lists of length $m$, ordered from the respective endpoints toward the middle. Call the rank-zero site of each list an anchor. Every row of $T$ reads exactly two anchors since each of its two source labels is an endpoint once. Call a list even or odd according to its anchor label. There are $m$ lists of each kind. Call the sites of positive even rank in odd lists extra sites. The marked sites are the anchors and the extra sites.

### Exact graph rule

Each site $u$ has four vertices $(u,h,\sigma)$ for $h,\sigma\in\{0,1\}$. A one in the matrix $N$ means the arc from the column vertex to the row vertex is missing. All other off-diagonal arcs are present. The following pseudocode defines every entry. Here a source is read if the corresponding entry of $T$ is one. The two by two matrix $H$ has entries $H_{hh'}=(-1)^{hh'}$.

```text
for each target site u and source site v
    if T[u,v] = 0
        set the entire block to zero and continue
    for h,h' in {0,1} x {0,1}
        ell = 0
        if u = v and u is an anchor and h = h'
            ell = -1
        if v immediately follows u in the same list
            ell = H[h,h']
        if u immediately follows v in the same list
            ell = -H[h,h']
        if u is extra and v is an even anchor and h' = 0
            ell = -1
        for sigma in {0,1}
            if ell = 1, choose tau = sigma
            if ell = -1, choose tau = 1 - sigma
            if ell = 0, choose tau = 1 if u and v are distinct marked sites,
                                      and tau = 0 otherwise
            put a single one at column (v,h',tau) in row (u,h,sigma)
            put zero at the other orientation of that column
```

The signed cases are disjoint. Each extra site reads exactly one even anchor because its two neighboring labels are consecutive. Only anchors have diagonal entries in $T$, where equal $h$ forces the opposite orientation. Thus $N$ has zero diagonal. Every row contains $4m$ ones, two per source site.

### The clique choices

At every even anchor select $(h,\sigma)=(0,0)$. At each odd anchor independently select either $(0,0)$ or $(1,0)$. At each extra site select both $(0,0)$ and $(1,0)$. All other positions are unused. The choices give $2^m$ distinct sets of size $2m+2m(\lceil m/2\rceil-1)=c$.

A selected row reads no selected source. Consecutive sites on the same list cannot both be marked. The signed entry at an anchor itself and the added signed entry at an extra site both choose orientation one for selected rows. The neutral rule between distinct marked sites also chooses orientation one. At an anchor, the neutral entry from the other $h$ at the same site reads an unused position.

Every unused row reads at least one selected source. At an anchor the opposite orientation of the selected $h$ reads the selected vertex, and both rows at the other $h$ read it by the neutral rule. At an extra site the unused rows read the selected vertex of the even anchor through the added signed entry. An unmarked site reads two anchors, of which at most one can be adjacent along its list. The neutral entry from the other anchor reads its selected orientation. This proves the clique and target-free conditions. On such a clique $I+tN$ restricts to the identity, and each missing input outside makes the inactive inequality strict since $t>1$.

### Spectrum of the full block

On vectors constant in $\sigma$ the action of $N$ is $T\otimes J_2$, where $J_2$ has four ones. The image consists of vectors constant also in $h$, and there the action is $2T$. Its only nonzero eigenvalue is $4m$. On the quotient by vectors constant in $\sigma$, use the coordinate difference at orientations zero and one. The three block types give the multipliers $1,-1,0$ respectively. The quotient matrix has entries exactly the signed values `ell` in the rule.

The extra signed entries connect only even lists as sources to odd lists as targets. Ordering even lists first makes the signed matrix block triangular. Its diagonal blocks are the separate lists. Each such block has first diagonal block $-I_2$, other diagonal blocks zero, and adjacent upper and lower blocks $H$ and $-H$. Since $H^2=2I_2$, use the basis change alternating $I_2,H,I_2,H,\ldots$ from rank zero. The resulting action is two copies of a tridiagonal $D_m$ with first diagonal entry $-1$, other diagonal entries zero, and every upper/lower adjacent product equal to $-2$.

Set $F_0=1$, $F_1=x$, $F_j=xF_{j-1}+2F_{j-2}$. Expansion along the end of the tridiagonal matrix gives $\det(xI+D_m)=F_m-F_{m-1}$. We show that this determinant never vanishes when $\Re x\ge 1/t$. That excludes any eigenvalue of $D_m$ with real part at most $-1/t$.

Write $x=\sqrt2(w-w^{-1})$ with $|w|=e^a>1$. The two roots have product $-1$ and neither lies on the unit circle since $\Re x>0$. Solving the recurrence gives

$$
 F_j=(\sqrt2)^j\frac{w^{j+1}-(-1/w)^{j+1}}{w+1/w}.
$$

Thus $F_m\ne0$ and

$$
 \left|\frac{F_{m-1}}{F_m}\right|
 \le \frac{1}{\sqrt2 e^a}\frac{1+e^{-2ma}}{1-e^{-2(m+1)a}}
 <\frac{\coth(ma)}{\sqrt2}.
$$

Let $v=5/(4\sqrt2 m)$. Since $2\sqrt2\sinh a\ge\Re x\ge 5/(2m)$, we have $a\ge\operatorname{arsinh}v\ge v-v^3/6$. The second inequality follows by integrating $(1+y^2)^{-1/2}\ge1-y^2/2$ for $y\ge0$. As $m\ge8$, $v^2\le25/2048<1/72$. Therefore

$$
 ma>\frac5{4\sqrt2}\frac{431}{432}=Y,\qquad
 Y^2=\frac{4644025}{5971968}.
$$

Direct rational multiplication gives $Y^2(1+Y^2/6+Y^4/120)^2>1$. The first three positive terms of the hyperbolic sine series give $\sinh(ma)>1$, so $\coth(ma)<\sqrt2$. This proves $F_m-F_{m-1}\ne0$ throughout the required half-plane.

Consequently $I+tN$ is positive stable. Its constant row sum is $1+4mt$. Adding $sJ$ shifts the eigenvalue on the uniform line by $sb$ and leaves the quotient action unchanged. At drive one the full-support activity at each vertex is $(1+s)/(1+4mt+sb)>0$. Thus the block supplies the claimed strict full-support option along with its clique options.

### Every sufficiently large order

For an arbitrary $n$ put $p=\lceil n/3\rceil$, $k=\lfloor p/b\rfloor$ and $a=L3^{c-b}$. For $k\ge1$ use $k$ blocks and $p-kb$ singleton positions joined as above. Give each position a group of size three except for $3p-n$ pairs at unmarked sites. Choosing full support in every block realizes $M(n)=2^{3p-n}3^{n-2p}$ possibilities, the maximum target-free clique count from [Curto, Geneson and Morrison, Theorem 1.10](https://arxiv.org/pdf/1909.02947). Each individual block has at most $3^b$ full choices and acquires exactly $L3^c$ additional choices from the displayed clique family. The ratio to $M(n)$ is therefore at least $(1+a)^k$. Counting only the displayed choices containing some full block gives a nonclique ratio at least $(1+a)^k-a^k$, strictly above one for $k\ge2$.

In particular if $S(n)$ denotes the maximum count of strictly stable supports at these fixed weights, then

$$
\liminf_{n\to\infty} S(n)^{1/n}\ge (3^b+L3^c)^{1/(3b)}>3^{1/3}.
$$

The argument uses the strict active and inactive conditions of the problem for each displayed equilibrium. The assertion for arbitrary legal weights concerns those equilibria and makes no requirement on other principal systems of the graph.
