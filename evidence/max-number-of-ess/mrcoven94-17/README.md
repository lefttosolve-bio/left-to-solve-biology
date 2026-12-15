# 570 certified ESSs for 16 strategies

For the [Left to Solve partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-17 gives

$$570 \le U_{16} \le 5356.$$

One symmetric integer matrix has at least 570 distinct strict local maxima on the simplex. That improves the 568 in woud420-5 by two and the 536 in Bomze, Schachinger and Ullrich by 34. For the upper bound, mrcoven94-16's recurrence gives 5,373 at this order. Counting unfilled pair incidences and rounding residual weights to attainable multiples reduces that to 5,356. The antichain bound alone gives 12,870.

This addresses the secondary, finite-dimensional question. There could be other maxima of this game. The exact optimum and the growth-rate question remain open.

## Construction

Use zero-based indices. Start from the 37 representative masks for 16 strategies in [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Expand by permuting the four triples (0,1,2), (3,4,5), (6,7,8), (9,10,11) and fixing the last four indices. Take the union before applying that entry's individual deletions and additions. This gives 564 supports.

For each of these three sets H, toggle membership in the family of every seven-element extension of H.

    {0, 4, 6, 9, 11, 12}
    {1, 3, 6, 9, 11, 12}
    {0, 3, 7, 9, 11, 12}

Any two of these sets have union of size eight, so their lists of extensions are disjoint. Each removes four supports and adds six, giving $564-12+18=570$. The final list shares 544 supports with woud420-5.

I used the simplex section method of woud420-5 to search for payoffs. The change preserves permutations of the first three triples, leaving 121 representatives. For initialization I used the six most negative eigendirections of the symmetrized 16-strategy matrix as rows of G and symmetrized a scaled reward R from the ten largest eigenvalues and corresponding eigenvectors of the original matrix. I propagated signs of six-column minors so that the alternating cofactors on each proposed support would have a common sign. I then penalized small or wrongly signed determinants.

With a row of ones prepended to G to form C, I solved $C_S x=e_1$ and $C_S^T y=R_{SS}x$ on the representatives. I varied G and R to penalize shortfalls in the active masses and inactive gaps $C_j^Ty-R_{jS}x$. Rounding $10^7(R-10^5 G^T G)$ gave the integer matrix. The numerical search plays no role in the proof. The checker contains the entire matrix and all 570 masks and verifies them individually.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size seven. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

For an independent check I solved $(10^{19}J-A_{SS})u=\mathbf1$ with Fraction arithmetic, where J is all ones. All pivots were positive. After normalizing by the sum of the coordinates, every active mass exceeded $4145/10^6$ and every inactive payoff gap exceeded 14,965 in the integer matrix's units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Assume there is no full support. Take the complements in the ground set of size $N=16$. These form an antichain of nonempty sets of size below N. For each P at most two members are of the form $P\cup\{i\}$ by triangle exclusion. Both properties persist when we keep members containing a fixed set and delete that set, provided the residual members are nonempty.

After p fixed elements have been deleted, give a residual member of size $1\le s<N-p$ the integral weight

$$W(p,s)=N!\,s!/(p+s)!.$$

Every initial member weighs $N!$. For $s\ge2$ the identity $W(p,s)=sW(p+1,s-1)$ lets us count a member through its vertices.

Let m be the number of available vertices. A simple graph F on these vertices has f forbidden edges and maximum degree at most D. Every member is independent in F. If more such edges are known we may keep any f of them. Write $B(p,m,f,D)$ for the bound computed by `no_singles` when members have size at least two. It vanishes for $m<2$ or $p\ge N-2$.

At the root we use `unrestricted`, with an empty forbidden graph and degree cap two. There are at most two singleton members. If there are t, none of their vertices can occur elsewhere. Deleting them loses at most $2t$ forbidden edges. Thus the bound allowing singletons is the maximum of

$$tW(p,1)+B(p,m-t,\max(0,f-2t),2)$$

over $0\le t\le\min(2,m)$, with $p=f=0$ and $m=N$ at the root.

In B the two-element members form a graph G of degree at most two by the extension property. Its e edges contribute $eW(p,2)$ and are disjoint from the edges of F. In particular $e\le m$ and $e+f\le\binom m2$. Larger members are independent in both graphs by the antichain and forbidden-pair conditions.

For a vertex i of degree d in the union, keep larger members containing i and remove i. Exclude its neighbors in the union. There are $a=m-1-d$ available vertices and all residual members have size at least two. Every lost edge of either graph meets one of the d neighbors, including edges incident to i. This gives two ways to bound the residual weight.

1. At least $e-2d$ edges of G survive. When $D=2$ at least $f-2d$ edges of F survive as well. Set b to the maximum of zero and these applicable bounds. Retaining a graph of degree at most two gives $B(p+1,a,b,2)$.
2. The union has degree cap $c=\min(D+2,m-1)$, reduced to $\min(2,m-1)$ when F is empty. At least $h=e+f-cd$ edges of the union survive. For $a\le8$ and $h>b$ the program also uses $B(p+1,a,h,c)$, taking the smaller bound separately at each link edge count. This carries both kinds of forbidden edges into small subproblems. Omitting this extra bound elsewhere only weakens the estimate.

Call the resulting bound for i its score at degree d. Summing the scores counts all larger members with the correct weights by the vertex identity. For each e the program maximizes this sum over a relaxation of the union degree lists. There are m entries, each between zero and c, summing to $2(e+f)$. The sum of $\max(0,d-2)$ over all entries is at most $2f$, because G supplies at most two at each vertex. For $D=2$ it is also at most $2e$ by exchanging the graphs.

The function `allocate` chooses degrees in nonincreasing order. The next degree is at least the ceiling of the remaining average and cannot exceed the preceding degree, the remaining sum or two plus the remaining excess budget. A negative result denotes infeasibility. Once the cap is two, if r entries remain with sum L and t twos, there must be $L-2t$ ones and $r-L+t$ zeros. The objective is affine in t, so it suffices to choose the better endpoint of $[\max(0,L-r),\lfloor L/2\rfloor]$. For a lower cap t is zero whenever feasible. The relaxation includes the actual list, even if some additional lists have no realizing graphs.

### Link counts and divisibility

The function `by_edges` returns one bound per possible number of two-element members. Infeasible counts may receive zero. Trailing counts beyond the pair or degree limits can be omitted. The maximum gives `no_singles`. The family at vertex i after deleting i and its neighbors as above is its link. Let $k_i$ count the pairs in this link. For each degree d, the tuple `options` bounds the link weight at each $k_i$, with just the entry zero if pairs are impossible. Where both surviving-graph estimates apply, the true count must occur in both tuples.

Each triple in the current family contributes one pair at each of its three vertices. Thus $\sum_i k_i$ is a multiple of three. In a regular union of degree d every vertex has the same table $b_k$. Put $v=\max b_k$ and choose a maximizing k. If $mk$ is not divisible by three, at least one vertex must use another count. The regular sum can therefore be reduced by $v-\max_{j\ne k} b_j$, using zero for an empty alternative. This is the regular-graph test of mrcoven94-16.

### Missing pair incidences

The following refinement works even for unequal degrees. On every nonedge $ij$ of the union, let $r_{ij}$ be the number of triples containing that pair. The extension property gives $0\le r_{ij}\le2$. For vertex i, write $a_i=m-1-d_i$. The sum of $r_{ij}$ over its nonneighbors is $2k_i$, since each triple through i uses two such pairs. Consequently

$$L=\sum_i(a_i-k_i)=\sum_{ij\text{ nonedge}}(2-r_{ij})
=m(m-1)-2(e+f)-3\,\#\{S:|S|=3\}.$$

The middle sum uses unordered pairs. Each vertex has even total missing incidence $2(a_i-k_i)$. In particular $L=1$ is impossible, since a single missing incidence on one pair would leave both endpoints odd. Depending on whether $m(m-1)-2(e+f)$ is 0, 1 or 2 modulo three, L is therefore at least 0, 4 or 2, respectively. For example with $m=10,e=10,f=0$, the capacity is 70, so at most 22 triples are possible.

For each degree d, $k\le a=m-1-d$ by the degree-two condition in the link. Compute

$$q_d=\min_{k<a}\left\lfloor\frac{v-b_k}{a-k}\right\rfloor.$$

This guarantees $b_k\le v-q_d(a-k)$, including at $k=a$. A degree with no count below a cannot contribute any missing incidence and can be skipped in the minimum. Thus using the least available $q_d$ (zero if none) times the lower bound on L gives a valid deduction from the allocated sum. For regular lists use the slope at the common degree and the larger of this deduction and the regular-graph test. The two deductions can involve the same loss and are never added.

If the regular deduction is stronger, the algorithm compares the regular bound against nonregular lists separately. A nonregular list with integral average has a first degree strictly above the average when sorted in decreasing order. The loop tries each such first degree and uses `allocate` for its tail with the general deduction applied once to the sum.

### Rounding the remaining weight

The complement of an independent set covers every edge. A vertex covers at most two edges of G, D edges of F and c edges of the union. Hence a member of size at least three has size at most

$$\alpha=\min\{N-1-p,\ m-\lceil e/2\rceil,\ m-\lceil f/D\rceil,\ m-\lceil(e+f)/c\rceil\}.$$

If $\alpha<3$ the remaining weight is zero. Otherwise it is a multiple of the greatest common divisor of $W(p,s)$ for $3\le s\le\alpha$. Round the bound down to that multiple before adding $eW(p,2)$. Maximizing over e completes the induction, since links use fewer vertices. The three root bounds for zero, one and two singleton complements, including their weights and divided by $16!$, are 5,356, 2,837 and 1,503. The largest also covers the full-support case. A separate implementation enumerating sorted degree sequences reproduced all three numbers.

## Comparisons and credits

I checked the [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), [desk notes](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates below on 15 December 2026. The comparisons include work awaiting review.

| Source | Lower bound for 16 strategies |
| --- | ---: |
| Bomze, Schachinger and Ullrich (2018) | 536 |
| green87945, #272 | 540 |
| woud420-2 | 564 |
| woud420-5, desk #2593 | 568 |
| mrcoven94-17 | 570 |

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The simplex section search and the starting masks build on [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5), the source of the section method. Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The direct source for the exact checker and upper-bound proof is [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$ and the regular-graph divisibility test. The changes here are the three groups of support changes, the refitted game, the missing-incidence argument and the rounding of residual weights.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
