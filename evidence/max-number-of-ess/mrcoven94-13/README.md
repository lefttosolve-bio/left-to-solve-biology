# 15,186 certified ESSs for 24 strategies

For the [Left to Solve partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), I obtain

$$15186 \le U_{24} \le 940135.$$

One symmetric integer matrix has 15,186 distinct certified strict local maxima on the simplex. That adds 12 to the 15,174 in [woud420's candidate 2593](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5) and 66 to the published 15,120. The upper endpoint holds for every symmetric game of this order. It improves the antichain bound of 2,704,156 and the 977,192 obtained by applying the recursion from PR #879 at this order.

This is a finite-dimensional result. The matrix might have more ESSs. The exact value of $U_{24}$ and the asymptotic growth rate remain open. In particular, the 24th root of this count falls below the growth bound in PR #736.

## Four support changes

I started from the 24-strategy game of woud420-5. Use zero-based indices and let bit i denote strategy i. For each of these nine-element masks H, toggle all ten-element extensions of H in the list.

    2775178  3233034  2774282  2709770

Each change removes six supports and adds nine. The resulting family retains 15,150 original supports, drops 24 and adds 36. The new matrix and complete list appear in `run.py`. No earlier file is needed for verification.

There is a compact description of the pattern. Treat each consecutive group of three bits as a column of the original grid, numbered 0 through 7. The masks have column values 2, 1, 5 and 1 at columns 0, 1, 4 and 7 respectively. In columns 2, 3, 5 and 6 put two 2s and two 4s. Of these six arrangements the earlier construction already used two (masks 3233930 and 3298442). Completing the six restores invariance under each of the column swaps (1,7), (2,3) and (5,6). This reduced the final numerical fit to 2,598 representative supports.

For discovery I followed the simplex section approach of woud420-5 and the two previous mrcoven94 games. I initialized a nine-row matrix G using the most negative eigendirections, and a reward R from the positive part of the starting matrix. I perturbed the least singular component of the submatrix on each H to change the sign of its determinant. Write C for G with a row of ones prepended. On each proposed support S the search solved $C_S x=e_1$ and $C_S^T y=R_{SS}x$. The objective penalized shortfalls in positive masses and in the inactive gaps $C_j^T y-R_{jS}x$.

I first fitted one change, then the other three together. To resolve small negative gaps left by the numerical optimizer, I linearized the gaps near zero, solved regularized least squares problems for the violations, and shortened each proposed step until the squared shortfalls decreased with positive masses. I rounded $10^7(R-10^6G^TG)$ to get the integer matrix. The proof checks every support against that matrix without relying on symmetry, numerical precision or the discovery algorithm.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size ten. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

I independently solved $(10^{19}J-A_{SS})u=\mathbf 1$ by rational elimination with positive pivots, where J is the all-ones matrix, and normalized by the coordinate sum. Across the 15,186 supports the least active probability exceeds $2024/10^6$, and the least inactive gap exceeds 35 in the integer matrix's units. The submitted checker uses no shift or tolerance.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Take complements of supports in the full ground set, assuming there is no full support. They form an antichain of nonempty sets of size below $N=24$. For any P at most two members have the form $P\cup\{i\}$ by triangle exclusion. These properties persist on keeping members containing a fixed set and deleting that set, provided empty residual sets are excluded.

With p fixed elements already deleted and m remaining available elements, give each nonempty residual set of size $s<N-p$ weight

$$W(p,s)=N!\,s!/(p+s)!.$$

This is integral. Each initial set weighs $N!$. We use
$W(p,s)=sW(p+1,s-1)$ and $W(p,s)=2\binom{s}{2}W(p+2,s-2)$ when the residual size stays positive.

Both recursive bounds take an additional parameter f. There is a simple graph F of maximum degree two with f edges, none of which may occur inside a member. If more edges are known, we can keep any f of them. The root has f zero. Write U for `unrestricted` and B for `no_singles`, which excludes singleton members.

In U there are at most two singletons. If there are t, their elements cannot occur elsewhere. Removing them destroys at most $2t$ edges of F. Maximize $tW(p,1)+B(p,m-t,\max(0,f-2t))$ over the possible t.

In B the two-element members form a graph G of maximum degree two, disjoint in edges from F. Every larger member is independent in both graphs. For $m\le14$ enumerate G by partitions into paths, isolated vertices and cycles. Add $|E(G)|W(p,2)$ for the edges. Bound the remaining weight in two ways.

1. Fix a vertex i and delete it from the larger members containing it. Remove i and its G-neighbors from the available vertices. Suppose a vertices and b induced G-edges remain. The u neighbors of i in F are among these a vertices since the graphs have disjoint edges. Removing them leaves at least $\max(0,b-2u)$ G-edges, all still forbidden. The residual members have size at least two. Their weight is bounded by $B(p+1,a-u,\max(0,b-2u))$. Sum over vertices using the first weight identity. The routine `via_vertices` maximizes over all allocations $0\le u\le\min(2,a)$ with sum $2f$, which include the true degrees of F. A negative return means no allocation exists.
2. Fix a nonedge ij of G. Delete both elements from larger members containing them and exclude both endpoints and all their G-neighbors. With a vertices and b induced G-edges left, the bound is $U(p+2,a,b)$. Each of the f edges of F actually contributes zero. Removing the f smallest bounds gives a valid upper bound no matter which pairs these are. Double the remaining sum by the second weight identity.

Use the smaller bound and maximize over G. Grouping by the edge count and the two multisets of pairs $(a,b)$ preserves both calculations. A graph can be skipped if even the pair bound plus its edges cannot improve the running maximum.

For $m\ge15$ I retain both counts and compress the graph data. Ignore the incoming F. For each path and cycle record the numbers of vertices of degrees 0, 1 and 2, and the numbers of nonedges ij for which the union of the neighborhoods has each size from 0 to 4. The routine `large_profiles` combines disjoint components. Every cross-component pair is a nonedge with neighborhood size equal to the sum of the two degrees. This generates every relevant pair of histograms. Half the degree sum gives the edge count e.

For a vertex of degree d, delete the vertex and its neighbors. For a nonedge whose neighborhood union has size d, delete both endpoints and that union. In either case, every edge lost touches one of the d neighbors, because there is no edge inside the selected singleton or pair. So at most $2d$ edges disappear. The remaining graph forbids at least $f'=\max(0,e-2d)$ pairs. Count the contribution of larger members through the vertex by $B(p+1,m-1-d,f')$, or through the pair by $2U(p+2,m-2-d,f')$. Sum each type of contribution using its histogram, take the smaller sum, add $eW(p,2)$ and maximize over the profiles. The program substitutes zero for the new forbidden count when at least 15 vertices remain in the subproblem, a valid relaxation. Carrying the edge estimate into smaller subproblems lowers the final integer bound from 976,035 to 940,135.

Induction on m proves both bounds, computing B before U at equal m. If no allowed sizes remain, the bound is zero. At the root the computed weight divided by $24!$ equals $85552364/91$. Rounding down gives 940,135, which also covers the full-support case.

## Comparisons and credits

I checked the open PRs below, the [desk board](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates of woud420, darbybailey and lucasfreund2-cmd on 15 December 2026. The earlier counts below include candidate reports. Only the 24-strategy interval is submitted.

| Strategies | Catalog lower | Best earlier lower found | Source |
| ---: | ---: | ---: | --- |
| 14 | 233 | 253 | woud420-5 |
| 15 | 360 | 371 | woud420-5 |
| 16 | 536 | 568 | woud420-5 |
| 17 | 784 | 834 | woud420-5 |
| 19 | 1,694 | 1,986 | woud420-5 |
| 20 | 2,560 | 3,000 | woud420-1 |
| 22 | 6,300 | 6,680 | darbybailey-2 |
| 23 | 9,060 | 9,506 | darbybailey-2 |
| 24 | 15,120 | 15,174 | woud420-5 |

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The starting data and section method come directly from woud420-5, linked above. Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. I combined that approach with the two counts from #879 for large residual graphs and added the surviving-edge estimate.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
