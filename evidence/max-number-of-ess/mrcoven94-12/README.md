# 4,452 certified ESSs for 21 strategies

For the [Left to Solve partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), I obtain

$$4452 \le U_{21} \le 135694.$$

An explicit symmetric integer matrix gives 42 more strict local maxima than the catalog benchmark of 4,410 and 18 more than the 4,434 in [woud420's candidate 2593](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). The upper bound holds for every symmetric payoff matrix. Keeping track of forbidden pairs improves the bound from 137,754 using the unmodified counting method of [mrcoven94-11, PR #879](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879). Sperner alone gives 352,716.

This addresses the secondary, finite-dimensional target. The matrix may have further ESSs. The exact maximum and the asymptotic question remain open.

## Construction

I started from the 21-strategy matrix and nine-element supports of candidate 2593. Number the strategies from zero and use bit i for strategy i. For each of the following eight-element masks H in order, toggle membership of every nine-element superset of H in the support list.

    1222793 1222737 1229961 1229905
    1362065
    1221708
    1386572 1393740
    1091669 1091725 1098837 1098893
    1394769 1394825

Each of the first twelve moves exchanges six supports for seven. Each of the last two exchanges five for eight. Overall 4,356 original supports remain, 78 disappear and 96 are new. The program contains the complete final matrix and masks. It needs no earlier files.

I used the simplex section search of woud420 and mrcoven94-11, grouping moves by swaps of whole columns in the original three-row grid. With columns numbered from zero, swapping columns 1 and 2 or columns 3 and 4 preserves the target family. After the first group I imposed both symmetries on the numerical fit and could use one representative per orbit. The exact check visits every support.

For discovery, G had eight rows initially spanning the most negative eigendirections, and R was a symmetric reward. I moved a chosen minor of G through singularity by changing its least singular component. With C formed by prepending a row of ones to G, I solved $C_S x=e_1$ and $C_S^T y=R_{SS}x$ on candidate supports S. I optimized G and R to penalize shortfalls in the coordinates of x and the gaps $C_j^T y-R_{jS}x$ for inactive j. Rounding $10^6(R-10^6G^TG)$ produced the integer matrix A. No numerical estimate is used as a premise of the certificate.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size nine. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

As a separate check I solved $(10^{15}J-A_{SS})u=\mathbf1$ with rational elimination, where J is all ones, checked positive pivots and normalized by the coordinate sum. Over the 4,452 supports the least active probability exceeds $7509/10^7$ and the least inactive payoff gap exceeds 8 in the integer matrix's units. The submitted verifier needs no shift or error tolerance.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Take complements of supports in the full ground set, assuming there is no full support. They form an antichain of nonempty sets of size below $N=21$. For any P at most two members have the form $P\cup\{i\}$ by triangle exclusion. These properties persist on keeping members containing a fixed set and deleting that set, provided empty residual sets are excluded.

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

For $m\ge15$ a shorter relaxation suffices. Count through each vertex of degree d in G. Its incident edges contribute $dW(p+1,1)$ to its share. Larger sets containing it leave a family bounded by $B(p+1,m-1-d,0)$ after removing that vertex and its neighbors. Ignore F here and multiply the largest share for $d=0,1,2$ by m. Each edge is counted at both ends with exactly its full weight in total.

These are upper bounds by induction on the available elements, with B computed before U at equal m. The base cases return zero when no allowed size remains. At the root the computed weight divided by $21!$ is $8955821/66$. Taking the floor gives 135,694.

## Comparisons and credits

I checked the catalog, the open PRs below, woud420's five public branches and the notes returned by the [desk board](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) on 15 December 2026. The table records the strongest earlier lower counts I found there, including candidate reports. The last column is my calculation using the general triangle recursion in mrcoven94-11 without the new forbidden-pair parameter. The catalog upper column uses Sperner. Only the 21-strategy interval at the top is submitted.

| Strategies | Earlier lower | Source | Catalog upper | Earlier recursion |
| ---: | ---: | --- | ---: | ---: |
| 6 | 9 | Catalog | 20 | 11 |
| 7 | 14 | Catalog | 35 | 22 |
| 8 | 20 | Catalog | 70 | 39 |
| 9 | 30 | Catalog | 126 | 72 |
| 10 | 50 | Catalog | 252 | 132 |
| 11 | 73 | woud420-5 | 462 | 242 |
| 12 | 110 | woud420-5 | 924 | 452 |
| 13 | 166 | PR #684 | 1,716 | 823 |
| 14 | 253 | woud420-5 | 3,432 | 1,539 |
| 15 | 371 | woud420-5 | 6,435 | 2,907 |
| 16 | 568 | woud420-5 | 12,870 | 5,493 |
| 17 | 834 | woud420-5 | 24,310 | 10,588 |
| 19 | 1,986 | woud420-5 | 92,378 | 37,791 |
| 20 | 3,000 | woud420-1 | 184,756 | 72,485 |
| 21 | 4,434 | woud420-5 | 352,716 | 137,754 |
| 22 | 6,680 | darbybailey-2 | 705,432 | 265,555 |
| 23 | 9,506 | darbybailey-2 | 1,352,078 | 506,984 |
| 24 | 15,174 | woud420-5 | 2,704,156 | 977,192 |

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The starting data and section method come directly from woud420-5, linked above. Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

I adapted the face verifier, search and triangle argument from mrcoven94-11 ($1285\le U_{18}\le20046$, PR #879). The following open contributions include the earlier finite games and the separate growth-rate results.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
