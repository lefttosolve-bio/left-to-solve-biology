# 6,720 certified ESSs for 22 strategies

For the [Left to Solve partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), this submission gives

$$6720 \le U_{22} \le 255223.$$

The symmetric integer matrix in `run.py` has at least 6,720 strict local maxima on the simplex. This improves the 6,680 of [darbybailey-2](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2) by 40 and the published 6,300 by 420. The upper bound applies to every symmetric game of order 22. It improves the antichain bound of 705,432 and the 265,555 reported for this dimension in PR #881 using the recursion of #879.

This addresses the finite-dimensional target only. The matrix may have more maxima. The exact optimum and the asymptotic growth question remain open.

## Two changes to the support family

Start from the 6,680 masks of GAME22 in darbybailey-2. Number strategies from zero and arrange them in these six ordered columns, with four further indices left over.

    (0,1,2)  (3,4,5)  (6,7,8)  (9,10,11)  (12,13,14)  (15,16,21)
    (17,18,19,20)

In a code of length seven, read the first six numbers as three-bit masks in the respective columns and the last as a four-bit mask on the extra indices. The first index of each group is its low bit. Generate all distinct permutations of entries two through six in each row below. Keep the first and seventh entries fixed.

| Code | Eight-element sets H | Removed | Added | Running count |
| --- | ---: | ---: | ---: | ---: |
| (3, 2, 2, 4, 4, 4, 2) | 10 | 80 | 60 | 6,660 |
| (2, 1, 6, 4, 2, 4, 2) | 60 | 300 | 360 | 6,720 |

For each H, toggle all 14 masks obtained by adding one index outside H. Use symmetric difference throughout. In the second row, 90 extensions occur twice and therefore cancel. The first row restores symmetry across all six columns. The second row distinguishes the first column again. The final list shares 6,300 supports with darbybailey-2, removes 380 and adds 420.

The search used woud420's simplex sections. For discovery, G had eight rows initialized from the most negative eigendirections of the seed matrix, and R was a symmetric reward initialized from the remaining eigendirections. I imposed symmetry under permutations of the last five columns. This left 147 support representatives for fitting.

For each nine-element support S, the signed maximal minors of $G_S$ give a kernel vector by alternating cofactors. I propagated the required signs from the seed, reversing signs at the toggled minors and requiring the cofactors on each proposed support to have one common sign. I first fitted G by penalizing small or incorrectly signed least singular values, using the determinant sign. With a row of ones prepended to G to form C, I then solved $C_S x=e_1$ and $C_S^T y=R_{SS}x$ and varied G and R to penalize shortfalls in the masses and inactive gaps $C_j^T y-R_{jS}x$. Rounding $10^6(R-10^5 G^T G)$ produced the submitted integer matrix. The proof uses only the final matrix and explicit masks. It checks all 6,720 supports individually.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size nine. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

As an independent check, I solved $(10^{19}J-A_{SS})u=\mathbf 1$ by rational elimination with positive pivots, where J is all ones, and normalized by the coordinate sum. Across all 6,720 supports the least active probability exceeds $5112/10^6$ and the least inactive payoff gap exceeds 64 in the integer matrix's units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Take complements of the supports in the full ground set, excluding the full-support case already settled. This gives an antichain of nonempty sets of size less than $N=22$. For each P at most two members are of the form $P\cup\{i\}$, by triangle exclusion. Both properties persist when we keep members containing a fixed set and delete that set, as long as the residual sets are nonempty.

After p fixed elements have been deleted, give each residual member of size $1\le s<N-p$ the integral weight

$$W(p,s)=N!\,s!/(p+s)!.$$

At the root every member weighs $N!$. When $s\ge2$, the identity $W(p,s)=s W(p+1,s-1)$ lets us count through each of its vertices.

Let m be the number of available vertices. A simple graph F of maximum degree at most two specifies f forbidden pairs. Every member must be independent in F. When more than f forbidden edges are available in such a graph we can retain any f. Write $U(p,m,f)$ for the upper bound computed by `unrestricted` and $B(p,m,f)$ for the bound computed by `no_singles` when singleton members are excluded.

There are at most two singletons. If there are t, their elements cannot occur in any other member. Removing them loses at most $2t$ forbidden pairs. Hence U maximizes

$$t W(p,1) + B(p,m-t,\max(0,f-2t))$$

over $0\le t\le\min(2,m)$. The root uses $p=f=0$ and $m=N$.

In B, the two-element members form a graph G of maximum degree two by the extension property. Its e edges are disjoint from F's edges and contribute $e W(p,2)$. All larger members are independent in G by the antichain property.

Fix a vertex i of degree d in G and degree u in F. In the larger members containing i, delete i and exclude its neighbors in both graphs. The two neighborhoods are disjoint, so $m-1-d-u$ vertices remain. Every lost edge of G meets one of the $d+u$ neighbors, even if it also meets i. Thus at least $\max(0,e-2(d+u))$ edges of G survive as forbidden pairs of maximum degree at most two. The residual members have size at least two. Their weight is bounded by

$$B(p+1,m-1-d-u,\max(0,e-2(d+u))).$$

Summing this expression over vertices accounts for the larger members by the weight identity. The program enumerates the numbers of vertices of G of degrees zero, one and two. The number of degree-one vertices is even, and e is half the degree sum. It skips impossible edge counts above $\binom m2-f$. For each degree list, `via_vertices` maximizes the sum over all allocations of $0\le u\le\min(2,m-1-d)$ with total $2f$. A negative return denotes infeasibility. The actual degrees of F are included. Allowing additional degree lists or allocations can only enlarge the bound.

The preliminary ceiling for each list uses the same argument with F discarded, which is valid for every family obeying F. If this ceiling cannot improve the running maximum, the list can be skipped. This approach carries forbidden degrees at every order and needs no enumeration of graph isomorphism classes.

Induction on m proves the bounds, with B evaluated before U at fixed m. If no permitted sizes remain, the weight is zero. The result is $U(0,22,0)/22!=1531343/6$. Rounding down gives 255,223, which also covers the full-support case.

## Comparisons and credits

I checked the open PRs below, the [desk board](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates of woud420, darbybailey and lucasfreund2-cmd on 15 December 2026. The earlier counts below include candidate reports. Only the 22-strategy interval is submitted.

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

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The starting game is darbybailey-2, independently checked in desk note #10144. It builds on lucasfreund2-cmd-1 and [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5), the source of the section method. Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. Here I apply that estimate throughout the vertex count and retain the incoming forbidden degrees even for large graphs.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
