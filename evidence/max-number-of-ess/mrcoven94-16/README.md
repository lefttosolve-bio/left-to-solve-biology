# 852 certified ESSs for 17 strategies

For the [Left to Solve partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-16 gives

$$852 \le U_{17} \le 10460.$$

One symmetric integer matrix has at least 852 distinct strict local maxima on the simplex. This exceeds woud420-5 by 18 and the published benchmark by 68. For the universal upper bound, a divisibility constraint improves the mrcoven94-15 calculation at this order from 10,480 to 10,460. The Sperner bound is 24,310.

This is a finite-dimensional result. The list may omit other maxima of this matrix. The exact optimum and the asymptotic question remain open.

## Construction

Number the strategies from zero. Start from the 37 representative masks in the 16-strategy entry of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Expand all permutations of the first four triples, taking the union before that entry's individual deletions and additions. This gives 564 supports, of which 264 contain index 14. Keep the 564 and also take a copy of each of the 264 with index 16 replacing 14. This starts the search at 828 supports. The corresponding published candidate with the individual changes included has 834.

Use four ordered triples (0,1,2), (3,4,5), (6,7,8), (9,10,11) and a final group (12,13,14,15,16). In each group the first index is the low bit. Interpret the following codes as masks on these five groups. In each row take every distinct permutation of the first four entries, keeping the last fixed. Each permutation specifies a six-element set H. Toggle each seven-element extension of H by symmetric difference.

| Code | Sets H | Removed | Added | Count after step |
| --- | ---: | ---: | ---: | ---: |
| (6,2,2,1,8) | 12 | 48 | 60 | 840 |
| (4,4,2,1,6) | 12 | 60 | 72 | 852 |

In the first step, 12 extensions occur twice and cancel. In the second all 132 extensions are distinct. The final family shares 730 supports with woud420-5. Twelve supports contain both 14 and 16, so the simple copy construction alone cannot give this family.

I fitted a simplex section following woud420. I initialized six rows of G from the most negative eigendirections of a symmetrized copy of the 16-strategy game and a symmetric reward R from the remaining spectral part. Permutation symmetry of the four triples leaves 57 representatives in the final fit. For each step I propagated signs of six-column minors by requiring the alternating cofactors on every proposed support to have the same sign. I adjusted G to penalize small or wrongly signed determinants.

With a row of ones prepended to G to form C, I then solved $C_S x=e_1$ and $C_S^T y=R_{SS}x$ and penalized shortfalls in active masses and inactive gaps $C_j^T y-R_{jS}x$. Rounding $10^7(R-10^5 G^T G)$ gave the integer payoffs. The numerical search has no role in the proof. The matrix and the full list of masks appear directly in the verifier.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size seven. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

As a separate check I solved $(10^{19}J-A_{SS})u=\mathbf 1$ with Fraction arithmetic, where J is all ones, and normalized by the coordinate sum. The pivots were positive. Across the 852 supports the least active mass exceeds $3198/10^6$ and the least inactive gap exceeds 855 in the integer matrix's units.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Assume there is no full support. Take the complements in the ground set of size $N=17$. These form an antichain of nonempty sets of size below N. For each P at most two members are of the form $P\cup\{i\}$ by triangle exclusion. Both properties persist when we keep members containing a fixed set and delete that set, provided the residual members are nonempty.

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
2. The union has degree cap $c=\min(D+2,m-1)$. At least $h=e+f-cd$ edges of the union survive. For $a\le8$ and $h>b$ the program also takes the minimum with $B(p+1,a,h,c)$. This carries both kinds of forbidden edges into small subproblems. Omitting this extra bound elsewhere only weakens the estimate.

Call the resulting bound for i its score at degree d. Summing the scores counts all larger members with the correct weights by the vertex identity. For each e the program maximizes this sum over a relaxation of the union degree lists. There are m entries, each between zero and c, summing to $2(e+f)$. The sum of $\max(0,d-2)$ over all entries is at most $2f$, because G supplies at most two at each vertex. For $D=2$ it is also at most $2e$ by exchanging the graphs.

The function `allocate` chooses degrees in nonincreasing order. The next degree is at least the ceiling of the remaining average and cannot exceed the preceding degree, the remaining sum or two plus the remaining excess budget. A negative result denotes infeasibility. Once the cap is two, if r entries remain with sum L and t twos, there must be $L-2t$ ones and $r-L+t$ zeros. The objective is affine in t, so it suffices to choose the better endpoint of $[\max(0,L-r),\lfloor L/2\rfloor]$. For a lower cap t is zero whenever feasible. The relaxation includes the actual list, even if some additional lists have no realizing graphs.

### Divisibility in regular graphs

The new step keeps the bound for each possible number of two-element members in the tuple returned by `by_edges`. Its index is the edge count. Infeasible choices can receive zero, and counts beyond the degree or pair limits can be omitted. Taking the maximum gives `no_singles`.

Suppose the union is regular of degree d. Each vertex i gives a residual family as above, called its link. Let $k_i$ be the number of two-element members of this link. Every three-element member of the current family contributes exactly one edge to each of its three links. Larger members contribute none. Consequently

$$\sum_i k_i = 3\,\#\{S: |S|=3\}.$$

Apply this test when the score uses the degree-two graph alone and the links allow pairs. The same bounds $b_k$ by link edge count apply at each vertex. Let $v=b_k$ be the largest entry. If $mk$ is not divisible by three, at least one vertex has a different count. Its score is at most $\max_{j\ne k} b_j$, with zero used for an empty alternative. Thus we can subtract $v-\max_{j\ne k} b_j$ from the regular score $mv$. A tie gives no deduction.

For example, at $p=6,m=11,f=0,e=11$, all vertices have degree two. The links have eight vertices and at least seven surviving forbidden edges. In units of $W(7,2)$ their best bound is $52/5$ at eight edges, with $49/5$ the best alternative. Eleven times eight is 88, so the regular score loses $3/5$ of one such unit.

The deduction applies only to regular lists. When it is positive, the code also tries every feasible largest degree strictly above the mean and uses `allocate` for the tail. This covers every nonregular list. Otherwise the original allocation suffices. Adding the edge weight and maximizing over e completes the induction on m. The normalized root bound is $31382/3$, so taking the integer part gives 10,460. This also covers the full-support case.

A separate calculation enumerating sorted degree lists directly and tracking the sum of link edge counts modulo three for regular lists gave the same root value.

## Comparisons and credits

I checked the [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), the [desk board](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) and the public candidates below on 15 December 2026. These comparisons include candidates awaiting review.

| Source | Lower bound for 17 strategies |
| --- | ---: |
| Bomze, Schachinger and Ullrich (2018) | 784 |
| green87945, #272 | 804 |
| woud420-2 | 828 |
| woud420-5, desk #2593 | 834 |
| mrcoven94-16 | 852 |

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms. The published benchmark is from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

The simplex section search and the starting masks build on [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5), the source of the section method. Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. The direct reference for the exact verifier, proof and small residual graph calculation is mrcoven94-15, with $9620 \le U_{23} \le 494028$. The new contributions here are the two sets of support changes and the divisibility test for regular unions.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
