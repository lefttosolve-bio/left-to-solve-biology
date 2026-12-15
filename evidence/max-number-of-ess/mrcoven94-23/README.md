# 167 certified strict local maxima for 13 strategies

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-23 gives

$$167 \le U_{13} \le 790.$$

One symmetric integer matrix has at least 167 evolutionarily stable strategies. This improves the 166 of [darbybailey, PR #684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684) by one and the published 157 by ten. The upper bound holds for every symmetric matrix of order 13, improving the support antichain bound of 1,716. The exact optimum and the asymptotic growth question remain open.

## Construction

Start with the family of 166 supports from #684. This family came from copying strategy 2 of a twelve-strategy matrix. The new game changes the support list and refits all entries of the matrix. Bit i in a mask represents index i, starting at zero.

Take $H=\{2,3,7,10\}$, of mask 1164. Reverse membership for each of the nine sets obtained by adjoining one element to H.

| Change | Fifth indices | Masks |
| --- | --- | --- |
| Remove | 0, 1, 9, 11 | 1165, 1166, 1676, 3212 |
| Add | 4, 5, 6, 8, 12 | 1180, 1196, 1228, 1420, 5260 |

The other 162 supports stay in the family. The full matrix and all 167 masks are in `run.py`. No earlier submission is needed for replay.

For discovery I took the four most negative eigendirections of the copied matrix as rows of G and rescaled the remaining spectral part to initialize a symmetric reward R. I searched for exchanges of four extensions for five, checking that no six-set would contain three of the proposed supports. I fitted the signs of the four-column minors of G so that the alternating cofactors on each proposed support had a common sign. With a row of ones above G to form C, I then solved $C_S x_S=e_1$ and $C_S^T y=(Rx)_S$ on each support S, setting the other coordinates of x to zero. Joint numerical optimization of G and R penalized shortfalls in active masses and inactive gaps $C_j^T y-(Rx)_j$, following woud420-5. Rounding $10^5(R-10^6G^TG)$ gave the final integer matrix. The proof uses only that matrix and the listed masks.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size five. Equal size and distinctness exclude containment.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

As a separate check I solved $(10^{14}J-A_{SS})u=\mathbf1$ by rational elimination on all 167 supports, where J is the all-ones matrix. All pivots were positive. After normalization, the smallest active mass exceeded $3494/10^6$ and the smallest inactive gap exceeded $91653/10^4$ in integer payoff units. The submitted verifier only uses integer arithmetic.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Counting with forbidden pairs

Exclude the full-support case and take complements in the ground set of size $N=13$. The complements form an antichain of nonempty proper subsets. For each P at most two members extend P by one vertex, by triangle exclusion. Both properties persist when restricting to members containing some fixed vertices and then deleting those vertices.

After deleting p fixed vertices, a residual member of size $1\le s<N-p$ receives weight

$$W(p,s)=N!\,s!/(p+s)!.$$

Initially every member weighs $N!$. For $s\ge2$, $W(p,s)=sW(p+1,s-1)$ allows counting the weight through the s vertices of the member.

Consider a residual family without singletons or empty sets on m available vertices. Each member must be independent in a given forbidden graph F with f edges and degree at most D. If additional forbidden edges are known, it is safe to retain just a subset. The code drops F entirely for $p<4$ or $m\ge10$. The tuple returned by `by_edges(p,m,f,D)` bounds total weight separately for each possible count e of two-element members. Impossible counts may be overestimated. If $m<2$ or $p\ge N-2$, only the empty family is possible.

The pairs form a graph G of maximum degree two by the extension property. Its edges are disjoint from F. Their weight is $eW(p,2)$. The union graph has degree cap $c=\min(m-1,D+2)$, reduced to $\min(m-1,2)$ for empty F. Thus $e\le m$, $e+f\le\binom m2$ and $2(e+f)\le cm$. Members of size at least three are independent in the union by the antichain property. Since their complements cover the edges of each graph, their sizes are at most

$$\alpha=\min\{N-1-p,\ m-\lceil e/2\rceil,\ m-\lceil f/D\rceil,\ m-\lceil(e+f)/c\rceil\}.$$

If $\alpha<3$ only the pair weight remains.

### Links and degree lists

For a vertex i of union degree d, take the larger members containing i, remove i and exclude its neighbors. The resulting link has $a=m-1-d$ available vertices and member sizes at least two. Every lost union edge meets a neighbor of i, including edges incident to i. At least $e-2d$ edges of G survive. When $D=2$ at least $f-2d$ edges of F survive as well. Retain the better of these two degree-two graphs, or zero edges if the estimates are negative. The union itself retains at least $e+f-cd$ edges of degree cap c. When this improves the edge count and $a\le8$, use that estimate as well.

Inductively, the recursive tables with $p+1$ fixed vertices bound link weight for each number k of pairs in the link. Take the smaller bound at each k common to both tables when both estimates apply. The actual k must occur in each. This gives the row `options[d]`. Summing link weights counts each larger member with its proper weight by the vertex identity.

The union degrees sum to $2(e+f)$. Their total excess $\sum_i\max(0,d_i-2)$ is at most $2f$ since G supplies at most two per vertex. For $D=2$ it is also at most $2e$ by exchanging F and G. The function `degree_lists` enumerates all nonincreasing lists with these constraints. The next entry must be at least the ceiling of the remaining mean and at most the preceding entry, the remaining sum and two plus the unused excess budget. Allowing lists with no realizing graph is safe.

For each list the sum of row maxima is an upper bound. A list whose bound cannot raise the running maximum can be skipped. The program refines all remaining regular lists, and also nonregular lists when $D=2$, $m\le10$ and either $f=0$ or $(m,p)=(6,5)$. Otherwise it keeps the sum of row maxima.

### Divisibility and missing incidences

Write $k_i$ for the pair count in link i. Each triple contributes once to each of three links, so $t=\sum_i k_i$ is divisible by three. In particular, on a regular list the same maximizing k cannot occur everywhere unless $3\mid mk$. The code tests all possible totals. The function `combine` starts at sum zero with weight zero. Appending an entry at index j adds j to the index sum and the entry to the weight. Keeping the maximum per new sum therefore bounds the total at each t by induction.

On each unordered nonedge ij of the union, let $r_{ij}$ count triples containing that pair. It is at most two. With $a_i=m-1-d_i$, the missing incidence count is

$$L=\sum_i(a_i-k_i)=m(m-1)-2(e+f)-t=\sum_{ij\text{ nonedge}}(2-r_{ij}).$$

Each vertex is incident to $2(a_i-k_i)$ missing incidences since every triple through i uses two pairs at i. The count is even at every vertex, so a single missing incidence is impossible. The program excludes $L=1$. Also $2(a_i-k_i)\le L$ since every missing incidence has distinct endpoints.

### Leaf neighbors and exclusion of large members

When $m\in\{9,10\}$, $f=0$ and $e\ge5$, a vertex of degree d with j neighbors of degree one loses at most $2d-j$ edges on passing to its link. At least $e-2d+j$ edges survive. For each d the table `saved[d]` stores the corresponding maximum link weight at each j. Each leaf is a neighbor of exactly one vertex. Consequently the sum of all j equals the number of ones in the degree list. A second application of `combine` at this sum bounds the larger members. The smaller of this and the triple calculation is valid even if the maximizing assignments differ.

Suppose there is a member of size at least five. In the link of each of its vertices i, at least four vertices form an independent set in the link pair graph. The other $a_i-4$ vertices cover all its edges, so $k_i\le 2(a_i-4)$. Hence $a_i-k_i\ge\max(0,8-a_i)=\max(0,9-m+d_i)$. The sum of the five smallest such lower bounds is `loss`. If $L$ is smaller, only triples and four-sets remain beyond pairs. This includes the regular ten-vertex case with ten pairs and $L<5$ from mrcoven94-18. The same size restriction holds for $\alpha=4$. In these cases subtract $(t/3)W(p,3)$ at each t, round the remainder down to a multiple of $W(p,4)$ and restore the triple weight.

For a member of size at least four the same argument requires $a_i-k_i\ge\max(0,6-a_i)$ at each of its vertices. If the four smallest requirements sum to more than L, or if $\alpha=3$, we can bound the weight beyond pairs by the triple weight alone.

### Four-set incidences on nine vertices

The function `four_sets` applies with $p=4,m=9,f=0$, six to eight pairs and no members of size above four. For vertex i with degree d and link pair count k, subtract $kW(5,2)$ from the link bound and divide by $W(5,3)$, rounding down. This bounds the number of four-sets through i. At total index t, `combine` gives a bound on their incidence sum. Divide by four to bound the number of four-sets.

We also count incidences only at degree-two vertices, assigning zero to the other $l$ vertices. Write B for the resulting bound. For each $1\le j\le4$, a four-set with i degree-two vertices falls short of j incidences by at most $\max(0,j-i)$. Thus for q four-sets,

$$jq\le B+\sum_{i=0}^{j-1}(j-i)\binom l{4-i}\binom{9-l}i.$$

Finally, for eight pairs and deficit two, suppose we can choose four four-sets. Each vertex lies in at most four chosen sets. Each also has $a_i-k_i\le1$ by the missing-incidence calculation. Clip incidence limits to four and replace entries with $k_i<7-d_i$ by zero since they cannot occur. A sum below 16 at index t rules out that choice, so at most three four-sets exist.

### Eleven vertices

The function `eleven` handles $p=2,m=11,e=f=0$. Call members of size at least six large. A vertex link has ten available vertices and each triple through the vertex becomes a pair. Write `full`, `once` and `twice` for the bounds for zero, at least one and at least two such pairs. The code checks their ordering. For any two distinct triples meeting in i vertices, their intersection uses `twice`, their symmetric difference uses `once` and the remaining vertices use `full`.

With at most one triple and at most one large member, let h count triples and q count four-sets. We have $q\le80$ by the argument below. Each triple blocks eight four-sets. None of those or the q four-set members can lie in a five-set member. Every other four-set has at most two extensions. Thus at most $\lfloor2(330-8h-q)/5\rfloor$ five-sets occur. Allow another $W(2,6)$ for the possible large member, as weights decrease with size.

It remains to consider at least two large members and at most one triple. Take the graph on the union of the large members in which each large member induces a clique, with no other edges. Let v be the order of this graph. By incomparability $v\ge7$, and the minimum degree is at least five.

#### Bounds through pairs

At a vertex outside all triples, take links once more through each other vertex. Each resulting pair link is on nine vertices with no singleton. Every member through the original vertex contributes its correct weight to the sum by applying the vertex identity again. With no triples anywhere we can equivalently sum all 55 unordered pair links and multiply by two.

Let `top` be the maximum entry of the nine-vertex table at $p=4$. On graph edges a pair link contains a member of size at least four. Use `active` as an improved bound for these links. For zero to eight pairs in the link the usual table applies. With nine pairs every degree is two and the size cap is four. Through each vertex of this link the next link has six available vertices and at least five surviving forbidden edges of degree cap two. The program checks that for k pairs its weight is at most $kW(5,2)+(6-k)W(5,3)$. Therefore with r triples and q four-sets in the nine-vertex family,

$$4q\le54-3r.$$

As $q\ge1$, we have $r\le16$. Maximizing with this constraint gives `active9` for the nine-pair case.

With at most b members of size at least four, `narrow(b)` also uses at most $\lfloor(72-2e)/3\rfloor$ triples for e pairs and at most $bW(4,4)$ for larger members. At a vertex of graph degree five, an incident graph edge is in just one large member, the closed neighborhood. At degree six, the remaining vertices for a large member through an incident edge lie in a set of five. They must use at least four of these five, allowing at most five choices by incomparability. This gives `single` and `small` for the two cases. At degree at least seven use `active` on at least seven incident edges. These three cases give the bound `vertex` on the sum at any graph vertex outside all triples.

If there is one triple, use `once` on its three vertices. For $v=7$ at least four more graph vertices have degree at most six, and for $v\ge8$ at least five more have the general bound `vertex`. With no triple and $v\ge9$ use this bound nine times. All unaccounted vertices use `full`.

#### When the union has seven or eight vertices and there are no triples

For $v=7$ two distinct large members are six-sets meeting in five vertices, so at least $2\binom62-\binom52=20$ graph edges have the bound `small`. For $v=8$ there are at least 24 graph edges. Indeed two six-sets covering eight vertices give 24. Two covering seven give 20, and the eighth vertex adds at least five edges. A seven-set already contributes 21 edges before including the eighth vertex. An eight-set would exclude every other large member.

For $v=8$, in each graph-edge link all members of size at least four lie within a fixed set D of six vertices. Their total weight is at most $10W(4,4)$. A six-set would be alone among them. Otherwise let q and r count four-sets and five-sets. Each triple in D has two slots for four-set extensions. A triple in a five-set has at most one usable slot by incomparability. Each such triple occurs in at most three five-sets, so $4q+10r/3\le40$. Now $W(4,5)/W(4,4)=5/9$ proves the weight bound.

This gives the bound in `eight` for at most five pairs. For seven, eight or nine pairs take the earlier bounds. For six pairs at most twenty triples occur. With at most nineteen, the bound for larger members suffices since $W(4,3)=2W(4,4)$. With twenty triples the deficit is zero. No five-set is possible since it would need five isolated vertices, whereas six pairs require at least six nonisolated vertices.

In this last case suppose there are at least nine four-sets in D. A pair member inside D would forbid six of the fifteen four-sets, forcing all nine remaining choices. A triple on the other four vertices would then have three extensions. Thus D contains no pair member. All six pair edges must run between D and its three outside vertices, since the total degree available outside is six. At most twelve triples can meet both parts, as each needs two of the twelve available cross pairs and each cross pair is used at most twice. At least eighteen triples in D occur in the four-sets and are unavailable as members. Thus at most two triple members lie in D and at most one lies outside, contradicting twenty. This proves the limit of eight four-sets used in the calculation. Applying `eight` to at least 24 pair links completes the cases.

### Why at most 80 four-sets occur

For every triple on the eleven vertices give it multiplicity two minus the number of four-set members containing it. This multiset has size $330-4q$. At each pair the sum of multiplicities is even, since each incident four-set subtracts two from 18. At each vertex the sum is divisible by three, since each incident four-set subtracts three from 90.

For $q>80$ the only possible multiset sizes are two and six. Size two is impossible since a vertex used at all must occur at least three times. At size six, if some vertex occurs six times, it lies in every triple. Each other used vertex then has even multiplicity by the pair condition, and therefore also occurs six times. This would repeat one triple six times, exceeding multiplicity two.

Otherwise every used vertex occurs three times. The triples through such a vertex form a graph of three edges on deleting it, with every degree even. This loopless multigraph must be a triangle. Thus if the three triples at a are abc, abd and acd, the triangle at b forces bcd as well. All four vertices now have degree three and cannot occur elsewhere. The multiset splits into groups of four triples, inconsistent with size six. This proves $q\le80$.

### Root calculation

In each state the weight beyond pairs is a multiple of the greatest common divisor of the weights $W(p,s)$ for $3\le s\le\alpha$. Round down to this multiple and add the pair weight. This completes the induction because links use fewer vertices.

There are at most two singleton complements at the root. Their vertices occur nowhere else by the antichain property. Remove them, start with empty F and divide by $13!$, rounding down. Including the singletons, the three bounds are 790, 437 and 233 for zero, one and two singletons. The maximum covers the full-support case too.


## Comparisons and credits

On 15 December 2026 I checked all 30 [open problem PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) through #907, the available [desk notes](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) through #10248, and the public problem branches of woud420, darbybailey and lucasfreund2-cmd. I found no matching or stronger 13-strategy endpoints in those sources. This comparison includes candidates still awaiting review.

| Source | Lower bound at 13 |
| --- | ---: |
| [Bomze, Schachinger and Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf), construction from C2 | 157 |
| woud420-2, desk #2313 | 158 |
| woud420-5, desk #2593 | 165 |
| [darbybailey-1, desk #8588 and PR #684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684) | 166 |
| mrcoven94-23 | 167 |

The largest single-index incidence in the 110 masks of the twelve-strategy base from #684 is 56, so copying one strategy gives at most 166 from that list. For the eleven- and twelve-strategy lists of woud420-5 the analogous best counts are 160 and 162. For each distribution of the extra copies, sum over the supports the product of the multiplicities of their indices, including the originals. For product comparisons, take the component counts $1,2,3,4,6,9,14,20,30,50,73,110$ in increasing order from one to twelve. Maximizing the product over partitions of 13 into at least two parts gives 150, attained at ten plus three. These comparisons concern the specified constructions.

The paper's finite table ends at 24. For the other dimensions considered, deleting one or two cells from the 80,640 supports in [PR #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) gives 51,840 at 27 and at best 33,840 at 26. Each cell occurs 28,800 times. The three pair types in the same column, in the same row and in different rows and columns occur respectively 5,760, 7,920 and 10,800 times per pair. These counts follow by averaging over the 16 labeled row trees and all column permutations. Each support has three same-column pairs, and either nine same-row pairs for the four stars or eight for the twelve paths. Inclusion-exclusion gives the deletion counts. The present certificate addresses only 13 strategies.

The historical background includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on counts of local maxima of constrained quadratic forms.

The search builds on the special column of woud420-2 and the support changes and section fitting of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The earlier submission [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. The earlier submission [#903, mrcoven94-20](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), with $1992 \le U_{19} \le 37022$, provided the exact verifier and the four-set calculation on thirteen vertices with no pair members. The earlier submission [#905, mrcoven94-21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), with $3000 \le U_{20} \le 68741$, supplied the pair-link calculation on thirteen vertices, the integer checker and much of the general proof adapted here. Its special case for 44 triples depends on the weights at order 20. [#907, mrcoven94-22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907), with $22680 \le U_{25} \le 1800920$, supplied the exact verifier and the missing-incidence refinement from the 28-triple argument. Here the additional restrictions concern four-set incidences on nine vertices and the union of large members on eleven vertices.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The official offline Docker image `lts-biology-run:ba0c7bb96b07` ran with one CPU, a read-only filesystem, no network and only `run.py` mounted read-only. Wall time including startup was 0.904 seconds. The only stdout line was `{"interval": ["167", "790"]}` (29 bytes including newline). A separate run in the same image measured 15,872 KiB peak process RSS and 16,961,536 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.
