# 74 strict local maxima for eleven strategies

For the finite [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-25 gives

$$74 \le U_{11} \le 217.$$

One symmetric integer matrix has exactly 74 strict local maxima on the simplex. This improves the 73 in woud420-5. The upper endpoint applies to every symmetric game of order eleven, including those with inactive payoff ties. It improves the comparison bound of 242 in PR #881 and the antichain bound of 462. The exact optimum remains open.

The verifier checks every nonempty face of the example. For the universal bound, a count of five- and six-element complements leaves three possible ways to reach 218. Each would force too many triples in certain nine-vertex families.

## Construction

I started with the eleven-strategy row of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Bit i in a mask represents strategy i, starting at zero. For each four-element mask H, toggle all seven five-element extensions of H. These five moves reproduce the final list, retaining 59 of the original 73 masks.

| H | Remove | Add |
| ---: | --- | --- |
| 588 | 620, 716, 844, 1612 | 589, 590, 604 |
| 609 | 613, 737, 865, 1633 | 611, 617, 625 |
| 1100 | 1101, 1102, 1116 | 1132, 1228, 1356, 1612 |
| 1068 | 1070, 1084, 1132 | 1069, 1196, 1324, 1580 |
| 1121 | 1123, 1129, 1137 | 1125, 1249, 1377, 1633 |

For discovery I allowed two moves that lose a support before looking for gains. I initialized G with four rows from the most negative eigendirections of the starting matrix and R with a scaled copy of the remaining spectral part. I ranked move sets by the sum of absolute four-column determinants in G and fitted the signs of the minors to give alternating cofactors on each proposed support. Following woud420-5 and PRs #909 and #911, I adjoined a first row of ones to G to give C, solved $C_S x_S=e_1$ with zero mass outside S and solved $C_S^T y=(Rx)_S$. I varied G and the symmetric R to penalize shortfalls in active masses and outside gaps $C_j^T y-(Rx)_j$. Rounding $1000(R-10000G^TG)$ gave A. Only the resulting integers enter the proof.

## Exact lower endpoint

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic. It rejects disabled assertions, checks the order, symmetry and integrality of A, and checks that all masks are distinct, in range and of size five. It compares the sorted list of all successful supports among the 2,047 nonempty faces with the embedded list of 74 masks.

For support S choose its last index b and let E have columns $e_i-e_b$ for the other indices. Writing $x=e_b+Eu$, the face stationarity system is

$$H u=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on this augmented system gives the successive leading determinants of H as pivots. Indeed the entries at each step are bordered minors by the determinant identity for a two-row, two-column extension of the preceding leading block. The divisor is the preceding leading determinant, initially one. Every division is checked for zero remainder. Positive pivots imply positive definiteness by Sylvester's criterion. This proves uniqueness and strict negative curvature on the tangent space.

Back substitution with the right side scaled by $D=\det H$ gives the integral coordinates of $Du$ by Cramer's rule. The code reconstructs $z=Dx$, checks its sum D, positivity exactly on S, equal active entries of Az and strictly smaller inactive entries. The exact common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t can be written $(1-t)p+tq$ with p on the face and q supported outside. The derivative of payoff at zero is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the finite strict gaps. The quadratic coefficient is bounded on the product of simplices. Thus sufficiently small positive t lowers payoff from its value at p. This proves strict local maximality on the whole simplex.

The scan is exhaustive. At a strict local maximum in the relative interior of its supporting face, stationarity is necessary and any tangent line must have strictly negative curvature. A nonpositive pivot therefore rules out that support. For a singleton the empty determinant is one. With all pivots positive there is only one stationary point on the affine hull. A nonpositive active coordinate rules out that exact support. A strictly greater outside payoff supplies an improving direction. After these rejections, the verifier asserts strict outside gaps on every remaining candidate, so no unresolved tie is counted or silently discarded.

An independent rational elimination on $(10^8J-A_{SS})u=\mathbf1$ with J the all-ones matrix gave positive pivots for all 74 supports. After normalizing u, the minimum positive mass exceeded $4431/10^6$ and the smallest outside payoff gap exceeded $3737/10^4$ in the integer matrix units. This supplementary check is separate from the submitted proof.

## Universal upper endpoint

The proof covers strict local maxima even with inactive ties. At a strict maximum in the relative interior of a face the quadratic form must be negative definite on its tangent space. Otherwise a stationary line there would be flat or curve upward. Strict concavity on that face rules out another local maximum anywhere on it. Supports therefore occur at most once and form an antichain. If there is a full support, the count is one.

### Triangle exclusion

At most two supports can be obtained by deleting one element from any fixed set T. To see this, put $Q(d)=d^TAd$. For two different strict maxima x and y, payoff along their segment has strict maxima at both ends, so $Q(y-x)>0$.

Suppose three maxima have supports given by three different facets of the simplex on T. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It also has a positive direction. Consequently it has coordinates $s^2-\lVert u\rVert^2$. Use a common affine origin and order the three points by s, which separates them by the segment observation.

The displacements from the middle point to the other two have opposite s signs and each has $|s|>\lVert u\rVert$. Both are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Their difference is tangent to the middle facet, yet its Q is positive by the triangle inequality. This contradicts negative definiteness.

### Bounding families containing small members

We work with complements of the supports in the eleven-element ground set, excluding the full-support case. This gives an antichain of nonempty proper subsets. Each set P has at most two one-element extensions in the family by triangle exclusion. The two properties persist in any link, obtained by retaining members containing a fixed set and removing that set from them.

Write $N=11$. After fixing p vertices give a residual member of size s the weight

$$W(p,s)=N!s!/(p+s)!.$$

At the root every member weighs $N!$. For $s\ge2$ the identity $W(p,s)=sW(p+1,s-1)$ lets us count its weight by summing over vertex links.

On m available vertices suppose there are no empty or singleton members, and every member avoids containing any edge of a forbidden graph with f edges and maximum degree at most two. For each possible count e of two-element members, the entry at index e of `by_edges(p,m,f)` bounds total weight. Impossible cases may be overestimated. With fewer than two available vertices or $p\ge N-2$ there is no room for a member. We may discard the forbidden graph for a weaker bound, as done for $m\ge9$ or $p<2$. Elsewhere the code also takes the minimum with the corresponding bound ignoring this graph, separately at every index.

The pair members form another graph of maximum degree at most two by the extension property. Its edges are disjoint from the forbidden graph. Their union has degree cap $D=\min(m-1,4)$, reduced to $\min(m-1,2)$ if $f=0$. Thus $e\le m$ and $e+f\le\min(\binom m2,\lfloor Dm/2\rfloor)$. The pairs weigh $eW(p,2)$. By incomparability every larger member is independent in the union. Its complement among available vertices covers each graph and the union, so its size is at most

$$\alpha=\min(N-1-p,m-\lceil e/2\rceil,m-\lceil f/2\rceil,m-\lceil(e+f)/D\rceil).$$

If $\alpha<3$ we are finished with this state. Otherwise take the link of the larger members at a vertex of union degree d, deleting its neighbors as well. It has $m-1-d$ available vertices and no singleton. Every edge lost meets a neighbor, so at most $2d$ edges are lost from either graph. Keep $\max(0,e-2d,f-2d)$ edges of whichever supplies more. The recursive table now bounds link weight at each possible link pair count.

The union degrees sum to $2(e+f)$. The sum of their excesses above two is at most $2\min(e,f)$ since either graph contributes at most two per vertex. The recursion `degree_lists` tries all nonincreasing lists with these constraints. Each next degree is at least the ceiling of the remaining average and at most the previous degree, remaining sum and two plus the remaining excess budget. Reject lists where the maximum exceeds the edge count or the nonisolated vertices cannot span that many edges. For every other list, summing the link maxima bounds the weight beyond pairs. Lists unable to increase the best value can be skipped.

At $(p,m,f)=(3,8,0)$ we refine this sum. The function `combine` computes the best sum of entries for each sum t of indices, starting at zero and adding one table at a time. Each triple contributes three link pairs, so only multiples of three matter. Every nonedge has two slots for triple extensions. At a vertex i of degree d with k triples, exactly $2(m-1-d-k)$ incident slots are unused. A single unused slot globally would give two vertices with odd unused counts, so $m(m-1)-2(e+f)-t=1$ is impossible. When $\alpha=4$, subtract $(t/3)W(p,3)$, round down to a multiple of $W(p,4)$ and restore the triple weight. This completes the induction on the link tables.

The root has at most two singleton members. If present, remove them and their vertices and use the table on the remainder. With no singletons but at least one pair, use positive indices of the root table. With neither, combine eleven tables for $(p,m,f)=(1,10,0)$, one per vertex. Six or more triples require a total index of at least 18 divisible by three. Dividing by $11!$ and rounding down gives the following bounds, checked by `upper`.

| Case | Maximum allowed by this calculation |
| --- | ---: |
| At least one singleton | 133 |
| No singleton, at least one pair | 216 |
| Neither, at least six triples | 217 |

### Counting at sizes five and six

Suppose a family of at least 218 remains. Pass to any 218 members. There are no singletons or pairs and at most five triples. Write c, a, t and q for the counts of members of sizes three through six respectively, and r for the count of larger members. Counting extensions gives $4a\le2\binom{11}3$ and $5t\le2\binom{11}4$, so $a\le82$ and $t\le132$.

Let b be a lower bound for the number of five-sets containing a smaller member. The a four-sets block at least $7a-\binom a2$ five-sets since each pair can overlap in at most one extension. They also block at least $5a$ since each four-set shares a triple with at most four others, giving at most $2a$ overlapping pairs.

Each triple blocks 28 five-sets. Two triples sharing a pair block seven in common, and other distinct triples at most one. Each triple shares a pair with at most three others. Thus we may use

$$28c-\binom c2-6\min\left(\binom c2,\lfloor3c/2\rfloor\right).$$

For $c=4$ this improves to 76. If some two triples share at most one vertex, we save six. Otherwise the four triples are the four facets of a four-set. Indeed after labeling the first two 123 and 124, any further triple must be 134 or 234 since 12 is saturated. The seven five-sets containing the common four-set are each counted four times and all other extensions once, giving $112-21=91$. The code uses the largest applicable lower bound b.

Let z and w count the distinct six- and five-subsets respectively of the r larger members. Each of the z sets gives six incidences with the w sets and each of the latter admits at most six such incidences. Thus $w\ge z$. If $r>0$ then $w\ge21$. For each of the z six-sets take its link on the five remaining vertices. It has at most two singletons. Removing j singletons and their vertices leaves a family bounded by the table with six vertices fixed. The program checks

$$6!\left(jW(6,1)+\max\mathtt{by\_edges}(6,5-j)\right)\le\frac{11}{28}11!.$$

Summing over the z sets gives $r\le11z/28$ since $\binom s6 6! W(6,s-6)=11!$ for every $s>6$.

The q six-set members need six five-subsets each. Each five-set admits at most two extensions. Blocked five-sets, five-set members and the w sets are disjoint categories unavailable for these extensions by incomparability. Therefore

$$t+3q\le462-b-w.$$

Each five-set member forbids six six-sets. Two such members overlap in an extension only if they share a four-set. At most $5t/2$ pairs do so by the extension property. At least $6t-5t/2$ six-sets are forbidden, disjoint from both the q members and the z sets. Hence

$$7t+2q\le924-2z.$$

Multiply the first inequality by five and the second by two. Adding back the other sizes gives

$$19\cdot218\le4158-\big(5b-19(a+c)\big)-\big(5w+4z-19r\big).$$

The first parenthesis is nonnegative for all enumerated a and c. The second is at least $43w/28$ by $z\le w$ and $28r\le11z$. If r is positive this exceeds the available difference of 16. Thus $r=0$. Enumerating the two inequalities with $a+c+t+q=218$ leaves just

$$(a,c,t,q)=(0,0,96,122),\quad(0,0,97,121),\quad(1,0,98,119).$$

### Saturated links on nine vertices

Consider a family of h triples and Q four-sets on nine vertices satisfying the two support-complement properties. Each triple that is not a member has two slots for extensions to four-set members. Call the family saturated if all these slots are filled. We show that **saturation forces $h\le16$**.

In a saturated family $4Q=2(84-h)$, so h is even. If vertex i is in $k_i$ triples and $q_i$ four-sets, then $3q_i=2(28-k_i)$. The triples through i give a graph on the other eight vertices of maximum degree two. Thus $k_i\le8$ and divisibility forces $k_i\in\{1,4,7\}$. Since $3h=\sum k_i\le63$, only 18 and 20 need to be excluded.

For $k_i=7$ this graph must be a seven-cycle plus an isolated vertex. In fact, every unblocked edge must be covered twice by distinct triangles from the four-sets through i. A graph of seven edges on eight vertices with degree cap two has exactly one path component, possibly an isolated vertex, with all other components cycles. The cycle lengths can only be the empty list, 3, 4, 5, 6, 7, (3,3) or (3,4). The function `check_links` verifies that only 7 permits the required double cover. For each pattern, `double_cover` chooses an edge of positive demand d and branches over every choice of d remaining triangles containing it. It subtracts their contributions, rejects negative demands and removes all triangles on exhausted edges. This exhausts an edge in each recursive call and includes every possible completion.

Call a vertex with $k_i=7$ high. It meets seven other vertices in two triples each, and its remaining partner in zero triples. We will also need the following fact about a vertex v whose four triples give a four-cycle on B. Let A be the four vertices outside B and v. For each opposite pair in B the triple with v requires two four-set extensions, both in A since either remaining vertex of B would make a triple member with v and a neighbor. This gives four members of type vABB. All sixteen triples vAB need two extensions each. After eight uses in vABB, twelve vAAB members are necessary. These exhaust $q_v=16$, leaving no vAAA member.

#### Eighteen triples

The sum of the nine counts is 54. There are either seven high vertices and counts 4 and 1, or six high vertices and three counts of 4. The first is impossible because the vertex with count 1 meets two others just once and neither can be high.

In the second case each high vertex meets at least two of the three low vertices twice. Each low vertex has only eight pair incidences, so it meets at most four high vertices twice. Equality is forced on both sides. Every low vertex v therefore has a four-cycle on its four high partners, and no triple contains two low vertices. The triple of low vertices needs two extensions. Any proposed fourth vertex is high and misses one of the low vertices v. The proposed member would be vAAA for that v, which was ruled out above.

#### Twenty triples

The counts sum to 60, forcing eight high vertices and one vertex v of count 4. All its partners meet v twice or zero times, so again it has a four-cycle on B with the other four vertices in A. Among the high vertices each vertex of A misses only v. The missed pairs within B therefore form a matching. In the seven-cycle at any vertex of B, the neighbors of v are the two adjacent vertices to that vertex on the four-cycle. Removing those three consecutive vertices leaves a path on A. Every three vertices of A contain an edge of this path.

There are no triple members inside A. The four pairs within B outside the matching occur eight times altogether. Four uses are with v, and any triple inside B would contain a missed pair. The other four uses are with A. The sixteen cross pairs between A and B have 32 uses, eight in triples with two vertices of B. Thus twelve triples use two vertices of A and one of B, exhausting all twelve uses of pairs inside A.

A triple in A cannot extend with v by the vAAA argument. It cannot extend with a vertex of B by the path observation. Only one extension within A remains, contradicting saturation. This finishes the proof of the bound 16.

### Excluding the three cases

In a nine-vertex family with at most four unused slots we also have $h\le20$. Indeed $h\le24$ by counting pairs. Each triple forbids six four-sets. Overlaps between two triples require a common pair and there are at most $\lfloor3h/2\rfloor$ such pairs. For odd h the pairs in exactly one triple form a nonempty graph of even degrees, with at least three edges. Thus the overlap bound decreases by one. For $21\le h\le24$ the program checks

$$4Q\le4\left(126-6h+\lfloor3h/2\rfloor-(h\bmod2)\right)<2(84-h)-4.$$

Return to the eleven vertices and fix each of the 55 unordered pairs in turn. In its link retain the triples and four-sets arising from five- and six-set members. Write h for this link's triple count. Over all links the sum of h is $10t$.

For $(a,t,q)=(0,96,122)$ or $(0,97,121)$ the global number of unused five-set extension slots is $2(462-t)-6q$, respectively zero or four. Each four-set is incident with an even number of unused slots, since a six-set through it uses two slots there. With only four unused slots, any five-set of odd unused multiplicity would need five other such sets to meet its five distinct four-subsets, which is impossible. Thus at most two five-sets have unused slots. They affect at most twenty pair links. All other links are saturated, and each affected link has at most four unused slots. The sum is at most $55\cdot16=880$ in the first case or $35\cdot16+20\cdot20=960$ in the second, below the required 960 or 970 respectively.

For $(a,t,q)=(1,98,119)$ let H be the single four-set member. Its seven five-set extensions are blocked. Every other five-set outside the family uses both slots since $2(462-98-7)=6\cdot119$. A pair disjoint from H therefore has a saturated link. For a pair meeting H in one vertex, the only missing triple extensions are both slots on the triple consisting of the other three vertices of H. Thus $4Q=2(83-h)$, so h is odd. The bound 20 for at most four unused slots gives $h\le19$.

For a pair contained in H let xy be the remaining pair of H. The seven triples containing xy are blocked and all other triples outside the link family use both slots. Thus $4Q=2(77-h)$ and h is odd. At x or y the slot equation is $3q_i=2(21-k_i)$, and at any other vertex it is $3q_i=2(27-k_i)$. Hence each $k_i$ is divisible by three and is at most eight, so $3h\le9\cdot6$ and $h\le17$. Summing across the three types of pairs gives at most $21\cdot16+28\cdot19+6\cdot17=970$, below 980.

This rules out every family of 218, proving the universal upper bound.

## Comparisons and credits

On 15 December 2026 I checked all 822 open PRs for references to the problem, finding [32 matches through #911](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess). I checked the [desk feed](https://lefttosolve.com/api/desk/board?problem=max-number-of-ess&since=0) through note #10280 and earlier snapshots, 46 distinct notes in all. The endpoint returns only the latest 30 at a time. I also checked the available problem branches of woud420, darbybailey and lucasfreund2-cmd. These comparisons include candidates awaiting review. I found no matching or stronger eleven-strategy endpoints in those sources.

| Source | Lower bound at 11 |
| --- | ---: |
| [Bomze, Schachinger and Ullrich (2018), Table 2](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) | 70 |
| woud420-2 | 72 |
| woud420-5 | 73 |
| mrcoven94-25 | 74 |

The cyclic order-ten game in Table 1 has 50 supports of size four, hence 20 incidences per strategy by symmetry. A single copy adds 20. For products of the smaller examples with counts $1,2,3,4,6,9,14,20,30,50$ in order, maximizing over partitions of eleven with at least two parts gives 60, attained at nine plus two. These comparisons concern the listed constructions. Darbybailey's #684 uses a twelve-strategy base and certifies 166 at thirteen.

The paper's finite tables end at 24. For the other dimensions considered, deleting two cells or one cell from the 80,640 supports of PR #53 leaves at best 33,840 at 26 or 51,840 at 27. Each cell occurs 28,800 times and the maximum pair incidence is 10,800 as detailed in #909. The largest single-strategy incidence in #907 is 9,600, giving 32,280 by copying. This entry addresses only the eleven-strategy count and makes no claim about the growth rate.

The search builds on the special column of woud420-2 and the support changes and section fitting of [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Its predecessors include [woud420-1](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1), [woud420-2](https://github.com/woud420/left-to-solve-biology/tree/c1128b302c22ece126cfe36825fb3a82078faf2a/evidence/max-number-of-ess/woud420-2), [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/ac8b4ef4657415251d7f0285a2e9361cd7c8b46d/evidence/max-number-of-ess/woud420-3) and [woud420-4](https://github.com/woud420/left-to-solve-biology/tree/929e7abf9369c30654d80e0c55f222e38e0baea8/evidence/max-number-of-ess/woud420-4). The grid interpretation is credited to keiichisince1986-bot in notes #1177 and #1268. Additional finite comparisons include [lucasfreund2-cmd-1, note #4040](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/79750192d0b42cda00bbdc49b7673ad8fdc80543/evidence/max-number-of-ess/lucasfreund2-cmd-1), its independent review #5256 and [darbybailey-2, note #9111](https://github.com/darbybailey/left-to-solve-biology/tree/fdfed46ffdd0f378975ea789d91fd93a8809b2be/evidence/max-number-of-ess/darbybailey-2).

The face verifier, simplex section search and triangle proof build on [#879, mrcoven94-11](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) with $1285 \le U_{18} \le 20046$ and [#881, mrcoven94-12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) with $4452 \le U_{21} \le 135694$. The latter introduced the forbidden-pair parameter. [#883, mrcoven94-13](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) proved $15186 \le U_{24} \le 940135$ and introduced the surviving-edge estimate for large residual graphs. [mrcoven94-14, #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) proved $6720 \le U_{22} \le 255223$ and supplied the degree allocation method. [#889, mrcoven94-15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) gave $9620 \le U_{23} \le 494028$ and supplied the small residual graph calculation. The regular-graph test comes from [#891, mrcoven94-16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), with $852 \le U_{17} \le 10460$. An earlier source for the exact face verifier, missing-incidence argument and residual weight rounding is [#893, mrcoven94-17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), with $570 \le U_{16} \le 5356$. [#896, mrcoven94-18](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), with $374 \le U_{15} \le 2822$, contributed the link count calculation on selected degree lists, the leaf calculation and the ten-vertex five-set exclusion. The earlier submission [#899, mrcoven94-19](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), with $259 \le U_{14} \le 1492$, provided the planar search approach, verifier, extension of five-set exclusion and most of the general upper-bound proof above. The earlier submission [#903, mrcoven94-20](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), with $1992 \le U_{19} \le 37022$, provided the exact verifier and the four-set calculation on thirteen vertices with no pair members. The earlier submission [#905, mrcoven94-21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), with $3000 \le U_{20} \le 68741$, supplied the pair-link calculation on thirteen vertices, the integer checker and much of the general proof adapted here. Its special case for 44 triples depends on the weights at order 20. [#907, mrcoven94-22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907), with $22680 \le U_{25} \le 1800920$, supplied the exact verifier and the missing-incidence refinement from the 28-triple argument. [#909, mrcoven94-23](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909), with $167 \le U_{13} \le 790$, supplied the search method, face verifier, four-set incidence calculation and much of the general upper-bound proof. The immediate predecessor [#911, mrcoven94-24](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/911), with $112 \le U_{12} \le 418$, supplied the implementation of the exact face test, degree tables, seven-cycle test, the saturated twenty-triple exclusion and portions of the exposition. Here the new steps include the count at sizes five and six, the saturated eighteen-triple exclusion and the final pair-link argument.

Earlier open contributions to the finite games and to the separate growth-rate question include the following.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).

## Replay

Run `python -I run.py` with Python 3.12. The certificate uses no external files or numerical tolerances. The offline Docker test used `lts-biology-run:ba0c7bb96b07`, one CPU, 2 GiB, no network, a read-only filesystem and only `run.py` mounted. The full run took 0.613 seconds including startup. Its only stdout line was `{"interval": ["74", "217"]}` (28 bytes including newline), matching `claim.json`. A separate run in the same sandbox measured 10,880 KiB peak child RSS and 11,595,776 bytes peak cgroup memory including the measurement process. Both `-O` and `-OO` exited with status 1 and empty stdout.
